#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Purpose
-------

This module contains core functions used by chewBBACA's modules.

Code documentation
------------------
"""


import os
import sys
import math
import struct
import hashlib
import sqlite3
import binascii
from array import array
from functools import partial
from collections import Counter
from multiprocessing import Pool

from tqdm import tqdm
from Bio import SeqIO
from pyroaring import BitMap

try:
	import global_constants as gct
	from utils import (blast_wrapper as bw,
					   file_operations as fo,
					   fasta_operations as fao,
					   sequence_clustering as sc,
					   sequence_manipulation as sm,
					   iterables_manipulation as im,
					   multiprocessing_operations as mo)
except ModuleNotFoundError:
	import CHEWBBACA.global_constants as gct
	from CHEWBBACA.utils import (blast_wrapper as bw,
								 file_operations as fo,
								 fasta_operations as fao,
								 sequence_clustering as sc,
								 sequence_manipulation as sm,
								 iterables_manipulation as im,
								 multiprocessing_operations as mo)


_worker_idx = None
_sql_conn = None
_sql_cur = None


def write_gene_list(schema_dir):
	"""Save list of loci in a schema to the '.genes_list' file.

	Parameters
	----------
	schema_dir : str
		Path to the schema directory.

	Returns
	-------
	A list with two elements. A boolean value that
	is True if the file with the list of genes was
	created, False otherwise. The second element
	is the path to the created file.
	"""
	schema_files = fo.listdir(schema_dir)
	# Loci FASTA files must end with ".fasta" extension
	schema_files = fo.filter_by_extension(schema_files, [".fasta"])[0]
	# Remove file extension
	schema_files = [fo.file_basename(file, False) for file in schema_files]
	output_file = fo.join_paths(schema_dir, [gct.GENE_LIST_BASENAME])
	fo.pickle_dumper(schema_files, output_file)

	return [os.path.isfile(output_file), output_file]


def write_schema_config(config, chewie_version, output_directory):
	""" Writes chewBBACA's parameter values used to create
		a schema to a file.

	Parameters
	----------
	args : dict
		Dictionary with the parameter values to store in the
		schema config file.
	chewie_version : str
		Version of the chewBBACA suite used to create
		the schema.
	output_directory : str
		Path to the output directory where the file with
		schema parameters values will be created.

	Returns
	-------
	A list with two elements. A boolean value that is True if 
	the file with the parameters values was created and False 
	otherwise. The second element is the path to the created file.
	"""
	params = {}
	params[gct.SCHEMA_CONFIG_BLAST_SCORE_RATIO_ARGNAME] = [config.blast_score_ratio]
	params[gct.SCHEMA_CONFIG_TRANSLATION_TABLE_ARGNAME] = [config.translation_table]
	params[gct.SCHEMA_CONFIG_MINIMUM_LENGTH_ARGNAME] = [config.minimum_length]
	params[gct.SCHEMA_CONFIG_CHEWIE_VERSION_ARGNAME] = [chewie_version]
	params[gct.SCHEMA_CONFIG_SIZE_THRESHOLD_ARGNAME] = [config.size_threshold]
	params[gct.SCHEMA_CONFIG_CLUSTERING_WORD_ARGNAME] = [config.validated_clustering_options.word_size]
	params[gct.SCHEMA_CONFIG_CLUSTERING_WINDOW_ARGNAME] = [config.validated_clustering_options.window_size]
	params[gct.SCHEMA_CONFIG_CLUSTERING_SIMILARITY_ARGNAME] = [config.validated_clustering_options.clustering_similarity]
	params[gct.SCHEMA_CONFIG_CLUSTERING_REPRESENTATIVEFILTER_ARGNAME] = [config.validated_clustering_options.representative_filter]
	params[gct.SCHEMA_CONFIG_CLUSTERING_INTRAFILTER_ARGNAME] = [config.validated_clustering_options.intra_filter]
	if config.gene_predictor == "pyrodigal":
		if config.validated_gene_prediction_options.pyrodigal_training_file is not None:
			# Determine PTF checksum
			ptf_hash = fo.hash_file(config.validated_gene_prediction_options.pyrodigal_training_file, 'blake2b')
		else:
			ptf_hash = None
		params[gct.SCHEMA_CONFIG_PYRODIGAL_TRAININGFILE_ARGNAME] = [ptf_hash]

	config_file = os.path.join(output_directory, gct.SCHEMA_CONFIG_BASENAME)
	fo.pickle_dumper(params, config_file)

	return [os.path.isfile(config_file), config_file]


def chunk_thy_fasta(input_fasta, num_chunks):
	""""""
	# Get file size to determine chunk size
	file_size = os.path.getsize(input_fasta)
	# Do not proceed if file is empty
	if file_size == 0:
		return []

	# Floor division to get int
	chunk_size = max(1, file_size // num_chunks)

	# Store start byte for each chunk
	split_points = [0]

	with open(input_fasta, "rb") as infile:
		for i in range(1, num_chunks):
			# Get target start byte
			target = i * chunk_size
			# Stop if start byte exceeds file size
			if target >= file_size:
				break

			# Advance to chunk start byte
			infile.seek(target)
			if target > 0:
				# Get byte char right before target byte
				infile.seek(target - 1)
				# Read byte before target
				# If it is not a newline, the target landed mid-line
				if infile.read(1) != b"\n": # This advances the file cursor back to target
					# Read the line to move the file cursor to the start of the next line
					infile.readline()

			# Find the first line starting with ">"
			while True:
				# Store target byte position
				pos = infile.tell()
				line = infile.readline()
				# File ended
				if not line:
					break
				if line.startswith(b">"):
					if pos > split_points[-1]:
						split_points.append(pos)
					break

	# Append file size to add it as last end byte
	split_points.append(file_size)

	# Return chunk start and end bytes
	return [(split_points[i], split_points[i+1]) for i in range(len(split_points)-1)]


def apply_function_to_chunk(chunk_args):
	""""""
	fasta_path, chunk_pos, function, function_args = chunk_args
	start_byte, end_byte = chunk_pos
	results = []
	with open(fasta_path, "rb", buffering=1024 * 1024) as infile:
		infile.seek(start_byte)
		header = None
		seq_chunks = []

		while True:
			pos = infile.tell()
			line = infile.readline()
			# Exit if it was the last line
			if not line:
				break

			# 
			if line.startswith(b">"):
				# Reached new record
				# Need to translate previous record
				if header is not None:
					sequence = b"".join(seq_chunks)
					current_results = function(sequence, *function_args)
					results.append([header, current_results])

					# Reset header and seq_chunks
					header = None
					seq_chunks = []

				# Stop after writing previous record if target matches end byte
				if pos >= end_byte:
					break

				header = line[1:].rstrip(b"\r\n")
			else:
				# Append sequence line if header has been read
				if header is not None:
					seq_chunks.append(line.rstrip(b"\r\n"))

		# Write last translated record that has no ">" after
		if header is not None:
			sequence = b"".join(seq_chunks)
			current_results = function(sequence, *function_args)
			results.append([header, current_results])

	return results


def hash_genes(args):
	""""""
	genome_id, fasta_path = args
	records = fao.sequence_generator(fasta_path)
	hashed_records = []
	for rec in records:
		# Store seq_id as bytes to reduce memmory usage
		# From 49 + N bytes for a string to 33 + N for bytes
		seq_id = (rec.id).encode()
		sequence = str(rec.seq)
		# Store 16 bytes digest instead of hexdigest to reduce memory usage
		# For a 16 bytes BLAKE2b, from 81 bytes for a hexdigest to 49 bytes for a digest
		# It is also faster to compute and lookup
		blake2b_digest = hashlib.blake2b(sequence.encode(), digest_size=16).digest()
		hashed_records.append((blake2b_digest, seq_id, genome_id, sequence))

	return hashed_records


def deduplicate_predicted_genes(input_fastas, output_fasta, workers):
	""""""
	distinct_seqs = {}
	duplicates_per_input = {}
	deduplication_inputs = list(enumerate(input_fastas))

	# Use buffering to avoid calling write each time
	# This way it caches data and writes only when cached data reaches 1MB
	with (open(output_fasta, "w", buffering=1024 * 1024) as outfile, Pool(processes=workers) as pool):
		# Hash predicted CDSs per input genome
		for records in tqdm(pool.imap(hash_genes, deduplication_inputs, chunksize=10), total=len(deduplication_inputs), desc="Processing"):
			for digest, seq_id, genome_id, seq in records:
				entry = distinct_seqs.get(digest)
				# Current sequence has not been processed before
				if entry is None:
					# Write distinct record to FASTA file
					# Include hexdigest in header to link FASTA to in-memory BLAKE2b hashes
					hexdigest = digest.hex()
					formatted_record = f">{hexdigest}\n{seq}\n"
					outfile.write(formatted_record)
					# Create BitMap object to store genome IDs efficiently
					# Genome IDs are sorted, but it should not be necessary to have them sorted
					distinct_seqs[digest] = (seq_id, BitMap([genome_id]))
				else:
					# Sequence has been processed before
					# Simply add the genome ID to the BitMap object
					if genome_id not in distinct_seqs[digest][1]:
						distinct_seqs[digest][1].add(genome_id)
					# A sequence may be identified multiple times in a single genome
					# Since BitMap cannot store the same genome ID multiple times, we need a second data structure to store data about repeated sequences per genome
					else:
						if (digest, genome_id) not in duplicates_per_input:
							duplicates_per_input[(digest, genome_id)] = 2
						else:
							duplicates_per_input[(digest, genome_id)] += 1

	return distinct_seqs, duplicates_per_input


def get_seqs(seqids):
	""""""
	records = set()
	for s in seqids:
		records.add(_worker_idx.get_raw(s.hex()))

	return records


def subset_fasta(fasta_index, output_fasta, seqids, workers):
	""""""
	progress_steps = math.ceil(len(seqids)/5000)
	with open(output_fasta, "wb", buffering=4 * 1024 * 1024) as outfile, Pool(processes=workers, initializer=init_fasta_index_worker, initargs=(fasta_index,)) as pool:
		for results in tqdm(pool.imap(get_seqs, im.lazy_iter_batches(seqids, 5000), chunksize=1), total=progress_steps, desc="Subsetting FASTA file"):
			outfile.write(b"".join(results))


def translate_fasta(input_fasta, output_fasta, translation_table, minimum_length, workers, chunks_per_worker):
	""""""
	# Divide FASTA into chunks by determining start and end bytes
	# Use more chunks than workers to avoid having huge chunks when input FASTA is huge
	chunks = chunk_thy_fasta(input_fasta, num_chunks=workers * chunks_per_worker)
	# Create inputs for multiprocessing
	translation_inputs = [(input_fasta, c, sm.translate_dna, [translation_table, minimum_length]) for c in chunks]

	total_trecords = 0
	total_irecords = 0
	invalid_records = {}
	with open(output_fasta, "wb", buffering=4 * 1024 * 1024) as outfile, Pool(processes=workers) as pool:
		# This returns the results of the function applied to each sequence in the FASTA file
		for chunk_results in tqdm(pool.imap(apply_function_to_chunk, translation_inputs), total=len(translation_inputs), desc="Translating distinct CDSs"):
			out_records = []
			for cr in chunk_results:
				seq_id, result = cr
				if isinstance(result, list):
					# Cannot use f-strings with bytes objects
					out_records.append(b">" + seq_id + b"\n" + result[0] + b"\n")
					total_trecords += 1
				# If returned value is a string, translation failed
				elif isinstance(result, str):
					invalid_records.setdefault(result, []).append(seq_id)
					total_irecords += 1

			outfile.write(b"".join(out_records))

	return invalid_records, total_trecords, total_irecords


def deduplicate_proteins(input_fasta, output_fasta, digest_size, workers, chunks_per_worker):
	""""""
	# Divide FASTA into chunks by determining start and end bytes
	chunks = chunk_thy_fasta(input_fasta, num_chunks=workers * chunks_per_worker)
	# Create inputs for multiprocessing
	deduplication_inputs = [(input_fasta, c, im.hash_sequence, [digest_size]) for c in chunks]

	distinct_seqs = {}
	with (open(output_fasta, "w", buffering=1024 + 1024) as outfile, Pool(processes=workers) as pool):
		for chunk_results in tqdm(pool.imap(apply_function_to_chunk, deduplication_inputs), total=len(deduplication_inputs), desc="Deduplicating proteins"):
			for cr in chunk_results:
				seq_id = cr[0]
				digest, sequence = cr[1]
				buf = distinct_seqs.get(digest)
				if buf is None:
					hexdigest = digest.hex()
					formatted_record = f">{hexdigest}\n{sequence.decode()}\n"
					outfile.write(formatted_record)
					distinct_seqs[digest] = bytearray(seq_id)
				else:
					buf.extend(seq_id)

	return distinct_seqs


def sort_fasta_in_memory(input_fasta, output_fasta, descending=True):
	""""""
	with open(input_fasta, "rb") as infile:
		data = infile.read()

	# Removes ">" from the start of all records except the first one
	# Also removes "\n" from the end of all records except the last one
	raw_records = data.split(b"\n>")

	records = []
	for i, rec in enumerate(raw_records):
		# Add ">" to the start of all records except the first one
		full_rec = rec if i == 0 else b">" + rec
	
		# Separate header from sequence at the first new line to support multi-line FASTA files
		_, _, seq_part = full_rec.partition(b"\n")

		seq_len = len(seq_part) - seq_part.count(b"\n") - seq_part.count(b"\r")
		records.append((seq_len, full_rec))

	records.sort(key=lambda r: r[0], reverse=descending)
	# Add "\n" to the end of all records except the last one (before sorting)
	formatted_records = [rec if rec.endswith(b"\n") else rec + b"\n" for _, rec in records]

	with open(output_fasta, "wb") as outfile:
		outfile.write(b"".join(formatted_records))


def sort_fasta_byte_offset(input_fasta, output_fasta, descending=True):
	""""""
	# Store values into efficient array object for unsigned integers
	lengths = array("Q")
	starts = array("Q")
	byte_spans = array("Q")

	with open(input_fasta, "rb", buffering=4 * 1024 * 1024) as infile:
		rec_start = None
		seq_len = 0

		while True:
			pos = infile.tell()
			line = infile.readline()
			# Reached EOF, store record data
			if not line:
				if rec_start is not None:
					lengths.append(seq_len)
					starts.append(rec_start)
					byte_spans.append(pos - rec_start)
				break

			# Reached new record
			if line.startswith(b">"):
				# Store data for previous record
				# Do not use just "if rec_start:" because a value of 0 evaluates to 
				# False and it doesn't store the data for the first record in the file
				if rec_start is not None:
					lengths.append(seq_len)
					starts.append(rec_start)
					byte_spans.append(pos - rec_start)
				# Reset values for new record
				rec_start = pos
				seq_len = 0
			# Read next sequence line for the current record
			elif rec_start is not None:
				seq_len += len(line.strip(b"\r\n"))

	# Sort list of indices by sequence length
	# Calling __getitem__ is faster than using a lambda function with lengths[i]
	sorted_indices = sorted(
		range(len(lengths)), # Create list of ordered integer indices
		key=lengths.__getitem__, # Sort it by getting the value corresponding to each index
		reverse=descending
	)

	# Seek sorted records based on their start byte and retrieve the complete record based on span
	with open(input_fasta, "rb", buffering=4 * 1024 * 1024) as infile, open(output_fasta, "wb", buffering=4 * 1024 * 1024) as outfile:
		for idx in sorted_indices:
			# Seek the records' start byte
			infile.seek(starts[idx])
			# Read and write from the start byte plus the record bytes span
			outfile.write(infile.read(byte_spans[idx]))


def cluster_proteins(input_fasta, kmer_size, window_size, clustering_threshold, representatives, grow, max_clusters, workers, chunks_per_worker):
	""""""
	# Divide FASTA into chunks by determining start and end bytes
	chunks = chunk_thy_fasta(input_fasta, num_chunks=workers * chunks_per_worker)
	# Create inputs for multiprocessing
	clustering_inputs = [(input_fasta, c, im.determine_minimizers, [kmer_size, window_size]) for c in chunks]

	# Use raw 16-byte hashes as cluster keys
	clusters = {}
	with Pool(processes=workers) as pool:
		for chunk_results in tqdm(pool.imap(apply_function_to_chunk, clustering_inputs), total=len(clustering_inputs), desc="Clustering proteins"):
			# For each (seqid, minimizers)
			for seqid, minimizers in chunk_results:
				raw_seqid_hash = binascii.unhexlify(seqid)
				# Use the distinct minimizers (as in v354)
				distinct_minimizers = set(minimizers)
				# Determine if current sequence is similar to any representative
				selected_reps = sc.select_representatives(distinct_minimizers, representatives, clustering_threshold)
				# Determine the number of representatives to consider based on the number of...
				top = min(len(selected_reps), max_clusters)

				if len(selected_reps) > 0:
					for i in range(top):
						repid, score = selected_reps[i]
						buff = clusters.get(repid)
						if not buff:
							# Store  raw 16-byte hashes of clustered sequences in a bytearray and score in array
							clusters[repid] = (bytearray(), array("f"))
						# Extend bytearray
						clusters[repid][0].extend(raw_seqid_hash) # Append 16 raw bytes
						# Add float to array
						clusters[repid][1].append(score) # Append 1 float32 (4 bytes)
				else:
					if grow:
						for m in distinct_minimizers:
							representatives.setdefault(m, []).append(raw_seqid_hash)

						# Add current sequence as representative of a new cluster
						# It's implicit that it belongs to its own cluster, so any operations over the cluters need to take that into account
						clusters[raw_seqid_hash] = None

	return clusters


## Read cluster members
# members_ba, scores_arr = clusters[rep_raw]
# for i in range(len(scores_arr)):
#     member_digest = bytes(members_ba[i * 16 : (i + 1) * 16])
#     score = scores_arr[i]


def repfilter(cluster, threshold):
	""""""
	repid, members = cluster
	if members is None:
		return repid, None

	seqids, scores = members
	mv = memoryview(seqids)
	passing_seqids = bytearray()
	passing_scores = array("f")

	for i, score in enumerate(scores):
		if score < threshold:
			offset = i * 16
			passing_seqids.extend(mv[offset : offset + 16])
			passing_scores.append(score)

	if not passing_scores:
		return repid, None

	return repid, (passing_seqids, passing_scores)


def apply_repfilter(clusters, repfilter_threshold, workers):
	""""""
	function_to_apply = partial(repfilter, threshold=repfilter_threshold)
	filtered_clusters = {}
	with Pool(processes=workers) as pool:
		for result in tqdm(pool.imap(function_to_apply, clusters.items(), chunksize=1000), total=len(clusters), desc="Applying repfilter"):
			filtered_clusters[result[0]] = result[1]

	return filtered_clusters


def init_fasta_index_worker(index_path):
	""""""
	global _worker_idx
	_worker_idx = fao.fasta_index_handle(index_path)


def intrafilter(cluster, kmer_size, window_size, threshold):
	""""""
	repid, members = cluster
	# Singleton or a single clustered sequence means there's not intracluster compariosn to perform
	if members is None:
		return repid, None
	elif len(members[1]) == 1:
		return repid, members

	seqids, scores = members
	passing_seqids = bytearray()
	passing_scores = array("f")

	# Get protein sequences
	cluster_prots = {}
	for i, score in enumerate(scores):
		current_seqid = bytes(seqids[i * 16: (i + 1) * 16])
		current_record = _worker_idx.get_raw(current_seqid.hex())
		header_end = current_record.find(b"\n")
		sequence = current_record[header_end+1:].replace(b"\n", b"")
		# Store the sequence, the score and the index
		cluster_prots[current_seqid] = (sequence, score, i)

	seq_info = {}
	minimizer_index = {}
	# Create a kmer index for all clustered sequences except the representative
	for seqid, info in cluster_prots.items():
		minimizers = im.determine_minimizers(info[0], kmer_size, window_size)
		# Add just the distinct minimizers (same as v354)
		minimizers = set(minimizers)
		for m in minimizers:
			minimizer_index.setdefault(m, []).append(seqid)
		# Store minimizers, sequence size, score, and the index
		seq_info[seqid] = [minimizers, len(info[0]), info[1], info[2]]

	# Compare all sequences
	excluded = set()
	for seqid, info in seq_info.items():
		# Do not evaluate if sequence has already been excluded
		if info[3] not in excluded:
			# Determine the set of sequences it is similar to
			sims = sc.select_representatives(info[0], minimizer_index, threshold)
			if len(sims) > 1:
				# Keep only the seqids of the candidates
				candidates = [s[0] for s in sims if s[0] != seqid]
				for cid in candidates:
					excluded.add(min([(seq_info[cid][1], seq_info[cid][3]), (info[1], info[3])], key=lambda x: x[0])[1])

	passed = set(range(len(scores))) - excluded
	for i in passed:
		passing_seqids.extend(seqids[i * 16: (i + 1) * 16])
		passing_scores.append(scores[i])

	return repid, (passing_seqids, passing_scores)


def apply_intrafilter(clusters, protein_idx, kmer_size, window_size, intrafilter_threshold, workers):
	""""""
	function_to_apply = partial(intrafilter, kmer_size=kmer_size, window_size=window_size, threshold=intrafilter_threshold)
	filtered_clusters = {}
	with Pool(processes=workers, initializer=init_fasta_index_worker, initargs=(protein_idx,)) as pool:
		for result in tqdm(pool.imap(function_to_apply, clusters.items(), chunksize=1000), total=len(clusters), desc="Applying intrafilter"):
			filtered_clusters[result[0]] = result[1]

	return filtered_clusters


def save_cluster_sequences(clusters, protein_idx_path, output_file):
	""""""
	protein_idx = SeqIO.index_db(protein_idx_path)
	with open(output_file, "wb", buffering=4 * 1024 * 1024) as outfile:
		for repid, members in clusters.items():
			hexlified_seqids = [repid.hex()]
			# Singleton clusters have no members (None)
			if members:
				seqids, _ = members
				# Unpack each 16-byte seqid using struct
				hexlified_seqids += [seqid.hex() for (seqid,) in struct.iter_unpack("16s", seqids)]

			# Get the raw records, which is easier to write
			raw_records = [protein_idx.get_raw(seqid) for seqid in hexlified_seqids]
			outfile.write(b"".join(raw_records))


def compute_loci_modes(schema_directory):
	"""Determine the allele size mode for a set of loci.

	Parameters
	----------
	loci_files : list
		List with the full paths to loci FASTA files.
	output_file : str
		Path to the output file created to store the allele size mode
		values (created with the Pickle module).

	Returns
	-------
	loci_modes : str
		Path to the output file with the allele size mode values (a
		dictionary with loci identifiers as keys and the allele size
		mode and the list of allele sizes as values).
	"""
	schema_files = fo.listdir(schema_directory, True)
	loci_files, _ = fo.filter_by_extension(schema_files, [".fasta"])
	loci_modes = {}
	for file in loci_files:
		locus_id = fo.file_basename(file, False)
		# Determine sequence lengths
		# Store as array("I") to reduce memory usage for huge schemas
		allele_sizes = array("I", fao.sequence_lengths(file).values())
		# This will store multiple values for the mode if the distribution is multimodal
		loci_modes[locus_id] = [sm.determine_mode(allele_sizes), allele_sizes]

	output_file = fo.join_paths(schema_directory, [gct.LOCI_MODES_BASENAME])
	fo.pickle_dumper(loci_modes, output_file)


def hash_alleles(args):
	"""Create a hash table with allele hashes mapped to allele identifiers.

	Parameters
	----------
	fasta_files : list
		List with paths to loci FASTA files.
	output_file : str
		Path to the output file.
	translation_table : int
		Genetic code used to translate the alleles if the hashes should be
		determined based on the aminoacid sequences. Will use the DNA
		sequences if this argument is not provided.

	Returns
	-------
	output_file : str
		Path to the output file (a dictionary with allele hashes as keys
		and the locus integer index and allele identifier as values is
		saved with the Pickle module).
	"""
	locus_fasta, locus_index, translation_table = args
	# Read allele records from FASTA file
	records = fao.sequence_generator(locus_fasta)
	# Get allele ID and sequence
	allele_data = [(int((rec.id).split("_")[-1]), str(rec.seq)) for rec in records]
	hashed_alleles = [(im.hash_sequence(ad[1].encode())[0], locus_index, ad[0]) for ad in allele_data]

	# Translate alleles
	translated_alleles = {}
	for ad in allele_data:
		protein = sm.translate_sequence(ad[1], translation_table)
		protein_hash = im.hash_sequence(protein)[0]
		if protein_hash in translated_alleles:
			translated_alleles[protein_hash][1].append(ad[0])
		else:
			translated_alleles[protein_hash] = [locus_index, array("I", [ad[0]])]
	translated_alleles = [(k, v[0], v[1].tobytes()) for k, v in translated_alleles.items()]

	return hashed_alleles, translated_alleles, locus_index


def build_allele_db(schema_directory, output_directory, translation_table, workers, batch_size=50000):
	""""""
	# Create allele db
	db_path = fo.join_paths(output_directory, [gct.ALLELE_DB_BASENAME])
	conn = sqlite3.connect(db_path)
	cur = conn.cursor()

	# Apply settings to build db
	cur.execute("PRAGMA journal_mode = OFF;")
	cur.execute("PRAGMA synchronous = OFF;")
	cur.execute("PRAGMA cache_size = -64000;")
	cur.execute("PRAGMA temp_store = MEMORY;")

	# Create tables to store allele data
	# DNA sequences
	cur.execute("""
		CREATE TABLE IF NOT EXISTS alleles (
			digest BLOB PRIMARY KEY,
			locus_id INTEGER NOT NULL,
			allele_id INTEGER NOT NULL
		) WITHOUT ROWID;
	""")

	# Translated alleles
	# Multiple DNA alleles can code for the same protein
	# Store an array with the allele IDs that code for each protein
	cur.execute("""
		CREATE TABLE IF NOT EXISTS translated_alleles (
			digest BLOB PRIMARY KEY,
			locus_id INTEGER NOT NULL,
			allele_ids BLOB NOT NULL
		) WITHOUT ROWID;
	""")

	schema_files = fo.listdir(schema_directory, True)
	loci_files, _ = fo.filter_by_extension(schema_files, [".fasta"])
	# Sort paths to loci files and use index and locus ID in the hashtables
	loci_files.sort()

	allele_batch = []
	protein_batch = []
	inputs = [(file, i, translation_table) for i, file in enumerate(loci_files)]
	cur.execute("BEGIN;")
	with Pool(processes=workers) as pool:
		for results in tqdm(pool.imap(hash_alleles, inputs), total=len(inputs), desc="Creating allele db"):
			allele_batch.extend(results[0])
			protein_batch.extend(results[1])
			if len(allele_batch) >= batch_size or results[2] == inputs[-1][1]:
				cur.executemany(
					"INSERT OR IGNORE INTO alleles (digest, locus_id, allele_id) VALUES (?, ?, ?)",
					allele_batch,
				)
				allele_batch.clear()

				cur.executemany(
					"INSERT OR IGNORE INTO translated_alleles (digest, locus_id, allele_ids) VALUES (?, ?, ?)",
					protein_batch,
				)
				protein_batch.clear()

	conn.commit()
	conn.close()

	return db_path


def init_sqlite_worker(db_path):
	""""""
	global _sql_conn, _sql_cur
	# Connect to SQLite3 db
	_sql_conn = sqlite3.connect(f"file:{db_path}?mode=ro", uri=True)
	_sql_cur = _sql_conn.cursor()
	# Set cache size to 16MB
	_sql_cur.execute("PRAGMA cache_size = -16000;")


def process_sqlite_batch_alleles(batch):
	""""""
	placeholders = ",".join("?" for _ in batch)
	sql = f"""
		SELECT digest, locus_id, allele_id
		FROM alleles
		WHERE digest IN ({placeholders})
	"""
	return {
		digest: (locus_id, allele_id)
		for digest, locus_id, allele_id in _sql_cur.execute(sql, batch)
	}


def process_sqlite_batch_translated_alleles(batch):
	""""""
	placeholders = ",".join("?" for _ in batch)
	sql = f"""
		SELECT digest, locus_id, allele_ids
		FROM translated_alleles
		WHERE digest IN ({placeholders})
	"""
	return {
		digest: (locus_id, allele_id)
		for digest, locus_id, allele_id in _sql_cur.execute(sql, batch)
	}


def update_classification(genome_id, locus_results, match_info):
	"""Update locus classification for an input.

	Parameters
	----------
	genome_id : int
		Integer identifier attributed to the input.
	locus_results : dict
		Dictionary with the matches found for the locus
		in the inputs.
	match_info : list
		List with information about the match found for
		the locus.

	Returns
	-------
	locus_results : dict
		Updated results.
	"""
	# Add data about match
	locus_results.setdefault(genome_id, [match_info[3]]).append(match_info)

	# Get all classifications
	classes_list = [c[3] for c in locus_results[genome_id][1:]]
	# Evaluate classification for genomes with multiple matches
	if len(classes_list) > 1:
		classes_counts = Counter(classes_list)
		# Multiple matches, single class
		if len(classes_counts) == 1:
			if 'EXC' in classes_counts:
				locus_results[genome_id][0] = 'NIPHEM'
			# Multiple INF, ASM, ALM, etc classes are classified as NIPH
			else:
				locus_results[genome_id][0] = 'NIPH'
		# Multiple matches and classes
		elif len(classes_counts) > 1:
			# Inputs that include both EXC and INF are classified as NIPH
			if 'EXC' in classes_counts and 'INF' in classes_counts:
				locus_results[genome_id][0] = 'NIPH'
			# Any class plus PLOT3, PLOT5 or LOTSC are classified as NIPH
			elif any([c in ['PLOT3', 'PLOT5', 'LOTSC'] for c in classes_counts]) is True:
				locus_results[genome_id][0] = 'NIPH'
			# EXC or INF with ASM/ALM
			elif 'EXC' in classes_counts or 'INF' in classes_counts:
				match_count = classes_counts.get('EXC', classes_counts['INF'])
				# Single EXC or INF classified as EXC or INF even if there are ASM/ALM
				if match_count == 1:
					locus_results[genome_id][0] = 'EXC' if 'EXC' in classes_counts else 'INF'
				# Multiple EXC or INF classified as NIPH
				else:
					locus_results[genome_id][0] = 'NIPH'
			# Multiple ASM and ALM are classified as NIPH
			else:
				locus_results[genome_id][0] = 'NIPH'

	return locus_results


def find_dna_exact_matches(allele_db, cds_hashtable, duplicates_per_input, loci_files, classification_files, workers):
	"""Find exact matches at DNA level.

	Parameters
	----------
	table_file : str
		Path to the file with the pre-computed SHA-256 hashes for the
		alleles in the schema.
	cds_hashtable : dict
		Dictionary with SHA-256 hashes for distinct DNA sequences
		extracted from the inputs and lists of genome integer
		identifiers enconded with the polyline algorithm as values.
	loci_files : dict
		Dictionary with the loci integer identifiers as keys and the
		paths to the loci FASTA files as values.
	classification_files : dict
		Dictionary with the paths to the loci FASTA files as keys and
		the paths to the files with classification results as values.

	Returns
	-------
	matched_seqids : list
		Sequence identifiers of the distinct CDSs that matched
		alleles in the schema.
	total_matches : int
		Total number of exact matches.
	distinct_seqids_total : int
		Total number of distinct CDSs that matched alleles in
		the schema
	"""
	match_limit = 100000
	inmemory_matches = 0
	distinct_matches = 0
	# Store digests matching schema alleles
	# This should not duplicate the 16-byte digests, it should point to the same object used as key in the hash table
	matched_digests = set()
	total_matches = 0
	grouped_matches = {}
	progress_steps = math.ceil(len(cds_hashtable)/900)
	with Pool(processes=workers, initializer=init_sqlite_worker, initargs=(allele_db,)) as pool:
		for i, results in enumerate(tqdm(pool.imap(process_sqlite_batch_alleles, im.lazy_iter_batches(cds_hashtable, 900), chunksize=1), total=progress_steps, desc="Finding exact matches")):
			# Returns dict mapping digests to locus_id, allele_id tuples
			# Group matches per locus
			for digest, match in results.items():
				distinct_matches += 1
				matched_digests.add(digest)
				# Keep only data for loci that are being used for allele calling
				if match[0] in loci_files:
					grouped_matches.setdefault(match[0], []).append((digest, match[1]))
					inmemory_matches += 1

			# Only process matches to assign classifications after accumulating a lot of matches
			# But not too many to avoid using too much memory
			# Assigning classifications after completing each task would lead to much I/O
			if inmemory_matches >= match_limit or i+1 == progress_steps:
				# Update classifications
				for locus_id, matches in grouped_matches.items():
					locus_file = classification_files[loci_files[locus_id]]
					locus_classifications = fo.pickle_loader(locus_file)

					for m in matches:
						repid, matched_inputs = cds_hashtable[m[0]]
						match_data = (m[1], repid, m[0], "EXC", 1.0)
						for gid in matched_inputs:
							locus_classifications = update_classification(gid, locus_classifications, match_data)

						total_matches += len(matched_inputs)

					# Save updated classifications
					fo.pickle_dumper(locus_classifications, locus_file)

				inmemory_matches = 0
				grouped_matches = {}

	return total_matches, distinct_matches, matched_digests


def find_protein_exact_matches(allele_db, protein_hashtable, cds_hashtable, duplicates_per_input, loci_files, classification_files, workers):
	""""""
	match_limit = 100000
	inmemory_matches = 0
	distinct_matches = 0
	distinct_pmatches = 0
	# Store digests matching schema alleles
	# This should not duplicate the 16-byte digests, it should point to the same object used as key in the hash table
	matched_digests = set()
	total_matches = 0
	grouped_matches = {}
	progress_steps = math.ceil(len(protein_hashtable)/900)
	with Pool(processes=workers, initializer=init_sqlite_worker, initargs=(allele_db,)) as pool:
		for i, results in enumerate(tqdm(pool.imap(process_sqlite_batch_translated_alleles, im.lazy_iter_batches(protein_hashtable, 900), chunksize=1), total=progress_steps, desc="Finding exact matches")):
			# Returns dict mapping digests to locus_id, allele_id tuples
			# Group matches per locus
			for digest, match in results.items():
				distinct_pmatches += 1
				matched_digests.add(digest)
				# Keep only data for loci that are being used for allele calling
				if match[0] in loci_files:
					grouped_matches.setdefault(match[0], []).append((digest, match[1]))
					inmemory_matches += 1

			# Only process matches to assign classifications after accumulating a lot of matches
			# But not too many to avoid using too much memory
			# Assigning classifications after completing each task would lead to much I/O
			if inmemory_matches >= match_limit or i+1 == progress_steps:				
				# Update classifications
				for locus_id, matches in grouped_matches.items():
					locus_matched_cds_hashes = set()
					locus_file = classification_files[loci_files[locus_id]]
					locus_classifications = fo.pickle_loader(locus_file)

					for m in matches:
						# Get distinct seqids for the CDS that code for the protein
						matched_protids = protein_hashtable[m[0]]
						# Unpack the 16-byte seqids
						matched_protids = [seqid for (seqid,) in struct.iter_unpack("32s", matched_protids)]
						distinct_matches += len(matched_protids)
						# For each distinct CDS digest
						for p in matched_protids:
							# Get list of inputs with CDS
							repid, matched_inputs = cds_hashtable[binascii.unhexlify(p)]
							total_matches += len(matched_inputs)
							for gid in matched_inputs:
								# First time seeing CDS
								if p not in locus_matched_cds_hashes:
									current_class = "INF"
									locus_matched_cds_hashes.add(p)
								else:
									current_class = "EXC"
								match_data = (m[1], m[0] , p , current_class, 1.0)
								locus_classifications = update_classification(gid, locus_classifications, match_data)

				# Save updated results for the locus
				fo.pickle_dumper(locus_classifications, locus_file)

	return total_matches, distinct_matches, distinct_pmatches, matched_digests


####################


# def protein_exact_matches(table_file, translated_hashtable, loci_files,
# 						  classification_files, distinct_cds_index,
# 						  cds_hashtable, previous_hashes):
# 	"""Find exact matches at protein level.

# 	Parameters
# 	----------
# 	table_file : str
# 		Path to the file with the pre-computed SHA-256 hashes for the
# 		alleles in the schema.
# 	translated_hashtable : dict
# 		Dictionary with SHA-256 hashes for distinct protein sequences
# 		extracted from the inputs and lists of sequence identifiers
# 		enconded with the polyline algorithm as values.
# 	loci_files : dict
# 		Dictionary with the loci integer identifiers as keys and the
# 		paths to the loci FASTA files as values.
# 	classification_files : dict
# 		Dictionary with the paths to the loci FASTA files as keys and
# 		the paths to the files with classification results as values.
# 	input_ids : dict
# 		Dictionary with input integer identifiers as keys
# 		and input sequence identifiers as values.
# 	distinct_cds_index : Bio.File._IndexedSeqFileDict
# 		Biopython index for the Fasta file with distinct CDSs.
# 	cds_hashtable : dict
# 		Dictionary with SHA-256 hashes for distinct DNA sequences
# 		extracted from the inputs and lists of genome integer
# 		identifiers enconded with the polyline algorithm as values.
# 	previous_hashes : set
# 		Set of protein hashes that were matched in the previous
# 		function calls.

# 	Returns
# 	-------
# 	matched_seqids : list
# 		Sequence identifiers of the distinct CDSs that matched.
# 	distinct_seqids_total : int
# 		Total number of distinct CDSs that matched.
# 	total_matches : int
# 		Total number of CDSs that matched.
# 	distinct_protids_total : int
# 		Total number of distinct protids that matched.
# 	inferred_lengths : dict
# 		Dictionary with loci identifiers as keys and lists with
# 		the size of newly inferred alleles as values. Used to
# 		update the loci mode values.
# 	previous_hashes : set
# 		Set of protein hashes that were matched in the previous
# 		function calls and in the current call.
# 	"""
# 	hashes_table = fo.pickle_loader(table_file)
# 	common = set(hashes_table.keys()).intersection(set(translated_hashtable.keys()))
# 	common_data = {c: hashes_table[c] for c in common}
# 	sorted_common = sorted(list(common_data.items()), key=lambda x: x[1][0][0])
# 	# Group matches by locus
# 	loci_matches = {}
# 	for r in sorted_common:
# 		# Only gets information about the first locus and first match
# 		# Does not get additional info if translated allele matches multiple
# 		# alleles in a single locus or multiple alleles in different loci
# 		loci_matches.setdefault(r[1][0][0], []).append((r[0], r[1][0][1]))

# 	loci_matches = {loci_files[k]: v for k, v in loci_matches.items() if k in loci_files}

# 	# Total number of matches
# 	total_matches = 0
# 	matched_seqids = []
# 	# Total number of distinct seqids matched
# 	distinct_seqids_total = 0
# 	# Total number of distinct protids matched
# 	distinct_protids_total = 0
# 	inferred_lengths = {}
# 	for g, results in loci_matches.items():
# 		locus_file = classification_files[g]
# 		locus_classifications = fo.pickle_loader(locus_file)
# 		# Total locus matches
# 		locus_total_matches = 0
# 		# List of distinct seqids matched
# 		locus_distinct_seqids = []
# 		# Total number of distinct protids matched
# 		locus_distinct_protids_total = 0
# 		# Set of CDS hashes that matched
# 		locus_matched_cds_hashes = set()
# 		# Store length of new alleles to update mode value
# 		locus_inferred_lengths = []
# 		for r in results:
# 			# Do not proceed if the protein hash was in another pre-computed table
# 			if r[0] in translated_hashtable and r[0] not in previous_hashes:
# 				# Get protids for distinct DNA CDSs
# 				matched_protids = im.decompress_string_list(translated_hashtable[r[0]])
# 				locus_distinct_seqids.extend(matched_protids)
# 				locus_distinct_protids_total += 1
# 				# For each distinct CDS that codes for the protein
# 				for m in matched_protids:
# 					cds = str(distinct_cds_index.get(m).seq)
# 					cds_hash = im.hash_sequence(cds)
# 					# Get IDs of genomes that contain the CDS
# 					matched_inputs = im.polyline_decoding(cds_hashtable[cds_hash][1])
# 					locus_total_matches += len(matched_inputs)-1
# 					# For each genome ID that contains the CDS
# 					for gid in matched_inputs[1:]:
# 						# First time seeing CDS
# 						if cds_hash not in locus_matched_cds_hashes:
# 							current_class = 'INF'
# 							locus_matched_cds_hashes.add(cds_hash)
# 							locus_inferred_lengths.append(len(cds))
# 						else:
# 							current_class = 'EXC'
# 						# For protein exact matches, the seqid of the translated allele,
# 						# the seqid of the protein chosen as representative during sequence deduplication,
# 						match_data = (r[1], m, cds_hash, current_class, 1.0)
# 						locus_classifications = update_classification(gid, locus_classifications,
# 																	  match_data)

# 		# Save updated results for locus
# 		fo.pickle_dumper(locus_classifications, locus_file)
# 		matched_seqids.extend(locus_distinct_seqids)
# 		distinct_seqids_total += len(locus_distinct_seqids)
# 		total_matches += locus_total_matches
# 		distinct_protids_total += locus_distinct_protids_total
# 		# Update locus mode
# 		if len(locus_inferred_lengths) > 0:
# 			locus_id = fo.file_basename(g, False)
# 			inferred_lengths[locus_id] = locus_inferred_lengths

# 	# Save hashes to avoid classifying a protein hash that is in multiple PROTEINtables
# 	previous_hashes = previous_hashes.union(common)

# 	return [matched_seqids, distinct_seqids_total, total_matches,
# 			distinct_protids_total, inferred_lengths, previous_hashes]


####################

def compute_self_scores(schema_directory, temp_directory, translation_table, workers):
	""""""
	short_dir = fo.join_paths(schema_directory, ["short"])
	short_files = fo.listdir(short_dir, full_path=True)
	short_loci_files = fo.filter_by_extension(short_files, [".fasta"])[0]

	# Create a temp directory to store files
	selfscore_tempdir = fo.join_paths(temp_directory, ["selfscore_temp"])
	fo.create_directory(selfscore_tempdir)

	# Concatenate all files
	concat_file = fo.join_paths(selfscore_tempdir, ["concat.fasta"])
	fo.concatenate_files(short_loci_files, concat_file)
	# Translate
	concat_translated_file = fo.join_paths(selfscore_tempdir, ["concat_translated.fasta"])
	# Set minimum length to 0 to avoid excluding any representative alleles
	_, _, _ = translate_fasta(concat_file, concat_translated_file, translation_table, 0, workers, 8)

	# Use DIAMOND for all-vs-all alignment to get self-scores
	# Create a DIAMOND database
	diamond_db = fo.join_paths(selfscore_tempdir, ["concat_translated_db"])
	bw.make_diamond_db(concat_translated_file, diamond_db)

	# All-vs-all alignment
	diamond_outfile = fo.join_paths(selfscore_tempdir, ["diamond_results.tsv"])
	bw.run_diamond(concat_translated_file, diamond_db, diamond_outfile, workers)

####### Need to add the DNA sequence length to the dict with self-scores

	# Filter the results based on the BSR threshold
	# Do a first pass to get the self-scores
	self_scores = sm.extract_self_scores(diamond_outfile)
	self_scores_file = fo.join_paths(short_dir, ["self_scores"])
	fo.pickle_dumper(self_scores, self_scores_file)

	return self_scores_file




####################


def blast_clusters(clusters, sequences, id_mapping, output_directory,
				   blast_db, blastp_path, cpu_cores,
				   blastdb_aliastool_path, only_rep=False):
	"""Use BLAST to align sequences in the same clusters.

	Parameters
	----------
	clusters : dict
		Dictionary with representative sequence identifiers
		as keys and lists of tuples as values. Each tuple
		contains a sequence identifier of a clustered
		sequence, the proportion of shared kmers with the
		representative and the length of the clustered
		sequence.
	sequences : dict
		Path to the FASTA file that contains the sequences in
		the clusters.
	output_directory : str
		Path to the directory where the clustering results
		will be saved to.
	blastp_path : str
		Path to the `BLASTp` executable.
	cpu_cores : int
		Number of BLASTp processes to run in parallel.
	blastdb_aliastool_path : str
		Path to the blastalias_tool executable to convert
		seqid files to binary format.
	only_rep

	Returns
	-------
	blast_results : list
		List with paths to the files with BLASTp results
		(one file per cluster).
	"""
	blastp_results_dir = os.path.join(output_directory, 'BLASTp_outfiles')
	fo.create_directory(blastp_results_dir)

	# Create TXT files with the list of sequences per cluster
	seqids_to_blast = sc.blast_seqids(clusters, blastp_results_dir, only_rep, id_mapping)

	# Distribute clusters per available cores
	process_num = 20 if cpu_cores <= 20 else cpu_cores
	splitted_seqids = mo.distribute_loci(seqids_to_blast, process_num, 'seqcount')
	common_args = [sequences, blastp_results_dir, blastp_path,
				   blast_db, blastdb_aliastool_path, only_rep, sc.cluster_blaster]
	splitted_seqids = [[s, *common_args] for s in splitted_seqids]

	# BLAST sequences in a cluster against every sequence in that cluster
	blast_results = mo.map_async_parallelizer(splitted_seqids,
											  mo.function_helper,
											  cpu_cores)

	return [blast_results, blastp_results_dir]


def exclude_small(fasta_file, minimum_length, variation=0):
	"""Identify sequences smaller that a specified length value.

	Parameters
	----------
	fasta_file : str
		Path to a FASTA file.
	minimum_length : int
		Sequences with a length value below this value are
		considered small.
	variation : float
		Accept sequences with length variation of up to
		minus (`minimum_length`*`variation`).

	Returns
	-------
	small_seqids : list
		List with the sequence identifiers of small
		sequences.
	ss_lines : list
		List with one string per small sequence. Each string
		represents an exception message for a sequence that
		is small.
	"""
	# determine small sequences and keep their seqids
	small_seqids = sm.determine_small(fasta_file, minimum_length, variation)

	ss_lines = ['{0}: smaller than {1} chars'.format(seqid, minimum_length)
				for seqid in small_seqids]

	return [small_seqids, ss_lines]


def compute_bsr(subject_score, query_score):
	"""Compute the BLAST Score Ratio for an alignment between two sequences.

	Parameters
	----------
	subject_score : float
		Alignment raw score computed by BLAST.
	query_score : float
		Raw score computed by BLAST for the
		self-alignment of the query sequence.

	Returns
	-------
	bsr : float
		BLAST Score Ratio for the alignment.
	"""
	bsr = subject_score / query_score

	return bsr


def determine_self_scores(fasta_file, output_directory, makeblastdb_path,
						  blast_path, db_type, blast_threads, blastdb_aliastool_path):
	"""Compute the self-alignment raw score for sequences in a FASTA file.

	Parameters
	----------
	fasta_file : str
		Path to the FASTA file that contains the sequences.
	output_directory : str
		Path to the working directory.
	makeblastdb_path : str
		Path to the 'makeblastdb' executable.
	blast_path : str
		Path to the BLASTp/n executable.
	db_type : str
		Type of the database, nucleotide (nuc) or
		protein (prot).
	blast_threads : int
		Number of threads/cores used to run BLAST.
	blastdb_aliastool_path : str
		Path to the blastalias_tool executable to convert
		seqid files to binary format.

	Returns
	-------
	self_scores : dict
		Dictionary with sequence identifiers as keys and
		tuples with the sequence length and the raw score
		of the self-alignment as values.
	"""
	# Shorten sequence IDs to avoid issues with long identifiers when creating BLAST DBs
	lcl_fasta = fo.join_paths(output_directory, [fo.file_basename(fasta_file, False)+'_LCL.fasta'])
	# Return mapping between new short IDs and original IDs
	_ = fao.integer_headers(fasta_file, lcl_fasta, start=1, limit=50000, prefix=gct.BLASTDB_LCL_PREFIX, id_map=True)
	# Create BLAST database
	blast_db_dir = fo.join_paths(output_directory, ['BLASTp_db'])
	fo.create_directory(blast_db_dir)
	blast_db = fo.join_paths(blast_db_dir, [fo.file_basename(lcl_fasta, False)])
	# Will not work if file contains duplicates
	db_std = bw.make_blast_db(makeblastdb_path, lcl_fasta, blast_db, db_type)
	# Delete FASTA file with modified headers for database creation
	fo.remove_files([lcl_fasta])

	# Create a second FASTA file with the sequence ID format returned by BLAST ('SEQ' instead of 'lcl|SEQ')
	seq_fasta = fo.join_paths(output_directory, [fo.file_basename(fasta_file, False)+'_SEQ.fasta'])
	id_mapping = fao.integer_headers(fasta_file, seq_fasta, start=1, limit=50000, prefix=gct.BLASTDB_SEQ_PREFIX, id_map=True)

	# Split Fasta file to BLAST short sequences (<30aa) separately
	# only possible to have alleles <30aa with non-default schemas
	above_outfile, below_outfile = fao.split_seqlength(seq_fasta,
													   output_directory,
													   gct.BLAST_TASK_THRESHOLD['blastp'])

	total_seqids = above_outfile[0] + below_outfile[0]
	all_seqids = above_outfile[1] + below_outfile[1]

	if above_outfile[0] > 0:
		above_outdir = fo.join_paths(output_directory, ['above'])
		fo.create_directory(above_outdir)
		# Divide FASTA file into groups of 100 sequences to reduce
		# execution time for large sequence sets
		split_fastas = fao.split_seqcount(above_outfile[2], above_outdir, 100)

		# Create TXT with list of sequence identifiers
		seqids_files = []
		for f in split_fastas:
			seqids = list(f[1])
			seqids_file = fo.join_paths(above_outdir, [fo.file_basename(f[0], False)])
			fo.write_lines(seqids, seqids_file)
			seqids_files.append(seqids_file)

		binary_seqid_files = []
		for file in seqids_files:
			binary_file = f'{file}.bin'
			blast_std = bw.run_blastdb_aliastool(blastdb_aliastool_path,
													file,
													binary_file)
			binary_seqid_files.append(binary_file)
		seqids_files = binary_seqid_files
	# This should not happen or be very rare, but just in case
	else:
		split_fastas = []

	# Create directory to store results from final BLASTp
	final_blastp_dir = fo.join_paths(output_directory, ['BLASTp_results'])
	fo.create_directory(final_blastp_dir)
	blast_outputs = ['{0}/{1}_blast_out.tsv'.format(final_blastp_dir,
													fo.file_basename(file[0], False))
					 for file in split_fastas]

	# Add common arguments to all sublists
	blast_inputs = [[blast_path, blast_db, file[0],
					 blast_outputs[i], 1, 1,
					 seqids_files[i], 'blastp', None,
					 None, bw.run_blast]
					for i, file in enumerate(split_fastas)]

	# Add file with short sequences
	if below_outfile[0] > 0:
		seqids = below_outfile[1]
		seqids_file = fo.join_paths(output_directory, [fo.file_basename(below_outfile[2], False)])
		fo.write_lines(seqids, seqids_file)

		binary_file = f'{seqids_file}.bin'
		blast_std = bw.run_blastdb_aliastool(blastdb_aliastool_path,
												seqids_file,
												binary_file)
		seqids_file = binary_file

		below_blastout = '{0}/{1}_blastout.tsv'.format(final_blastp_dir,
														fo.file_basename(below_outfile[2], False))
		blast_outputs.append(below_blastout)
		blast_inputs.append([blast_path, blast_db, below_outfile[2],
							 below_blastout, 1, 1,
							 seqids_file, 'blastp-short', None,
							 None, bw.run_blast])

	blast_results = mo.map_async_parallelizer(blast_inputs,
											  mo.function_helper,
											  blast_threads)

	# Concatenate files with BLASTp results
	blast_output = fo.join_paths(final_blastp_dir, ['blastout_concat.tsv'])
	blast_output = fo.concatenate_files(blast_outputs, blast_output)

	current_results = fo.read_tabular(blast_output)
	self_results = [line for line in current_results if line[0] == line[4]]
	self_scores = {}
	for line in self_results:
		# Multiply by 3 to get DNA sequence length
		# Add 3 to count stop codon
		dna_length = (int(line[3])*3)+3
		self_scores[line[0]] = (dna_length, float(line[6]))

	# Determine if we got the score for all representatives
	if len(self_scores) < total_seqids:
		missing = [seqid
				   for seqid in all_seqids
				   if seqid not in [line[0] for line in self_results]]
		# Index FASTA file
		concat_reps_index = fao.index_fasta(seq_fasta)
		# Get all representatives that do not have a self-score
		for seqid in missing:
			current_rep = concat_reps_index[seqid]
			record = fao.fasta_str_record(gct.FASTA_RECORD_TEMPLATE, [current_rep.id, str(current_rep.seq)])
			rep_file = fo.join_paths(output_directory, [f'{current_rep.id}_solo.fasta'])
			fo.write_lines([record], rep_file)
			# Create file with representative seqid to only compare against self
			id_file = fo.join_paths(output_directory, [f'{current_rep.id}_ids.txt'])
			fo.write_lines([current_rep.id], id_file)

			binary_file = f'{id_file}.bin'
			blast_std = bw.run_blastdb_aliastool(blastdb_aliastool_path,
													id_file,
													binary_file)
			id_file = binary_file
			rep_blastout = fo.join_paths(output_directory, [f'{current_rep.id}_blastout.tsv'])
			# Cannot get self-alignemnt for some sequences if composition-based stats is enabled
			blast_std = bw.run_blast(blast_path, blast_db, rep_file,
									 rep_blastout, 1, 1,
									 id_file, 'blastp', None, 0)
			rep_results = fo.read_tabular(rep_blastout)
			if len(rep_results) > 0:
				dna_length = (int(rep_results[0][3])*3)+3
				self_scores[rep_results[0][0]] = (dna_length, float(rep_results[0][6]))
			else:
				print(f'Could not determine the self-alignment raw score for {rep_results[0][0]}')

	# Convert back to original IDs
	self_scores = {id_mapping[k]: v for k, v in self_scores.items()}

	return self_scores
