#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Purpose
-------

This module performs allele calling to determine the allelic profiles
for a set of bacterial strains.

Code documentation
------------------
"""


import os
import re
import sys
import csv
import math
import binascii
from collections import Counter

import sqlite3
import pandas as pd
from loguru import logger

from CHEWBBACA import global_constants as gct
from CHEWBBACA import global_validation as gval
from CHEWBBACA.AlleleCall import constants as ct
from CHEWBBACA.PredictGenes import predict_genes
from CHEWBBACA.utils import (blast_wrapper as bw,
								core_functions as cf,
								file_operations as fo,
								fasta_operations as fao,
								sequence_clustering as sc,
								sequence_manipulation as sm,
								iterables_manipulation as im,
								multiprocessing_operations as mo)


def update_hash_tables(loci_files, loci_to_call, translation_table, pre_computed_dir):
	"""Update pre-computed hash tables.

	Parameters
	----------
	loci_files : dict
		Dictionary with paths to schema loci FASTA files as keys and
		a list with the paths to the temporary FASTA files that contain
		the newly inferred alleles for the loci as values.
	loci_to_call : dict
		Dictionary with paths to schema loci FASTA files as keys and
		loci integer identifiers as values.
	translation_table : int
		Genetic code used to translate the alleles.
	pre_computed_dir : str
		Path to the directory that contains the files with the pre-computed
		hash tables.

	Returns
	-------
	Total number of new allele hashes added to the pre-computed hash tables.
	"""
	# Create hash tables with data for new alleles
	novel_dna_hashes = {}
	novel_protein_hashes = {}
	for key, value in loci_files.items():
		# Get locus integer identifier
		locus_index = loci_to_call[key]
		# Import new alleles
		records = fao.sequence_generator(value[0])
		for rec in records:
			# Compute allele SHA256 hash
			allele_id = (rec.id).split('_')[-1]
			sequence = str(rec.seq)
			seq_hash = im.hash_sequence(sequence)
			prot_hash = im.hash_sequence(str(sm.translate_sequence(sequence, translation_table)))
			# Add to hash tables that will be used to update pre-computed data
			novel_dna_hashes.setdefault(seq_hash, []).append((locus_index, allele_id))
			novel_protein_hashes.setdefault(seq_hash, []).append(prot_hash)

	# Update pre-computed hash tables
	# List files with pre-computed hash tables and select latest
	dna_tables = fo.listdir(pre_computed_dir, full_path=True)
	dna_tables = fo.filter_by_substring(dna_tables, ["DNAtable"])
	prot_tables = fo.listdir(pre_computed_dir, full_path=True)
	prot_tables = fo.filter_by_substring(prot_tables, ["PROTEINtable"])
	latest_dna_table = sorted(dna_tables, key=lambda x: int(x.split("table")[-1]))[-1]
	latest_prot_table = sorted(prot_tables,
							   key=lambda x: int(x.split('table')[-1]))[-1]
	current_dna_table = fo.pickle_loader(latest_dna_table)
	current_prot_table = fo.pickle_loader(latest_prot_table)
	# Update hash tables
	for key, value in novel_dna_hashes.items():
		# Add entry for each new allele
		current_dna_table.setdefault(key, []).extend(value)
		current_prot_table.setdefault(novel_protein_hashes[key][0], []).extend(value)
		# Check if it reached the maximum number of alleles per table file
		if len(current_dna_table) >= ct.HASH_TABLE_MAXIMUM_ALLELES:
			# Save current hash tables and create new files
			fo.pickle_dumper(current_dna_table, latest_dna_table)
			fo.pickle_dumper(current_prot_table, latest_prot_table)
			new_index = int(latest_dna_table.split('table')[-1]) + 1
			latest_dna_table = fo.join_paths(pre_computed_dir,
											 ['DNAtable{0}'.format(new_index)])
			current_dna_table = {}
			latest_prot_table = fo.join_paths(pre_computed_dir,
											  ['PROTEINtable{0}'.format(new_index)])
			current_prot_table = {}

	if len(current_dna_table) > 0:
		fo.pickle_dumper(current_dna_table, latest_dna_table)
		fo.pickle_dumper(current_prot_table, latest_prot_table)

	return len(novel_dna_hashes)


def count_global_classifications(classification_files, classification_labels):
	"""Determine counts for each classification type.

	Parameters
	----------
	classification_files : list
		List of paths to pickled files that contain the
		classifications for a set of loci.
	classification_labels : list
		List with the possible class labels assigned by
		chewBBACA.

	Returns
	-------
	classification_counts : dict
		Dicitonary with classification types as keys
		and the total number of inputs classified per
		type as values.
	total_cds : int
		The total number of coding sequences that
		were classified.
	"""
	total_cds = 0
	classification_counts = Counter()
	for file in classification_files:
		locus_results = fo.pickle_loader(file)
		total_cds += sum([len([r for r in c if isinstance(r, tuple)])
						  for g, c in locus_results.items()])
		locus_classifications = [c[0] for g, c in locus_results.items()]
		locus_counts = Counter(locus_classifications)
		classification_counts += locus_counts

	# Add classification types that might be missing
	classification_counts.update(Counter({k: 0 for k in classification_labels[:-1]
										  if k not in classification_counts}))

	return [classification_counts, total_cds]


def contig_position_classification(representative_length, representative_leftmost_pos,
								   representative_rightmost_pos, contig_length,
								   contig_leftmost_pos, contig_rightmost_pos, strand):
	"""Determine classification based on the alignment position on the contig.

	Parameters
	----------
	representative_length : int
		Length of the representative allele that matched a
		CDS identified in an input.
	representative_leftmost_pos : int
		Representative sequence leftmost aligned position.
	representative_rightmost_pos : int
		Representative sequence rightmost aligned position.
	contig_length : int
		Length of the contig that contains the coding sequence
		that matched with the representative allele.
	contig_leftmost_pos : int
		Contig leftmost aligned position.
	contig_rightmost_pos : int
		Contig rightmost aligned position.

	Returns
	-------
	'LOTSC' if the contig is smaller than the matched representative
	allele, 'PLOT5' or 'PLOT3' if the matched allele unaligned part
	exceeds one of the contig ends, None otherwise.
	"""
	# Check if contig is smaller than the representative allele (LOTSC)
	if contig_length < representative_length:
		return 'LOTSC'

	# Check if it is a PLOT
	# Determine rightmost aligned position in contig
	contig_rightmost_rest = contig_length - contig_rightmost_pos
	# Determine leftmost aligned position in contig
	contig_leftmost_rest = contig_leftmost_pos
	# Determine number of rightmost bases in the target that did not align
	representative_rightmost_rest = representative_length - representative_rightmost_pos
	# Determine number of leftmost bases in the target that did not align
	representative_leftmost_rest = representative_leftmost_pos

	# Determine if the unaligned region of the representative allele exceeds
	# one of the contig ends
	if strand == '1':
		if contig_leftmost_rest < representative_leftmost_rest:
			return 'PLOT5'
		elif contig_rightmost_rest < representative_rightmost_rest:
			return 'PLOT3'
	# CDS is in the reverse strand
	else:
		if contig_rightmost_rest < representative_leftmost_rest:
			return 'PLOT5'
		elif contig_leftmost_rest < representative_rightmost_rest:
			return 'PLOT3'


def allele_size_classification(sequence_length, locus_mode, size_threshold):
	"""Determine classification based on sequence size varaition.

	Parameters
	----------
	sequence_length : int
		Length of the CDS.
	locus_mode : int
		Locus allele size mode.
	size_threshold : float
		Sequence size variation threshold.

	Returns
	-------
	'ASM' if sequence size value is below computed sequence
	size interval, 'ALM' if it is above and None if it is
	contained in the interval.
	"""
	if size_threshold is not None:
		if sequence_length < (locus_mode[0]-(locus_mode[0])*size_threshold):
			return 'ASM'
		elif sequence_length > (locus_mode[0]+(locus_mode[0])*size_threshold):
			return 'ALM'


def write_loci_summary(classification_files, output_directory, total_inputs,
					   classification_labels, loci_finder):
	"""Write a TSV file with classification counts per locus.

	Parameters
	----------
	classification_files : dict
		Dictionary with the paths to loci FASTA files as keys
		and paths to loci classification files as values.
	output_directory : str
		Path to the output directory where the TSV file will
		be created.
	total_inputs : int
		Total number of inputs.
	classification_labels : list
		List with the possible class labels assigned by
		chewBBACA.
	loci_finder : re.Pattern
		Regular expression object to search for loci identifiers
		in paths and filenames.


	Returns
	-------
	output_file : str
		Path to the output file.
	"""
	loci_stats = [im.join_list(ct.LOCI_STATS_HEADER, "\t")]
	for k, v in classification_files.items():
		locus_id = loci_finder.search(k).group()
		locus_results = fo.pickle_loader(v)

		# Count locus classifications
		current_counts = count_global_classifications([v], classification_labels)
		counts_list = [locus_id]
		for c in classification_labels[:-1]:
			counts_list.append(str(current_counts[0][c]))
		# Add LNF count
		counts_list.append(str(total_inputs-len(locus_results)))
		# Add total number of classified CDSs
		counts_list.append(str(current_counts[1]))
		locus_line = im.join_list(counts_list, '\t')
		loci_stats.append(locus_line)

	output_file = fo.join_paths(output_directory, [gct.LOCI_STATS_BASENAME])
	fo.write_lines(loci_stats, output_file)

	return output_file


def write_results_alleles(classification_files, input_identifiers,
						  output_directory, missing_class, loci_finder):
	"""Write a TSV file with the allelic profiles for the input samples.

	Parameters
	----------
	classification_files : list
		List with the paths to loci classification files.
	input_identifiers : list
		Sorted list that contains input string identifiers.
	output_directory : str
		Path to the output directory.
	missing_class : str
		'LNF' if execution mode is 4, 'PLNF' otherwise.
	loci_finder : re.Pattern
		Regular expression object to search for loci identifiers
		in paths and filenames.

	Returns
	-------
	output_file : str
		Path to the output file.
	"""
	# Limit the number of values to store in memory
	values_limit = ct.MAX_STORED_VALUES
	# Define intermediate file path
	intermediate_file = fo.join_paths(output_directory,
									  ['inter_results_alleles.tsv'])
	# Add first column with input identifiers
	columns = [['FILE'] + input_identifiers]
	for i, file in enumerate(classification_files):
		# Get locus identifier to add as column header
		locus_id = loci_finder.search(file).group()
		locus_results = fo.pickle_loader(file)
		locus_column = [locus_id]
		for ri in range(1, len(input_identifiers)+1):
			# Determine if locus was found in each input
			if ri in locus_results:
				current_result = locus_results[ri]
				# Exact or inferred, append assigned allele id
				if current_result[0] in ['EXC', 'INF']:
					locus_column.append(current_result[-1])
				# Ambiguous classes (PLOT, ASM, ALM, ...)
				else:
					locus_column.append(current_result[0])
			# Locus was not identified in the input
			else:
				locus_column.append(missing_class)

		columns.append(locus_column)

		if (len(columns)*len(input_identifiers)) >= values_limit or (i+1) == len(classification_files):
			inter_lines = [im.join_list(c, '\t') for c in columns]
			fo.write_lines(inter_lines, intermediate_file, write_mode='a')
			columns = []

	# Transpose intermediate file
	transposed_file = fo.transpose_matrix(intermediate_file, output_directory)
	# Change basename of transposed file
	output_file = fo.join_paths(output_directory, [gct.ALLELIC_PROFILES_BASENAME])
	fo.move_file(transposed_file, output_file)

	# Delete intermediate files
	fo.remove_files([intermediate_file])

	return output_file


def write_results_masked(input_file, output_directory):
	"""Write a TSV file with the masked allelic profiles.

	Parameters
	----------
	input_file : str
		Path to the TSV file that contains the allelic profiles.
	output_directory : str
		Path to the output directory where the TSV file containing
		the masked profiles will be created.

	Returns
	-------
	output_file : str
		Path to the output file.
	"""
	# Import matrix with allelic profiles
	matrix = pd.read_csv(input_file, header=0, index_col=0, sep='\t', low_memory=False)
	masked_matrix = matrix.apply(im.replace_chars)
	# Write masked matrix to file
	output_file = fo.join_paths(output_directory, [gct.ALLELIC_PROFILES_MASKED_BASENAME])
	masked_matrix.to_csv(output_file, sep='\t', index_label='FILE')

	return output_file


def write_results_statistics(classification_files, input_identifiers,
							 cds_counts, output_directory, classification_labels,
							 repeated_counts, invalid_data):
	"""Write a TSV file with classification counts per input.

	Parameters
	----------
	classification_files : dict
		Dictionary with the paths to loci FASTA files as keys
		and paths to loci classification files as values.
	input_identifiers : dict
		Dictionary with input integer identifiers as keys
		and input string identifiers as values.
	cds_counts : dict
		Dictionary with input integer identifiers as keys
		and the number of CDSs identified in each input as values.
	output_directory : str
		Path to the output directory where the TSV file will
		be created.
	classification_labels : list
		List with the possible class labels assigned by
		chewBBACA.
	repeated_counts : dict
		Dictionary with input identifiers as keys and the total
		number of times a CDS matches multiple loci -1 as values.
	invalid_data : dict
		Dictionary with input identifiers as keys and the total
		number of invalid CDSs as values.

	Returns
	-------
	Path to the output file.
	"""
	# Store total number of classified CDSs per input
	classified = {i: 0 for i in input_identifiers}
	# Initialize classification counts per input
	class_counts = {i: {c: 0 for c in classification_labels}
					for i in input_identifiers}
	for file in classification_files.values():
		locus_results = fo.pickle_loader(file)

		for i in class_counts:
			if i in locus_results:
				class_counts[i][locus_results[i][0]] += 1
				# Increment classified CDSs count
				classified[i] += len([c for c in locus_results[i][1:] if isinstance(c, tuple) is True])
			else:
				class_counts[i][classification_labels[-1]] += 1

	for i in class_counts:
		class_counts[i]['Classified_CDSs'] = classified[i]
		class_counts[i]['Total_CDSs'] = cds_counts[i]

	# Substitute integer identifiers by string identifiers
	class_counts = {input_identifiers[i]: v for i, v in class_counts.items()}
	# Subtract number of times a CDS is repeated and add invalid CDSs per input
	for i in class_counts:
		class_counts[i]['Classified_CDSs'] -= repeated_counts[i]
		class_counts[i]['Invalid CDSs'] = 0 if invalid_data is None else invalid_data[1][i]
	# Initialize with header line
	header_line = ['FILE'] + classification_labels + ['Invalid CDSs', 'Classified_CDSs', 'Total_CDSs']
	lines = [header_line]
	for i, v in class_counts.items():
		input_line = [i] + [str(v[c]) for c in header_line[1:]]
		lines.append(input_line)

	outlines = ['\t'.join(line) for line in lines]
	output_file = fo.join_paths(output_directory, [gct.SAMPLE_STATISTICS_BASENAME])
	fo.write_lines(outlines, output_file)

	return output_file


def write_results_contigs(classification_files, input_identifiers, output_directory,
						  cds_coordinates_db, classification_labels, loci_finder):
	"""Write a TSV file with the CDS coordinates for each input.

	Writes a TSV file with coding sequence coordinates (contig
	identifier, start and stop positions, and coding strand) for
	EXC and INF classifications or with the classification type
	if it is not EXC or INF.

	Parameters
	----------
	classification_files : list
		List with the paths to loci classification files.
	input_identifiers : dict
		Dictionary with input integer identifiers as keys
		and input string identifiers as values.
	output_directory : str
		Path to the output directory where the TSV file will
		be created.
	cds_coordinates_files : dict
		Dictionary with input string identifiers as keys
		and paths to pickled files with CDS coordinates as values.
	classification_labels : list
		List with the class labels attributed by chewBBACA.
	loci_finder : re.Pattern
		Regular expression object to search for loci identifiers
		in paths and filenames.

	Returns
	-------
	output_file : str
		Path to the output file that contains the sequence
		coordinates.
	repeated_info : dict
		Dictionary with hashes for the CDSs that matched multiple loci
		as keys and a list with information about the genome of origin
		and matched loci as values.
	repeated_counts : dict
		Dictionary with input identifiers as keys and the total
		number of times a CDS matches multiple loci -1 as values.
	"""
	# Do not include EXC, INF and LNF/PLNF classes
	invalid_classes = classification_labels[2:-1]
	intermediate_file = fo.join_paths(output_directory, ['inter_results_contigsInfo.tsv'])
	columns = [['FILE'] + list(input_identifiers.values())]
	# Limit the number of values to store in memory
	values_limit = ct.MAX_STORED_VALUES
	# Get hash if coordinates are available, seqid otherwise
	id_index = 2 if cds_coordinates_db else 1
	for i, file in enumerate(classification_files):
		locus_id = loci_finder.search(file).group()
		locus_results = fo.pickle_loader(file)
		column = [locus_id]
		for gid in input_identifiers:
			# Get sequence hash for exact and inferred
			if gid in locus_results and locus_results[gid][0] not in invalid_classes:
				column.append(locus_results[gid][1][id_index])
			# Get classification for other cases or LNF/PLNF for no classification
			else:
				column.append(locus_results.get(gid, [classification_labels[-1]])[0])

		columns.append(column)

		if (len(columns)*len(input_identifiers)) >= values_limit or (i+1) == len(classification_files):
			inter_lines = [im.join_list(c, '\t') for c in columns]
			fo.write_lines(inter_lines, intermediate_file, write_mode='a')
			columns = []

	# Transpose intermediate file
	transposed_file = fo.transpose_matrix(intermediate_file, output_directory)

	# Include LNF class to exclude from counting and coordinate retrieval
	invalid_classes.append(classification_labels[-1])

	# Get all hashes that match more than one locus per input
	# Alleles that match more than one locus are only identified if they are
	# classified as EXC or INF for both loci
	# If they are classified as EXC/INF for one locus and NIPH for the other,
	# they will not be identified based on the results for that genome
	# We need to get all alleles that match multiple loci before deciding if
	# they should be added to the schema.
	repeated_hashes, repeated_counts = fo.count_repeated_matrix(transposed_file, invalid_classes)

	# Define path to output file
	output_file = fo.join_paths(output_directory, [gct.COORDINATES_PROFILES_BASENAME])
	# Create dictionary to store info about repeated CDSs
	repeated_info = {}
	with open(transposed_file, 'r') as infile:
		csv_reader = csv.reader(infile, delimiter='\t')
		header = csv_reader.__next__()
		output_lines = [header]
		# Convert hashes to CDS coordinates
		# Each line starts with the genome ID followed by hashes or special classifications
		for i, line in enumerate(csv_reader):
			genome_id = line[0]
			# Get value pairs for EXC/INF- matches
			value_pairs = [(genome_id, v, header[j+1]) for j, v in enumerate(line[1:]) if v not in gct.ALLELE_CLASSES[2:]]
			# Get coordinate data for the EXC/INF- matches
			# Need to process value pairs in chunks due to the SQLITE_MAX_VARIABLE_NUMBER limit, which limits the number of parameter placeholders included in a single SQL statement
			# The value of SQLITE_MAX_VARIABLE_NUMBER is 32,766 for SQLite >= 3.32.0, limiting queries to 16,383 value pairs/loci
			# Need to process in chunks or the query will not return the coordinate data for all value pairs
			# Divide into chunks of 5k value pairs (should get all data with a single query for most schemas)
			matching_rows = []
			for j in range(0, len(value_pairs), 5000):
				vp_chunk = value_pairs[j:j+5000]
				matching_rows.extend(fetch_sqldb_data(cds_coordinates_db, vp_chunk, ['Genome', 'SHA256']))
			# Create coordinate data strings to add to file
			# Contig identifier, start and stop positions and strand
			# 1 for forward strand, -1 for reverse strand
			# Start position is 0-based, stop position is upper-bound exclusive
			coordinate_strings = {r[-1]: f'{r[2]}&{r[3]}-{r[4]}&{r[6]}' for r in matching_rows}
			matching_data = {v: coordinate_strings[v[1]] for v in value_pairs}
			# Determine which CDSs matched multiple loci
			for k, v in matching_data.items():
				if k[1] in repeated_hashes:
					# Save the ID of the genome with the PAMA match, the ID of the locus assigned that class and the coordinate string
					repeated_info.setdefault(k[1], []).append([genome_id, k[2], v])
					# Convert to PAMA CDSs that matched multiple loci
					matching_data[k] = classification_labels[-2]

			# Create list with row values
			coordinate_line = [genome_id] + [matching_data.get((genome_id, v, header[j+1]), v) for j, v in enumerate(line[1:])]
			output_lines.append(coordinate_line)

			if (len(output_lines)*len(classification_files)) >= values_limit or (i+1) == len(input_identifiers):
				output_lines = ['\t'.join(l) for l in output_lines]
				fo.write_lines(output_lines, output_file, write_mode='a')
				output_lines = []

	# Delete intermediate files
	fo.remove_files([intermediate_file, transposed_file])

	return [output_file, repeated_info, repeated_counts]


def create_unclassified_fasta(fasta_file, prot_file, unclassified_protids,
							  protein_hashtable, output_directory, inv_map):
	"""Write a FASTA file with the CDSs that were not classified.

	Parameters
	----------
	fasta_file : str
		Path to FASTA file that contains the distinct coding
		sequences identified in the inputs.
	prot_file : str
		Path to FASTA file that contains the distinct translated
		coding sequences identified in the inputs.
	unclassified_protids : list
		List with the sequence identifiers of the representative
		sequences that were not classified.
	protein_hashtable : dict
		Dictionary with SHA-256 hashes for distinct DNA
		sequences extracted from the inputs and lists of
		genome integer identifiers enconded with the
		polyline algorithm as values.
	output_directory : str
		Path to the output directory where the file will be
		created.
	inv_map : dict
		Dictionary with input integer identifiers as keys
		and input string identifiers as values.

	Returns
	-------
	output_file : str
		Path to the output FASTA file.
	"""
	# Mode > 1, there is a FASTA file for CDSs and another for translated CDSs
	# We need to get the distinct seqids from the list of unclassified protids
	if fasta_file != prot_file:
		unclassified_seqids = []
		prot_distinct_index = fao.index_fasta(prot_file)
		for protid in unclassified_protids:
			prot_seq = str(prot_distinct_index[protid].seq)
			# Compute SHA-256 hash
			prot_hash = im.hash_sequence(prot_seq)
			# Get all seqids for the distinct CDSs that code for the protein
			seqids = im.polyline_decoding(protein_hashtable[prot_hash])
			# Create CDS identifiers to fetch from FASTA file
			seqids = ['{0}_{1}'.format(inv_map[seqids[i+1]], seqids[i])
					  for i in range(0, len(seqids), 2)]
			unclassified_seqids.extend(seqids)
	# Mode 1 or no valid CDSs after translation
	# There is no FASTA file with translated CDSs
	# We can fetch sequences directly
	else:
		unclassified_seqids = unclassified_protids

	output_file = fo.join_paths(output_directory, [gct.UNCLASSIFIED_BASENAME])
	dna_index = fao.index_fasta(fasta_file)
	# Create FASTA file with unclassified CDSs
	fao.get_sequences_by_id(dna_index, unclassified_seqids, output_file)

	return output_file


def assign_allele_ids(locus_files, ns, repeated, output_directory, loci_finder):
	"""Assign allele identifiers to CDSs classified as EXC or INF.

	Parameters
	----------
	locus_files : list
		List with the path to the locus FASTA file and the path to
		the locus classification file.
	ns : bool
		If the schema was downloaded from Chewie-NS. If True,
		adds '*' before new allele integer identifiers.
	repeated : list
		List of allele SHA256 hashes for the alleles that matched
		multiple loci. Those alleles are not assigned identifers
		and the classification changes to PAMA (PAralogous MAtch).

	Returns
	-------
	novel_alleles : dict
		Dictionary with paths to loci FASTA files as keys and
		lists with SHA-256 hashes and allele integer identifiers
		for each novel allele.
	"""
	# Dictionary to store new allele identifiers
	novel_alleles = []
	total_novel = 0
	# Import allele calling results
	locus_id = loci_finder.search(locus_files[0]).group()
	locus_results = fo.pickle_loader(locus_files[1])
	# Sort by input order
	sorted_results = sorted(locus_results.items(), key=lambda x: x[0])
	# Only keep INF and EXC classifications
	sorted_results = [r for r in sorted_results if r[1][0] in ['EXC', 'INF']]
	# Sort to get INF classifications first
	sorted_results = sorted(sorted_results,
							key=lambda x: x[1][0] == 'INF',
							reverse=True)
	# Add * to new alleles added to schemas downloaded from Chewie-NS
	alleleid_prefix = '*' if ns is True else ''
	# Assign allele identifiers if there are novel alleles
	if len(sorted_results) > 0:
		# Import locus records in the schema
		records = fao.import_sequences(locus_files[0])
		# Map allele SHA-256 hash to allele integer ID
		matched_alleles = {im.hash_sequence(v): k.split('_')[-1]
						   for k, v in records.items()}
		# Get greatest allele integer identifier
		# Remove * from alleles not yet synchronized to Chewie-NS 
		max_alleleid = max([int(rec.replace('*', '').split('_')[-1])
							for rec in records])
		for k in sorted_results:
			genome_id = k[0]
			current_results = k[1]
			# Get match that was EXC or INF
			current_match = [c for c in current_results[1:] if c[3] in ['EXC', 'INF']][0]
			cds_hash = current_match[2]
			# Do not add to schema CDSs that matched several loci
			if cds_hash not in repeated:
				if cds_hash in matched_alleles:
					locus_results[genome_id].append(matched_alleles[cds_hash])
				else:
					max_alleleid += 1
					current_alleleid_str = f'{alleleid_prefix}{max_alleleid}'
					locus_results[genome_id].append('INF-{0}'.format(current_alleleid_str))
					matched_alleles[cds_hash] = current_alleleid_str
					novel_alleles.append([cds_hash, current_alleleid_str])
					total_novel += 1
					# EXC to INF to enable accurate count of INF classifications
					# Some INF classifications might be converted to NIPH based on similar
					# matches on the same genome. Matches to the new INF/NIPH will be
					# classified as EXC and need to be added as new alleles and converted to INF
					if current_results[0] == 'EXC':
						locus_results[genome_id][0] = 'INF'
			# Classify as PAMA when a CDS matches multiple loci
			else:
				locus_results[genome_id][0] = gct.ALLELE_CLASSES[9]

		# Save updated results
		fo.pickle_dumper(locus_results, locus_files[1])

	# Save novel alleles data
	if len(novel_alleles) > 0:
		novel_outfile = fo.join_paths(output_directory, [f'{locus_id}'])
		fo.pickle_dumper(novel_alleles, novel_outfile)
		return [locus_files[0], novel_outfile, total_novel]


def create_novel_fastas(inferred_alleles, inferred_representatives,
						sequences_file, output_directory, loci_finder):
	"""Create FASTA files with the novel alleles for each locus.

	Parameters
	----------
	inferred_alleles : dict
		Dictionary with paths to loci FASTA files as keys and
		lists with SHA-256 hashes, allele integer identifiers and
		sequence identifiers for each novel allele.
	inferred_representatives : dict
		Dictionary with loci identifiers as keys and lists with
		sequence identifiers, SHA-256 hashes and allele integer
		identifiers for each novel representative allele.
	sequences_file : str
		Path to FASTA file that contains the distinct coding
		sequences identified in the inputs.
	output_directory : str
		Path to the directory where the FASTA files that contain
		the novel alleles will be saved to.
	loci_finder : re.Pattern
		Regular expression object to search for loci identifiers
		in paths and filenames.

	Returns
	-------
	total_inferred : int
		Total number of inferred alleles added to the schema.
	total_representatives : int
		Total number of representative alleles added to the
		schema.
	updated_novel : dict
		Dictionary with loci identifiers as keys and paths to
		the FASTA files that contain the novel alleles as values.
	"""
	# Create index for Fasta file with distinct CDSs
	sequence_index = fao.index_fasta(sequences_file)

	# Store paths to FASTA files with new alleles
	updated_novel = {}
	# Count number of novel and representative alleles added to schema
	total_inferred = 0
	total_representatives = 0
	for locus_novel in inferred_alleles:
		locus_id = loci_finder.search(locus_novel[1]).group()
		current_novel = fo.pickle_loader(locus_novel[1])

		updated_novel[locus_novel[0]] = []
		# Get novel alleles through indexed Fasta file
		novel_alleles = ['>{0}_{1}\n{2}'.format(locus_id, a[1],
												str(sequence_index.get(a[2]).seq))
						 for a in current_novel]
		# Create Fasta file with novel alleles
		novel_file = fo.join_paths(output_directory, ['{0}.fasta'.format(locus_id)])
		fo.write_lines(novel_alleles, novel_file)
		updated_novel[locus_novel[0]].append(novel_file)
		total_inferred += len(novel_alleles)

		# Add representatives
		novel_representatives = inferred_representatives.get(locus_id, None)
		if novel_representatives is not None:
			reps_sequences = ['>{0}_{1}\n{2}'.format(locus_id, a[2], str(sequence_index.get(a[0]).seq))
							  for a in novel_representatives]
			# Create Fasta file with novel representative alleles
			novel_rep_file = fo.join_paths(output_directory, ['short', '{0}_short.fasta'.format(locus_id)])
			fo.write_lines(reps_sequences, novel_rep_file)
			updated_novel[locus_novel[0]].append(novel_rep_file)
			total_representatives += len(reps_sequences)

	return [total_inferred, total_representatives, updated_novel]


def add_inferred_alleles(inferred_alleles, loci_finder):
	"""Add inferred alleles to a schema.

	Prameters
	---------
	inferred_alleles . dict
		Dictionary with paths to loci FASTA files in the schema as
		keys and paths to the FASTA files that contain the novel
		alleles as values.
	loci_finder : re.Pattern
		Regular expression object to search for loci identifiers
		in paths and filenames.

	Returns
	-------
	alleles_added : list
		List that contains the number of novel alleles added for each
		locus (same order as `inferred_alleles` keys).
	"""
	alleles_added = {}
	for locus, files in inferred_alleles.items():
		locus_id = loci_finder.search(locus).group()
		# Read novel alleles
		novel_alleles = fo.read_lines(files[0])
		# Append novel alleles to locus FASTA file in the schema
		fo.write_lines(novel_alleles, locus, write_mode='a')
		alleles_added.setdefault(locus_id, []).append(len(novel_alleles)//2)

		# Add representative alleles to FASTA files in the 'short' directory
		if len(files) > 1:
			novel_representatives = fo.read_lines(files[1])
			locus_short_path = fo.join_paths(os.path.dirname(locus),
											 ['short', locus_id+'_short.fasta'])
			fo.write_lines(novel_representatives, locus_short_path, write_mode='a')
			alleles_added[locus_id].append(len(novel_representatives)//2)
		else:
			alleles_added[locus_id].append(0)

	return alleles_added


def select_highest_scores(blast_outfile, id_mapping):
	"""Select the highest-scoring match for each BLAST target.

	Parameters
	----------
	blast_outfile : str
		Path to the TSV file created by BLAST.

	Returns
	-------
	best_matches : list
		List with the highest-scoring match/line for each
		distinct target.
	"""
	blast_results = fo.read_tabular(blast_outfile)
	if id_mapping is not None:
		blast_results = [[id_mapping[r[0]]] + r[1:4] + [id_mapping[r[4]]] + r[5:] for r in blast_results]
	# Sort results based on decreasing raw score
	blast_results = im.sort_iterable(blast_results,
									 lambda x: int(x[5]),
									 reverse=True)

	# Select matches with highest score for each target
	best_matches = {}
	for result in blast_results:
		# Only get the best raw score for each target
		if result[4] not in best_matches:
			best_matches[result[4]] = result

	return best_matches


def process_blast_results(blast_results, bsr_threshold, query_scores):
	"""Process BLAST results to get the data relevant for classification.

	Parameters
	----------
	blast_results : list
		List with one sublist per BLAST match (must have one
		sublist per target with the highest-scoring match).
	bsr_threshold : float
		BLAST Score Ratio (BSR) value to select matches. Matches
		will be kept if the computed BSR is equal or greater than
		this value.
	query_scores :  dict
		Dictionary with loci representative sequence identifiers
		as values and a tuple with sequence length and the raw
		score for the self-alignment as value.

	Returns
	-------
	match_info : dict
		Dictionary with the distinct target sequence identifiers
		as keys and a tuple with the BSR value, target sequence
		length, query sequence length and query sequence identifier
		for the highest-scoring match for each target as values.
	"""
	match_info = {}
	for r in blast_results:
		query_id = r[0]
		target_id = r[4]
		raw_score = float(r[6])
		# Compute BSR
		# Might fail if it is not possible to get the query self-score
		try:
			bsr = cf.compute_bsr(raw_score, query_scores[query_id][1])
		except Exception as e:
			logger.warning(f"Could not get the self-score for the representative allele {query_id}", e)
			continue
		# Only keep matches above BSR threshold
		if bsr >= bsr_threshold:
			# BLAST has 1-based positions
			qstart = (int(r[1])-1)*3  # Subtract 3 to exclude start position
			qend = (int(r[2])*3)+3  # Add 3 to count stop codon
			target_length = (int(r[5])*3)+3
			query_length = query_scores[query_id][0]

			match_info[target_id] = (bsr, qstart, qend,
									 target_length, query_length, query_id)

	return match_info


def expand_matches(match_info, pfasta_index, dfasta_index, dhashtable,
				   phashtable, inv_map, close_to_tip):
	"""Expand distinct matches to create matches for all matched inputs.

	Parameters
	----------
	match_info : dict
		Dictionary with the distinct target sequence identifiers
		as keys and a tuple with the BSR value, target sequence
		length, query sequence length and query sequence identifier
		for the highest-scoring match for each target as values.
	pfasta_index : Bio.File._IndexedSeqFileDict
		Fasta file index created with BioPython. Index for the
		distinct protein sequences.
	dfasta_index : Bio.File._IndexedSeqFileDict
		Fasta file index created with BioPython. Index for the
		distinct DNA coding sequences.
	dhashtable : dict
		Dictionary with SHA-256 hashes for distinct DNA
		sequences extracted from the inputs and lists of
		genome integer identifiers enconded with the
		polyline algorithm as values.
	phashtable : dict
		Dictionary with SHA-256 hashes for distinct protein
		sequences extracted from the inputs and lists of
		sequence identifiers enconded with the polyline
		algorithm as values.
	inv_map : dict
		Dictionary with input integer identifiers as keys
		and input string identifiers as values.
	close_to_tip : dict
		Dictionary with input identifiers as keys and dictionaries with
		the SHA-256 hashes of the CDSs that are close to contig tips as
		keys and tuples with the CDS coordinates as values.

	Returns
	-------
	input_matches : dict
		Dictionary with input integer identifiers as keys
		and tuples with information about matches identified
		in the inputs as values.
	"""
	input_matches = {}
	# Expand each distinct protid match into the distinct CDS matches
	for target_id in match_info:
		# Get distinct protein sequence and expand into distinct CDS seqids
		target_protein = str(pfasta_index.get(target_id).seq)
		target_phash = im.hash_sequence(target_protein)
		target_seqids = im.decompress_string_list(phashtable[target_phash])
		# Associate match data to each genome that contains one of the distinct CDSs
		for seqid in target_seqids:
			target_cds = str(dfasta_index.get(seqid).seq)
			target_dhash = im.hash_sequence(target_cds)
			# Get ids for all genomes with same CDS as representative
			target_inputs = im.polyline_decoding(dhashtable[target_dhash][1])
			for i in target_inputs:
				# There will be no data about CDSs close to contig tips if input FASTA contain CDSs
				genome_coordinates = close_to_tip.get(inv_map[i], {}).get(target_dhash, [()])[0]
				input_matches.setdefault(i, []).append((target_id, target_phash,
														target_dhash, *match_info[target_id],
														genome_coordinates))

	return input_matches


def identify_paralogous(repeated, output_directory):
	"""Identifiy paralogous loci based on CDSs that matched multiple loci.

	Parameters
	----------
	repeated : dict
		Dictionary with hashes for the CDSs that matched multiple loci
		as keys and a list with information about the genome of origin
		and matched loci as values.
	output_directory : str
		Path to the output directory where the file with
		the list of paralogus loci will be created.

	Returns
	-------
	The total number of paralogous loci detected.
	The path to the file that contains the list of paralogous loci.
	The path to the file that contains paralogous matches per input.
	"""
	paralogous_data = {}
	paralogous_counts = {}
	for value in repeated.values():
		for p in value:
			# CDS identifier as key
			paralogous_data.setdefault(p[2], {})
			# Genome identifier and locus identifier
			paralogous_data[p[2]].setdefault(p[0], []).append(p[1])
			paralogous_counts.setdefault(p[1], []).append(1)

	# Write paralogous loci counts
	paralogous_counts_lines = [im.join_list(ct.PARALOGOUS_COUNTS_HEADER, "\t")]
	paralogous_counts_lines.extend(['{0}\t{1}'.format(k, sum(v))
									for k, v in paralogous_counts.items()])
	paralogous_counts_outfile = fo.join_paths(output_directory,
											  [gct.PARALOGOUS_COUNTS_BASENAME])
	fo.write_lines(paralogous_counts_lines, paralogous_counts_outfile)

	# Write groups of paralogous loci per input
	paralogous_lines = [im.join_list(ct.PARALOGOUS_TABLE_HEADER, "\t")]
	for cds, g in paralogous_data.items():
		paralogous_lines.extend(['{0}\t{1}\t{2}'.format(k, '|'.join(v), cds)
								 for k, v in g.items()])

	paralogous_loci_outfile = fo.join_paths(output_directory,
											[gct.PARALOGOUS_TABLE_BASENAME])
	fo.write_lines(paralogous_lines, paralogous_loci_outfile)

	return [len(paralogous_counts), paralogous_counts_outfile, paralogous_loci_outfile]


def classify_inexact_matches(locus, genomes_matches, inv_map,
							 locus_results_file, locus_mode, temp_directory,
							 size_threshold, blast_score_ratio, output_directory,
							 cds_input):
	"""Classify inexact matches to a locus.

	Parameters
	----------
	locus : str
		Locus identifier.
	genomes_matches : str
		Path to file with data about matches found in the inputs.
	inv_map : dict
		Dictionary with input integer identifiers as keys and
		input string identifiers as values.
	locus_results_file : str
		Path to file with classification results for the locus.
	locus_mode : list
		List where wthe first element is the locus allele size mode
		and the second element is a list with the length values for
		all alleles.
	temp_directory : str
		Path to the directory where temporary files will be stored.
	size_threshold : float or None
		Sequence size variation threshold.
	blast_score_ratio : float
		BLAST Score Ratio value.
	output_directory : str
		Path to the directory where the files with information for
		each locus will be saved to.
	cds_input : bool
		True if the input files contained CDSs, False if they contained
		contigs.

	Returns
	-------
	locus_info_file : str
		Path to pickle file with the data about the classification
		of inexact matches (contains dictionary with locus identifier
		as key and a list with the path to the pickle file with the
		locus classifications, locus allele size mode, sequence
		identifiers of the distinct sequences that were classified
		and a list with data about representative candidates as value).
	"""
	# Import locus classification data to update
	locus_results = fo.pickle_loader(locus_results_file)

	# Import locus match data to classify
	genomes_matches = fo.pickle_loader(genomes_matches)

	# Initialize lists to store hashes of CDSs that have been classified
	seen_dna = {}
	seen_prot = set()
	# Initialize list to store sequence identifiers that have been classified
	# and that should be excluded from next steps
	excluded = []
	representative_candidates = []
	for genome, matches in genomes_matches.items():
		for match in matches:
			# Get sequence identifier for the distinct protid that matched
			target_seqid = match[0]
			# Get allele identifier for the schema or novel representative
			rep_alleleid = match[8]
			# The representative identifier can be the integer ID associated to
			# the allele if it is in the schema or the full CDS identifier if the
			# representative allele was selected in a previous iteration and is
			# not in the schema
			# Representative is in the schema and has allele identifier
			try:
				# Split to get allele identifier
				# Need to replace '*' for novel alleles added to schemas from Chewie-NS
				int(rep_alleleid.replace('*', '').split('_')[-1])
				rep_alleleid = rep_alleleid.split('_')[-1]
			# Representative allele was selected in a previous iteration and is not in the schema
			except Exception as e:
				pass

			# Get hash of the CDS DNA sequence
			target_dna_hash = match[2]
			# Get hash of the translated CDS sequence
			target_prot_hash = match[1]
			# Get the BSR value
			bsr = match[3]

			# CDS DNA sequence was identified in one of the previous inputs
			# This might change classification to NIPH if the input
			# already had a classification for the current locus
			if target_dna_hash in seen_dna:
				locus_results = update_classification(genome, locus_results,
													  (seen_dna[target_dna_hash], target_seqid,
													   target_dna_hash, 'EXC', 1.0))
				continue

			# Translated CDS matches other translated CDS that was classified
			if target_prot_hash in seen_prot:
				locus_results = update_classification(genome, locus_results,
													  (rep_alleleid, target_seqid,
													   target_dna_hash, 'INF', 1.0))
				# Add DNA hash to classify the next match as EXC
				seen_dna[target_dna_hash] = target_seqid
				continue

			if cds_input is False and len(match[-1]) > 0:
				# Get representative length
				representative_length = match[7]
				# Get target left and right positions that aligned
				representative_leftmost_pos = match[4]
				representative_rightmost_pos = match[5]
				# Cannot be a PLOT3/PLOT5/LOTSC if representative fully aligns
				if representative_leftmost_pos > 0 or representative_rightmost_pos < representative_length:
					# Determine if it is PLOT3, PLOT5 or LOTSC
					relative_pos = contig_position_classification(representative_length,
																  representative_leftmost_pos,
																  representative_rightmost_pos,
																  *match[-1])

					if relative_pos is not None:
						locus_results = update_classification(genome, locus_results,
																(rep_alleleid, target_seqid,
																target_dna_hash, relative_pos, bsr))
						# Exclude CDSs classified as PLOT3/5
						excluded.append(target_seqid)
						continue

			target_dna_len = match[6]
			# Check if ASM or ALM
			relative_size = allele_size_classification(target_dna_len, locus_mode, size_threshold)
			if relative_size is not None:
				locus_results = update_classification(genome, locus_results,
													  (rep_alleleid, target_seqid,
													   target_dna_hash, relative_size, bsr))
				# Exclude CDSs classified as ASM/ALM
				excluded.append(target_seqid)
				continue

			# Add INF
			# This will turn into NIPH if there are multiple hits for the same input
			locus_results = update_classification(genome, locus_results,
												  (rep_alleleid, target_seqid,
												   target_dna_hash, 'INF', bsr))

			seen_dna[target_dna_hash] = target_seqid
			excluded.append(target_seqid)
			seen_prot.add(target_prot_hash)

		# Update locus mode value if classification for genome is INF
		if genome in locus_results and locus_results[genome][0] == 'INF':
			# Append length of inferred allele to list with allele sizes
			locus_mode[1].append(target_dna_len)
			# Compute mode
			locus_mode[0] = sm.determine_mode(locus_mode[1])[0]
			# Only add as representative candidate if classification is not NIPH
			inf_bsr = locus_results[genome][1][4]
			if inf_bsr >= blast_score_ratio and inf_bsr < blast_score_ratio+0.1:
				representative_candidates.append((genome, target_seqid,
												  match[8], target_dna_hash))

	# Save updated results
	fo.pickle_dumper(locus_results, locus_results_file)

	# Save info about updated mode, excluded ids and representative candidates
	locus_info = {locus: [locus_results_file, locus_mode,
						  excluded, representative_candidates]}
	locus_info_file = fo.join_paths(output_directory, ['{0}_classification_info'.format(locus)])
	fo.pickle_dumper(locus_info, locus_info_file)

	return locus_info_file


def create_missing_fasta(class_files, fasta_file, input_map, dna_hashtable,
						 output_directory, classification_labels, cds_input,
						 loci_finder):
	"""Create Fasta file with sequences for missing data classes.

	Parameters
	----------
	class_files : dict
		Dictionary with paths to loci files as keys and paths to
		pickled files with classification results as values.
	fasta_file : str
		Path to Fasta file with the distinct CDS extracted from
		the input genomes.
	input_map : dict
		Dictionary with the mapping between the input integer
		identifiers and input string identifiers.
	dna_hashtable : dict
		Dictionary with hashes of the distinct CDS extracted from
		input genomes as keys and lists containing the integer
		identifiers for te inputs that contained the CDS encoded
		with the polyline algorithm.
	output_directory : str
		Path to the output directory where the Fasta file will
		be saved to.
	classification_labels : list
		List with the class labels attributed by chewBBACA.
	cds_input : bool
		False if there are files with CDS coordinates, True otherwise.
	loci_finder : re.Pattern
		Regular expression object to search for loci identifiers
		in paths and filenames.

	Returns
	-------
	output_fasta_file : str
		Path to the output FASTA file.
	output_tsv_file : str
		Path to the output TSV file.
	"""
	invalid_cases = classification_labels[2:-1]

	# Index FASTA file to get CDSs
	dna_index = fao.index_fasta(fasta_file)

	# Define path to output FASTA file
	output_fasta_file = fo.join_paths(output_directory, [gct.MISSING_FASTA_BASENAME])

	# Define path to output TSV file
	output_tsv_file = fo.join_paths(output_directory, [gct.MISSING_TSV_BASENAME])
	# Write header line
	fo.write_lines([ct.MISSING_TSV_HEADER], output_tsv_file, write_mode='a')

	# Add integer index to FASTA header and first TSV column
	index = 1
	# Get hash if coordinates are available, seqid otherwise
	id_index = 2 if cds_input is False else 1
	for locus, file in class_files.items():
		locus_lines = []
		locus_records = []
		locus_id = loci_finder.search(locus).group()
		locus_classifications = fo.pickle_loader(file)
		# Get data for genomes that do not have EXC or INF classifications
		# it will not get invalid classes if a genome is classified as EXC|INF
		for gid, v in locus_classifications.items():
			genome_id = input_map[gid]
			if v[0] in invalid_cases:
				matches = [[e[id_index], e[3]] for e in v[1:]]
				for match in matches:
					# Get hash or seqid depending on input type
					match_id = match[0]
					match_classification = match[1]
					# Get seqid of the representative CDS
					if id_index == 2:
						match_id = dna_hashtable[match_id][0]

					sequence_header = (f'{index}|{genome_id}|{locus_id}&{v[0]}|{match_id}&{match_classification}')
					sequence = str(dna_index[match_id].seq)
					record = fao.fasta_str_record(gct.FASTA_RECORD_TEMPLATE, [sequence_header, sequence])
					locus_records.append(record)
					locus_lines.append(f'{index}\t{genome_id}\t{locus_id}\t{v[0]}\t{match_id}\t{match_classification}')
					index += 1

		if len(locus_records) > 0:
			fo.write_lines(locus_records, output_fasta_file, write_mode='a')
			fo.write_lines(locus_lines, output_tsv_file, write_mode='a')

	return [output_fasta_file, output_tsv_file]


def select_representatives(representative_candidates, locus, fasta_file,
						   iteration, output_directory, blastp_path,
						   blast_db, blast_score_ratio, threads,
						   blastdb_aliastool_path):
	"""Select new representative alleles for a locus.

	Parameters
	----------
	representative_candidates : dict
		Dictionary with sequence identifiers as keys and sequence
		hashes as values.
	locus : str
		Locus identifier.
	fasta_file : path
		Path to Fasta file that contains the translated sequences
		of the representative candidates.
	iteration : int
		Iteration number to add to generated files.
	output_directory : str
		Path to the output directory.
	blastp_path : str
		Path to the BLASTp executable.
	blast_db : str
		Path to the BLAST database.
	blast_score_ratio : float
		BLAST Score Ratio value.
	threads : int
		Number of threads passed to BLAST.
	blastdb_aliastool_path : str or None
		Path to the `blastdb_aliastool` executable used to convert
		the list of seqids to binary format.

	Returns
	-------
	locus : str
		Locus identifier.
	selected : list
		List that contains one tuple per selected candidate (tuples
		contain the sequence identifier and the sequence hash for
		each new representative).
	"""
	# Create file with candidate seqids
	ids_file = fo.join_paths(output_directory,
							 ['{0}_candidates_ids_{1}.fasta'.format(locus, iteration)])
	fo.write_lines(list(representative_candidates.keys()), ids_file)
	# Convert to binary format if BLAST>=2.10
	binary_file = f'{ids_file}.bin'
	blastp_std = bw.run_blastdb_aliastool(blastdb_aliastool_path,
											ids_file,
											binary_file)
	ids_file = binary_file

	# BLASTp to compare all candidates
	blast_output = fo.join_paths(output_directory,
								 ['{0}_candidates_{1}_blastout.tsv'.format(locus, iteration)])
	# Define -max_target_seqs to reduce execution time
	# Defining a value such as 100 or 500, which is the default, may fail if the number of possible alignments exceeds that value
	# Setting it to the square of the number of representative candidates should match the theoretical limit based on the arguments passed to BLAST
	# However, runtime can also increase a lot when processing some datasets
	max_targets_value = len(representative_candidates) ** 2
	# Set 100 as default if max_target_value is small
	# This also helps avoid BLAST warning related to 5 or more matches
	max_targets_value = max_targets_value if max_targets_value > 100 else 100
	blastp_std = bw.run_blast(blastp_path, blast_db, fasta_file,
							  blast_output, threads=threads,
							  ids_file=ids_file, max_targets=max_targets_value)

	blast_results = fo.read_tabular(blast_output)
	# Get self-score for all candidates
	# This may fail if the self-alignment is missing (see comment above about -max_target_seqs)
	candidates_self_scores = {line[0]: ((int(line[3])*3)+3, float(line[6]))
							  for line in blast_results if line[0] == line[4]}
	# Select results between different candidates
	blast_results = [line for line in blast_results if line[0] != line[4]]

	# Compute BSR
	for line in blast_results:
		line.append(cf.compute_bsr(float(line[6]), candidates_self_scores[line[0]][1]))
	# Sort by sequence length to process longest candidates first
	blast_results = sorted(blast_results, key=lambda x: int(x[3]))

	excluded_candidates = set()
	for r in blast_results:
		if r[7] >= blast_score_ratio+0.1 and r[0] not in excluded_candidates:
			excluded_candidates.add(r[4])

	selected_candidates = set(representative_candidates.keys()) - excluded_candidates

	selected = [(seqid, representative_candidates[seqid]) for seqid in selected_candidates]

	return [locus, selected]


def count_invalid(input_ids, invalid_seqids, cds_index, distinct_htable):
	"""Count the number of invalid CDSs per input.

	Parameters
	----------
	input_ids : list
		Dicionaries with input unique identifiers mapped to
		input integer identifiers and vice versa.
	invalid_seqids : list
		List of seqids for the invalid CDSs.
	cds_index : Bio.File._IndexedSeqFileDict
		Biopython index for the Fasta file that contains the
		CDSs.
	distinct_htable : dict
		Dictionary with SHA-256 hashes for distinct DNA sequences
		extracted from the inputs and lists of genome integer
		identifiers enconded with the polyline algorithm as values.
	"""
	# Count number of invalid CDSs per input
	invalid_counts = {k: 0 for k in input_ids[0]}
	for seqid in invalid_seqids:
		current_seq = str(cds_index.get(seqid).seq)
		seq_hash = im.hash_sequence(current_seq)
		# Get list of inputs that contain CDS
		genome_list = im.polyline_decoding(distinct_htable[seq_hash][1])[1:]
		# Increment count for all inputs that contain the CDS
		for gid in genome_list:
			invalid_counts[input_ids[1][gid]] += 1

	return invalid_counts


def merge_blast_results(blast_outfiles, output_directory, loci_finder):
	"""Concatenate BLAST output files based on locus identifier.

	Parameters
	----------
	blast_outfiles : list
		List with paths to BLAST output files. Paths must contain
		the locus identifier.
	output_directory : str
		Path to the output directory.
	loci_finder : re.Pattern
		Regular expression object to search for loci identifiers
		in paths and filenames.

	Returns
	-------
	concatenated_files : list
		List with paths to the concatenated files.
	"""
	# Group BLAST results by locus
	loci_files = {}
	for file in blast_outfiles:
		# Filenames include allele identifier
		locus_id = loci_finder.search(file).group()
		loci_files.setdefault(locus_id, []).append(file)

	# Concatenate files with results for the same locus
	concatenated_files = []
	for locus, files in loci_files.items():
		outfile = fo.join_paths(output_directory, [f'{locus}_concatenated_blastout.tsv'])
		fo.concatenate_files(files, outfile)
		concatenated_files.append(outfile)
		
	return concatenated_files


def tsv_sqlite_db(tsv_file, database_path, table_name, index_columns=None):
	"""Build SQLite3 database from a TSV file.

	Parameters
	----------
	tsv_file : str
		Path to the TSV file used to build the database.
	database_path : str
		Path to the database file to create.
	table_name : str
		Name for the database table created to store the TSV data.
	index_columns : list
		List with the column/table headers to build index for to speedup queries.

	Returns
	-------
	database_path : str
		Path to the database file created.
	"""
	# Use context manager to avoid needing manual commit() and close()
	with sqlite3.connect(database_path) as conn:
		# Convert TSV data to indexed SQLite DB in chunks to avoid memory overload
		# Define chunksize
		chunksize = 100_000

		# Read TSV in chunks
		for i, chunk in enumerate(pd.read_csv(tsv_file, sep="\t", chunksize=chunksize)):
			chunk.to_sql(table_name, conn, if_exists="append" if i > 0 else "replace", index=False)

		# Build index based on specified columns
		if index_columns:
			cursor = conn.cursor()

			index_query = f'CREATE INDEX IF NOT EXISTS idx_tsv ON {table_name}({", ".join(index_columns)});'
			cursor.execute(index_query)

	return database_path


def fetch_sqldb_data(database_path, value_pairs, index_columns):
	"""Query SQLite3 database created from a TSV file to retrieve data.

	Parameters
	----------
	database_path : str
		Path to the SQLite3 database file.
	value_pairs : list
		List of tuples with the value pairs to search for.
	index_columns : list
		List with the column/table headers the value pairs correspond to.

	Returns
	-------
	matching_rows : list
		List of tuples for all matching rows.
	"""
	with sqlite3.connect(database_path) as conn:
		# Create placeholders to add to query string
		placeholders = ", ".join(["(?, ?)"] * len(value_pairs))
		sql_query = f'SELECT * FROM coordinates WHERE ({", ".join(index_columns)}) IN ({placeholders})'
		# Only add the values for the index columns, do not additional values if the value pairs have more data
		flat_params = [item for pair in value_pairs for item in pair[:len(index_columns)]]

		# Get matchign rows
		cursor = conn.cursor()
		cursor.execute(sql_query, flat_params)
		matching_rows = cursor.fetchall()

	return matching_rows


def allele_calling(config, loci_to_call, temp_directory, loci_finder):
	"""Perform allele calling for a set of inputs.

	Parameters
	----------
	fasta_files : list
		List with the full paths to the input FASTA files, one per
		strain.
	schema_directory : str
		Path to the schema directory.
	temp_directory : str
		Path to the temporary directory in which the intermediate files
		are created.
	loci_modes : dict
		Dictionary with the allele size mode for each locus.
	loci_files : dict
		Dictionary with the paths to the loci FASTA files as keys and
		the loci integer identifiers as values.
	config : dict
		Dictionary with the config values that will be used to perform
		allele calling.
	pre_computed_dir : str
		Path to the the directory that contains the files with the
		pre-computed hash tables.
	loci_finder : re.Pattern
		Regular expression object to search for loci identifiers
		in paths and filenames.

	Returns
	-------
	template_dict : dict
		Dictionary used to store data and paths to files with results
		(paths to files with the classification results, dictionary with
		the mapping between input identifiers and unique integer identifiers,
		paths to files with the CDS coordinates for each input, path to a
		FASTA file with all distinct DNA sequences, path to a FASTA file
		with all distinct protein sequences, a hash table with the mapping
		between the SHA256 hash for each distinct CDS extracted from the
		input genomes and the list of input genomes that contain each CDS,
		a hash table with the mapping between the SHA256 hash for each
		translated distinct CDS and the distinct DNA CDSs that code for each
		protein, list with the paths to input files for which it was not
		possible to predict CDSs with Pyrodigal, path to a file with the list
		of invalid CDSs, list with the sequence identifiers of the distinct
		CDSs that were not classified, dictionary with the mapping between the
		sequence identifiers of the representative alleles and their
		self-alignment BLASTp raw score, dictionary with information about
		new representatives for each locus).
	"""
	# Get dictionary template to store variables to return
	template_dict = ct.ALLELECALL_DICT

	# Map input file paths to file basename without extension and MD5 file hash
	input_file_ids = [(file, fo.file_basename(file, False)) for file in config.input_path]

	# Inputs are genome assemblies
	if config.cds_input is False:
		# Run Pyrodigal to determine CDSs for all input genomes
		# Gene prediction step
		logger.info(f"Calling the PredictGenes module to predict genes for {len(config.input_path)} inputs...")
		pyrodigal_results = predict_genes.main(config)

		# Dictionary with info about inputs for which gene prediction failed
		# Total number of CDSs identified in the inputs
		# Paths to FASTA files with the extracted CDSs
		# Paths to files with the coordinates of the CDSs extracted for each input
		# Total number of CDSs identified per input
		# Dictionary with info about the CDSs closer to contig tips per input
		failed, _, cds_fastas, cds_coordinates, _, cds_counts, close_to_tip = pyrodigal_results

		if len(failed) > 0:
			logger.warning(f"Failed to predict CDSs for {len(failed)} inputs.")
			logger.warning("Make sure that Pyrodigal runs in meta mode if any input file has less than 100kbp.")
		if len(cds_fastas) == 0:
			logger.warning(f"{gct.PREDICTGENES_NO_PREDICTIONS}")
			raise gval.InputsNoPredictions
	# Inputs are FASTA files with the predicted CDSs
	else:
		if not config.no_cds_renaming:
			# Rename the CDSs in each file based on the input unique identifiers
			logger.info(f"Renaming CDSs for {len(input_file_ids)} input files...")
			# Create a temporary directory to store renamed CDSs
			renamed_dir = fo.join_paths(config.output_directory, ["renamed_genes"])
			fo.create_directory(renamed_dir)
			renaming_inputs = []
			cds_fastas = []
			for file in input_file_ids:
				output_file = fo.join_paths(renamed_dir, [f'{file[1]}.fasta'])
				# Use the basename of each input file as unique identifier
				cds_prefix = f'{file[1]}_'
				renaming_inputs.append([file[0], output_file, 1, 50000,
										cds_prefix, False, False, fao.integer_headers])
				cds_fastas.append(output_file)

			# Rename CDSs in files
			renaming_results = mo.map_async_parallelizer(renaming_inputs,
														 mo.function_helper,
														 config.cpu_cores)
		else:
			logger.info(f"User provided `--no-cds-renaming`. Will not rename CDS identifiers in input files. "
				  		"The process may not complete successfully if the CDS identifiers do not conform to the "
				  		"format used by chewBBACA.")

			cds_fastas = [file[0] for file in input_file_ids]

			# Try to get the TSV file with the CDS coordinates if the CDS sets were created by the PredictGenes module
			input_files_parent_dir = input_file_ids[0][0].rsplit("/", 2)[0]
			coordinates_file = fo.join_paths(input_files_parent_dir, [gct.GENE_COORDINATES_BASENAME])
			if os.path.isfile(coordinates_file):
				logger.info(f"Found a TSV file with CDS coordinate data in {coordinates_file}. Copying it to the output directory.")
				# Copy file with CDS coordinates to output directory
				destination = fo.join_paths(os.path.dirname(temp_directory), [gct.GENE_COORDINATES_BASENAME])
				fo.copy_file(coordinates_file, destination)
				cds_coordinates = destination
			# Cannot find file with CDS coordinates
			else:
				cds_coordinates = None

			# Try to get the TSV file with assembly statistics if the CDS sets were created by the PredictGenes module 
			assembly_stats_file = fo.join_paths(input_files_parent_dir, [gct.ASSEMBLY_STATS_BASENAME])
			if os.path.isfile(assembly_stats_file):
				logger.info(f"Found a TSV file with assembly statistics in {assembly_stats_file}. Copying it to the output directory.")
				destination = fo.join_paths(os.path.dirname(temp_directory), [gct.ASSEMBLY_STATS_BASENAME])
				fo.copy_file(assembly_stats_file, destination)

		# No inputs failed gene prediction
		failed = []
		close_to_tip = {}
		# Need to count the number of CDSs in each input file to get total
		cds_counts = {fo.file_basename(f, False): fao.count_sequences(f) for f in cds_fastas}

	total_cdss = sum(cds_counts.values())
	logger.info(f"Total number of CDSs identified from all input files: {total_cdss}")

	if len(failed) > 0:
		# Exclude inputs that failed gene prediction
		input_file_ids = [file for file in input_file_ids if file[0] not in failed]
		# Write Pyrodigal stderr for inputs that failed gene prediction
		failed_lines = [f'{k}\t{v}' for k, v in failed.items()]
		failed_outfile = fo.join_paths(os.path.dirname(temp_directory), [gct.GENE_PREDICTION_FAILURES_BASENAME])
		fo.write_lines(failed_lines, failed_outfile)

	template_dict["cds_coordinates"] = cds_coordinates

	# Map input identifiers to integers
	# Use the mapped integers to refer to each input
	# This reduces memory usage compared to using string identifiers
	unique_to_int = im.integer_mapping([file[1] for file in input_file_ids])
	int_to_unique = im.invert_dictionary(unique_to_int)
	template_dict["int_to_unique"] = int_to_unique

	# Change to unique integer identifiers
	cds_counts = {unique_to_int[k]: v for k, v in cds_counts.items() if k in unique_to_int}
	template_dict["cds_counts"] = cds_counts

	# DNA deduplication
	logger.info("Identifying distinct dna sequences...")
	# Create directory to store files from pre-process steps
	dna_deduplication_dir = fo.join_paths(temp_directory, ["1_dna_deduplication"])
	fo.create_directory(dna_deduplication_dir)
	logger.info(f"Saving results of DNA deduplication to {dna_deduplication_dir}")
	# Deduplicate predicted CDSs
	distinct_dna_file = fo.join_paths(dna_deduplication_dir, ["distinct_dna.fasta"])
	distinct_dna_hashtable, duplicates_per_input = cf.deduplicate_predicted_genes(cds_fastas, distinct_dna_file, config.cpu_cores)
	logger.info(f"Identified {len(distinct_dna_hashtable)} distinct CDSs and excluded {total_cdss-len(distinct_dna_hashtable)} duplicated CDSs.")
	logger.info(f"FASTA file with the distinct CDS sequences saved to {distinct_dna_file}")
	# Save hash table with data about distinct CDSs to file
	distinct_dna_hashtable_file = fo.join_paths(dna_deduplication_dir, ["distinct_dna_hashtable"])
	fo.pickle_dumper(distinct_dna_hashtable, distinct_dna_hashtable_file)
	logger.info(f"Pickle file with the hash table containing the data for the distinct CDSs saved to {distinct_dna_hashtable_file}")

	template_dict["dna_fasta"] = distinct_dna_file
	template_dict["dna_hashtable"] = distinct_dna_hashtable

	# Get mapping between locus file path and locus identifier
	loci_basenames = im.mapping_function(config.loci_list[0][1], fo.file_basename, [False])

	# Create directory to store files with classification results
	classification_dir = fo.join_paths(temp_directory, ["classification_files"])
	fo.create_directory(classification_dir)
	# Create files with empty dict to store results per locus
	classification_files = {}
	for file in config.loci_list[0][1]:
		file_path = fo.join_paths(classification_dir, [f"{loci_basenames[file]}"])
		fo.pickle_dumper(dict(), file_path)
		classification_files[file] = file_path

	# CDS exact matching
	logger.info("Searching for exact matches at the DNA level...")
	allele_db = fo.join_paths(config.schema_directory, [gct.ALLELE_DB_BASENAME])
	total_matches, distinct_matches, matched_digests = cf.find_dna_exact_matches(
		allele_db,
		distinct_dna_hashtable,
		duplicates_per_input,
		im.invert_dictionary(loci_to_call),
		classification_files,
		config.cpu_cores)

	logger.info(f"Found {total_matches} exact matches ({distinct_matches} distinct schema alleles).")

	# Save list of seqids that matched
	# dna_exact_outdir = fo.join_paths(preprocess_dir, ["cds_exact_matching"])
	# fo.create_directory(dna_exact_outdir)
	# dna_exact_outfile = fo.join_paths(dna_exact_outdir, ["cds_exact_matches.txt"])
	# fo.write_lines(matched_seqids, dna_exact_outfile)

	# Get digests for unclassified sequences
	# Exclude digests that matched from set of hashtable digests
	unclassified_digests = set(distinct_dna_hashtable.keys()) - matched_digests

	logger.info(f"Unclassified CDSs: {len(unclassified_digests)}")

	# User only wants to determine exact matches or all sequences were classified
	if config.execution_mode == 1 or len(unclassified_digests) == 0:
		template_dict["classification_files"] = classification_files
		template_dict["protein_fasta"] = distinct_file
		template_dict["unclassified_ids"] = unclassified_digests
		template_dict["representatives"] = {}

		return template_dict

	# Index FASTA file with distinct DNA sequences
	dna_index_file = fao.index_fasta_ondisk(distinct_dna_file)
	# Create FASTA file with the remaining unclassified CDSs
	distinct_minus_dnaexact_file = fo.join_paths(dna_deduplication_dir, ["distinct_minus_dnaexact.fasta"])
	cf.subset_fasta(dna_index_file, distinct_minus_dnaexact_file, unclassified_digests, config.cpu_cores)

	# Distinct CDS translation
	logger.info(f"Translating {len(unclassified_digests)} distinct CDSs...")
	dna_translation_dir = fo.join_paths(temp_directory, ["2_dna_translation"])
	fo.create_directory(dna_translation_dir)
	logger.info(f"Saving results of DNA translation to {dna_translation_dir}")
	protein_file = fo.join_paths(dna_translation_dir, ["translated.fasta"])
	invalid_records, total_trecords, total_irecords = cf.translate_fasta(distinct_minus_dnaexact_file, protein_file, config.translation_table, config.minimum_length, config.cpu_cores, 8)
	logger.info(f"Saved {total_trecords} translated distinct CDSs to {protein_file}")
	logger.info(f"{total_irecords} distinct CDSs were excluded during translation.")

	# Create files with the list of excluded CDSs and number of excluded CDSs per input genome
	invalid_count = {}
	invalid_alleles = []
	for k, v in invalid_records.items():
		logger.info(f"{len(v)} had {k}.")
		invalid_seqids = [(distinct_dna_hashtable[binascii.unhexlify(i)][0]).decode() for i in v]
		for seqid in invalid_seqids:
			gid = seqid.split("|")[0]
			if gid in invalid_count:
				invalid_count[gid] += 1
			else:
				invalid_count[gid] = 0
			invalid_alleles.append(f"{seqid}: {k}")

	# Write file with the list of excluded CDSs
	invalid_alleles_file = fo.join_paths(config.output_directory, [gct.INVALID_CDS_BASENAME])
	invalid_alleles_outtext = im.join_list(invalid_alleles, "\n")
	fo.write_to_file(invalid_alleles_outtext, invalid_alleles_file, "w", "\n")
	logger.info(f"Wrote list of distinct CDSs excluded during translation to {invalid_alleles_file}")
	# Write file with the number of excluded CDSs per input genome
	invalid_gid_counts_file = fo.join_paths(config.output_directory, [gct.INVALID_GENOME_COUNTS_BASENAME])
	invalid_gid_counts_outlines = [f"{gid}\t{total}" for gid, total in invalid_count.items()]
	invalid_gid_counts_outtext = im.join_list(["\t".join(gct.INVALID_GENOME_COUNTS_HEADER)]+invalid_gid_counts_outlines, "\n")
	fo.write_to_file(invalid_gid_counts_outtext, invalid_gid_counts_file, "w", "\n")
	logger.info(f"Wrote TSV file with the number of excluded CDSs per input genome to {invalid_gid_counts_file}")

	# All sequences were excluded during translation
	if len(unclassified_digests) - total_irecords == 0:
		template_dict["classification_files"] = classification_files
		template_dict["protein_fasta"] = distinct_file
		template_dict["unclassified_ids"] = unclassified_digests
		template_dict["representatives"] = {}

		return template_dict

	# Protein deduplication
	logger.info("Identifying distinct proteins...")
	# Create directory to store files from protein deduplication
	protein_deduplication_dir = fo.join_paths(temp_directory, ["3_protein_deduplication"])
	fo.create_directory(protein_deduplication_dir)
	logger.info(f"Saving results of protein deduplication to {protein_deduplication_dir}")
	# Deduplicate translated CDSs
	distinct_protein_file = fo.join_paths(protein_deduplication_dir, ["distinct_proteins.fasta"])
	distinct_proteins_hashtable = cf.deduplicate_proteins(protein_file, distinct_protein_file, 16, config.cpu_cores, 8)
	logger.info(f"Identified {len(distinct_proteins_hashtable)} distinct proteins and excluded {len(unclassified_digests)-len(distinct_proteins_hashtable)} duplicated proteins.")
	logger.info(f"FASTA file with the distinct protein sequences saved to {distinct_protein_file}")
	distinct_proteins_hashtable_file = fo.join_paths(protein_deduplication_dir, ["distinct_proteins_hashtable"])
	fo.pickle_dumper(distinct_proteins_hashtable, distinct_proteins_hashtable_file)
	logger.info(f"Pickle file with the hash table containing the data for the distinct proteins saved to {distinct_proteins_hashtable_file}")

	template_dict["protein_hashtable"] = distinct_proteins_hashtable

	logger.info("Searching for exact matches at the protein level...")
	total_matches, distinct_matches, distinct_pmatches, matched_digests = cf.find_protein_exact_matches(
		allele_db,
		distinct_proteins_hashtable,
		distinct_dna_hashtable,
		duplicates_per_input,
		im.invert_dictionary(loci_to_call),
		classification_files,
		config.cpu_cores)

	logger.info(f"Found {total_matches} exact matches ({distinct_matches} distinct schema alleles and {distinct_pmatches} proteins).")

	# Get digests for unclassified proteins
	# Exclude digests that matched from set of hashtable digests
	unclassified_digests = set(distinct_proteins_hashtable.keys()) - matched_digests

	logger.info(f"Unclassified proteins: {len(unclassified_digests)}")

	# # Save list of seqids that matched
	# protein_exact_outdir = fo.join_paths(preprocess_dir, ["protein_exact_matching"])
	# fo.create_directory(protein_exact_outdir)
	# protein_exact_outfile = fo.join_paths(protein_exact_outdir, ["protein_exact_matches.txt"])
	# fo.write_lines(matched_seqids, protein_exact_outfile)

	# Index FASTA file with distinct protein sequences
	protein_index = fao.index_fasta_ondisk(distinct_protein_file)
	# Create FASTA file with the remaining unclassified proteins
	distinct_minus_proteinexact_file = fo.join_paths(protein_deduplication_dir, ["distinct_minus_proteinexact.fasta"])
	cf.subset_fasta(protein_index, distinct_minus_proteinexact_file, unclassified_digests, config.cpu_cores)

	# User only wanted DNA and Protein exact matches or all sequences were classified
	if config.execution_mode == 2 or len(unclassified_digests) == 0:
		template_dict["classification_files"] = classification_files
		template_dict["protein_fasta"] = distinct_minus_proteinexact_file
		template_dict["unclassified_ids"] = unclassified_digests
		template_dict["representatives"] = {}

		return template_dict

	# Determine self-score for representatives if file is missing
	self_score_file = fo.join_paths(config.schema_directory, ["short", "self_scores"])
	if os.path.isfile(self_score_file) is False:
		# Determine for all loci in the schema, not just the ones being called
		logger.info("Did not find a file with the self-score for the representative alleles. "
					"Determining BLASTp self-score for each representative...")
		# No need to assign more than 2 workers to translate the representative alleles
		self_score_file = cf.compute_self_scores(config.schema_directory, temp_directory, config.translation_table, 2)
		logger.info(f"Representative BLASTp self-scores stored in {self_score_file}")

	self_scores = fo.pickle_loader(self_score_file)

	# Create directory to store clustering data
	clustering_dir = fo.join_paths(temp_directory, ["4_clustering"])
	fo.create_directory(clustering_dir)

	# Translate schema representatives to create minimizer index
	logger.info("Translating schema representative alleles...")
	concat_reps = cf.translate_representatives(config.schema_directory, clustering_dir, config.translation_table, config.cpu_cores)

	# # Translated representative FASTA files mapped to loci basenames
	# # This should not return any paths as NoneType because all schema files should include only translatable alleles
	# repprot_to_locibase = {file[1]: fo.file_basename(file[1], False).split("_short")[0] for file in protein_files}
	# # Translated representative FASTA files for loci being called
	# repprot_fastas = [k for k, v in repprot_to_locibase.items() if v in loci_basenames.values()]

	# # Define BLASTp, makeblastdb and blastdb_aliastool paths
	# blastp_path = fo.join_paths(config.blast_path, [gct.BLASTP_ALIAS])
	# makeblastdb_path = fo.join_paths(config.blast_path, [gct.MAKEBLASTDB_ALIAS])
	# blastdb_aliastool_path = fo.join_paths(config.blast_path, [gct.BLASTDB_ALIASTOOL_ALIAS])

	# Create minimizer index for representatives
	logger.info("Creating minimizer index for representative alleles...")
	minimizer_index = cf.create_minimizer_index(concat_reps, config.validated_clustering_options.word_size, config.validated_clustering_options.window_size)
	logger.info(f"Created index with {len(minimizer_index)} distinct minimizers for {len(config.loci_list[0][0])} loci.")

	# Protein clustering
	# Do not need to sort proteins because the number of clusters and cluster representatives is already defined
	logger.info(f"Clustering {len(unclassified_digests)} distinct proteins...")
	logger.info(f"Saving clustering results to {clustering_dir}")

	# Do not need to import distinct protein sequences
	# Divide file into chunks and update a single object with cluster data
	logger.info("Clustering proteins...")
	clusters = cf.cluster_proteins(distinct_minus_proteinexact_file,
								   config.validated_clustering_options.word_size,
								   config.validated_clustering_options.window_size,
								   config.validated_clustering_options.clustering_similarity,
								   minimizer_index,
								   False,
								   1,
								   config.cpu_cores,
								   8)

	# Determine number of clustered sequences
	total_clustered = 0
	for k, v in clusters.items():
		total_clustered += len(v[1])

	logger.info(f"Clustered {total_clustered} proteins into {len(clusters)} clusters.")
	logger.info(f"{len(unclassified_digests)-total_clustered} distinct proteins were not added to any cluster.")

	# Save clusters to TSV file
	clusters_outfile = fo.join_paths(clustering_dir, ["clusters.tsv"])
	sc.write_clusters_tsv(clusters, clusters_outfile)

#################

	# Classify based on high similarity to cluster representatives
	logger.info("Classifying proteins highly similar to the cluster representative...")
	clusters, repfilter_excluded = cf.apply_repfilter(clusters, config.validated_clustering_options.representative_filter, config.cpu_cores, return_excluded=True)
	# Save clusters to TSV file
	repfiltered_clusters_outfile = fo.join_paths(clustering_dir, ["repfiltered_clusters.tsv"])
	sc.write_clusters_tsv(clusters, repfiltered_clusters_outfile)

	# Merge excluded for same locus representatives
	merged_excluded = {}
	for k, v in repfilter_excluded.items():
		locus_id, allele_id = k.split(b"_", 1)
		replen = self_scores[k][1]
		# Store seqid, score, seqlen, repid, and replen
		# Use trailing comma instead of tuple() to avoid converting b"1" to 49, etc
		matches = [m+(allele_id, replen,) for m in v]
		merged_excluded.setdefault(locus_id, []).extend(matches)

	# Sort hits per locus by order of decreasing score
	for k, v in merged_excluded.items():
		merged_excluded[k] = sorted(v, key=lambda x: x[1], reverse=True)

	# Select matches with highest score for each target
	for k, v in merged_excluded.items():
		# Select each target's best match per locus
		seen = set()
		best_matches = []
		# Only get the best raw score for each target
		# Matches must be sorted by order of decreasing score
		for m in v:
			if m[0] not in seen:
				best_matches.append(m)

		merged_excluded[k] = best_matches

	print(merged_excluded, len(merged_excluded))
	sys.exit()

	### For each locus, expand each match by linking the protein hash to the DNA hashes
	### and the lists of genome IDs for the CDSs that code for the protein
	### Iterate over each genome ID to assign classifications




#################

#### Need to exclude seqids classified by clustering from unclassified_digests

	# Create a FASTA file with the remaining sequences in the clusters
	logger.info("Creating a FASTA file with the remaining sequences in the clusters...")
	clusters_outfasta = fo.join_paths(clustering_dir, ["filtered_clusters.fasta"])
	cf.save_cluster_sequences(clusters, index_file, clusters_outfasta)
	logger.info(f"Saved clustered sequences to {clusters_outfasta}")

	# Create DIAMOND database
	diamond_db = fo.join_paths(clustering_dir, ["distinct_prots_db"])
	bw.make_diamond_db(distinct_prots, diamond_db)

#################
	
	
	# # Concatenate distinct proteins and translated representatives
	# distinct_prots = fo.join_paths(clustering_dir, ["distinct_proteins_plus_representatives.fasta"])
	# fo.concatenate_files([distinct_protein_file, concat_reps], distinct_prots)
	# # Index file
	# distinct_prots_index = fao.index_fasta_ondisk(distinct_prots)



	# BLASTp if there are clusters with n>1
	# excluded = []
	# if len(clusters) > 0:

		# # Concatenate files based on locus identifier included in file paths
		# blast_merged_dir = fo.join_paths(blast_results_dir, ["concatenated"])
		# fo.create_directory(blast_merged_dir)
		# concatenated_files = merge_blast_results(blast_files, blast_merged_dir, loci_finder)

		# Select best hit per target, filter based on BSR, expand matches
		# and get relevant data for classification
		# loci_results = {}
		# blast_matches_dir = fo.join_paths(clustering_dir, ["match_data"])
		# fo.create_directory(blast_matches_dir)
		# for file in concatenated_files:
		# 	locus_id = fo.file_basename(file).split("_concatenated")[0]
		# 	# Get best match per target
		# 	# Convert back to original seqids using id_mapping
		# 	best_matches = select_highest_scores(file, id_mapping)
		# 	best_matches = list(best_matches.values())
			# Exclude results in the BSR+0.1 threshold
			# to process representative candidates in later stage
			# match_info = process_blast_results(best_matches, config.blast_score_ratio+0.1, self_scores)
			# Expand distinct protein matches to all inputs
			# that contain a CDS that encodes the protein
			locus_results = expand_matches(match_info, distinct_prots_index, dna_index,
										   dna_distinct_htable, distinct_pseqids, int_to_unique,
										   close_to_tip)

			if len(locus_results) > 0:
				# Save results to file
				locus_file = fo.join_paths(blast_matches_dir, ["{locus_id}_matches"])
				fo.pickle_dumper(locus_results, locus_file)
				loci_results[locus_id] = locus_file

		# Classify matches
		if len(loci_results) > 0:
			logger.info("Classifying high-scoring matches...")
			classification_inputs = []
			blast_clusters_results_dir = fo.join_paths(clustering_dir, ["classification_data"])
			fo.create_directory(blast_clusters_results_dir)
			for locus, file in loci_results.items():
				# Get locus length mode
				locus_mode = loci_modes[locus]
				# Import file with locus classifications
				locus_results_file = fo.join_paths(classification_dir, [f"{locus}_results"])
				# Create input lists
				classification_inputs.append([locus, file,
											  int_to_unique,
											  locus_results_file, locus_mode,
											  temp_directory,
											  config.size_threshold,
											  config.blast_score_ratio,
											  blast_clusters_results_dir,
											  config.cds_input,
											  classify_inexact_matches])

			# Classify, parallelized per locus
			class_results = mo.map_async_parallelizer(classification_inputs,
													  mo.function_helper,
													  config.cpu_cores)

			# Update loci mode values and exclude sequences that were classified
			for r in class_results:
				current_results = fo.pickle_loader(r)
				for locus, v in current_results.items():
					loci_modes[locus] = v[1]
					excluded.extend(v[2])

			# May have repeated elements due to same CDS matching different loci
			excluded = set(excluded)

		logger.info(f"Classified {len(excluded)} distinct proteins.")

	# Get seqids of remaining unclassified sequences
	unclassified_seqids = list(set(unclassified_seqids)-set(excluded))
	logger.info(f"Unclassified proteins: {len(unclassified_seqids)}")

	# User only wanted exact matches and clustering or all sequences were classified
	if config.execution_mode == 3 or len(unclassified_seqids) == 0:
		template_dict["classification_files"] = classification_files
		template_dict["protein_fasta"] = distinct_prots
		template_dict["unclassified_ids"] = unclassified_seqids
		template_dict["representatives"] = {}

		return template_dict

	logger.info("Aligning representative alleles against unclassified proteins...")

	# Create directory to store data for each iteration
	iterative_rep_dir = fo.join_paths(temp_directory, ["5_representative_determination"])
	fo.create_directory(iterative_rep_dir)

	remaining_seqs_file = fo.join_paths(iterative_rep_dir, ["unclassified_proteins.fasta"])
	# Create Fasta with unclassified sequences
	fao.get_sequences_by_id(distinct_prots_index, unclassified_seqids, remaining_seqs_file, limit=50000)

	# Shorten sequence IDs to avoid issues with long identifiers when creating BLAST DBs
	lcl_remaining_seqs = fo.join_paths(iterative_rep_dir, ["unclassified_proteins_LCL.fasta"])
	# Use 'lcl|SEQ' to tell BLAST that these are local sequences and should not be modified
	_ = fao.integer_headers(remaining_seqs_file, lcl_remaining_seqs, start=1, limit=50000, prefix=gct.BLASTDB_LCL_PREFIX, id_map=True)
	# Create BLAST database
	blast_db_dir = fo.join_paths(iterative_rep_dir, ["BLASTp_db"])
	fo.create_directory(blast_db_dir)
	blast_db = fo.join_paths(blast_db_dir, ["unclassified_proteins"])
	db_std = bw.make_blast_db(makeblastdb_path, lcl_remaining_seqs, blast_db, "prot")
	# Delete FASTA file with LCL IDs
	fo.remove_files([lcl_remaining_seqs])

	# Create a second FASTA file with the sequence ID format returned by BLAST ('SEQ' instead of 'lcl|SEQ')
	seq_distinct_prots = fo.join_paths(iterative_rep_dir, ["distinct_proteins_SEQ.fasta"])
	id_mapping = fao.integer_headers(remaining_seqs_file, seq_distinct_prots, start=1, limit=50000, prefix=gct.BLASTDB_SEQ_PREFIX, id_map=True)
	# Return inverse mapping to convert original IDs to renamed IDs for BLASTp
	inverse_id_mapping = im.invert_dictionary(id_mapping)
	# Index file with SeqIO.index_db to store record information as a file on disk
	# This allows to reload the index with multiprocessing
	# SeqIO.index creates the index in memory which cannot be shared between processes
	remaining_seqs_file_renamed_index = fao.index_fasta(seq_distinct_prots)

	# Map representative allele header to locus ID
	rep_recs = fao.sequence_generator(concat_reps)
	rep_map = {}
	for rec in rep_recs:
		rep_map[rec.id] = '_'.join((rec.id).split('_')[:-1])

	# BLAST schema representatives against remaining unclassified CDSs
	new_reps = {}
	iteration = 1
	exausted = False
	# Keep iterating while there are sequences being classified
	while exausted is False:
		# Create directory for current iteration
		iteration_directory = fo.join_paths(iterative_rep_dir, [f"iteration_{iteration}"])
		fo.create_directory(iteration_directory)
		# Create text file with unclassified seqids
		remaining_seqids_file = fo.join_paths(iteration_directory, [f"unclassified_seqids_{iteration}.txt"])
		# Convert seqids to renamed IDs for BLASTp
		renamed_seqids = [inverse_id_mapping[sid] for sid in unclassified_seqids]
		fo.write_lines(renamed_seqids, remaining_seqids_file)
		binary_file = f'{remaining_seqids_file}.bin'
		blastp_std = bw.run_blastdb_aliastool(blastdb_aliastool_path, remaining_seqids_file, binary_file)
		remaining_seqids_file = binary_file

		# BLAST representatives against unclassified sequences
		# Iterative process until no more sequences are classified
		# Concatenate to create groups of 100 loci
		# Only need to convert IDs when creating a BLAST database
		# The query files can have the original IDs
		iteration_blastin_dir = fo.join_paths(iteration_directory, ["BLASTp_infiles"])
		fo.create_directory(iteration_blastin_dir)
		concat_repfiles = []
		for i in range(0, len(repprot_fastas), 100):
			concat_file = fo.join_paths(iteration_blastin_dir, ["concat_reps{0}-{1}.fasta".format(i+1, i+len(repprot_fastas[i:i+100]))])
			fo.concatenate_files(repprot_fastas[i:i+100], concat_file)
			concat_repfiles.append(concat_file)

		# Create BLASTp inputs
		output_files = []
		blast_inputs = []
		# Create directory to store BLASTp results
		iteration_blast_dir = fo.join_paths(iteration_directory, ["BLASTp_outfiles"])
		fo.create_directory(iteration_blast_dir)
		for file in concat_repfiles:
			concat_rep_basename = fo.file_basename(file, False)
			outfile = fo.join_paths(iteration_blast_dir,
									[concat_rep_basename+f"_blastout_iter{iteration}.tsv"])
			output_files.append(outfile)

			# If max_targets is set to None, BLAST defaults to 500
			blast_inputs.append([blastp_path, blast_db, file,
								 outfile, 1, 1,
								 remaining_seqids_file, "blastp", 500,
								 None, bw.run_blast])

		# BLAST representatives against unclassified sequences
		blastp_results = mo.map_async_parallelizer(blast_inputs,
												   mo.function_helper,
												   config.cpu_cores)

		# Get BLASTp results per locus
		blast_merged_dir = fo.join_paths(iteration_blast_dir, ["concatenated"])
		fo.create_directory(blast_merged_dir)

		loci_output_files = []
		for f in output_files:
			concat_results = fo.read_tabular(f)
			# Convert renamed IDs back to original IDs
			# Representative IDs are not changed and can be used directly
			concat_results = [r[:4] + [id_mapping[r[4]]] + r[5:] for r in concat_results]
			loci_separate_results = {}
			# Get locus based on representative seqid
			for line in concat_results:
				loci_separate_results.setdefault(rep_map[line[0]], []).append(line)
			# Save results per locus
			for k, v in loci_separate_results.items():
				loci_separate_outfile = fo.join_paths(blast_merged_dir, [f"{k}_concatenated_blastout_iter{iteration}.tsv"])
				lines = ["\t".join(l) for l in v]
				fo.write_lines(lines, loci_separate_outfile)
				loci_output_files.append(loci_separate_outfile)

		loci_results = {}
		# Create directory to store files with matches
		iteration_matches_dir = fo.join_paths(iteration_directory, ["match_data"])
		fo.create_directory(iteration_matches_dir)
		for file in loci_output_files:
			locus_id = loci_finder.search(file).group()
			best_matches = select_highest_scores(file, None)
			best_matches = list(best_matches.values())
			match_info = process_blast_results(best_matches, config.blast_score_ratio, self_scores)
			locus_results = expand_matches(match_info, distinct_prots_index, dna_index,
										   dna_distinct_htable, distinct_pseqids, int_to_unique,
										   close_to_tip)

			if len(locus_results) > 0:
				locus_file = fo.join_paths(iteration_matches_dir, ["{locus_id}_matches"])
				fo.pickle_dumper(locus_results, locus_file)
				loci_results[locus_id] = locus_file

		if len(loci_results) == 0:
			exausted = True
			continue

		# Process results per genome and per locus
		classification_inputs = []
		blast_iteration_results_dir = fo.join_paths(iteration_directory, ["classification_data"])
		fo.create_directory(blast_iteration_results_dir)
		for locus, file in loci_results.items():
			# Get locus length mode
			locus_mode = loci_modes[locus]
			# Import file with locus classifications
			locus_results_file = fo.join_paths(classification_dir, [locus+"_results"])

			classification_inputs.append([locus, file,
										  int_to_unique,
										  locus_results_file, locus_mode,
										  temp_directory,
										  config.size_threshold,
										  config.blast_score_ratio,
										  blast_iteration_results_dir,
										  config.cds_input,
										  classify_inexact_matches])

		class_results = mo.map_async_parallelizer(classification_inputs,
												  mo.function_helper,
												  config.cpu_cores)

		# Need to identify representative candidates that match several
		# loci and remove them from the analysis
		excluded = []
		representative_candidates = {}
		for r in class_results:
			current_results = fo.pickle_loader(r)
			for locus, v in current_results.items():
				# Update allele size mode value
				loci_modes[locus] = v[1]
				# Exclude classified seqids
				# This includes seqids for representative candidates
				excluded.extend(v[2])
				# Add representative candidates
				if len(v[3]) > 0:
					representative_candidates[locus] = v[3]

		# May have repeated elements due to same CDS matching different loci
		excluded = set(excluded)

		# Exclude sequences that were excluded
		unclassified_seqids = set(unclassified_seqids) - excluded

		# Create directory to store new representatives
		new_reps_directory = fo.join_paths(iteration_directory, ["representative_candidates"])
		fo.create_directory(new_reps_directory)

		# Select new representatives for next iteration
		representatives = {}
		representative_inputs = []
		total_representatives = 0
		if len(representative_candidates) > 0:
			candidates_dir = fo.join_paths(new_reps_directory, ["candidates"])
			fo.create_directory(candidates_dir)
			selection_dir = fo.join_paths(new_reps_directory, ["selection"])
			fo.create_directory(selection_dir)
			blast_selection_dir = fo.join_paths(selection_dir, ["BLASTp_results"])
			fo.create_directory(blast_selection_dir)
			for k, v in representative_candidates.items():
				current_candidates = {inverse_id_mapping[e[1]]: e[3] for e in v}
				fasta_file = fo.join_paths(candidates_dir, [f"{k}_candidates.fasta"])
				# Create file with sequences
				fao.get_sequences_by_id(remaining_seqs_file_renamed_index, list(current_candidates.keys()), fasta_file)
				# If multiple candidates, compare and select
				if len(v) > 1:
					representative_inputs.append([current_candidates, k, fasta_file,
												  iteration, blast_selection_dir, blastp_path,
												  blast_db, config.blast_score_ratio, 1,
												  blastdb_aliastool_path, select_representatives])
				# Single candidate
				else:
					representatives[k] = [(v[0][1], v[0][3])]

			# Select new representatives for loci with multiple candidates
			selected_candidates = mo.map_async_parallelizer(representative_inputs,
															mo.function_helper,
															config.cpu_cores)

			for c in selected_candidates:
				# Convert renamed ID back to original ID
				representatives[c[0]] = [(id_mapping[crep[0]], crep[1]) for crep in c[1]]

			for k, v in representatives.items():
				new_reps.setdefault(k, []).extend(v)

			total_representatives = sum([len(v) for k, v in representatives.items()])

		# Stop iterating if there are no new representatives
		if len(representatives) == 0:
			exausted = True
		# Prepare representative data for next iteration
		else:
			selected_dir = fo.join_paths(new_reps_directory, ["selected"])
			fo.create_directory(selected_dir)
			# Create files with representative sequences
			rep_map = {}
			reps_ids = []
			repprot_fastas = []
			for k, v in representatives.items():
				# Get new representative for locus
				current_new_reps = [e[0] for e in v]
				reps_ids.extend(current_new_reps)
				for c in current_new_reps:
					rep_map[c] = k

				# Need to add 'short' or locus ID will not be split
				rep_file = fo.join_paths(selected_dir, ["{k}_short_reps_iter.fasta"])
				fao.get_sequences_by_id(distinct_prots_index, current_new_reps, rep_file)
				repprot_fastas.append(rep_file)

			# Concatenate reps
			concat_repy = fo.join_paths(new_reps_directory, ["concat_reps.fasta"])
			fao.get_sequences_by_id(distinct_prots_index, set(reps_ids), concat_repy, limit=50000)
			# Determine self-score for new reps
			candidates_blast_dir = fo.join_paths(new_reps_directory, ["representatives_self_score"])
			fo.create_directory(candidates_blast_dir)
			new_self_scores = cf.determine_self_scores(concat_repy, candidates_blast_dir,
													   makeblastdb_path, blastp_path,
													   'prot', config.cpu_cores,
													   blastdb_aliastool_path)

			# This includes self-score for candidates that are not added
			# (e.g. classification changes due to multiple matches)
			self_scores = {**self_scores, **new_self_scores}

		iteration += 1

	template_dict["classification_files"] = classification_files
	template_dict["protein_fasta"] = distinct_prots
	template_dict["unclassified_ids"] = unclassified_seqids
	template_dict["self_scores"] = self_scores
	template_dict["representatives"] = new_reps

	return template_dict


def main(config):
	# Sort list of input files
	config.input_path = im.sort_iterable(config.input_path, sort_key=lambda x: x.lower())
	logger.info(f"Number of inputs: {len(config.input_path)}")

	# Get list of schema loci
	loci_to_call = config.loci_list[0][1]
	schema_loci = config.loci_list[1][1]
	loci_to_call = {file: schema_loci.index(file) for file in loci_to_call}
	logger.info(f"Number of loci in the schema: {len(schema_loci)}")
	logger.info(f"Number of loci to use for allele calling: {len(loci_to_call)}")

	# Create regex compiler to find longest locus identifier in paths/strings
	# Sort to find longest first
	loci_ids = sorted(config.loci_list[0][0], key=lambda x: len(x), reverse=True)

	# Create regex object to search for loci identifiers in paths/strings
	# Sorted by longest ID to avoid matching shorter IDs that are part of longer IDs (e.g. locus1 and locus10)
	loci_finder = re.compile("|".join(loci_ids))

	# Create directory to store intermediate files
	temp_directory = fo.join_paths(config.output_directory, ["temp"])
	fo.create_directory(temp_directory)
	logger.info(f"Intermediate files will be stored in {temp_directory}")

	# Read or compute locus allele size mode
	loci_modes_file = fo.join_paths(config.schema_directory, [gct.LOCI_MODES_BASENAME])
	if not fo.is_file(loci_modes_file):
		logger.info("Determining the allele size mode value for all loci...")
		# Compute for all loci, not just for the subset of loci to call
		cf.compute_loci_modes(config.schema_directory)
	loci_modes = fo.pickle_loader(loci_modes_file)
	logger.info(f"Loci allele size mode values stored in {loci_modes_file}")

	# Check if schema contains folder with pre-computed hash tables
	allele_db = fo.join_paths(config.schema_directory, [gct.ALLELE_DB_BASENAME])
	if not fo.is_file(allele_db):
		logger.info("Did not find SQLite3 db with allele data.")
		logger.info("Creating allele db...")
		# Create hash tables for DNA and Protein exact matching
		# This avoids translating all the schema alleles in each run
		allele_db = cf.build_allele_db(config.schema_directory, config.schema_directory, config.translation_table, config.cpu_cores)
	logger.info(f"Allele db stored in {allele_db}")

	# Perform allele calling
	results = allele_calling(config, loci_to_call, temp_directory, loci_finder)

	sys.exit()
###############################

	# Assign allele identifiers, add alleles to schema and create output files
	# Adjust missing locus classification based on mode
	classification_labels = gct.ALLELE_CLASSES
	# Only mode 4 performs a final exhaustive search
	# Other modes do not and LNF classifications are considered Probable LNFs (PLNF)
	if config.execution_mode != 4:
		classification_labels[-1] = gct.PROBABLE_LNF
		logger.info(f"Running in mode {config.execution_mode}. Renaming Locus Not Found (LNF) "
			  		"class to Probable LNF (PLNF).")

	# Sort to get output order similar to chewBBACA v2
	results["classification_files"] = dict(sorted(results["classification_files"].items()))

	# Import data from gene_coordinates.tsv file into sqlite3 db to fetch coordinate data more efficiently
	if results["cds_coordinates"]:
		logger.info(f"Importing coordinate data into a SQLite3 database...")
		database_path = fo.join_paths(temp_directory, [gct.GENE_COORDINATES_BASENAME])
		tsv_sqlite_db(results["cds_coordinates"], database_path, "coordinates", ["Genome", "SHA256"])
	else:
		logger.info("There is no CDS coordinate data. Will add CDS identifiers to results_contigsInfo.tsv.")
		database_path = None

	logger.info(f"Creating file with genome coordinates profiles ({gct.COORDINATES_PROFILES_BASENAME})...")
	results_contigs = write_results_contigs(list(results["classification_files"].values()),
											results["int_to_unique"],
											config.output_directory,
											database_path,
											classification_labels,
											loci_finder)
	_, repeated_info, repeated_counts = results_contigs

	# Identify paralogous loci
	logger.info("Identifying paralogous loci and creating files with the list of paralogous "
		  		f"loci ({gct.PARALOGOUS_COUNTS_BASENAME} & {gct.PARALOGOUS_TABLE_BASENAME})...")
	paralogous_info = identify_paralogous(repeated_info, config.output_directory)
	logger.info(f"Identified {paralogous_info[0]} paralogous loci.")

	# Assign allele identifiers to inferred alleles
	logger.info("Assigning allele identifiers to inferred alleles...")
	# Create directory to store data for novel alleles
	novel_directory = fo.join_paths(temp_directory, ["novel_alleles"])
	novel_data_directory = fo.join_paths(novel_directory, ["data"])
	fo.create_directory(novel_data_directory)
	assignment_inputs = list(results["classification_files"].items())
	repeated_hashes = set(repeated_info.keys())
	assignment_inputs = [[g, config.ns_config, repeated_hashes, novel_data_directory, loci_finder, assign_allele_ids]
						 for g in assignment_inputs]

	novel_alleles = mo.map_async_parallelizer(assignment_inputs,
											  mo.function_helper,
											  config.cpu_cores)

	# Only keep data for loci that have novel alleles
	novel_alleles = [r for r in novel_alleles if r is not None]
	novel_alleles_count = sum([locus_novel[2] for locus_novel in novel_alleles])
	logger.info(f"Assigned identifiers to {novel_alleles_count} new alleles for {len(novel_alleles)} loci.")

	updated_files = {}
	if config.execution_mode != 1:
		logger.info("Getting original sequence identifiers for new alleles...")
		for locus_novel in novel_alleles:
			current_novel = fo.pickle_loader(locus_novel[1])
			for l in current_novel:
				# Get seqids that match hashes
				rep_seqid = results["dna_hashtable"][l[0]][0]
				l.append(rep_seqid)
			fo.pickle_dumper(current_novel, locus_novel[1])

		reps_info = {}
		representative_ids = set()
		if config.execution_mode == 4:
			logger.info("Getting data for new representative alleles...")
			# Get info for new representative alleles that must be added to files in the short directory
			for locus_novel in novel_alleles:
				locus_id = loci_finder.search(locus_novel[1]).group()
				current_novel = fo.pickle_loader(locus_novel[1])
				current_results = results["representatives"].get(locus_id, None)
				if current_results is not None:
					for e in current_results:
						allele_id = [line[1] for line in current_novel if line[0] == e[1]]
						# We might have representatives that were converted to NIPH but still appear in the list
						if len(allele_id) > 0:
							reps_info.setdefault(locus_id, []).append(list(e)+allele_id)
							representative_ids.add(f'{locus_id}_{allele_id[0]}')

			if config.no_inferred is False:
				self_score_file = fo.join_paths(config.schema_directory, ["short", "self_scores"])
				logger.info(f"Adding the BLASTp self-score values for the new representatives to {self_score_file}")
				# Add self-scores for the new representatives by converting the CDS IDs to Allele IDs (include "-protein")
				for k, v in reps_info.items():
					for r in v:
						rep_id = k+"_"+r[-1]
						# The self score is already in the dictionary but the key is the CDS ID
						# Need to add it linked to the new Allele ID
						self_score = results["self_scores"][r[0]]
						results["self_scores"][rep_id] = self_score

				# Keep only the Allele IDs (include "-protein"), removing the CDS IDs used throughout the process
				results["self_scores"] = {k: v for k, v in results["self_scores"].items() if "-protein" in k}

				# Save updated self-scores
				fo.pickle_dumper(results["self_scores"], self_score_file)

		if len(novel_alleles) > 0:
			logger.info("Creating FASTA files with the new alleles...")
			# Create Fasta files with novel alleles
			novel_fastas_directory = fo.join_paths(novel_directory, ["novel_fastas"])
			novel_rep_directory = fo.join_paths(novel_fastas_directory, ["short"])
			fo.create_directory(novel_rep_directory)
			novel_data = create_novel_fastas(novel_alleles, reps_info, results["dna_fasta"], novel_fastas_directory, loci_finder)
			total_inferred, total_representatives, updated_novel = novel_data
			updated_files = updated_novel
			if config.no_inferred is False:
				logger.info("Adding new alleles to schema...")
				# Add inferred alleles to schema
				alleles_added = add_inferred_alleles(updated_novel, loci_finder)
				# Recompute mode for loci with novel alleles
				logger.info(f"Updating allele size mode values stored in {loci_modes_file}")
				for locus_novel in novel_alleles:
					alleles_sizes = list(fao.sequence_lengths(locus_novel[0]).values())
					# Select first value in list if there are several values with same frequency
					loci_modes[fo.file_basename(locus_novel[0], False)] = [sm.determine_mode(alleles_sizes)[0], alleles_sizes]
				fo.pickle_dumper(loci_modes, loci_modes_file)
				# Add novel alleles hashes to pre-computed hash tables
				logger.info(f"Updating pre-computed hash tables in {pre_computed_dir}")
				total_hashes = update_hash_tables(updated_novel, loci_to_call, config.translation_table, pre_computed_dir)

	# Create TSV with info about new alleles added to the schema
	# Map new Allele IDs to CDS IDs used throughout the process
	clines = []
	for locus_data in novel_alleles:
		locus_id = fo.file_basename(locus_data[1])
		novel_data = fo.pickle_loader(locus_data[1])
		for l in novel_data:
			allele_id = f'{locus_id}_{l[1]}'
			cds_id = l[2]
			rep = "Y" if allele_id in representative_ids else "N"
			clines.append([allele_id, cds_id, rep])

	clines = [im.join_list(l, "\t") for l in clines]
	coutfile = fo.join_paths(config.output_directory, [gct.INFERRED_ALLELES_TABLE_BASENAME])
	clines = [im.join_list(ct.INFERRED_ALLELES_TABLE_HEADER, "\t")] + clines
	fo.write_lines(clines, coutfile)

	# Create file with allelic profiles
	logger.info(f"Creating file with the allelic profiles ({gct.ALLELIC_PROFILES_BASENAME})...")
	profiles_table = write_results_alleles(list(results["classification_files"].values()),
										   list(results["int_to_unique"].values()),
										   config.output_directory,
										   classification_labels[-1],
										   loci_finder)

	# Create file with masked profiles
	if config.output_masked_profiles:
		logger.info(f"Creating file with the masked allelic profiles ({gct.ALLELIC_PROFILES_MASKED_BASENAME})...")
		masked = write_results_masked(profiles_table, config.output_directory)

	# Create file with class counts per input file
	logger.info(f"Creating file with class counts per input ({gct.SAMPLE_STATISTICS_BASENAME})...")
	input_stats_file = write_results_statistics(results["classification_files"],
												results["int_to_unique"],
												results["cds_counts"],
												config.output_directory,
												classification_labels,
												repeated_counts,
												results["invalid_alleles"])

	# Create file with class counts per locus called
	logger.info(f"Creating file with class counts per locus ({gct.LOCI_STATS_BASENAME})...")
	loci_stats_file = write_loci_summary(results["classification_files"],
										 config.output_directory,
										 len(config.input_path),
										 classification_labels,
										 loci_finder)

	# Create FASTA file with unclassified CDSs
	if config.output_unclassified:
		logger.info(f"Creating file with unclassified CDSs ({gct.UNCLASSIFIED_BASENAME})...")
		unclassified_file = create_unclassified_fasta(results["dna_fasta"],
													  results["protein_fasta"],
													  results["unclassified_ids"],
													  results["protein_hashtable"],
													  config.output_directory,
													  results["int_to_unique"])

	# Create FASTA and TSV files with data about the CDSs classified as non-EXC/non-INF
	if config.output_missing:
		logger.info("Creating files with data about the CDSs classified as non-EXC/non-INF "
			  		f"({gct.MISSING_FASTA_BASENAME} & {gct.MISSING_TSV_BASENAME})...")
		missing_outfiles = create_missing_fasta(results["classification_files"],
												results["dna_fasta"],
												results["int_to_unique"],
												results["dna_hashtable"],
												config.output_directory,
												classification_labels,
												config.cds_input,
												loci_finder)

	# Create FASTA file with inferred alleles
	if len(novel_alleles) > 0 and config.output_novel:
		logger.info(f"Creating file with new alleles ({gct.INFERRED_ALLELES_BASENAME})...")
		novel_fasta = fo.join_paths(config.output_directory, [gct.INFERRED_ALLELES_BASENAME])
		novel_files = [v[0] for v in updated_files.values()]
		# Concatenate all FASTA files with inferred alleles
		fo.concatenate_files(novel_files, novel_fasta)

	# Move file with list of excluded CDS
	# File is not created if we only search for exact matches
	if config.execution_mode != 1:
		logger.info(f"Creating file with invalid CDSs ({gct.INVALID_CDS_BASENAME})...")
		fo.move_file(results["invalid_alleles"][0], config.output_directory)

	# Count total for each classification type
	logger.info("Counting number of classified CDSs...")
	global_counts, total_cds = count_global_classifications(results["classification_files"].values(),
													 classification_labels)

	# Subtract number of times a CDSs is repeated
	logger.info(f"Classified a total of {total_cds-sum(repeated_counts.values())} CDSs.")
	class_counts_header = [f"{c:^8}" for c in gct.ALLELE_CLASSES[:-1]]
	class_counts_header = " ".join(class_counts_header)
	class_counts_values = [f"{global_counts.get(c, 0):^8}" for c in gct.ALLELE_CLASSES[:-1]]
	class_counts_values = " ".join(class_counts_values)
	logger.info("="*len(class_counts_header))
	logger.info(class_counts_header)
	logger.info("="*len(class_counts_header))
	logger.info(class_counts_values)
	logger.info("="*len(class_counts_header))

	if config.no_inferred is False and config.execution_mode != 1 and len(novel_alleles) > 0:
		logger.info(f"Added {total_inferred} new alleles to the schema.")
		logger.info(f"Added {total_representatives} new representative alleles to the schema.")
	elif config.no_inferred is True:
		logger.info("User passed '--no-inferred'. No alleles added to the schema.")
	elif len(novel_alleles) == 0:
		logger.info("No newly inferred alleles to add to schema.")

	# Remove temporary files
	if config.no_cleanup is False:
		logger.info("Removing temporary directory with intermediate files...")
		fo.delete_directory(temp_directory)

	logger.info(f"Results available in {config.output_directory}")
