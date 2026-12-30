#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Purpose
-------

This module contains functions related to sequence clustering
based on k-mers.

Code documentation
------------------
"""


import os
import struct
import binascii
from collections import Counter

try:
	from utils import (file_operations as fo,
					   iterables_manipulation as im,
					   blast_wrapper as bw,
					   fasta_operations as fao)
except ModuleNotFoundError:
	from CHEWBBACA.utils import (file_operations as fo,
								 iterables_manipulation as im,
								 blast_wrapper as bw,
								 fasta_operations as fao)


def select_representatives(minimizers, representatives, clustering_threshold):
	"""Determine the clusters a sequence can be added to.

	Determines the set of clusters that a sequence can be
	added to based on the decimal proportion of shared
	distinct k-mers.

	Parameters
	----------
	kmers : list or set
		Set of k-mers determined by decomposing a single
		sequence.
	reps_groups : dict
		Dictionary with k-mers as keys and sequence
		identifiers of sequences that contain each
		k-mer as values.
	clustering_sim : float
		Sequences are added to clusters if they
		share a minimum decimal proportion of
		distinct k-mers with a cluster representative.

	Returns
	-------
	selected_reps : list
		List with a tuple per cluster/representative
		that the sequence can be added to. Each tuple
		has the identifier of the cluster representative
		and the decimal proportion of shared distinct
		kmers.
	"""
	current_reps = [representatives.get(kmer, []) for kmer in minimizers]
	current_reps = im.flatten_list(current_reps)

	# Count number of kmer hits per representative
	counts = Counter(current_reps)
	selected_reps = [(k, round(v/len(minimizers), 3)) for k, v in counts.items()
						if v/len(minimizers) >= clustering_threshold]

	# Sort by identifier and then by similarity to always get same order
	selected_reps.sort()
	selected_reps.sort(key=lambda x: x[1], reverse=True)

	return selected_reps


def intra_cluster_sim(clusters, sequences, word_size, intra_filter):
	"""Identify clustered sequences that are similar.

	Determines the percentage of shared k-mers/minimizers
	between sequences in the same cluster and excludes
	sequences that are similar to other sequences in the
	cluster.

	Parameters
	----------
	clusters : dict
		Dictionary with the identifiers of sequences
		that are cluster representatives as keys and
		a list with tuples as values. Each tuple has
		the identifier of a sequence that was added to
		the cluster, the percentage of shared
		kmers/minimizers and the length of the clustered
		sequence.
	sequences : dict
		Dictionary with sequence identifiers as keys
		and sequences as values.
	word_size : int
		Value k for the kmer size.
	intra_filter : float
		Similarity threshold value. If two sequences in
		the same cluster have a similarity value equal
		or greater to this value, the shorter sequence
		will be excluded from the cluster.

	Returns
	-------
	excluded_seqids : dict
		Dictionary with the identifiers of sequences
		that are cluster representatives as keys and
		a list with the sequence identifiers of sequences
		that were excluded from the cluster as values.
	excluded_sims : dict
		A dictionary with the identifiers of sequences
		that are cluster representatives as keys
		and a list with tuples as values. Each tuple
		contains the sequence identifier and the
		similarity value for a match that led to
		an exclusion.
	"""
	excluded_seqids = {}
	excluded_sims = {}
	for representative, clustered in clusters.items():
		# get identifiers of sequences in the cluster
		clustered_ids = [c[0] for c in clustered]
		clustered_seqs = {seqid: sequences[seqid] for seqid in clustered_ids}

		# create kmer index
		kmers_mapping = im.kmer_index(clustered_seqs, word_size, fasta=False)

		excluded = []
		similarities = []
		# for each sequence in the cluster
		for seqid, sequence in clustered_seqs.items():
			if seqid not in excluded:
				query_kmers = im.determine_minimizers(sequence, word_size,
													  word_size, position=False)

				# select sequences with same kmers
				sims = select_representatives(query_kmers, kmers_mapping, intra_filter)

				if len(sims) > 1:
					# exclude current sequence
					candidates = [s for s in sims if s[0] != seqid]
					for c in candidates:
						# if query sequence is longer, keep it and exclude candidate
						if len(clustered_seqs[seqid]) >= len(clustered_seqs[c[0]]):
							picked = (c[0], seqid, c[1])
						# otherwise, exclude query sequence
						elif len(clustered_seqs[c[0]]) > len(clustered_seqs[seqid]):
							picked = (seqid, c[0], c[1])
						similarities.append(picked)
						excluded.append(picked[0])

		# convert into set first to remove possible duplicates
		excluded_seqids[representative] = list(set(excluded))
		excluded_sims[representative] = similarities

	return [excluded_seqids, excluded_sims]


def write_clusters_tsv(clusters, outfile):
	""""""
	with open(outfile, "wb", buffering=4 * 1024 * 1024) as outfile:
		hexlify = binascii.hexlify
		for repid, members in clusters.items():
			rep_hex = hexlify(repid)
			if members is None:
				outfile.write(b"%b\t0\n" % rep_hex)
				continue

			seqids, scores, seqlens = members
			count = len(scores)
			# Use memoryview to avoid allocating a new bytearray object each iteration
			# memoryview creates a view pointing directly to the 16 bytes. no data copying
			# Cannot resize bytearray while using memoryview. so this strategy is only valid for read-only
			mv = memoryview(seqids)
			pairs = b",".join(
				b"%b:%.4f" % (hexlify(mv[i * 16: (i+1) * 16]), scores[i])
				for i in range(count)
			)
			outfile.write(b"%b\t%d\t%b\n" % (rep_hex, count, pairs))


def representative_pruner(clusters, sim_cutoff):
	"""Remove sequences from clusters based on a similarity threshold.

	Parameters
	----------
	clusters : dict
		Dictionary with the identifiers of sequences
		that are cluster representatives as keys and
		a list with tuples as values. Each tuple has
		the identifier of a sequence that was added to
		the cluster, the percentage of shared
		kmers/minimizers and the length of the clustered
		sequence.
	sim_cutoff : float
		Similarity threshold value. Sequences with
		equal or greater similarity value are excluded
		from clusters.

	Returns
	-------
	A list with the following elements:
		pruned_clusters : dict
			Input dictionary without values for the
			sequences that had similarity values
			equal or greater that defined threshold.
		excluded : list
			List with a list per cluster. Each list
			has the sequences that were excluded from
			a cluster.
	"""
	excluded = []
	pruned_clusters = {}
	for rep, seqids in clusters.items():
		pruned_clusters[rep] = [seqid
								for seqid in seqids
								if seqid[1] < sim_cutoff]
		# Do not exclude cluster representatives
		excluded.extend([seqid
						 for seqid in seqids
						 if seqid[1] >= sim_cutoff and seqid[0] != rep])

	return [pruned_clusters, excluded]


def cluster_blaster(seqids, sequences, output_directory,
					blast_path, blastdb_path, blastdb_aliastool_path, only_rep=False):
	"""Align sequences in the same cluster with BLAST.

	Parameters
	----------
	seqids : list
		List with cluster identifiers.
	sequences : str
		Path to the FASTA file with the protein sequences
		in all clusters.
	output_directory : str
		Path to the directory where FASTA files with
		the sequences in each cluster and files with
		BLAST results will be written to.
	blast_path : str
		Path to BLAST executables
	blastdb_path : str
		Path to a BLAST database.

	Returns
	-------
	out_files : list
		List with the paths to the files with the BLAST
		results for each cluster.
	"""
	# Index FASTA file
	indexed_fasta = fao.index_fasta(sequences)

	out_files = []
	for cluster_id in seqids:
		ids_file = os.path.join(output_directory,
								'{0}_ids.txt'.format(cluster_id[0]))

		fasta_file = os.path.join(output_directory,
								  '{0}_protein.fasta'.format(cluster_id[0]))

		if only_rep is False:
			with open(ids_file, 'r') as clstr:
				cluster_ids = [l.strip() for l in clstr.readlines()]
			# Create file with protein sequences
			fao.get_sequences_by_id(indexed_fasta, cluster_ids, fasta_file)
		else:
			fao.get_sequences_by_id(indexed_fasta, [cluster_id[1]], fasta_file)

		blast_output = os.path.join(output_directory,
									'{0}_blastout.tsv'.format(cluster_id[0]))

		binary_file = f'{ids_file}.bin'
		blast_std = bw.run_blastdb_aliastool(blastdb_aliastool_path,
												ids_file,
												binary_file)
		ids_file = binary_file
		# Use subprocess to capture errors and warnings
		blast_std = bw.run_blast(blast_path, blastdb_path, fasta_file,
								 blast_output, 1, 1,
								 ids_file)

		out_files.append(blast_output)

	return out_files


def blast_seqids(clusters, output_directory, only_rep, id_mapping):
	"""Create files with the identifiers of the sequences in each cluster.

	Parameters
	----------
	clusters : dict
		Dictionary with the identifiers of cluster
		representatives as keys and a list with tuples
		as values (each tuple has the identifier of a
		sequence that is in the cluster, the decimal
		proportion of shared minimizers and the length
		of that sequence).
	output_directory : str
		Path to the directory where files with identifiers
		will be created.

	Returns
	-------
	ids_to_blast : list
		List with the identifiers of all clusters.
	"""
	ids_to_blast = []
	for rep in clusters:
		cluster_file = os.path.join(output_directory, f'{rep}_ids.txt')
		if only_rep is False:
			cluster_ids = [rep] + [seqid[0] for seqid in clusters[rep]]
		else:
			cluster_ids = [seqid[0] for seqid in clusters[rep]]

		# Convert IDs to those used in the renamed FASTA used to create the BLAST DB
		if id_mapping is not None:
			cluster_ids = [id_mapping[i] for i in cluster_ids]
			rep_ids = [rep] if not id_mapping else [rep, id_mapping[rep]]

		cluster_lines = im.join_list(cluster_ids, '\n')
		fo.write_to_file(cluster_lines, cluster_file, 'w', '')
		ids_to_blast.append((rep_ids, len(cluster_ids)))

	return ids_to_blast
