#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Purpose
-------

This module contains functions related with biological sequence
manipulation.

Code documentation
------------------
"""


import csv
from collections import Counter

from Bio.Seq import Seq
from loguru import logger

try:
	import global_constants as gct
	from utils import (file_operations as fo,
					   iterables_manipulation as im,
					   fasta_operations as fao)
except ModuleNotFoundError:
	from CHEWBBACA import global_constants as gct
	from CHEWBBACA.utils import (file_operations as fo,
								 iterables_manipulation as im,
								 fasta_operations as fao)


def translate_sequence(dna_str, table_id):
	"""Translate a DNA sequence using the BioPython package.

	Parameters
	----------
	dna_str : str
		String representing a DNA sequence.
	table_id : int
		Translation table identifier.

	Returns
	-------
	protseq : Bio.Seq.Seq
		Protein sequence created by translating the
		input DNA sequence.
	"""
	protseq_obj = Seq(dna_str).translate(table=table_id, cds=True)
	prot_bytes = bytes(protseq_obj)

	return prot_bytes


def translate_dna_aux(dna_sequence, method, table_id):
	"""Attempt to translate a DNA sequence in specified orientation.

	Attempts to translate an input DNA sequence in specified
	orientation and stores exceptions when the input sequence
	cannot be translated.

	Parameters
	----------
	dna_sequence : str
		String representing a DNA sequence.
	method : str
		Sequence orientation to attempt translation.
	table_id : int
		Translation table identifier.

	Returns
	-------
	If the sequence can be translated:
		protseq : Bio.Seq.Seq
			Translated DNA sequence.
		myseq : str
			String representing the DNA sequence in the
			orientation used to translate it.
	Otherwise, returns string with the description of the
	exception that was raised.
	"""
	myseq = dna_sequence
	# try to translate original sequence
	if method == 'original':
		try:
			protseq = translate_sequence(myseq, table_id)
		except Exception as argh:
			return argh
	# try to translate the reverse complement
	elif method == 'revcomp':
		try:
			myseq = im.reverse_complement(myseq, gct.NUCLEOTIDES)
			protseq = translate_sequence(myseq, table_id)
		except Exception as argh:
			return argh
	# try to translate the reverse
	elif method == 'rev':
		try:
			myseq = im.reverse_str(myseq)
			protseq = translate_sequence(myseq, table_id)
		except Exception as argh:
			return argh
	# try to translate the reverse reverse complement
	elif method == 'revrevcomp':
		try:
			myseq = im.reverse_str(myseq)
			myseq = im.reverse_complement(myseq, gct.NUCLEOTIDES)
			protseq = translate_sequence(myseq, table_id)
		except Exception as argh:
			return argh

	return protseq


def translate_dna(dna_sequence, table_id, min_len):
	"""Determine if a DNA sequence is valid and translate it.

	Checks if sequence is valid and attempts to translate
	it, calling several functions to ensure that the sequence
	only has 'ACTG', is multiple of 3 and that it can be
	translated in any of 4 different orientations. Stores
	exceptions so that it is possible to understand why the
	sequence could not be translated.

	Parameters
	----------
	dna_sequence : str
		String representing a DNA sequence.
	table_id : int
		Translation table identifier.
	min_len : int
		Minimum sequence length. Sequences shorter
		than this value are not translated.

	Returns
	-------
	If the sequence can be translated:
		sequence : list
			List with two elemets, the protein sequence
			and the DNA sequence in the correct orientation.
		coding_strand : str
			The sequence orientation that codes for the
			protein.
	Otherwise:
		exception_str : str
			A string containing the exceptions that
			explain why the the sequence could not be
			translated.
	"""
	original_seq = dna_sequence.upper()
	exception_collector = []
	strands = ['sense', 'antisense', 'revsense', 'revantisense']
	translating_methods = ['original', 'revcomp', 'rev', 'revrevcomp']

	# Check if the sequence has ambiguous bases
	valid_dna = im.check_str_alphabet(original_seq, gct.NUCLEOTIDES)
	if valid_dna is not True:
		return gct.AMBIGUOUS_CDS

	# check if sequence size is multiple of three
	valid_length = im.check_str_multiple(original_seq, 3)
	if valid_length is not True:
		return gct.INVALID_CDS_LENGTH

	# check if sequence is not shorter than the accepted minimum length
	if len(original_seq) < min_len:
		return gct.SHORT_CDS.format(min_len)

	# try to translate in 4 different orientations
	# or reach the conclusion that the sequence cannot be translated
	i = 0
	translated = False
	while translated is False:
		translated_seq = translate_dna_aux(original_seq, translating_methods[i], table_id)
		if not isinstance(translated_seq, bytes):
			exception_collector.append('{0}({1})'.format(strands[i],
														 translated_seq.args[0]))

		i += 1
		if i == len(strands) or isinstance(translated_seq, bytes) is True:
			translated = True

	coding_strand = strands[i-1]

	# if the sequence could be translated, return list with protein and DNA
	# sequence in correct orientation
	if isinstance(translated_seq, bytes):
		return [translated_seq, coding_strand]
	# if it could not be translated, return the string with all exception
	# that were collected
	else:
		exception_str = ','.join(exception_collector)
		return exception_str


def determine_duplicated_seqs(sequences):
	"""Create mapping between sequences and sequence identifiers.

	Parameters
	----------
	sequences : dict
		Dictionary with sequence identifiers as keys and
		sequences as values.

	Returns
	-------
	equal_seqs : dict
		Dictionary with sequences as keys and sequence
		identifiers that are associated with each
		sequence as values.
	"""
	equal_seqs = {}
	for seqid, seq in sequences.items():
		# if protein sequence was already added as key
		if seq in equal_seqs:
			# append new protid
			equal_seqs[seq].append(seqid)
		# else add new protein sequence as key and protid
		# as value
		else:
			equal_seqs[seq] = [seqid]

	return equal_seqs


def determine_longest(seqids, sequences):
	"""Find the longest sequence in a set of sequences.

	Parameters
	----------
	seqids : list
		List with sequence identifiers.
	sequences : dict
		Dictionary with sequence identifiers as keys
		and sequences as values.

	Returns
	-------
	chosen : str
		Sequence identifier of the longest sequence.
	"""
	seqids_tups = [(seqid, sequences[seqid]) for seqid in seqids]
	sorted_tups = sorted(seqids_tups, key=lambda x: len(x[1]), reverse=True)
	chosen = sorted_tups[0][0]

	return chosen


def determine_mode(values):
	"""Compute the mode based on a list of integers.

	Parameters
	----------
	values : list
		List with integer values.

	Returns
	-------
	modes : list
		The most frequent integer values.
	"""
	# Determine frequency of each value
	counts = Counter(values)
	# Order by frequency
	most_common = counts.most_common()
	# Get first value and any other value with same frequency
	modes = [m[0] for m in most_common if m[1] == most_common[0][1]]

	return modes


def mode_filter(sequences, size_threshold):
	"""Find sequences with length that deviates from the mode value.

	Determines the mode from a set of input sequences and
	identifies sequences that have a length value smaller
	or greater than the mode based on a threshold.

	Parameters
	----------
	sequences : dict
		Dictionary with sequence identifiers as keys and
		sequences as values.
	size_threshold : float
		Sequences with +/- this value * mode will be
		reported as above or below the mode.

	Returns
	-------
	A list with the following variables:
		modes : list
			List with mode values determined based on the
			length of input sequences.
		alm : list
			List with the sequence identifiers of the
			sequences that are above the mode value by
			mode*size_threshold.
		asm : list
			List with the sequence identifiers of the
			sequences that are below the mode value by
			mode*size_threshold.
		seqs_lengths : dict
			Dictionary with sequence identifiers as keys
			and sequence lengths as values.
	"""
	# determine length value of all sequences
	seqs_lengths = {seqid: len(seq) for seqid, seq in sequences.items()}

	# determine mode/s
	modes = determine_mode(list(seqs_lengths.values()))

	# determine top and bot length value limits
	max_mode = max(modes)
	top_limit = max_mode + (max_mode*size_threshold)
	min_mode = min(modes)
	bot_limit = min_mode - (min_mode*size_threshold)

	# determine sequences that are below or above limits
	alm = [seqid for seqid, length in seqs_lengths.items()
		   if length > top_limit]
	asm = [seqid for seqid, length in seqs_lengths.items()
		   if length < bot_limit]

	return [modes, alm, asm, seqs_lengths]


def translate_coding_sequences(seqids, protein_file, sequences_file, translation_table, minimum_length):
	"""Translate coding sequences.

	Parameters
	----------
	seqids : list
		List with the sequence identifiers of the sequences
		to be translated.
	protein_file : str
		Path to a file to save protein sequences.
	sequences_file : str
		Path to the FASTA file that contains the DNA sequences.
	translation_table : int
		Translation table identifier.
	minimum_length : int
		The minimum sequence length value.

	Returns
	-------
	A list with following elements:
		invalid_alleles : list
			List with one sublist per invalid allele.
			Each sublist contains a sequence identifer
			and the exception message returned after
			attempting translation.
		total_seqs : int
			Total number of DNA sequences that were
			translated.
	"""
	# define limit of records to keep in memory
	total_seqs = 0
	prot_lines = []
	line_limit = 10000
	invalid_alleles = []
	cds_index = fao.index_fasta(sequences_file)
	for i, seqid in enumerate(seqids):
		sequence = str(cds_index.get(seqid).seq)

		translation = translate_dna(sequence, translation_table, minimum_length)
		if isinstance(translation, list):
			prot_lines.append('>{0}'.format(seqid))
			prot_lines.append(str(translation[0][0]))
			total_seqs += 1
		# if returned value is a string, translation failed and
		# string contains exceptions
		elif isinstance(translation, str):
			invalid_alleles.append([seqid, translation])

		if len(prot_lines)//2 == line_limit or i+1 == len(seqids):
			prot_lines = im.join_list(prot_lines, '\n')
			fo.write_to_file(prot_lines, protein_file, 'a', '\n')
			prot_lines = []

	return [invalid_alleles, total_seqs]


def determine_small(sequences_file, minimum_length, variation=0):
	"""Find protein sequences that are shorter than a specified length.

	Parameters
	----------
	sequences_file : str
		Path to a FASTA file.
	minimum_length : int
		Sequences with a length value below this value
		are considered small.
	variation : float
		Accept sequences with length variation of up to
		minus (`minimum_length`*`variation`).

	Returns
	-------
	small_seqids : list
		List with the identifiers of small sequences.
	"""
	variation = minimum_length - (minimum_length*variation)
	seq_generator = fao.sequence_generator(sequences_file)
	small_seqids = []
	for record in seq_generator:
		if len(record.seq) < variation:
			small_seqids.append(record.id)

	return small_seqids


def extract_self_scores(diamond_outfile):
	""""""
	self_scores = {}
	with open(diamond_outfile, "r", buffering=1024 * 1024) as infile:
		for line in infile:
			qseqid, qlen, sseqid, slen, _, score = line.split("\t")
			if qseqid == sseqid:
				self_scores[qseqid.encode()] = (float(score), int(qlen))

	return self_scores


def apply_bsr(diamond_outfile, self_scores, bsr_threshold):
	"""Find similar sequences based on the BLAST Score Ratio.

	Parameters
	----------
	blast_results : list
		List with the path to a file with BLAST
		results in tabular format.
	bsr : float
		The BSR value to use as threshold

	Returns
	-------
	excluded_alleles : list
		List with the identifiers of the sequences
		that were highly similar to other sequences.
	"""
	excluded = set()
	with open(diamond_outfile, "r", buffering=1024 * 1024) as infile:
		for line in infile:
			# Lines end with "\n" and the score value includes it
			# That is not a problem because the "\n" is ignored by float()
			qseqid, qlen, sseqid, slen, _, score = line.split("\t")
			# Do not evaluate match if any of the sequences has been excluded or if it is a self-alignment
			if qseqid in excluded or sseqid in excluded or qseqid == sseqid:
				continue

			# It is possible to not have a self-score for some queries
			# This issue occurs less frequently with DIAMOND than with BLAST
			try:
				self_score = self_scores[qseqid][0]
				hit_bsr = float(score)/self_score
				if hit_bsr >= bsr_threshold:
					# The length values need to be converted to int
					excluded.add(min([(int(slen), sseqid), (int(qlen), qseqid)], key=lambda x: x[0])[1])
			except Exception as e:
				logger.error(f"Cannot process {line} because the self-score for {qseqid} is missing.")

	return excluded
