#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Purpose
-------

This module enables the creation of a whole genome multi locus sequence
typing (wgMLST) schema seed. The process selects one representative allele
per distinct locus identified in the input files. The schema seed corresponds
to a wgMLST schema with one FASTA file per distinct locus, each FASTA file
containing the representative allele selected by the process.

Code documentation
------------------
"""


import os
import binascii

from loguru import logger

from CHEWBBACA import global_constants as gct
from CHEWBBACA import global_validation as gval
from CHEWBBACA.CreateSchema import constants as ct
from CHEWBBACA.PredictGenes import predict_genes
from CHEWBBACA.utils import (blast_wrapper as bw,
							 core_functions as cf,
							 file_operations as fo,
							 fasta_operations as fao,
							 sequence_clustering as sc,
							 sequence_manipulation as sm,
							 iterables_manipulation as im,
							 multiprocessing_operations as mo)


def create_schema_structure(schema_seed_fasta, output_directory, schema_name):
	"""Create the schema directory structure.

	Creates the schema seed directory with one FASTA file per
	distinct locus and the `short` directory with the FASTA files
	used to save the representative sequences.

	Parameters
	----------
	schema_seed_fasta : str
		Path to the FASTA file that contains the sequences that
		constitute the schema seed. Each FASTA record in the file
		is a representative sequence chosen for a locus.
	output_directory : str
		Path to the main output directory of the process.
	schema_name : str
		Name for the schema's directory.

	Returns
	-------
	schema_files : list
		List with the paths to the FASTA files in the schema seed.
	"""
	# Create folder to store schema files
	schema_directory = fo.join_paths(output_directory, [schema_name])
	fo.create_directory(schema_directory)

	# Import schema representative alleles
	representative_alleles = fao.import_sequences(schema_seed_fasta)
	# Convert the CDS identifiers into allele identifiers (add "-protein")
	# Sequence IDs may include multiple "-", so always split only based on the last one
	schema_records = {}
	for seqid, seq in representative_alleles.items():
		genome_id, contig_id, cds_id = seqid.split("|")
		locus_id = f"{genome_id}-protein{cds_id.split("_")[-1]}"
		schema_records[locus_id] = seq

	# Replace special chars
	schema_records = {im.replace_multiple_characters(seqid, gct.CHAR_REPLACEMENTS): seq for seqid, seq in schema_records.items()}

	# Define basenames and paths for loci FASTA files (the file basename is used as locus ID)
	loci_paths = {seqid: fo.join_paths(schema_directory, [seqid+'.fasta']) for seqid in schema_records}
	# Create loci FASTA files
	for seqid, seq in schema_records.items():
		# Representative is the first allele, so it is necessary to add "_1" to the sequence ID
		current_representative = fao.fasta_str_record(gct.FASTA_RECORD_TEMPLATE, [seqid+"_1", seq])
		fo.write_to_file(current_representative, loci_paths[seqid])

	# Create "short" directory with the FASTA files that contain only the representative alleles
	fo.create_short(loci_paths.values(), schema_directory)

	return schema_directory


def create_schema_seed(config):
	"""Create a schema seed based on a set of input FASTA files."""
	# Map input file paths to file basename without extension and MD5 file hash
	input_file_ids = [(file, fo.file_basename(file, False)) for file in config.input_path]

	# Create directory to store temporary files
	temp_directory = fo.join_paths(config.output_directory, ["temp"])
	fo.create_directory(temp_directory)

	# Create directory to store files with Pyrodigal results
	if config.cds_input is False:
		# Run Pyrodigal to predict genes for all input genomes
		# Gene prediction step
		logger.info(f"Calling the PredictGenes module to predict genes for {len(config.input_path)} inputs...")
		pyrodigal_results = predict_genes.main(config)

		# Dictionary with info about inputs for which gene prediction failed
		# Total number of CDSs identified in the inputs
		# Paths to FASTA files with the extracted CDSs
		# Paths to files with the coordinates of the CDSs extracted for each input
		# Total number of CDSs identified per input
		# Dictionary with info about the CDSs closer to contig tips per input
		failed, _, cds_fastas, _, _, cds_counts, _ = pyrodigal_results
		if len(failed) > 0:
			logger.warning(f"Failed to predict genes for {len(failed)} inputs.")
			logger.warning("Make sure that Prodigal runs in meta mode if any input file has less than 100kbp.")
		if len(cds_fastas) == 0:
			logger.warning(f"{gct.PREDICTGENES_NO_PREDICTIONS}")
			raise gval.InputsNoPredictions
	# Inputs are FASTA files with the predicted CDSs
	##### With the new sequence deduplication approach, maybe it is not necessary to rename the sequences?
	##### Or maybe it is still necessary to ensure the consistency of locus naming
	else:
		if not config.no_cds_renaming:
			# Rename the input CDSs based on the unique identifier for each input file
			logger.info(f"Renaming CDSs for {len(input_file_ids)} input files...")
			# Create a temporary directory to store renamed CDSs
			renamed_dir = fo.join_paths(config.output_directory, ["renamed_genes"])
			fo.create_directory(renamed_dir)
			renaming_inputs = []
			cds_fastas = []
			for file in input_file_ids:
				output_file = fo.join_paths(renamed_dir, [f"{file[1]}.fasta"])
				# Use the basename of each input file as unique identifier
				cds_prefix = f"{file[1]}_"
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
			input_files_parent_dir = input_file_ids[0][0].rsplit('/', 2)[0]
			coordinates_file = fo.join_paths(input_files_parent_dir, [gct.GENE_COORDINATES_BASENAME])
			if os.path.isfile(coordinates_file):
				logger.info(f"Found a TSV file with CDS coordinate data in {coordinates_file}. Copying it to the output directory.")
				# Copy file with CDS coordinates to output directory
				destination = fo.join_paths(os.path.dirname(temp_directory), [gct.GENE_COORDINATES_BASENAME])
				fo.copy_file(coordinates_file, destination)

			# Try to get the TSV file with assembly statistics if the CDS sets were created by the PredictGenes module 
			assembly_stats_file = fo.join_paths(input_files_parent_dir, [gct.ASSEMBLY_STATS_BASENAME])
			if os.path.isfile(assembly_stats_file):
				logger.info(f"Found a TSV file with assembly statistics in {assembly_stats_file}. Copying it to the output directory.")
				destination = fo.join_paths(os.path.dirname(temp_directory), [gct.ASSEMBLY_STATS_BASENAME])
				fo.copy_file(assembly_stats_file, destination)

		# No inputs failed gene prediction
		failed = []
		# Need to count the number of CDSs in each input file to get total
		cds_counts = {fo.file_basename(f, False): fao.count_sequences(f) for f in cds_fastas}

	total_cdss = sum(cds_counts.values())
	logger.info(f"Total number of CDSs identified from all input files: {total_cdss}")

	if len(failed) > 0:
		# Exclude inputs that failed gene prediction
		input_file_ids = [file for file in input_file_ids if file[0] not in failed]
		# Write Prodigal stderr for inputs that failed gene prediction
		failed_lines = [f"{k}\t{v}" for k, v in failed.items()]
		failed_outfile = fo.join_paths(config.output_directory, [gct.GENE_PREDICTION_FAILURES_BASENAME])
		fo.write_lines(failed_lines, failed_outfile)

	# DNA deduplication
	logger.info("Identifying distinct dna sequences...")
	# Create directory to store files from pre-process steps
	dna_deduplication_dir = fo.join_paths(temp_directory, ["1_dna_deduplication"])
	fo.create_directory(dna_deduplication_dir)
	logger.info(f"Saving results of DNA deduplication to {dna_deduplication_dir}")
	# Deduplicate predicted CDSs
	distinct_dna_file = fo.join_paths(dna_deduplication_dir, ["distinct_dna.fasta"])
	distinct_dna_hashtable, _ = cf.deduplicate_predicted_genes(cds_fastas, distinct_dna_file, config.cpu_cores)
	logger.info(f"Identified {len(distinct_dna_hashtable)} distinct CDSs and excluded {total_cdss-len(distinct_dna_hashtable)} duplicated CDSs.")
	logger.info(f"FASTA file with the distinct CDS sequences saved to {distinct_dna_file}")
	# Save hash table with data about distinct CDSs to file
	distinct_dna_hashtable_file = fo.join_paths(dna_deduplication_dir, ["distinct_dna_hashtable"])
	fo.pickle_dumper(distinct_dna_hashtable, distinct_dna_hashtable_file)
	logger.info(f"Pickle file with the hash table containing the data for the distinct CDSs saved to {distinct_dna_hashtable_file}")

	# Distinct CDS translation
	logger.info(f"Translating {len(distinct_dna_hashtable)} distinct CDSs...")
	dna_translation_dir = fo.join_paths(temp_directory, ["2_dna_translation"])
	fo.create_directory(dna_translation_dir)
	logger.info(f"Saving results of DNA translation to {dna_translation_dir}")
	protein_file = fo.join_paths(dna_translation_dir, ["translated.fasta"])
	invalid_records, total_trecords, total_irecords = cf.translate_fasta(distinct_dna_file, protein_file, config.translation_table, config.minimum_length, config.cpu_cores, 8)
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

	# Protein deduplication
	logger.info("Identifying distinct proteins...")
	# Create directory to store files from protein deduplication
	protein_deduplication_dir = fo.join_paths(temp_directory, ["3_protein_deduplication"])
	fo.create_directory(protein_deduplication_dir)
	logger.info(f"Saving results of protein deduplication to {protein_deduplication_dir}")
	# Deduplicate translated CDSs
	distinct_protein_file = fo.join_paths(protein_deduplication_dir, ["distinct_proteins.fasta"])
	distinct_proteins_hashtable = cf.deduplicate_proteins(protein_file, distinct_protein_file, 16, config.cpu_cores, 8)
	logger.info(f"Identified {len(distinct_proteins_hashtable)} distinct proteins and excluded {len(distinct_dna_hashtable)-len(distinct_proteins_hashtable)} duplicated proteins.")
	logger.info(f"FASTA file with the distinct protein sequences saved to {distinct_protein_file}")
	distinct_proteins_hashtable_file = fo.join_paths(protein_deduplication_dir, ["distinct_proteins_hashtable"])
	fo.pickle_dumper(distinct_proteins_hashtable, distinct_proteins_hashtable_file)
	logger.info(f"Pickle file with the hash table containing the data for the distinct proteins saved to {distinct_proteins_hashtable_file}")

	# Need to sort distinct protein sequences by decreasing length before clustering
	logger.info("Sorting distinct proteins...")
	distinct_protein_file_sorted = fo.join_paths(protein_deduplication_dir, ["distinct_proteins_sorted.fasta"])
	# Select function to sort file based on file size
	if os.path.getsize(distinct_protein_file) <= gct.MAX_IN_MEMORY_BYTES:
		cf.sort_fasta_in_memory(distinct_protein_file, distinct_protein_file_sorted)
	else:
		cf.sort_fasta_byte_offset(distinct_protein_file, distinct_protein_file_sorted)
	logger.info(f"Saved sorted proteins to {distinct_protein_file_sorted}")

############ For the tutorial, the set of distinct proteins determined by this version matches v354

	# Protein clustering
	# We do not need to import proteins into memory to cluster because they are sorted by decreasing length
	logger.info(f"Clustering {len(distinct_proteins_hashtable)} distinct proteins...")
	# Create directory to store clustering data
	clustering_dir = fo.join_paths(temp_directory, ["4_clustering"])
	fo.create_directory(clustering_dir)
	logger.info(f"Saving clustering results to {clustering_dir}")

	# Do not need to import distinct protein sequences
	# Divide file into chunks and update a single object with cluster data
	logger.info("Clustering proteins...")
	clusters = cf.cluster_proteins(distinct_protein_file_sorted,
	                              	 config.validated_clustering_options.word_size,
								  	 config.validated_clustering_options.window_size,
								  	 config.validated_clustering_options.clustering_similarity,
								     dict(),
								     True,
								     1,
								  	 config.cpu_cores,
								  	 8)

############ This version clusters the distinct proteins into a similar number of clusters as v354 (3146 vs 3145)
############ However, are the clusters similar/equal?

	logger.info(f"Clustered {len(distinct_proteins_hashtable)} proteins into {len(clusters)} clusters.")

	# Save clusters to TSV file
	clusters_outfile = fo.join_paths(clustering_dir, ["clusters.tsv"])
	sc.write_clusters_tsv(clusters, clusters_outfile)

	# Exclude based on high similarity to cluster representatives
	logger.info("Excluding proteins highly similar to the cluster representative...")
	clusters, _ = cf.apply_repfilter(clusters, config.validated_clustering_options.representative_filter, config.cpu_cores)
	# Save clusters to TSV file
	repfiltered_clusters_outfile = fo.join_paths(clustering_dir, ["repfiltered_clusters.tsv"])
	sc.write_clusters_tsv(clusters, repfiltered_clusters_outfile)

	#logger.info(f"Removed {len(repfiltered_seqids)} sequences.")
	#logger.info(f"Identified {len(singletons)} singletons.")
	#logger.info(f"Remaining sequences after representative and singleton pruning: {clustered_sequences}")

	# To apply the intrafilter, we need to redetermine the minimizers for a subset of the sequences
	# Using SeqIO.index_db() to create on-disk SQLite3 db to retrieve sequences
	index_file = fao.index_fasta_ondisk(distinct_protein_file_sorted)

	logger.info("Excluding proteins highly similar to other clustered sequences...")
	clusters = cf.apply_intrafilter(clusters, index_file, config.validated_clustering_options.word_size, config.validated_clustering_options.window_size, config.validated_clustering_options.intra_filter, config.cpu_cores)

	# Save clusters to TSV file
	intrafiltered_clusters_outfile = fo.join_paths(clustering_dir, ["intrafiltered_clusters.tsv"])
	sc.write_clusters_tsv(clusters, intrafiltered_clusters_outfile)

	# Create a FASTA file with the remaining sequences in the clusters
	logger.info("Creating a FASTA file with the remaining sequences in the clusters...")
	clusters_outfasta = fo.join_paths(clustering_dir, ["filtered_clusters.fasta"])
	cf.save_cluster_sequences(clusters, index_file, clusters_outfasta)
	logger.info(f"Saved clustered sequences to {clusters_outfasta}")

	# Create directory for the final alignment
	alignment_dir = fo.join_paths(temp_directory, ["final_alignment"])
	fo.create_directory(alignment_dir)
	logger.info(f"Created the {alignment_dir} folder to store the results fo the final alignment with DIAMOND.")

	# Define path to DIAMOND
	### blastp_path = fo.join_paths(config.blast_path, [gct.BLASTP_ALIAS])

	# Create a DIAMOND database
	logger.info(f"Creating a DIAMOND database based on {clusters_outfasta}")
	diamond_db = fo.join_paths(alignment_dir, ["protein_db"])
	bw.make_diamond_db(clusters_outfasta, diamond_db)
	logger.info(f"Created DIAMOND database in {diamond_db}")

	# Align remaining protein against DIAMOND database
	diamond_outfile = fo.join_paths(alignment_dir, ["diamond_results.tsv"])
	bw.run_diamond(clusters_outfasta, diamond_db, diamond_outfile, config.cpu_cores)

	# Filter the results based on the BSR threshold
	# Do a first pass to get the self-scores
	self_scores = sm.extract_self_scores(diamond_outfile)
	final_excluded = sm.apply_bsr(diamond_outfile, self_scores, config.blast_score_ratio)

	# Get the seqids for the selected representative alleles
	selected_proteins = set(self_scores.keys()) - final_excluded

	# Get one of the distinct DNA sequences per distinct protein selected as representative
	schema_seqids = set()
	for seqid in selected_proteins:
		unhexed_seqid = binascii.unhexlify(seqid)
		alleles = distinct_proteins_hashtable[unhexed_seqid]
		selected_allele = bytes(alleles[:32])
		selected_allele_seqid = distinct_dna_hashtable[binascii.unhexlify(selected_allele)][0]
		schema_seqids.add((selected_allele, selected_allele_seqid))

	# Create file with the schema representative sequences
	# Index FASTA file with distinct DNA sequences
	dna_index_file = fao.index_fasta_ondisk(distinct_dna_file)

	loci_representatives = os.path.join(alignment_dir, "representative_alleles.fasta")
	with open(loci_representatives, "wb", buffering=4 * 1024 *1024) as outfile:
		dna_index = fao.fasta_index_handle(dna_index_file)
		for seqid in schema_seqids:
			# Get allele sequence
			allele_sequence = dna_index.get_raw(seqid[0].decode())
			outrecord = b">%b\n%b" % (seqid[1], allele_sequence.split(b"\n", 1)[1])
			outfile.write(outrecord)

	# Create schema directory and FASTA files
	logger.info(f"Creating schema seed with {len(schema_seqids)} loci in {config.output_directory}")
	schema_directory = create_schema_structure(loci_representatives, config.output_directory, config.schema_name)

	return schema_directory, temp_directory


def main(config):
	"""Create a wgMLST schema seed.

	Parameters
	----------
	input_files : str
		Path to the directory that contains the input FASTA files.
		Alternatively, a single file with a list of paths to FASTA
		files, one per line.
	output_directory : str
		Output directory where the process will store intermediate
		files and create the schema seed.
	schema_name : str
		Name given to the folder that will store the schema seed files.
	ptf_path : str
		Path to the Prodigal training file.
	blast_score_ratio : float
		BLAST Score Ratio value.
	minimum_length : int
		Minimum sequence length. Coding sequences shorter than this
		value are excluded.
	translation_table : int
		Genetic code used to predict genes and to translate coding
		sequences.
	size_threshold : float
		CDS size variation threshold. Added to the schema's config
		file and used to identify alleles with a length value that
		deviates from the locus length mode during the allele calling
		process.
	word_size : int
		K-mer size used during minimizer clustering.
	window_size : int
		Number of consecutive k-mers included in each window to
		determine a minimizer.
	clustering_similarity :float
		Minimum decimal proportion of shared distinct minimizers for
		a sequence to be added to a cluster.
	representative_filter : float
		Clustered sequences are excluded if they share this proportion
		of distinct minimizers with the cluster representative.
	intra_filter : float
		Clustered sequences are excluded if they share this proportion
		of distinct minimizers with another clustered sequence of equal
		or greater length.
	cpu_cores : int
		Number of CPU cores used to run the process.
	blast_path : str
		Path to the BLAST executables.
	cds_input : bool
		If provided, input is a single or several FASTA files with
		coding sequences (skips gene prediction and CDS extraction).
	pyrodigal_mode : str
		Pyrodigal running mode ("single" or "meta").
	no_cleanup : bool
		If provided, intermediate files generated during process
		execution are not removed at the end.
	"""
	# Sort paths to FASTA files
	config.input_path = im.sort_iterable(config.input_path, sort_key=lambda x: x.lower())
	schema_directory, temp_directory = create_schema_seed(config)

	# Copy Pyrodigal Training File (PTF) to schema directory
	if config.gene_predictor == "pyrodigal" and config.validated_gene_prediction_options.pyrodigal_training_file is not None:
		fo.copy_file(config.validated_gene_prediction_options.pyrodigal_training_file, schema_directory)
		logger.info(f"Copied Pyrodigal training file to {schema_directory}")

	# Create file with loci mode values
	cf.compute_loci_modes(schema_directory)

	# Write schema config file
	schema_config = cf.write_schema_config(config, gct.__version__, schema_directory)
	logger.info(f"Wrote schema config values to {schema_config[1]}")

	# Create the file with the list of genes/loci
	cf.write_gene_list(schema_directory)
	logger.info(f"Wrote list of loci to {os.path.join(schema_directory, gct.GENE_LIST_BASENAME)}")

	# Remove temporary files
	if config.no_cleanup is False:
		exists = fo.delete_directory(temp_directory)
