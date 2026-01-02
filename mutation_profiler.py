#!/usr/bin/env python3

import sys
from Bio import AlignIO, SeqIO
import os
from Bio.Seq import Seq
from collections import defaultdict
import numpy as np
from ..utils.utils import get_seq_by_id, scan_paired_sequences, multi_map, embl_parse_gene_order, make_file_dict, split_sequence_into_codons
from ..utils.utils import RangeDict, SeqStats
import pandas as pd
import glob

def count_variable_sites(aln_object):
    """Count the number of variable sites in a block of an alignment."""
    count = 0
    for col_idx in range(aln_object.get_alignment_length()):
        column = set(aln_object[:, col_idx])
        column.discard('-')  # Exclude gaps
        column.discard('N')  # Exclude ambiguous bases
        if len(column) > 1:
            count += 1
    return count

class ProfileMutation:
    def __init__(self, seq_alignment_fna: str):
        """
        Initializes the ProfileMutation class with a sequence alignment file.
        """
        self.seq_alignment_fna = seq_alignment_fna

    def parse_fasta(self):
        alignment = AlignIO.read(self.seq_alignment_fna, "fasta")
        # Make all sequence letters uppercase
        for record in alignment:
            record.seq = record.seq.upper()
        return alignment
        
    def variable_sites(self, window_size: int, step_size: int):
        """
        Profiles variable sites in a sequence alignment using a sliding window approach.

        Parameters:
        window_size (int): The size of the sliding window.
        step_size (int): The step size for the sliding window.

        Returns:
        list: A list of the count of variable sites across the alignment.
        
        Algorithm:
        1. Move a window of specified size across the alignment in steps.
        2. For each window position, count the number of variable sites (positions with more than one nucleotide variant).
        3. Store the count of variable sites for each window position paired with site index in the alignment (e.g., [(1, 2), (2, 2)]).
        4. Average the counts across all site indices to get a final profile of variable sites.
        5. Return the list of averaged variable site counts.
        """
        # create sliding windows over the columns of the alignment
        
        alignment = self.parse_fasta()
        windows = []
        alignment_length = alignment.get_alignment_length()

        # if alignment shorter than window, keep single full-length window
        if alignment_length <= window_size:
            aln_block = alignment[:, 0:alignment_length]
            aln_block_var_sites = count_variable_sites(aln_block)
            windows.append(zip((range(0, alignment_length), [aln_block_var_sites]*alignment_length)))
        else:
            # generate windows of size `window_size` stepping by `step_size`
            for start in range(0, alignment_length - window_size + 1, step_size):
                end = start + window_size
                aln_block = alignment[:, start:end]
                aln_block_var_sites = count_variable_sites(aln_block)
                windows.append(zip(range(start, end), [aln_block_var_sites]*window_size))

        # keep windows for later use
        self.windows = windows
        site_var_counts = defaultdict(list)
        for window in windows:
            for site_idx, var_count in window:
                site_var_counts[site_idx].append(var_count)
        
        site_var_counts = {site: np.mean(counts) for site, counts in site_var_counts.items()}
        return site_var_counts
    
    def temporal_mutations(self, nproc: int = 1, temporal_order: list = None) -> pd.DataFrame:
        """Profile temporal mutations in the alignment.

        Args:
            temporal_order (list, optional): A list of sequence IDs in the desired temporal order. Defaults to None.

        Returns:
            dict: A dictionary with mutation profiles for each sequence against the reference (the initial time point).
        
        Algorithm:
        1. Parse the alignment to get the sequences.
        2. If a temporal order is provided, reorder the sequences accordingly; otherwise, use the order in the alignment.
        3. Use the first sequence as the reference, and compare each subsequent sequence to the reference.
        4. For each sequence, identify mutations (differences from the reference) and record their positions.
        5. Store the mutation profiles in a dictionary, with sequence IDs as keys and sub-dictionaries as values (e.g., {seq_id: {pos: (ref_base, alt_base)}}).
        6. Return the dictionary of mutation profiles.
        """
        alignment = self.parse_fasta()
        
        if not temporal_order:
            temporal_order = [record.id for record in alignment]

        refseq_header = temporal_order[0]
        refseq = get_seq_by_id(alignment, refseq_header)
        params = [(refseq, get_seq_by_id(alignment, temporal_seq_header)) for temporal_seq_header in temporal_order[1:]]
        multi_map_results = multi_map(nproc, scan_paired_sequences, params)
        self.temporal_mut_dict = {temporal_order[1:][i]: multi_map_results[i] for i in range(len(temporal_order[1:]))}
        
        # Convert the temporal mutation dictionary into a DataFrame
        temporal_mut_df = pd.DataFrame.from_dict(self.temporal_mut_dict, orient='index').transpose()
        temporal_mut_df.insert(0, "site", range(alignment.get_alignment_length()))
        # Remove rows where None occurs in all columns except for the first column
        temporal_mut_df = temporal_mut_df.loc[~(temporal_mut_df.iloc[:, 1:] == 0).all(axis=1)]
        # Store the DataFrame as an attribute for later use
        self.temporal_mut_df = temporal_mut_df
  
        return self.temporal_mut_df


    def temporal_mutations_typing(self,
                                  embl_file: str,
                                  core_gene_dir: str,
                                  nproc: int = 1,
                                  output_var_genes: bool = False,
                                  temporal_order: list = None,
                                  temporal_mutation_file: str = None) -> pd.DataFrame:
        """Profile temporal mutations and assess mutation types (synonymous or non-synonymous).

        Args:
            embl_file (str): Path to the EMBL file containing the order of core genes in the alignment (one of output files from roary).
            core_gene_dir (str): Directory containing core gene sequences in FASTA format (headers must match those in the core genome alignment).
            nproc (int, optional): The number of processors to use. Defaults to 1.
            temporal_order (list, optional): A list of sequence IDs in the desired temporal order. Defaults to None.
            temporal_mutation_file (str, optional): Path to the precomputed temporal mutation file. Defaults to None.

        Returns:
            pd.DataFrame: A dictionary of mutation profiles and mutation type for each sequence against the reference (the initial time point).
        
        Algorithm:
        1. Generate plain temporal mutation profiles using the `temporal_mutations` method if temporal_mutation_file is None.
        2. From the result of 2., take 1) variable position; 2) the strain carrying the mutation on that position; 3) the corresponding subsitions.
        3. Find the gene in which the position falls using the EMBL file.
        4. Extract the corresponding core gene sequence from the core gene directory.
        5. Determine the mutation type (synonymous or non-synonymous) by comparing the codons before (reference) and after the mutation (variant-carrying strain).
        6. Store the mutation types in the DataFrame.
        7. Return the DataFrame with mutation profiles and types, such as A/T/Syn (Syn -> Synonymous) or C/G/Nsyn (Nsyn -> Non-synonymous).
        """
        alignment = self.parse_fasta()
        if not temporal_order:
            temporal_order = [record.id for record in alignment]
        refseq_header = temporal_order[0]

        
        if temporal_mutation_file is None:
            temporal_mut_df = self.temporal_mutations(nproc=nproc, temporal_order=temporal_order)
        else:
            temporal_mut_df = pd.read_csv(temporal_mutation_file,
                                          sep = "\t",
                                          index_col = False)
        sites = temporal_mut_df['site'].tolist()
        strains = temporal_mut_df.columns.tolist()[1:]
        gene_coord = embl_parse_gene_order(embl_file)
        core_gene_files = glob.glob(core_gene_dir + "/*")
        core_gene_file_dict = make_file_dict(core_gene_files, file_suffix = ".fa.aln")
        matrix = []
        var_gene_matrix = []
        for site in sites:
            typed_site_list = []
            for strain in strains:                                                            
                target_gene_name = gene_coord[site]["label"]                                   
                target_gene_pos = gene_coord[site]["position"]                                
                rescale_target_gene_pos = (0, target_gene_pos[1] - target_gene_pos[0])       #left open, right open
                rescale_site = site - target_gene_pos[0] + 1                                  
                if rescale_site >= rescale_target_gene_pos[1]:
                    rescale_site = rescale_target_gene_pos[1]
                
                substitution = temporal_mut_df.loc[temporal_mut_df['site'] == site, strain].values[0]
                core_gene_file = core_gene_file_dict.get(target_gene_name, None)
                # Read the core gene alignment file into a dictionary
                if core_gene_file:
                    core_gene_dict = {record.id: record.seq for record in SeqIO.parse(core_gene_file, "fasta")}
                else:
                    core_gene_dict = {}
                if substitution != 0 and substitution != "0":
 
                    refseq = core_gene_dict.get(refseq_header, None)
                    varseq = core_gene_dict.get(strain, None)
                    refseq_codons = RangeDict(split_sequence_into_codons(str(refseq)))
                    varseq_codons = RangeDict(split_sequence_into_codons(str(varseq)))
                    try:
                        refseq_target_codon = Seq(refseq_codons[rescale_site])
                        varseq_target_codon = Seq(varseq_codons[rescale_site])

                        if refseq_target_codon.count('-') == 0 and varseq_target_codon.count('-') == 0 and refseq_target_codon.count('N') == 0 and varseq_target_codon.count('N') == 0:
                            refseq_aa = str(refseq_target_codon.translate(table = 11))
                            varseq_aa = str(varseq_target_codon.translate(table = 11))
                            # print(site, refseq_header, strain, target_gene_name, substitution)
                            # print(site, target_gene_pos, rescale_site, rescale_target_gene_pos) 
                            # print(refseq_target_codon, varseq_target_codon)
                            if refseq_aa == varseq_aa:
                                mutation_type = "Syn"
                            else:
                                mutation_type = "Nsyn"
                            codon_alt = f"{refseq_aa}/{varseq_aa}"    
                            if output_var_genes:
                                refseq_gap_ratio = SeqStats(refseq).gap_ratio
                                varseq_gap_ratio = SeqStats(varseq).gap_ratio

                                var_gene_matrix.append([site,
                                                        rescale_site,
                                                        target_gene_name,
                                                        refseq_header,
                                                        strain,
                                                        target_gene_pos[0],
                                                        target_gene_pos[1],
                                                        substitution,
                                                        codon_alt,
                                                        mutation_type,
                                                        refseq.__str__(),
                                                        varseq.__str__(),
                                                        refseq_gap_ratio,
                                                        varseq_gap_ratio])
                                
                                var_gene_df = pd.DataFrame(var_gene_matrix,
                                                           columns = ["site_on_genome",
                                                                        "site_on_gene",
                                                                        "gene_name",
                                                                        "ref_strain",
                                                                        "var_strain",
                                                                        "gene_start",
                                                                        "gene_end",
                                                                        "substitution",
                                                                        "codon_alteration",
                                                                        "mutation_type",
                                                                        "refseq",
                                                                        "varseq",
                                                                        "refseq_gap_ratio",
                                                                        "varseq_gap_ratio"])
                                
                            else:
                                var_gene_df = None
                            
                            typed_site = "{}/{}|{}/{}|{}".format(substitution.split('/')[0],
                                                        substitution.split('/')[1],
                                                        refseq_target_codon,
                                                        varseq_target_codon,
                                                        mutation_type)
                    except Exception as e:
                        print("KeyError encountered. Details:")
                        # print("rescale_site:", rescale_site)
                        # print("site:", site)
                        # print("rescale_target_gene_pos:", rescale_target_gene_pos)
                        # print("target_gene_name:", target_gene_name)
                        print(f"Error processing MAG: {strain}; \n{target_gene_name}: {e}; site: {site}; rescale_site: {rescale_site}; target_gene_pos: {target_gene_pos}; rescale_target_gene_pos: {rescale_target_gene_pos}",
                              file=sys.stderr)
                        typed_site = "-"
                else:
                    typed_site = 0
                typed_site_list.append(typed_site)
            matrix.append(typed_site_list)
        typed_mutation_df = pd.DataFrame(matrix, columns = strains)  
        typed_mutation_df.insert(0, "site", sites)
        self.typed_mutation_df = typed_mutation_df
        if var_gene_df is not None:
            return typed_mutation_df, var_gene_df
        else:
            return typed_mutation_df


if __name__ == "__main__":
    pass