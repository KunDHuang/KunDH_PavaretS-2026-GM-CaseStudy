#! /usr/bin/env python3
from Bio import AlignIO
from collections import namedtuple
import multiprocessing as mp
from Bio import SeqIO, Seq
from collections import Counter
import os


class SeqStats(Seq.Seq):
    """A class to compute various statistics of a DNA sequence."""
    def __init__(self, seq: str):
        super().__init__(seq.upper())

    @property
    def gap_ratio(self) -> float:
        """Calculate the ratio of gaps in the sequence."""
        gap_count = self.count('-') + self.count('N')
        return gap_count / len(self) if self else None


def get_seq_by_id(alignment: AlignIO.MultipleSeqAlignment, seq_id: str):
    if not alignment or not seq_id:
        return None
    if seq_id not in [record.id for record in alignment]:
        return None
    
    for record in alignment:
        if record.id == seq_id:
            return str(record.seq)
    

def multi_map(w,f,l) -> list:
    """
    multiprocessor is a function taking an integer(number of processor), a defined function,
    and a list of works as arguments. 
    """
    # This is to multiprocess command line on shell
    pool = mp.Pool(processes = w)
    return pool.map(f,l)

def scan_paired_sequences(args):
    seq1, seq2 = args
    """Scan two sequences and return the number of differences."""
    if len(seq1) != len(seq2):
        raise ValueError("Sequences must be of the same length to compare.")
    
    site_idx = 0
    # preallocate list to avoid dict overhead; index by site_idx
    mut_list = [0] * len(seq1)
    # mut_list = []
    for ref_site, alt_site in zip(seq1, seq2):
        # Mutation = namedtuple('Mutation', ['ref', 'alt'])
        # skip gaps and Ns
        if ref_site != alt_site:
            if ref_site != "-" and alt_site != "-" and ref_site != "N" and alt_site != "N":
                mut = "{}/{}".format(ref_site, alt_site)
            else:
                mut = 0
        else:
            mut = 0
        mut_list[site_idx] = mut
        site_idx += 1
    return mut_list
    
def concatenate_seqs(seq_ids, seq_dict):
    concatenated_seq = ""
    for seq_id in seq_ids:
        seq = seq_dict.get(seq_id, "")
        concatenated_seq += seq
    return concatenated_seq    

def analyze_sequence(seq_record):
    # GC content
    gc_content = gc_fraction(seq_record.seq)
    
    # Codon usage (assuming coding sequence)
    sequence = str(seq_record.seq)
    if len(sequence) % 3 == 0:  # Check if length is divisible by 3
        codons = [sequence[i:i+3] for i in range(0, len(sequence), 3)]
        codon_counts = Counter(codons)
        
        # Calculate codon frequencies
        total_codons = sum(codon_counts.values())
        codon_frequencies = {codon: count/total_codons 
                           for codon, count in codon_counts.items()}
    else:
        print("Warning: Sequence length not divisible by 3")
        codon_frequencies = {}
    
    return {
        'gc_content': gc_content,
        'codon_counts': codon_counts,
        'codon_frequencies': codon_frequencies
    }
    
class RangeDict(dict):
    """
    Initialize a range-keyed dictionary. Caution: left open and right open intervals
    """
    def __getitem__(self, item):
        if not isinstance(item, tuple): 
            for key in self:
                if item >= float(key[0]) and item <= float(key[1]):
                    return self[key]
            raise KeyError(item)
        else:
            return super().__getitem__(item)    
        
def embl_parse_gene_order(embl_file: str) -> list:
    """Parse an EMBL file to extract the order of gene names, start and end position of a gene.

    Args:
        embl_file (str): Path to the EMBL file.

    Returns:
        list: a list of dictionaries {position: (start, end), label: gene_name, locus_tag: locus_tag}.
    """
    gene_coordinate = {}
    gene_list = []
    try:
        with open(embl_file, 'r') as file:
            for line in file:
                if line.startswith('FT'):
                    parts = line.split()
                    gene_list.append(parts)
        for i in range(2, len(gene_list), 3):
            pos_3 = i
            pos_2 = i - 1
            pos_1 = i - 2
            gene_pos = gene_list[pos_1][-1].split('..')
            gene_pos = (int(gene_pos[0]), int(gene_pos[1]))
            gene_name = gene_list[pos_2][-1].split('=')[-1]
            locus_tag = gene_list[pos_3][-1].split('=')[-1]
            gene_coordinate[(gene_pos[0] - 1, gene_pos[1])] = {'position': gene_pos,
                                                               'range': ((gene_pos[0] - 1, gene_pos[1])),
                                                               'label': gene_name,
                                                               'locus_tag': locus_tag}
        
        return RangeDict(gene_coordinate)

    except FileNotFoundError:
        print(f"Error: The file {embl_file} was not found.")
        return {}
    except Exception as e:
        print(f"An error occurred while parsing the EMBL file: {e}")
        return {}

def make_file_dict(file_list: list, file_suffix: str = ".fa.aln") -> dict:
    """Create a dictionary mapping file basenames to their full paths.

    Args:
        file_list (list): List of file paths.

    Returns:
        dict: A dictionary with basenames as keys and full paths as values.
    """
    file_dict = {}
    for file_path in file_list:
        basename = os.path.basename(file_path)
        file_dict[basename.replace(file_suffix, "")] = file_path
    return file_dict

def split_sequence_into_codons(sequence: str) -> dict:
        """
        Split a DNA sequence codon by codon and return a dictionary where the range of each first and third codon
        is the key and the codon is the value.

        Args:
            sequence (str): DNA sequence to be split.

        Returns:
            dict: A dictionary with ranges as keys and codons as values.
        """
        codon_dict = {}
        for i in range(0, len(sequence) - 2, 3):
            codon = sequence[i:i+3]
            codon_range = (i, i + 2)  # 0-based range for left and right both open range
            codon_dict[codon_range] = codon
        return codon_dict

if __name__ == "__main__":
    # Example usage of embl_parse_gene_order
    embl_file = "/vol/projects/psivapor/projects/2024/2025/Marco_2025/Roary/Corrected_Roary_Rerun/HQ_mag/t__SGB714/t__SGB714__CD_99_ID_97/core_alignment_header.embl"

    
if __name__ == "__main__":
    # Example usage of embl_parse_gene_order
    embl_file = "/vol/projects/psivapor/projects/2024/2025/Marco_2025/Roary/Corrected_Roary_Rerun/HQ_mag/t__SGB714/t__SGB714__CD_99_ID_97/core_alignment_header.embl"
    gene_order = embl_parse_gene_order(embl_file)
    print(gene_order[1121066])
    