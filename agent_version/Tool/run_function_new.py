import pandas as pd
import re
import os
import math
import numpy as np
from functools import lru_cache
from api_gene_name_tool import gene_name_search
from api_cDNA_name import parse_cdna
from api_find_position_acid import FastaReader
from typing import List, Tuple, Optional, Any, Dict
from api_protein_varinat import ProteinVariantParser
from api_codon_NM_to_protein import protein_normalized
from api_g_dna_read import classify_g_variant, find_g, process_gdna_input
from script_api_cdna_protein_method_script import process_cdna_input, process_protein_list
from api_nm_function_used import classify_m_variant, find_m, process_m_variants
from api_get_seq_information_cmd import get_gff, define_cdna_range, seq_to_c
from pyliftover import LiftOver
import copy


# ---- Cached file readers for performance ----
@lru_cache(maxsize=2)
def _cached_read_csv(filepath, sep, low_memory=False):
    """Cached CSV reader to avoid re-reading large files (GFF: 4.2M rows, GENCODE)"""
    return pd.read_csv(filepath, sep=sep, low_memory=low_memory)


def _read_gff_cached(gff_file):
    """Read GFF file with caching"""
    return _cached_read_csv(gff_file, ' ', low_memory=False)


def _read_gencode_cached(gencode_file):
    """Read GENCODE file with caching"""
    return _cached_read_csv(gencode_file, '\t', low_memory=False)


def filter_df_start_end(x):
    if x is None:
        return None
    return x[x["Start"]<=x["End"]]


def normalize_variant(type, chrom, start, end, ref, alt):
    if type == "dup":
        new_alt = alt

        if new_alt[0] != new_alt[-1]:
            return chrom, start, end, ref, alt

        while (new_alt[0] == new_alt[-1]):
            start = start - 1
            end = start + len(alt) - 1
            new_alt = reader.get_sequence(chrom, start, end)

        new_ref = new_alt[0]


        return chrom, start, start + 1, new_ref, new_alt

    if type == "del":
        new_ref = ref

        if new_ref[0] != new_ref[-1]:
            return chrom, start, end, ref, alt

        while (new_ref[0] == new_ref[-1]):
            start = start - 1
            end = start + len(ref) - 1
            new_ref = reader.get_sequence(chrom, start, end)

        new_alt = new_ref[0]

        return chrom, start + 1, end, new_ref, new_alt

    if type == "ins":
        new_alt = alt

        if new_alt[0] != new_alt[-1]:
            return chrom, start, end, ref, alt


        while (new_alt[0] == new_alt[-1]):
            start = start - 1
            new_alt = reader.get_sequence(chrom, start) + new_alt[:-1]
        new_ref = new_alt[0]

        return chrom, start, start + 1, new_ref, new_alt

    if type == "delins":
        return chrom, start, end, ref, alt

    if type == "inv":
        return chrom, start, end, ref, alt

def tandem_normalize_variant(type, chrom, start, end, ref, alt, strand, repeat_count_, ori_count, repeat_seq):
    if type == "dup":
        new_alt = alt

        if strand == "+":

            if new_alt[0] != new_alt[-1]:
                start = start - 1
                return chrom, start, start + 1, ref, alt

            while (new_alt[0] == new_alt[-1]):
                start = start - 1
                end = start + len(alt) - 1
                new_alt = reader.get_sequence(chrom, start, end)
        if strand == "-":
            if new_alt[0] != new_alt[-1]:
                return chrom, start-1, start, ref, alt

            if new_alt[0] == new_alt[-1]:
                start = start - len(alt) + 1
            while (new_alt[0] == new_alt[-1]):
                start = start - 1
                end = end - 1
                new_alt = reader.get_sequence(chrom, start, end)

        new_ref = new_alt[0]


        return chrom, start, start + 1, new_ref, new_alt

    if type == "del":
        new_ref = ref

        if strand == "+":
            if new_ref[0] != new_ref[-1]:
                end = end + len(repeat_seq)*(ori_count-repeat_count_) - 1
                return chrom, start, end, ref, alt

            while (new_ref[0] == new_ref[-1]):
                start = start - 1
                end = start + len(repeat_seq)*(ori_count-repeat_count_)
                new_ref = reader.get_sequence(chrom, start, end)
                #print("new_ref", new_ref, start, end, "\n", repeat_seq)

            new_alt = new_ref[0]

            return chrom, start + 1, end, new_ref, new_alt

        elif strand == "-":
            # Negative strand processing
            #print(new_ref)

            if new_ref[0] != new_ref[-1]:
                #print(start, end)

                #print("++++", reader.get_sequence(chrom, start, end))

                start = start - len(repeat_seq)*(ori_count) + 1  # Adjust left for negative strand
                return chrom, start, (start + len(repeat_seq)*(ori_count-repeat_count_)-1) , ref, alt

            # Negative strand needs comparison and extension from the right side
            if new_ref[0]== new_ref[-1]:
                start = start - len(repeat_seq)*(ori_count-repeat_count_) + 1
                #print(start, end)

            while (new_ref[0] == new_ref[-1]):
                start = start - 1
                end = end - 1
                #print("########",start, end)

                new_ref = reader.get_sequence(chrom, start, end)
                #print("----", start, end, new_ref)

            new_alt = new_ref[-1]  # Negative strand keeps the last base

            return chrom, start + 1, end, new_ref, new_alt


    if type == "ins":
        new_alt = alt

        if new_alt[0] != new_alt[-1]:
            return chrom, start, end, ref, alt


        while (new_alt[0] == new_alt[-1]):
            start = start - 1
            new_alt = reader.get_sequence(chrom, start) + new_alt[:-1]
        new_ref = new_alt[0]

        return chrom, start, start + 1, new_ref, new_alt

    if type == "delins":
        return chrom, start, end, ref, alt


def complement_base(b):
    _comp = {'A': 'T', 'T': 'A', 'C': 'G', 'G': 'C', 'N': 'N'}
    if not b:
        return b
    b = str(b).upper()
    return _comp.get(b, b)  # unknown bases left as-is

# def search_genes_in_gencode(genesymbol, gencode_file="../hg38_database/Gencode_proteincoding_geneinfo_38.txt"):
#     """
#     Search for a gene in the GENCODE file and return chromosome position info
#
#     Parameters:
#     genesymbol (str): Gene symbol to search for
#     gencode_file (str): GENCODE file path
#
#     Returns:
#     pandas.DataFrame: DataFrame containing gene position info
#     """
#     # Step 1: Search for related gene names
#     related_genes = gene_name_search(genesymbol)
#     related_genes = [related_genes[0][1]] + related_genes[0][2]
#
#     print(f"Related gene names found: {related_genes}")
#     print(f"Related gene names found: {related_genes}")
#
#     try:
#         # Read GENCODE file (read once for efficiency)
#         gencode_df = pd.read_csv(gencode_file, sep='\t')
#     except FileNotFoundError:
#         print(f"Error: GENCODE file not found {gencode_file}")
#         return pd.DataFrame()
#     except Exception as e:
#         print(f"Error reading GENCODE file: {e}")
#         return pd.DataFrame()
#
#     # Iterate through each related gene
#     for gene_ in related_genes:
#         try:
#             # Search for this gene in the gene_name column
#             mask = gencode_df['gene_name'] == gene_
#             result_df = gencode_df[mask].copy()
#
#             if result_df.empty:
#                 print(f"Gene not found in GENCODE file: {gene_}")
#                 continue  # Continue to next gene
#             else:
#                 # Select required columns
#                 result_df = result_df[['seqname', 'start', 'end', 'gene_name', 'gene_id']]
#                 result_df = result_df.rename(columns={'seqname': 'chr'})
#
#                 # Sort by chromosome and start position
#                 result_df = result_df.sort_values(['chr', 'start'])
#
#                 print(f"Found {len(result_df)} matching gene records: {gene_}")
#                 return result_df  # Return immediately after finding
#
#         except Exception as e:
#             print(f"Error processing gene {gene_}: {e}")
#             continue
#
#     # If no results found after loop
#     print(f"Warning: No related genes found in GENCODE file {related_genes}")
#     return pd.DataFrame()

def search_genes_in_gencode(genesymbol, gencode_file="Gencode_proteincoding_geneinfo_38.txt"):
    """
    Search for a gene in the GENCODE file and return position info for all related genes

    Parameters:
    ----------
    genesymbol : str
        Gene symbol to search
    gencode_file : str
        GENCODE file path

    Returns:
    -------
    pandas.DataFrame
        DataFrame containing all matching gene position info (may be empty)
    """

    # Step 1: Search for related gene names
    related_genes = gene_name_search(genesymbol)
    related_genes = [related_genes[0][1]] + related_genes[0][2]

    #print(f"Related gene names found: {related_genes}")


    # Step 2: Try to read GENCODE file (read once, cached)
    try:
        gencode_df = _read_gencode_cached(gencode_file)
    except FileNotFoundError:
        #print(f"Error: GENCODE file not found {gencode_file}")
        return pd.DataFrame()
    except Exception as e:
        print(f"Error reading GENCODE file: {e}")
        return pd.DataFrame()

    # Step 3: Store all matching results
    all_results = []

    # Step 4: Iterate through all related genes for matching
    for gene_ in related_genes:
        try:
            mask = gencode_df['gene_name'] == gene_
            result_df = gencode_df[mask].copy()

            if result_df.empty:
                print(f"Warning: Gene not found in GENCODE file: {gene_}")
                continue

            # Select necessary columns and normalize
            result_df = result_df[['seqname', 'start', 'end', 'gene_name', 'gene_id']].rename(columns={'seqname': 'chr'})

            all_results.append(result_df)
            #print(f"Found {len(result_df)} records: {gene_}")


        except Exception as e:
            print(f"Warning: Error processing gene {gene_}: {e}")
            continue

    # Step 5: Merge all results
    if all_results:
        combined_df = pd.concat(all_results, ignore_index=True)
        combined_df = combined_df.sort_values(['chr', 'start']).reset_index(drop=True)
        #print(f"Total found {len(combined_df)} gene records")

        return combined_df
    else:
        print(f"Warning: No related genes found in GENCODE file: {related_genes}")
        return pd.DataFrame()


def get_gene_regions(genesymbol, gencode_file="../hg38_database/Gencode_proteincoding_geneinfo_38.txt"):
    """
    Get chromosome region info for a gene

    Parameters:
    genesymbol (str): Gene symbol to search
    gencode_file (str): GENCODE file path

    Returns:
    list: List of dictionaries containing gene region info
    """
    result_df = search_genes_in_gencode(genesymbol, gencode_file)

    if result_df.empty:
        return []

    # Convert to dictionary list format
    regions = []
    for _, row in result_df.iterrows():
        region_info = {
            'chr': row['chr'],
            'start': row['start'],
            'end': row['end'],
            'gene_name': row['gene_name'],
            'gene_id': row['gene_id']
        }
        regions.append(region_info)

    return regions


def find_transcripts_by_region(result_df, gff_file="../hg38_database/refactored_gff_simple.txt"):
    """
    Search for related transcripts in GFF file by chromosome region

    Parameters:
    result_df (pd.DataFrame): DataFrame containing gene region info
    gff_file (str): GFF file path

    Returns:
    pd.DataFrame: DataFrame containing related transcript info
    """
    try:
        # Read GFF file (cached)
        gff_df = _read_gff_cached(gff_file)

    except FileNotFoundError:
        print(f"Error: GFF file not found {gff_file}")
        return pd.DataFrame()
    except Exception as e:
        print(f"Error reading GFF file: {e}")
        return pd.DataFrame()

    # Filter transcripts starting with NM_
    nm_transcripts = gff_df[gff_df['transcript_id'].str.startswith('NM_', na=False)]
    #print(f"Found {len(nm_transcripts)} transcripts starting with NM_")


    # Store all matching results
    all_matches = []

    # Iterate through each gene region
    for idx, gene_row in result_df.iterrows():

        chr_name = str(gene_row['chr'][3:])########## Remember to convert type
        gene_start = gene_row['start']
        gene_end = gene_row['end']
        gene_name = gene_row['gene_name']

        #print(f"\nSearching gene {gene_name} region: {chr_name}:{gene_start}-{gene_end}")


        # Search for related transcripts in GFF file
        # Condition: same chromosome, transcript region overlaps with gene region

        nm_transcripts['chromosome'] = nm_transcripts['chromosome'].astype(str)


        mask = (
                (nm_transcripts['chromosome'] == chr_name) &
                (nm_transcripts['end'] <= (gene_end+50000)) &
                (nm_transcripts['start'] >= (gene_start-70000))
        )

        matched_transcripts = nm_transcripts[mask].copy()

        if not matched_transcripts.empty:
            #print(f"  Found {len(matched_transcripts)} related NM transcripts")


            # Add source gene info
            matched_transcripts['source_gene_name'] = gene_name
            matched_transcripts['source_gene_start'] = gene_start
            matched_transcripts['source_gene_end'] = gene_end

            all_matches.append(matched_transcripts)
        else:
            pass


    if all_matches:
        # Merge all matching results
        final_result = pd.concat(all_matches, ignore_index=True)

        # # Deduplicate (multiple gene regions may match same transcript)
        # final_result = final_result.drop_duplicates(subset=['transcript_id', 'start', 'end'])
        #
        # print(f"\nTotal found {len(final_result)} unique NM transcript records")
        return final_result
    else:
        #print("No matching NM transcripts found")

        return pd.DataFrame()

def find_transcripts_by_genesymbol(result_df, gff_file="../hg38_database/refactored_gff_simple.txt"):
    """
    Search for related transcripts in GFF file by gene symbol

    Parameters:
    result_df (pd.DataFrame): DataFrame containing gene symbol info, needs 'gene_name' column
    gff_file (str): GFF file path

    Returns:
    pd.DataFrame: DataFrame containing related transcript info
    """
    try:
        # Read GFF file (cached)
        gff_df = _read_gff_cached(gff_file)
        #print(f"Successfully read GFF file, total {len(gff_df)} rows")

    except FileNotFoundError:
        print(f"Error: GFF file not found {gff_file}")
        return pd.DataFrame()
    except Exception as e:
        print(f"Error reading GFF file: {e}")
        return pd.DataFrame()

    # Filter transcripts starting with NM_
    nm_transcripts = gff_df[gff_df['transcript_id'].str.startswith('NM_', na=False)]
    #print(f"Found {len(nm_transcripts)} transcripts starting with NM_")


    # Extract gene symbol list from input DataFrame
    gene_symbols = result_df
    #print(f"Gene symbols to search: {gene_symbols}")


    # Store all matching results
    all_matches = []

    # Iterate through each gene symbol
    for gene_symbol in gene_symbols:
        #print(f"\nSearching transcripts for gene {gene_symbol}")


        # Search for related transcripts in GFF file
        # Condition: exact gene symbol match
        mask = (nm_transcripts['GeneSymbol'] == gene_symbol)
        matched_transcripts = nm_transcripts[mask].copy()

        if not matched_transcripts.empty:
            #print(f"  Found {len(matched_transcripts)} related NM transcripts")


            # Add source gene info
            matched_transcripts['source_gene_name'] = gene_symbol
            # Since searching by gene symbol, no specific region info, set NaN or get representative region from GFF
            matched_transcripts['source_gene_start'] = matched_transcripts.groupby('GeneSymbol')['start'].transform('min')
            matched_transcripts['source_gene_end'] = matched_transcripts.groupby('GeneSymbol')['end'].transform('max')

            all_matches.append(matched_transcripts)
        else:
            pass


    if all_matches:
        # Merge all matching results
        final_result = pd.concat(all_matches, ignore_index=True)
        #print(f"\nTotal found {len(final_result)} NM transcript records")

        return final_result
    else:
        #print("No matching NM transcripts found")

        return pd.DataFrame()


def analyze_transcript_results(transcript_df):
    """
    Analyze transcript results
    """
    if transcript_df.empty:
        #print("No transcript data to analyze")

        return

    #print("\n=== Transcript Analysis Results ===")

    #print(f"Total transcript records: {len(transcript_df)}")


    # Count unique transcript IDs
    unique_transcripts = transcript_df['transcript_id'].nunique()
    #print(f"Unique transcript count: {unique_transcripts}")


    # Statistics by gene
    gene_stats = transcript_df['GeneSymbol'].value_counts()
    #print(f"\nNumber of genes involved: {len(gene_stats)}")

    #print("Transcript count per gene:")

    for gene, count in gene_stats.head(10).items():  # Show top 10
        pass


    # Statistics by type
    type_stats = transcript_df['type'].value_counts()
    #print(f"\nRegion type distribution:")

    for type_name, count in type_stats.items():
        pass


    # Statistics by chromosome
    chr_stats = transcript_df['chromosome'].value_counts()
    #print(f"\nChromosome distribution:")

    for chr_num, count in chr_stats.items():
        pass


def calculate_each_cDNA(seq_info):
    # Need to convert numeric columns to int type
    # c_regions = (seq_info[:, 5].astype(int) - seq_info[:, 4].astype(int) + 1).astype(int)

    # Calculate length of each CDS region
    lengths = (seq_info[:, 5].astype(int) - seq_info[:, 4].astype(int) + 1).astype(int)

    # Calculate cumulative range
    starts = []
    ends = []
    current = 1

    for length in lengths:
        starts.append(int(current))
        ends.append(int(current + length - 1))
        current += length

    # Add to array
    seq_info = np.column_stack((seq_info, starts, ends))


    return seq_info


# # Complete usage workflow
# def complete_gene_analysis(genesymbol,
#                            gencode_file="../hg38_database/Gencode_proteincoding_geneinfo_38.txt",
#                            gff_file="refactored_gff_simple.txt"):
#     """
#     Complete gene analysis workflow
#     """
#     print(f"Start analyzing gene: {genesymbol}")
#     print("=" * 50)
#
#     # 1. Search gene region in GENCODE
#     from your_previous_code import search_genes_in_gencode  # Assume previous function is in the same file
#
#     gene_regions = search_genes_in_gencode(genesymbol, gencode_file)
#
#     if gene_regions.empty:
#         print(f"Region info not found for gene {genesymbol}")
#         return
#
#     print(f"\nFound {len(gene_regions)} gene regions")
#     print(gene_regions[['chr', 'start', 'end', 'gene_name']])
#
#     # 2. Search related transcripts in GFF file
#     transcripts = find_transcripts_by_region(gene_regions, gff_file)
#
#     if transcripts.empty:
#         print("No related transcripts found")
#         return
#
#     # 3. Analyze results
#     analyze_transcript_results(transcripts)
#
#     # 4. Return results
#     return {
#         'gene_regions': gene_regions,
#         'transcripts': transcripts
#     }

def find_intervals_containing(
    x: float,
    intervals: List[Tuple[float, float]],
    *,
    inclusive_left: bool = True,
    inclusive_right: bool = True,
    find_all: bool = False,
    return_index: bool = False
) -> Optional[Any]:
    """
    Find the interval containing x in intervals.

    Parameters:
      x: The number to find
      intervals: List of intervals, each is [start, end] or (start, end)
      inclusive_left: Whether left endpoint is inclusive (default True)
      inclusive_right: Whether right endpoint is inclusive (default True)
      find_all: If True, return all matching intervals; otherwise return first match
      return_index: If True, return (index, interval) or [(index, interval), ...]; otherwise return interval or [intervals]

    Returns:
      If not found, return None (or empty list when find_all=True).
      If find_all=False and return_index=False -> Return first matching interval or None
      If find_all=False and return_index=True  -> Return (index, interval) or None
      If find_all=True   and return_index=False -> Return list of intervals (may be empty)
      If find_all=True   and return_index=True  -> Return list of (index, interval) (may be empty)
    """
    matches = []

    for i, iv in enumerate(intervals):
        if len(iv) != 2:
            raise ValueError(f"Interval at index {i} is not length 2: {iv}")
        a, b = iv
        # ensure a <= b (if not guaranteed, process in order)
        if a <= b:
            left_ok = (x >= a) if inclusive_left else (x > a)
            right_ok = (x <= b) if inclusive_right else (x < b)
        else:
            # If user writes [b,a] etc., auto swap
            a, b = b, a
            left_ok = (x >= a) if inclusive_left else (x > a)
            right_ok = (x <= b) if inclusive_right else (x < b)

        if left_ok and right_ok:
            if return_index:
                matches.append((i, [a, b]))
            else:
                matches.append([a, b])
            if not find_all:
                break

    if find_all:
        return matches
    else:
        return matches[0] if matches else None


def format_amino_acid_change(codon_ref, codon_alt, pro_dex):
    """
    Format amino acid change to standard form: ref_amino_acid position alt_amino_acid
    Supports single-letter and three-letter codes

    Args:
        codon_ref: Reference codon (3-base string)
        codon_alt: Mutant codon (3-base string)
        pro_dex: Amino acid position (integer)

    Returns:
        Formatted amino acid change string (includes single-letter and three-letter representation)
    """
    # Codon to amino acid mapping dictionary (single-letter and three-letter)
    codon_table = {
        'TTT': ('F', 'Phe'), 'TTC': ('F', 'Phe'),
        'TTA': ('L', 'Leu'), 'TTG': ('L', 'Leu'),
        'TCT': ('S', 'Ser'), 'TCC': ('S', 'Ser'),
        'TCA': ('S', 'Ser'), 'TCG': ('S', 'Ser'),
        'TAT': ('Y', 'Tyr'), 'TAC': ('Y', 'Tyr'),
        'TAA': ('*', 'Ter'), 'TAG': ('*', 'Ter'),
        'TGT': ('C', 'Cys'), 'TGC': ('C', 'Cys'),
        'TGA': ('*', 'Ter'), 'TGG': ('W', 'Trp'),
        'CTT': ('L', 'Leu'), 'CTC': ('L', 'Leu'),
        'CTA': ('L', 'Leu'), 'CTG': ('L', 'Leu'),
        'CCT': ('P', 'Pro'), 'CCC': ('P', 'Pro'),
        'CCA': ('P', 'Pro'), 'CCG': ('P', 'Pro'),
        'CAT': ('H', 'His'), 'CAC': ('H', 'His'),
        'CAA': ('Q', 'Gln'), 'CAG': ('Q', 'Gln'),
        'CGT': ('R', 'Arg'), 'CGC': ('R', 'Arg'),
        'CGA': ('R', 'Arg'), 'CGG': ('R', 'Arg'),
        'ATT': ('I', 'Ile'), 'ATC': ('I', 'Ile'),
        'ATA': ('I', 'Ile'), 'ATG': ('M', 'Met'),
        'ACT': ('T', 'Thr'), 'ACC': ('T', 'Thr'),
        'ACA': ('T', 'Thr'), 'ACG': ('T', 'Thr'),
        'AAT': ('N', 'Asn'), 'AAC': ('N', 'Asn'),
        'AAA': ('K', 'Lys'), 'AAG': ('K', 'Lys'),
        'AGT': ('S', 'Ser'), 'AGC': ('S', 'Ser'),
        'AGA': ('R', 'Arg'), 'AGG': ('R', 'Arg'),
        'GTT': ('V', 'Val'), 'GTC': ('V', 'Val'),
        'GTA': ('V', 'Val'), 'GTG': ('V', 'Val'),
        'GCT': ('A', 'Ala'), 'GCC': ('A', 'Ala'),
        'GCA': ('A', 'Ala'), 'GCG': ('A', 'Ala'),
        'GAT': ('D', 'Asp'), 'GAC': ('D', 'Asp'),
        'GAA': ('E', 'Glu'), 'GAG': ('E', 'Glu'),
        'GGT': ('G', 'Gly'), 'GGC': ('G', 'Gly'),
        'GGA': ('G', 'Gly'), 'GGG': ('G', 'Gly')
    }

    # Get reference and mutant amino acids (single-letter and three-letter)
    ref_single, ref_triple = codon_table.get(codon_ref.upper(), ('?', '???'))
    alt_single, alt_triple = codon_table.get(codon_alt.upper(), ('?', '???'))

    # Build output string
    single_letter = f"{ref_single}{pro_dex}{alt_single}"
    triple_letter = f"{ref_triple}{pro_dex}{alt_triple}"

    # Add description based on mutation type
    if ref_single == alt_single:
        description = "Synonymous mutation"
    elif ref_single == '*' and alt_single != '*':
        description = "Stop codon lost"
    elif ref_single != '*' and alt_single == '*':
        description = "Nonsense mutation"
    else:
        description = "Missense mutation"

    # return f"{description}: {single_letter} ({triple_letter}) codon: {codon_ref} -> {codon_alt}"

    return triple_letter
def format_amino_acid_ref_get(codon_ref, pro_dex):
    """
    Format amino acid change to standard form: ref_amino_acid position alt_amino_acid
    Supports single-letter and three-letter codes

    Args:
        codon_ref: Reference codon (3-base string)
        codon_alt: Mutant codon (3-base string)
        pro_dex: Amino acid position (integer)

    Returns:
        Formatted amino acid change string (includes single-letter and three-letter representation)
    """
    # Codon to amino acid mapping dictionary (single-letter and three-letter)
    codon_table = {
        'TTT': ('F', 'Phe'), 'TTC': ('F', 'Phe'),
        'TTA': ('L', 'Leu'), 'TTG': ('L', 'Leu'),
        'TCT': ('S', 'Ser'), 'TCC': ('S', 'Ser'),
        'TCA': ('S', 'Ser'), 'TCG': ('S', 'Ser'),
        'TAT': ('Y', 'Tyr'), 'TAC': ('Y', 'Tyr'),
        'TAA': ('*', 'Ter'), 'TAG': ('*', 'Ter'),
        'TGT': ('C', 'Cys'), 'TGC': ('C', 'Cys'),
        'TGA': ('*', 'Ter'), 'TGG': ('W', 'Trp'),
        'CTT': ('L', 'Leu'), 'CTC': ('L', 'Leu'),
        'CTA': ('L', 'Leu'), 'CTG': ('L', 'Leu'),
        'CCT': ('P', 'Pro'), 'CCC': ('P', 'Pro'),
        'CCA': ('P', 'Pro'), 'CCG': ('P', 'Pro'),
        'CAT': ('H', 'His'), 'CAC': ('H', 'His'),
        'CAA': ('Q', 'Gln'), 'CAG': ('Q', 'Gln'),
        'CGT': ('R', 'Arg'), 'CGC': ('R', 'Arg'),
        'CGA': ('R', 'Arg'), 'CGG': ('R', 'Arg'),
        'ATT': ('I', 'Ile'), 'ATC': ('I', 'Ile'),
        'ATA': ('I', 'Ile'), 'ATG': ('M', 'Met'),
        'ACT': ('T', 'Thr'), 'ACC': ('T', 'Thr'),
        'ACA': ('T', 'Thr'), 'ACG': ('T', 'Thr'),
        'AAT': ('N', 'Asn'), 'AAC': ('N', 'Asn'),
        'AAA': ('K', 'Lys'), 'AAG': ('K', 'Lys'),
        'AGT': ('S', 'Ser'), 'AGC': ('S', 'Ser'),
        'AGA': ('R', 'Arg'), 'AGG': ('R', 'Arg'),
        'GTT': ('V', 'Val'), 'GTC': ('V', 'Val'),
        'GTA': ('V', 'Val'), 'GTG': ('V', 'Val'),
        'GCT': ('A', 'Ala'), 'GCC': ('A', 'Ala'),
        'GCA': ('A', 'Ala'), 'GCG': ('A', 'Ala'),
        'GAT': ('D', 'Asp'), 'GAC': ('D', 'Asp'),
        'GAA': ('E', 'Glu'), 'GAG': ('E', 'Glu'),
        'GGT': ('G', 'Gly'), 'GGC': ('G', 'Gly'),
        'GGA': ('G', 'Gly'), 'GGG': ('G', 'Gly')
    }

    # Get reference and mutant amino acids (single-letter and three-letter)
    ref_single, ref_triple = codon_table.get(codon_ref.upper(), ('?', '???'))
    # print("ref_single:", ref_single, "ref_triple:", ref_triple, "change:", f"{ref_triple}{pro_dex}fs")
    return ref_single, ref_triple, f"{ref_triple}{pro_dex}~"

def print_amino_acid_change(amino_acid_ref, amino_acid_alt, pro_dex, output_format="both"):
    """
    Function to print amino acid changes

    Args:
        amino_acid_ref: Reference codon sequence
        amino_acid_alt: Mutant codon sequence
        pro_dex: Amino acid position
        output_format: Output format ("single", "triple", "both")
    """
    result = format_amino_acid_change(amino_acid_ref, amino_acid_alt, pro_dex)

    # Extract information based on format requirement
    if output_format == "single":
        # Output single-letter format only
        parts = result.split(": ")
        if len(parts) > 1:
            single_part = parts[1].split(" (")[0]

        else:
            pass

    elif output_format == "triple":
        # Output three-letter format only
        parts = result.split(" (")
        if len(parts) > 1:
            triple_part = parts[1].split(")")[0]
            #print(triple_part)

        else:
            pass

    else:
        # Output full information (default)
        pass



# Simplified version - if you only need basic print functionality
def simple_print_aa_change(amino_acid_ref, amino_acid_alt, pro_dex):
    """Simplified amino acid change print function"""
    result = format_amino_acid_change(amino_acid_ref, amino_acid_alt, pro_dex)
    return result

def reverse_complement(seq):
    """Reverse complement sequence"""
    complement_dict = {
        'A': 'T', 'T': 'A', 'G': 'C', 'C': 'G',
        'a': 't', 't': 'a', 'g': 'c', 'c': 'g'
    }
    return ''.join(complement_dict.get(base, base) for base in reversed(seq))


def base_complement(base):
    """
    Calculate the complementary base of a single base

    Args:
    base: Single base character (A, T, C, G, U)

    Returns:
    Complementary base
    """
    complement_dict = {
        'A': 'T', 'T': 'A',
        'C': 'G', 'G': 'C',
        'U': 'A',  # RNA handling
        'a': 't', 't': 'a',  # Lowercase support
        'c': 'g', 'g': 'c',
        'u': 'a'
    }

    if base not in complement_dict:
        raise ValueError(f"Invalid base: {base}")

    return complement_dict[base]

def protein_frameshift_change(cds, chromosome, cdna, strand, aa_format='single'):
    """
    Process frameshift mutations (including dup), output amino acid change representation

    Args:
    - aa_format: 'single' or 'three', representing single-letter and three-letter format respectively
    """
    sequence = []

    if strand == "+":
        # Positive strand: directly get sequence
        for i in range(len(cds)):
            seq = reader.get_sequence(chromosome, cds[i][4], cds[i][5])
            sequence.append(seq)

        # Concatenate full CDS sequence
        full_sequence = ''.join(sequence)
        # print(f"Full CDS sequence length after concatenation (positive strand): {len(full_sequence)}")

        # For dup mutations, position handling requires special attention
        # dup is a duplication, so the mutation position should be calculated from the start of the repeat
        if cdna["op"] == "dup":
            # The mutation position for dup is usually the start of the repeat sequence
            if cdna["right_raw"]:
                cds_position = int(cdna["right"]["base"])+1  # Convert to 0-based index
            else:
                cds_position = int(cdna["left"]["base"])+1
        else:
            cds_position = int(cdna["left"]["raw"])  # Convert to 0-based index

        amino_acid_index =int(cds_position%3)
        if amino_acid_index != 0:
            amino_acid_position = cds_position // 3 + 1  # Amino acid position (1-based)
        else:
            amino_acid_position = cds_position // 3  # Amino acid position (1-based)
        codon_start = (amino_acid_position - 1) * 3  # Codon start position

        # Get the affected codon
        if codon_start + 3 <= len(full_sequence):
            affected_codon = full_sequence[codon_start:codon_start + 3]
        else:
            # If near the end of the sequence, take available bases
            affected_codon = full_sequence[codon_start:]

        # Use format_amino_acid_ref_get to get amino acids
        original_aa_single, original_aa_three, pro_change = format_amino_acid_ref_get(affected_codon, amino_acid_position)

        # print(f"Mutation type: {cdna['op']}, Mutation position: {cdna['left']['raw']}, Affected AA position: {amino_acid_position}")
        # print(f"Affected codon: {affected_codon}, Original amino acid: {original_aa_single}({original_aa_three})")

        # Return result based on format
        if aa_format == 'single':
            # print(f"{original_aa_single}{amino_acid_position}fs")
            return pro_change
        else:
            # print(f"{original_aa_three}{amino_acid_position}fs")
            return pro_change

    else:  # Negative strand
        ##print(f"\n=== Processing frameshift for negative strand gene ===")

        # Negative strand: get sequence and reverse complement
        for i in range(len(cds)):
            start = int(cds[i][4])
            end = int(cds[i][5])
            seq = reader.get_sequence(chromosome, start, end)
            # Reverse complement the negative strand sequence
            rev_comp_seq = reverse_complement(seq)
            sequence.append(rev_comp_seq)

        # Concatenate full CDS sequence (already in positive strand orientation)
        full_sequence = ''.join(sequence)
        # print(f"Full CDS sequence length after concatenation (negative strand): {len(full_sequence)}")

        # For dup mutations, position handling requires special attention
        if cdna["op"] == "dup":
            if cdna["right_raw"]:
                cds_position = int(cdna["right"]["raw"])+1  # Convert to 0-based index
            else:
                cds_position = int(cdna["left"]["base"])+1
        else:
            cds_position = int(cdna["left"]["raw"])  # Convert to 0-based index

        amino_acid_index =int(cds_position%3)
        if amino_acid_index != 0:
            amino_acid_position = cds_position // 3 + 1  # Amino acid position (1-based)
        else:
            amino_acid_position = cds_position // 3  # Amino acid position (1-based)

        #print("amino_acid_position:", amino_acid_position)
        codon_start = (amino_acid_position - 1) * 3  # Codon start position

        # Get the affected codon
        if codon_start + 3 <= len(full_sequence):
            affected_codon = full_sequence[codon_start:codon_start + 3]
        else:
            # If near the end of the sequence, take available bases
            affected_codon = full_sequence[codon_start:]

        # Use format_amino_acid_ref_get to get amino acids
        original_aa_single, original_aa_three, pro_change = format_amino_acid_ref_get(affected_codon, amino_acid_position)

        # print(f"Mutation type: {cdna['op']}, Mutation position: {cdna['left']['raw']}, Affected AA position: {amino_acid_position}")
        # print(f"Affected codon: {affected_codon}, Original amino acid: {original_aa_single}({original_aa_three})")
        # Return result based on format
        if aa_format == 'single':
            # print(f"{original_aa_single}{amino_acid_position}fs")
            return pro_change
        else:
            # print(f"{original_aa_three}{amino_acid_position}fs")
            return pro_change


def protein_tandemn_frameshift_change(real_type, cds, chromosome, cdna, strand, left_base, right_base, aa_format='single'):
    """
    Process frameshift mutations (including dup), output amino acid change representation

    Args:
    - aa_format: 'single' or 'three', representing single-letter and three-letter format respectively
    """
    sequence = []

    if strand == "+":
        # Positive strand: directly get sequence
        for i in range(len(cds)):
            seq = reader.get_sequence(chromosome, cds[i][4], cds[i][5])
            sequence.append(seq)

        # Concatenate full CDS sequence
        full_sequence = ''.join(sequence)
        # print(f"Full CDS sequence length after concatenation (positive strand): {len(full_sequence)}")

        # For dup mutations, position handling requires special attention
        # dup is a duplication, so the mutation position should be calculated from the start of the repeat
            # The mutation position for dup is usually the start of the repeat sequence
        if real_type == "dup":
            if right_base:
                cds_position = int(right_base)   # Convert to 0-based index
            else:
                cds_position = int(left_base)
        else:
            if right_base:
                cds_position = int(right_base)  # Convert to 0-based index
            else:
                cds_position = int(left_base)

        amino_acid_index =int(cds_position%3)
        if amino_acid_index != 0:
            amino_acid_position = cds_position // 3 + 1  # Amino acid position (1-based)
        else:
            amino_acid_position = cds_position // 3  # Amino acid position (1-based)
        codon_start = (amino_acid_position - 1) * 3  # Codon start position

        # Get the affected codon
        if codon_start + 3 <= len(full_sequence):
            affected_codon = full_sequence[codon_start:codon_start + 3]
        else:
            # If near the end of the sequence, take available bases
            affected_codon = full_sequence[codon_start:]

        # Use format_amino_acid_ref_get to get amino acids
        original_aa_single, original_aa_three, pro_change = format_amino_acid_ref_get(affected_codon, amino_acid_position)

        # print(f"Mutation type: {cdna['op']}, Mutation position: {cdna['left']['raw']}, Affected AA position: {amino_acid_position}")
        # print(f"Affected codon: {affected_codon}, Original amino acid: {original_aa_single}({original_aa_three})")

        # Return result based on format
        if aa_format == 'single':
            # print(f"{original_aa_single}{amino_acid_position}fs")
            return pro_change
        else:
            # print(f"{original_aa_three}{amino_acid_position}fs")
            return pro_change

    else:  # Negative strand
        #print(f"\n=== Processing frameshift for negative strand gene ===")

        # Negative strand: get sequence and reverse complement
        for i in range(len(cds)):
            start = int(cds[i][4])
            end = int(cds[i][5])
            seq = reader.get_sequence(chromosome, start, end)
            # Reverse complement the negative strand sequence
            rev_comp_seq = reverse_complement(seq)
            sequence.append(rev_comp_seq)

        # Concatenate full CDS sequence (already in positive strand orientation)
        full_sequence = ''.join(sequence)
        # print(f"Full CDS sequence length after concatenation (negative strand): {len(full_sequence)}")

        # For dup mutations, position handling requires special attention
        if real_type == "dup":
            if right_base:
                cds_position = int(right_base)  # Convert to 0-based index
            else:
                cds_position = int(left_base)
        else:
            if right_base:
                cds_position = int(right_base)  # Convert to 0-based index
            else:
                cds_position = int(left_base)

        amino_acid_index =int(cds_position%3)
        if amino_acid_index != 0:
            amino_acid_position = cds_position // 3 + 1  # Amino acid position (1-based)
        else:
            amino_acid_position = cds_position // 3  # Amino acid position (1-based)

        #print("amino_acid_position:", amino_acid_position)
        codon_start = (amino_acid_position - 1) * 3  # Codon start position

        # Get the affected codon
        if codon_start + 3 <= len(full_sequence):
            affected_codon = full_sequence[codon_start:codon_start + 3]
        else:
            # If near the end of the sequence, take available bases
            affected_codon = full_sequence[codon_start:]

        # Use format_amino_acid_ref_get to get amino acids
        original_aa_single, original_aa_three, pro_change = format_amino_acid_ref_get(affected_codon, amino_acid_position)

        # print(f"Mutation type: {cdna['op']}, Mutation position: {cdna['left']['raw']}, Affected AA position: {amino_acid_position}")
        # print(f"Affected codon: {affected_codon}, Original amino acid: {original_aa_single}({original_aa_three})")
        # Return result based on format
        if aa_format == 'single':
            # print(f"{original_aa_single}{amino_acid_position}fs")
            return pro_change
        else:
            # print(f"{original_aa_three}{amino_acid_position}fs")
            return pro_change


def protein_substitution_change(cds, chromosome, cdna, strand, seq_input=False):

    sequence = []
    if strand == "+":
        for i in range(len(cds)):
            seq = reader.get_sequence(chromosome, cds[i][4], cds[i][5])
            sequence.append(seq)

        # Concatenate all sequence fragments into a complete sequence
        full_sequence = ''.join(sequence)
        # print(f"Full CDS sequence length after concatenation: {len(full_sequence)}")

        amino_acid_index =int(int(cdna["left"]["raw"])%3)
        #print(cdna["left"]["raw"])

        if amino_acid_index != 0:
            pro_dex = int(int(cdna["left"]["raw"]) // 3) + 1
            amino_acid_end = int(pro_dex * 3)
            amino_acid_start = int(cdna["left"]["raw"]) // 3 * 3


            amino_acid_ref = full_sequence[amino_acid_start:amino_acid_end]

            if seq_input == True:
                return amino_acid_ref, pro_dex
            amino_acid_alt = []
            for ac in range(len(amino_acid_ref)):
                if ac == (amino_acid_index-1):
                    amino_acid_alt.append(cdna["alt"])
                else:
                    amino_acid_alt.append(amino_acid_ref[ac])
            amino_acid_alt = "".join(amino_acid_alt)
            pro_change = simple_print_aa_change(amino_acid_ref, amino_acid_alt, pro_dex)
            return pro_change
        else:
            pro_dex = int(int(cdna["left"]["raw"]) // 3)

            amino_acid_end = int(pro_dex*3)
            amino_acid_start = int((pro_dex - 1)*3)

            amino_acid_ref = full_sequence[amino_acid_start:amino_acid_end]

            if seq_input == True:
                return amino_acid_ref, pro_dex

            amino_acid_alt = []
            for ac in range(len(amino_acid_ref)):
                if ac == 2:
                    amino_acid_alt.append(cdna["alt"])
                else:
                    amino_acid_alt.append(amino_acid_ref[ac])
            amino_acid_alt = "".join(amino_acid_alt)

            pro_change = simple_print_aa_change(amino_acid_ref, amino_acid_alt, pro_dex)
            return pro_change
    elif strand == "-":
        #print(f"\n=== Processing negative strand gene ===")

        # Negative strand processing: needs reverse complement sequence
        for i in range(len(cds)):
            start = int(cds[i][4])
            end = int(cds[i][5])
            seq = reader.get_sequence(chromosome, start, end)
            # Reverse complement the negative strand sequence
            rev_comp_seq = reverse_complement(seq)
            sequence.append(rev_comp_seq)

        # Concatenate into complete sequence (already in positive strand CDS direction)
        full_sequence = ''.join(sequence)
        # print(f"Full CDS sequence length after concatenation (negative strand): {len(full_sequence)}")

        # Complement the alt base

        amino_acid_index = int(int(cdna["left"]["raw"]) % 3)

        if amino_acid_index != 0:
            pro_dex = int(cdna["left"]["raw"]) // 3 + 1
            amino_acid_start = int((pro_dex - 1) * 3)
            amino_acid_end = int(pro_dex * 3)

            amino_acid_ref = full_sequence[amino_acid_start:amino_acid_end]
            if seq_input == True:
                return amino_acid_ref, pro_dex
            amino_acid_alt = []
            for ac in range(len(amino_acid_ref)):
                if ac == (amino_acid_index - 1):
                    amino_acid_alt.append(cdna["alt"])
                else:
                    amino_acid_alt.append(amino_acid_ref[ac])
            amino_acid_alt = "".join(amino_acid_alt)

            #print(f"Reference codon: {amino_acid_ref}, Mutant codon: {amino_acid_alt}")
            pro_change = simple_print_aa_change(amino_acid_ref, amino_acid_alt, pro_dex)

            return pro_change
        else:
            pro_dex = int(int(cdna["left"]["raw"]) // 3)
            amino_acid_start = int((pro_dex - 1) * 3)
            amino_acid_end = int(pro_dex * 3)

            amino_acid_ref = full_sequence[amino_acid_start:amino_acid_end]
            if seq_input == True:
                return amino_acid_ref, pro_dex
            amino_acid_alt = []
            for ac in range(len(amino_acid_ref)):
                if ac == 2:  # When amino_acid_index=0, it is actually the 3rd base
                    amino_acid_alt.append(cdna["alt"])
                else:
                    amino_acid_alt.append(amino_acid_ref[ac])
            amino_acid_alt = "".join(amino_acid_alt)

            #print(f"Reference codon: {amino_acid_ref}, Mutant codon: {amino_acid_alt}")
            pro_change = simple_print_aa_change(amino_acid_ref, amino_acid_alt, pro_dex)

            return pro_change


def cds_loc(raw, cds, strand):
    if strand == "+":
        intervals_index = find_intervals_containing(raw, cds[:, -2:].tolist(), return_index=True)[0]

        move_loc = raw - cds[intervals_index, 7]

        cds_location = cds[intervals_index, 4] + move_loc
        base = reader.get_sequence(cds[intervals_index, 3], cds_location)
        return cds[intervals_index, 3], cds_location, base

    # Negative strand: genomic coordinates decrease along the transcript downstream -> use cds[:,5] (end) minus move_loc
    if strand == "-":
        intervals_index = find_intervals_containing(raw, cds[:, -2:].tolist(), return_index=True)[0]
        move_loc = raw - cds[intervals_index, 7]
        # Subtract the offset from the interval end
        cds_location = cds[intervals_index, 5] - move_loc
        base = reader.get_sequence(cds[intervals_index, 3], cds_location)
        return cds[intervals_index, 3], cds_location, base


def intron_loc(raw, cds, offset_sign, offset, strand):
    if strand == "+":
        intervals_index = find_intervals_containing(raw, cds[:, -2:].tolist(), return_index=True)[0]
        move_loc = raw - cds[intervals_index, 7]
        cds_location = cds[intervals_index, 4] + move_loc
        if offset_sign == "+":
            intron_location = cds_location + offset
            base = reader.get_sequence(cds[intervals_index, 3], intron_location)
        if offset_sign == "-":
            intron_location = cds_location - offset
            base = reader.get_sequence(cds[intervals_index, 3], intron_location)

        return cds[intervals_index, 3], intron_location, base

    if strand == "-":
        intervals_index = find_intervals_containing(raw, cds[:, -2:].tolist(), return_index=True)[0]
        move_loc = raw - cds[intervals_index, 7]
        cds_location = cds[intervals_index, 5] - move_loc

        # Note: on negative strand, "+" offset along transcript decreases genomic coordinates, so subtract offset
        if offset_sign == "+":
            intron_location = cds_location - offset
            base = reader.get_sequence(cds[intervals_index, 3], intron_location)
        elif offset_sign == "-":
            intron_location = cds_location + offset
            base = reader.get_sequence(cds[intervals_index, 3], intron_location)
        else:
            # If offset_sign is unexpected, conservatively return cds_location
            intron_location = cds_location
            base = reader.get_sequence(cds[intervals_index, 3], intron_location)

        return cds[intervals_index, 3], intron_location, base



def prime_5_loc(mrna, raw, pie5, offset_sign, offset, strand):
    if strand == "+":
        if offset!=None:
            offset = int(offset)
            if offset_sign == "-":
                pie5_location = pie5[2] - raw - offset + 1
            if offset_sign == "+":
                pie5_location = pie5[2] - raw + offset + 1
        else:
            pie5_location = pie5[2] - raw + 1
        base = reader.get_sequence(mrna.reshape(-1)[3], pie5_location)

        return mrna.reshape(-1)[3], pie5_location, base

    if strand == "-":
        if offset is not None:
            offset = int(offset)
            # On negative strand, originally '+' means downstream along transcript (subtract from genomic coordinates), so flip addition/subtraction when calculating from base point
            if offset_sign == "-":
                # Originally '-' -> on negative strand, move coordinate up relative to base point (use + offset here)
                pie5_location = pie5[1] + raw + offset - 1
            elif offset_sign == "+":
                pie5_location = pie5[1] + raw - offset - 1
            else:
                pie5_location = pie5[1] + raw - 1
        else:
            pie5_location = pie5[1] + raw - 1

        base = reader.get_sequence(mrna.reshape(-1)[3], pie5_location)
        return mrna.reshape(-1)[3], pie5_location, base
def prime_3_loc(mrna, raw, pie3, strand):
    """
    Description:
    - For positive strand, originally use pie3[1] + raw - 1.
    - For negative strand, symmetrically use pie3[2] - raw + 1 (consistent with the symmetric approach of prime_5_loc).
    - Please confirm which end (start/end) indices 1/2 in pie3 correspond to.
    """
    if strand == "+":
        pie3_location = pie3[1] + raw - 1
        base = reader.get_sequence(mrna.reshape(-1)[3], pie3_location)
        return mrna.reshape(-1)[3], pie3_location, base

    if strand == "-":
        pie3_location = pie3[2] - raw + 1
        base = reader.get_sequence(mrna.reshape(-1)[3], pie3_location)
        return mrna.reshape(-1)[3], pie3_location, base

def find_seq_each_side(mrna, pie5, cds, pie3, cdna, strand):
    """
    Returns:
      - left only: [1, left_chromo, left_loc, left_base]
      - left + right: [2, left_chromo, left_loc, left_base, right_chromo, right_loc, right_base]
      - Error or out of range: None

    Prints:
      - Single base with 3bp context (1 nt on each side), and when both sides exist, print the entire sequence between them (extended by 3 nt on each side)
      - Boundary sites marked with square brackets [A]
      - If strand == "-", display order is reversed (original right first, then original left)
    """
    left_region = cdna["left"]["region"]
    pro_change = None
    def safe_get_seq(chrom, start, end=None):
        """Unified call to reader.get_sequence, supports single position or interval; ensures start >= 1"""
        if end is None:
            start = int(start)
            if start < 1:
                start = 1
            return reader.get_sequence(chrom, start)
        else:
            s = max(1, int(start))
            e = int(end)
            if e < s:
                # Guard: if end < start, return single base (attempt)
                return reader.get_sequence(chrom, s)
            return reader.get_sequence(chrom, s, e)

    def highlight_in_sequence(seq, indices):
        """
        In seq string, wrap bases at indices (0-based) with [X].
        Supports multiple indices; skips if out of range.
        Returns two strings: marked string and original sequence string.
        """
        if not seq:
            return seq, seq

        chars = list(seq)
        # Deduplicate and sort, process from small to large
        inds = sorted(set(i for i in indices if 0 <= i < len(chars)))

        # Generate marked string
        out = []
        for i, ch in enumerate(chars):
            if i in inds:
                out.append(f'[{ch}]')
            else:
                out.append(ch)

        highlighted_seq = ''.join(out)
        original_seq = seq  # Original sequence

        return highlighted_seq, original_seq

    # ----- locate left -----
    left_chromo = left_loc = left_base = None
    if left_region == "cds":
        left_raw = int(cdna["left"]["raw"])
        if left_raw > np.max(cds[:, 8]):
            return None
        left_chromo, left_loc, left_base = cds_loc(left_raw, cds, strand)

        # print("111111111")
        # pro_change, prodex = protein_substitution_change(cds, left_chromo, cdna, strand, seq_input=True)
        # single, triple = format_amino_acid_ref_get(pro_change, prodex)
        # print("222222222222")
        pro_change = protein_frameshift_change(cds, left_chromo, cdna, strand, aa_format="single")


    elif left_region == "intron":
        left_base_idx = int(cdna["left"]["base"])
        left_offset_sign = cdna["left"]["offset_sign"]
        left_offset = int(cdna["left"]["offset"])
        if left_base_idx > np.max(cds[:, 8]):
            return None
        left_chromo, left_loc, left_base = intron_loc(left_base_idx, cds, left_offset_sign, left_offset, strand)

    elif left_region == "5_prime":
        left_base_idx = int(cdna["left"]["base"])
        left_chromo, left_loc, left_base = prime_5_loc(mrna, left_base_idx, pie5, cdna["left"]["offset_sign"], cdna["left"]["offset"], strand)

    elif left_region == "3_prime":
        left_base_idx = int(cdna["left"]["base"])
        left_chromo, left_loc, left_base = prime_3_loc(mrna, left_base_idx, pie3, strand)

    else:
        return None

    # Print left single base with 3bp context (1nt on each side)
    left_single = safe_get_seq(left_chromo, left_loc)
    l_ctx_start = max(1, int(left_loc) - 3)
    l_ctx_end = int(left_loc) + 3
    left_ctx = safe_get_seq(left_chromo, l_ctx_start, l_ctx_end)
    # highlight center (index in context)
    left_idx_in_ctx = int(left_loc) - l_ctx_start
    left_ctx_hl_h, left_ctx_hl = highlight_in_sequence(left_ctx, [left_idx_in_ctx])
    #print(f"Left Chr: {left_chromo} Loc: {int(left_loc)} ref_base: {left_single} context(±3bp): {left_ctx_hl_h}")

    # ----- locate right (optional) -----
    if cdna.get("right") is None or cdna["right"].get("region") is None:
        if cdna["op"] == "dup":
            refseq = left_ctx_hl[2]
            altseq = left_ctx_hl[2] + left_ctx_hl[3]

        if cdna["op"] == "del":
            refseq = left_ctx_hl[2] + left_ctx_hl[3]
            altseq = left_ctx_hl[2]

        if cdna["op"] == "ins":
            refseq = left_ctx_hl[3]

            if strand == "+":

                altseq = left_ctx_hl[3] + cdna["inserted_seq"]

            if strand == "-":
                altseq = left_ctx_hl[3] + reverse_complement(cdna["inserted_seq"])

        if cdna["op"] == "delins":
            refseq = left_ctx_hl[3]

            if strand == "+":
                altseq = cdna["inserted_seq"]

            if strand == "-":
                altseq = reverse_complement(cdna["inserted_seq"])

        if pro_change == None:
            return [1, left_chromo, int(left_loc), left_base, "\\", left_ctx_hl, refseq, altseq]
        elif pro_change != None:
            return [1, left_chromo, int(left_loc), left_base, pro_change, left_ctx_hl, refseq, altseq]

    right_region = cdna["right"]["region"]

    right_chromo = right_loc = right_base = None
    if right_region == "cds":
        right_raw = int(cdna["right"]["raw"])
        if right_raw > np.max(cds[:, 8]):
            return None
        right_chromo, right_loc, right_base = cds_loc(right_raw, cds, strand)

    elif right_region == "intron":
        right_base_idx = int(cdna["right"]["base"])
        right_offset_sign = cdna["right"]["offset_sign"]
        right_offset = int(cdna["right"]["offset"])
        if right_base_idx > np.max(cds[:, 8]):
            return None
        right_chromo, right_loc, right_base = intron_loc(right_base_idx, cds, right_offset_sign, right_offset, strand)

    elif right_region == "5_prime":
        right_base_idx = int(cdna["right"]["base"])
        right_chromo, right_loc, right_base = prime_5_loc(mrna, right_base_idx, pie5, cdna["right"]["offset_sign"], cdna["right"]["offset"], strand)

    elif right_region == "3_prime":
        right_base_idx = int(cdna["right"]["base"])
        right_chromo, right_loc, right_base = prime_3_loc(mrna, right_base_idx, pie3, strand)

    else:
        return None

    # Print right single base with 3bp context (1nt on each side)
    right_single = safe_get_seq(right_chromo, right_loc)
    r_ctx_start = max(1, int(right_loc) - 3)
    r_ctx_end = int(right_loc) + 3
    right_ctx = safe_get_seq(right_chromo, r_ctx_start, r_ctx_end)
    right_idx_in_ctx = int(right_loc) - r_ctx_start
    right_ctx_hl_h, right_ctx_hl = highlight_in_sequence(right_ctx, [right_idx_in_ctx])
    #print(f"Right Chr: {right_chromo} Loc: {int(right_loc)} ref_base: {right_single} context(±3bp): {right_ctx_hl_h}")

    # ----- Both sides: print full segment (including ends with 3nt extension), highlight left/right boundaries -----
    # Only merge print when on same chromosome
    if str(left_chromo) != str(right_chromo):
        pass

    else:
        # Per user request: if negative strand, reverse display order (original right first, then original left)
        if strand == "-":
            disp_left_loc, disp_right_loc = int(right_loc), int(left_loc)
            disp_left_label, disp_right_label = "Right(as-left)", "Left(as-right)"
        else:
            disp_left_loc, disp_right_loc = int(left_loc), int(right_loc)
            disp_left_label, disp_right_label = "Left", "Right"

        combined_start = max(1, min(disp_left_loc, disp_right_loc) - 3)
        combined_end = max(disp_left_loc, disp_right_loc) + 3
        combined_seq = safe_get_seq(left_chromo, combined_start, combined_end)

        # Calculate relative indices for highlighting (0-based)
        idx_a = disp_left_loc - combined_start
        idx_b = disp_right_loc - combined_start
        # If idx_a == idx_b (same site), highlight_in_sequence handles dedup
        combined_hl_h, combined_hl = highlight_in_sequence(combined_seq, [idx_a, idx_b])
        #print(combined_hl_h, combined_hl)

        #print(f"Combined sequence ({left_chromo}:{combined_start}-{combined_end}) [{ 'display order reversed for - strand' if strand=='-' else '' }]:")
        #print(combined_hl_h)

        # Extra hint: display left and right ends separately (in display order), each side extended by 3 nt (already printed above)
        # Can adjust if more emphasis or different format needed

        # Final return value still in the required format (left+right)

        if cdna["op"] == "dup":
            refseq = combined_hl[2]
            altseq = combined_hl[2:-3]

        if cdna["op"] == "del":
            refseq = combined_hl[2:-3]
            altseq = combined_hl[2]

        if cdna["op"] == "ins":
            refseq = combined_hl[3]
            if strand == "+":
                altseq = combined_hl[3] + cdna["inserted_seq"]
            else:
                altseq = combined_hl[3] + reverse_complement(cdna["inserted_seq"])

        if cdna["op"] == "delins":
            refseq = combined_hl[3:-3]
            if strand == "+":
                altseq = cdna["inserted_seq"]
            else:
                altseq = reverse_complement(cdna["inserted_seq"])

        if cdna["op"] == "inv":
            refseq = combined_hl[3:-3]
            altseq = reverse_complement(refseq)


        if pro_change == None:
            return [2,
                    left_chromo, int(left_loc), left_base,
                    right_chromo, int(right_loc), right_base, "\\", combined_hl, refseq, altseq]
        elif pro_change != None:
            return [2,
                    left_chromo, int(left_loc), left_base,
                    right_chromo, int(right_loc), right_base,pro_change, combined_hl, refseq, altseq]


def see_tandem_repeat_essence(chrom, loc, cdna, strand, shift=0):
    if strand == "+":
        repeat_seq = cdna["repeat_seq"]
        repeat_num = cdna["repeat_count"]
        type = None

        count = 1
        seq_get = reader.get_sequence(chrom, loc, int(loc + len(repeat_seq) * count - 1))
        while (seq_get[-len(repeat_seq):] == repeat_seq):
            count += 1
            seq_get = reader.get_sequence(chrom, loc, int(loc + len(repeat_seq) * count - 1))
            if seq_get[-len(repeat_seq):] != repeat_seq:
                count = count - 1
                break

        if count < repeat_num:
            orginal_count = count
            type = "dup"
            #print("locdup", loc)

            #print("repeat_seq", repeat_seq)

            alt = reader.get_sequence(chrom, (loc-1)) + repeat_seq * (repeat_num-count)
            ref = reader.get_sequence(chrom, (loc-1))
            #print(alt, ref)

            end = int(loc + len(repeat_seq) * orginal_count)
            left_base = cdna["left"]["base"]
            right_base = cdna["left"]["base"] + len(repeat_seq) * orginal_count

        else:
            orginal_count = count
            #print("loc", loc)

            #print("repeat_seq", repeat_seq)


            type = "del"
            ref = reader.get_sequence(chrom, (loc - 1)) + repeat_seq * (count-repeat_num)
            alt = reader.get_sequence(chrom, (loc - 1))
            end = int(loc + len(repeat_seq) * repeat_num)
            left_base = cdna["left"]["base"]
            right_base = cdna["left"]["base"] + len(repeat_seq) * repeat_num
            #print("right_base", right_base)


        return type, chrom, loc, left_base, right_base, end, ref, alt, orginal_count


    elif strand == "-":
        # Negative strand processing - needs reverse complement and coordinate adjustment
        repeat_seq = cdna["repeat_seq"]
        repeat_num = cdna["repeat_count"]
        type = None

        # Get reverse complement sequence
        def reverse_complement(seq):
            comp = {'A': 'T', 'T': 'A', 'G': 'C', 'C': 'G', 'N': 'N'}
            return ''.join(comp.get(base, base) for base in reversed(seq))

        rev_comp_repeat = reverse_complement(repeat_seq)
        count = 1
        # Negative strand extends left
        seq_get = reader.get_sequence(chrom, int(loc - len(rev_comp_repeat) * count + 1), loc)
        while (seq_get[:len(rev_comp_repeat)] == rev_comp_repeat):
            count += 1
            seq_get = reader.get_sequence(chrom, int(loc - len(rev_comp_repeat) * count + 1), loc)
            if seq_get[:len(rev_comp_repeat)] != rev_comp_repeat:
                count = count - 1
                break
        original_count = count
        #print(original_count)

        if count < repeat_num:
            type = "dup"
            # Negative strand dup: insert repeat sequence on the left
            ref = reader.get_sequence(chrom, loc, loc)  # Reference base is current position
            alt = ref + rev_comp_repeat * (repeat_num-count)  # Insert reverse complement repeat after reference base
            start = int(loc - len(rev_comp_repeat) * count)  # Adjust start position
            left_base = cdna["left"]["base"]
            right_base = cdna["left"]["base"] + len(rev_comp_repeat) * count

        else:
            #print(original_count)

            type = "del"
            # Negative strand del: delete repeat sequence on the left
            #print(loc)

            ref = reader.get_sequence(chrom, loc-len(rev_comp_repeat) * original_count) + rev_comp_repeat * (count-repeat_num)
            #print("ref", ref)

            alt = reader.get_sequence(chrom, loc-len(rev_comp_repeat) * original_count)  # Keep only the base at current position
            start = int(loc-len(rev_comp_repeat)*count)
            left_base = cdna["left"]["base"]
            right_base = cdna["left"]["base"] + len(rev_comp_repeat) * repeat_num
            #print(left_base, right_base)

        return type, chrom, start, left_base, right_base, loc, ref, alt, original_count

    else:
        # Handle unknown strand case
        #print(f"Unknown strand: {strand}")

        return None, None, None, None, None, None, None, None, None

def find_tandem_repeat_loci(mrna, pie5, cds, pie3, cdna, strand):
    """
    Returns:
      - left only: [1, left_chromo, left_loc, left_base]
      - left + right: [2, left_chromo, left_loc, left_base, right_chromo, right_loc, right_base]
      - Error or out of range: None

    Prints:
      - Single base with 3bp context (1 nt on each side), and when both sides exist, print the entire sequence between them (extended by 3 nt on each side)
      - Boundary sites marked with square brackets [A]
      - If strand == "-", display order is reversed (original right first, then original left)
    """
    left_region = cdna["left"]["region"]
    pro_change = None
    def safe_get_seq(chrom, start, end=None):
        """Unified call to reader.get_sequence, supports single position or interval; ensures start >= 1"""
        if end is None:
            start = int(start)
            if start < 1:
                start = 1
            return reader.get_sequence(chrom, start)
        else:
            s = max(1, int(start))
            e = int(end)
            if e < s:
                # Guard: if end < start, return single base (attempt)
                return reader.get_sequence(chrom, s)
            return reader.get_sequence(chrom, s, e)

    def highlight_in_sequence(seq, indices):
        """
        In seq string, wrap bases at indices (0-based) with [X].
        Supports multiple indices; skips if out of range.
        Returns two strings: marked string and original sequence string.
        """
        if not seq:
            return seq, seq

        chars = list(seq)
        # Deduplicate and sort, process from small to large
        inds = sorted(set(i for i in indices if 0 <= i < len(chars)))

        # Generate marked string
        out = []
        for i, ch in enumerate(chars):
            if i in inds:
                out.append(f'[{ch}]')
            else:
                out.append(ch)

        highlighted_seq = ''.join(out)
        original_seq = seq  # Original sequence

        return highlighted_seq, original_seq

    # ----- locate left -----
    left_chromo = left_loc = left_base = get_type = ref = alt = None
    if left_region == "cds":
        left_raw = int(cdna["left"]["raw"])
        if left_raw > np.max(cds[:, 8]):
            return None, None
        left_chromo, left_loc, left_base = cds_loc(left_raw, cds, strand)
        #print(left_loc)

        get_type, chrom, loc, left_base, right_base, end, ref, alt, original_count = see_tandem_repeat_essence(left_chromo, left_loc, cdna, strand)

        if original_count != cdna["repeat_count"]:
            #print("!!!!!!!", loc, left_base, right_base, ref, alt)

            pro_change = protein_tandemn_frameshift_change(get_type, cds, left_chromo, cdna, strand, left_base, right_base, aa_format="single")
        else:
            return None, None

    elif left_region == "intron":
        left_base_idx = int(cdna["left"]["base"])

        left_offset_sign = cdna["left"]["offset_sign"]
        left_offset = int(cdna["left"]["offset"])
        if left_base_idx > np.max(cds[:, 8]):
            return None, None

        left_chromo, left_loc, left_base = intron_loc(left_base_idx, cds, left_offset_sign, left_offset, strand)
        #print("left_loc", left_loc)

        if cdna["left"]["offset_sign"] == "+":
            shift_temp = int(cdna["left"]["offset"])
        elif cdna["left"]["offset_sign"] == "-":
            shift_temp = int(-(cdna["left"]["offset"]))

        get_type, chrom, loc, left_base, right_base, end, ref, alt, original_count = see_tandem_repeat_essence(left_chromo, left_loc, cdna, strand, shift=shift_temp)

        if original_count == cdna["repeat_count"]:
            return None, None

        #print("***", left_loc, left_base, right_base, ref, alt)



    elif left_region == "5_prime":
        left_base_idx = int(cdna["left"]["base"])
        left_chromo, left_loc, left_base = prime_5_loc(mrna, left_base_idx, pie5, cdna["left"]["offset_sign"], cdna["left"]["offset"], strand)

        #print(left_base)

        shift_temp = 0
        if cdna["left"]["offset_sign"] == "+":
            shift_temp = int(cdna["left"]["offset"])
        elif cdna["left"]["offset_sign"] == "-":
            shift_temp = int(-(cdna["left"]["offset"]))

        get_type, chrom, loc, left_base, right_base, end, ref, alt, original_count = see_tandem_repeat_essence(
            left_chromo, left_loc, cdna, strand, shift=shift_temp)


        if original_count == cdna["repeat_count"]:
            return None, None

    elif left_region == "3_prime":
        left_base_idx = int(cdna["left"]["base"])
        left_chromo, left_loc, left_base = prime_3_loc(mrna, left_base_idx, pie3, strand)

        get_type, chrom, loc, left_base, right_base, end, ref, alt, original_count = see_tandem_repeat_essence(
            left_chromo, left_loc, cdna, strand)

        if original_count == cdna["repeat_count"]:
            return None, None

    else:
        return None

    # Print left single base with 3bp context (1nt on each side)
    left_single = safe_get_seq(left_chromo, left_loc)
    l_ctx_start = max(1, int(left_loc) - 3)
    l_ctx_end = int(left_loc) + 3
    left_ctx = safe_get_seq(left_chromo, l_ctx_start, l_ctx_end)
    # highlight center (index in context)
    left_idx_in_ctx = int(left_loc) - l_ctx_start
    left_ctx_hl_h, left_ctx_hl = highlight_in_sequence(left_ctx, [left_idx_in_ctx])


    #print([1, left_chromo, int(left_loc), left_base, pro_change, left_ctx_hl, ref, alt])

    if pro_change == None:
        return [1, left_chromo, int(left_loc), left_base, "\\", left_ctx_hl, ref, alt], original_count
    elif pro_change != None:
        return [1, left_chromo, int(left_loc), left_base, pro_change, left_ctx_hl, ref, alt], original_count




    return None, None




def where_cdna(mrna, pie5, cds,  pie3, cdna, strand):
    if strand == "+":
        if cdna["class"] == "substitution":
            if cdna["left"]["region"] == "cds":
                cdna["left"]["raw"] = int(cdna["left"]["raw"])
                if cdna["left"]["raw"] > np.max(cds[:, 8]):
                    return None
                elif cdna["left"]["raw"] <= np.max(cds[:, 8]):
                    intervals_index = find_intervals_containing(cdna["left"]["raw"], cds[:, -2:].tolist(), return_index=True)[0]

                    move_loc = cdna["left"]["raw"] - cds[intervals_index, 7]

                    cds_location = cds[intervals_index, 4] + move_loc
                    base = reader.get_sequence(cds[intervals_index, 3], cds_location)
                    if base == cdna["ref"]:
                        pro_change = protein_substitution_change(cds, cds[intervals_index, 3], cdna, strand)

                        # print("In CDS:", "chromosome:", cds[intervals_index, 3], cds_location, "\n", "ref:", cdna["ref"], "alt:", cdna["alt"], "Protein:", pro_change)
                        return [mrna[0][0], cds[intervals_index, 3], cds_location, cds_location, cdna["raw"], cdna["ref"], cdna["alt"], pro_change, "\\"]
                    else:
                        return None

            if cdna["left"]["region"] == "intron":
                cdna["left"]["base"] = int(cdna["left"]["base"])
                cdna["left"]["offset"] = int(cdna["left"]["offset"])
                if cdna["left"]["base"] > np.max(cds[:, 8]):
                    return None
                elif cdna["left"]["base"] <= np.max(cds[:, 8]):
                    intervals_index = find_intervals_containing(cdna["left"]["base"], cds[:, -2:].tolist(), return_index=True)[0]
                    move_loc = cdna["left"]["base"] - cds[intervals_index, 7]
                    cds_location = cds[intervals_index, 4] + move_loc
                    if cdna["left"]["offset_sign"] == "+":
                        intron_location = cds_location + cdna["left"]["offset"]
                        base = reader.get_sequence(cds[intervals_index, 3], intron_location)
                        if base == cdna["ref"]:
                            # print("In Intron:", "chromosome:", cds[intervals_index, 3], intron_location, "\n", "ref:",
                            #       cdna["ref"], "alt:", cdna["alt"])

                            return [mrna[0][0], cds[intervals_index, 3], intron_location, intron_location, cdna["raw"], cdna["ref"], cdna["alt"], "\\", "\\"]
                        else:
                            return None
                    if cdna["left"]["offset_sign"] == "-":
                        intron_location = cds_location - cdna["left"]["offset"]
                        base = reader.get_sequence(cds[intervals_index, 3], intron_location)
                        if base == cdna["ref"]:
                            # print("In Intron:", "chromosome:", cds[intervals_index, 3], intron_location, "\n", "ref:",
                            #       cdna["ref"], "alt:", cdna["alt"])
                            return [mrna[0][0], cds[intervals_index, 3], intron_location, intron_location, cdna["raw"], cdna["ref"], cdna["alt"], "\\", "\\"]
                        else:
                            return None


            if cdna["left"]["region"] == "5_prime":
                cdna["left"]["base"] = int(cdna["left"]["base"])

                if cdna["left"]["offset"]:
                    cdna["left"]["offset"] = int(cdna["left"]["offset"])
                    if cdna["left"]["offset_sign"] == "-":
                        pie5_location = pie5[2] - cdna["left"]["base"] - cdna["left"]["offset"]  + 1
                    if cdna["left"]["offset_sign"] == "+":
                        pie5_location = pie5[2] - cdna["left"]["base"] + cdna["left"]["offset"]  + 1
                else:
                    pie5_location = pie5[2] - cdna["left"]["base"] + 1
                base = reader.get_sequence(mrna.reshape(-1)[3], pie5_location)
                if base == cdna["ref"]:
                    # print("In 5_prime:", "chromosome:", mrna.reshape(-1)[3], pie5_location, "\n", "ref:",
                    #       cdna["ref"], "alt:", cdna["alt"])
                    return [mrna[0][0], mrna.reshape(-1)[3], pie5_location, pie5_location, cdna["raw"], cdna["ref"], cdna["alt"], "\\", "\\"]

                else:
                    return None


            if cdna["left"]["region"] == "3_prime":
                cdna["left"]["base"] = int(cdna["left"]["base"])

                pie3_location = pie3[1] + cdna["left"]["base"] - 1
                base = reader.get_sequence(mrna.reshape(-1)[3], pie3_location)
                if base == cdna["ref"]:
                    # print("In Intron:", "chromosome:", mrna.reshape(-1)[3], pie3_location, "\n", "ref:",
                    #       cdna["ref"], "alt:", cdna["alt"])
                    return [mrna[0][0], mrna.reshape(-1)[3], pie3_location, pie3_location, cdna["raw"], cdna["ref"], cdna["alt"], "\\", "\\"]
                else:
                    return None
    #
        # if cdna["class"] == "sequence_variant":
        if cdna["class"] == "sequence_variant":
            result = find_seq_each_side(mrna, pie5, cds,  pie3, cdna, strand)
            if result != None:
                if result[0] == 1:
                    if cdna["op"] == "dup":

                        output = [mrna[0][0], result[1], result[2] - 1, result[2], cdna["raw"], result[6], result[7], result[4], result[5]]
                    else:
                        output = [mrna[0][0], result[1], result[2], result[2], cdna["raw"], result[6], result[7], result[4], result[5]]
                else:
                    if cdna["op"] == "dup":

                        output = [mrna[0][0], result[1], result[2] - 1, result[2], cdna["raw"], result[9], result[10], result[7], result[8]]
                    else:

                        output = [mrna[0][0], result[1], result[2], result[5], cdna["raw"], result[9], result[10], result[7], result[8]]
                return output

        if cdna["class"] == "tandem_repeat":
            result, original_count = find_tandem_repeat_loci(mrna, pie5, cds,  pie3, cdna, strand)

            if result != None:
                return [mrna[0][0], result[1], result[2], result[2], cdna["raw"], result[6], result[7], result[4],
                          result[5]], original_count
            return None, None

    elif strand == "-":
        # substitution type variant
        if cdna["class"] == "substitution":
            # -------------------- CDS --------------------
            if cdna["left"]["region"] == "cds":
                cdna["left"]["raw"] = int(cdna["left"]["raw"])
                # Check if cDNA position exceeds total CDS length (cds[:,8] stores cDNA end)
                if cdna["left"]["raw"] > np.max(cds[:, 8].astype(int)):
                    return None
                else:
                    # Find CDS segment containing this cDNA position (assuming find_intervals_containing returns index)
                    intervals_index = find_intervals_containing(cdna["left"]["raw"], cds[:, -2:].tolist(), return_index=True)[0]
                    if intervals_index is None:
                        return None
                    # Offset within the segment (counting from the segment cDNA-start)
                    move_loc = cdna["left"]["raw"] - int(cds[intervals_index, 7])
                    # For negative strand: genomic coordinate = CDS_segment_genomic_end - move_loc
                    cds_location = int(cds[intervals_index, 5]) - move_loc
                    # Get genomic base and complement to get transcript-direction base
                    genomic_base = reader.get_sequence(cds[intervals_index, 3], cds_location)
                    tx_base = complement_base(genomic_base)
                    if tx_base == cdna["ref"].upper():
                        pro_change = protein_substitution_change(cds, cds[intervals_index, 3], cdna, strand)
                        # print("In CDS (neg strand):", "chromosome:", cds[intervals_index, 3], cds_location,
                        #       "\nref:", cdna["ref"], "alt:", cdna["alt"], "Protein:", pro_change )
                        return [mrna[0][0], cds[intervals_index, 3], cds_location, cds_location, cdna["raw"],
                                base_complement(cdna["ref"]), base_complement(cdna["alt"]), pro_change, "\\"]
                    else:
                        return None

            # -------------------- Intron --------------------
            if cdna["left"]["region"] == "intron":
                cdna["left"]["base"] = int(cdna["left"]["base"])
                cdna["left"]["offset"] = int(cdna["left"]["offset"])

                if cdna["left"]["base"] > np.max(cds[:, 8].astype(int)):
                    return None
                else:
                    intervals_index = find_intervals_containing(cdna["left"]["base"], cds[:, -2:].tolist(), return_index=True)[0]
                    if intervals_index is None:
                        return None
                    move_loc = cdna["left"]["base"] - int(cds[intervals_index, 7])
                    # On negative strand, cDNA segment-based positioning: genomic coord = segment_end - move_loc
                    cds_location = int(cds[intervals_index, 5]) - move_loc

                    # Note: for intronic offset, '+' and '-' directions should be interpreted in reverse (relative to genomic coordinates)
                    # In transcript sense: '+' => downstream (toward 3' of transcript)
                    # For negative strand, downstream decreases genomic coordinates, so '+' -> cds_location - offset
                    if cdna["left"]["offset_sign"] == "+":
                        intron_location = cds_location - cdna["left"]["offset"]
                        genomic_base = reader.get_sequence(cds[intervals_index, 3], intron_location)
                        tx_base = complement_base(genomic_base)
                        if tx_base == cdna["ref"].upper():
                            # print("In Intron (neg strand):", "chromosome:", cds[intervals_index, 3], intron_location,
                            #       "\nref:", cdna["ref"], "alt:", cdna["alt"])
                            return [mrna[0][0], cds[intervals_index, 3], intron_location, intron_location, cdna["raw"],
                                    base_complement(cdna["ref"]), base_complement(cdna["alt"]), "\\", "\\"]
                        else:
                            return None
                    elif cdna["left"]["offset_sign"] == "-":
                        # '-' means upstream (toward 5' of transcript), for negative strand, genomic coordinate increases
                        intron_location = cds_location + cdna["left"]["offset"]
                        genomic_base = reader.get_sequence(cds[intervals_index, 3], intron_location)
                        tx_base = complement_base(genomic_base)
                        if tx_base == cdna["ref"].upper():
                            # print("In Intron (neg strand):", "chromosome:", cds[intervals_index, 3], intron_location,
                            #       "\nref:", cdna["ref"], "alt:", cdna["alt"])
                            return [mrna[0][0], cds[intervals_index, 3], intron_location, intron_location, cdna["raw"],
                                    base_complement(cdna["ref"]), base_complement(cdna["alt"]), "\\", "\\"]

                        else:
                            return None

            # -------------------- 5' UTR --------------------


            if cdna["left"]["region"] == "5_prime":
                cdna["left"]["base"] = int(cdna["left"]["base"])
                # Assume pie5 structure is consistent with positive strand handling (pie5[0] is a length indicator, pie5[2] is the base coordinate)
                if cdna["left"]["offset"]:
                    cdna["left"]["offset"] = int(cdna["left"]["offset"])
                    if cdna["left"]["offset_sign"] == "-":
                # Symmetric conversion for negative strand: positive uses pie5[2] - base + 1 -> negative does the reverse
                        pie5_location = int(pie5[1]) + cdna["left"]["base"] + cdna["left"]["offset"] - 1
                    if cdna["left"]["offset_sign"] == "+":
                # Symmetric conversion for negative strand: positive uses pie5[2] - base + 1 -> negative does the reverse
                        pie5_location = int(pie5[1]) + cdna["left"]["base"] - cdna["left"]["offset"] - 1
                else:
                    pie5_location = int(pie5[1]) + cdna["left"]["base"] - 1
                genomic_base = reader.get_sequence(mrna.reshape(-1)[3], pie5_location)
                tx_base = complement_base(genomic_base)
                if tx_base == cdna["ref"].upper():
                    # print("In 5' UTR (neg strand):", "chromosome:", mrna.reshape(-1)[3], pie5_location,
                    #       "\nref:", cdna["ref"], "alt:", cdna["alt"])
                    return [mrna[0][0], mrna.reshape(-1)[3], pie5_location, pie5_location, cdna["raw"],
                            base_complement(cdna["ref"]), base_complement(cdna["alt"]), "\\", "\\"]
                else:
                    return None

            # -------------------- 3' UTR --------------------
            if cdna["left"]["region"] == "3_prime":
                cdna["left"]["base"] = int(cdna["left"]["base"])
                # Symmetric conversion for negative strand: positive uses pie3[2] + base - 1 -> negative subtracts
                pie3_location = int(pie3[2]) - cdna["left"]["base"] + 1
                genomic_base = reader.get_sequence(mrna.reshape(-1)[3], pie3_location)
                tx_base = complement_base(genomic_base)
                if tx_base == cdna["ref"].upper():
                    # print("In 3' UTR (neg strand):", "chromosome:", mrna.reshape(-1)[3], pie3_location,
                    #       "\nref:", cdna["ref"], "alt:", cdna["alt"])
                    return [mrna[0][0], mrna.reshape(-1)[3], pie3_location, pie3_location, cdna["raw"],
                            base_complement(cdna["ref"]), base_complement(cdna["alt"]), "\\", "\\"]
                else:
                    return None
        if cdna["class"] == "sequence_variant":
            result = find_seq_each_side(mrna, pie5, cds, pie3, cdna, strand)

            if result != None:
                if result[0] == 1:
                    if cdna["op"] == "dup":

                        output = [mrna[0][0], result[1], result[2] - 1, result[2], cdna["raw"], result[6], result[7], result[4], result[5]]
                    else:
                        output = [mrna[0][0], result[1], result[2], result[2], cdna["raw"], result[6], result[7], result[4], result[5]]
                else:
                    if cdna["op"] == "dup":

                        output = [mrna[0][0], result[1], result[5] - 1, result[5], cdna["raw"], result[9], result[10], result[7], result[8]]
                    else:

                        output = [mrna[0][0], result[1], result[5], result[2], cdna["raw"], result[9], result[10], result[7], result[8]]
                return output
            return None


        if cdna["class"] == "tandem_repeat":
            result, original_count = find_tandem_repeat_loci(mrna, pie5, cds,  pie3, cdna, strand)
            if result != None:
                return [mrna[0][0], result[1], result[2], result[2], cdna["raw"], result[6], result[7], result[4],
                          result[5]], original_count
            else:
                return None, None

def filter_nm_with_mrna(df_np):
    """
    Filter NM names that have 'mRNA' entries in df_np.

    Parameters:
        df_np: numpy.ndarray
            Data table with at least 3 columns: NM name, gene name, type (e.g. 'mRNA', 'exon', 'CDS')

    Returns:
        valid_nm: list
            List of NM names that contain at least one 'mRNA' entry
    """
    nm_names = np.unique(df_np[:, 0])  # All NM names
    valid_nm = []

    for nm in nm_names:
        rows = df_np[df_np[:, 0] == nm]
        if np.any(rows[:, 2] == 'mRNA'):  # Check if mRNA exists
            valid_nm.append(nm)

    return valid_nm

def find_cDNA_location(df,cdna_info, NM_input):

    df_np = np.array(df)
    #print("df_np", df_np)

    valid_nm = filter_nm_with_mrna(df_np)
    NM_name = sorted(valid_nm)
    results = []
    for nm in NM_name:
        if NM_input != None:
            if nm.split(".")[0] != NM_input.split(".")[0]:
                continue
        index = np.where(df_np[:,0]==nm)[0]

        # Skip transcripts on non-standard chromosomes (NW_/NT_/NC_ contig accessions)
        # that the downstream FastaReader cannot handle
        chromosome = str(df_np[index][0][3])
        if re.match(r'^(NW_|NT_|NC_|NG_|NM_|NR_|XM_|XR_)', chromosome):
            continue

        if df_np[index][0][6] == '+':
            exon_index = np.where(df_np[index][:, 2]=='exon')[0]
            exon_seq = df_np[index][exon_index]
            sort_exon_indices = np.argsort(exon_seq[:, 4])
            exon_seq = exon_seq[sort_exon_indices]

            CDS_index = np.where(df_np[index][:, 2]=='CDS')[0]
            CDS_seq = df_np[index][CDS_index]
            sort_CDS_indices = np.argsort(CDS_seq[:, 4])
            CDS_seq = CDS_seq[sort_CDS_indices]

            CDS_seq = calculate_each_cDNA(CDS_seq)


            mRNA_index = np.where(df_np[index][:, 2]=='mRNA')[0]
            mRna_seq = df_np[index][mRNA_index]

            pie_5 = [np.min(CDS_seq[:, 4])-np.min(mRna_seq[:, 4]), np.min(mRna_seq[:, 4]), np.min(CDS_seq[:, 4])-1]
            pie_3 = [-np.max(CDS_seq[:, 5])+np.max(mRna_seq[:, 5]), np.max(CDS_seq[:, 5])+1, np.max(mRna_seq[:, 5])]
            #print(mRna_seq)

            #print("CDS_seq", CDS_seq)

            if cdna_info["class"] == "tandem_repeat":
                result, original_count = where_cdna(mRna_seq, pie_5, CDS_seq, pie_3, cdna_info, df_np[index][0][6])
                if result != None:
                    result.append(df_np[index][0][6])
                    result.append(original_count)
            else:
                result = where_cdna(mRna_seq, pie_5, CDS_seq, pie_3, cdna_info, df_np[index][0][6])
                if result != None:
                    result.append(df_np[index][0][6])

            results.append(result)
        if df_np[index][0][6] == "-":
            exon_index = np.where(df_np[index][:, 2]=='exon')[0]
            exon_seq = df_np[index][exon_index]
            sort_exon_indices = np.argsort(exon_seq[:, 4])[::-1]
            exon_seq = exon_seq[sort_exon_indices]

            CDS_index = np.where(df_np[index][:, 2]=='CDS')[0]
            CDS_seq = df_np[index][CDS_index]
            sort_CDS_indices = np.argsort(CDS_seq[:, 4])[::-1]
            CDS_seq = CDS_seq[sort_CDS_indices]

            CDS_seq = calculate_each_cDNA(CDS_seq)

            mRNA_index = np.where(df_np[index][:, 2]=='mRNA')[0]
            mRna_seq = df_np[index][mRNA_index]

            pie_5 = [np.max(mRna_seq[:, 5])-np.max(CDS_seq[:, 5]), np.max(CDS_seq[:, 5])+1, np.max(mRna_seq[:, 5])]
            pie_3 = [np.min(CDS_seq[:, 4])-np.min(mRna_seq[:, 4]), np.min(mRna_seq[:, 4]), np.min(CDS_seq[:, 4])-1]

            #print("CDS", CDS_seq, "pie_5", pie_5)



            if cdna_info["class"] == "tandem_repeat":
                result, original_count = where_cdna(mRna_seq, pie_5, CDS_seq, pie_3, cdna_info, df_np[index][0][6])
                if result != None:
                    result.append(df_np[index][0][6])
                    result.append(original_count)
            else:
                result = where_cdna(mRna_seq, pie_5, CDS_seq, pie_3, cdna_info, df_np[index][0][6])
                if result!=None:
                    result.append(df_np[index][0][6])

            results.append(result)

    return results


def infer_variant_from_protein(protein_variant, chrom):
    """
    Infer possible nucleotide changes from a protein variant string

    Args:
    protein_variant: String in format "single_letter+number+single_letter" or "three_letter+number+three_letter"
                    Example: "D123E", "Asp123Glu"

    Returns:
    List of possible cDNA changes
    """
    # Amino acid three-letter to one-letter mapping
    aa_three_to_one = {
        'Ala': 'A', 'Arg': 'R', 'Asn': 'N', 'Asp': 'D', 'Cys': 'C',
        'Glu': 'E', 'Gln': 'Q', 'Gly': 'G', 'His': 'H', 'Ile': 'I',
        'Leu': 'L', 'Lys': 'K', 'Met': 'M', 'Phe': 'F', 'Pro': 'P',
        'Ser': 'S', 'Thr': 'T', 'Trp': 'W', 'Tyr': 'Y', 'Val': 'V',
        'Ter': '*', 'Stop': '*'
    }

    if chrom != "MT":
        # Genetic code table: amino acid to possible codons
        aa_to_codons = {
            'A': ['GCT', 'GCC', 'GCA', 'GCG'],  # Alanine
            'R': ['CGT', 'CGC', 'CGA', 'CGG', 'AGA', 'AGG'],  # Arginine
            'N': ['AAT', 'AAC'],  # Asparagine
            'D': ['GAT', 'GAC'],  # Aspartic acid
            'C': ['TGT', 'TGC'],  # Cysteine
            'E': ['GAA', 'GAG'],  # Glutamic acid
            'Q': ['CAA', 'CAG'],  # Glutamine
            'G': ['GGT', 'GGC', 'GGA', 'GGG'],  # Glycine
            'H': ['CAT', 'CAC'],  # Histidine
            'I': ['ATT', 'ATC', 'ATA'],  # Isoleucine
            'L': ['TTA', 'TTG', 'CTT', 'CTC', 'CTA', 'CTG'],  # Leucine
            'K': ['AAA', 'AAG'],  # Lysine
            'M': ['ATG'],  # Methionine
            'F': ['TTT', 'TTC'],  # Phenylalanine
            'P': ['CCT', 'CCC', 'CCA', 'CCG'],  # Proline
            'S': ['TCT', 'TCC', 'TCA', 'TCG', 'AGT', 'AGC'],  # Serine
            'T': ['ACT', 'ACC', 'ACA', 'ACG'],  # Threonine
            'W': ['TGG'],  # Tryptophan
            'Y': ['TAT', 'TAC'],  # Tyrosine
            'V': ['GTT', 'GTC', 'GTA', 'GTG'],  # Valine
            '*': ['TAA', 'TAG', 'TGA'],
            'X': ['TAA', 'TAG', 'TGA']# Stop codons
        }
    else:
        aa_to_codons = {
    'A': ['GCT', 'GCC', 'GCA', 'GCG'],                   # Ala
    'R': ['CGT', 'CGC', 'CGA', 'CGG'],                   # Arg (Note: in mitochondria AGA/AGG are stop, not Arg)
    'N': ['AAT', 'AAC'],                                 # Asn
    'D': ['GAT', 'GAC'],                                 # Asp
    'C': ['TGT', 'TGC'],                                 # Cys
    'E': ['GAA', 'GAG'],                                 # Glu
    'Q': ['CAA', 'CAG'],                                 # Gln
    'G': ['GGT', 'GGC', 'GGA', 'GGG'],                   # Gly
    'H': ['CAT', 'CAC'],                                 # His
    'I': ['ATT', 'ATC'],                                 # Ile (mitochondrial ATA->Met, not Ile)
    'L': ['TTA', 'TTG', 'CTT', 'CTC', 'CTA', 'CTG'],     # Leu
    'K': ['AAA', 'AAG'],                                 # Lys
    'M': ['ATG', 'ATA'],                                 # Met (mitochondrial ATA->Met)
    'F': ['TTT', 'TTC'],                                 # Phe
    'P': ['CCT', 'CCC', 'CCA', 'CCG'],                   # Pro
    'S': ['TCT', 'TCC', 'TCA', 'TCG', 'AGT', 'AGC'],     # Ser
    'T': ['ACT', 'ACC', 'ACA', 'ACG'],                   # Thr
    'W': ['TGG', 'TGA'],                                 # Trp (mitochondrial TGA->Trp)
    'Y': ['TAT', 'TAC'],                                 # Tyr
    'V': ['GTT', 'GTC', 'GTA', 'GTG'],                   # Val
    '*': ['TAA', 'TAG', 'AGA', 'AGG'],                   # Mitochondrial stop (Note: TGA is Trp, not stop)
                        }

    # Parse input
    original_aa = None
    position = None
    new_aa = None

    # Try to match three-letter format (e.g. "Asp123Glu")
    import re
    three_letter_pattern = r'([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2})'
    match = re.match(three_letter_pattern, protein_variant)

    if match:
        original_aa_three = match.group(1)
        position = int(match.group(2))
        new_aa_three = match.group(3)

        # Convert to single letter
        original_aa = aa_three_to_one.get(original_aa_three)
        new_aa = aa_three_to_one.get(new_aa_three)
    else:
        # Try to match single-letter format (e.g. "D123E")
        one_letter_pattern = r'([A-Z*])(\d+)([A-Z*])'
        match = re.match(one_letter_pattern, protein_variant)

        if match:
            original_aa = match.group(1)
            position = int(match.group(2))
            new_aa = match.group(3)

    if not original_aa or not new_aa or not position:
        return ["Unable to parse input format"]

    # Calculate cDNA position (protein position * 3)
    cdna_position = position * 3

    # Get all possible codons for original and new amino acids
    original_codons = aa_to_codons.get(original_aa, [])
    new_codons = aa_to_codons.get(new_aa, [])

    if not original_codons or not new_codons:
        return ["Invalid amino acid code"]

    # Find all possible single nucleotide changes
    possible_variants = []

    for orig_codon in original_codons:
        for new_codon in new_codons:
            # Check if two codons differ by only one nucleotide
            differences = sum(1 for i in range(3) if orig_codon[i] != new_codon[i])

            if differences == 1:
                # Find the differing position
                for i in range(3):
                    if orig_codon[i] != new_codon[i]:
                        # Calculate the exact position in cDNA
                        exact_position = cdna_position - 2 + i
                        variant = f"c.{exact_position}{orig_codon[i]}>{new_codon[i]}"
                        possible_variants.append(variant)

    # Deduplicate and sort
    possible_variants = sorted(list(set(possible_variants)))

    return possible_variants if possible_variants else ["No possible single nucleotide changes found"]


def final_confirm(df_data, gene_symbol):
    related_genes = gene_name_search(gene_symbol)
    related_genes = [related_genes[0][1]] + related_genes[0][2]
    df_data_NM = df_data["Transcript"]
    see_gff = _read_gff_cached("./../hg38_database/refactored_gff_simple.txt")

    # Filter logic
    filtered_transcripts = []
    for transcript_id in df_data_NM:
        # Look up this transcript ID in GFF
        gff_match = see_gff[see_gff["transcript_id"] == transcript_id]
        if not gff_match.empty:
            gene_symbol_in_gff = gff_match["GeneSymbol"].iloc[0]
            # Check if gene symbol is in the related gene list
            if gene_symbol_in_gff in related_genes:
                filtered_transcripts.append(transcript_id)

    # Return complete DataFrame with filtered transcripts
    result_df = df_data[df_data["Transcript"].isin(filtered_transcripts)]
    return result_df


def convert_protein_mutation(mutation):
    """
    Convert single-letter protein mutation notation to three-letter form

    Args:
        mutation: str, Protein mutation notation, e.g. "E847K" or "K456*"

    Returns:
        list: List of all possible three-letter forms
    """
    # Single-letter to three-letter amino acid code mapping
    aa_map = {
        'A': 'Ala', 'R': 'Arg', 'N': 'Asn', 'D': 'Asp', 'C': 'Cys',
        'Q': 'Gln', 'E': 'Glu', 'G': 'Gly', 'H': 'His', 'I': 'Ile',
        'L': 'Leu', 'K': 'Lys', 'M': 'Met', 'F': 'Phe', 'P': 'Pro',
        'S': 'Ser', 'T': 'Thr', 'W': 'Trp', 'Y': 'Tyr', 'V': 'Val',
        '*': ['Stop', 'Ter'], 'X': ['Stop', 'Ter']  # Stop codon has two representations
    }

    # Parse mutation format using regex
    # Match pattern: letter + number + letter/*
    match = re.match(r'^([A-Z])(\d+)([\*A-Z])$', mutation.upper())

    if not match:
        #print("Format does not match shorthand codon naming convention")

        return [mutation]

    original_aa = match.group(1)
    position = match.group(2)
    mutated_aa = match.group(3)

    # Validate amino acid codes
    if original_aa not in aa_map or mutated_aa not in aa_map:
        raise ValueError(f"Invalid amino acid code: {original_aa} or {mutated_aa}")

    # Get three-letter code for original amino acid
    original_aa_three = aa_map[original_aa]

    # Get three-letter code for mutated amino acid
    mutated_aa_three = aa_map[mutated_aa]

    results = []

    # If stop codon, return both possible representations
    if (mutated_aa == '*' or mutated_aa == "X") and original_aa != '*' and original_aa != "X":
        for term in mutated_aa_three:
                results.append(f"{original_aa_three}{position}{term}")
    elif (original_aa == '*' or original_aa == "X") and mutated_aa != '*' and mutated_aa != "X":
        for term in original_aa_three:
                results.append(f"{term}{position}{mutated_aa_three}")
    elif (mutated_aa == '*' or mutated_aa == "X") and (original_aa == '*' or original_aa == "X"):
        for term_1 in mutated_aa_three:
            for term_2 in original_aa_three:
                results.append(f"{term_2}{position}{term_1}")
    else:
        # Normal missense mutation
        results.append(f"{original_aa_three}{position}{mutated_aa_three}")

    return results

def final_confirm_protein(df_data, protein_input, protein_norm):
    if protein_norm == True:
        protein_list = convert_protein_mutation(protein_input)
        protein_match = df_data[df_data["Protein"].isin(protein_list)]
    else:
        if protein_input in df_data["Protein"].values:
            protein_match = df_data[df_data["Protein"] == protein_input]
        else:
            # Method 2: If key may have other trailing characters (e.g. ~), use contains match
            protein_match = df_data[df_data["Protein"].str.contains(protein_input, na=False)]

    return protein_match


def normalize_hgvs_c_dot(c_dot: str) -> Tuple[str, Optional[str]]:
    """
    Returns: (normalized_c_dot, tail_sequence_or_None)
    """

    s = c_dot.strip()

    # --- New: normalize '-->' or '->' (with optional spaces) to '>' (handles c.1138-2A-->G / c.88A-->G etc.) ---
    # Example: "c.1138-2A-->G" -> "c.1138-2A>G"
    # Use \s* to match optional whitespace, --?> matches "->" and "-->"
    s = re.sub(r'\s*--?>\s*', '>', s)

    # === Step 0: Handle numeric length del/dup with special markers (+, -, *) ===
    # Example: c.392+4del4 -> c.392+4_392+7del
    # Example: c.392-8del4 -> c.392-8_392-5del
    # Example: c.-188del5 -> c.-188_-184del
    # Example: c.*66del4 -> c.*66_*69del
    m_special_len = re.match(r'^c\.([-*]?\d+[+-]?\d*)(del|dup)(\d+)$', s)
    if m_special_len:
        pos_str = m_special_len.group(1)  # Position string, e.g. "392+4", "-188", "*66"
        tag = m_special_len.group(2)  # del/dup
        length = int(m_special_len.group(3))

        # Parse position string
        m_pos = re.match(r'^([-*]?)(\d+)([+-]?)(\d*)$', pos_str)
        if m_pos:
            prefix = m_pos.group(1)  # Could be "", "-", "*"
            num1 = int(m_pos.group(2))
            separator = m_pos.group(3)  # Could be "", "+", "-"
            num2 = m_pos.group(4)  # Could be "" or digit string

            if separator and num2:  # Format like "392+4" or "392-8"
                # Handle relative position
                start_num2 = int(num2)
                end_num2 = start_num2 + length - 1
                if separator == '+':
                    # c.392+4del4 -> c.392+4_392+7del
                    normalized = f'c.{num1}+{start_num2}_{num1}+{end_num2}{tag}'
                else:  # separator == '-'
                    # c.392-8del4 -> c.392-8_392-5del
                    normalized = f'c.{num1}-{start_num2}_{num1}-{end_num2}{tag}'
            else:  # Format like "-188" or "*66"
                # Handle absolute position (with prefix)
                end_num1 = num1 + length - 1
                if prefix:
                    # c.-188del5 -> c.-188_-184del
                    # c.*66del4 -> c.*66_*69del
                    normalized = f'c.{prefix}{num1}_{prefix}{end_num1}{tag}'
                else:
                    # Normal case, should not reach here as Step D handles it
                    normalized = f'c.{num1}_{end_num1}{tag}'

            return normalized, None

    # === Step A: Handle range + delSEQ insSEQ precisely ===
    # Example: c.900_905delGTAAAinsG -> c.900_905delinsG, tail="GTAAA"
    m_delins_range = re.match(r'^(c\.\d+_\d+)del([A-Za-z]+)ins([A-Za-z]+)$', s)
    if m_delins_range:
        range_part = m_delins_range.group(1)
        del_seq = m_delins_range.group(2)
        ins_seq = m_delins_range.group(3)
        normalized = f"{range_part}delins{ins_seq}"
        return normalized, del_seq

    # === Step B: Handle old rule del<seq>ins -> delins ===
    # Example: c.10del3insA -> c.10delins
    if 'del' in s and 'ins' in s:
        s2 = re.sub(r'del[a-zA-Z0-9]+ins', 'delins', s)
        if s2 != s:
            return s2, None

    # === Step C: Existing delins -> no processing ===
    if 'delins' in s:
        return s, None

    # === Step D: Handle numeric length del/dup (e.g. c.420del9) ===
    m_numeric_len = re.match(r'^c\.(\d+)(del|dup)(\d+)$', s)
    if m_numeric_len:
        start = int(m_numeric_len.group(1))
        tag = m_numeric_len.group(2)  # del/dup
        length = int(m_numeric_len.group(3))
        end = start + length - 1
        normalized = f'c.{start}_{end}{tag}'
        return normalized, None

    # === Step E: Handle range + delSEQ / dupSEQ (SEQ is letters) ===
    m_range_seq = re.match(r'^(c\.\d+_\d+)(del|dup)([A-Za-z]+)$', s)
    if m_range_seq:
        range_part = m_range_seq.group(1)
        tag = m_range_seq.group(2)
        seq = m_range_seq.group(3)
        normalized = f'{range_part}{tag}'
        return normalized, seq

    # === Step F: Regular tail truncation ===
    m_tail = re.search(r'(del|dup)([A-Za-z0-9]+)$', s)
    if m_tail:
        tag = m_tail.group(1)
        tail_seq = m_tail.group(2)
        normalized = re.sub(r'(del|dup)[A-Za-z0-9]+$', r'\1', s)
        return normalized, tail_seq

    # === default ===
    return s, None


def is_valid_protein(pattern: str) -> bool:
    """
    Check if protein matches any of the following formats:
    1) Single uppercase amino acid letter or * or X
       or Single uppercase AA letter / * / X + number + single uppercase AA letter / * / X

    2) Three-letter AA name / Stop / Ter
       or Three-letter AA name / Stop / Ter + number + three-letter AA name / Stop / Ter
    """

    # Standard amino acid three-letter abbreviation list
    three_letter_amino_acids = [
        "Ala", "Arg", "Asn", "Asp", "Cys", "Gln", "Glu", "Gly", "His", "Ile",
        "Leu", "Lys", "Met", "Phe", "Pro", "Ser", "Thr", "Trp", "Tyr", "Val",
        "Sec", "Pyl",  # Special
        "Stop", "Ter"  # Stop codons
    ]

    # Format 1: Single-letter amino acid or * or X
    pattern_single = r"(?:[A-Z\*X])(?:\d+(?:[A-Z\*X]))?$"

    # Format 2: Only standard three-letter amino acid names
    # Create regex pattern for three-letter format
    three_letter_pattern = "|".join(three_letter_amino_acids)
    pattern_three = rf"(?:{three_letter_pattern})(?:\d+(?:{three_letter_pattern}))?$"

    full_pattern = rf"^(?:{pattern_single}|{pattern_three})$"

    return re.fullmatch(full_pattern, pattern, re.IGNORECASE) is not None

def extract_first_amino_acid(hgvs_variant):
    """
    Extract the first amino acid and its position from HGVS protein variant description
    Single-letter abbreviation auto-converted to three-letter abbreviation
    """

    # Single-letter to three-letter amino acid abbreviation mapping table
    aa_map = {
        'A': 'Ala', 'R': 'Arg', 'N': 'Asn', 'D': 'Asp', 'C': 'Cys',
        'Q': 'Gln', 'E': 'Glu', 'G': 'Gly', 'H': 'His', 'I': 'Ile',
        'L': 'Leu', 'K': 'Lys', 'M': 'Met', 'F': 'Phe', 'P': 'Pro',
        'S': 'Ser', 'T': 'Thr', 'W': 'Trp', 'Y': 'Tyr', 'V': 'Val',
        'X': 'Ter', '*': 'Ter'
    }

    # Special case: if fs (frameshift mutation), handle specially
    if 'fs' in hgvs_variant:
        parts = hgvs_variant.split('fs')[0]

        # Handle single-letter amino acid case
        if len(parts) > 0 and parts[0].isalpha() and parts[0].isupper():
            # Extract amino acid and number
            i = 0
            while i < len(parts) and parts[i].isalpha():
                i += 1

            amino_acid = parts[:i]
            position = ''
            j = i
            while j < len(parts) and parts[j].isdigit():
                position += parts[j]
                j += 1

            # Convert single-letter abbreviation
            if len(amino_acid) == 1:
                return aa_map.get(amino_acid, amino_acid) + position
            else:
                return amino_acid + position

    # Find first digit position
    first_digit_pos = -1
    for i, char in enumerate(hgvs_variant):
        if char.isdigit():
            first_digit_pos = i
            break

    if first_digit_pos == -1:
        return hgvs_variant

    # Find amino acid part (all letters before digits)
    amino_acid_end = first_digit_pos
    amino_acid_start = amino_acid_end - 1

    # Look ahead for all consecutive uppercase letters (may include following lowercase)
    while amino_acid_start >= 0 and hgvs_variant[amino_acid_start].isalpha():
        amino_acid_start -= 1

    amino_acid_start += 1
    amino_acid = hgvs_variant[amino_acid_start:amino_acid_end]

    # Extract position number
    position_start = first_digit_pos
    position_end = position_start

    while position_end < len(hgvs_variant) and hgvs_variant[position_end].isdigit():
        position_end += 1

    position = hgvs_variant[position_start:position_end]

    # If amino acid is single-letter, convert to three-letter
    if len(amino_acid) == 1 and amino_acid in aa_map:
        amino_acid = aa_map[amino_acid]

    return amino_acid + position

def get_diff(ref: str, alt: str):
    """
    Return the differing part between ref and alt (only return the non-empty one).
    If both ref_diff and alt_diff are empty, return "".
    """
    # Quick handling
    if ref == alt:
        return ""

    if not ref:
        return alt
    if not alt:
        return ref

    # Left longest common prefix
    i = 0
    min_len = min(len(ref), len(alt))
    while i < min_len and ref[i] == alt[i]:
        i += 1

    # Right longest common suffix
    j = 0
    while j < (len(ref) - i) and j < (len(alt) - i) and ref[-(j + 1)] == alt[-(j + 1)]:
        j += 1

    # Take the middle differing part
    ref_diff = ref[i: len(ref) - j] if (len(ref) - j) > i else ""
    alt_diff = alt[i: len(alt) - j] if (len(alt) - j) > i else ""

    # Return the only non-empty one
    if ref_diff:
        return ref_diff
    if alt_diff:
        return alt_diff

    return ""

def clean_c_format(s: str) -> str:
    """
    Check if input string is in c.[] or c.() format, if so, remove brackets.
    Examples:
    c.[abc] -> c.abc
    c.(xyz) -> c.xyz
    """
    if s.startswith("c.[") and s.endswith("]"):
        return "c." + s[3:-1]
    if s.startswith("c.(") and s.endswith(")"):
        return "c." + s[3:-1]
    return s


def clean_p_format(s: str) -> str:
    """
    Check if input string is in p.[] or p.() format, if so, remove brackets.
    Examples:
    p.[123] -> p.123
    p.(ttt) -> p.ttt
    """
    if s.startswith("[") and s.endswith("]"):
        return s[1:-1]
    if s.startswith("(") and s.endswith(")"):
        return s[1:-1]
    return s

def compare_sequences(a: str, b: str):
    # Find Longest Common Substring
    m, n = len(a), len(b)
    dp = [[0] * (n + 1) for _ in range(m + 1)]
    length = 0
    end_pos_a = 0

    for i in range(1, m + 1):
        for j in range(1, n + 1):
            if a[i - 1] == b[j - 1]:
                dp[i][j] = dp[i - 1][j - 1] + 1
                if dp[i][j] > length:
                    length = dp[i][j]
                    end_pos_a = i
            else:
                dp[i][j] = 0

    # Longest common substring
    common = a[end_pos_a - length: end_pos_a]

    # Find common substring positions in A and B
    pos_a = a.find(common)
    pos_b = b.find(common)

    diff_a = (a[:pos_a], a[pos_a + length:])
    diff_b = (b[:pos_b], b[pos_b + length:])

    return {
        "common": common,
        "diff_a": diff_a,
        "diff_b": diff_b
    }


def extract_descriptions(data):
    """
    Extract all cdna_predictions description fields from the input data structure
    """
    if not data:
        return []

    item = data[0]  # Because the example is a list with only one element
    predictions = item.get("cdna_predictions", [])

    return [p.get("description") for p in predictions if "description" in p]


def fast_find_gene(genesymbol):
    cff = _read_gff_cached("./../hg38_database/refactored_gff_simple.txt")

    # Filter rows matching GeneSymbol
    match = cff[cff["GeneSymbol"] == genesymbol]

    if match.empty:
        return None  # Or raise Exception("Gene not found")

    # Return chromosome column of the first row
    return match.iloc[0]["chromosome"]

def fast_find_gene_start_end_strand(genesymbol):
    cff = _read_gff_cached("./../hg38_database/refactored_gff_simple.txt")

    # Filter rows matching GeneSymbol
    match = cff[cff["GeneSymbol"] == genesymbol]

    if match.empty:
        return None  # Or raise Exception("Gene not found")

    # Return chromosome column of the first row
    return match.iloc[0]["strand"], match.iloc[0]["start"], match.iloc[0]["end"]

def hg19_to_hg38(chrom, pos_1based):
    """
    chrom: 'chr1'
    pos_1based: int
    """
    chain_file = os.path.join(os.path.dirname(__file__), "..", "hg38_database", "hg19ToHg38.over.chain.gz")
    lo = LiftOver(chain_file)
    res = lo.convert_coordinate(chrom, pos_1based - 1)
    if not res:
        return None
    chr38, pos38_0based, strand, _ = res[0]
    return chr38, pos38_0based + 1, strand

def is_outside_range(start, end, range_start, range_end):
    """
    Check if [start, end] is completely outside [range_start, range_end]
    """
    return end < range_start or start > range_end

def fast_find_gene_pos_range(genesymbol, g_dna_json):
    """
    Check if the gene start position for genesymbol
    is in the same order of magnitude (same power of 10) as start_input

    Returns:
        True / False
    """

    start_input = g_dna_json["start_position"]

    end_input = g_dna_json["end_position"]

    gene_info = pd.read_csv("./extracted_genes.tsv", sep="\t")

    # Get gene start position
    rows = gene_info[gene_info["GeneSymbol"] == genesymbol]
    if rows.empty:
        return False

    genesymbol_start = int(rows["start"].iloc[0])

    genesymbol_end = int(rows["end"].iloc[0])


    start_input = int(start_input)

    # Non-positive numbers cannot define order of magnitude
    if genesymbol_start <= 0 or start_input <= 0:
        return False

    # Compare order of magnitude (power of 10)
    magnitude_gene = int(math.log10(genesymbol_start))
    magnitude_input = int(math.log10(start_input))

    magnitude_ = magnitude_gene == magnitude_input
    #print("genesymbol_start", genesymbol_start, "genesymbol_end", genesymbol_end)

    #print("position in", start_input)

    if magnitude_:
        # start_input ~ end_input is completely outside the gene interval
        if is_outside_range(start_input, end_input, genesymbol_start, genesymbol_end):
            chromosome = rows["chromosome"].iloc[0]

            #print("Before liftover:", start_input, end_input)


            start_input = hg19_to_hg38(f"chr{chromosome}", start_input)[1]
            end_input = hg19_to_hg38(f"chr{chromosome}", end_input)[1]

            if start_input is None or end_input is None:
                #print("liftover failed or returned empty for start/end; keeping original coordinates")

                return magnitude_, g_dna_json

            suffix = get_variant_suffix(g_dna_json["variant_string"])

            if start_input == end_input:
                new_variant_string = f"g.{start_input}{suffix}"
            else:
                new_variant_string = f"g.{start_input}_{end_input}{suffix}"

            #print("After liftover:", start_input, end_input)

            new_json = copy.deepcopy(g_dna_json)
            new_json["variant_string"] = new_variant_string
            new_json["start_position"] = start_input
            new_json["end_position"] = end_input

            return magnitude_, new_json

    return magnitude_, g_dna_json



def correct_variant_string(v):
    """
    v: dict, containing variant_string, start_position, end_position and other fields
    Auto-correct position numbers in variant_string to start_position / end_position

    Adapts to the following formats:
    m.555G>T
    m.555dup
    m.555del
    m.555delinsXXX
    m.555_556dup
    m.555_556del
    m.555_556delinsXXX
    m.555_556inv
    """

    start = v["start_position"]
    end = v["end_position"]
    s = v["variant_string"]

    # Match numbers in all HGVS position formats
    # Capture two types of patterns:
    # 1. Single point: m.555X>Y, m.555dup, m.555del, m.555delins...
    # 2. Range: m.555_556dup, m.555_556delinsXYZ
    #
    # Regex Description:
    # (?<=m\.) ensures numbers only appear after m., not elsewhere
    # (\d+)(?:_(\d+))?  Capture start_position, optionally capture end_position
    pattern = r"(?<=m\.)(\d+)(?:_(\d+))?"

    def repl(match):
        left = int(match.group(1))
        right = match.group(2)
        if right:
            right = int(right)
            # For range variants, replace directly with start_position and end_position
            return f"{start}_{end}"
        else:
            # Single point variant
            return f"{start}"

    new_s = re.sub(pattern, repl, s)

    return new_s

def get_variant_suffix(variant_string: str) -> str:
    """
    Extract the "part after the number" (suffix) from HGVS-like variant strings.
    Return the substring after the coordinate part; if no number is found, return the empty tail of the original string.

    Examples:
      'g.80811266_81194921del' -> 'del'
      'g.80811266G>T'           -> 'G>T'
      'g.80811266_80811267insGGT' -> 'insGGT'
      'g.80811266GA[2]'         -> 'GA[2]'
    """
    if variant_string is None:
        return ''
    s = variant_string.strip()

    # Try to match optional prefix (e.g. g. or c.) and coordinates: number or number_number
    m = re.match(r'^[A-Za-z]*\.?\d+(?:_\d+)?', s)
    if m:
        return s[m.end():]
    # Fallback: if no match at start (e.g. irregular string format), find first digit sequence and return content after it
    m2 = re.search(r'\d+(?:_\d+)?', s)
    if m2:
        return s[m2.end():]
    # If no digits at all, return empty string (alternatively, return s itself)
    return ''


def parse_variant_change(change: str) -> dict:
    """
    Parse variant description string, e.g.:
    C>T, dupTA, delinsATG, insATG, inv, dup, del
    """

    change = change.strip()

    # SNV: C>T
    m = re.fullmatch(r'([ACGT])>([ACGT])', change)
    if m:
        return {
            "type": "SNV",
            "ref": m.group(1),
            "alt": m.group(2),
            "raw": change
        }

    # delinsATG
    m = re.fullmatch(r'delins([ACGT]+)', change)
    if m:
        return {
            "type": "delins",
            "ref": None,
            "alt": m.group(1),
            "raw": change
        }

    # insATG
    m = re.fullmatch(r'ins([ACGT]+)', change)
    if m:
        return {
            "type": "ins",
            "ref": None,
            "alt": m.group(1),
            "raw": change
        }

    # dupTA / dup
    m = re.fullmatch(r'dup([ACGT]+)?', change)
    if m:
        return {
            "type": "dup",
            "ref": None,
            "alt": m.group(1),
            "raw": change
        }

    # del
    if change == "del":
        return {
            "type": "del",
            "ref": None,
            "alt": None,
            "raw": change
        }

    # inv
    if change == "inv":
        return {
            "type": "inv",
            "ref": None,
            "alt": None,
            "raw": change
        }

    # Unrecognized
    return {
        "type": "unknown",
        "ref": None,
        "alt": None,
        "raw": change
    }

def build_variant_suffix(info: dict) -> str:
    """
    Based on the dict produced by parse_variant_change
    Rebuild the variant suffix string
    """

    vtype = info.get("type")
    ref = info.get("ref")
    alt = info.get("alt")
    raw = info.get("raw")

    if vtype == "SNV":
        if ref and alt:
            return f"{ref}>{alt}"
        return raw

    if vtype == "delins":
        if alt:
            return f"delins{alt}"
        return raw

    if vtype == "ins":
        if alt:
            return f"ins{alt}"
        return raw

    if vtype == "dup":
        if alt:
            return f"dup{alt}"
        return "dup"

    if vtype == "del":
        return "del"

    if vtype == "inv":
        return "inv"

    return raw

def normalize_variant_final(
    genesymbol: Optional[str] = None,
    protein: Optional[str] = None,
    cDNA_input: Optional[str] = None,
    g_DNA_input: Optional[str] = None,
    m_DNA_input: Optional[str] = None,
    NM_input: Optional[str] = None,
    chromosome = None
) -> Optional[pd.DataFrame]:
    # Initialize internal variables
    results_list = []
    df = None
    combined_df = None
    tail = None
    protein_result_json = None

    key = None

    results = None
    results_list = []

    if genesymbol != None:
        chromosome = fast_find_gene(genesymbol)

    if protein != None:
        if protein[0] == "p":
            protein = protein.split(".")[1]
        protein = clean_p_format(protein)

    if cDNA_input != None:
        if len(cDNA_input.split("."))<2:
            if cDNA_input[0] != "c":
                cDNA_input = "c." + cDNA_input
        cDNA_input = clean_c_format(cDNA_input)
        cDNA_input, tail = normalize_hgvs_c_dot(cDNA_input)

    if g_DNA_input != None:
        if len(g_DNA_input.split("."))<2:
            if g_DNA_input[0] != "g":
                g_DNA_input = "g." + g_DNA_input
        g_DNA_input_json = classify_g_variant(g_DNA_input)
        #print(g_DNA_input_json)

        if genesymbol != None:
            key, g_DNA_input_json = fast_find_gene_pos_range(genesymbol, g_DNA_input_json)
            if key == False:
                g_DNA_normalize = find_g(genesymbol, g_DNA_input_json)
                #print(g_DNA_normalize)


    if m_DNA_input != None:
        if len(m_DNA_input.split("."))<2:
            if m_DNA_input[0] != "m":
                m_DNA_input = "m." + m_DNA_input
        m_DNA_input_json = classify_m_variant(m_DNA_input)

        m_DNA_normalize, genesymbol = find_m(m_DNA_input_json, m_DNA_input)
        #print(m_DNA_normalize)

    if protein != None:
        if is_valid_protein(protein):
            if chromosome != None:
                result = infer_variant_from_protein(protein, chromosome)
        else:
            protein_parser = ProteinVariantParser(chromosome)
            protein_result_json = protein_parser.process_variants_to_json([protein])
            result = extract_descriptions(protein_result_json)
            #print(result)

            if cDNA_input == None:
                result = result

        if chromosome != None:
            if chromosome == "MT":
                if m_DNA_input == None:
                    df = process_m_variants(result, genesymbol, fast_find_gene_start_end_strand, classify_m_variant, correct_variant_string, find_m)
            else:
                cDNA_list = result
                df, results_list = process_protein_list(
                    cDNA_list=cDNA_list,
                    cDNA_input=cDNA_input,  # Process all cDNA
                    genesymbol=genesymbol,
                    NM_input=NM_input,
                    tail=tail,
                    protein=protein,
                    protein_result_json=protein_result_json,

                    # Pass to helper function
                    parse_cdna=parse_cdna,
                    search_genes_in_gencode=search_genes_in_gencode,
                    find_transcripts_by_genesymbol=find_transcripts_by_genesymbol,
                    find_transcripts_by_region=find_transcripts_by_region,
                    find_cDNA_location=find_cDNA_location,
                    normalize_variant=normalize_variant,
                    final_confirm=final_confirm,
                    final_confirm_protein=final_confirm_protein,
                    get_diff=get_diff,
                    compare_sequences=compare_sequences,
                    reverse_complement=reverse_complement,
                    protein_normalized=protein_normalized,
                    is_valid_protein=is_valid_protein,
                    extract_first_amino_acid=extract_first_amino_acid,
                )
    if cDNA_input != None and results_list == []:
        df = process_cdna_input(
            cDNA_input=cDNA_input,
            results_list=results_list,
            genesymbol=genesymbol,
            NM_input=NM_input,
            tail=tail,
            protein=protein,
            protein_result_json=protein_result_json,
            parse_cdna=parse_cdna,
            search_genes_in_gencode=search_genes_in_gencode,
            find_transcripts_by_genesymbol=find_transcripts_by_genesymbol,
            find_transcripts_by_region=find_transcripts_by_region,
            find_cDNA_location=find_cDNA_location,
            normalize_variant=normalize_variant,
            tandem_normalize_variant=tandem_normalize_variant,
            final_confirm=final_confirm,
            get_diff=get_diff,
            compare_sequences=compare_sequences,
            reverse_complement=reverse_complement,
            protein_normalized=protein_normalized
        )

    if g_DNA_input != None and results_list == []:
        df_list = []
        if genesymbol != None:
            if key == False:
                for g_num in range(len(g_DNA_normalize)):
                    cDNA_input = g_DNA_normalize[g_num][2]
                    NM_input = g_DNA_normalize[g_num][1]
                    df = process_cdna_input(
                        cDNA_input=cDNA_input,
                        results_list=results_list,
                        genesymbol=genesymbol,
                        NM_input=NM_input,
                        tail=tail,
                        protein=protein,
                        protein_result_json=protein_result_json,
                        parse_cdna=parse_cdna,
                        search_genes_in_gencode=search_genes_in_gencode,
                        find_transcripts_by_genesymbol=find_transcripts_by_genesymbol,
                        find_transcripts_by_region=find_transcripts_by_region,
                        find_cDNA_location=find_cDNA_location,
                        normalize_variant=normalize_variant,
                        tandem_normalize_variant=tandem_normalize_variant,
                        final_confirm=final_confirm,
                        get_diff=get_diff,
                        compare_sequences=compare_sequences,
                        reverse_complement=reverse_complement,
                        protein_normalized=protein_normalized
                    )
                    if df is not None:
                        df_list.append(df)

            # Merge all DataFrames into one
            if df_list != []:
                combined_df = pd.concat(df_list, ignore_index=True)
                # Further processing or saving of combined_df can be done here
                #print(combined_df.to_string())

                #print(f"Combined DataFrame shape: {combined_df.shape}")

            else:

                #print("No DataFrame was generated")

                if genesymbol != None:
                    combined_df = pd.DataFrame()  # Create empty DataFrame
                    df_nm = get_gff(genesymbol)
                    df_nm = define_cdna_range(df_nm)
                    strand = fast_find_gene_start_end_strand(genesymbol)[0]
                    end_position = None
                    end_chr_position = None
                    start_position = g_DNA_input_json["start_position"]
                    start_chr_position = "%s:%s" % (chromosome, start_position)
                    cdna_list_g = []
                    suffix = get_variant_suffix(g_DNA_input_json["variant_string"])
                    if strand == "-":
                        suffix_info = parse_variant_change(suffix)
                        if suffix_info['ref'] != None:
                            suffix_info['ref'] = reverse_complement(suffix_info['ref'])
                        if suffix_info['alt'] != None:
                            suffix_info['alt'] = reverse_complement(suffix_info['alt'])
                        suffix = build_variant_suffix(suffix_info)
                    if g_DNA_input_json["start_position"] != g_DNA_input_json["end_position"]:
                        end_position = g_DNA_input_json["end_position"]
                        end_chr_position = "%s:%s" % (chromosome, end_position)
                    for j in range(len(df_nm)):
                        cdna_pos = []
                        cdna_pos_start_info = seq_to_c(df_nm.iloc[j, :], genesymbol,
                                            start_chr_position)
                        if cdna_pos_start_info != None:
                            cdna_pos_start = cdna_pos_start_info[0][2]
                            nm = cdna_pos_start_info[0][1]
                            if end_position != None:
                                cdna_pos_end_info = seq_to_c(df_nm.iloc[j, :], genesymbol,
                                                    end_chr_position)
                                if cdna_pos_end_info != None:
                                    cdna_pos_end = cdna_pos_end_info[0][2]
                                    cdna_pos = [nm, (cdna_pos_start+"_"+cdna_pos_end.split(".")[1]+suffix)]
                            else:
                                cdna_pos = [nm, cdna_pos_start+suffix]
                        if cdna_pos != []:
                            cdna_list_g.append(cdna_pos)
                    for g_num in range(len(cdna_list_g)):

                        cDNA_input = cdna_list_g[g_num][1]
                        NM_input = cdna_list_g[g_num][0]

                        df = process_cdna_input(
                            cDNA_input=cDNA_input,
                            results_list=results_list,
                            genesymbol=genesymbol,
                            NM_input=NM_input,
                            tail=tail,
                            protein=protein,
                            protein_result_json=protein_result_json,
                            parse_cdna=parse_cdna,
                            search_genes_in_gencode=search_genes_in_gencode,
                            find_transcripts_by_genesymbol=find_transcripts_by_genesymbol,
                            find_transcripts_by_region=find_transcripts_by_region,
                            find_cDNA_location=find_cDNA_location,
                            normalize_variant=normalize_variant,
                            tandem_normalize_variant=tandem_normalize_variant,
                            final_confirm=final_confirm,
                            get_diff=get_diff,
                            compare_sequences=compare_sequences,
                            reverse_complement=reverse_complement,
                            protein_normalized=protein_normalized
                        )
                        if df is not None:
                            df_list.append(df)
                    if df_list != []:
                        combined_df = pd.concat(df_list, ignore_index=True)
                        # Further processing or saving of combined_df can be done here
                        #print(f"Combined DataFrame shape: {combined_df.shape}")

                        #print(combined_df.to_string())


        else:
            pass



    if g_DNA_input != None and genesymbol == None:
        if chromosome != None:
            #print("g_DNA_input_json", g_DNA_input_json)

            df = process_gdna_input(g_DNA_input_json, results_list, genesymbol, chromosome, reader, get_variant_suffix,
                                    parse_variant_change, find_transcripts_by_genesymbol, find_transcripts_by_region,
                                    reverse_complement, normalize_variant, final_confirm)

            #print(df.to_string())



    if df is not None:
        return filter_df_start_end(df)
    elif combined_df is not None:
        return filter_df_start_end(combined_df)
    elif results_list:
        # If results_list is not empty, consider converting to DataFrame or returning the list directly
        results_list = pd.DataFrame(results_list)
        return filter_df_start_end(results_list)  # Assuming convertible
    else:
        return None



reader = FastaReader("./../hg38_database/chromosome")
# Usage example
if __name__ == "__main__":
    # Example 1: Search for a single gene
##MT-ND6 ; mutation: m.14351T
    result_df = normalize_variant_final(
        genesymbol="LDLR",
        protein="p.Asp129Gly"
    )
    if result_df is not None:
        pass

