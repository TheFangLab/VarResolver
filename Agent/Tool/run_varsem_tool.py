import json
from api_get_seq_information_cmd import get_gff, define_cdna_range, seq_to_c
import numpy as np
from api_find_position_acid import FastaReader, find_tcg_repeats
import subprocess
import re
from run_function_new import normalize_variant_final as _normalize_variant_final_raw


# Cache for normalize_variant_final: keyed by (gene_symbol, cDNA_input)
# This avoids redundant calls when multiple transcripts resolve to the same HGVS
_NVF_CACHE: dict = {}


def normalize_variant_final(genesymbol=None, cDNA_input=None, **kwargs):
    """Wrapper with result caching: identical (gene_symbol, cDNA_input) reuses prior result."""
    key = (genesymbol, cDNA_input)
    if key in _NVF_CACHE:
        cached = _NVF_CACHE[key]
        return cached.copy() if cached is not None else None
    result = _normalize_variant_final_raw(genesymbol=genesymbol, cDNA_input=cDNA_input, **kwargs)
    # Cache the raw result (before any in-place column inserts by callers)
    _NVF_CACHE[key] = result.copy() if result is not None else None
    return result


import pandas as pd
import argparse
import os
from datetime import datetime
from iscn_parser import parse_iscn_to_df

def add_sign_to_location(v_nlp_loc, sign):
    """
    Add a sign (+ or -) before the coordinate number in V_NLP_Loc format

    Parameters:
        v_nlp_loc: string in format like "HBB|intron|2|844|snv_C>A"
        sign: sign to add, should be '+' or '-'

    Returns:
        Modified string, e.g. "HBB|intron|2|+844|snv_C>A"
    """
    if sign not in ('+', '-'):
        raise ValueError("Sign must be '+' or '-'")

    parts = v_nlp_loc.split('|')
    # Coordinate position is the 4th field (index 3)
    parts[3] = f"{sign}{parts[3]}"
    return '|'.join(parts)


def get_transcript_to_exons(df):
    """
    Build a dictionary from DataFrame: transcript_id -> list of [start, end] exon ranges
    Assumes df contains 'TranscriptID' and 'exon_ranges' columns
    """
    from collections import defaultdict

    transcript_exons = defaultdict(list)
    for _, row in df.iterrows():
        transcript_id = row['TranscriptID']
        exon_ranges = row['exon_ranges']
        if isinstance(exon_ranges, list):
            for r in exon_ranges:
                if isinstance(r, (list, tuple)) and len(r) == 2:
                    # Ensure conversion to int to avoid type issues
                    start, end = int(r[0]), int(r[1])
                    transcript_exons[transcript_id].append((start, end))

    # Deduplicate and sort for each transcript
    for tid in transcript_exons:
        # Deduplicate (convert to tuple and use set)
        unique = list(set(transcript_exons[tid]))
        # Sort by start position
        unique.sort(key=lambda x: x[0])
        transcript_exons[tid] = unique

    return dict(transcript_exons)

def point_in_transcript_exons(point, exons):
    """Check if a point is in the given sorted list of exon ranges"""
    for start, end in exons:
        if point < start:
            # Since ranges are sorted, if point < current start, later starts are larger, return False
            return False
        if start <= point <= end:
            return True
    return False

def find_letter_del(gga: str, ga: str) -> str:
    """
    Analyze the letter difference between GGA and GA, return the differing letter

    Parameters:
        gga: longer string (e.g. "GGA")
        ga: shorter string (e.g. "GA")

    Returns:
        The differing letter
    """
    # Ensure gga is longer than ga
    if len(gga) <= len(ga):
        raise ValueError("First argument should be longer than the second")

    # Convert strings to lists for comparison
    gga_list = list(gga)
    ga_list = list(ga)

    # Method 1: Use set difference
    diff_set = set(gga_list) - set(ga_list)
    if len(diff_set) == 1:
        return diff_set.pop()

    # Method 2: If set method doesn't work (due to duplicate letters), compare character by character
    gga_count = {}
    ga_count = {}

    # Count occurrences of each letter
    for char in gga_list:
        gga_count[char] = gga_count.get(char, 0) + 1

    for char in ga_list:
        ga_count[char] = ga_count.get(char, 0) + 1

    # Find the letter with different occurrence count
    for char, count in gga_count.items():
        if ga_count.get(char, 0) < count:
            return char

    # Method 3: If none of the above work, compare by position
    for i in range(len(gga)):
        if i >= len(ga) or gga[i] != ga[i]:
            return gga[i]

    raise ValueError("No differing letter found")

def normalize_hgvs_c_dot(c_dot: str) -> str:
    """
    Normalizes HGVS c.dot notation based on specific cleanup rules:

    Rules:
    1. c.XX_ZZdelY / c.XXdelY      -> Remove tail Y (result: c.XX_ZZdel / c.XXdel)
    2. c.XX_ZZdupY                 -> Remove tail Y (result: c.XX_ZZdup)
    3. c.AA_BBdelXXinsYY           -> Convert to delins (result: c.AA_BBdelinsYY)
    4. c.AAdelXinsYY               -> Convert to delins (result: c.AAdelinsYY)
    """

    # --- Step 1: Handle "del...ins" conversion ---
    # Logic: Replace pattern "del[Sequence]ins" with "delins".
    # Priority: This must run before the truncation logic to preserve the insertion part.
    if 'del' in c_dot and 'ins' in c_dot:
        # Regex explanation:
        # del          : Matches literal 'del'
        # [a-zA-Z0-9]+ : Matches the deleted sequence (bases or numbers) between del and ins
        # ins          : Matches literal 'ins'
        c_dot = re.sub(r'del[a-zA-Z0-9]+ins', 'delins', c_dot)

        # Return immediately. If we continue, the logic below might mistake
        # 'delins' for a 'del' pattern and truncate the insertion sequence.
        return c_dot

    # --- Step 2: Guard Clause for "delins" ---
    # If the string contains "delins" (either originally or from Step 1),
    # avoid truncating it.
    if 'delins' in c_dot:
        return c_dot

    # --- Step 3: Handle "del" and "dup" truncation ---
    # Logic: Remove the sequence immediately following 'del' or 'dup' at the end of the string.
    # Regex explanation:
    # (del|dup)    : Capture Group 1 - Matches either 'del' or 'dup'
    # [a-zA-Z0-9]+ : Matches the tail sequence (e.g., ACT or digits)
    # $            : Anchors to the end of the string
    # Replacement  : r'\1' keeps the captured tag (del/dup) but drops the matched sequence.
    c_dot = re.sub(r'(del|dup)[a-zA-Z0-9]+$', r'\1', c_dot)

    return c_dot

def codon_to_three_letter(codon):
    aa_three_to_one = {
        'Ala': 'A', 'Arg': 'R', 'Asn': 'N', 'Asp': 'D', 'Cys': 'C',
        'Glu': 'E', 'Gln': 'Q', 'Gly': 'G', 'His': 'H', 'Ile': 'I',
        'Leu': 'L', 'Lys': 'K', 'Met': 'M', 'Phe': 'F', 'Pro': 'P',
        'Ser': 'S', 'Thr': 'T', 'Trp': 'W', 'Tyr': 'Y', 'Val': 'V',
        'Ter': '*', 'Stop': '*'
    }

    # One-letter to three-letter
    aa_one_to_three = {v: k for k, v in aa_three_to_one.items()}

    # One-letter amino acid to codons
    aa_to_codons = {
        'A': ['GCT', 'GCC', 'GCA', 'GCG'],
        'R': ['CGT', 'CGC', 'CGA', 'CGG', 'AGA', 'AGG'],
        'N': ['AAT', 'AAC'],
        'D': ['GAT', 'GAC'],
        'C': ['TGT', 'TGC'],
        'E': ['GAA', 'GAG'],
        'Q': ['CAA', 'CAG'],
        'G': ['GGT', 'GGC', 'GGA', 'GGG'],
        'H': ['CAT', 'CAC'],
        'I': ['ATT', 'ATC', 'ATA'],
        'L': ['TTA', 'TTG', 'CTT', 'CTC', 'CTA', 'CTG'],
        'K': ['AAA', 'AAG'],
        'M': ['ATG'],
        'F': ['TTT', 'TTC'],
        'P': ['CCT', 'CCC', 'CCA', 'CCG'],
        'S': ['TCT', 'TCC', 'TCA', 'TCG', 'AGT', 'AGC'],
        'T': ['ACT', 'ACC', 'ACA', 'ACG'],
        'W': ['TGG'],
        'Y': ['TAT', 'TAC'],
        'V': ['GTT', 'GTC', 'GTA', 'GTG'],
        '*': ['TAA', 'TAG', 'TGA']
    }

    codon = codon.upper()

    for aa_one, codons in aa_to_codons.items():
        if codon in codons:
            return aa_one_to_three[aa_one]

    return None

def clean_id(id_value):
    """
    If the id consists of pure digits (e.g. "123"), or "digit_digit" format (e.g. "123_456"),
    return the original string; otherwise return None.
    """
    id_str = str(id_value).strip()
    if not id_str:  # Empty string or whitespace only
        return None
    # Check pure digits
    if id_str.isdigit():
        return id_str
    # Check "digit_digit" format
    if re.fullmatch(r'\d+_\d+', id_str):
        return id_str
    return None
def get_first_signed_number(s):
    # Match: leading sign(s) + digit
    m = re.match(r'([+-]*\d+)', s)
    return m.group(1) if m else None

def reverse_complement(seq):
    """
    Calculate the reverse complement of a DNA sequence

    Parameters:
        seq: DNA sequence string

    Returns:
        Reverse complement sequence
    """
    # Base complement mapping table
    complement_map = {
        'A': 'T', 'T': 'A', 'G': 'C', 'C': 'G',
        'a': 't', 't': 'a', 'g': 'c', 'c': 'g',
        'N': 'N', 'n': 'n'  # For unknown base N, keep unchanged
    }

    # Create reverse complement sequence
    rev_comp = []
    for base in reversed(seq):
        # If base is in mapping table, use complement; otherwise use original base
        rev_comp.append(complement_map.get(base, base))

    return ''.join(rev_comp)


def find_unique_difference(seq1, seq2, expected_diff=1):
    """
    Find the unique differing position between two sequences

    Parameters:
        seq1: first sequence
        seq2: second sequence
        expected_diff: expected number of differing positions, default 1

    Returns:
        If a unique difference is found, returns tuple (position, ref, allele)
        If sequences are identical, returns (-1, None, None)
        If multiple differences exist, returns (-2, None, None)
        If sequence lengths differ, returns (-3, None, None)
    """
    # Check if sequence lengths are the same
    if len(seq1) != len(seq2):
        return -3, None, None

    # Find all differing positions
    diff_positions = []
    for i, (char1, char2) in enumerate(zip(seq1, seq2)):
        if char1 != char2:
            diff_positions.append((i, char1, char2))

    # Return appropriate value based on different cases
    if len(diff_positions) == 0:
        return -1, None, None  # Sequences are identical
    elif len(diff_positions) == expected_diff:
        position, ref, allele = diff_positions[0]
        return position, ref, allele  # Return index and bases of the first differing position
    else:
        return -2, None, None  # Multiple differing positions


def calc_cdna_offset(raw: str, seq_len: int) -> str:
    """
    raw = cdna_pos.split('.')[1]
    seq_len = len(short_seq)

    Rules:
    1) If raw is in x1±x2 format (e.g. 5+5, -3+5, 5-4)
       - new_x2 = x2 + seq_len
       - Return f"{x1}+{new_x2}" or f"{x1}-{new_x2}"

    2) If raw is a single number X1 (positive or negative)
       - Return str(X1 + seq_len)
    """
    seq_len = seq_len - 1
    raw = raw.strip()

    # -------------------------
    # Case A: x1+x2 or x1-x2
    # Match: leading number, sign, trailing number
    # -------------------------
    m = re.fullmatch(r"([+-]?\d+)([+-])(\d+)", raw)
    if m:
        x1 = int(m.group(1))
        sign = m.group(2)
        x2 = int(m.group(3))

        # x2 becomes positive or negative based on sign
        if sign == "-":
            x2 = -x2

        # Calculate new x2
        new_x2 = x2 + seq_len

        # Construct return string
        if new_x2 >= 0:
            return f"{x1}+{new_x2}"
        else:
            return f"{x1}{new_x2}"  # new_x2 carries its own negative sign

    # -------------------------
    # Case B: Single number only
    # -------------------------
    m2 = re.fullmatch(r"[+-]?\d+", raw)
    if m2:
        x1 = int(raw)
        return str(x1 + seq_len)

    raise ValueError(f"Unparseable format: {raw}")

def find_interval(value, intervals):
    for idx, (start, end) in enumerate(intervals):
        if start <= value <= end:
            return idx, (start, end)
    return None, None

def c_to_pos(cds_ranges, CDS_ranges, c_star):

    idx, interval = find_interval(c_star, cds_ranges)

    if interval != None:
        difference = abs(c_star - interval[0])

        pos_start = CDS_ranges[idx][0] + difference

        return pos_start
    else:
        return None



parser = argparse.ArgumentParser()
parser.add_argument('--file_path', required=True)
parser.add_argument('--csv_name', required=True, help='Base path for output JSON file (standardization will be merged into JSON)')
args = parser.parse_args()
csv_name = args.csv_name
# If not an absolute path, build full path based on script directory
if not os.path.isabs(args.file_path):
    script_dir = os.path.dirname(os.path.abspath(__file__))
    file_for_nor = os.path.join(script_dir, args.file_path)
else:
    file_for_nor = args.file_path
# file_for_nor = "../standardized_variants_20260421_130209_676.json"
# csv_name = "../standardized_variants_20260421_130209_676.csv"
try:
    with open(file_for_nor, "r", encoding="utf-8") as f:
        input_data = json.load(f)

    # Ensure input is a list, otherwise try to extract list or set empty
    if isinstance(input_data, list):
        variants = input_data
    elif isinstance(input_data, dict) and "variants" in input_data:
        variants = input_data["variants"]
    else:
        #print("Warning: JSON data format is not an expected list or dict with 'variants' key, using empty list")
        pass
        variants = []

    parsed_data = []
    for variant in variants:
        # Keep all fields from original JSON directly, no filtering or renaming
        if variant:  # Ensure variant is not empty
            parsed_data.append(variant)
            # Optional: print processing info
            gene_symbol = variant.get("genesymbol", "")
            #print(f"Processing variant: {gene_symbol}")
            pass

    data = parsed_data

except FileNotFoundError:
    print("Error: File not found")
    data = []
except json.JSONDecodeError:
    print("Error: Invalid JSON file format")
    data = []
except Exception as e:
    print(f"Unknown error occurred: {e}")
    data = []


# total = len(data)
reader = FastaReader("./../hg38_database/chromosome/")

target_values = [
    # "intron_4_+5_SNV_G>C",#✔
    # "intron_15_+2-+5_del_TAGG",#？？？
    # "exon_4_all_del_all",
    #"exon_9_X_SNV_CGA>TGA",##✔
    # "c.-14T>C",##？？？
    # "c.-119_-116delGTCA",
    # "codon_399_X_SNV_A>T",###✔
    # "codon_1309_X_del_AAAGA",
    # "TR_46-60_all_TR_CGG_46>60",
    #"exon_13_X_TR_GAC_5>4"
    # "c.658_660delAAG",
    "HBB|intron|2|844|snv_C>A"
]

# Filter data where VarLingua is in target_values
# filtered_data = [
#     variant for variant in data
#     if str(variant["variant"]["VarLingua"]) in target_values
# ]
# data = ["KCNQ1|intron|6|-1|snv_G>C"]

#print(data)
pass

results_per_obj = {}
for i in range(len(data)):
    #print(data[i])
    pass
    gene_symbol = data[i].get("genesymbol")

    if data[i].get("type") == "VarLingua":

        V_NLP_Loc = data[i].get("VarLingua_standardized_form")
        #print(V_NLP_Loc)
        pass
        if V_NLP_Loc != None:
            if V_NLP_Loc[:2] != "c." and V_NLP_Loc[:2] != "g." and V_NLP_Loc[:2] != "p." and V_NLP_Loc[:2] != "g." and V_NLP_Loc[:2] != "m.":
                V_NLP_Loc_slot = V_NLP_Loc.split("|")
                anchor = V_NLP_Loc_slot[1]
                id = V_NLP_Loc_slot[2]

                if len(id.split("_"))>1:
                    id_double = 1
                else:
                    id_double = 0


                subpos = V_NLP_Loc_slot[3]
                if len(subpos.split("_"))>1:
                    subpos_double = 1
                    if subpos[0] != "-":
                        subpos_index = subpos.split("_")[0]
                        sign = "+"
                    else:
                        subpos_index = subpos.split("_")[0][1:]
                        sign = "-"
                else:
                    subpos_double = 0
                    if subpos[0]!="-":
                        subpos_index = subpos
                        sign = "+"
                    else:
                        subpos_index = subpos[1:]
                        sign = "-"


                type = V_NLP_Loc_slot[4].split("_")[0]
                change = V_NLP_Loc_slot[4].split("_")[1]
                #print(anchor, id, subpos, type, change)
                pass
                cdna_description_list = []
                if (
                        anchor == "intron" or anchor == "exon") and "UNK" not in id and "UNK" not in subpos and "_" not in subpos and "UNK" not in \
                        V_NLP_Loc_slot[4]:
                    sign = ["+", "-"]
                else:
                    sign = [sign]

                for z in range(len(sign)):
                    if type == "snv":
                        if clean_id(id):
                            change_list = change.split(">")
                            if len(change_list)>1:
                                ref = change_list[0]
                                allele = change_list[1]
                                gff_inform = get_gff(gene_symbol)
                                gff_with_cdna_range = define_cdna_range(gff_inform)
                                transcript_exons = get_transcript_to_exons(gff_with_cdna_range)
                                if "UNK" in subpos:
                                    if anchor == "exon" or anchor == "intron":
                                        if len(ref) > 1 and len(ref) == len(allele):
                                            different_index, ref_base, allel_base = find_unique_difference(ref, allele)
                                            if int(different_index) < 0:
                                                continue

                                            for j in range(len(gff_with_cdna_range)):
                                                chrom = gff_with_cdna_range["chromosome"][j]
                                                if len(gff_with_cdna_range["exon_ranges"][j]) >= int(id):
                                                    if anchor == "exon":
                                                            exon_range = gff_with_cdna_range["exon_ranges"][j][int(int(id) - 1)]
                                                            seq_star = exon_range[0]
                                                            seq_end = exon_range[1]
                                                    else:
                                                        if gff_with_cdna_range["strand"][j] == "+":
                                                            seq_star = gff_with_cdna_range["exon_ranges"][j][int(int(id) - 1)][1] + 1
                                                            seq_end = gff_with_cdna_range["exon_ranges"][j][int(id)][0] - 1
                                                        else:
                                                            seq_star = gff_with_cdna_range["exon_ranges"][j][int(id)][1] + 1
                                                            seq_end = gff_with_cdna_range["exon_ranges"][j][int(int(id) - 1)][0] - 1

                                                    seq = reader.get_sequence(chrom, seq_star, seq_end)  ##C.1543

                                                    short_seq = ref
                                                    if gff_with_cdna_range["strand"][j] == "+":
                                                        short_seq = short_seq
                                                    if gff_with_cdna_range["strand"][j] == "-":
                                                        short_seq = reverse_complement(short_seq)
                                                        # ref_base = reverse_complement(ref_base)
                                                        # allel_base = reverse_complement(allel_base)
                                                    find_short_seq = find_tcg_repeats(seq, chrom, seq_star, seq_end, short_seq)
                                                    for k in range(len(find_short_seq)):
                                                        start_pos = find_short_seq["start_position"][k]
                                                        if gff_with_cdna_range["strand"][j] == "-":
                                                            different_index = int(2 - different_index)
                                                        start_pos_offset = start_pos + different_index
                                                        chr_position = "%s:%s"%(chrom, start_pos_offset)
                                                        cdna_pos = seq_to_c(gff_with_cdna_range.iloc[j, :], gene_symbol,
                                                                            chr_position)
                                                        if cdna_pos != None and cdna_pos != []:
                                                            #print("~~~~~~", cdna_pos)
                                                            pass
                                                            cdna_pos = cdna_pos[0][2]
                                                            cdna_description = "%s%s>%s"%(cdna_pos, ref_base, allel_base)
                                                            # result = subprocess.run(
                                                            #     ['python', './run_cmd.py', gene_symbol, "--cdna", cdna_description, "--nm", gff_with_cdna_range["TranscriptID"][j]],
                                                            #     stdout=subprocess.PIPE,
                                                            #     stderr=subprocess.STDOUT,
                                                            #     text=True,
                                                            #     check=True,
                                                            #     encoding='utf-8',
                                                            #     errors='ignore',
                                                            #     timeout=30
                                                            # )
                                                            # print(result.stdout)
                                                            if cdna_description_list == []:
                                                                cdna_description_list.append(cdna_description)
                                                            else:
                                                                if cdna_description in cdna_description_list:
                                                                    continue
                                                                else:
                                                                    cdna_description_list.append(cdna_description)

                                                            try:
                                                                results = normalize_variant_final(genesymbol=gene_symbol,
                                                                                                  cDNA_input=cdna_description)
                                                            except Exception as e:
                                                                # Handle exception here, print error info
                                                                print(f"Error calling normalize_variant_final: {e}")
                                                                continue

                                                            if results is not None and not results.empty:
                                                                # Check if each row is within exons (based on its transcript_id)
                                                                results.insert(0, 'Gene Symbol', gene_symbol)

                                                                # Insert 'Variant Description' column at second position, all values set to V_NLP_Loc
                                                                results.insert(1, 'Variant Description', V_NLP_Loc)


                                                                def check_row(row):
                                                                    tid = row['Transcript']
                                                                    if tid in transcript_exons:
                                                                        # Select coordinate based on strand direction
                                                                        if row['Strand'] == '-':  # Negative strand uses End
                                                                            pos = row['End']
                                                                        else:  # Positive strand (including '+' or unspecified) uses Start
                                                                            pos = row['Start']
                                                                        return point_in_transcript_exons(pos,
                                                                                                         transcript_exons[
                                                                                                             tid])
                                                                    else:
                                                                        return False

                                                                in_exon = results.apply(check_row, axis=1)

                                                                if anchor == "exon":
                                                                    filtered = results[in_exon]  # Keep rows within interval
                                                                elif anchor == "intron":
                                                                    filtered = results[~in_exon]  # Keep rows outside interval
                                                                else:
                                                                    filtered = results  # Keep all in other cases

                                                                if not filtered.empty:
                                                                    results_per_obj.setdefault(i, []).append(filtered)  # Append filtered DataFrame to list

                                                            #print(results)
                                                            pass
                                                            continue
                                                else:
                                                        continue
                                    elif anchor == "codon":
                                        if ref != "UNK" and allele != "UNK":
                                            different_index, ref_base, allel_base = find_unique_difference(ref, allele)
                                            if int(different_index) < 0 or ref_base not in ["A","T","C","G"] or allel_base not in ["A","T","C","G"] :
                                                continue
                                            # for j in range(len(gff_with_cdna_range)):
                                            #     chrom = gff_with_cdna_range["chromosome"][j]
                                            if len(ref_base) == 3:
                                                cDNA_pos = 3 * int(id) - 2 + different_index
                                                cdna_description = "c.%s%s>%s" % (cDNA_pos, ref_base, allel_base)
                                                try:
                                                    results = normalize_variant_final(genesymbol=gene_symbol,
                                                                                      cDNA_input=cdna_description)
                                                except Exception as e:
                                                    # Handle exception here, print error info
                                                    print(f"Error calling normalize_variant_final: {e}")
                                                    continue
                                                if results is not None:
                                                    # Insert 'Gene Symbol' column at first position, all values set to gene_symbol
                                                    results.insert(0, 'Gene Symbol', gene_symbol)

                                                    # Insert 'Variant Description' column at second position, all values set to V_NLP_Loc
                                                    results.insert(1, 'Variant Description', V_NLP_Loc)
                                                    results_per_obj.setdefault(i, []).append(results)
                                                #print(results)
                                                pass
                                                continue
                                            elif len(ref_base) == 1:
                                                p_pos_start = 3 * int(id) - 2
                                                p_pos_end = 3 * int(id)
                                                for k in range(3):
                                                    cDNA_pos = p_pos_start + k
                                                    cdna_description = "c.%s%s>%s" % (cDNA_pos, ref_base, allel_base)
                                                    try:
                                                        results = normalize_variant_final(genesymbol=gene_symbol,
                                                                                          cDNA_input=cdna_description)
                                                    except Exception as e:
                                                        # Handle exception here, print error info
                                                        print(f"Error calling normalize_variant_final: {e}")
                                                        continue
                                                    #print(results)
                                                    pass
                                                    if results is not None:
                                                        # Insert 'Gene Symbol' column at first position, all values set to gene_symbol
                                                        results.insert(0, 'Gene Symbol', gene_symbol)

                                                        # Insert 'Variant Description' column at second position, all values set to V_NLP_Loc
                                                        results.insert(1, 'Variant Description', V_NLP_Loc)
                                                        results_per_obj.setdefault(i, []).append(results)
                                                    continue
                                            else:
                                                continue
                                else:
                                    if len(ref) == len(allele):
                                        different_index, ref_base, allel_base = find_unique_difference(ref, allele)
                                        if int(different_index) < 0:
                                            continue
                                    if anchor == "exon" or anchor == "intron":
                                        for j in range(len(gff_with_cdna_range)):
                                            chrom = gff_with_cdna_range["chromosome"][j]
                                            if len(gff_with_cdna_range["exon_ranges"][j]) >= int(id)+1:
                                                chrom = gff_with_cdna_range["chromosome"][j]
                                                if anchor == "exon":
                                                    exon_range = gff_with_cdna_range["exon_ranges"][j][int(int(id) - 1)]
                                                    seq_star = exon_range[0]
                                                    seq_end = exon_range[1]
                                                else:
                                                    if gff_with_cdna_range["strand"][j] == "+":
                                                        seq_star = gff_with_cdna_range["exon_ranges"][j][int(int(id) - 1)][1] + 1
                                                        seq_end = gff_with_cdna_range["exon_ranges"][j][int(id)][0] -1

                                                    else:
                                                        seq_star = gff_with_cdna_range["exon_ranges"][j][int(id)][1] + 1
                                                        seq_end = gff_with_cdna_range["exon_ranges"][j][int(int(id) - 1)][0] -1
                                            ###
                                                first_sign_number = subpos_index
                                                #print(first_sign_number, subpos)
                                                pass
                                                if gff_with_cdna_range["strand"][j] == "+":
                                                    if sign[z] == "-":
                                                        pos = seq_end - int(first_sign_number) + 1
                                                    else:
                                                        pos = seq_star + int(first_sign_number) - 1
                                                else:
                                                    if sign[z] == "-":
                                                        pos = seq_star + int(first_sign_number) - 1
                                                    else:
                                                        pos = seq_end - int(first_sign_number) + 1
                                                        #print("pos",pos)
                                                        pass

                                                chr_position = "%s:%s" % (chrom, pos)
                                                #print("chr:pos", chr_position)
                                                pass
                                                cdna_pos = seq_to_c(gff_with_cdna_range.iloc[j, :], gene_symbol, chr_position)
                                                if cdna_pos!= None:
                                                    cdna_pos = cdna_pos[0][2]
                                                    cdna_description = "%s%s>%s" % (cdna_pos, ref, allele)
                                                    #print("XXXXX", cdna_description_list, gff_with_cdna_range["TranscriptID"][j], cdna_description)
                                                    pass
                                                    if cdna_description_list == []:
                                                        cdna_description_list.append(cdna_description)
                                                    else:
                                                        if cdna_description in cdna_description_list:
                                                            continue
                                                        else:
                                                            cdna_description_list.append(cdna_description)

                                                    try:
                                                        results = normalize_variant_final(genesymbol=gene_symbol,
                                                                                          cDNA_input=cdna_description)
                                                    except Exception as e:
                                                        # Handle exception here, print error info
                                                        print(f"Error calling normalize_variant_final: {e}")
                                                        continue
                                                    #print(results)
                                                    pass
                                                    if results is not None and not results.empty:
                                                        # Check if each row is within exons (based on its transcript_id)
                                                        results.insert(0, 'Gene Symbol', gene_symbol)

                                                        # Insert 'Variant Description' column at second position, all values set to V_NLP_Loc
                                                        results.insert(1, 'Variant Description', add_sign_to_location(V_NLP_Loc, sign[z]))



                                                        def check_row(row):
                                                            tid = row['Transcript']
                                                            if tid in transcript_exons:
                                                                # Select coordinate based on strand direction
                                                                if row['Strand'] == '-':  # Negative strand uses End
                                                                    pos = row['End']
                                                                else:  # Positive strand (including '+' or unspecified) uses Start
                                                                    pos = row['Start']
                                                                return point_in_transcript_exons(pos, transcript_exons[tid])
                                                            else:
                                                                return False


                                                        in_exon = results.apply(check_row, axis=1)

                                                        if anchor == "exon":
                                                            filtered = results[in_exon]  # Keep rows within interval
                                                        elif anchor == "intron":
                                                            filtered = results[~in_exon]  # Keep rows outside interval
                                                        else:
                                                            filtered = results  # Keep all in other cases

                                                        if not filtered.empty:
                                                            results_per_obj.setdefault(i, []).append(filtered)  # Append filtered DataFrame to list
                                                    continue
                                            else:
                                                continue
                                    elif anchor == "codon":
                                        if ref != "UNK" and allele != "UNK":
                                            different_index, ref_base, allel_base = find_unique_difference(ref, allele)
                                            if int(different_index) < 0 or ref_base not in ["A","T","C","G"] or allel_base not in ["A","T","C","G"] :
                                                continue
                                            # for j in range(len(gff_with_cdna_range)):
                                            #     chrom = gff_with_cdna_range["chromosome"][j]
                                            if len(ref_base) == 3:
                                                cDNA_pos = 3 * int(id) - 2 + different_index
                                                cdna_description = "c.%s%s>%s" % (cDNA_pos, ref_base, allel_base)
                                                try:
                                                    results = normalize_variant_final(genesymbol=gene_symbol,
                                                                                      cDNA_input=cdna_description)
                                                except Exception as e:
                                                    # Handle exception here, print error info
                                                    print(f"Error calling normalize_variant_final: {e}")
                                                    continue
                                                #print(results)
                                                pass
                                                if results is not None:
                                                    # Insert 'Gene Symbol' column at first position, all values set to gene_symbol
                                                    results.insert(0, 'Gene Symbol', gene_symbol)

                                                    # Insert 'Variant Description' column at second position, all values set to V_NLP_Loc
                                                    results.insert(1, 'Variant Description', V_NLP_Loc)
                                                    results_per_obj.setdefault(i, []).append(results)
                                                continue
                                            elif len(ref_base) == 1:
                                                p_pos_start = 3 * int(id) - 2
                                                p_pos_end = 3 * int(id)
                                                cDNA_pos = p_pos_start + int(subpos_index) -1
                                                cdna_description = "c.%s%s>%s" % (cDNA_pos, ref_base, allel_base)
                                                try:
                                                    results = normalize_variant_final(genesymbol=gene_symbol,
                                                                                      cDNA_input=cdna_description)
                                                except Exception as e:
                                                    # Handle exception here, print error info
                                                    print(f"Error calling normalize_variant_final: {e}")
                                                    continue
                                                #print(results)
                                                pass
                                                if results is not None:
                                                    # Insert 'Gene Symbol' column at first position, all values set to gene_symbol
                                                    results.insert(0, 'Gene Symbol', gene_symbol)

                                                    # Insert 'Variant Description' column at second position, all values set to V_NLP_Loc
                                                    results.insert(1, 'Variant Description', V_NLP_Loc)
                                                    results_per_obj.setdefault(i, []).append(results)
                                                continue
                                            else:
                                                continue



                            else:
                                continue

                        else:
                            continue
                    elif type == "del":
                        if clean_id(id):
                            if change != "all" and not change.isdigit():
                                if 'X' in change or 'Y' in change or "to" in change:
                                    pass
                                else:
                                    ref = change
                                    gff_inform = get_gff(gene_symbol)
                                    gff_with_cdna_range = define_cdna_range(gff_inform)
                                    transcript_exons = get_transcript_to_exons(gff_with_cdna_range)
                                    if "UNK" in subpos:
                                        if anchor == "exon" or anchor == "intron":
                                            for j in range(len(gff_with_cdna_range)):
                                                chrom = gff_with_cdna_range["chromosome"][j]
                                                if len(gff_with_cdna_range["exon_ranges"][j]) >= int(id)+1:
                                                    if anchor == "exon":
                                                        exon_range = gff_with_cdna_range["exon_ranges"][j][int(int(id) - 1)]
                                                        seq_star = exon_range[0]
                                                        seq_end = exon_range[1]
                                                    else:
                                                        if gff_with_cdna_range["strand"][j] == "+":
                                                            seq_star = gff_with_cdna_range["exon_ranges"][j][int(int(id) - 1)][
                                                                           1] + 1
                                                            seq_end = gff_with_cdna_range["exon_ranges"][j][int(id)][0] - 1
                                                        else:
                                                            seq_star = gff_with_cdna_range["exon_ranges"][j][int(id)][1] + 1
                                                            seq_end = gff_with_cdna_range["exon_ranges"][j][int(int(id) - 1)][0] - 1
                                                    seq = reader.get_sequence(chrom, seq_star, seq_end)  ##C.1543
                                                    short_seq = ref
                                                    if gff_with_cdna_range["strand"][j] == "+":
                                                        short_seq = short_seq
                                                    if gff_with_cdna_range["strand"][j] == "-":
                                                        short_seq = reverse_complement(short_seq)
                                                    find_short_seq = find_tcg_repeats(seq, chrom, seq_star, seq_end, short_seq)
                                                    for k in range(len(find_short_seq)):
                                                        start_pos = find_short_seq["start_position"][k]
                                                        chr_position = "%s:%s" % (chrom, start_pos)
                                                        cdna_pos = seq_to_c(gff_with_cdna_range.iloc[j, :], gene_symbol,
                                                                            chr_position)
                                                        if cdna_pos != None and cdna_pos != []:
                                                            cdna_pos = cdna_pos[0][2]
                                                            if len(short_seq)>1:
                                                                offset = calc_cdna_offset(cdna_pos.split(".")[1],
                                                                                          len(short_seq))
                                                                if gff_with_cdna_range["strand"][j] == "+":
                                                                    cdna_description = "%s_%sdel" % (cdna_pos, offset)
                                                                else:
                                                                    cdna_description = "c.%s_%sdel" % (cdna_pos.split(".")[1], offset)
                                                            else:
                                                                cdna_description = "%sdel" % (cdna_pos)

                                                            if cdna_description_list == []:
                                                                cdna_description_list.append(cdna_description)
                                                            else:
                                                                if cdna_description in cdna_description_list:
                                                                    continue
                                                                else:
                                                                    cdna_description_list.append(cdna_description)

                                                            try:
                                                                results = normalize_variant_final(genesymbol=gene_symbol,
                                                                                                  cDNA_input=cdna_description)
                                                            except Exception as e:
                                                                # Handle exception here, print error info
                                                                print(f"Error calling normalize_variant_final: {e}")
                                                                continue
                                                            #print(results)
                                                            pass
                                                            if results is not None and not results.empty:
                                                                # Check if each row is within exons (based on its transcript_id)
                                                                results.insert(0, 'Gene Symbol', gene_symbol)

                                                                # Insert 'Variant Description' column at second position, all values set to V_NLP_Loc
                                                                results.insert(1, 'Variant Description', V_NLP_Loc)


                                                                def check_row(row):
                                                                    tid = row['Transcript']
                                                                    if tid in transcript_exons:
                                                                        # Select coordinate based on strand direction
                                                                        if row['Strand'] == '-':  # Negative strand uses End
                                                                            pos = row['End']
                                                                        else:  # Positive strand (including '+' or unspecified) uses Start
                                                                            pos = row['Start']
                                                                        return point_in_transcript_exons(pos,
                                                                                                         transcript_exons[
                                                                                                             tid])
                                                                    else:
                                                                        return False


                                                                in_exon = results.apply(check_row, axis=1)

                                                                if anchor == "exon":
                                                                    filtered = results[in_exon]  # Keep rows within interval
                                                                elif anchor == "intron":
                                                                    filtered = results[~in_exon]  # Keep rows outside interval
                                                                else:
                                                                    filtered = results  # Keep all in other cases

                                                                if not filtered.empty:
                                                                    results_per_obj.setdefault(i, []).append(filtered)  # Append filtered DataFrame to list
                                                            continue
                                        elif anchor == "codon":
                                            #print("XXXX")
                                            pass
                                            if ">" in change:
                                                ref_co = change.split(">")[0]
                                                allele_co = change.split(">")[1]
                                                ref = find_letter_del(ref_co, allele_co)

                                            if id_double == 0:
                                                if len(ref) == 1:
                                                    p_pos_start = 3 * int(id) - 2
                                                    p_pos_end = 3 * int(id)

                                                    for k in range(3):
                                                        cDNA_pos = p_pos_start + k
                                                        # p_star_from_c = c_to_pos(gff_with_cdna_range["cds_ranges"][j],
                                                        #                          gff_with_cdna_range["CDS_ranges"][j],
                                                        #                          p_pos_start)
                                                        # if p_star_from_c == None:
                                                        #     continue
                                                        #
                                                        # base = reader.get_sequence(chrom, int(p_star_from_c))
                                                        # if gff_with_cdna_range["strand"][j] == "-":
                                                        #     base = reverse_complement(ref)
                                                        if ref:
                                                            cdna_description = "c.%sdel%s" % (cDNA_pos, ref)
                                                        else:
                                                            cdna_description = "c.%sdel" % (cDNA_pos)
                                                        try:
                                                            results = normalize_variant_final(genesymbol=gene_symbol,
                                                                                              cDNA_input=cdna_description)
                                                        except Exception as e:
                                                            # Handle exception here, print error info
                                                            print(f"Error calling normalize_variant_final: {e}")
                                                            continue
                                                        #print(results)
                                                        pass
                                                        ### Based on result, only keep where deletion position matches ref
                                                        if results is not None:
                                                            # Insert 'Gene Symbol' column at first position, all values set to gene_symbol
                                                            results.insert(0, 'Gene Symbol', gene_symbol)

                                                            # Insert 'Variant Description' column at second position, all values set to V_NLP_Loc
                                                            results.insert(1, 'Variant Description', V_NLP_Loc)
                                                            results_per_obj.setdefault(i, []).append(results)
                                                        continue
                                                elif len(ref)==2:
                                                    p_pos_start = 3 * int(id) - 2
                                                    p_pos_end = 3 * int(id)
                                                    for k in range(2):
                                                        cDNA_pos_0 = p_pos_start + k
                                                        cDNA_pos_1 = p_pos_start + k + 1
                                                        # p_star_from_c = c_to_pos(gff_with_cdna_range["cds_ranges"][j],
                                                        #                          gff_with_cdna_range["CDS_ranges"][j],
                                                        #                          p_pos_start)
                                                        # if p_star_from_c == None:
                                                        #     continue
                                                        #
                                                        # base = reader.get_sequence(chrom, int(p_star_from_c))
                                                        # if gff_with_cdna_range["strand"][j] == "-":
                                                        #     base = reverse_complement(ref)

                                                        cdna_description = "c.%s_%sdel%ref" % (cDNA_pos_0, cDNA_pos_1, ref)
                                                        try:
                                                            results = normalize_variant_final(genesymbol=gene_symbol,
                                                                                              cDNA_input=cdna_description)
                                                        except Exception as e:
                                                            # Handle exception here, print error info
                                                            print(f"Error calling normalize_variant_final: {e}")
                                                            continue
                                                        #print(results)
                                                        pass
                                                        ### Based on result, only keep where deletion position matches ref
                                                        if results is not None:
                                                            # Insert 'Gene Symbol' column at first position, all values set to gene_symbol
                                                            results.insert(0, 'Gene Symbol', gene_symbol)

                                                            # Insert 'Variant Description' column at second position, all values set to V_NLP_Loc
                                                            results.insert(1, 'Variant Description', V_NLP_Loc)
                                                            results_per_obj.setdefault(i, []).append(results)
                                                        continue

                                                elif len(ref) == 3:
                                                    p_pos_start = 3 * int(id) - 2
                                                    p_pos_end = 3 * int(id)
                                                    cdna_description = "c.%s_%sdel%s" % (p_pos_start, p_pos_end, ref)
                                                    try:
                                                        results = normalize_variant_final(genesymbol=gene_symbol,
                                                                                          cDNA_input=cdna_description)
                                                    except Exception as e:
                                                        # Handle exception here, print error info
                                                        print(f"Error calling normalize_variant_final: {e}")
                                                        continue
                                                    # print(results)
                                                    ### Based on result, only keep where deletion position matches ref
                                                    if results is not None:
                                                        # Insert 'Gene Symbol' column at first position, all values set to gene_symbol
                                                        results.insert(0, 'Gene Symbol', gene_symbol)

                                                        # Insert 'Variant Description' column at second position, all values set to V_NLP_Loc
                                                        results.insert(1, 'Variant Description', V_NLP_Loc)
                                                        results_per_obj.setdefault(i, []).append(results)
                                                    continue
                                                else:
                                                    continue
                                            else:
                                                all_codon_in = id.split("_")
                                                codon_start = all_codon_in[0]
                                                codon_end = all_codon_in[-1]
                                                p_pos_start = 3 * int(codon_start) - 2
                                                p_pos_end = 3 * int(codon_end)
                                                if ref == "all":
                                                    cdna_description = "c.%s_%sdel" % (p_pos_start, p_pos_end)
                                                    try:
                                                        results = normalize_variant_final(genesymbol=gene_symbol,
                                                                                          cDNA_input=cdna_description)
                                                    except Exception as e:
                                                        # Handle exception here, print error info
                                                        print(f"Error calling normalize_variant_final: {e}")
                                                        continue
                                                    if results is not None:
                                                        # Insert 'Gene Symbol' column at first position, all values set to gene_symbol
                                                        results.insert(0, 'Gene Symbol', gene_symbol)

                                                        # Insert 'Variant Description' column at second position, all values set to V_NLP_Loc
                                                        results.insert(1, 'Variant Description', V_NLP_Loc)
                                                        results_per_obj.setdefault(i, []).append(results)
                                                else:
                                                    len_ref = len(ref)
                                                    start_inside = p_pos_start
                                                    codon_length = p_pos_end - p_pos_start + 1
                                                    times_iterate = codon_length-len_ref+1
                                                    for ins in range(times_iterate):
                                                        cdna_description = "c.%s_%sdel%s" % (start_inside, start_inside+len_ref-1, ref)
                                                        try:
                                                            results = normalize_variant_final(genesymbol=gene_symbol,
                                                                                              cDNA_input=cdna_description)
                                                        except Exception as e:
                                                            # Handle exception here, print error info
                                                            print(f"Error calling normalize_variant_final: {e}")
                                                            continue
                                                        if results is not None:
                                                            # Insert 'Gene Symbol' column at first position, all values set to gene_symbol
                                                            results.insert(0, 'Gene Symbol', gene_symbol)

                                                            # Insert 'Variant Description' column at second position, all values set to V_NLP_Loc
                                                            results.insert(1, 'Variant Description', V_NLP_Loc)
                                                            results_per_obj.setdefault(i, []).append(results)
                                                        start_inside = start_inside + 1
                                                        #print("results,results,results,results,results,results", results.to_string())
                                                        pass



                                    elif anchor == "exon" or anchor == "intron":
                                        for j in range(len(gff_with_cdna_range)):
                                            chrom = gff_with_cdna_range["chromosome"][j]
                                            for j in range(len(gff_with_cdna_range)):
                                                if len(gff_with_cdna_range["exon_ranges"][j]) >= int(id)+1:
                                                    chrom = gff_with_cdna_range["chromosome"][j]
                                                    if anchor == "exon":
                                                        exon_range = gff_with_cdna_range["exon_ranges"][j][int(int(id) - 1)]
                                                        seq_star = exon_range[0]
                                                        seq_end = exon_range[1]
                                                    else:
                                                        if gff_with_cdna_range["strand"][j] == "+":
                                                            seq_star = gff_with_cdna_range["exon_ranges"][j][int(int(id) - 1)][
                                                                           1] + 1
                                                            seq_end = gff_with_cdna_range["exon_ranges"][j][int(id)][0] - 1
                                                        else:
                                                            seq_star = gff_with_cdna_range["exon_ranges"][j][int(id)][1] + 1
                                                            seq_end = gff_with_cdna_range["exon_ranges"][j][int(int(id) - 1)][0] - 1
                                                    ###
                                                    first_sign_number = subpos_index
                                                    if gff_with_cdna_range["strand"][j] == "+":
                                                        if sign[z] == "-":
                                                            pos = seq_end - int(first_sign_number) + 1
                                                        else:
                                                            pos = seq_star + int(first_sign_number) - 1
                                                    else:
                                                        if sign[z] == "-":
                                                            pos = seq_star + int(first_sign_number) - 1
                                                        else:
                                                            pos = seq_end - int(first_sign_number) + 1

                                                    chr_position = "%s:%s" % (chrom, pos)
                                                    cdna_pos = seq_to_c(gff_with_cdna_range.iloc[j, :], gene_symbol,
                                                                        chr_position)
                                                    #print("cdna_pos", cdna_pos)
                                                    pass
                                                    if cdna_pos != None and cdna_pos != []:
                                                        cdna_pos = cdna_pos[0][2]
                                                        if len(ref) > 1:
                                                            offset = calc_cdna_offset(cdna_pos.split(".")[1], len(ref))
                                                            if gff_with_cdna_range["strand"][j] == "+":
                                                                cdna_description = "%s_%sdel" % (cdna_pos, offset)
                                                            else:
                                                                cdna_description = "c.%s_%sdel" % (cdna_pos.split(".")[1], offset)
                                                        else:
                                                            cdna_description = "%sdel" % (cdna_pos)
                                                        #print("cdna_description_list", cdna_description_list)
                                                        pass
                                                        if cdna_description_list == []:
                                                            cdna_description_list.append(cdna_description)
                                                        else:
                                                            if cdna_description in cdna_description_list:
                                                                continue
                                                            else:
                                                                cdna_description_list.append(cdna_description)

                                                        try:
                                                            results = normalize_variant_final(genesymbol=gene_symbol,
                                                                                              cDNA_input=cdna_description)
                                                        except Exception as e:
                                                            # Handle exception here, print error info
                                                            print(f"Error calling normalize_variant_final: {e}")
                                                            continue
                                                        if results is not None and not results.empty:
                                                            # Check if each row is within exons (based on its transcript_id)
                                                            results.insert(0, 'Gene Symbol', gene_symbol)

                                                            # Insert 'Variant Description' column at second position, all values set to V_NLP_Loc
                                                            results.insert(1, 'Variant Description', add_sign_to_location(V_NLP_Loc, sign[z]))


                                                            def check_row(row):
                                                                tid = row['Transcript']
                                                                if tid in transcript_exons:
                                                                    # Select coordinate based on strand direction
                                                                    if row['Strand'] == '-':  # Negative strand uses End
                                                                        pos = row['End']
                                                                    else:  # Positive strand (including '+' or unspecified) uses Start
                                                                        pos = row['Start']
                                                                    return point_in_transcript_exons(pos,
                                                                                                     transcript_exons[tid])
                                                                else:
                                                                    return False


                                                            in_exon = results.apply(check_row, axis=1)

                                                            if anchor == "exon":
                                                                filtered = results[in_exon]  # Keep rows within interval
                                                            elif anchor == "intron":
                                                                filtered = results[~in_exon]  # Keep rows outside interval
                                                            else:
                                                                filtered = results  # Keep all in other cases

                                                            if not filtered.empty:
                                                                results_per_obj.setdefault(i, []).append(filtered)  # Append filtered DataFrame to list
                                                        #print(results)
                                                        pass
                                                        continue
                                                else:
                                                    continue

                                    elif anchor == "codon":
                                        #print("XXXX")
                                        pass
                                        if ">" in change:
                                            ref_co = change.split(">")[0]
                                            allele_co = change.split(">")[1]
                                            ref = find_letter_del(ref_co, allele_co)

                                        if id_double == 0:
                                            subpos_0 = subpos.split("_")
                                            if len(ref) == 1:
                                                p_pos_start = 3 * int(id) - 2
                                                p_pos_end = 3 * int(id)
                                                cDNA_pos = p_pos_start + int(subpos_0[0])
                                                # p_star_from_c = c_to_pos(gff_with_cdna_range["cds_ranges"][j],
                                                #                          gff_with_cdna_range["CDS_ranges"][j],
                                                #                          p_pos_start)
                                                # if p_star_from_c == None:
                                                #     continue
                                                #
                                                # base = reader.get_sequence(chrom, int(p_star_from_c))
                                                # if gff_with_cdna_range["strand"][j] == "-":
                                                #     base = reverse_complement(ref)
                                                if ref:
                                                    cdna_description = "c.%sdel%s" % (cDNA_pos, ref)
                                                else:
                                                    cdna_description = "c.%sdel" % (cDNA_pos)
                                                try:
                                                    results = normalize_variant_final(genesymbol=gene_symbol,
                                                                                      cDNA_input=cdna_description)
                                                except Exception as e:
                                                    # Handle exception here, print error info
                                                    print(f"Error calling normalize_variant_final: {e}")
                                                    continue
                                                if results is not None:
                                                    # Insert 'Gene Symbol' column at first position, all values set to gene_symbol
                                                    results.insert(0, 'Gene Symbol', gene_symbol)

                                                    # Insert 'Variant Description' column at second position, all values set to V_NLP_Loc
                                                    results.insert(1, 'Variant Description', V_NLP_Loc)
                                                    results_per_obj.setdefault(i, []).append(results)
                                                # print(results)
                                                ### Based on result, only keep where deletion position matches ref
                                                continue
                                            elif len(ref) == 2:
                                                p_pos_start = 3 * int(id) - 2
                                                p_pos_end = 3 * int(id)
                                                cDNA_pos_0 = p_pos_start + int(subpos_0[0])
                                                cDNA_pos_1 = p_pos_start + int(subpos_0[0]) + 1
                                                # p_star_from_c = c_to_pos(gff_with_cdna_range["cds_ranges"][j],
                                                #                          gff_with_cdna_range["CDS_ranges"][j],
                                                #                          p_pos_start)
                                                # if p_star_from_c == None:
                                                #     continue
                                                #
                                                # base = reader.get_sequence(chrom, int(p_star_from_c))
                                                # if gff_with_cdna_range["strand"][j] == "-":
                                                #     base = reverse_complement(ref)

                                                cdna_description = "c.%s_%sdel%ref" % (cDNA_pos_0, cDNA_pos_1, ref)
                                                try:
                                                    results = normalize_variant_final(genesymbol=gene_symbol,
                                                                                      cDNA_input=cdna_description)
                                                except Exception as e:
                                                    # Handle exception here, print error info
                                                    print(f"Error calling normalize_variant_final: {e}")
                                                    continue
                                                if results is not None:
                                                    # Insert 'Gene Symbol' column at first position, all values set to gene_symbol
                                                    results.insert(0, 'Gene Symbol', gene_symbol)

                                                    # Insert 'Variant Description' column at second position, all values set to V_NLP_Loc
                                                    results.insert(1, 'Variant Description', V_NLP_Loc)
                                                    results_per_obj.setdefault(i, []).append(results)
                                                # print(results)
                                                ### Based on result, only keep where deletion position matches ref
                                                continue

                                            elif len(ref) == 3 or ref=="all":
                                                #print(ref)
                                                pass
                                                p_pos_start = 3 * int(id) - 2
                                                p_pos_end = 3 * int(id)
                                                if ref != "all":
                                                    cdna_description = "c.%s_%sdel%s" % (p_pos_start, p_pos_end, ref)
                                                elif ref == "all":
                                                    cdna_description = "c.%s_%sdel" % (p_pos_start, p_pos_end)
                                                try:
                                                    results = normalize_variant_final(genesymbol=gene_symbol,
                                                                                      cDNA_input=cdna_description)
                                                except Exception as e:
                                                    # Handle exception here, print error info
                                                    print(f"Error calling normalize_variant_final: {e}")
                                                    continue
                                                if results is not None:
                                                    # Insert 'Gene Symbol' column at first position, all values set to gene_symbol
                                                    results.insert(0, 'Gene Symbol', gene_symbol)

                                                    # Insert 'Variant Description' column at second position, all values set to V_NLP_Loc
                                                    results.insert(1, 'Variant Description', V_NLP_Loc)
                                                    results_per_obj.setdefault(i, []).append(results)
                                                # print(results)
                                                ### Based on result, only keep where deletion position matches ref
                                                continue
                                            else:
                                                continue

                    elif type == "dup":
                        if clean_id(id):
                            if change != "all" and not change.isdigit():
                                if 'X' in change or 'Y' in change or "to" in change:
                                    #print("not precise with X or Y elements")
                                    pass
                                else:
                                    ref = change
                                    gff_inform = get_gff(gene_symbol)
                                    gff_with_cdna_range = define_cdna_range(gff_inform)
                                    transcript_exons = get_transcript_to_exons(gff_with_cdna_range)
                                    if "UNK" in subpos:
                                        if anchor == "exon" or anchor == "intron":
                                            for j in range(len(gff_with_cdna_range)):
                                                chrom = gff_with_cdna_range["chromosome"][j]
                                                if len(gff_with_cdna_range["exon_ranges"][j]) >= int(id)+1:
                                                    if anchor == "exon":
                                                        exon_range = gff_with_cdna_range["exon_ranges"][j][int(int(id) - 1)]
                                                        seq_star = exon_range[0]
                                                        seq_end = exon_range[1]
                                                    else:
                                                        if gff_with_cdna_range["strand"][j] == "+":
                                                            seq_star = gff_with_cdna_range["exon_ranges"][j][int(int(id) - 1)][
                                                                           1] + 1
                                                            seq_end = gff_with_cdna_range["exon_ranges"][j][int(id)][0] - 1
                                                        else:
                                                            seq_star = gff_with_cdna_range["exon_ranges"][j][int(id)][1] + 1
                                                            seq_end = gff_with_cdna_range["exon_ranges"][j][int(int(id) - 1)][0] - 1
                                                    seq = reader.get_sequence(chrom, seq_star, seq_end)  ##C.1543
                                                    short_seq = ref
                                                    if gff_with_cdna_range["strand"][j] == "+":
                                                        short_seq = short_seq
                                                    if gff_with_cdna_range["strand"][j] == "-":
                                                        short_seq = reverse_complement(short_seq)
                                                    find_short_seq = find_tcg_repeats(seq, chrom, seq_star, seq_end, short_seq)
                                                    for k in range(len(find_short_seq)):
                                                        start_pos = find_short_seq["start_position"][k]
                                                        chr_position = "%s:%s" % (chrom, start_pos)
                                                        cdna_pos = seq_to_c(gff_with_cdna_range.iloc[j, :], gene_symbol,
                                                                            chr_position)
                                                        if cdna_pos != None and cdna_pos != []:
                                                            cdna_pos = cdna_pos[0][2]
                                                            if len(short_seq)>1:
                                                                offset = calc_cdna_offset(cdna_pos.split(".")[1],
                                                                                          len(short_seq))
                                                                if gff_with_cdna_range["strand"][j] == "+":
                                                                    cdna_description = "%s_%sdup" % (cdna_pos, offset)
                                                                else:
                                                                    cdna_description = "c.%s_%sdup" % (cdna_pos.split(".")[1], offset)
                                                            else:
                                                                cdna_description = "%sdup" % (cdna_pos)

                                                            if cdna_description_list == []:
                                                                cdna_description_list.append(cdna_description)
                                                            else:
                                                                if cdna_description in cdna_description_list:
                                                                    continue
                                                                else:
                                                                    cdna_description_list.append(cdna_description)

                                                            try:
                                                                results = normalize_variant_final(genesymbol=gene_symbol,
                                                                                                  cDNA_input=cdna_description)
                                                            except Exception as e:
                                                                # Handle exception here, print error info
                                                                print(f"Error calling normalize_variant_final: {e}")
                                                                continue
                                                            #print(results)
                                                            pass
                                                            if results is not None and not results.empty:
                                                                # Check if each row is within exons (based on its transcript_id)
                                                                results.insert(0, 'Gene Symbol', gene_symbol)

                                                                # Insert 'Variant Description' column at second position, all values set to V_NLP_Loc
                                                                results.insert(1, 'Variant Description', V_NLP_Loc)


                                                                def check_row(row):
                                                                    tid = row['Transcript']
                                                                    if tid in transcript_exons:
                                                                        # Select coordinate based on strand direction
                                                                        if row['Strand'] == '-':  # Negative strand uses End
                                                                            pos = row['End']
                                                                        else:  # Positive strand (including '+' or unspecified) uses Start
                                                                            pos = row['Start']
                                                                        return point_in_transcript_exons(pos,
                                                                                                         transcript_exons[
                                                                                                             tid])
                                                                    else:
                                                                        return False


                                                                in_exon = results.apply(check_row, axis=1)

                                                                if anchor == "exon":
                                                                    filtered = results[in_exon]  # Keep rows within interval
                                                                elif anchor == "intron":
                                                                    filtered = results[~in_exon]  # Keep rows outside interval
                                                                else:
                                                                    filtered = results  # Keep all in other cases

                                                                if not filtered.empty:
                                                                    results_per_obj.setdefault(i, []).append(filtered)  # Append filtered DataFrame to list
                                                            continue
                                        elif anchor == "codon":
                                            #print("XXXX")
                                            pass
                                            if ">" in change:
                                                ref_co = change.split(">")[0]
                                                allele_co = change.split(">")[1]
                                                ref = find_letter_del(ref_co, allele_co)

                                            if id_double == 0:
                                                if len(ref) == 1:
                                                    p_pos_start = 3 * int(id) - 2
                                                    p_pos_end = 3 * int(id)

                                                    for k in range(3):
                                                        cDNA_pos = p_pos_start + k
                                                        # p_star_from_c = c_to_pos(gff_with_cdna_range["cds_ranges"][j],
                                                        #                          gff_with_cdna_range["CDS_ranges"][j],
                                                        #                          p_pos_start)
                                                        # if p_star_from_c == None:
                                                        #     continue
                                                        #
                                                        # base = reader.get_sequence(chrom, int(p_star_from_c))
                                                        # if gff_with_cdna_range["strand"][j] == "-":
                                                        #     base = reverse_complement(ref)
                                                        if ref:
                                                            cdna_description = "c.%sdup%s" % (cDNA_pos, ref)
                                                        else:
                                                            cdna_description = "c.%sdup" % (cDNA_pos)
                                                        try:
                                                            results = normalize_variant_final(genesymbol=gene_symbol,
                                                                                              cDNA_input=cdna_description)
                                                        except Exception as e:
                                                            # Handle exception here, print error info
                                                            print(f"Error calling normalize_variant_final: {e}")
                                                            continue
                                                        #print(results)
                                                        pass
                                                        ### Based on result, only keep where deletion position matches ref
                                                        if results is not None:
                                                            # Insert 'Gene Symbol' column at first position, all values set to gene_symbol
                                                            results.insert(0, 'Gene Symbol', gene_symbol)

                                                            # Insert 'Variant Description' column at second position, all values set to V_NLP_Loc
                                                            results.insert(1, 'Variant Description', V_NLP_Loc)
                                                            results_per_obj.setdefault(i, []).append(results)
                                                        continue
                                                elif len(ref)==2:
                                                    p_pos_start = 3 * int(id) - 2
                                                    p_pos_end = 3 * int(id)
                                                    for k in range(2):
                                                        cDNA_pos_0 = p_pos_start + k
                                                        cDNA_pos_1 = p_pos_start + k + 1
                                                        # p_star_from_c = c_to_pos(gff_with_cdna_range["cds_ranges"][j],
                                                        #                          gff_with_cdna_range["CDS_ranges"][j],
                                                        #                          p_pos_start)
                                                        # if p_star_from_c == None:
                                                        #     continue
                                                        #
                                                        # base = reader.get_sequence(chrom, int(p_star_from_c))
                                                        # if gff_with_cdna_range["strand"][j] == "-":
                                                        #     base = reverse_complement(ref)

                                                        cdna_description = "c.%s_%sdup%ref" % (cDNA_pos_0, cDNA_pos_1, ref)
                                                        try:
                                                            results = normalize_variant_final(genesymbol=gene_symbol,
                                                                                              cDNA_input=cdna_description)
                                                        except Exception as e:
                                                            # Handle exception here, print error info
                                                            print(f"Error calling normalize_variant_final: {e}")
                                                            continue
                                                        #print(results)
                                                        pass
                                                        ### Based on result, only keep where deletion position matches ref
                                                        if results is not None:
                                                            # Insert 'Gene Symbol' column at first position, all values set to gene_symbol
                                                            results.insert(0, 'Gene Symbol', gene_symbol)

                                                            # Insert 'Variant Description' column at second position, all values set to V_NLP_Loc
                                                            results.insert(1, 'Variant Description', V_NLP_Loc)
                                                            results_per_obj.setdefault(i, []).append(results)
                                                        continue

                                                elif len(ref) == 3:
                                                    p_pos_start = 3 * int(id) - 2
                                                    p_pos_end = 3 * int(id)
                                                    cdna_description = "c.%s_%sdup%s" % (p_pos_start, p_pos_end, ref)
                                                    try:
                                                        results = normalize_variant_final(genesymbol=gene_symbol,
                                                                                          cDNA_input=cdna_description)
                                                    except Exception as e:
                                                        # Handle exception here, print error info
                                                        print(f"Error calling normalize_variant_final: {e}")
                                                        continue
                                                    # print(results)
                                                    ### Based on result, only keep where deletion position matches ref
                                                    if results is not None:
                                                        # Insert 'Gene Symbol' column at first position, all values set to gene_symbol
                                                        results.insert(0, 'Gene Symbol', gene_symbol)

                                                        # Insert 'Variant Description' column at second position, all values set to V_NLP_Loc
                                                        results.insert(1, 'Variant Description', V_NLP_Loc)
                                                        results_per_obj.setdefault(i, []).append(results)
                                                    continue
                                                else:
                                                    continue
                                            else:
                                                all_codon_in = id.split("_")
                                                codon_start = all_codon_in[0]
                                                codon_end = all_codon_in[-1]
                                                p_pos_start = 3 * int(codon_start) - 2
                                                p_pos_end = 3 * int(codon_end)
                                                if ref == "all":
                                                    cdna_description = "c.%s_%sdup" % (p_pos_start, p_pos_end)
                                                    try:
                                                        results = normalize_variant_final(genesymbol=gene_symbol,
                                                                                          cDNA_input=cdna_description)
                                                    except Exception as e:
                                                        # Handle exception here, print error info
                                                        print(f"Error calling normalize_variant_final: {e}")
                                                        continue
                                                    if results is not None:
                                                        # Insert 'Gene Symbol' column at first position, all values set to gene_symbol
                                                        results.insert(0, 'Gene Symbol', gene_symbol)

                                                        # Insert 'Variant Description' column at second position, all values set to V_NLP_Loc
                                                        results.insert(1, 'Variant Description', V_NLP_Loc)
                                                        results_per_obj.setdefault(i, []).append(results)
                                                else:
                                                    len_ref = len(ref)
                                                    start_inside = p_pos_start
                                                    codon_length = p_pos_end - p_pos_start + 1
                                                    times_iterate = codon_length-len_ref+1
                                                    for ins in range(times_iterate):
                                                        cdna_description = "c.%s_%sdup%s" % (start_inside, start_inside+len_ref-1, ref)
                                                        try:
                                                            results = normalize_variant_final(genesymbol=gene_symbol,
                                                                                              cDNA_input=cdna_description)
                                                        except Exception as e:
                                                            # Handle exception here, print error info
                                                            print(f"Error calling normalize_variant_final: {e}")
                                                            continue
                                                        if results is not None:
                                                            # Insert 'Gene Symbol' column at first position, all values set to gene_symbol
                                                            results.insert(0, 'Gene Symbol', gene_symbol)

                                                            # Insert 'Variant Description' column at second position, all values set to V_NLP_Loc
                                                            results.insert(1, 'Variant Description', V_NLP_Loc)
                                                            results_per_obj.setdefault(i, []).append(results)
                                                        start_inside = start_inside + 1
                                                        #print("results,results,results,results,results,results", results.to_string())
                                                        pass



                                    elif anchor == "exon" or anchor == "intron":
                                        for j in range(len(gff_with_cdna_range)):
                                            chrom = gff_with_cdna_range["chromosome"][j]
                                            for j in range(len(gff_with_cdna_range)):
                                                if len(gff_with_cdna_range["exon_ranges"][j]) >= int(id)+1:
                                                    chrom = gff_with_cdna_range["chromosome"][j]
                                                    if anchor == "exon":
                                                        exon_range = gff_with_cdna_range["exon_ranges"][j][int(int(id) - 1)]
                                                        seq_star = exon_range[0]
                                                        seq_end = exon_range[1]
                                                    else:
                                                        if gff_with_cdna_range["strand"][j] == "+":
                                                            seq_star = gff_with_cdna_range["exon_ranges"][j][int(int(id) - 1)][
                                                                           1] + 1
                                                            seq_end = gff_with_cdna_range["exon_ranges"][j][int(id)][0] - 1
                                                        else:
                                                            seq_star = gff_with_cdna_range["exon_ranges"][j][int(id)][1] + 1
                                                            seq_end = gff_with_cdna_range["exon_ranges"][j][int(int(id) - 1)][0] - 1
                                                    ###
                                                    first_sign_number = subpos_index
                                                    if gff_with_cdna_range["strand"][j] == "+":
                                                        if sign[z] == "-":
                                                            pos = seq_end - int(first_sign_number) + 1
                                                        else:
                                                            pos = seq_star + int(first_sign_number) - 1
                                                    else:
                                                        if sign[z] == "-":
                                                            pos = seq_star + int(first_sign_number) - 1
                                                        else:
                                                            pos = seq_end - int(first_sign_number) + 1

                                                    chr_position = "%s:%s" % (chrom, pos)
                                                    cdna_pos = seq_to_c(gff_with_cdna_range.iloc[j, :], gene_symbol,
                                                                        chr_position)
                                                    #print("cdna_pos", cdna_pos)
                                                    pass
                                                    if cdna_pos != None and cdna_pos != []:
                                                        cdna_pos = cdna_pos[0][2]
                                                        if len(ref) > 1:
                                                            offset = calc_cdna_offset(cdna_pos.split(".")[1], len(ref))
                                                            if gff_with_cdna_range["strand"][j] == "+":
                                                                cdna_description = "%s_%sdup" % (cdna_pos, offset)
                                                            else:
                                                                cdna_description = "c.%s_%sdup" % (cdna_pos.split(".")[1], offset)
                                                        else:
                                                            cdna_description = "%sdup" % (cdna_pos)
                                                        #print("cdna_description_list", cdna_description_list)
                                                        pass
                                                        if cdna_description_list == []:
                                                            cdna_description_list.append(cdna_description)
                                                        else:
                                                            if cdna_description in cdna_description_list:
                                                                continue
                                                            else:
                                                                cdna_description_list.append(cdna_description)

                                                        try:
                                                            results = normalize_variant_final(genesymbol=gene_symbol,
                                                                                              cDNA_input=cdna_description)
                                                        except Exception as e:
                                                            # Handle exception here, print error info
                                                            print(f"Error calling normalize_variant_final: {e}")
                                                            continue
                                                        if results is not None and not results.empty:
                                                            # Check if each row is within exons (based on its transcript_id)
                                                            results.insert(0, 'Gene Symbol', gene_symbol)

                                                            # Insert 'Variant Description' column at second position, all values set to V_NLP_Loc
                                                            results.insert(1, 'Variant Description', add_sign_to_location(V_NLP_Loc, sign[z]))


                                                            def check_row(row):
                                                                tid = row['Transcript']
                                                                if tid in transcript_exons:
                                                                    # Select coordinate based on strand direction
                                                                    if row['Strand'] == '-':  # Negative strand uses End
                                                                        pos = row['End']
                                                                    else:  # Positive strand (including '+' or unspecified) uses Start
                                                                        pos = row['Start']
                                                                    return point_in_transcript_exons(pos,
                                                                                                     transcript_exons[tid])
                                                                else:
                                                                    return False


                                                            in_exon = results.apply(check_row, axis=1)

                                                            if anchor == "exon":
                                                                filtered = results[in_exon]  # Keep rows within interval
                                                            elif anchor == "intron":
                                                                filtered = results[~in_exon]  # Keep rows outside interval
                                                            else:
                                                                filtered = results  # Keep all in other cases

                                                            if not filtered.empty:
                                                                results_per_obj.setdefault(i, []).append(filtered)  # Append filtered DataFrame to list
                                                        #print(results)
                                                        pass
                                                        continue
                                                else:
                                                    continue

                                    elif anchor == "codon":
                                        #print("XXXX")
                                        pass
                                        if ">" in change:
                                            ref_co = change.split(">")[0]
                                            allele_co = change.split(">")[1]
                                            ref = find_letter_del(ref_co, allele_co)

                                        if id_double == 0:
                                            subpos_0 = subpos.split("_")
                                            if len(ref) == 1:
                                                p_pos_start = 3 * int(id) - 2
                                                p_pos_end = 3 * int(id)
                                                cDNA_pos = p_pos_start + int(subpos_0[0])
                                                # p_star_from_c = c_to_pos(gff_with_cdna_range["cds_ranges"][j],
                                                #                          gff_with_cdna_range["CDS_ranges"][j],
                                                #                          p_pos_start)
                                                # if p_star_from_c == None:
                                                #     continue
                                                #
                                                # base = reader.get_sequence(chrom, int(p_star_from_c))
                                                # if gff_with_cdna_range["strand"][j] == "-":
                                                #     base = reverse_complement(ref)
                                                if ref:
                                                    cdna_description = "c.%sdup%s" % (cDNA_pos, ref)
                                                else:
                                                    cdna_description = "c.%sdup" % (cDNA_pos)
                                                try:
                                                    results = normalize_variant_final(genesymbol=gene_symbol,
                                                                                      cDNA_input=cdna_description)
                                                except Exception as e:
                                                    # Handle exception here, print error info
                                                    print(f"Error calling normalize_variant_final: {e}")
                                                    continue
                                                if results is not None:
                                                    # Insert 'Gene Symbol' column at first position, all values set to gene_symbol
                                                    results.insert(0, 'Gene Symbol', gene_symbol)

                                                    # Insert 'Variant Description' column at second position, all values set to V_NLP_Loc
                                                    results.insert(1, 'Variant Description', V_NLP_Loc)
                                                    results_per_obj.setdefault(i, []).append(results)
                                                # print(results)
                                                ### Based on result, only keep where deletion position matches ref
                                                continue
                                            elif len(ref) == 2:
                                                p_pos_start = 3 * int(id) - 2
                                                p_pos_end = 3 * int(id)
                                                cDNA_pos_0 = p_pos_start + int(subpos_0[0])
                                                cDNA_pos_1 = p_pos_start + int(subpos_0[0]) + 1
                                                # p_star_from_c = c_to_pos(gff_with_cdna_range["cds_ranges"][j],
                                                #                          gff_with_cdna_range["CDS_ranges"][j],
                                                #                          p_pos_start)
                                                # if p_star_from_c == None:
                                                #     continue
                                                #
                                                # base = reader.get_sequence(chrom, int(p_star_from_c))
                                                # if gff_with_cdna_range["strand"][j] == "-":
                                                #     base = reverse_complement(ref)

                                                cdna_description = "c.%s_%sdup%ref" % (cDNA_pos_0, cDNA_pos_1, ref)
                                                try:
                                                    results = normalize_variant_final(genesymbol=gene_symbol,
                                                                                      cDNA_input=cdna_description)
                                                except Exception as e:
                                                    # Handle exception here, print error info
                                                    print(f"Error calling normalize_variant_final: {e}")
                                                    continue
                                                if results is not None:
                                                    # Insert 'Gene Symbol' column at first position, all values set to gene_symbol
                                                    results.insert(0, 'Gene Symbol', gene_symbol)

                                                    # Insert 'Variant Description' column at second position, all values set to V_NLP_Loc
                                                    results.insert(1, 'Variant Description', V_NLP_Loc)
                                                    results_per_obj.setdefault(i, []).append(results)
                                                # print(results)
                                                ### Based on result, only keep where deletion position matches ref
                                                continue

                                            elif len(ref) == 3 or ref=="all":
                                                #print(ref)
                                                pass
                                                p_pos_start = 3 * int(id) - 2
                                                p_pos_end = 3 * int(id)
                                                if ref != "all":
                                                    cdna_description = "c.%s_%sdup%s" % (p_pos_start, p_pos_end, ref)
                                                elif ref == "all":
                                                    cdna_description = "c.%s_%sdup" % (p_pos_start, p_pos_end)
                                                try:
                                                    results = normalize_variant_final(genesymbol=gene_symbol,
                                                                                      cDNA_input=cdna_description)
                                                except Exception as e:
                                                    # Handle exception here, print error info
                                                    print(f"Error calling normalize_variant_final: {e}")
                                                    continue
                                                if results is not None:
                                                    # Insert 'Gene Symbol' column at first position, all values set to gene_symbol
                                                    results.insert(0, 'Gene Symbol', gene_symbol)

                                                    # Insert 'Variant Description' column at second position, all values set to V_NLP_Loc
                                                    results.insert(1, 'Variant Description', V_NLP_Loc)
                                                    results_per_obj.setdefault(i, []).append(results)
                                                # print(results)
                                                ### Based on result, only keep where deletion position matches ref
                                                continue
                                            else:
                                                continue

                    elif type == "delins":
                        if clean_id(id):
                            if change != "all" and not change.isdigit():
                                change_list = change.split(">")
                                if len(change_list) > 1:
                                    ref = change_list[0]
                                    allele = change_list[1]
                                    if 'X' in ref or 'Y' in ref or 'X' in allele or 'Y' in allele:
                                        #print("not precise with X ot Y elements")
                                        pass
                                    else:
                                        gff_inform = get_gff(gene_symbol)
                                        gff_with_cdna_range = define_cdna_range(gff_inform)
                                        transcript_exons = get_transcript_to_exons(gff_with_cdna_range)
                                        if "UNK" in subpos:
                                            if anchor == "exon" or anchor == "intron":
                                                if len(ref) > 1:
                                                    for j in range(len(gff_with_cdna_range)):
                                                        chrom = gff_with_cdna_range["chromosome"][j]
                                                        if len(gff_with_cdna_range["exon_ranges"][j]) >= int(id)+1:
                                                            if anchor == "exon":
                                                                exon_range = gff_with_cdna_range["exon_ranges"][j][
                                                                    int(int(id) - 1)]
                                                                seq_star = exon_range[0]
                                                                seq_end = exon_range[1]
                                                            else:
                                                                if gff_with_cdna_range["strand"][j] == "+":
                                                                    seq_star = \
                                                                    gff_with_cdna_range["exon_ranges"][j][int(int(id) - 1)][
                                                                        1] + 1
                                                                    seq_end = gff_with_cdna_range["exon_ranges"][j][int(id)][
                                                                                  0] - 1
                                                                else:
                                                                    seq_star = gff_with_cdna_range["exon_ranges"][j][int(id)][
                                                                                   1] + 1
                                                                    seq_end = \
                                                                    gff_with_cdna_range["exon_ranges"][j][int(int(id) - 1)][
                                                                        0] - 1

                                                            seq = reader.get_sequence(chrom, seq_star, seq_end)  ##C.1543
                                                            short_seq = ref
                                                            if gff_with_cdna_range["strand"][j] == "+":
                                                                short_seq = short_seq
                                                            if gff_with_cdna_range["strand"][j] == "-":
                                                                short_seq = reverse_complement(short_seq)
                                                            find_short_seq = find_tcg_repeats(seq, chrom, seq_star, seq_end,
                                                                                              short_seq)
                                                            for k in range(len(find_short_seq)):
                                                                start_pos = find_short_seq["start_position"][k]
                                                                if gff_with_cdna_range["strand"][j] == "-":
                                                                    start_pos = int(start_pos) + len(ref) - 1
                                                                start_pos_offset = start_pos
                                                                chr_position = "%s:%s" % (chrom, start_pos_offset)
                                                                cdna_pos = seq_to_c(gff_with_cdna_range.iloc[j, :], gene_symbol,
                                                                                    chr_position)
                                                                if cdna_pos != None and cdna_pos != []:
                                                                    cdna_pos = cdna_pos[0][2]

                                                                    if len(short_seq) > 1:
                                                                        offset = calc_cdna_offset(cdna_pos.split(".")[1],
                                                                                                  len(short_seq))
                                                                        if gff_with_cdna_range["strand"][j] == "+":
                                                                            cdna_description = "%s_%sdelins%s" % (cdna_pos, offset, allele)
                                                                        else:
                                                                            cdna_description = "c.%s_%sdelins%s" % (cdna_pos.split(".")[1], offset, allele)
                                                                    else:
                                                                        cdna_description = "%sdelins%s" % (cdna_pos, allele)

                                                                    if cdna_description_list == []:
                                                                        cdna_description_list.append(cdna_description)
                                                                    else:
                                                                        if cdna_description in cdna_description_list:
                                                                            continue
                                                                        else:
                                                                            cdna_description_list.append(cdna_description)

                                                                    try:
                                                                        results = normalize_variant_final(
                                                                            genesymbol=gene_symbol,
                                                                            cDNA_input=cdna_description)
                                                                    except Exception as e:
                                                                        # Handle exception here, print error info
                                                                        print(f"Error calling normalize_variant_final: {e}")
                                                                        continue
                                                                    if results is not None and not results.empty:
                                                                        # Check if each row is within exons (based on its transcript_id)
                                                                        results.insert(0, 'Gene Symbol', gene_symbol)

                                                                        # Insert 'Variant Description' column at second position, all values set to V_NLP_Loc
                                                                        results.insert(1, 'Variant Description', V_NLP_Loc)


                                                                        def check_row(row):
                                                                            tid = row['Transcript']
                                                                            if tid in transcript_exons:
                                                                                # Select coordinate based on strand direction
                                                                                if row['Strand'] == '-':  # Negative strand uses End
                                                                                    pos = row['End']
                                                                                else:  # Positive strand (including '+' or unspecified) uses Start
                                                                                    pos = row['Start']
                                                                                return point_in_transcript_exons(pos,
                                                                                                                 transcript_exons[
                                                                                                                     tid])
                                                                            else:
                                                                                return False


                                                                        in_exon = results.apply(check_row, axis=1)

                                                                        if anchor == "exon":
                                                                            filtered = results[in_exon]  # Keep rows within interval
                                                                        elif anchor == "intron":
                                                                            filtered = results[~in_exon]  # Keep rows outside interval
                                                                        else:
                                                                            filtered = results  # Keep all in other cases

                                                                        if not filtered.empty:
                                                                            results_per_obj.setdefault(i, []).append(
                                                                                filtered)  # Append filtered DataFrame to list
                                                                    #print(results)
                                                                    pass
                                                                    continue
                                                        else:
                                                            continue

                                            elif anchor == "codon":
                                                #print("XXXX")
                                                pass
                                                if ">" in change:
                                                    ref_co = change.split(">")[0]
                                                    allele_co = change.split(">")[1]

                                                if id_double == 0:
                                                    if len(ref_co) == 2:
                                                        p_pos_start = 3 * int(id) - 2
                                                        p_pos_end = 3 * int(id)
                                                        for k in range(2):
                                                            cDNA_pos_0 = p_pos_start + k
                                                            cDNA_pos_1 = p_pos_start + k + 1
                                                            # p_star_from_c = c_to_pos(gff_with_cdna_range["cds_ranges"][j],
                                                            #                          gff_with_cdna_range["CDS_ranges"][j],
                                                            #                          p_pos_start)
                                                            # if p_star_from_c == None:
                                                            #     continue
                                                            #
                                                            # base = reader.get_sequence(chrom, int(p_star_from_c))
                                                            # if gff_with_cdna_range["strand"][j] == "-":
                                                            #     base = reverse_complement(ref)

                                                            cdna_description = "c.%s_%sdelins%ref" % (cDNA_pos_0, cDNA_pos_1, allele_co)
                                                            try:
                                                                results = normalize_variant_final(genesymbol=gene_symbol,
                                                                                                  cDNA_input=cdna_description)
                                                            except Exception as e:
                                                                # Handle exception here, print error info
                                                                print(f"Error calling normalize_variant_final: {e}")
                                                                continue
                                                            if results is not None:
                                                                # Insert 'Gene Symbol' column at first position, all values set to gene_symbol
                                                                results.insert(0, 'Gene Symbol', gene_symbol)

                                                                # Insert 'Variant Description' column at second position, all values set to V_NLP_Loc
                                                                results.insert(1, 'Variant Description', V_NLP_Loc)
                                                                results_per_obj.setdefault(i, []).append(results)
                                                            # print(results)
                                                            ### Based on result, only keep where deletion position matches ref
                                                            continue

                                                    elif len(ref_co) == 3:
                                                        #print(ref_co)
                                                        pass
                                                        p_pos_start = 3 * int(id) - 2
                                                        p_pos_end = 3 * int(id)
                                                        cdna_description = "c.%s_%sdelins%s" % (p_pos_start, p_pos_end, allele_co)
                                                        try:
                                                            results = normalize_variant_final(genesymbol=gene_symbol,
                                                                                              cDNA_input=cdna_description)
                                                        except Exception as e:
                                                            # Handle exception here, print error info
                                                            print(f"Error calling normalize_variant_final: {e}")
                                                            continue
                                                        if results is not None:
                                                            # Insert 'Gene Symbol' column at first position, all values set to gene_symbol
                                                            results.insert(0, 'Gene Symbol', gene_symbol)

                                                            # Insert 'Variant Description' column at second position, all values set to V_NLP_Loc
                                                            results.insert(1, 'Variant Description', V_NLP_Loc)
                                                            results_per_obj.setdefault(i, []).append(results)
                                                        # print(results)
                                                        ### Based on result, only keep where deletion position matches ref
                                                        continue
                                                    else:
                                                        continue
                                                else:
                                                    all_codon_in = id.split("_")
                                                    codon_start = all_codon_in[0]
                                                    codon_end = all_codon_in[-1]
                                                    p_pos_start = 3 * int(codon_start) - 2
                                                    p_pos_end = 3 * int(codon_end)
                                                    if ref == "all":
                                                        cdna_description = "c.%s_%sdelins%s" % (p_pos_start, p_pos_end,allele_co)
                                                        try:
                                                            results = normalize_variant_final(genesymbol=gene_symbol,
                                                                                              cDNA_input=cdna_description)
                                                        except Exception as e:
                                                            # Handle exception here, print error info
                                                            print(f"Error calling normalize_variant_final: {e}")
                                                            continue
                                                        if results is not None:
                                                            # Insert 'Gene Symbol' column at first position, all values set to gene_symbol
                                                            results.insert(0, 'Gene Symbol', gene_symbol)

                                                            # Insert 'Variant Description' column at second position, all values set to V_NLP_Loc
                                                            results.insert(1, 'Variant Description', V_NLP_Loc)
                                                            results_per_obj.setdefault(i, []).append(results)
                                                    else:
                                                        len_ref = len(ref)
                                                        start_inside = p_pos_start
                                                        codon_length = p_pos_end - p_pos_start + 1
                                                        times_iterate = codon_length - len_ref + 1
                                                        for ins in range(times_iterate):
                                                            cdna_description = "c.%s_%sdelins%s" % (
                                                            start_inside, start_inside + len_ref - 1, allele_co)
                                                            try:
                                                                results = normalize_variant_final(genesymbol=gene_symbol,
                                                                                                  cDNA_input=cdna_description)
                                                            except Exception as e:
                                                                # Handle exception here, print error info
                                                                print(f"Error calling normalize_variant_final: {e}")
                                                                continue
                                                            if results is not None:
                                                                # Insert 'Gene Symbol' column at first position, all values set to gene_symbol
                                                                results.insert(0, 'Gene Symbol', gene_symbol)

                                                                # Insert 'Variant Description' column at second position, all values set to V_NLP_Loc
                                                                results.insert(1, 'Variant Description', V_NLP_Loc)
                                                                results_per_obj.setdefault(i, []).append(results)
                                                            start_inside = start_inside + 1




                                        elif anchor == "exon" or anchor == "intron":
                                            for j in range(len(gff_with_cdna_range)):
                                                chrom = gff_with_cdna_range["chromosome"][j]
                                                for j in range(len(gff_with_cdna_range)):
                                                    if len(gff_with_cdna_range["exon_ranges"][j]) >= int(id)+1:
                                                        chrom = gff_with_cdna_range["chromosome"][j]
                                                        if anchor == "exon":
                                                            exon_range = gff_with_cdna_range["exon_ranges"][j][int(int(id) - 1)]
                                                            seq_star = exon_range[0]
                                                            seq_end = exon_range[1]
                                                        else:
                                                            if gff_with_cdna_range["strand"][j] == "+":
                                                                seq_star = gff_with_cdna_range["exon_ranges"][j][int(int(id) - 1)][1] + 1
                                                                seq_end = gff_with_cdna_range["exon_ranges"][j][int(id)][0] -1
                                                            else:
                                                                seq_star = gff_with_cdna_range["exon_ranges"][j][int(id)][1] + 1
                                                                seq_end = gff_with_cdna_range["exon_ranges"][j][int(int(id) - 1)][0] -1
                                                    ###
                                                        first_sign_number = subpos_index
                                                        if gff_with_cdna_range["strand"][j] == "+":
                                                            if sign[z] == "-":
                                                                pos = seq_end - int(first_sign_number) + 1
                                                            else:
                                                                pos = seq_star + int(first_sign_number) - 1
                                                        else:
                                                            if sign[z] == "-":
                                                                pos = seq_star + int(first_sign_number) - 1
                                                            else:
                                                                pos = seq_end - int(first_sign_number) + 1

                                                        chr_position = "%s:%s" % (chrom, pos)
                                                        cdna_pos = seq_to_c(gff_with_cdna_range.iloc[j, :], gene_symbol,
                                                                            chr_position)
                                                        if cdna_pos != None and cdna_pos != []:
                                                            cdna_pos = cdna_pos[0][2]
                                                            if len(ref) > 1:
                                                                offset = calc_cdna_offset(cdna_pos.split(".")[1],
                                                                                          len(ref))
                                                                if gff_with_cdna_range["strand"][j] == "+":
                                                                    cdna_description = "%s_%sdelins%s" % (cdna_pos, offset, allele)
                                                                else:
                                                                    cdna_description = "c.%s_%sdelins%s" % (cdna_pos.split(".")[1],
                                                                        offset,  allele)
                                                            else:
                                                                cdna_description = "%sdelins%s" % (cdna_pos, allele)

                                                            if cdna_description_list == []:
                                                                cdna_description_list.append(cdna_description)
                                                            else:
                                                                if cdna_description in cdna_description_list:
                                                                    continue
                                                                else:
                                                                    cdna_description_list.append(cdna_description)

                                                            try:
                                                                results = normalize_variant_final(genesymbol=gene_symbol,
                                                                                                  cDNA_input=cdna_description)
                                                            except Exception as e:
                                                                # Handle exception here, print error info
                                                                print(f"Error calling normalize_variant_final: {e}")
                                                                continue
                                                            if results is not None and not results.empty:
                                                                # Check if each row is within exons (based on its transcript_id)
                                                                results.insert(0, 'Gene Symbol', gene_symbol)

                                                                # Insert 'Variant Description' column at second position, all values set to V_NLP_Loc
                                                                results.insert(1, 'Variant Description', add_sign_to_location(V_NLP_Loc, sign[z]))


                                                                def check_row(row):
                                                                    tid = row['Transcript']
                                                                    if tid in transcript_exons:
                                                                        # Select coordinate based on strand direction
                                                                        if row['Strand'] == '-':  # Negative strand uses End
                                                                            pos = row['End']
                                                                        else:  # Positive strand (including '+' or unspecified) uses Start
                                                                            pos = row['Start']
                                                                        return point_in_transcript_exons(pos,
                                                                                                         transcript_exons[
                                                                                                             tid])
                                                                    else:
                                                                        return False


                                                                in_exon = results.apply(check_row, axis=1)

                                                                if anchor == "exon":
                                                                    filtered = results[in_exon]  # Keep rows within interval
                                                                elif anchor == "intron":
                                                                    filtered = results[~in_exon]  # Keep rows outside interval
                                                                else:
                                                                    filtered = results  # Keep all in other cases

                                                                if not filtered.empty:
                                                                    results_per_obj.setdefault(i, []).append(filtered)  # Append filtered DataFrame to list
                                                            #print(results)
                                                            pass
                                                            continue




                    elif change=="to" or type=="to":
                        if clean_id(id):
                            if change=="to":
                                aim_p = V_NLP_Loc_slot[5].split("(")[0]
                            else:
                                aim_p = V_NLP_Loc_slot[4].split("(")[0]
                            if aim_p != "all" and not aim_p.isdigit():
                                if 'X' in aim_p or 'Y' in aim_p :
                                    #print("not precise with aim_p ot aim_p elements")
                                    pass
                                else:
                                    gff_inform = get_gff(gene_symbol)
                                    gff_with_cdna_range = define_cdna_range(gff_inform)
                                    transcript_exons = get_transcript_to_exons(gff_with_cdna_range)
                                    if "UNK" in subpos:
                                        if anchor == "codon":
                                            for j in range(len(gff_with_cdna_range)):
                                                chrom = gff_with_cdna_range["chromosome"][j]
                                                ref = ref
                                                if len(ref) == 1:
                                                    p_pos_start = 3 * int(id) - 2

                                                    p_star_from_c = c_to_pos(gff_with_cdna_range["cds_ranges"][j], gff_with_cdna_range["CDS_ranges"][j],p_pos_start)

                                                    if gff_with_cdna_range["strand"][j] == "+":
                                                        p_end_from_c = p_star_from_c + 2
                                                    else:
                                                        p_end_from_c = p_star_from_c
                                                        p_star_from_c = p_star_from_c - 2

                                                    seq = reader.get_sequence(chrom, p_star_from_c, p_end_from_c)
                                                    amino_acid = codon_to_three_letter(seq)
                                                    p_change = "%s%s%s"%(amino_acid, int(id), aim_p)
                                                    try:
                                                        results = normalize_variant_final(genesymbol=gene_symbol,
                                                                                          cDNA_input=cdna_description)
                                                    except Exception as e:
                                                        # Handle exception here, print error info
                                                        print(f"Error calling normalize_variant_final: {e}")
                                                        continue
                                                    if results is not None:
                                                        # Insert 'Gene Symbol' column at first position, all values set to gene_symbol
                                                        results.insert(0, 'Gene Symbol', gene_symbol)

                                                        # Insert 'Variant Description' column at second position, all values set to V_NLP_Loc
                                                        results.insert(1, 'Variant Description', V_NLP_Loc)
                                                        results_per_obj.setdefault(i, []).append(results)
                                                    #print(results)
                                                    continue
                                                        ### Based on result, only keep where deletion position matches ref
                                                else:
                                                    continue

                    elif type == "repeat" or subpos == "repeat":
                        gff_inform = get_gff(gene_symbol)
                        gff_with_cdna_range = define_cdna_range(gff_inform)
                        transcript_exons = get_transcript_to_exons(gff_with_cdna_range)
                        tr_seq = V_NLP_Loc_slot[-2]
                        tr_seq_times = V_NLP_Loc_slot[-1].split(">")  ## Definite version + indefinite version (range) + indefinite range
                        if "UNK" not in tr_seq and "UNK" not in tr_seq:
                            if id == "UNK":
                                    if len(tr_seq_times)>1 and "UNK" not in tr_seq_times[0] and "UNK" not in tr_seq_times[0] and "UNK" not in tr_seq_times[1] and "UNK" not in tr_seq_times[1] and "-" not in tr_seq_times[0] and "-" not in tr_seq_times[1]:
                                        tr_seq_ref_times = tr_seq_times[0]
                                        tr_seq_allele_times = tr_seq_times[1]
                                        for j in range(len(gff_with_cdna_range)):
                                            mrna_range = gff_with_cdna_range["mRNA_range"][j]
                                            if mrna_range != None:
                                                start_mrna = mrna_range[0]
                                                end_mrna = mrna_range[1]
                                                chrom = gff_with_cdna_range["chromosome"][j]
                                                seq = reader.get_sequence(chrom, start_mrna, end_mrna)
                                                find_short_seq = find_tcg_repeats(seq, chrom, start_mrna, end_mrna,
                                                                                  tr_seq, min_repeats=int(tr_seq_ref_times), range=False)### Limit repeat count
                                                for k in range(len(find_short_seq)):
                                                    if gff_with_cdna_range["strand"][j] == "+":
                                                        TR_start_position = find_short_seq["start_position"][k]
                                                    else:
                                                        TR_start_position = find_short_seq["end_position"][k]
                                                    chr_position = "%s:%s" % (chrom, TR_start_position)
                                                    cdna_pos = seq_to_c(gff_with_cdna_range.iloc[j, :], gene_symbol,
                                                                        chr_position)
                                                    if cdna_pos != None and cdna_pos != []:
                                                        cdna_pos = cdna_pos[0][2]

                                                        cdna_description = "%s%s[%s]" % (cdna_pos,tr_seq, tr_seq_allele_times)

                                                        try:
                                                            results = normalize_variant_final(genesymbol=gene_symbol,
                                                                                              cDNA_input=cdna_description)
                                                        except Exception as e:
                                                            # Handle exception here, print error info
                                                            print(f"Error calling normalize_variant_final: {e}")
                                                            continue
                                                        if results is not None:
                                                            # Insert 'Gene Symbol' column at first position, all values set to gene_symbol
                                                            results.insert(0, 'Gene Symbol', gene_symbol)

                                                            # Insert 'Variant Description' column at second position, all values set to V_NLP_Loc
                                                            results.insert(1, 'Variant Description', V_NLP_Loc)
                                                            results_per_obj.setdefault(i, []).append(results)
                                                        #print(results)
                                                        pass
                                                        continue
                                    else:## Has XY, or end is range-based
                                        gff_inform = get_gff(gene_symbol)
                                        gff_with_cdna_range = define_cdna_range(gff_inform)
                                        transcript_exons = get_transcript_to_exons(gff_with_cdna_range)
                                        for j in range(len(gff_with_cdna_range)):
                                            mrna_range = gff_with_cdna_range["mRNA_range"][j]
                                            if mrna_range != None:
                                                start_mrna = mrna_range[0]
                                                end_mrna = mrna_range[1]
                                                chrom = gff_with_cdna_range["chromosome"][j]
                                                seq = reader.get_sequence(chrom, start_mrna, end_mrna)
                                                find_short_seq = find_tcg_repeats(seq, chrom, start_mrna, end_mrna,
                                                                                  tr_seq, min_repeats=2)  ### Limit repeat count
                                                #print("Though we can not find out the precise location, we can find relevant position.", "\n", find_short_seq)
                                                pass
                                                continue
                            elif anchor == "exon" or anchor == "intron":
                                for j in range(len(gff_with_cdna_range)):
                                    chrom = gff_with_cdna_range["chromosome"][j]
                                    if len(gff_with_cdna_range["exon_ranges"][j]) >= int(id)+1:
                                        if anchor == "exon":
                                            exon_range = gff_with_cdna_range["exon_ranges"][j][int(int(id) - 1)]
                                            seq_star = exon_range[0]
                                            seq_end = exon_range[1]
                                        else:
                                            if gff_with_cdna_range["strand"][j] == "+":
                                                seq_star = gff_with_cdna_range["exon_ranges"][j][int(int(id) - 1)][
                                                               1] + 1
                                                seq_end = gff_with_cdna_range["exon_ranges"][j][int(id)][0] - 1
                                            else:
                                                seq_star = gff_with_cdna_range["exon_ranges"][j][int(id)][1] + 1
                                                seq_end = gff_with_cdna_range["exon_ranges"][j][int(int(id) - 1)][0] - 1

                                        seq = reader.get_sequence(chrom, seq_star, seq_end)  ##C.1543
                                        short_seq = tr_seq
                                        if gff_with_cdna_range["strand"][j] == "+":
                                            short_seq = short_seq
                                        if gff_with_cdna_range["strand"][j] == "-":
                                            short_seq = reverse_complement(short_seq)
                                        if len(tr_seq_times) > 1 and "UNK" not in tr_seq_times[0] and "UNK" not in tr_seq_times[0] and "UNK" not in tr_seq_times[1] and "UNK" not in tr_seq_times[1] and "-" not in tr_seq_times[0] and "-" not in tr_seq_times[1]:
                                            tr_seq_ref_times = tr_seq_times[0]
                                            tr_seq_allele_times = tr_seq_times[1]
                                            find_short_seq = find_tcg_repeats(seq, chrom, seq_star, seq_end, short_seq, min_repeats=int(tr_seq_ref_times), range=True)
                                            for k in range(len(find_short_seq)):
                                                if gff_with_cdna_range["strand"][j] == "+":
                                                    TR_start_position = find_short_seq["start_position"][k]
                                                else:
                                                    TR_start_position = find_short_seq["end_position"][k]
                                                chr_position = "%s:%s" % (chrom, TR_start_position)
                                                cdna_pos = seq_to_c(gff_with_cdna_range.iloc[j, :], gene_symbol, chr_position)
                                                if cdna_pos!= None:
                                                    cdna_pos = cdna_pos[0][2]

                                                    cdna_description = "%s%s[%s]" % (cdna_pos, tr_seq, tr_seq_allele_times)

                                                    try:
                                                        results = normalize_variant_final(genesymbol=gene_symbol,
                                                                                          cDNA_input=cdna_description)
                                                    except Exception as e:
                                                        # Handle exception here, print error info
                                                        print(f"Error calling normalize_variant_final: {e}")
                                                        continue
                                                    if results is not None and not results.empty:
                                                        # Check if each row is within exons (based on its transcript_id)
                                                        results.insert(0, 'Gene Symbol', gene_symbol)

                                                        # Insert 'Variant Description' column at second position, all values set to V_NLP_Loc
                                                        results.insert(1, 'Variant Description', V_NLP_Loc)


                                                        def check_row(row):
                                                            tid = row['Transcript']
                                                            if tid in transcript_exons:
                                                                # Select coordinate based on strand direction
                                                                if row['Strand'] == '-':  # Negative strand uses End
                                                                    pos = row['End']
                                                                else:  # Positive strand (including '+' or unspecified) uses Start
                                                                    pos = row['Start']
                                                                return point_in_transcript_exons(pos, transcript_exons[tid])
                                                            else:
                                                                return False


                                                        in_exon = results.apply(check_row, axis=1)

                                                        if anchor == "exon":
                                                            filtered = results[in_exon]  # Keep rows within interval
                                                        elif anchor == "intron":
                                                            filtered = results[~in_exon]  # Keep rows outside interval
                                                        else:
                                                            filtered = results  # Keep all in other cases

                                                        if not filtered.empty:
                                                            results_per_obj.setdefault(i, []).append(filtered)  # Append filtered DataFrame to list
                                                    #print(results)
                                                    pass
                                                    continue
                                        else:
                                            find_short_seq = find_tcg_repeats(seq, chrom, seq_star, seq_end, short_seq, min_repeats=2)
                                            #print(
                                            #    "Though we can not find out the precise location, we can find relevant position.",
                                            #    "\n", find_short_seq)
                                            continue
    else:
        chromosome = data[i].get("chromosome")
        cDNA_HGVS_standardized_form = data[i].get("cDNA_HGVS_standardized_form")
        Proteinvariant_HGVS_standardized_form = data[i].get("Proteinvariant_HGVS_standardized_form")
        mDNA_HGVS_standardized_form = data[i].get("mDNA_HGVS_standardized_form")
        gDNA_standardized_form = data[i].get("gDNA_standardized_form")
        transcription_id = data[i].get("transcription_id")

        # Normalize stop codon in 3-letter code: p.Arg45* → p.Arg45Ter, p.Arg45X → p.Arg45Ter
        # 1-letter code (e.g. p.S45*, p.S45X) stays unchanged
        if Proteinvariant_HGVS_standardized_form:
            Proteinvariant_HGVS_standardized_form = re.sub(
                r'(p\.[A-Z][a-z]{2}\d+)[*X]',
                r'\1Ter',
                Proteinvariant_HGVS_standardized_form
            )

        # Clean up Proteinvariant_HGVS_standardized_form
        if Proteinvariant_HGVS_standardized_form and "fs" in Proteinvariant_HGVS_standardized_form:
            Proteinvariant_HGVS_standardized_form = ""
        elif (cDNA_HGVS_standardized_form and Proteinvariant_HGVS_standardized_form and
              not re.match(r'^p\.[A-Z]\d+[A-Z]$', Proteinvariant_HGVS_standardized_form) and
              not re.match(r'^p\.[A-Z][a-z]{2}\d+[A-Z][a-z]{2}$', Proteinvariant_HGVS_standardized_form)):
            Proteinvariant_HGVS_standardized_form = ""

        if cDNA_HGVS_standardized_form != "":

            try:
                if re.fullmatch(r'(?:(?:der\(\d+\))?t\(\d+;\d+\)\([pq]\d+(?:\.\d+)?;[pq]\d+(?:\.\d+)?\)|inv\(\d+\)\([pq]\d+(?:\.\d+)?[pq]\d+(?:\.\d+)?\)|(?:del|dup|ins)\(\d+\)\([pq]\d+(?:\.\d+)?\))', str(cDNA_HGVS_standardized_form).replace(" ", ""), re.IGNORECASE):
                    cytoband_path = os.path.join(os.path.dirname(__file__), "..", "hg38_database", "cytoBand.txt")
                    results = parse_iscn_to_df(cDNA_HGVS_standardized_form, cytoband_file=cytoband_path)
                    # ISCN parser already returns complete columns (Gene, Variant Description, etc.)
                    # so append directly without additional column inserts
                    output_variant_description = cDNA_HGVS_standardized_form
                    gene_symbol = "/"

                elif (Proteinvariant_HGVS_standardized_form != "" and
                        "fs" not in Proteinvariant_HGVS_standardized_form and
                        "del" not in Proteinvariant_HGVS_standardized_form and
                        "dup" not in Proteinvariant_HGVS_standardized_form and
                        "ins" not in Proteinvariant_HGVS_standardized_form and
                        "delins" not in Proteinvariant_HGVS_standardized_form):

                    output_variant_description = cDNA_HGVS_standardized_form + "(" + Proteinvariant_HGVS_standardized_form + ")"
                    if transcription_id != "":
                        results = normalize_variant_final(genesymbol=gene_symbol,
                                                          cDNA_input=cDNA_HGVS_standardized_form, protein=Proteinvariant_HGVS_standardized_form, NM_input=transcription_id)
                    else:
                        results = normalize_variant_final(genesymbol=gene_symbol,
                                                          cDNA_input=cDNA_HGVS_standardized_form, protein=Proteinvariant_HGVS_standardized_form)
                else:
                    output_variant_description = cDNA_HGVS_standardized_form
                    if transcription_id != "":
                        results = normalize_variant_final(genesymbol=gene_symbol,
                                                          cDNA_input=cDNA_HGVS_standardized_form, NM_input=transcription_id)
                    else:
                        results = normalize_variant_final(genesymbol=gene_symbol,
                                                          cDNA_input=cDNA_HGVS_standardized_form)
            except Exception as e:
                # Handle exception here, print error info
                print(f"Error calling normalize_variant_final: {e}")
                continue
            if results is not None:
                # Insert 'Gene Symbol' column at first position, all values set to gene_symbol
                results.insert(0, 'Gene Symbol', gene_symbol)

                # Insert 'Variant Description' column at second position, all values set to V_NLP_Loc
                results.insert(1, 'Variant Description', output_variant_description)
                results_per_obj.setdefault(i, []).append(results)
            continue
        elif Proteinvariant_HGVS_standardized_form != "":
            output_variant_description = Proteinvariant_HGVS_standardized_form
            try:
                if transcription_id != "":
                    results = normalize_variant_final(genesymbol=gene_symbol,
                                                      protein=Proteinvariant_HGVS_standardized_form, NM_input=transcription_id)
                else:
                    results = normalize_variant_final(genesymbol=gene_symbol,
                                                      protein=Proteinvariant_HGVS_standardized_form)
            except Exception as e:
                # Handle exception here, print error info
                print(f"Error calling normalize_variant_final: {e}")
                continue
            if results is not None:
                # Insert 'Gene Symbol' column at first position, all values set to gene_symbol
                results.insert(0, 'Gene Symbol', gene_symbol)

                # Insert 'Variant Description' column at second position, all values set to V_NLP_Loc
                results.insert(1, 'Variant Description', output_variant_description)
                results_per_obj.setdefault(i, []).append(results)
            continue
        elif mDNA_HGVS_standardized_form != "":
            output_variant_description = mDNA_HGVS_standardized_form
            try:
                results = normalize_variant_final(genesymbol=gene_symbol,
                                                  m_DNA_input=mDNA_HGVS_standardized_form)
            except Exception as e:
                # Handle exception here, print error info
                print(f"Error calling normalize_variant_final: {e}")
                continue
            if results is not None:
                # Insert 'Gene Symbol' column at first position, all values set to gene_symbol
                results.insert(0, 'Gene Symbol', gene_symbol)

                # Insert 'Variant Description' column at second position, all values set to V_NLP_Loc
                results.insert(1, 'Variant Description', output_variant_description)
                results_per_obj.setdefault(i, []).append(results)
            continue
        elif gDNA_standardized_form != "":
            output_variant_description = gDNA_standardized_form
            # Directly parse genome-range variants (e.g. g.12345_67890del / g.12345_67890dup)
            # These large-fragment CNVs cannot be processed via normalize_variant_final
            gdna_clean = str(gDNA_standardized_form).replace(" ", "")
            gdna_match = re.match(r'^g\.(\d+)_(\d+)(del|dup)([ACGTacgt]*)$', gdna_clean)
            if gdna_match:
                chrom_val = ""
                if chromosome != "":
                    chrom_val = chromosome
                elif gene_symbol != "":
                    gff_path = os.path.join(os.path.dirname(__file__), "refactored_gff_simple.txt")
                    if os.path.exists(gff_path):
                        gff = pd.read_csv(gff_path, sep=" ")
                        match_rows = gff[gff["GeneSymbol"] == gene_symbol]
                        if not match_rows.empty:
                            chrom_val = str(match_rows.iloc[0]["chromosome"])
                start_pos = int(gdna_match.group(1))
                end_pos = int(gdna_match.group(2))
                results = pd.DataFrame([{
                    'Gene Symbol': gene_symbol if gene_symbol else "/",
                    'Variant Description': output_variant_description,
                    'Transcript': "/",
                    'Chromosome': chrom_val,
                    'Start': start_pos,
                    'End': end_pos,
                    'Reference': "/",
                    'Alternate': "/",
                    'Protein': "/",
                    'Strand': "/"
                }])
                results_per_obj.setdefault(i, []).append(results)
                continue
            try:
                if chromosome != "":
                    results = normalize_variant_final(genesymbol=gene_symbol,
                                                      g_DNA_input=gDNA_standardized_form, chromosome=chromosome)
                else:
                    results = normalize_variant_final(genesymbol=gene_symbol,
                                                      g_DNA_input=gDNA_standardized_form)
            except Exception as e:
                print(f"Error calling normalize_variant_final: {e}")
                continue
            if results is not None:
                results.insert(0, 'Gene Symbol', gene_symbol)
                results.insert(1, 'Variant Description', output_variant_description)
                results_per_obj.setdefault(i, []).append(results)
            continue

# Merge standardization results into JSON data
if results_per_obj:
    for idx, df_list in results_per_obj.items():
        if df_list:
            combined = pd.concat(df_list, ignore_index=True)
            # Drop unnecessary columns
            if 'Ref_Seq' in combined.columns:
                combined = combined.drop(columns=['Ref_Seq'])
            if 'Variant' in combined.columns:
                combined = combined.drop(columns=['Variant'])
            # Rename columns per specification
            combined = combined.rename(columns={
                'Reference': 'Ref',
                'Alternate': 'Alt',
                'Chromosome': 'Chr',
                'Gene Symbol': 'Gene'
            })
            # Convert to list of dicts
            standardization = combined.to_dict(orient='records')
            data[idx]['standardization'] = standardization

# Save updated JSON with standardization merged in
output_json_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), csv_name.replace('.csv', '.json'))
os.makedirs(os.path.dirname(output_json_path), exist_ok=True)
with open(output_json_path, "w", encoding="utf-8") as f:
    json.dump(data, f, ensure_ascii=False, indent=2)
print(f"Merged JSON saved to {output_json_path}")

# Print completion message
print("VarSem tool completed successfully")