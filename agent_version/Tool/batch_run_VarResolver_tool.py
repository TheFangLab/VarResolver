import json
from api_get_seq_information_cmd import get_gff, define_cdna_range, seq_to_c
import numpy as np
from api_find_position_acid import FastaReader, find_tcg_repeats
import subprocess
import re
from run_function_new import normalize_variant_final as _normalize_variant_final_raw


# Cache for normalize_variant_final.  The protein-only path has
# ``cDNA_input=None`` for every protein variant, so a key containing only
# (gene, cDNA_input) incorrectly reuses the first protein result for all later
# variants of that gene (e.g. APP p.Gly37Asp -> p.Val642Phe).  Include every
# normalization input in the key.
_NVF_CACHE: dict = {}


def _cache_value(value):
    """Return a stable, hashable representation for a cache-key value."""
    try:
        hash(value)
        return value
    except TypeError:
        return repr(value)


def normalize_variant_final(genesymbol=None, cDNA_input=None, **kwargs):
    """Cache only calls with identical complete normalization inputs."""
    key = (
        _cache_value(genesymbol),
        _cache_value(cDNA_input),
        tuple(sorted((name, _cache_value(value)) for name, value in kwargs.items())),
    )
    if key in _NVF_CACHE:
        cached = _NVF_CACHE[key]
        return cached.copy() if cached is not None else None
    result = _normalize_variant_final_raw(genesymbol=genesymbol, cDNA_input=cDNA_input, **kwargs)
    # Cache the raw result (before any in-place column inserts by callers)
    _NVF_CACHE[key] = result.copy() if result is not None else None
    return result


import pandas as pd
import threading
from concurrent.futures import ProcessPoolExecutor, as_completed
from tqdm import tqdm  # Requires: pip install tqdm
import os
import time
import argparse
from iscn_parser import parse_iscn_to_df

def add_sign_to_location(v_nlp_loc, sign):
    """
    Add a sign (+ or -) before the coordinate number in V_NLP_Loc format

    Args:
        v_nlp_loc: String in format like "HBB|intron|2|844|snv_C>A"
        sign: The sign to add, should be '+' or '-'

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
    Assume df contains 'TranscriptID' and 'exon_ranges' columns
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
            # Since intervals are sorted, if point < current start, subsequent starts are larger, return False
            return False
        if start <= point <= end:
            return True
    return False


def find_letter_del(gga: str, ga: str) -> str:
    """
    Analyze the letter difference between GGA and GA, return the differing letter

    Args:
        gga: The longer string (e.g. "GGA")
        ga: The shorter string (e.g. "GA")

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

    # Method 2: If set method not applicable (due to duplicate letters), compare character by character
    gga_count = {}
    ga_count = {}

    # Count occurrences of each letter
    for char in gga_list:
        gga_count[char] = gga_count.get(char, 0) + 1

    for char in ga_list:
        ga_count[char] = ga_count.get(char, 0) + 1

    # Find letters with different occurrence counts
    for char, count in gga_count.items():
        if ga_count.get(char, 0) < count:
            return char

    # Method 3: If above methods fail, compare by position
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

    Args:
        seq: DNA sequence string

    Returns:
        Reverse complement sequence
    """
    # Base complement mapping table
    complement_map = {
        'A': 'T', 'T': 'A', 'G': 'C', 'C': 'G',
        'a': 't', 't': 'a', 'g': 'c', 'c': 'g',
        'N': 'N', 'n': 'n'  # Keep unknown base N unchanged
    }

    # Create reverse complement sequence
    rev_comp = []
    for base in reversed(seq):
        # If base in mapping table, use complement; otherwise use original base
        rev_comp.append(complement_map.get(base, base))

    return ''.join(rev_comp)


def find_unique_difference(seq1, seq2, expected_diff=1):
    """
    Find the unique differing position between two sequences

    Args:
        seq1: First sequence
        seq2: Second sequence
        expected_diff: Expected number of differing positions, default 1

    Returns:
        If a unique differing position is found, return tuple (position, ref, allele)
        If sequences are identical, return (-1, None, None)
        If there are multiple differing positions, return (-2, None, None)
        If sequences have different lengths, return (-3, None, None)
    """
    # Check if sequence lengths are equal
    if len(seq1) != len(seq2):
        return -3, None, None

    # Find all differing positions
    diff_positions = []
    for i, (char1, char2) in enumerate(zip(seq1, seq2)):
        if char1 != char2:
            diff_positions.append((i, char1, char2))

    # Return corresponding value based on different cases
    if len(diff_positions) == 0:
        return -1, None, None  # Sequences are identical
    elif len(diff_positions) == expected_diff:
        position, ref, allele = diff_positions[0]
        return position, ref, allele  # Return index of first differing position and the bases
    else:
        return -2, None, None  # Multiple differing positions


def calc_cdna_offset(raw: str, seq_len: int) -> str:
    """
    raw = cdna_pos.split('.')[1]
    seq_len = len(short_seq)

    Rules:
    1) If raw is in x1±x2 form (e.g. 5+5, -3+5, 5-4)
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

        # x2 becomes positive/negative based on sign
        if sign == "-":
            x2 = -x2

        # Calculate new x2
        new_x2 = x2 + seq_len

        # Construct back to string
        if new_x2 >= 0:
            return f"{x1}+{new_x2}"
        else:
            return f"{x1}{new_x2}"  # new_x2 has its own sign

    # -------------------------
    # Case B: Only one number
    # -------------------------
    m2 = re.fullmatch(r"[+-]?\d+", raw)
    if m2:
        x1 = int(raw)
        return str(x1 + seq_len)

    raise ValueError(f"Cannot parse format: {raw}")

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

# The codon branches below expand a codon range into every codon inside it.
# A range wider than this cannot describe one locus (e.g. "mutations between
# codons 136 and 811"), and scanning it costs thousands of lookups, so it is
# reported as unlocalizable instead.
MAX_CODON_SCAN = 10


def wide_codon_range(data):
    """Return the VarLingua codon range of a row when it is too wide to scan."""
    form = data.get("VarLingua_standardized_form")
    if not isinstance(form, str):
        return ""
    slots = form.strip().split("|")
    if len(slots) < 5 or slots[1].strip().lower() != "codon":
        return ""
    match = re.fullmatch(r"(\d+)_(\d+)", slots[2].strip())
    if not match:
        return ""
    first, last = int(match.group(1)), int(match.group(2))
    return slots[2].strip() if last - first + 1 > MAX_CODON_SCAN else ""


def run_normalize_plus(results_list , data):
    gene_symbol = data.get("genesymbol")

    if data.get("type") == "VarLingua":

        V_NLP_Loc = data.get("VarLingua_standardized_form")
        print(V_NLP_Loc)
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
                print(anchor, id, subpos, type, change)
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
                                                                    results_list.append(filtered)  # Append filtered DataFrame to list

                                                            #print(results)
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
                                                    results_list.append(results)
                                                #print(results)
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
                                                    if results is not None:
                                                        # Insert 'Gene Symbol' column at first position, all values set to gene_symbol
                                                        results.insert(0, 'Gene Symbol', gene_symbol)

                                                        # Insert 'Variant Description' column at second position, all values set to V_NLP_Loc
                                                        results.insert(1, 'Variant Description', V_NLP_Loc)
                                                        results_list.append(results)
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
                                                print(first_sign_number, subpos)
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
                                                        print("pos",pos)

                                                chr_position = "%s:%s" % (chrom, pos)
                                                print("chr:pos", chr_position)
                                                cdna_pos = seq_to_c(gff_with_cdna_range.iloc[j, :], gene_symbol, chr_position)
                                                if cdna_pos!= None:
                                                    cdna_pos = cdna_pos[0][2]
                                                    cdna_description = "%s%s>%s" % (cdna_pos, ref, allele)
                                                    # print("XXXXX", cdna_description_list, gff_with_cdna_range["TranscriptID"][j], cdna_description)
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
                                                            results_list.append(filtered)  # Append filtered DataFrame to list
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
                                                if results is not None:
                                                    # Insert 'Gene Symbol' column at first position, all values set to gene_symbol
                                                    results.insert(0, 'Gene Symbol', gene_symbol)

                                                    # Insert 'Variant Description' column at second position, all values set to V_NLP_Loc
                                                    results.insert(1, 'Variant Description', V_NLP_Loc)
                                                    results_list.append(results)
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
                                                if results is not None:
                                                    # Insert 'Gene Symbol' column at first position, all values set to gene_symbol
                                                    results.insert(0, 'Gene Symbol', gene_symbol)

                                                    # Insert 'Variant Description' column at second position, all values set to V_NLP_Loc
                                                    results.insert(1, 'Variant Description', V_NLP_Loc)
                                                    results_list.append(results)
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
                                    print("not precise with X or Y elements")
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
                                                                    results_list.append(filtered)  # Append filtered DataFrame to list
                                                            continue
                                        elif anchor == "codon":
                                            # print("XXXX")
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
                                                        ### Based on result, only keep where deletion position matches ref
                                                        if results is not None:
                                                            # Insert 'Gene Symbol' column at first position, all values set to gene_symbol
                                                            results.insert(0, 'Gene Symbol', gene_symbol)

                                                            # Insert 'Variant Description' column at second position, all values set to V_NLP_Loc
                                                            results.insert(1, 'Variant Description', V_NLP_Loc)
                                                            results_list.append(results)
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
                                                        ### Based on result, only keep where deletion position matches ref
                                                        if results is not None:
                                                            # Insert 'Gene Symbol' column at first position, all values set to gene_symbol
                                                            results.insert(0, 'Gene Symbol', gene_symbol)

                                                            # Insert 'Variant Description' column at second position, all values set to V_NLP_Loc
                                                            results.insert(1, 'Variant Description', V_NLP_Loc)
                                                            results_list.append(results)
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
                                                        results_list.append(results)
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
                                                        results_list.append(results)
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
                                                            results_list.append(results)
                                                        start_inside = start_inside + 1
                                                        print("results,results,results,results,results,results", results.to_string())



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
                                                        print("cdna_description_list", cdna_description_list)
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
                                                                results_list.append(filtered)  # Append filtered DataFrame to list
                                                        #print(results)
                                                        continue
                                                else:
                                                    continue

                                    elif anchor == "codon":
                                        # print("XXXX")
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
                                                    results_list.append(results)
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
                                                    results_list.append(results)
                                                # print(results)
                                                ### Based on result, only keep where deletion position matches ref
                                                continue

                                            elif len(ref) == 3 or ref=="all":
                                                print(ref)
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
                                                    results_list.append(results)
                                                # print(results)
                                                ### Based on result, only keep where deletion position matches ref
                                                continue
                                            else:
                                                continue

                    elif type == "dup":
                        if clean_id(id):
                            if change != "all" and not change.isdigit():
                                if 'X' in change or 'Y' in change or "to" in change:
                                    print("not precise with X or Y elements")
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
                                                                    results_list.append(filtered)  # Append filtered DataFrame to list
                                                            continue
                                        elif anchor == "codon":
                                            # print("XXXX")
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
                                                        ### Based on result, only keep where deletion position matches ref
                                                        if results is not None:
                                                            # Insert 'Gene Symbol' column at first position, all values set to gene_symbol
                                                            results.insert(0, 'Gene Symbol', gene_symbol)

                                                            # Insert 'Variant Description' column at second position, all values set to V_NLP_Loc
                                                            results.insert(1, 'Variant Description', V_NLP_Loc)
                                                            results_list.append(results)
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
                                                        ### Based on result, only keep where deletion position matches ref
                                                        if results is not None:
                                                            # Insert 'Gene Symbol' column at first position, all values set to gene_symbol
                                                            results.insert(0, 'Gene Symbol', gene_symbol)

                                                            # Insert 'Variant Description' column at second position, all values set to V_NLP_Loc
                                                            results.insert(1, 'Variant Description', V_NLP_Loc)
                                                            results_list.append(results)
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
                                                        results_list.append(results)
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
                                                        results_list.append(results)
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
                                                            results_list.append(results)
                                                        start_inside = start_inside + 1
                                                        print("results,results,results,results,results,results", results.to_string())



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
                                                        print("cdna_description_list", cdna_description_list)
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
                                                                results_list.append(filtered)  # Append filtered DataFrame to list
                                                        #print(results)
                                                        continue
                                                else:
                                                    continue

                                    elif anchor == "codon":
                                        # print("XXXX")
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
                                                    results_list.append(results)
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
                                                    results_list.append(results)
                                                # print(results)
                                                ### Based on result, only keep where deletion position matches ref
                                                continue

                                            elif len(ref) == 3 or ref=="all":
                                                print(ref)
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
                                                    results_list.append(results)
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
                                        print("not precise with X ot Y elements")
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
                                                                            results_list.append(
                                                                                filtered)  # Append filtered DataFrame to list
                                                                    #print(results)
                                                                    continue
                                                        else:
                                                            continue

                                            elif anchor == "codon":
                                                # print("XXXX")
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
                                                                results_list.append(results)
                                                            # print(results)
                                                            ### Based on result, only keep where deletion position matches ref
                                                            continue

                                                    elif len(ref_co) == 3:
                                                        print(ref_co)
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
                                                            results_list.append(results)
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
                                                            results_list.append(results)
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
                                                                results_list.append(results)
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
                                                                    results_list.append(filtered)  # Append filtered DataFrame to list
                                                            #print(results)
                                                            continue




                    elif change=="to" or type=="to":
                        if clean_id(id):
                            if change=="to":
                                aim_p = V_NLP_Loc_slot[5].split("(")[0]
                            else:
                                aim_p = V_NLP_Loc_slot[4].split("(")[0]
                            if aim_p != "all" and not aim_p.isdigit():
                                if 'X' in aim_p or 'Y' in aim_p :
                                    print("not precise with aim_p ot aim_p elements")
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
                                                        results_list.append(results)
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
                                                            results_list.append(results)
                                                        #print(results)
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
                                                print("Though we can not find out the precise location, we can find relevant position.", "\n", find_short_seq)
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
                                                            results_list.append(filtered)  # Append filtered DataFrame to list
                                                    #print(results)
                                                    continue
                                        else:
                                            find_short_seq = find_tcg_repeats(seq, chrom, seq_star, seq_end, short_seq, min_repeats=2)
                                            print(
                                                "Though we can not find out the precise location, we can find relevant position.",
                                                "\n", find_short_seq)
                                            continue
    else:
        chromosome = data.get("chromosome")
        # LLM JSON may carry null instead of ""; normalize once here so the
        # many ``!= ""`` guards below never run ``in`` against None.
        cDNA_HGVS_standardized_form = data.get("cDNA_HGVS_standardized_form") or ""
        Proteinvariant_HGVS_standardized_form = data.get("Proteinvariant_HGVS_standardized_form") or ""
        mDNA_HGVS_standardized_form = data.get("mDNA_HGVS_standardized_form") or ""
        gDNA_standardized_form = data.get("gDNA_standardized_form") or ""
        transcription_id = data.get("transcription_id") or ""
        results = None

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
            if results is not None:
                # Insert 'Gene Symbol' column at first position, all values set to gene_symbol
                results.insert(0, 'Gene Symbol', gene_symbol)

                # Insert 'Variant Description' column at second position, all values set to V_NLP_Loc
                results.insert(1, 'Variant Description', output_variant_description)
                results_list.append(results)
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
            if results is not None:
                # Insert 'Gene Symbol' column at first position, all values set to gene_symbol
                results.insert(0, 'Gene Symbol', gene_symbol)

                # Insert 'Variant Description' column at second position, all values set to V_NLP_Loc
                results.insert(1, 'Variant Description', output_variant_description)
                results_list.append(results)
        elif mDNA_HGVS_standardized_form != "":
            output_variant_description = mDNA_HGVS_standardized_form
            try:
                results = normalize_variant_final(genesymbol=gene_symbol,
                                                  m_DNA_input=mDNA_HGVS_standardized_form)
            except Exception as e:
                # Handle exception here, print error info
                print(f"Error calling normalize_variant_final: {e}")
            if results is not None:
                # Insert 'Gene Symbol' column at first position, all values set to gene_symbol
                results.insert(0, 'Gene Symbol', gene_symbol)

                # Insert 'Variant Description' column at second position, all values set to V_NLP_Loc
                results.insert(1, 'Variant Description', output_variant_description)
                results_list.append(results)
        elif gDNA_standardized_form != "":
            output_variant_description = gDNA_standardized_form
            try:
                if chromosome != "":
                    results = normalize_variant_final(genesymbol=gene_symbol,
                                                      g_DNA_input=gDNA_standardized_form, chromosome=chromosome)
                else:
                    results = normalize_variant_final(genesymbol=gene_symbol,
                                                      g_DNA_input=gDNA_standardized_form)
            except Exception as e:
                # Handle exception here, print error info
                print(f"Error calling normalize_variant_final: {e}")
            if results is not None:
                # Insert 'Gene Symbol' column at first position, all values set to gene_symbol
                results.insert(0, 'Gene Symbol', gene_symbol)

                # Insert 'Variant Description' column at second position, all values set to V_NLP_Loc
                results.insert(1, 'Variant Description', output_variant_description)
                results_list.append(results)

    return results_list

reader = FastaReader("../hg38_database/chromosome/")
def process_row(i, row_dict):
    """
    Process a single row from answer_list (executed in a subprocess)
    Args:
        i        : Row index
        row_dict : Dictionary form of the row
    Returns:
        pd.DataFrame: DataFrame containing all prediction results for this row (with index column added), returns empty DataFrame if no results
    """


    # gene_symbol = row_dict['genesymbol']
    # V_NLP_Loc = row_dict['variant_standard']
    # pmid = row_dict['pmid']
    #
    # input_description = row_dict["input_description"]
    #
    # # Call external function for prediction
    # results_list = []
    # results_list = run_normalize_plus(results_list, gene_symbol, V_NLP_Loc)
    #
    # if results_list:
    #     # Merge all prediction results for this row
    #     final_df = pd.concat(results_list, ignore_index=True)
    #     # Insert pmid column at the front
    #     final_df.insert(0, 'pmid', pmid)
    #     final_df['input_description'] = input_description
    #     return final_df
    # else:
    #     # No prediction results, return empty DataFrame
    #     return pd.DataFrame()

    input_description = row_dict['input_description']
    # ``index`` identifies the source text and may be shared by many
    # variants.  ``var_index`` is the unique per-variant key assigned by the
    # batch LLM stage; retain the fallback for older A.json files.
    index = row_dict.get('index')
    var_index = row_dict.get('var_index', index)

    results_list = []
    # A phrase such as "mutations between codons 136 and 811" describes the span
    # covered by a group of variants, not a single locus.  The codon branches of
    # run_normalize_plus expand a range into every codon inside it, so such a
    # range costs thousands of lookups and can never localize.  Bail out before
    # the scan instead of grinding through it.
    codon_range = wide_codon_range(row_dict)
    if codon_range:
        print(
            f"Skipping {row_dict.get('genesymbol')}|codon|{codon_range}: range spans "
            f"more than {MAX_CODON_SCAN} codons and cannot be localized"
        )
        return pd.DataFrame()
    results_list = run_normalize_plus(results_list, row_dict)

    if results_list:
        # Merge all prediction results for this row
        final_df = pd.concat(results_list, ignore_index=True)
        # Keep both source-item index and the unique variant identity in B.csv.
        final_df.insert(0, 'var_index', var_index)
        final_df.insert(1, 'index', index)
        final_df['input_description'] = input_description
        # These spans are assigned while the LLM still has the complete source
        # abstract.  Carry them into B.csv so every stage retains a direct
        # pointer back to the original mention.
        final_df['abstract_start'] = row_dict.get('abstract_start')
        final_df['abstract_end'] = row_dict.get('abstract_end')
        return final_df
    else:
        # No prediction results, return empty DataFrame
        return pd.DataFrame()


def merge_standardization_results(json_data, csv_df):
    """Attach B.csv rows to their A.json variant using ``var_index``.

    The legacy ``index`` field identifies the source text and can therefore be
    shared by several variants.  ``var_index`` is preferred whenever present;
    the fallback keeps older batch files readable.
    """
    join_column = 'var_index' if 'var_index' in csv_df.columns else 'index'
    # C.json has a stable top-level cDNA attribute for protein-HGVS and
    # VarLingua records, including variants that cannot be normalized to a
    # genomic location. The value is filled from B.csv below when a normalized
    # cDNA is found.
    def requires_cdna(obj):
        return bool(obj.get('Proteinvariant_HGVS_standardized_form')) or obj.get('type') == 'VarLingua'

    for obj in json_data:
        if requires_cdna(obj):
            obj['cDNA'] = obj.get('cDNA_HGVS_standardized_form') or ''
    if join_column not in csv_df.columns:
        return json_data

    for key_val, group in csv_df.groupby(join_column, sort=True):
        for obj in json_data:
            if obj.get(join_column) == key_val:
                rows = group.copy()
                for column in ['var_index', 'index', 'input_description', 'Ref_Seq']:
                    if column in rows.columns:
                        rows = rows.drop(columns=[column])
                rows = rows.rename(columns={
                    'Gene Symbol': 'Gene',
                    'Chromosome': 'Chr',
                    'Reference': 'Ref',
                    'Alternate': 'Alt'
                })
                std_cols = ['Gene', 'Variant Description', 'Transcript', 'Chr',
                            'Start', 'End', 'Ref', 'Alt', 'Protein', 'Strand']
                available_cols = [column for column in std_cols if column in rows.columns]
                standardized_rows = rows[available_cols].to_dict(orient='records')
                # pandas turns missing B.csv cells into float NaN, which json.dump
                # would serialize as the invalid literal ``NaN``.  Use empty strings.
                for result in standardized_rows:
                    for field, value in result.items():
                        if isinstance(value, float) and pd.isna(value):
                            result[field] = ''
                # B.csv already exposes the normalized cDNA notation as
                # ``Variant``.  C.json uses an explicit ``cDNA`` attribute
                # whenever its source A.json record is protein-HGVS or
                # VarLingua, so consumers need not infer it from a display
                # field.
                if requires_cdna(obj):
                    cdna_values = group['Variant'].tolist() if 'Variant' in group.columns else []
                    nonempty_cdna_values = [
                        value for value in cdna_values
                        if isinstance(value, str) and value.strip()
                    ]
                    if nonempty_cdna_values:
                        obj['cDNA'] = nonempty_cdna_values[0]
                    for result, cdna in zip(standardized_rows, cdna_values):
                        result['cDNA'] = cdna if isinstance(cdna, str) else ''
                obj['standardization'] = standardized_rows
                break
    return json_data


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--input_file', required=True, help='Path to input JSON file (array of objects)')
    parser.add_argument('--output_file', required=True, help='Path to output CSV file')
    parser.add_argument('--max_workers', type=int, default=24, help='Number of parallel workers (default: 24)')
    args = parser.parse_args()

    max_workers = args.max_workers

    # Read JSON file, expecting a list (each element is a dictionary)
    with open(args.input_file, 'r', encoding='utf-8') as f:
        data = json.load(f)

    if not isinstance(data, list):
        print("ERROR: Input file must contain a JSON array.")

    # A.json may come from an older LLM batch exporter and lack the unique
    # per-variant key.  Assign it from the actual JSON order (and normalize
    # any stale values) before workers create B.csv rows.
    for var_index, row in enumerate(data, start=1):
        if isinstance(row, dict):
            row['var_index'] = var_index


    # Prepare tasks: use enumeration index as first parameter (or use existing 'index' field from the row)
    # If JSON already has 'index' field, change to: tasks = [(row['index'], row) for row in data]
    tasks = [(i, row) for i, row in enumerate(data)]

    # Use process pool (set workers based on CPU cores)
    with ProcessPoolExecutor(max_workers=max_workers) as executor:
        futures = {executor.submit(process_row, i, row_dict): i
                   for i, row_dict in tasks}

        # Collect all non-empty prediction results
        all_results = []

        # Periodic save related variables
        last_save_time = time.time()
        save_interval = 3600  # 1 hour = 3600 seconds

        # tqdm progress bar
        with tqdm(total=len(futures), desc="Processing", unit="row") as pbar:
            for future in as_completed(futures):
                try:
                    df = future.result()
                    if not df.empty:
                        all_results.append(df)
                except Exception as e:
                    print(f"\nTask {futures[future]} error: {e}")
                pbar.update(1)

                # Periodic save of intermediate results
                current_time = time.time()
                if current_time - last_save_time >= save_interval:
                    if all_results:
                        # Merge all current results
                        temp_df = pd.concat(all_results, ignore_index=True)
                        temp_df.to_csv('./final_predictions.csv', index=False)
                        print(f"\n[Auto Save] Saved {len(temp_df)} prediction results to final_predictions.csv")
                    else:
                        print("\n[Auto Save] No prediction results yet, skip saving")
                    last_save_time = current_time

    # Final merge of all results and export.  Even when no variant can be
    # normalized, emit an empty B.csv and a C.json containing the clean A.json
    # objects so the three-stage contract remains intact.
    output_path = args.output_file
    os.makedirs(os.path.dirname(output_path), exist_ok=True)
    final_all = pd.concat(all_results, ignore_index=True) if all_results else pd.DataFrame()
    # Preserve the A.json order in B.csv.  var_index is the authoritative key;
    # fall back to the legacy source-item index for old inputs.
    sort_column = 'var_index' if 'var_index' in final_all.columns else 'index'
    if sort_column in final_all.columns:
        final_all = final_all.sort_values(by=sort_column).reset_index(drop=True)

    # B.csv is the user-facing normalization table.  Keep its schema stable
    # while including the source-abstract character span assigned in A.json.
    csv_columns = [
        'var_index', 'index', 'Gene Symbol', 'Variant Description',
        'Transcript', 'Chromosome', 'Start', 'End', 'Variant',
        'Reference', 'Alternate', 'Protein', 'Strand',
        'abstract_start', 'abstract_end'
    ]
    for column in csv_columns:
        if column not in final_all.columns:
            final_all[column] = ''
    csv_output = final_all[csv_columns]
    csv_output.to_csv(output_path, index=False)
    print(f"\nPrediction complete! Processed {len(data)} rows, obtained {len(final_all)} prediction results.")
    print(f"Final results saved to {output_path}")

    # === Merge CSV standardization results into JSON ===
    # Use the augmented A.json objects loaded above so var_index is present in
    # C.json even when the input file predates this identity field.
    json_data = [dict(row) for row in data]

    # Merge from the full internal frame so C.json retains Start/End and other
    # standardization fields even though those columns are intentionally not
    # exposed in B.csv.
    json_data = merge_standardization_results(json_data, final_all)

    # Save C.json separately so A.json remains the clean LLM output.
    json_output_path = output_path.replace('.csv', '_merged.json')
    with open(json_output_path, 'w', encoding='utf-8') as f:
        json.dump(json_data, f, ensure_ascii=False, indent=2)
    print(f"Merged JSON saved to {json_output_path}")
