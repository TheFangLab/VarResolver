from api_find_position_acid import FastaReader

import pandas as pd
import re
from api_get_seq_information_cmd import get_gff, define_cdna_range, seq_to_c

import json


def classify_m_variant(g_variant):
    """
    Classify g. variant string and return structured JSON

    Parameters:
    -----------
    g_variant : str
        g. variant string, e.g. "g.6128T>G"

    Returns:
    --------
    dict
        Structured variant information
    """
    # Initialize result dictionary
    result = {
        "variant_string": g_variant,
        "variant_type": None,
        "start_position": None,
        "end_position": None,
        "reference": None,
        "alteration": None,
        "duplication_length": None,
        "deletion_length": None,
        "repeat_unit": None,  # New: repeat unit
        "repeat_count": None,  # New: repeat count
        "is_range": False,
        "has_inversion": False
    }

    # Define regex patterns
    patterns = {
        # Simple substitution: g.C2086T, g.6128T>G
        "substitution": re.compile(r'g\.(\d+)([ACGT])?>?([ACGT])$'),

        # Simple single-base duplication: g.3999dup, g.3999dupA
        "duplication_single": re.compile(r'g\.(\d+)dup([ACGT]?)$'),

        # Simple deletion: g.55040074delT, g.55040074del
        "deletion_single": re.compile(r'g\.(\d+)del([ACGT]?)$'),

        # Range deletion: g.80811266_81194921del, g.1440-1469del
        "deletion_range": re.compile(r'g\.(\d+)[_-](\d+)(?:del([ACGT]+)?)?$'),

        # Range duplication (with specified sequence): g.445_446dupG, g.2590_2591dupC
        "duplication_range_with_seq": re.compile(r'g\.(\d+)[_-](\d+)dup([ACGT]+)$'),

        # Range duplication (without sequence): g.177008_177009dup
        "duplication_range": re.compile(r'g\.(\d+)[_-](\d+)dup$'),

        # Duplication with length: g.15815_22218dup6404
        "duplication_with_length": re.compile(r'g\.(\d+)[_-](\d+)dup(\d+)$'),

        # Range deletion (with intron marker): g.1440-1469del
        "deletion_range_hyphen": re.compile(r'g\.(\d+)-(\d+)(?:del([ACGT]+)?)?$'),

        # Tandem repeat (single point): g.5000AG[1], g.5000(AG)[1]
        "tandem_repeat_single": re.compile(r'g\.(\d+)(?:\(?([ACGT]+)\)?)?\[(\d+)\]$'),

        # Tandem repeat (range): g.5000_5001AG[1], g.5000_5001(AG)[1]
        "tandem_repeat_range": re.compile(r'g\.(\d+)[_-](\d+)(?:\(?([ACGT]+)\)?)?\[(\d+)\]$')
    }

    # Try to match various patterns
    variant = g_variant.strip()

    # 1. Check substitution
    match = patterns["substitution"].match(variant)
    if match:
        result["variant_type"] = "substitution"
        result["start_position"] = int(match.group(1))
        result["end_position"] = int(match.group(1))
        result["reference"] = match.group(2) if match.group(2) else None
        result["alteration"] = match.group(3)
        return result

    # 2. Check range deletion with intron marker (hyphen)
    match = patterns["deletion_range_hyphen"].match(variant)
    if match:
        result["variant_type"] = "deletion"
        result["start_position"] = int(match.group(1))
        result["end_position"] = int(match.group(2))
        result["is_range"] = True
        result["reference"] = match.group(3) if match.group(3) else None
        # Calculate deletion length
        result["deletion_length"] = result["end_position"] - result["start_position"] + 1
        return result

    # 3. Check simple deletion
    match = patterns["deletion_single"].match(variant)
    if match:
        result["variant_type"] = "deletion"
        result["start_position"] = int(match.group(1))
        result["end_position"] = int(match.group(1))
        result["reference"] = match.group(2) if match.group(2) else None
        result["deletion_length"] = 1 if not match.group(2) else len(match.group(2))
        return result

    # 4. Check simple single-base duplication
    match = patterns["duplication_single"].match(variant)
    if match:
        result["variant_type"] = "duplication"
        result["start_position"] = int(match.group(1))
        result["end_position"] = int(match.group(1))
        if match.group(2):  # If duplicated base is specified
            result["alteration"] = match.group(2)
            result["duplication_length"] = 1
        else:
            # If no base is specified, length is still 1, but base needs to be obtained from reference
            result["duplication_length"] = 1
        return result

    # 5. Check range duplication with sequence
    match = patterns["duplication_range_with_seq"].match(variant)
    if match:
        result["variant_type"] = "duplication"
        result["start_position"] = int(match.group(1))
        result["end_position"] = int(match.group(2))
        result["is_range"] = True
        result["alteration"] = match.group(3)
        result["duplication_length"] = len(match.group(3))
        return result

    # 6. Check duplication with length
    match = patterns["duplication_with_length"].match(variant)
    if match:
        result["variant_type"] = "duplication"
        result["start_position"] = int(match.group(1))
        result["end_position"] = int(match.group(2))
        result["is_range"] = True
        result["duplication_length"] = int(match.group(3))
        return result

    # 7. Check range duplication
    match = patterns["duplication_range"].match(variant)
    if match:
        result["variant_type"] = "duplication"
        result["start_position"] = int(match.group(1))
        result["end_position"] = int(match.group(2))
        result["is_range"] = True
        # Calculate duplication length
        result["duplication_length"] = result["end_position"] - result["start_position"] + 1
        return result

    # 8. Check range deletion (with underscore)
    match = patterns["deletion_range"].match(variant)
    if match:
        result["variant_type"] = "deletion"
        result["start_position"] = int(match.group(1))
        result["end_position"] = int(match.group(2))
        result["is_range"] = True
        result["reference"] = match.group(3) if match.group(3) else None
        # Calculate deletion length
        result["deletion_length"] = result["end_position"] - result["start_position"] + 1
        return result

    # 9. Check tandem repeat (range)
    match = patterns["tandem_repeat_range"].match(variant)
    if match:
        result["variant_type"] = "tandem_repeat"
        result["start_position"] = int(match.group(1))
        result["end_position"] = int(match.group(2))
        result["is_range"] = True
        result["repeat_unit"] = match.group(3) if match.group(3) else None
        result["repeat_count"] = int(match.group(4))
        return result

    # 10. Check tandem repeat (single point)
    match = patterns["tandem_repeat_single"].match(variant)
    if match:
        result["variant_type"] = "tandem_repeat"
        result["start_position"] = int(match.group(1))
        result["end_position"] = int(match.group(1))
        result["repeat_unit"] = match.group(2) if match.group(2) else None
        result["repeat_count"] = int(match.group(3))
        return result

    # 11. Check inversion
    if "inv" in variant.lower():
        result["variant_type"] = "inversion"
        result["has_inversion"] = True
        match = re.match(r'g\.(\d+)[_-](\d+)inv', variant)
        if match:
            result["start_position"] = int(match.group(1))
            result["end_position"] = int(match.group(2))
            result["is_range"] = True

    # 12. Check insertion
    if "ins" in variant.lower():
        result["variant_type"] = "insertion"
        match = re.match(r'g\.(\d+)[_-](\d+)ins([ACGT]+)', variant)
        if match:
            result["start_position"] = int(match.group(1))
            result["end_position"] = int(match.group(2))
            result["is_range"] = True
            result["alteration"] = match.group(3)

    # 13. Check delins (deletion-insertion complex variant)
    if "delins" in variant.lower():
        result["variant_type"] = "delins"
        match = re.match(r'g\.(\d+)(?:[_-](\d+))?del([ACGT]+)?ins([ACGT]+)', variant)
        if match:
            result["start_position"] = int(match.group(1))
            if match.group(2):
                result["end_position"] = int(match.group(2))
                result["is_range"] = True
            else:
                result["end_position"] = int(match.group(1))
            result["reference"] = match.group(3) if match.group(3) else None
            result["alteration"] = match.group(4)

    # If cannot parse, mark as unknown
    if not result["variant_type"]:
        result["variant_type"] = "unknown"
        # Try to extract position information
        match = re.search(r'g\.(\d+)', variant)
        if match:
            result["start_position"] = int(match.group(1))
            result["end_position"] = int(match.group(1))

    return result


def chr_to_refseq(chrom):
    mapping = {
        "1":  "NC_000001.11",
        "2":  "NC_000002.12",
        "3":  "NC_000003.12",
        "4":  "NC_000004.12",
        "5":  "NC_000005.10",
        "6":  "NC_000006.12",
        "7":  "NC_000007.14",
        "8":  "NC_000008.11",
        "9":  "NC_000009.12",
        "10": "NC_000010.11",
        "11": "NC_000011.10",
        "12": "NC_000012.12",
        "13": "NC_000013.11",
        "14": "NC_000014.9",
        "15": "NC_000015.10",
        "16": "NC_000016.10",
        "17": "NC_000017.11",
        "18": "NC_000018.10",
        "19": "NC_000019.10",
        "20": "NC_000020.11",
        "21": "NC_000021.9",
        "22": "NC_000022.11",
        "X":  "NC_000023.11",
        "Y":  "NC_000024.10",
        "MT": "NC_012920.1"
    }

    chrom = str(chrom).upper()
    return mapping.get(chrom, None)

def left_normalization(chrom, start, end, ref, alt, reader, type):
    # if alt[-1] != alt[0]:
    #     return start, end, ref, alt
    # else:
    #     if type != "del":
    length = len(alt)
    while(reader.get_sequence(chrom, int(start-1), int(start+length-1))[0] == reader.get_sequence(chrom, int(start-1), int(start+length-1))[-1]):

        start = start - 1
        end = end - 1
        length = len(alt)
        if type != "del":
            alt = reader.get_sequence(chrom, start, int(start+length-1))
            ref = reader.get_sequence(chrom, start)

        else:
            alt = reader.get_sequence(chrom, int(start-1), int(start+length-1))
            ref = reader.get_sequence(chrom, start-1)

    return start, end, ref, alt


def fast_find_gene(genesymbol):
    cff = pd.read_csv("./../hg38_database/refactored_gff_simple.txt", sep=" ")

    # Filter rows matching GeneSymbol
    match = cff[cff["GeneSymbol"] == genesymbol]

    if match.empty:
        return None  # or raise Exception("Gene not found")

    # Return the chromosome column of the first row
    return match.iloc[0]["chromosome"]


def find_g_nc(chrom, g_variant_json, gcdna):
    """
    Find transcripts corresponding to gene symbol and calculate c. position from g. variant

    Parameters:
    -----------
    m_variant_json : dict
        Dictionary containing variant info: start_position, end_position, variant_type, reference, alteration, etc.

    Returns:
    --------
    DataFrame
        DataFrame containing transcript information
    """
    reader = FastaReader("./../hg38_database/chromosome/")
    m_position_start = int(g_variant_json['start_position'])
    m_position_end = int(g_variant_json['end_position'])
    seq_len = m_position_end - m_position_start + 1
    type = g_variant_json['variant_type']
    type_simple = None
    seq_change = None

    ref = g_variant_json['reference']
    alt = g_variant_json['alteration']
    if type == "deletion":
        type_simple = "del"
        seq_change = ref
    elif type == "duplication":
        type_simple = "dup"
        seq_change = ref
    elif type == "insertion":
        type_simple = "ins"
        seq_change = alt
    elif type == "delins":
        type_simple = type
        seq_change = alt
    elif type == "inversion":
        type_simple = "inv"

    start_position = m_position_start
    end_position = m_position_end
    ref_seq = None
    alt_seq = None
    # Get reference and alternate sequences based on variant type
    if type == "substitution":
        ref_seq = ref
        alt_seq = alt
        variant_str = f"g.{start_position}{ref}>{alt}"
    else:
        if seq_change is None:
            if type_simple == "dup":
                ref_seq = reader.get_sequence(chrom, int(start_position - 1))
                alt_seq = ref_seq + reader.get_sequence(chrom, start_position, end_position)
                end_position = start_position
                start_position = start_position - 1
                variant_str = f"g.{start_position}_{end_position}dup"
            elif type_simple == "ins":
                ref_seq = reader.get_sequence(chrom, int(start_position))
                alt_seq = ref_seq + alt
                end_position = start_position + 1
                variant_str = f"g.{start_position}_{end_position}ins{alt}"
            elif type_simple == "del":
                ref_seq = reader.get_sequence(chrom, int(start_position - 1)) + reader.get_sequence(chrom,
                                                                                                    start_position,
                                                                                                    end_position)
                alt_seq = reader.get_sequence(chrom, int(start_position - 1))
                variant_str = f"g.{start_position}_{end_position}del"
            elif type_simple == "delins":
                ref_seq = reader.get_sequence(chrom, start_position, end_position)
                alt_seq = alt
                variant_str = f"g.{start_position}_{end_position}delins{alt}"
            elif type_simple == "inv":
                ref_seq = reader.get_sequence(chrom, start_position, end_position)
                alt_seq = ref_seq[::-1]
                variant_str = f"g.{start_position}_{end_position}inv"

        start_position, end_position, ref_seq, alt_seq = left_normalization(chrom, start_position, end_position, ref_seq, alt_seq, reader, type_simple)

    # Create result dictionary
    result_dict = {
        'Transcript': [chr_to_refseq(str(chrom))],
        'Chromosome': [chrom],
        'Start': [start_position],
        'End': [end_position],
        'Variant': [gcdna],
        'Reference': [ref_seq],
        'Alternate': [alt_seq],
        'Protein': [''],  # Not processed yet
        'Strand': ['+']
    }

    # Create DataFrame
    df = pd.DataFrame(result_dict)
    return df.to_string(index=False)


genesymbol = "TUBA8"
chromosome = fast_find_gene(genesymbol)
print(chromosome)
g_DNA_input = "g.18140070C>T"
g_DNA_input_json = classify_m_variant(g_DNA_input)
print(g_DNA_input_json)
print(find_g_nc(chromosome, g_DNA_input_json, g_DNA_input))
