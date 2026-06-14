from api_find_position_acid import FastaReader
import math
import pandas as pd
import re
from api_get_seq_information_cmd import get_gff, define_cdna_range, seq_to_c
from typing import List, Any, Dict, Optional, Callable
import json

def process_m_variants(
    result: List[str],
    genesymbol: str,
    # required helper functions (must be provided by caller)
    fast_find_gene_start_end_strand: Optional[Callable[[str], tuple]] = None,
    classify_m_variant: Optional[Callable[[str], Dict[str, Any]]] = None,
    correct_variant_string: Optional[Callable[[Dict[str, Any]], str]] = None,
    find_m: Optional[Callable[[Dict[str, Any], str], tuple]] = None,
    *,
    print_result: bool = False
) -> Optional[pd.DataFrame]:
    """
    Process a list of c. -> m. variants individually and return a merged DataFrame.

    Parameters
    ----------
    result:
        Input variant string list (e.g., ['c.555G>C', 'c.555G>T']).
    genesymbol:
        Gene symbol, used to locate the gene's position and strand in the reference sequence.
    fast_find_gene_start_end_strand:
        callable(genesymbol) -> (strand, gene_start, gene_end)
        Note: the original code returns (m_strand, m_start, m_end); keep consistent with implementation.
    classify_m_variant:
        callable(m_variant_string) -> dict, returns a dict containing "start_position", "end_position", etc.
    correct_variant_string:
        callable(variant_dict) -> str, generates a new variant_string based on start/end (e.g., m.3861...).
    find_m:
        callable(variant_dict, variant_string) -> (normalized_df, genesymbol)
        Returns a normalized DataFrame or None, and (possibly updated) genesymbol.
    print_result:
        If True, prints the merged DataFrame at the end of the function.

    Returns
    -------
    pd.DataFrame or None
        Merged result; returns None if no results.
    """

    # ---- Validate helpers ----
    helpers = {
        'fast_find_gene_start_end_strand': fast_find_gene_start_end_strand,
        'classify_m_variant': classify_m_variant,
        'correct_variant_string': correct_variant_string,
        'find_m': find_m,
    }
    missing = [k for k, v in helpers.items() if v is None]
    if missing:
        raise ValueError(f"Missing required helper functions: {', '.join(missing)}")

    # Result list and output container
    df_list: List[pd.DataFrame] = []
    combined_df: Optional[pd.DataFrame] = None

    # Replace c. prefix with m. (keep other content unchanged)
    mDNA_list = [s.replace('c.', 'm.') for s in result]

    # fast_find_gene_start_end_strand expects to return (strand, start, end)
    m_strand, m_start, m_end = fast_find_gene_start_end_strand(genesymbol)

    for m_variant_str in mDNA_list:
        # classify_m_variant generates initial json/dict
        m_DNA_input_json = classify_m_variant(m_variant_str).copy()

        # Ensure start/end are convertible to int
        try:
            orig_start = int(m_DNA_input_json.get("start_position", 0))
            orig_end = int(m_DNA_input_json.get("end_position", 0))
        except Exception as e:
            # Skip unparseable variants but log the issue
            # You can replace this with logging.warning(...)
            print(f"Skipping variant {m_variant_str}: cannot parse start/end ({e})")
            continue

        # Determine mapping rules based on gene position/strand in reference genome/transcript
        if m_strand == "+" or m_strand == '+':
            m_DNA_input_json["start_position"] = orig_start + int(m_start) - 1
            m_DNA_input_json["end_position"] = orig_end + int(m_start) - 1
        else:
            # Note: original code uses m_end - int(pos) + 1
            m_DNA_input_json["start_position"] = int(m_end) - orig_start + 1
            m_DNA_input_json["end_position"] = int(m_end) - orig_end + 1

        # Call correct_variant_string to generate new variant_string (m.3861...)
        try:
            m_DNA_variant = correct_variant_string(m_DNA_input_json)
        except Exception as e:
            print(f"correct_variant_string failed for {m_variant_str}: {e}")
            continue

        m_DNA_input_json["variant_string"] = m_DNA_variant



        # Finally call find_m, returns normalized DataFrame (or None) and possibly updated genesymbol
        try:
            m_DNA_normalize, genesymbol_out = find_m(m_DNA_input_json, m_DNA_variant)
        except Exception as e:
            print(f"find_m failed for {m_variant_str}: {e}")
            continue

        # Append DataFrame if it exists
        if isinstance(m_DNA_normalize, pd.DataFrame):
            if not m_DNA_normalize.empty:
                df_list.append(m_DNA_normalize)
        elif m_DNA_normalize is not None:
            # Safety: if find_m returns a structure convertible to DataFrame
            try:
                df_try = pd.DataFrame(m_DNA_normalize)
                if not df_try.empty:
                    df_list.append(df_try)
            except Exception:
                # Ignore if unconvertible
                pass

        # Update combined_df each loop (keep behavior consistent with original script)
        if df_list:
            combined_df = pd.concat(df_list, ignore_index=True)
        else:
            combined_df = pd.DataFrame()

    # Return None if final table is empty (different from original code's print behavior)
    if combined_df is None or combined_df.empty:
        if print_result:
            print("No normalization results.")
        return None

    # if print_result:
    #     print(combined_df)

    return combined_df

def fast_find_gene_start_end_strand(genesymbol):
    cff = pd.read_csv("./../hg38_database/refactored_gff_simple.txt", sep=" ")

    # Filter rows matching GeneSymbol
    match = cff[cff["GeneSymbol"] == genesymbol]

    if match.empty:
        return None  # Or raise Exception("Gene not found")

    # Return strand, start, end from the first matching row
    return match.iloc[0]["strand"], match.iloc[0]["start"], match.iloc[0]["end"]

def classify_m_variant(g_variant):
    """
    Classify an m. variant string and return a structured JSON

    Parameters:
    -----------
    g_variant : str
        m. variant string, e.g., "m.6128T>G"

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
        "repeat_unit": None,  # Added: repeat unit
        "repeat_count": None,  # Added: repeat count
        "is_range": False,
        "has_inversion": False
    }

    # Define regex patterns
    patterns = {
        # Simple substitution: m.C2086T, m.6128T>G
        "substitution": re.compile(r'm\.(\d+)([ACGT])?>?([ACGT])$'),

        # Simple single-base duplication: m.3999dup, m.3999dupA
        "duplication_single": re.compile(r'm\.(\d+)dup([ACGT]?)$'),

        # Simple deletion: m.55040074delT, m.55040074del
        "deletion_single": re.compile(r'm\.(\d+)del([ACGT]?)$'),

        # Range deletion: m.80811266_81194921del, m.1440-1469del
        "deletion_range": re.compile(r'm\.(\d+)[_-](\d+)(?:del([ACGT]+)?)?$'),

        # Range duplication (with specified sequence): m.445_446dupG, m.2590_2591dupC
        "duplication_range_with_seq": re.compile(r'm\.(\d+)[_-](\d+)dup([ACGT]+)$'),

        # Range duplication (without sequence): m.177008_177009dup
        "duplication_range": re.compile(r'm\.(\d+)[_-](\d+)dup$'),

        # Duplication with length: m.15815_22218dup6404
        "duplication_with_length": re.compile(r'm\.(\d+)[_-](\d+)dup(\d+)$'),

        # Range deletion (with hyphen): m.1440-1469del
        "deletion_range_hyphen": re.compile(r'm\.(\d+)-(\d+)(?:del([ACGT]+)?)?$'),

        # Tandem repeat (single position): m.5000AG[1], m.5000(AG)[1]
        "tandem_repeat_single": re.compile(r'm\.(\d+)(?:\(?([ACGT]+)\)?)?\[(\d+)\]$'),

        # Tandem repeat (range): m.5000_5001AG[1], m.5000_5001(AG)[1]
        "tandem_repeat_range": re.compile(r'm\.(\d+)[_-](\d+)(?:\(?([ACGT]+)\)?)?\[(\d+)\]$')
    }

    # Try matching various patterns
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

    # 2. Check range deletion with hyphen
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
            # If no base specified, length is still 1, but base needs to be obtained from reference sequence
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

    # 10. Check tandem repeat (single position)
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
        match = re.match(r'm\.(\d+)[_-](\d+)inv', variant)
        if match:
            result["start_position"] = int(match.group(1))
            result["end_position"] = int(match.group(2))
            result["is_range"] = True

    # 12. Check insertion
    if "ins" in variant.lower():
        result["variant_type"] = "insertion"
        match = re.match(r'm\.(\d+)[_-](\d+)ins([ACGT]+)', variant)
        if match:
            result["start_position"] = int(match.group(1))
            result["end_position"] = int(match.group(2))
            result["is_range"] = True
            result["alteration"] = match.group(3)

    # 13. Check delins (deletion-insertion complex variant)
    if "delins" in variant.lower():
        result["variant_type"] = "delins"
        match = re.match(r'm\.(\d+)(?:[_-](\d+))?del([ACGT]+)?ins([ACGT]+)', variant)
        if match:
            result["start_position"] = int(match.group(1))
            if match.group(2):
                result["end_position"] = int(match.group(2))
                result["is_range"] = True
            else:
                result["end_position"] = int(match.group(1))
            result["reference"] = match.group(3) if match.group(3) else None
            result["alteration"] = match.group(4)

    # If unparseable, mark as unknown
    if not result["variant_type"]:
        result["variant_type"] = "unknown"
        # Try to extract position information
        match = re.search(r'm\.(\d+)', variant)
        if match:
            result["start_position"] = int(match.group(1))
            result["end_position"] = int(match.group(1))

    return result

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

def mt_translate_codon(codon: str) -> str:
    """
    Takes three DNA bases (case-insensitive) and returns the mitochondrial amino acid three-letter abbreviation.
    Returns None if not a valid codon.
    """
    mt_codon_to_three = {
        'GCT': 'Ala', 'GCC': 'Ala', 'GCA': 'Ala', 'GCG': 'Ala',
        'CGT': 'Arg', 'CGC': 'Arg', 'CGA': 'Arg', 'CGG': 'Arg',
        'AAT': 'Asn', 'AAC': 'Asn',
        'GAT': 'Asp', 'GAC': 'Asp',
        'TGT': 'Cys', 'TGC': 'Cys',
        'GAA': 'Glu', 'GAG': 'Glu',
        'CAA': 'Gln', 'CAG': 'Gln',
        'GGT': 'Gly', 'GGC': 'Gly', 'GGA': 'Gly', 'GGG': 'Gly',
        'CAT': 'His', 'CAC': 'His',
        'ATT': 'Ile', 'ATC': 'Ile',  # ATA is not Ile in mt
        'TTA': 'Leu', 'TTG': 'Leu', 'CTT': 'Leu', 'CTC': 'Leu', 'CTA': 'Leu', 'CTG': 'Leu',
        'AAA': 'Lys', 'AAG': 'Lys',
        'ATG': 'Met', 'ATA': 'Met',  # Mitochondrial: ATA → Met
        'TTT': 'Phe', 'TTC': 'Phe',
        'CCT': 'Pro', 'CCC': 'Pro', 'CCA': 'Pro', 'CCG': 'Pro',
        'TCT': 'Ser', 'TCC': 'Ser', 'TCA': 'Ser', 'TCG': 'Ser', 'AGT': 'Ser', 'AGC': 'Ser',
        'ACT': 'Thr', 'ACC': 'Thr', 'ACA': 'Thr', 'ACG': 'Thr',
        'TGG': 'Trp', 'TGA': 'Trp',  # Mitochondrial: TGA → Trp
        'TAT': 'Tyr', 'TAC': 'Tyr',
        'GTT': 'Val', 'GTC': 'Val', 'GTA': 'Val', 'GTG': 'Val',
        'TAA': 'Ter', 'TAG': 'Ter', 'AGA': 'Ter', 'AGG': 'Ter'  # mt: AGA/AGG → Termination
    }

    codon = codon.upper()
    return mt_codon_to_three.get(codon)


def reverse_complement(seq):
    comp = {'A': 'T', 'T': 'A', 'G': 'C', 'C': 'G', 'N': 'N'}
    return ''.join(comp.get(base, base) for base in reversed(seq))

def m_gene_df_get(type, chrom, m_DNA_json, reader):
    start_position = int(m_DNA_json["start_position"])
    end_position = int(m_DNA_json["end_position"])

    read_region = pd.read_csv("./../hg38_database/MT_refactored_gff_simple.txt", sep=" ")

    # Your code's chrom may be "M" or "MT"; if you want to filter chrM, use the following
    read_mt_region = read_region[read_region["chromosome"] == "MT"]
    # Key filter condition: start <= start_position AND end >= end_position
    match_rows = read_mt_region[
        (read_mt_region["start"] <= start_position) &
        (read_mt_region["end"] >= end_position)
    ]
    genesymbol = match_rows["GeneSymbol"].iloc[0]
    strand = match_rows["strand"].iloc[0]

    amino_acid_alt = None
    protein_change = None
    if strand == "+":
        cds_number = math.ceil((start_position - int(match_rows["start"].iloc[0]) + 1) / 3)
        codon_rel_pos = (start_position - int(match_rows["start"].iloc[0]) + 1) % 3
        if codon_rel_pos == 0:
            codon_rel_pos = 3
        codon_start = int(match_rows["start"].iloc[0]) + cds_number * 3 - 3
        codon_end = int(match_rows["start"].iloc[0]) + cds_number * 3 - 1


        seq = reader.get_sequence(chrom, codon_start, codon_end)
        amino_acid_ref = mt_translate_codon(seq)

        if type == "sub":
            alt_seq = seq
            alt_num = int(codon_rel_pos - 1)
            alt_seq = alt_seq[:alt_num] + m_DNA_json["alteration"] + alt_seq[int(alt_num+1):]
            amino_acid_alt = mt_translate_codon(alt_seq)
            protein_change = "%s%s%s" % (amino_acid_ref, cds_number, amino_acid_alt)
        else:
            protein_change = "%s%sfs" % (amino_acid_ref, cds_number)
    else:
        cds_number = math.ceil((int(match_rows["end"].iloc[0] - end_position) + 1) / 3)
        codon_rel_pos = (int(match_rows["end"].iloc[0] - end_position + 1)) % 3
        if codon_rel_pos == 0:
            codon_rel_pos = 3
        codon_end = int(match_rows["end"]) - cds_number * 3 + 3
        codon_start = int(match_rows["end"]) - cds_number * 3 + 1

        seq = reader.get_sequence(chrom, codon_start, codon_end)

        amino_acid_ref = mt_translate_codon(reverse_complement(seq))

        if type == "sub":
            altseq = seq
            alt_num = int(codon_rel_pos - 1)
            altseq = altseq[:alt_num] + m_DNA_json["alteration"] + altseq[int(alt_num + 1):]
            amino_acid_alt = mt_translate_codon(reverse_complement(altseq))
            protein_change = "%s%s%s"%(amino_acid_ref, cds_number, amino_acid_alt)
        else:
            protein_change = "%s%sfs" % (amino_acid_ref, cds_number)

    return genesymbol, strand, amino_acid_ref, amino_acid_alt, protein_change

def find_m(m_variant_json, mcdna):
    """
    Find the transcript corresponding to the gene symbol and calculate the c. position for the g. variant

    Parameters:
    -----------
    m_variant_json : dict
        Dictionary containing variant information, including start_position, end_position, variant_type, reference, alteration, etc.

    Returns:
    --------
    DataFrame
        DataFrame containing transcript information
    """

    reader = FastaReader("./../hg38_database/chromosome/")
    m_position_start = int(m_variant_json['start_position'])
    m_position_end = int(m_variant_json['end_position'])
    seq_len = m_position_end - m_position_start + 1
    type = m_variant_json['variant_type']
    type_simple = None
    seq_change = None

    ref = m_variant_json['reference']
    alt = m_variant_json['alteration']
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
    elif type == "substitution":
        type_simple = "sub"
    chrom = "M"
    start_position = m_position_start
    end_position = m_position_end
    ref_seq = None
    alt_seq = None

    genesymbol, strand, amino_ref, amino_alt, protein_change = m_gene_df_get(type_simple, chrom, m_variant_json, reader)

    # Get reference and alternate sequences based on variant type
    if type_simple == "sub":
        #variant_str = f"g.{start_position}{ref}>{alt}"
        if ref != reader.get_sequence(chrom, m_position_start, m_position_end):
            return None, None

        ref_seq = ref
        alt_seq = alt

    else:
        if type_simple == "dup":
            ref_seq = reader.get_sequence(chrom, int(start_position - 1))
            alt_seq = ref_seq + reader.get_sequence(chrom, start_position, end_position)
            end_position = start_position
            start_position = start_position - 1
            #variant_str = f"g.{start_position}_{end_position}dup"
        elif type_simple == "ins":
            ref_seq = reader.get_sequence(chrom, int(start_position))
            if strand == "+":
                alt_seq = ref_seq + alt
            else:
                alt_seq = ref_seq + reverse_complement(alt)
            end_position = start_position + 1
            #variant_str = f"g.{start_position}_{end_position}ins{alt}"
        elif type_simple == "del":
            if seq_change != None:
                if strand == "+":
                    if seq_change != reader.get_sequence(chrom, start_position, end_position):
                        return None, None
                else:
                    if seq_change != reverse_complement(reader.get_sequence(chrom, start_position, end_position)):
                        return None, None
            if strand == "+":
                ref_seq = reader.get_sequence(chrom, int(start_position - 1)) + reader.get_sequence(chrom,
                                                                                                    start_position,
                                                                                                    end_position)
                alt_seq = reader.get_sequence(chrom, int(start_position - 1))
            else:
                ref_seq = reverse_complement(reader.get_sequence(chrom, int(start_position - 1)) + reader.get_sequence(chrom,
                                                                                                    start_position,
                                                                                                    end_position))
                alt_seq = reverse_complement(reader.get_sequence(chrom, int(start_position - 1)))
            #variant_str = f"g.{start_position}_{end_position}del"
        elif type_simple == "delins":
            if strand == "+":
                ref_seq = reader.get_sequence(chrom, start_position, end_position)
                alt_seq = alt
            else:
                ref_seq = reverse_complement(reader.get_sequence(chrom, start_position, end_position))
                alt_seq = reverse_complement(alt)
            #variant_str = f"g.{start_position}_{end_position}delins{alt}"
        elif type_simple == "inv":
            if strand == "+":
                ref_seq = reader.get_sequence(chrom, start_position, end_position)
                alt_seq = reverse_complement(ref_seq)
            else:
                ref_seq = reverse_complement(reader.get_sequence(chrom, start_position, end_position))
                alt_seq = reader.get_sequence(chrom, start_position, end_position)
            #variant_str = f"g.{start_position}_{end_position}inv"


        start_position, end_position, ref_seq, alt_seq = left_normalization(chrom, start_position, end_position, ref_seq, alt_seq, reader, type_simple)


    # Create result dictionary
    result_dict = {
        'Transcript': ['NC_012920.1'],
        'Chromosome': ['M'],
        'Start': [start_position],
        'End': [end_position],
        'Variant': [mcdna],
        'Reference': [ref_seq],
        'Alternate': [alt_seq],
        'Protein': [protein_change],  # Not processed yet
        'Strand': [strand]
    }

    # Create DataFrame
    df = pd.DataFrame(result_dict)
    return df, genesymbol




# genesymbol = None
# m_DNA_input = "m.3861dup"
# if m_DNA_input != None:
#     m_DNA_input_json = classify_m_variant(m_DNA_input)
#     print(find_m(m_DNA_input_json, m_DNA_input))


