import pandas as pd
import re
from api_get_seq_information_cmd import get_gff, define_cdna_range, seq_to_c

import json

from typing import Optional, Any, List, Dict, Callable, Tuple
import pandas as pd

def process_gdna_input(
    g_DNA_input_json: Optional[Dict[str, Any]],
    results_list: List[Any],
    genesymbol: Optional[str],
    chromosome: Optional[str] = None,

    # helper functions / objects (can be passed in or placed in globals)
    reader: Optional[Any] = None,  # Must have get_sequence(chrom, start[, end]) method
    get_variant_suffix: Optional[Callable[[str], str]] = None,
    parse_variant_change: Optional[Callable[[str], Dict[str, Any]]] = None,
    find_transcripts_by_genesymbol: Optional[Callable[[List[str]], pd.DataFrame]] = None,
    find_transcripts_by_region: Optional[Callable[[pd.DataFrame], pd.DataFrame]] = None,
    reverse_complement: Optional[Callable[[str], str]] = None,
    normalize_variant: Optional[Callable[..., Tuple[Any, ...]]] = None,
    final_confirm: Optional[Callable[[pd.DataFrame, str], pd.DataFrame]] = None,
) -> Optional[pd.DataFrame]:
    """
    Encapsulate gDNA JSON input into a function, returning the final DataFrame or None.

    Parameters:
      - g_DNA_input_json: dict containing keys 'start_position', 'end_position', 'variant_type', 'variant_string', etc.
      - results_list: initial results_list (if non-empty, processing is skipped and None is returned)
      - genesymbol: if provided, attempts to find transcripts by gene and produce one row per transcript
      - chromosome: when genesymbol is None, chromosome must be provided to obtain sequence

      - reader: object that must implement get_sequence(chrom, start[, end]) (consistent with original code signature)
      - get_variant_suffix: function that accepts variant_string and returns suffix (as used in original code)
      - parse_variant_change: function that parses suffix to obtain alt and other info
      - find_transcripts_by_genesymbol / find_transcripts_by_region: transcript lookup functions
      - reverse_complement: function to generate reverse complement of a sequence
      - normalize_variant: (optional) normalize ref/alt
      - final_confirm: (optional) confirm/filter the final df

    Returns:
      - pandas.DataFrame or None
    """

    # Basic check: only execute when g_DNA_input_json is not None and results_list is empty
    if g_DNA_input_json is None or results_list != []:
        print("Condition not met: g_DNA_input_json is None or results_list is not empty. No processing performed.")
        return None

    # Allow looking up helpers in globals
    required = {
        'reader': reader,
        'get_variant_suffix': get_variant_suffix,
        'parse_variant_change': parse_variant_change,
        'find_transcripts_by_genesymbol': find_transcripts_by_genesymbol,
        'find_transcripts_by_region': find_transcripts_by_region,
        'reverse_complement': reverse_complement,
    }
    for k, v in list(required.items()):
        if v is None:
            required[k] = globals().get(k)
    # Rebind
    reader = required['reader']
    get_variant_suffix = required['get_variant_suffix']
    parse_variant_change = required['parse_variant_change']
    find_transcripts_by_genesymbol = required['find_transcripts_by_genesymbol']
    find_transcripts_by_region = required['find_transcripts_by_region']
    reverse_complement = required['reverse_complement']

    # Check the most critical helpers
    missing = [name for name, f in required.items() if f is None]
    if missing:
        raise ValueError(f"Missing required helpers or reader: {missing}. Please pass as parameters or define globally.")

    # Parse variant details and obtain ref/alt from reference sequence
    ref = alt = "/"
    start_pos_g = "/"
    end_pos_g = "/"
    variant_label = g_DNA_input_json.get("variant_string", "/")
    vtype = g_DNA_input_json.get("variant_type")
    # Fault tolerance: ensure numeric positions
    try:
        start_pos_raw = g_DNA_input_json.get("start_position")
        end_pos_raw = g_DNA_input_json.get("end_position")
        # Keep original type (may be int or str)
        if start_pos_raw is not None:
            start_pos_val = int(start_pos_raw)
        else:
            start_pos_val = None
        if end_pos_raw is not None:
            end_pos_val = int(end_pos_raw)
        else:
            end_pos_val = None
    except Exception:
        start_pos_val = None
        end_pos_val = None

    # Calculate length (when both ends are available)
    length = None
    if start_pos_val is not None and end_pos_val is not None:
        length = end_pos_val - start_pos_val + 1

    # Process different variant types (based on your code snippet)
    if vtype == "substitution":
        # substitution: get single base
        start_pos_g = start_pos_val
        end_pos_g = end_pos_val
        try:
            # Original code uses single-arg get_sequence
            ref = reader.get_sequence(chromosome, start_pos_val)
        except TypeError:
            # Maybe reader.get_sequence requires (chrom, start, end)
            try:
                ref = reader.get_sequence(chromosome, start_pos_val, start_pos_val)
            except Exception:
                ref = "/"
        # alt obtained from suffix
        try:
            suffix = get_variant_suffix(variant_label)
            suffix_info = parse_variant_change(suffix)
            alt = suffix_info.get("alt", "/")
        except Exception:
            alt = "/"

    elif vtype == "deletion":
        start_pos_g = start_pos_val
        end_pos_g = end_pos_val
        try:
            # Original logic uses start-1 fragment to include the leading base
            ref = reader.get_sequence(chromosome, int(start_pos_val - 1), int(start_pos_val - 1 + length))
            alt = reader.get_sequence(chromosome, int(start_pos_val - 1))
        except Exception:
            # Fallback to directly extracting start..end
            try:
                ref = reader.get_sequence(chromosome, start_pos_val, end_pos_val)
            except Exception:
                ref = "/"
            alt = "/"

    elif vtype == "duplication":

        # Original logic: attempt to find leftmost normalized position (scroll until alt[-1] != alt[0])
        # Initialize positions (keep variable type as int)
        start_pos_g = start_pos_val - 1 if start_pos_val is not None else "/"
        end_pos_g = start_pos_val if start_pos_val is not None else "/"
        try:
            start_now = int(start_pos_val - 1)
            end_now = int(start_pos_val - 1 + (length if length is not None else 1))
            ref = reader.get_sequence(chromosome, start_now)
            alt = reader.get_sequence(chromosome, start_now, end_now)
            print("refrefrefrefref", ref)
            print("altaltaltaltalt", alt)
            # Loop until sequence no longer repeats (with safety guard against infinite loop)
            safety = 0
            while isinstance(alt, str) and len(alt) > 0 and alt[-1] == alt[0] and safety < 1000:
                start_now -= 1
                end_now -= 1
                ref = reader.get_sequence(chromosome, start_now)
                alt = reader.get_sequence(chromosome, start_now, end_now)
                if isinstance(start_pos_g, int):
                    start_pos_g -= 1
                if isinstance(end_pos_g, int):
                    end_pos_g -= 1
                safety += 1
        except Exception:
            # Fallback to directly reading surrounding small fragment
            try:
                ref = reader.get_sequence(chromosome, start_pos_val)
                alt = reader.get_sequence(chromosome, start_pos_val, end_pos_val)
            except Exception:
                ref = "/"
                alt = "/"

    elif vtype == "delins":
        start_pos_g = start_pos_val
        end_pos_g = end_pos_val
        try:
            suffix = get_variant_suffix(variant_label)
            suffix_info = parse_variant_change(suffix)
            alt = suffix_info.get("alt", "/")
        except Exception:
            alt = "/"
        try:
            ref = reader.get_sequence(chromosome, start_pos_g, end_pos_g)
        except Exception:
            ref = "/"

    elif vtype == "inversion":
        start_pos_g = start_pos_val
        end_pos_g = end_pos_val
        try:
            ref = reader.get_sequence(chromosome, start_pos_g, end_pos_g)
            alt = reverse_complement(ref)
        except Exception:
            ref = "/"
            alt = "/"

    elif vtype == "tandem_repeat":
        start_pos_g = start_pos_val
        repeat_len = len(g_DNA_input_json["repeat_unit"])
        repeat_count = g_DNA_input_json["repeat_count"]
        ref_repeat_count = 0
        temp_start = start_pos_val
        while True:
            seq_repeat_ref = reader.get_sequence(chromosome, temp_start, temp_start+repeat_len-1)
            if seq_repeat_ref == g_DNA_input_json["repeat_unit"]:
                ref_repeat_count += 1
                temp_start = temp_start + repeat_len
            else:
                break

        if repeat_count > ref_repeat_count:
            start_pos_g = start_pos_g - 1
            alt = reader.get_sequence(chromosome, start_pos_g, start_pos_g + (repeat_count-ref_repeat_count)*repeat_len)
            end_pos_g = start_pos_g
            while(alt[-1]==alt[0]):
                start_pos_g = start_pos_g - 1
                end_pos_g = start_pos_g + 1
                alt = reader.get_sequence(chromosome, start_pos_g, start_pos_g + (repeat_count-ref_repeat_count)*repeat_len)
            ref = alt[0]
        else:
            ref = reader.get_sequence(chromosome, start_pos_g-1,
                                      start_pos_g + (ref_repeat_count - repeat_count) * repeat_len - 1)
            while(ref[-1]==ref[0]):
                start_pos_g = start_pos_g - 1
                ref = reader.get_sequence(chromosome, start_pos_g - 1,
                                          start_pos_g + (ref_repeat_count - repeat_count) * repeat_len - 1)
            end_pos_g = start_pos_g - 1 + (ref_repeat_count - repeat_count) * repeat_len
            alt = ref[0]
    else:
        # Unknown type, fill in variant label as best as possible
        start_pos_g = start_pos_val if start_pos_val is not None else "/"
        end_pos_g = end_pos_val if end_pos_val is not None else "/"
        ref = "/"
        alt = "/"
        variant_label = g_DNA_input_json.get("variant_string", "/")

    # Normalization (optional): if normalize_variant function is provided, further normalize ref/alt/start/end here
    if normalize_variant is not None and callable(normalize_variant):
        try:
            # Assume normalize_variant returns (chrom, start, end, ref, alt)
            chrom_norm, start_norm, end_norm, ref_norm, alt_norm = normalize_variant(
                chromosome, start_pos_g, end_pos_g, ref, alt
            )
            chromosome = chrom_norm or chromosome
            start_pos_g = start_norm or start_pos_g
            end_pos_g = end_norm or end_pos_g
            ref = ref_norm or ref
            alt = alt_norm or alt
        except Exception:
            # Ignore if normalization fails
            pass

    # Generate result rows: if genesymbol is provided, try to generate one row per matching transcript
    rows = []

    # Prepare base fields
    base_row = {
        "Transcript": "/",
        "Chromosome": chromosome if chromosome is not None else "/",
        "Start": start_pos_g if start_pos_g is not None else "/",
        "End": end_pos_g if end_pos_g is not None else "/",
        "Variant": variant_label if variant_label is not None else "/",
        "Reference": ref if ref is not None else "/",
        "Alternate": alt if alt is not None else "/",
        "Protein": "/",
        "Ref_Seq": "/",
        "Strand": "/"
    }

    # If genesymbol is provided, try to find transcripts (prefer find_transcripts_by_genesymbol,
    # if no results or no genesymbol, try region-based lookup)
    transcript_df = None
    if genesymbol:
        try:
            transcript_df = find_transcripts_by_genesymbol([genesymbol])
        except Exception:
            transcript_df = None

    # If no transcript found by gene name, but region info and find_transcripts_by_region are available
    if (transcript_df is None or getattr(transcript_df, "empty", True)) and find_transcripts_by_region is not None:
        # Build minimal region dataframe (if function expects different structure, caller should provide appropriate helper)
        try:
            region_row = pd.DataFrame([{
                "chromosome": chromosome,
                "start": start_pos_g,
                "end": end_pos_g,
                "strand": "/"
            }])
            transcript_df = find_transcripts_by_region(region_row)
        except Exception:
            transcript_df = None

    # If transcript_df is found, generate one output row per row (using common column names)
    if transcript_df is not None and not getattr(transcript_df, "empty", True):
        # Select column names for display (fault-tolerant)
        for _, trow in transcript_df.iterrows():
            out = base_row.copy()
            # Common transcript column names: transcript_id, transcript, Transcript
            if 'transcript_id' in transcript_df.columns:
                out['Transcript'] = trow.get('transcript_id', out['Transcript']) or out['Transcript']
            elif 'transcript' in transcript_df.columns:
                out['Transcript'] = trow.get('transcript', out['Transcript']) or out['Transcript']
            elif 'Transcript' in transcript_df.columns:
                out['Transcript'] = trow.get('Transcript', out['Transcript']) or out['Transcript']
            # strand
            if 'strand' in transcript_df.columns:
                out['Strand'] = trow.get('strand', out['Strand']) or out['Strand']
            # chromosome/start/end override
            if 'chromosome' in transcript_df.columns and trow.get('chromosome') is not None:
                out['Chromosome'] = trow.get('chromosome')
            if 'start' in transcript_df.columns and trow.get('start') is not None:
                out['Start'] = trow.get('start')
            if 'end' in transcript_df.columns and trow.get('end') is not None:
                out['End'] = trow.get('end')
            # Map Ref_Seq / protein info if transcript_df provides them
            if 'refseq' in transcript_df.columns:
                out['Ref_Seq'] = trow.get('refseq', out['Ref_Seq'])
            if 'protein' in transcript_df.columns:
                out['Protein'] = trow.get('protein', out['Protein'])
            rows.append(out)
    else:
        # No transcript found, return single-row genomic mapping (Transcript uses '/')
        rows.append(base_row)

    # Build DataFrame
    df = pd.DataFrame(rows, columns=["Transcript", "Chromosome", "Start", "End", "Variant",
                                     "Reference", "Alternate", "Protein", "Ref_Seq", "Strand"])

    # Final confirmation/filtering (optional)
    if final_confirm is not None and callable(final_confirm):
        try:
            df = final_confirm(df, genesymbol)
        except Exception:
            # Ignore if final_confirm fails
            pass

    # Cleanup: replace None or NaN with '/'
    df = df.fillna("/")
    # Keep all non-str fields (e.g., int) as-is, but convert None to '/'
    df = df.replace({None: "/"})

    # # Output info and return
    # if not df.empty:
    #     print("Generated gDNA result table:")
    #     print(df.to_string(index=False))
    # else:
    #     print("Final data is empty.")

    return df

def classify_g_variant(g_variant):
    """
    Classify a g. variant string and return structured JSON

    Parameters:
    -----------
    g_variant : str
        g. variant string, e.g., "g.6128T>G" or "g.11089310AG[1]"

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
        "insertion_length": None,
        "is_range": False,
        "has_inversion": False,
        # tandem repeat fields
        "is_tandem_repeat": False,
        "repeat_unit": None,
        "repeat_count": None
    }

    if not g_variant or not isinstance(g_variant, str):
        result["variant_type"] = "unknown"
        return result

    # Strip leading/trailing whitespace
    variant = g_variant.strip()

    # Define regex patterns (case-insensitive)
    patterns = {
        # substitution: g.6128T>G or g.2086C>T
        "substitution": re.compile(r'^g\.(\d+)([ACGT])?>?([ACGT])$', re.IGNORECASE),

        # deletion single: g.55040074delT or g.80811266del
        "deletion_single": re.compile(r'^g\.(\d+)del([ACGT]+)?$', re.IGNORECASE),

        # deletion range: g.80811266_81194921del or g.1440-1469del
        "deletion_range": re.compile(r'^g\.(\d+)[_-](\d+)del([ACGT]+)?$', re.IGNORECASE),

        # duplication with explicit seq: g.445_446dupG or g.2590_2591dupC
        "duplication_single": re.compile(r'^g\.(\d+)[_-](\d+)dup([ACGT]+)$', re.IGNORECASE),

        # duplication range without seq: g.177008_177009dup
        "duplication_range": re.compile(r'^g\.(\d+)[_-](\d+)dup$', re.IGNORECASE),

        # duplication with length: g.15815_22218dup6404
        "duplication_with_length": re.compile(r'^g\.(\d+)[_-](\d+)dup(\d+)$', re.IGNORECASE),

        # deletion with hyphen: g.1440-1469del  (redundant to support both notations)
        "deletion_range_hyphen": re.compile(r'^g\.(\d+)-(\d+)del([ACGT]+)?$', re.IGNORECASE),

        # insertion: g.80811266_80811267insGGT or g.80811266insT (single-pos ins handled below)
        "insertion_range": re.compile(r'^g\.(\d+)[_-](\d+)ins([ACGT]+)$', re.IGNORECASE),
        "insertion_single": re.compile(r'^g\.(\d+)ins([ACGT]+)$', re.IGNORECASE),

        # delins: g.80811266delinsT, g.80811266_81194921delinsGGT
        "delins": re.compile(r'^g\.(\d+)(?:[_-](\d+))?del([ACGT]+)?ins([ACGT]+)$', re.IGNORECASE),

        # inversion: g.80811266_81194921inv or g.1000_2000inv
        "inversion": re.compile(r'^g\.(\d+)[_-](\d+)inv$', re.IGNORECASE),

        # tandem repeat: g.11089310AG[1], g.40346474CCCCG[3]
        # Capture: start position, (optional) end, repeat unit (one or more bases), repeat count in brackets
        "tandem_repeat": re.compile(r'^g\.(\d+)(?:[_-](\d+))?([ACGTN]+)\[(\d+)\]$', re.IGNORECASE)
    }

    # 1. substitution
    m = patterns["substitution"].match(variant)
    if m:
        result["variant_type"] = "substitution"
        result["start_position"] = int(m.group(1))
        result["end_position"] = int(m.group(1))
        result["reference"] = m.group(2).upper() if m.group(2) else None
        result["alteration"] = m.group(3).upper()
        return result

    # 2. tandem repeat (priority over other bracket-based parsing)
    m = patterns["tandem_repeat"].match(variant)
    if m:
        result["variant_type"] = "tandem_repeat"
        result["is_tandem_repeat"] = True
        result["start_position"] = int(m.group(1))
        if m.group(2):
            result["end_position"] = int(m.group(2))
            result["is_range"] = True
        else:
            result["end_position"] = int(m.group(1))
        result["repeat_unit"] = m.group(3).upper()
        result["repeat_count"] = int(m.group(4))
        return result

    # 3. deletion range (hyphen or underscore)
    m = patterns["deletion_range"].match(variant) or patterns["deletion_range_hyphen"].match(variant)
    if m:
        result["variant_type"] = "deletion"
        result["start_position"] = int(m.group(1))
        result["end_position"] = int(m.group(2))
        result["is_range"] = True
        result["reference"] = m.group(3).upper() if m.group(3) else None
        result["deletion_length"] = result["end_position"] - result["start_position"] + 1
        return result

    # 4. deletion single
    m = patterns["deletion_single"].match(variant)
    if m:
        result["variant_type"] = "deletion"
        result["start_position"] = int(m.group(1))
        result["end_position"] = int(m.group(1))
        result["reference"] = m.group(2).upper() if m.group(2) else None
        result["deletion_length"] = len(m.group(2)) if m.group(2) else 1
        return result

    # 5. duplication with explicit seq
    m = patterns["duplication_single"].match(variant)
    if m:
        result["variant_type"] = "duplication"
        result["start_position"] = int(m.group(1))
        result["end_position"] = int(m.group(2))
        result["is_range"] = True
        result["alteration"] = m.group(3).upper()
        result["duplication_length"] = len(m.group(3))
        return result

    # 6. duplication with length
    m = patterns["duplication_with_length"].match(variant)
    if m:
        result["variant_type"] = "duplication"
        result["start_position"] = int(m.group(1))
        result["end_position"] = int(m.group(2))
        result["is_range"] = True
        result["duplication_length"] = int(m.group(3))
        return result

    # 7. duplication range without seq
    m = patterns["duplication_range"].match(variant)
    if m:
        result["variant_type"] = "duplication"
        result["start_position"] = int(m.group(1))
        result["end_position"] = int(m.group(2))
        result["is_range"] = True
        result["duplication_length"] = result["end_position"] - result["start_position"] + 1
        return result

    # 8. inversion
    m = patterns["inversion"].match(variant)
    if m:
        result["variant_type"] = "inversion"
        result["has_inversion"] = True
        result["start_position"] = int(m.group(1))
        result["end_position"] = int(m.group(2))
        result["is_range"] = True
        return result

    # 9. insertion (range)
    m = patterns["insertion_range"].match(variant)
    if m:
        result["variant_type"] = "insertion"
        result["start_position"] = int(m.group(1))
        result["end_position"] = int(m.group(2))
        result["is_range"] = True
        result["alteration"] = m.group(3).upper()
        result["insertion_length"] = len(m.group(3))
        return result

    # 10. insertion (single-pos)
    m = patterns["insertion_single"].match(variant)
    if m:
        result["variant_type"] = "insertion"
        result["start_position"] = int(m.group(1))
        result["end_position"] = int(m.group(1))
        result["alteration"] = m.group(2).upper()
        result["insertion_length"] = len(m.group(2))
        return result

    # 11. delins
    m = patterns["delins"].match(variant)
    if m:
        result["variant_type"] = "delins"
        result["start_position"] = int(m.group(1))
        if m.group(2):
            result["end_position"] = int(m.group(2))
            result["is_range"] = True
        else:
            result["end_position"] = int(m.group(1))
        result["reference"] = m.group(3).upper() if m.group(3) else None
        result["alteration"] = m.group(4).upper()
        return result

    # Unparseable case: attempt to extract position and mark as unknown
    result["variant_type"] = "unknown"
    m = re.search(r'g\.(\d+)', variant, re.IGNORECASE)
    if m:
        result["start_position"] = int(m.group(1))
        result["end_position"] = int(m.group(1))
    return result

def find_gene_region(genesymbol):
    read_gene = pd.read_csv("./extracted_genes.tsv", sep="\t")
    gene_info = read_gene[read_gene["GeneSymbol"]==genesymbol]
    start_gene = gene_info["start"]
    end_gene = gene_info["end"]
    return start_gene.iloc[0], end_gene.iloc[0]


def reverse_complement(seq):
    comp = {'A': 'T', 'T': 'A', 'G': 'C', 'C': 'G', 'N': 'N'}
    return ''.join(comp.get(base, base) for base in reversed(seq))

def find_g(genesymbol, g_variant_json):
    """
    Find transcripts matching the gene symbol and calculate the c. position for the g. variant

    Parameters:
    -----------
    gene_symbol : str
        Gene symbol, e.g., "PROC"
    g_variant : str
        g. variant string, e.g., "g.6128T>G"

    Returns:
    --------
    list
        List of dicts containing each qualifying transcript and its c. position
    """
    # Extract position numbers from the g. variant
    cff = pd.read_csv("./../hg38_database/refactored_gff_simple.txt", sep=" ")
    mrna_relative_pos_end = None
    result_end = None
    g_position_start = int(g_variant_json['start_position'])
    g_position_end = int(g_variant_json['end_position'])
    seq_len = g_position_end - g_position_start + 1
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
    # Filter rows matching the gene symbol
    gene_data = cff[cff["GeneSymbol"] == genesymbol]
    if gene_data.empty:
        print(f"Gene symbol {genesymbol} not found")
        return []

    results = []

    gff_inform = get_gff(genesymbol)
    gff_with_cdna_range = define_cdna_range(gff_inform)
    #print(gff_with_cdna_range["TranscriptID"])
    # Group by transcript ID
    result_list = []

    gene_start, end_end = find_gene_region(genesymbol)
    gene_length = end_end - gene_start + 1
    print(gene_start, end_end)
    for transcript_id, group in gene_data.groupby("transcript_id"):
        # Get mRNA row
        mrna_row = group[group["region"] == "mRNA"]
        if mrna_row.empty:
            continue

        # Get basic transcript info
        strand = mrna_row["strand"].iloc[0]
        # Check if transcript length is greater than g position
        if gene_length < g_position_start:
            print(f"Transcript {transcript_id} length ({gene_length}) is less than g.{g_position_start}, skipping")
            continue

        # Calculate relative position on mRNA (starting from transcript start)
        if strand == "+":
            # Positive strand: forward calculation

            ref_get = ref
            alt_get = alt
            seq_change_get = seq_change
            mrna_relative_pos_start = gene_start + g_position_start - 1
            if seq_len > 1:
                mrna_relative_pos_end = mrna_relative_pos_start + seq_len - 1
        else:
            # Negative strand: reverse calculation from mRNA end
            if ref != None and alt != None:
                ref_get = reverse_complement(ref)
                alt_get = reverse_complement(alt)
            if seq_change != None:
                seq_change_get = reverse_complement(seq_change)
            mrna_relative_pos_start = end_end - g_position_start + 1
            if seq_len > 1:
                mrna_relative_pos_end = mrna_relative_pos_start - seq_len + 1

        chr_position_start = f"{mrna_row['chromosome'].iloc[0]}:{mrna_relative_pos_start}"
        result_start = seq_to_c(gff_with_cdna_range[gff_with_cdna_range["TranscriptID"]==transcript_id].iloc[0], genesymbol, chr_position_start)
        if seq_len > 1:
            chr_position_end = f"{mrna_row['chromosome'].iloc[0]}:{mrna_relative_pos_end}"
            result_end = seq_to_c(gff_with_cdna_range[gff_with_cdna_range["TranscriptID"] == transcript_id].iloc[0],
                                    genesymbol, chr_position_end)
        if result_start != None:
            if type == "substitution":
                result_list.append([result_start[0][0], result_start[0][1], "%s%s>%s"%(result_start[0][2], ref_get, alt_get)])

            else:
                if seq_change == None:
                    if result_end != None:
                        result_list.append([result_start[0][0], result_start[0][1], "%s_%s%s" % (
                            result_start[0][2], result_end[0][2].split(".")[1], type_simple)])
                    else:
                        result_list.append([result_start[0][0], result_start[0][1], "%s%s" % (
                            result_start[0][2], type_simple)])
                else:
                    if result_end != None:
                        result_list.append([result_start[0][0], result_start[0][1], "%s_%s%s%s" % (
                            result_start[0][2], result_end[0][2].split(".")[1], type_simple, seq_change_get)])
                    else:
                        result_list.append([result_start[0][0], result_start[0][1], "%s%s%s" % (
                            result_start[0][2], type_simple, seq_change_get)])


    return result_list


# def gf():
#     # Read GFF file
#     cff = pd.read_csv("./refactored_gff_simple.txt", sep=" ")
#     print("GFF file content:")
#     print(cff.head())
#
#     # Test function
#     # Test different variant position types
#     input_data = [
#         ["LAMP2", "g.15815_15816delinsA"],  # May be in CDS
#     ]
#
#     for gene_symbol, g_variant in input_data:
#         print(f"\nProcessing gene: {gene_symbol}, variant: {g_variant}")
#         #results = find_g(gene_symbol, g_variant)
#         g_variant_json = classify_g_variant(g_variant)
#         print(g_variant_json)
#         results = find_g(gene_symbol, g_variant_json)
#         print(results)