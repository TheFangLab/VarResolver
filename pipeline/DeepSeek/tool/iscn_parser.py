import re
import os
import pandas as pd
from typing import Union, List

# =====================================================================
# 1. Pre-compile regular expressions (module level for better performance)
# =====================================================================
# Match del, dup, ins
RE_CNV = re.compile(r'(del|dup|ins)\((\d+|X|Y)\)\(([pq]\d+(?:\.\d+)?)\)', re.IGNORECASE)
# Match inv
RE_INV = re.compile(r'inv\((\d+|X|Y)\)\(([pq]\d+(?:\.\d+)?)([pq]\d+(?:\.\d+)?)\)', re.IGNORECASE)
# Match t and der(...)t
RE_T = re.compile(r'(?:der\(\d+\))?t\((\d+|X|Y);(\d+|X|Y)\)\(([pq]\d+(?:\.\d+)?);([pq]\d+(?:\.\d+)?)\)', re.IGNORECASE)

# =====================================================================
# 2. Core private variables and internal helper functions (internal use only)
# =====================================================================
# Global cache: Ensure cytoBand.txt is loaded only once across multiple calls
_CYTOBAND_DB = None


def _load_cytoband_db(filepath: str) -> dict:
    """Internal function: Load and cache the cytoBand dictionary"""
    global _CYTOBAND_DB
    if _CYTOBAND_DB is not None:
        return _CYTOBAND_DB

    db = {}
    if not os.path.exists(filepath):
        raise FileNotFoundError(f"Reference file not found: {filepath}. Please ensure the file path is correct.")

    with open(filepath, 'r', encoding='utf-8') as f:
        for line in f:
            parts = line.strip().split()
            if len(parts) >= 4:
                chrom = parts[0].replace('chr', '')
                start, end, band = int(parts[1]), int(parts[2]), parts[3]
                if chrom not in db:
                    db[chrom] = []
                db[chrom].append((band, start, end))

    _CYTOBAND_DB = db
    return db


def _get_boundaries(chrom: str, band_query: str, db: dict):
    """Internal function: Get the maximum outer boundaries for a fuzzy match"""
    if chrom not in db: return None, None
    starts, ends = [], []
    for band, s, e in db[chrom]:
        if band.startswith(band_query):
            starts.append(s)
            ends.append(e)
    if not starts: return None, None
    return min(starts), max(ends)


def _process_single_variant(iscn_str: str, db: dict) -> dict:
    """Internal function: Process a single record and return a standard dictionary format"""
    clean_str = iscn_str.replace(" ", "")
    chrom_out, start_out, end_out = "Unknown", "Unknown", "Unknown"

    # Try CNV (Copy Number Variation)
    m_cnv = RE_CNV.fullmatch(clean_str)
    if m_cnv:
        _, chrom, band = m_cnv.groups()
        s, e = _get_boundaries(chrom, band, db)
        if s is not None: chrom_out, start_out, end_out = chrom, s, e

    # Try Inversion
    m_inv = RE_INV.fullmatch(clean_str)
    if m_inv:
        chrom, band1, band2 = m_inv.groups()
        s1, e1 = _get_boundaries(chrom, band1, db)
        s2, e2 = _get_boundaries(chrom, band2, db)
        if s1 is not None and s2 is not None:
            chrom_out, start_out, end_out = chrom, min(s1, s2), max(e1, e2)

    # Try Translocation
    m_t = RE_T.fullmatch(clean_str)
    if m_t:
        chr1, chr2, band1, band2 = m_t.groups()
        s1, e1 = _get_boundaries(chr1, band1, db)
        s2, e2 = _get_boundaries(chr2, band2, db)
        if s1 is not None and s2 is not None:
            chrom_out = f"{chr1};{chr2}"
            start_out = f"{s1};{s2}"
            end_out = f"{e1};{e2}"

    return {
        "Transcript": "/",
        "Chr": chrom_out,
        "Start": start_out,
        "End": end_out,
        "Ref": "/",
        "Alt": "/",
        "Protein": "/",
        "Strand": "/"
    }


# =====================================================================
# 3. Main function for external calls (API interface)
# =====================================================================
def parse_iscn_to_df(variants: Union[str, List[str]], cytoband_file: str = "cytoBand.txt") -> pd.DataFrame:
    """
    Convert ISCN variant descriptions to a standardized Pandas DataFrame.

    Parameters:
        variants: A single ISCN string or a list of ISCN strings.
        cytoband_file: Path to the cytoBand.txt file (defaults to current directory).

    Returns:
        pd.DataFrame: A results table containing standardized columns.
    """
    # Unify input to list format
    if isinstance(variants, str):
        variants = [variants]

    # Load database (uses internal cache to read file only once)
    db = _load_cytoband_db(cytoband_file)

    # Batch processing
    results = [_process_single_variant(v, db) for v in variants]

    # Convert to DataFrame and lock column order
    df = pd.DataFrame(results)
    columns_order = [
        "Transcript", "Chr", "Start", "End", "Ref", "Alt", "Protein", "Strand"
    ]
    return df[columns_order]


# =====================================================================
# 4. External main function usage example
# =====================================================================
if __name__ == "__main__":
    # ---- For demonstration only: Generate a mock file ----
    with open("cytoBand.txt", "w") as f:
        f.write("chr22\t18600000\t21500000\tq11.21\tgpos50\n"
                "chr22\t21500000\t23600000\tq11.22\tgneg\n"
                "chr22\t23600000\t25600000\tq11.23\tgpos75\n"
                "chr1\t0\t2300000\tp36.33\tgneg\n"
                "chr19\t0\t3000000\tp11\tgneg\n")
    # ---------------------------------

    # Scenario 1: External input is a single string
    input_variant = "del(22)(q11.2)"
    df_single = parse_iscn_to_df(input_variant)
    print("=== Single Input Test ===")
    print(df_single.to_string(index=False))
    print("\n")

    # Scenario 2: External input is a list
    input_list = ["dup(22)(q11.21)", "der(1)t(1;19)(p36.33;p11)"]
    df_batch = parse_iscn_to_df(input_list)
    print("=== Batch Input Test ===")
    print(df_batch.to_string(index=False))

    os.remove("cytoBand.txt")  # Clean up mock file