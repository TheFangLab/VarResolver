from api_find_position_acid import FastaReader
import pandas as pd
import json
from typing import List, Dict, Tuple, Optional

# ---------- Genetic code ----------
CODON_TABLE = {
    'TTT':'F','TTC':'F','TTA':'L','TTG':'L',
    'CTT':'L','CTC':'L','CTA':'L','CTG':'L',
    'ATT':'I','ATC':'I','ATA':'I','ATG':'M',
    'GTT':'V','GTC':'V','GTA':'V','GTG':'V',
    'TCT':'S','TCC':'S','TCA':'S','TCG':'S',
    'CCT':'P','CCC':'P','CCA':'P','CCG':'P',
    'ACT':'T','ACC':'T','ACA':'T','ACG':'T',
    'GCT':'A','GCC':'A','GCA':'A','GCG':'A',
    'TAT':'Y','TAC':'Y','TAA':'*','TAG':'*',
    'CAT':'H','CAC':'H','CAA':'Q','CAG':'Q',
    'AAT':'N','AAC':'N','AAA':'K','AAG':'K',
    'GAT':'D','GAC':'D','GAA':'E','GAG':'E',
    'TGT':'C','TGC':'C','TGA':'*','TGG':'W',
    'CGT':'R','CGC':'R','CGA':'R','CGG':'R',
    'AGT':'S','AGC':'S','AGA':'R','AGG':'R',
    'GGT':'G','GGC':'G','GGA':'G','GGG':'G'
}


AA_1TO3 = {
    'A':'Ala','R':'Arg','N':'Asn','D':'Asp','C':'Cys',
    'Q':'Gln','E':'Glu','G':'Gly','H':'His','I':'Ile',
    'L':'Leu','K':'Lys','M':'Met','F':'Phe','P':'Pro',
    'S':'Ser','T':'Thr','W':'Trp','Y':'Tyr','V':'Val',
    '*':'Stop','X':'Xaa'
}
def aa1_to_aa3(aa: str) -> str:
    return AA_1TO3.get(aa, "Xaa")


COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")

def revcomp(seq: str) -> str:
    return seq.translate(COMP)[::-1].upper()

def translate_codon(codon: str) -> str:
    codon = codon.upper()
    return CODON_TABLE.get(codon, 'X')


# ============================================================
#  Main function: Input NM + codon number, output genomic mapping JSON
# ============================================================
def map_codons_to_genome(nm_id: str,
                         codon_spec: str,
                         df: pd.DataFrame,
                         fasta: Optional[FastaReader] = None):

    cds_df = df[(df["transcript_id"] == nm_id) & (df["region"].str.upper() == "CDS")].copy()
    if cds_df.empty:
        raise ValueError(f"No CDS rows for {nm_id}")

    cds_df["start"] = cds_df["start"].astype(int)
    cds_df["end"] = cds_df["end"].astype(int)

    chrom = cds_df["chromosome"].unique()[0]
    strand = cds_df["strand"].unique()[0]
    gene = cds_df["GeneSymbol"].unique()[0]

    # ---- sort CDS segments in transcript order ----
    if strand == "+":
        cds_segments = sorted([(r.start, r.end) for r in cds_df.itertuples()], key=lambda x: x[0])
    else:
        cds_segments = sorted([(r.start, r.end) for r in cds_df.itertuples()], key=lambda x: x[0], reverse=True)

    seg_lengths = [abs(e - s) + 1 for s, e in cds_segments]

    # cumulative CDS positions
    seg_cum = []
    cdna_running = 0
    for L in seg_lengths:
        seg_cum.append((cdna_running + 1, cdna_running + L))
        cdna_running += L
    cds_total_nt = cdna_running
    total_codons = cds_total_nt // 3

    # ---- parse codon number spec ----
    if "_" in codon_spec:
        s, e = codon_spec.split("_")
        codon_list = list(range(int(s), int(e) + 1))
    else:
        codon_list = [int(codon_spec)]

    # ---- validate codons ----
    for c in codon_list:
        if c < 1 or c > total_codons:
            raise ValueError(f"Codon {c} out of CDS range ({total_codons} codons)")

    # ---- mapping function: cDNA pos → genome pos ----
    def cdna_to_genome(cdpos):
        for (seg_idx, ((s, e), (cd_s, cd_e))) in enumerate(zip(cds_segments, seg_cum)):
            if cd_s <= cdpos <= cd_e:
                offset = cdpos - cd_s
                if strand == "+":
                    gpos = s + offset
                else:
                    gpos = e - offset
                return chrom, int(gpos)
        raise RuntimeError("Mapping cdna->genome failed.")

    result = {
        "transcript_id": nm_id,
        "gene": gene,
        "chromosome": chrom,
        "strand": strand,
        "cds_total_nt": cds_total_nt,
        "total_codons": total_codons,
        "codons": []
    }

    # ====================================================
    #  For each codon, compute genome mapping + sequence (if fasta is available)
    # ====================================================
    for codon_num in codon_list:
        nt1 = 3 * (codon_num - 1) + 1
        nt_positions = [nt1, nt1 + 1, nt1 + 2]

        genome_positions = []
        for cdpos in nt_positions:
            c, g = cdna_to_genome(cdpos)
            genome_positions.append({"chrom": c, "pos": g, "strand": strand})

        codon_seq = None
        aa = None

        if fasta is not None:
            bases = []
            for g in genome_positions:
                # <<< Your provided interface has been applied >>>
                base = fasta.get_sequence(g["chrom"], g["pos"], g["pos"])
                bases.append(base.upper())

            # Convert to transcript orientation
            if strand == "-":
                bases = [b.translate(COMP) for b in bases]

            codon_seq = "".join(bases)
            aa = aa1_to_aa3( translate_codon(codon_seq) )


        result["codons"].append({
            "codon_number": codon_num,
            "cdna_nt_positions": nt_positions,
            "genomic_positions": genome_positions,
            "codon_seq": codon_seq,
            "amino_acid": aa
        })

    return result


# ============================================================
#     Usage example (can be run directly)
# ============================================================

def protein_normalized(nm_id, codon_num):
    df = pd.read_csv(
        "./../hg38_database/refactored_gff_simple.txt",sep=" "
    )

    reader = FastaReader("./../hg38_database/chromosome/")

    res = map_codons_to_genome(nm_id, codon_num, df, reader)
    return res
# protein_normalized("NM_000832.7", "560")