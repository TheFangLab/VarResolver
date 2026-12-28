import pandas as pd
import numpy as np
import json
import argparse
import sys


# ---- Cache for GFF data ----
_GFF_RAW_CACHE = None
_GFF_PROCESSED_CACHE = {}


def _get_gff_raw():
    """Read raw GFF data with caching"""
    global _GFF_RAW_CACHE
    if _GFF_RAW_CACHE is None:
        _GFF_RAW_CACHE = pd.read_csv(
            "./../hg38_database/refactored_gff_simple.txt", sep=" ", header=None,
            names=['TranscriptID', 'GeneSymbol', 'Source', 'Type', 'Chr', 'Strand', 'Start', 'End'],
            low_memory=False
        )
    return _GFF_RAW_CACHE


def get_gff(gene_name):
    """Get processed GFF data for a gene (with caching)"""
    global _GFF_PROCESSED_CACHE

    # Return cached result if available
    if gene_name in _GFF_PROCESSED_CACHE:
        return _GFF_PROCESSED_CACHE[gene_name].copy()

    # Read GFF file (cached raw data)
    read_gff = _get_gff_raw()

    # Filter data for the specified gene
    gene_data = read_gff[read_gff['GeneSymbol'] == gene_name]

    if gene_data.empty:
        return pd.DataFrame()  # Return empty DataFrame

    # Get all transcripts
    transcripts = gene_data['TranscriptID'].unique()

    # Create result list
    result_data = []

    for transcript in transcripts:
        transcript_data = gene_data[gene_data['TranscriptID'] == transcript]

        # Get mRNA range
        mrna_data = transcript_data[transcript_data['Type'] == 'mRNA']
        if not mrna_data.empty:
            mrna_range = [int(mrna_data['Start'].iloc[0]), int(mrna_data['End'].iloc[0])]
        else:
            mrna_range = None

        # Get exon ranges
        exon_data = transcript_data[transcript_data['Type'] == 'exon']
        exon_ranges = []
        for _, exon in exon_data.iterrows():
            exon_ranges.append([int(exon['Start']), int(exon['End'])])

        # Get CDS ranges
        cds_data = transcript_data[transcript_data['Type'] == 'CDS']
        cds_ranges = []
        for _, cds in cds_data.iterrows():
            cds_ranges.append([int(cds['Start']), int(cds['End'])])

        # Get strand information
        strand = transcript_data['Strand'].iloc[0]

        # Calculate 5' and 3' UTR ranges
        five_prime = []
        three_prime = []

        if strand == '+':
            # Positive strand: 5' UTR before CDS, 3' UTR after CDS
            if mrna_range and cds_ranges:
                cds_ranges_sorted = sorted(cds_ranges, key=lambda x: x[0])
                first_cds_start = cds_ranges_sorted[0][0]
                last_cds_end = cds_ranges_sorted[-1][1]

                # 5' UTR
                five_prime = [mrna_range[0], first_cds_start - 1]

                # 3' UTR
                three_prime = [last_cds_end + 1, mrna_range[1]]
        else:
            # Negative strand: 5' UTR after CDS, 3' UTR before CDS
            if mrna_range and cds_ranges:
                cds_ranges_sorted = sorted(cds_ranges, key=lambda x: x[0])
                first_cds_start = cds_ranges_sorted[0][0]
                last_cds_end = cds_ranges_sorted[-1][1]

                # For negative strand, 5' UTR is to the right of CDS (larger genomic coordinate)
                five_prime = [last_cds_end + 1, mrna_range[1]]

                # For negative strand, 3' UTR is to the left of CDS (smaller genomic coordinate)
                three_prime = [mrna_range[0], first_cds_start - 1]

        # Add to result list
        result_data.append({
            'GeneSymbol': gene_name,
            'TranscriptID': transcript,
            'chromosome': transcript_data['Chr'].iloc[0],
            'strand': strand,
            'mRNA_range': mrna_range,
            'exon_ranges': exon_ranges,
            'CDS_ranges': cds_ranges,
            '5_prime_UTR': five_prime if five_prime else None,
            '3_prime_UTR': three_prime if three_prime else None
        })

    # Create DataFrame
    result_df = pd.DataFrame(result_data)

    # Cache for subsequent calls
    _GFF_PROCESSED_CACHE[gene_name] = result_df.copy()

    return result_df


def define_cdna_range(result_get):
    all_cds_ranges_list = []
    for i in range(len(result_get)):
        cds_ranges_list = []
        if result_get.iloc[i, :]["CDS_ranges"]:
            cds_ranges = result_get.iloc[i, :]["CDS_ranges"]
            if result_get.iloc[i, :]["strand"] == "+":
                start_c = 0
                for j in range(len(cds_ranges)):
                    cds_ranges_list.append([start_c + 1, int(cds_ranges[j][1]) - int(cds_ranges[j][0]) + 1 + start_c])
                    start_c = int(cds_ranges[j][1]) - int(cds_ranges[j][0]) + 1 + start_c
            else:
                start_c = 0
                for j in range(len(cds_ranges)):
                    cds_ranges_list.append([int(cds_ranges[j][1]) - int(cds_ranges[j][0]) + 1 + start_c, start_c + 1])
                    start_c = int(cds_ranges[j][1]) - int(cds_ranges[j][0]) + 1 + start_c
                cds_ranges_list = cds_ranges_list

            all_cds_ranges_list.append(cds_ranges_list)
        else:
            all_cds_ranges_list.append([" ", " "])
    result_get["cds_ranges"] = all_cds_ranges_list
    return result_get


def seq_to_c_table(results, gene, chr_position):
    c_dna_pos = []
    if chr_position:
        chr, pos = chr_position.split(":")[0], chr_position.split(":")[1]
        for i in range(len(results)):
            print(results.iloc[i, :])
            if str(chr) == str(results.iloc[i, :]["chromosome"]) and results.iloc[i, :]["TranscriptID"][:2] == "NM":
                if results.iloc[i, :]["strand"] == "+":
                    if int(pos) <= int(results.iloc[i, :]["5_prime_UTR"][1]):
                        numb = int(results.iloc[i, :]["5_prime_UTR"][1]) - int(pos) + 1
                        c_dna_pos.append([gene, results.iloc[i, :]["TranscriptID"], "c.-%s" % (numb)])
                    elif int(results.iloc[i, :]["3_prime_UTR"][0]) <= int(pos):
                        numb = int(pos) - int(results.iloc[i, :]["3_prime_UTR"][0]) + 1
                        c_dna_pos.append([gene, results.iloc[i, :]["TranscriptID"], "c.*%s" % (numb)])
                    else:
                        for j in range(len(results.iloc[i, :]["CDS_ranges"])):
                            cds_ranges_list = results.iloc[i, :]["CDS_ranges"][j]
                            if int(pos) > int(cds_ranges_list[0]) and int(pos) < int(cds_ranges_list[1]):
                                numb = int(pos) - int(cds_ranges_list[0])
                                numb_cdna = numb + int(results.iloc[i, :]["cds_ranges"][j][0])
                                c_dna_pos.append([gene, results.iloc[i, :]["TranscriptID"], "c.%s" % (numb_cdna)])
                            elif int(pos) > int(cds_ranges_list[1]) and int(pos) < int(
                                    results.iloc[i, :]["CDS_ranges"][j + 1][0]):
                                ext_L = int(pos) - int(cds_ranges_list[1])
                                ext_R = int(results.iloc[i, :]["CDS_ranges"][j + 1][0]) - int(pos)
                                if ext_R > ext_L:
                                    numb_cdna = int(results.iloc[i, :]["cds_ranges"][j][1])
                                    c_dna_pos.append(
                                        [gene, results.iloc[i, :]["TranscriptID"], "c.%s+%s" % (numb_cdna, ext_L)])
                                else:
                                    numb_cdna = int(results.iloc[i, :]["cds_ranges"][j + 1][0])
                                    c_dna_pos.append(
                                        [gene, results.iloc[i, :]["TranscriptID"], "c.%s-%s" % (numb_cdna, ext_R)])

                elif results.iloc[i, :]["strand"] == "-":
                    if int(results.iloc[i, :]["5_prime_UTR"][0]) <= int(pos):
                        numb = int(pos) - int(results.iloc[i, :]["5_prime_UTR"][0]) + 1
                        c_dna_pos.append([gene, results.iloc[i, :]["TranscriptID"], "c.-%s" % (numb)])

                    elif int(pos) <= int(results.iloc[i, :]["3_prime_UTR"][1]):
                        numb = int(results.iloc[i, :]["3_prime_UTR"][1]) - int(pos) + 1
                        c_dna_pos.append([gene, results.iloc[i, :]["TranscriptID"], "c.*%s" % (numb)])

                    else:
                        for j in range(len(results.iloc[i, :]["CDS_ranges"])):
                            cds_ranges_list = results.iloc[i, :]["CDS_ranges"][j]
                            if int(pos) > int(cds_ranges_list[0]) and int(pos) < int(cds_ranges_list[1]):
                                numb = int(pos) - int(cds_ranges_list[0])
                                numb_cdna = int(results.iloc[i, :]["cds_ranges"][j][0]) - numb
                                c_dna_pos.append([gene, results.iloc[i, :]["TranscriptID"], "c.%s" % (numb_cdna)])
                            elif int(pos) < int(cds_ranges_list[0]) and int(pos) > int(
                                    results.iloc[i, :]["CDS_ranges"][j + 1][1]):
                                ext_L = int(cds_ranges_list[0]) - int(pos)
                                ext_R = int(pos) - int(results.iloc[i, :]["CDS_ranges"][j + 1][1])
                                if ext_R > ext_L:
                                    numb_cdna = int(results.iloc[i, :]["cds_ranges"][j][0])
                                    c_dna_pos.append(
                                        [gene, results.iloc[i, :]["TranscriptID"], "c.%s+%s" % (numb_cdna, ext_L)])
                                else:
                                    numb_cdna = int(results.iloc[i, :]["cds_ranges"][j + 1][1])
                                    c_dna_pos.append(
                                        [gene, results.iloc[i, :]["TranscriptID"], "c.%s-%s" % (numb_cdna, ext_R)])
                return c_dna_pos
            else:
                continue
    else:
        return None


def seq_to_c(transcript_row, gene, chr_position):
    """
    Convert chromosome position to cDNA position

    Parameters:
    transcript_row: A row of DataFrame containing transcript information
    gene: Gene name
    chr_position: Chromosome position in "chr:position" format

    Returns:
    List of cDNA position information
    """
    if not chr_position:
        return None

    c_dna_pos = []

    # Parse chromosome position
    chr, pos = chr_position.split(":")
    chr, pos = str(chr), int(pos)

    # Check chromosome match and NM transcript
    if (str(transcript_row["chromosome"]) != chr or
            not str(transcript_row["TranscriptID"]).startswith("NM")):
        return None

    # print(transcript_row)  # Debug info

    strand = transcript_row["strand"]

    if strand == "+":
        return _handle_positive_strand(transcript_row, gene, pos)
    elif strand == "-":
        return _handle_negative_strand(transcript_row, gene, pos)
    else:
        return None


def _handle_positive_strand(transcript, gene, pos):
    """Handle positive strand transcript"""
    c_dna_pos = []

    # Check 5' UTR
    if transcript["5_prime_UTR"] and pos <= transcript["5_prime_UTR"][1]:
        numb = transcript["5_prime_UTR"][1] - pos + 1
        c_dna_pos.append([gene, transcript["TranscriptID"], f"c.-{numb}"])

    # Check 3' UTR
    elif transcript["3_prime_UTR"] and pos >= transcript["3_prime_UTR"][0]:
        numb = pos - transcript["3_prime_UTR"][0] + 1
        c_dna_pos.append([gene, transcript["TranscriptID"], f"c.*{numb}"])

    # Check CDS region
    elif transcript["CDS_ranges"]:
        result = _find_cds_position_positive(transcript, pos)
        if result:
            c_dna_pos.append([gene, transcript["TranscriptID"], result])

    return c_dna_pos


def _handle_negative_strand(transcript, gene, pos):
    """Handle negative strand transcript"""
    c_dna_pos = []

    # Check 5' UTR
    if transcript["5_prime_UTR"] and pos >= transcript["5_prime_UTR"][0]:
        numb = pos - transcript["5_prime_UTR"][0] + 1
        c_dna_pos.append([gene, transcript["TranscriptID"], f"c.-{numb}"])

    # Check 3' UTR
    elif transcript["3_prime_UTR"] and pos <= transcript["3_prime_UTR"][1]:
        numb = transcript["3_prime_UTR"][1] - pos + 1
        c_dna_pos.append([gene, transcript["TranscriptID"], f"c.*{numb}"])

    # Check CDS region
    elif transcript["CDS_ranges"]:
        result = _find_cds_position_negative(transcript, pos)
        if result:
            c_dna_pos.append([gene, transcript["TranscriptID"], result])

    return c_dna_pos


def _find_cds_position_positive(transcript, pos):
    """Find position in positive strand CDS region"""
    cds_ranges = transcript["CDS_ranges"]
    cds_coords = transcript["cds_ranges"]

    for i in range(len(cds_ranges)):
        cds_start, cds_end = cds_ranges[i]

        # Within CDS exon
        if cds_start < pos < cds_end:
            numb = pos - cds_start
            numb_cdna = numb + cds_coords[i][0]
            return f"c.{numb_cdna}"

        # Within intron region
        if (i < len(cds_ranges) - 1 and
                cds_end < pos < cds_ranges[i + 1][0]):
            ext_L = pos - cds_end
            ext_R = cds_ranges[i + 1][0] - pos

            if ext_R > ext_L:
                numb_cdna = cds_coords[i][1]
                return f"c.{numb_cdna}+{ext_L}"
            else:
                numb_cdna = cds_coords[i + 1][0]
                return f"c.{numb_cdna}-{ext_R}"

    return None


def _find_cds_position_negative(transcript, pos):
    """Find position in negative strand CDS region"""
    cds_ranges = transcript["CDS_ranges"]
    cds_coords = transcript["cds_ranges"]

    for i in range(len(cds_ranges)):
        cds_start, cds_end = cds_ranges[i]

        # Within CDS exon
        if cds_start < pos < cds_end:
            numb = pos - cds_start
            numb_cdna = cds_coords[i][0] - numb
            return f"c.{numb_cdna}"

        # Within intron region
        if (i < len(cds_ranges) - 1 and
                cds_ranges[i + 1][1] < pos < cds_start):
            ext_L = cds_start - pos
            ext_R = pos - cds_ranges[i + 1][1]

            if ext_R > ext_L:
                numb_cdna = cds_coords[i][0]
                return f"c.{numb_cdna}+{ext_L}"
            else:
                numb_cdna = cds_coords[i + 1][1]
                return f"c.{numb_cdna}-{ext_R}"

    return None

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

def main():
    # Create command line argument parser
    parser = argparse.ArgumentParser(description='Get gene GFF information and convert to cDNA coordinates')
    parser.add_argument('--gene', required=True, help='Gene name, e.g., FBN2')
    parser.add_argument('--output', default='./get_results.csv', help='Output file path, default: ./get_results.csv')

    # Parse command line arguments
    args = parser.parse_args()

    # Get gene name and output path
    gene_name = args.gene
    output_path = args.output

    print(f"Processing gene: {gene_name}")

    # Get GFF information
    results = get_gff(gene_name)

    if results.empty:
        print(f"Gene {gene_name} not found")
        sys.exit(1)

    # Define cDNA range
    results = define_cdna_range(results)
    results.to_csv("./fffff.tsv", sep="\t", index=False)
    # Output results
    if args.output:
        # Save to file
        results.to_csv(args.output, sep="\t", index=False)
        print(f"Results saved to: {args.output}", file=sys.stderr)
    else:
        # Output to stdout (tab-separated)
        results.to_csv(sys.stdout, sep="\t", index=False)


if __name__ == "__main__":
    main()
