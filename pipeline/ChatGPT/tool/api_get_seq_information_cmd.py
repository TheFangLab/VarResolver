import pandas as pd
import numpy as np
import json
import argparse
import sys


def get_gff(gene_name):
    # 读取GFF文件
    read_gff = pd.read_csv("./refactored_gff_simple.txt", sep=" ", header=None,
                           names=['TranscriptID', 'GeneSymbol', 'Source', 'Type', 'Chr', 'Strand', 'Start', 'End'])

    # 筛选指定基因的数据
    gene_data = read_gff[read_gff['GeneSymbol'] == gene_name]

    if gene_data.empty:
        return pd.DataFrame()  # 返回空DataFrame

    # 获取所有转录本
    transcripts = gene_data['TranscriptID'].unique()

    # 创建结果列表
    result_data = []

    for transcript in transcripts:
        transcript_data = gene_data[gene_data['TranscriptID'] == transcript]

        # 获取mRNA范围
        mrna_data = transcript_data[transcript_data['Type'] == 'mRNA']
        if not mrna_data.empty:
            mrna_range = [int(mrna_data['Start'].iloc[0]), int(mrna_data['End'].iloc[0])]
        else:
            mrna_range = None

        # 获取exon范围
        exon_data = transcript_data[transcript_data['Type'] == 'exon']
        exon_ranges = []
        for _, exon in exon_data.iterrows():
            exon_ranges.append([int(exon['Start']), int(exon['End'])])

        # 获取CDS范围
        cds_data = transcript_data[transcript_data['Type'] == 'CDS']
        cds_ranges = []
        for _, cds in cds_data.iterrows():
            cds_ranges.append([int(cds['Start']), int(cds['End'])])

        # 获取链信息
        strand = transcript_data['Strand'].iloc[0]

        # 计算5'和3' UTR范围
        five_prime = []
        three_prime = []

        if strand == '+':
            # 正链：5' UTR在CDS之前，3' UTR在CDS之后
            if mrna_range and cds_ranges:
                cds_ranges_sorted = sorted(cds_ranges, key=lambda x: x[0])
                first_cds_start = cds_ranges_sorted[0][0]
                last_cds_end = cds_ranges_sorted[-1][1]

                # 5' UTR
                five_prime = [mrna_range[0], first_cds_start - 1]

                # 3' UTR
                three_prime = [last_cds_end + 1, mrna_range[1]]
        else:
            # 负链：5' UTR在CDS之后，3' UTR在CDS之前
            if mrna_range and cds_ranges:
                cds_ranges_sorted = sorted(cds_ranges, key=lambda x: x[0])
                first_cds_start = cds_ranges_sorted[0][0]
                last_cds_end = cds_ranges_sorted[-1][1]

                # 对于负链，5' UTR在CDS的右侧（基因组坐标较大的一侧）
                five_prime = [last_cds_end + 1, mrna_range[1]]

                # 对于负链，3' UTR在CDS的左侧（基因组坐标较小的一侧）
                three_prime = [mrna_range[0], first_cds_start - 1]

        # 添加到结果列表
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

    # 创建DataFrame
    result_df = pd.DataFrame(result_data)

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

            # print(result_get.iloc[i, :]["strand"], result_get.iloc[i, :]["CDS_ranges"], cds_ranges_list)

            all_cds_ranges_list.append(cds_ranges_list)
        else:
            all_cds_ranges_list.append([" ", " "])
    result_get["cds_ranges"] = all_cds_ranges_list
    # print(result_get["cds_ranges"])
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
    将染色体位置转换为cDNA位置

    参数:
    transcript_row: DataFrame的一行，包含转录本信息
    gene: 基因名称
    chr_position: 染色体位置，格式为 "chr:position"

    返回:
    cDNA位置信息的列表
    """
    if not chr_position:
        return None

    c_dna_pos = []

    # 解析染色体位置
    chr, pos = chr_position.split(":")
    chr, pos = str(chr), int(pos)

    # 检查染色体是否匹配和是否为NM转录本
    if (str(transcript_row["chromosome"]) != chr or
            not str(transcript_row["TranscriptID"]).startswith("NM")):
        return None

    # print(transcript_row)  # 调试信息

    strand = transcript_row["strand"]

    if strand == "+":
        return _handle_positive_strand(transcript_row, gene, pos)
    elif strand == "-":
        return _handle_negative_strand(transcript_row, gene, pos)
    else:
        return None


def _handle_positive_strand(transcript, gene, pos):
    """处理正链转录本"""
    c_dna_pos = []

    # 检查5' UTR
    if transcript["5_prime_UTR"] and pos <= transcript["5_prime_UTR"][1]:
        numb = transcript["5_prime_UTR"][1] - pos + 1
        c_dna_pos.append([gene, transcript["TranscriptID"], f"c.-{numb}"])

    # 检查3' UTR
    elif transcript["3_prime_UTR"] and pos >= transcript["3_prime_UTR"][0]:
        numb = pos - transcript["3_prime_UTR"][0] + 1
        c_dna_pos.append([gene, transcript["TranscriptID"], f"c.*{numb}"])

    # 检查CDS区域
    elif transcript["CDS_ranges"]:
        result = _find_cds_position_positive(transcript, pos)
        if result:
            c_dna_pos.append([gene, transcript["TranscriptID"], result])

    return c_dna_pos


def _handle_negative_strand(transcript, gene, pos):
    """处理负链转录本"""
    c_dna_pos = []

    # 检查5' UTR
    if transcript["5_prime_UTR"] and pos >= transcript["5_prime_UTR"][0]:
        numb = pos - transcript["5_prime_UTR"][0] + 1
        c_dna_pos.append([gene, transcript["TranscriptID"], f"c.-{numb}"])

    # 检查3' UTR
    elif transcript["3_prime_UTR"] and pos <= transcript["3_prime_UTR"][1]:
        numb = transcript["3_prime_UTR"][1] - pos + 1
        c_dna_pos.append([gene, transcript["TranscriptID"], f"c.*{numb}"])

    # 检查CDS区域
    elif transcript["CDS_ranges"]:
        result = _find_cds_position_negative(transcript, pos)
        if result:
            c_dna_pos.append([gene, transcript["TranscriptID"], result])

    return c_dna_pos


def _find_cds_position_positive(transcript, pos):
    """在正链CDS区域中查找位置"""
    cds_ranges = transcript["CDS_ranges"]
    cds_coords = transcript["cds_ranges"]

    for i in range(len(cds_ranges)):
        cds_start, cds_end = cds_ranges[i]

        # 在CDS外显子内
        if cds_start < pos < cds_end:
            numb = pos - cds_start
            numb_cdna = numb + cds_coords[i][0]
            return f"c.{numb_cdna}"

        # 在内含子区域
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
    """在负链CDS区域中查找位置"""
    cds_ranges = transcript["CDS_ranges"]
    cds_coords = transcript["cds_ranges"]

    for i in range(len(cds_ranges)):
        cds_start, cds_end = cds_ranges[i]

        # 在CDS外显子内
        if cds_start < pos < cds_end:
            numb = pos - cds_start
            numb_cdna = cds_coords[i][0] - numb
            return f"c.{numb_cdna}"

        # 在内含子区域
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
    # 创建命令行参数解析器
    parser = argparse.ArgumentParser(description='获取基因的GFF信息并转换为cDNA坐标')
    parser.add_argument('--gene', required=True, help='基因名称，例如：FBN2')
    parser.add_argument('--output', default='./get_results.csv', help='输出文件路径，默认为 ./get_results.csv')

    # 解析命令行参数
    args = parser.parse_args()

    # 获取基因名称和输出路径
    gene_name = args.gene
    output_path = args.output

    print(f"正在处理基因: {gene_name}")

    # 获取GFF信息
    results = get_gff(gene_name)

    if results.empty:
        print(f"未找到基因 {gene_name} 的信息")
        sys.exit(1)

    # 定义cDNA范围
    results = define_cdna_range(results)
    results.to_csv("./fffff.tsv", sep="\t", index=False)
    # 输出结果
    if args.output:
        # 保存到文件
        results.to_csv(args.output, sep="\t", index=False)
        print(f"结果已保存到: {args.output}", file=sys.stderr)
    else:
        # 输出到标准输出（制表符分隔）
        results.to_csv(sys.stdout, sep="\t", index=False)


if __name__ == "__main__":
    main()