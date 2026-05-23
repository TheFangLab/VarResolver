import pandas as pd
import re
import os
import math
import numpy as np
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
                print("new_ref", new_ref, start, end, "\n", repeat_seq)
            new_alt = new_ref[0]

            return chrom, start + 1, end, new_ref, new_alt

        elif strand == "-":
            # 负链处理
            print(new_ref)
            if new_ref[0] != new_ref[-1]:
                print(start, end)
                print("++++", reader.get_sequence(chrom, start, end))
                start = start - len(repeat_seq)*(ori_count) + 1  # 负链向左调整
                return chrom, start, (start + len(repeat_seq)*(ori_count-repeat_count_)-1) , ref, alt

            # 负链需要从右侧开始比较和扩展
            if new_ref[0]== new_ref[-1]:
                start = start - len(repeat_seq)*(ori_count-repeat_count_) + 1
                print(start, end)
            while (new_ref[0] == new_ref[-1]):
                start = start - 1
                end = end - 1
                print("########",start, end)
                new_ref = reader.get_sequence(chrom, start, end)
                print("----", start, end, new_ref)
            new_alt = new_ref[-1]  # 负链保留最后一个碱基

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

# def search_genes_in_gencode(genesymbol, gencode_file="Gencode_proteincoding_geneinfo_38.txt"):
#     """
#     在GENCODE文件中搜索基因并返回染色体位置信息
#
#     Parameters:
#     genesymbol (str): 要搜索的基因符号
#     gencode_file (str): GENCODE文件路径
#
#     Returns:
#     pandas.DataFrame: 包含基因位置信息的DataFrame
#     """
#     # 第一步: 搜索相关基因名称
#     related_genes = gene_name_search(genesymbol)
#     related_genes = [related_genes[0][1]] + related_genes[0][2]
#
#     print(f"找到的相关基因名称: {related_genes}")
#     print(f"找到的相关基因名称: {related_genes}")
#
#     try:
#         # 读取GENCODE文件（只读一次，提高效率）
#         gencode_df = pd.read_csv(gencode_file, sep='\t')
#     except FileNotFoundError:
#         print(f"错误: 找不到GENCODE文件 {gencode_file}")
#         return pd.DataFrame()
#     except Exception as e:
#         print(f"读取GENCODE文件时出错: {e}")
#         return pd.DataFrame()
#
#     # 遍历每个相关基因
#     for gene_ in related_genes:
#         try:
#             # 在 gene_name 列中搜索该基因
#             mask = gencode_df['gene_name'] == gene_
#             result_df = gencode_df[mask].copy()
#
#             if result_df.empty:
#                 print(f"未在GENCODE文件中找到基因: {gene_}")
#                 continue  # 继续下一个基因
#             else:
#                 # 选择需要的列
#                 result_df = result_df[['seqname', 'start', 'end', 'gene_name', 'gene_id']]
#                 result_df = result_df.rename(columns={'seqname': 'chr'})
#
#                 # 按染色体和起始位置排序
#                 result_df = result_df.sort_values(['chr', 'start'])
#
#                 print(f"找到 {len(result_df)} 个匹配的基因记录: {gene_}")
#                 return result_df  # ✅ 找到后立即返回
#
#         except Exception as e:
#             print(f"处理基因 {gene_} 时出错: {e}")
#             continue
#
#     # 如果循环结束仍未找到结果
#     print(f"警告: 在GENCODE文件中未找到任何相关基因 {related_genes}")
#     return pd.DataFrame()

def search_genes_in_gencode(genesymbol, gencode_file="Gencode_proteincoding_geneinfo_38.txt"):
    """
    在GENCODE文件中搜索基因并返回所有相关基因的位置信息

    Parameters:
    ----------
    genesymbol : str
        要搜索的基因符号
    gencode_file : str
        GENCODE文件路径

    Returns:
    -------
    pandas.DataFrame
        包含所有匹配基因位置信息的DataFrame（可能为空）
    """

    # 第一步: 搜索相关基因名称
    related_genes = gene_name_search(genesymbol)
    related_genes = [related_genes[0][1]] + related_genes[0][2]

    print(f"找到的相关基因名称: {related_genes}")

    # 第二步: 尝试读取GENCODE文件（只读一次）
    try:
        gencode_df = pd.read_csv(gencode_file, sep='\t')
    except FileNotFoundError:
        print(f"❌ 错误: 找不到GENCODE文件 {gencode_file}")
        return pd.DataFrame()
    except Exception as e:
        print(f"❌ 读取GENCODE文件时出错: {e}")
        return pd.DataFrame()

    # 第三步: 存放所有匹配结果
    all_results = []

    # 第四步: 遍历所有相关基因进行匹配
    for gene_ in related_genes:
        try:
            mask = gencode_df['gene_name'] == gene_
            result_df = gencode_df[mask].copy()

            if result_df.empty:
                print(f"⚠️ 未在GENCODE文件中找到基因: {gene_}")
                continue

            # 选择必要列并规范化
            result_df = result_df[['seqname', 'start', 'end', 'gene_name', 'gene_id']].rename(columns={'seqname': 'chr'})

            all_results.append(result_df)
            print(f"✅ 找到 {len(result_df)} 条记录: {gene_}")

        except Exception as e:
            print(f"⚠️ 处理基因 {gene_} 时出错: {e}")
            continue

    # 第五步: 合并所有结果
    if all_results:
        combined_df = pd.concat(all_results, ignore_index=True)
        combined_df = combined_df.sort_values(['chr', 'start']).reset_index(drop=True)
        print(f"✅ 总共找到 {len(combined_df)} 条基因记录")
        return combined_df
    else:
        print(f"⚠️ 在GENCODE文件中未找到任何相关基因: {related_genes}")
        return pd.DataFrame()


def get_gene_regions(genesymbol, gencode_file="Gencode_proteincoding_geneinfo_38.txt"):
    """
    获取基因的染色体区域信息

    Parameters:
    genesymbol (str): 要搜索的基因符号
    gencode_file (str): GENCODE文件路径

    Returns:
    list: 包含基因区域信息的字典列表
    """
    result_df = search_genes_in_gencode(genesymbol, gencode_file)

    if result_df.empty:
        return []

    # 转换为字典列表格式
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


def find_transcripts_by_region(result_df, gff_file="refactored_gff_simple.txt"):
    """
    根据基因的染色体区域在GFF文件中查找相关的转录本

    Parameters:
    result_df (pd.DataFrame): 包含基因区域信息的DataFrame
    gff_file (str): GFF文件路径

    Returns:
    pd.DataFrame: 包含相关转录本信息的DataFrame
    """
    try:
        # 读取GFF文件
        gff_df = pd.read_csv(gff_file, sep=' ')
        print(f"成功读取GFF文件，共 {len(gff_df)} 行")

    except FileNotFoundError:
        print(f"错误: 找不到GFF文件 {gff_file}")
        return pd.DataFrame()
    except Exception as e:
        print(f"读取GFF文件时出错: {e}")
        return pd.DataFrame()

    # 筛选NM_开头的转录本
    nm_transcripts = gff_df[gff_df['transcript_id'].str.startswith('NM_', na=False)]
    print(f"找到 {len(nm_transcripts)} 个NM_开头的转录本")

    # 存储所有匹配的结果
    all_matches = []

    # 遍历每个基因区域
    for idx, gene_row in result_df.iterrows():

        chr_name = str(gene_row['chr'][3:])##########记得转换类型啊哥
        gene_start = gene_row['start']
        gene_end = gene_row['end']
        gene_name = gene_row['gene_name']

        print(f"\n搜索基因 {gene_name} 的区域: {chr_name}:{gene_start}-{gene_end}")

        # 在GFF文件中查找相关的转录本
        # 条件：染色体相同，且转录本区域与基因区域有重叠

        nm_transcripts['chromosome'] = nm_transcripts['chromosome'].astype(str)


        mask = (
                (nm_transcripts['chromosome'] == chr_name) &
                (nm_transcripts['end'] <= (gene_end+50000)) &
                (nm_transcripts['start'] >= (gene_start-70000))
        )

        matched_transcripts = nm_transcripts[mask].copy()

        if not matched_transcripts.empty:
            print(f"  找到 {len(matched_transcripts)} 个相关的NM转录本")

            # 添加来源基因信息
            matched_transcripts['source_gene_name'] = gene_name
            matched_transcripts['source_gene_start'] = gene_start
            matched_transcripts['source_gene_end'] = gene_end

            all_matches.append(matched_transcripts)
        else:
            print(f"  未找到相关的NM转录本")

    if all_matches:
        # 合并所有匹配结果
        final_result = pd.concat(all_matches, ignore_index=True)

        # # 去重（可能有多个基因区域匹配到同一个转录本）
        # final_result = final_result.drop_duplicates(subset=['transcript_id', 'start', 'end'])
        #
        # print(f"\n总共找到 {len(final_result)} 个唯一的NM转录本记录")
        return final_result
    else:
        print("未找到任何匹配的NM转录本")
        return pd.DataFrame()

def find_transcripts_by_genesymbol(result_df, gff_file="refactored_gff_simple.txt"):
    """
    根据基因符号在GFF文件中查找相关的转录本

    Parameters:
    result_df (pd.DataFrame): 包含基因符号信息的DataFrame，需要包含'gene_name'列
    gff_file (str): GFF文件路径

    Returns:
    pd.DataFrame: 包含相关转录本信息的DataFrame
    """
    try:
        # 读取GFF文件
        gff_df = pd.read_csv(gff_file, sep=' ')
        print(f"成功读取GFF文件，共 {len(gff_df)} 行")

    except FileNotFoundError:
        print(f"错误: 找不到GFF文件 {gff_file}")
        return pd.DataFrame()
    except Exception as e:
        print(f"读取GFF文件时出错: {e}")
        return pd.DataFrame()

    # 筛选NM_开头的转录本
    nm_transcripts = gff_df[gff_df['transcript_id'].str.startswith('NM_', na=False)]
    print(f"找到 {len(nm_transcripts)} 个NM_开头的转录本")

    # 从输入的DataFrame中提取基因符号列表
    gene_symbols = result_df
    print(f"需要查找的基因符号: {gene_symbols}")

    # 存储所有匹配的结果
    all_matches = []

    # 遍历每个基因符号
    for gene_symbol in gene_symbols:
        print(f"\n搜索基因 {gene_symbol} 的转录本")

        # 在GFF文件中查找相关的转录本
        # 条件：基因符号完全匹配
        mask = (nm_transcripts['GeneSymbol'] == gene_symbol)
        matched_transcripts = nm_transcripts[mask].copy()

        if not matched_transcripts.empty:
            print(f"  找到 {len(matched_transcripts)} 个相关的NM转录本")

            # 添加来源基因信息
            matched_transcripts['source_gene_name'] = gene_symbol
            # 由于是通过基因符号查找，没有具体的区域信息，可以设置为NaN或从GFF中获取代表性区域
            matched_transcripts['source_gene_start'] = matched_transcripts.groupby('GeneSymbol')['start'].transform('min')
            matched_transcripts['source_gene_end'] = matched_transcripts.groupby('GeneSymbol')['end'].transform('max')

            all_matches.append(matched_transcripts)
        else:
            print(f"  未找到基因 {gene_symbol} 相关的NM转录本")

    if all_matches:
        # 合并所有匹配结果
        final_result = pd.concat(all_matches, ignore_index=True)
        print(f"\n总共找到 {len(final_result)} 个NM转录本记录")
        return final_result
    else:
        print("未找到任何匹配的NM转录本")
        return pd.DataFrame()


def analyze_transcript_results(transcript_df):
    """
    分析转录本结果
    """
    if transcript_df.empty:
        print("没有转录本数据可分析")
        return

    print("\n=== 转录本分析结果 ===")
    print(f"总转录本记录数: {len(transcript_df)}")

    # 统计唯一的转录本ID
    unique_transcripts = transcript_df['transcript_id'].nunique()
    print(f"唯一转录本数量: {unique_transcripts}")

    # 按基因统计
    gene_stats = transcript_df['GeneSymbol'].value_counts()
    print(f"\n涉及基因数量: {len(gene_stats)}")
    print("各基因的转录本数量:")
    for gene, count in gene_stats.head(10).items():  # 显示前10个
        print(f"  {gene}: {count} 个转录本记录")

    # 按类型统计
    type_stats = transcript_df['type'].value_counts()
    print(f"\n区域类型分布:")
    for type_name, count in type_stats.items():
        print(f"  {type_name}: {count} 个")

    # 按染色体统计
    chr_stats = transcript_df['chromosome'].value_counts()
    print(f"\n染色体分布:")
    for chr_num, count in chr_stats.items():
        print(f"  {chr_num}: {count} 个记录")

def calculate_each_cDNA(seq_info):
    # 需要将数值列转换为int类型
    # c_regions = (seq_info[:, 5].astype(int) - seq_info[:, 4].astype(int) + 1).astype(int)

    # 计算每个CDS区域的长度
    lengths = (seq_info[:, 5].astype(int) - seq_info[:, 4].astype(int) + 1).astype(int)

    # 计算累积范围
    starts = []
    ends = []
    current = 1

    for length in lengths:
        starts.append(int(current))
        ends.append(int(current + length - 1))
        current += length

    # 添加到数组
    seq_info = np.column_stack((seq_info, starts, ends))


    return seq_info


# # 完整的使用流程
# def complete_gene_analysis(genesymbol,
#                            gencode_file="Gencode_proteincoding_geneinfo_38.txt",
#                            gff_file="refactored_gff_simple.txt"):
#     """
#     完整的基因分析流程
#     """
#     print(f"开始分析基因: {genesymbol}")
#     print("=" * 50)
#
#     # 1. 在GENCODE中查找基因区域
#     from your_previous_code import search_genes_in_gencode  # 假设之前的函数在同一个文件中
#
#     gene_regions = search_genes_in_gencode(genesymbol, gencode_file)
#
#     if gene_regions.empty:
#         print(f"未找到基因 {genesymbol} 的区域信息")
#         return
#
#     print(f"\n找到 {len(gene_regions)} 个基因区域")
#     print(gene_regions[['chr', 'start', 'end', 'gene_name']])
#
#     # 2. 在GFF文件中查找相关转录本
#     transcripts = find_transcripts_by_region(gene_regions, gff_file)
#
#     if transcripts.empty:
#         print("未找到相关转录本")
#         return
#
#     # 3. 分析结果
#     analyze_transcript_results(transcripts)
#
#     # 4. 返回结果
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
    在 intervals 中查找包含 x 的区间。

    Parameters:
      x: 要查找的数
      intervals: 区间列表，每个区间为 [start, end] 或 (start, end)
      inclusive_left: 左端点是否包含（默认 True）
      inclusive_right: 右端点是否包含（默认 True）
      find_all: 如果 True 返回所有匹配区间，否则返回第一个匹配
      return_index: 如果 True 返回 (index, interval) 或 [(index, interval), ...]；否则只返回 interval 或 [intervals]

    Returns:
      如果找不到，返回 None（或空列表当 find_all=True 时）。
      如果 find_all=False 且 return_index=False -> 返回第一个匹配区间或 None
      如果 find_all=False 且 return_index=True  -> 返回 (index, interval) 或 None
      如果 find_all=True  且 return_index=False -> 返回 list of intervals (可能为空)
      如果 find_all=True  且 return_index=True  -> 返回 list of (index, interval) (可能为空)
    """
    matches = []

    for i, iv in enumerate(intervals):
        if len(iv) != 2:
            raise ValueError(f"Interval at index {i} is not length 2: {iv}")
        a, b = iv
        # ensure a <= b (若不保证，可按顺序处理)
        if a <= b:
            left_ok = (x >= a) if inclusive_left else (x > a)
            right_ok = (x <= b) if inclusive_right else (x < b)
        else:
            # 如果用户写了 [b,a] 之类，自动交换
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
    格式化氨基酸变化为标准书写形式: ref氨基酸数字alt氨基酸
    支持单字母和三字母代码

    参数:
        codon_ref: 参考密码子 (3个碱基的字符串)
        codon_alt: 突变密码子 (3个碱基的字符串)
        pro_dex: 氨基酸位置 (整数)

    返回:
        格式化后的氨基酸变化字符串 (包含单字母和三字母表示)
    """
    # 密码子到氨基酸的映射字典 (单字母和三字母)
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

    # 获取参考和突变氨基酸 (单字母和三字母)
    ref_single, ref_triple = codon_table.get(codon_ref.upper(), ('?', '???'))
    alt_single, alt_triple = codon_table.get(codon_alt.upper(), ('?', '???'))

    # 构建输出字符串
    single_letter = f"{ref_single}{pro_dex}{alt_single}"
    triple_letter = f"{ref_triple}{pro_dex}{alt_triple}"

    # 根据突变类型添加描述
    if ref_single == alt_single:
        description = "同义突变"
    elif ref_single == '*' and alt_single != '*':
        description = "终止密码子丢失"
    elif ref_single != '*' and alt_single == '*':
        description = "无义突变"
    else:
        description = "错义突变"

    # return f"{description}: {single_letter} ({triple_letter}) 密码子: {codon_ref} -> {codon_alt}"

    return triple_letter
def format_amino_acid_ref_get(codon_ref, pro_dex):
    """
    格式化氨基酸变化为标准书写形式: ref氨基酸数字alt氨基酸
    支持单字母和三字母代码

    参数:
        codon_ref: 参考密码子 (3个碱基的字符串)
        codon_alt: 突变密码子 (3个碱基的字符串)
        pro_dex: 氨基酸位置 (整数)

    返回:
        格式化后的氨基酸变化字符串 (包含单字母和三字母表示)
    """
    # 密码子到氨基酸的映射字典 (单字母和三字母)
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

    # 获取参考和突变氨基酸 (单字母和三字母)
    ref_single, ref_triple = codon_table.get(codon_ref.upper(), ('?', '???'))
    # print("ref_single:", ref_single, "ref_triple:", ref_triple, "change:", f"{ref_triple}{pro_dex}fs")
    return ref_single, ref_triple, f"{ref_triple}{pro_dex}~"

def print_amino_acid_change(amino_acid_ref, amino_acid_alt, pro_dex, output_format="both"):
    """
    打印氨基酸变化的函数

    参数:
        amino_acid_ref: 参考密码子序列
        amino_acid_alt: 突变密码子序列
        pro_dex: 氨基酸位置
        output_format: 输出格式 ("single", "triple", "both")
    """
    result = format_amino_acid_change(amino_acid_ref, amino_acid_alt, pro_dex)

    # 根据格式要求提取部分信息
    if output_format == "single":
        # 只输出单字母格式
        parts = result.split(": ")
        if len(parts) > 1:
            single_part = parts[1].split(" (")[0]
            print(single_part)
        else:
            print(result)
    elif output_format == "triple":
        # 只输出三字母格式
        parts = result.split(" (")
        if len(parts) > 1:
            triple_part = parts[1].split(")")[0]
            print(triple_part)
        else:
            print(result)
    else:
        # 输出完整信息 (默认)
        print(result)


# 简化版本 - 如果你只需要基本的打印功能
def simple_print_aa_change(amino_acid_ref, amino_acid_alt, pro_dex):
    """简化的氨基酸变化打印函数"""
    result = format_amino_acid_change(amino_acid_ref, amino_acid_alt, pro_dex)
    return result

def reverse_complement(seq):
    """反向互补序列"""
    complement_dict = {
        'A': 'T', 'T': 'A', 'G': 'C', 'C': 'G',
        'a': 't', 't': 'a', 'g': 'c', 'c': 'g'
    }
    return ''.join(complement_dict.get(base, base) for base in reversed(seq))


def base_complement(base):
    """
    计算单碱基的互补碱基

    参数:
    base: 单个碱基字符 (A, T, C, G, U)

    返回:
    互补碱基
    """
    complement_dict = {
        'A': 'T', 'T': 'A',
        'C': 'G', 'G': 'C',
        'U': 'A',  # RNA处理
        'a': 't', 't': 'a',  # 小写字母支持
        'c': 'g', 'g': 'c',
        'u': 'a'
    }

    if base not in complement_dict:
        raise ValueError(f"无效的碱基: {base}")

    return complement_dict[base]

def protein_frameshift_change(cds, chromosome, cdna, strand, aa_format='single'):
    """
    处理移码突变（包括dup），输出氨基酸变化表示

    参数:
    - aa_format: 'single' 或 'three'，分别表示单字母和三字母格式
    """
    sequence = []

    if strand == "+":
        # 正链：直接获取序列
        for i in range(len(cds)):
            seq = reader.get_sequence(chromosome, cds[i][4], cds[i][5])
            sequence.append(seq)

        # 拼接完整CDS序列
        full_sequence = ''.join(sequence)
        # print(f"正链拼接后的完整CDS序列长度: {len(full_sequence)}")

        # 对于dup突变，位置处理需要特别注意
        # dup是重复，所以突变位置应该从重复开始的位置计算
        if cdna["op"] == "dup":
            # dup的突变位置通常是重复序列的起始位置
            if cdna["right_raw"]:
                cds_position = int(cdna["right"]["base"])+1  # 转换为0-based索引
            else:
                cds_position = int(cdna["left"]["base"])+1
        else:
            cds_position = int(cdna["left"]["raw"])  # 转换为0-based索引

        amino_acid_index =int(cds_position%3)
        if amino_acid_index != 0:
            amino_acid_position = cds_position // 3 + 1  # 氨基酸位置（1-based）
        else:
            amino_acid_position = cds_position // 3  # 氨基酸位置（1-based）
        codon_start = (amino_acid_position - 1) * 3  # 密码子起始位置

        # 获取受影响的密码子
        if codon_start + 3 <= len(full_sequence):
            affected_codon = full_sequence[codon_start:codon_start + 3]
        else:
            # 如果接近序列末尾，取可用的碱基
            affected_codon = full_sequence[codon_start:]

        # 使用 format_amino_acid_ref_get 来获取氨基酸
        original_aa_single, original_aa_three, pro_change = format_amino_acid_ref_get(affected_codon, amino_acid_position)

        # print(f"突变类型: {cdna['op']}, 突变位置: {cdna['left']['raw']}, 受影响的氨基酸位置: {amino_acid_position}")
        # print(f"受影响的密码子: {affected_codon}, 原始氨基酸: {original_aa_single}({original_aa_three})")

        # 根据格式返回结果
        if aa_format == 'single':
            # print(f"{original_aa_single}{amino_acid_position}fs")
            return pro_change
        else:
            # print(f"{original_aa_three}{amino_acid_position}fs")
            return pro_change

    else:  # 负链
        print(f"\n=== 处理负链基因的移码突变 ===")

        # 负链：获取序列并取反向互补
        for i in range(len(cds)):
            start = int(cds[i][4])
            end = int(cds[i][5])
            seq = reader.get_sequence(chromosome, start, end)
            # 对负链序列取反向互补
            rev_comp_seq = reverse_complement(seq)
            sequence.append(rev_comp_seq)

        # 拼接完整CDS序列（已经是正链方向）
        full_sequence = ''.join(sequence)
        # print(f"负链拼接后的完整CDS序列长度: {len(full_sequence)}")

        # 对于dup突变，位置处理需要特别注意
        if cdna["op"] == "dup":
            if cdna["right_raw"]:
                cds_position = int(cdna["right"]["raw"])+1  # 转换为0-based索引
            else:
                cds_position = int(cdna["left"]["base"])+1
        else:
            cds_position = int(cdna["left"]["raw"])  # 转换为0-based索引

        amino_acid_index =int(cds_position%3)
        if amino_acid_index != 0:
            amino_acid_position = cds_position // 3 + 1  # 氨基酸位置（1-based）
        else:
            amino_acid_position = cds_position // 3  # 氨基酸位置（1-based）

        print("amino_acid_position:", amino_acid_position)
        codon_start = (amino_acid_position - 1) * 3  # 密码子起始位置

        # 获取受影响的密码子
        if codon_start + 3 <= len(full_sequence):
            affected_codon = full_sequence[codon_start:codon_start + 3]
        else:
            # 如果接近序列末尾，取可用的碱基
            affected_codon = full_sequence[codon_start:]

        # 使用 format_amino_acid_ref_get 来获取氨基酸
        original_aa_single, original_aa_three, pro_change = format_amino_acid_ref_get(affected_codon, amino_acid_position)
        # print(f"突变类型: {cdna['op']}, 突变位置: {cdna['left']['raw']}, 受影响的氨基酸位置: {amino_acid_position}")
        # print(f"受影响的密码子: {affected_codon}, 原始氨基酸: {original_aa_single}({original_aa_three})")
        # 根据格式返回结果
        if aa_format == 'single':
            # print(f"{original_aa_single}{amino_acid_position}fs")
            return pro_change
        else:
            # print(f"{original_aa_three}{amino_acid_position}fs")
            return pro_change


def protein_tandemn_frameshift_change(real_type, cds, chromosome, cdna, strand, left_base, right_base, aa_format='single'):
    """
    处理移码突变（包括dup），输出氨基酸变化表示

    参数:
    - aa_format: 'single' 或 'three'，分别表示单字母和三字母格式
    """
    sequence = []

    if strand == "+":
        # 正链：直接获取序列
        for i in range(len(cds)):
            seq = reader.get_sequence(chromosome, cds[i][4], cds[i][5])
            sequence.append(seq)

        # 拼接完整CDS序列
        full_sequence = ''.join(sequence)
        # print(f"正链拼接后的完整CDS序列长度: {len(full_sequence)}")

        # 对于dup突变，位置处理需要特别注意
        # dup是重复，所以突变位置应该从重复开始的位置计算
            # dup的突变位置通常是重复序列的起始位置
        if real_type == "dup":
            if right_base:
                cds_position = int(right_base)   # 转换为0-based索引
            else:
                cds_position = int(left_base)
        else:
            if right_base:
                cds_position = int(right_base)  # 转换为0-based索引
            else:
                cds_position = int(left_base)

        amino_acid_index =int(cds_position%3)
        if amino_acid_index != 0:
            amino_acid_position = cds_position // 3 + 1  # 氨基酸位置（1-based）
        else:
            amino_acid_position = cds_position // 3  # 氨基酸位置（1-based）
        codon_start = (amino_acid_position - 1) * 3  # 密码子起始位置

        # 获取受影响的密码子
        if codon_start + 3 <= len(full_sequence):
            affected_codon = full_sequence[codon_start:codon_start + 3]
        else:
            # 如果接近序列末尾，取可用的碱基
            affected_codon = full_sequence[codon_start:]

        # 使用 format_amino_acid_ref_get 来获取氨基酸
        original_aa_single, original_aa_three, pro_change = format_amino_acid_ref_get(affected_codon, amino_acid_position)

        # print(f"突变类型: {cdna['op']}, 突变位置: {cdna['left']['raw']}, 受影响的氨基酸位置: {amino_acid_position}")
        # print(f"受影响的密码子: {affected_codon}, 原始氨基酸: {original_aa_single}({original_aa_three})")

        # 根据格式返回结果
        if aa_format == 'single':
            # print(f"{original_aa_single}{amino_acid_position}fs")
            return pro_change
        else:
            # print(f"{original_aa_three}{amino_acid_position}fs")
            return pro_change

    else:  # 负链
        print(f"\n=== 处理负链基因的移码突变 ===")

        # 负链：获取序列并取反向互补
        for i in range(len(cds)):
            start = int(cds[i][4])
            end = int(cds[i][5])
            seq = reader.get_sequence(chromosome, start, end)
            # 对负链序列取反向互补
            rev_comp_seq = reverse_complement(seq)
            sequence.append(rev_comp_seq)

        # 拼接完整CDS序列（已经是正链方向）
        full_sequence = ''.join(sequence)
        # print(f"负链拼接后的完整CDS序列长度: {len(full_sequence)}")

        # 对于dup突变，位置处理需要特别注意
        if real_type == "dup":
            if right_base:
                cds_position = int(right_base)  # 转换为0-based索引
            else:
                cds_position = int(left_base)
        else:
            if right_base:
                cds_position = int(right_base)  # 转换为0-based索引
            else:
                cds_position = int(left_base)

        amino_acid_index =int(cds_position%3)
        if amino_acid_index != 0:
            amino_acid_position = cds_position // 3 + 1  # 氨基酸位置（1-based）
        else:
            amino_acid_position = cds_position // 3  # 氨基酸位置（1-based）

        print("amino_acid_position:", amino_acid_position)
        codon_start = (amino_acid_position - 1) * 3  # 密码子起始位置

        # 获取受影响的密码子
        if codon_start + 3 <= len(full_sequence):
            affected_codon = full_sequence[codon_start:codon_start + 3]
        else:
            # 如果接近序列末尾，取可用的碱基
            affected_codon = full_sequence[codon_start:]

        # 使用 format_amino_acid_ref_get 来获取氨基酸
        original_aa_single, original_aa_three, pro_change = format_amino_acid_ref_get(affected_codon, amino_acid_position)

        # print(f"突变类型: {cdna['op']}, 突变位置: {cdna['left']['raw']}, 受影响的氨基酸位置: {amino_acid_position}")
        # print(f"受影响的密码子: {affected_codon}, 原始氨基酸: {original_aa_single}({original_aa_three})")
        # 根据格式返回结果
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

        # 将所有的序列片段拼接成一条完整的序列
        full_sequence = ''.join(sequence)
        # print(f"拼接后的完整CDS序列长度: {len(full_sequence)}")

        amino_acid_index =int(int(cdna["left"]["raw"])%3)
        print(cdna["left"]["raw"])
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
        print(f"\n=== 处理负链基因 ===")

        # 负链处理：需要反向互补序列
        for i in range(len(cds)):
            start = int(cds[i][4])
            end = int(cds[i][5])
            seq = reader.get_sequence(chromosome, start, end)
            # 对负链序列取反向互补
            rev_comp_seq = reverse_complement(seq)
            sequence.append(rev_comp_seq)

        # 拼接成完整序列（已经是正链方向的CDS序列）
        full_sequence = ''.join(sequence)
        # print(f"负链拼接后的完整CDS序列长度: {len(full_sequence)}")

        # 对alt碱基进行互补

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

            print(f"参考密码子: {amino_acid_ref}, 突变密码子: {amino_acid_alt}")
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
                if ac == 2:  # amino_acid_index=0时，实际上是第3个碱基
                    amino_acid_alt.append(cdna["alt"])
                else:
                    amino_acid_alt.append(amino_acid_ref[ac])
            amino_acid_alt = "".join(amino_acid_alt)

            print(f"参考密码子: {amino_acid_ref}, 突变密码子: {amino_acid_alt}")
            pro_change = simple_print_aa_change(amino_acid_ref, amino_acid_alt, pro_dex)

            return pro_change


def cds_loc(raw, cds, strand):
    if strand == "+":
        intervals_index = find_intervals_containing(raw, cds[:, -2:].tolist(), return_index=True)[0]

        move_loc = raw - cds[intervals_index, 7]

        cds_location = cds[intervals_index, 4] + move_loc
        base = reader.get_sequence(cds[intervals_index, 3], cds_location)
        return cds[intervals_index, 3], cds_location, base

    # 负链：沿转录本向下游基因组坐标减小 -> 用 cds[:,5] (end) 减 move_loc
    if strand == "-":
        intervals_index = find_intervals_containing(raw, cds[:, -2:].tolist(), return_index=True)[0]
        move_loc = raw - cds[intervals_index, 7]
        # 使用区间的 end 减去移动量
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

        # 注意：在负链上，表示“+”的偏移沿转录本方向会使基因组坐标变小，因此在基因组坐标上要减去 offset
        if offset_sign == "+":
            intron_location = cds_location - offset
            base = reader.get_sequence(cds[intervals_index, 3], intron_location)
        elif offset_sign == "-":
            intron_location = cds_location + offset
            base = reader.get_sequence(cds[intervals_index, 3], intron_location)
        else:
            # 如果 offset_sign 非预期值，保守返回 cds_location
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
            # 在负链上，原来 '+' 表示沿转录本向下游（对基因组坐标是减），因此在用基点计算时翻转加减
            if offset_sign == "-":
                # 原来 '-' -> 负链上应对应把坐标相对基点向上移动（这里用 + offset）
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
    说明：
    - 正链你原来用的是 pie3[1] + raw - 1。
    - 对负链我们对称使用 pie3[2] - raw + 1（与 prime_5_loc 的对称思想一致）。
    - 请确认 pie3 中 1/2 索引分别对应哪一端（start/end）。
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
    返回:
      - 只有 left: [1, left_chromo, left_loc, left_base]
      - left + right: [2, left_chromo, left_loc, left_base, right_chromo, right_loc, right_base]
      - 出错或超出范围: None

    打印:
      - 单碱基与 3bp 上下文（左右各 1 nt），以及当左右都有时打印两端间的整段序列（再各扩展 3 nt）
      - 边界位点用方括号 [A] 标识
      - 若 strand == "-", 展示顺序会调转（先原 right，再 original left）
    """
    left_region = cdna["left"]["region"]
    pro_change = None
    def safe_get_seq(chrom, start, end=None):
        """统一调用 reader.get_sequence，支持单位置或区间；保证 start >= 1"""
        if end is None:
            start = int(start)
            if start < 1:
                start = 1
            return reader.get_sequence(chrom, start)
        else:
            s = max(1, int(start))
            e = int(end)
            if e < s:
                # 保护：若 end < start，返回单碱基（尝试）
                return reader.get_sequence(chrom, s)
            return reader.get_sequence(chrom, s, e)

    def highlight_in_sequence(seq, indices):
        """
        在 seq 字符串中，把索引集合 indices（0-based）对应的碱基用 [X] 包起。
        支持多个索引；若索引越界则忽略。
        返回两个字符串：带标记的字符串和原始序列字符串。
        """
        if not seq:
            return seq, seq

        chars = list(seq)
        # 去重并排序，从小到大处理
        inds = sorted(set(i for i in indices if 0 <= i < len(chars)))

        # 生成带标记的字符串
        out = []
        for i, ch in enumerate(chars):
            if i in inds:
                out.append(f'[{ch}]')
            else:
                out.append(ch)

        highlighted_seq = ''.join(out)
        original_seq = seq  # 原始序列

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

    # 打印 left 单位点与 3bp 上下文（左右各1nt）
    left_single = safe_get_seq(left_chromo, left_loc)
    l_ctx_start = max(1, int(left_loc) - 3)
    l_ctx_end = int(left_loc) + 3
    left_ctx = safe_get_seq(left_chromo, l_ctx_start, l_ctx_end)
    # highligh center (在上下文中的索引)
    left_idx_in_ctx = int(left_loc) - l_ctx_start
    left_ctx_hl_h, left_ctx_hl = highlight_in_sequence(left_ctx, [left_idx_in_ctx])
    #print(f"Left Chr: {left_chromo} Loc: {int(left_loc)} ref_base: {left_single} context(±3bp): {left_ctx_hl_h}")

    # ----- locate right (可选) -----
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

    # 打印 right 单位点与 3bp 上下文（左右各1nt）
    right_single = safe_get_seq(right_chromo, right_loc)
    r_ctx_start = max(1, int(right_loc) - 3)
    r_ctx_end = int(right_loc) + 3
    right_ctx = safe_get_seq(right_chromo, r_ctx_start, r_ctx_end)
    right_idx_in_ctx = int(right_loc) - r_ctx_start
    right_ctx_hl_h, right_ctx_hl = highlight_in_sequence(right_ctx, [right_idx_in_ctx])
    #print(f"Right Chr: {right_chromo} Loc: {int(right_loc)} ref_base: {right_single} context(±3bp): {right_ctx_hl_h}")

    # ----- 两侧都有：打印整段（包含两端并各扩展 3 nt），并在该段中高亮 left/right 边界 -----
    # 只有在同一染色体时才合并打印
    if str(left_chromo) != str(right_chromo):
        print("Left and Right on different chromosomes — skip combined sequence print.")
    else:
        # 根据用户要求：如果是反链，则显示顺序调转（先原 right，再原 left）
        if strand == "-":
            disp_left_loc, disp_right_loc = int(right_loc), int(left_loc)
            disp_left_label, disp_right_label = "Right(as-left)", "Left(as-right)"
        else:
            disp_left_loc, disp_right_loc = int(left_loc), int(right_loc)
            disp_left_label, disp_right_label = "Left", "Right"

        combined_start = max(1, min(disp_left_loc, disp_right_loc) - 3)
        combined_end = max(disp_left_loc, disp_right_loc) + 3
        combined_seq = safe_get_seq(left_chromo, combined_start, combined_end)

        # 计算要高亮的相对索引（0-based）
        idx_a = disp_left_loc - combined_start
        idx_b = disp_right_loc - combined_start
        # 可能 idx_a == idx_b（同位点），highlight_in_sequence 里会处理去重
        combined_hl_h, combined_hl = highlight_in_sequence(combined_seq, [idx_a, idx_b])
        print(combined_hl_h, combined_hl)
        #print(f"Combined sequence ({left_chromo}:{combined_start}-{combined_end}) [{ 'display order reversed for - strand' if strand=='-' else '' }]:")
        #print(combined_hl_h)

        # 额外提示：分别再显示左右两端（按显示顺序），每侧左右再扩 3 nt（已经在上面分别打印过）
        # 如果需要更突出或不同格式可以再调整

        # 最后返回值仍保持你需要的格式（左+右）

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
            print("locdup", loc)
            print("repeat_seq", repeat_seq)
            alt = reader.get_sequence(chrom, (loc-1)) + repeat_seq * (repeat_num-count)
            ref = reader.get_sequence(chrom, (loc-1))
            print(alt, ref)
            end = int(loc + len(repeat_seq) * orginal_count)
            left_base = cdna["left"]["base"]
            right_base = cdna["left"]["base"] + len(repeat_seq) * orginal_count

        else:
            orginal_count = count
            print("loc", loc)
            print("repeat_seq", repeat_seq)

            type = "del"
            ref = reader.get_sequence(chrom, (loc - 1)) + repeat_seq * (count-repeat_num)
            alt = reader.get_sequence(chrom, (loc - 1))
            end = int(loc + len(repeat_seq) * repeat_num)
            left_base = cdna["left"]["base"]
            right_base = cdna["left"]["base"] + len(repeat_seq) * repeat_num
            print("right_base", right_base)

        return type, chrom, loc, left_base, right_base, end, ref, alt, orginal_count


    elif strand == "-":
        # 负链处理 - 需要反向互补序列和调整坐标
        repeat_seq = cdna["repeat_seq"]
        repeat_num = cdna["repeat_count"]
        type = None

        # 获取反向互补序列
        def reverse_complement(seq):
            comp = {'A': 'T', 'T': 'A', 'G': 'C', 'C': 'G', 'N': 'N'}
            return ''.join(comp.get(base, base) for base in reversed(seq))

        rev_comp_repeat = reverse_complement(repeat_seq)
        count = 1
        # 负链向左扩展
        seq_get = reader.get_sequence(chrom, int(loc - len(rev_comp_repeat) * count + 1), loc)
        while (seq_get[:len(rev_comp_repeat)] == rev_comp_repeat):
            count += 1
            seq_get = reader.get_sequence(chrom, int(loc - len(rev_comp_repeat) * count + 1), loc)
            if seq_get[:len(rev_comp_repeat)] != rev_comp_repeat:
                count = count - 1
                break
        original_count = count
        print(original_count)
        if count < repeat_num:
            type = "dup"
            # 负链的dup：在左侧插入重复序列
            ref = reader.get_sequence(chrom, loc, loc)  # 参考碱基是当前位置
            alt = ref + rev_comp_repeat * (repeat_num-count)  # 在参考碱基后插入反向互补重复序列
            start = int(loc - len(rev_comp_repeat) * count)  # 调整起始位置
            left_base = cdna["left"]["base"]
            right_base = cdna["left"]["base"] + len(rev_comp_repeat) * count

        else:
            print(original_count)
            type = "del"
            # 负链的del：删除左侧的重复序列
            print(loc)
            ref = reader.get_sequence(chrom, loc-len(rev_comp_repeat) * original_count) + rev_comp_repeat * (count-repeat_num)
            print("ref", ref)
            alt = reader.get_sequence(chrom, loc-len(rev_comp_repeat) * original_count)  # 只保留当前位置的碱基
            start = int(loc-len(rev_comp_repeat)*count)
            left_base = cdna["left"]["base"]
            right_base = cdna["left"]["base"] + len(rev_comp_repeat) * repeat_num
            print(left_base, right_base)
        return type, chrom, start, left_base, right_base, loc, ref, alt, original_count

    else:
        # 处理未知链的情况
        print(f"Unknown strand: {strand}")
        return None, None, None, None, None, None, None, None, None

def find_tandem_repeat_loci(mrna, pie5, cds, pie3, cdna, strand):
    """
    返回:
      - 只有 left: [1, left_chromo, left_loc, left_base]
      - left + right: [2, left_chromo, left_loc, left_base, right_chromo, right_loc, right_base]
      - 出错或超出范围: None

    打印:
      - 单碱基与 3bp 上下文（左右各 1 nt），以及当左右都有时打印两端间的整段序列（再各扩展 3 nt）
      - 边界位点用方括号 [A] 标识
      - 若 strand == "-", 展示顺序会调转（先原 right，再 original left）
    """
    left_region = cdna["left"]["region"]
    pro_change = None
    def safe_get_seq(chrom, start, end=None):
        """统一调用 reader.get_sequence，支持单位置或区间；保证 start >= 1"""
        if end is None:
            start = int(start)
            if start < 1:
                start = 1
            return reader.get_sequence(chrom, start)
        else:
            s = max(1, int(start))
            e = int(end)
            if e < s:
                # 保护：若 end < start，返回单碱基（尝试）
                return reader.get_sequence(chrom, s)
            return reader.get_sequence(chrom, s, e)

    def highlight_in_sequence(seq, indices):
        """
        在 seq 字符串中，把索引集合 indices（0-based）对应的碱基用 [X] 包起。
        支持多个索引；若索引越界则忽略。
        返回两个字符串：带标记的字符串和原始序列字符串。
        """
        if not seq:
            return seq, seq

        chars = list(seq)
        # 去重并排序，从小到大处理
        inds = sorted(set(i for i in indices if 0 <= i < len(chars)))

        # 生成带标记的字符串
        out = []
        for i, ch in enumerate(chars):
            if i in inds:
                out.append(f'[{ch}]')
            else:
                out.append(ch)

        highlighted_seq = ''.join(out)
        original_seq = seq  # 原始序列

        return highlighted_seq, original_seq

    # ----- locate left -----
    left_chromo = left_loc = left_base = get_type = ref = alt = None
    if left_region == "cds":
        left_raw = int(cdna["left"]["raw"])
        if left_raw > np.max(cds[:, 8]):
            return None, None
        left_chromo, left_loc, left_base = cds_loc(left_raw, cds, strand)
        print(left_loc)
        get_type, chrom, loc, left_base, right_base, end, ref, alt, original_count = see_tandem_repeat_essence(left_chromo, left_loc, cdna, strand)

        if original_count != cdna["repeat_count"]:
            print("!!!!!!!", loc, left_base, right_base, ref, alt)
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
        print("left_loc", left_loc)
        if cdna["left"]["offset_sign"] == "+":
            shift_temp = int(cdna["left"]["offset"])
        elif cdna["left"]["offset_sign"] == "-":
            shift_temp = int(-(cdna["left"]["offset"]))

        get_type, chrom, loc, left_base, right_base, end, ref, alt, original_count = see_tandem_repeat_essence(left_chromo, left_loc, cdna, strand, shift=shift_temp)

        if original_count == cdna["repeat_count"]:
            return None, None

        print("***", left_loc, left_base, right_base, ref, alt)


    elif left_region == "5_prime":
        left_base_idx = int(cdna["left"]["base"])
        left_chromo, left_loc, left_base = prime_5_loc(mrna, left_base_idx, pie5, cdna["left"]["offset_sign"], cdna["left"]["offset"], strand)

        print(left_base)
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

    # 打印 left 单位点与 3bp 上下文（左右各1nt）
    left_single = safe_get_seq(left_chromo, left_loc)
    l_ctx_start = max(1, int(left_loc) - 3)
    l_ctx_end = int(left_loc) + 3
    left_ctx = safe_get_seq(left_chromo, l_ctx_start, l_ctx_end)
    # highligh center (在上下文中的索引)
    left_idx_in_ctx = int(left_loc) - l_ctx_start
    left_ctx_hl_h, left_ctx_hl = highlight_in_sequence(left_ctx, [left_idx_in_ctx])


    print([1, left_chromo, int(left_loc), left_base, pro_change, left_ctx_hl, ref, alt])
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
        # substitution 类变异
        if cdna["class"] == "substitution":
            # -------------------- CDS --------------------
            if cdna["left"]["region"] == "cds":
                cdna["left"]["raw"] = int(cdna["left"]["raw"])
                # 检查 cDNA 位置是否超过 CDS 总长度（cds[:,8] 存放 cDNA end）
                if cdna["left"]["raw"] > np.max(cds[:, 8].astype(int)):
                    return None
                else:
                    # 找到包含该 cDNA 位置的 CDS 段（假设 find_intervals_containing 返回索引）
                    intervals_index = find_intervals_containing(cdna["left"]["raw"], cds[:, -2:].tolist(), return_index=True)[0]
                    if intervals_index is None:
                        return None
                    # 在该段内的偏移（从该段的 cDNA-start 开始计数）
                    move_loc = cdna["left"]["raw"] - int(cds[intervals_index, 7])
                    # 对于负链：基因组坐标 = CDS_segment_genomic_end - move_loc
                    cds_location = int(cds[intervals_index, 5]) - move_loc
                    # 取基因组碱基并互补得到转录本方向上的碱基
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
                    # 在负链上，cDNA 基于段内定位：基因组坐标 = segment_end - move_loc
                    cds_location = int(cds[intervals_index, 5]) - move_loc

                    # 注意：对于 intronic offset，'+' 和 '-' 的方向要反过来理解（相对于基因组坐标）
                    # 在 transcript 意义上：'+' => downstream (toward 3' of transcript)
                    # 对于负链，downstream 对应基因组坐标减小，因此 '+' -> cds_location - offset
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
                        # '-' 表示向上游 (transcript 上游)，对于负链基因组坐标应增大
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
                # 这里假定 pie5 的结构和正链处理一致（pie5[0] 为某个长度指标，pie5[2] 为基准坐标）
                if cdna["left"]["offset"]:
                    cdna["left"]["offset"] = int(cdna["left"]["offset"])
                    if cdna["left"]["offset_sign"] == "-":
                # 对负链采用与正链对称的换算：正链使用 pie5[2] - base + 1 -> 负链反过来
                        pie5_location = int(pie5[1]) + cdna["left"]["base"] + cdna["left"]["offset"] - 1
                    if cdna["left"]["offset_sign"] == "+":
                # 对负链采用与正链对称的换算：正链使用 pie5[2] - base + 1 -> 负链反过来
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
                # 对负链采用与正链对称的换算：正链使用 pie3[2] + base - 1 -> 负链则减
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
    筛选出在 df_np 中存在 'mRNA' 的 NM 名称。

    参数：
        df_np: numpy.ndarray
            数据表，至少包含三列：NM 名称、基因名、类型（如 'mRNA', 'exon', 'CDS' 等）

    返回：
        valid_nm: list
            包含至少一个 'mRNA' 项的 NM 名称列表
    """
    nm_names = np.unique(df_np[:, 0])  # 所有 NM 名称
    valid_nm = []

    for nm in nm_names:
        rows = df_np[df_np[:, 0] == nm]
        if np.any(rows[:, 2] == 'mRNA'):  # 检查是否有 mRNA
            valid_nm.append(nm)

    return valid_nm

def find_cDNA_location(df,cdna_info, NM_input):

    df_np = np.array(df)
    print("df_np", df_np)
    valid_nm = filter_nm_with_mrna(df_np)
    NM_name = sorted(valid_nm)
    results = []
    for nm in NM_name:
        if NM_input != None:
            if nm.split(".")[0] != NM_input.split(".")[0]:
                continue
        index = np.where(df_np[:,0]==nm)[0]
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
            print(mRna_seq)
            print("CDS_seq", CDS_seq)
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

            print("CDS", CDS_seq, "pie_5", pie_5)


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
    根据蛋白质变体字符串推断可能的核苷酸变化

    参数:
    protein_variant: 字符串，格式为"单字母+数字+单字母"或"三字母+数字+三字母"
                    例如: "D123E", "Asp123Glu"

    返回:
    可能的cDNA变化列表
    """
    # 氨基酸三字母到单字母的映射
    aa_three_to_one = {
        'Ala': 'A', 'Arg': 'R', 'Asn': 'N', 'Asp': 'D', 'Cys': 'C',
        'Glu': 'E', 'Gln': 'Q', 'Gly': 'G', 'His': 'H', 'Ile': 'I',
        'Leu': 'L', 'Lys': 'K', 'Met': 'M', 'Phe': 'F', 'Pro': 'P',
        'Ser': 'S', 'Thr': 'T', 'Trp': 'W', 'Tyr': 'Y', 'Val': 'V',
        'Ter': '*', 'Stop': '*'
    }

    if chrom != "MT":
        # 遗传密码表：氨基酸到可能的密码子
        aa_to_codons = {
            'A': ['GCT', 'GCC', 'GCA', 'GCG'],  # 丙氨酸
            'R': ['CGT', 'CGC', 'CGA', 'CGG', 'AGA', 'AGG'],  # 精氨酸
            'N': ['AAT', 'AAC'],  # 天冬酰胺
            'D': ['GAT', 'GAC'],  # 天冬氨酸
            'C': ['TGT', 'TGC'],  # 半胱氨酸
            'E': ['GAA', 'GAG'],  # 谷氨酸
            'Q': ['CAA', 'CAG'],  # 谷氨酰胺
            'G': ['GGT', 'GGC', 'GGA', 'GGG'],  # 甘氨酸
            'H': ['CAT', 'CAC'],  # 组氨酸
            'I': ['ATT', 'ATC', 'ATA'],  # 异亮氨酸
            'L': ['TTA', 'TTG', 'CTT', 'CTC', 'CTA', 'CTG'],  # 亮氨酸
            'K': ['AAA', 'AAG'],  # 赖氨酸
            'M': ['ATG'],  # 甲硫氨酸
            'F': ['TTT', 'TTC'],  # 苯丙氨酸
            'P': ['CCT', 'CCC', 'CCA', 'CCG'],  # 脯氨酸
            'S': ['TCT', 'TCC', 'TCA', 'TCG', 'AGT', 'AGC'],  # 丝氨酸
            'T': ['ACT', 'ACC', 'ACA', 'ACG'],  # 苏氨酸
            'W': ['TGG'],  # 色氨酸
            'Y': ['TAT', 'TAC'],  # 酪氨酸
            'V': ['GTT', 'GTC', 'GTA', 'GTG'],  # 缬氨酸
            '*': ['TAA', 'TAG', 'TGA'],
            'X': ['TAA', 'TAG', 'TGA']# 终止密码子
        }
    else:
        aa_to_codons = {
    'A': ['GCT', 'GCC', 'GCA', 'GCG'],                   # Ala
    'R': ['CGT', 'CGC', 'CGA', 'CGG'],                   # Arg（注意：线粒体中 AGA/AGG 是终止，不属于 Arg）
    'N': ['AAT', 'AAC'],                                 # Asn
    'D': ['GAT', 'GAC'],                                 # Asp
    'C': ['TGT', 'TGC'],                                 # Cys
    'E': ['GAA', 'GAG'],                                 # Glu
    'Q': ['CAA', 'CAG'],                                 # Gln
    'G': ['GGT', 'GGC', 'GGA', 'GGG'],                   # Gly
    'H': ['CAT', 'CAC'],                                 # His
    'I': ['ATT', 'ATC'],                                 # Ile（线粒体 ATA→Met，不属于 Ile）
    'L': ['TTA', 'TTG', 'CTT', 'CTC', 'CTA', 'CTG'],     # Leu
    'K': ['AAA', 'AAG'],                                 # Lys
    'M': ['ATG', 'ATA'],                                 # Met（线粒体 ATA→Met）
    'F': ['TTT', 'TTC'],                                 # Phe
    'P': ['CCT', 'CCC', 'CCA', 'CCG'],                   # Pro
    'S': ['TCT', 'TCC', 'TCA', 'TCG', 'AGT', 'AGC'],     # Ser
    'T': ['ACT', 'ACC', 'ACA', 'ACG'],                   # Thr
    'W': ['TGG', 'TGA'],                                 # Trp（线粒体 TGA→Trp）
    'Y': ['TAT', 'TAC'],                                 # Tyr
    'V': ['GTT', 'GTC', 'GTA', 'GTG'],                   # Val
    '*': ['TAA', 'TAG', 'AGA', 'AGG'],                   # 线粒体终止（注意：TGA 属于 Trp，不是终止）
                        }

    # 解析输入
    original_aa = None
    position = None
    new_aa = None

    # 尝试匹配三字母格式 (如 "Asp123Glu")
    import re
    three_letter_pattern = r'([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2})'
    match = re.match(three_letter_pattern, protein_variant)

    if match:
        original_aa_three = match.group(1)
        position = int(match.group(2))
        new_aa_three = match.group(3)

        # 转换为单字母
        original_aa = aa_three_to_one.get(original_aa_three)
        new_aa = aa_three_to_one.get(new_aa_three)
    else:
        # 尝试匹配单字母格式 (如 "D123E")
        one_letter_pattern = r'([A-Z*])(\d+)([A-Z*])'
        match = re.match(one_letter_pattern, protein_variant)

        if match:
            original_aa = match.group(1)
            position = int(match.group(2))
            new_aa = match.group(3)

    if not original_aa or not new_aa or not position:
        return ["无法解析输入格式"]

    # 计算cDNA位置 (蛋白质位置 * 3)
    cdna_position = position * 3

    # 获取原始氨基酸和新氨基酸的所有可能密码子
    original_codons = aa_to_codons.get(original_aa, [])
    new_codons = aa_to_codons.get(new_aa, [])

    if not original_codons or not new_codons:
        return ["无效的氨基酸代码"]

    # 找出所有可能的单核苷酸变化
    possible_variants = []

    for orig_codon in original_codons:
        for new_codon in new_codons:
            # 检查两个密码子之间是否只有一个核苷酸不同
            differences = sum(1 for i in range(3) if orig_codon[i] != new_codon[i])

            if differences == 1:
                # 找到不同的位置
                for i in range(3):
                    if orig_codon[i] != new_codon[i]:
                        # 计算在cDNA中的确切位置
                        exact_position = cdna_position - 2 + i
                        variant = f"c.{exact_position}{orig_codon[i]}>{new_codon[i]}"
                        possible_variants.append(variant)

    # 去重并排序
    possible_variants = sorted(list(set(possible_variants)))

    return possible_variants if possible_variants else ["没有找到可能的单核苷酸变化"]


def final_confirm(df_data, gene_symbol):
    related_genes = gene_name_search(gene_symbol)
    related_genes = [related_genes[0][1]] + related_genes[0][2]
    df_data_NM = df_data["Transcript"]
    see_gff = pd.read_csv("./refactored_gff_simple.txt", sep=" ")

    # 筛选逻辑
    filtered_transcripts = []
    for transcript_id in df_data_NM:
        # 在GFF中查找该转录本ID
        gff_match = see_gff[see_gff["transcript_id"] == transcript_id]
        if not gff_match.empty:
            gene_symbol_in_gff = gff_match["GeneSymbol"].iloc[0]
            # 检查基因符号是否在相关基因列表中
            if gene_symbol_in_gff in related_genes:
                filtered_transcripts.append(transcript_id)

    # 返回包含筛选后转录本的完整数据框
    result_df = df_data[df_data["Transcript"].isin(filtered_transcripts)]
    return result_df


def convert_protein_mutation(mutation):
    """
    将单字母蛋白质突变表示转换为三字母形式

    参数:
        mutation: str, 蛋白质突变表示，如 "E847K" 或 "K456*"

    返回:
        list: 所有可能的三字母形式列表
    """
    # 单字母到三字母氨基酸代码映射
    aa_map = {
        'A': 'Ala', 'R': 'Arg', 'N': 'Asn', 'D': 'Asp', 'C': 'Cys',
        'Q': 'Gln', 'E': 'Glu', 'G': 'Gly', 'H': 'His', 'I': 'Ile',
        'L': 'Leu', 'K': 'Lys', 'M': 'Met', 'F': 'Phe', 'P': 'Pro',
        'S': 'Ser', 'T': 'Thr', 'W': 'Trp', 'Y': 'Tyr', 'V': 'Val',
        '*': ['Stop', 'Ter'], 'X': ['Stop', 'Ter']  # 终止密码子有两种表示
    }

    # 使用正则表达式解析突变格式
    # 匹配模式：字母 + 数字 + 字母/*
    match = re.match(r'^([A-Z])(\d+)([\*A-Z])$', mutation.upper())

    if not match:
        print("格式不符合简写密码子命名规则")
        return [mutation]

    original_aa = match.group(1)
    position = match.group(2)
    mutated_aa = match.group(3)

    # 验证氨基酸代码
    if original_aa not in aa_map or mutated_aa not in aa_map:
        raise ValueError(f"无效的氨基酸代码: {original_aa} 或 {mutated_aa}")

    # 获取原始氨基酸的三字母代码
    original_aa_three = aa_map[original_aa]

    # 获取突变后氨基酸的三字母代码
    mutated_aa_three = aa_map[mutated_aa]

    results = []

    # 如果是终止密码子，返回两种可能的表示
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
        # 普通 missense 突变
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
            # 方法2: 如果key后面可能有其他字符(如~)，使用包含匹配
            protein_match = df_data[df_data["Protein"].str.contains(protein_input, na=False)]

    return protein_match


def normalize_hgvs_c_dot(c_dot: str) -> Tuple[str, Optional[str]]:
    """
    返回: (normalized_c_dot, tail_sequence_or_None)
    """

    s = c_dot.strip()

    # --- 新增：把 '-->' 或 '->'（可能带空格）规范成 '>'（处理 c.1138-2A-->G / c.88A-->G 等） ---
    # 例如 "c.1138-2A-->G" -> "c.1138-2A>G"
    # 使用 \s* 匹配前后可能的空白，--?> 会匹配 "->" 和 "-->"
    s = re.sub(r'\s*--?>\s*', '>', s)

    # === Step 0: 处理带特殊标记（+, -, *）的数字长度删除/重复 ===
    # 例: c.392+4del4 -> c.392+4_392+7del
    # 例: c.392-8del4 -> c.392-8_392-5del
    # 例: c.-188del5 -> c.-188_-184del
    # 例: c.*66del4 -> c.*66_*69del
    m_special_len = re.match(r'^c\.([-*]?\d+[+-]?\d*)(del|dup)(\d+)$', s)
    if m_special_len:
        pos_str = m_special_len.group(1)  # 位置字符串，如"392+4"、"-188"、"*66"
        tag = m_special_len.group(2)  # del/dup
        length = int(m_special_len.group(3))

        # 解析位置字符串
        m_pos = re.match(r'^([-*]?)(\d+)([+-]?)(\d*)$', pos_str)
        if m_pos:
            prefix = m_pos.group(1)  # 可能为"", "-", "*"
            num1 = int(m_pos.group(2))
            separator = m_pos.group(3)  # 可能为"", "+", "-"
            num2 = m_pos.group(4)  # 可能为""或数字字符串

            if separator and num2:  # 形如"392+4"或"392-8"
                # 处理相对位置
                start_num2 = int(num2)
                end_num2 = start_num2 + length - 1
                if separator == '+':
                    # c.392+4del4 -> c.392+4_392+7del
                    normalized = f'c.{num1}+{start_num2}_{num1}+{end_num2}{tag}'
                else:  # separator == '-'
                    # c.392-8del4 -> c.392-8_392-5del
                    normalized = f'c.{num1}-{start_num2}_{num1}-{end_num2}{tag}'
            else:  # 形如"-188"或"*66"
                # 处理绝对位置（带前缀）
                end_num1 = num1 + length - 1
                if prefix:
                    # c.-188del5 -> c.-188_-184del
                    # c.*66del4 -> c.*66_*69del
                    normalized = f'c.{prefix}{num1}_{prefix}{end_num1}{tag}'
                else:
                    # 普通情况，实际上不应该到这里，因为Step D会处理
                    normalized = f'c.{num1}_{end_num1}{tag}'

            return normalized, None

    # === Step A: 精确处理 区间 + delSEQ insSEQ ===
    # 例: c.900_905delGTAAAinsG -> c.900_905delinsG, tail="GTAAA"
    m_delins_range = re.match(r'^(c\.\d+_\d+)del([A-Za-z]+)ins([A-Za-z]+)$', s)
    if m_delins_range:
        range_part = m_delins_range.group(1)
        del_seq = m_delins_range.group(2)
        ins_seq = m_delins_range.group(3)
        normalized = f"{range_part}delins{ins_seq}"
        return normalized, del_seq

    # === Step B: 处理旧规则 del<seq>ins → delins ===
    # 例: c.10del3insA → c.10delins
    if 'del' in s and 'ins' in s:
        s2 = re.sub(r'del[a-zA-Z0-9]+ins', 'delins', s)
        if s2 != s:
            return s2, None

    # === Step C: 已存在 delins → 不做处理 ===
    if 'delins' in s:
        return s, None

    # === Step D: 处理数字长度 del/dup（如 c.420del9) ===
    m_numeric_len = re.match(r'^c\.(\d+)(del|dup)(\d+)$', s)
    if m_numeric_len:
        start = int(m_numeric_len.group(1))
        tag = m_numeric_len.group(2)  # del/dup
        length = int(m_numeric_len.group(3))
        end = start + length - 1
        normalized = f'c.{start}_{end}{tag}'
        return normalized, None

    # === Step E: 处理区间 + delSEQ / dupSEQ （SEQ 为字母）===
    m_range_seq = re.match(r'^(c\.\d+_\d+)(del|dup)([A-Za-z]+)$', s)
    if m_range_seq:
        range_part = m_range_seq.group(1)
        tag = m_range_seq.group(2)
        seq = m_range_seq.group(3)
        normalized = f'{range_part}{tag}'
        return normalized, seq

    # === Step F: 常规 tail 截断 ===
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
    判断 protein 是否符合以下任一格式:
    1) 单大写氨基酸字母或*或X
       或 单大写氨基酸字母/ * / X + 数字 + 单大写氨基酸字母/ * / X

    2) 三字母氨基酸名/Stop/Ter
       或 三字母氨基酸名/Stop/Ter + 数字 + 三字母氨基酸名/Stop/Ter
    """

    # 标准的氨基酸三字母缩写列表
    three_letter_amino_acids = [
        "Ala", "Arg", "Asn", "Asp", "Cys", "Gln", "Glu", "Gly", "His", "Ile",
        "Leu", "Lys", "Met", "Phe", "Pro", "Ser", "Thr", "Trp", "Tyr", "Val",
        "Sec", "Pyl",  # 特殊的
        "Stop", "Ter"  # 终止密码子
    ]

    # 格式 1：单字母氨基酸或 * 或 X
    pattern_single = r"(?:[A-Z\*X])(?:\d+(?:[A-Z\*X]))?$"

    # 格式 2：仅允许标准的三字母氨基酸名
    # 创建三字母的正则表达式模式
    three_letter_pattern = "|".join(three_letter_amino_acids)
    pattern_three = rf"(?:{three_letter_pattern})(?:\d+(?:{three_letter_pattern}))?$"

    full_pattern = rf"^(?:{pattern_single}|{pattern_three})$"

    return re.fullmatch(full_pattern, pattern, re.IGNORECASE) is not None

def extract_first_amino_acid(hgvs_variant):
    """
    从HGVS格式的蛋白质变异描述中提取第一个氨基酸及其位置
    单字母缩写自动转换为三字母缩写
    """

    # 单字母到三字母氨基酸缩写映射表
    aa_map = {
        'A': 'Ala', 'R': 'Arg', 'N': 'Asn', 'D': 'Asp', 'C': 'Cys',
        'Q': 'Gln', 'E': 'Glu', 'G': 'Gly', 'H': 'His', 'I': 'Ile',
        'L': 'Leu', 'K': 'Lys', 'M': 'Met', 'F': 'Phe', 'P': 'Pro',
        'S': 'Ser', 'T': 'Thr', 'W': 'Trp', 'Y': 'Tyr', 'V': 'Val',
        'X': 'Ter', '*': 'Ter'
    }

    # 特殊情况处理：如果是fs（移码突变），需要特殊处理
    if 'fs' in hgvs_variant:
        parts = hgvs_variant.split('fs')[0]

        # 处理单字母氨基酸情况
        if len(parts) > 0 and parts[0].isalpha() and parts[0].isupper():
            # 提取氨基酸和数字
            i = 0
            while i < len(parts) and parts[i].isalpha():
                i += 1

            amino_acid = parts[:i]
            position = ''
            j = i
            while j < len(parts) and parts[j].isdigit():
                position += parts[j]
                j += 1

            # 转换单字母缩写
            if len(amino_acid) == 1:
                return aa_map.get(amino_acid, amino_acid) + position
            else:
                return amino_acid + position

    # 查找第一个数字位置
    first_digit_pos = -1
    for i, char in enumerate(hgvs_variant):
        if char.isdigit():
            first_digit_pos = i
            break

    if first_digit_pos == -1:
        return hgvs_variant

    # 查找氨基酸部分（数字之前的所有字母）
    amino_acid_end = first_digit_pos
    amino_acid_start = amino_acid_end - 1

    # 向前查找所有连续的大写字母（可能包含后续小写字母）
    while amino_acid_start >= 0 and hgvs_variant[amino_acid_start].isalpha():
        amino_acid_start -= 1

    amino_acid_start += 1
    amino_acid = hgvs_variant[amino_acid_start:amino_acid_end]

    # 提取位置数字
    position_start = first_digit_pos
    position_end = position_start

    while position_end < len(hgvs_variant) and hgvs_variant[position_end].isdigit():
        position_end += 1

    position = hgvs_variant[position_start:position_end]

    # 如果氨基酸是单字母，转换为三字母
    if len(amino_acid) == 1 and amino_acid in aa_map:
        amino_acid = aa_map[amino_acid]

    return amino_acid + position

def get_diff(ref: str, alt: str):
    """
    返回 ref 与 alt 的差异部分（只返回一个，不为空的那个）。
    如果 ref_diff 和 alt_diff 都为空，则返回 ""。
    """
    # 快速处理
    if ref == alt:
        return ""

    if not ref:
        return alt
    if not alt:
        return ref

    # 左侧最长公共前缀
    i = 0
    min_len = min(len(ref), len(alt))
    while i < min_len and ref[i] == alt[i]:
        i += 1

    # 右侧最长公共后缀
    j = 0
    while j < (len(ref) - i) and j < (len(alt) - i) and ref[-(j + 1)] == alt[-(j + 1)]:
        j += 1

    # 取中间不同部分
    ref_diff = ref[i: len(ref) - j] if (len(ref) - j) > i else ""
    alt_diff = alt[i: len(alt) - j] if (len(alt) - j) > i else ""

    # 返回唯一不为空的那个
    if ref_diff:
        return ref_diff
    if alt_diff:
        return alt_diff

    return ""

def clean_c_format(s: str) -> str:
    """
    检查 input 字符串是否为 c.[] 或 c.() 格式，如果是，去掉括号。
    例子:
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
    检查 input 字符串是否为 p.[] 或 p.() 格式，如果是，去掉括号。
    例子:
    p.[123] -> p.123
    p.(ttt) -> p.ttt
    """
    if s.startswith("[") and s.endswith("]"):
        return s[1:-1]
    if s.startswith("(") and s.endswith(")"):
        return s[1:-1]
    return s

def compare_sequences(a: str, b: str):
    # 寻找最长公共子串（Longest Common Substring）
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

    # 最长公共子串
    common = a[end_pos_a - length: end_pos_a]

    # 在 A 和 B 里找到公共子串的位置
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
    从输入的数据结构中提取所有 cdna_predictions 的 description 字段
    """
    if not data:
        return []

    item = data[0]  # 因为你的示例是一个只有一个元素的 list
    predictions = item.get("cdna_predictions", [])

    return [p.get("description") for p in predictions if "description" in p]


def fast_find_gene(genesymbol):
    cff = pd.read_csv("./refactored_gff_simple.txt", sep=" ")

    # 过滤 GeneSymbol 匹配的行
    match = cff[cff["GeneSymbol"] == genesymbol]

    if match.empty:
        return None  # 或者 raise Exception("Gene not found")

    # 返回第一行的 chromosome 列
    return match.iloc[0]["chromosome"]

def fast_find_gene_start_end_strand(genesymbol):
    cff = pd.read_csv("./refactored_gff_simple.txt", sep=" ")

    # 过滤 GeneSymbol 匹配的行
    match = cff[cff["GeneSymbol"] == genesymbol]

    if match.empty:
        return None  # 或者 raise Exception("Gene not found")

    # 返回第一行的 chromosome 列
    return match.iloc[0]["strand"], match.iloc[0]["start"], match.iloc[0]["end"]

def hg19_to_hg38(chrom, pos_1based):
    """
    chrom: 'chr1'
    pos_1based: int
    """
    lo = LiftOver("hg19ToHg38.over.chain.gz")
    res = lo.convert_coordinate(chrom, pos_1based - 1)
    if not res:
        return None
    chr38, pos38_0based, strand, _ = res[0]
    return chr38, pos38_0based + 1, strand

def is_outside_range(start, end, range_start, range_end):
    """
    判断 [start, end] 是否完全在 [range_start, range_end] 之外
    """
    return end < range_start or start > range_end

def fast_find_gene_pos_range(genesymbol, g_dna_json):
    """
    判断 genesymbol 对应的基因起始位点(start)
    与 start_input 是否处于同一数量级（10 的指数相同）

    返回:
        True / False
    """

    start_input = g_dna_json["start_position"]

    end_input = g_dna_json["end_position"]

    gene_info = pd.read_csv("./extracted_genes.tsv", sep="\t")

    # 获取 gene 起始位置
    rows = gene_info[gene_info["GeneSymbol"] == genesymbol]
    if rows.empty:
        return False

    genesymbol_start = int(rows["start"].iloc[0])

    genesymbol_end = int(rows["end"].iloc[0])


    start_input = int(start_input)

    # 非正数无法定义数量级
    if genesymbol_start <= 0 or start_input <= 0:
        return False

    # 比较数量级（10 的指数）
    magnitude_gene = int(math.log10(genesymbol_start))
    magnitude_input = int(math.log10(start_input))

    magnitude_ = magnitude_gene == magnitude_input
    print("genesymbol_start", genesymbol_start, "genesymbol_end", genesymbol_end)
    print("position in", start_input)
    if magnitude_:
        # start_input ~ end_input 完全不在 gene 区间内
        if is_outside_range(start_input, end_input, genesymbol_start, genesymbol_end):
            chromosome = rows["chromosome"].iloc[0]

            print("Before liftover:", start_input, end_input)

            start_input = hg19_to_hg38(f"chr{chromosome}", start_input)[1]
            end_input = hg19_to_hg38(f"chr{chromosome}", end_input)[1]

            if start_input is None or end_input is None:
                print("liftover failed or returned empty for start/end; keeping original coordinates")
                return magnitude_, g_dna_json

            suffix = get_variant_suffix(g_dna_json["variant_string"])

            if start_input == end_input:
                new_variant_string = f"g.{start_input}{suffix}"
            else:
                new_variant_string = f"g.{start_input}_{end_input}{suffix}"

            print("After liftover:", start_input, end_input)
            new_json = copy.deepcopy(g_dna_json)
            new_json["variant_string"] = new_variant_string
            new_json["start_position"] = start_input
            new_json["end_position"] = end_input

            return magnitude_, new_json

    return magnitude_, g_dna_json



def correct_variant_string(v):
    """
    v: dict, 包含 variant_string, start_position, end_position 等字段
    自动修正 variant_string 中的位置数字为 start_position / end_position

    适配以下格式：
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

    # 匹配所有 HGVS 位置格式中的数字
    # 捕获两类模式：
    # 1. 单点： m.555X>Y, m.555dup, m.555del, m.555delins...
    # 2. 范围： m.555_556dup, m.555_556delinsXYZ
    #
    # 正则说明：
    # (?<=m\.) 保证数字只在 m. 后出现，不会替换别处
    # (\d+)(?:_(\d+))?  捕获 start_position， 可选捕获 end_position
    pattern = r"(?<=m\.)(\d+)(?:_(\d+))?"

    def repl(match):
        left = int(match.group(1))
        right = match.group(2)
        if right:
            right = int(right)
            # 对范围变异用传入的 start_position、end_position 直接替换
            return f"{start}_{end}"
        else:
            # 单点变异
            return f"{start}"

    new_s = re.sub(pattern, repl, s)

    return new_s

def get_variant_suffix(variant_string: str) -> str:
    """
    从 HGVS-like 的变异字符串中提取“数字后面的部分”（尾缀）。
    返回坐标部分之后的子串；若找不到数字，返回原串的空尾部（'' 或剩余内容）。

    Examples:
      'g.80811266_81194921del' -> 'del'
      'g.80811266G>T'           -> 'G>T'
      'g.80811266_80811267insGGT' -> 'insGGT'
      'g.80811266GA[2]'         -> 'GA[2]'
    """
    if variant_string is None:
        return ''
    s = variant_string.strip()

    # 尝试匹配开头的可选前缀（例如 g. 或 c.）和坐标：数字或数字_数字
    m = re.match(r'^[A-Za-z]*\.?\d+(?:_\d+)?', s)
    if m:
        return s[m.end():]
    # 兜底：若开头没有匹配到（例如字符串格式不规则），查找第一个数字序列并返回其后内容
    m2 = re.search(r'\d+(?:_\d+)?', s)
    if m2:
        return s[m2.end():]
    # 若完全没有数字，返回空字符串（也可以选择返回 s 本身）
    return ''


def parse_variant_change(change: str) -> dict:
    """
    解析变异描述字符串，如:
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

    # 未识别
    return {
        "type": "unknown",
        "ref": None,
        "alt": None,
        "raw": change
    }

def build_variant_suffix(info: dict) -> str:
    """
    根据 parse_variant_change 产生的 dict
    重建变异 suffix 字符串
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
    # 初始化内部变量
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
        print(g_DNA_input_json)
        if genesymbol != None:
            key, g_DNA_input_json = fast_find_gene_pos_range(genesymbol, g_DNA_input_json)
            if key == False:
                g_DNA_normalize = find_g(genesymbol, g_DNA_input_json)
                print(g_DNA_normalize)

    if m_DNA_input != None:
        if len(m_DNA_input.split("."))<2:
            if m_DNA_input[0] != "m":
                m_DNA_input = "m." + m_DNA_input
        m_DNA_input_json = classify_m_variant(m_DNA_input)

        m_DNA_normalize, genesymbol = find_m(m_DNA_input_json, m_DNA_input)
        print(m_DNA_normalize)
    if protein != None:
        if is_valid_protein(protein):
            if chromosome != None:
                result = infer_variant_from_protein(protein, chromosome)
        else:
            protein_parser = ProteinVariantParser(chromosome)
            protein_result_json = protein_parser.process_variants_to_json([protein])
            result = extract_descriptions(protein_result_json)
            print(result)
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
                    cDNA_input=cDNA_input,  # 处理所有cDNA
                    genesymbol=genesymbol,
                    NM_input=NM_input,
                    tail=tail,
                    protein=protein,
                    protein_result_json=protein_result_json,

                    # 传入helper函数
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

            # 将所有 DataFrame 合并成一个
            if df_list != []:
                combined_df = pd.concat(df_list, ignore_index=True)
                # 这里可以对 combined_df 进行进一步处理或保存
                print(combined_df.to_string())
                print(f"合并后的 DataFrame 形状: {combined_df.shape}")
            else:

                print("没有生成任何 DataFrame")
                if genesymbol != None:
                    combined_df = pd.DataFrame()  # 创建空 DataFrame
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
                        # 这里可以对 combined_df 进行进一步处理或保存
                        print(f"合并后的 DataFrame 形状: {combined_df.shape}")
                        print(combined_df.to_string())

        else:
            print("You are supper man!")


    if g_DNA_input != None and genesymbol == None:
        if chromosome != None:
            print("g_DNA_input_json", g_DNA_input_json)
            df = process_gdna_input(g_DNA_input_json, results_list, genesymbol, chromosome, reader, get_variant_suffix,
                                    parse_variant_change, find_transcripts_by_genesymbol, find_transcripts_by_region,
                                    reverse_complement, normalize_variant, final_confirm)

            print(df.to_string())


    if df is not None:
        return filter_df_start_end(df)
    elif combined_df is not None:
        return filter_df_start_end(combined_df)
    elif results_list:
        # 如果 results_list 非空，可考虑将其转为 DataFrame 或直接返回列表
        results_list = pd.DataFrame(results_list)
        return filter_df_start_end(results_list)  # 假设可转换
    else:
        return None



reader = FastaReader("./chromosome")
# 使用示例
if __name__ == "__main__":
    # 示例1: 搜索单个基因
##MT-ND6 ; mutation: m.14351T
    result_df = normalize_variant_final(
        genesymbol="LDLR",
        protein="p.Asp129Gly"
    )
    if result_df is not None:
        print(result_df.to_string())
