import json
from api_get_seq_information_cmd import get_gff, define_cdna_range, seq_to_c
import numpy as np
from api_find_position_acid import FastaReader, find_tcg_repeats
import subprocess
import re
from run_function_new import normalize_variant_final
import pandas as pd
import threading
from concurrent.futures import ProcessPoolExecutor, as_completed
from tqdm import tqdm  # 需要安装：pip install tqdm
import os
import time
import argparse
from iscn_parser import parse_iscn_to_df

def add_sign_to_location(v_nlp_loc, sign):
    """
    在V_NLP_Loc格式的坐标数字前添加符号（+或-）

    参数:
        v_nlp_loc: 格式如 "HBB|intron|2|844|snv_C>A" 的字符串
        sign: 要添加的符号，应为 '+' 或 '-'

    返回:
        修改后的字符串，如 "HBB|intron|2|+844|snv_C>A"
    """
    if sign not in ('+', '-'):
        raise ValueError("符号必须是 '+' 或 '-'")

    parts = v_nlp_loc.split('|')
    # 坐标位置是第4个字段（索引3）
    parts[3] = f"{sign}{parts[3]}"
    return '|'.join(parts)

def get_transcript_to_exons(df):
    """
    从 DataFrame 构建一个字典：transcript_id -> list of [start, end] 外显子区间
    假设 df 包含 'TranscriptID' 和 'exon_ranges' 列
    """
    from collections import defaultdict

    transcript_exons = defaultdict(list)
    for _, row in df.iterrows():
        transcript_id = row['TranscriptID']
        exon_ranges = row['exon_ranges']
        if isinstance(exon_ranges, list):
            for r in exon_ranges:
                if isinstance(r, (list, tuple)) and len(r) == 2:
                    # 确保转换为整数，避免类型问题
                    start, end = int(r[0]), int(r[1])
                    transcript_exons[transcript_id].append((start, end))

    # 为每个转录本去重并排序
    for tid in transcript_exons:
        # 去重（转换为元组后使用集合）
        unique = list(set(transcript_exons[tid]))
        # 按起始位置排序
        unique.sort(key=lambda x: x[0])
        transcript_exons[tid] = unique

    return dict(transcript_exons)

def point_in_transcript_exons(point, exons):
    """判断点是否在给定的外显子区间列表（已排序）中"""
    for start, end in exons:
        if point < start:
            # 由于区间已排序，若点小于当前区间起点，后续区间起点更大，直接返回 False
            return False
        if start <= point <= end:
            return True
    return False


def find_letter_del(gga: str, ga: str) -> str:
    """
    分析 GGA 和 GA 之间的字母差异，返回相差的字母

    参数:
        gga: 较长的字符串 (如 "GGA")
        ga: 较短的字符串 (如 "GA")

    返回:
        相差的字母
    """
    # 确保 gga 比 ga 长
    if len(gga) <= len(ga):
        raise ValueError("第一个参数应该比第二个参数长")

    # 将字符串转换为列表以便比较
    gga_list = list(gga)
    ga_list = list(ga)

    # 方法1: 使用集合的差集
    diff_set = set(gga_list) - set(ga_list)
    if len(diff_set) == 1:
        return diff_set.pop()

    # 方法2: 如果集合方法不适用（因为可能有重复字母），逐个字符比较
    gga_count = {}
    ga_count = {}

    # 统计每个字母的出现次数
    for char in gga_list:
        gga_count[char] = gga_count.get(char, 0) + 1

    for char in ga_list:
        ga_count[char] = ga_count.get(char, 0) + 1

    # 找出出现次数不同的字母
    for char, count in gga_count.items():
        if ga_count.get(char, 0) < count:
            return char

    # 方法3: 如果以上方法都不行，按位置比较
    for i in range(len(gga)):
        if i >= len(ga) or gga[i] != ga[i]:
            return gga[i]

    raise ValueError("未找到差异的字母")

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

    # 一字母到三字母
    aa_one_to_three = {v: k for k, v in aa_three_to_one.items()}

    # 一字母氨基酸到密码子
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
    若 id 由纯数字构成（如 "123"），或由 "数字_数字" 构成（如 "123_456"），
    则返回原字符串；否则返回 None。
    """
    id_str = str(id_value).strip()
    if not id_str:  # 空字符串或仅空格
        return None
    # 检查纯数字
    if id_str.isdigit():
        return id_str
    # 检查 "数字_数字" 格式
    if re.fullmatch(r'\d+_\d+', id_str):
        return id_str
    return None
def get_first_signed_number(s):
    # 匹配：开头的符号（可多个） + 数字
    m = re.match(r'([+-]*\d+)', s)
    return m.group(1) if m else None

def reverse_complement(seq):
    """
    计算DNA序列的反向互补序列

    参数:
        seq: DNA序列字符串

    返回:
        反向互补序列
    """
    # 碱基互补映射表
    complement_map = {
        'A': 'T', 'T': 'A', 'G': 'C', 'C': 'G',
        'a': 't', 't': 'a', 'g': 'c', 'c': 'g',
        'N': 'N', 'n': 'n'  # 对于未知碱基N，保持不变
    }

    # 创建反向互补序列
    rev_comp = []
    for base in reversed(seq):
        # 如果碱基在映射表中，使用互补碱基；否则使用原碱基
        rev_comp.append(complement_map.get(base, base))

    return ''.join(rev_comp)


def find_unique_difference(seq1, seq2, expected_diff=1):
    """
    找到两个序列中唯一不同的位置

    参数:
        seq1: 第一个序列
        seq2: 第二个序列
        expected_diff: 期望的不同位置数量，默认为1

    返回:
        如果找到唯一的不同位置，返回元组 (position, ref, allele)
        如果序列相同，返回 (-1, None, None)
        如果有多个不同位置，返回 (-2, None, None)
        如果序列长度不同，返回 (-3, None, None)
    """
    # 检查序列长度是否相同
    if len(seq1) != len(seq2):
        return -3, None, None

    # 查找所有不同的位置
    diff_positions = []
    for i, (char1, char2) in enumerate(zip(seq1, seq2)):
        if char1 != char2:
            diff_positions.append((i, char1, char2))

    # 根据不同的情况返回相应的值
    if len(diff_positions) == 0:
        return -1, None, None  # 序列相同
    elif len(diff_positions) == expected_diff:
        position, ref, allele = diff_positions[0]
        return position, ref, allele  # 返回第一个不同位置的索引和对应的碱基
    else:
        return -2, None, None  # 有多个不同位置


def calc_cdna_offset(raw: str, seq_len: int) -> str:
    """
    raw = cdna_pos.split('.')[1]
    seq_len = len(short_seq)

    规则：
    1) 若 raw 为 x1±x2 形式（如 5+5, -3+5, 5-4）
       - new_x2 = x2 + seq_len
       - 返回 f"{x1}+{new_x2}" 或 f"{x1}-{new_x2}"

    2) 若 raw 为单独的一个数字 X1（可正可负）
       - 返回 str(X1 + seq_len)
    """
    seq_len = seq_len - 1
    raw = raw.strip()

    # -------------------------
    # Case A: x1+x2 或 x1-x2
    # 匹配：前数字，符号，后数字
    # -------------------------
    m = re.fullmatch(r"([+-]?\d+)([+-])(\d+)", raw)
    if m:
        x1 = int(m.group(1))
        sign = m.group(2)
        x2 = int(m.group(3))

        # x2 要根据符号变为正负
        if sign == "-":
            x2 = -x2

        # 计算新 x2
        new_x2 = x2 + seq_len

        # 构造回字符串
        if new_x2 >= 0:
            return f"{x1}+{new_x2}"
        else:
            return f"{x1}{new_x2}"  # new_x2 自带负号

    # -------------------------
    # Case B: 只有一个数字
    # -------------------------
    m2 = re.fullmatch(r"[+-]?\d+", raw)
    if m2:
        x1 = int(raw)
        return str(x1 + seq_len)

    raise ValueError(f"无法解析的形式: {raw}")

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
                                                                # 在这里处理异常，例如打印错误信息
                                                                print(f"调用 normalize_variant_final 时出错: {e}")
                                                                continue

                                                            if results is not None and not results.empty:
                                                                # 为每一行计算是否在外显子内（基于其 transcript_id）
                                                                results.insert(0, 'Gene Symbol', gene_symbol)

                                                                # 在第二列位置插入 'Variant Description' 列，值全部为 V_NLP_Loc
                                                                results.insert(1, 'Variant Description', V_NLP_Loc)


                                                                def check_row(row):
                                                                    tid = row['Transcript']
                                                                    if tid in transcript_exons:
                                                                        # 根据链的方向选择坐标
                                                                        if row['Strand'] == '-':  # 负链使用 End
                                                                            pos = row['End']
                                                                        else:  # 正链（包括 '+' 或未明确标注）使用 Start
                                                                            pos = row['Start']
                                                                        return point_in_transcript_exons(pos,
                                                                                                         transcript_exons[
                                                                                                             tid])
                                                                    else:
                                                                        return False

                                                                in_exon = results.apply(check_row, axis=1)

                                                                if anchor == "exon":
                                                                    filtered = results[in_exon]  # 保留在区间内的行
                                                                elif anchor == "intron":
                                                                    filtered = results[~in_exon]  # 保留不在区间内的行
                                                                else:
                                                                    filtered = results  # 其他情况保留全部

                                                                if not filtered.empty:
                                                                    results_list.append(filtered)  # 将过滤后的 DataFrame 加入列表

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
                                                    # 在这里处理异常，例如打印错误信息
                                                    print(f"调用 normalize_variant_final 时出错: {e}")
                                                    continue
                                                if results is not None:
                                                    # 在第一列位置插入 'Gene Symbol' 列，值全部为 gene_symbol
                                                    results.insert(0, 'Gene Symbol', gene_symbol)

                                                    # 在第二列位置插入 'Variant Description' 列，值全部为 V_NLP_Loc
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
                                                        # 在这里处理异常，例如打印错误信息
                                                        print(f"调用 normalize_variant_final 时出错: {e}")
                                                        continue
                                                    #print(results)
                                                    if results is not None:
                                                        # 在第一列位置插入 'Gene Symbol' 列，值全部为 gene_symbol
                                                        results.insert(0, 'Gene Symbol', gene_symbol)

                                                        # 在第二列位置插入 'Variant Description' 列，值全部为 V_NLP_Loc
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
                                                    print("XXXXX", cdna_description_list, gff_with_cdna_range["TranscriptID"][j], cdna_description)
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
                                                        # 在这里处理异常，例如打印错误信息
                                                        print(f"调用 normalize_variant_final 时出错: {e}")
                                                        continue
                                                    #print(results)
                                                    if results is not None and not results.empty:
                                                        # 为每一行计算是否在外显子内（基于其 transcript_id）
                                                        results.insert(0, 'Gene Symbol', gene_symbol)

                                                        # 在第二列位置插入 'Variant Description' 列，值全部为 V_NLP_Loc
                                                        results.insert(1, 'Variant Description', add_sign_to_location(V_NLP_Loc, sign[z]))



                                                        def check_row(row):
                                                            tid = row['Transcript']
                                                            if tid in transcript_exons:
                                                                # 根据链的方向选择坐标
                                                                if row['Strand'] == '-':  # 负链使用 End
                                                                    pos = row['End']
                                                                else:  # 正链（包括 '+' 或未明确标注）使用 Start
                                                                    pos = row['Start']
                                                                return point_in_transcript_exons(pos, transcript_exons[tid])
                                                            else:
                                                                return False


                                                        in_exon = results.apply(check_row, axis=1)

                                                        if anchor == "exon":
                                                            filtered = results[in_exon]  # 保留在区间内的行
                                                        elif anchor == "intron":
                                                            filtered = results[~in_exon]  # 保留不在区间内的行
                                                        else:
                                                            filtered = results  # 其他情况保留全部

                                                        if not filtered.empty:
                                                            results_list.append(filtered)  # 将过滤后的 DataFrame 加入列表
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
                                                    # 在这里处理异常，例如打印错误信息
                                                    print(f"调用 normalize_variant_final 时出错: {e}")
                                                    continue
                                                #print(results)
                                                if results is not None:
                                                    # 在第一列位置插入 'Gene Symbol' 列，值全部为 gene_symbol
                                                    results.insert(0, 'Gene Symbol', gene_symbol)

                                                    # 在第二列位置插入 'Variant Description' 列，值全部为 V_NLP_Loc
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
                                                    # 在这里处理异常，例如打印错误信息
                                                    print(f"调用 normalize_variant_final 时出错: {e}")
                                                    continue
                                                #print(results)
                                                if results is not None:
                                                    # 在第一列位置插入 'Gene Symbol' 列，值全部为 gene_symbol
                                                    results.insert(0, 'Gene Symbol', gene_symbol)

                                                    # 在第二列位置插入 'Variant Description' 列，值全部为 V_NLP_Loc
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
                                                                # 在这里处理异常，例如打印错误信息
                                                                print(f"调用 normalize_variant_final 时出错: {e}")
                                                                continue
                                                            #print(results)
                                                            if results is not None and not results.empty:
                                                                # 为每一行计算是否在外显子内（基于其 transcript_id）
                                                                results.insert(0, 'Gene Symbol', gene_symbol)

                                                                # 在第二列位置插入 'Variant Description' 列，值全部为 V_NLP_Loc
                                                                results.insert(1, 'Variant Description', V_NLP_Loc)


                                                                def check_row(row):
                                                                    tid = row['Transcript']
                                                                    if tid in transcript_exons:
                                                                        # 根据链的方向选择坐标
                                                                        if row['Strand'] == '-':  # 负链使用 End
                                                                            pos = row['End']
                                                                        else:  # 正链（包括 '+' 或未明确标注）使用 Start
                                                                            pos = row['Start']
                                                                        return point_in_transcript_exons(pos,
                                                                                                         transcript_exons[
                                                                                                             tid])
                                                                    else:
                                                                        return False


                                                                in_exon = results.apply(check_row, axis=1)

                                                                if anchor == "exon":
                                                                    filtered = results[in_exon]  # 保留在区间内的行
                                                                elif anchor == "intron":
                                                                    filtered = results[~in_exon]  # 保留不在区间内的行
                                                                else:
                                                                    filtered = results  # 其他情况保留全部

                                                                if not filtered.empty:
                                                                    results_list.append(filtered)  # 将过滤后的 DataFrame 加入列表
                                                            continue
                                        elif anchor == "codon":
                                            print("XXXX")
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
                                                            # 在这里处理异常，例如打印错误信息
                                                            print(f"调用 normalize_variant_final 时出错: {e}")
                                                            continue
                                                        #print(results)
                                                        ###根据结果，只要删除的位置与ref一致的即可
                                                        if results is not None:
                                                            # 在第一列位置插入 'Gene Symbol' 列，值全部为 gene_symbol
                                                            results.insert(0, 'Gene Symbol', gene_symbol)

                                                            # 在第二列位置插入 'Variant Description' 列，值全部为 V_NLP_Loc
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
                                                            # 在这里处理异常，例如打印错误信息
                                                            print(f"调用 normalize_variant_final 时出错: {e}")
                                                            continue
                                                        #print(results)
                                                        ###根据结果，只要删除的位置与ref一致的即可
                                                        if results is not None:
                                                            # 在第一列位置插入 'Gene Symbol' 列，值全部为 gene_symbol
                                                            results.insert(0, 'Gene Symbol', gene_symbol)

                                                            # 在第二列位置插入 'Variant Description' 列，值全部为 V_NLP_Loc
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
                                                        # 在这里处理异常，例如打印错误信息
                                                        print(f"调用 normalize_variant_final 时出错: {e}")
                                                        continue
                                                    # print(results)
                                                    ###根据结果，只要删除的位置与ref一致的即可
                                                    if results is not None:
                                                        # 在第一列位置插入 'Gene Symbol' 列，值全部为 gene_symbol
                                                        results.insert(0, 'Gene Symbol', gene_symbol)

                                                        # 在第二列位置插入 'Variant Description' 列，值全部为 V_NLP_Loc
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
                                                        # 在这里处理异常，例如打印错误信息
                                                        print(f"调用 normalize_variant_final 时出错: {e}")
                                                        continue
                                                    if results is not None:
                                                        # 在第一列位置插入 'Gene Symbol' 列，值全部为 gene_symbol
                                                        results.insert(0, 'Gene Symbol', gene_symbol)

                                                        # 在第二列位置插入 'Variant Description' 列，值全部为 V_NLP_Loc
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
                                                            # 在这里处理异常，例如打印错误信息
                                                            print(f"调用 normalize_variant_final 时出错: {e}")
                                                            continue
                                                        if results is not None:
                                                            # 在第一列位置插入 'Gene Symbol' 列，值全部为 gene_symbol
                                                            results.insert(0, 'Gene Symbol', gene_symbol)

                                                            # 在第二列位置插入 'Variant Description' 列，值全部为 V_NLP_Loc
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
                                                            # 在这里处理异常，例如打印错误信息
                                                            print(f"调用 normalize_variant_final 时出错: {e}")
                                                            continue
                                                        if results is not None and not results.empty:
                                                            # 为每一行计算是否在外显子内（基于其 transcript_id）
                                                            results.insert(0, 'Gene Symbol', gene_symbol)

                                                            # 在第二列位置插入 'Variant Description' 列，值全部为 V_NLP_Loc
                                                            results.insert(1, 'Variant Description', add_sign_to_location(V_NLP_Loc, sign[z]))


                                                            def check_row(row):
                                                                tid = row['Transcript']
                                                                if tid in transcript_exons:
                                                                    # 根据链的方向选择坐标
                                                                    if row['Strand'] == '-':  # 负链使用 End
                                                                        pos = row['End']
                                                                    else:  # 正链（包括 '+' 或未明确标注）使用 Start
                                                                        pos = row['Start']
                                                                    return point_in_transcript_exons(pos,
                                                                                                     transcript_exons[tid])
                                                                else:
                                                                    return False


                                                            in_exon = results.apply(check_row, axis=1)

                                                            if anchor == "exon":
                                                                filtered = results[in_exon]  # 保留在区间内的行
                                                            elif anchor == "intron":
                                                                filtered = results[~in_exon]  # 保留不在区间内的行
                                                            else:
                                                                filtered = results  # 其他情况保留全部

                                                            if not filtered.empty:
                                                                results_list.append(filtered)  # 将过滤后的 DataFrame 加入列表
                                                        #print(results)
                                                        continue
                                                else:
                                                    continue

                                    elif anchor == "codon":
                                        print("XXXX")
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
                                                    # 在这里处理异常，例如打印错误信息
                                                    print(f"调用 normalize_variant_final 时出错: {e}")
                                                    continue
                                                if results is not None:
                                                    # 在第一列位置插入 'Gene Symbol' 列，值全部为 gene_symbol
                                                    results.insert(0, 'Gene Symbol', gene_symbol)

                                                    # 在第二列位置插入 'Variant Description' 列，值全部为 V_NLP_Loc
                                                    results.insert(1, 'Variant Description', V_NLP_Loc)
                                                    results_list.append(results)
                                                # print(results)
                                                ###根据结果，只要删除的位置与ref一致的即可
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
                                                    # 在这里处理异常，例如打印错误信息
                                                    print(f"调用 normalize_variant_final 时出错: {e}")
                                                    continue
                                                if results is not None:
                                                    # 在第一列位置插入 'Gene Symbol' 列，值全部为 gene_symbol
                                                    results.insert(0, 'Gene Symbol', gene_symbol)

                                                    # 在第二列位置插入 'Variant Description' 列，值全部为 V_NLP_Loc
                                                    results.insert(1, 'Variant Description', V_NLP_Loc)
                                                    results_list.append(results)
                                                # print(results)
                                                ###根据结果，只要删除的位置与ref一致的即可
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
                                                    # 在这里处理异常，例如打印错误信息
                                                    print(f"调用 normalize_variant_final 时出错: {e}")
                                                    continue
                                                if results is not None:
                                                    # 在第一列位置插入 'Gene Symbol' 列，值全部为 gene_symbol
                                                    results.insert(0, 'Gene Symbol', gene_symbol)

                                                    # 在第二列位置插入 'Variant Description' 列，值全部为 V_NLP_Loc
                                                    results.insert(1, 'Variant Description', V_NLP_Loc)
                                                    results_list.append(results)
                                                # print(results)
                                                ###根据结果，只要删除的位置与ref一致的即可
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
                                                                # 在这里处理异常，例如打印错误信息
                                                                print(f"调用 normalize_variant_final 时出错: {e}")
                                                                continue
                                                            #print(results)
                                                            if results is not None and not results.empty:
                                                                # 为每一行计算是否在外显子内（基于其 transcript_id）
                                                                results.insert(0, 'Gene Symbol', gene_symbol)

                                                                # 在第二列位置插入 'Variant Description' 列，值全部为 V_NLP_Loc
                                                                results.insert(1, 'Variant Description', V_NLP_Loc)


                                                                def check_row(row):
                                                                    tid = row['Transcript']
                                                                    if tid in transcript_exons:
                                                                        # 根据链的方向选择坐标
                                                                        if row['Strand'] == '-':  # 负链使用 End
                                                                            pos = row['End']
                                                                        else:  # 正链（包括 '+' 或未明确标注）使用 Start
                                                                            pos = row['Start']
                                                                        return point_in_transcript_exons(pos,
                                                                                                         transcript_exons[
                                                                                                             tid])
                                                                    else:
                                                                        return False


                                                                in_exon = results.apply(check_row, axis=1)

                                                                if anchor == "exon":
                                                                    filtered = results[in_exon]  # 保留在区间内的行
                                                                elif anchor == "intron":
                                                                    filtered = results[~in_exon]  # 保留不在区间内的行
                                                                else:
                                                                    filtered = results  # 其他情况保留全部

                                                                if not filtered.empty:
                                                                    results_list.append(filtered)  # 将过滤后的 DataFrame 加入列表
                                                            continue
                                        elif anchor == "codon":
                                            print("XXXX")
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
                                                            # 在这里处理异常，例如打印错误信息
                                                            print(f"调用 normalize_variant_final 时出错: {e}")
                                                            continue
                                                        #print(results)
                                                        ###根据结果，只要删除的位置与ref一致的即可
                                                        if results is not None:
                                                            # 在第一列位置插入 'Gene Symbol' 列，值全部为 gene_symbol
                                                            results.insert(0, 'Gene Symbol', gene_symbol)

                                                            # 在第二列位置插入 'Variant Description' 列，值全部为 V_NLP_Loc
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
                                                            # 在这里处理异常，例如打印错误信息
                                                            print(f"调用 normalize_variant_final 时出错: {e}")
                                                            continue
                                                        #print(results)
                                                        ###根据结果，只要删除的位置与ref一致的即可
                                                        if results is not None:
                                                            # 在第一列位置插入 'Gene Symbol' 列，值全部为 gene_symbol
                                                            results.insert(0, 'Gene Symbol', gene_symbol)

                                                            # 在第二列位置插入 'Variant Description' 列，值全部为 V_NLP_Loc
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
                                                        # 在这里处理异常，例如打印错误信息
                                                        print(f"调用 normalize_variant_final 时出错: {e}")
                                                        continue
                                                    # print(results)
                                                    ###根据结果，只要删除的位置与ref一致的即可
                                                    if results is not None:
                                                        # 在第一列位置插入 'Gene Symbol' 列，值全部为 gene_symbol
                                                        results.insert(0, 'Gene Symbol', gene_symbol)

                                                        # 在第二列位置插入 'Variant Description' 列，值全部为 V_NLP_Loc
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
                                                        # 在这里处理异常，例如打印错误信息
                                                        print(f"调用 normalize_variant_final 时出错: {e}")
                                                        continue
                                                    if results is not None:
                                                        # 在第一列位置插入 'Gene Symbol' 列，值全部为 gene_symbol
                                                        results.insert(0, 'Gene Symbol', gene_symbol)

                                                        # 在第二列位置插入 'Variant Description' 列，值全部为 V_NLP_Loc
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
                                                            # 在这里处理异常，例如打印错误信息
                                                            print(f"调用 normalize_variant_final 时出错: {e}")
                                                            continue
                                                        if results is not None:
                                                            # 在第一列位置插入 'Gene Symbol' 列，值全部为 gene_symbol
                                                            results.insert(0, 'Gene Symbol', gene_symbol)

                                                            # 在第二列位置插入 'Variant Description' 列，值全部为 V_NLP_Loc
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
                                                            # 在这里处理异常，例如打印错误信息
                                                            print(f"调用 normalize_variant_final 时出错: {e}")
                                                            continue
                                                        if results is not None and not results.empty:
                                                            # 为每一行计算是否在外显子内（基于其 transcript_id）
                                                            results.insert(0, 'Gene Symbol', gene_symbol)

                                                            # 在第二列位置插入 'Variant Description' 列，值全部为 V_NLP_Loc
                                                            results.insert(1, 'Variant Description', add_sign_to_location(V_NLP_Loc, sign[z]))


                                                            def check_row(row):
                                                                tid = row['Transcript']
                                                                if tid in transcript_exons:
                                                                    # 根据链的方向选择坐标
                                                                    if row['Strand'] == '-':  # 负链使用 End
                                                                        pos = row['End']
                                                                    else:  # 正链（包括 '+' 或未明确标注）使用 Start
                                                                        pos = row['Start']
                                                                    return point_in_transcript_exons(pos,
                                                                                                     transcript_exons[tid])
                                                                else:
                                                                    return False


                                                            in_exon = results.apply(check_row, axis=1)

                                                            if anchor == "exon":
                                                                filtered = results[in_exon]  # 保留在区间内的行
                                                            elif anchor == "intron":
                                                                filtered = results[~in_exon]  # 保留不在区间内的行
                                                            else:
                                                                filtered = results  # 其他情况保留全部

                                                            if not filtered.empty:
                                                                results_list.append(filtered)  # 将过滤后的 DataFrame 加入列表
                                                        #print(results)
                                                        continue
                                                else:
                                                    continue

                                    elif anchor == "codon":
                                        print("XXXX")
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
                                                    # 在这里处理异常，例如打印错误信息
                                                    print(f"调用 normalize_variant_final 时出错: {e}")
                                                    continue
                                                if results is not None:
                                                    # 在第一列位置插入 'Gene Symbol' 列，值全部为 gene_symbol
                                                    results.insert(0, 'Gene Symbol', gene_symbol)

                                                    # 在第二列位置插入 'Variant Description' 列，值全部为 V_NLP_Loc
                                                    results.insert(1, 'Variant Description', V_NLP_Loc)
                                                    results_list.append(results)
                                                # print(results)
                                                ###根据结果，只要删除的位置与ref一致的即可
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
                                                    # 在这里处理异常，例如打印错误信息
                                                    print(f"调用 normalize_variant_final 时出错: {e}")
                                                    continue
                                                if results is not None:
                                                    # 在第一列位置插入 'Gene Symbol' 列，值全部为 gene_symbol
                                                    results.insert(0, 'Gene Symbol', gene_symbol)

                                                    # 在第二列位置插入 'Variant Description' 列，值全部为 V_NLP_Loc
                                                    results.insert(1, 'Variant Description', V_NLP_Loc)
                                                    results_list.append(results)
                                                # print(results)
                                                ###根据结果，只要删除的位置与ref一致的即可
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
                                                    # 在这里处理异常，例如打印错误信息
                                                    print(f"调用 normalize_variant_final 时出错: {e}")
                                                    continue
                                                if results is not None:
                                                    # 在第一列位置插入 'Gene Symbol' 列，值全部为 gene_symbol
                                                    results.insert(0, 'Gene Symbol', gene_symbol)

                                                    # 在第二列位置插入 'Variant Description' 列，值全部为 V_NLP_Loc
                                                    results.insert(1, 'Variant Description', V_NLP_Loc)
                                                    results_list.append(results)
                                                # print(results)
                                                ###根据结果，只要删除的位置与ref一致的即可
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
                                                                        # 在这里处理异常，例如打印错误信息
                                                                        print(f"调用 normalize_variant_final 时出错: {e}")
                                                                        continue
                                                                    if results is not None and not results.empty:
                                                                        # 为每一行计算是否在外显子内（基于其 transcript_id）
                                                                        results.insert(0, 'Gene Symbol', gene_symbol)

                                                                        # 在第二列位置插入 'Variant Description' 列，值全部为 V_NLP_Loc
                                                                        results.insert(1, 'Variant Description', V_NLP_Loc)


                                                                        def check_row(row):
                                                                            tid = row['Transcript']
                                                                            if tid in transcript_exons:
                                                                                # 根据链的方向选择坐标
                                                                                if row['Strand'] == '-':  # 负链使用 End
                                                                                    pos = row['End']
                                                                                else:  # 正链（包括 '+' 或未明确标注）使用 Start
                                                                                    pos = row['Start']
                                                                                return point_in_transcript_exons(pos,
                                                                                                                 transcript_exons[
                                                                                                                     tid])
                                                                            else:
                                                                                return False


                                                                        in_exon = results.apply(check_row, axis=1)

                                                                        if anchor == "exon":
                                                                            filtered = results[in_exon]  # 保留在区间内的行
                                                                        elif anchor == "intron":
                                                                            filtered = results[~in_exon]  # 保留不在区间内的行
                                                                        else:
                                                                            filtered = results  # 其他情况保留全部

                                                                        if not filtered.empty:
                                                                            results_list.append(
                                                                                filtered)  # 将过滤后的 DataFrame 加入列表
                                                                    #print(results)
                                                                    continue
                                                        else:
                                                            continue

                                            elif anchor == "codon":
                                                print("XXXX")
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
                                                                # 在这里处理异常，例如打印错误信息
                                                                print(f"调用 normalize_variant_final 时出错: {e}")
                                                                continue
                                                            if results is not None:
                                                                # 在第一列位置插入 'Gene Symbol' 列，值全部为 gene_symbol
                                                                results.insert(0, 'Gene Symbol', gene_symbol)

                                                                # 在第二列位置插入 'Variant Description' 列，值全部为 V_NLP_Loc
                                                                results.insert(1, 'Variant Description', V_NLP_Loc)
                                                                results_list.append(results)
                                                            # print(results)
                                                            ###根据结果，只要删除的位置与ref一致的即可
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
                                                            # 在这里处理异常，例如打印错误信息
                                                            print(f"调用 normalize_variant_final 时出错: {e}")
                                                            continue
                                                        if results is not None:
                                                            # 在第一列位置插入 'Gene Symbol' 列，值全部为 gene_symbol
                                                            results.insert(0, 'Gene Symbol', gene_symbol)

                                                            # 在第二列位置插入 'Variant Description' 列，值全部为 V_NLP_Loc
                                                            results.insert(1, 'Variant Description', V_NLP_Loc)
                                                            results_list.append(results)
                                                        # print(results)
                                                        ###根据结果，只要删除的位置与ref一致的即可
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
                                                            # 在这里处理异常，例如打印错误信息
                                                            print(f"调用 normalize_variant_final 时出错: {e}")
                                                            continue
                                                        if results is not None:
                                                            # 在第一列位置插入 'Gene Symbol' 列，值全部为 gene_symbol
                                                            results.insert(0, 'Gene Symbol', gene_symbol)

                                                            # 在第二列位置插入 'Variant Description' 列，值全部为 V_NLP_Loc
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
                                                                # 在这里处理异常，例如打印错误信息
                                                                print(f"调用 normalize_variant_final 时出错: {e}")
                                                                continue
                                                            if results is not None:
                                                                # 在第一列位置插入 'Gene Symbol' 列，值全部为 gene_symbol
                                                                results.insert(0, 'Gene Symbol', gene_symbol)

                                                                # 在第二列位置插入 'Variant Description' 列，值全部为 V_NLP_Loc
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
                                                                # 在这里处理异常，例如打印错误信息
                                                                print(f"调用 normalize_variant_final 时出错: {e}")
                                                                continue
                                                            if results is not None and not results.empty:
                                                                # 为每一行计算是否在外显子内（基于其 transcript_id）
                                                                results.insert(0, 'Gene Symbol', gene_symbol)

                                                                # 在第二列位置插入 'Variant Description' 列，值全部为 V_NLP_Loc
                                                                results.insert(1, 'Variant Description', add_sign_to_location(V_NLP_Loc, sign[z]))


                                                                def check_row(row):
                                                                    tid = row['Transcript']
                                                                    if tid in transcript_exons:
                                                                        # 根据链的方向选择坐标
                                                                        if row['Strand'] == '-':  # 负链使用 End
                                                                            pos = row['End']
                                                                        else:  # 正链（包括 '+' 或未明确标注）使用 Start
                                                                            pos = row['Start']
                                                                        return point_in_transcript_exons(pos,
                                                                                                         transcript_exons[
                                                                                                             tid])
                                                                    else:
                                                                        return False


                                                                in_exon = results.apply(check_row, axis=1)

                                                                if anchor == "exon":
                                                                    filtered = results[in_exon]  # 保留在区间内的行
                                                                elif anchor == "intron":
                                                                    filtered = results[~in_exon]  # 保留不在区间内的行
                                                                else:
                                                                    filtered = results  # 其他情况保留全部

                                                                if not filtered.empty:
                                                                    results_list.append(filtered)  # 将过滤后的 DataFrame 加入列表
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
                                                        # 在这里处理异常，例如打印错误信息
                                                        print(f"调用 normalize_variant_final 时出错: {e}")
                                                        continue
                                                    if results is not None:
                                                        # 在第一列位置插入 'Gene Symbol' 列，值全部为 gene_symbol
                                                        results.insert(0, 'Gene Symbol', gene_symbol)

                                                        # 在第二列位置插入 'Variant Description' 列，值全部为 V_NLP_Loc
                                                        results.insert(1, 'Variant Description', V_NLP_Loc)
                                                        results_list.append(results)
                                                    #print(results)
                                                    continue
                                                        ###根据结果，只要删除的位置与ref一致的即可
                                                else:
                                                    continue

                    elif type == "repeat" or subpos == "repeat":
                        gff_inform = get_gff(gene_symbol)
                        gff_with_cdna_range = define_cdna_range(gff_inform)
                        transcript_exons = get_transcript_to_exons(gff_with_cdna_range)
                        tr_seq = V_NLP_Loc_slot[-2]
                        tr_seq_times = V_NLP_Loc_slot[-1].split(">")  ##确定版 + 数目不确定版（范围）+数目不确定欸范围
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
                                                                                  tr_seq, min_repeats=int(tr_seq_ref_times), range=False)###限定重复次数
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
                                                            # 在这里处理异常，例如打印错误信息
                                                            print(f"调用 normalize_variant_final 时出错: {e}")
                                                            continue
                                                        if results is not None:
                                                            # 在第一列位置插入 'Gene Symbol' 列，值全部为 gene_symbol
                                                            results.insert(0, 'Gene Symbol', gene_symbol)

                                                            # 在第二列位置插入 'Variant Description' 列，值全部为 V_NLP_Loc
                                                            results.insert(1, 'Variant Description', V_NLP_Loc)
                                                            results_list.append(results)
                                                        #print(results)
                                                        continue
                                    else:##XY的有,或者末尾是范围的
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
                                                                                  tr_seq, min_repeats=2)  ###限定重复次数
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
                                                        # 在这里处理异常，例如打印错误信息
                                                        print(f"调用 normalize_variant_final 时出错: {e}")
                                                        continue
                                                    if results is not None and not results.empty:
                                                        # 为每一行计算是否在外显子内（基于其 transcript_id）
                                                        results.insert(0, 'Gene Symbol', gene_symbol)

                                                        # 在第二列位置插入 'Variant Description' 列，值全部为 V_NLP_Loc
                                                        results.insert(1, 'Variant Description', V_NLP_Loc)


                                                        def check_row(row):
                                                            tid = row['Transcript']
                                                            if tid in transcript_exons:
                                                                # 根据链的方向选择坐标
                                                                if row['Strand'] == '-':  # 负链使用 End
                                                                    pos = row['End']
                                                                else:  # 正链（包括 '+' 或未明确标注）使用 Start
                                                                    pos = row['Start']
                                                                return point_in_transcript_exons(pos, transcript_exons[tid])
                                                            else:
                                                                return False


                                                        in_exon = results.apply(check_row, axis=1)

                                                        if anchor == "exon":
                                                            filtered = results[in_exon]  # 保留在区间内的行
                                                        elif anchor == "intron":
                                                            filtered = results[~in_exon]  # 保留不在区间内的行
                                                        else:
                                                            filtered = results  # 其他情况保留全部

                                                        if not filtered.empty:
                                                            results_list.append(filtered)  # 将过滤后的 DataFrame 加入列表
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
        cDNA_HGVS_standardized_form = data.get("cDNA_HGVS_standardized_form")
        Proteinvariant_HGVS_standardized_form = data.get("Proteinvariant_HGVS_standardized_form")
        mDNA_HGVS_standardized_form = data.get("mDNA_HGVS_standardized_form")
        gDNA_standardized_form = data.get("gDNA_standardized_form")
        transcription_id = data.get("transcription_id")
        results = None
        if cDNA_HGVS_standardized_form != "":

            try:
                if re.fullmatch(r'(?:(?:der\(\d+\))?t\(\d+;\d+\)\([pq]\d+(?:\.\d+)?;[pq]\d+(?:\.\d+)?\)|inv\(\d+\)\([pq]\d+(?:\.\d+)?[pq]\d+(?:\.\d+)?\)|(?:del|dup|ins)\(\d+\)\([pq]\d+(?:\.\d+)?\))', str(cDNA_HGVS_standardized_form).replace(" ", ""), re.IGNORECASE):
                    cytoband_path = os.path.join(os.path.dirname(__file__), "cytoBand.txt")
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
                # 在这里处理异常，例如打印错误信息
                print(f"调用 normalize_variant_final 时出错: {e}")
            if results is not None:
                # 在第一列位置插入 'Gene Symbol' 列，值全部为 gene_symbol
                results.insert(0, 'Gene Symbol', gene_symbol)

                # 在第二列位置插入 'Variant Description' 列，值全部为 V_NLP_Loc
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
                # 在这里处理异常，例如打印错误信息
                print(f"调用 normalize_variant_final 时出错: {e}")
            if results is not None:
                # 在第一列位置插入 'Gene Symbol' 列，值全部为 gene_symbol
                results.insert(0, 'Gene Symbol', gene_symbol)

                # 在第二列位置插入 'Variant Description' 列，值全部为 V_NLP_Loc
                results.insert(1, 'Variant Description', output_variant_description)
                results_list.append(results)
        elif mDNA_HGVS_standardized_form != "":
            output_variant_description = mDNA_HGVS_standardized_form
            try:
                results = normalize_variant_final(genesymbol=gene_symbol,
                                                  m_DNA_input=mDNA_HGVS_standardized_form)
            except Exception as e:
                # 在这里处理异常，例如打印错误信息
                print(f"调用 normalize_variant_final 时出错: {e}")
            if results is not None:
                # 在第一列位置插入 'Gene Symbol' 列，值全部为 gene_symbol
                results.insert(0, 'Gene Symbol', gene_symbol)

                # 在第二列位置插入 'Variant Description' 列，值全部为 V_NLP_Loc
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
                # 在这里处理异常，例如打印错误信息
                print(f"调用 normalize_variant_final 时出错: {e}")
            if results is not None:
                # 在第一列位置插入 'Gene Symbol' 列，值全部为 gene_symbol
                results.insert(0, 'Gene Symbol', gene_symbol)

                # 在第二列位置插入 'Variant Description' 列，值全部为 V_NLP_Loc
                results.insert(1, 'Variant Description', output_variant_description)
                results_list.append(results)

    return results_list

reader = FastaReader("../chromosome/")
def process_row(i, row_dict):
    """
    处理单个 answer_list 中的行（在子进程中执行）
    参数:
        i        : 行索引
        row_dict : 行的字典形式
    返回:
        pd.DataFrame: 包含该行所有预测结果的 DataFrame（已添加 pmid 列），若无结果则返回空 DataFrame
    """


    # gene_symbol = row_dict['genesymbol']
    # V_NLP_Loc = row_dict['variant_standard']
    # pmid = row_dict['pmid']
    #
    # input_description = row_dict["input_description"]
    #
    # # 调用外部函数进行预测
    # results_list = []
    # results_list = run_normalize_plus(results_list, gene_symbol, V_NLP_Loc)
    #
    # if results_list:
    #     # 合并该行的所有预测结果
    #     final_df = pd.concat(results_list, ignore_index=True)
    #     # 在最前面插入 pmid 列
    #     final_df.insert(0, 'pmid', pmid)
    #     final_df['input_description'] = input_description
    #     return final_df
    # else:
    #     # 无预测结果，返回空 DataFrame
    #     return pd.DataFrame()

    input_description = row_dict['input_description']
    index = row_dict['index']

    results_list = []
    results_list = run_normalize_plus(results_list, row_dict)

    if results_list:
        # 合并该行的所有预测结果
        final_df = pd.concat(results_list, ignore_index=True)
        # 在最前面插入 pmid 列
        final_df.insert(0, 'index', index)
        final_df['input_description'] = input_description
        return final_df
    else:
        # 无预测结果，返回空 DataFrame
        return pd.DataFrame()



if __name__ == '__main__':
    max_workers = 64

    parser = argparse.ArgumentParser()
    parser.add_argument('--input_file', required=True, help='Path to input JSON file (array of objects)')
    parser.add_argument('--output_file', required=True, help='Path to output CSV file')
    args = parser.parse_args()

    # 读取 JSON 文件，期望是一个列表（每个元素是一个字典）
    with open(args.input_file, 'r', encoding='utf-8') as f:
        data = json.load(f)

    if not isinstance(data, list):
        print("ERROR: Input file must contain a JSON array.")


    # 准备任务：使用枚举索引作为第一个参数（或使用行内已有的 'index' 字段）
    # 如果 JSON 中已有 'index' 字段，可改为: tasks = [(row['index'], row) for row in data]
    tasks = [(i, row) for i, row in enumerate(data)]

    # 使用进程池（根据 CPU 核心数设置 workers）
    with ProcessPoolExecutor(max_workers=max_workers) as executor:
        futures = {executor.submit(process_row, i, row_dict): i
                   for i, row_dict in tasks}

        # 收集所有非空的预测结果
        all_results = []

        # 定时保存相关变量
        last_save_time = time.time()
        save_interval = 3600  # 1 小时 = 3600 秒

        # tqdm 进度条
        with tqdm(total=len(futures), desc="Processing", unit="row") as pbar:
            for future in as_completed(futures):
                try:
                    df = future.result()
                    if not df.empty:
                        all_results.append(df)
                except Exception as e:
                    print(f"\n任务 {futures[future]} 出错: {e}")
                pbar.update(1)

                # 定时保存中间结果
                current_time = time.time()
                if current_time - last_save_time >= save_interval:
                    if all_results:
                        # 合并当前所有结果
                        temp_df = pd.concat(all_results, ignore_index=True)
                        temp_df.to_csv('./final_predictions.csv', index=False)
                        print(f"\n[自动保存] 已保存 {len(temp_df)} 条预测结果至 final_predictions.csv")
                    else:
                        print("\n[自动保存] 尚无任何预测结果，跳过保存")
                    last_save_time = current_time

    # 最终合并所有结果并导出
    if all_results:
        output_path = args.output_file
        final_all = pd.concat(all_results, ignore_index=True)
        # Sort by index column in ascending order
        if 'index' in final_all.columns:
            final_all = final_all.sort_values(by='index').reset_index(drop=True)
        final_all.to_csv(output_path, index=False)
        print(f"\n预测完成！共处理 {len(data)} 行，获得 {len(final_all)} 条预测结果。")
        print(f"最终结果已保存至 {output_path}")
    else:
        print("\n未产生任何预测结果，未生成输出文件。")
