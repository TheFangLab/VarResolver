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
    将 c. -> m. 的 variant 列表逐个处理并返回合并后的 DataFrame。

    参数
    ----
    result:
        输入的 variant 字符串列表（如 ['c.555G>C', 'c.555G>T']）。
    genesymbol:
        基因符号，用于查找基因在参考序列中的位置与链向。
    fast_find_gene_start_end_strand:
        callable(genesymbol) -> (strand, gene_start, gene_end)
        注意原代码里返回顺序是 (m_strand, m_start, m_end)；请与实现一致。
    classify_m_variant:
        callable(m_variant_string) -> dict, 返回含 "start_position","end_position" 等字段的字典。
    correct_variant_string:
        callable(variant_dict) -> str, 根据 start/end 生成新的 variant_string（如 m.3861...）。
    find_m:
        callable(variant_dict, variant_string) -> (normalized_df, genesymbol)
        返回 normalize 的 DataFrame 或 None，和（可能更新的）genesymbol。
    print_result:
        若为 True，则在函数末尾打印合并后的 DataFrame。

    返回
    ----
    pd.DataFrame 或 None
        合并后的结果；若没有任何结果则返回 None。
    """

    # ---- 校验 helper ----
    helpers = {
        'fast_find_gene_start_end_strand': fast_find_gene_start_end_strand,
        'classify_m_variant': classify_m_variant,
        'correct_variant_string': correct_variant_string,
        'find_m': find_m,
    }
    missing = [k for k, v in helpers.items() if v is None]
    if missing:
        raise ValueError(f"Missing required helper functions: {', '.join(missing)}")

    # 结果列表与输出容器
    df_list: List[pd.DataFrame] = []
    combined_df: Optional[pd.DataFrame] = None

    # 将 c. 前缀换成 m.（不改变其他内容）
    mDNA_list = [s.replace('c.', 'm.') for s in result]

    # fast_find_gene_start_end_strand 期望返回 (strand, start, end)
    m_strand, m_start, m_end = fast_find_gene_start_end_strand(genesymbol)

    for m_variant_str in mDNA_list:
        # classify_m_variant 生成初始 json/dict
        m_DNA_input_json = classify_m_variant(m_variant_str).copy()

        # 确保 start/end 可转换为 int
        try:
            orig_start = int(m_DNA_input_json.get("start_position", 0))
            orig_end = int(m_DNA_input_json.get("end_position", 0))
        except Exception as e:
            # 跳过不可解析的 variant，但记录问题
            # 你可以替换为 logging.warning(...)
            print(f"Skipping variant {m_variant_str}: cannot parse start/end ({e})")
            continue

        # 根据基因在参考基因组/转录本的位置与链决定映射规则
        if m_strand == "+" or m_strand == '+':
            m_DNA_input_json["start_position"] = orig_start + int(m_start) - 1
            m_DNA_input_json["end_position"] = orig_end + int(m_start) - 1
        else:
            # 注意：原代码用 m_end - int(pos) + 1
            m_DNA_input_json["start_position"] = int(m_end) - orig_start + 1
            m_DNA_input_json["end_position"] = int(m_end) - orig_end + 1

        # 调用 correct_variant_string 生成新的 variant_string（m.3861...）
        try:
            m_DNA_variant = correct_variant_string(m_DNA_input_json)
        except Exception as e:
            print(f"correct_variant_string failed for {m_variant_str}: {e}")
            continue

        m_DNA_input_json["variant_string"] = m_DNA_variant



        # 最后调用 find_m，返回 normalized DataFrame（或 None）和可能更新的 genesymbol
        try:
            m_DNA_normalize, genesymbol_out = find_m(m_DNA_input_json, m_DNA_variant)
        except Exception as e:
            print(f"find_m failed for {m_variant_str}: {e}")
            continue

        # 追加 DataFrame（若存在）
        if isinstance(m_DNA_normalize, pd.DataFrame):
            if not m_DNA_normalize.empty:
                df_list.append(m_DNA_normalize)
        elif m_DNA_normalize is not None:
            # 保险：如果 find_m 返回的是可转换为 DataFrame 的结构
            try:
                df_try = pd.DataFrame(m_DNA_normalize)
                if not df_try.empty:
                    df_list.append(df_try)
            except Exception:
                # 无法转换则忽略
                pass

        # 每个循环都更新 combined_df（保持行为与原始脚本一致）
        if df_list:
            combined_df = pd.concat(df_list, ignore_index=True)
        else:
            combined_df = pd.DataFrame()

    # 若最终为空表则返回 None（与原代码 print 行为不同）
    if combined_df is None or combined_df.empty:
        if print_result:
            print("No normalization results.")
        return None

    # if print_result:
    #     print(combined_df)

    return combined_df

def fast_find_gene_start_end_strand(genesymbol):
    cff = pd.read_csv("./refactored_gff_simple.txt", sep=" ")

    # 过滤 GeneSymbol 匹配的行
    match = cff[cff["GeneSymbol"] == genesymbol]

    if match.empty:
        return None  # 或者 raise Exception("Gene not found")

    # 返回第一行的 chromosome 列
    return match.iloc[0]["strand"], match.iloc[0]["start"], match.iloc[0]["end"]

def classify_m_variant(g_variant):
    """
    对m.变异字符串进行分类并返回结构化JSON

    Parameters:
    -----------
    g_variant : str
        m.变异字符串，如"m.6128T>G"

    Returns:
    --------
    dict
        结构化的变异信息
    """
    # 初始化结果字典
    result = {
        "variant_string": g_variant,
        "variant_type": None,
        "start_position": None,
        "end_position": None,
        "reference": None,
        "alteration": None,
        "duplication_length": None,
        "deletion_length": None,
        "repeat_unit": None,  # 新增：重复单元
        "repeat_count": None,  # 新增：重复次数
        "is_range": False,
        "has_inversion": False
    }

    # 定义正则表达式模式
    patterns = {
        # 简单替换：m.C2086T, m.6128T>G
        "substitution": re.compile(r'm\.(\d+)([ACGT])?>?([ACGT])$'),

        # 简单单碱基重复：m.3999dup, m.3999dupA
        "duplication_single": re.compile(r'm\.(\d+)dup([ACGT]?)$'),

        # 简单缺失：m.55040074delT, m.55040074del
        "deletion_single": re.compile(r'm\.(\d+)del([ACGT]?)$'),

        # 范围缺失：m.80811266_81194921del, m.1440-1469del
        "deletion_range": re.compile(r'm\.(\d+)[_-](\d+)(?:del([ACGT]+)?)?$'),

        # 范围重复（带指定序列）：m.445_446dupG, m.2590_2591dupC
        "duplication_range_with_seq": re.compile(r'm\.(\d+)[_-](\d+)dup([ACGT]+)$'),

        # 范围重复（不带序列）：m.177008_177009dup
        "duplication_range": re.compile(r'm\.(\d+)[_-](\d+)dup$'),

        # 带长度的重复：m.15815_22218dup6404
        "duplication_with_length": re.compile(r'm\.(\d+)[_-](\d+)dup(\d+)$'),

        # 范围缺失（带内含子标记）：m.1440-1469del
        "deletion_range_hyphen": re.compile(r'm\.(\d+)-(\d+)(?:del([ACGT]+)?)?$'),

        # 串联重复（单点）：m.5000AG[1], m.5000(AG)[1]
        "tandem_repeat_single": re.compile(r'm\.(\d+)(?:\(?([ACGT]+)\)?)?\[(\d+)\]$'),

        # 串联重复（范围）：m.5000_5001AG[1], m.5000_5001(AG)[1]
        "tandem_repeat_range": re.compile(r'm\.(\d+)[_-](\d+)(?:\(?([ACGT]+)\)?)?\[(\d+)\]$')
    }

    # 尝试匹配各种模式
    variant = g_variant.strip()

    # 1. 检查替换变异
    match = patterns["substitution"].match(variant)
    if match:
        result["variant_type"] = "substitution"
        result["start_position"] = int(match.group(1))
        result["end_position"] = int(match.group(1))
        result["reference"] = match.group(2) if match.group(2) else None
        result["alteration"] = match.group(3)
        return result

    # 2. 检查带内含子标记的范围缺失
    match = patterns["deletion_range_hyphen"].match(variant)
    if match:
        result["variant_type"] = "deletion"
        result["start_position"] = int(match.group(1))
        result["end_position"] = int(match.group(2))
        result["is_range"] = True
        result["reference"] = match.group(3) if match.group(3) else None
        # 计算缺失长度
        result["deletion_length"] = result["end_position"] - result["start_position"] + 1
        return result

    # 3. 检查简单缺失
    match = patterns["deletion_single"].match(variant)
    if match:
        result["variant_type"] = "deletion"
        result["start_position"] = int(match.group(1))
        result["end_position"] = int(match.group(1))
        result["reference"] = match.group(2) if match.group(2) else None
        result["deletion_length"] = 1 if not match.group(2) else len(match.group(2))
        return result

    # 4. 检查简单单碱基重复
    match = patterns["duplication_single"].match(variant)
    if match:
        result["variant_type"] = "duplication"
        result["start_position"] = int(match.group(1))
        result["end_position"] = int(match.group(1))
        if match.group(2):  # 如果有指定重复的碱基
            result["alteration"] = match.group(2)
            result["duplication_length"] = 1
        else:
            # 如果没有指定碱基，长度仍为1，但碱基需要从参考序列获取
            result["duplication_length"] = 1
        return result

    # 5. 检查带序列的范围重复
    match = patterns["duplication_range_with_seq"].match(variant)
    if match:
        result["variant_type"] = "duplication"
        result["start_position"] = int(match.group(1))
        result["end_position"] = int(match.group(2))
        result["is_range"] = True
        result["alteration"] = match.group(3)
        result["duplication_length"] = len(match.group(3))
        return result

    # 6. 检查带长度的重复
    match = patterns["duplication_with_length"].match(variant)
    if match:
        result["variant_type"] = "duplication"
        result["start_position"] = int(match.group(1))
        result["end_position"] = int(match.group(2))
        result["is_range"] = True
        result["duplication_length"] = int(match.group(3))
        return result

    # 7. 检查范围重复
    match = patterns["duplication_range"].match(variant)
    if match:
        result["variant_type"] = "duplication"
        result["start_position"] = int(match.group(1))
        result["end_position"] = int(match.group(2))
        result["is_range"] = True
        # 计算重复长度
        result["duplication_length"] = result["end_position"] - result["start_position"] + 1
        return result

    # 8. 检查范围缺失（带下划线）
    match = patterns["deletion_range"].match(variant)
    if match:
        result["variant_type"] = "deletion"
        result["start_position"] = int(match.group(1))
        result["end_position"] = int(match.group(2))
        result["is_range"] = True
        result["reference"] = match.group(3) if match.group(3) else None
        # 计算缺失长度
        result["deletion_length"] = result["end_position"] - result["start_position"] + 1
        return result

    # 9. 检查串联重复（范围）
    match = patterns["tandem_repeat_range"].match(variant)
    if match:
        result["variant_type"] = "tandem_repeat"
        result["start_position"] = int(match.group(1))
        result["end_position"] = int(match.group(2))
        result["is_range"] = True
        result["repeat_unit"] = match.group(3) if match.group(3) else None
        result["repeat_count"] = int(match.group(4))
        return result

    # 10. 检查串联重复（单点）
    match = patterns["tandem_repeat_single"].match(variant)
    if match:
        result["variant_type"] = "tandem_repeat"
        result["start_position"] = int(match.group(1))
        result["end_position"] = int(match.group(1))
        result["repeat_unit"] = match.group(2) if match.group(2) else None
        result["repeat_count"] = int(match.group(3))
        return result

    # 11. 检查倒位
    if "inv" in variant.lower():
        result["variant_type"] = "inversion"
        result["has_inversion"] = True
        match = re.match(r'm\.(\d+)[_-](\d+)inv', variant)
        if match:
            result["start_position"] = int(match.group(1))
            result["end_position"] = int(match.group(2))
            result["is_range"] = True

    # 12. 检查插入
    if "ins" in variant.lower():
        result["variant_type"] = "insertion"
        match = re.match(r'm\.(\d+)[_-](\d+)ins([ACGT]+)', variant)
        if match:
            result["start_position"] = int(match.group(1))
            result["end_position"] = int(match.group(2))
            result["is_range"] = True
            result["alteration"] = match.group(3)

    # 13. 检查delins（缺失插入复合变异）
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

    # 如果无法解析，标记为未知
    if not result["variant_type"]:
        result["variant_type"] = "unknown"
        # 尝试提取位置信息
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
    输入三个 DNA 碱基（不区分大小写），返回线粒体氨基酸三字母缩写。
    若不是合法密码子，返回 None。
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
        'ATT': 'Ile', 'ATC': 'Ile',  # ATA 在 mt 不是 Ile
        'TTA': 'Leu', 'TTG': 'Leu', 'CTT': 'Leu', 'CTC': 'Leu', 'CTA': 'Leu', 'CTG': 'Leu',
        'AAA': 'Lys', 'AAG': 'Lys',
        'ATG': 'Met', 'ATA': 'Met',  # 线粒体：ATA → Met
        'TTT': 'Phe', 'TTC': 'Phe',
        'CCT': 'Pro', 'CCC': 'Pro', 'CCA': 'Pro', 'CCG': 'Pro',
        'TCT': 'Ser', 'TCC': 'Ser', 'TCA': 'Ser', 'TCG': 'Ser', 'AGT': 'Ser', 'AGC': 'Ser',
        'ACT': 'Thr', 'ACC': 'Thr', 'ACA': 'Thr', 'ACG': 'Thr',
        'TGG': 'Trp', 'TGA': 'Trp',  # 线粒体：TGA → Trp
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

    read_region = pd.read_csv("./MT_refactored_gff_simple.txt", sep=" ")

    # 你的代码里 chrom 可能是 “M” 或 “MT”，如果你是想筛 chrM，那么按如下写法
    read_mt_region = read_region[read_region["chromosome"] == "MT"]
    # 关键筛选条件：start <= start_position AND end >= end_position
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
    查找基因符号对应的转录本，并计算g.变异对应的c.位置

    Parameters:
    -----------
    m_variant_json : dict
        包含变异信息的字典，包括start_position, end_position, variant_type, reference, alteration等

    Returns:
    --------
    DataFrame
        包含转录本信息的DataFrame
    """

    reader = FastaReader("./chromosome/")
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

    # 根据变异类型获取参考序列和替代序列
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


    # 创建结果字典
    result_dict = {
        'Transcript': ['NC_012920.1'],
        'Chromosome': ['M'],
        'Start': [start_position],
        'End': [end_position],
        'Variant': [mcdna],
        'Reference': [ref_seq],
        'Alternate': [alt_seq],
        'Protein': [protein_change],  # 暂不处理
        'Strand': [strand]
    }

    # 创建DataFrame
    df = pd.DataFrame(result_dict)
    return df, genesymbol




# genesymbol = None
# m_DNA_input = "m.3861dup"
# if m_DNA_input != None:
#     m_DNA_input_json = classify_m_variant(m_DNA_input)
#     print(find_m(m_DNA_input_json, m_DNA_input))


