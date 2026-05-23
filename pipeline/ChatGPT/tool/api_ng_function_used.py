from api_find_position_acid import FastaReader

import pandas as pd
import re
from api_get_seq_information_cmd import get_gff, define_cdna_range, seq_to_c

import json


def classify_m_variant(g_variant):
    """
    对g.变异字符串进行分类并返回结构化JSON

    Parameters:
    -----------
    g_variant : str
        g.变异字符串，如"g.6128T>G"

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
        # 简单替换：g.C2086T, g.6128T>G
        "substitution": re.compile(r'g\.(\d+)([ACGT])?>?([ACGT])$'),

        # 简单单碱基重复：g.3999dup, g.3999dupA
        "duplication_single": re.compile(r'g\.(\d+)dup([ACGT]?)$'),

        # 简单缺失：g.55040074delT, g.55040074del
        "deletion_single": re.compile(r'g\.(\d+)del([ACGT]?)$'),

        # 范围缺失：g.80811266_81194921del, g.1440-1469del
        "deletion_range": re.compile(r'g\.(\d+)[_-](\d+)(?:del([ACGT]+)?)?$'),

        # 范围重复（带指定序列）：g.445_446dupG, g.2590_2591dupC
        "duplication_range_with_seq": re.compile(r'g\.(\d+)[_-](\d+)dup([ACGT]+)$'),

        # 范围重复（不带序列）：g.177008_177009dup
        "duplication_range": re.compile(r'g\.(\d+)[_-](\d+)dup$'),

        # 带长度的重复：g.15815_22218dup6404
        "duplication_with_length": re.compile(r'g\.(\d+)[_-](\d+)dup(\d+)$'),

        # 范围缺失（带内含子标记）：g.1440-1469del
        "deletion_range_hyphen": re.compile(r'g\.(\d+)-(\d+)(?:del([ACGT]+)?)?$'),

        # 串联重复（单点）：g.5000AG[1], g.5000(AG)[1]
        "tandem_repeat_single": re.compile(r'g\.(\d+)(?:\(?([ACGT]+)\)?)?\[(\d+)\]$'),

        # 串联重复（范围）：g.5000_5001AG[1], g.5000_5001(AG)[1]
        "tandem_repeat_range": re.compile(r'g\.(\d+)[_-](\d+)(?:\(?([ACGT]+)\)?)?\[(\d+)\]$')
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
        match = re.match(r'g\.(\d+)[_-](\d+)inv', variant)
        if match:
            result["start_position"] = int(match.group(1))
            result["end_position"] = int(match.group(2))
            result["is_range"] = True

    # 12. 检查插入
    if "ins" in variant.lower():
        result["variant_type"] = "insertion"
        match = re.match(r'g\.(\d+)[_-](\d+)ins([ACGT]+)', variant)
        if match:
            result["start_position"] = int(match.group(1))
            result["end_position"] = int(match.group(2))
            result["is_range"] = True
            result["alteration"] = match.group(3)

    # 13. 检查delins（缺失插入复合变异）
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

    # 如果无法解析，标记为未知
    if not result["variant_type"]:
        result["variant_type"] = "unknown"
        # 尝试提取位置信息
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
    cff = pd.read_csv("./refactored_gff_simple.txt", sep=" ")

    # 过滤 GeneSymbol 匹配的行
    match = cff[cff["GeneSymbol"] == genesymbol]

    if match.empty:
        return None  # 或者 raise Exception("Gene not found")

    # 返回第一行的 chromosome 列
    return match.iloc[0]["chromosome"]


def find_g_nc(chrom, g_variant_json, gcdna):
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
    # 根据变异类型获取参考序列和替代序列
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

    # 创建结果字典
    result_dict = {
        'Transcript': [chr_to_refseq(str(chrom))],
        'Chromosome': [chrom],
        'Start': [start_position],
        'End': [end_position],
        'Variant': [gcdna],
        'Reference': [ref_seq],
        'Alternate': [alt_seq],
        'Protein': [''],  # 暂不处理
        'Strand': ['+']
    }

    # 创建DataFrame
    df = pd.DataFrame(result_dict)
    return df.to_string(index=False)


genesymbol = "TUBA8"
chromosome = fast_find_gene(genesymbol)
print(chromosome)
g_DNA_input = "g.18140070C>T"
g_DNA_input_json = classify_m_variant(g_DNA_input)
print(g_DNA_input_json)
print(find_g_nc(chromosome, g_DNA_input_json, g_DNA_input))