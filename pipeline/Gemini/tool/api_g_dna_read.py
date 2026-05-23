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

    # helper functions / objects (可选传入或放在 globals 中)
    reader: Optional[Any] = None,  # 需要有 get_sequence(chrom, start[, end]) 方法
    get_variant_suffix: Optional[Callable[[str], str]] = None,
    parse_variant_change: Optional[Callable[[str], Dict[str, Any]]] = None,
    find_transcripts_by_genesymbol: Optional[Callable[[List[str]], pd.DataFrame]] = None,
    find_transcripts_by_region: Optional[Callable[[pd.DataFrame], pd.DataFrame]] = None,
    reverse_complement: Optional[Callable[[str], str]] = None,
    normalize_variant: Optional[Callable[..., Tuple[Any, ...]]] = None,
    final_confirm: Optional[Callable[[pd.DataFrame, str], pd.DataFrame]] = None,
) -> Optional[pd.DataFrame]:
    """
    将 gDNA JSON 输入封装为函数，返回最终的 DataFrame 或 None。

    参数:
      - g_DNA_input_json: 包含键 'start_position', 'end_position', 'variant_type', 'variant_string' 等的 dict
      - results_list: 初始 results_list（当非空时不执行处理并返回 None）
      - genesymbol: 如果提供则尝试按 gene 查找转录本并为每个转录本产出一行
      - chromosome: 当 genesymbol 为 None 时，需提供 chromosome 才能获取序列

      - reader: 对象，必须实现 get_sequence(chrom, start[, end])（与原代码调用签名一致）
      - get_variant_suffix: 函数，接受 variant_string 返回 suffix（如原代码用到）
      - parse_variant_change: 函数，解析 suffix 得到 alt 等信息
      - find_transcripts_by_genesymbol / find_transcripts_by_region: transcript 查找函数
      - reverse_complement: 互补反向序列函数
      - normalize_variant: （可选）对 ref/alt 做规范化
      - final_confirm: （可选）对最终 df 做确认/过滤

    返回:
      - pandas.DataFrame 或 None
    """

    # 基本检查：只在 g_DNA_input_json 非 None 且 results_list 为空时执行
    if g_DNA_input_json is None or results_list != []:
        print("条件不满足：要么 g_DNA_input_json 为 None，或 results_list 不为空。未执行处理。")
        return None

    # 允许在 globals 中查找 helper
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
    # 重新绑定
    reader = required['reader']
    get_variant_suffix = required['get_variant_suffix']
    parse_variant_change = required['parse_variant_change']
    find_transcripts_by_genesymbol = required['find_transcripts_by_genesymbol']
    find_transcripts_by_region = required['find_transcripts_by_region']
    reverse_complement = required['reverse_complement']

    # 检查最关键的 helper
    missing = [name for name, f in required.items() if f is None]
    if missing:
        raise ValueError(f"缺少必要的 helper 或 reader: {missing}. 请作为参数传入或在全局定义。")

    # 解析 variant 细节并从参考序列中获取 ref/alt
    ref = alt = "/"
    start_pos_g = "/"
    end_pos_g = "/"
    variant_label = g_DNA_input_json.get("variant_string", "/")
    vtype = g_DNA_input_json.get("variant_type")
    # 容错：确保 numeric positions
    try:
        start_pos_raw = g_DNA_input_json.get("start_position")
        end_pos_raw = g_DNA_input_json.get("end_position")
        # 保持原样（有时可能为 int 或 str）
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

    # 计算 length（当两端可用）
    length = None
    if start_pos_val is not None and end_pos_val is not None:
        length = end_pos_val - start_pos_val + 1

    # 处理不同 variant_type（参考你给出的代码片段）
    if vtype == "substitution":
        # substitution: 取单碱基
        start_pos_g = start_pos_val
        end_pos_g = end_pos_val
        try:
            # 原代码用 single-arg get_sequence
            ref = reader.get_sequence(chromosome, start_pos_val)
        except TypeError:
            # 也许 reader.get_sequence 需要 (chrom, start, end)
            try:
                ref = reader.get_sequence(chromosome, start_pos_val, start_pos_val)
            except Exception:
                ref = "/"
        # alt 从 suffix 得到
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
            # 原始逻辑使用 start-1 的片段来包含前导碱基
            ref = reader.get_sequence(chromosome, int(start_pos_val - 1), int(start_pos_val - 1 + length))
            alt = reader.get_sequence(chromosome, int(start_pos_val - 1))
        except Exception:
            # 退化为直接提取 start..end
            try:
                ref = reader.get_sequence(chromosome, start_pos_val, end_pos_val)
            except Exception:
                ref = "/"
            alt = "/"

    elif vtype == "duplication":

        # 原始逻辑：试图寻找最左规范化位置（滚动直到 alt[-1] != alt[0]）
        # 初始化位置（保持变量类型为 int）
        start_pos_g = start_pos_val - 1 if start_pos_val is not None else "/"
        end_pos_g = start_pos_val if start_pos_val is not None else "/"
        try:
            start_now = int(start_pos_val - 1)
            end_now = int(start_pos_val - 1 + (length if length is not None else 1))
            ref = reader.get_sequence(chromosome, start_now)
            alt = reader.get_sequence(chromosome, start_now, end_now)
            print("refrefrefrefref", ref)
            print("altaltaltaltalt", alt)
            # 循环移动直到序列不再重复（保留防护以避免死循环）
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
            # 退化为直接读取周围小片段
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
        # 未知类型，尽量填写变异标签
        start_pos_g = start_pos_val if start_pos_val is not None else "/"
        end_pos_g = end_pos_val if end_pos_val is not None else "/"
        ref = "/"
        alt = "/"
        variant_label = g_DNA_input_json.get("variant_string", "/")

    # 标准化（可选）：如果用户提供 normalize_variant 函数，可在这里对 ref/alt/start/end 做进一步规范化
    if normalize_variant is not None and callable(normalize_variant):
        try:
            # 假设 normalize_variant 返回 (chrom, start, end, ref, alt)
            chrom_norm, start_norm, end_norm, ref_norm, alt_norm = normalize_variant(
                chromosome, start_pos_g, end_pos_g, ref, alt
            )
            chromosome = chrom_norm or chromosome
            start_pos_g = start_norm or start_pos_g
            end_pos_g = end_norm or end_pos_g
            ref = ref_norm or ref
            alt = alt_norm or alt
        except Exception:
            # 若 normalize 失败则忽略
            pass

    # 生成结果行：若有 genesymbol，则尝试对每个匹配的 transcript 生成一行
    rows = []

    # 准备基础字段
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

    # 如果提供 genesymbol，则尝试找到转录本（优先使用 find_transcripts_by_genesymbol，
    # 若没有结果或未传入 genesymbol，则尝试按区域查找）
    transcript_df = None
    if genesymbol:
        try:
            transcript_df = find_transcripts_by_genesymbol([genesymbol])
        except Exception:
            transcript_df = None

    # 如果没有通过基因名找到转录本，但有 region 信息且有 find_transcripts_by_region
    if (transcript_df is None or getattr(transcript_df, "empty", True)) and find_transcripts_by_region is not None:
        # 构建最简 region dataframe（若函数期望不同结构，调用方应传入合适的 helper）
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

    # 如果找到了 transcript_df，则为每一行生成输出行（尽量使用常见列名）
    if transcript_df is not None and not getattr(transcript_df, "empty", True):
        # 选择用于显示的列名（容错）
        for _, trow in transcript_df.iterrows():
            out = base_row.copy()
            # 常见的 transcript 列名： transcript_id, transcript, Transcript
            if 'transcript_id' in transcript_df.columns:
                out['Transcript'] = trow.get('transcript_id', out['Transcript']) or out['Transcript']
            elif 'transcript' in transcript_df.columns:
                out['Transcript'] = trow.get('transcript', out['Transcript']) or out['Transcript']
            elif 'Transcript' in transcript_df.columns:
                out['Transcript'] = trow.get('Transcript', out['Transcript']) or out['Transcript']
            # strand
            if 'strand' in transcript_df.columns:
                out['Strand'] = trow.get('strand', out['Strand']) or out['Strand']
            # chromosome/start/end 覆盖
            if 'chromosome' in transcript_df.columns and trow.get('chromosome') is not None:
                out['Chromosome'] = trow.get('chromosome')
            if 'start' in transcript_df.columns and trow.get('start') is not None:
                out['Start'] = trow.get('start')
            if 'end' in transcript_df.columns and trow.get('end') is not None:
                out['End'] = trow.get('end')
            # 如果 transcript_df 提供 Ref_Seq / protein info 可映射
            if 'refseq' in transcript_df.columns:
                out['Ref_Seq'] = trow.get('refseq', out['Ref_Seq'])
            if 'protein' in transcript_df.columns:
                out['Protein'] = trow.get('protein', out['Protein'])
            rows.append(out)
    else:
        # 没有找到转录本，返回单行基因组映射（Transcript 用 '/'）
        rows.append(base_row)

    # 构建 DataFrame
    df = pd.DataFrame(rows, columns=["Transcript", "Chromosome", "Start", "End", "Variant",
                                     "Reference", "Alternate", "Protein", "Ref_Seq", "Strand"])

    # 最终确认/过滤（可选）
    if final_confirm is not None and callable(final_confirm):
        try:
            df = final_confirm(df, genesymbol)
        except Exception:
            # 若 final_confirm 失败则忽略
            pass

    # 美化：将 None 或 NaN 替换为 '/'
    df = df.fillna("/")
    # 将所有非 str 字段（如 int）保持原样，但如果是 None 转为 '/'
    df = df.replace({None: "/"})

    # # 输出信息并返回
    # if not df.empty:
    #     print("生成的 gDNA 结果表：")
    #     print(df.to_string(index=False))
    # else:
    #     print("最终数据为空。")

    return df

def classify_g_variant(g_variant):
    """
    对 g. 变异字符串进行分类并返回结构化 JSON

    Parameters:
    -----------
    g_variant : str
        g. 变异字符串，如 "g.6128T>G" 或 "g.11089310AG[1]"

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

    # 统一去除前后空白
    variant = g_variant.strip()

    # 定义正则表达式模式（大小写不敏感）
    patterns = {
        # substitution: g.6128T>G 或 g.2086C>T
        "substitution": re.compile(r'^g\.(\d+)([ACGT])?>?([ACGT])$', re.IGNORECASE),

        # deletion single: g.55040074delT 或 g.80811266del
        "deletion_single": re.compile(r'^g\.(\d+)del([ACGT]+)?$', re.IGNORECASE),

        # deletion range: g.80811266_81194921del 或 g.1440-1469del
        "deletion_range": re.compile(r'^g\.(\d+)[_-](\d+)del([ACGT]+)?$', re.IGNORECASE),

        # duplication with explicit seq: g.445_446dupG 或 g.2590_2591dupC
        "duplication_single": re.compile(r'^g\.(\d+)[_-](\d+)dup([ACGT]+)$', re.IGNORECASE),

        # duplication range without seq: g.177008_177009dup
        "duplication_range": re.compile(r'^g\.(\d+)[_-](\d+)dup$', re.IGNORECASE),

        # duplication with length: g.15815_22218dup6404
        "duplication_with_length": re.compile(r'^g\.(\d+)[_-](\d+)dup(\d+)$', re.IGNORECASE),

        # deletion with hyphen: g.1440-1469del  （冗余以兼容两种写法）
        "deletion_range_hyphen": re.compile(r'^g\.(\d+)-(\d+)del([ACGT]+)?$', re.IGNORECASE),

        # insertion: g.80811266_80811267insGGT or g.80811266insT (single-pos ins handled below)
        "insertion_range": re.compile(r'^g\.(\d+)[_-](\d+)ins([ACGT]+)$', re.IGNORECASE),
        "insertion_single": re.compile(r'^g\.(\d+)ins([ACGT]+)$', re.IGNORECASE),

        # delins: g.80811266delinsT, g.80811266_81194921delinsGGT
        "delins": re.compile(r'^g\.(\d+)(?:[_-](\d+))?del([ACGT]+)?ins([ACGT]+)$', re.IGNORECASE),

        # inversion: g.80811266_81194921inv or g.1000_2000inv
        "inversion": re.compile(r'^g\.(\d+)[_-](\d+)inv$', re.IGNORECASE),

        # tandem repeat: g.11089310AG[1], g.40346474CCCCG[3]
        # 捕获：起始位点，(可选) end，重复单元（一个或多个碱基），方括号内的重复次数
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

    # 2. tandem repeat (优先于其他基于方括号的解析)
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

    # 无法解析的情况：尝试提取位置并标记 unknown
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
    查找基因符号对应的转录本，并计算g.变异对应的c.位置

    Parameters:
    -----------
    genesymbol : str
        基因符号，如"PROC"
    g_variant : str
        g.变异字符串，如"g.6128T>G"

    Returns:
    --------
    list
        包含每个符合条件的转录本及其c.位置的字典列表
    """
    # 提取g.变异中的位置数字
    cff = pd.read_csv("./refactored_gff_simple.txt", sep=" ")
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
    # 筛选指定基因符号的行
    gene_data = cff[cff["GeneSymbol"] == genesymbol]
    if gene_data.empty:
        print(f"未找到基因符号 {genesymbol}")
        return []

    results = []

    gff_inform = get_gff(genesymbol)
    gff_with_cdna_range = define_cdna_range(gff_inform)
    #print(gff_with_cdna_range["TranscriptID"])
    # 按转录本ID分组
    result_list = []

    gene_start, end_end = find_gene_region(genesymbol)
    gene_length = end_end - gene_start + 1
    print(gene_start, end_end)
    for transcript_id, group in gene_data.groupby("transcript_id"):
        # 获取mRNA行
        mrna_row = group[group["region"] == "mRNA"]
        if mrna_row.empty:
            continue

        # 获取转录本的基本信息
        strand = mrna_row["strand"].iloc[0]
        # 检查转录本长度是否大于g位置
        if gene_length < g_position_start:
            print(f"转录本 {transcript_id} 长度({gene_length})小于g.{g_position_start}，跳过")
            continue

        # 计算mRNA上的相对位置（从转录本起始开始）
        if strand == "+":
            # 负链：从mRNA末尾反向计算

            ref_get = ref
            alt_get = alt
            seq_change_get = seq_change
            mrna_relative_pos_start = gene_start + g_position_start - 1
            if seq_len > 1:
                mrna_relative_pos_end = mrna_relative_pos_start + seq_len - 1
        else:
            # 负链：从mRNA末尾反向计算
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
#     # 读取GFF文件
#     cff = pd.read_csv("./refactored_gff_simple.txt", sep=" ")
#     print("GFF文件内容:")
#     print(cff.head())
#
#     # 测试函数
#     # 测试不同类型的变异位置
#     input_data = [
#         ["LAMP2", "g.15815_15816delinsA"],  # 可能在CDS内
#     ]
#
#     for gene_symbol, g_variant in input_data:
#         print(f"\n处理基因: {gene_symbol}, 变异: {g_variant}")
#         #results = find_g(gene_symbol, g_variant)
#         g_variant_json = classify_g_variant(g_variant)
#         print(g_variant_json)
#         results = find_g(gene_symbol, g_variant_json)
#         print(results)