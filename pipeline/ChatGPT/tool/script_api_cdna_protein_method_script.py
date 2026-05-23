from typing import Callable, Optional, List, Any, Dict, Tuple
import pandas as pd
import os
import numpy as np
def process_cdna_input(
    cDNA_input: Optional[str],
    results_list: List[Any],
    genesymbol: str,
    NM_input: Optional[str],
    tail: Optional[str] = None,
    protein: Optional[Any] = None,
    protein_result_json: Optional[List[Dict[str, Any]]] = None,

    # helper functions (必须提供或在全局可用)
    parse_cdna: Optional[Callable[[str], Dict[str, Any]]] = None,
    search_genes_in_gencode: Optional[Callable[[str], pd.DataFrame]] = None,
    find_transcripts_by_genesymbol: Optional[Callable[[List[str]], pd.DataFrame]] = None,
    find_transcripts_by_region: Optional[Callable[[pd.DataFrame], pd.DataFrame]] = None,
    find_cDNA_location: Optional[Callable[[pd.DataFrame, Dict[str, Any], Optional[str]], List[Any]]] = None,
    normalize_variant: Optional[Callable[..., Tuple[Any, ...]]] = None,
    tandem_normalize_variant: Optional[Callable[..., Tuple[Any, ...]]] = None,
    final_confirm: Optional[Callable[[pd.DataFrame, str], pd.DataFrame]] = None,
    get_diff: Optional[Callable[[str, str], str]] = None,
    compare_sequences: Optional[Callable[[str, str], Dict[str, List[int]]]] = None,
    reverse_complement: Optional[Callable[[str], str]] = None,
    protein_normalized: Optional[Callable[[str, str], Dict[str, Any]]] = None,
) -> Optional[pd.DataFrame]:
    """
    将给定片段封装为一个函数，返回最终的 DataFrame（若无结果返回 None）。

    参数:
      - cDNA_input: 用户输入的 cDNA 字符串（或 None）
      - results_list: 初始 results_list（当为空列表时才执行流程）
      - genesymbol: 基因符号
      - NM_input: 可选的 RefSeq 编号（用于 find_cDNA_location）
      - tail: 可选的尾巴序列，用于过滤
      - protein: 若要按蛋白位置过滤则传入非 None
      - protein_result_json: 与 protein 相关的 JSON 结果（列表）

      - parse_cdna 等一系列 helper 函数需传入对应函数实现（若传入 None 会抛出 ValueError）

    返回:
      - pandas.DataFrame: 过滤并美化后的结果表格（已保存为 CSV），若未处理则返回 None。
    """

    # ---- 验证必需的 helper 函数 ----
    required_helpers = {
        'parse_cdna': parse_cdna,
        'search_genes_in_gencode': search_genes_in_gencode,
        'find_transcripts_by_genesymbol': find_transcripts_by_genesymbol,
        'find_transcripts_by_region': find_transcripts_by_region,
        'find_cDNA_location': find_cDNA_location,
        'normalize_variant': normalize_variant,
        'tandem_normalize_variant': tandem_normalize_variant,
        'final_confirm': final_confirm,
        'get_diff': get_diff,
        'compare_sequences': compare_sequences,
        'reverse_complement': reverse_complement,
        'protein_normalized': protein_normalized,
    }
    # 允许在全局定义这些函数（即如果传 None，则尝试从 globals() 中获取）
    for name, func in list(required_helpers.items()):
        if func is None:
            required_helpers[name] = globals().get(name)
        else:
            required_helpers[name] = func

    # 如果依然缺失则报错提醒
    missing = [name for name, f in required_helpers.items() if f is None]
    if missing:
        raise ValueError(f"缺少必要的 helper 函数: {missing}. 请将它们作为参数传入或在全局定义。")

    # 重新绑定到局部变量以便调用
    parse_cdna = required_helpers['parse_cdna']
    search_genes_in_gencode = required_helpers['search_genes_in_gencode']
    find_transcripts_by_genesymbol = required_helpers['find_transcripts_by_genesymbol']
    find_transcripts_by_region = required_helpers['find_transcripts_by_region']
    find_cDNA_location = required_helpers['find_cDNA_location']
    normalize_variant = required_helpers['normalize_variant']
    tandem_normalize_variant = required_helpers['tandem_normalize_variant']
    final_confirm = required_helpers['final_confirm']
    get_diff = required_helpers['get_diff']
    compare_sequences = required_helpers['compare_sequences']
    reverse_complement = required_helpers['reverse_complement']
    protein_normalized = required_helpers['protein_normalized']

    # ---- 主流程 ----
    if cDNA_input is None or results_list != []:
        print("条件不满足：要么 cDNA_input 为 None，或 results_list 不为空。未执行处理。")
        return None

    # 解析 cDNA
    cDNA_info = parse_cdna(cDNA_input)
    print("cDNA_info:", cDNA_info)
    print(f"搜索基因: {genesymbol}")

    # 执行预测 / 查找基因
    result_df = search_genes_in_gencode(genesymbol)
    print("search_genes_in_gencode 返回: ")
    print(result_df)

    # 查找转录本
    if result_df is None or (hasattr(result_df, 'empty') and result_df.empty):
        # 如果没有搜索到位点，按 gene symbol 查找转录本（传入一个 list）
        result_df_for_search = [genesymbol]
        transcript_results = find_transcripts_by_genesymbol(result_df_for_search)
    else:
        transcript_results = find_transcripts_by_region(result_df)

    if transcript_results is None or (hasattr(transcript_results, 'empty') and transcript_results.empty):
        print("未找到匹配的转录本")
        return None

    print("\n找到的转录本信息:")
    display_columns = ['transcript_id', 'GeneSymbol', 'region', 'chromosome', 'start', 'end', 'strand']
    # 有些 dataframe 可能不包含全部列，因此先做列存在性检查
    available_cols = [c for c in display_columns if c in transcript_results.columns]
    transcript_df = transcript_results[available_cols].copy()
    print(transcript_df)

    # 定位 cDNA 到基因组
    results = find_cDNA_location(transcript_df, cDNA_info, NM_input)
    print("GeneSymbol:", genesymbol, "cDNA:", cDNA_input)

    if not results:
        print("未找到任何位置结果")
        return None

    # 过滤 None 并计数
    filtered_data = [item for item in results if item is not None]
    print("过滤后的数据数量:", len(filtered_data))

    # 如果没有数据直接返回
    if len(filtered_data) == 0:
        print("无有效数据")
        return None

    # 根据变异类型生成列名并规范化变异表示
    cclass = cDNA_info.get("class")
    if cclass == "tandem_repeat":
        columns = ['Transcript', 'Chromosome', 'Start', 'End', 'Variant', 'Reference', 'Alternate', "Protein",
                   "Ref_Seq", "Strand", "Count"]
        # 处理 tandem repeat normalization
        for i in range(len(filtered_data)):
            # 假设 filtered_data[i] 的索引布置与原代码一致
            ref_len = len(filtered_data[i][5]) if len(filtered_data[i]) > 5 and filtered_data[i][5] is not None else 0
            alt_len = len(filtered_data[i][6]) if len(filtered_data[i]) > 6 and filtered_data[i][6] is not None else 0
            if alt_len > ref_len:
                filtered_data[i][1], filtered_data[i][2], filtered_data[i][3], filtered_data[i][5], filtered_data[i][6] = tandem_normalize_variant(
                    "dup", filtered_data[i][1], filtered_data[i][2], filtered_data[i][3],
                    filtered_data[i][5], filtered_data[i][6], filtered_data[i][9],
                    cDNA_info.get("repeat_count"), filtered_data[i][10], cDNA_info.get("repeat_seq")
                )
            else:
                # 当为删除时
                filtered_data[i][1], filtered_data[i][2], filtered_data[i][3], filtered_data[i][5], filtered_data[i][6] = tandem_normalize_variant(
                    "del", filtered_data[i][1], filtered_data[i][2], filtered_data[i][3],
                    filtered_data[i][5], filtered_data[i][6], filtered_data[i][9],
                    cDNA_info.get("repeat_count"), filtered_data[i][10], cDNA_info.get("repeat_seq")
                )
    elif cclass == 'sequence_variant':
        columns = ['Transcript', 'Chromosome', 'Start', 'End', 'Variant', 'Reference', 'Alternate', "Protein",
                   "Ref_Seq", "Strand"]
        # 处理 sequence_variant normalization
        for i in range(len(filtered_data)):
            filtered_data[i][1], filtered_data[i][2], filtered_data[i][3], filtered_data[i][5], filtered_data[i][6] = normalize_variant(
                cDNA_info.get("op"), filtered_data[i][1], filtered_data[i][2], filtered_data[i][3],
                filtered_data[i][5], filtered_data[i][6]
            )
    else:
        columns = ['Transcript', 'Chromosome', 'Start', 'End', 'Variant', 'Reference', 'Alternate', "Protein",
                   "Ref_Seq", "Strand"]

    # 创建 DataFrame
    df = pd.DataFrame(filtered_data, columns=columns[:len(filtered_data[0]) if filtered_data and isinstance(filtered_data[0], (list,tuple)) else len(columns)])
    # 有时列数可能和 columns 不完全匹配，尝试确保列名数与数据列数一致
    if df.shape[1] != len(columns):
        # 若不匹配，尽量用前 n 个列名
        df.columns = columns[:df.shape[1]]

    # final confirm
    df = final_confirm(df, genesymbol)

    # tail 过滤逻辑
    if tail is not None and not df.empty:
        keep_rows = []
        for df_num in df.index.tolist():
            ref = df.at[df_num, "Reference"]
            alt = df.at[df_num, "Alternate"]
            diff_ref_alt = get_diff(ref, alt)

            strand = df.at[df_num, "Strand"]
            if strand == "+":
                if diff_ref_alt == tail:
                    keep_rows.append(df_num)
                else:
                    comn_diff = compare_sequences(diff_ref_alt, tail)
                    # 原始逻辑检查 diff_a[0] == diff_b[1]
                    if comn_diff.get("diff_a") and comn_diff.get("diff_b"):
                        if comn_diff["diff_a"][0] != "" and comn_diff["diff_b"][1]!="":
                            if comn_diff["diff_a"][0] == comn_diff["diff_b"][1]:
                                keep_rows.append(df_num)

            else:
                rc_tail = reverse_complement(tail)
                if diff_ref_alt == rc_tail:
                    keep_rows.append(df_num)
                else:
                    comn_diff = compare_sequences(diff_ref_alt, rc_tail)
                    if comn_diff.get("diff_a") and comn_diff.get("diff_b"):
                        if comn_diff["diff_a"][0] != "" and comn_diff["diff_b"][1]!="":
                            if comn_diff["diff_a"][0] == comn_diff["diff_b"][1]:
                                keep_rows.append(df_num)

        df = df.loc[keep_rows].reset_index(drop=True)

    # protein 过滤逻辑
    if protein is not None and not df.empty and protein_result_json:
        # 解析 start / end
        start_protein_pos = protein_result_json[0]["start_position"]
        start_reference_aa = protein_result_json[0]['reference_aas'][0]

        has_end_position = "end_position" in protein_result_json[0] and len(protein_result_json[0]['reference_aas']) > 1
        if has_end_position:
            end_protein_pos = protein_result_json[0]["end_position"]
            end_reference_aa = protein_result_json[0]['reference_aas'][1]

        indices_to_keep = []
        for idx, transcript in df["Transcript"].items():
            print("processing index:", idx, "transcript:", transcript)
            try:
                protein_start = protein_normalized(transcript, str(start_protein_pos))['codons'][0]['amino_acid']
                if protein_start != start_reference_aa:
                    continue
                if has_end_position:
                    protein_end = protein_normalized(transcript, str(end_protein_pos))['codons'][0]['amino_acid']
                    if protein_end != end_reference_aa:
                        continue
                indices_to_keep.append(idx)
            except Exception as e:
                print(f"Error processing index {idx}: {e}")
                continue
        df = df.loc[indices_to_keep]

    # # 美化显示（原样打印）
    # if not df.empty:
    #     print("美化表格:")
    #     print(df.to_string(index=False))
    # else:
    #     print("最终数据为空。")

    return df


def process_protein_list(
        cDNA_list: List[str],
        cDNA_input: Optional[str],
        genesymbol: str,
        NM_input: Optional[str],
        tail: Optional[str] = None,
        protein: Optional[Any] = None,
        protein_result_json: Optional[List[Dict[str, Any]]] = None,

        # Helper functions
        parse_cdna: Optional[Callable[[str], Dict[str, Any]]] = None,
        search_genes_in_gencode: Optional[Callable[[str], pd.DataFrame]] = None,
        find_transcripts_by_genesymbol: Optional[Callable[[List[str]], pd.DataFrame]] = None,
        find_transcripts_by_region: Optional[Callable[[pd.DataFrame], pd.DataFrame]] = None,
        find_cDNA_location: Optional[Callable[[pd.DataFrame, Dict[str, Any], Optional[str]], List[Any]]] = None,
        normalize_variant: Optional[Callable[..., Tuple[Any, ...]]] = None,
        final_confirm: Optional[Callable[[pd.DataFrame, str], pd.DataFrame]] = None,
        final_confirm_protein: Optional[Callable[[pd.DataFrame, str, bool], pd.DataFrame]] = None,
        get_diff: Optional[Callable[[str, str], str]] = None,
        compare_sequences: Optional[Callable[[str, str], Dict[str, List[int]]]] = None,
        reverse_complement: Optional[Callable[[str], str]] = None,
        protein_normalized: Optional[Callable[[str, str], Dict[str, Any]]] = None,
        is_valid_protein: Optional[Callable[[str], bool]] = None,
        extract_first_amino_acid: Optional[Callable[[str], str]] = None,
) -> Tuple[pd.DataFrame, List[Any]]:
    """
    处理cDNA列表并查找基因组位置

    参数:
      - cDNA_list: cDNA列表
      - cDNA_input: 用户输入的cDNA字符串（或None）
      - genesymbol: 基因符号
      - NM_input: 可选的RefSeq编号
      - tail: 可选的尾部序列，用于过滤
      - protein: 蛋白质变异描述
      - protein_result_json: 蛋白质分析结果

      - parse_cdna等一系列helper函数需传入对应函数实现

    返回:
      - Tuple[pd.DataFrame, List[Any]]: 处理结果的DataFrame和结果列表
    """

    # ---- 验证必需的helper函数 ----
    required_helpers = {
        'parse_cdna': parse_cdna,
        'search_genes_in_gencode': search_genes_in_gencode,
        'find_transcripts_by_genesymbol': find_transcripts_by_genesymbol,
        'find_transcripts_by_region': find_transcripts_by_region,
        'find_cDNA_location': find_cDNA_location,
        'normalize_variant': normalize_variant,
        'final_confirm': final_confirm,
        'final_confirm_protein': final_confirm_protein,
        'get_diff': get_diff,
        'compare_sequences': compare_sequences,
        'reverse_complement': reverse_complement,
        'protein_normalized': protein_normalized,
        'is_valid_protein': is_valid_protein,
        'extract_first_amino_acid': extract_first_amino_acid,
    }

    # 允许在全局定义这些函数
    for name, func in list(required_helpers.items()):
        if func is None:
            required_helpers[name] = globals().get(name)
        else:
            required_helpers[name] = func

    # 如果依然缺失则报错提醒
    missing = [name for name, f in required_helpers.items() if f is None]
    if missing:
        raise ValueError(f"缺少必要的helper函数: {missing}. 请将它们作为参数传入或在全局定义。")

    # 重新绑定到局部变量以便调用
    parse_cdna = required_helpers['parse_cdna']
    search_genes_in_gencode = required_helpers['search_genes_in_gencode']
    find_transcripts_by_genesymbol = required_helpers['find_transcripts_by_genesymbol']
    find_transcripts_by_region = required_helpers['find_transcripts_by_region']
    find_cDNA_location = required_helpers['find_cDNA_location']
    normalize_variant = required_helpers['normalize_variant']
    final_confirm = required_helpers['final_confirm']
    final_confirm_protein = required_helpers['final_confirm_protein']
    get_diff = required_helpers['get_diff']
    compare_sequences = required_helpers['compare_sequences']
    reverse_complement = required_helpers['reverse_complement']
    protein_normalized = required_helpers['protein_normalized']
    is_valid_protein = required_helpers['is_valid_protein']
    extract_first_amino_acid = required_helpers['extract_first_amino_acid']

    # ---- 主流程 ----
    results_list = []
    cDNA_info = None
    for cDNA in cDNA_list:
        # 如果指定了cDNA_input，只处理匹配的cDNA
        if cDNA_input is not None:
            if cDNA != cDNA_input:
                continue

        if cDNA is not None:
            print(cDNA)
            cDNA_info = parse_cdna(cDNA)
            print(cDNA_info)
            print(f"搜索基因: {genesymbol}")

            # 执行预测
            result_df = search_genes_in_gencode(genesymbol)

            # 查找转录本
            if result_df.empty:
                result_df_list = [genesymbol]
                transcript_results = find_transcripts_by_genesymbol(result_df_list)
            else:
                transcript_results = find_transcripts_by_region(result_df)
                if transcript_results.empty:
                    transcript_results = find_transcripts_by_genesymbol(np.array(result_df["gene_name"]).tolist())

            if not transcript_results.empty:
                print("\n找到的转录本信息:")
                display_columns = ['transcript_id', 'GeneSymbol', 'region', 'chromosome', 'start', 'end', 'strand']
                transcript_df = transcript_results[display_columns]
                results = find_cDNA_location(transcript_df, cDNA_info, NM_input)
                results_list.append(results)
            else:
                print("未找到匹配的转录本")

            print("GeneSymbol:", genesymbol, "cDNA:", cDNA)

    # 处理结果列表
    if results_list:
        # 展平结果列表
        results_list = [item for sublist in results_list for item in sublist]

        # 过滤None值
        filtered_data = [item for item in results_list if item is not None]

        print("过滤后的数据数量:", len(filtered_data))

        # 转换为DataFrame
        columns = ['Transcript', 'Chromosome', 'Start', 'End', 'Variant', 'Reference', 'Alternate',
                   "Protein", "Ref_Seq", "Strand"]

        if cDNA_info is not None:
            if cDNA_info['class'] == 'sequence_variant':
            # 处理 sequence_variant normalization
                for i in range(len(filtered_data)):
                    filtered_data[i][1], filtered_data[i][2], filtered_data[i][3], filtered_data[i][5], filtered_data[i][
                        6] = normalize_variant(
                        cDNA_info.get("op"), filtered_data[i][1], filtered_data[i][2], filtered_data[i][3],
                        filtered_data[i][5], filtered_data[i][6]
                    )


        df = pd.DataFrame(filtered_data, columns=columns)
        df = final_confirm(df, genesymbol)

        # 蛋白质处理逻辑
        if protein is not None:
            if is_valid_protein(protein):
                df = final_confirm_protein(df, protein, True)

            else:
                if protein_result_json and protein_result_json[0]["variant_type"] == "dup":
                    start_protein_pos = protein_result_json[0]["start_position"]
                    for idx, transcript in df["Transcript"].items():
                        print("processing index:", idx, "transcript:", transcript)
                        try:
                            protein_j_temp = protein_normalized(transcript, f"{start_protein_pos}")
                            if protein_j_temp and "codons" in protein_j_temp and len(protein_j_temp["codons"]) > 0:
                                aa = protein_j_temp['codons'][0].get('amino_acid')
                                codon_num = protein_j_temp['codons'][0].get('codon_number')
                                df.at[idx, "Protein"] = f"{aa}{codon_num}dup"
                            else:
                                df.at[idx, "Protein"] = None
                        except Exception as e:
                            print(f"Error processing transcript at index {idx}: {e}")
                            df.at[idx, "Protein"] = None
                        print(df.at[idx, "Protein"])

                codon_first_change = extract_first_amino_acid(protein)
                df = final_confirm_protein(df, codon_first_change, False)

        # 尾部序列过滤
        if tail is not None and not df.empty:
            keep_rows = []

            for df_num in df.index.tolist():
                ref = df.at[df_num, "Reference"]
                alt = df.at[df_num, "Alternate"]

                diff_ref_alt = get_diff(ref, alt)

                if df.at[df_num, "Strand"] == "+":
                    if diff_ref_alt == tail:
                        keep_rows.append(df_num)
                    else:
                        comn_diff = compare_sequences(diff_ref_alt, tail)
                        if comn_diff.get("diff_a") and comn_diff.get("diff_b"):
                            if comn_diff["diff_a"][0] != "" and comn_diff["diff_b"][1] != "":
                                if comn_diff["diff_a"][0] == comn_diff["diff_b"][1]:
                                    keep_rows.append(df_num)
                else:
                    rc_tail = reverse_complement(tail)
                    if diff_ref_alt == rc_tail:
                        keep_rows.append(df_num)
                    else:
                        comn_diff = compare_sequences(diff_ref_alt, rc_tail)
                        if comn_diff.get("diff_a") and comn_diff.get("diff_b"):
                            if comn_diff["diff_a"][0] != "" and comn_diff["diff_b"][1] != "":
                                if comn_diff["diff_a"][0] == comn_diff["diff_b"][1]:
                                    keep_rows.append(df_num)

            if keep_rows:
                df = df.loc[keep_rows].reset_index(drop=True)
            else:
                df = pd.DataFrame()  # 返回空DataFrame

        # 输出结果
        if not df.empty:
            print("\n美化表格:")
            print(df.to_string(index=False))

        return df, results_list
    else:
        print("没有找到任何结果")
        return pd.DataFrame(), []