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

    # helper functions (must be provided or available globally)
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
    Encapsulate the given fragment as a function, returning the final DataFrame (or None if no result).

    Parameters:
      - cDNA_input: user input cDNA string (or None)
      - results_list: initial results_list (process only when empty)
      - genesymbol: gene symbol
      - NM_input: optional RefSeq ID (used in find_cDNA_location)
      - tail: optional tail sequence for filtering
      - protein: pass non-None to filter by protein position
      - protein_result_json: JSON results related to protein (list)

      - parse_cdna and other helper functions must be provided (ValueError raised if None)

    Returns:
      - pandas.DataFrame: filtered and formatted result table, or None if not processed.
    """

    # ---- Validate required helper functions ----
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
    # Allow defining these functions globally (if None is passed, try to get from globals())
    for name, func in list(required_helpers.items()):
        if func is None:
            required_helpers[name] = globals().get(name)
        else:
            required_helpers[name] = func

    # Report error if still missing
    missing = [name for name, f in required_helpers.items() if f is None]
    if missing:
        raise ValueError(f"Missing required helper functions: {missing}. Please pass them as parameters or define globally.")

    # Rebind to local variables for calling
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

    # ---- Main flow ----
    if cDNA_input is None or results_list != []:
        #print("Condition not met: cDNA_input is None, or results_list is not empty. No processing performed.")
        return None

    # Parse cDNA
    cDNA_info = parse_cdna(cDNA_input)
    #print("cDNA_info:", cDNA_info)
    #print(f"Searching gene: {genesymbol}")

    # Execute prediction / gene search
    result_df = search_genes_in_gencode(genesymbol)
    #print("search_genes_in_gencode returned: ")
    ##print(result_df)

    # Find transcripts
    if result_df is None or (hasattr(result_df, 'empty') and result_df.empty):
        # If no site found, search transcripts by gene symbol (pass a list)
        result_df_for_search = [genesymbol]
        transcript_results = find_transcripts_by_genesymbol(result_df_for_search)
    else:
        transcript_results = find_transcripts_by_region(result_df)

    if transcript_results is None or (hasattr(transcript_results, 'empty') and transcript_results.empty):
        #print("No matching transcripts found")
        return None

    #print("\nTranscript information found:")
    display_columns = ['transcript_id', 'GeneSymbol', 'region', 'chromosome', 'start', 'end', 'strand']
    # Some dataframes may not contain all columns, check column existence first
    available_cols = [c for c in display_columns if c in transcript_results.columns]
    transcript_df = transcript_results[available_cols].copy()
    ##print(transcript_df)

    # Map cDNA to genome
    results = find_cDNA_location(transcript_df, cDNA_info, NM_input)
    #print("GeneSymbol:", genesymbol, "cDNA:", cDNA_input)

    if not results:
        print("No position results found")
        return None

    # Filter None and count
    filtered_data = [item for item in results if item is not None]
    #print("Filtered data count:", len(filtered_data))

    # Return if no data
    if len(filtered_data) == 0:
        print("No valid data")
        return None

    # Generate column names and normalize variant representation based on variant type
    cclass = cDNA_info.get("class")
    if cclass == "tandem_repeat":
        columns = ['Transcript', 'Chromosome', 'Start', 'End', 'Variant', 'Reference', 'Alternate', "Protein",
                   "Ref_Seq", "Strand", "Count"]
        # Handle tandem repeat normalization
        for i in range(len(filtered_data)):
            # Assume filtered_data[i] index layout matches original code
            ref_len = len(filtered_data[i][5]) if len(filtered_data[i]) > 5 and filtered_data[i][5] is not None else 0
            alt_len = len(filtered_data[i][6]) if len(filtered_data[i]) > 6 and filtered_data[i][6] is not None else 0
            if alt_len > ref_len:
                filtered_data[i][1], filtered_data[i][2], filtered_data[i][3], filtered_data[i][5], filtered_data[i][6] = tandem_normalize_variant(
                    "dup", filtered_data[i][1], filtered_data[i][2], filtered_data[i][3],
                    filtered_data[i][5], filtered_data[i][6], filtered_data[i][9],
                    cDNA_info.get("repeat_count"), filtered_data[i][10], cDNA_info.get("repeat_seq")
                )
            else:
                # When it's a deletion
                filtered_data[i][1], filtered_data[i][2], filtered_data[i][3], filtered_data[i][5], filtered_data[i][6] = tandem_normalize_variant(
                    "del", filtered_data[i][1], filtered_data[i][2], filtered_data[i][3],
                    filtered_data[i][5], filtered_data[i][6], filtered_data[i][9],
                    cDNA_info.get("repeat_count"), filtered_data[i][10], cDNA_info.get("repeat_seq")
                )
    elif cclass == 'sequence_variant':
        columns = ['Transcript', 'Chromosome', 'Start', 'End', 'Variant', 'Reference', 'Alternate', "Protein",
                   "Ref_Seq", "Strand"]
        # Handle sequence_variant normalization
        for i in range(len(filtered_data)):
            filtered_data[i][1], filtered_data[i][2], filtered_data[i][3], filtered_data[i][5], filtered_data[i][6] = normalize_variant(
                cDNA_info.get("op"), filtered_data[i][1], filtered_data[i][2], filtered_data[i][3],
                filtered_data[i][5], filtered_data[i][6]
            )
    else:
        columns = ['Transcript', 'Chromosome', 'Start', 'End', 'Variant', 'Reference', 'Alternate', "Protein",
                   "Ref_Seq", "Strand"]

    # Create DataFrame
    df = pd.DataFrame(filtered_data, columns=columns[:len(filtered_data[0]) if filtered_data and isinstance(filtered_data[0], (list,tuple)) else len(columns)])
    # Sometimes column count may not match columns exactly, ensure column names match data column count
    if df.shape[1] != len(columns):
        # If mismatch, use first n column names
        df.columns = columns[:df.shape[1]]

    # final confirm
    df = final_confirm(df, genesymbol)

    # tail filtering logic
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
                    # Original logic checks diff_a[0] == diff_b[1]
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

    # protein filtering logic
    if protein is not None and not df.empty and protein_result_json:
        # Parse start / end
        start_protein_pos = protein_result_json[0]["start_position"]
        start_reference_aa = protein_result_json[0]['reference_aas'][0]

        has_end_position = "end_position" in protein_result_json[0] and len(protein_result_json[0]['reference_aas']) > 1
        if has_end_position:
            end_protein_pos = protein_result_json[0]["end_position"]
            end_reference_aa = protein_result_json[0]['reference_aas'][1]

        indices_to_keep = []
        for idx, transcript in df["Transcript"].items():
            #print("processing index:", idx, "transcript:", transcript)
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

    # # Pretty print (original)
    # if not df.empty:
    #     print("Formatted table:")
    #     print(df.to_string(index=False))
    # else:
    #     print("Final data is empty.")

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
    Process a cDNA list and find genomic positions

    Parameters:
      - cDNA_list: list of cDNA strings
      - cDNA_input: user input cDNA string (or None)
      - genesymbol: gene symbol
      - NM_input: optional RefSeq ID
      - tail: optional tail sequence for filtering
      - protein: protein variant description
      - protein_result_json: protein analysis results

      - parse_cdna and other helper functions must be provided

    Returns:
      - Tuple[pd.DataFrame, List[Any]]: DataFrame of results and list of results
    """

    # ---- Validate required helper functions ----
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

    # Allow defining these functions globally
    for name, func in list(required_helpers.items()):
        if func is None:
            required_helpers[name] = globals().get(name)
        else:
            required_helpers[name] = func

    # Report error if still missing
    missing = [name for name, f in required_helpers.items() if f is None]
    if missing:
        raise ValueError(f"Missing required helper functions: {missing}. Please pass them as parameters or define globally.")

    # Rebind to local variables for calling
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

    # ---- Main flow ----
    results_list = []
    cDNA_info = None
    for cDNA in cDNA_list:
        # If cDNA_input is specified, only process matching cDNA
        if cDNA_input is not None:
            if cDNA != cDNA_input:
                continue

        if cDNA is not None:
            #print(cDNA)
            cDNA_info = parse_cdna(cDNA)
            ##print(cDNA_info)
            #print(f"Searching gene: {genesymbol}")

            # Execute prediction
            result_df = search_genes_in_gencode(genesymbol)

            # Find transcripts
            if result_df.empty:
                result_df_list = [genesymbol]
                transcript_results = find_transcripts_by_genesymbol(result_df_list)
            else:
                transcript_results = find_transcripts_by_region(result_df)
                if transcript_results.empty:
                    transcript_results = find_transcripts_by_genesymbol(np.array(result_df["gene_name"]).tolist())

            if not transcript_results.empty:
                #print("\nTranscript information found:")
                display_columns = ['transcript_id', 'GeneSymbol', 'region', 'chromosome', 'start', 'end', 'strand']
                transcript_df = transcript_results[display_columns]
                results = find_cDNA_location(transcript_df, cDNA_info, NM_input)
                results_list.append(results)
            else:
                #print("No matching transcripts found")
                pass

            #print("GeneSymbol:", genesymbol, "cDNA:", cDNA)

    # Process result list
    if results_list:
        # Flatten result list
        results_list = [item for sublist in results_list for item in sublist]

        # Filter None values
        filtered_data = [item for item in results_list if item is not None]

        #print("Filtered data count:", len(filtered_data))

        # Convert to DataFrame
        columns = ['Transcript', 'Chromosome', 'Start', 'End', 'Variant', 'Reference', 'Alternate',
                   "Protein", "Ref_Seq", "Strand"]

        if cDNA_info is not None:
            if cDNA_info['class'] == 'sequence_variant':
            # Handle sequence_variant normalization
                for i in range(len(filtered_data)):
                    filtered_data[i][1], filtered_data[i][2], filtered_data[i][3], filtered_data[i][5], filtered_data[i][
                        6] = normalize_variant(
                        cDNA_info.get("op"), filtered_data[i][1], filtered_data[i][2], filtered_data[i][3],
                        filtered_data[i][5], filtered_data[i][6]
                    )


        df = pd.DataFrame(filtered_data, columns=columns)
        df = final_confirm(df, genesymbol)

        # Protein processing logic
        if protein is not None:
            if is_valid_protein(protein):
                df = final_confirm_protein(df, protein, True)

            else:
                if protein_result_json and protein_result_json[0]["variant_type"] == "dup":
                    start_protein_pos = protein_result_json[0]["start_position"]
                    for idx, transcript in df["Transcript"].items():
                        #print("processing index:", idx, "transcript:", transcript)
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
                        #print(df.at[idx, "Protein"])

                codon_first_change = extract_first_amino_acid(protein)
                df = final_confirm_protein(df, codon_first_change, False)

        # Tail sequence filtering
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
                df = pd.DataFrame()  # Return empty DataFrame

        # Output results
        if not df.empty:
            #print("\nFormatted table:")
            pass

        return df, results_list
    else:
        #print("No results found")
        return pd.DataFrame(), []