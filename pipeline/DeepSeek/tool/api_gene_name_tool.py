import pandas as pd

def gene_name_search(genesymbol, filepath="./gene_name.txt"):
    """
    在 gene_name.txt 里查找基因符号：
    - 在 Approved symbol 列完全匹配 genesymbol
    - 在 Previous symbols 列的逗号分隔值中匹配 genesymbol
    返回: list of (idx, approved, prev_list)，可能有多个结果
    """
    read_genename = pd.read_csv(filepath, sep="\t")

    results = []

    # 遍历所有行
    for idx, row in read_genename.iterrows():
        approved = row["Approved symbol"]
        prev_symbols = str(row["Previous symbols"]).split(",") \
                       if pd.notna(row["Previous symbols"]) else []
        prev_symbols = [s.strip() for s in prev_symbols if s.strip()]

        # 条件：在 Approved 或 Previous 中出现
        if approved == genesymbol or genesymbol in prev_symbols:
            results.append((idx, approved, prev_symbols))


    return results



# print(gene_name_search("A1BG"))
# # 可能输出: (0, 'A1BG', ['NCRNA00181', 'A1BGAS', 'A1BG-AS'])
#
# print(gene_name_search("A1BGAS"))
# # 可能输出: (0, 'A1BG', ['NCRNA00181', 'A1BGAS', 'A1BG-AS'])
#
# print(gene_name_search("ODT1"))
# # 可能输出: (2, 'A3GALT2P', [])