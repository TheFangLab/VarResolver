import pandas as pd

def gene_name_search(genesymbol, filepath="./../hg38_database/gene_name.txt"):
    """
    Search for gene symbol in gene_name.txt:
    - Exact match on Approved symbol column
    - Match genesymbol in comma-separated values of Previous symbols column
    Returns: list of (idx, approved, prev_list), possibly multiple results
    """
    read_genename = pd.read_csv(filepath, sep="\t")

    results = []

    # Iterate over all rows
    for idx, row in read_genename.iterrows():
        approved = row["Approved symbol"]
        prev_symbols = str(row["Previous symbols"]).split(",") \
                       if pd.notna(row["Previous symbols"]) else []
        prev_symbols = [s.strip() for s in prev_symbols if s.strip()]

        # Condition: match in Approved or Previous
        if approved == genesymbol or genesymbol in prev_symbols:
            results.append((idx, approved, prev_symbols))


    return results



# print(gene_name_search("A1BG"))
# # Possible output: (0, 'A1BG', ['NCRNA00181', 'A1BGAS', 'A1BG-AS'])
#
# print(gene_name_search("A1BGAS"))
# # Possible output: (0, 'A1BG', ['NCRNA00181', 'A1BGAS', 'A1BG-AS'])
#
# print(gene_name_search("ODT1"))
# # Possible output: (2, 'A3GALT2P', [])