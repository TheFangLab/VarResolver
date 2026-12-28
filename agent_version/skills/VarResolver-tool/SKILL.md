---
name: VarResolver-tool
description: This tool processes biomedical research texts through a multi-step pipeline to identify gene-related variant descriptions, extract supporting evidence, and standardize variants into canonical formats such as HGVS or structured VarLingua representations.
---

# Process

**Step 1** – Extract variant descriptions from narrative text  
Apply `references/variant-standardized-by-COT` to the input text.  
- This step MUST generate a JSON file with a **unique timestamp** in its name:  
  `extracted_variants_{timestamp}.json`  
  (timestamp format: `yyyyMMdd_HHmmss_SSS`)  
- The JSON file MUST conform to the schema defined in this tool.  
- After generation, store the **exact file path** (absolute or relative to working directory) for use in Step 2.

**Step 2** – Standardize to final CSV  
Apply `references/variant-standardized-by-VarResolver.md` to **the JSON file produced in Step 1 only** (not any other `.json` files in the directory).  
- Pass the JSON file path explicitly as the input.  
- Generate a CSV file named `standardized_variants_{same_timestamp}.csv` (same timestamp as Step 1).  
- Save the CSV in the agent's working directory root.  

**End of process.** No additional steps or context resets are required.

**Important:**  
- Do not reuse or pick up any JSON files that were not created by Step 1 in the current run.  
- If multiple JSON files exist in the working directory, use the one with the most recent timestamp that matches the pattern `extracted_variants_*.json`.  
- To avoid confusion, consider deleting any `extracted_variants_*.json` files older than the current run (optional cleanup).
