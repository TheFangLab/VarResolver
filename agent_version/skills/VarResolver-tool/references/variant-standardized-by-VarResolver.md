---
name: variant-standardized-by-VarResolver
description: Execute the VarResolver tool by invoking run_VarResolver_tool.py as a subprocess, passing input JSON and generating a standardized CSV output.
---

# Execution steps (harness engineering)

```bash
# Step 1: Set environment and paths
# The Tool folder is located in the current working directory (agent's run directory)
TOOL_DIR="./Tool"
export PYTHONWARNINGS="ignore"

# Step 2: Construct command
# VarResolver_name and csv_name are provided as inputs
# Example: VarResolver_name="variants_20260428.json", csv_name="standardized_variants_20260428.csv"
COMMAND="python run_VarResolver_tool.py --file_path ../${VarResolver_name} --csv_name ${csv_name}"

# Step 3: Execute in Tool directory (no timeout, no manual kill)
cd "${TOOL_DIR}"
python -u run_VarResolver_tool.py --file_path "../${VarResolver_name}" --csv_name "../${csv_name}" 2>&1

# Step 4 and 5: Output streams automatically; wait for completion.
# Exit status is returned by the subprocess.


**Notes:

The above script assumes a Unix-like environment (Linux/macOS). For PowerShell, replace with equivalent.

VarResolver_name (input JSON filename) and csv_name (desired CSV output filename) must be provided.

The JSON file is expected to be in the parent directory of Tool/ (i.e., ../ relative to Tool).

The Tool folder must exist in the agent's current working directory (where the agent runs the command).

No timeout or forced termination is applied; the process runs to completion.

Real-time output is achieved via -u (unbuffered) and 2>&1 (stderr merged to stdout).**