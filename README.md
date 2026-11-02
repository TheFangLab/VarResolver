# VarResolver: Bridging the Semantic-to-Deterministic Gap in Genomic Variant Curation with a Compiler-Inspired LLM Reasoning Framework

## VarResolver Pipeline

Supports three LLM backends:
- **ChatGPT** (OpenAI)
- **DeepSeek**
- **Gemini** (Google)

### System Requirements

- **Python**: 3.10 or higher
- **Operating System**: Windows 10 or later, Linux (e.g., Ubuntu 22.04 or newer)
- **RAM**: 512 MB
- **Disk Space**: 8 GB free space (mainly for reference genome files)

### Installation Dependencies

Install required Python libraries using:

```bash
pip install -r requirements.txt
```

The `requirements.txt` file includes all necessary packages (e.g., `openai`, `google-genai`, `tiktoken`, `numpy`, `pandas`, `tqdm`, `pyliftover`, etc.).

### Database Setup

1. Download the database archive from:
   [https://github.com/TheFangLab/VarResolver/releases/tag/Database](https://github.com/TheFangLab/VarResolver/releases/tag/Database)

2. Extract the archive into the **pipeline** directory. The resulting structure:

   ```
   pipeline/
   ├── hg38_database/
   │   ├── chromosome/
   │   │   ├── chromosome/
   │   │   │   ├── chr1.fa
   │   │   │   ├── chr2.fa
   │   │   │   └── ...
   │   │   ├── chr1.fa
   │   │   ├── chr2.fa
   │   │   └── ...
   │   ├── refactored_gff_simple.txt
   │   ├── Gencode_proteincoding_geneinfo_38.txt
   │   ├── cytoBand.txt
   │   ├── gene_name.txt
   │   ├── hg19ToHg38.over.chain.gz
   │   └── MT_refactored_gff_simple.txt
   ├── src/
   ├── ChatGPT/
   ├── DeepSeek/
   ├── Gemini/
   ├── run_VarResolver.py
   ├── requirements.txt
   └── README.md
   ```

### API Key Configuration

Set the API key for your chosen model using one of the following methods:

**Option A: Environment variables (recommended)**
```bash
# Windows (PowerShell)
$env:OPENAI_API_KEY="your-key-here"
$env:DEEPSEEK_API_KEY="your-key-here"
$env:GEMINI_API_KEY="your-key-here"

# Linux / macOS
export OPENAI_API_KEY="your-key-here"
export DEEPSEEK_API_KEY="your-key-here"
export GEMINI_API_KEY="your-key-here"
```

**Option B: Command-line argument (`--api_key`)**
```bash
python run_VarResolver.py --model DeepSeek --mode single --input "BRCA1 c.123C>T" --output ./results/ --api_key "your-key-here"
```

**Option C: Interactive input** — If no key is set via env var or `--api_key`, the program will prompt you to enter it manually.

### Usage

#### Single Mode

Process a single variant description from text:

```bash
python run_VarResolver.py --model DeepSeek --mode single --input "BRCA1 c.123C>T" --output ./results/
```

Single mode emits the same three-file A/B/C contract as batch mode. Its
`index` is always `1` (one source text), while `var_index` is sequential for
each extracted variant. Both modes share the retry loop described in
*Automatic Retry (Both Modes)*.

For DeepSeek, both modes use `deepseek-v4-flash` with thinking enabled by
default. The shared request options are:

- `--deepseek_model`: model ID; default `deepseek-v4-flash`
- `--thinking` / `--no-thinking`: enable or disable thinking; default enabled
- `--temperature`: default `0.01` (baseline for the first attempt; retries raise it, see *Automatic Retry*)
- `--max_tokens`: default `10000`
- `--reasoning_effort {low,medium,high}`: optional override; omitted by default
- `--max_workers`: batch concurrency; default `24`

#### Batch Mode

Process multiple variants from a JSON file:

```bash
python run_VarResolver.py --model ChatGPT --mode batch --input ./batch_input.json --output ./results/
```

The batch input JSON should be an array of objects, each containing variant-related fields (e.g., `input_description`, `genesymbol`, etc.).

Batch output keeps the three stages separate and linked by a unique `var_index`:

- A.json: flattened LLM variants, with 1-based `var_index` and zero-based, half-open source-text offsets `abstract_start` / `abstract_end`.
- B.csv: local normalization results with columns `var_index`, `index`, `Gene Symbol`, `Variant Description`, `Transcript`, `Chromosome`, `Start`, `End`, `Variant`, `Reference`, `Alternate`, `Protein`, `Strand`, `abstract_start`, `abstract_end`.
- C.json (`*_merged.json`): A.json with standardization rows merged by `var_index`. Protein-HGVS and VarLingua records always include a top-level `cDNA` value (empty if not normalizable); each standardized result also includes its normalized `cDNA` value.

### Automatic Retry (Both Modes)

Single and batch runs are wrapped by one retry loop in `run_VarResolver.py`.
After every attempt the launcher inspects the produced `B.csv`: if it contains
zero standardized variant rows (or the file is missing), the whole pipeline is
run again with a higher temperature.

| Attempt | Temperature | Stop condition |
|---------|-------------|----------------|
| 1 (initial) | `--temperature` (default `0.01`) | B.csv has ≥1 data row |
| 2 (retry 1) | `max(--temperature, 0.2)` | B.csv has ≥1 data row |
| 3 (retry 2) | `max(--temperature, 0.3)` | B.csv has ≥1 data row |
| 4 (retry 3) | `max(--temperature, 0.4)` | B.csv has ≥1 data row |

- **1 initial attempt plus at most 3 retries** (4 runs in total). The schedule is
  the `RETRY_TEMPERATURES` tuple in `run_VarResolver.py`, and `MAX_ATTEMPTS` is
  derived from its length, so adding a value adds a retry.
- The first attempt whose `B.csv` contains a standardized variant is adopted;
  its artifacts are copied to `--output` so callers always read a single result set.
- If all 4 runs still yield nothing, the last attempt is copied out and the
  run finishes with a `Loop exhausted` message instead of failing.
- Every attempt keeps its raw artifacts in `--output/_attempt_N/` (1–4) for inspection.

Because retries only change sampling temperature, an input that genuinely
contains no variant will consume all 4 runs. Calling
`src/batch_run_VarResolver_tool.py` directly bypasses this loop; the retry
behaviour is only available through `run_VarResolver.py`.

### Output Format

The pipeline produces a JSON file with standardization results merged into each input object under the `standardization` field. Each entry in `standardization` contains:

| Field               | Description                  |
|---------------------|------------------------------|
| Gene                | Gene symbol                  |
| Variant Description | HGVS / VarLingua description |
| Transcript          | Transcript accession         |
| Chr                 | Chromosome number            |
| Start               | Start position               |
| End                 | End position                 |
| Ref                 | Reference allele             |
| Alt                 | Alternative allele           |
| Protein             | Protein change               |
| Strand              | Genomic strand (+/-)         |

### Parallel Processing

The pipeline supports multi-core parallel execution for batch mode. To adjust the number of concurrent workers:

- `run_VarResolver.py`: command-line argument `--max_workers` (default: 24)
- `src/batch_run_VarResolver_tool.py`: hardcoded default (2)

Increase `max_workers` to speed up batch processing on multi-core systems.

### Project Structure

```
pipeline/
├── run_VarResolver.py               # Unified launcher (single & batch modes)
├── requirements.txt            # Python dependencies
├── README.md                   # This file
│
├── src/                        # Standardization engine
│   ├── run_VarResolver_tool.py      # Single-mode standardization tool
│   ├── batch_run_VarResolver_tool.py  # Batch-mode standardization tool
│   ├── run_function_new.py     # Core normalization functions
│   ├── api_*.py                # Supporting API modules
│   └── ...
│
├── ChatGPT/                    # ChatGPT backend
│   └── VarResolver.py
├── DeepSeek/                   # DeepSeek backend
│   └── VarResolver.py
├── Gemini/                     # Gemini backend
│   └── VarResolver.py
│
└── hg38_database/              # Reference genome database (download separately)
    ├── chromosome/             # Chromosome FASTA files (hg38)
    ├── refactored_gff_simple.txt
    ├── Gencode_proteincoding_geneinfo_38.txt
    ├── cytoBand.txt
    ├── gene_name.txt
    └── ...
```

---

## VarResolver Agent Skill

Designed for use with AI coding assistants (e.g., Cursor, Windsurf, Trae IDE) that support skill/tool-based agents. The agent autonomously extracts variant descriptions from narrative biomedical text and standardizes them using the VarResolver engine.

### Database Setup

1. Download the database archive from:
   [https://github.com/TheFangLab/VarResolver/releases/tag/Database](https://github.com/TheFangLab/VarResolver/releases/tag/Database)

2. Extract the archive into the `agent_version/` directory. The resulting structure:

   ```
   agent_version/
   ├── Tool/                    # Standardization engine
   ├── hg38_database/          # Reference genome database
   └── skills/
       └── VarResolver-tool/
           ├── SKILL.md        # Skill definition for AI agent
           └── references/
               ├── variant-standardized-by-COT.md     # Step 1: Extract variants
               └── variant-standardized-by-VarResolver.md  # Step 2: Standardize
   ```

### Workflow

The agent skill defines a two-step pipeline:

**Step 1 — Extract variant descriptions from narrative text**

The AI agent applies the `variant-standardized-by-COT` (Chain-of-Thought) prompt to the input biomedical text. This guides the LLM to:

- Identify gene-related variant descriptions from natural language
- Classify the variant region (codon, intron, exon, 5_prime, 3_prime, UNK)
- Determine coordinates and relative positions
- Output variants in HGVS format (c., p., g., m.) or VarLingua canonical format (`Genesymbol|region|index|relative_index|variant`)
- Generate a JSON file named `extracted_variants_{timestamp}.json`

**Step 2 — Standardize to final CSV**

The agent passes the JSON file from Step 1 to `variant-standardized-by-VarResolver`, which executes the VarResolver standardization engine:

```bash
cd Tool
python run_VarResolver_tool.py --file_path "../extracted_variants_{timestamp}.json" --csv_name "standardized_variants_{timestamp}.csv"
```

This converts the extracted variant descriptions into precise genome coordinates using the hg38 reference genome, producing a CSV file with standardized results.

### Output Format

The final CSV file (`standardized_variants_{timestamp}.csv`) contains:

| Column             | Description                  |
|--------------------|------------------------------|
| Gene Symbol        | Gene symbol                  |
| Variant Description| HGVS / VarLingua description |
| Transcript         | Transcript accession         |
| Chromosome         | Chromosome number            |
| Start              | Start position               |
| End                | End position                 |
| Reference          | Reference allele             |
| Alternate          | Alternative allele           |
| Protein            | Protein change               |
| Strand             | Genomic strand (+/-)         |
| Ref_Seq            | Reference sequence           |

### Project Structure

```
agent_version/
├── Tool/                       # Standardization engine (same as pipeline src/)
│   ├── run_VarResolver_tool.py      # Main standardization tool
│   ├── batch_run_VarResolver_tool.py  # Batch-mode processing
│   ├── run_function_new.py     # Core normalization functions
│   ├── api_*.py                # Supporting API modules
│   └── ...
│
├── hg38_database/              # Reference genome database (download separately)
│   ├── chromosome/             # Chromosome FASTA files (hg38)
│   ├── refactored_gff_simple.txt
│   ├── Gencode_proteincoding_geneinfo_38.txt
│   ├── cytoBand.txt
│   ├── gene_name.txt
│   └── ...
│
└── skills/
    └── VarResolver-tool/
        ├── SKILL.md            # Skill definition for AI coding assistants
        └── references/
            ├── variant-standardized-by-COT.md     # COT extraction prompt
            └── variant-standardized-by-VarResolver.md  # VarResolver execution prompt
```
