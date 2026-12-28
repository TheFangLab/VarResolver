# VarResolver: Bridging the Semantic-to-Deterministic Gap in Genomic Variant Curation with a Compiler-Inspired LLM Reasoning Framework

## VarResolver Pipeline

Supports three LLM backends:
- **ChatGPT** (OpenAI)
- **DeepSeek**
- **Gemini** (Google)

### System Requirements

- **Python**: 3.8 or higher (the codebase avoids 3.10-only syntax; verified with 3.8.8)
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

2. Extract the archive into the **pipeline_version** directory. The resulting structure:

   ```
   pipeline_version/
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

3. Copy the gene-range index into the engine directory. The engine reads
   `./extracted_genes.tsv` relative to its working directory (`src/`), so the
   file must sit there rather than in `hg38_database/`:

   ```powershell
   # Windows (PowerShell)
   Copy-Item hg38_database\extracted_genes.tsv src\
   ```

   ```bash
   # Linux / macOS
   cp hg38_database/extracted_genes.tsv src/
   ```

   Without it, variants given **only** as `g.` cannot be normalized.

### API Key Configuration

Set the API key for your chosen model using one of the following methods:

**Option A: Environment variables (recommended)**
```bash
# Windows (PowerShell)
$env:OPENAI_API_KEY="your-key-here"
$env:DEEPSEEK_API_KEY="your-key-here"
$env:GEMINI_API_KEY="your-key-here"
$env:OPENROUTER_API_KEY="your-openrouter-key-here"

# Linux / macOS
export OPENAI_API_KEY="your-key-here"
export DEEPSEEK_API_KEY="your-key-here"
export GEMINI_API_KEY="your-key-here"
export OPENROUTER_API_KEY="your-openrouter-key-here"
```

When `--base_url` points at OpenRouter, the DeepSeek backend reads
`OPENROUTER_API_KEY` first and falls back to `DEEPSEEK_API_KEY`.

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
each extracted variant. Both modes share the retry loops described in
*Automatic Retry*.

For DeepSeek, both modes use `deepseek-v4-flash` with thinking enabled by
default. The shared request options are:

| Option | Default | Notes |
|--------|---------|-------|
| `--deepseek_model` | `deepseek-v4-flash` | Any OpenAI-compatible model id; also used for OpenRouter |
| `--thinking` / `--no-thinking` | enabled | Mapped per provider, see below |
| `--reasoning_effort {low,medium,high}` | omitted | Only sent when thinking is enabled |
| `--temperature` | `0.01` | Baseline; both retry loops raise it |
| `--max_tokens` | `10000` | Raise it for reasoning models (e.g. `40000`) |
| `--max_workers` | `24` | Batch concurrency |
| `--request_interval` | `3.0` | Seconds between launching requests; `0` fires all at once |
| `--base_url` | provider default | Set to `https://openrouter.ai/api/v1` for OpenRouter |

Thinking parameters are mapped per provider:

| Provider | Request body |
|----------|--------------|
| DeepSeek official (`api.deepseek.com`) | `{"thinking": {"type": "enabled"}, "reasoning_effort": "high"}` |
| OpenRouter (`openrouter.ai`) | `{"reasoning": {"enabled": true, "effort": "high"}}` |
| Any other model id | nothing sent |

`--no-thinking` sends `{"reasoning": {"enabled": false}}` on OpenRouter and
nothing on the official DeepSeek endpoint.

#### OpenRouter / third-party models

The DeepSeek backend is the only one that speaks plain
`chat.completions`, so any OpenRouter model can be used through it:

```bash
export OPENROUTER_API_KEY="sk-or-v1-..."

python run_VarResolver.py \
  --model DeepSeek --mode batch \
  --input "./batch_input.json" \
  --output "./results/openrouter" \
  --base_url "https://openrouter.ai/api/v1" \
  --deepseek_model "google/gemma-4-31b-it:free" \
  --no-thinking \
  --temperature 0.01 --max_tokens 8192 \
  --max_workers 4 --request_interval 3
```

Notes:

- Prefer `--no-thinking` for pure JSON extraction; reasoning can consume the
  whole `max_tokens` budget and leave an empty answer.
- If a streamed response yields no content, the client automatically retries
  once without streaming before reporting an empty answer.
- Think of `--max_workers 4 --request_interval 3` as a safe default for
  free/limited OpenRouter models.

#### Batch Mode

Process multiple variants from a JSON file:

```bash
python run_VarResolver.py --model ChatGPT --mode batch --input ./batch_input.json --output ./results/
```

The batch input JSON is an array of objects with `index` and `text`
(`pmid` is optional and is copied into the repaired-variants CSV when present):

```json
[
  {"index": 1, "text": "full abstract text ...", "pmid": "12345678"},
  {"index": 2, "text": "full abstract text ...", "pmid": "87654321"}
]
```

Batch output keeps the three stages separate and linked by a unique `var_index`:

- A.json: flattened LLM variants, with 1-based `var_index` and zero-based, half-open source-text offsets `abstract_start` / `abstract_end`.
- B.csv: local normalization results with columns `var_index`, `index`, `Gene Symbol`, `Variant Description`, `Transcript`, `Chromosome`, `Start`, `End`, `Variant`, `Reference`, `Alternate`, `Protein`, `Strand`, `abstract_start`, `abstract_end`.
- C.json (`*_merged.json`): A.json with standardization rows merged by `var_index`. Protein-HGVS and VarLingua records always include a top-level `cDNA` value (empty if not normalizable); each standardized result also includes its normalized `cDNA` value.

### Automatic Retry

There are two independent loops. They never overlap: the first decides whether
a variant was extracted at all, the second tries to give an extracted variant a
genomic coordinate.

#### 1. Abstract-level retry (extraction failed)

Trigger: an input item produced **no variant record at all** — empty answer,
non-JSON answer, or an API error. Items that extracted at least one variant are
never re-sent, even if some of those variants later fail to standardize.

- **batch**: per item. Each round re-sends only the items that are still empty.
- **single**: the whole text is re-run.
- Up to 4 rounds; temperature is `max(--temperature, RETRY_TEMPERATURES[i])`
  with the tuple `(0.01, 0.2, 0.3, 0.4)`.
- Every round keeps its raw artifacts in `<output>/_attempt_N/`.

| Round | Temperature | Passes when |
|-------|-------------|-------------|
| 1 (initial) | `--temperature` (default `0.01`) | item extracted ≥1 variant |
| 2 | `max(--temperature, 0.2)` | item extracted ≥1 variant |
| 3 | `max(--temperature, 0.3)` | item extracted ≥1 variant |
| 4 | `max(--temperature, 0.4)` | item extracted ≥1 variant |

After the loop, the launcher joins each item's first successful round into one
A.json (original input order) and runs the rule engine once, so B.csv/C.json
stay a single consistent result set.

An empty answer is reported as a failure together with its diagnosis, e.g.:

```
❌ Item 18930476 failed: empty answer (finish_reason=length;
   reasoning_tokens=10146, answer_tokens=0, provider_completion_tokens=10146)
```

That usually means reasoning consumed the whole `max_tokens` budget — raise
`--max_tokens` or lower `--reasoning_effort`.

#### 2. Variant-level repair (extracted but not localizable)

Trigger: a `var_index` exists in A.json but has **no row in B.csv**, i.e. the
rule engine could not map it to a genomic coordinate.

- Scope is one variant, not the whole abstract. The prompt is the full first-pass
  rule text plus the complete abstract plus a `REPAIR MODE` sentence naming the
  variant and its previous (unmappable) form.
- Up to 3 rounds with temperatures `max(--temperature, 0.01 / 0.2 / 0.3)`.
- A candidate is only adopted if it produces a B.csv row — the model's claim is
  verified by the rule engine.
- Adopted records replace the original `var_index` in place, keep the original
  `input_description` and span, and carry a `normalization_repair` marker:
  `{status: "repaired", attempts: N, previous_form: "..."}`.
- Variants still unmapped after 3 rounds keep `normalization_repair.status =
  "unresolved"` and stay absent from B.csv.
- Each round keeps `repair_subset.json/csv` in `<output>/_repair_N/`.
- If at least one variant is repaired, A.json is rebuilt and the rule engine
  runs once over the full table; B.csv and C.json are overwritten with the
  merged result. If nothing is repaired, A/B/C are left untouched.

Calling `src/batch_run_VarResolver_tool.py` directly bypasses both loops; they
are only available through `run_VarResolver.py`.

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

Missing values are written as empty strings (`""`), never `NaN`, so the merged
JSON is valid for any standard parser.

Files written to `--output`:

```
batch_results_<ts>.json            # A: extracted variants (index, span, var_index)
batch_results_<ts>.csv             # B: normalized coordinates
batch_results_<ts>_merged.json     # C: A + standardization blocks
repaired_variants_<ts>.csv         # only variants repaired after extraction
repaired_variants_<ts>_a.json      # repaired subset of A
repaired_variants_<ts>_c.json      # repaired subset of C
_attempt_N/                        # per-round artifacts of abstract-level retry
_repair_N/                         # per-round artifacts of variant-level repair
```

`repaired_variants_*` files are generated only when at least one variant was
repaired after extraction. Single mode uses the same layout with the
`single_results_<ts>` prefix.

### Parallel Processing

The pipeline supports multi-core parallel execution for batch mode.

- `--max_workers` (default `24`) sets the LLM request concurrency.
- The same value is forwarded to the rule engine, which uses
  `ProcessPoolExecutor`. On Windows every worker re-imports the GFF/FASTA data,
  so very large values cost memory and start-up time without adding throughput.
- `--request_interval` (default `3.0` seconds) staggers request launches to
  avoid provider rate limits; `0` fires all requests immediately.
- `src/batch_run_VarResolver_tool.py` called directly uses its own hardcoded
  default (2).

For a few hundred abstracts, `8–12` workers with `--request_interval 1` is a
good starting point; tighten the interval for strict providers.

### Project Structure

```
pipeline_version/
├── run_VarResolver.py               # Unified launcher (single & batch modes)
├── requirements.txt            # Python dependencies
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
├── DeepSeek/                   # DeepSeek backend (also serves OpenRouter models)
│   ├── VarResolver.py
│   └── output/                 # Raw batch results before being copied to --output
├── Gemini/                     # Gemini backend
│   └── VarResolver.py
│
├── results/                    # Default destination for --output
└── hg38_database/              # Reference genome database (download separately)
    ├── chromosome/             # Chromosome FASTA files (hg38)
    ├── refactored_gff_simple.txt
    ├── Gencode_proteincoding_geneinfo_38.txt
    ├── cytoBand.txt
    ├── gene_name.txt
    └── ...
```

> Note: variants supplied **only** as `g.` are resolved through
> `src/extracted_genes.tsv` (gene start/end ranges), which must be copied out of
> `hg38_database/` as described in *Database Setup*. If your copy lacks that
> file, those variants will fail normalization; it can also be generated from
> `refactored_gff_simple.txt` (one row per `GeneSymbol` with `min(Start)` and
> `max(End)`, tab-separated). Variants given as `c.`, `p.`, `m.` or VarLingua
> do not need it.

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

3. Copy the gene-range index into the engine directory (`Tool/` is the working
   directory of the standardization step, so `extracted_genes.tsv` must live
   there):

   ```powershell
   # Windows (PowerShell)
   Copy-Item hg38_database\extracted_genes.tsv Tool\
   ```

   ```bash
   # Linux / macOS
   cp hg38_database/extracted_genes.tsv Tool/
   ```

   Without it, variants given **only** as `g.` cannot be normalized.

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

## License

VarResolver is released under the [MIT License](LICENSE) — Copyright (c) 2026 The Fang Lab.

The license covers the source code in this repository only. The reference genome
database (`hg38_database/`: hg38 chromosome FASTA files, GFF annotation, cytoBand
table, gene name table) is **not** distributed with this repository and is
downloaded separately. It remains subject to the terms of its original providers
(e.g. UCSC Genome Browser, Ensembl, NCBI RefSeq); please cite or acknowledge them
as their own licenses require.

