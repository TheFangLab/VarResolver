# VarSem: An LLM-Based Framework for Variant Standardization from Biomedical Text based on a Novel Canonical Representation

## VarSem Pipeline (pipeline)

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

### Setup Instructions

1. Download the database archive from:
   `https://github.com/TheFangLab/VarSem/releases/tag/Database`

2. Extract the archive into the **Pipeline** directory. The resulting directory structure should look like:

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
   ├── run_varsem.py
   ├── requirements.txt
   └── README.md
   ```

3. Set the API key for your chosen model using one of the following methods:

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
   python run_varsem.py --model DeepSeek --mode single --input "BRCA1 c.123C>T" --output ./results/ --api_key "your-key-here"
   ```

   **Option C: Interactive input** — If no key is set via env var or `--api_key`, the program will prompt you to enter it manually.

### Usage

#### Single Mode

Process a single variant description from text:

```bash
python run_varsem.py --model DeepSeek --mode single --input "BRCA1 c.123C>T" --output ./results/
```

#### Batch Mode

Process multiple variants from a JSON file:

```bash
python run_varsem.py --model ChatGPT --mode batch --input ./batch_input.json --output ./results/
```

The batch input JSON should be an array of objects, each containing variant-related fields (e.g., `input_description`, `genesymbol`, etc.).

### Output

The pipeline produces a JSON file with standardization results merged into each input object under the `standardization` field. Each entry in `standardization` contains:

| Field                | Description                     |
|----------------------|---------------------------------|
| Gene                 | Gene symbol                     |
| Variant Description  | HGVS / VarLingua description    |
| Transcript           | Transcript accession            |
| Chr                  | Chromosome number               |
| Start                | Start position                  |
| End                  | End position                    |
| Ref                  | Reference allele                |
| Alt                  | Alternative allele              |
| Protein              | Protein change                  |
| Strand               | Genomic strand (+/-)            |

### Parallel Processing (Optional)

The pipeline supports multi-core parallel execution for batch mode. To adjust the number of concurrent workers, modify the `max_workers` parameter in:

- `run_varsem.py` (command-line argument `--max_workers`, default: 24)
- `src/batch_run_varsem_tool.py` (hardcoded default: 2)

Increase `max_workers` to speed up batch processing on multi-core systems.

### Project Structure

```
pipeline/
├── run_varsem.py              # Unified launcher (single & batch modes)
├── requirements.txt           # Python dependencies
├── README.md                  # This file
│
├── src/                       # Standardization engine
│   ├── run_varsem_tool.py     # Single-mode standardization tool
│   ├── batch_run_varsem_tool.py  # Batch-mode standardization tool
│   ├── run_function_new.py    # Core normalization functions
│   ├── api_*.py               # Supporting API modules
│   └── ...
│
├── ChatGPT/                   # ChatGPT backend
│   └── varsem.py
├── DeepSeek/                  # DeepSeek backend
│   └── varsem.py
├── Gemini/                    # Gemini backend
│   └── varsem.py
│
└── hg38_database/             # Reference genome database (download separately)
    ├── chromosome/            # Chromosome FASTA files (hg38)
    ├── refactored_gff_simple.txt
    ├── Gencode_proteincoding_geneinfo_38.txt
    ├── cytoBand.txt
    ├── gene_name.txt
    └── ...
```
