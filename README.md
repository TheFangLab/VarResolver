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
The `requirements.txt` file includes all necessary packages (e.g., `openai`, `google-generativeai`, `requests`, etc.).

### Setup Instructions

1. Download the reference file from:  
   [https://drive.google.com/drive/folders/1p-BYjwE5AFTfUo3SbvLb_suXyame9Do6?usp=drive_link](https://drive.google.com/drive/folders/1p-BYjwE5AFTfUo3SbvLb_suXyame9Do6?usp=drive_link) or https://github.com/TheFangLab/VarSem/archive/refs/tags/Database.tar.gz

2. Unzip `chromosome.zip` (hg38) into the `tool/` folder.

3. Place all other files directly into `tool/`.

4. Open `varsem.py` and add the API keys for the models at the specified lines:
   - Line 551: DeepSeek API key
   - Line 645: Gemini API key
   - Line 634: ChatGPT API key

### Usage

Run the pipeline with:
```bash
python varsem.py
```

### Parallel Processing (Optional)

The pipeline supports multi‑core parallel execution. To adjust the number of concurrent workers, modify the `max_workers` parameter in:

- `varsem.py`
- `tool/batch_run_varsem_tool.py`

Increase `max_workers` to speed up batch processing on multi‑core systems.

---

## VarSem Agent Skill (Agent)

### Setup Instructions

1. Download the reference file from:  
   [https://drive.google.com/drive/folders/1p-BYjwE5AFTfUo3SbvLb_suXyame9Do6?usp=drive_link](https://drive.google.com/drive/folders/1p-BYjwE5AFTfUo3SbvLb_suXyame9Do6?usp=drive_link) or https://github.com/TheFangLab/VarSem/archive/refs/tags/Database.tar.gz

2. Unzip `chromosome.zip` (hg38) into the `Tool/` folder.

3. Place all other files directly into `Tool/`.

4. Configure as an Agent skill according to your Agent platform.

> **Note**: System requirements and dependency installation are the same as for the Pipeline version (see above).
