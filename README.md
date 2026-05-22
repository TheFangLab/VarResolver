# VarSem

**VarSem**: An LLM-Based Framework for Variant Standardization from Biomedical Text based on a Novel Canonical Representation

## VarSem Pipeline (pipeline_version_share.zip)

Supports three LLM backends:
- **ChatGPT** (OpenAI)
- **DeepSeek**
- **Gemini** (Google)

### Setup Instructions

1. Download the reference file from:  
   [https://drive.google.com/drive/folders/1p-BYjwE5AFTfUo3SbvLb_suXyame9Do6?usp=drive_link](https://drive.google.com/drive/folders/1p-BYjwE5AFTfUo3SbvLb_suXyame9Do6?usp=drive_link)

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
## VarSem Agent Skill (agent_skills_share.zip)

### Setup Instructions

1. Download the reference file from:  
   [https://drive.google.com/drive/folders/1p-BYjwE5AFTfUo3SbvLb_suXyame9Do6?usp=drive_link](https://drive.google.com/drive/folders/1p-BYjwE5AFTfUo3SbvLb_suXyame9Do6?usp=drive_link)

2. Unzip `chromosome.zip` (hg38) into the `Tool/` folder.

3. Place all other files directly into `Tool/`.

4. Configure as an Agent skill (e.g., place the skill folder in your Agent's skills directory or register it according to your Agent platform).
