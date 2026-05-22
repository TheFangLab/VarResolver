# VarSem Pipeline

**VarSem Pipeline** is a multi‑LLM semantic analysis and processing pipeline that integrates three state‑of‑the‑art models:  
- **ChatGPT** (OpenAI)  
- **DeepSeek**  
- **Gemini** (Google)

## Setup Instructions

1. Download the reference file from:  
   https://drive.google.com/drive/folders/1p-BYjwE5AFTfUo3SbvLb_suXyame9Do6?usp=drive_link

2. Unzip `chromosome.zip`(hg38) into the `tool/` folder.

3. Place all other files directly into `tool/`.

4. Open `varsem.py` and add the API keys for the models at the specified lines:

   - Line 551: DeepSeek API key  
   - Line 645: Gemini API key  
   - Line 634: ChatGPT API key

## Usage

Run the pipeline with:

python varsem.py
