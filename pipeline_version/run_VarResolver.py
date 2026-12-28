#!/usr/bin/env python3
"""
Unified VarResolver Launcher

Usage:
  # batch mode (input is a JSON file path)
  python run_VarResolver.py --model ChatGPT --mode batch --input ./batch_input.json --output ./results/

  # single mode (input is text content)
  python run_VarResolver.py --model DeepSeek --mode single --input "BRCA1 c.123C>T" --output ./results/

  # optional --api_key to specify API Key (reads environment variable by default)
  # DeepSeek default base_url=https://api.deepseek.com, can be overridden via --base_url

Retry happens at two independent levels.

Extraction level (no variant at all): 1 initial attempt plus up to 3 retries
with a higher temperature.  Batch mode retries per input item, so an abstract
that yields variants is never sent to the model again; single mode retries the
whole run.  Artifacts stay in <output>/_attempt_N/.

Localization level (variant extracted but the rule engine produced no genomic
coordinate): up to 3 repair rounds.  Each round re-sends only the affected
variant, together with its source snippet and its previous standardized form, so
the model can emit a resolvable c./p./g./VarLingua form.  Repaired records keep
their original var_index, so they replace the failing record in A.json and
re-join the regenerated B.csv.  Artifacts stay in <output>/_repair_N/.
"""

import argparse
import csv
import importlib.util
import json
import os
import re
import shutil
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import datetime

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))

# ──────────────────── Model Configuration ────────────────────
MODEL_CONFIG = {
    "ChatGPT": {
        "dir": "ChatGPT",
        "class": "OpenAIReasoner",
        "model": "gpt-5.5",
        "api_key_env": "OPENAI_API_KEY",
        "has_base_url": True,
    },
    "DeepSeek": {
        "dir": "DeepSeek",
        "class": "DeepSeekReasoner",
        # Default to the requested fast DeepSeek deployment.  It remains
        # overrideable for an account-specific API model alias.
        "model": "deepseek-v4-flash",
        "api_key_env": "DEEPSEEK_API_KEY",
        "has_base_url": True,
        "default_base_url": "https://api.deepseek.com",
    },
    "Gemini": {
        "dir": "Gemini",
        "class": "GeminiReasoner",
        "model": "gemini-3.1-pro-preview",
        "api_key_env": "GEMINI_API_KEY",
        "has_base_url": False,
    },
}

# ──────────────────── Prompt Rule ────────────────────
PROMPT_RULE = """You are an expert model for extracting and standardizing natural language descriptions of genetic variants. You will follow my requirements step by step and ultimately complete formal standardization of the variants, such as HGVS format (c., p., g., m.) or VarLingua format: Genesymbol|region|index|relative_index|variant.

- `region` options: codon, intron, exon, 5_prime, 3_prime, UNK
- `index`: If region is codon/intron/exon, fill specific number (multi-digit connected by underscores, e.g., 300_301); if 5_prime or 3_prime, fill "UNK" (or UNK per context)
- `relative_index`: Position relative to that region (e.g., 5th site in exon5 write as 5; upstream 4bp write as -4; 2nd base of codon write as 2; final site of exon4 write as -1; 20-22th deletion write as 20_22; first site of exon4 is +1; if unknown write UNK)
- 'variant':
  - Single nucleotide: snv_A>G
  - Complete codon substitution: snv_CGA>TGA (if available, rather than snv_T>G)
  - Unknown: snv_UNK
  - deletion: del_ATG / del_UNK
  - insertion: ins_AT / ins_UNK
  - delins: delins_GG>AA
  - tandem repeat(Prioritize using HGVS for this type as RULE: Tandem Repeats; just convert to VarLingua only when absolutely necessary.): TR_CAG3>4 (Applies when the number of repeats of a sequence unit is ≥ 2 and changes; 'CAG' is the repeated unit, '3>4' indicates the repeat count changes from 3 to 4.) --> Usually, apply tandem repeats when the original text contains keywords like "repeat".
  - Use UNK for undeterminable sequences.

pos_law:
If a variant description contains coordinate numbers:
- If explicitly stated as c., it is a cDNA coordinate. -->> Once completed, immediately terminate the analysis of the location.
- If not explicitly stated as c., follow these rules to determine:
  - p.1. If the variant description includes a codon position and an ambiguous g. number or just a number (e.g., variant in codon 51, 4571, C>T), determine if 4571 could be a cDNA coordinate. Since codon 51 spans bases 151-153 (51*3-2 to 51*3), 4571 is not within this range, thus 4571 is not considered a cDNA coordinate, and you should use codon to describe the variant and end up analyzing the loc. If it were variant in codon 51, 152, C>T, 152 falls within 151-153, so 152 is considered a cDNA coordinate, yielding c.152C>T. -->> Once completed, immediately terminate the analysis of the location.
  - p.2. If there is no codon description, refer to other variant descriptions in the context to determine coordinate type:
    - p.2.1 If other variants have codon descriptions (not this one), use method p.1 to see if those variants use cDNA coordinates. If they do, this variant likely also uses cDNA coordinates; if not, this variant likely does not. Example: variant in codon 51, 152, C>T, another 189 C>T -> the latter is c.189C>T; variant in codon 51, 1522, C>T, another 1799 C>T -> the latter is g.1799C>T. -->> Once completed, immediately terminate the analysis of the location.
    - p.2.3 If neither this variant nor others have codon descriptions, and there is NO mention of exon, intron, 5_prime, or 3_prime, then numbers 1000 are typically cDNA coordinates (e.g., variant in 472, C--T ->> c.472C>T; variant in 472+11, C--T ->> c.472+11C>T; variant in 315-5, A--G ->> c,315-5A>G). Numbers >10000 are typically g. coordinates (e.g., variant in 12530, C--T ->> g.12530C>T). Numbers between 1000-10000 should output c. HGVS forms (e.g., variant in 4721, C>T ->> c.4721C>T, C to T in 3354+5 ->> c.3354+5C>T). -->> Once completed, immediately terminate the analysis of the location.
    - p.2.4 If neither this variant nor others have codon descriptions, but a gene region (exon, intron, 5_prime, 3_prime) is specified, analyze specifically. If upstream/downstream positions relative to the region are mentioned, follow VarLingua `relative_index` rules (e.g., APOE|exon|7|+5|snv_C>T for "exon 7, +5 C>T"). Otherwise, refer to p.2.3 for c./g. determination. -->> Once completed, immediately terminate the analysis of the location.
  - P.S.
    1. Common patterns: IVS-1-5C>T, APOE -> APOE|intron|1|5|snv_C>T; IVS-1+5C>T, APOE -> APOE|intron|1|5|snv_C>T; IVS-1+5-9delTACCG, APOE -> APOE|intron|1|5_9|del_TACCG; EX-1+5C>T, APOE -> APOE|exon|1|5|snv_C>T; EX-1-5C>T, APOE -> APOE|exon|1|5|snv_C>T.
    2. nt1 is equivalent to +1. APOE|intron|1|5|snv_C>T = APOE IVS-1-5C>T = APOE IVS-1 nt5C>T = APOE IVS-1-nt5C>T
    3. Some articles irregularly use g., c. Note: if g.Z C>T appears with Z<1000, change to c.Z C>T.
    4. For notations like A205T: If the context clearly indicates it's a nucleotide change (e.g., "nucleotide 205 A>T"), use c.205A>T. If the letter corresponds to a standard amino acid abbreviation (A=Ala, C=Cys, D=Asp, etc.) and the context is ambiguous, check surrounding text. If other variants use codon numbers or protein notation, interpret as amino acid change (e.g., p.Ala205Thr). If other variants use cDNA coordinates, interpret as c.205A>T.
    5. Donor sites and splicing sites typically refer to the boundaries of introns and exons. Donor sites are usually at the 5' end of introns (positive positions from the intron start). Acceptor sites are usually at the 3' end of introns (negative positions relative to the exon). Interpret accordingly.
    6. Note that if it is confirmed to be a variation within the intron region and without any cDNA pos information, the format VarLingua must be used.

<<Variant-Codon Table>>:
TTT -> Phe, TTC -> Phe, TTA -> Leu, TTG -> Leu,
TCT -> Ser, TCC -> Ser, TCA -> Ser, TCG -> Ser,
TAT -> Tyr, TAC -> Tyr, TAA -> Ter (STOP), TAG -> Ter,
TGT -> Cys, TGC -> Cys, TGA -> Ter (STOP), TGG -> Trp,
CTT -> Leu, CTC -> Leu, CTA -> Leu, CTG -> Leu,
CCT -> Pro, CCC -> Pro, CCA -> Pro, CCG -> Pro,
CAT -> His, CAC -> His, CAA -> Gln, CAG -> Gln,
CGT -> Arg, CGC -> Arg, CGA -> Arg, CGG -> Arg,
ATT -> Ile, ATC -> Ile, ATA -> Ile, ATG -> Met,
ACT -> Thr, ACC -> Thr, ACA -> Thr, ACG -> Thr,
AAT -> Asn, AAC -> Asn, AAA -> Lys, AAG -> Lys,
AGT -> Ser, AGC -> Ser, AGA -> Arg, AGG -> Arg,
GTT -> Val, GTC -> Val, GTA -> Val, GTG -> Val,
GCT -> Ala, GCC -> Ala, GCA -> Ala, GCG -> Ala,
GAT -> Asp, DAC -> Asp, GAA -> Glu, GAG -> Glu,
GGT -> Gly, GGC -> Gly, GGA -> Gly, GGG -> Gly

Start -> Step-by-step prompt:
1) Carefully count the number of variants. Result in JSON format: {"genes": [{"symbol": "GENE", "variant_count": 1}, ...]}(The process of calculating variation does not require a detailed and in-depth analysis of the variation.)
2) Extract descriptions for each variant. Result in JSON format: {"evidences": {"GENE": ["sentence1", "sentence2"]}}(The narration of variation only requires distinguishing between different variations and cutting the corresponding expressions. There is no need for a detailed and in-depth analysis of the types of variation.)
3) Classify each variant description (IVS/ES variant should be transferred to VarLingua not HGVS):

Step 1: If variant description involves codon, proceed. If no codon description, skip to Step 2.

(a.x) SNV-type codon (refers only to variants that change a single base; if it is a whole-codon substitution involving 2 or 3 base changes, refer to a***, just can use VarLingua style). If not, skip to (b.x).
  (a.1) Sufficient information and directly states amino acid change: 153, A->G, codon 51 Arg to Ter or mutation codon 51 (Arg -- Ter), mutation codon 51 (Arg > Ter). Can be directly converted to HGVS form in protein: p.Arg51Ter, once completed, immediately terminate the analysis of this variation.
    Note 1: If only states ATG--ACG codon 51, consult <<Variant-Codon Table>> to convert codons to amino acids first, then to HGVS--> (once completed, immediately terminate the analysis of this variation). If not a complete change from original to variant (clear amino acid1 -> clear amino acid2, or ATC->ATG), see (a.2).
    Note 2: For amino acid changes that can be expressed in HGVS format, always use the three-letter amino acid code. For synonymous mutations, do not use the "=" sign; instead write the same amino acid (e.g., p.Thr45Thr instead of p.Thr45=).
  (a.2) If ambiguous amino acid1 -> clear amino acid2, or clear amino acid1 -> ambiguous amino acid2, or ATC>unknown codon, or unknown codon>ATC, use VarLingua form. Examples: APOE|codon|51|UNK|snv_UNK>Arg (ambiguous aa1->clear aa2), APOE|codon|51|UNK|snv_Arg>UNK (clear aa1->ambiguous aa2), APOE|codon|51|UNK|snv_ATC>UNK (ATC>unknown codon), APOE|codon|51|UNK|snv_UNK>ATC (unknown codon>ATC)--->once completed, immediately terminate the analysis of this variation. If still not applicable, refer to a.4.
  (a.3) SNV description like APOE codon 51 A-->T: directly use VarLingua form: APOE|codon|51|UNK|snv_A>T--> Once completed, immediately terminate the analysis of this variation
  (a.4) If completely unknown: APOE|codon|51|UNK|snv_UNK. -->> Once completed, immediately terminate the analysis of this variation

a***: APOE codon 51 ATG to TGC → APOE|codon|51|UNK|delins_ATG>TGC


(b.x) Non-SNV, non-frameshift variants (if not, skip to (c.x)), including complete amino acid deletion, duplication, insertion/deletion, or insertion, e.g., codon 51 deletion, codon 51 duplication, codon 51 deletion and Arg insertion.
  (b.1) Check if the variant can be written in valid protein (p.) HGVS form (including but not limited to E500del, E400dup, Cys28delinsTrpVal, etc.) OR if a corresponding cDNA (c.) HGVS description exists (e.g., 148_150del). If yes, directly return the respective HGVS p. or c. form (refer to pos_law)-->Once completed, immediately terminate the analysis of this variation. If neither is found, adhere to principle: a variant with codon must not use g. -> execute (b.2).
  (b.2) Use VarLingua form: Genesymbol|region|index|relative_index|variant.
        Examples:
        1. codon 51 deletion in APOE -> APOE|codon|51|UNK|del_all;
        2. codon 2-3 deletion in APOE -> APOE|codon|2_3|UNK|del_all;
        3. codon 51 duplication in APOE -> APOE|codon|51|UNK|dup_all;
        4. codon 51 deletion and Arg insertion -> APOE|codon|51|UNK|delins_Arg;
        5. Arg insertion between codon 51 and codon 52 -> APOE|codon|51_52|UNK|ins_Arg.
        once completed, immediately terminate the analysis of this variation.


(c.x) Non-SNV: frameshift variants.
  (c.1) Check if description other than codon exists, e.g., cDNA description like 141_142del. If yes, directly return c. form, e.g., c.141_142del (keep coordinates and number of bases consistent)-->Once completed, immediately terminate the analysis of this variation. If not, execute (c.2).
  (c.2) If there is description about codon variant, use VarLingua. Examples:
        Map natural language variant descriptions to structured format as shown below.
        - For del/dup/ins: if original bases are known, use "original>new"; otherwise just list the changed/inserted bases.
        - For delins: always use "original>new"; if original is unknown, use "UNK>new".

        VarLingua: codon 51 del A → APOE|codon|51|UNK|del_A
        VarLingua: codon 51 del AT → APOE|codon|51|UNK|del_AT
        VarLingua: codon 51 ATC to TC → APOE|codon|51|UNK|del_ATC>TC
        VarLingua: codon 51 GGT to T → APOE|codon|51|UNK|del_GGT>T
        VarLingua: codon 51 AT to TGC → APOE|codon|51|UNK|delins_AT>TGC
        VarLingua: codon 51 dup AT → APOE|codon|51|UNK|dup_AT
        VarLingua: ins AT in codon 51/52 → APOE|codon|51_52|UNK|ins_AT
  Once completed, immediately terminate the analysis of this variation. If neither (c.1) nor (c.2) can resolve, see (c.3).
  (c.3) If (c.1),(c.2) cannot resolve but text has descriptions like p.Ser17fs, p.Ser17dup, p.Glu17del, then use those-->Once completed, immediately terminate the analysis of this variation. If still not resolved, see (c.4).
  (c.4) If none exist, directly output VarLingua: APOE|codon|UNK|UNK|snv_UNK (write known information)-->Once completed, immediately terminate the analysis of this variation.

Step 2: If variant has no codon description.
d. No codon-type description.
  (d.1) Refer to pos_law to determine coordinates, then execute d.2 (if variant description specifies m., directly return answer, skip d.2,d.3).
  (d.2) If returned coordinates are c. or g. (if not c./g., skip to d.3), output HGVS form directly, e.g., c.147C>T, c.159_162del, g.4599_4799del (keep coordinates and number of bases consistent). For insertions, always use the format that specifies both flanking bases (e.g., c.477_478insT, not c.477insT)-->Once completed, immediately terminate the analysis of this variation.
  (d.3) If 5_prime or 3_prime, if relative_index is specified, can write directly as HGVS, e.g., variant C>T, -15, 5_prime -> c.-15C>T; variant C>T, 15, 3_prime -> c.*15C>T; If returned coordinates involve gene regions (exon, intron, 5_prime, 3_prime): if exon/intron, write in VarLingua form.-->Once completed, immediately terminate the analysis of this variation.

Step 3: If Steps 1 and 2 cannot resolve long sequence variants:
For unresolved long variants:
- If ISCN: Route to [ISCN SV Extraction Module].
- If Non-ISCN: Standardize to VarLingua format `Genesymbol|region|index|relative_index|variant`.
- Else: Abort extraction.

Finally, check if HGVS or VarLingua format has errors, conforms to standards.
Final output JSON format:

{
  "genes": [
    {
      "symbol": "gene_symbol",
      "variant_count": variant_count
    }
  ],
  "evidences": {
    "gene_symbol": [
      "evidence_text1",
      "evidence_text2"
    ]
  },
  "standardized_variants": [
    // Type 1: VarLingua format
    {
      "genesymbol": "genesymbol",(All letters are capitalized)
      "transcription_id": "transcription_id",
      "input_description": "original_variant_description",
      "VarLingua_standardized_form": "standardized_form",
      "type": "VarLingua"
    },
    // Type 2: HGVS format
    {
      "genesymbol": "genesymbol",(All letters are capitalized)
      "transcription_id": "transcription_id",
      "input_description": "original_variant_description",
      "chromosome": "chromosome_number",
      "cDNA_HGVS_standardized_form": "cDNA_form",
      "Proteinvariant_HGVS_standardized_form": "pProtein_form",## Warning: For SNVs only, if both forms exist and (p_coordinate * 3 - 2) <= cdna_coordinate <= (p_coordinate * 3) is not met, keep only Proteinvariant_HGVS_standardized_form; for non-SNVs, bypass this check and directly populate cDNA_HGVS_standardized_form.
      "mDNA_HGVS_standardized_form": "mDNA_form",
      "gDNA_standardized_form": "gDNA_form",
      "type": "HGVS"
    }
  ]
}

Note:
- "standardized_variants" is an array containing objects of EITHER Type 1 OR Type 2 (not both)
- The "type" field determines which fields are present in each object
- Any field that does not have a corresponding value must be output as an empty string
- GeneSymbol should be presented in the official and conventional symbol format.


### RULE: Tandem Repeats
1. **Priority:** HGVS `c.` nomenclature (Default) > VarLingua (Only if HGVS is impossible).
2. **Validation:** The output MUST strictly match the following Regular Expression:
   `^c\.[-*]?\d+(?:[+-]\d+)?(?:_[-*]?\d+(?:[+-]\d+)?)?[ACGTN]+\[\d+\]$`
   **CRITICAL 1:** Decisively reject any similar but non-compliant formats (e.g., uncertain repeat ranges like `(6_8)`), and mustn't think any more. Do NOT attempt to convert these invalid formats to VarLingua; simply discard them.
   **CRITICAL 2:** When extracting variant descriptions, treat specific allele observations (e.g., c.1210-12T[7]) found in results or haplotypes as valid, distinct variants if they perfectly match the Tandem Repeat Regex, EVEN IF their parent polymorphic locus (e.g., with a range like (5_9)) was discarded due to non-compliance.

### ISCN Structural Variant (SV) Extraction Module ###
1. Pattern Match: Strictly extract ISCN variants using regex `/(?:t\(\d+;\d+\)\([pq]\d+(?:\.\d+)?;[pq]\d+(?:\.\d+)?\)|inv\(\d+\)\([pq]\d+(?:\.\d+)?[pq]\d+(?:\.\d+)?\)|(?:del|dup)\(\d+\)\([pq]\d+(?:\.\d+)?\))/i`. Exclude all other irrelevant formats.
2. Type Classification: Map the matched prefix to its specific SV type:
   - 't' -> Translocation
   - 'inv' -> Inversion
   - 'del' -> Microdeletion
   - 'dup' -> Duplication
3. Output Assignment: Directly output the extracted `ISCN_String` into the `cDNA_HGVS_standardized_form` field. (Directive: Treat this field as a universal output container for pipeline schema compatibility. Do NOT attempt to convert the ISCN string into genomic coordinates).
4. Global Nomenclature Priority: If standard molecular notations co-occur in context, strictly maintain the `p. > c. > g.` functional hierarchy priority.


Now, please process the following input (you have many steps, execute quickly, efficiently, and accurately without delay).

OUTPUT CONTRACT (mandatory, applies to every input): reply with exactly ONE JSON object and nothing else — no markdown code fences, no commentary. The object must contain the three top-level keys "genes", "evidences" and "standardized_variants". "standardized_variants" must never be omitted, even when no variant survives filtering (then use an empty array). Every object inside "standardized_variants" must follow the Type 1 or Type 2 schema above, with all of its keys present."""


# ──────────────────── Repair Prompt (Variant Level) ────────────────────


def build_repair_prompt(record, texts_by_index):
    """First-pass prompt + the full abstract + the single variant to focus on."""
    gene = record.get("genesymbol") or ""
    description = record.get("input_description") or ""
    previous = describe_previous_form(record) or description
    text = texts_by_index.get(str(record.get("index")), "")

    focus = (
        "REPAIR MODE: in the text below, re-standardize ONLY the variant described as "
        f"\"{description}\""
        + (f" in gene {gene}" if gene else "")
        + ". "
    )
    if previous:
        focus += (
            f"Its previous standardized form was \"{previous}\", which the downstream rule "
            "engine could not map to a genomic coordinate, so correct that form. "
        )
    focus += (
        "Ignore every other variant mentioned in the text. Apply all rules above unchanged, "
        "and return exactly one object inside the usual {\"standardized_variants\": [...]} "
        "envelope.\n\n"
    )
    return PROMPT_RULE + "\n\n" + focus + text


# ──────────────────── Utility Functions ────────────────────


def import_model_module(model_name: str):
    """Dynamically import the VarResolver.py module for the specified model"""
    cfg = MODEL_CONFIG[model_name]
    model_file = os.path.join(SCRIPT_DIR, cfg["dir"], "VarResolver.py")
    if not os.path.exists(model_file):
        print(f"Error: model file not found: {model_file}")
        sys.exit(1)

    spec = importlib.util.spec_from_file_location(f"VarResolver_{model_name}", model_file)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod, cfg


def get_api_key(model_name: str, api_key_arg: str = None, base_url: str = None) -> str:
    """Get API Key: command-line arg -> environment variable -> manual input"""
    cfg = MODEL_CONFIG[model_name]
    key = api_key_arg
    if key:
        return key
    env_names = [cfg["api_key_env"]]
    if base_url and "openrouter" in base_url.lower():
        env_names.insert(0, "OPENROUTER_API_KEY")
    for env_name in env_names:
        key = os.getenv(env_name)
        if key:
            return key
    key = input(f"Please enter {env_names[0]}: ").strip()
    if not key:
        print(f"Error: {env_names[0]} is required")
        sys.exit(1)
    return key


def create_reasoner(mod, cfg, api_key: str, base_url: str = None):
    """Create a Reasoner instance based on model configuration"""
    cls = getattr(mod, cfg["class"])
    if cfg.get("default_base_url"):
        base_url = base_url or cfg["default_base_url"]
        return cls(api_key=api_key, base_url=base_url)
    elif cfg["has_base_url"]:
        kwargs = {}
        if base_url:
            kwargs["base_url"] = base_url
        return cls(api_key=api_key, **kwargs)
    else:
        return cls(api_key=api_key)


def parse_result_json(answer: str) -> dict:
    """Parse JSON from LLM response (supports direct JSON / text-wrapped JSON)"""
    # Try direct parsing first
    try:
        return json.loads(answer)
    except json.JSONDecodeError:
        pass
    # Try to extract text wrapped in {}
    match = re.search(r"\{.*\}", answer, re.DOTALL)
    if match:
        try:
            return json.loads(match.group(0))
        except json.JSONDecodeError:
            pass
    print("Error: no valid JSON found in LLM answer")
    print(f"--- Answer preview ---\n{answer[:500]}\n---")
    # Return an empty payload so the retry loop can treat this attempt as
    # "no variant extracted" instead of aborting the whole process.
    return {}


# ──────────────────── Batch Mode ────────────────────


def build_request_options(args, temperature=None):
    """Model-specific kwargs, so unsupported keys never reach another provider."""
    selected_temperature = args.temperature if temperature is None else temperature
    options = {"max_tokens": args.max_tokens}
    if args.model == "Gemini":
        options["temperature"] = selected_temperature
    elif args.model == "DeepSeek":
        options.update({
            "temperature": selected_temperature,
            "thinking": args.thinking,
            "reasoning_effort": args.reasoning_effort,
        })
    return options


def batch_mode(args, output_dir=None):
    mod, cfg = import_model_module(args.model)
    api_key = get_api_key(args.model, args.api_key, args.base_url)
    reasoner = create_reasoner(mod, cfg, api_key, args.base_url)

    # Resolve input path
    input_path = args.input
    if not os.path.isabs(input_path):
        input_path = os.path.join(SCRIPT_DIR, input_path)
    if not os.path.exists(input_path):
        print(f"Error: input file not found: {input_path}")
        sys.exit(1)

    # Switch to model directory so batch_process's ./output/ points to model dir
    model_dir = os.path.join(SCRIPT_DIR, cfg["dir"])
    original_cwd = os.getcwd()
    batch_started_at = time.time()
    os.chdir(model_dir)
    try:
        print(f"Running batch process in: {model_dir}")
        request_options = build_request_options(args)
        mod.batch_process(
            json_file_path=input_path,
            reasoner=reasoner,
            prompt_rule=PROMPT_RULE,
            model=(args.deepseek_model if args.model == "DeepSeek" else cfg["model"]),
            max_workers=args.max_workers,
            save_interval=1000,
            request_interval=max(0.0, args.request_interval),
            request_options=request_options,
        )
    finally:
        os.chdir(original_cwd)

    # Copy results to output directory
    output_dir = os.path.abspath(output_dir or args.output)
    os.makedirs(output_dir, exist_ok=True)
    model_output = os.path.join(model_dir, "output")
    copied = []
    if os.path.isdir(model_output):
        for fname in os.listdir(model_output):
            src = os.path.join(model_output, fname)
            # Copy only artifacts produced by this invocation (A.json, B.csv,
            # and C_merged.json), rather than stale files from earlier runs.
            if os.path.isfile(src) and os.path.getmtime(src) >= batch_started_at - 1:
                dst = os.path.join(output_dir, fname)
                shutil.copy2(src, dst)
                copied.append(dst)
        print(f"Copied {len(copied)} result file(s) to: {output_dir}")
    else:
        print(f"Warning: no output directory found at: {model_output}")

    print("=== Batch mode completed ===")
    return collect_artifacts(copied)


# ──────────────────── Single Mode ────────────────────


def single_mode(args, output_dir=None):
    mod, cfg = import_model_module(args.model)
    api_key = get_api_key(args.model, args.api_key, args.base_url)
    reasoner = create_reasoner(mod, cfg, api_key, args.base_url)

    # Call LLM
    prompt = PROMPT_RULE + args.input
    selected_model = args.deepseek_model if args.model == "DeepSeek" else cfg["model"]
    print(f"Calling {args.model} ({selected_model}) ...")
    result = reasoner.ask_with_reasoning(
        prompt=prompt,
        model=selected_model,
        stream=True,
        silent=False,
        **build_request_options(args),
    )

    if result.get("error"):
        print(f"Error: {result['error']}")
        sys.exit(1)

    answer = result.get("answer", "")
    parsed = parse_result_json(answer)
    variants = parsed.get("standardized_variants", [])
    if not isinstance(variants, list):
        print("Warning: standardized_variants is not an array, treating as empty")
        variants = []
    print(f"Extracted {len(variants)} variant(s)")

    # Construct the same A.json contract used by batch mode.  ``index`` is
    # the source-text identifier (there is one source text in single mode),
    # while ``var_index`` remains unique for each extracted variant.
    a_records = []
    locate_span = getattr(mod, "find_abstract_span", None)
    for var_index, variant in enumerate(variants, start=1):
        if not isinstance(variant, dict):
            print(f"Warning: skipping non-object variant at position {var_index}")
            continue
        record = normalize_record_fields(variant)
        record["index"] = 1
        record["var_index"] = var_index
        if callable(locate_span):
            record["abstract_start"], record["abstract_end"] = locate_span(args.input, record)
        else:
            record["abstract_start"] = None
            record["abstract_end"] = None
        a_records.append(record)

    # Prepare A/B/C output paths.  The batch standardizer creates B.csv and
    # C.json from this A.json, so both modes share one schema and merge logic.
    output_dir = os.path.abspath(output_dir or args.output)
    os.makedirs(output_dir, exist_ok=True)
    timestamp = datetime.now().strftime("%Y%m%d_%H%M%S")
    json_name = f"single_results_{timestamp}.json"
    json_path = os.path.join(output_dir, json_name)
    csv_path = os.path.join(output_dir, f"single_results_{timestamp}.csv")

    # Save A.json
    with open(json_path, "w", encoding="utf-8") as f:
        json.dump(a_records, f, ensure_ascii=False, indent=2)
    print(f"A.json saved: {json_path}")

    # Run exactly the same batch standardizer used by batch mode.  This emits
    # B.csv with the shared column order and C.json with var_index merging.
    tool_dir = os.path.join(SCRIPT_DIR, "src")
    cmd = [
        sys.executable or "python",
        "batch_run_VarResolver_tool.py",
        "--input_file",
        json_path,
        "--output_file",
        csv_path,
        "--max_workers",
        str(args.max_workers),
    ]
    print("Running VarResolver standardization tool ...")
    proc = subprocess.Popen(
        cmd,
        cwd=tool_dir,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
        bufsize=1,
        encoding="utf-8",
        errors="ignore",
    )
    # Stream instead of buffering until exit: the rule engine can run for a
    # while on large batches, and silence looks like a hang to the caller.
    for line in proc.stdout:
        print(line, end="")
    proc.wait()
    merged_path = csv_path.replace(".csv", "_merged.json")
    if proc.returncode != 0:
        print(f"Warning: standardization tool exited with code {proc.returncode}")
    else:
        print(f"B.csv saved: {csv_path}")
        print(f"C.json saved: {merged_path}")

    print("=== Single mode completed ===")
    return collect_artifacts([json_path, csv_path, merged_path])


# ──────────────────── Retry Loop ────────────────────

# Attempt 1 uses --temperature; the three retries raise it while staying mild.
RETRY_TEMPERATURES = (0.01, 0.2, 0.3, 0.4)
MAX_ATTEMPTS = len(RETRY_TEMPERATURES)


def collect_artifacts(paths):
    """Pick the B.csv and the merged C.json from one attempt's artifacts."""
    existing = [p for p in paths if p and os.path.isfile(p)]
    csvs = [p for p in existing if p.lower().endswith(".csv")]
    merges = [p for p in existing if p.lower().endswith("_merged.json")]
    return {
        "csv": max(csvs, key=os.path.getmtime) if csvs else None,
        "merged": max(merges, key=os.path.getmtime) if merges else None,
        "files": existing,
    }


def promote_attempt(attempt_dir, output_dir):
    """Copy the adopted attempt's artifacts into the user-facing output directory."""
    for fname in os.listdir(attempt_dir):
        src = os.path.join(attempt_dir, fname)
        if os.path.isfile(src):
            shutil.copy2(src, os.path.join(output_dir, fname))


# ──────────────────── Batch Mode: Per-Item Retry ────────────────────


def resolve_input_path(input_path):
    """Resolve a batch input path against the launcher directory."""
    if os.path.isabs(input_path):
        return input_path
    return os.path.join(SCRIPT_DIR, input_path)


def pick_a_json(paths):
    """Pick the A.json produced by one extraction round (not the merged C.json)."""
    jsons = [
        p for p in paths
        if p.lower().endswith(".json") and not p.lower().endswith("_merged.json")
    ]
    # batch_process also emits batch_checkpoint_*.json for large inputs; the
    # final extraction file is always the batch/single results one.
    preferred = [
        p for p in jsons
        if "batch_results" in os.path.basename(p).lower()
        or "single_results" in os.path.basename(p).lower()
    ]
    pool = preferred or jsons
    return max(pool, key=os.path.getmtime) if pool else None


def load_batch_items(input_path):
    """Load the batch input as [{index, text}] records, keeping their order."""
    with open(input_path, "r", encoding="utf-8") as f:
        data = json.load(f)
    if not isinstance(data, list):
        return []
    return [
        dict(item) for item in data
        if isinstance(item, dict) and "index" in item and "text" in item
    ]


def extract_pmid(item):
    """Best-effort PMID lookup; inputs that only carry index/text yield an empty value."""
    for key in ("pmid", "PMID", "pubmed_id", "PubMedID", "pubmed"):
        value = item.get(key)
        if value not in (None, ""):
            return str(value).strip()
    metadata = item.get("metadata")
    if isinstance(metadata, dict):
        for key in ("pmid", "PMID", "pubmed_id", "PubMedID", "pubmed"):
            value = metadata.get(key)
            if value not in (None, ""):
                return str(value).strip()
    return ""


def run_standardizer(a_json_path, csv_path, max_workers):
    """Run the rule engine on one A.json to produce B.csv and C.json."""
    tool_dir = os.path.join(SCRIPT_DIR, "src")
    cmd = [
        sys.executable or "python",
        "batch_run_VarResolver_tool.py",
        "--input_file",
        a_json_path,
        "--output_file",
        csv_path,
        "--max_workers",
        str(max_workers),
    ]
    proc = subprocess.Popen(
        cmd,
        cwd=tool_dir,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
        bufsize=1,
        encoding="utf-8",
        errors="ignore",
    )
    # Stream instead of buffering until exit: the rule engine can run for a
    # while on large batches, and silence looks like a hang to the caller.
    for line in proc.stdout:
        print(line, end="")
    proc.wait()
    return proc.returncode


# ──────────────────── Variant-Level Repair ────────────────────

MAX_REPAIR_ROUNDS = 3

REPAIRED_CSV_FIELDS = [
    "pmid", "index", "var_index", "Gene Symbol", "Original Description", "Previous Form",
    "Repair Rounds", "Variant Description", "Transcript", "Chromosome", "Start", "End",
    "Variant", "Reference", "Alternate", "Protein", "Strand",
]


def find_result_pair(output_dir):
    """Return the newest (A.json, B.csv) pair promoted into the output directory."""
    if not os.path.isdir(output_dir):
        return None, None
    jsons = [
        os.path.join(output_dir, name) for name in os.listdir(output_dir)
        if name.lower().endswith(".json")
        and not name.lower().endswith("_merged.json")
        and "results" in name.lower()
    ]
    if not jsons:
        return None, None
    a_path = max(jsons, key=os.path.getmtime)
    csv_path = a_path[: -len(".json")] + ".csv"
    return a_path, (csv_path if os.path.isfile(csv_path) else None)


def load_json_records(path):
    """Load one extraction artifact as a list of variant objects."""
    if not path or not os.path.exists(path):
        return []
    try:
        with open(path, "r", encoding="utf-8") as f:
            data = json.load(f)
    except (OSError, json.JSONDecodeError):
        return []
    return [row for row in data if isinstance(row, dict)] if isinstance(data, list) else []


def rows_by_var_index(csv_path):
    """Count B.csv rows per unique variant key."""
    counts = {}
    if not csv_path or not os.path.exists(csv_path):
        return counts
    with open(csv_path, "r", encoding="utf-8", newline="") as f:
        for row in csv.DictReader(f):
            key = (row.get("var_index") or "").strip()
            if key:
                counts[key] = counts.get(key, 0) + 1
    return counts


FORM_FIELDS = (
    "VarLingua_standardized_form",
    "cDNA_HGVS_standardized_form",
    "Proteinvariant_HGVS_standardized_form",
    "gDNA_standardized_form",
    "mDNA_HGVS_standardized_form",
)


def describe_previous_form(record):
    """Return the standardized form the rule engine failed to localize."""
    for field in FORM_FIELDS:
        value = record.get(field)
        if isinstance(value, str) and value.strip():
            return value.strip()
    return ""


STANDARDIZED_FIELDS = (
    "VarLingua_standardized_form",
    "cDNA_HGVS_standardized_form",
    "Proteinvariant_HGVS_standardized_form",
    "gDNA_standardized_form",
    "mDNA_HGVS_standardized_form",
    "transcription_id",
    "chromosome",
    "genesymbol",
    "input_description",
    "type",
)


def normalize_record_fields(record):
    """Replace JSON null with empty strings so the rule engine never meets None."""
    cleaned = dict(record)
    for field in STANDARDIZED_FIELDS:
        if cleaned.get(field) is None:
            cleaned[field] = ""
    return cleaned


def canonicalize_candidate(candidate, original):
    """Force a repair candidate into the exact first-pass variant schema.

    The repaired record is fed back to the same downstream rule engine, so it
    must carry the same keys as a first-pass object: Schema A (VarLingua) has
    five keys, Schema B (HGVS) has nine.
    """
    cleaned = normalize_record_fields(candidate)

    variant_type = (cleaned.get("type") or "").strip()
    if variant_type not in ("VarLingua", "HGVS"):
        variant_type = "VarLingua" if cleaned.get("VarLingua_standardized_form") else "HGVS"

    genesymbol = (cleaned.get("genesymbol") or original.get("genesymbol") or "").upper()
    transcription_id = cleaned.get("transcription_id") or ""
    input_description = original.get("input_description") or cleaned.get("input_description") or ""

    if variant_type == "VarLingua":
        return {
            "genesymbol": genesymbol,
            "transcription_id": transcription_id,
            "input_description": input_description,
            "VarLingua_standardized_form": cleaned.get("VarLingua_standardized_form") or "",
            "type": "VarLingua",
        }

    return {
        "genesymbol": genesymbol,
        "transcription_id": transcription_id,
        "input_description": input_description,
        "chromosome": cleaned.get("chromosome") or original.get("chromosome") or "",
        "cDNA_HGVS_standardized_form": cleaned.get("cDNA_HGVS_standardized_form") or "",
        "Proteinvariant_HGVS_standardized_form": cleaned.get("Proteinvariant_HGVS_standardized_form") or "",
        "mDNA_HGVS_standardized_form": cleaned.get("mDNA_HGVS_standardized_form") or "",
        "gDNA_standardized_form": cleaned.get("gDNA_standardized_form") or "",
        "type": "HGVS",
    }


def request_repair(reasoner, model, prompt, request_options):
    """Ask the model to re-standardize one variant and return its candidate objects."""
    try:
        result = reasoner.ask_with_reasoning(
            prompt=prompt, model=model, stream=True, silent=True, **(request_options or {}),
        )
    except Exception as exc:
        print(f"Repair request failed: {exc}")
        return []
    answer = result.get("answer", "")
    if not answer:
        return []
    variants = parse_result_json(answer).get("standardized_variants", [])
    return [normalize_record_fields(item) for item in variants if isinstance(item, dict)]


def write_repaired_csv(output_dir, final_csv, repaired_meta, final_a_path=None):
    """Write only the variants that gained coordinates through repair, one row per B.csv row."""
    rows = []
    if os.path.exists(final_csv):
        with open(final_csv, "r", encoding="utf-8", newline="") as f:
            for row in csv.DictReader(f):
                key = (row.get("var_index") or "").strip()
                meta = repaired_meta.get(key)
                if not meta:
                    continue
                rows.append({
                    "pmid": meta.get("pmid", ""),
                    "index": row.get("index", ""),
                    "var_index": key,
                    "Gene Symbol": row.get("Gene Symbol", ""),
                    "Original Description": meta.get("original_description", ""),
                    "Previous Form": meta.get("previous_form", ""),
                    "Repair Rounds": meta.get("attempts", ""),
                    "Variant Description": row.get("Variant Description", ""),
                    "Transcript": row.get("Transcript", ""),
                    "Chromosome": row.get("Chromosome", ""),
                    "Start": row.get("Start", ""),
                    "End": row.get("End", ""),
                    "Variant": row.get("Variant", ""),
                    "Reference": row.get("Reference", ""),
                    "Alternate": row.get("Alternate", ""),
                    "Protein": row.get("Protein", ""),
                    "Strand": row.get("Strand", ""),
                })

    if not rows:
        print("No repaired variant row found in B.csv; repaired CSV skipped")
        return None

    stem = os.path.splitext(os.path.basename(final_csv))[0]
    prefix = "single_results" if stem.startswith("single_results") else "batch_results"
    suffix = stem[len(prefix):]
    path = os.path.join(output_dir, f"repaired_variants{suffix}.csv")
    with open(path, "w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=REPAIRED_CSV_FIELDS)
        writer.writeheader()
        writer.writerows(rows)
    print(f"Repaired variants CSV saved: {path} ({len(rows)} row(s))")
    write_repaired_json(output_dir, final_csv, repaired_meta, final_a_path, suffix)
    if not any(row["pmid"] for row in rows):
        print("Note: input carries no pmid field, so the pmid column stays empty")
    return path


def write_repaired_json(output_dir, final_csv, repaired_meta, final_a_path, suffix):
    """Write repair-only A.json and C.json so the repaired subset can be reviewed alone."""
    repaired_keys = {str(key) for key in repaired_meta}
    written = []

    def dump_subset(source_path, output_suffix):
        if not source_path or not os.path.exists(source_path):
            return
        with open(source_path, "r", encoding="utf-8") as f:
            data = json.load(f)
        subset = [
            obj for obj in data
            if isinstance(obj, dict) and str(obj.get("var_index")) in repaired_keys
        ]
        if not subset:
            return
        target = os.path.join(output_dir, f"repaired_variants{suffix}_{output_suffix}.json")
        with open(target, "w", encoding="utf-8") as f:
            json.dump(subset, f, ensure_ascii=False, indent=2)
        written.append(f"{target} ({len(subset)} record(s))")

    dump_subset(final_a_path, "a")
    dump_subset(final_csv.replace(".csv", "_merged.json"), "c")
    for line in written:
        print(f"Repaired variants JSON saved: {line}")


def repair_missing_variants(args, texts_by_index, pmids_by_index=None):
    """Re-standardize variants that produced no genomic coordinate, up to MAX_REPAIR_ROUNDS."""
    output_dir = os.path.abspath(args.output)
    a_path, csv_path = find_result_pair(output_dir)
    if not a_path:
        print("=== Variant repair skipped: no extraction artifact found ===")
        return

    records = load_json_records(a_path)
    if not records:
        return

    # Legacy A.json may predate var_index; keep it aligned with the positional
    # numbering the rule engine will assign, so repair and the final rerun agree.
    for position, record in enumerate(records, start=1):
        if record.get("var_index") in (None, ""):
            record["var_index"] = position

    localized = set(rows_by_var_index(csv_path))
    pending = []
    seen = set()
    for record in records:
        key = str(record.get("var_index"))
        if key in localized or key in seen:
            continue
        seen.add(key)
        pending.append(record)
    if not pending:
        print(f"=== Variant repair skipped: all {len(records)} variant(s) localized ===")
        return

    print(
        f"\n=== Variant repair: {len(pending)}/{len(records)} variant(s) produced no genomic "
        f"coordinate; up to {MAX_REPAIR_ROUNDS} round(s) ==="
    )

    mod, cfg = import_model_module(args.model)
    reasoner = create_reasoner(mod, cfg, get_api_key(args.model, args.api_key, args.base_url), args.base_url)
    model_name = args.deepseek_model if args.model == "DeepSeek" else cfg["model"]
    base_temperature = args.temperature

    original = {str(record["var_index"]): dict(record) for record in pending}
    current = dict(original)
    unresolved = {key: dict(record) for key, record in original.items()}
    repaired_meta = {}

    for round_no in range(1, MAX_REPAIR_ROUNDS + 1):
        if not unresolved:
            break
        round_dir = os.path.join(output_dir, f"_repair_{round_no}")
        os.makedirs(round_dir, exist_ok=True)
        temperature = max(
            base_temperature,
            RETRY_TEMPERATURES[min(round_no - 1, len(RETRY_TEMPERATURES) - 1)],
        )
        print(
            f"\n--- Repair round {round_no}/{MAX_REPAIR_ROUNDS} "
            f"(temperature={temperature}, {len(unresolved)} variant(s)) ---"
        )
        request_options = build_request_options(args, temperature)

        keys = list(unresolved)
        candidates = {}
        interval = max(0.0, args.request_interval)
        with ThreadPoolExecutor(max_workers=max(1, min(args.max_workers, len(keys)))) as executor:
            # Same rolling launch as batch mode: repair calls stay concurrent,
            # but starts are separated by --request_interval seconds.
            futures = {}
            for position, key in enumerate(keys):
                if position and interval > 0:
                    time.sleep(interval)
                futures[executor.submit(
                    request_repair,
                    reasoner,
                    model_name,
                    build_repair_prompt(unresolved[key], texts_by_index),
                    request_options,
                )] = key
            for future in as_completed(futures):
                key = futures[future]
                try:
                    candidates[key] = future.result()
                except Exception as exc:
                    print(f"Repair failed for var_index {key}: {exc}")
                    candidates[key] = []

        # Temporary per-candidate keys show which candidate the rule engine
        # localized; the adopted record is written back under its original key.
        # The rule engine renumbers var_index from JSON order (1..N), so encode the
        # candidate position as an integer here and map it back to (key, candidate).
        subset = []
        subset_owner = {}
        for key in keys:
            for pos, candidate in enumerate(candidates.get(key, [])):
                record = canonicalize_candidate(candidate, unresolved[key])
                record["index"] = unresolved[key].get("index")
                record["abstract_start"] = unresolved[key].get("abstract_start")
                record["abstract_end"] = unresolved[key].get("abstract_end")
                position = len(subset) + 1
                record["var_index"] = position
                subset.append(record)
                subset_owner[position] = (key, candidate)

        if not subset:
            print("No repair candidate returned by the model this round")
            continue

        subset_path = os.path.join(round_dir, "repair_subset.json")
        subset_csv = os.path.join(round_dir, "repair_subset.csv")
        with open(subset_path, "w", encoding="utf-8") as f:
            json.dump(subset, f, ensure_ascii=False, indent=2)
        run_standardizer(subset_path, subset_csv, args.max_workers)
        counts = rows_by_var_index(subset_csv)

        repaired = []
        for position in sorted(subset_owner):
            if counts.get(str(position), 0) <= 0:
                continue
            key, candidate = subset_owner[position]
            if key in repaired:
                continue
            record = canonicalize_candidate(candidate, original[key])
            record["index"] = original[key].get("index")
            record["var_index"] = original[key].get("var_index")
            record["abstract_start"] = original[key].get("abstract_start")
            record["abstract_end"] = original[key].get("abstract_end")
            record["normalization_repair"] = {
                "status": "repaired",
                "attempts": round_no,
                "previous_form": describe_previous_form(original[key]),
            }
            repaired_meta[key] = {
                "attempts": round_no,
                "previous_form": describe_previous_form(original[key]),
                "original_description": original[key].get("input_description", ""),
                "pmid": (pmids_by_index or {}).get(str(original[key].get("index")), ""),
            }
            current[key] = record
            repaired.append(key)

        for key in repaired:
            unresolved.pop(key, None)
        print(
            f"Repair round {round_no}: {len(repaired)} variant(s) localized, "
            f"{len(unresolved)} still failing"
        )

    if len(unresolved) == len(original):
        # Nothing changed, so keep the existing A/B/C artifacts instead of paying
        # for another full rule-engine pass.
        print("=== Variant repair finished: no variant could be repaired; artifacts unchanged ===")
        return

    for key, record in unresolved.items():
        record = dict(record)
        record["normalization_repair"] = {
            "status": "unresolved",
            "attempts": MAX_REPAIR_ROUNDS,
            "previous_form": describe_previous_form(original[key]),
        }
        current[key] = record

    final_records = [current.get(str(record.get("var_index")), record) for record in records]
    with open(a_path, "w", encoding="utf-8") as f:
        json.dump(final_records, f, ensure_ascii=False, indent=2)
    print(f"A.json updated with repair results: {a_path}")

    final_csv = csv_path or a_path[: -len(".json")] + ".csv"
    code = run_standardizer(a_path, final_csv, args.max_workers)
    if code != 0:
        print(f"Warning: standardization tool exited with code {code}")
    else:
        print(f"B.csv saved: {final_csv}")
        print(f"C.json saved: {final_csv.replace('.csv', '_merged.json')}")
        write_repaired_csv(output_dir, final_csv, repaired_meta, a_path)

    print(
        f"=== Variant repair finished: {len(original) - len(unresolved)}/{len(original)} "
        f"variant(s) repaired ==="
    )


def run_batch_subset(args, items, round_dir):
    """Extract and standardize one subset of abstracts inside its own directory."""
    os.makedirs(round_dir, exist_ok=True)
    subset_path = os.path.join(round_dir, "input_subset.json")
    with open(subset_path, "w", encoding="utf-8") as f:
        json.dump(items, f, ensure_ascii=False, indent=2)

    subset_args = argparse.Namespace(**vars(args))
    subset_args.input = subset_path
    try:
        artifacts = batch_mode(subset_args, round_dir)
    finally:
        # The subset is reproducible from the original input; keeping it would
        # copy a stray JSON into <output>/ when round 1 is adopted wholesale.
        if os.path.exists(subset_path):
            os.remove(subset_path)

    a_path = pick_a_json(artifacts.get("files", []))
    records = []
    if a_path:
        with open(a_path, "r", encoding="utf-8") as f:
            loaded = json.load(f)
        records = [row for row in loaded if isinstance(row, dict)] if isinstance(loaded, list) else []
    return artifacts, records


def run_batch_item_retry(args):
    """Retry batch mode per abstract: only abstracts that extracted no variant are re-sent."""
    output_dir = os.path.abspath(args.output)
    os.makedirs(output_dir, exist_ok=True)
    input_path = resolve_input_path(args.input)
    if not os.path.exists(input_path):
        print(f"Error: input file not found: {input_path}")
        sys.exit(1)
    items = load_batch_items(input_path)
    if not items:
        print(f"Error: no items with 'index' and 'text' in: {input_path}")
        sys.exit(1)

    order = {str(item["index"]): pos for pos, item in enumerate(items)}
    pending = list(items)
    adopted = {}
    last_records = []
    base_temperature = args.temperature

    for attempt in range(1, MAX_ATTEMPTS + 1):
        if not pending:
            break
        args.temperature = max(base_temperature, RETRY_TEMPERATURES[attempt - 1])
        round_dir = os.path.join(output_dir, f"_attempt_{attempt}")
        print(
            f"\n=== Attempt {attempt}/{MAX_ATTEMPTS} "
            f"(temperature={args.temperature}, {len(pending)} pending item(s)) ==="
        )
        artifacts, records = run_batch_subset(args, pending, round_dir)

        # Extraction is the criterion here; a variant that extracts but fails to
        # localize is handled later by the variant-level repair loop, so re-sending
        # its whole abstract would only waste model calls.
        extracted = {str(rec.get("index")) for rec in records}
        succeeded = [item for item in pending if str(item["index"]) in extracted]
        failed = [item for item in pending if str(item["index"]) not in extracted]
        # Keep only the round in which an item actually produced output; later
        # rounds never touch those items again.
        for item in succeeded:
            key = str(item["index"])
            adopted[key] = [
                rec for rec in records
                if isinstance(rec, dict) and str(rec.get("index")) == key
            ]
        print(
            f"Attempt {attempt}: {len(succeeded)} item(s) extracted at least one variant, "
            f"{len(failed)} item(s) still empty"
        )
        pending = failed
        last_records = records

        if not pending:
            if attempt == 1:
                # Every abstract succeeded on the first pass: keep its artifacts
                # untouched instead of re-standardizing anything.
                promote_attempt(round_dir, output_dir)
                print(f"=== Loop stop: all {len(items)} item(s) produced output on attempt 1 ===")
                return
            break

    # Abstracts that never produced a variant keep their last extracted records so
    # C.json still explains what the model attempted for them.
    for item in pending:
        key = str(item["index"])
        adopted[key] = [
            rec for rec in last_records
            if isinstance(rec, dict) and str(rec.get("index")) == key
        ]

    combined = []
    for item in sorted(items, key=lambda it: order.get(str(it["index"]), len(items))):
        combined.extend(adopted.get(str(item["index"]), []))
    for var_index, record in enumerate(combined, start=1):
        record["var_index"] = var_index

    timestamp = datetime.now().strftime("%Y%m%d_%H%M%S")
    final_a = os.path.join(output_dir, f"batch_results_{timestamp}.json")
    final_b = os.path.join(output_dir, f"batch_results_{timestamp}.csv")
    with open(final_a, "w", encoding="utf-8") as f:
        json.dump(combined, f, ensure_ascii=False, indent=2)
    print(f"A.json saved: {final_a}")

    print("Running VarResolver standardization tool ...")
    code = run_standardizer(final_a, final_b, args.max_workers)
    if code != 0:
        print(f"Warning: standardization tool exited with code {code}")
    else:
        print(f"B.csv saved: {final_b}")
        print(f"C.json saved: {final_b.replace('.csv', '_merged.json')}")

    print(
        f"=== Loop finished after {attempt}/{MAX_ATTEMPTS} attempt(s): "
        f"{len(items) - len(pending)}/{len(items)} item(s) extracted at least one variant ==="
    )


def run_with_retry(args):
    """Run the pipeline until a variant is extracted, at most MAX_ATTEMPTS times."""
    output_dir = os.path.abspath(args.output)
    os.makedirs(output_dir, exist_ok=True)
    base_temperature = args.temperature
    history = []

    for attempt in range(1, MAX_ATTEMPTS + 1):
        # Each retry raises temperature so the LLM does not repeat the same
        # empty extraction under near-deterministic sampling.
        args.temperature = max(base_temperature, RETRY_TEMPERATURES[attempt - 1])
        attempt_dir = os.path.join(output_dir, f"_attempt_{attempt}")
        os.makedirs(attempt_dir, exist_ok=True)
        print(f"\n=== Attempt {attempt}/{MAX_ATTEMPTS} (temperature={args.temperature}) ===")

        # Extraction is the retry criterion; localization failures are handled by
        # the variant-level repair loop in ``repair_missing_variants``.
        result = single_mode(args, attempt_dir)
        a_path = pick_a_json(result.get("files", []))
        extracted = len(load_json_records(a_path)) if a_path else 0
        history.append((attempt, attempt_dir, extracted))
        print(f"Attempt {attempt}: {extracted} variant(s) extracted")

        if extracted > 0:
            promote_attempt(attempt_dir, output_dir)
            print(f"=== Loop stop: adopted attempt {attempt}, results in {output_dir} ===")
            return

    # Nothing extracted after MAX_ATTEMPTS: still expose the last attempt as
    # the frontend's result, alongside the per-attempt folders for inspection.
    promote_attempt(history[-1][1], output_dir)
    print(f"=== Loop exhausted after {MAX_ATTEMPTS} attempts: no variant extracted ===")


# ──────────────────── Main Entry ────────────────────


def main():
    parser = argparse.ArgumentParser(
        description="Unified VarResolver Launcher"
    )
    parser.add_argument(
        "--model",
        required=True,
        choices=["ChatGPT", "DeepSeek", "Gemini"],
        help="LLM model to use",
    )
    parser.add_argument(
        "--mode",
        required=True,
        choices=["batch", "single"],
        help="batch: process a JSON input file; single: process a single text input",
    )
    parser.add_argument(
        "--input",
        required=True,
        help="batch mode: path to input JSON file; single mode: text content to process",
    )
    parser.add_argument(
        "--output",
        required=True,
        help="Output directory for JSON files (standardization merged into JSON)",
    )
    parser.add_argument(
        "--api_key",
        default=None,
        help="API Key (optional; reads environment variable by default)",
    )
    parser.add_argument(
        "--base_url",
        default=None,
        help="Custom API base URL (only effective for ChatGPT / DeepSeek)",
    )
    parser.add_argument(
        "--max_workers",
        type=int,
        default=24,
        help="Batch mode concurrency (default: 24)",
    )
    parser.add_argument(
        "--request_interval",
        type=float,
        default=3.0,
        help="Seconds between launching concurrent LLM requests (default: 3; 0 = fire all at once)",
    )
    parser.add_argument(
        "--deepseek_model",
        default=MODEL_CONFIG["DeepSeek"]["model"],
        help="DeepSeek model id (default: deepseek-v4-flash; used by both single and batch)",
    )
    parser.add_argument(
        "--temperature",
        type=float,
        default=0.01,
        help="Sampling temperature (default: 0.01)",
    )
    parser.add_argument(
        "--max_tokens",
        type=int,
        default=10000,
        help="Maximum output tokens (default: 10000)",
    )
    thinking_group = parser.add_mutually_exclusive_group()
    thinking_group.add_argument(
        "--thinking",
        dest="thinking",
        action="store_true",
        default=True,
        help="Enable DeepSeek thinking/reasoning mode (default)",
    )
    thinking_group.add_argument(
        "--no-thinking",
        dest="thinking",
        action="store_false",
        help="Disable DeepSeek thinking mode",
    )
    parser.add_argument(
        "--reasoning_effort",
        choices=["low", "medium", "high"],
        default=None,
        help="Optional reasoning level (low/medium/high); omitted by default for API compatibility",
    )

    args = parser.parse_args()

    # Unbuffered lines keep progress messages visible when stdout is piped
    # (IDE terminals, log files) instead of a real TTY.
    try:
        sys.stdout.reconfigure(line_buffering=True)
    except (AttributeError, ValueError):
        pass

    if args.mode == "batch":
        # Batch retries per abstract, so a failing item never re-sends the rest.
        run_batch_item_retry(args)
        items = load_batch_items(resolve_input_path(args.input))
        texts_by_index = {str(item["index"]): item["text"] for item in items}
        pmids_by_index = {str(item["index"]): (extract_pmid(item) or str(item["index"])) for item in items}
    else:
        run_with_retry(args)
        texts_by_index = {"1": args.input}
        pmids_by_index = {}

    # Variants that extracted but produced no genomic coordinate are repaired
    # one by one, so a localization failure never re-sends its whole abstract.
    repair_missing_variants(args, texts_by_index, pmids_by_index)


if __name__ == "__main__":
    main()
