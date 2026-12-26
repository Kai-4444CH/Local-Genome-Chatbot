# genome-bot

A chatbot for exploring your own genome file (VCF) using ClinVar, the GWAS Catalog, ClinPGx and PharmCAT. It uses an AI model running locally through Ollama.

**This is not medical advice or a clinical test.** The AI model can make mistakes. Do not start, stop or change any medication based on its answers. Talk to a doctor or pharmacist.

## Privacy
The AI model runs on your computer. Building the database and some lookups contact Ensembl (ensembl.org). If you ask about an rsID, that ID may be sent to Ensembl.

## Requirements
- Python 3.10
- Ollama, with the model qwen2.5:7b
- Java 17 or newer (for PharmCAT)
- Note that a gVCF is needed

## Setup
    python3 -m venv .venv
    source .venv/bin/activate
    pip install -r requirements.txt
    ollama pull qwen2.5:7b

## Data (not included)
- `clinvar.vcf.gz` (GRCh38) from ClinVar
- `clinpgx/` clinical annotation files from ClinPGx
- `gwas.tsv`, the associations file from the GWAS Catalog
- `pharmcat/` containing the PharmCAT 3.5.1 jar and positions files

Put your own genome file (`.vcf.gz`) in the project folder. Never commit it.

## Run
    python build_clinvar_db.py
    python build_annot_db.py
    python make_pgx_input.py
    java -jar pharmcat/pharmcat-3.5.1-all.jar -vcf pgx/pgx_input.vcf.gz -o pgx -bf sample -reporterJson
    streamlit run app.py
