"""Panel screen + gene coordinates + per-gene variant listing.

Commands:
  python extras.py build-genes      one-time: download gene coordinates (GRCh38) from Ensembl
  python extras.py build-panel      run the gene panel screen (a few minutes), saves panel_results.json
  python extras.py gene BRCA1       show coordinates for a gene
  python extras.py variants BRCA1   list variants you carry in a gene
  python extras.py panel            print the saved panel summary
"""
import os, sys, json, time, sqlite3, urllib.request, urllib.parse
from cyvcf2 import VCF
from check_gene import check_gene, find_vcf
from annot import get_vcf, _fmt, NON_ALLELES, MIN_DP, MIN_GQ

GENES_DB = "genes.db"
PANEL_CACHE = "panel_results.json"

# Based on the ACMG secondary findings list (genes with actionable, medically important variants).
# The official list is updated periodically: check it and edit this list as needed.
PANEL = """ACTA2 ACTC1 ACVRL1 APC APOB ATP7B BAG3 BMPR1A BRCA1 BRCA2 BTD CACNA1S CASQ2 COL3A1 DES DSC2
DSG2 DSP ENG FBN1 FLNC GAA GLA HFE HNF1A KCNH2 KCNQ1 LDLR LMNA MAX MEN1 MLH1 MSH2 MSH6 MUTYH MYBPC3
MYH11 MYH7 MYL2 MYL3 NF2 OTC PCSK9 PKP2 PMS2 PRKAG2 PTEN RB1 RBM20 RET RYR1 RYR2 SCN5A SDHAF2 SDHB
SDHC SDHD SMAD3 SMAD4 STK11 TGFBR1 TGFBR2 TMEM43 TNNI3 TNNT2 TP53 TPM1 TSC1 TSC2 TTN TTR VHL WT1""".split()

BIOMART = "https://www.ensembl.org/biomart/martservice"
BIOMART_XML = (
    '<?xml version="1.0" encoding="UTF-8"?><!DOCTYPE Query>'
    '<Query virtualSchemaName="default" formatter="TSV" header="1" uniqueRows="1" count="" datasetConfigVersion="0.6">'
    '<Dataset name="hsapiens_gene_ensembl" interface="default">'
    '<Filter name="biotype" value="protein_coding"/>'
    '<Attribute name="external_gene_name"/><Attribute name="chromosome_name"/>'
    '<Attribute name="start_position"/><Attribute name="end_position"/><Attribute name="strand"/>'
    '</Dataset></Query>')
CHROMS = {str(i) for i in range(1, 23)} | {"X", "Y", "MT"}


# ---------------- gene coordinates ----------------
def build_genes():
    print("Downloading gene coordinates from Ensembl BioMart (GRCh38)...")
    url = BIOMART + "?query=" + urllib.parse.quote(BIOMART_XML)
    import subprocess
    p = subprocess.run(["curl", "-sL", "--max-time", "600", url], capture_output=True)
    text = p.stdout.decode("utf-8", "replace")
    lines = text.strip().splitlines()
    if not lines or lines[0].startswith("Query ERROR") or "\t" not in lines[0]:
        raise SystemExit("BioMart did not return a table. First 300 chars:\n" + text[:300])
    con = sqlite3.connect(GENES_DB)
    con.execute("DROP TABLE IF EXISTS genes")
    con.execute("CREATE TABLE genes (symbol TEXT PRIMARY KEY, chrom TEXT, start INTEGER, end INTEGER, strand INTEGER)")
    n = 0
    for ln in lines[1:]:
        p = ln.split("\t")
        if len(p) < 5 or not p[0] or p[1] not in CHROMS:
            continue
        try:
            con.execute("INSERT OR IGNORE INTO genes VALUES (?,?,?,?,?)",
                        (p[0].upper(), p[1], int(p[2]), int(p[3]), int(p[4])))
            n += 1
        except ValueError:
            continue
    con.commit()
    print("Genes loaded:", n)


def gene_info(gene):
    gene = gene.upper().strip()
    if not os.path.exists(GENES_DB):
        return {"error": "genes.db not built. Run: python extras.py build-genes"}
    row = sqlite3.connect(GENES_DB).execute(
        "SELECT chrom,start,end,strand FROM genes WHERE symbol=?", (gene,)).fetchone()
    if not row:
        return {"error": f"Gene symbol '{gene}' not found (protein-coding genes only). Check the symbol."}
    return {"gene": gene, "chrom": row[0], "start": row[1], "end": row[2],
            "length_bp": row[2] - row[1] + 1, "strand": "+" if row[3] == 1 else "-",
            "region": f"{row[0]}:{row[1]}-{row[2]}", "build": "GRCh38"}


def gene_variants(gene, vcf_path, show=40):
    info = gene_info(gene)
    if "error" in info:
        return info
    if info["length_bp"] > 3_000_000:
        return {"error": "Gene region too large"}
    cv = sqlite3.connect("clinvar.db") if os.path.exists("clinvar.db") else None
    vcf = get_vcf(vcf_path)
    rows, sig_counts, total = [], {}, 0
    for v in vcf(info["region"]):
        gt = list(v.genotypes[0][:-1])
        if -1 in gt:
            continue
        for a in sorted({x for x in gt if x > 0}):
            alt = v.ALT[a - 1] if a - 1 < len(v.ALT) else None
            if alt is None or alt in NON_ALLELES:
                continue
            total += 1
            zyg = "hemizygous" if len(gt) == 1 else ("homozygous" if all(x == a for x in gt) else "heterozygous")
            gq, dp = _fmt(v, "GQ"), _fmt(v, "DP")
            rec = {"pos": v.POS, "ref": v.REF if len(v.REF) <= 20 else v.REF[:20] + "...",
                   "alt": alt if len(alt) <= 20 else alt[:20] + "...", "zygosity": zyg, "gq": gq, "dp": dp,
                   "low_quality": (gq or 0) < MIN_GQ or (dp or 0) < MIN_DP or bool(v.FILTER and v.FILTER != "PASS")}
            if cv:
                c = cv.execute("SELECT significance,stars,disease FROM clinvar WHERE chrom=? AND pos=? AND ref=? AND alt=?",
                               (info["chrom"], v.POS, v.REF, alt)).fetchone()
                if c:
                    rec["clinvar"] = {"significance": c[0], "stars": c[1], "condition": c[2]}
                    sig_counts[c[0]] = sig_counts.get(c[0], 0) + 1
            rows.append(rec)

    def rank(r):
        s = (r.get("clinvar") or {}).get("significance", "")
        if "athogenic" in s and "onflicting" not in s:
            return 0
        return 1 if s else 2
    rows.sort(key=rank)
    return {**info, "variants_you_carry_in_gene": total,
            "with_clinvar_record": sum(sig_counts.values()), "clinvar_significance_counts": sig_counts,
            "shown": min(show, len(rows)), "variants": rows[:show],
            "note": "Most variants in a gene are harmless and many are in non-coding regions. A variant with no ClinVar record has NOT been assessed: it is neither known-harmless nor known-harmful. Pathogenic/likely pathogenic ClinVar entries are listed first."}


# ---------------- panel screen ----------------
def build_panel(vcf_path=None):
    vcf_path = vcf_path or find_vcf()
    results, t0 = {}, time.time()
    for i, gene in enumerate(PANEL, 1):
        print(f"[{i}/{len(PANEL)}] {gene}", flush=True)
        try:
            r = check_gene(gene, False, vcf_path)
        except Exception as e:
            results[gene] = {"error": str(e)}
            continue
        if "error" in r:
            results[gene] = {"error": r["error"]}
            continue
        c = r["counts"]
        n = r["clinvar_variants_checked"]
        tested = c.get("reference", 0) + c.get("carried", 0)
        results[gene] = {"clinvar_variants_checked": n, "counts": c,
                         "pct_confidently_tested": round(100 * tested / n) if n else None,
                         "carried": r["carried"], "needs_review_count": len(r["needs_review"])}
    out = {"generated": time.strftime("%Y-%m-%d %H:%M"), "genes": results}
    json.dump(out, open(PANEL_CACHE, "w"), default=str)
    print(f"Done in {int(time.time() - t0)}s. Saved {PANEL_CACHE}")


def panel_screen():
    if not os.path.exists(PANEL_CACHE):
        return {"error": "Panel not built yet. Run: python extras.py build-panel"}
    d = json.load(open(PANEL_CACHE))
    genes = d["genes"]
    carried = {g: v["carried"] for g, v in genes.items() if v.get("carried")}
    low_cov = {g: v["pct_confidently_tested"] for g, v in genes.items()
               if v.get("pct_confidently_tested") is not None and v["pct_confidently_tested"] < 80}
    review = {g: v["needs_review_count"] for g, v in genes.items() if v.get("needs_review_count")}
    errors = [g for g, v in genes.items() if "error" in v]
    return {"generated": d["generated"], "genes_in_panel": len(genes),
            "genes_with_pathogenic_or_likely_pathogenic_variant_carried": carried,
            "genes_needing_manual_review": review,
            "genes_with_low_testing_coverage_pct": low_cov,
            "genes_not_evaluated": errors,
            "note": "Covers only variants already in ClinVar as pathogenic/likely pathogenic, in an ACMG-style gene list. It cannot find novel variants, copy number or structural variants. An empty result is not an all-clear and is not a clinical test."}


# ---------------- tool definitions for the chatbot ----------------
EXTRA_NAMES = {"panel_screen", "gene_info", "gene_variants"}
EXTRA_TOOLS = [
    {"type": "function", "function": {
        "name": "panel_screen",
        "description": "Get the precomputed screening summary of ~80 medically actionable genes (ACMG-style list): which have a known pathogenic variant carried, and how well each gene was covered. Use for broad questions like 'what should I worry about' or 'any serious findings'.",
        "parameters": {"type": "object", "properties": {}}}},
    {"type": "function", "function": {
        "name": "gene_info",
        "description": "Get the GRCh38 coordinates of a gene by symbol.",
        "parameters": {"type": "object", "properties": {"gene": {"type": "string"}}, "required": ["gene"]}}},
    {"type": "function", "function": {
        "name": "gene_variants",
        "description": "List the variants the user carries inside a gene, with ClinVar annotation where one exists. Pathogenic ones are listed first. Use for 'what variants do I have in GENE'.",
        "parameters": {"type": "object", "properties": {"gene": {"type": "string"}}, "required": ["gene"]}}},
]


def run_extra_tool(name, args, vcf_path):
    try:
        if name == "panel_screen":
            return panel_screen()
        if name == "gene_info":
            return gene_info(args["gene"])
        if name == "gene_variants":
            return gene_variants(args["gene"], vcf_path)
        return {"error": f"Unknown tool {name}"}
    except Exception as e:
        return {"error": str(e)}


if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else ""
    if cmd == "build-genes":
        build_genes()
    elif cmd == "build-panel":
        build_panel()
    elif cmd == "gene" and len(sys.argv) > 2:
        print(json.dumps(gene_info(sys.argv[2]), indent=2))
    elif cmd == "variants" and len(sys.argv) > 2:
        print(json.dumps(gene_variants(sys.argv[2], find_vcf()), indent=2, default=str))
    elif cmd == "panel":
        print(json.dumps(panel_screen(), indent=2, default=str))
    else:
        raise SystemExit(__doc__)
