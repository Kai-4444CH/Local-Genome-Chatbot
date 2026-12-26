import re, time, sqlite3
import pandas as pd
from annot import DB, ensure_tables, ensembl_lookup, store_mappings

con = sqlite3.connect(DB)
ensure_tables(con)
con.execute("DELETE FROM gwas")
con.execute("DELETE FROM pgx")


def pick(df, names, label, required=True):
    for n in names:
        if n in df.columns:
            return n
    if required:
        raise SystemExit(f"Could not find a '{label}' column. Tried {names}.\nColumns found: {list(df.columns)}")
    return None


# ---- ClinPGx ----
ann = pd.read_csv("clinpgx/clinical_annotations.tsv", sep="\t", dtype=str).fillna("")
al = pd.read_csv("clinpgx/clinical_ann_alleles.tsv", sep="\t", dtype=str).fillna("")
c_id = pick(ann, ["Clinical Annotation ID"], "annotation id")
c_var = pick(ann, ["Variant/Haplotypes"], "variant")
c_gene = pick(ann, ["Gene"], "gene")
c_lvl = pick(ann, ["Level of Evidence"], "evidence level")
c_cat = pick(ann, ["Phenotype Category"], "category")
c_drug = pick(ann, ["Drug(s)"], "drugs")
c_phen = pick(ann, ["Phenotype(s)"], "phenotypes")
a_id = pick(al, ["Clinical Annotation ID"], "allele table id")
a_gt = pick(al, ["Genotype/Allele"], "genotype")
a_txt = pick(al, ["Annotation Text"], "annotation text")
a_fn = pick(al, ["Allele Function"], "allele function", required=False)

ann = ann[ann[c_lvl].isin(["1A", "1B", "2A", "2B", "3"])]
ann = ann[ann[c_var].str.fullmatch(r"rs\d+")]
m = ann.merge(al, left_on=c_id, right_on=a_id)
pgx_rows = []
for r in m.to_dict("records"):
    g = r[a_gt].replace("/", "").strip().upper()
    if not re.fullmatch(r"[ACGT]{1,2}", g):
        continue
    pgx_rows.append((r[c_id], r[c_var].lower(), r[c_gene], r[c_lvl], r[c_cat], r[c_drug],
                     r[c_phen], g, r[a_txt], r[a_fn] if a_fn else ""))
con.executemany("INSERT INTO pgx VALUES (?,?,?,?,?,?,?,?,?,?)", pgx_rows)
print("Drug annotations loaded:", len(pgx_rows))

# ---- GWAS Catalog (genome-wide significant, single-SNP, known risk allele) ----
gw = pd.read_csv("gwas.tsv", sep="\t", dtype=str, low_memory=False).fillna("")
g_snp = pick(gw, ["SNPS"], "SNP")
g_risk = pick(gw, ["STRONGEST SNP-RISK ALLELE"], "risk allele")
g_trait = pick(gw, ["DISEASE/TRAIT"], "trait")
g_map = pick(gw, ["MAPPED_TRAIT"], "mapped trait", required=False)
g_p = pick(gw, ["P-VALUE"], "p-value")
g_eff = pick(gw, ["OR or BETA"], "effect", required=False)
g_pmid = pick(gw, ["PUBMEDID"], "pubmed id", required=False)
g_gene = pick(gw, ["MAPPED_GENE"], "gene", required=False)
g_freq = pick(gw, ["RISK ALLELE FREQUENCY"], "frequency", required=False)


def get(r, c):
    return r[c] if c else ""


gw_rows = []
for r in gw.to_dict("records"):
    snp = r[g_snp].strip().lower()
    mm = re.fullmatch(r"(rs\d+)-([ACGT])", r[g_risk].strip(), flags=re.I)
    if not re.fullmatch(r"rs\d+", snp) or not mm or mm.group(1).lower() != snp:
        continue
    try:
        p = float(r[g_p])
    except ValueError:
        continue
    if p > 5e-8:
        continue
    gw_rows.append((snp, mm.group(2).upper(), r[g_trait], get(r, g_map) or r[g_trait], p,
                    get(r, g_eff), get(r, g_pmid), get(r, g_gene), get(r, g_freq)))
con.executemany("INSERT INTO gwas VALUES (?,?,?,?,?,?,?,?,?)", gw_rows)
con.execute("CREATE INDEX IF NOT EXISTS i_g ON gwas(rsid)")
con.execute("CREATE INDEX IF NOT EXISTS i_p ON pgx(rsid)")
con.commit()
print("GWAS associations loaded:", len(gw_rows))


def resolve(rsids, label):
    done = {x[0] for x in con.execute("SELECT rsid FROM rsid_pos")}
    todo = sorted(set(rsids) - done)
    print(f"Resolving {len(todo)} {label} rsIDs to GRCh38 positions (only rsIDs are sent)...")
    for i in range(0, len(todo), 50):
        batch = todo[i:i + 50]
        data = ensembl_lookup(batch)
        if data is None:
            print("  batch failed, will retry on next run")
            continue
        store_mappings(con, batch, data)
        con.commit()
        print(f"  {min(i + 50, len(todo))}/{len(todo)}")
        time.sleep(0.15)


resolve({r[1] for r in pgx_rows}, "drug")
print("Drug data ready. You can press Ctrl+C now if you want to skip the slower trait step.")
resolve({r[0] for r in gw_rows}, "trait")
print("Done.")
