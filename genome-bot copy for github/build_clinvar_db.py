import gzip, sqlite3

STARS = {
    "practice_guideline": 4,
    "reviewed_by_expert_panel": 3,
    "criteria_provided,_multiple_submitters,_no_conflicts": 2,
    "criteria_provided,_single_submitter": 1,
    "criteria_provided,_conflicting_classifications": 1,
    "criteria_provided,_conflicting_interpretations": 1,
}

con = sqlite3.connect("clinvar.db")
con.execute("DROP TABLE IF EXISTS clinvar")
con.execute("""CREATE TABLE clinvar (
    chrom TEXT, pos INTEGER, ref TEXT, alt TEXT,
    genes TEXT, significance TEXT, review_status TEXT,
    stars INTEGER, disease TEXT, allele_id TEXT)""")

rows, n = [], 0
with gzip.open("clinvar.vcf.gz", "rt") as f:
    for line in f:
        if line.startswith("#"):
            continue
        c = line.rstrip("\n").split("\t")
        info = dict(kv.split("=", 1) for kv in c[7].split(";") if "=" in kv)
        genes = "|" + "|".join(g.split(":")[0] for g in info.get("GENEINFO", "").split("|") if g) + "|"
        rev = info.get("CLNREVSTAT", "")
        rows.append((
            c[0], int(c[1]), c[3], c[4], genes,
            info.get("CLNSIG", "").replace("_", " "),
            rev.replace("_", " "),
            STARS.get(rev, 0),
            info.get("CLNDN", "").replace("_", " "),
            info.get("ALLELEID", ""),
        ))
        n += 1
        if len(rows) >= 50000:
            con.executemany("INSERT INTO clinvar VALUES (?,?,?,?,?,?,?,?,?,?)", rows)
            rows = []
if rows:
    con.executemany("INSERT INTO clinvar VALUES (?,?,?,?,?,?,?,?,?,?)", rows)

con.execute("CREATE INDEX idx_pos ON clinvar(chrom, pos)")
con.execute("CREATE INDEX idx_genes ON clinvar(genes)")
con.commit()
print("Done:", n, "ClinVar records loaded")
