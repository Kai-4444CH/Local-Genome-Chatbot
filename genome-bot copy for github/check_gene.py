import sys, re, glob, sqlite3
from cyvcf2 import VCF

DB = "clinvar.db"
NON_ALLELES = {"<*>", "*", "<NON_REF>", "."}
MIN_DP, MIN_GQ = 10, 20          # thresholds for "confident" calls
ACGT = re.compile(r"^[ACGT]+$")


def find_vcf():
    files = [f for f in glob.glob("*.vcf.gz") if "clinvar" not in f.lower()]
    if len(files) != 1:
        raise SystemExit(f"Expected exactly one genome .vcf.gz here, found: {files}")
    return files[0]


def val(v, key):
    try:
        a = v.format(key)
    except Exception:
        return None
    if a is None:
        return None
    x = int(a[0][0])
    return x if x >= 0 else None


def ad_list(v):
    try:
        a = v.format("AD")
    except Exception:
        return None
    if a is None:
        return None
    return [int(x) for x in a[0] if x >= 0]


def genotype(v):
    return list(v.genotypes[0][:-1])   # drops the "phased" flag


def clinvar_variants(gene, include_vus=False):
    con = sqlite3.connect(DB)
    sig = "(significance LIKE 'Pathogenic%' OR significance LIKE 'Likely pathogenic%')"
    if include_vus:
        sig = f"({sig} OR significance LIKE 'Uncertain significance%')"
    q = f"""SELECT chrom, pos, ref, alt, significance, stars, review_status, disease
            FROM clinvar
            WHERE genes LIKE ? AND {sig}
              AND LENGTH(ref) <= 50 AND LENGTH(alt) <= 50
            ORDER BY pos"""
    rows = con.execute(q, (f"%|{gene}|%",)).fetchall()
    return [r for r in rows if ACGT.match(r[2]) and ACGT.match(r[3])]


def evaluate(vcf, chrom, pos, ref, alt):
    end = pos + len(ref) - 1
    block, found, ambiguous = None, None, False
    try:
        records = list(vcf(f"{chrom}:{pos}-{end}"))
    except Exception:
        return {"status": "error"}

    for v in records:
        real = [a for a in v.ALT if a not in NON_ALLELES]
        vend = v.INFO.get("END") or (v.POS + len(v.REF) - 1)
        gt = genotype(v)
        if not real:                       # reference block
            if v.POS <= pos and vend >= end:
                block = v
            continue
        if v.POS == pos and v.REF == ref:
            found = v
        elif any(a > 0 for a in gt):
            ambiguous = True

    if found is not None:
        gt = genotype(found)
        q = {"gq": val(found, "GQ"), "dp": val(found, "DP"),
             "ad": ad_list(found), "filter": found.FILTER or "PASS"}
        if -1 in gt:
            return {"status": "no_call", **q}
        if alt in found.ALT and (found.ALT.index(alt) + 1) in gt:
            idx = found.ALT.index(alt) + 1
            if len(gt) == 1:
                zyg = "hemizygous"
            elif all(a == idx for a in gt):
                zyg = "homozygous"
            else:
                zyg = "heterozygous"
            low = (q["filter"] != "PASS" or (q["gq"] or 0) < MIN_GQ
                   or (q["dp"] or 0) < MIN_DP)
            return {"status": "carried", "zygosity": zyg, "low_quality": low, **q}
        if any(a > 0 for a in gt):
            return {"status": "other_variant_same_site", **q}
        low = (q["gq"] or 0) < MIN_GQ or (q["dp"] or 0) < MIN_DP
        return {"status": "reference_low_quality" if low else "reference", **q}

    if ambiguous:
        return {"status": "ambiguous"}
    if block is not None:
        q = {"gq": None, "dp": val(block, "MIN_DP")}
        low = (q["dp"] or 0) < MIN_DP
        return {"status": "reference_low_quality" if low else "reference", **q}
    return {"status": "not_covered"}


def check_gene(gene, include_vus=False, vcf_path=None):
    gene = gene.upper().strip()
    variants = clinvar_variants(gene, include_vus)
    if not variants:
        return {"gene": gene, "error": "No matching ClinVar variants. Check the gene symbol."}
    vcf = VCF(vcf_path or find_vcf())
    counts, carried, attention = {}, [], []
    for chrom, pos, ref, alt, sig, stars, rev, disease in variants:
        r = evaluate(vcf, chrom, pos, ref, alt)
        counts[r["status"]] = counts.get(r["status"], 0) + 1
        info = {"chrom": chrom, "pos": pos, "ref": ref, "alt": alt,
                "clinvar_significance": sig, "clinvar_stars": stars,
                "clinvar_review": rev, "condition": disease, **r}
        if r["status"] == "carried":
            carried.append(info)
        elif r["status"] in ("other_variant_same_site", "ambiguous"):
            attention.append(info)
    return {"gene": gene, "clinvar_variants_checked": len(variants),
            "counts": counts, "carried": carried, "needs_review": attention}


def print_report(res):
    if "error" in res:
        print(res["error"]); return
    print(f"\nGene: {res['gene']}")
    print(f"ClinVar pathogenic/likely pathogenic variants checked: {res['clinvar_variants_checked']}")
    print("Results:", res["counts"])
    if res["carried"]:
        print("\nVARIANTS YOU CARRY:")
        for c in res["carried"]:
            print(f"  {c['chrom']}:{c['pos']} {c['ref']}>{c['alt']}  {c['zygosity']}")
            print(f"    ClinVar: {c['clinvar_significance']} ({c['clinvar_stars']}/4 stars)  {c['condition']}")
            print(f"    Genotype quality GQ={c['gq']} depth={c['dp']} allele depths={c['ad']} filter={c['filter']}"
                  + ("  ** LOW QUALITY **" if c["low_quality"] else ""))
    else:
        print("\nNo matching ClinVar pathogenic variants carried.")
    if res["needs_review"]:
        print(f"\n{len(res['needs_review'])} site(s) need manual review (different variant at same position, or representation mismatch).")
    print("\nNOTE: this only checks variants already known to ClinVar. It cannot find novel variants,")
    print("copy number changes or structural variants, and it is not a clinical result.")


if __name__ == "__main__":
    if len(sys.argv) < 2:
        raise SystemExit("Usage: python check_gene.py GENE [--vus]")
    print_report(check_gene(sys.argv[1], include_vus="--vus" in sys.argv))
