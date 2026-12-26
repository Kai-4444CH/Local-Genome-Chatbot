import re, os, sys, json, time, sqlite3, urllib.request, urllib.error
from collections import Counter
from cyvcf2 import VCF

DB = "annot.db"
CHROMS = {str(i) for i in range(1, 23)} | {"X", "Y", "MT"}
NON_ALLELES = {"<*>", "*", "<NON_REF>", "."}
MIN_DP, MIN_GQ = 10, 20
COMP = str.maketrans("ACGT", "TGCA")

LEVELS = {
    "1A": "strongest: backed by a clinical dosing guideline or used in routine care",
    "1B": "strong: replicated in multiple studies with significant results",
    "2A": "moderate: moderate evidence in a very important pharmacogene",
    "2B": "moderate: moderate evidence",
    "3": "weak: single study or not replicated",
}


def parse_freq(x):
    m = re.search(r"\d*\.?\d+(?:[eE]-?\d+)?", str(x or ""))
    try:
        f = float(m.group()) if m else None
    except ValueError:
        return None
    return f if f is not None and 0 < f < 1 else None


def pop_context(freq, copies):
    """Population frequency of the risk allele and how common the user's copy count is (Hardy-Weinberg estimate)."""
    f = parse_freq(freq)
    if f is None:
        return {"risk_allele_frequency": None, "frequency_note": "Frequency not reported for this study."}
    share = {0: (1 - f) ** 2, 1: 2 * f * (1 - f), 2: f * f}
    out = {"risk_allele_frequency": round(f, 3),
           "approx_pct_of_people_with_1_or_2_copies": round(100 * (1 - (1 - f) ** 2)),
           "frequency_note": "Estimated from the study population (often European ancestry, may differ in other ancestries)."}
    if isinstance(copies, int) and copies in share:
        out["approx_pct_of_people_with_your_copy_count"] = round(100 * share[copies])
    return out


def evidence_strength(p):
    try:
        p = float(p)
    except (TypeError, ValueError):
        return "unknown"
    if p <= 1e-30:
        return "very strong statistical association"
    if p <= 1e-15:
        return "strong statistical association"
    return "moderate (passes the genome-wide threshold of 5e-8)"


def call_confidence(g):
    """How much to trust the genotype call itself, from depth and genotype quality."""
    if g.get("status") != "called":
        return {"level": "no genotype call", "reason": g.get("status")}
    gq, dp = g.get("gq"), g.get("dp")
    if g.get("low_quality"):
        level = "low"
    elif (dp or 0) >= 20 and (g.get("from_reference_block") or (gq or 0) >= 40):
        level = "high"
    else:
        level = "moderate"
    out = {"level": level, "genotype_quality_gq": gq, "read_depth": dp}
    if gq is not None:
        out["approx_chance_call_is_wrong"] = f"{10 ** (-min(gq, 99) / 10):.1e} (model-based estimate)"
    return out
_vcfs = {}


def get_vcf(path):
    if path not in _vcfs:
        _vcfs[path] = VCF(path)
    return _vcfs[path]


def ensure_tables(con):
    con.execute("CREATE TABLE IF NOT EXISTS rsid_pos (rsid TEXT PRIMARY KEY, chrom TEXT, pos INTEGER, ref TEXT, alleles TEXT, status TEXT)")
    con.execute("CREATE TABLE IF NOT EXISTS gwas (rsid TEXT, risk TEXT, trait TEXT, mapped TEXT, p REAL, effect TEXT, pmid TEXT, gene TEXT, freq TEXT)")
    con.execute("CREATE TABLE IF NOT EXISTS pgx (ann_id TEXT, rsid TEXT, gene TEXT, level TEXT, category TEXT, drugs TEXT, phenotype TEXT, genotype TEXT, text TEXT, func TEXT)")


# ---------- Ensembl rsID -> GRCh38 position (only rsIDs are sent) ----------
def ensembl_lookup(rsids):
    body = json.dumps({"ids": rsids}).encode()
    req = urllib.request.Request(
        "https://rest.ensembl.org/variation/homo_sapiens", data=body,
        headers={"Content-Type": "application/json", "Accept": "application/json"})
    for _ in range(5):
        try:
            with urllib.request.urlopen(req, timeout=60) as r:
                return json.load(r)
        except urllib.error.HTTPError as e:
            if e.code == 429:
                time.sleep(float(e.headers.get("Retry-After", 2)) + 1)
                continue
            if e.code == 400:
                return {}
            time.sleep(3)
        except Exception:
            time.sleep(3)
    return None


def store_mappings(con, rsids, data):
    for rs in rsids:
        row = (rs, None, None, None, None, "unmapped")
        e = data.get(rs)
        if e:
            for m in e.get("mappings", []):
                if m.get("assembly_name") == "GRCh38" and str(m.get("seq_region_name")) in CHROMS:
                    al = m["allele_string"].split("/")
                    ok = len(al) >= 2 and all(re.fullmatch(r"[ACGT]", a) for a in al)
                    row = (rs, str(m["seq_region_name"]), int(m["start"]),
                           al[0] if ok else None, m["allele_string"], "ok" if ok else "non_snv")
                    break
        con.execute("INSERT OR REPLACE INTO rsid_pos VALUES (?,?,?,?,?,?)", row)


def get_position(con, rsid):
    q = "SELECT chrom,pos,ref,alleles,status FROM rsid_pos WHERE rsid=?"
    row, online = con.execute(q, (rsid,)).fetchone(), False
    if row is None:
        data = ensembl_lookup([rsid])
        if data is None:
            return None, False
        store_mappings(con, [rsid], data)
        con.commit()
        row, online = con.execute(q, (rsid,)).fetchone(), True
    return row, online


# ---------- genotype from the gVCF ----------
def _fmt(v, key):
    try:
        a = v.format(key)
    except Exception:
        return None
    if a is None:
        return None
    x = int(a[0][0])
    return x if x >= 0 else None


def genotype_at(vcf, chrom, pos, ref):
    try:
        recs = list(vcf(f"{chrom}:{pos}-{pos}"))
    except Exception:
        return {"status": "error"}
    block = None
    for v in recs:
        real = [a for a in v.ALT if a not in NON_ALLELES]
        vend = v.INFO.get("END") or (v.POS + len(v.REF) - 1)
        if not (v.POS <= pos <= vend):
            continue
        gt = list(v.genotypes[0][:-1])
        if real:
            if v.POS != pos or len(v.REF) != 1:
                return {"status": "complex", "note": "overlapping indel or multi-base variant"}
            if -1 in gt:
                return {"status": "no_call"}
            alleles = [v.REF] + list(v.ALT)
            try:
                bases = [alleles[i] for i in gt]
            except IndexError:
                return {"status": "complex"}
            if any(len(b) != 1 or b in NON_ALLELES for b in bases):
                return {"status": "complex"}
            gq, dp = _fmt(v, "GQ"), _fmt(v, "DP")
            return {"status": "called", "genotype": "".join(sorted(bases)), "gq": gq, "dp": dp,
                    "low_quality": (gq or 0) < MIN_GQ or (dp or 0) < MIN_DP or bool(v.FILTER and v.FILTER != "PASS")}
        block = v
    if block is not None:
        gt = list(block.genotypes[0][:-1])
        if -1 in gt:
            return {"status": "no_call"}
        dp = _fmt(block, "MIN_DP")
        return {"status": "called", "genotype": ref * len(gt), "gq": None, "dp": dp, "from_reference_block": True,
                "low_quality": (dp or 0) < MIN_DP}
    return {"status": "not_covered"}


def user_genotype(vcf_path, row):
    chrom, pos, ref, alleles, status = row
    if status != "ok":
        return {"status": status}
    g = genotype_at(get_vcf(vcf_path), chrom, pos, ref)
    g["palindromic"] = set(alleles.split("/")) in ({"A", "T"}, {"C", "G"})
    return g


def orient(target, alleles_str):
    """Put an annotation's alleles on the same strand as the genome; None if impossible."""
    al = set(alleles_str.split("/"))
    if al in ({"A", "T"}, {"C", "G"}):
        return None                       # strand cannot be determined
    if set(target) <= al:
        return target
    c = target.translate(COMP)
    return c if set(c) <= al else None


def gt_matches(gt, target):
    return sorted(target) == sorted(gt) if len(target) == 2 else target in gt


# ---------- tools ----------
def _db():
    if not os.path.exists(DB):
        raise RuntimeError("annot.db not built yet. Run: python build_annot_db.py")
    con = sqlite3.connect(DB)
    ensure_tables(con)
    return con


def lookup_rsid(rsid, vcf_path):
    rsid = rsid.strip().lower()
    if not re.fullmatch(r"rs\d+", rsid):
        return {"error": "Expected an rsID like rs4680"}
    con = _db()
    row, online = get_position(con, rsid)
    if row is None:
        return {"error": "Could not resolve this rsID (no internet or unknown ID)."}
    if row[4] != "ok":
        return {"rsid": rsid, "status": row[4], "note": "Unmapped on GRCh38, or not a simple single-letter variant."}
    chrom, pos, ref, alleles, _ = row
    g = user_genotype(vcf_path, row)
    out = {"rsid": rsid, "grch38": f"{chrom}:{pos}", "alleles_at_site": alleles,
           "your_genotype": g, "position_looked_up_online": online}
    out["genotype_call_confidence"] = call_confidence(g)
    try:
        cv = sqlite3.connect("clinvar.db").execute(
            "SELECT ref,alt,genes,significance,stars,disease FROM clinvar WHERE chrom=? AND pos=? LIMIT 5",
            (chrom, pos)).fetchall()
        out["clinvar_at_this_position"] = [
            {"ref": a, "alt": b, "genes": c, "significance": d, "stars": e, "condition": f} for a, b, c, d, e, f in cv]
    except Exception:
        pass
    if g.get("status") == "called":
        gw = []
        for risk, trait, p, eff, pmid, freq in con.execute(
                "SELECT risk,trait,p,effect,pmid,freq FROM gwas WHERE rsid=? ORDER BY p LIMIT 8", (rsid,)):
            r = orient(risk, alleles)
            copies = g["genotype"].count(r) if r else None
            gw.append({"trait": trait, "p_value": p, "evidence_strength": evidence_strength(p),
                       "effect": eff, "pmid": pmid,
                       "risk_allele_copies": copies if r else "unknown (strand ambiguous)",
                       **(pop_context(freq, copies) if r else {})})
        out["gwas_associations"] = gw
        px = []
        for gene, level, drugs, pheno, target, text in con.execute(
                "SELECT gene,level,drugs,phenotype,genotype,text FROM pgx WHERE rsid=? ORDER BY level", (rsid,)):
            t = orient(target, alleles)
            if t and gt_matches(g["genotype"], t):
                px.append({"gene": gene, "evidence_level": level, "evidence_meaning": LEVELS.get(level, ""), "drugs": drugs, "phenotype": pheno, "annotation": text})
        out["drug_annotations_matching_your_genotype"] = px
    return out


def trait_associations(trait, vcf_path, max_sites=80):
    con = _db()
    like = f"%{trait.strip()}%"
    rows = con.execute("""SELECT g.rsid,g.risk,g.trait,g.p,g.effect,g.pmid,g.gene,g.freq,r.chrom,r.pos,r.ref,r.alleles
        FROM gwas g JOIN rsid_pos r ON r.rsid=g.rsid
        WHERE r.status='ok' AND (g.trait LIKE ? OR g.mapped LIKE ?) ORDER BY g.p LIMIT 3000""",
                       (like, like)).fetchall()
    if not rows:
        return {"error": f"No genome-wide-significant GWAS hits found for '{trait}'. Try a different term."}
    vcf, seen, stats, carried = get_vcf(vcf_path), set(), Counter(), []
    for rsid, risk, ttl, p, eff, pmid, gene, freq, chrom, pos, ref, alleles in rows:
        if rsid in seen:
            continue
        seen.add(rsid)
        if len(seen) > max_sites:
            break
        r = orient(risk, alleles)
        if r is None:
            stats["strand_ambiguous_or_mismatch"] += 1
            continue
        g = genotype_at(vcf, chrom, pos, ref)
        if g["status"] != "called":
            stats[g["status"]] += 1
            continue
        copies = g["genotype"].count(r)
        stats["checked"] += 1
        if copies:
            stats["carried"] += 1
            if len(carried) < 25:
                carried.append({"rsid": rsid, "gene": gene, "trait": ttl, "risk_allele": r,
                                "copies_of_risk_allele": copies, "p_value": p, "effect_size": eff,
                                "pmid": pmid, "evidence_strength": evidence_strength(p),
                                "genotype_call_confidence": call_confidence(g)["level"],
                                "low_quality": g["low_quality"], **pop_context(freq, copies)})
    return {"query": trait, "sites_examined": min(len(seen), max_sites), "counts": dict(stats),
            "carried_risk_alleles": carried,
            "certainty_notes": ["p-values show how unlikely the association is by chance, not how big the effect is or whether it applies to you.", "Most associations come from European-ancestry studies and may not transfer to other ancestries.", "Each variant has a small effect; many hits cluster in the same gene region and are not independent.", "Not a diagnosis or prediction."]}


def drug_response(query, vcf_path):
    con = _db()
    q = query.strip()
    rows = con.execute("""SELECT p.rsid,p.gene,p.level,p.drugs,p.phenotype,p.category,p.genotype,p.text,r.chrom,r.pos,r.ref,r.alleles
        FROM pgx p JOIN rsid_pos r ON r.rsid=p.rsid
        WHERE r.status='ok' AND (p.drugs LIKE ? OR p.gene=?) ORDER BY p.level""",
                       (f"%{q}%", q.upper())).fetchall()
    if not rows:
        return {"error": f"No ClinPGx annotations found for '{query}'. Try a drug name or gene symbol."}
    vcf, geno, sites, matched = get_vcf(vcf_path), {}, [], []
    for rsid, gene, level, drugs, pheno, cat, target, text, chrom, pos, ref, alleles in rows:
        if rsid not in geno:
            if len(geno) >= 40:
                continue
            geno[rsid] = genotype_at(vcf, chrom, pos, ref)
            g = geno[rsid]
            sites.append({"rsid": rsid, "gene": gene,
                          "your_genotype": g.get("genotype") if g["status"] == "called" else g["status"],
                          "low_quality": g.get("low_quality")})
        g = geno[rsid]
        if g["status"] != "called":
            continue
        t = orient(target, alleles)
        if t and gt_matches(g["genotype"], t) and len(matched) < 30:
            matched.append({"rsid": rsid, "gene": gene, "evidence_level": level, "evidence_meaning": LEVELS.get(level, ""),
                            "genotype_call_confidence": call_confidence(g)["level"], "drugs": drugs,
                            "phenotype": pheno, "category": cat, "your_genotype": g["genotype"],
                            "annotation": text, "low_quality": g["low_quality"]})
    return {"query": query, "sites_checked": sites, "matching_annotations": matched,
            "note": "Single-variant annotations only. Star-allele genes such as CYP2D6 cannot be fully determined this way. Evidence levels: 1A strongest, 3 weakest."}


ANNOT_NAMES = {"lookup_rsid", "trait_associations", "drug_response"}
ANNOT_TOOLS = [
    {"type": "function", "function": {
        "name": "lookup_rsid",
        "description": "Get the user's genotype at one rsID (e.g. rs4680) with ClinVar, GWAS trait and drug annotations.",
        "parameters": {"type": "object", "properties": {"rsid": {"type": "string"}}, "required": ["rsid"]}}},
    {"type": "function", "function": {
        "name": "trait_associations",
        "description": "Search GWAS Catalog for a trait or disease (e.g. 'caffeine', 'lactose', 'height') and report which risk alleles the user carries.",
        "parameters": {"type": "object", "properties": {"trait": {"type": "string"}}, "required": ["trait"]}}},
    {"type": "function", "function": {
        "name": "drug_response",
        "description": "Look up pharmacogenomic annotations (ClinPGx) for a drug name (e.g. clopidogrel) or gene (e.g. CYP2C19) and compare to the user's genotypes.",
        "parameters": {"type": "object", "properties": {"query": {"type": "string"}}, "required": ["query"]}}},
]


def run_annot_tool(name, args, vcf_path):
    try:
        if name == "lookup_rsid":
            return lookup_rsid(args["rsid"], vcf_path)
        if name == "trait_associations":
            return trait_associations(args["trait"], vcf_path)
        if name == "drug_response":
            return drug_response(args["query"], vcf_path)
        return {"error": f"Unknown tool {name}"}
    except Exception as e:
        return {"error": str(e)}


if __name__ == "__main__":
    from check_gene import find_vcf
    if len(sys.argv) < 3 or sys.argv[1] not in ("rsid", "trait", "drug"):
        raise SystemExit("Usage: python annot.py rsid rs4680 | trait caffeine | drug clopidogrel")
    fn = {"rsid": lookup_rsid, "trait": trait_associations, "drug": drug_response}[sys.argv[1]]
    print(json.dumps(fn(sys.argv[2], find_vcf()), indent=2, default=str))
