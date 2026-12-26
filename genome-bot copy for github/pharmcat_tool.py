"""Chatbot tools that read PharmCAT's JSON report.

Best effort: the layout is auto-detected. If it is not recognised the tools say so
instead of reporting 'no data'.

  python pharmcat_tool.py check          is the report layout recognised? (prints names/counts only)
  python pharmcat_tool.py gene CYP2C19   show what the report says about a gene
  python pharmcat_tool.py drug clopidogrel
"""
import os, sys, json

REPORT = os.environ.get("PHARMCAT_REPORT", "pgx/sample.report.json")
SOURCES = {"CPIC", "DPWG", "FDA"}
CAVEATS = [
    "PharmCAT is a research tool, not a clinical test. Do not start, stop or change any medication based on this; discuss with a doctor or pharmacist.",
    "Positions with low depth were left out of the input, so some genes may be 'not called' or less certain. Missing is NOT the same as normal.",
    "CYP2D6 usually cannot be called reliably from a VCF (copy number and a pseudogene).",
]
MAX_CHARS = 8000


def _load():
    if not os.path.exists(REPORT):
        return None
    with open(REPORT) as f:
        return json.load(f)


def _prune(x, depth=0, maxd=4):
    if isinstance(x, dict):
        if depth >= maxd:
            return "..."
        return {k: _prune(v, depth + 1, maxd) for k, v in list(x.items())[:40]}
    if isinstance(x, list):
        out = [_prune(i, depth + 1, maxd) for i in x[:8]]
        return out + [f"... ({len(x) - 8} more)"] if len(x) > 8 else out
    if isinstance(x, str):
        return x if len(x) <= 500 else x[:500] + "..."
    return x


def _collect(d, section):
    """{name: {source: info}} for 'genes' or 'drugs', whether or not there is a CPIC/DPWG layer."""
    out = {}
    sec = d.get(section)
    if not isinstance(sec, dict):
        return out
    for k, v in sec.items():
        if k.upper() in SOURCES and isinstance(v, dict):
            for name, info in v.items():
                out.setdefault(name, {})[k] = info
        else:
            out.setdefault(k, {})["report"] = v
    return out


def _find(obj, keys, found=None, limit=6):
    found = {} if found is None else found
    if isinstance(obj, dict):
        for k, v in obj.items():
            if k in keys:
                vals = v if isinstance(v, list) else [v]
                for x in vals:
                    if isinstance(x, (str, int, float)) and not isinstance(x, bool):
                        lst = found.setdefault(k, [])
                        if x not in lst and len(lst) < limit:
                            lst.append(x)
            _find(v, keys, found, limit)
    elif isinstance(obj, list):
        for i in obj:
            _find(i, keys, found, limit)
    return found


def _cap(obj):
    s = json.dumps(obj, default=str)
    if len(s) <= MAX_CHARS:
        return obj
    return {"truncated_text": s[:MAX_CHARS], "note": "Output was long and has been cut off."}


def structure_check():
    d = _load()
    if d is None:
        return {"error": f"{REPORT} not found. Run PharmCAT first."}
    genes, drugs = _collect(d, "genes"), _collect(d, "drugs")
    return {"top_level_keys": list(d.keys())[:30], "genes_found": len(genes), "drugs_found": len(drugs),
            "layout_recognised": bool(genes)}


def _need_report():
    d = _load()
    if d is None:
        return None, {"error": f"{REPORT} not found. Run PharmCAT first."}
    return d, None


def pharmcat_summary():
    d, err = _need_report()
    if err:
        return err
    genes = _collect(d, "genes")
    if not genes:
        return {"error": "Report layout not recognised (no 'genes' section found).", "top_level_keys": list(d.keys())[:30]}
    out = {}
    for g, info in sorted(genes.items()):
        f = _find(info, {"label", "phenotypes", "phenotype", "activityScore", "diplotype"})
        out[g] = {"diplotype_labels": f.get("label", []) + f.get("diplotype", []),
                  "phenotypes": f.get("phenotypes", []) + f.get("phenotype", []),
                  "activity_score": f.get("activityScore", [])}
        if not (out[g]["diplotype_labels"] or out[g]["phenotypes"]):
            out[g]["status"] = "no call found in report (insufficient data)"
    return {"genes": out, "caveats": CAVEATS,
            "note": "Condensed automatically from the report. Labels such as 'Unknown/Unknown' mean PharmCAT could not call the gene."}


def pharmcat_gene(gene):
    d, err = _need_report()
    if err:
        return err
    genes = _collect(d, "genes")
    for name, info in genes.items():
        if name.upper() == gene.upper().strip():
            return {"gene": name, "report": _cap(_prune(info, 0, 4)), "caveats": CAVEATS}
    return {"error": f"Gene '{gene}' not in the PharmCAT report.", "genes_in_report": sorted(genes)[:80]}


def pharmcat_drug(drug):
    d, err = _need_report()
    if err:
        return err
    drugs = _collect(d, "drugs")
    q = drug.lower().strip()
    hits = {n: i for n, i in drugs.items() if q in n.lower()}
    if not hits:
        return {"error": f"No drug matching '{drug}' in the PharmCAT report.", "drugs_in_report": sorted(drugs)[:100]}
    res = {n: _prune(i, 0, 7) for n, i in list(hits.items())[:3]}
    return {"matches": _cap(res), "caveats": CAVEATS}


PGX_NAMES = {"pharmcat_summary", "pharmcat_gene", "pharmcat_drug"}
PGX_TOOLS = [
    {"type": "function", "function": {
        "name": "pharmcat_summary",
        "description": "Condensed PharmCAT star-allele results for all pharmacogenes (diplotype, phenotype, activity score) from the user's genome. Use for 'what are my drug metabolism genes'.",
        "parameters": {"type": "object", "properties": {}}}},
    {"type": "function", "function": {
        "name": "pharmcat_gene",
        "description": "PharmCAT result for one pharmacogene (e.g. CYP2C19, SLCO1B1, DPYD, TPMT).",
        "parameters": {"type": "object", "properties": {"gene": {"type": "string"}}, "required": ["gene"]}}},
    {"type": "function", "function": {
        "name": "pharmcat_drug",
        "description": "PharmCAT drug guidance (CPIC/DPWG) for one drug name (e.g. clopidogrel, codeine, simvastatin) based on the user's genotype.",
        "parameters": {"type": "object", "properties": {"drug": {"type": "string"}}, "required": ["drug"]}}},
]


def run_pgx_tool(name, args):
    try:
        if name == "pharmcat_summary":
            return pharmcat_summary()
        if name == "pharmcat_gene":
            return pharmcat_gene(args["gene"])
        if name == "pharmcat_drug":
            return pharmcat_drug(args["drug"])
        return {"error": f"Unknown tool {name}"}
    except Exception as e:
        return {"error": str(e)}


if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else ""
    if cmd == "check":
        print(json.dumps(structure_check(), indent=2))
    elif cmd == "gene" and len(sys.argv) > 2:
        print(json.dumps(pharmcat_gene(sys.argv[2]), indent=2, default=str))
    elif cmd == "drug" and len(sys.argv) > 2:
        print(json.dumps(pharmcat_drug(sys.argv[2]), indent=2, default=str))
    elif cmd == "summary":
        print(json.dumps(pharmcat_summary(), indent=2, default=str))
    else:
        raise SystemExit(__doc__)
