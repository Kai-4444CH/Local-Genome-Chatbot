import glob, json
import ollama
import streamlit as st
from cyvcf2 import VCF
from check_gene import check_gene as _check_gene
from annot import ANNOT_TOOLS, ANNOT_NAMES, run_annot_tool

MODEL = "qwen2.5:7b"
TRACE = []

SYSTEM = """You answer questions about the user's own genome using ONLY the output of the provided tools.
Rules:
- Never state a genetic finding that is not in tool output. If a tool has no data, say so.
- 'not_covered' means the file has no data there. It does NOT mean normal.
- 'reference' means tested and matches reference (normal) at that known variant.
- Always report certainty separately: ClinVar stars (0-4, review strength) and genotype quality (GQ, depth, allele depths). Flag low_quality.
- No tool result for a gene only covers variants already in ClinVar, not novel variants, CNVs or structural variants.
- Gene symbols must be uppercase (BRCA1, not Brca1).
- You are not a doctor. For anything clinically significant, advise confirmation in a clinical lab with a genetic counselor.
- lookup_rsid gives genotype at one variant plus any ClinVar, trait and drug annotations.
- trait_associations reports GWAS risk alleles. Carrying one is usually very common and has a small effect. It is NOT a diagnosis or prediction. Never say the user has or will get a trait or disease because of it.
- drug_response uses single-variant ClinPGx annotations (evidence level 1A strongest). Star-allele genes like CYP2D6 cannot be fully determined this way. Never advise starting, stopping or changing a medication; tell the user to discuss it with a doctor or pharmacist.
- You cannot determine ancestry. Say so if asked.
- Mention low_quality flags and strand_ambiguous or complex results when they appear.
- When reporting a trait result, always include how common it is: use risk_allele_frequency and approx_pct_of_people_with_your_copy_count if present (e.g. 'about 45% of people have two copies'). Say if frequency is not reported.
- Always report certainty in three separate parts: (1) genotype_call_confidence, how reliable the DNA reading is; (2) evidence_strength or evidence_meaning, how well-established the association is; (3) that associations are population statistics from studies that are often European-ancestry. Never merge them into a single score.
- A p-value shows statistical significance, not effect size or personal relevance. Several hits in the same gene are usually one signal, not independent evidence.
- Be clear and concise."""

TOOLS = [
    {"type": "function", "function": {
        "name": "check_gene",
        "description": "Check a gene for ClinVar pathogenic/likely pathogenic variants and compare against the user's genome. Returns counts by status plus any carried variants with quality metrics.",
        "parameters": {"type": "object", "properties": {
            "gene": {"type": "string", "description": "HGNC gene symbol, e.g. BRCA1"},
            "include_vus": {"type": "boolean", "description": "Also include variants of uncertain significance"}},
            "required": ["gene"]}}},
    {"type": "function", "function": {
        "name": "region_variants",
        "description": "List variants the user carries (non-reference) in a genomic region on GRCh38. Chromosomes are named without 'chr', e.g. '17'.",
        "parameters": {"type": "object", "properties": {
            "chrom": {"type": "string"},
            "start": {"type": "integer"},
            "end": {"type": "integer"}},
            "required": ["chrom", "start", "end"]}}},
]


def run_tool(name, args, vcf_path):
    try:
        if name in ANNOT_NAMES:
            return run_annot_tool(name, args, vcf_path)
        if name == "check_gene":
            return _check_gene(args["gene"], bool(args.get("include_vus", False)), vcf_path)
        if name == "region_variants":
            if args["end"] - args["start"] > 2_000_000:
                return {"error": "Region too large, max 2 Mb"}
            vcf = VCF(vcf_path)
            out = []
            for v in vcf(f"{args['chrom']}:{args['start']}-{args['end']}"):
                alts = [a for a in v.ALT if a not in ("<*>", "*", "<NON_REF>", ".")]
                gt = list(v.genotypes[0][:-1])
                if alts and any(a > 0 for a in gt):
                    out.append({"pos": v.POS, "ref": v.REF, "alt": v.ALT, "genotype": gt,
                                "filter": v.FILTER or "PASS",
                                "qual": v.QUAL})
                if len(out) >= 50:
                    break
            return {"variants_found": len(out), "variants": out,
                    "note": "Capped at 50. Not annotated: no ClinVar info here."}
        return {"error": f"Unknown tool {name}"}
    except Exception as e:
        return {"error": str(e)}


def chat_turn(history, vcf_path):
    TRACE.clear()
    msgs = [{"role": "system", "content": SYSTEM}] + history
    for _ in range(5):
        resp = ollama.chat(model=MODEL, messages=msgs, tools=TOOLS + ANNOT_TOOLS)
        msg = resp.message
        if not msg.tool_calls:
            return msg.content
        msgs.append(msg)
        for call in msg.tool_calls:
            result = run_tool(call.function.name, dict(call.function.arguments), vcf_path)
            TRACE.append((call.function.name, dict(call.function.arguments), result))
            msgs.append({"role": "tool", "tool_name": call.function.name,
                         "content": json.dumps(result, default=str)})
    return "Sorry, I couldn't complete that lookup."


def show_trace(tr):
    if tr:
        with st.expander("Show raw tool results"):
            for name, args, res in tr:
                st.markdown(f"**{name}** `{json.dumps(args, default=str)}`")
                st.json(json.loads(json.dumps(res, default=str)))


STARTERS = [
    ("Any serious findings?", "Run the actionable gene panel. Are there any serious findings, and how well covered were the genes?"),
    ("BRCA1 / BRCA2", "Do I have any BRCA1 or BRCA2 mutations? Include how certain the result is."),
    ("Clopidogrel", "How do I metabolize clopidogrel?"),
    ("Drug genes not called", "Which of my drug-metabolism genes could PharmCAT not call?"),
    ("Look up an rsID", "What is my genotype at rs4680, and what is known about it?"),
    ("Caffeine", "Do I carry any variants linked to caffeine? How common are they?"),
    ("Explain 'not covered'", "What does 'not covered' mean in a result, and how is it different from normal?"),
    ("What can't you tell me?", "What are the limits of what you can tell me about my genome?"),
]

LIMITS_TEXT = """**Please read**
- This is **not medical advice** and not a clinical test. It cannot diagnose anything.
- A result of "no match" means no *known* pathogenic variant was found in what was checked. It is **not an all-clear**.
- **"Not covered" or "not called" does not mean normal.** It means there was no reliable data.
- Gene checks only look at variants already classified in ClinVar. Novel variants, copy-number changes and structural variants are not covered.
- Trait results are weak population statistics. Most people carry many "risk alleles", and they do not predict what will happen to you.
- Drug results are a research tool. **Never start, stop or change a medication based on this.** Talk to a doctor or pharmacist.
- Anything medically significant should be confirmed in a clinical lab and discussed with a genetic counselor.
- The AI model is small and can make mistakes. Check important answers against the raw tool results.
- Everything runs on this computer. Your genome is not uploaded anywhere. Only rsID numbers and gene names are ever sent to Ensembl, and only when building tables or looking up an rsID not already stored."""


def show_welcome():
    st.markdown("#### What this can do")
    st.markdown(
        "Ask plain-language questions about **your own genome**. Behind the scenes it looks things up in your file and reports "
        "how certain each result is (read quality, strength of evidence and how common the variant is).\n\n"
        "- **Gene checks:** known disease-linked (ClinVar) variants in any gene, with review stars and read quality\n"
        "- **Screening panel:** about 80 medically actionable genes at once\n"
        "- **Single variants:** your genotype at any rsID, with trait and drug annotations\n"
        "- **Traits:** genome-wide association hits for things like caffeine, with how common each is\n"
        "- **Drug response:** PharmCAT star-allele results and single-variant drug annotations\n"
        "- **Explanations:** what terms like heterozygous, VUS or review stars mean")
    st.warning(LIMITS_TEXT)
    st.markdown("#### Good places to start")
    cols = st.columns(2)
    for i, (label, prompt) in enumerate(STARTERS):
        if cols[i % 2].button(label, key=f"starter_{i}", use_container_width=True):
            st.session_state["pending"] = prompt
            st.rerun()
    st.caption("Or type your own question below.")


def sidebar_status():
    import os
    items = [
        ("ClinVar database", "clinvar.db", "python build_clinvar_db.py"),
        ("Trait and drug annotations", "annot.db", "python build_annot_db.py"),
        ("Gene coordinates", "genes.db", "python extras.py build-genes"),
        ("Gene panel results", "panel_results.json", "python extras.py build-panel"),
        ("PharmCAT report", "pgx/sample.report.json", "run the PharmCAT steps"),
    ]
    with st.sidebar.expander("Setup status"):
        for name, path, how in items:
            if os.path.exists(path):
                st.write(f"Ready: {name}")
            else:
                st.write(f"Missing: {name}. Fix: `{how}`")
    with st.sidebar.expander("About and limits"):
        st.markdown(LIMITS_TEXT)
    if st.sidebar.button("Clear chat"):
        st.session_state.history = []
        st.session_state.pop("traces", None)
        st.rerun()


st.title("Local genome chat")
st.caption("Runs entirely on this computer. Not medical advice.")

default = [f for f in glob.glob("*.vcf.gz") if "clinvar" not in f.lower()]
vcf_path = st.sidebar.text_input("Path to your VCF (.vcf.gz)", default[0] if default else "")
sidebar_status()

if "history" not in st.session_state:
    st.session_state.history = []

welcome_slot = st.empty()
if not st.session_state.history:
    with welcome_slot.container():
        show_welcome()

for i, m in enumerate(st.session_state.history):
    with st.chat_message(m["role"]):
        st.write(m["content"])
        show_trace(st.session_state.get("traces", {}).get(i))

pending = st.session_state.pop("pending", None)
q = st.chat_input("Ask about your genome, e.g. 'Do I have any BRCA2 mutations?'") or pending
if q:
    welcome_slot.empty()
    st.session_state.history.append({"role": "user", "content": q})
    with st.chat_message("user"):
        st.write(q)
    with st.chat_message("assistant"):
        with st.spinner("Looking through your genome..."):
            a = chat_turn(st.session_state.history, vcf_path)
        st.write(a)
        tr = list(TRACE)
        show_trace(tr)
    st.session_state.history.append({"role": "assistant", "content": a})
    st.session_state.setdefault("traces", {})[len(st.session_state.history) - 1] = tr
