"""
app.py — Streamlit web UI for the HLA virtual crossmatch engine.

Run locally:
    pip install -r requirements.txt
    streamlit run app.py

This file only builds the screen. All the real logic lives in hla_vxm.py and
is imported below — that separation (engine vs. UI) is exactly what reviewers
like to see. Synthetic data only; no PHI.
"""

import html
import importlib
import io
import os

import streamlit as st

import hla_vxm as _engine

# After a git pull, Streamlit Cloud reruns this file but can keep the OLD
# hla_vxm module in memory, so new names fail to import (ImportError) until
# the app is rebooted. Reload the engine whenever its file has changed since
# this process last loaded it. (Once per change; IMGT data reloads with it.)
_engine_mtime = os.path.getmtime(_engine.__file__)
if getattr(_engine, "_app_loaded_mtime", None) != _engine_mtime:
    _engine = importlib.reload(_engine)
    _engine._app_loaded_mtime = _engine_mtime

from hla_vxm import (  # noqa: E402 — must follow the reload above
    Donor,
    Recipient,
    virtual_crossmatch,
    eplet_mismatch,
    unacceptable_antigens,
    load_antibodies_from_csv,
    parse_antibody_table,
    antibodies_for_crossmatch,
    align_rows_to_header,
    cells_from_positions,
    allele_level_shorthand,
    trace_typing,
    vendor_name,
    EPLETS,
    beads_from_import,
    eplet_antibody_analysis,
    parse_eplet_table,
    extract_alleles,
    read_typing_pdf,
    parse_typing_report,
    group_typing,
    identifiers_found,
    identity_confirmed,
    allele_to_serology,
    serologic_entry,
    alleles_match,
    TypingPage,
    TYPING_LOCI,
    sniff_rows,
    parse_xponent_csv,
    parse_bead_map,
    normalize_well,
    beads_to_antibodies,
    run_qc,
    compare_typing,
    assess_haplotypes,
    interpret,
    RELATIONSHIP_EXPECTATION,
    SOT_LOCI,
    SOT_LOCI_EXTENDED,
    HSCT_LOCI_8,
    HSCT_LOCI_10,
    HSCT_LOCI_12,
    DEFAULT_MFI_CUTOFF,
    SerologyUnavailable,
    use_builtin_serology,
    use_imgt_serology,
)

st.set_page_config(page_title="HLA Virtual Crossmatch", page_icon="🧬",
                   layout="wide")

# --- type scale -----------------------------------------------------------
# Lab staff read this at arm's length, often beside an analyser. Names, counts
# and the verdict carry the meaning, so they are set noticeably larger than
# Streamlit's defaults; supporting prose stays quiet.
st.markdown("""
<style>
  .block-container { padding-top: 2.2rem; max-width: 1280px; }
  html, body { font-size: 16px; }
  /* Streamlit sizes headings from its own emotion classes, so target the
     heading container it renders rather than a bare h1/h2/h3. */
  [data-testid="stHeading"] h1, .stMarkdown h1 {
    font-size: 2.4rem !important; font-weight: 800 !important;
    letter-spacing: -.025em; line-height: 1.15;
  }
  [data-testid="stHeading"] h2, .stMarkdown h2 { font-size: 1.5rem !important; }
  [data-testid="stHeading"] h3, .stMarkdown h3 {
    font-size: 1.3rem !important; font-weight: 700 !important;
    margin-bottom: .2rem !important;
  }
  [data-testid="stHeading"] h4, .stMarkdown h4 { font-size: 1.2rem !important; }
  button[data-baseweb="tab"] { font-size: 1.05rem !important; }
  .stTextArea textarea {
    font-family: ui-monospace, SFMono-Regular, Menlo, monospace;
    font-size: 1.05rem !important; line-height: 1.6;
  }
  .stButton button { font-size: 1.05rem; font-weight: 600; }
  .step {
    font-size: .8rem; font-weight: 700; letter-spacing: .12em;
    text-transform: uppercase; opacity: .55; margin: 1.4rem 0 .3rem;
  }
  .verdict {
    font-size: 2.3rem; font-weight: 800; letter-spacing: -.02em;
    padding: 1.1rem 1.4rem; border-radius: 12px; line-height: 1.15;
    border: 2px solid; margin: .2rem 0 .6rem;
  }
  .verdict .sub { display:block; font-size: 1rem; font-weight: 500; opacity: .8;
                  margin-top: .35rem; letter-spacing: 0; }
  .verdict.pos { color: #b3261e; border-color: #b3261e; background: #b3261e14; }
  .verdict.neg { color: #1e7a46; border-color: #1e7a46; background: #1e7a4614; }
  .verdict.ind { color: #9a6700; border-color: #9a6700; background: #9a670014; }
  .factline { font-size: 1.15rem; margin: .15rem 0; }
  .factline b { font-size: 1.25rem; }
  .mono { font-family: ui-monospace, SFMono-Regular, Menlo, monospace; }
  /* HLA typing grid: one row per party, two typings per locus cell */
  .hla-wrap { overflow-x: auto; margin: .3rem 0 .8rem; }
  table.hla { border-collapse: collapse; width: 100%; font-size: .92rem;
              font-family: ui-monospace, SFMono-Regular, Menlo, monospace; }
  table.hla th, table.hla td { border: 1px solid rgba(128,128,128,.45);
              padding: .3rem .35rem; text-align: center; vertical-align: top;
              white-space: nowrap; }
  table.hla th { font-family: inherit; font-weight: 700; background: rgba(128,128,128,.10); }
  table.hla td.party { font-family: sans-serif; font-weight: 700; text-align: left;
              white-space: nowrap; background: rgba(128,128,128,.06); }
  table.hla td div { line-height: 1.3; padding: 2px 3px; border-radius: 4px; }
  table.hla td div + div { margin-top: 3px; }
  table.hla .sero { opacity: .75; font-size: .92em; }
  table.hla .mm-hvg { background: #b3261e22; outline: 1px solid #b3261e88; }
  table.hla .mm-gvh { background: #9a670022; outline: 1px solid #9a670088; }
  table.hla .na { opacity: .45; }
  .hint { font-size: .9rem; opacity: .7; }
  div[data-testid="stDataFrame"] { font-size: 1rem; }
  section[data-testid="stSidebar"] { min-width: 310px; }
</style>
""", unsafe_allow_html=True)


def step(label: str) -> None:
    st.markdown(f'<div class="step">{label}</div>', unsafe_allow_html=True)


# --- header ---------------------------------------------------------------
AUTHOR_NAME = "EunSang"
st.title("HLA Virtual Crossmatch")
st.markdown(
    f'<p class="hint">{AUTHOR_NAME} · HLA informatics portfolio — molecular '
    'typing → serologic equivalents → predicted crossmatch, with eplet '
    'mismatch. Synthetic data only; no PHI.</p>',
    unsafe_allow_html=True)

# --- settings -------------------------------------------------------------
@st.cache_resource(show_spinner="Downloading the IPD-IMGT/HLA release "
                                "(first run only)...")
def install_imgt_release() -> str:
    """Fetch the latest IPD-IMGT/HLA release once per server process.

    Only called when no release is installed. A failure raises and is not
    cached, so a later rerun tries again.
    """
    return use_imgt_serology(update=True)


with st.sidebar:
    st.header("Transplant setting")
    transplant = st.radio(
        "Transplant type", ["solid_organ", "hsct"],
        format_func=lambda k: {"solid_organ": "Solid organ",
                               "hsct": "Haematopoietic cell (BMT)"}[k],
        help="Solid organ scores antigen mismatch in the host-versus-graft "
             "direction only. HSCT scores allele-level match in both "
             "directions, because the graft carries a donor immune system.")

    relationship = st.selectbox(
        "Donor relationship", list(RELATIONSHIP_EXPECTATION),
        format_func=str.capitalize,
        help="A stated relationship is checked against the haplotype sharing "
             "the typings actually show.")

    if transplant == "hsct":
        grade = st.radio("Match grade", ["8/8", "10/10", "12/12"], index=1,
                         horizontal=True)
        match_loci = {"8/8": HSCT_LOCI_8, "10/10": HSCT_LOCI_10,
                      "12/12": HSCT_LOCI_12}[grade]
        match_level = "allele"
    else:
        grade = st.radio("Loci compared", ["A, B, DR", "A, B, C, DR, DQ"],
                         index=0, horizontal=True)
        match_loci = SOT_LOCI if grade == "A, B, DR" else SOT_LOCI_EXTENDED
        match_level = "antigen"

    st.divider()
    st.header("Settings")
    mfi_cutoff = st.slider(
        "MFI cutoff for unacceptable antigens",
        min_value=500, max_value=15000, value=DEFAULT_MFI_CUTOFF, step=500,
        help="Antibody specificities at or above this MFI define the "
             "recipient's unacceptable antigens.")
    serology_choice = st.radio(
        "Serology source", ["imgt", "builtin"],
        format_func=lambda k: {"imgt": "IPD-IMGT/HLA (hla-sero)",
                               "builtin": "Built-in demo table"}[k],
        help="IPD-IMGT/HLA reads every allele from the installed WMDA release "
             "via hla-serologic-converter. The built-in table is a small "
             "illustrative subset that needs nothing installed.")
    if serology_choice == "imgt":
        try:
            st.caption(f"Using {use_imgt_serology()}")
        except SerologyUnavailable:
            # No release on disk yet - typical on a fresh cloud deployment,
            # where nobody can run `hla-sero update`. Download once.
            try:
                st.caption(f"Using {install_imgt_release()}")
            except SerologyUnavailable as exc:
                st.warning(f"{exc}. Falling back to the built-in table.")
                use_builtin_serology()
    else:
        use_builtin_serology()
    chain_mode = st.radio(
        "DQ / DP antibodies", ["separate", "complex"],
        format_func={"separate": "Each chain separately",
                     "complex": "Heterodimer (both chains)"}.get,
        help="Labs differ. SEPARATE: DQA1, DQB1, DPA1 and DPB1 are each "
             "compared on their own; a DQA1*05:01/DQB1*02:01 bead counts for "
             "both chains. HETERODIMER: when the antibody's molecular name gives "
             "both chains, it is one antigen and the donor must carry both "
             "(cis or trans). Without a molecular name only the vendor's "
             "serology is known, so both options read it the same way.")
    import_positives_only = st.checkbox(
        "Import positives only", value=True,
        help="Uncheck to import every bead and filter them on screen. "
             "Anything filtered out is still listed, never dropped silently.")
    st.divider()
    st.caption("Uploads are parsed in memory and never written to disk. "
               "Identifiers you type are used only to check that a file "
               "belongs to that person; nothing is read out of the file, "
               "saved, or logged.")


# --- file reading ---------------------------------------------------------

def pdf_rows(data: bytes) -> list[list[str]]:
    """PDF -> rows, preferring a ruled table and falling back to word positions.

    LIS reports are often laid out with spacing rather than ruled tables, so
    extract_tables() alone returns nothing on them. The two strategies are used
    per page, never both, so a result does not get counted twice.
    """
    try:
        import pdfplumber
    except ImportError as exc:
        raise ValueError("Reading PDFs needs pdfplumber "
                         "(pip install pdfplumber).") from exc

    rows: list[list[str]] = []
    with pdfplumber.open(io.BytesIO(data)) as pdf:
        for page in pdf.pages:
            tables = page.extract_tables()
            if tables:
                for table in tables:
                    for row in table:
                        rows.append([(cell or "").replace("\n", " ") for cell in row])
                continue
            words = [(w["x0"], w["x1"], w["top"], w["text"])
                     for w in page.extract_words()]
            # Cells go under the header column they sit beneath, so Class I and
            # Class II lists printed side by side both survive.
            rows.extend(align_rows_to_header(cells_from_positions(words)))

    if not any(cell.strip() for row in rows for cell in row):
        raise ValueError(
            "This PDF has no text layer — it looks like a scan. OCR would be "
            "needed, and OCR output must be checked by eye before use.")
    return rows


def read_rows(upload) -> list[list[str]]:
    """Uploaded file -> rows. Raises ValueError with a readable message."""
    name = upload.name.lower()
    data = upload.getvalue()
    if name.endswith(".pdf"):
        return pdf_rows(data)
    if name.endswith((".xlsx", ".xlsm")):
        try:
            import openpyxl
        except ImportError as exc:
            raise ValueError("Reading Excel needs openpyxl "
                             "(pip install openpyxl).") from exc
        book = openpyxl.load_workbook(io.BytesIO(data), read_only=True,
                                      data_only=True)
        sheet = book[book.sheetnames[0]]
        return [["" if c is None else str(c) for c in row]
                for row in sheet.iter_rows(values_only=True)]
    for encoding in ("utf-8-sig", "cp949", "latin-1"):
        try:
            return sniff_rows(data.decode(encoding))
        except UnicodeDecodeError:
            continue
    raise ValueError("Could not decode this file's text encoding.")


def import_file(upload, state_key: str, parse, signature_key: str):
    """Parse an upload once per file and keep the result in session state."""
    if upload is None:
        return None
    signature = (upload.name, upload.size)
    if st.session_state.get(signature_key) != signature:
        try:
            parse(read_rows(upload))
        except ValueError as exc:
            st.session_state[state_key] = ("error", str(exc))
        except Exception as exc:  # noqa: BLE001 — show the user any parser fault
            st.session_state[state_key] = ("error", f"Could not read the file: {exc}")
        st.session_state[signature_key] = signature
    return st.session_state.get(state_key)


# --- typing table ---------------------------------------------------------

def _antigen(entry: str) -> str | None:
    return allele_to_serology(entry).antigen


def same_typing(a: str, b: str, level: str) -> bool | None:
    """Do two typings at one locus match? None = cannot be compared.

    Molecular typings are compared at the lower resolution of the two (at most
    2 fields), so UNet's 1-field DQA1*05 matches DQA1*05:01:01. At the antigen
    level (solid organ) the serologic equivalents decide where both exist.
    """
    molecular = "*" in a and "*" in b
    if level == "antigen" or not molecular:
        sa, sb = _antigen(a), _antigen(b)
        if sa and sb:
            return sa == sb
    if molecular:
        return alleles_match(a, b)
    return None


def typing_table(parties: list[tuple[str, list[str]]], mode: str,
                 level: str | None = None, both_directions: bool = False) -> str:
    """HTML grid: one row per party, one column per locus, two typings per cell.

    mode: "brackets" -> *02:01:01 (A2);  "allele" -> alleles only;
          "serology" -> antigens only.
    level: compare the first two parties ("antigen" or "allele") and shade
           donor typings the recipient lacks (HvG) and, when both_directions,
           recipient typings the donor lacks (GvH).
    """
    grouped = [(label, group_typing(entries).typing) for label, entries in parties]
    loci = [g for g in TYPING_LOCI if any(t.get(g) for _, t in grouped)]
    if not loci:
        return '<p class="hint">No typing entered yet.</p>'

    def cell_line(entry: str) -> str:
        sero = _antigen(entry)
        if serologic_entry(entry):                 # reported as serology
            text = html.escape(entry) if mode != "allele" else \
                f'<span class="na">({html.escape(entry)})</span>'
        elif mode == "serology":
            text = html.escape(sero) if sero else '<span class="na">–</span>'
        else:
            body = html.escape("*" + entry.split("*", 1)[1])
            # As on the lab report: the serologic equivalent under the allele.
            text = body + (f'<br><span class="sero">({html.escape(sero)})</span>'
                           if mode == "brackets" and sero else "")
        return text

    out = ['<div class="hla-wrap"><table class="hla"><tr><th></th>'
           + "".join(f"<th>{g}</th>" for g in loci) + "</tr>"]
    for row, (label, typing) in enumerate(grouped):
        cells = []
        for gene in loci:
            mine = typing.get(gene, [])
            other = grouped[1 - row][1].get(gene, []) if level and len(grouped) == 2 else []
            lines = []
            for entry in mine:
                css = ""
                verdicts = [same_typing(entry, o, level) for o in other]
                comparable = mode != "serology" or _antigen(entry)
                if comparable and other and None not in verdicts and not any(verdicts):
                    if label == "Donor":
                        css = "mm-hvg"
                    elif both_directions:
                        css = "mm-gvh"
                lines.append(f'<div class="{css}">{cell_line(entry)}</div>')
            if len(mine) == 1:
                lines.append('<div class="na">–</div>')
            cells.append("<td>" + "".join(lines) + "</td>")
        out.append(f'<tr><td class="party">{html.escape(label)}</td>'
                   + "".join(cells) + "</tr>")
    out.append("</table></div>")
    return "".join(out)


# --- defaults -------------------------------------------------------------
UPLOAD_TYPES = ["csv", "tsv", "txt", "xlsx", "pdf"]
DEFAULT_DONOR = "A*02:01\nA*24:02\nB*07:02\nB*08:01\nDRB1*03:01\nDQB1*02:01"
DEFAULT_ANTIBODIES = "B7,11200\nB5,9300\nDR7,6100\nA24,4200\nDQ2,3800\nB8,1500"
DEFAULT_RECIPIENT = ("A*01:01\nA*23:01\nB*44:02\nB*35:01\n"
                     "DRB1*01:01\nDRB1*15:01\nDQB1*06:02")
DEMO_INPUTS = {"donor_text": ("Donor typing", DEFAULT_DONOR),
               "antibody_text": ("Recipient antibodies", DEFAULT_ANTIBODIES),
               "recipient_text": ("Recipient typing", DEFAULT_RECIPIENT)}
for key, (_, default) in DEMO_INPUTS.items():
    st.session_state.setdefault(key, default)


def md_safe(text: str) -> str:
    """Escape '*' so A*02:01 is not read as Markdown italics."""
    return text.replace("*", "\\*")


def apply_input(key: str, text: str) -> None:
    """Load real data into one input and clear the demo values in the others.

    Leaving the example antibodies beside a real typing would produce a
    real-looking DSA that belongs to no patient.
    """
    st.session_state[key] = text
    for other, (_, default) in DEMO_INPUTS.items():
        if other != key and st.session_state.get(other) == default:
            st.session_state[other] = ""
    st.rerun()


# --- step 1: load ---------------------------------------------------------
step("Step 1 — Identify the patients and load their files")

ID_FIELDS = (("name", "Name (first and last)"), ("sample_id", "Sample / accession ID"),
             ("mrn", "MRN"), ("dob", "DOB (MM/DD/YYYY)"))
UNOS_FIELD = ("unos_id", "UNOS donor ID")
ALL_ID_KEYS = [key for key, _ in ID_FIELDS] + [UNOS_FIELD[0]]


def deceased_donor() -> bool:
    return st.session_state.get("donor_kind", "deceased") == "deceased"


def identifier_inputs(role: str, slug: str) -> None:
    st.markdown(f"#### {role}")
    if slug == "donor":
        st.radio("Donor type", ["deceased", "living"], key="donor_kind",
                 horizontal=True, format_func=str.capitalize)
        if deceased_donor():
            st.text_input(UNOS_FIELD[1], key=f"id_{slug}_{UNOS_FIELD[0]}",
                          autocomplete="off")
            st.caption("The UNOS donor ID alone identifies a deceased donor.")
            return
    left, right = st.columns(2)
    for i, (key, label) in enumerate(ID_FIELDS):
        (left if i % 2 == 0 else right).text_input(
            label, key=f"id_{slug}_{key}", autocomplete="off")
    st.caption("Two must match the report; first + last name count as one.")


def identifiers(slug: str) -> dict[str, str]:
    """The identifiers that apply to this party right now."""
    if slug == "donor" and deceased_donor():
        keys = [UNOS_FIELD[0]]
    else:
        keys = [key for key, _ in ID_FIELDS]
    return {key: st.session_state.get(f"id_{slug}_{key}", "") for key in keys}


with st.expander("🔒  Patient identifiers — used for matching only, never stored",
                 expanded=True):
    st.markdown(
        '<p class="hint">A report file can hold several patients. Type the '
        'identifiers of the person you mean and only the matching report is '
        'used. They live in this browser session\'s memory only: never written '
        'to disk, logged, shown in results, or read out of the file — the file '
        'is only searched for what you type. Close the tab or press Clear to '
        'forget them.</p>', unsafe_allow_html=True)
    st.warning("This page runs on a server. Typing a real identifier sends it "
               "to that server, even though nothing is kept. Use real patient "
               "data only where your institution has approved the hosting "
               "(e.g. run it locally: `streamlit run app.py`).")
    id_recipient, id_donor = st.columns(2)
    with id_recipient:
        identifier_inputs("Recipient", "recipient")
    with id_donor:
        identifier_inputs("Donor", "donor")
    if st.button("Clear identifiers"):
        for slug in ("recipient", "donor"):
            for key in ALL_ID_KEYS:
                st.session_state[f"id_{slug}_{key}"] = ""
        st.rerun()

tab_donor, tab_recipient, tab_ab, tab_raw = st.tabs(
    ["🧬  Donor typing", "🧬  Recipient typing",
     "🧪  Antibody results", "⚙️  Luminex raw (xPONENT)"])


def read_typing_pages(upload) -> list[TypingPage]:
    """Uploaded typing file -> one TypingPage per report page."""
    if upload.name.lower().endswith(".pdf"):
        return read_typing_pdf(upload.getvalue())
    rows = read_rows(upload)
    lines = [" ".join(cell for cell in row if cell) for row in rows]
    report = parse_typing_report(
        [[[(float(i), cell) for i, cell in enumerate(row)] for row in rows]], lines)
    return [TypingPage(1, report, "\n".join(lines))]


def pick_page(pages: list[TypingPage], ids: dict[str, str],
              slug: str) -> TypingPage | None:
    """Choose the report that belongs to the person whose identifiers were typed.

    Lab rule (identity_confirmed): a deceased donor is identified by the UNOS
    ID alone; a patient or living donor needs two matching identifiers, the
    name counting as one. Never guesses silently: with several reports and
    nothing typed the user picks one, and a report that does not meet the
    rule needs an explicit confirmation before it is used.
    """
    candidates = [p for p in pages if p.report.typing]
    if not candidates:
        return None
    deceased = slug == "donor" and deceased_donor()
    need = "the UNOS donor ID" if deceased else \
        "two identifiers (first + last name count as one)"
    entered = {k: v for k, v in ids.items() if v.strip()}
    labels = dict(ID_FIELDS + (UNOS_FIELD,))

    if not entered:
        if len(candidates) == 1:
            st.info(f"Enter {need} above to confirm the file is this person's.")
            return candidates[0]
        st.warning(f"This file holds {len(candidates)} typing reports. Enter "
                   f"{need} above to pick the right one, or choose a page.")
        page_no = st.selectbox("Report", [p.page for p in candidates],
                               format_func=lambda n: f"Page {n}",
                               key=f"{slug}_page")
        return next(p for p in candidates if p.page == page_no)

    scored = [(p, identifiers_found(p.text, entered)) for p in candidates]
    confirmed = [(p, f) for p, f in scored if identity_confirmed(f, deceased)]
    if len(confirmed) > 1:
        st.warning("More than one report meets the identification rule — choose one.")
        page_no = st.selectbox("Report", [p.page for p, _ in confirmed],
                               format_func=lambda n: f"Page {n}",
                               key=f"{slug}_page")
        confirmed = [(p, f) for p, f in confirmed if p.page == page_no]
    if confirmed:
        page, found = confirmed[0]
        matched = [labels[k] for k, ok in found.items() if ok]
        st.success(f"Page {page.page} identified: " + ", ".join(matched) + " matched.")
        missing = [labels[k] for k, ok in found.items() if not ok]
        if missing:
            st.warning("Entered but not found in this report: "
                       + ", ".join(missing) + ". Check the entry.")
        return page

    best, found = max(scored, key=lambda pf: sum(pf[1].values()))
    matched = [labels[k] for k, ok in found.items() if ok]
    if "name" in entered and len(entered["name"].split()) < 2:
        st.warning("Enter both first and last name — one name alone does not count.")
    st.error(f"Not identified: this file needs {need} to match, but "
             + (f"only {', '.join(matched)} matched" if matched else "nothing matched")
             + ". It may be another patient's report.")
    if st.checkbox("I have checked — this report belongs to this person",
                   key=f"{slug}_override"):
        if len(candidates) > 1:
            page_no = st.selectbox("Report", [p.page for p in candidates],
                                   index=candidates.index(best),
                                   format_func=lambda n: f"Page {n}",
                                   key=f"{slug}_page_override")
            return next(p for p in candidates if p.page == page_no)
        return best
    return None


def typing_tab(role: str, target_key: str, slug: str) -> None:
    """One uploader per party, so donor and recipient can never be confused."""
    st.markdown(f"### {role} HLA typing")
    st.markdown(
        '<p class="hint">Lab NGS report (alleles taken from the locus table), '
        'UNet donor summary (serology and DQA1/DPB1/DPA1), or any CSV, Excel '
        'or PDF with alleles like A*02:01.</p>', unsafe_allow_html=True)

    upload = st.file_uploader(f"{role} typing file", type=UPLOAD_TYPES,
                              key=f"{slug}_file")
    if upload is None:
        return
    signature = (upload.name, upload.size)
    if st.session_state.get(f"_{slug}_sig") != signature:
        try:
            st.session_state[f"{slug}_pages"] = ("ok", read_typing_pages(upload))
        except ValueError as exc:
            st.session_state[f"{slug}_pages"] = ("error", str(exc))
        except Exception as exc:  # noqa: BLE001 — show the user any parser fault
            st.session_state[f"{slug}_pages"] = ("error", f"Could not read the file: {exc}")
        st.session_state[f"_{slug}_sig"] = signature
    status, pages = st.session_state[f"{slug}_pages"]
    if status == "error":
        st.error(pages)
        return

    page = pick_page(pages, identifiers(slug), slug)
    if page is None:
        if not any(p.report.typing for p in pages):
            st.error("No HLA typing found in this file.")
        return

    report = page.report
    st.markdown(f"Read as **{report.source}** · {len(report.entries())} typings")
    st.markdown(typing_table([(role, report.entries())], "brackets"),
                unsafe_allow_html=True)
    for note in report.notes:
        st.warning(md_safe(note))
    if st.button(f"Use as {role.lower()} typing", key=f"apply_{slug}",
                 type="primary"):
        apply_input(target_key, "\n".join(report.entries()))


with tab_donor:
    typing_tab("Donor", "donor_text", "donor")

with tab_recipient:
    typing_tab("Recipient", "recipient_text", "recipient")

with tab_ab:
    st.markdown("### Recipient antibody results")
    st.markdown(
        '<p class="hint">Luminex single-antigen-bead export or an LIS final '
        'report — CSV, Excel or PDF. A header row is used when one is '
        'recognised; otherwise columns are detected by content.</p>',
        unsafe_allow_html=True)

    ab_file = st.file_uploader("Antibody result file", type=UPLOAD_TYPES,
                               key="ab_file")

    def parse_antibodies(rows):
        cutoff = mfi_cutoff if import_positives_only else None
        st.session_state["ab_import"] = ("ok", parse_antibody_table(rows, cutoff))
        # The eplet analysis needs every bead, negatives included.
        st.session_state["ab_full"] = parse_antibody_table(rows, None)

    state = import_file(ab_file, "ab_import", parse_antibodies, "_ab_sig")
    if state and state[0] == "error":
        st.error(state[1])
    elif state:
        report = state[1]
        if report.method == "none":
            st.error("No specificity and MFI columns found. "
                     "Check the file layout.")
        else:
            source = (f"columns **{report.columns[0]}** / **{report.columns[1]}**"
                      if report.columns else "no header — columns detected by content")
            st.success(f"**{len(report.antibodies)}** results read — {source}")

            converted, unconverted = antibodies_for_crossmatch(report)
            left, right = st.columns([3, 2])
            with left:
                if report.antibodies:
                    st.dataframe(
                        [{"Row": a.source_row, "Specificity": a.label,
                          "MFI": a.mfi} for a in report.antibodies],
                        width="stretch", hide_index=True, height=260)
            with right:
                if converted:
                    st.markdown("**Used for crossmatch**")
                    st.dataframe(
                        [{"Target": vendor_name(a.specificity),
                          "MFI": a.mfi} for a in converted],
                        width="stretch", hide_index=True, height=260)

            if any(allele_level_shorthand(a.specificity) for a in report.antibodies):
                st.caption(
                    "Antibodies are compared by the vendor's serologic name, not "
                    "the molecular name. DP / DQA names have no WHO serology: "
                    + md_safe("DP23 is compared with every donor DPB1*23 allele "
                              "(first field).") )
            if unconverted:
                st.warning(
                    "No serologic equivalent, so these cannot be compared to a "
                    "donor antigen and were left out: **"
                    + md_safe(", ".join(unconverted))
                    + "** — kept in the list they would match nothing, which "
                      "reads as a negative crossmatch.")
            if report.skipped:
                with st.expander(f"{len(report.skipped)} rows not imported"):
                    st.dataframe(
                        [{"Row": s.source_row, "Reason": s.reason,
                          "Content": s.content} for s in report.skipped],
                        width="stretch", hide_index=True)
            if converted and st.button("Use as recipient antibodies",
                                       key="apply_ab", type="primary"):
                apply_input("antibody_text", "\n".join(
                    f"{a.specificity},{a.mfi}" for a in converted))

    with st.expander("Eplet table — for the antibody epitope analysis"):
        st.caption("Allele → eplets, from the HLA Eplet Registry, supplied by "
                   "your laboratory (one row per allele: 'A*02:01 | 62GE 107W …', "
                   "or one row per allele/eplet pair). Read in memory only.")
        eplet_source = st.radio(
            "Eplet table", ["none", "upload", "demo"], horizontal=True,
            format_func={"none": "None", "upload": "Upload",
                         "demo": "Illustrative demo (not for clinical use)"}.get,
            key="eplet_source")
        if eplet_source == "upload":
            eplet_file = st.file_uploader("Eplet table file", type=UPLOAD_TYPES,
                                          key="eplet_file")
            if eplet_file is not None:
                signature = (eplet_file.name, eplet_file.size)
                if st.session_state.get("_eplet_sig") != signature:
                    try:
                        st.session_state["eplet_table"] = parse_eplet_table(
                            read_rows(eplet_file))
                    except ValueError as exc:
                        st.session_state["eplet_table"] = ({}, [str(exc)])
                    st.session_state["_eplet_sig"] = signature
                table, bad = st.session_state["eplet_table"]
                st.success(f"**{len(table)}** alleles with eplets read")
                if bad:
                    with st.expander(f"{len(bad)} rows not understood"):
                        st.write("\n".join(f"- {md_safe(b)}" for b in bad[:200]))
        elif eplet_source == "demo":
            st.warning("The demo table is a small invented teaching set. It is not "
                       "the Eplet Registry and must not be used for a patient.")

with tab_raw:
    st.markdown("### Luminex raw export")
    st.markdown(
        '<p class="hint">An xPONENT export carries bead regions and '
        'fluorescence, no HLA. The kit\'s lot file (region → specificity) is '
        'required as a second upload. Normalisation and cutoff follow your '
        'laboratory SOP and the lot IFU; the defaults here are illustrative.</p>',
        unsafe_allow_html=True)

    raw_col, lot_col = st.columns(2)
    raw_file = raw_col.file_uploader("xPONENT raw CSV", type=["csv", "txt"],
                                     key="raw_file")
    lot_file = lot_col.file_uploader("Bead lot file", type=UPLOAD_TYPES,
                                     key="lot_file")

    if raw_file and lot_file:
        try:
            run = parse_xponent_csv(
                raw_file.getvalue().decode("utf-8-sig", errors="replace"))
            bead_map = parse_bead_map(read_rows(lot_file))
        except ValueError as exc:
            st.error(str(exc))
        else:
            if not run.wells:
                st.error("No wells found. Check for Location / Sample columns.")
            elif not bead_map.specificities:
                st.error("No bead regions and specificities found in the lot file.")
            else:
                st.info(f"Using block **{run.data_type}** "
                        f"(blocks in file: {', '.join(run.available)}) · "
                        f"{len(run.wells)} wells · "
                        f"{len(bead_map.specificities)} mapped beads")

                labels = [f"{w.location} — {w.sample}" for w in run.wells]
                pick_col, ctrl_col, kind_col = st.columns(3)
                sample_at = pick_col.selectbox("Sample well", range(len(labels)),
                                               format_func=lambda i: labels[i])
                control_choice = ctrl_col.selectbox(
                    "Negative control serum well", ["(none)"] + labels,
                    help="Required for NBG. Without it only BC is computed.")
                value_kind = kind_col.selectbox(
                    "Value to use", ["nbg", "bc", "raw"], format_func=lambda k:
                    {"nbg": "NBG (normalised)", "bc": "BC (background-corrected)",
                     "raw": "Raw MFI"}[k])

                control = (None if control_choice == "(none)"
                           else run.wells[labels.index(control_choice)].location)
                try:
                    beads = normalize_well(run, run.wells[sample_at].location,
                                           bead_map, negative_serum=control)
                except ValueError as exc:
                    st.error(str(exc))
                    beads = []

                if beads:
                    for problem in run_qc(beads, bead_map):
                        st.warning(f"QC — {problem}")

                    call = beads_to_antibodies(beads, value_kind, mfi_cutoff)
                    st.success(f"**{len(call.antibodies)}** specificities at or "
                               f"above {mfi_cutoff}")
                    if call.antibodies:
                        st.dataframe(
                            [{"Antigen": a.specificity, value_kind.upper(): a.mfi}
                             for a in call.antibodies],
                            width="stretch", hide_index=True)
                    if call.unconverted:
                        st.warning("No serologic equivalent, left out: "
                                   + md_safe(", ".join(call.unconverted)))
                    if call.excluded:
                        with st.expander(f"{len(call.excluded)} beads excluded on QC"):
                            st.write("\n".join(f"- {e}" for e in call.excluded))
                    with st.expander("Bead detail"):
                        st.dataframe([{
                            "Region": b.bead_id,
                            "Specificity": b.specificity or "—",
                            "Role": b.role,
                            "Raw": round(b.raw),
                            "BC": None if b.bc is None else round(b.bc),
                            "NBG": None if b.nbg is None else round(b.nbg),
                            "Count": b.count,
                            "Flags": "; ".join(b.flags) or "",
                        } for b in beads], width="stretch",
                            hide_index=True)
                    if call.antibodies and st.button(
                            "Use as recipient antibodies", key="apply_raw",
                            type="primary"):
                        apply_input("antibody_text", "\n".join(
                            f"{a.specificity},{a.mfi}" for a in call.antibodies))

# --- step 2: review -------------------------------------------------------
step("Step 2 — Check the inputs")

demo_left = [label for key, (label, default) in DEMO_INPUTS.items()
             if st.session_state.get(key) == default]
if demo_left:
    st.warning("**Example data, not a patient:** " + ", ".join(demo_left)
               + " still hold the built-in demo values. Load or type real "
                 "data first; loading a file clears the remaining examples.")

donor_col, recipient_col, antibody_col = st.columns(3)

with donor_col:
    st.markdown("### Donor typing")
    donor_text = st.text_area("Alleles, one per line", key="donor_text",
                              height=210, label_visibility="collapsed")
    st.markdown('<p class="hint">Alleles, one per line — e.g. A*02:01</p>',
                unsafe_allow_html=True)

with recipient_col:
    st.markdown("### Recipient typing")
    recipient_typing_text = st.text_area(
        "Recipient alleles", key="recipient_text", height=210,
        label_visibility="collapsed")
    st.markdown('<p class="hint">Used for eplet mismatch. Leave empty to skip '
                'that analysis.</p>', unsafe_allow_html=True)

with antibody_col:
    st.markdown("### Recipient antibodies")
    antibody_text = st.text_area("Antibodies", key="antibody_text", height=210,
                                 label_visibility="collapsed")
    st.markdown('<p class="hint">specificity,MFI per line — e.g. B7,11200</p>',
                unsafe_allow_html=True)

# --- typing comparison -----------------------------------------------------
st.markdown("### Typing comparison")
sero_mode = st.radio(
    "Serology display", ["brackets", "separate"], horizontal=True,
    format_func={"brackets": "In brackets: *02:01:01 (A2)",
                 "separate": "Separate serology table"}.get,
    help="Try both; the comparison is the same, only the layout differs.")
compare_level = "allele" if transplant == "hsct" else "antigen"
parties = [("Recipient", [l.strip() for l in recipient_typing_text.splitlines() if l.strip()]),
           ("Donor", [l.strip() for l in donor_text.splitlines() if l.strip()])]
both = transplant == "hsct"
if sero_mode == "brackets":
    st.markdown(typing_table(parties, "brackets", compare_level, both),
                unsafe_allow_html=True)
else:
    st.markdown("**Molecular typing**")
    st.markdown(typing_table(parties, "allele", compare_level, both),
                unsafe_allow_html=True)
    st.markdown("**Serologic equivalents**")
    st.markdown(typing_table(parties, "serology", "antigen", both),
                unsafe_allow_html=True)
legend = ('<span class="mono" style="background:#b3261e22;outline:1px solid #b3261e88;'
          'padding:0 4px;border-radius:4px">donor typing the recipient lacks (HvG)</span>')
if both:
    legend += (' &nbsp; <span class="mono" style="background:#9a670022;outline:1px solid '
               '#9a670088;padding:0 4px;border-radius:4px">recipient typing the donor '
               'lacks (GvH)</span>')
st.markdown(f'<p class="hint">{legend} · compared at the '
            f'{"allele (2-field)" if compare_level == "allele" else "antigen"} level. '
            'DQA1/DPA1/DPB1 have no serologic antigens; their antibodies are '
            'compared allele to allele.</p>', unsafe_allow_html=True)

# --- step 3: run ----------------------------------------------------------
step("Step 3 — Result")

if st.button("Run virtual crossmatch", type="primary", width="stretch"):
    alleles = [line.strip() for line in donor_text.splitlines() if line.strip()]
    if not alleles:
        st.error("Enter at least one donor allele (e.g. A*02:01).")
        st.stop()
    donor = Donor("donor-input", alleles)

    # Reuse the CSV parser from hla_vxm by adding the header row it expects.
    csv_text = "specificity,mfi\n" + antibody_text.strip()
    try:
        antibodies = load_antibodies_from_csv(csv_text)
    except Exception as exc:  # noqa: BLE001 - surface any parse error to the user
        st.error(f"Check the antibody format (e.g. B7,11200). Error: {exc}")
        st.stop()

    recipient_alleles = [line.strip() for line in recipient_typing_text.splitlines()
                         if line.strip()]
    recipient = Recipient("recipient-input", antibodies, recipient_alleles)
    result = virtual_crossmatch(donor, recipient, mfi_cutoff, chain_mode)
    ua = unacceptable_antigens(recipient, mfi_cutoff, chain_mode)

    # Any DSA makes it POSITIVE regardless of unmapped alleles. With no DSA,
    # unmapped alleles mean we could not check part of the donor type, so the
    # honest call is INDETERMINATE, never a green "compatible".
    if result.result == "POSITIVE":
        st.markdown(
            '<div class="verdict pos">POSITIVE'
            f'<span class="sub">Predicted incompatible — {len(result.hits)} '
            'donor-specific antibody match(es)</span></div>',
            unsafe_allow_html=True)
    elif result.unmapped_alleles:
        st.markdown(
            '<div class="verdict ind">INDETERMINATE'
            '<span class="sub">Some donor alleles could not be converted to '
            'serologic antigens, so compatibility cannot be predicted</span></div>',
            unsafe_allow_html=True)
    else:
        st.markdown(
            '<div class="verdict neg">NEGATIVE'
            '<span class="sub">Predicted compatible — no donor-specific '
            'antibody above the cutoff</span></div>',
            unsafe_allow_html=True)

    facts_left, facts_right = st.columns(2)
    with facts_left:
        st.markdown('<p class="factline">Donor serologic type<br><b class="mono">'
                    + (", ".join(result.donor_antigens) or "—")
                    + "</b></p>", unsafe_allow_html=True)
    with facts_right:
        st.markdown('<p class="factline">Unacceptable antigens '
                    f'(MFI ≥ {mfi_cutoff})<br><b class="mono">'
                    + (", ".join(sorted(ua)) or "none")
                    + "</b></p>", unsafe_allow_html=True)

    # --- match grade ------------------------------------------------------
    st.markdown("#### Typing comparison")
    if not recipient_alleles:
        st.info("Enter the recipient's HLA typing to compare typings.")
        score = compare_typing(donor, recipient, match_loci, match_level)
        haplotypes = None
    else:
        score = compare_typing(donor, recipient, match_loci, match_level)
        haplotypes = assess_haplotypes(score, relationship)

        # Solid organ is reported as a mismatch count (ABDR 0-6); HSCT as an
        # allele match grade (x/10) with both directions. Showing one
        # convention per setting keeps the headline number unambiguous.
        if transplant == "hsct":
            grade_col, hvg_col, gvh_col = st.columns(3)
            grade_col.markdown(
                f'<p class="factline">Allele match grade<br>'
                f'<b style="font-size:1.9rem">{score.label}</b></p>',
                unsafe_allow_html=True)
            gvh_col.markdown(
                '<p class="factline">Graft-versus-host<br>'
                f'<b style="font-size:1.9rem">{score.gvh_mismatches}</b> '
                '<span class="hint">mismatch — GVHD direction</span></p>',
                unsafe_allow_html=True)
            hvg_col.markdown(
                '<p class="factline">Host-versus-graft<br>'
                f'<b style="font-size:1.9rem">{score.hvg_mismatches}</b> '
                '<span class="hint">mismatch — graft failure direction</span></p>',
                unsafe_allow_html=True)
        else:
            mm_col, shared_col = st.columns(2)
            mm_col.markdown(
                '<p class="factline">Antigen mismatches<br>'
                f'<b style="font-size:1.9rem">{score.hvg_mismatches}'
                f'<span style="font-size:1.1rem">/{2 * len(score.scored)}</span></b> '
                '<span class="hint">donor antigens the recipient lacks</span></p>',
                unsafe_allow_html=True)
            shared_col.markdown(
                '<p class="factline">Shared antigens<br>'
                f'<b style="font-size:1.9rem">{score.matched}'
                f'<span style="font-size:1.1rem">/{score.total}</span></b></p>',
                unsafe_allow_html=True)

        st.dataframe([
            {
                "Locus": c.gene,
                "Recipient": " / ".join(c.recipient) or "—",
                "Donor": " / ".join(c.donor) or "—",
                "Shared": " / ".join(c.shared) or "—",
                "HvG (donor-only)": ", ".join(c.hvg) or "—",
                "GvH (recipient-only)": ", ".join(c.gvh) or "—",
                "Direction": c.direction,
            }
            for c in score.comparisons
        ], width="stretch", hide_index=True)

        if score.unidirectional:
            st.warning(
                "Unidirectional mismatch at "
                + ", ".join(f"{c.gene} ({c.direction})"
                            for c in score.unidirectional)
                + " — one party is homozygous there, so the mismatch exists in "
                  "one direction only. A single mismatch count hides this.")

        # --- haplotype sharing -------------------------------------------
        if relationship != "unrelated" and haplotypes:
            st.markdown("#### Haplotype sharing")
            shared_label = {2: "Two shared haplotypes (HLA-identical)",
                            1: "One shared haplotype (haploidentical)",
                            0: "No fully shared haplotype"}.get(
                                haplotypes.haplotypes_shared, "Unclear")
            st.markdown(
                f'<p class="factline"><b>{shared_label}</b><br>'
                f'<span class="hint">{haplotypes.summary}</span></p>',
                unsafe_allow_html=True)
            st.dataframe([
                {
                    "Locus": c.gene,
                    "Shared alleles": c.matched,
                    "Haplotype pattern": {2: "both", 1: "one", 0: "none"}[c.matched],
                    "Recipient": " / ".join(c.recipient) or "—",
                    "Donor": " / ".join(c.donor) or "—",
                }
                for c in score.scored
            ], width="stretch", hide_index=True)
            if haplotypes.consistent is False:
                st.error(haplotypes.notes[0])
            for note in haplotypes.notes[1 if haplotypes.consistent is False else 0:]:
                st.caption(note)

    if result.hits:
        st.markdown("#### Donor-specific antibodies (DSA)")
        st.dataframe([
            {
                "Donor antigen": h.donor_antigen,
                "Antibody": "anti-" + vendor_name(h.matched_specificity).replace("+", "/"),
                "MFI": h.mfi,
                "Match": h.match_level,
            }
            for h in result.hits
        ], width="stretch", hide_index=True)
    else:
        st.info("No donor-specific antibodies above the cutoff.")

    if result.unmapped_alleles:
        st.warning("Unmapped alleles (indeterminate): "
                   + md_safe(", ".join(result.unmapped_alleles)))
    for note in result.serology_notes:
        st.info(md_safe(note))
    st.caption(f"Serology source: {result.serology_source}")

    # --- typing -> serology -> antibody list -----------------------------
    st.markdown("#### Donor typing → serology → antibody list")
    trace = trace_typing(donor, recipient, mfi_cutoff, chain_mode)
    st.dataframe([{
        "Donor typing": t.entry,
        "Read as": t.resolved_as,
        "Serology": t.serology or "—",
        "Broad": t.broad or "",
        "Antibodies (MFI)": ", ".join(t.antibodies) or "—",
        "Status": "⚠ " + t.status if t.outside else t.status,
    } for t in trace], width="stretch", hide_index=True)
    outside = [t for t in trace if t.outside]
    if outside:
        st.markdown(f"**{len(outside)} typing entries left the G code → serology "
                    "path** — reason and the comparisons still possible:")
        for t in outside:
            leads = [p for p in t.paths if p.antibodies]
            with st.expander(f"{t.entry} — {t.reason}"
                             + (" · possible DSA" if leads else ""),
                             expanded=bool(leads)):
                if t.paths:
                    st.dataframe([{
                        "Path": p.route,
                        "Looked up": p.via,
                        "Serology": p.antigen or "—",
                        "Antibodies (MFI)": ", ".join(p.antibodies) or "none",
                    } for p in t.paths], width="stretch", hide_index=True)
                else:
                    st.caption("No other comparison path.")
                if leads:
                    st.warning("A path reaches an antibody above the cutoff. This "
                               "is a lead to review, not a call: the entry stays "
                               "indeterminate in the crossmatch.")
    st.caption("Antibodies are compared by the vendor's serologic names: the "
               "bead panel is defined in them and deceased donors are reported "
               "in serology. Molecular names are shown, not compared.")

    # --- eplet mismatch (HLAMatchmaker principle) -------------------------
    st.markdown("#### Antigen vs eplet mismatch (HLAMatchmaker-style)")
    em = None
    if not recipient_alleles:
        st.info("Enter the recipient's HLA typing above to compare eplets.")
    else:
        em = eplet_mismatch(donor, recipient)
        st.dataframe([
            {
                "Locus": r.locus,
                "Antigen MM": r.antigen_mismatches,
                "Eplet MM": r.eplet_mismatches,
                "Risk": r.risk,
                "Mismatched eplets": ", ".join(r.mismatched_eplets) or "—",
            }
            for r in em.loci
        ], width="stretch", hide_index=True)
        if em.unmapped_alleles:
            st.warning("No eplet data — affected loci are indeterminate: "
                       + md_safe(", ".join(em.unmapped_alleles)))
        st.markdown(
            '<p class="hint">A donor eplet counts as a mismatch only if the '
            'recipient carries it on none of their own same-class alleles. '
            'Eplet tables and risk cut-offs here are illustrative teaching '
            'data, not the HLA Eplet Registry; real use requires registry data '
            'and locally validated thresholds.</p>', unsafe_allow_html=True)

    # --- antibody epitope (eplet) analysis --------------------------------
    st.markdown("#### Antibody epitope (eplet) analysis")
    source = st.session_state.get("eplet_source", "none")
    table = (EPLETS if source == "demo"
             else st.session_state.get("eplet_table", ({}, []))[0] if source == "upload"
             else {})
    full = st.session_state.get("ab_full")
    if not table:
        st.info("Add an eplet table in Step 1 → Antibody results to analyse "
                "which eplets the positive beads share.")
    elif full is None or not full.antibodies:
        st.info("Import the antibody result file (the full bead list, negatives "
                "included) to run the eplet analysis.")
    else:
        beads, no_allele = beads_from_import(full)
        ea = eplet_antibody_analysis(beads, table, recipient_alleles, mfi_cutoff,
                                     alleles)
        if source == "demo":
            st.warning("Demo eplet table — illustrative only.")
        shown = [c for c in ea.candidates if c.consistent] + \
                [c for c in ea.candidates if not c.consistent]
        if shown:
            st.dataframe([{
                "Eplet": c.eplet,
                "Class": c.hla_class,
                "Explains": "✓" if c.explains else "",
                "Positive beads": f"{len(c.positive_beads)}: " + ", ".join(c.positive_beads),
                "Also on negative beads": ", ".join(c.negative_beads) or "—",
                "Weakest positive MFI": c.min_mfi,
            } for c in shown], width="stretch", hide_index=True)
        else:
            st.info("No positive bead carries an eplet foreign to the recipient.")
        if ea.unexplained:
            st.warning("Positive beads no consistent eplet explains (allele-"
                       "specific, or several eplets): "
                       + md_safe(", ".join(ea.unexplained)))
        if ea.donor_hits:
            st.markdown("**Donor alleles carrying an antibody eplet**")
            st.dataframe([{"Donor allele": a, "Eplet": e,
                           "Seen on positive beads": ", ".join(b)}
                          for a, e, b in ea.donor_hits],
                         width="stretch", hide_index=True)
        for label, items in (
                ("Beads without an allele name (vendor serology only), not analysed",
                 no_allele),
                ("Bead alleles missing from the eplet table, not analysed", ea.no_data),
                ("Recipient alleles missing from the table — their self eplets are "
                 "unknown, so a self eplet could be proposed", ea.self_missing),
                ("Donor entries without eplet data", ea.donor_no_data)):
            if items:
                st.caption(f"{label}: " + md_safe(", ".join(items)))
        st.markdown(
            '<p class="hint">Candidate = an eplet on a positive bead and on none of '
            'the recipient\'s own alleles. ✓ marks the fewest eplets, carried only '
            'by positive beads, that cover the positive panel. An eplet also on '
            'negative beads cannot alone explain the reactivity. An interpretation '
            'aid for review, not a call.</p>', unsafe_allow_html=True)

    # --- interpretation ---------------------------------------------------
    st.markdown("#### Interpretation")
    for line in interpret(result, score, transplant, relationship,
                          haplotypes, em):
        st.markdown(f'<p class="factline">• {line}</p>', unsafe_allow_html=True)
