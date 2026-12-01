"""
app.py — Streamlit web UI for the HLA virtual crossmatch engine.

Run locally:
    pip install -r requirements.txt
    streamlit run app.py

This file only builds the screen. All the real logic lives in hla_vxm.py and
is imported below — that separation (engine vs. UI) is exactly what reviewers
like to see. Synthetic data only; no PHI.
"""

import io

import streamlit as st

from hla_vxm import (
    Donor,
    Recipient,
    virtual_crossmatch,
    eplet_mismatch,
    unacceptable_antigens,
    load_antibodies_from_csv,
    parse_antibody_table,
    antibodies_for_crossmatch,
    extract_alleles,
    sniff_rows,
    rows_from_positions,
    parse_xponent_csv,
    parse_bead_map,
    normalize_well,
    beads_to_antibodies,
    run_qc,
    DEFAULT_MFI_CUTOFF,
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
with st.sidebar:
    st.header("Settings")
    mfi_cutoff = st.slider(
        "MFI cutoff for unacceptable antigens",
        min_value=500, max_value=15000, value=DEFAULT_MFI_CUTOFF, step=500,
        help="Antibody specificities at or above this MFI define the "
             "recipient's unacceptable antigens.")
    import_positives_only = st.checkbox(
        "Import positives only", value=True,
        help="Uncheck to import every bead and filter them on screen. "
             "Anything filtered out is still listed, never dropped silently.")
    st.divider()
    st.caption("Uploads are parsed in memory and never written to disk. "
               "Patient identifiers are not extracted. Use de-identified "
               "files.")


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
            rows.extend(rows_from_positions(words))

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


# --- defaults -------------------------------------------------------------
UPLOAD_TYPES = ["csv", "tsv", "txt", "xlsx", "pdf"]
DEFAULT_DONOR = "A*02:01\nA*24:02\nB*07:02\nB*08:01\nDRB1*03:01\nDQB1*02:01"
DEFAULT_ANTIBODIES = "B7,11200\nB5,9300\nDR7,6100\nA24,4200\nDQ2,3800\nB8,1500"
DEFAULT_RECIPIENT = ("A*01:01\nA*23:01\nB*44:02\nB*35:01\n"
                     "DRB1*01:01\nDRB1*15:01\nDQB1*06:02")
for key, default in (("donor_text", DEFAULT_DONOR),
                     ("antibody_text", DEFAULT_ANTIBODIES),
                     ("recipient_text", DEFAULT_RECIPIENT)):
    st.session_state.setdefault(key, default)


# --- step 1: load ---------------------------------------------------------
step("Step 1 — Load data from files (optional)")

tab_donor, tab_recipient, tab_ab, tab_raw = st.tabs(
    ["🧬  Donor typing", "🧬  Recipient typing",
     "🧪  Antibody results", "⚙️  Luminex raw (xPONENT)"])


def typing_tab(role: str, target_key: str, slug: str) -> None:
    """One uploader per party, so donor and recipient can never be confused."""
    st.markdown(f"### {role} HLA typing")
    st.markdown(
        '<p class="hint">Typing report or export — CSV, Excel or PDF. Every '
        'allele-shaped token (A*02:01, DRB1*03:01) is collected, whatever '
        'column it sits in.</p>', unsafe_allow_html=True)

    upload = st.file_uploader(f"{role} typing file", type=UPLOAD_TYPES,
                              key=f"{slug}_file")

    def parse(rows):
        st.session_state[f"{slug}_import"] = ("ok", extract_alleles(rows))

    state = import_file(upload, f"{slug}_import", parse, f"_{slug}_sig")
    if not state:
        return
    if state[0] == "error":
        st.error(state[1])
        return

    alleles = state[1]
    if not alleles:
        st.error("No alleles found. Expected typing in `A*02:01` format.")
        return

    st.success(f"**{len(alleles)}** alleles found")
    st.markdown('<div class="mono" style="font-size:1.1rem;line-height:1.7">'
                + " &nbsp; ".join(alleles) + "</div>", unsafe_allow_html=True)
    if st.button(f"Use as {role.lower()} typing", key=f"apply_{slug}",
                 type="primary"):
        st.session_state[target_key] = "\n".join(alleles)
        st.rerun()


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
                        [{"Row": a.source_row, "Specificity": a.specificity,
                          "MFI": a.mfi} for a in report.antibodies],
                        width="stretch", hide_index=True, height=260)
            with right:
                if converted:
                    st.markdown("**Serologic equivalents used for crossmatch**")
                    st.dataframe(
                        [{"Antigen": a.specificity, "MFI": a.mfi} for a in converted],
                        width="stretch", hide_index=True, height=260)

            if unconverted:
                st.warning(
                    "No serologic equivalent, so these cannot be compared to a "
                    "donor antigen and were left out: **"
                    + ", ".join(unconverted)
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
                st.session_state["antibody_text"] = "\n".join(
                    f"{a.specificity},{a.mfi}" for a in converted)
                st.rerun()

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
                                   + ", ".join(call.unconverted))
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
                        st.session_state["antibody_text"] = "\n".join(
                            f"{a.specificity},{a.mfi}" for a in call.antibodies)
                        st.rerun()

# --- step 2: review -------------------------------------------------------
step("Step 2 — Check the inputs")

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
    result = virtual_crossmatch(donor, recipient, mfi_cutoff)
    ua = unacceptable_antigens(recipient, mfi_cutoff)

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

    if result.hits:
        st.markdown("#### Donor-specific antibodies (DSA)")
        st.dataframe([
            {
                "Donor antigen": h.donor_antigen,
                "Antibody": f"anti-{h.matched_specificity}",
                "MFI": h.mfi,
                "Match": h.match_level,
            }
            for h in result.hits
        ], width="stretch", hide_index=True)
    else:
        st.info("No donor-specific antibodies above the cutoff.")

    if result.unmapped_alleles:
        st.warning("Unmapped alleles (indeterminate): "
                   + ", ".join(result.unmapped_alleles))

    # --- eplet mismatch (HLAMatchmaker principle) -------------------------
    st.markdown("#### Antigen vs eplet mismatch (HLAMatchmaker-style)")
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
                       + ", ".join(em.unmapped_alleles))
        st.markdown(
            '<p class="hint">A donor eplet counts as a mismatch only if the '
            'recipient carries it on none of their own same-class alleles. '
            'Eplet tables and risk cut-offs here are illustrative teaching '
            'data, not the HLA Eplet Registry; real use requires registry data '
            'and locally validated thresholds.</p>', unsafe_allow_html=True)
