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
import re
from dataclasses import dataclass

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
    eplet_mismatch_both,
    build_match_report,
    match_report_to_pdf,
    unacceptable_antigens,
    load_antibodies_from_csv,
    parse_antibody_table,
    antibodies_for_crossmatch,
    align_rows_to_header,
    cells_from_positions,
    trace_typing,
    vendor_name,
    EPLETS,
    beads_from_import,
    eplet_antibody_analysis,
    parse_eplet_table,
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
    compare_typing,
    assess_haplotypes,
    interpret,
    RELATIONSHIP_EXPECTATION,
    PROGRAMS,
    PROGRAM_GUIDES,
    program_transplant,
    cutoff_table_programs,
    SOT_LOCI,
    SOT_LOCI_EXTENDED,
    HSCT_LOCI_8,
    HSCT_LOCI_10,
    HSCT_LOCI_12,
    DEFAULT_MFI_CUTOFF,
    DEFAULT_BORDERLINE,
    BORDERLINE_POSITIVE,
    MfiCutoffs,
    parse_cutoff_table,
    borderline_antibodies,
    SerologyUnavailable,
    use_builtin_serology,
    use_imgt_serology,
    use_imgt_files,
    MacTable,
    download_mac_table,
    mac_table_from_upload,
    use_mac_table,
    mac_table,
    typing_groups,
    is_mac,
    build_typing_report,
    typing_report_to_pdf,
    split_samples,
    find_sample,
    review_screening,
    build_screening_report,
    screening_report_to_pdf,
    REFERENCES,
    REFERENCE_TOPICS,
    FP_LIKELY,
    FP_POSSIBLE,
    FP_SUPPORTED,
    FP_NOT_ASSESSED,
    DSA_ALLELE,
    DSA_EPLET,
    DSA_POSSIBLE,
    DSA_UNRESOLVED,
    DSA_QUESTIONABLE,
    DSA_NOT_EPLET,
    DSA_NOT_ALLELE,
    wmda_files_from_uploads,
    WMDA_FILES,
    serology_source,
    AntibodyImport,
    crossmatch_verdict,
    VERDICT_TEXT,
    build_report,
    report_to_pdf,
    report_to_xml,
    REFERENCE_KINDS,
    reference_store_dir,
    reference_memory_on,
    set_reference_memory,
    save_reference_files,
    load_reference_files,
    forget_reference_files,
    has_reference_files,
    KIT_VENDORS,
    VALUE_LABELS,
    ControlLimits,
    ControlCheck,
    CONTROL_PASS,
    CONTROL_REVIEW,
    CONTROL_NOT_CHECKED,
    DECISIONS,
    DECISION_POSITIVE,
    DECISION_UNRESOLVED,
    DECISION_EXCLUDED,
    DEFAULT_NC_BEAD_MAX,
    DEFAULT_PC_BEAD_MIN,
    DEFAULT_CHANGE_PCT,
    MIN_BEAD_COUNT,
    guess_control_wells,
    screening_run,
    screening_comments,
    final_antigens,
    screening_record_csv,
    parse_screening_record,
    compare_history,
    TREND_NEW,
    TREND_GONE,
    TREND_UP,
    TREND_DOWN,
    TREND_STABLE,
    TREND_NEGATIVE,
    TREND_NOT_BEFORE,
    TREND_NOT_NOW,
)

st.set_page_config(page_title="Open HLA vXM", page_icon="🧬",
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
  .flow { display:flex; align-items:stretch; gap:.4rem; flex-wrap:wrap;
          margin:.2rem 0 1rem; }
  .flow .arrow { align-self:center; opacity:.4; font-size:1.2rem; }
  .stage { flex:1 1 180px; border:1px solid rgba(128,128,128,.35);
           border-radius:10px; padding:.45rem .7rem; }
  .stage .t { display:block; font-size:.75rem; font-weight:700;
              letter-spacing:.08em; text-transform:uppercase; opacity:.6; }
  .stage .v { display:block; font-size:.98rem; margin-top:.1rem; }
  .stage.ok  { border-color:#1e7a4688; }
  .stage.warn{ border-color:#9a6700; background:#9a670012; }
  .stage.pos { border-color:#b3261e; background:#b3261e14; color:#b3261e; }
  .stage.neg { border-color:#1e7a46; background:#1e7a4614; color:#1e7a46; }
  .stage.ind { border-color:#9a6700; background:#9a670014; color:#9a6700; }
  .st-key-lab_comments textarea { font-family: inherit; font-size: 1rem !important; }
  p.ref { font-size:.88rem; margin:.1rem 0 .5rem; line-height:1.3; }
  /* screening review: reasons are the point, so they wrap instead of truncating */
  table.rev { border-collapse: collapse; width: 100%; font-size: .93rem; margin: .2rem 0 .6rem; }
  table.rev th, table.rev td { border-bottom: 1px solid rgba(128,128,128,.3);
              padding: .4rem .45rem; text-align: left; vertical-align: top; }
  table.rev th { font-size: .8rem; text-transform: uppercase; letter-spacing: .06em;
              opacity: .65; font-weight: 700; }
  table.rev td.n { text-align: right; font-variant-numeric: tabular-nums; white-space: nowrap; }
  table.rev td.b { white-space: nowrap; font-weight: 600; }
  table.rev .basis { font-size: .82rem; opacity: .8; }
  table.rev .basis a { color: inherit; }
  .tag { display:inline-block; padding: .08rem .5rem; border-radius: 99px; font-size: .8rem;
         font-weight: 700; white-space: nowrap; }
  .tag.likely { background:#b3261e1f; color:#c0392b; }
  .tag.possible { background:#d9822b24; color:#b36200; }
  .tag.supported { background:#1e7a461f; color:#1e7a46; }
  .tag.none { background:rgba(128,128,128,.15); }
  /* Stage tabs (Data · Review · Results · Reports · Reference) stay pinned
     under the header while the page scrolls. Only the bar in the keyed
     container: the nested tabs inside a stage scroll as usual. The elements
     between the app and the bar are transparent, so they inherit the theme's
     background (light or dark) and the pinned bar is opaque in both. */
  .stApp *:has(.st-key-stage_tabs), .stApp *:has(.st-key-screen_tabs),
  .st-key-stage_tabs, .st-key-screen_tabs,
  :is(.st-key-stage_tabs, .st-key-screen_tabs) > [data-testid="stTabs"],
  :is(.st-key-stage_tabs, .st-key-screen_tabs) > [data-testid="stTabs"] > div { background-color: inherit; }
  :is(.st-key-stage_tabs, .st-key-screen_tabs) > [data-testid="stTabs"] > div > [role="tablist"] {
    position: sticky; top: 3.75rem; z-index: 99;
    /* opaque theme background, with a faint tint laid over it */
    background-color: inherit;
    background-image: linear-gradient(rgba(128,128,128,.07), rgba(128,128,128,.07));
    display: flex; gap: .45rem; padding: .45rem; margin: .2rem 0 .6rem;
    border: 1px solid rgba(128,128,128,.22); border-radius: 16px;
    box-shadow: 0 6px 18px rgba(0,0,0,.07);
  }
  :is(.st-key-stage_tabs, .st-key-screen_tabs) > [data-testid="stTabs"] > div > [role="tablist"] > [role="tab"] {
    flex: 1 1 auto; justify-content: center;
    padding: .55rem .8rem; border-radius: 11px; cursor: pointer;
    color: inherit; opacity: .72;
    transition: background-color .15s ease, opacity .15s ease, box-shadow .2s ease;
  }
  :is(.st-key-stage_tabs, .st-key-screen_tabs) > [data-testid="stTabs"] > div > [role="tablist"] > [role="tab"] p {
    font-size: 1.15rem !important; font-weight: 650; letter-spacing: -.005em;
    white-space: nowrap; margin: 0;
  }
  :is(.st-key-stage_tabs, .st-key-screen_tabs) > [data-testid="stTabs"] > div > [role="tablist"] > [role="tab"]:hover {
    opacity: 1; background-color: rgba(128,128,128,.14);
  }
  :is(.st-key-stage_tabs, .st-key-screen_tabs) > [data-testid="stTabs"] > div > [role="tablist"] > [role="tab"][aria-selected="true"] {
    opacity: 1; color: #fff;
    background: linear-gradient(135deg, #d0465a 0%, #a6233a 100%);
    box-shadow: 0 4px 14px rgba(178,40,62,.35), inset 0 1px 0 rgba(255,255,255,.22);
  }
  :is(.st-key-stage_tabs, .st-key-screen_tabs) > [data-testid="stTabs"] > div > [role="tablist"] > [role="tab"]:focus-visible {
    outline: 2px solid #d0465a; outline-offset: 2px;
  }
  :is(.st-key-stage_tabs, .st-key-screen_tabs) > [data-testid="stTabs"] > div > [role="tablist"] > [role="tab"] > .react-aria-SelectionIndicator { display: none; }
  .tag.info { background:#1f6feb1f; color:#1f6feb; }
  .warnbox { border-left: 4px solid #d9822b; background:#d9822b14; padding:.5rem .75rem;
             border-radius: 6px; margin:.3rem 0 .5rem; font-size:.95rem; }
  .warnbox .basis { font-size:.82rem; opacity:.8; margin-top:.2rem; }
  .warnbox .basis a { color: inherit; }
  ul.guide { margin:.2rem 0 .4rem 1.1rem; padding:0; }
  ul.guide li { margin:.15rem 0; line-height:1.4; }
  /* workspace switch: three large segments, the active one in the brand red */
  .st-key-workspace_bar [data-testid="stButtonGroup"] button {
    min-height: 3rem; font-size: 1.08rem; font-weight: 650;
  }
  .st-key-workspace_bar [data-testid="stButtonGroup"] button[aria-checked="true"] {
    color: #fff !important; border-color: #a6233a !important;
    background: linear-gradient(135deg, #d0465a 0%, #a6233a 100%) !important;
  }
  .st-key-workspace_bar [data-testid="stButtonGroup"] button[aria-checked="true"] p { color: #fff; }
  .st-key-workspace_bar [data-testid="stButtonGroup"] button p { font-size: 1.05rem; }
  .st-key-final_list { border-color: #a6233a88 !important; }
  /* phones: a smaller bar that scrolls sideways instead of cutting tabs off */
  @media (max-width: 640px) {
    :is(.st-key-stage_tabs, .st-key-screen_tabs) > [data-testid="stTabs"] > div > [role="tablist"] { gap: .3rem; padding: .35rem; border-radius: 13px;
                      overflow-x: auto; scrollbar-width: none; }
    :is(.st-key-stage_tabs, .st-key-screen_tabs) > [data-testid="stTabs"] > div > [role="tablist"] > [role="tab"] { flex: 0 0 auto; padding: .45rem .75rem; }
    :is(.st-key-stage_tabs, .st-key-screen_tabs) > [data-testid="stTabs"] > div > [role="tablist"] > [role="tab"] p { font-size: 1.02rem !important; }
    .block-container { padding: 1rem .75rem 3rem; }
    [data-testid="stHeading"] h1, .stMarkdown h1 { font-size: 1.7rem !important; }
    [data-testid="stHeading"] h3, .stMarkdown h3 { font-size: 1.15rem !important; }
    .verdict { font-size: 1.7rem; padding: .8rem 1rem; }
    .flow .arrow { display: none; }
    .stage { flex: 1 1 45%; padding: .35rem .55rem; }
    .stage .v { font-size: .9rem; }
    .st-key-workspace_bar [data-testid="stButtonGroup"] button { min-height: 2.6rem; padding: .3rem .4rem; }
    .st-key-workspace_bar [data-testid="stButtonGroup"] button p { font-size: .88rem; }
    table.rev { font-size: .86rem; }
    table.rev td, table.rev th { padding: .3rem .3rem; }
  }
</style>
""", unsafe_allow_html=True)


# --- header ---------------------------------------------------------------
AUTHOR_NAME = "EunSang"
st.title("Open HLA vXM")
st.markdown(
    f'<p class="hint">{AUTHOR_NAME} · HLA informatics — <b>virtual crossmatch</b> '
    '(typing → serology → DSA, match grade, eplets) and <b>antibody screening</b> '
    '(single antigen bead runs: controls, false-positive review, the final '
    'positive list, history). Synthetic data only; no PHI.</p>',
    unsafe_allow_html=True)

# --- reference data: IPD-IMGT/HLA download -------------------------------
@st.cache_resource(show_spinner="Downloading the IPD-IMGT/HLA release "
                                "(first run only)...")
def install_imgt_release() -> str:
    """Fetch the latest IPD-IMGT/HLA release once per server process.

    Only called when no release is installed. A failure raises and is not
    cached, so a later rerun tries again.
    """
    return use_imgt_serology(update=True)


# --- workspace switch: two kinds of work share one set of reference data ---------
#   🧬 Virtual crossmatch — one donor against one recipient: typing, DSA,
#      match grade, eplets.
#   🧪 Antibody screening — one or many sera from a single antigen bead run:
#      controls, false-positive review, the final positive list, history.
#   ⚙ Reference data — the lab's files both of them read.
# All three are built on every run and the inactive two are hidden with CSS:
# a widget that is not built loses its value, and switching must lose nothing.
WORKSPACES = {"vxm": "🧬  Virtual crossmatch", "screen": "🧪  Antibody screening",
              "ref": "⚙  Reference data"}
st.session_state.setdefault("workspace", "vxm")


def _keep_workspace() -> None:
    """A segmented control can be clicked off; keep the last workspace then."""
    if st.session_state.get("workspace") not in WORKSPACES:
        st.session_state["workspace"] = st.session_state.get("_last_workspace", "vxm")
    st.session_state["_last_workspace"] = st.session_state["workspace"]


def go_to(workspace: str) -> None:
    st.session_state["workspace"] = st.session_state["_last_workspace"] = workspace


with st.container(key="workspace_bar"):
    st.segmented_control("Workspace", list(WORKSPACES), format_func=WORKSPACES.get,
                         key="workspace", on_change=_keep_workspace,
                         label_visibility="collapsed", width="stretch")
workspace = st.session_state.get("workspace") or "vxm"
st.markdown("<style>" + "".join(
    f".st-key-ws_{name}{{display:none !important}}" for name in WORKSPACES
    if name != workspace)
    + ("" if workspace == "vxm" else ".st-key-case_box{display:none !important}")
    + "</style>", unsafe_allow_html=True)

# --- settings: in pop-overs at the top, so they are reachable on a phone -----------
#   🏥 Program   — both workspaces: HSCT or the organ. It sets the comparison
#                  convention and selects that program's cutoffs and guidance.
#   🎚 Cutoff    — both workspaces, kept PER PROGRAM (SOPs differ).
#   🧬 Case      — vXM only: relationship, match grade, DQ/DP mode, import.
_state = st.session_state
_state.setdefault("program", "kidney")
_program_now = _state["program"] if _state["program"] in PROGRAMS else "kidney"
_case_kind = _state.get("grade_hsct", "10/10") if _program_now == "hsct" \
    else _state.get("grade_sot", "A, B, DR")
program_col, analysis_col, case_col = st.columns([1.15, 1.25, 1.0],
                                                 vertical_alignment="center")
with program_col:
    with st.popover(f"🏥  {PROGRAMS[_program_now].split(' (')[0]}", width="stretch",
                    help="Transplant program, for both workspaces"):
        program = st.radio(
            "Transplant program", list(PROGRAMS), key="program",
            format_func=PROGRAMS.get,
            help="HSCT compares alleles in both directions (graft-versus-host and "
                 "host-versus-graft) because the graft carries a donor immune "
                 "system; a solid organ counts antigen mismatches in the "
                 "host-versus-graft direction only. Each program keeps its own MFI "
                 "cutoff and borderline zone, and the guidance and report follow it.")
        st.caption("The cutoff (🎚), the cutoff table's Program rows, the "
                   "checklist and both reports follow this choice.")
transplant = program_transplant(program)

# Each program keeps its own cutoff and zone. A slider that is not on screen
# loses its value, so the values live in a plain dict and seed the slider.
_cutoffs_by_program = _state.setdefault("_program_cutoffs", {})
_mine = _cutoffs_by_program.setdefault(
    program, {"cutoff": DEFAULT_MFI_CUTOFF, "zone": round(DEFAULT_BORDERLINE * 100)})
for _name, _value in (("cutoff", _mine["cutoff"]), ("zone", _mine["zone"])):
    if f"{_name}_{program}" not in _state:
        _state[f"{_name}_{program}"] = _value
_table_now = _state.get("cutoff_source", "none") != "none"
_short = PROGRAMS[program].split(" (")[0]
with analysis_col:
    with st.popover(f"🎚  MFI {_state[f'cutoff_{program}']}"
                    + (" + table" if _table_now else "")
                    + (f" · ±{_state[f'zone_{program}']}%" if _state[f'zone_{program}'] else ""),
                    width="stretch", help=f"Cutoff for {_short}, used by both workspaces"):
        st.markdown(f"**{html.escape(PROGRAMS[program])}**")
        default_cutoff = st.slider(
            "MFI cutoff", key=f"cutoff_{program}",
            min_value=500, max_value=15000, step=500,
            help="A bead at or above this value is positive; in the crossmatch the "
                 "positives are the recipient's unacceptable antigens. A per-locus "
                 "table in ⚙ Reference data overrides it for the loci it lists. "
                 "Each program keeps its own value.")
        borderline_pct = st.slider(
            "Borderline zone (± % of the cutoff)", min_value=0, max_value=50,
            step=5, key=f"zone_{program}",
            help="Beads this close to their cutoff are marked BORDERLINE for review. "
                 "It never changes a call: above the cutoff is still positive. A "
                 "donor-specific antibody just under the cutoff is listed instead "
                 "of passing silently. 0 turns the zone off.")
        _mine.update(cutoff=default_cutoff, zone=borderline_pct)
        others = [f"{PROGRAMS[k].split(' (')[0]} {v['cutoff']}"
                  + (f" ±{v['zone']}%" if v["zone"] else "")
                  for k, v in _cutoffs_by_program.items() if k != program]
        if others:
            st.caption("Other programs: " + " · ".join(others))
        if st.button("Use these values for every program", key="cutoff_all",
                     width="stretch"):
            for _key in PROGRAMS:
                _cutoffs_by_program[_key] = dict(_mine)
                if _key != program:          # re-seeded from the dict when shown
                    _state.pop(f"cutoff_{_key}", None)
                    _state.pop(f"zone_{_key}", None)
            st.toast("Copied to every program.")
        st.caption("A per-locus table (your SOP), optionally with a Program column, "
                   "is set in ⚙ Reference data.")

with case_col.container(key="case_box"):
    with st.popover(f"🧬  {_case_kind}", width="stretch",
                    help="Case settings for the virtual crossmatch"):
        relationship = st.selectbox(
            "Donor relationship", list(RELATIONSHIP_EXPECTATION), key="relationship",
            format_func=str.capitalize,
            help="A stated relationship is checked against the haplotype sharing "
                 "the typings actually show.")
        if transplant == "hsct":
            grade = st.radio("Match grade", ["8/8", "10/10", "12/12"], index=1,
                             horizontal=True, key="grade_hsct")
            match_loci = {"8/8": HSCT_LOCI_8, "10/10": HSCT_LOCI_10,
                          "12/12": HSCT_LOCI_12}[grade]
            match_level = "allele"
        else:
            grade = st.radio("Loci compared", ["A, B, DR", "A, B, C, DR, DQ"],
                             index=0, horizontal=True, key="grade_sot")
            match_loci = SOT_LOCI if grade == "A, B, DR" else SOT_LOCI_EXTENDED
            match_level = "antigen"
        chain_mode = st.radio(
            "DQ / DP antibodies", ["separate", "complex"], key="chain_mode",
            format_func={"separate": "Each chain separately",
                         "complex": "Heterodimer (both chains)"}.get,
            help="Labs differ. SEPARATE: DQA1, DQB1, DPA1 and DPB1 are each "
                 "compared on their own; a DQA1*05:01/DQB1*02:01 bead counts for "
                 "both chains. HETERODIMER: when the antibody's molecular name gives "
                 "both chains, it is one antigen and the donor must carry both "
                 "(cis or trans). Without a molecular name only the vendor's "
                 "serology is known, so both options read it the same way.")
        import_positives_only = st.checkbox(
            "Import positives only", value=True, key="positives_only",
            help="Uncheck to import every bead and filter them on screen. "
                 "Anything filtered out is still listed, never dropped silently.")

with st.sidebar:
    st.markdown("### Reference data in use")
    reference_status = st.container()      # filled once the files are loaded
    st.divider()
    if os.environ.get("HLA_VXM_DESKTOP"):
        st.caption("🖥 **Desktop app** — running on this computer only "
                   "(127.0.0.1). Patient files are not sent anywhere; the "
                   "network is used only for the reference downloads you ask for.")
    st.caption(f"{_engine.SOFTWARE} · [source & downloads]"
               "(https://github.com/bluebut11-EO/hla_vxm)")
    st.caption("Patient files are parsed in memory and never written to disk. "
               "Identifiers you type are used only to check that a file "
               "belongs to that person; nothing is read out of the file, "
               "saved, logged or exported.")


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
# DQ2 sits in the borderline zone above 3000 and B8 just under it, so the
# example shows both marks with the default cutoff and +/-20 % zone.
DEFAULT_ANTIBODIES = "B7,11200\nB5,9300\nDR7,6100\nA24,4200\nDQ2,3400\nB8,2700"
DEFAULT_RECIPIENT = ("A*01:01\nA*23:01\nB*44:02\nB*35:01\n"
                     "DRB1*01:01\nDRB1*15:01\nDQB1*06:02")
DEMO_INPUTS = {"donor_text": ("Donor typing", DEFAULT_DONOR),
               "antibody_text": ("Recipient antibodies", DEFAULT_ANTIBODIES),
               "recipient_text": ("Recipient typing", DEFAULT_RECIPIENT)}
for key, (_, default) in DEMO_INPUTS.items():
    st.session_state.setdefault(key, default)


_MD_SPECIAL = re.compile(r"([\\`*_\[\]()!<>#|~$])")


def md_safe(text: str) -> str:
    """Escape Markdown and HTML control characters in file or typed text.

    Not only '*' (A*02:01 would turn italic): a cell such as
    "![](https://…)" in an uploaded file must stay text, or the browser
    fetches an outside URL the moment the list is shown.
    """
    return _MD_SPECIAL.sub(r"\\\1", str(text))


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


# --- identifiers and typing files ------------------------------------------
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



def entries(key: str) -> list[str]:
    """Non-empty lines of one input box."""
    return [line.strip() for line in st.session_state.get(key, "").splitlines()
            if line.strip()]


def hint(text: str) -> None:
    st.markdown(f'<p class="hint">{text}</p>', unsafe_allow_html=True)


# --- reference files kept for the session (and, opt-in, on this computer) -----

DESKTOP = bool(os.environ.get("HLA_VXM_DESKTOP"))
REF_DIR = reference_store_dir() if DESKTOP else ""


class StoredFile:
    """A kept reference file, shaped like Streamlit's UploadedFile."""

    def __init__(self, name: str, data: bytes):
        self.name, self._data, self.size = name, data, len(data)

    def getvalue(self) -> bytes:
        return self._data


def remembering() -> bool:
    """Desktop app with "Remember on this computer" ticked. Never on the web:
    a hosted server is shared by every user."""
    return DESKTOP and reference_memory_on(REF_DIR)


def remembered(kind: str) -> int:
    """1 when this kind has a copy saved on this computer: a new session then
    opens that source on "upload", so the saved copy is used straight away."""
    return int(remembering() and has_reference_files(kind, REF_DIR))


def reference_hidden(kind: str) -> None:
    """Note that this kind's uploader is off screen this run."""
    st.session_state[f"_ref_shown_{kind}"] = False


def kept_reference(kind: str, uploaded) -> list[StoredFile]:
    """The files in use for one kind of reference data.

    A file_uploader forgets its files when it leaves the screen (the source
    switched away and back), and a reload starts a new session. So: this
    run's upload wins; otherwise the copy kept for this session; otherwise,
    on the desktop app with remembering on, the copy saved on this computer.
    Removing the file in the uploader (x) clears the kept and saved copies.
    """
    state = st.session_state
    if uploaded is not None and not isinstance(uploaded, list):
        uploaded = [uploaded]
    files = [StoredFile(f.name, f.getvalue()) for f in uploaded or []]
    shown_before = state.get(f"_ref_shown_{kind}", False)
    had_files = state.get(f"_ref_had_{kind}", False)
    state[f"_ref_shown_{kind}"] = True
    state[f"_ref_had_{kind}"] = bool(files)
    if files:
        state[f"_ref_kept_{kind}"] = files
        if remembering():
            save_reference_files(kind, [(f.name, f.getvalue()) for f in files], REF_DIR)
        return files
    if shown_before and had_files:          # removed with the uploader's x
        state.pop(f"_ref_kept_{kind}", None)
        if remembering():
            forget_reference_files(kind, REF_DIR)
        return []
    kept = state.get(f"_ref_kept_{kind}")
    where = "kept from earlier in this session"
    if not kept and remembering():
        kept = [StoredFile(n, d) for n, d in load_reference_files(kind, REF_DIR)]
        state[f"_ref_kept_{kind}"] = kept
        where = "saved on this computer"
    if not kept:
        return []
    note, clear = st.columns([5, 1], vertical_alignment="center")
    note.caption("Using " + md_safe(", ".join(f.name for f in kept))
                 + f" — {where}. Upload to replace.")
    if clear.button("Remove", key=f"_ref_clear_{kind}"):
        state.pop(f"_ref_kept_{kind}", None)
        if remembering():
            forget_reference_files(kind, REF_DIR)
        st.rerun()
    return kept


# ===========================================================================
# Layout: three workspaces, each built on every run (see WORKSPACES above).
#   🧬 vXM:        status strip, then ① Data → ② Review → ③ Results → ④ Reports
#   🧪 screening:  status strip, sample picker, then
#                  ① Run & controls → ② Bead review → ③ History → ④ Report
#   ⚙ Reference data is filled FIRST in code, although it is its own
#   workspace, because every other stage reads it.
# ===========================================================================
ws_vxm = st.container(key="ws_vxm")
ws_screen = st.container(key="ws_screen")
ws_ref = st.container(key="ws_ref")
with ws_vxm:
    status_strip = st.container()
    vxm_guide = st.container()               # 🏥 what to check for this program
    # The keyed container lets the CSS above pin THIS tab bar (not the nested
    # ones) to the top of the window while the page scrolls.
    with st.container(key="stage_tabs"):
        tab_data, tab_review, tab_results, tab_report = st.tabs(
            ["①  Data", "②  Review", "③  Results", "④  Reports"])
with ws_screen:
    screen_status = st.container()
    screen_guide = st.container()
    screen_picker = st.container()
    with st.container(key="screen_tabs"):
        sc_run, sc_review, sc_history, sc_report = st.tabs(
            ["①  Run & controls", "②  Bead review", "③  History", "④  Report"])


# --- ⚙ reference data ---------------------------------------------------------

def serology_reference() -> None:
    st.markdown("#### Serology — allele → antigen")
    choice = st.radio(
        "Serology source", ["imgt", "upload", "builtin"], key="serology_choice",
        index=remembered("wmda"),
        horizontal=True,
        format_func={"imgt": "IPD-IMGT/HLA (installed release)",
                     "upload": "IPD-IMGT/HLA (upload WMDA files)",
                     "builtin": "Built-in demo table"}.get,
        help="Every donor allele is converted to its serologic antigen with "
             "this source before it is compared with the antibody list.")
    if choice != "upload":
        reference_hidden("wmda")
    if choice == "upload":
        files = st.file_uploader(
            "WMDA files, or a .zip of the release's wmda folder",
            type=["txt", "zip"], accept_multiple_files=True, key="wmda_files")
        hint("Needed: " + ", ".join(WMDA_FILES) + " — the <b>wmda/</b> folder of "
             "an IPD-IMGT/HLA release your laboratory has validated. Public "
             "reference files: they are held in a temporary folder only while "
             "they are read.")
        files = kept_reference("wmda", files)
        try:
            found = wmda_files_from_uploads([(f.name, f.getvalue()) for f in files])
        except Exception as exc:  # noqa: BLE001 — a damaged zip, shown to the user
            st.error(f"Could not read the upload: {exc}")
            found = {}
        missing = [name for name in WMDA_FILES if name not in found]
        if missing:
            use_builtin_serology()
            if files:
                st.warning("Still missing: " + ", ".join(missing)
                           + ". The built-in demo table is used until all four "
                             "are loaded.")
            else:
                st.info("Upload the four files. The built-in demo table is used "
                        "until then.")
        else:
            try:
                use_imgt_files(found)
            except SerologyUnavailable as exc:
                st.error(f"{exc}. Using the built-in demo table.")
                use_builtin_serology()
    elif choice == "imgt":
        try:
            use_imgt_serology()
        except SerologyUnavailable:
            # No release on disk yet - typical on a fresh cloud deployment,
            # where nobody can run `hla-sero update`. Download once.
            try:
                install_imgt_release()
            except SerologyUnavailable as exc:
                st.warning(f"{exc}. Falling back to the built-in table.")
                use_builtin_serology()
    else:
        use_builtin_serology()
    st.success(f"Active: **{serology_source()}**")


def eplet_reference() -> tuple[dict, str]:
    """The eplet table chosen by the lab, and how to describe it."""
    st.markdown("#### Eplet table — allele → eplets")
    hint("From the HLA Eplet Registry, supplied by your laboratory: one row per "
         "allele (<span class='mono'>A*02:01 | 62GE 107W …</span>) or one row "
         "per allele/eplet pair. Used by the eplet mismatch and the antibody "
         "epitope analysis.")
    source = st.radio(
        "Eplet table", ["none", "upload", "demo"], horizontal=True,
        index=remembered("eplet"),
        format_func={"none": "None", "upload": "Upload",
                     "demo": "Illustrative demo (not for clinical use)"}.get,
        key="eplet_source")
    if source != "upload":
        reference_hidden("eplet")
    if source == "upload":
        kept = kept_reference("eplet", st.file_uploader(
            "Eplet table file", type=UPLOAD_TYPES, key="eplet_file"))
        if not kept:
            return {}, "none"
        eplet_file = kept[0]
        signature = (eplet_file.name, eplet_file.size)
        if st.session_state.get("_eplet_sig") != signature:
            try:
                st.session_state["eplet_table"] = parse_eplet_table(read_rows(eplet_file))
            except ValueError as exc:
                st.session_state["eplet_table"] = ({}, [str(exc)])
            st.session_state["_eplet_sig"] = signature
        table, bad = st.session_state["eplet_table"]
        st.success(f"**{len(table)}** alleles with eplets read")
        if bad:
            with st.expander(f"{len(bad)} rows not understood"):
                st.write("\n".join(f"- {md_safe(b)}" for b in bad[:200]))
        return table, f"uploaded: {eplet_file.name} ({len(table)} alleles)"
    if source == "demo":
        st.warning("The demo table is a small invented teaching set. It is not "
                   "the Eplet Registry and must not be used for a patient.")
        return EPLETS, "illustrative demo table"
    return {}, "none"


# A SYNTHETIC example of a lab's per-locus cutoff table: the values only show
# the format. Real cutoffs come from the laboratory's SOP and validation.
# Illustrative values that only show the format (a Program column is optional;
# blank or "All" = every program, "Solid organ" = every program but HSCT).
CUTOFF_EXAMPLE = ("Program,Locus,MFI cutoff\n"
                  "All,A,2000\nAll,B,2000\nAll,C,3000\n"
                  "All,DR,3000\nAll,DR51/52/53,4000\n"
                  "All,DQ,5000\nAll,DQA1,5000\n"
                  "All,DP,4000\nAll,DPA1,4000\n"
                  "HSCT,Default,2000\nHSCT,DP,2000\n"
                  "Solid organ,Default,3000\n")


def cutoff_reference() -> tuple[dict[str, int], str]:
    """The lab's MFI cutoff per locus for this program, and how to describe it."""
    st.markdown("#### MFI cutoff per locus (optional)")
    hint("Your SOP's cutoff for each locus: two columns, locus and MFI "
         "(<span class='mono'>A | 2000</span>, <span class='mono'>DQ | 5000</span>). "
         "Accepted: A, B, C (Cw), DR, DR51/52/53, DQ, DQA1, DP, DPA1, Class I, "
         "Class II, Default. A locus not in the table uses the cutoff set at the top (🎚). "
         "An optional <b>Program</b> column gives each program its own rows "
         "(HSCT, Kidney, Liver, Heart, Lung, Pancreas, Intestine; <i>Solid organ</i> = "
         "all but HSCT; blank or <i>All</i> = every program). The more specific row wins.")
    source = st.radio(
        "Cutoff", ["none", "upload", "example"], horizontal=True,
        index=remembered("cutoff"),
        format_func={"none": "One cutoff (🎚 at the top)", "upload": "Upload a table",
                     "example": "Example table (illustrative)"}.get,
        key="cutoff_source")
    if source != "upload":
        reference_hidden("cutoff")
    if source == "none":
        return {}, ""
    if source == "upload":
        kept = kept_reference("cutoff", st.file_uploader(
            "Cutoff table file", type=UPLOAD_TYPES, key="cutoff_file"))
        if not kept:
            st.download_button("Download a template (CSV)", CUTOFF_EXAMPLE,
                               "mfi_cutoff_template.csv", "text/csv")
            return {}, ""
        cutoff_file = kept[0]
        signature = (cutoff_file.name, cutoff_file.size)
        if st.session_state.get("_cutoff_sig") != signature:
            try:
                st.session_state["cutoff_rows"] = (read_rows(cutoff_file), "")
            except ValueError as exc:
                st.session_state["cutoff_rows"] = ([], str(exc))
            st.session_state["_cutoff_sig"] = signature
        rows, error = st.session_state["cutoff_rows"]
        label = f"uploaded: {cutoff_file.name}"
    else:
        rows, error = sniff_rows(CUTOFF_EXAMPLE), ""
        label = "example table (illustrative, not an SOP)"
        st.warning("Example values that only show the format. Use your "
                   "laboratory's validated cutoffs for a patient.")
    # Parsed for the program chosen at the top: a cheap step, so a change of
    # program never shows another program's cutoffs.
    table, problems = parse_cutoff_table(rows, program)
    if error:
        problems = [error] + problems
    named = cutoff_table_programs(rows)
    if named:
        label += f" ({PROGRAMS[program].split(' (')[0]} rows)"
        st.caption("Programs in this table: " + ", ".join(
            "Solid organ" if k == "solid" else PROGRAMS[k].split(" (")[0] for k in named)
            + f". Showing the cutoffs for **{PROGRAMS[program]}**.")
    if not table:
        st.error("No locus cutoffs found in that file"
                 + (f" for {PROGRAMS[program]}." if named else "."))
    else:
        st.dataframe([{"Locus": k, "MFI cutoff": v} for k, v in table.items()],
                     hide_index=True, width=320)
    for problem in problems:
        st.warning(md_safe(problem))
    return table, label


def bead_lot_reference():
    """The kit, its lot, and the lot file (bead region → specificity).

    Returns (bead map or None, lot-file label, kit settings dict)."""
    st.markdown("#### Single antigen bead kit and lot")
    hint("The kit in use and its lot. The lot file ships with each kit lot and "
         "belongs to the laboratory that bought it; it is never bundled here. It "
         "names the bead regions of an xPONENT raw run (🧪 Antibody screening). "
         "Kit, lot and instrument are written on every screening report and record, "
         "because MFI is not comparable across them.")
    vendor_col, lot_col, inst_col = st.columns([1.4, 1, 1])
    vendor = vendor_col.selectbox("Kit", KIT_VENDORS, key="kit_vendor")
    lot = lot_col.text_input("Lot number", key="kit_lot", placeholder="as on the kit")
    instrument = inst_col.text_input("Instrument", key="kit_instrument",
                                     placeholder="e.g. LABScan 200, FLEXMAP 3D")
    kit = {"Kit": vendor, "Lot": lot.strip(), "Instrument": instrument.strip()}
    kept = kept_reference("lot", st.file_uploader("Bead lot file", type=UPLOAD_TYPES,
                                                  key="lot_file"))
    if not kept:
        return None, "none", kit
    lot_file = kept[0]
    signature = (lot_file.name, lot_file.size)
    if st.session_state.get("_lot_sig") != signature:
        try:
            st.session_state["bead_map"] = ("ok", parse_bead_map(read_rows(lot_file)))
        except ValueError as exc:
            st.session_state["bead_map"] = ("error", str(exc))
        st.session_state["_lot_sig"] = signature
    status, value = st.session_state["bead_map"]
    if status == "error":
        st.error(value)
        return None, "none", kit
    if not value.specificities:
        st.error("No bead regions and specificities found in the lot file.")
        return None, "none", kit
    st.success(f"**{len(value.specificities)}** bead regions mapped · NC bead "
               f"{', '.join(map(str, sorted(value.negative_control))) or 'not named'} · "
               f"PC bead {', '.join(map(str, sorted(value.positive_control))) or 'not named'}")
    return value, f"{lot_file.name} ({len(value.specificities)} regions)", kit


@st.cache_resource(ttl=24 * 3600, show_spinner="Downloading the NMDP code table…")
def nmdp_codes_download() -> MacTable:
    """The current NMDP table, fetched at most once a day per server.

    cache_resource, not cache_data: the table is large, and cache_data would
    pickle a fresh copy of it on every rerun. Shared read-only by all sessions.
    """
    return download_mac_table()


def mac_reference() -> None:
    st.markdown("#### NMDP allele codes — code → alleles")
    hint("NMDP multiple allele codes (A*02:AB = A*02:01/02:02). NMDP adds codes "
         "continuously and never changes an issued one, so an older table is "
         "incomplete, not wrong: a newer code reads as unknown and is flagged.")
    choice = st.radio(
        "NMDP code table", ["none", "download", "upload"], horizontal=True,
        index=2 * remembered("mac"),
        key="mac_choice",
        format_func={"none": "None", "download": "Latest from NMDP (refreshed daily)",
                     "upload": "Upload numer.v3 (.zip / .txt)"}.get)
    table = None
    if choice != "upload":
        reference_hidden("mac")
    if choice == "download":
        # Nothing is fetched until the user asks: the table is large, and a
        # download on every first page view slowed and crashed the hosted app.
        # A failure is remembered for the session, so reruns do not each wait
        # for the network; "Retry" clears it.
        failed = st.session_state.get("_mac_download_failed")
        if not st.session_state.get("_mac_download_requested"):
            hint("The NMDP table is large (it lists every code ever issued); "
                 "it is downloaded once and shared until the next day.")
            if st.button("Download the NMDP code table"):
                st.session_state["_mac_download_requested"] = True
                st.rerun()
        elif not failed:
            try:
                table = nmdp_codes_download()
            except Exception as exc:  # noqa: BLE001 — offline, blocked, server down
                failed = st.session_state["_mac_download_failed"] = type(exc).__name__
        if failed:
            st.warning(f"Could not reach NMDP ({failed}). Upload the file instead "
                       "(numer.v3.zip from NMDP's MAC page), or retry.")
            if st.button("Retry download"):
                st.session_state.pop("_mac_download_failed", None)
                st.rerun()
    elif choice == "upload":
        kept = kept_reference("mac", st.file_uploader(
            "numer.v3.zip or numer.v3.txt", type=["zip", "txt"], key="mac_file"))
        upload = kept[0] if kept else None
        if upload is not None:
            signature = (upload.name, upload.size)
            if st.session_state.get("_mac_sig") != signature:
                try:
                    st.session_state["mac_upload"] = mac_table_from_upload(
                        upload.name, upload.getvalue())
                except Exception as exc:  # noqa: BLE001 — damaged file
                    st.session_state["mac_upload"] = None
                    st.error(f"Could not read the file: {exc}")
                st.session_state["_mac_sig"] = signature
            table = st.session_state.get("mac_upload")
    use_mac_table(table)
    if table and table.size:
        st.success(table.label)
    elif choice != "none" and table is not None:
        st.error("No codes found in that file.")


with ws_ref:
    st.markdown("### Reference data")
    hint("Files the laboratory keeps and reuses from case to case. They are "
         "reference files, not patient data. They stay in use while this page "
         "is open, also when you switch a source away and back; a reload or a "
         "new window starts empty"
         + (", unless they are remembered on this computer (below)" if DESKTOP
            else " (the web app keeps nothing on its server)")
         + ". The sidebar (☰ on a phone) shows what is active. Both workspaces "
           "read these: a bead lot file and eplet table of the same kit lot serve "
           "the screening and the crossmatch alike.")
    if DESKTOP:
        remember = st.checkbox(
            "Remember these reference files on this computer",
            value=reference_memory_on(REF_DIR), key="ref_remember")
        if remember != reference_memory_on(REF_DIR):
            set_reference_memory(REF_DIR, remember)
            if remember:
                for kind in REFERENCE_KINDS:
                    kept = st.session_state.get(f"_ref_kept_{kind}")
                    if kept:
                        save_reference_files(
                            kind, [(f.name, f.getvalue()) for f in kept], REF_DIR)
        hint("WMDA, eplet, NMDP, bead-lot and cutoff files only — never patient files. "
             "Saved in <span class='mono'>" + html.escape(REF_DIR) + "</span>; "
             "unticking deletes the saved copies.")
    with st.container(border=True):
        serology_reference()
    with st.container(border=True):
        eplet_table, eplet_label = eplet_reference()
    with st.container(border=True):
        cutoff_table, cutoff_label = cutoff_reference()
    with st.container(border=True):
        mac_reference()
    with st.container(border=True):
        bead_map, bead_lot_label, kit_info = bead_lot_reference()

# Every stage below compares MFI through this one object.
mfi_cutoff = MfiCutoffs.from_table(cutoff_table, default_cutoff,
                                   borderline_pct / 100, cutoff_label)


def cutoff_text() -> str:
    """'MFI ≥ 3000', or 'MFI ≥ the locus cutoff' with a cutoff table."""
    return ("MFI ≥ the locus cutoff" if mfi_cutoff.per_locus
            else f"MFI ≥ {mfi_cutoff.default}")

with reference_status:
    st.markdown(
        f'<p class="ref"><b>Program</b><br>{html.escape(PROGRAMS[program])}</p>'
        '<p class="ref"><b>MFI cutoff</b> (this program)<br>'
        + (f"{len(mfi_cutoff.by_locus)} loci from the table, others "
           f"{mfi_cutoff.default}<br>{html.escape(cutoff_label)}"
           if mfi_cutoff.per_locus else str(mfi_cutoff.default))
        + f'<br>borderline {html.escape(mfi_cutoff.zone_text())}</p>',
        unsafe_allow_html=True)
    st.markdown(
        f'<p class="ref"><b>Serology</b><br>{html.escape(serology_source())}</p>'
        f'<p class="ref"><b>Eplet table</b><br>{html.escape(eplet_label)}</p>'
        f'<p class="ref"><b>NMDP codes</b><br>'
        f'{f"{mac_table().size:,} codes" if mac_table() else "none"}</p>'
        f'<p class="ref"><b>Kit and lot</b><br>{html.escape(kit_info["Kit"])}'
        f'{" · lot " + html.escape(kit_info["Lot"]) if kit_info["Lot"] else ""}<br>'
        f'lot file: {f"{len(bead_map.specificities)} regions" if bead_map else "none"}</p>',
        unsafe_allow_html=True)
    st.button("Open ⚙ Reference data", on_click=go_to, args=("ref",),
              key="sidebar_ref", width="stretch")


# --- ① data ---------------------------------------------------------------------

def antibody_file_tab() -> None:
    st.markdown("### Recipient antibody results")
    hint("Luminex single-antigen-bead export or an LIS final report — CSV, Excel "
         "or PDF. A header row is used when one is recognised; otherwise columns "
         "are detected by content. Class I and Class II lists printed side by "
         "side are both read.")
    ab_file = st.file_uploader("Antibody result file", type=UPLOAD_TYPES,
                               key="ab_file")

    def parse_antibodies(rows):
        # "Positives only" keeps the borderline zone under the cutoff too, so a
        # bead just below it can still be listed as near the cutoff.
        cutoff = mfi_cutoff.lowered() if import_positives_only else None
        st.session_state["ab_import"] = ("ok", parse_antibody_table(rows, cutoff))
        # The eplet analysis needs every bead, negatives included.
        st.session_state["ab_full"] = parse_antibody_table(rows, None)

    state = import_file(ab_file, "ab_import", parse_antibodies, "_ab_sig")
    if not state:
        return
    if state[0] == "error":
        st.error(state[1])
        return
    report = state[1]
    if report.method == "none":
        st.error("No specificity and MFI columns found. Check the file layout.")
        return
    source = (f"columns **{report.columns[0]}** / **{report.columns[1]}**"
              if report.columns else "no header — columns detected by content")
    st.success(f"**{len(report.antibodies)}** results read — {source}")

    converted, unconverted = antibodies_for_crossmatch(report)
    left, right = st.columns([3, 2])
    with left:
        st.markdown("**As reported**")
        if report.antibodies:
            st.dataframe(
                [{"Row": a.source_row, "Specificity": a.label, "MFI": a.mfi}
                 for a in report.antibodies],
                width="stretch", hide_index=True, height=260)
    with right:
        st.markdown("**Compared with the donor**")
        if converted:
            st.dataframe(
                [{"Target": vendor_name(a.specificity), "MFI": a.mfi}
                 for a in converted],
                width="stretch", hide_index=True, height=260)
    st.caption("Antibodies are compared by the vendor's serologic name, not the "
               "molecular name. DP / DQA names have no WHO serology and are "
               + md_safe("compared at the first field (DP23 → every DPB1*23)."))
    if unconverted:
        st.warning(
            "No serologic equivalent, so these cannot be compared to a donor "
            "antigen and were left out: **" + md_safe(", ".join(unconverted))
            + "** — kept in the list they would match nothing, which reads as a "
              "negative crossmatch.")
    if report.skipped:
        with st.expander(f"{len(report.skipped)} rows not imported"):
            st.dataframe(
                [{"Row": s.source_row, "Reason": s.reason, "Content": s.content}
                 for s in report.skipped],
                width="stretch", hide_index=True)
    if converted and st.button("Use as recipient antibodies →", key="apply_ab",
                               type="primary"):
        st.session_state["panel"] = st.session_state.get("ab_full")
        apply_input("antibody_text", "\n".join(
            f"{a.specificity},{a.mfi}" for a in converted))


with tab_data:
    hint("Load this case's files. Each <b>Use as … →</b> button sends what was "
         "read to <b>② Review</b>, where it can be checked and edited.")
    with st.expander("🔒  Patient identifiers — used for matching only, never "
                     "stored or exported", expanded=False):
        hint("A report file can hold several patients. Type the identifiers of "
             "the person you mean and only the matching report is used. They "
             "live in this browser session's memory only: never written to "
             "disk, logged, shown in results, exported, or read out of the "
             "file — the file is only searched for what you type.")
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

    sub_donor, sub_recipient, sub_ab = st.tabs(
        ["🧬  Donor typing", "🧬  Recipient typing", "🧪  Recipient antibodies"])
    with sub_donor:
        typing_tab("Donor", "donor_text", "donor")
    with sub_recipient:
        typing_tab("Recipient", "recipient_text", "recipient")
    with sub_ab:
        antibody_file_tab()
        with st.container(border=True):
            st.markdown("**From a Luminex raw run?**")
            hint("Read the xPONENT export in <b>🧪 Antibody screening</b>: it checks "
                 "the run's controls and reviews each positive bead first. Its "
                 "<b>final positive list</b> then comes here with one button.")
            st.button("Open 🧪 Antibody screening", on_click=go_to, args=("screen",),
                      key="to_screen")


# --- ② review -------------------------------------------------------------------

def load_example() -> None:
    for key, (_, default) in DEMO_INPUTS.items():
        st.session_state[key] = default
    st.session_state.pop("panel", None)


def clear_inputs() -> None:
    for key in DEMO_INPUTS:
        st.session_state[key] = ""
    st.session_state.pop("panel", None)


def convert_codes(key: str, target: str) -> None:
    """Replace NMDP codes in one input box by their G or P code, where unique."""
    out, kept = [], []
    for entry in entries(key):
        if is_mac(entry):
            groups = typing_groups(entry)
            code = groups.g_code if target == "G" else groups.p_code
            out.append(code or entry)
            if not code:
                kept.append(entry)
        else:
            out.append(entry)
    st.session_state[key] = "\n".join(out)
    st.session_state["_convert_note"] = (target, kept)


def groups_section() -> None:
    st.markdown("### NMDP codes · G / P groups · ambiguity")
    rows, ambiguous = [], []
    for label, key in (("Donor", "donor_text"), ("Recipient", "recipient_text")):
        for entry in entries(key):
            g = typing_groups(entry)
            rows.append({"Party": label, "Typing": entry, "Kind": g.kind,
                         "G group": g.g_code or (f"{len(g.g_groups)} possible"
                                                 if g.g_groups else "—"),
                         "P group": " / ".join(g.p_groups) or "—",
                         "Serology": "/".join(g.serology) or "—",
                         "Ambiguous": "⚠" if g.ambiguous else "",
                         "Note": g.note})
            if g.ambiguous or is_mac(entry):
                ambiguous.append((label, g))
    if not rows:
        st.caption("No typing yet.")
        return
    if mac_table() is None and any(is_mac(r["Typing"]) for r in rows):
        st.warning("NMDP codes found, but no code table is loaded — choose one in "
                   "⚙ Reference data.")
    show_all = st.toggle("Show every typing (off: NMDP codes and ambiguous entries only)",
                         key="gp_show_all")
    shown = rows if show_all else [r for r in rows if r["Ambiguous"] or
                                   is_mac(r["Typing"])]
    if shown:
        st.dataframe(shown, width="stretch", hide_index=True)
    else:
        st.caption("No NMDP codes or ambiguous entries. Turn on the switch to see "
                   "every typing at G / P level.")
    for label, g in ambiguous:
        with st.expander(f"{label} {g.entry} — ambiguity list "
                         f"({len(g.alleles) or len(g.g_groups)} alleles/groups)"):
            if g.alleles:
                st.markdown("**Alleles** " + md_safe(", ".join(g.alleles)))
            st.markdown("**P groups** " + md_safe(", ".join(g.p_groups) or "—"))
            st.markdown(f"**G groups ({len(g.g_groups)})** "
                        + md_safe(", ".join(g.g_groups) or "—"))
            st.markdown("**Serology** " + ("/".join(g.serology) or "—"))
    if any(is_mac(r["Typing"]) for r in rows) and mac_table():
        c1, c2, c3 = st.columns([2, 1.3, 1.3])
        target = c1.radio("Convert NMDP codes to", ["P", "G"], horizontal=True,
                          format_func={"P": "P code", "G": "G code"}.get,
                          key="convert_target")
        c2.button("Convert donor", on_click=convert_codes,
                  args=("donor_text", target), width="stretch")
        c3.button("Convert recipient", on_click=convert_codes,
                  args=("recipient_text", target), width="stretch")
    note = st.session_state.pop("_convert_note", None)
    if note:
        target, kept = note
        if kept:
            st.warning(f"Kept as NMDP code — more than one {target} group, so no "
                       "single code exists: " + md_safe(", ".join(kept)))
        else:
            st.success(f"NMDP codes replaced by {target} codes.")
    hint("G group: identical antigen-recognition domain at the nucleotide level; "
         "P group: identical protein there. A 2-field allele spans several G groups "
         "(resolution, not ambiguity). Ambiguous = more than one P group or antigen. "
         "G / P need the IPD-IMGT/HLA serology source.")


with tab_review:
    flash = st.session_state.pop("_vxm_flash", None)
    if flash:
        st.success(flash)
    head, b1, b2 = st.columns([6, 1.3, 1.3])
    head.markdown("### Inputs used for the analysis")
    b1.button("Load example", on_click=load_example, width="stretch")
    b2.button("Clear all", on_click=clear_inputs, width="stretch")
    demo_left = [label for key, (label, default) in DEMO_INPUTS.items()
                 if st.session_state.get(key) == default]
    if demo_left:
        st.warning("**Example data, not a patient:** " + ", ".join(demo_left)
                   + " still hold the built-in demo values. Load or type real "
                     "data first; loading a file clears the remaining examples.")

    donor_col, recipient_col, antibody_col = st.columns(3)
    with donor_col:
        st.markdown("#### Donor typing")
        st.text_area("Donor typing", key="donor_text", height=210,
                     label_visibility="collapsed")
        hint("One per line — allele (A*02:01), G code or serology (B38)")
    with recipient_col:
        st.markdown("#### Recipient typing")
        st.text_area("Recipient typing", key="recipient_text", height=210,
                     label_visibility="collapsed")
        hint("Needed for match grade and eplets; may be empty")
    with antibody_col:
        st.markdown("#### Recipient antibodies")
        st.text_area("Recipient antibodies", key="antibody_text", height=210,
                     label_visibility="collapsed")
        hint("specificity,MFI per line — e.g. B7,11200")

    st.markdown("### Typing comparison")
    sero_mode = st.radio(
        "Serology display", ["brackets", "separate"], horizontal=True,
        format_func={"brackets": "In brackets: *02:01:01 (A2)",
                     "separate": "Separate serology table"}.get)
    compare_level = "allele" if transplant == "hsct" else "antigen"
    parties = [("Recipient", entries("recipient_text")), ("Donor", entries("donor_text"))]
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
    legend = ('<span class="mono" style="background:#b3261e22;outline:1px solid '
              '#b3261e88;padding:0 4px;border-radius:4px">donor typing the '
              'recipient lacks (HvG)</span>')
    if both:
        legend += (' &nbsp; <span class="mono" style="background:#9a670022;outline:'
                   '1px solid #9a670088;padding:0 4px;border-radius:4px">recipient '
                   'typing the donor lacks (GvH)</span>')
    hint(f'{legend} · compared at the '
         f'{"allele (2-field)" if compare_level == "allele" else "antigen"} level. '
         'DQA1/DPA1/DPB1 have no serologic antigens; their antibodies are compared '
         'at the vendor\'s level.')
    groups_section()
    hint("Results update automatically — open <b>③ Results</b>.")


# --- the analysis (recomputed on every change; nothing to press) ------------------

@dataclass
class Analysis:
    donor: Donor
    recipient: Recipient
    result: object
    verdict: str
    ua: dict
    score: object
    haplotypes: object
    trace: list
    eplets: object
    eplets_gvh: object          # HSCT only: recipient eplets foreign to the donor
    antibody_eplets: object
    no_allele_beads: list
    interpretation: list


def run_analysis() -> tuple[Analysis | None, str]:
    donor_alleles = entries("donor_text")
    if not donor_alleles:
        return None, "Enter or load the donor typing (① Data or ② Review)."
    try:
        antibodies = load_antibodies_from_csv(
            "specificity,mfi\n" + st.session_state.get("antibody_text", "").strip())
    except Exception as exc:  # noqa: BLE001 — surface any parse error to the user
        return None, f"Check the antibody list format (e.g. B7,11200). Error: {exc}"
    recipient_alleles = entries("recipient_text")
    donor = Donor("donor", donor_alleles)
    recipient = Recipient("recipient", antibodies, recipient_alleles)

    result = virtual_crossmatch(donor, recipient, mfi_cutoff, chain_mode)
    score = compare_typing(donor, recipient, match_loci, match_level)
    haplotypes = assess_haplotypes(score, relationship) if recipient_alleles else None
    eplets = eplets_gvh = None
    if recipient_alleles and transplant == "hsct":
        eplets, eplets_gvh = eplet_mismatch_both(donor, recipient, eplet_table or None)
    elif recipient_alleles:
        eplets = eplet_mismatch(donor, recipient, eplet_table or None)

    antibody_eplets, no_allele = None, []
    panel = st.session_state.get("panel")
    if eplet_table and panel is not None and panel.antibodies:
        beads, no_allele = beads_from_import(panel)
        antibody_eplets = eplet_antibody_analysis(
            beads, eplet_table, recipient_alleles, mfi_cutoff, donor_alleles)

    return Analysis(
        donor, recipient, result, crossmatch_verdict(result),
        unacceptable_antigens(recipient, mfi_cutoff, chain_mode),
        score, haplotypes, trace_typing(donor, recipient, mfi_cutoff, chain_mode),
        eplets, eplets_gvh, antibody_eplets, no_allele,
        interpret(result, score, transplant, relationship, haplotypes, eplets)), ""


analysis, waiting_for = run_analysis()
demo_inputs = [label for key, (label, default) in DEMO_INPUTS.items()
               if st.session_state.get(key) == default]
# Inputs handed over from the synthetic screening example are example data too.
demo_inputs += [f"{DEMO_INPUTS[key][0]} (screening example)"
                for key, value in st.session_state.get("_screen_example_inputs", {}).items()
                if value and st.session_state.get(key) == value]


# --- status strip: where the case stands, at a glance ------------------------------

def stage(title: str, value: str, css: str = "") -> str:
    return (f'<div class="stage {css}"><span class="t">{title}</span>'
            f'<span class="v">{value}</span></div>')


with status_strip:
    n_donor, n_recipient = len(entries("donor_text")), len(entries("recipient_text"))
    n_ab = len(entries("antibody_text"))
    data_css = "warn" if demo_inputs else ("ok" if n_donor else "")
    data_value = (f"Donor {n_donor} · Recipient {n_recipient} · Antibodies {n_ab}"
                  + (" · <b>example data</b>" if demo_inputs else ""))
    if analysis:
        css = {"POSITIVE": "pos", "NEGATIVE": "neg", "INDETERMINATE": "ind"}[analysis.verdict]
        outside = sum(t.outside for t in analysis.trace)
        result_value = (f"<b>{analysis.verdict}</b> · DSA {len(analysis.result.hits)}"
                        + (f" · {outside} to review" if outside else ""))
        report_value = ("comments added" if st.session_state.get("lab_comments", "").strip()
                        else "ready to export")
    else:
        css, result_value, report_value = "", "waiting for data", "—"
    st.markdown(
        '<div class="flow">'
        + stage("① Data", data_value, data_css) + '<span class="arrow">→</span>'
        + stage("② Review", f"Cutoff {mfi_cutoff.default}"
                + (" + locus table" if mfi_cutoff.per_locus else "") + " · "
                + (f"HSCT {grade}" if transplant == "hsct"
                   else PROGRAMS[program]), "ok"
                if analysis else "") + '<span class="arrow">→</span>'
        + stage("③ Result", result_value, css) + '<span class="arrow">→</span>'
        + stage("④ Report", report_value, "ok" if analysis else "")
        + "</div>", unsafe_allow_html=True)


# --- ③ results ----------------------------------------------------------------------

def verdict_banner(verdict: str, hits: int) -> None:
    css = {"POSITIVE": "pos", "NEGATIVE": "neg", "INDETERMINATE": "ind"}[verdict]
    sub = VERDICT_TEXT[verdict] + (f" ({hits} match(es))" if hits else "")
    st.markdown(f'<div class="verdict {css}">{verdict}'
                f'<span class="sub">{html.escape(sub)}</span></div>',
                unsafe_allow_html=True)


def crossmatch_section(a: Analysis) -> None:
    facts_left, facts_right = st.columns(2)
    facts_left.markdown('<p class="factline">Donor serologic type<br><b class="mono">'
                        + (html.escape(", ".join(a.result.donor_antigens)) or "—")
                        + "</b></p>", unsafe_allow_html=True)
    facts_right.markdown('<p class="factline">Unacceptable antigens '
                         + html.escape(f"({cutoff_text()})") + '<br><b class="mono">'
                         + (html.escape(", ".join(vendor_name(u) for u in sorted(a.ua)))
                            or "none")
                         + "</b></p>", unsafe_allow_html=True)
    st.markdown("#### Donor-specific antibodies (DSA)")
    borderline = {(h.donor_antigen, h.matched_specificity) for h in a.result.borderline_hits}
    if a.result.hits:
        st.dataframe([{
            "Donor antigen": h.donor_antigen,
            "Antibody": "anti-" + vendor_name(h.matched_specificity).replace("+", "/"),
            "MFI": h.mfi,
            "Cutoff": mfi_cutoff.for_spec(h.matched_specificity),
            "Match": h.match_level,
            "Borderline": ("⚠ " + BORDERLINE_POSITIVE
                           if (h.donor_antigen, h.matched_specificity) in borderline else ""),
        } for h in a.result.hits], width="stretch", hide_index=True)
    else:
        st.info("No donor-specific antibodies above the cutoff.")
    if a.result.borderline_hits:
        st.warning("**Borderline DSA** — only just above the cutoff: "
                   + md_safe(", ".join(f"anti-{vendor_name(h.matched_specificity)} ({h.mfi})"
                                       for h in a.result.borderline_hits))
                   + ". The call stands; review before relying on it.")
    if a.result.near_cutoff:
        st.warning("**Donor-specific antibody just under the cutoff** (not called "
                   "positive): " + md_safe(", ".join(
                       f"donor {h.donor_antigen} vs anti-{vendor_name(h.matched_specificity)} "
                       f"({h.mfi}, cutoff {mfi_cutoff.for_spec(h.matched_specificity)})"
                       for h in a.result.near_cutoff)))
    zone = borderline_antibodies(a.recipient.antibodies, mfi_cutoff)
    if zone:
        with st.expander(f"Antibodies in the borderline zone ({len(zone)}) — "
                         f"{mfi_cutoff.zone_text()}"):
            st.dataframe([{"Antibody": vendor_name(ab.specificity), "MFI": ab.mfi,
                           "Cutoff": cut, "Zone": z,
                           "Called": "positive" if z == BORDERLINE_POSITIVE else "negative"}
                          for ab, z, cut in zone], width="stretch", hide_index=True)
    if a.result.unmapped_alleles:
        st.warning("Unmapped donor typing (indeterminate): "
                   + md_safe(", ".join(a.result.unmapped_alleles))
                   + " — see the Typing trace tab for the comparisons still possible.")
    for note in a.result.serology_notes:
        st.info(md_safe(note))
    st.caption(f"Serology source: {a.result.serology_source}")


def trace_section(a: Analysis) -> None:
    hint("Each donor entry: G code (or allele) → serology → the antibody list, "
         "directly or through its broad antigen.")
    st.dataframe([{
        "Donor typing": t.entry,
        "Read as": t.resolved_as,
        "Serology": t.serology or "—",
        "Broad": t.broad or "",
        "Antibodies (MFI)": ", ".join(t.antibodies) or "—",
        "Status": "⚠ " + t.status if t.outside else t.status,
    } for t in a.trace], width="stretch", hide_index=True)
    outside = [t for t in a.trace if t.outside]
    if outside:
        st.markdown(f"**{len(outside)} typing entries left the G code → serology "
                    "path** — reason and the comparisons still possible:")
    for t in outside:
        leads = [p for p in t.paths if p.antibodies]
        with st.expander(f"{t.entry} — {t.reason}" + (" · possible DSA" if leads else ""),
                         expanded=bool(leads)):
            if t.paths:
                st.dataframe([{
                    "Path": p.route, "Looked up": p.via,
                    "Serology": p.antigen or "—",
                    "Antibodies (MFI)": ", ".join(p.antibodies) or "none",
                } for p in t.paths], width="stretch", hide_index=True)
            else:
                st.caption("No other comparison path.")
            if leads:
                st.warning("A path reaches an antibody above the cutoff. This is a "
                           "lead to review, not a call: the entry stays "
                           "indeterminate in the crossmatch.")
    st.caption("Antibodies are compared by the vendor's serologic names: the bead "
               "panel is defined in them and deceased donors are reported in "
               "serology. Molecular names are shown, not compared.")


def match_section(a: Analysis, panel_where: str = "results") -> None:
    score, haplotypes = a.score, a.haplotypes
    if not a.recipient.alleles:
        st.info("Enter the recipient's HLA typing to compare typings.")
        return
    if transplant == "hsct":
        grade_col, hvg_col, gvh_col = st.columns(3)
        grade_col.metric("Allele match grade", score.label)
        gvh_col.metric("Graft-versus-host mismatches", score.gvh_mismatches,
                       help="GVHD direction")
        hvg_col.metric("Host-versus-graft mismatches", score.hvg_mismatches,
                       help="Graft failure direction")
    else:
        mm_col, shared_col = st.columns(2)
        mm_col.metric("Antigen mismatches",
                      f"{score.hvg_mismatches}/{2 * len(score.scored)}",
                      help="Donor antigens the recipient lacks")
        shared_col.metric("Shared antigens", f"{score.matched}/{score.total}")
    st.dataframe([{
        "Locus": c.gene,
        "Recipient": " / ".join(c.recipient) or "—",
        "Donor": " / ".join(c.donor) or "—",
        "Shared": " / ".join(c.shared) or "—",
        "HvG (donor-only)": ", ".join(c.hvg) or "—",
        "GvH (recipient-only)": ", ".join(c.gvh) or "—",
        "Direction": c.direction,
    } for c in score.comparisons], width="stretch", hide_index=True)
    if score.unidirectional:
        st.warning("Unidirectional mismatch at "
                   + ", ".join(f"{c.gene} ({c.direction})" for c in score.unidirectional)
                   + " — one party is homozygous there, so the mismatch exists in "
                     "one direction only. A single mismatch count hides this.")
    if relationship != "unrelated" and haplotypes:
        st.markdown("#### Haplotype sharing")
        shared_label = {2: "Two shared haplotypes (HLA-identical)",
                        1: "One shared haplotype (haploidentical)",
                        0: "No fully shared haplotype"}.get(
                            haplotypes.haplotypes_shared, "Unclear")
        st.markdown(f'<p class="factline"><b>{shared_label}</b><br>'
                    f'<span class="hint">{haplotypes.summary}</span></p>',
                    unsafe_allow_html=True)
        st.dataframe([{
            "Locus": c.gene, "Shared alleles": c.matched,
            "Haplotype pattern": {2: "both", 1: "one", 0: "none"}[c.matched],
            "Recipient": " / ".join(c.recipient) or "—",
            "Donor": " / ".join(c.donor) or "—",
        } for c in score.scored], width="stretch", hide_index=True)
        if haplotypes.consistent is False:
            st.error(haplotypes.notes[0])
        for note in haplotypes.notes[1 if haplotypes.consistent is False else 0:]:
            st.caption(note)
    match_report_panel(a, panel_where)


def match_report_settings() -> list[tuple[str, str]]:
    rows = [
        ("Software", _engine.SOFTWARE),
        ("Program", PROGRAMS[program]),
        ("Transplant type", "HSCT (allele level, both directions)" if transplant == "hsct"
         else "Solid organ (antigen level, host-versus-graft)"),
        ("Donor relationship", relationship.capitalize()),
        ("Match grade" if transplant == "hsct" else "Loci compared", grade),
        ("Serology source", serology_source()),
        ("Eplet table", eplet_label if eplet_table else "illustrative demo table"),
        ("NMDP code table", mac_table().label if mac_table() else "none loaded"),
    ]
    typing_demo = [label for key, (label, default) in DEMO_INPUTS.items()
                   if key in ("donor_text", "recipient_text")
                   and st.session_state.get(key) == default]
    if typing_demo:
        rows.append(("Input data", "INCLUDES BUILT-IN EXAMPLE DATA: "
                     + ", ".join(typing_demo)))
    return rows


def match_report_panel(a: Analysis, where: str) -> None:
    """Download a donor-vs-recipient TYPING report: no antibodies, no identifiers.

    Shown in ③ Results → Match grade and ④ → Match report (`where` keeps the
    two sets of widgets apart). The report type follows the 🏥 case setting.
    """
    st.markdown("#### Match report (typing only)")
    if not a.recipient.alleles:
        st.info("Enter the recipient's HLA typing to build a match report.")
        return
    kind = ("HSCT — allele match grade, GvH and HvG" if transplant == "hsct"
            else "Solid organ — antigen mismatches, host-versus-graft")
    hint(f"Donor vs recipient typing as a report of its own: <b>{kind}</b> "
         "(follows the <b>🏥 case setting</b> at the top), haplotype sharing "
         "for a related donor, and optionally the eplet comparison. Antibodies and "
         "patient identifiers are not included.")
    include = st.checkbox("Include the eplet (epitope) comparison", value=True,
                          key=f"match_eplets_{where}")
    if where == "report":
        st.text_area("Comments for the match report", key="match_comments", height=80,
                     placeholder="Reviewer's comments — no patient identifiers")
    report = build_match_report(
        a.donor, a.recipient, transplant=transplant, genes=match_loci,
        relationship=relationship, settings=match_report_settings(),
        eplet_table=eplet_table or None,
        eplet_source=(eplet_label if eplet_table else "illustrative demo table"),
        include_eplets=include, comments=st.session_state.get("match_comments", ""))
    stamp = report.generated[:16].replace("-", "").replace(":", "").replace("T", "_")
    kind_slug = "hsct" if transplant == "hsct" else "sot"
    try:
        st.download_button("⬇  Download match report (PDF)", match_report_to_pdf(report),
                           file_name=f"hla_match_{kind_slug}_{stamp}.pdf",
                           mime="application/pdf", type="primary",
                           key=f"match_pdf_{where}")
    except RuntimeError as exc:
        st.error(str(exc))
    if where == "results":
        st.caption("Comments for this report: ④ Reports → Match report.")


def eplet_section(a: Analysis) -> None:
    st.markdown("#### Typing epitope (eplet) comparison — HLAMatchmaker principle")
    if a.eplets is None:
        st.info("Enter the recipient's HLA typing to compare eplets.")
    elif a.eplets_gvh is not None:
        # HSCT is bidirectional: show the GvH direction beside the HvG one.
        gvh = {r.locus: r for r in a.eplets_gvh.loci}
        rows = []
        for h in a.eplets.loci:
            g = gvh.get(h.locus)
            rows.append({
                "Locus": h.locus,
                "Eplet MM GvH": g.eplet_mismatches if g else "—",
                "GvH risk": g.risk if g else "—",
                "Recipient-only eplets (GvH)":
                    (", ".join(g.mismatched_eplets) or "—") if g else "—",
                "Eplet MM HvG": h.eplet_mismatches, "HvG risk": h.risk,
                "Donor-only eplets (HvG)": ", ".join(h.mismatched_eplets) or "—",
            })
        st.dataframe(rows, width="stretch", hide_index=True)
        missing = sorted(set(a.eplets.unmapped_alleles) | set(a.eplets_gvh.unmapped_alleles))
        if missing:
            st.warning("No eplet data — affected loci are indeterminate: "
                       + md_safe(", ".join(missing)))
        hint("GvH = the recipient's eplets absent from all of the donor's alleles "
             "of the same class (the donor's T cells meet them); HvG = the reverse.")
    else:
        st.dataframe([{
            "Locus": r.locus, "Antigen MM": r.antigen_mismatches,
            "Eplet MM": r.eplet_mismatches, "Risk": r.risk,
            "Mismatched eplets": ", ".join(r.mismatched_eplets) or "—",
        } for r in a.eplets.loci], width="stretch", hide_index=True)
        if a.eplets.unmapped_alleles:
            st.warning("No eplet data — affected loci are indeterminate: "
                       + md_safe(", ".join(a.eplets.unmapped_alleles)))
    if a.eplets is not None:
        table_note = ("the laboratory's eplet table (⚙ Reference data)" if eplet_table
                      and not eplet_label.startswith("illustrative")
                      else "the built-in ILLUSTRATIVE demo table — load the lab's "
                           "table in ⚙ Reference data")
        hint("A donor eplet counts as a mismatch only if the recipient carries it on "
             f"none of their own same-class alleles. Eplets from {table_note}. "
             "The risk cut-offs are illustrative, not locally validated.")

    st.markdown("#### Antibody epitope (eplet) analysis")
    ea = a.antibody_eplets
    if not eplet_table:
        st.info("Choose an eplet table in ⚙ Reference data to analyse which eplets "
                "the positive beads share.")
        return
    if ea is None:
        st.info("Import the antibody result file in ① Data and press “Use as "
                "recipient antibodies”, or send a serum from 🧪 Antibody screening: "
                "the eplet analysis needs the full bead panel, negatives included.")
        return
    if eplet_label.startswith("illustrative"):
        st.warning("Demo eplet table — illustrative only.")
    shown = ([c for c in ea.candidates if c.consistent]
             + [c for c in ea.candidates if not c.consistent])
    if shown:
        st.dataframe([{
            "Eplet": c.eplet, "Class": c.hla_class,
            "Explains": "✓" if c.explains else "",
            "Positive beads": f"{len(c.positive_beads)}: " + ", ".join(c.positive_beads),
            "Also on negative beads": ", ".join(c.negative_beads) or "—",
            "Weakest positive MFI": c.min_mfi,
        } for c in shown], width="stretch", hide_index=True)
    else:
        st.info("No positive bead carries an eplet foreign to the recipient.")
    if ea.unexplained:
        st.warning("Positive beads no consistent eplet explains (allele-specific, "
                   "or several eplets): " + md_safe(", ".join(ea.unexplained)))
    if ea.donor_hits:
        st.markdown("**Donor alleles carrying an antibody eplet**")
        st.dataframe([{"Donor allele": al, "Eplet": e,
                       "Seen on positive beads": ", ".join(b)}
                      for al, e, b in ea.donor_hits], width="stretch", hide_index=True)
    for label, items in (
            ("Beads without an allele name (vendor serology only), not analysed",
             a.no_allele_beads),
            ("Bead alleles missing from the eplet table, not analysed", ea.no_data),
            ("Recipient alleles missing from the table — their self eplets are "
             "unknown, so a self eplet could be proposed", ea.self_missing),
            ("Donor entries without eplet data", ea.donor_no_data)):
        if items:
            st.caption(f"{label}: " + md_safe(", ".join(items)))
    hint("Candidate = an eplet on a positive bead and on none of the recipient's own "
         "alleles. ✓ marks the fewest eplets, carried only by positive beads, that "
         "cover the positive panel. An eplet also on negative beads cannot alone "
         "explain the reactivity. An interpretation aid for review, not a call.")


with tab_results:
    if analysis is None:
        st.info(waiting_for)
    else:
        if demo_inputs:
            st.warning("These results include the built-in **example data** ("
                       + ", ".join(demo_inputs) + ") — not a patient.")
        verdict_banner(analysis.verdict, len(analysis.result.hits))
        outside = [t for t in analysis.trace if t.outside]
        m1, m2, m3, m4 = st.columns(4)
        m1.metric("DSA", len(analysis.result.hits))
        m2.metric("Strongest DSA MFI",
                  max((h.mfi for h in analysis.result.hits), default="—"))
        if transplant == "hsct":
            m3.metric("Match grade", analysis.score.label if analysis.recipient.alleles
                      else "—")
        else:
            m3.metric("Antigen mismatches",
                      f"{analysis.score.hvg_mismatches}/{2 * len(analysis.score.scored)}"
                      if analysis.recipient.alleles else "—")
        m4.metric("Typings to review", len(outside),
                  help="Typing entries that left the G code → serology path")

        r1, r2, r3, r4 = st.tabs(["Crossmatch & DSA",
                                  f"Typing trace{' ⚠' if outside else ''}",
                                  "Match grade", "Eplets"])
        with r1:
            crossmatch_section(analysis)
        with r2:
            trace_section(analysis)
        with r3:
            match_section(analysis)
        with r4:
            eplet_section(analysis)
        hint("Next: <b>④ Reports</b> — review the interpretation, "
             "add comments, download PDF / XML.")


# --- ④ interpretation & export -----------------------------------------------------

def report_settings() -> list[tuple[str, str]]:
    rows = [
        ("Software", _engine.SOFTWARE),
        ("Program", PROGRAMS[program]),
        ("Transplant type", "HSCT" if transplant == "hsct" else "Solid organ"),
        ("Donor relationship", relationship.capitalize()),
        ("Match grade" if transplant == "hsct" else "Loci compared", grade),
        ("MFI cutoff", mfi_cutoff.describe()),
        ("Cutoff table", mfi_cutoff.source or "none (one cutoff)"),
        ("Borderline zone", mfi_cutoff.zone_text()),
        ("DQ / DP antibodies", {"separate": "each chain separately",
                                "complex": "heterodimer (both chains)"}[chain_mode]),
        ("Serology source", serology_source()),
        ("Eplet table", eplet_label if eplet_table else
         "none (eplet mismatch used the illustrative demo table)"),
        ("NMDP code table", mac_table().label if mac_table() else "none loaded"),
        ("Bead lot file", bead_lot_label),
    ]
    if demo_inputs:
        rows.append(("Input data", "INCLUDES BUILT-IN EXAMPLE DATA: "
                     + ", ".join(demo_inputs)))
    return rows


def crossmatch_report() -> None:
    if analysis is None:
        st.info(waiting_for)
    else:
        left, right = st.columns([3, 2], gap="large")
        with left:
            verdict_banner(analysis.verdict, len(analysis.result.hits))
            st.markdown("### Interpretation")
            for line in analysis.interpretation:
                st.markdown(f'<p class="factline">• {html.escape(line)}</p>',
                            unsafe_allow_html=True)
            outside = [t for t in analysis.trace if t.outside]
            if outside:
                st.markdown(f'<p class="factline">• {len(outside)} donor typing '
                            'entr(ies) left the G code → serology path and need '
                            'review (③ Results → Typing trace).</p>',
                            unsafe_allow_html=True)
            st.markdown("### Laboratory comments")
            st.text_area(
                "Comments", key="lab_comments", height=150,
                label_visibility="collapsed",
                placeholder="Reviewer's interpretation, follow-up, physical "
                            "crossmatch plan …")
            st.caption("Do not type patient identifiers here: the exported report "
                       "is designed to carry none.")
        with right:
            st.markdown("### Export")
            report = build_report(
                result=analysis.result, settings=report_settings(),
                donor_typing=analysis.donor.alleles,
                recipient_typing=analysis.recipient.alleles,
                antibodies=analysis.recipient.antibodies, mfi_cutoff=mfi_cutoff,
                score=analysis.score if analysis.recipient.alleles else None,
                transplant=transplant, haplotypes=analysis.haplotypes,
                trace=analysis.trace, eplets=analysis.eplets,
                antibody_eplets=analysis.antibody_eplets,
                interpretation=analysis.interpretation
                + ([f"{len(outside)} donor typing entries left the G code -> "
                    "serology path and need review."] if outside else []),
                comments=st.session_state.get("lab_comments", ""))
            stamp = report.generated[:16].replace("-", "").replace(":", "").replace("T", "_")
            if demo_inputs:
                st.warning("The report will be marked as containing example data.")
            try:
                st.download_button("⬇  Download PDF report", report_to_pdf(report),
                                   file_name=f"vxm_report_{stamp}.pdf",
                                   mime="application/pdf", type="primary",
                                   width="stretch")
            except RuntimeError as exc:
                st.error(str(exc))
            st.download_button("⬇  Download XML", report_to_xml(report),
                               file_name=f"vxm_report_{stamp}.xml",
                               mime="application/xml", width="stretch")
            hint("Built in memory from the current results. Contents: settings, "
                 "typings with serology, antibodies, DSA, typing trace, match "
                 "grade, eplets, interpretation and your comments. No patient "
                 "identifiers.")
            with st.expander("Report settings"):
                st.dataframe([{"Setting": k, "Value": v} for k, v in report.settings],
                             width="stretch", hide_index=True)


ID_LABELS = dict(ID_FIELDS + (UNOS_FIELD,))


def typing_report_tab() -> None:
    hint("One person's HLA typing at allele, G group, P group and serologic level, "
         "with NMDP codes expanded and an ambiguity list. For the recipient, the "
         "positive antibody specificities and the cPRA are added.")
    party = st.radio("Report for", ["Recipient", "Donor"], horizontal=True,
                     key="typing_party")
    slug = party.lower()
    typed = entries(f"{slug}_text")
    if not typed:
        st.info(f"Enter or load the {slug}'s typing first (① Data or ② Review).")
        return

    left, right = st.columns([3, 2], gap="large")
    with right:
        st.markdown("#### Identification on the report")
        ids = {k: v for k, v in identifiers(slug).items() if v.strip()}
        include = st.checkbox(
            "Print the identifiers typed in ① Data on this report",
            key=f"typing_ids_{slug}",
            help="Only what you typed in the Patient identifiers box; nothing is "
                 "read from a file. They go into this PDF only — never the "
                 "crossmatch export, the file name, a log or the disk.")
        if include and not ids:
            st.warning("No identifiers typed for the "
                       f"{slug} yet (① Data → Patient identifiers).")
        elif include:
            st.caption("Will print: " + ", ".join(ID_LABELS[k] for k in ids))
            st.warning("The downloaded PDF then holds patient information: "
                       "handle it under your institution's policy.")
        cpra, cpra_basis = None, ""
        if party == "Recipient":
            st.markdown("#### cPRA")
            cpra = st.number_input(
                "cPRA (%)", min_value=0.0, max_value=100.0, value=None, step=0.01,
                format="%.2f", key="cpra_value",
                help="Calculated outside this tool (e.g. the UNOS/OPTN cPRA "
                     "calculator) from the unacceptable antigens below.")
            cpra_basis = st.text_input(
                "Basis", key="cpra_basis",
                placeholder="e.g. OPTN cPRA calculator, entered 2026-12-03")
            positives = [a for a in load_antibodies_from_csv(
                "specificity,mfi\n" + st.session_state.get("antibody_text", "").strip())
                if mfi_cutoff.positive(a.specificity, a.mfi)]
            st.caption(f"Unacceptable antigens ({cutoff_text()}), to enter in "
                       "the calculator:")
            st.code(", ".join(vendor_name(a.specificity) for a in positives) or "none",
                    language=None)
        st.text_area("Comments", key=f"typing_comments_{slug}", height=90)

    report = build_typing_report(
        party, typed,
        settings=[("Software", _engine.SOFTWARE),
                  ("Serology source", serology_source()),
                  ("NMDP code table", mac_table().label if mac_table() else "none loaded")]
        + ([("Donor type", "Deceased" if deceased_donor() else "Living")]
           if party == "Donor" else [])
        + ([("MFI cutoff", mfi_cutoff.describe())] if party == "Recipient" else [])
        + ([("Input data", "BUILT-IN EXAMPLE DATA")]
           if any(st.session_state.get(k) == d and k in (f"{slug}_text", "antibody_text")
                  for k, (_, d) in DEMO_INPUTS.items()) else []),
        identification=[(ID_LABELS[k], v) for k, v in ids.items()] if include else None,
        antibodies=(load_antibodies_from_csv(
            "specificity,mfi\n" + st.session_state.get("antibody_text", "").strip())
            if party == "Recipient" else None),
        mfi_cutoff=mfi_cutoff if party == "Recipient" else None,
        cpra=cpra, cpra_basis=cpra_basis,
        comments=st.session_state.get(f"typing_comments_{slug}", ""))

    with left:
        st.markdown(f"#### {party} typing — preview")
        st.dataframe([{
            "Locus": r.locus, "Typing": r.entry or "—", "G group": r.g_group,
            "P group": r.p_group, "Serology": r.serology, "Note": r.note,
        } for r in report.rows], width="stretch", hide_index=True,
            height=min(38 + 35 * len(report.rows), 560))
        for note in report.notes:
            st.warning("Not in the table: " + md_safe(note))
        if report.antibodies:
            st.caption("Positive specificities: " + ", ".join(
                f"{n} ({m})" for _, n, m in report.antibodies))
        if report.ambiguities:
            st.caption(f"Ambiguity list: {len(report.ambiguities)} entr(ies) — see "
                       "② Review for the full lists.")
    stamp = report.generated[:16].replace("-", "").replace(":", "").replace("T", "_")
    with right:
        try:
            st.download_button("⬇  Download typing report (PDF)",
                               typing_report_to_pdf(report),
                               file_name=f"hla_typing_{slug}_{stamp}.pdf",
                               mime="application/pdf", type="primary",
                               width="stretch")
        except RuntimeError as exc:
            st.error(str(exc))


with tab_report:
    sub_xm, sub_match, sub_typing = st.tabs(
        ["Crossmatch report", "Match report", "Typing report"])
    with sub_xm:
        crossmatch_report()
    with sub_match:
        if analysis is None:
            st.info(waiting_for)
        else:
            match_section(analysis, panel_where="report")
    with sub_typing:
        typing_report_tab()


# --- 🧪 antibody screening workspace -------------------------------------------

# SYNTHETIC example: invented sample IDs and MFIs, alleles chosen so the
# illustrative demo eplet table covers them. Not a patient.
SCREEN_EXAMPLE = """Sample ID,Specificity,MFI
DEMO-S1,A1 (A*01:01),4100
,A11 (A*11:01),3600
,A23 (A*23:01),9500
,A24 (A*24:02),8800
,A32 (A*32:01),6200
,A2 (A*02:01),400
,B51 (B*51:01),5100
,B57 (B*57:01),7000
,B44 (B*44:02),2700
,B7 (B*07:02),700
,B62 (B*15:01),3900
,Cw7 (C*07:01),3200
,Cw7 (C*07:02),500
,DR4 (DRB1*04:01),8000
,DR1 (DRB1*01:01),6500
,DR7 (DRB1*07:01),5500
,DR11 (DRB1*11:01),300
,DR13 (DRB1*13:01),200
,DR17 (DRB1*03:01),150
,DR15 (DRB1*15:01),100
,DQ2 (DQB1*02:01),250
,DQ7 (DQB1*03:01),4200
,DQ6 (DQB1*06:02),300
DEMO-S2,A2 (A*02:01),11000
,A23 (A*23:01),400
,A24 (A*24:02),350
,B44 (B*44:02),7500
,B57 (B*57:01),6800
,B7 (B*07:02),500
,DR7 (DRB1*07:01),300
,DQ2 (DQB1*02:01),5200
,DQ7 (DQB1*03:01),200
,DQ6 (DQB1*06:02),250
DEMO-S3,A2 (A*02:01),600
,B7 (B*07:02),900
,DR7 (DRB1*07:01),400
"""
SCREEN_EXAMPLE_RECIPIENT = "A*01:01\nA*03:01\nB*08:01\nB*35:01\nDRB1*03:01\nDRB1*15:01"
SCREEN_EXAMPLE_DONOR = ("A*24:02\nA*02:01\nB*57:01\nB*44:02\nC*07:01\nDRB1*04:01\n"
                        "DQB1*03:01")
VERDICT_TAG = {FP_LIKELY: "likely", FP_POSSIBLE: "possible", FP_SUPPORTED: "supported",
               FP_NOT_ASSESSED: "none"}
# DSA colours: red = a DSA stands, amber = open, green = the DSA does not hold.
DSA_TAG = {DSA_ALLELE: "likely", DSA_EPLET: "likely", DSA_POSSIBLE: "possible",
           DSA_UNRESOLVED: "possible", DSA_QUESTIONABLE: "possible",
           DSA_NOT_EPLET: "supported", DSA_NOT_ALLELE: "supported"}
CONTROL_TAG = {CONTROL_PASS: "supported", CONTROL_REVIEW: "possible",
               CONTROL_NOT_CHECKED: "none"}
TREND_TAG = {TREND_NEW: "likely", TREND_UP: "possible", TREND_DOWN: "info",
             TREND_GONE: "supported", TREND_STABLE: "none", TREND_NEGATIVE: "none",
             TREND_NOT_BEFORE: "none", TREND_NOT_NOW: "none"}
DECISION_TAG = {DECISION_POSITIVE: "likely", DECISION_UNRESOLVED: "possible",
                DECISION_EXCLUDED: "supported"}
VALUE_SHORT = {"nbg": "NBG", "bc": "BC", "raw": "Raw MFI", "mfi": "MFI"}


def review_table(columns: list[str], rows: list[list[str]]) -> None:
    """Rows of ALREADY-ESCAPED html cells as a wrapping table."""
    head = "".join(f"<th>{c}</th>" for c in columns)
    body = "".join("<tr>" + "".join(row) + "</tr>" for row in rows)
    st.markdown(f'<div class="hla-wrap"><table class="rev"><tr>{head}</tr>{body}'
                "</table></div>", unsafe_allow_html=True)


def tag(text: str, css: str) -> str:
    return f'<span class="tag {css}">{html.escape(text)}</span>'


def basis_links(keys: list[str]) -> str:
    return ", ".join(f'<a href="{html.escape(REFERENCES[k].url)}" target="_blank" '
                     f'rel="noopener">{html.escape(REFERENCES[k].short)}</a>'
                     for k in keys) or "—"


def review_row(label: str, mfi, css: str, verdict: str, reasons: list[str],
               refs: list[str], extra: list[str] = (), borderline: bool = False,
               after: list[str] = ()) -> list[str]:
    esc = html.escape
    mark = '<br><span class="tag possible">borderline</span>' if borderline else ""
    return ([f'<td class="b">{esc(c)}</td>' for c in extra]
            + [f'<td class="b">{esc(label)}</td>', f'<td class="n">{esc(str(mfi))}{mark}</td>',
               f'<td>{tag(verdict, css)}</td>']
            + list(after)
            + [f'<td>{esc(" ".join(reasons) or "—")}'
               f'<div class="basis">{basis_links(refs)}</div></td>'])


def checks_table(checks: list[ControlCheck]) -> None:
    review_table(["Control", "Value", "Limit", "Status", "Note"], [[
        f'<td class="b">{html.escape(c.item)}</td>', f'<td class="n">{html.escape(c.value)}</td>',
        f"<td>{html.escape(c.limit)}</td>", f"<td>{tag(c.status, CONTROL_TAG[c.status])}</td>",
        f'<td>{html.escape(c.note or "—")}<div class="basis">'
        f'{basis_links(c.refs) if c.refs else ""}</div></td>'] for c in checks])


# --- the synthetic example run ------------------------------------------------------
# An invented plate and an invented lot map, built from SCREEN_EXAMPLE: wells
# A1 = negative control serum, B1 = positive control serum, C1-E1 = the three
# demo sera. NOT a vendor lot file and NOT a patient.

def example_run() -> tuple[str, list[list[str]]]:
    imported = split_samples(sniff_rows(SCREEN_EXAMPLE))
    alleles: list[str] = []
    for sample in imported.samples:
        for item in sample.panel.antibodies:
            if item.molecular and item.molecular not in alleles:
                alleles.append(item.molecular)
    regions = list(range(1, len(alleles) + 3))
    lot = [["Bead ID", "Specificity"], ["1", "Negative Control"], ["2", "Positive Control"]]
    lot += [[str(i + 3), a] for i, a in enumerate(alleles)]
    nc_serum = {a: 60 + (i * 37) % 110 for i, a in enumerate(alleles)}

    def row(index: int, well: str, name: str, nc: int, pc: int, values: dict) -> list:
        cells = [nc, pc] + [round(values.get(a, 120) + nc + nc_serum[a] - 80)
                            for a in alleles]
        return [f'"{index}(1,{well})"', name] + [str(c) for c in cells]

    plate = [("A1", "NC", 80, 9200, {a: 0 for a in alleles}),
             ("B1", "PC", 90, 9800, {a: 6000 + (i * 431) % 5000
                                      for i, a in enumerate(alleles)})]
    for sample, (well, nc) in zip(imported.samples, (("C1", 110), ("D1", 140), ("E1", 640))):
        plate.append((well, sample.key, nc, 11000 if well != "E1" else 2400,
                      {a.molecular: a.mfi for a in sample.panel.antibodies}))
    head = "Location,Sample," + ",".join(map(str, regions)) + ",Total Events"
    lines = ["Program,xPONENT (synthetic example)", "", "DataType:,Median", head]
    for i, (well, name, nc, pc, values) in enumerate(plate, start=1):
        lines.append(",".join(row(i, well, name, nc, pc, values)) + ",2000")
    lines += ["", "DataType:,Count", head]
    for i, (well, name, *_rest) in enumerate(plate, start=1):
        counts = ["150"] * len(regions)
        if well == "D1":
            counts[5] = "35"                       # one weak bead region, for the demo
        lines.append(f'"{i}(1,{well})",{name},' + ",".join(counts) + ",2000")
    return "\n".join(lines) + "\n", lot


# --- loading: a raw run or a vendor export, whichever was loaded last -------------

def _forget_screen_typings() -> None:
    """A new file is new patients: nothing may carry over by sample number."""
    state = st.session_state
    for key in [k for k in state if str(k).startswith(("screen_rec_", "screen_don_"))]:
        del state[key]
    state.pop("_screen_find_applied", None)
    state.pop("_screen_decisions", None)
    state.pop("_screen_records", None)
    # Keys of per-sample widgets (decision table, record uploader) carry this
    # generation, so a new file starts them empty.
    state["_screen_gen"] = state.get("_screen_gen", 0) + 1


def load_screen_example() -> None:
    _forget_screen_typings()
    st.session_state["screen"] = ("ok", split_samples(sniff_rows(SCREEN_EXAMPLE)))
    st.session_state["_screen_sig"] = "example"
    st.session_state["screen_active"] = "export"
    st.session_state["screen_rec_1"] = SCREEN_EXAMPLE_RECIPIENT
    st.session_state["screen_don_1"] = SCREEN_EXAMPLE_DONOR


def load_raw_example() -> None:
    _forget_screen_typings()
    text, lot = example_run()
    st.session_state["screen_raw"] = ("example", parse_xponent_csv(text),
                                      parse_bead_map(lot))
    st.session_state["screen_active"] = "raw"
    st.session_state.pop("screen_nc_well", None)
    st.session_state.pop("screen_pc_well", None)
    st.session_state["screen_rec_1"] = SCREEN_EXAMPLE_RECIPIENT
    st.session_state["screen_don_1"] = SCREEN_EXAMPLE_DONOR


def clear_screening() -> None:
    _forget_screen_typings()
    for key in ("screen", "_screen_sig", "screen_raw", "screen_active"):
        st.session_state.pop(key, None)


def raw_run_panel() -> None:
    hint("The xPONENT CSV of a single antigen bead plate: one well per serum, plus "
         "the negative (and positive) control serum wells. Bead regions are named by "
         "the kit's <b>lot file</b> in ⚙ Reference data. Sample names in the file are "
         "never shown: wells are listed by position.")
    upload = st.file_uploader("xPONENT raw CSV", type=["csv", "txt"], key="screen_raw_file")
    state = st.session_state
    held = state.get("screen_raw")
    if upload is not None:
        signature = (upload.name, upload.size)
        if not held or held[0] != signature:
            _forget_screen_typings()
            try:
                run = parse_xponent_csv(upload.getvalue().decode("utf-8-sig",
                                                                 errors="replace"))
                state["screen_raw"] = (signature, run, None)
            except ValueError as exc:
                state["screen_raw"] = (signature, None, str(exc))
            state["screen_active"] = "raw"
            state.pop("screen_nc_well", None)
            state.pop("screen_pc_well", None)
    elif held and held[0] != "example" and state.get("_raw_upload_seen"):
        clear_screening()                    # removed with the uploader's x
    state["_raw_upload_seen"] = upload is not None
    st.button("Load the synthetic example run (3 sera + controls)", on_click=load_raw_example,
              key="screen_raw_example")


def screening_file() -> None:
    hint("A results export from the vendor software (HLA Fusion, MATCH IT!) or the "
         "LIS, with one or many sera: a sample column groups the rows. Values are "
         "taken as exported; the plate's controls are then reviewed in that software.")
    upload = st.file_uploader(
        "Screening export — single antigen bead results of one or many samples, "
        "negatives included (CSV, Excel or PDF)", type=UPLOAD_TYPES, key="screen_file")
    if upload is not None:
        signature = (upload.name, upload.size)
        if st.session_state.get("_screen_sig") != signature:
            _forget_screen_typings()
            try:
                st.session_state["screen"] = ("ok", split_samples(read_rows(upload)))
            except ValueError as exc:
                st.session_state["screen"] = ("error", str(exc))
            except Exception as exc:  # noqa: BLE001 — show the user any parser fault
                st.session_state["screen"] = ("error", f"Could not read the file: {exc}")
            st.session_state["_screen_sig"] = signature
            st.session_state["screen_active"] = "export"
    elif st.session_state.get("_screen_sig") not in (None, "example") and \
            st.session_state.get("_export_upload_seen"):
        clear_screening()                    # removed with the uploader's x
    st.session_state["_export_upload_seen"] = upload is not None
    st.button("Load the synthetic example export (3 sera)", on_click=load_screen_example,
              key="screen_example")


def references_panel(keys: list[str] | None = None) -> None:
    """The published basis, grouped by topic, with DOI links."""
    shown = [REFERENCES[k] for k in keys] if keys else list(REFERENCES.values())
    for topic in REFERENCE_TOPICS:
        items = [r for r in shown if r.topic == topic]
        if not items:
            continue
        st.markdown(f"**{topic}**")
        for r in items:
            st.markdown(f'<p class="ref">{html.escape(r.citation)} '
                        f'<a href="{html.escape(r.url)}" target="_blank" '
                        f'rel="noopener">doi:{html.escape(r.doi)}</a> · PMID {r.pmid}'
                        f'<br><span class="hint">Used for: {html.escape(r.supports)}'
                        f'</span></p>', unsafe_allow_html=True)


def program_guide_panel(kind: str) -> None:
    """🏥 What to check for the chosen program: each line with its reference."""
    guide = PROGRAM_GUIDES[program]
    lines = guide.vxm if kind == "vxm" else guide.screening
    refs = list(dict.fromkeys(k for _, keys in lines for k in keys))
    with st.expander(f"🏥  {guide.label} — what to check"
                     + (f"  ·  {len(refs)} reference{'s' * (len(refs) != 1)}"
                        if refs else "")):
        st.markdown(f'<p class="hint">{html.escape(guide.focus)}</p>',
                    unsafe_allow_html=True)
        items = []
        for text, keys in lines:
            cites = ", ".join(
                f'<a href="{html.escape(REFERENCES[k].url)}" target="_blank" '
                f'rel="noopener">{html.escape(REFERENCES[k].short)}</a>' for k in keys)
            items.append(f"<li>{html.escape(text)}"
                         + (f' <span class="hint">({cites})</span>' if cites else "")
                         + "</li>")
        st.markdown(f'<ul class="guide">{"".join(items)}</ul>', unsafe_allow_html=True)
        st.markdown(
            f'<p class="hint">Cutoff for this program: <b>{html.escape(cutoff_text())}</b>'
            f' · borderline {html.escape(mfi_cutoff.zone_text())} (🎚 at the top). '
            "A pointer for review from the cited papers' own summaries; the "
            "program's SOP decides.</p>", unsafe_allow_html=True)
        if refs:
            with st.popover("References", width="content"):
                references_panel(refs)


with vxm_guide:
    program_guide_panel("vxm")
with screen_guide:
    program_guide_panel("screening")


def copy_typing(target: str, source: str) -> None:
    st.session_state[target] = st.session_state.get(source, "")


@dataclass
class Screening:
    """Everything the four screening tabs show, computed once per run."""
    imported: object = None              # ScreeningImport
    error: str = ""
    example: bool = False
    lot_label: str = ""
    limits: ControlLimits | None = None
    reviews: dict = None                 # sample number -> ScreeningReview
    number: int = 0                      # the sample being reviewed
    run_date: str = ""


def screen_gen() -> int:
    return st.session_state.get("_screen_gen", 0)


def sample_decisions(number: int) -> dict:
    store = st.session_state.setdefault("_screen_decisions", {})
    return store.setdefault((screen_gen(), number), {})


def sample_records(number: int) -> list:
    return st.session_state.get("_screen_records", {}).get((screen_gen(), number), [])


def current_settings(scr: Screening) -> dict[str, str]:
    """This run's kit, lot, instrument and value: compared with each record."""
    return {"Kit": kit_info["Kit"], "Lot": kit_info["Lot"],
            "Instrument": kit_info["Instrument"],
            "Value": VALUE_SHORT[scr.imported.value_kind]}


def run_controls_panel(scr: Screening) -> None:
    """① for a raw run: control wells, value, limits -> the screening import."""
    state = st.session_state
    signature, run, lot = state["screen_raw"]
    if run is None:
        scr.error = lot or "Could not read the file."
        return
    scr.example = signature == "example"
    lot_map = lot if scr.example else bead_map
    scr.lot_label = ("synthetic example lot (invented regions)" if scr.example
                     else bead_lot_label)
    if not run.wells:
        scr.error = "No wells found. Check for Location / Sample columns."
        return
    if lot_map is None:
        st.info("Load the kit's **bead lot file** in ⚙ Reference data to name the "
                "bead regions.")
        st.button("Open ⚙ Reference data", on_click=go_to, args=("ref",), key="raw_to_ref")
        return
    if scr.example:
        st.warning("Built-in **synthetic example run** with an invented lot map — not a "
                   "patient and not a vendor lot file.")
    guess_nc, guess_pc = guess_control_wells(run)
    wells = [w.location for w in run.wells]

    def well_label(location: str | None) -> str:
        if location is None:
            return "— none —"
        role = (" · named like a negative control" if location == guess_nc else
                " · named like a positive control" if location == guess_pc else "")
        return f"Well {location}{role}"

    st.markdown(f"##### Plate: {len(run.wells)} wells · block “{html.escape(run.data_type)}”"
                f" · lot file {html.escape(scr.lot_label)}", unsafe_allow_html=True)
    nc_col, pc_col, value_col = st.columns(3)
    if state.get("screen_nc_well") not in [None] + wells:
        state.pop("screen_nc_well", None)
    nc = nc_col.selectbox("Negative control serum", [None] + wells, format_func=well_label,
                          index=([None] + wells).index(guess_nc), key="screen_nc_well",
                          help="Needed for NBG and for the bead-by-bead comparison "
                               "with the negative control serum.")
    pc_options = [None] + [w for w in wells if w != nc]
    if state.get("screen_pc_well") not in pc_options:
        state.pop("screen_pc_well", None)
    pc = pc_col.selectbox("Positive control serum (optional)", pc_options,
                          format_func=well_label,
                          index=pc_options.index(guess_pc) if guess_pc in pc_options else 0,
                          key="screen_pc_well")
    kinds = ["nbg", "bc", "raw"] if nc else ["bc", "raw"]
    if state.get("screen_value") not in kinds:
        state.pop("screen_value", None)
    value = value_col.selectbox(
        "Value called", kinds, key="screen_value",
        format_func=lambda k: {"nbg": "NBG (normalised)", "bc": "BC (NC bead subtracted)",
                               "raw": "Raw MFI"}[k],
        help="Which value your SOP reports, and its cutoff, follow the lot IFU. "
             "NBG needs the negative control serum.")
    with st.expander("Acceptance limits — set from your SOP and the lot IFU"):
        l1, l2, l3, l4 = st.columns(4)
        nc_max = l1.number_input("NC bead ≤", 0, 20000, DEFAULT_NC_BEAD_MAX, 50,
                                 key="lim_nc", help="High background above this. Misra 2023 "
                                 "took 500 or more as high; 0 = not checked.")
        pc_min = l2.number_input("PC bead ≥", 0, 50000, DEFAULT_PC_BEAD_MIN, 100,
                                 key="lim_pc", help="Placeholder; the IFU gives the value. "
                                 "0 = not checked.")
        count = l3.number_input("Bead count ≥", 0, 1000, MIN_BEAD_COUNT, 10, key="lim_count")
        nc_serum = l4.number_input("NC serum bead ≤", 0, 20000, 0, 100, key="lim_ncs",
                                   help="Raw MFI of the negative control serum on any "
                                        "antigen bead. 0 = not checked.")
    scr.limits = ControlLimits(int(count), int(nc_max) or None, int(pc_min) or None,
                               int(nc_serum) or None)
    try:
        scr.imported = screening_run(run, lot_map, negative_serum=nc, positive_serum=pc,
                                     value=value, limits=scr.limits, cutoff=mfi_cutoff)
    except ValueError as exc:
        scr.error = str(exc)


def screening_data() -> Screening:
    """① Run & controls: load, check controls, and build every serum's review."""
    scr = Screening(reviews={})
    raw_tab, export_tab = st.tabs(["📈  Luminex raw run (xPONENT CSV)",
                                   "📄  Vendor software / LIS export"])
    with raw_tab:
        raw_run_panel()
    with export_tab:
        screening_file()
    active = st.session_state.get("screen_active")
    with st.container(border=True):
        date_col, clear_col = st.columns([2, 1], vertical_alignment="bottom")
        run_date = date_col.date_input("Test date of this run", value=None,
                                       key="screen_run_date", format="YYYY-MM-DD",
                                       help="Written on the report and the record files, "
                                            "so later sera can be put in order.")
        scr.run_date = run_date.isoformat() if run_date else ""
        if active and clear_col.button("Clear the loaded file", key="screen_clear",
                                       width="stretch"):
            clear_screening()
            st.rerun()
        if active == "raw" and st.session_state.get("screen_raw"):
            run_controls_panel(scr)
        elif active == "export" and st.session_state.get("screen"):
            state = st.session_state["screen"]
            if state[0] == "error":
                scr.error = state[1]
            else:
                scr.imported = state[1]
                scr.example = st.session_state.get("_screen_sig") == "example"
                st.markdown("##### Vendor / LIS export — values as exported")
                if scr.example:
                    st.warning("Built-in **synthetic example** — not a patient.")
        else:
            st.info("Load a raw run or an export above, or one of the synthetic examples.")
    if scr.error:
        st.error(scr.error)
        scr.imported = None
    if scr.imported is None:
        return scr
    if not scr.imported.samples:
        st.error("No specificity and MFI columns found. Check the file layout.")
        scr.imported = None
        return scr

    imported = scr.imported
    for s in imported.samples:
        scr.reviews[s.number] = review_screening(
            s, mfi_cutoff, recipient_alleles=entries(f"screen_rec_{s.number}"),
            donor_alleles=entries(f"screen_don_{s.number}"),
            eplet_table=eplet_table or None, eplet_source=eplet_label,
            decisions=sample_decisions(s.number), value_kind=imported.value_kind)
        records = sample_records(s.number)
        if records:
            scr.reviews[s.number].history = compare_history(
                scr.reviews[s.number], s, records, current=current_settings(scr),
                change_pct=st.session_state.get("screen_change_pct", DEFAULT_CHANGE_PCT))

    if imported.run_checks:
        st.markdown("##### Run controls")
        checks_table(imported.run_checks)
    st.markdown(f"##### {len(imported.samples)} sera — positive at {cutoff_text()} "
                f"({VALUE_SHORT[imported.value_kind]})")
    rows = []
    for s in imported.samples:
        review = scr.reviews[s.number]
        checks = {c.item: c for c in s.checks}
        rows.append({
            "Serum": s.name, "Well": s.well or "—",
            "NC bead": checks["NC bead"].value if "NC bead" in checks else "—",
            "PC bead": checks["PC bead"].value if "PC bead" in checks else "—",
            "Controls": ("⚠ review" if review.checks_to_review else "✓ pass")
            if s.checks else "in vendor software",
            "Positive": len(review.beads),
            "Strongest": review.beads and max(b.mfi for b in review.beads) or None,
            "Possible / likely FP": review.count(FP_POSSIBLE) + review.count(FP_LIKELY),
            "QC excluded": len(s.qc_excluded),
        })
    st.dataframe(rows, width="stretch", hide_index=True,
                 height=min(38 + 35 * len(rows), 420))
    st.caption(("Sera are numbered in plate order; control serum wells are not sera. "
                if imported.source == "xponent" else
                "Samples are numbered in file order. " if imported.by_sample_column else
                "No sample column found: the file is read as one sample. ")
               + "Sample names from the file are never shown or exported — type one "
                 "under the workspace bar to find its number.")
    hint("Next: <b>② Bead review</b> — the positive beads of each serum, its "
         "false-positive review and your decision.")
    return scr


def sample_picker(scr: Screening) -> None:
    """Above the screening tabs: which serum ②, ③ and ④ show."""
    imported = scr.imported
    numbers = [s.number for s in imported.samples]
    state = st.session_state
    pick_col, find_col = st.columns([2, 1], vertical_alignment="bottom")
    typed = find_col.text_input("Find a sample by its ID", key="screen_find",
                                placeholder="as written in the file",
                                help="Only searched for; never shown, stored or exported.")
    match = find_sample(imported, typed) if typed.strip() else None
    if typed.strip():
        if match is None:
            find_col.caption("Not in this file.")
        elif state.get("_screen_find_applied") != typed:
            state["screen_pick"] = match.number
            state["_screen_find_applied"] = typed
    if state.get("screen_pick") not in numbers:
        state["screen_pick"] = numbers[0]

    def describe(n: int) -> str:
        review = scr.reviews[n]
        sample = imported.samples[n - 1]
        return (f"{sample.name}" + (f" · well {sample.well}" if sample.well else "")
                + f" · {len(review.final_beads)} positive"
                + (" · ⚠ controls" if review.checks_to_review else ""))

    scr.number = pick_col.selectbox("Serum to review", numbers, key="screen_pick",
                                    format_func=describe)
    if match is not None:
        find_col.caption(f"That ID is **{match.name}**.")


def decision_editor(review, number: int, value_name: str) -> None:
    """The reviewer's call per positive bead. Keyed by a version that moves on
    after each edit, so a stale edit never lands on a re-sorted row."""
    state = st.session_state
    version_key = f"_dec_ver_{screen_gen()}_{number}"
    key = f"dec_{screen_gen()}_{number}_{state.get(version_key, 0)}"
    labels = [b.label for b in review.beads]
    with_nc = any(b.over_nc is not None for b in review.beads)

    def apply() -> None:
        decisions = sample_decisions(number)
        for row, change in state[key]["edited_rows"].items():
            if "Decision" in change and change["Decision"]:
                decisions[labels[int(row)]] = change["Decision"]
        state[version_key] = state.get(version_key, 0) + 1

    rows = []
    for b in review.beads:
        row = {"Bead": b.label, value_name: b.mfi}
        if with_nc:
            row["× NC serum"] = None if b.over_nc is None else round(b.over_nc, 1)
        row.update({"Borderline": "yes" if b.borderline else "",
                    "Automatic review": b.verdict, "Decision": review.decision(b.label)})
        rows.append(row)
    st.data_editor(
        rows, key=key, on_change=apply, hide_index=True, width="stretch",
        disabled=[c for c in rows[0] if c != "Decision"],
        column_config={"Decision": st.column_config.SelectboxColumn(
            "Decision", options=list(DECISIONS), required=True,
            help="positive: in the final list · unresolved: in the list, marked for "
                 "follow-up · excluded: left out, and listed in the report with its reason")})


def set_all_decisions(number: int, labels: list[str], decision: str | None) -> None:
    decisions = sample_decisions(number)
    for label in labels:
        if decision is None:
            decisions.pop(label, None)
        else:
            decisions[label] = decision
    key = f"_dec_ver_{screen_gen()}_{number}"
    st.session_state[key] = st.session_state.get(key, 0) + 1


def use_screen_sample(sample, review, recipient: list[str], donor: list[str]) -> None:
    """Hand one serum's FINAL list (and its typings) to the crossmatch."""
    excluded = {b.label for b in review.excluded_beads}
    kept = [a for a in sample.panel.antibodies if a.label not in excluded]
    chosen = [a for a in kept if (not import_positives_only
                                  or mfi_cutoff.lowered().positive(a.specificity, a.mfi))]
    converted, _ = antibodies_for_crossmatch(AntibodyImport(antibodies=chosen))
    st.session_state["panel"] = AntibodyImport(kept, method=sample.panel.method)
    loaded = {"antibody_text": "\n".join(f"{a.specificity},{a.mfi}" for a in converted)}
    if recipient:
        loaded["recipient_text"] = "\n".join(recipient)
    if donor:
        loaded["donor_text"] = "\n".join(donor)
    st.session_state.update(loaded)
    example = (st.session_state.get("_screen_sig") == "example"
               or (st.session_state.get("screen_raw") or ("",))[0] == "example")
    st.session_state["_screen_example_inputs"] = loaded if example else {}
    for other, (_, default) in DEMO_INPUTS.items():
        if other not in loaded and st.session_state.get(other) == default:
            st.session_state[other] = ""
    st.session_state["_vxm_flash"] = (
        f"{sample.name}: final positive list"
        + (" and typings" if recipient or donor else "")
        + f" loaded from 🧪 Antibody screening ({len(excluded)} excluded bead(s) left out).")
    go_to("vxm")


def bead_review_tab(scr: Screening) -> None:
    imported = scr.imported
    number = scr.number
    sample, review = imported.samples[number - 1], scr.reviews[number]
    value_name = VALUE_SHORT[imported.value_kind]
    if scr.example:
        st.warning("Built-in **synthetic example** — not a patient.")
    if not eplet_table:
        st.info("No eplet table: only the self-allele check can run. Choose one in "
                "⚙ Reference data (the illustrative demo table works with the example).")
    elif eplet_label.startswith("illustrative"):
        st.warning("Eplets from the illustrative demo table — not for a patient.")

    metrics = st.columns(4)
    metrics[0].metric("Positive beads", len(review.beads))
    metrics[1].metric("Final positive", len(review.final_beads),
                      help="Positive beads not excluded by you")
    metrics[2].metric("Possible / likely FP",
                      review.count(FP_POSSIBLE) + review.count(FP_LIKELY))
    metrics[3].metric("Controls", "review" if review.checks_to_review
                      else ("pass" if review.checks else "—"))

    if review.checks_to_review:
        st.warning("**Controls to review for this serum:** " + md_safe("; ".join(
            f"{c.item} {c.value} ({c.limit})" for c in review.checks_to_review)))
    if review.checks:
        with st.expander("Controls for this serum", expanded=bool(review.checks_to_review)):
            checks_table(review.checks)

    typed = bool(entries(f"screen_rec_{number}") or entries(f"screen_don_{number}"))
    with st.expander("Typings for this serum — for the self and DSA checks",
                     expanded=not typed):
        rec_col, don_col = st.columns(2, gap="large")
        with rec_col:
            st.text_area("Patient's HLA typing (one per line)", key=f"screen_rec_{number}",
                         height=120, placeholder="A*01:01\nA*03:01\n…",
                         help="Needed for the self-allele and self-eplet checks.")
            st.button("Copy the recipient typing from 🧬 vXM", key=f"screen_cr_{number}",
                      on_click=copy_typing, args=(f"screen_rec_{number}", "recipient_text"))
        with don_col:
            st.text_area("Donor's HLA typing — optional, for the DSA review",
                         key=f"screen_don_{number}", height=120,
                         help="2-field alleles allow the allele-level DSA review.")
            st.button("Copy the donor typing from 🧬 vXM", key=f"screen_cd_{number}",
                      on_click=copy_typing, args=(f"screen_don_{number}", "donor_text"))
        hint("Typings typed here stay with this file only; loading another file clears them.")

    st.markdown("##### Positive beads — your decision")
    if review.beads:
        hint("Every positive bead stays in the final list until you decide otherwise. "
             "<b>Excluded</b> beads are listed in the report with the reason.")
        decision_editor(review, number, value_name)
        b1, b2, _ = st.columns([1.2, 1.4, 2])
        labels = [b.label for b in review.beads]
        b1.button("Reset decisions", key=f"dec_reset_{number}", on_click=set_all_decisions,
                  args=(number, labels, None), width="stretch")
        likely = [b.label for b in review.beads if b.verdict == FP_LIKELY]
        if likely:
            b2.button(f"Mark {len(likely)} likely FP unresolved", key=f"dec_likely_{number}",
                      on_click=set_all_decisions, args=(number, likely, DECISION_UNRESOLVED),
                      width="stretch")
        st.markdown("##### Why — automatic review and published basis")
        with_nc = any(b.over_nc is not None for b in review.beads)
        review_table(["Bead", value_name, "Review"] + (["× NC serum"] if with_nc else [])
                     + ["Decision", "Reason and published basis"], [
            review_row(f"{b.label} · {b.hla_class}", b.mfi, VERDICT_TAG[b.verdict],
                       b.verdict, b.reasons, b.refs, borderline=bool(b.borderline),
                       after=([f'<td class="n">{"—" if b.over_nc is None else f"{b.over_nc:.1f}"}'
                               f'<div class="basis">raw {b.raw:.0f} / {b.nc_serum:.0f}</div></td>'
                               if b.over_nc is not None else '<td class="n">—</td>']
                              if with_nc else [])
                       + [f"<td>{tag(review.decision(b.label), DECISION_TAG[review.decision(b.label)])}</td>"])
            for b in review.beads])
    else:
        st.info(f"No bead at {cutoff_text()}.")
    if review.near:
        st.warning("**Just under the cutoff** (borderline negative, not called "
                   "positive): " + md_safe(", ".join(
                       f"{label} {mfi} (cutoff {cut})" for label, mfi, cut in review.near)))
    if sample.qc_excluded:
        with st.expander(f"{len(sample.qc_excluded)} bead(s) left out on QC — not called"):
            st.write("\n".join(f"- {md_safe(e)}" for e in sample.qc_excluded))
    if review.donor_typed:
        st.markdown("##### Donor-specific antibodies — allele-level review")
        if review.dsa:
            review_table(["Donor", "Antibody", "MFI", "Review", "Reason and published basis"], [
                review_row(d.antibody, d.mfi or "—", DSA_TAG[d.verdict], d.verdict,
                           d.reasons, d.refs, extra=[d.donor_entry],
                           borderline=bool(d.borderline))
                for d in review.dsa])
        else:
            st.success("No antibody at or above the cutoff meets the donor.")
        if review.near_dsa:
            st.warning("**Donor-specific antibody just under the cutoff** (not "
                       "called): " + md_safe(", ".join(review.near_dsa)))
        if review.unmapped_donor:
            st.caption("Donor entries without serology (not compared): "
                       + md_safe(", ".join(review.unmapped_donor)))
    for note in review.notes:
        st.caption(note)
    if sample.panel.skipped:
        with st.expander(f"{len(sample.panel.skipped)} rows not read"):
            st.dataframe([{"Row": r.source_row, "Reason": r.reason}
                          for r in sample.panel.skipped], width="stretch", hide_index=True)

    final_list_box(scr)
    hint("A lead for review, not a call: confirm with acid-treated beads or iBeads, a "
         "second vendor, adsorption or a cell-based crossmatch under the laboratory's SOP.")


def final_list_box(scr: Screening) -> None:
    number = scr.number
    sample, review = scr.imported.samples[number - 1], scr.reviews[number]
    with st.container(border=True, key="final_list"):
        st.markdown(f"##### Final positive list — {sample.name}")
        groups = final_antigens(review)
        cols = st.columns(2)
        for col, klass in zip(cols, ("Class I", "Class II")):
            col.markdown(f"**{klass}**<br><span class='mono'>"
                         + html.escape(", ".join(groups[klass]) or "none") + "</span>",
                         unsafe_allow_html=True)
        if groups["Other"]:
            st.caption("No serologic equivalent: " + md_safe(", ".join(groups["Other"])))
        if review.excluded_beads:
            st.caption("Excluded by you: " + md_safe(", ".join(
                b.label for b in review.excluded_beads)))
        st.button("Use this final list for the crossmatch →", key=f"screen_use_{number}",
                  type="primary", on_click=use_screen_sample,
                  args=(sample, review, entries(f"screen_rec_{number}"),
                        entries(f"screen_don_{number}")))
        hint("Sends the final positive list, the full bead panel (excluded beads left "
             "out) and the typings above to 🧬 Virtual crossmatch → ② Review.")


def record_settings(scr: Screening, sample) -> list[tuple[str, str]]:
    return [("Software", _engine.SOFTWARE), ("Test date", scr.run_date),
            ("Program", PROGRAMS[program]), ("Kit", kit_info["Kit"]), ("Lot", kit_info["Lot"]),
            ("Instrument", kit_info["Instrument"]),
            ("Value", VALUE_SHORT[scr.imported.value_kind]),
            ("Cutoff", mfi_cutoff.describe()),
            ("Source", "xPONENT raw run" if scr.imported.source == "xponent"
             else "vendor / LIS export"),
            ("Serum", sample.name + (f", well {sample.well}" if sample.well else ""))]


def history_tab(scr: Screening) -> None:
    number = scr.number
    sample, review = scr.imported.samples[number - 1], scr.reviews[number]
    state = st.session_state
    st.markdown(f"#### {sample.name} — compared with earlier sera")
    hint("Each serum can be saved as a <b>record file</b> (CSV: every bead, its value, "
         "the call and your decision; no name or identifier — file it with the "
         "patient's chart). Load this patient's earlier records here to see what is "
         "new, gone, rising or falling. They are read in memory only.")
    gen, store = screen_gen(), state.setdefault("_screen_records", {})
    key = f"screen_hist_{gen}_{number}"
    shown = state.setdefault("_hist_shown", {})
    uploads = st.file_uploader("Earlier record files of this patient", type=["csv"],
                               accept_multiple_files=True, key=key)
    if uploads:
        records, errors = [], []
        for upload in uploads:
            try:
                records.append(parse_screening_record(
                    upload.getvalue().decode("utf-8-sig", errors="replace"), upload.name))
            except ValueError as exc:
                errors.append(str(exc))
        store[(gen, number)] = records
        for error in errors:
            st.error(md_safe(error))
    elif shown.get(key) and store.get((gen, number)):
        store.pop((gen, number), None)          # removed with the uploader's x
    elif store.get((gen, number)):
        st.caption(f"Using {len(store[(gen, number)])} record(s) loaded earlier for this "
                   "serum. Upload again to replace.")
    for other in list(shown):
        shown[other] = False
    shown[key] = bool(uploads)
    # The reviews were built in ① before this upload was read: refresh this one.
    records = store.get((gen, number), [])
    review.history = (compare_history(
        review, sample, records, current=current_settings(scr),
        change_pct=state.get("screen_change_pct", DEFAULT_CHANGE_PCT)) if records else None)

    st.slider("A change counts at ± % of the earlier value", 5, 100, DEFAULT_CHANGE_PCT, 5,
              key="screen_change_pct",
              help="Default 25%: MFI varied about 25% between laboratories on one SOP "
                   "(Reed 2013). Set it from your own laboratory's reproducibility data. "
                   "Only beads positive now or before are classed as rising or falling.")
    history = review.history
    if history is None or not history.records:
        st.info("No earlier record loaded for this serum.")
    else:
        counts = [(s, history.count(s)) for s in (TREND_NEW, TREND_UP, TREND_DOWN, TREND_GONE)]
        cols = st.columns(4)
        for col, (status, n) in zip(cols, counts):
            col.metric(status.capitalize(), n)
        for text, refs in history.warnings:
            st.markdown(f'<div class="warnbox">⚠ {html.escape(text)}'
                        f'<div class="basis">{basis_links(refs)}</div></div>',
                        unsafe_allow_html=True)
        show_all = st.toggle("Show every bead (off: positives and changes only)",
                             key="hist_all")
        trends = history.trends if show_all else [
            t for t in history.trends if t.is_positive or t.was_positive
            or t.status not in (TREND_NEGATIVE, TREND_NOT_BEFORE, TREND_NOT_NOW)]
        esc = html.escape
        review_table(["Bead"] + [esc(r.label) for r in history.records]
                     + ["Now", "Change", "Status"], [
            [f'<td class="b">{esc(t.label)}</td>']
            + [f'<td class="n">{"—" if v is None else v}</td>' for v in t.history]
            + [f'<td class="n"><b>{"—" if t.current is None else t.current}</b></td>',
               f'<td class="n">{"—" if t.pct is None else f"{t.change:+d} ({t.pct:+.0f}%)"}</td>',
               f"<td>{tag(t.status, TREND_TAG[t.status])}</td>"] for t in trends])
        hint("Records are put in order by their test date. MFI depends on the kit, lot, "
             "instrument and value type, so a record that differs in any of them is "
             "flagged above.")
    st.markdown("##### Save this serum as a record")
    if not scr.run_date:
        st.caption("Set the run's test date in ① Run & controls first, so the record "
                   "can be put in order later.")
    st.download_button(
        f"⬇  Record of {sample.name} (CSV)",
        screening_record_csv(review, sample, settings=record_settings(scr, sample)),
        file_name=f"hla_screening_record_{scr.run_date or 'undated'}_sample{number}.csv",
        mime="text/csv", key="record_csv_hist")


def screen_report_settings(scr: Screening) -> list[tuple[str, str]]:
    imported = scr.imported
    limits = scr.limits
    rows = [("Software", _engine.SOFTWARE), ("Test date", scr.run_date or "not given"),
            ("Program", PROGRAMS[program]), ("Kit", kit_info["Kit"]), ("Lot", kit_info["Lot"] or "not given"),
            ("Instrument", kit_info["Instrument"] or "not given"),
            ("Source", "xPONENT raw run" if imported.source == "xponent"
             else "vendor software / LIS export (values as exported)")]
    if imported.source == "xponent":
        rows.append(("Lot file", scr.lot_label))
        if limits is not None:
            rows.append(("Control limits", "; ".join(
                [f"NC bead <= {limits.nc_bead_max}" if limits.nc_bead_max else
                 "NC bead not checked",
                 f"PC bead >= {limits.pc_bead_min}" if limits.pc_bead_min else
                 "PC bead not checked",
                 f"bead count >= {limits.min_count}",
                 f"NC serum <= {limits.nc_serum_max}" if limits.nc_serum_max else
                 "NC serum beads not checked"])))
    rows += [("Value", VALUE_LABELS[imported.value_kind]),
             ("MFI cutoff", mfi_cutoff.describe()),
             ("Cutoff table", mfi_cutoff.source or "none (one cutoff)"),
             ("Borderline zone", mfi_cutoff.zone_text()),
             ("Eplet table", eplet_label if eplet_table else "none"),
             ("Serology source", serology_source()),
             ("Sample IDs", "not included; sera numbered in plate / file order")]
    if scr.example:
        rows.append(("Input data", "BUILT-IN SYNTHETIC EXAMPLE"))
    return rows


def screen_report_tab(scr: Screening) -> None:
    number = scr.number
    imported = scr.imported
    sample, review = imported.samples[number - 1], scr.reviews[number]
    st.markdown("#### Screening report")
    hint("Per serum, in sign-out order: summary, <b>final positive list</b>, controls, "
         "positive beads with the automatic review and <b>your decision</b>, change from "
         "earlier sera, DSA review, interpretation with numbered references, then the "
         "assay settings, your comments and a sign-off line. No sample name or patient "
         "identifier is printed.")
    with st.expander("Interpretation written into the report for " + sample.name,
                     expanded=True):
        for text, refs in screening_comments(review):
            st.markdown(f'<p class="ref">• {html.escape(text)} '
                        f'<span class="basis">{basis_links(refs) if refs else ""}</span></p>',
                        unsafe_allow_html=True)
    st.text_area("Reviewer's comments", key="screen_comments", height=90,
                 placeholder="e.g. Confirmed with a second kit; DR4 excluded after "
                             "acid-treated beads — no patient identifiers")
    settings = screen_report_settings(scr)
    with st.expander("Assay and settings printed on the report"):
        st.dataframe([{"Setting": k, "Value": v} for k, v in settings],
                     hide_index=True, width="stretch")
    stamp_now = build_screening_report([], settings=settings).generated
    stamp = stamp_now[:16].replace("-", "").replace(":", "").replace("T", "_")
    comments = st.session_state.get("screen_comments", "")
    one, every, record = st.columns(3)
    try:
        one.download_button(
            f"⬇  {sample.name} (PDF)", screening_report_to_pdf(build_screening_report(
                [review], settings=settings, comments=comments,
                run_checks=imported.run_checks, program=program)),
            file_name=f"hla_screening_sample{number}_{stamp}.pdf",
            mime="application/pdf", type="primary", key="screen_pdf_one", width="stretch")
        every.download_button(
            f"⬇  All {len(imported.samples)} sera (PDF)",
            screening_report_to_pdf(build_screening_report(
                list(scr.reviews.values()), settings=settings, comments=comments,
                run_checks=imported.run_checks, program=program)),
            file_name=f"hla_screening_all_{stamp}.pdf", mime="application/pdf",
            key="screen_pdf_all", width="stretch")
    except RuntimeError as exc:
        st.error(str(exc))
    record.download_button(
        f"⬇  Record of {sample.name} (CSV)",
        screening_record_csv(review, sample, settings=record_settings(scr, sample)),
        file_name=f"hla_screening_record_{scr.run_date or 'undated'}_sample{number}.csv",
        mime="text/csv", key="record_csv_report", width="stretch")
    with st.expander(f"Published basis — {len(review.cited)} references cited for "
                     f"{sample.name} (all {len(REFERENCES)} below)"):
        references_panel(review.cited)
        st.markdown("---")
        references_panel([k for k in REFERENCES if k not in review.cited])


def screening_status(scr: Screening) -> None:
    imported = scr.imported
    if imported is None:
        load_value, load_css = "load a raw run or an export", ""
        control_value, control_css = "—", ""
        review_value, review_css = "—", ""
    else:
        load_value = (f"{len(imported.samples)} sera · "
                      + ("raw run" if imported.source == "xponent" else "export")
                      + f" · {VALUE_SHORT[imported.value_kind]}"
                      + (" · <b>example</b>" if scr.example else ""))
        load_css = "warn" if scr.example else "ok"
        to_review = sum(bool(r.checks_to_review) for r in scr.reviews.values())
        run_review = any(c.status == CONTROL_REVIEW for c in imported.run_checks)
        if imported.source != "xponent":
            control_value, control_css = "reviewed in the vendor software", ""
        elif to_review or run_review:
            control_value = (f"{to_review} serum(s) to review"
                             + (" · run" if run_review else ""))
            control_css = "warn"
        else:
            control_value, control_css = "all within limits", "ok"
        decided = sum(len(sample_decisions(n)) for n in scr.reviews)
        positives = sum(len(r.beads) for r in scr.reviews.values())
        review_value = f"{decided} of {positives} positive beads decided"
        review_css = "ok" if positives and decided >= positives else ""
    arrow = '<span class="arrow">→</span>'
    st.markdown('<div class="flow">' + stage("① Run", load_value, load_css) + arrow
                + stage("Controls", control_value, control_css) + arrow
                + stage("② Review", review_value, review_css) + arrow
                + stage("④ Report", "ready" if imported else "—",
                        "ok" if imported else "") + "</div>", unsafe_allow_html=True)


with sc_run:
    screening = screening_data()
with screen_status:
    screening_status(screening)
if screening.imported is not None:
    with screen_picker:
        sample_picker(screening)
    with sc_review:
        bead_review_tab(screening)
    with sc_history:
        history_tab(screening)
    with sc_report:
        screen_report_tab(screening)
else:
    for tab in (sc_review, sc_history, sc_report):
        with tab:
            st.info("Load a run or an export in ① Run & controls first.")
    with sc_report:
        with st.expander(f"Published basis — {len(REFERENCES)} references"):
            references_panel()
