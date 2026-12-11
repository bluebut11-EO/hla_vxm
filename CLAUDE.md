# hla_vxm — HLA Virtual Crossmatch

A small, self-contained virtual crossmatch (vXM) engine for HLA / immunogenetics,
with a Streamlit web UI. It bridges molecular HLA typing -> serologic antigen
equivalents -> a predicted donor/recipient crossmatch result.

**Portfolio project.** The goal is a clean, reviewable demonstration of HLA domain
logic implemented in well-structured Python. Favor readability over cleverness.

## Data & safety
- All data in this repo is SYNTHETIC and de-identified. Never add real patient
  data (PHI): no real typings, antibody results, names, or identifiers.
- The reference tables in `hla_vxm.py` (serologic equivalents, split->broad map)
  are small ILLUSTRATIVE subsets. A production version would load the official
  UNOS antigen-equivalency tables and the IMGT/HLA WHO dictionary.

## Files
- `hla_vxm.py` — the engine (no UI). Allele->serologic conversion, MFI-cutoff
  unacceptable-antigen derivation, broad/split-aware crossmatch, report formatting.
- `app.py` — the Streamlit UI. It only builds the screen; it imports all logic
  from `hla_vxm.py`. Keep this engine/UI separation intact.
- `requirements.txt` — dependencies (streamlit, openpyxl, pdfplumber,
  reportlab, hla-serologic-converter).
- `desktop/` — the desktop app (see "Desktop app" below).
- `docs/index.html` — the public project site (GitHub Pages, static, no
  scripts). Feedback goes to GitHub issue forms (`.github/ISSUE_TEMPLATE/`),
  which forbid patient data.
- `README.md`, `CHANGELOG.md`, `CITATION.cff` — front page, versions, citation.

## Versions
- `__version__` in `hla_vxm.py` (SemVer). `SOFTWARE` ("Open HLA vXM x.y.z")
  is printed in the sidebar and in the settings of EVERY report, so a result
  traces to the code that made it. MAJOR = a change that can alter a call or
  a report's meaning; MINOR = features; PATCH = fixes that change no call.
- A release = bump `__version__`, CITATION.cff and CHANGELOG.md together,
  merge, then tag `vX.Y.Z` on main: the Desktop app workflow attaches the
  three builds to the GitHub release.

## App layout (`app.py`)
- THREE WORKSPACES at the top (`WORKSPACES`, a segmented control):
  🧬 Virtual crossmatch, 🧪 Antibody screening, ⚙ Reference data. All three
  are BUILT ON EVERY RUN and the inactive ones hidden with CSS
  (`.st-key-ws_<name>{display:none}`): a widget that is not built loses its
  value, so switching must not skip building. `go_to(ws)` switches.
- Settings sit in pop-overs under the workspace bar (reachable on a phone):
  🏥 Program (both workspaces), 🎚 MFI cutoff + borderline zone (both,
  PER PROGRAM), 🧬 Case (vXM only, `case_box`: relationship, grade, DQ/DP
  mode, positives only). The sidebar shows only the reference data in use.
- vXM: a status strip (Data -> Review -> Result -> Report), the program
  checklist, then ① Data (identifiers, typing files, recipient antibodies),
  ② Review (the three input boxes, typing comparison), ③ Results (verdict;
  Crossmatch & DSA / Typing trace / Match grade / Eplets), ④ Reports
  (Crossmatch report PDF + XML; Match report; Typing report).
- Screening: status strip, program checklist, sample picker, then
  ① Run & controls ② Bead review ③ History ④ Report (see below).
- The stage tab bars (`stage_tabs`, `screen_tabs`) are pinned under the
  header (`position: sticky`) and styled as a pill menu; their selectors use
  the full direct-child chain from `.st-key-…` (via `:is(...)`): a
  descendant selector would also restyle the nested tabs.
- ⚙ Reference data is FILLED FIRST in code though shown last: every other
  stage reads the serology source and tables it sets.
- Results are recomputed on every change (`run_analysis`); there is no run
  button, so nothing on screen can be stale.
- "Use as … →" also stores the full bead panel (`panel`, negatives
  included) for the antibody eplet analysis.

## Transplant programs (`PROGRAMS`, `PROGRAM_GUIDES`, `program_transplant`)
- HSCT (bone marrow), kidney, liver, heart, lung, pancreas, intestine,
  other. `program_transplant` gives the comparison convention (HSCT = allele
  grade both directions; the rest = solid organ, HvG).
- Each program keeps its OWN cutoff and zone: the values live in
  `_program_cutoffs` (a plain dict, since an unshown slider forgets) and
  seed the slider keys `cutoff_<program>` / `zone_<program>`. Never invent
  a program's default: every program starts at the general default.
- A cutoff table may have a Program column (`parse_cutoff_table(rows,
  program)`): program row > "Solid organ" row (all but HSCT) > blank/"All"
  row. An unknown program name is listed as a problem.
- `ProgramGuide`: what to check per program for vXM and for screening, each
  line with reference keys, written from the cited paper's own summary. A
  program without its own consensus says so; never fill one from memory.
  Shown in both workspaces and as "Program checks" in the screening PDF;
  both reports and the screening record name the program.

## Domain logic (so edits stay correct)
- A donor allele (e.g. `A*02:01`) maps to a serologic antigen (`A2`).
- The recipient's "unacceptable antigens" (UA) are the antibody specificities
  with MFI >= the cutoff (default 3000), or >= their locus cutoff (below).
- Crossmatch is POSITIVE if a donor antigen is directly in the UA set, OR its
  broad parent is in the UA set (a broad-reactive antibody covers its splits).
  A split-specific antibody does NOT flag a sibling split.
- Unmapped alleles are surfaced as indeterminate, never silently dropped.
- DQA1 / DPA1 / DPB1 (`ALLELE_LEVEL_GENES`) have no serologic antigens, so
  their antibodies are compared ALLELE to allele (`alleles_match`): equal at
  the lower resolution of the two, max 2 fields. A 1-field donor typing
  (UNet "DQA1*05") cannot rule an antibody out, so it counts as a match.
- `antibody_targets` turns one specificity into crossmatch targets: antigens
  for class I / DRB / DQB1 (alleles converted), alleles for DQA1/DPA1/DPB1.
- DQ / DP chain mode (`chain_mode`, sidebar option; labs differ):
  "separate" — a heterodimer bead ("DQA1*05:01/DQB1*02:01") counts for EACH
  chain at the vendor's level (alpha first field, DQB1 serology, DPB1 first
  field); either chain in the donor is a hit (may over-call).
  "complex" — when the molecular name gives both chains it is ONE antigen
  (`heterodimer_hits`): the donor must carry both, any alpha with any beta
  (cis or trans). A chain the donor was not typed for, or a serology-only
  beta ("DQ2"), cannot rule it out and counts. Without a molecular name only
  the serology is known, so both modes read the antibody the same way.
- Eplet mismatch (HLAMatchmaker principle, `eplet_mismatch`): a donor eplet is a
  mismatch only if it is absent from ALL of the recipient's own alleles of the
  same HLA class (intra- and inter-locus). Reported per locus beside the classic
  antigen-mismatch count. A locus is "indeterminate" if any relevant allele has
  no eplet data. The `EPLETS` table and `EPLET_HIGH_RISK_THRESHOLD` cut-offs are
  ILLUSTRATIVE teaching data, not the HLA Eplet Registry.

## Serology source (`allele_to_serology`, `use_imgt_serology`)
- Every allele -> antigen lookup goes through `allele_to_serology()`; never
  read `SEROLOGIC_EQUIVALENTS` directly in new code.
- Default is the built-in table (no network, no disk at import).
  `use_imgt_serology()` switches to the companion project
  hla-serologic-converter (`hla_sero`), which reads the installed
  IPD-IMGT/HLA WMDA release. It never updates over the network unless
  `update=True`.
- hla-sero statuses: mapped -> used; assumed -> used + note; null -> no
  antigen + note; ambiguous / not-found / anything else -> indeterminate.
  DQA1/DPA1/DPB1 have no classical serology (see allele-level antibodies).
- `use_imgt_files()` loads a lab's UPLOADED WMDA files (four files or a
  zip of the release's wmda folder, `wmda_files_from_uploads`). They are
  public reference files, not patient data; they sit in a temporary folder
  only while hla-sero reads them. Cached by content hash.
- `tests/test_serology_source.py` uses synthetic WMDA files: `python -m pytest`.
- The active serology source and NMDP table are ContextVars, NOT module
  globals: Streamlit sessions are threads of one process, and a global let
  one user's uploaded files decide another user's crossmatch. The app sets
  both on every run before computing.
- Reference uploads (WMDA, eplet, NMDP, bead lot, MFI cutoff table) are KEPT for the session
  (`kept_reference` in app.py): a file_uploader forgets its files when it
  leaves the screen, so switching a source away and back lost them. The
  uploader's x clears the kept copy; "Remove" clears a restored one.
- Desktop only, opt-in ("Remember these reference files on this computer"):
  those kinds are saved in a per-user folder (`reference_store_dir`,
  `save_reference_files`; only `REFERENCE_KINDS`, bare file names) and a new
  session opens their source on "upload". Unticking deletes the folder. Never
  patient files, and never on the web app (a hosted server is shared).
- Crossmatch report settings name the serology source, eplet table, NMDP
  code table and bead lot file, so a result traces to its reference data.
- Text from files or the user that reaches `unsafe_allow_html` goes through
  `html.escape`, and into Markdown through `md_safe` (escapes all Markdown
  control characters): a crafted WMDA/lot/eplet file could otherwise run
  script on the app's origin or make the browser fetch an outside URL.

## Antibody eplet analysis (`eplet_antibody_analysis`)
- Input: the FULL bead panel (negatives included; `ab_full` in the app),
  each bead's allele (molecular name; a vendor-serology-only bead is listed,
  not analysed), the recipient's typing, and an eplet table the LAB supplies
  (`parse_eplet_table`; HLA Eplet Registry). Never bundle registry data; the
  `EPLETS` demo table is labelled illustrative wherever it is offered.
- Candidate eplet: on a positive bead and on NONE of the recipient's alleles.
  Consistent: no negative bead carries it. "Explains": greedy set cover of
  the positive beads by consistent eplets; leftover positives are listed.
- Class I and class II are analysed apart. A DQ/DP bead's eplets are the
  union of its two chains. Missing table entries (bead, recipient, donor)
  are listed — a missing recipient allele means a self eplet could be
  proposed. Donor alleles carrying a consistent eplet are shown.
- It is an interpretation aid for review, not a call; the UI says so.

## MFI cutoffs (`MfiCutoffs`, `parse_cutoff_table`, `specificity_locus`)
- Every MFI comparison goes through ONE `MfiCutoffs` (default, per-locus table,
  borderline fraction). Functions still accept a plain number (`as_cutoffs`);
  never compare `mfi >= cutoff` directly in new code.
- The per-locus table is the LAB's SOP, uploaded in ⚙ Reference (reference
  data, like WMDA). Lookup: locus key (A, B, C, DRB1, DRB3/4/5, DQB1, DQA1,
  DPB1, DPA1) -> "Class I"/"Class II" -> default. DR51/52/53 = DRB5/3/4. A
  DQ/DP heterodimer bead follows its BETA chain. Unreadable rows are listed.
  The built-in example table is illustrative and labelled so.
- Borderline zone (sidebar, default ±20 %): MARKS only, never changes a call
  (a MAJOR change would). Above the cutoff inside the zone = "borderline
  positive"; under it = "borderline negative", and a donor-specific one is
  listed (`near_cutoff`, from a crossmatch at the zone's lower edge) so a
  near-miss DSA never passes silently. "Positives only" import keeps the zone.
- Reports name the cutoffs, the table and the zone in their settings.

## Report export (`build_report`, `report_to_xml`, `report_to_pdf`)
- One `VxmReport` (settings, typings + serology, antibodies, DSA, typing
  trace, match grade, eplets, interpretation, reviewer comments,
  disclaimer), two writers, built in memory for `st.download_button`.
- `crossmatch_verdict`: POSITIVE (any DSA) / INDETERMINATE (no DSA but an
  unmapped donor entry) / NEGATIVE. Never a green NEGATIVE over a gap.
- NO patient identifiers in the crossmatch export — `build_report` never
  receives them (the typing report is the opt-in exception, see below).
  A report built while example inputs remain says so in its settings.
- `eplet_mismatch(..., table)` uses the lab's eplet table when one is
  loaded; otherwise the illustrative `EPLETS`, and the report says which.

## NMDP codes, G / P groups (`expand_mac`, `typing_groups`, `use_mac_table`)
- An NMDP code ("A*02:AB") expands with the NMDP table (numer.v3): a bare
  subtype keeps the family (A*02:01/A*02:02), one with its own first field
  replaces it ("01:01/02:01"). "XX" is NOT a code here; hla-sero reads it.
- NMDP ADDS codes and never changes one, so an old table is incomplete, not
  wrong: an unknown code is flagged, never guessed. The app downloads the
  table only when the user presses the button, at most daily, cached ONCE
  per server (`st.cache_resource`), or
  takes an upload; a failed download is remembered for the session.
- The NMDP table is LARGE. Nothing may fetch or parse it on a page load,
  and it is NEVER held in memory: a download or upload is streamed line by
  line into a SQLite index in the temp folder (`build_mac_index`) and each
  code is looked up on demand (`MacTable.subtypes`). Holding it as Python
  objects ran the hosted app out of memory ("Oh no. Error running app", no
  traceback). The index is public reference data, never patient data.
  `parse_mac_table` (in memory) is for small text only, e.g. tests.
- `allele_to_serology` reads an NMDP code: one antigen across its alleles ->
  mapped; otherwise ambiguous (candidates) -> indeterminate, never dropped.
- G / P need the IPD-IMGT/HLA source (`allele_groups`). A 2-field allele
  spans several G groups — resolution, not ambiguity. "Ambiguous" means more
  than one P group or antigen. Conversion to a G or P code only where ONE
  exists; the rest stay as codes and are listed.

## Typing report (`build_typing_report`, `typing_report_to_pdf`)
- One party: locus grid (two rows per locus: typing, G, P, serology, note),
  ambiguity list, settings, comments, sign-off line. A third entry at a gene
  is listed under the table, not dropped.
- Recipient: positive specificities (>= cutoff) by class I / II side by
  side, unacceptable antigens, and a cPRA the USER enters with its basis
  (it is calculated elsewhere, e.g. the OPTN calculator; we do not compute it).

## Match report (`build_match_report`, `match_report_to_pdf`)
- Donor vs recipient TYPING only: no antibodies, no patient identifiers.
  Offered in ③ Results → Match grade and ④ Reports → Match report (comments there).
- Follows the sidebar transplant type, one convention per report: HSCT =
  allele match grade + GvH/HvG per locus; solid organ = antigen mismatches
  (HvG) only. Haplotype sharing for a related donor (inferred, not phased).
- Optional eplet comparison (`eplet_mismatch_both`): HSCT both directions
  (GvH = the same HLAMatchmaker rule with the parties swapped), solid organ
  HvG. The report names the eplet table; a locus with an allele missing
  from it is "indeterminate", and a total over such a locus says
  "(incomplete)" so its count is never read as complete.

## Antibody screening (`split_samples`, `review_screening`, `screening_run`, 🧪 workspace)
- A screening export of one or many sera: rows are grouped by a sample
  column (`SAMPLE_HEADERS`; a blank cell belongs to the sample above). Each
  sample keeps its FULL panel, negatives included.
- PRIVACY: the sample cell (often an MRN/accession) is kept in memory only to
  match an ID the user TYPES (`find_sample`). Samples are shown, reported and
  exported as "Sample 1..n" in file order; the column is blanked before
  parsing so no skipped-row text carries it; skipped rows are shown as row +
  reason only. Loading another file clears the per-sample typings.
- Per positive bead (`BeadReview`, verdict + pattern + reasons + refs):
  LIKELY false positive = the patient's own allele (2-field match; a
  1-field typing cannot tell) or every bead eplet is a self eplet; POSSIBLE =
  no consistent eplet explains it ("unexplained"), or only an eplet on that
  bead alone ("single-bead"), or same serology as self with no bead allele;
  SUPPORTED = an eplet shared with other positive beads and on no negative
  bead. Without typing or eplet table nothing is called false.
- DSA review (donor typing): serologic DSA from `virtual_crossmatch`, then
  per donor allele: own-allele bead positive -> DSA (allele level; a
  single-bead flag there is a caution, other flags -> questionable); own
  bead negative -> not DSA at allele level; no bead -> the eplets explaining
  the positive beads, carried or not by the donor allele; antigen-level
  donor typing -> unresolved. Donor alleles carrying a consistent eplet with
  no serologic hit -> "possible DSA (shared eplet)".
- `REFERENCES`: every entry was checked against PubMed (PMID + DOI). Add a
  reference only after checking it the same way; never cite from memory.
  Reasons carry reference keys; the PDF numbers them, the app links DOIs.
- Two inputs: a vendor / LIS export, or an xPONENT RAW RUN with the lab's lot
  file (`screening_run`): control wells guessed by name (`guess_control_wells`)
  and confirmed by the user; value NBG (needs the NC serum), BC, raw or MFI;
  run checks (lot coverage, NC and PC sera) and per-serum checks (NC bead,
  PC bead, PC/NC, bead count) against `ControlLimits`. QC-flagged beads are
  set aside (`qc_excluded`), never silently called.
- The reviewer decides each positive bead: positive / unresolved / excluded
  (`decisions`). The FINAL positive list = every positive bead not excluded;
  "Use this final list for the crossmatch" sends exactly that.
- Records (`screening_record_csv`, `parse_screening_record`): one serum's
  beads, values, calls and decisions plus settings (kit, lot, instrument,
  value, program); NO identifiers. `compare_history` against earlier records:
  new / rising / falling / gone / stable (change % set by the user, default
  25 % after Reed 2013), warnings for a kit, lot, value or instrument change
  and a possible prozone (strong antibody falling >= 75 %, Guidicelli 2013).
- It is an interpretation aid; confirmation (acid-treated beads / iBeads,
  second vendor, adsorption, cell-based crossmatch) is the lab's.
- "Use this sample for the crossmatch" hands the panel and typings to ②;
  values from the synthetic example stay marked as example data.

## Transplant setting (`compare_typing`, `assess_haplotypes`, `interpret`)
- SOLID ORGAN is one-directional: only HvG (donor antigens the recipient
  lacks) matters, reported as an antigen mismatch count (ABDR 0-6).
- HSCT is bidirectional: GvH (recipient alleles foreign to the DONOR) drives
  GVHD, HvG drives graft failure. Reported as an allele match grade (8/8,
  10/10, 12/12).
- Never quote both conventions for one setting; a mismatch count beside a
  match grade reads as a contradiction.
- DIRECTION is computed on distinct alleles, while the x/10 grade counts
  matched POSITIONS. That difference is what makes a unidirectional mismatch
  (one party homozygous) come out right; collapsing them reports a phantom
  GvH mismatch.
- A single reported allele at a gene is read as homozygous.
- `assess_haplotypes` INFERS sharing from two genotypes. It is not phasing —
  real haplotypes need a family study, and the UI says so.

## File import (`parse_antibody_table`, `extract_alleles`)
- Vendor exports disagree on column names, so there is no per-vendor parser.
  Two passes instead: a HEADER pass (synonym lists in `SPECIFICITY_HEADERS` /
  `MFI_HEADERS`) and, failing that, a SCAN pass.
- The SCAN pass votes on COLUMNS, never on single cells: a plate well ("B1")
  has the same shape as a serologic antigen, and `WELL_RE` excludes a column
  made only of wells. Allele-shaped columns outrank serologic ones.
- Unreadable rows go to `skipped` with a reason. A silently dropped antibody
  turns a positive crossmatch negative, so nothing may vanish quietly.
- Patient identifiers (name, sample ID, MRN/donor ID, DOB) are TYPED by the
  user, only to pick/confirm the right report in a multi-patient file.
  `identifiers_found` only SEARCHES a page for them and returns found/not
  found. Never read identifiers out of a file, never store, log or display
  them, and never write PATIENT uploads to disk — `app.py` works in memory
  only (the opt-in desktop copy of reference files is the one exception).
  ONE exception (user request): the TYPING report PDF prints the identifiers
  the user typed, only when they tick "Print the identifiers…". Never in the
  crossmatch export (PDF/XML), a file name, a log or on disk.
- Identification rule (`identity_confirmed`, set by the lab): a deceased
  donor is identified by the UNOS donor ID alone; a patient or living donor
  needs at least TWO matching identifiers, and first + last name together
  count as one (a single name word never counts).
- A report that does not meet the rule needs an explicit user confirmation
  before its typing is used; several reports with nothing typed means the
  user picks one. Never guess silently.

## LIS antibody reports (`align_rows_to_header`, `_header_pairs`)
- An LIS final report prints Class I and Class II lists SIDE BY SIDE
  ("Antibody Class I | MFI Class I | Antibody Class II | MFI Class II").
  Every MFI column gets the specificity column before it; reading one pair
  only would drop a whole class silently. "Raw MFI | Normalized MFI" with one
  specificity column stays a single pair.
- PDF cells are placed under the nearest header column by x position: the
  two lists need not share a baseline.
- A molecular name (same cell "B52 (B*52:01:01)", either order, or a
  "Molecular" column) is kept at 2 fields and SHOWN as "B52 (B*52:01)".
- Antibodies are COMPARED by the vendor's serologic name, never the molecular
  name (lab rule): the bead panel is defined in serology, typed alleles far
  outnumber beads, and deceased donors are still reported in serology.
  "Cw17 (C*17:02)" is anti-Cw17 and meets any donor Cw17.
- DP / DQA vendor names ("DP23", "DQA5", `allele_level_shorthand`) have no WHO
  serology: compared with the donor at the FIRST field (DPB1*23, DQA1*05).
  `vendor_name` turns them back into the vendor's label for display.

## Typing -> serology -> antibody trace (`trace_typing`)
- Each donor entry: G code (or allele) -> serology (active source) -> the
  antibody list, direct or via its broad. hla-sero expands a G group to its
  alleles; the built-in table reads a G code by its first allele.
- An entry that leaves that path (assumed, ambiguous, not-found,
  no-equivalent, null) is listed with the REASON and the comparison PATHS
  still open — candidate antigens, the allele without its G, the 2-field
  allele, the allele family — each checked against the antibody list.
- A path that reaches an antibody is a lead for review, not a call: the
  crossmatch keeps that entry indeterminate.
- Demo values: loading any file clears the inputs still holding the built-in
  examples (`apply_input`), and Step 2 warns while any example remains. An
  example antibody beside a real typing would show a DSA of no patient.
- Escape "*" (`md_safe`) in any Markdown message listing alleles.

## Typing reports (`read_typing_pdf`, `parse_typing_report`)
- Tried in order: LAB TABLE (locus-header grid, cells "*02:01:01 (A2)"; only
  the "*" allele is taken, the lab's bracketed serology is recomputed), then
  UNET donor summary (label/value pairs: class I/II serologic, DQA1/DPA1/DPB1
  molecular without "*", or 2-field everywhere), then a plain allele scan.
- Lab columns are matched by x POSITION, not cell index: a text-only PDF
  drops empty cells (empty DRB3) and would shift every later locus.
- Lab cells must be a single "*" allele, so the interpretation prose under
  the table ("DPB1*02:01:02 + ...") is never read as typing. UNet lines must
  be made only of label/value pairs, so narrative text is ignored.
- UNet DR51/52/53 map to DRB5/DRB3/DRB4; "N-Negative" adds nothing.
- Serologic entries ("B38", "Cw12", "DR52") are valid typings everywhere:
  `allele_to_serology` passes them through with their broad.
- Typing comparison compares molecular typings at the LOWER resolution of the
  two (max 2 fields), so 1-field DQA1*05 matches DQA1*05:01:01.
- Tests use synthetic PDFs generated in `tests/test_typing_reports.py`.
  Never add a real report as a fixture.

## Luminex raw data (`parse_xponent_csv`, `normalize_well`)
- An xPONENT export has bead REGIONS, not HLA. The lot-specific bead map
  (region -> specificity) is a second, user-supplied input. Never bundle one:
  it is vendor/lot property and belongs to the lab that bought the kit.
- Normalization: `BC = raw - NC bead`, `NBG = BC(sample) - BC(control serum)`.
  Which value a lab reports, and its cutoff, is SOP + lot IFU, not our choice.
- QC problems become `flags` on the bead, and flagged beads are EXCLUDED from
  antibody calls by default: a weak bead and a true negative look identical.
- SAB beads are named as alleles (`B*07:02`) but the crossmatch compares
  serologic antigens (`B7`). `beads_to_antibodies` converts, and returns
  anything it could not convert in `unconverted` — keeping an allele in the
  list would read as "no antibody" against a donor antigen.

## Desktop app (`desktop/`)
- `launcher.py` runs the SAME `app.py`: a child process (`--serve PORT`, the
  same executable) runs Streamlit on 127.0.0.1 ONLY; the parent shows it in a
  pywebview window (Windows/macOS) or the default browser (Linux) and stops
  the child when it closes. Never bind 0.0.0.0: a lab PC must not serve PHI.
- `HLA_VXM_DESKTOP=1` makes `app.py` say it runs locally. No usage stats,
  no log files (a windowed app's stdout/stderr go to devnull).
- app.py is shipped as a data file, so `serve()` imports what it needs for
  PyInstaller to see it. A new third-party import in app.py/hla_vxm.py must
  be added there too, or the packaged app fails on that feature.
- `build.py` (PyInstaller, onedir) builds for the platform it runs on; the
  `Desktop app` workflow builds and smoke-tests Windows, macOS and Linux.
  Builds are unsigned (first-launch steps in `desktop/README.md`).

## Run
    pip install -r requirements.txt
    streamlit run app.py        # opens http://localhost:8501
    python3 hla_vxm.py          # runs the engine's demo in the terminal
    python desktop/launcher.py  # the desktop version, from source

## Working notes
- Korean explanations are welcome.
- Keep `hla_vxm.py` importable and free of side effects at import time, so
  `app.py` and any future tests keep working.
- Prefer small, clearly explained changes over large rewrites.
