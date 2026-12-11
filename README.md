# Open HLA vXM — HLA virtual crossmatch

**From molecular HLA typing to a reviewed virtual crossmatch report, in one
transparent workflow.**

Open HLA vXM reads donor and recipient HLA typing and the recipient's
single-antigen-bead (SAB) antibody results. It converts every allele to its
serologic equivalent with the current IPD-IMGT/HLA release, and calls
donor-specific antibodies (DSA) with broad/split awareness. It shows each step
of the reasoning, and exports a signed-off-ready PDF and XML report.

| | |
|---|---|
| **Web app** | [hla-vxm.streamlit.app](https://hla-vxm.streamlit.app/) (synthetic data only; no PHI on a hosted server) |
| **Desktop app** | Windows · macOS · Linux — [Releases](https://github.com/bluebut11-EO/hla_vxm/releases), or Actions → *Desktop app* → Artifacts. Runs on your own computer only (127.0.0.1). See [desktop/README.md](desktop/README.md). |
| **Project site** | [bluebut11-eo.github.io/hla_vxm](https://bluebut11-eo.github.io/hla_vxm/) |
| **Feedback** | [Lab requirements / feature request](https://github.com/bluebut11-EO/hla_vxm/issues/new?template=lab_feedback.yml) · [Bug report](https://github.com/bluebut11-EO/hla_vxm/issues/new?template=bug_report.yml) — never attach patient data |

> **Not a medical device.** An interpretation aid for trained
> histocompatibility staff, not validated for clinical decisions. Every result
> must be reviewed against the laboratory's own SOP and confirmed by a
> qualified director.

## What it does

- **Typing → serology.** IPD-IMGT/HLA WMDA release (installed, downloaded or
  uploaded by the lab), NMDP multiple-allele codes (current NMDP table), G and
  P groups with an ambiguity list.
- **Antibodies.** LIS final reports (Class I and II side by side), vendor
  exports (CSV/Excel/PDF) and Luminex xPONENT raw data with the lab's own
  bead-lot file. Unreadable rows are listed, never dropped.
- **Virtual crossmatch.** MFI cutoff (one number, or the lab's table per
  locus) → unacceptable antigens, with a borderline zone that marks beads near
  the cutoff and lists a DSA just under it; broad/split aware
  (an anti-broad antibody covers its splits, a split-specific one does not
  cover its sibling); DQ/DP as separate chains or as heterodimers (lab
  choice); allele-level DQA1/DPA1/DPB1. A gap is INDETERMINATE, never a green
  NEGATIVE.
- **Trace.** Every donor entry: G code → serology → antibody, with the reason
  and the comparison paths still open when the path breaks.
- **Match grade.** Solid organ: HvG antigen mismatches (A/B/DR 0–6). HSCT:
  bidirectional allele match grade (8/8, 10/10, 12/12). Eplet mismatch and an
  antibody-eplet analysis with the lab's HLA Eplet Registry table.
- **Antibody screening** (its own workspace). A Luminex xPONENT raw run or a
  vendor / LIS export of one or many sera: run controls (negative and
  positive control sera and beads, bead counts), a false-positive review of
  each positive bead against the panel's eplet pattern, the reviewer's
  decision per bead and the FINAL positive list, an allele-level DSA review,
  and a comparison with earlier sera from saved records — each reason linked
  to published references.
- **Transplant programs.** HSCT (bone marrow) or a solid organ (kidney,
  liver, heart, lung, pancreas, intestine), chosen once for both workspaces:
  each program keeps its own MFI cutoff and borderline zone (or its rows of
  the lab's cutoff table), and the app lists what to check for it with the
  published basis.
- **Reports.** Crossmatch report (PDF + XML), HLA typing report (PDF, with
  cPRA entered by the user) and HLA match report (PDF: donor vs recipient
  typing for HSCT or solid organ, with an optional eplet comparison), each
  stamped with the software version and the reference data used.

## Privacy by design

Patient files are parsed in memory and never written to disk. Reference files
(WMDA, eplet, NMDP, bead lot) are kept only for the session; the desktop app
can remember them on your computer if you tick that option. Patient identifiers
are typed by the user only to confirm that a file belongs to that person; they
are never read out of a file, stored, logged or put in a crossmatch export.
The desktop app serves on 127.0.0.1 only. All data in this repository is
synthetic.

## Run from source

    pip install -r requirements.txt
    streamlit run app.py              # web UI at http://localhost:8501
    python desktop/launcher.py        # desktop window
    python -m pytest                  # tests (synthetic data)

## Reference data

The lab supplies (or the app downloads on request) public reference data:
IPD-IMGT/HLA WMDA files, the NMDP allele-code table, and, optionally, an HLA
Eplet Registry table and a Luminex bead-lot file. None of these is bundled:
registry and lot data belong to their owners. The built-in serology and eplet
tables are small illustrative subsets, labelled as such.

## Cite

See [CITATION.cff](CITATION.cff) (GitHub shows "Cite this repository").

## Status

v1.0.0 — see [CHANGELOG.md](CHANGELOG.md). Portfolio and community project by
EunSang; feedback from HLA laboratories is what decides the next features.
