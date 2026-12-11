# Changelog

Versions follow [Semantic Versioning](https://semver.org/): MAJOR for a change
that can alter a crossmatch call or a report's meaning, MINOR for new
features, PATCH for fixes that change no call. Every report prints the
version that produced it.

## 1.0.0 — first public release

**Typing and reference data**
- Allele → serology from the IPD-IMGT/HLA WMDA release (installed, downloaded
  once, or the lab's uploaded files); built-in illustrative table as fallback.
- NMDP multiple-allele codes from the current NMDP table, downloaded on
  request or uploaded; indexed on disk so the full table (≈1.36 M codes) fits a
  small server.
- G and P groups, ambiguity list, conversion to a G or P code where one exists.
- Typing import from lab NGS reports, UNet donor summaries and allele lists.

**Antibodies**
- LIS final reports with Class I and II side by side; vendor CSV/Excel/PDF;
  Luminex xPONENT raw data with the lab's bead-lot file and QC flags.
- Antibodies compared by the vendor's serologic name; DP/DQA by first field.

**Crossmatch and interpretation**
- Broad/split-aware virtual crossmatch; DQ/DP chain mode (separate or
  heterodimer); allele-level DQA1/DPA1/DPB1.
- Verdict POSITIVE / INDETERMINATE / NEGATIVE — never NEGATIVE over a gap.
- MFI cutoff per locus from the lab's own table (A, B, C, DR, DR51/52/53, DQ,
  DQA1, DP, DPA1, Class I/II, Default), else one cutoff. A borderline zone
  (default ±20 %) marks beads near their cutoff for review without changing
  any call, and lists a donor-specific antibody just under the cutoff.
- Typing → serology → antibody trace with open comparison paths.
- Solid-organ antigen mismatch and HSCT bidirectional match grade.
- Eplet mismatch and antibody-eplet analysis with the lab's eplet table.

**Reports and apps**
- Crossmatch report (PDF, XML) and HLA typing report (PDF with user-entered
  cPRA); software version and reference data printed on each.
- HLA match report (PDF): donor vs recipient typing only, for HSCT (allele
  match grade, GvH / HvG) or solid organ (antigen mismatches), with
  haplotype sharing and an optional eplet comparison — both directions for
  HSCT, also shown in ③ Results → Eplets.
- Antibody screening, a workspace of its own beside the virtual crossmatch:
  a Luminex xPONENT raw run (with the kit's lot file) or a vendor / LIS
  export of one or many sera. Run controls (lot file, negative and positive
  control sera; per serum the NC and PC beads and bead counts) with
  acceptance limits; values as NBG, BC, raw or MFI and each bead's ratio to
  the NC serum. Every positive bead is reviewed against the panel's eplet
  pattern (likely / possible false positive or supported, with the reason
  and published basis) and the reviewer marks it positive, unresolved or
  excluded: the result is the FINAL positive list, which can be sent to the
  crossmatch. A screening record (CSV, no identifiers) of each serum is
  compared with earlier ones: new, rising, falling, gone, with warnings for a
  different kit, lot, value or instrument and for a possible prozone. PDF
  report for one or all sera; sample IDs from the file are never shown.
- Transplant program (HSCT / bone marrow, kidney, liver, heart, lung,
  pancreas, intestine, other) chosen once for both workspaces: it sets the
  comparison convention, keeps its OWN MFI cutoff and borderline zone, reads
  the program's rows of a cutoff table with a Program column, and shows what
  to check for that program with its published basis; both reports name it.
- 34 published references (PMID and DOI checked) listed in the app and in
  the screening report.
- Workspaces (Virtual crossmatch, Antibody screening, Reference data) at
  the top, settings in pop-overs reachable on a phone (🏥 program, 🎚
  cutoff, 🧬 case), stage tabs as a pill menu pinned while the page
  scrolls; layouts checked at phone width (390 px).
- Web app (Streamlit) and desktop app for Windows, macOS and Linux (local
  only, 127.0.0.1).

**Reference files**
- Uploaded reference files stay in use for the whole session, also when a
  source is switched away and back.
- Desktop app: optional "Remember these reference files on this computer"
  (WMDA, eplet, NMDP, bead lot; never patient files). Unticking deletes them.
- The crossmatch report also names the NMDP code table and bead lot file.

**Security (pre-release review)**
- Serology source and NMDP table are kept per session, so on a shared server
  one user's uploaded reference files can no longer change another user's
  crossmatch.
- Text read from uploaded reference files is escaped before it is shown, so
  a crafted file cannot run script in the page or load outside URLs.
