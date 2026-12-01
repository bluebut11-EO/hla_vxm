"""
app.py — Streamlit web UI for the HLA virtual crossmatch engine.

Run locally:
    pip install streamlit
    streamlit run app.py

Deploy (free): push app.py + hla_vxm.py + requirements.txt to a GitHub repo,
then at share.streamlit.io choose "Create app" and point it at app.py.

This file only builds the screen. All the real logic lives in hla_vxm.py and
is imported below — that separation (engine vs. UI) is exactly what reviewers
like to see. Synthetic data only; no PHI.
"""

import streamlit as st

import io

from hla_vxm import (
    Donor,
    Recipient,
    virtual_crossmatch,
    eplet_mismatch,
    unacceptable_antigens,
    load_antibodies_from_csv,
    parse_antibody_table,
    extract_alleles,
    antibodies_for_crossmatch,
    sniff_rows,
    rows_from_positions,
    parse_xponent_csv,
    parse_bead_map,
    normalize_well,
    beads_to_antibodies,
    run_qc,
    DEFAULT_MFI_CUTOFF,
)

st.set_page_config(page_title="HLA Virtual Crossmatch", page_icon="🧬", layout="centered")

# --- author header --------------------------------------------------------
AUTHOR_NAME = "EunSang"
st.markdown(f"### {AUTHOR_NAME}")
st.markdown("HLA informatics portfolio")
st.divider()

st.title("HLA Virtual Crossmatch")
st.caption("Molecular HLA typing -> serologic equivalents -> predicted crossmatch. "
           "Synthetic data only; no PHI.")

# --- settings -------------------------------------------------------------
with st.sidebar:
    st.header("Settings")
    mfi_cutoff = st.slider(
        "MFI cutoff for unacceptable antigens",
        min_value=500, max_value=15000, value=DEFAULT_MFI_CUTOFF, step=500,
        help="Antibody specificities at or above this MFI define the recipient's "
             "unacceptable antigens.",
    )

# --- file import ----------------------------------------------------------
# Lab data arrives as a Luminex export or an LIS extract, not as something
# anyone wants to retype. Uploads are parsed in memory and never written to
# disk, and nothing is applied until it has been shown in the review table.

def pdf_rows(data: bytes) -> list[list[str]]:
    """PDF -> rows, preferring a ruled table and falling back to word positions.

    LIS reports are often laid out with spacing rather than ruled tables, so
    extract_tables() alone returns nothing on them. The two strategies are used
    per page, never both, so a bead does not get counted twice.
    """
    try:
        import pdfplumber
    except ImportError as exc:
        raise ValueError("PDF를 읽으려면 pdfplumber가 필요합니다 "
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
            "이 PDF에는 텍스트 레이어가 없습니다 (스캔 이미지로 보입니다). "
            "OCR이 필요하며, OCR 결과는 오인식 위험이 있어 반드시 눈으로 "
            "확인해야 합니다.")
    return rows


def read_rows(upload):
    """Uploaded file -> rows. Raises ValueError with a readable message."""
    name = upload.name.lower()
    data = upload.getvalue()
    if name.endswith(".pdf"):
        return pdf_rows(data)
    if name.endswith((".xlsx", ".xlsm")):
        try:
            import openpyxl
        except ImportError as exc:
            raise ValueError("Excel을 읽으려면 openpyxl이 필요합니다 "
                             "(pip install openpyxl).") from exc
        book = openpyxl.load_workbook(io.BytesIO(data), read_only=True, data_only=True)
        sheet = book[book.sheetnames[0]]
        return [["" if c is None else str(c) for c in row]
                for row in sheet.iter_rows(values_only=True)]
    for encoding in ("utf-8-sig", "cp949", "latin-1"):
        try:
            return sniff_rows(data.decode(encoding))
        except UnicodeDecodeError:
            continue
    raise ValueError("텍스트 인코딩을 인식하지 못했습니다.")


def import_file(upload, state_key, parse, signature_key):
    """Parse an upload once per file and stash the result in session state."""
    if upload is None:
        return None
    signature = (upload.name, upload.size)
    if st.session_state.get(signature_key) != signature:
        try:
            parse(read_rows(upload))
        except ValueError as exc:
            st.session_state[signature_key] = signature
            st.session_state[state_key] = ("error", str(exc))
            return st.session_state[state_key]
        st.session_state[signature_key] = signature
    return st.session_state.get(state_key)


DEFAULT_DONOR = "A*02:01\nA*24:02\nB*07:02\nB*08:01\nDRB1*03:01\nDQB1*02:01"
DEFAULT_ANTIBODIES = "B7,11200\nB5,9300\nDR7,6100\nA24,4200\nDQ2,3800\nB8,1500"
DEFAULT_RECIPIENT = ("A*01:01\nA*23:01\nB*44:02\nB*35:01\n"
                     "DRB1*01:01\nDRB1*15:01\nDQB1*06:02")
for key, default in (("donor_text", DEFAULT_DONOR),
                     ("antibody_text", DEFAULT_ANTIBODIES),
                     ("recipient_text", DEFAULT_RECIPIENT)):
    st.session_state.setdefault(key, default)

with st.expander("📂 파일에서 가져오기 (CSV / Excel / PDF)"):
    st.caption("업로드한 파일은 메모리에서만 처리되고 저장되지 않습니다. "
               "환자 식별정보는 추출하지 않습니다. 실제 환자 파일 대신 "
               "비식별 데이터를 사용하세요.")
    import_cutoff = st.checkbox(
        "컷오프 이상(양성)만 가져오기", value=True,
        help="체크를 풀면 모든 비드를 가져와 화면에서 직접 확인할 수 있습니다.")

    up_left, up_right = st.columns(2)

    with up_left:
        ab_file = st.file_uploader("항체 결과 (Luminex SAB / LIS report)",
                                   type=["csv", "tsv", "txt", "xlsx", "pdf"],
                                   key="ab_file")

        def parse_antibodies(rows):
            cutoff = mfi_cutoff if import_cutoff else None
            st.session_state["ab_import"] = ("ok", parse_antibody_table(rows, cutoff))

        state = import_file(ab_file, "ab_import", parse_antibodies, "_ab_sig")
        if state and state[0] == "error":
            st.error(state[1])
        elif state:
            report = state[1]
            if report.method == "none":
                st.error("특이도와 MFI 열을 찾지 못했습니다. 파일 구조를 확인해 주세요.")
            else:
                source = (f"열 인식: **{report.columns[0]}** / **{report.columns[1]}**"
                          if report.columns else "열 이름 없이 패턴으로 인식")
                st.success(f"{len(report.antibodies)}건 인식 — {source}")
                if report.antibodies:
                    st.dataframe([{"행": a.source_row, "특이도": a.specificity, "MFI": a.mfi}
                                  for a in report.antibodies],
                                 use_container_width=True, hide_index=True)
                if report.skipped:
                    with st.expander(f"가져오지 않은 행 {len(report.skipped)}건"):
                        st.dataframe([{"행": s.source_row, "이유": s.reason, "내용": s.content}
                                      for s in report.skipped],
                                     use_container_width=True, hide_index=True)
                converted, unconverted = antibodies_for_crossmatch(report)
                if unconverted:
                    st.warning(
                        "혈청형 등가를 찾지 못해 교차시험에 쓸 수 없는 특이도: "
                        + ", ".join(unconverted)
                        + " — 이대로 두면 공여자 항원과 매칭되지 않아 음성으로 "
                          "읽히므로 제외했습니다.")
                if converted and st.button("↓ 항체 입력란에 넣기 (혈청형 변환)",
                                           key="apply_ab"):
                    st.session_state["antibody_text"] = "\n".join(
                        f"{a.specificity},{a.mfi}" for a in converted)
                    st.rerun()

    with up_right:
        ty_file = st.file_uploader("HLA 타이핑 (공여자/수혜자)",
                                   type=["csv", "tsv", "txt", "xlsx", "pdf"],
                                   key="ty_file")

        def parse_typing(rows):
            st.session_state["ty_import"] = ("ok", extract_alleles(rows))

        state = import_file(ty_file, "ty_import", parse_typing, "_ty_sig")
        if state and state[0] == "error":
            st.error(state[1])
        elif state:
            alleles = state[1]
            if not alleles:
                st.error("대립유전자(A*02:01 형식)를 찾지 못했습니다.")
            else:
                st.success(f"{len(alleles)}개 인식")
                st.code("\n".join(alleles))
                target = st.radio("어디에 넣을까요?", ["공여자", "수혜자"],
                                  horizontal=True, key="ty_target")
                if st.button("↓ 타이핑 입력란에 넣기", key="apply_ty"):
                    key = "donor_text" if target == "공여자" else "recipient_text"
                    st.session_state[key] = "\n".join(alleles)
                    st.rerun()

with st.expander("🧪 Luminex raw CSV 분석 (xPONENT + 로트 파일)"):
    st.caption("xPONENT raw export에는 비드 region 번호와 형광값만 있고 HLA 정보가 "
               "없습니다. 키트에 동봉된 로트 파일(region → 특이도)을 함께 올려야 "
               "분석할 수 있습니다. 정규화 방식과 컷오프는 각 검사실 SOP와 로트 "
               "IFU를 따라야 하며, 이 화면의 기본값은 참고용입니다.")

    raw_col, lot_col = st.columns(2)
    raw_file = raw_col.file_uploader("xPONENT raw CSV", type=["csv", "txt"], key="raw_file")
    lot_file = lot_col.file_uploader("비드 로트 파일", type=["csv", "tsv", "txt", "xlsx"],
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
                st.error("웰을 찾지 못했습니다. Location / Sample 열이 있는지 확인하세요.")
            elif not bead_map.specificities:
                st.error("로트 파일에서 비드 region과 특이도를 읽지 못했습니다.")
            else:
                st.info(f"블록 **{run.data_type}** 사용 "
                        f"(파일 내 블록: {', '.join(run.available)}) · "
                        f"웰 {len(run.wells)}개 · 로트 비드 {len(bead_map.specificities)}개")

                labels = [f"{w.location} — {w.sample}" for w in run.wells]
                pick_col, ctrl_col, kind_col = st.columns(3)
                sample_at = pick_col.selectbox("검체 웰", range(len(labels)),
                                               format_func=lambda i: labels[i])
                control_choice = ctrl_col.selectbox(
                    "음성대조 혈청 웰", ["(없음)"] + labels,
                    help="NBG 계산에 필요합니다. 없으면 BC까지만 계산됩니다.")
                value_kind = kind_col.selectbox(
                    "사용할 값", ["nbg", "bc", "raw"], format_func=lambda k:
                    {"nbg": "NBG (정규화)", "bc": "BC (배경보정)", "raw": "Raw MFI"}[k])

                control = (None if control_choice == "(없음)"
                           else run.wells[labels.index(control_choice)].location)
                try:
                    beads = normalize_well(run, run.wells[sample_at].location,
                                           bead_map, negative_serum=control)
                except ValueError as exc:
                    st.error(str(exc))
                    beads = []

                if beads:
                    for problem in run_qc(beads, bead_map):
                        st.warning(f"QC: {problem}")

                    call = beads_to_antibodies(beads, value_kind, mfi_cutoff)
                    st.success(f"컷오프 {mfi_cutoff} 이상 양성 특이도 "
                               f"{len(call.antibodies)}건")
                    if call.antibodies:
                        st.dataframe([{"특이도": a.specificity, value_kind.upper(): a.mfi}
                                      for a in call.antibodies],
                                     use_container_width=True, hide_index=True)
                    if call.unconverted:
                        st.warning("혈청형 등가가 없어 교차시험에 쓸 수 없는 대립유전자: "
                                   + ", ".join(call.unconverted))
                    if call.excluded:
                        with st.expander(f"QC로 제외된 비드 {len(call.excluded)}개"):
                            st.write("\n".join(f"- {e}" for e in call.excluded))

                    with st.expander("비드별 상세"):
                        st.dataframe([{
                            "Region": b.bead_id,
                            "특이도": b.specificity or "-",
                            "역할": b.role,
                            "Raw": round(b.raw),
                            "BC": None if b.bc is None else round(b.bc),
                            "NBG": None if b.nbg is None else round(b.nbg),
                            "Count": b.count,
                            "경고": "; ".join(b.flags) or "",
                        } for b in beads], use_container_width=True, hide_index=True)

                    if call.antibodies and st.button("↓ 항체 입력란에 넣기", key="apply_raw"):
                        st.session_state["antibody_text"] = "\n".join(
                            f"{a.specificity},{a.mfi}" for a in call.antibodies)
                        st.rerun()

# --- inputs ---------------------------------------------------------------
left, right = st.columns(2)

with left:
    st.subheader("Donor typing")
    donor_text = st.text_area(
        "Alleles (one per line)", key="donor_text", height=190,
    )

with right:
    st.subheader("Recipient antibodies")
    antibody_text = st.text_area(
        "specificity,mfi (one per line)", key="antibody_text", height=190,
    )

st.subheader("Recipient HLA typing (for eplet mismatch)")
recipient_typing_text = st.text_area(
    "Recipient's own alleles (one per line) — leave empty to skip eplet analysis",
    key="recipient_text", height=170,
)

# --- run ------------------------------------------------------------------
if st.button("Run virtual crossmatch", type="primary"):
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

    # Any DSA makes it POSITIVE regardless of unmapped alleles. With no DSA,
    # unmapped alleles mean we could not check part of the donor type, so the
    # honest call is INDETERMINATE, never a green "compatible".
    if result.result == "POSITIVE":
        st.error(f"## {result.result} — predicted incompatible")
    elif result.unmapped_alleles:
        st.warning("## INDETERMINATE — some donor alleles could not be converted "
                   "to serologic antigens, so compatibility cannot be predicted")
    else:
        st.success(f"## {result.result} — predicted compatible")

    st.markdown("**Donor serologic type:** " + ", ".join(result.donor_antigens))

    ua = unacceptable_antigens(recipient, mfi_cutoff)
    st.markdown(f"**Unacceptable antigens (MFI >= {mfi_cutoff}):** "
                + (", ".join(sorted(ua)) if ua else "none"))

    if result.hits:
        st.subheader("Donor-specific antibodies (DSA)")
        st.table([
            {
                "Donor antigen": h.donor_antigen,
                "Antibody": f"anti-{h.matched_specificity}",
                "MFI": h.mfi,
                "Match": h.match_level,
            }
            for h in result.hits
        ])
    else:
        st.info("No donor-specific antibodies above the cutoff.")

    if result.unmapped_alleles:
        st.warning("Unmapped alleles (indeterminate): "
                   + ", ".join(result.unmapped_alleles))

    # --- eplet mismatch (HLAMatchmaker principle) -------------------------
    st.divider()
    st.subheader("Antigen vs eplet mismatch (HLAMatchmaker-style)")
    if not recipient_alleles:
        st.info("Enter the recipient's HLA typing above to compare eplets.")
    else:
        em = eplet_mismatch(donor, recipient)
        st.table([
            {
                "Locus": r.locus,
                "Antigen MM": r.antigen_mismatches,
                "Eplet MM": r.eplet_mismatches,
                "Risk": r.risk,
                "Mismatched eplets": ", ".join(r.mismatched_eplets) or "-",
            }
            for r in em.loci
        ])
        if em.unmapped_alleles:
            st.warning("No eplet data — affected loci are indeterminate: "
                       + ", ".join(em.unmapped_alleles))
        st.caption("A donor eplet counts as a mismatch only if the recipient carries it "
                   "on none of their own same-class alleles. Eplet tables and risk "
                   "cut-offs here are ILLUSTRATIVE teaching data, not the HLA Eplet "
                   "Registry; real use requires registry data and locally validated "
                   "thresholds.")
