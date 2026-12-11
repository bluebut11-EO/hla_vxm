"""Screening workspace engine: a raw Luminex run with its controls, the
reviewer's final positive list, and comparison with earlier sera.

Everything here is SYNTHETIC: invented lot file, plate and values.
"""
import io

import pdfplumber
import pytest

import hla_vxm as v

LOT = [["Bead ID", "Specificity"],
       ["1", "Negative Control"], ["2", "Positive Control"],
       ["3", "A*01:01"], ["4", "A*02:01"], ["5", "B*07:02"], ["6", "B*44:02"],
       ["7", "DRB1*04:01"], ["8", "DQB1*02:01"], ["9", "DPB1*04:01"]]

# columns: region 1..9; wells: NC serum, PC serum, two patient sera
PLATE = [
    ("A1", "NC", [120, 9000, 150, 200, 180, 160, 140, 130, 150], 150),
    ("B1", "PC", [130, 9500, 8000, 9000, 7000, 6500, 7000, 6000, 5000], 150),
    ("C1", "SYN-0001", [180, 12000, 400, 9200, 3600, 300, 6100, 250, 3400], 150),
    ("D1", "SYN-0002", [900, 600, 300, 2500, 300, 300, 300, 300, 300], 40),
]


def xponent(plate=PLATE) -> str:
    regions = ",".join(str(r) for r in range(1, 10))
    lines = ["Program,xPONENT", "", "DataType:,Median",
             f"Location,Sample,{regions},Total Events"]
    for i, (well, name, values, _) in enumerate(plate, start=1):
        lines.append(f"\"{i}(1,{well})\",{name}," + ",".join(map(str, values)) + ",1000")
    lines += ["", "DataType:,Count", f"Location,Sample,{regions},Total Events"]
    for i, (well, name, _, count) in enumerate(plate, start=1):
        lines.append(f"\"{i}(1,{well})\",{name}," + ",".join([str(count)] * 9) + ",1000")
    return "\n".join(lines) + "\n"


@pytest.fixture
def run():
    return v.parse_xponent_csv(xponent()), v.parse_bead_map(LOT)


def test_control_wells_are_guessed_and_not_samples(run):
    luminex, lot = run
    assert v.guess_control_wells(luminex) == ("A1", "B1")
    imported = v.screening_run(luminex, lot, negative_serum="A1", positive_serum="B1")
    assert [s.well for s in imported.samples] == ["C1", "D1"]
    assert [s.name for s in imported.samples] == ["Sample 1", "Sample 2"]
    assert imported.source == "xponent" and imported.value_kind == "nbg"


def test_nbg_needs_a_negative_control_serum(run):
    luminex, lot = run
    with pytest.raises(ValueError):
        v.screening_run(luminex, lot, value="nbg")
    assert v.screening_run(luminex, lot, value="bc").samples


def test_nbg_values_and_bead_names(run):
    luminex, lot = run
    s1 = v.screening_run(luminex, lot, negative_serum="A1", positive_serum="B1").samples[0]
    by = {a.label: a.mfi for a in s1.panel.antibodies}
    # A*02:01: BC = 9200-180 = 9020; NC serum BC = 200-120 = 80; NBG = 8940
    assert by["A2 (A*02:01)"] == 8940
    assert "DPB1*04:01" in by                      # no serology: stays an allele
    raw, nc = s1.controls["A2 (A*02:01)"]
    assert (raw, nc) == (9200, 200)


def test_sample_controls_are_checked(run):
    luminex, lot = run
    imported = v.screening_run(luminex, lot, negative_serum="A1", positive_serum="B1")
    s1, s2 = imported.samples
    status = {c.item: c.status for c in s1.checks}
    assert status["NC bead"] == v.CONTROL_PASS and status["PC bead"] == v.CONTROL_PASS
    status2 = {c.item: c for c in s2.checks}
    assert status2["NC bead"].status == v.CONTROL_REVIEW           # 900 > 500
    assert "misra2023" in status2["NC bead"].refs
    assert status2["PC bead"].status == v.CONTROL_REVIEW           # 600 < 1000
    assert status2["Bead count"].status == v.CONTROL_REVIEW        # 40 events
    assert not s2.panel.antibodies and len(s2.qc_excluded) == 7     # nothing called
    items = {c.item.split(" (")[0]: c.status for c in imported.run_checks}
    assert items["Positive control serum"] == v.CONTROL_PASS


def test_sample_names_never_leave_the_engine(run):
    luminex, lot = run
    imported = v.screening_run(luminex, lot, negative_serum="A1", positive_serum="B1")
    s1 = imported.samples[0]
    review = v.review_screening(s1, 3000, value_kind="nbg")
    csv_text = v.screening_record_csv(review, s1, settings=[("Kit", "demo")])
    pdf = v.screening_report_to_pdf(v.build_screening_report(
        [review], settings=[("Software", v.SOFTWARE)], run_checks=imported.run_checks))
    with pdfplumber.open(io.BytesIO(pdf)) as doc:
        text = "\n".join(p.extract_text() or "" for p in doc.pages)
    assert "SYN-" not in csv_text and "SYN-" not in text and "SYN-" not in repr(s1)
    assert v.find_sample(imported, "syn-0001") is s1


def test_reviewer_decisions_make_the_final_list(run):
    luminex, lot = run
    s1 = v.screening_run(luminex, lot, negative_serum="A1", positive_serum="B1").samples[0]
    review = v.review_screening(s1, 3000, decisions={"B7 (B*07:02)": v.DECISION_EXCLUDED,
                                                     "DR4 (DRB1*04:01)": v.DECISION_UNRESOLVED})
    labels = {b.label for b in review.beads}
    assert {"A2 (A*02:01)", "B7 (B*07:02)", "DR4 (DRB1*04:01)"} <= labels
    final = {b.label for b in review.final_beads}
    assert "B7 (B*07:02)" not in final and "DR4 (DRB1*04:01)" in final
    groups = v.final_antigens(review)
    assert groups["Class I"] == ["A2"] and "DR4" in groups["Class II"]
    text = " ".join(t for t, _ in v.screening_comments(review))
    assert "excluded by the reviewer: B7 (B*07:02)" in text and "1 unresolved" in text


def _review(values, decisions=None):
    lot = v.parse_bead_map(LOT)
    plate = [PLATE[0], ("C1", "SYN-0001", values, 150)]
    sample = v.screening_run(v.parse_xponent_csv(xponent(plate)), lot,
                             negative_serum="A1").samples[0]
    return sample, v.review_screening(sample, 3000, decisions=decisions)


def test_record_round_trip_and_history():
    old_sample, old_review = _review([180, 12000, 400, 9200, 3600, 300, 6100, 250, 3400])
    record = v.parse_screening_record(v.screening_record_csv(
        old_review, old_sample, settings=[("Test date", "2026-01-05"), ("Kit", "K1"),
                                          ("Lot", "L1"), ("Value", "NBG")]), "old.csv")
    assert record.test_date == "2026-01-05" and len(record.beads) == 7
    # new serum: A2 rises, B7 gone, DQ2 appears, DR4 about the same
    sample, review = _review([180, 12000, 400, 14000, 300, 300, 6000, 5000, 3400])
    history = v.compare_history(review, sample, [record],
                                current={"Kit": "K1", "Lot": "L2", "Value": "NBG"})
    status = {t.label: t.status for t in history.trends}
    assert status["A2 (A*02:01)"] == v.TREND_UP
    assert status["B7 (B*07:02)"] == v.TREND_GONE
    assert status["DQ2 (DQB1*02:01)"] == v.TREND_NEW
    assert status["DR4 (DRB1*04:01)"] == v.TREND_STABLE
    assert status["A1 (A*01:01)"] == v.TREND_NEGATIVE
    assert any("Lot differs" in w for w, _ in history.warnings)
    assert not any("Kit differs" in w for w, _ in history.warnings)


def test_a_sharp_fall_of_a_strong_antibody_warns_of_prozone():
    old_sample, old_review = _review([180, 12000, 400, 12000, 300, 300, 300, 300, 300])
    record = v.parse_screening_record(v.screening_record_csv(
        old_review, old_sample, settings=[]))
    sample, review = _review([180, 12000, 400, 2500, 300, 300, 300, 300, 300])
    history = v.compare_history(review, sample, [record])
    assert {t.label: t.status for t in history.trends}["A2 (A*02:01)"] == v.TREND_GONE
    assert any("prozone" in w and "guidicelli2013" in refs for w, refs in history.warnings)


def test_excluded_bead_in_a_record_is_not_positive_before():
    old_sample, old_review = _review([180, 12000, 400, 9200, 300, 300, 300, 300, 300],
                                     {"A2 (A*02:01)": v.DECISION_EXCLUDED})
    record = v.parse_screening_record(v.screening_record_csv(old_review, old_sample,
                                                             settings=[]))
    sample, review = _review([180, 12000, 400, 9300, 300, 300, 300, 300, 300])
    history = v.compare_history(review, sample, [record])
    assert {t.label: t.status for t in history.trends}["A2 (A*02:01)"] == v.TREND_NEW


def test_not_a_record_is_refused():
    with pytest.raises(ValueError):
        v.parse_screening_record("Bead,Value\nA2,100\n", "x.csv")


def test_report_has_controls_history_and_decisions():
    old_sample, old_review = _review([180, 12000, 400, 9200, 3600, 300, 6100, 250, 3400])
    record = v.parse_screening_record(v.screening_record_csv(
        old_review, old_sample, settings=[("Test date", "2026-01-05")]))
    sample, review = _review([180, 12000, 400, 14000, 300, 300, 6000, 5000, 3400],
                             {"DR4 (DRB1*04:01)": v.DECISION_EXCLUDED})
    review.history = v.compare_history(review, sample, [record])
    pdf = v.screening_report_to_pdf(v.build_screening_report(
        [review], settings=[("Kit", "synthetic")]))
    with pdfplumber.open(io.BytesIO(pdf)) as doc:
        text = "\n".join(p.extract_text() or "" for p in doc.pages)
    for expected in ("well C1", "Controls for this serum", "x NC", "EXCLUDED",
                     "Change from earlier sera", "2026-01-05", "new positive",
                     "Final positive list", "Reed EF", "Assay and settings"):
        assert expected in text, expected
