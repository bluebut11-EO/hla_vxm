"""Antibody screening review: multi-sample split, false-positive flags, DSA.

Everything here is SYNTHETIC: invented sample IDs, MFIs and a made-up eplet
table whose tokens only look like eplets. No registry data, no patient data.
"""
import io

import pdfplumber
import pytest

import hla_vxm as v

TABLE, _ = v.parse_eplet_table([[a, e] for a, e in {
    "A*01:01": "44KM 62QE 163RG",
    "A*03:01": "44RM 62QE 161D",
    "A*11:01": "44RM 62QE 161D",          # every eplet is self (A*03:01)
    "A*02:01": "62GE 142MT",
    "A*02:03": "62GE 142MT",
    "A*02:05": "142MT 149TAH",
    "A*23:01": "62GE 80I",
    "B*08:01": "41T 65QIA 82LR",
    "B*35:01": "41T 65QIA 82LR",
    "B*44:02": "41T 82LR 199V",           # 199V on this bead only
    "B*44:03": "41T 82LR",
    "B*07:02": "41T 65QIA 177DK",
    "B*57:01": "41T 65QIA 177DK",         # 177DK also on a negative bead
    "DRB1*03:01": "26Y 13SE",
    "DRB1*15:01": "13R 96Q",
    "DRB1*04:01": "13HE 57V 96EV",
    "DRB1*04:04": "13HE 96EV",
    "DRB1*04:05": "13HE 96EV",
    "DRB1*07:01": "13Y 57V",
}.items()])

RECIPIENT = ["A*01:01", "A*03:01", "B*08:01", "B*35:01", "DRB1*03:01", "DRB1*15:01"]

CSV = """Sample ID,Specificity,MFI
SYN-001,A1 (A*01:01),4500
,A2 (A*02:01),9000
,A2 (A*02:03),8000
,A2 (A*02:05),800
,A23 (A*23:01),5000
,A11 (A*11:01),3500
,B44 (B*44:02),6000
,B57 (B*57:01),3200
,B7 (B*07:02),500
,B8 (B*08:01),300
,DR4 (DRB1*04:01),7000
,DR4 (DRB1*04:04),6500
,DR7 (DRB1*07:01),200
SYN-002,B7,10000
SYN-002,DR7,2000
"""


@pytest.fixture(autouse=True)
def serology(monkeypatch):
    # The built-in serology table is a small illustrative subset.
    for allele, antigen in {"A*02:03": "A2", "A*02:05": "A2", "B*44:03": "B44",
                            "DRB1*04:04": "DR4", "DRB1*04:05": "DR4"}.items():
        monkeypatch.setitem(v.SEROLOGIC_EQUIVALENTS, allele, antigen)


@pytest.fixture
def screen():
    return v.split_samples(v.sniff_rows(CSV))


def by_label(review):
    return {b.label: b for b in review.beads}


def test_samples_are_split_and_never_named_from_the_file(screen):
    assert screen.by_sample_column
    assert [s.name for s in screen.samples] == ["Sample 1", "Sample 2"]
    assert len(screen.samples[0].panel.antibodies) == 13      # negatives kept
    assert [a.label for a in screen.samples[0].positives(3000)][:2] == [
        "A2 (A*02:01)", "A2 (A*02:03)"]
    assert v.find_sample(screen, " syn-002 ").number == 2
    assert v.find_sample(screen, "SYN-999") is None
    # The sample cell never reaches parsed or skipped text.
    for sample in screen.samples:
        assert "SYN" not in repr(sample)
        for row in sample.panel.skipped:
            assert "SYN" not in row.content


def test_file_without_sample_column_is_one_sample():
    one = v.split_samples(v.sniff_rows("Specificity,MFI\nB7,9000\nA2,200\n"))
    assert not one.by_sample_column and len(one.samples) == 1


def test_false_positive_review(screen):
    review = v.review_screening(screen.samples[0], 3000, recipient_alleles=RECIPIENT,
                                eplet_table=TABLE, eplet_source="synthetic")
    beads = by_label(review)
    assert beads["A1 (A*01:01)"].verdict == v.FP_LIKELY            # own allele
    assert "own" in beads["A1 (A*01:01)"].reasons[0]
    assert beads["A11 (A*11:01)"].verdict == v.FP_LIKELY           # only self eplets
    assert beads["B44 (B*44:02)"].verdict == v.FP_POSSIBLE         # single-bead eplet
    assert beads["B57 (B*57:01)"].verdict == v.FP_POSSIBLE         # unexplained
    for label in ("A2 (A*02:01)", "A2 (A*02:03)", "A23 (A*23:01)",
                  "DR4 (DRB1*04:01)", "DR4 (DRB1*04:04)"):
        assert beads[label].verdict == v.FP_SUPPORTED, label
    assert all(k in v.REFERENCES for b in review.beads for k in b.refs)
    assert review.beads[0].verdict == v.FP_LIKELY                  # flags first


def test_without_typing_or_table_nothing_is_called_false(screen):
    review = v.review_screening(screen.samples[0], 3000)
    assert {b.verdict for b in review.beads} == {v.FP_NOT_ASSESSED}
    assert any("No recipient typing" in n for n in review.notes)


def test_dsa_at_allele_level(screen):
    sample = screen.samples[0]

    def dsa(donor):
        review = v.review_screening(sample, 3000, recipient_alleles=RECIPIENT,
                                    donor_alleles=donor, eplet_table=TABLE)
        return {d.donor_entry: d for d in review.dsa}

    assert dsa(["A*02:01"])["A*02:01"].verdict == v.DSA_ALLELE
    assert dsa(["A*02:05"])["A*02:05"].verdict == v.DSA_NOT_ALLELE   # own bead negative
    assert dsa(["A*11:01"])["A*11:01"].verdict == v.DSA_QUESTIONABLE
    assert dsa(["B*44:03"])["B*44:03"].verdict == v.DSA_NOT_EPLET    # lacks 199V
    assert dsa(["DRB1*04:05"])["DRB1*04:05"].verdict == v.DSA_EPLET  # carries 96EV
    assert dsa(["A2"])["A2"].verdict == v.DSA_UNRESOLVED             # serology only
    # Single-bead pattern on the donor's OWN allele: DSA, with a caution.
    own = dsa(["B*44:02"])["B*44:02"]
    assert own.verdict == v.DSA_ALLELE and "allele-specific" in own.reasons[1]


def test_donor_allele_without_serology_still_meets_its_own_bead(screen, monkeypatch):
    monkeypatch.delitem(v.SEROLOGIC_EQUIVALENTS, "A*02:01")
    review = v.review_screening(screen.samples[0], 3000, donor_alleles=["A*02:01"])
    assert [d.verdict for d in review.dsa] == [v.DSA_ALLELE]


def test_pdf_lists_reviews_and_references_but_no_sample_ids(screen):
    reviews = [v.review_screening(s, 3000, recipient_alleles=RECIPIENT,
                                  donor_alleles=["A*02:01", "B*44:03"],
                                  eplet_table=TABLE) for s in screen.samples]
    report = v.build_screening_report(reviews, settings=[("Software", v.SOFTWARE)],
                                      comments="Synthetic comment")
    pdf = v.screening_report_to_pdf(report)
    with pdfplumber.open(io.BytesIO(pdf)) as doc:
        text = "\n".join(p.extract_text() or "" for p in doc.pages)
    for expected in ("HLA Antibody Screening Report", "Sample 1", "Sample 2",
                     "Likely FP", "Final positive list", "Interpretation",
                     "References", "Tait BD",
                     "doi:10.1111/tan.15025", "Synthetic comment"):
        assert expected in text, expected
    assert "SYN-" not in text


def test_references_are_complete():
    for ref in v.REFERENCES.values():
        assert ref.doi and ref.pmid.isdigit() and ref.topic in v.REFERENCE_TOPICS
    assert v.REFERENCES["grenzi2013"].short == "Grenzi 2013"
    assert v.REFERENCES["morales2008"].short == "Morales-Buenrostro 2008"
