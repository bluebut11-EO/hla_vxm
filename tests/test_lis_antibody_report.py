"""LIS antibody report: Class I and Class II lists printed side by side.

All values are SYNTHETIC. The PDF below mimics the LAYOUT of an LIS final
report only (preamble, then four columns: antibody / MFI for each class).
"""

from __future__ import annotations

import io

import pytest

import hla_vxm as v

pytest.importorskip("reportlab")
pdfplumber = pytest.importorskip("pdfplumber")

from reportlab.lib.pagesizes import letter   # noqa: E402
from reportlab.pdfgen import canvas          # noqa: E402

CLASS_I = [("Cw5", "4005"), ("B52", "3431"), ("A80", "422"), ("Cw8", "350")]
CLASS_II = [("DR13", "5747"), ("DP23", "3666"), ("DR17", "606"), ("DP1", "484"),
            ("DQ7", "300")]                  # class II list is one row longer


def lis_pdf(class_i=CLASS_I, class_ii=CLASS_II, header=("Antibody Class I",
            "MFI Class I", "Antibody Class II", "MFI Class II")) -> bytes:
    buf = io.BytesIO()
    c = canvas.Canvas(buf, pagesize=letter)
    c.setFont("Helvetica", 10)
    c.drawString(40, 760, "Class I Antibody Identification:")
    c.drawString(40, 745, "cPRA: 0     Serum Date: 01/01/2099     Testing Date: 1/2/2099")
    c.drawString(40, 730, "Comments: Negative")
    xs = (40, 200, 330, 480)
    for x, text in zip(xs, header):
        c.drawString(x, 680, text)
    for i, (spec, mfi) in enumerate(class_i):
        c.drawString(xs[0], 660 - 18 * i, spec)
        c.drawString(xs[1], 660 - 18 * i, mfi)
    for i, (spec, mfi) in enumerate(class_ii):      # baseline 5 pt lower
        c.drawString(xs[2], 655 - 18 * i, spec)
        c.drawString(xs[3], 655 - 18 * i, mfi)
    c.drawString(40, 520, "Location: LAB     Room: 01     Page 1 of 1")
    c.save()
    return buf.getvalue()


def read(data: bytes, cutoff: int | None = 3000) -> v.AntibodyImport:
    """Same path as app.pdf_rows for a PDF without ruled tables."""
    rows: list[list[str]] = []
    with pdfplumber.open(io.BytesIO(data)) as pdf:
        for page in pdf.pages:
            words = [(w["x0"], w["x1"], w["top"], w["text"])
                     for w in page.extract_words()]
            rows.extend(v.align_rows_to_header(v.cells_from_positions(words)))
    return v.parse_antibody_table(rows, cutoff)


def test_both_classes_are_read():
    report = read(lis_pdf(), cutoff=None)
    assert report.method == "header"
    names = [a.specificity for a in report.antibodies]
    assert names == ["Cw5", "DR13", "B52", "DP23", "A80", "DR17", "Cw8", "DP1", "DQ7"]


def test_positives_only_and_nothing_vanishes():
    report = read(lis_pdf())
    assert [(a.label, a.mfi) for a in report.antibodies] == [
        ("Cw5", 4005), ("DR13", 5747), ("B52", 3431), ("DP23", 3666)]
    assert len(report.skipped) == 5              # every negative is accounted for


def test_molecular_name_in_the_cell_is_shown_at_two_fields():
    class_i = [("B52 (B*52:01:01)", "3431")]
    class_ii = [("DP23 (DPB1*23:01)", "3666")]
    report = read(lis_pdf(class_i, class_ii))
    assert [a.label for a in report.antibodies] == ["B52 (B*52:01)", "DP23 (DPB1*23:01)"]


def test_molecular_column_beside_the_serology():
    rows = [["Antibody Class I", "Molecular", "MFI Class I"],
            ["B52", "B*52:01:01", "3431"]]
    report = v.parse_antibody_table(rows, 3000)
    assert report.antibodies[0].label == "B52 (B*52:01)"


def test_dp_shorthand_reaches_the_donor_allele():
    # A DP name NOT in the bead-name table is read at 1 field, never as nothing.
    assert v.allele_level_shorthand("DP4") == "DPB1*04"
    assert v.allele_level_shorthand("DQA5") == "DQA1*05"
    assert v.allele_level_shorthand("DR13") is None
    res = v.virtual_crossmatch(v.Donor("D", ["DPB1*04:02"]),
                               v.Recipient("R", [v.AntibodyResult("DP4", 3666)]))
    assert res.result == "POSITIVE"
    assert res.hits[0].match_level == "allele"


def test_vendor_serology_is_compared_not_the_molecular_name():
    # "Cw17 (C*17:02)": the bead panel is named in serology, so any donor
    # Cw17 is compared with it. DP23 is compared at DPB1 field 1.
    report = read(lis_pdf([("Cw17 (C*17:02)", "4100")], [("DP23 (DPB1*23:01)", "3666")]))
    assert [a.label for a in report.antibodies] == ["Cw17 (C*17:02)", "DP23 (DPB1*23:01)"]
    antibodies, unconverted = v.antibodies_for_crossmatch(report)
    assert [a.specificity for a in antibodies] == ["Cw17", "DPB1*23"]
    assert unconverted == []
    res = v.virtual_crossmatch(v.Donor("D", ["Cw17", "DPB1*23:02"]),
                               v.Recipient("R", antibodies))
    assert {h.matched_specificity for h in res.hits} == {"Cw17", "DPB1*23"}


def test_raw_and_normalized_mfi_stay_one_pair():
    rows = [["Bead", "Specificity", "Raw MFI", "Normalized MFI"],
            ["12", "B7", "9000", "8000"]]
    report = v.parse_antibody_table(rows)
    assert report.columns == ("Specificity", "Normalized MFI")
    assert [(a.specificity, a.mfi) for a in report.antibodies] == [("B7", 8000)]
