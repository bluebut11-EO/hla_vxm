"""Typing report import: lab NGS table, UNet donor summary, identifier check.

All names, IDs and typings below are SYNTHETIC. The PDFs are generated here
to mimic each report's LAYOUT only; no real report is used.
"""

from __future__ import annotations

import io

import pytest

import hla_vxm as v

reportlab = pytest.importorskip("reportlab")
pytest.importorskip("pdfplumber")

from reportlab.lib import colors                      # noqa: E402
from reportlab.lib.pagesizes import letter            # noqa: E402
from reportlab.pdfgen import canvas                   # noqa: E402
from reportlab.platypus import Table, TableStyle      # noqa: E402

CLASS_I = [["A", "B", "Bw4", "Bw6", "C"],
           ["*02:01:01\n(A2)", "*15:01:01\n(B62)", "POS", "POS", "*03:04:01\n(Cw10)"],
           ["*24:02:01\n(A24)", "*44:02:01\n(B44)", "", "", "*07:01:01\n(Cw7)"]]
CLASS_II = [["DRB1", "DRB3", "DRB4", "DRB5", "DQB1", "DQA1", "DPB1", "DPA1"],
            ["*03:01:01\n(DR17)", "*01:01:02\n(DR52)", "", "", "*02:01:01\n(DQ2)",
             "*05:01:01", "*04:01:01G", "*01:03:01"],
            ["*15:01:01\n(DR15)", "", "", "*01:01:01\n(DR51)", "*06:02:01\n(DQ6)",
             "*01:02:01", "*02:01:02", "*02:01:02"]]
PROSE = "HLA-DPB1 has ambiguous typing results, DPB1*02:01:02 + DPB1*13:01:01"


def _grid(c, data, x, y):
    t = Table(data)
    t.setStyle(TableStyle([("GRID", (0, 0), (-1, -1), 0.5, colors.black)]))
    _, h = t.wrapOn(c, 500, 300)
    t.drawOn(c, x, y - h)
    return y - h


def lab_pdf(patients: list[tuple[str, str, list, list]]) -> bytes:
    buf = io.BytesIO()
    c = canvas.Canvas(buf, pagesize=letter)
    for name, accession, class_i, class_ii in patients:
        c.drawString(150, 750, "High Resolution Class I and II HLA Typing")
        y = _grid(c, class_i, 60, 720)
        y = _grid(c, class_ii, 60, y - 20)
        c.drawString(40, y - 30, "Interpretation:")
        c.drawString(40, y - 45, PROSE)
        c.drawString(300, 40, f"{name}     {accession}")
        c.showPage()
    c.save()
    return buf.getvalue()


def lab_pdf_no_grid() -> bytes:
    """Same layout drawn as loose text: no ruled table, DRB3 column empty."""
    buf = io.BytesIO()
    c = canvas.Canvas(buf, pagesize=letter)
    xs = [40, 110, 180, 250, 320, 390, 460, 530]
    c.setFont("Helvetica", 10)
    for x, h in zip(xs, CLASS_II[0]):
        c.drawString(x, 700, h)
    row1 = ["*04:04:01", "", "*01:03:01", "", "*03:02:01", "*03:01:01", "*02:01:02G", "*01:03:01"]
    row2 = ["*09:01:02", "", "*01:03:02", "", "*03:03:02", "*03:02:01", "*03:01:01G", "*02:02:02"]
    for y, row in ((680, row1), (650, row2)):
        for x, cell in zip(xs, row):
            if cell:
                c.drawString(x, y, cell)
    c.drawString(60, 600, PROSE)
    c.save()
    return buf.getvalue()


def unet_pdf(rows: list[list[str]]) -> bytes:
    buf = io.BytesIO()
    c = canvas.Canvas(buf, pagesize=letter)
    c.drawString(40, 760, "Admission course comments: synthetic narrative, B 12 units given.")
    c.drawString(40, 745, "Donor Summary   donor ID SYN0001")
    xs = [40, 110, 160, 260, 310, 410, 460]
    y = 700
    for row in rows:
        for x, cell in zip(xs, row):
            if cell:
                c.drawString(x, y, cell)
        y -= 16
    c.drawString(40, y - 20, "CROSSMATCH  Is there time for a preliminary crossmatch: YES")
    c.save()
    return buf.getvalue()


UNET_ROWS = [
    ["", "A", "1", "A", "26"],
    ["CLASS I", "B", "8", "B", "60"],
    ["", "BW4", "Positive", "BW6", "Positive"],
    ["", "C", "7", "C", "10"],
    ["", "DR", "17", "DR", "15"],
    ["", "DR51", "N-Negative", "DR52", "52", "DR53", "N-Negative"],
    ["", "DR51", "51", "DR52", "N-Negative", "DR53", "N-Negative"],
    ["CLASS II", "DQB1", "2", "DQB1", "6"],
    ["", "DQA1", "05", "DQA1", "01"],
    ["", "DPB1", "04:01", "DPB1", "105:01"],
    ["", "DPA1", "01", "DPA1", ""],
]


def test_lab_table_takes_only_the_allele_and_skips_prose():
    pages = v.read_typing_pdf(lab_pdf([("DOE, JANE", "HL-00-0001", CLASS_I, CLASS_II)]))
    report = pages[0].report
    assert report.source == "lab table"
    assert report.typing["A"] == ["A*02:01:01", "A*24:02:01"]
    assert report.typing["C"] == ["C*03:04:01", "C*07:01:01"]
    assert report.typing["DRB3"] == ["DRB3*01:01:02"]
    assert report.typing["DRB5"] == ["DRB5*01:01:01"]
    assert report.typing["DPB1"] == ["DPB1*04:01:01G", "DPB1*02:01:02"]   # not the prose line
    assert "DPB1*13:01:01" not in report.entries()


def test_lab_table_without_grid_keeps_columns_by_position():
    report = v.read_typing_pdf(lab_pdf_no_grid())[0].report
    assert report.typing["DRB4"] == ["DRB4*01:03:01", "DRB4*01:03:02"]
    assert "DRB3" not in report.typing                 # empty column stays empty
    assert report.typing["DQB1"] == ["DQB1*03:02:01", "DQB1*03:03:02"]
    assert report.typing["DPA1"] == ["DPA1*01:03:01", "DPA1*02:02:02"]


def test_unet_summary_reads_serology_and_molecular_pairs():
    report = v.read_typing_pdf(unet_pdf(UNET_ROWS))[0].report
    assert report.source == "UNet"
    assert report.typing["A"] == ["A1", "A26"]
    assert report.typing["B"] == ["B8", "B60"]         # "B 12 units" prose ignored
    assert report.typing["C"] == ["Cw7", "Cw10"]
    assert report.typing["DRB1"] == ["DR17", "DR15"]
    assert report.typing["DRB3"] == ["DR52"]
    assert report.typing["DRB5"] == ["DR51"]
    assert "DRB4" not in report.typing                 # N-Negative
    assert report.typing["DQB1"] == ["DQ2", "DQ6"]
    assert report.typing["DQA1"] == ["DQA1*05", "DQA1*01"]
    assert report.typing["DPB1"] == ["DPB1*04:01", "DPB1*105:01"]
    assert report.typing["DPA1"] == ["DPA1*01"]        # blank second value


def test_unet_two_field_typing_is_molecular():
    rows = [["", "A", "02:01", "A", "24:02"], ["", "DR", "03:01", "DR", "15:01"]]
    report = v.read_typing_pdf(unet_pdf(rows))[0].report
    assert report.typing["A"] == ["A*02:01", "A*24:02"]
    assert report.typing["DRB1"] == ["DRB1*03:01", "DRB1*15:01"]


def test_identifiers_pick_the_right_patient_page():
    other = [r[:] for r in CLASS_I]
    other[1][0] = "*11:01:01\n(A11)"
    data = lab_pdf([("DOE, JANE", "HL-00-0001", CLASS_I, CLASS_II),
                    ("ROE, JOHN", "HL-00-0002", other, CLASS_II)])
    pages = v.read_typing_pdf(data)
    wanted = {"name": "John Roe", "sample_id": "HL-00-0002", "mrn": "", "dob": ""}
    hits = [p.page for p in pages if all(v.identifiers_found(p.text, wanted).values())]
    assert hits == [2]
    assert pages[1].report.typing["A"][0] == "A*11:01:01"
    assert v.identifiers_found(pages[0].text, wanted) == {"name": False, "sample_id": False}


def test_dob_matches_other_spellings():
    assert v.identifiers_found("DOB: 3/7/1980", {"dob": "1980-03-07"}) == {"dob": True}
    assert v.identifiers_found("DOB: 03/08/1980", {"dob": "1980-03-07"}) == {"dob": False}


def test_serology_only_donor_crossmatches_with_broad():
    # UNet gives B60 (split of broad B40); an anti-B40 antibody must catch it.
    res = v.virtual_crossmatch(v.Donor("D", ["A1", "B60", "Cw7"]),
                               v.Recipient("R", [v.AntibodyResult("B40", 7000)]))
    assert res.result == "POSITIVE"
    assert res.hits[0].match_level == "broad/split"
    assert res.unmapped_alleles == []


def test_typing_gene_and_grouping():
    assert v.typing_gene("Cw12") == "C"
    assert v.typing_gene("DR53") == "DRB4"
    assert v.typing_gene("DQ2") == "DQB1"
    assert v.typing_gene("DQA1*03") == "DQA1"
    grouped = v.group_typing(["A*02:01", "A11", "DR4", "junk"])
    assert grouped.typing == {"A": ["A*02:01", "A11"], "DRB1": ["DR4"]}
    assert grouped.notes


def test_eplet_mismatch_accepts_dp_alleles():
    # A UNet donor always carries DPB1; it must not break the eplet table.
    res = v.eplet_mismatch(v.Donor("D", ["A*02:01", "DPB1*105:01"]),
                           v.Recipient("R", alleles=["A*02:01"]))
    assert [r.locus for r in res.loci] == ["A", "DP"]
    assert res.loci[1].risk == "indeterminate"


def test_identity_rule_two_identifiers_for_patients():
    text = "DOE, JANE   HL-00-0001   DOB 03/07/1980"
    one = v.identifiers_found(text, {"name": "Jane Doe", "mrn": "999"})
    two = v.identifiers_found(text, {"name": "Jane Doe", "sample_id": "HL-00-0001"})
    assert not v.identity_confirmed(one)            # name only -> 1 of 2
    assert v.identity_confirmed(two)
    # a different patient's MRN entered alongside still needs two real matches
    mixed = v.identifiers_found(text, {"name": "Jane Doe", "dob": "1980-03-07", "mrn": "1"})
    assert v.identity_confirmed(mixed) and mixed["mrn"] is False


def test_name_needs_first_and_last():
    assert v.identifiers_found("DOE, JANE", {"name": "Doe"}) == {"name": False}
    assert v.identifiers_found("DOE, JANE", {"name": "jane doe"}) == {"name": True}


def test_deceased_donor_unos_id_alone():
    text = "PrintFormatedDonorSummary.aspx?don_id=SYN0001&match_id=1"
    found = v.identifiers_found(text, {"unos_id": "SYN0001"})
    assert v.identity_confirmed(found, deceased_donor=True)
    assert not v.identity_confirmed(v.identifiers_found(text, {"unos_id": "SYN0002"}),
                                    deceased_donor=True)
