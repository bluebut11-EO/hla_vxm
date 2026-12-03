"""Uploaded IMGT WMDA files and the PDF / XML report export.

All data is SYNTHETIC: the WMDA files reuse the invented entries of
test_serology_source.py, and the typings and antibodies are made up.
"""

from __future__ import annotations

import io
import xml.etree.ElementTree as ET
import zipfile

import pytest

import hla_vxm as v

# Same synthetic layout as test_serology_source.py (invented entries).
REL_DNA_SER = """\
A*;02:01:01:01;0201;;;;0201
B*;07:02:01:01;7;;;;7
B*;15:03:01:01;1503;;;;1503
"""
REL_SER_SER = """\
A;2;;0201
B;70;71/72;
B;72;;1503
"""


def wmda_files(version: str = "9.99.0") -> dict[str, bytes]:
    bodies = {"rel_dna_ser.txt": REL_DNA_SER, "rel_ser_ser.txt": REL_SER_SER,
              "hla_nom_g.txt": "", "hla_nom_p.txt": ""}
    return {name: (f"# file: {name}\n# date: 2099-01-01\n"
                   f"# version: IPD-IMGT/HLA {version}\n" + body).encode()
            for name, body in bodies.items()}


@pytest.fixture(autouse=True)
def builtin_afterwards():
    yield
    v.use_builtin_serology()


# --- uploaded WMDA files ------------------------------------------------------

def test_uploaded_wmda_files_become_the_serology_source():
    pytest.importorskip("hla_sero")
    name = v.use_imgt_files(wmda_files())
    assert "9.99.0" in name and "uploaded" in name
    assert v.allele_to_serology("B*15:03").antigen == "B72"   # not in the built-in table


def test_a_zip_of_the_release_folder_is_read_by_file_name():
    buffer = io.BytesIO()
    with zipfile.ZipFile(buffer, "w") as archive:
        for name, data in wmda_files().items():
            archive.writestr(f"IMGTHLA-9.99.0/wmda/{name}", data)
        archive.writestr("IMGTHLA-9.99.0/README.md", "not a WMDA file")
    found = v.wmda_files_from_uploads([("release.zip", buffer.getvalue())])
    assert sorted(found) == sorted(v.WMDA_FILES)


def test_a_missing_wmda_file_is_named_and_nothing_changes():
    files = wmda_files()
    del files["hla_nom_g.txt"]
    with pytest.raises(v.SerologyUnavailable, match="hla_nom_g.txt"):
        v.use_imgt_files(files)
    assert v.serology_source() == "built-in illustrative table"


# --- report -----------------------------------------------------------------------

def analysis(donor_alleles: list[str]):
    recipient = v.Recipient("R", [v.AntibodyResult("B7", 11200),
                                  v.AntibodyResult("B8", 1500)],
                            ["A*01:01", "B*44:02", "DRB1*01:01"])
    donor = v.Donor("D", donor_alleles)
    result = v.virtual_crossmatch(donor, recipient)
    score = v.compare_typing(donor, recipient, v.SOT_LOCI, "antigen")
    return v.build_report(
        result=result, settings=[("MFI cutoff", "3000")],
        donor_typing=donor.alleles, recipient_typing=recipient.alleles,
        antibodies=recipient.antibodies, mfi_cutoff=3000, score=score,
        trace=v.trace_typing(donor, recipient, 3000),
        interpretation=v.interpret(result, score), comments="Reviewed <ok> & signed",
        generated="2099-01-01T09:00:00+00:00")


def test_verdict_is_positive_negative_or_indeterminate():
    assert analysis(["A*02:01", "B*07:02"]).verdict == "POSITIVE"
    assert analysis(["A*02:01", "B*08:01"]).verdict == "NEGATIVE"
    assert analysis(["A*02:01", "B*99:99"]).verdict == "INDETERMINATE"


def test_xml_holds_verdict_dsa_trace_and_comments():
    root = ET.fromstring(v.report_to_xml(analysis(["A*02:01", "B*07:02", "B*99:99"])))
    assert root.find("verdict").get("result") == "POSITIVE"
    dsa = root.find("section[@id='dsa']")
    fields = {f.get("name"): f.text for f in dsa.find("row")}
    assert fields["Donor antigen"] == "B7" and fields["Antibody"] == "anti-B7"
    trace = root.find("section[@id='typing_trace']")
    assert trace.find("row/field[@name='Typing']").text == "B*99:99"
    assert root.find("comments").text == "Reviewed <ok> & signed"
    antibodies = root.find("section[@id='antibodies']")
    flags = {r[0].text: r[2].text for r in antibodies}
    assert flags == {"B7": "yes", "B8": None}          # below the cutoff


def test_report_carries_no_identifier_fields():
    xml = v.report_to_xml(analysis(["B*07:02"])).decode()
    for word in ("name", "mrn", "dob", "unos", "sample"):
        assert f'name="{word}' not in xml.lower()


def test_pdf_is_built_in_memory():
    pytest.importorskip("reportlab")
    pdf = v.report_to_pdf(analysis(["A*02:01", "B*07:02"]))
    assert pdf.startswith(b"%PDF") and len(pdf) > 1000
