"""NMDP codes, G / P groups and the typing report PDF.

SYNTHETIC data only: an invented WMDA release (with G and P groups) and an
invented NMDP code table in the numer.v3 layout. No real typing, no patient.
"""

from __future__ import annotations

import io
import zipfile

import pytest

import hla_vxm as v

REL_DNA_SER = """\
A*;02:01:01:01;0201;;;;0201
A*;02:01:01:02;0201;;;;0201
A*;02:01:02;0201;;;;0201
A*;02:05:01;0205;;;;0205
A*;24:02:01;2402;;;;2402
A*;24:03:01;2403;;;;2403
B*;44:02:01;4402;;;;4402
B*;44:03:01;4403;;;;4403
"""
REL_SER_SER = """\
A;2;;0201/0205
A;9;23/24;
A;24;;2402
A;2403;;2403
B;12;44/45;
B;44;;4402/4403
"""
HLA_NOM_G = """\
A*;02:01:01:01/02:01:01:02;02:01:01G
A*;02:01:02;
A*;02:05:01;
A*;24:02:01;
A*;24:03:01;
"""
HLA_NOM_P = """\
A*;02:01:01:01/02:01:01:02/02:01:02;02:01P
A*;02:05:01;
B*;44:02:01;
"""
MAC_FILE = """\
LAST UPDATED: 2099-01-01
*\tCODE\tSUBTYPE

\tAB\t01/05
\tCD\t02/03
*\tEF\t24:02/24:03
"""


@pytest.fixture
def imgt(tmp_path):
    pytest.importorskip("hla_sero")
    for name, body in (("rel_dna_ser.txt", REL_DNA_SER), ("rel_ser_ser.txt", REL_SER_SER),
                       ("hla_nom_g.txt", HLA_NOM_G), ("hla_nom_p.txt", HLA_NOM_P)):
        (tmp_path / name).write_text(
            f"# file: {name}\n# date: 2099-01-01\n# version: IPD-IMGT/HLA 9.99.0\n" + body)
    v.use_imgt_serology(folder=str(tmp_path))
    v.use_mac_table(v.parse_mac_table(MAC_FILE))
    yield
    v.use_mac_table(None)
    v.use_builtin_serology()


# --- NMDP codes -----------------------------------------------------------------

def test_code_table_is_read_from_text_or_zip(tmp_path):
    table = v.parse_mac_table(MAC_FILE)
    assert table.subtypes("AB") == ("01", "05") and table.updated == "2099-01-01"
    buffer = io.BytesIO()
    with zipfile.ZipFile(buffer, "w") as archive:
        archive.writestr("numer.v3.txt", MAC_FILE)
    indexed = v.mac_table_from_upload("numer.v3.zip", buffer.getvalue(), folder=str(tmp_path))
    assert indexed.size == table.size and indexed.updated == table.updated
    assert all(indexed.subtypes(c) == table.subtypes(c) for c in table.codes)
    assert indexed.subtypes("ZZZZ") is None



def test_large_tables_are_indexed_on_disk_not_held_in_memory(tmp_path):
    # The real NMDP file crashed the hosted app when held in memory: a plain
    # .txt upload and a download both go to the on-disk index.
    table = v.mac_table_from_upload("numer.v3.txt", MAC_FILE.encode(), folder=str(tmp_path))
    assert table.path and not table.codes and table.subtypes("AB") == ("01", "05")
    archive = tmp_path / "numer.v3.zip"
    with zipfile.ZipFile(archive, "w") as z:
        z.writestr("numer.v3.txt", MAC_FILE)
    fetched = v.download_mac_table(archive.as_uri(), folder=str(tmp_path))
    assert fetched.source == "NMDP download" and fetched.size == table.size
    v.use_mac_table(fetched)
    assert v.expand_mac("A*02:AB", fetched) == ["A*02:01", "A*02:05"]

def test_codes_expand_with_and_without_their_own_first_field():
    table = v.parse_mac_table(MAC_FILE)
    assert v.expand_mac("A*02:AB", table) == ["A*02:01", "A*02:05"]
    assert v.expand_mac("hla-a*01:EF", table) == ["A*24:02", "A*24:03"]
    assert v.expand_mac("A*02:ZZZ", table) is None          # newer than the table
    assert not v.is_mac("DRB1*15:XX") and v.is_mac("B*44:CD")


def test_code_with_one_antigen_is_mapped_and_crossmatched(imgt):
    call = v.allele_to_serology("A*02:AB")
    assert (call.antigen, call.status) == ("A2", "mapped")
    recipient = v.Recipient("R", [v.AntibodyResult("A2", 9000)])
    assert v.virtual_crossmatch(v.Donor("D", ["A*02:AB"]), recipient).result == "POSITIVE"


def test_code_spanning_two_antigens_stays_ambiguous(imgt):
    call = v.allele_to_serology("A*24:EF")
    assert call.status == "ambiguous" and set(call.candidates) == {"A24", "A2403"}
    result = v.virtual_crossmatch(v.Donor("D", ["A*24:EF"]), v.Recipient("R"))
    assert "A*24:EF" in result.unmapped_alleles            # never silently dropped


def test_unknown_code_is_flagged_not_guessed(imgt):
    groups = v.typing_groups("A*02:ZZZ")
    assert not groups.alleles and "unknown NMDP code" in groups.note


# --- G / P groups -----------------------------------------------------------------

def test_g_and_p_groups(imgt):
    assert v.typing_groups("A*02:01:01G").g_code == "A*02:01:01G"
    two_field = v.typing_groups("A*02:01")
    assert set(two_field.g_groups) == {"A*02:01:01G", "A*02:01:02"}   # resolution
    assert two_field.p_code == "A*02:01P" and not two_field.ambiguous
    code = v.typing_groups("A*02:AB")
    assert code.alleles == ["A*02:01", "A*02:05"]
    assert code.p_groups == ["A*02:01P", "A*02:05"] and code.ambiguous


def test_groups_need_imgt_data():
    groups = v.typing_groups("A*02:01")
    assert groups.g_groups == [] and "IPD-IMGT/HLA" in groups.note


# --- typing report ------------------------------------------------------------------

def typing_report(**kw):
    return v.build_typing_report(
        kw.pop("party", "Recipient"),
        kw.pop("entries", ["A*02:01", "A*24:02", "B*44:02", "DRB1*15:01", "DRB1*03:01"]),
        settings=[("Serology source", v.serology_source())],
        generated="2099-01-01T09:00:00+00:00", **kw)


def test_two_rows_per_locus_and_nothing_dropped():
    report = typing_report(entries=["A*02:01", "B*44:02", "B*07:02", "B*08:01"])
    assert [r.locus for r in report.rows] == ["A", "A", "B", "B"]
    assert "homozygous" in report.rows[1].note
    assert any("B*08:01" in note for note in report.notes)     # listed, not dropped


def test_recipient_positives_by_class_and_cpra():
    antibodies = [v.AntibodyResult("B7", 11200), v.AntibodyResult("DR7", 6100),
                  v.AntibodyResult("DP23", 5200), v.AntibodyResult("B8", 1500)]
    report = typing_report(antibodies=antibodies, mfi_cutoff=3000, cpra=87.5)
    assert report.antibodies == [("I", "B7", 11200), ("II", "DR7", 6100),
                                 ("II", "DP23", 5200)]
    assert report.cpra == "87.5%"


def test_identifiers_only_when_the_caller_passes_them():
    assert typing_report().identification == []
    report = typing_report(identification=[("Sample ID", "SYN-0001")])
    assert report.identification == [("Sample ID", "SYN-0001")]


def test_typing_report_pdf():
    pytest.importorskip("reportlab")
    pdf = v.typing_report_to_pdf(typing_report(cpra=12.0, comments="synthetic"))
    assert pdf.startswith(b"%PDF")
