"""Donor typing -> G code -> serology -> vendor antibody list, with reasons.

The WMDA files are SYNTHETIC, in the IPD-IMGT/HLA layout (invented alleles
such as B*99:01 / B*99:02 make an ambiguous G group on purpose).
"""

from __future__ import annotations

import pytest

import hla_vxm as v

pytest.importorskip("hla_sero")

REL_DNA_SER = """\
A*;02:01:01:01;0201;;;;0201
A*;02:01:01:02;0201;;;;0201
B*;15:01:01:01;1501;;;;1501
B*;99:01:01;62;;;;
B*;99:02:01;72;;;;
C*;17:01:01:01;17;;;;17
C*;17:02:01;;;17;;
DRB4*;01:01:01:01;53;;;;53
DRB4*;01:03:01:01;53;;;;53
"""
REL_SER_SER = """\
A;2;;0201
B;15;62/63/75/76/77/70;1501
B;70;71/72;
B;62;;1501
Cw;17;;
DR;53;;
"""
HLA_NOM_G = """\
A*;02:01:01:01/02:01:01:02;02:01:01G
B*;15:01:01:01;15:01:01G
B*;99:01:01/99:02:01;99:01:01G
C*;17:01:01:01;17:01:01G
DRB4*;01:01:01:01/01:03:01:01;01:01:01G
"""


@pytest.fixture
def imgt(tmp_path):
    files = {"rel_dna_ser.txt": REL_DNA_SER, "rel_ser_ser.txt": REL_SER_SER,
             "hla_nom_g.txt": HLA_NOM_G, "hla_nom_p.txt": ""}
    for name, body in files.items():
        (tmp_path / name).write_text(f"# version: IPD-IMGT/HLA 9.99.0\n{body}")
    v.use_imgt_serology(folder=str(tmp_path))
    yield
    v.use_builtin_serology()


def recipient(*pairs):
    return v.Recipient("R", [v.AntibodyResult(s, m) for s, m in pairs])


def by_entry(donor, rec):
    return {t.entry: t for t in v.trace_typing(v.Donor("D", donor), rec)}


def test_g_code_gives_serology_and_meets_the_antibody(imgt):
    rows = by_entry(["A*02:01:01G", "B*15:01:01G"], recipient(("A2", 5000), ("B15", 4000)))
    a, b = rows["A*02:01:01G"], rows["B*15:01:01G"]
    assert (a.serology, a.antibodies, a.outside) == ("A2", ["anti-A2 (5000)"], False)
    assert "G group" in a.resolved_as
    assert (b.serology, b.broad) == ("B62", "B15")
    assert b.antibodies == ["anti-B15 (4000)"]          # broad antibody, split typing


def test_ambiguous_g_group_lists_candidates_and_their_antibodies(imgt):
    row = by_entry(["B*99:01:01G"], recipient(("B72", 6000)))["B*99:01:01G"]
    assert row.outside and row.serology is None
    assert "different antigens" in row.reason
    cand = {p.via: p.antibodies for p in row.paths if p.route == "candidate antigen"}
    assert cand == {"B62": [], "B72": ["anti-B72 (6000)"]}


def test_unknown_g_code_offers_the_allele_without_g(imgt):
    # The lab wrote a G name that is not a G group in this release.
    row = by_entry(["DRB4*01:03:01G"], recipient(("DR53", 5000)))["DRB4*01:03:01G"]
    assert row.status == "not-found"
    first = row.paths[0]
    assert (first.route, first.via, first.antigen) == (
        "read as allele, without G", "DRB4*01:03:01", "DR53")
    assert first.antibodies == ["anti-DR53 (5000)"]


def test_assumed_serology_is_used_and_explained(imgt):
    row = by_entry(["C*17:02"], recipient(("Cw17", 4100)))["C*17:02"]
    assert row.serology == "Cw17" and row.antibodies == ["anti-Cw17 (4100)"]
    assert "ASSUMED" in row.reason


def test_dp_is_compared_by_the_vendor_name(imgt):
    row = by_entry(["DPB1*23:01:01G"], recipient(("DP23", 3666)))["DPB1*23:01:01G"]
    assert row.serology == "DP23" and row.antibodies == ["anti-DP23 (3666)"]
    assert not row.outside


def test_serologic_donor_typing_passes_through(imgt):
    row = by_entry(["Cw17"], recipient(("Cw17", 4100)))["Cw17"]
    assert row.resolved_as == "serologic typing" and row.antibodies


def test_builtin_table_reads_a_g_code_by_its_first_allele():
    call = v.allele_to_serology("A*02:01:01G")
    assert call.antigen == "A2" and call.resolved_as == "read as A*02:01"
