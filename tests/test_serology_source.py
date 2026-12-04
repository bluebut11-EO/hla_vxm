"""hla_vxm <-> hla-serologic-converter integration.

Runs offline: the WMDA files below are SYNTHETIC test data in the IPD-IMGT/HLA
file layout, not real IMGT/HLA data (a few entries are invented, e.g. A*99:01).
"""

from __future__ import annotations

import pytest

import hla_vxm as v

pytest.importorskip("hla_sero")

REL_DNA_SER = """\
A*;01:01:01:01;1;;;;1
A*;01:01:01:02N;0;;;;
A*;02:01:01:01;0201;;;;0201
A*;24:02:01:01;2402;;;;2402
A*;99:01;;;2;;
B*;07:02:01:01;7;;;;7
B*;15:01:01:01;1501;;;;1501
B*;15:03:01:01;1503;;;;1503
B*;51:01:01:01;5101;;;;5101
C*;03:04:01:01;0304;;;;0304
DRB1*;03:01:01:01;17;;;;17
DPB1*;04:01:01:01;0401;;;;0401
"""

REL_SER_SER = """\
A;2;;0201
A;9;23/24;
A;24;;2402
B;5;51/52;
B;15;62/63/75/76/77;
B;51;;5101
B;62;;1501
B;70;71/72;
B;72;;1503
Cw;3;9/10;
Cw;10;;0304
DR;3;17/18;
"""


@pytest.fixture
def imgt(tmp_path):
    files = {"rel_dna_ser.txt": REL_DNA_SER, "rel_ser_ser.txt": REL_SER_SER,
             "hla_nom_g.txt": "", "hla_nom_p.txt": ""}
    for name, body in files.items():
        header = f"# file: {name}\n# date: 2099-01-01\n# version: IPD-IMGT/HLA 9.99.0\n"
        (tmp_path / name).write_text(header + body)
    v.use_imgt_serology(folder=str(tmp_path))
    yield
    v.use_builtin_serology()


def test_builtin_is_the_default():
    assert v.serology_source() == "built-in illustrative table"
    call = v.allele_to_serology("B*15:01")
    assert (call.allele, call.antigen, call.broad) == ("B*15:01", "B62", "B15")


def test_imgt_reads_alleles_the_builtin_table_lacks(imgt):
    assert "IPD-IMGT/HLA 9.99.0" in v.serology_source()
    call = v.allele_to_serology("HLA-B*15:03:01:01")
    assert (call.antigen, call.broad, call.status) == ("B72", "B70", "mapped")


def test_broad_antibody_catches_split_from_imgt_hierarchy(imgt):
    # B72's broad (B70) is not in SPLIT_TO_BROAD; it must come from rel_ser_ser.
    recipient = v.Recipient("R", [v.AntibodyResult("B70", 8000)])
    res = v.virtual_crossmatch(v.Donor("D", ["B*15:03"]), recipient)
    assert res.result == "POSITIVE"
    assert res.hits[0].match_level == "broad/split"


def test_ambiguous_and_unknown_alleles_are_indeterminate(imgt):
    res = v.virtual_crossmatch(v.Donor("D", ["B*15", "A*77:01", "DPB1*04:01"]),
                               v.Recipient("R"))
    assert res.result == "NEGATIVE"
    assert res.unmapped_alleles == ["B*15", "A*77:01"]
    assert "DPB1*04:01" in res.donor_antigens     # DP is compared allele to allele


def test_null_allele_is_noted_not_indeterminate(imgt):
    res = v.virtual_crossmatch(v.Donor("D", ["A*01:01:01:02N", "A*02:01"]),
                               v.Recipient("R"))
    assert res.donor_antigens == ["A2"]
    assert res.unmapped_alleles == []
    assert any("null" in n for n in res.serology_notes)


def test_assumed_serology_is_used_but_noted(imgt):
    res = v.virtual_crossmatch(v.Donor("D", ["A*99:01"]),
                               v.Recipient("R", [v.AntibodyResult("A2", 5000)]))
    assert res.result == "POSITIVE"
    assert any("assumed" in n for n in res.serology_notes)


def test_hla_c_antibody_name_matches_imgt_label(imgt):
    # Donor C*03:04 reads as "Cw10"; an antibody typed "cw10" must match it.
    recipient = v.Recipient("R", [v.AntibodyResult(v.normalize_specificity("cw10"), 6000)])
    res = v.virtual_crossmatch(v.Donor("D", ["C*03:04"]), recipient)
    assert res.result == "POSITIVE"


def test_sab_bead_alleles_convert_through_imgt(imgt):
    assert v.to_serologic("B*51:01") == "B51"
    assert v.to_serologic("B*15:03") == "B72"


def test_missing_release_raises_clear_error(tmp_path):
    with pytest.raises(v.SerologyUnavailable, match="hla-sero update"):
        v.use_imgt_serology(folder=str(tmp_path / "nowhere"))
    assert v.serology_source() == "built-in illustrative table"


def test_source_is_per_session_not_shared(imgt):
    """Streamlit runs each browser session as a thread of one process. One
    user's uploaded WMDA files or NMDP table must not decide another user's
    crossmatch, so the active source is held per thread/context."""
    import threading
    seen = {}

    def other_session():
        seen["source"] = v.serology_source()
        seen["mac"] = v.mac_table()

    v.use_mac_table(v.parse_mac_table("AB\t01/02\n"))
    try:
        assert v.serology_source().startswith("IPD-IMGT/HLA")
        assert v.mac_table() is not None
        worker = threading.Thread(target=other_session)
        worker.start()
        worker.join()
    finally:
        v.use_mac_table(None)
    assert seen == {"source": "built-in illustrative table", "mac": None}
