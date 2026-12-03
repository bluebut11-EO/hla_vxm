"""DQA1 / DPA1 / DPB1 antibodies: compared allele to allele (synthetic data)."""

from __future__ import annotations

import hla_vxm as v


def xm(donor: list[str], antibodies: list[tuple[str, int]]) -> v.CrossmatchResult:
    recipient = v.Recipient("R", [v.AntibodyResult(s, m) for s, m in antibodies])
    return v.virtual_crossmatch(v.Donor("D", donor), recipient)


def test_dpb1_antibody_hits_matching_donor_allele():
    res = xm(["A*02:01", "DPB1*04:01:01G", "DPB1*105:01"], [("DPB1*04:01", 6000)])
    assert res.result == "POSITIVE"
    assert [(h.donor_antigen, h.matched_specificity, h.match_level) for h in res.hits] == \
        [("DPB1*04:01:01G", "DPB1*04:01", "allele")]
    assert res.unmapped_alleles == []


def test_different_dpb1_allele_is_negative_not_indeterminate():
    res = xm(["A*02:01", "DPB1*105:01", "DQA1*05:01"], [("DPB1*04:01", 6000)])
    assert res.result == "NEGATIVE"
    assert res.unmapped_alleles == []
    assert "DPB1*105:01" in res.donor_antigens


def test_one_field_donor_typing_counts_as_a_match():
    # UNet reports DQA1 at 1 field: it cannot rule anti-DQA1*05:01 out.
    res = xm(["DQA1*05", "DQA1*01"], [("DQA1*05:01", 4500)])
    assert res.result == "POSITIVE"
    assert res.hits[0].match_level == "allele"


def test_below_cutoff_is_ignored():
    assert xm(["DPB1*04:01"], [("DPB1*04:01", 1200)]).result == "NEGATIVE"


def test_heterodimer_bead_counts_both_chains():
    targets, failed = v.antibody_targets("DQA1*05:01/DQB1*02:01")
    # separate: each chain at the vendor's level (alpha first field, beta serology)
    assert targets == ["DQA1*05", "DQ2"] and failed == []
    # donor shares only the beta chain -> still flagged (may over-call)
    res = xm(["DQB1*02:01", "DQA1*01:02"], [("DQA1*05:01/DQB1*02:01", 8000)])
    assert res.result == "POSITIVE"
    assert res.hits[0].matched_specificity == "DQ2"


def test_shorthand_allele_list_and_class_i_allele():
    assert v.antibody_targets("DPB1*04:01/04:02")[0] == ["DPB1*04:01", "DPB1*04:02"]
    assert v.antibody_targets("B*07:02")[0] == ["B7"]


def test_sab_import_keeps_dp_alleles():
    imported = v.AntibodyImport(antibodies=[
        v.ImportedAntibody("DPB1*04:01", 5200, 1),
        v.ImportedAntibody("B*07:02", 9000, 2)])
    antibodies, unconverted = v.antibodies_for_crossmatch(imported)
    assert {(a.specificity, a.mfi) for a in antibodies} == {("B7", 9000), ("DPB1*04:01", 5200)}
    assert unconverted == []


def test_alleles_match_resolution():
    assert v.alleles_match("DQA1*05", "DQA1*05:01:01")
    assert v.alleles_match("DPB1*04:01:01G", "DPB1*04:01")
    assert not v.alleles_match("DPB1*04:01", "DPB1*04:02")
    assert not v.alleles_match("DPB1*04:01", "DPA1*04:01")


def test_antibody_table_reads_heterodimer_cells():
    report = v.parse_antibody_table([["Specificity", "MFI"],
                                     ["DQA1*05:01/DQB1*02:01", "8000"],
                                     ["DPB1*04:01", "5200"]])
    assert [a.specificity for a in report.antibodies] == ["DQA1*05:01/DQB1*02:01", "DPB1*04:01"]
    assert report.skipped == []
    antibodies, unconverted = v.antibodies_for_crossmatch(report)
    assert {a.specificity for a in antibodies} == {"DQA1*05", "DQ2", "DPB1*04:01"}


# --- DQ / DP chain mode: separate chains vs one heterodimer ----------------

DIMER = [v.AntibodyResult("DQA1*05:01/DQB1*02:01", 6000)]


def dimer_xm(donor, mode):
    return v.virtual_crossmatch(v.Donor("D", donor), v.Recipient("R", DIMER), chain_mode=mode)


def test_separate_mode_counts_either_chain():
    assert dimer_xm(["DQA1*01:02", "DQB1*02:01"], "separate").result == "POSITIVE"   # beta only
    assert dimer_xm(["DQA1*05:05", "DQB1*06:02"], "separate").result == "POSITIVE"   # alpha, field 1


def test_complex_mode_needs_both_chains():
    assert dimer_xm(["DQA1*01:02", "DQB1*02:01"], "complex").result == "NEGATIVE"
    assert dimer_xm(["DQA1*05:01:01", "DQB1*06:02"], "complex").result == "NEGATIVE"
    hit = dimer_xm(["DQA1*05:01:01", "DQA1*01:02", "DQB1*06:02", "DQB1*02:01:01"], "complex")
    assert hit.result == "POSITIVE"                 # trans pairing still forms it
    assert hit.hits[0].match_level == "heterodimer"


def test_complex_mode_cannot_rule_out_an_untyped_chain():
    # Deceased donor reported in serology, no DQA1: the alpha cannot be excluded.
    res = dimer_xm(["DQ2"], "complex")
    assert res.result == "POSITIVE"
    assert res.hits[0].match_level == "heterodimer (chain not typed)"


def test_lis_cell_with_both_chains_keeps_the_heterodimer():
    report = v.parse_antibody_table([["Antibody", "MFI"],
                                     ["DQ2 (DQA1*05:01:01/DQB1*02:01:01)", "6000"]], 3000)
    item = report.antibodies[0]
    assert item.label == "DQ2 (DQA1*05:01/DQB1*02:01)"
    antibodies, _ = v.antibodies_for_crossmatch(report)
    assert antibodies[0].specificity == "DQA1*05:01/DQB1*02:01"
    rec = v.Recipient("R", antibodies)
    assert set(v.unacceptable_antigens(rec, chain_mode="complex")) == {"DQA1*05:01+DQB1*02:01"}
    assert set(v.unacceptable_antigens(rec, chain_mode="separate")) == {"DQA1*05", "DQ2"}


def test_trace_shows_the_heterodimer_on_both_chains():
    rows = v.trace_typing(v.Donor("D", ["DQA1*05:01:01", "DQB1*02:01:01"]),
                          v.Recipient("R", DIMER), chain_mode="complex")
    assert all("anti-DQA1*05:01/DQB1*02:01 (6000)" in r.antibodies for r in rows)
