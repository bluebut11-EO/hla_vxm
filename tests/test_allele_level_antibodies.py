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
    assert targets == ["DQA1*05:01", "DQ2"] and failed == []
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
    assert {a.specificity for a in antibodies} == {"DQA1*05:01", "DQ2", "DPB1*04:01"}
