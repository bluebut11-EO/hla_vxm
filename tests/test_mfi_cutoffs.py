"""Per-locus MFI cutoffs and the borderline zone. Synthetic data only."""
import pytest

from hla_vxm import (
    AntibodyResult, BORDERLINE_NEGATIVE, BORDERLINE_POSITIVE, Donor, MfiCutoffs,
    Recipient, as_cutoffs, borderline_antibodies, build_report, parse_cutoff_table,
    specificity_locus, unacceptable_antigens, virtual_crossmatch,
)


@pytest.mark.parametrize("spec, locus", [
    ("A2", "A"), ("B52 (B*52:01)", "B"), ("Bw4", "B"), ("Cw17", "C"),
    ("C*17:02", "C"), ("DR4", "DRB1"), ("DR52", "DRB3"), ("DR53", "DRB4"),
    ("DR51", "DRB5"), ("DQ2", "DQB1"), ("DQA5", "DQA1"), ("DP23", "DPB1"),
    ("DPB1*04:01", "DPB1"), ("DQA1*05:01/DQB1*02:01", "DQB1"),
    ("DQA1*05:01+DQB1*02:01", "DQB1"), ("not an antigen", None),
])
def test_specificity_locus(spec, locus):
    assert specificity_locus(spec) == locus


def test_parse_cutoff_table_aliases_and_problems():
    table, problems = parse_cutoff_table([
        ["Locus", "MFI cutoff"], ["A", "2000"], ["Cw", "2,500"],
        ["DR51/52/53", "4000"], ["DQ", "5000"], ["Class II", "3500"],
        ["Default", "3000"], ["XYZ", "100"], ["DP", ""], ["A", "2200"]])
    assert table == {"A": 2000, "C": 2500, "DRB3": 4000, "DRB4": 4000,
                     "DRB5": 4000, "DQB1": 5000, "Class II": 3500, "default": 3000}
    assert any("XYZ" in p for p in problems)          # unknown locus is listed
    assert any("DP" in p for p in problems)           # missing value is listed
    assert any("given twice" in p for p in problems)  # conflicting duplicate


def test_lookup_order_locus_then_class_then_default():
    cuts = MfiCutoffs.from_table({"A": 2000, "Class II": 3500, "default": 2800}, 9999)
    assert cuts.default == 2800                       # the table's Default row wins
    assert cuts.for_spec("A2") == 2000
    assert cuts.for_spec("B7") == 2800
    assert cuts.for_spec("DQ2") == 3500
    assert as_cutoffs(3000).for_spec("DQ2") == 3000   # a plain number still works


def test_borderline_zone_edges():
    cuts = MfiCutoffs(3000, {}, 0.2)
    assert cuts.zone("B7", 2399) == ""
    assert cuts.zone("B7", 2400) == BORDERLINE_NEGATIVE
    assert cuts.zone("B7", 2999) == BORDERLINE_NEGATIVE
    assert cuts.zone("B7", 3000) == BORDERLINE_POSITIVE
    assert cuts.zone("B7", 3599) == BORDERLINE_POSITIVE
    assert cuts.zone("B7", 3600) == ""
    assert MfiCutoffs(3000).zone("B7", 3000) == ""    # zone off


RECIPIENT = Recipient("R", [
    AntibodyResult("A2", 2400), AntibodyResult("B44", 2700), AntibodyResult("DQ2", 4500),
    AntibodyResult("DR4", 3300), AntibodyResult("DR7", 9000)])
DONOR = Donor("D", ["A*02:01", "A*01:01", "B*44:02", "B*08:01",
                    "DRB1*04:01", "DRB1*07:01", "DQB1*02:01"])


def test_locus_table_changes_the_unacceptable_antigens():
    cuts = MfiCutoffs.from_table({"A": 2000, "DQB1": 5000}, 3000)
    assert set(unacceptable_antigens(RECIPIENT, 3000)) == {"DQ2", "DR4", "DR7"}
    assert set(unacceptable_antigens(RECIPIENT, cuts)) == {"A2", "DR4", "DR7"}


def test_borderline_never_changes_the_call_but_is_reported():
    cuts = MfiCutoffs.from_table({"A": 2000, "DQB1": 5000}, 3000, 0.2)
    result = virtual_crossmatch(DONOR, RECIPIENT, cuts)
    called = {h.matched_specificity for h in result.hits}
    assert called == set(unacceptable_antigens(RECIPIENT, cuts))
    assert [h.matched_specificity for h in result.borderline_hits] == ["DR4"]
    assert {h.matched_specificity for h in result.near_cutoff} == {"B44", "DQ2"}
    # Without a zone, nothing is marked and nothing extra is listed.
    plain = virtual_crossmatch(DONOR, RECIPIENT, MfiCutoffs.from_table({"A": 2000, "DQB1": 5000}))
    assert plain.hits == result.hits and not plain.borderline_hits and not plain.near_cutoff


def test_a_clear_antibody_outranks_a_borderline_one_on_the_same_target():
    recipient = Recipient("R", [AntibodyResult("B44", 3100), AntibodyResult("B*44:02", 9000)])
    result = virtual_crossmatch(Donor("D", ["B*44:02"]), recipient, MfiCutoffs(3000, {}, 0.2))
    assert result.hits and not result.borderline_hits


def test_borderline_antibodies_list():
    found = borderline_antibodies(RECIPIENT.antibodies, MfiCutoffs(3000, {}, 0.2))
    assert [(ab.specificity, zone) for ab, zone, _ in found] == [
        ("DR4", BORDERLINE_POSITIVE), ("B44", BORDERLINE_NEGATIVE),
        ("A2", BORDERLINE_NEGATIVE)]          # 2400 = the zone's lower edge


def test_report_shows_cutoff_per_antibody_and_borderline():
    cuts = MfiCutoffs.from_table({"A": 2000, "DQB1": 5000}, 3000, 0.2, "synthetic table")
    result = virtual_crossmatch(DONOR, RECIPIENT, cuts)
    report = build_report(result=result, settings=[], donor_typing=DONOR.alleles,
                          recipient_typing=[], antibodies=RECIPIENT.antibodies,
                          mfi_cutoff=cuts, generated="2026-01-01T00:00:00")
    antibodies = next(s for s in report.sections if s.key == "antibodies")
    assert antibodies.columns == ["Specificity", "MFI", "Cutoff", "Unacceptable", "Borderline"]
    rows = {r[0]: r for r in antibodies.rows}
    assert rows["A2"][2:4] == ["2000", "yes"]
    assert rows["DQ2"][2:5] == ["5000", "", BORDERLINE_NEGATIVE]
    dsa = next(s for s in report.sections if s.key == "dsa")
    assert any(r[0] == "DR4" and r[-1] == BORDERLINE_POSITIVE for r in dsa.rows)
    assert any("anti-B44" in n for n in dsa.notes)


def test_screening_marks_borderline_beads_and_near_dsa():
    from hla_vxm import review_screening, sniff_rows, split_samples
    csv = ("Sample ID,Specificity,MFI\n"
           "SYN-9,B7 (B*07:02),3300\n,A2 (A*02:01),2700\n,DR7 (DRB1*07:01),9000\n")
    sample = split_samples(sniff_rows(csv)).samples[0]
    review = review_screening(sample, MfiCutoffs(3000, {}, 0.2),
                              donor_alleles=["A*02:01", "B*08:01"])
    marks = {b.label: b.borderline for b in review.beads}
    assert marks == {"B7 (B*07:02)": BORDERLINE_POSITIVE, "DR7 (DRB1*07:01)": ""}
    assert review.near == [("A2 (A*02:01)", 2700, 3000)]
    assert review.near_dsa and "A2" in review.near_dsa[0]
