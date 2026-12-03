"""Eplet antibody analysis of a full bead panel.

The eplet table below is SYNTHETIC (invented assignments in Eplet Registry
style); so are the bead MFIs and typings.
"""

from __future__ import annotations

import hla_vxm as v

TABLE, _ = v.parse_eplet_table([
    ["Allele", "Eplets"],
    ["A*01:01", "44KM 62QE 76ANT"],
    ["A*02:01", "62GE 107W 144TKH"],
    ["A*03:01", "44KM 62QE 161D"],
    ["A*11:01", "62QE 151AHV 161D"],
    ["A*24:02", "62EE 80I 166DG"],
    ["B*51:01", "80I 82LR 163LW"],
    ["B*07:02", "65QIA 80N 163EW"],
    ["DQA1*05:01", "40GR 75I"],
    ["DQB1*02:01", "45GE 52LL"],
    ["DQA1*01:02", "25YT 47KHL"],
    ["DQB1*06:02", "45GV 52PL"],
])


def bead(label, alleles, mfi):
    return v.BeadReading(label, tuple(alleles), mfi)


PANEL = [
    bead("A1 (A*01:01)", ["A*01:01"], 9000),
    bead("A3 (A*03:01)", ["A*03:01"], 8000),
    bead("A11 (A*11:01)", ["A*11:01"], 7000),
    bead("A2 (A*02:01)", ["A*02:01"], 300),
    bead("A24 (A*24:02)", ["A*24:02"], 6000),
    bead("B51 (B*51:01)", ["B*51:01"], 5000),
    bead("B7 (B*07:02)", ["B*07:02"], 200),
    bead("DQ2 (DQA1*05:01/DQB1*02:01)", ["DQA1*05:01", "DQB1*02:01"], 4000),
]


def run(panel=PANEL, recipient=("A*02:01", "B*07:02", "DQA1*01:02", "DQB1*06:02"), donor=None):
    return v.eplet_antibody_analysis([v.BeadReading(b.label, b.alleles, b.mfi) for b in panel],
                                     TABLE, list(recipient), 3000, donor)


def test_table_reads_wide_and_long_layouts():
    long, bad = v.parse_eplet_table([["allele", "eplet"], ["A*02:01:01", "62GE"],
                                     ["A*02:01", "107W"], ["junk", "x"]])
    assert long == {"A*02:01": frozenset({"62GE", "107W"})} and bad == ["junk | x"]
    assert TABLE["DQB1*02:01"] == frozenset({"45GE", "52LL"})


def test_shared_eplet_explains_several_positive_beads():
    res = run()
    chosen = {c.eplet for c in res.explaining}
    # 62QE sits on A1, A3, A11 (all positive); 80I on A24 and B51.
    assert {"62QE", "80I"} <= chosen
    assert res.unexplained == []


def test_eplet_on_a_negative_bead_is_not_consistent():
    res = run(recipient=("B*07:02",))          # A2 is not self here
    cands = {c.eplet: c for c in res.candidates}
    assert "62GE" not in cands                  # only on the negative A2 bead
    # make 44KM appear on a negative bead too
    panel = PANEL + [bead("A80 (A*80:01)", ["A*01:01"], 100)]
    res = run(panel)
    assert not {c.eplet: c for c in res.candidates}["44KM"].consistent


def test_self_eplets_are_never_candidates():
    res = run(recipient=("A*03:01", "B*07:02"))   # recipient carries 62QE / 44KM / 161D
    eplets = {c.eplet for c in res.candidates}
    assert not eplets & {"62QE", "44KM", "161D"}
    assert "A1 (A*01:01)" not in res.unexplained or "76ANT" in eplets


def test_heterodimer_bead_uses_both_chains_and_class_ii_apart():
    res = run()
    dq = [c for c in res.candidates if c.hla_class == "II"]
    assert {c.eplet for c in dq} == {"40GR", "75I", "45GE", "52LL"}


def test_missing_eplet_data_is_listed_not_dropped():
    res = run(PANEL + [bead("A68 (A*68:01)", ["A*68:01"], 9000)],
              recipient=("A*02:01", "A*99:01"))
    assert res.no_data == ["A68 (A*68:01)"]
    assert res.self_missing == ["A*99:01"]


def test_donor_carrying_an_antibody_eplet():
    res = run(donor=["A*11:01", "B*07:02", "DQ2"])
    hits = {(a, e) for a, e, _ in res.donor_hits}
    assert ("A*11:01", "62QE") in hits
    assert not any(a == "B*07:02" for a, _, _ in res.donor_hits)
    assert res.donor_no_data == ["DQ2"]


def test_beads_from_lis_import_need_a_molecular_name():
    report = v.parse_antibody_table([["Antibody", "MFI"], ["A1 (A*01:01)", "9000"],
                                     ["A2", "300"], ["B*51:01", "5000"]])
    beads, skipped = v.beads_from_import(report)
    assert [b.alleles for b in beads] == [("A*01:01",), ("B*51:01",)]
    assert skipped == ["A2"]
