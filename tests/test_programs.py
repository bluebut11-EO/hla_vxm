"""Transplant programs: per-program cutoff rows and the per-program checklist."""
import hla_vxm as h

TABLE = [
    ["Program", "Locus", "MFI"],
    ["All", "Default", "3000"],
    ["", "DQ", "5000"],
    ["HSCT", "Default", "1000"],
    ["Solid organ", "A", "2000"],
    ["Kidney", "A", "1500"],
]


def test_program_names():
    assert h.program_key("BMT") == "hsct"
    assert h.program_key("Bone marrow transplant") == "hsct"
    assert h.program_key("Kidney transplant") == "kidney"
    assert h.program_key("SOT") == h.SOLID_ORGAN
    assert h.program_key("All") == "" and h.program_key("") == ""
    assert h.program_key("Mars") is None
    assert h.program_transplant("hsct") == "hsct"
    assert h.program_transplant("liver") == "solid_organ"


def test_the_more_specific_row_wins():
    hsct, _ = h.parse_cutoff_table(TABLE, "hsct")
    assert hsct == {"default": 1000, "DQB1": 5000}            # no solid-organ row
    kidney, _ = h.parse_cutoff_table(TABLE, "kidney")
    assert kidney == {"default": 3000, "DQB1": 5000, "A": 1500}
    liver, _ = h.parse_cutoff_table(TABLE, "liver")
    assert liver["A"] == 2000                                 # the solid-organ row
    general, _ = h.parse_cutoff_table(TABLE)
    assert general == {"default": 3000, "DQB1": 5000}         # only the rows for all
    assert h.cutoff_table_programs(TABLE) == ["hsct", h.SOLID_ORGAN, "kidney"]


def test_program_table_feeds_the_cutoffs():
    table, _ = h.parse_cutoff_table(TABLE, "hsct")
    cutoffs = h.MfiCutoffs.from_table(table, 3000, 0.2, "test")
    assert cutoffs.for_spec("A2") == 1000 and cutoffs.for_spec("DQ2") == 5000
    assert cutoffs.positive("B7", 1200)


def test_unknown_program_is_listed_not_dropped():
    _, problems = h.parse_cutoff_table(TABLE + [["Moon", "B", "100"]], "kidney")
    assert any("unknown program 'Moon'" in p for p in problems)


def test_table_without_program_column_is_unchanged():
    rows = [["Locus", "MFI"], ["A", "2000"], ["DQ", "5000"]]
    assert h.parse_cutoff_table(rows, "hsct") == ({"A": 2000, "DQB1": 5000}, [])
    assert h.cutoff_table_programs(rows) == []


def test_every_program_has_a_guide_with_known_references():
    assert set(h.PROGRAM_GUIDES) == set(h.PROGRAMS)
    for guide in h.PROGRAM_GUIDES.values():
        assert guide.vxm and guide.screening and guide.focus
        for _, refs in guide.vxm + guide.screening:
            assert all(k in h.REFERENCES for k in refs)
        assert all(r.pmid and r.doi for r in guide.references)
    assert "ciurea2018" in {r.key for r in h.PROGRAM_GUIDES["hsct"].references}
    assert h.PROGRAM_GUIDES["hsct"].transplant == "hsct"


def test_screening_report_carries_the_program():
    report = h.build_screening_report([], settings=[("Program", "Heart")],
                                      program="heart")
    assert "kobashigawa2018" in {r.key for r in report.references}
    pdf = h.screening_report_to_pdf(report)
    assert pdf.startswith(b"%PDF")
    plain = h.build_screening_report([], settings=[])
    assert not plain.guide
