"""Donor vs recipient match report (typing only). Synthetic typings only."""
import pdfplumber
import io

import hla_vxm as v

DONOR = v.Donor("d", ["A*02:01", "A*24:02", "B*07:02", "B*08:01", "C*07:01",
                      "DRB1*03:01", "DQB1*02:01"])
RECIPIENT = v.Recipient("r", [], ["A*02:01", "A*01:01", "B*07:02", "B*44:02",
                                  "C*07:01", "DRB1*03:01", "DRB1*04:01",
                                  "DQB1*02:01", "DQB1*03:02"])


def test_eplet_both_directions_swaps_parties():
    hvg, gvh = v.eplet_mismatch_both(DONOR, RECIPIENT)
    assert hvg == v.eplet_mismatch(DONOR, RECIPIENT)
    # GvH: the recipient's eplets the donor lacks — the same rule, parties swapped.
    swapped = v.eplet_mismatch(v.Donor("r", RECIPIENT.alleles),
                               v.Recipient("d", [], DONOR.alleles))
    assert gvh == swapped


def test_identical_typings_have_no_eplet_mismatch_either_way():
    same = v.Recipient("r", [], list(DONOR.alleles))
    hvg, gvh = v.eplet_mismatch_both(DONOR, same)
    assert all(r.eplet_mismatches == 0 for r in hvg.loci + gvh.loci)


def test_hsct_report_is_allele_level_and_bidirectional():
    rep = v.build_match_report(DONOR, RECIPIENT, transplant="hsct",
                               genes=v.HSCT_LOCI_10)
    labels = dict(rep.summary)
    assert labels["Allele match grade"] == rep.score.label
    assert "Graft-versus-host mismatches" in labels
    assert rep.eplets_gvh is not None and rep.eplets_hvg is not None
    assert not any(k.startswith("Antigen mismatches") for k in labels)
    assert "HSCT" in rep.title


def test_solid_organ_report_is_one_directional_antigen_level():
    rep = v.build_match_report(DONOR, RECIPIENT, transplant="solid_organ",
                               genes=v.SOT_LOCI)
    labels = dict(rep.summary)
    assert "Antigen mismatches (HvG)" in labels
    assert not any("match grade" in k.lower() or "Graft-versus-host" in k
                   for k in labels)
    assert rep.eplets_gvh is None and rep.eplets_hvg is not None
    assert "Solid organ" in rep.title


def test_eplets_can_be_left_out():
    rep = v.build_match_report(DONOR, RECIPIENT, include_eplets=False)
    assert rep.eplets_hvg is None and rep.eplets_gvh is None
    assert not any("Eplet" in k for k, _ in rep.summary)


def test_pdf_carries_both_directions_comments_and_no_identifier_fields():
    rep = v.build_match_report(DONOR, RECIPIENT, transplant="hsct",
                               relationship="sibling", comments="Synthetic note",
                               settings=[("Software", v.SOFTWARE)])
    pdf = v.match_report_to_pdf(rep)
    assert pdf.startswith(b"%PDF")
    with pdfplumber.open(io.BytesIO(pdf)) as doc:
        text = "\n".join(p.extract_text() or "" for p in doc.pages)
    for expected in ("HLA Match Report", "Eplet MM GvH", "Eplet MM HvG",
                     "Haplotype sharing", "Synthetic note", v.SOFTWARE):
        assert expected in text, expected
    assert "Patient identifiers are not included" in text
    assert "MRN" not in text and "Date of birth" not in text
