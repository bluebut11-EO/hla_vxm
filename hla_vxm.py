"""
hla_vxm.py
==========
Virtual crossmatch (vXM) engine for HLA / immunogenetics.

What it does
------------
Bridges three layers that clinical histocompatibility work depends on:

  1. Molecular HLA typing  (IMGT/HLA allele format, e.g. A*02:01)
        |  serologic equivalence lookup
        v
  2. Serologic antigen equivalents  (UNOS-style, e.g. A2)
        |  compared against the recipient's antibody profile
        v
  3. Virtual crossmatch result  (predicted POSITIVE / NEGATIVE)

The recipient's "unacceptable antigens" (UA) are derived from Luminex
single-antigen-bead (SAB) results by applying an MFI cutoff, and the
crossmatch is broad/split aware (an anti-broad antibody such as B5 covers
its splits B51/B52; an anti-split antibody does not cover sibling splits).

Why it matters
--------------
This is exactly the logic layer that registries and consortia are now
standardizing (NMDP/WMDA donor-selection screening, the HAML antibody
markup standard, HL7-FHIR histocompatibility profiles). It connects
molecular typing from an LIS (SoftHLA / HistoTrac / etc.) to the
serologic UA list a transplant team actually decides on.

IMPORTANT
---------
All data here is SYNTHETIC and de-identified — no PHI. The equivalence
table below is a small illustrative subset. A production system would load
the official UNOS antigen-equivalency tables and the IMGT/HLA WHO
dictionary, and read typing/antibody data from the lab's LIS.

Author: EunSang  |  Portfolio demonstration
"""

from __future__ import annotations

import csv
import io
from dataclasses import dataclass, field


# ---------------------------------------------------------------------------
# 1. Reference data (illustrative subset — replace with official UNOS/IMGT-HLA)
# ---------------------------------------------------------------------------

# Molecular allele  ->  serologic antigen equivalent
SEROLOGIC_EQUIVALENTS: dict[str, str] = {
    # HLA-A
    "A*01:01": "A1",  "A*02:01": "A2",  "A*03:01": "A3",  "A*11:01": "A11",
    "A*23:01": "A23", "A*24:02": "A24", "A*26:01": "A26", "A*29:02": "A29",
    "A*30:01": "A30", "A*32:01": "A32", "A*68:01": "A68",
    # HLA-B
    "B*07:02": "B7",  "B*08:01": "B8",  "B*15:01": "B62", "B*27:05": "B27",
    "B*35:01": "B35", "B*44:02": "B44", "B*51:01": "B51", "B*57:01": "B57",
    # HLA-C
    "C*07:01": "Cw7", "C*07:02": "Cw7",
    # HLA-DR
    "DRB1*01:01": "DR1",  "DRB1*03:01": "DR17", "DRB1*04:01": "DR4",
    "DRB1*07:01": "DR7",  "DRB1*11:01": "DR11", "DRB1*13:01": "DR13",
    "DRB1*15:01": "DR15",
    # HLA-DQ
    "DQB1*02:01": "DQ2", "DQB1*03:01": "DQ7", "DQB1*06:02": "DQ6",
}

# Split antigen  ->  broad antigen (so broad-reactive antibodies catch splits)
SPLIT_TO_BROAD: dict[str, str] = {
    "A23": "A9",  "A24": "A9",
    "A25": "A10", "A26": "A10", "A34": "A10", "A66": "A10",
    "A29": "A19", "A30": "A19", "A31": "A19", "A32": "A19", "A33": "A19",
    "A68": "A28", "A69": "A28",
    "B51": "B5",  "B52": "B5",
    "B44": "B12", "B45": "B12",
    "B62": "B15", "B63": "B15", "B75": "B15", "B76": "B15", "B77": "B15",
    "B57": "B17", "B58": "B17",
    "DR15": "DR2", "DR16": "DR2",
    "DR17": "DR3", "DR18": "DR3",
    "DR11": "DR5", "DR12": "DR5",
    "DR13": "DR6", "DR14": "DR6",
    "DQ7": "DQ3", "DQ8": "DQ3", "DQ9": "DQ3",
    "DQ5": "DQ1", "DQ6": "DQ1",
}

DEFAULT_MFI_CUTOFF = 3000

# Allele -> eplets (HLAMatchmaker-style). ILLUSTRATIVE ONLY: the labels follow
# Eplet Registry naming (residue number + amino-acid letters, e.g. "62GE"), but
# these per-allele assignments are simplified teaching data, NOT the registry.
# A production version would load https://www.epregistry.com.br (or HLA Fusion's
# built-in Matchmaker tables) for the exact, verified eplet repertoire per allele.
EPLETS: dict[str, frozenset[str]] = {
    # HLA-A
    "A*01:01": frozenset({"44KM", "62QE", "76ANT", "163RG", "166DG"}),
    "A*02:01": frozenset({"62GE", "107W", "142MT", "144TKH", "145KHA"}),
    "A*03:01": frozenset({"44KM", "62QE", "76ANT", "161D", "163EW"}),
    "A*11:01": frozenset({"62QE", "76ANT", "151AHV", "161D"}),
    "A*23:01": frozenset({"62EE", "80I", "82LR", "166DG"}),
    "A*24:02": frozenset({"62EE", "80I", "82LR", "166DG"}),
    "A*32:01": frozenset({"62QE", "80I", "82LR", "163RG"}),
    # HLA-B
    "B*07:02": frozenset({"65QIA", "69AA", "80N", "163EW", "177DK"}),
    "B*08:01": frozenset({"9D", "41T", "80N", "163EW", "177DK"}),
    "B*15:01": frozenset({"41T", "80N", "163LW"}),
    "B*35:01": frozenset({"80N", "163LW", "177DK"}),
    "B*44:02": frozenset({"41T", "80T", "82LR", "163RW"}),
    "B*51:01": frozenset({"80I", "82LR", "163LW"}),
    "B*57:01": frozenset({"62GE", "80I", "82LR", "163LW"}),
    # HLA-C
    "C*07:01": frozenset({"77NAV", "80K", "163TE"}),
    "C*07:02": frozenset({"77NAV", "80K", "163TE", "116Y"}),
    # HLA-DRB1
    "DRB1*01:01": frozenset({"4Q", "13FE", "96EV", "98Q"}),
    "DRB1*03:01": frozenset({"13SE", "26Y", "47F", "57V", "74R"}),
    "DRB1*04:01": frozenset({"13HK", "57V", "71K", "96EV"}),
    "DRB1*07:01": frozenset({"4R", "13YQ", "78V", "96EV"}),
    "DRB1*11:01": frozenset({"13SE", "57V", "86G"}),
    "DRB1*13:01": frozenset({"13SE", "47F", "71DE", "86V"}),
    "DRB1*15:01": frozenset({"13FE", "30C", "47F", "71A"}),
    # HLA-DQB1
    "DQB1*02:01": frozenset({"45GE", "52LL", "55LP", "57A"}),
    "DQB1*03:01": frozenset({"45EV", "52PQ", "55PP", "57D"}),
    "DQB1*06:02": frozenset({"45GV", "52PL", "55RP", "57D", "87F", "125G"}),
}

# Per-locus eplet-mismatch cut-offs. ILLUSTRATIVE: taken from one single-centre
# cohort presented at a conference (616 kidney recipients; DQ 0 / 1-8 / >=9,
# most loci between 10 and 15). Real cut-offs must be validated locally.
EPLET_HIGH_RISK_THRESHOLD: dict[str, int] = {
    "A": 15, "B": 15, "C": 15, "DR": 10, "DQ": 9,
}

# Allele-name prefix -> reporting locus. Class II genes are reported by family.
_GENE_TO_LOCUS: dict[str, str] = {
    "A": "A", "B": "B", "C": "C",
    "DRB1": "DR", "DQB1": "DQ", "DQA1": "DQ",
}
_CLASS_I_LOCI = {"A", "B", "C"}
LOCUS_ORDER = ["A", "B", "C", "DR", "DQ"]


# ---------------------------------------------------------------------------
# 2. Data model
# ---------------------------------------------------------------------------

@dataclass
class AntibodyResult:
    """One Luminex single-antigen-bead specificity and its MFI."""
    specificity: str          # serologic, e.g. "B7" or broad "B5"
    mfi: int


@dataclass
class Recipient:
    record_id: str
    antibodies: list[AntibodyResult] = field(default_factory=list)
    alleles: list[str] = field(default_factory=list)   # recipient's own typing (for eplet MM)


@dataclass
class Donor:
    record_id: str
    alleles: list[str] = field(default_factory=list)   # molecular typing


@dataclass
class CrossmatchHit:
    donor_antigen: str
    matched_specificity: str
    mfi: int
    match_level: str          # "direct" or "broad/split"


@dataclass
class LocusEpletResult:
    locus: str                     # "A", "B", "C", "DR", "DQ"
    antigen_mismatches: int        # classic count: donor antigens the recipient lacks
    mismatched_eplets: list[str]   # donor eplets absent from ALL recipient same-class alleles
    risk: str                      # "low" | "intermediate" | "high" | "indeterminate"

    @property
    def eplet_mismatches(self) -> int:
        return len(self.mismatched_eplets)


@dataclass
class EpletMismatchResult:
    donor_id: str
    recipient_id: str
    loci: list[LocusEpletResult]
    unmapped_alleles: list[str]    # donor or recipient alleles with no eplet data


@dataclass
class CrossmatchResult:
    donor_id: str
    recipient_id: str
    result: str               # "POSITIVE" or "NEGATIVE"
    hits: list[CrossmatchHit]
    donor_antigens: list[str]
    unmapped_alleles: list[str]


# ---------------------------------------------------------------------------
# 3. Core logic
# ---------------------------------------------------------------------------

def normalize_allele(allele: str) -> str:
    """Strip an optional 'HLA-' prefix and whitespace; uppercase (a*02:01 -> A*02:01)."""
    a = allele.strip().upper()
    if a.startswith("HLA-"):
        a = a[4:]
    return a


# Every serologic name the tables know, keyed case-insensitively ("cw7" -> "Cw7").
_KNOWN_ANTIGENS: dict[str, str] = {
    name.upper(): name
    for name in (set(SEROLOGIC_EQUIVALENTS.values())
                 | set(SPLIT_TO_BROAD) | set(SPLIT_TO_BROAD.values()))
}


def normalize_specificity(spec: str) -> str:
    """Canonical serologic name for an antibody specificity (b7 -> B7, cw7 -> Cw7).

    Names not in the reference tables are returned uppercased.
    """
    s = spec.strip()
    return _KNOWN_ANTIGENS.get(s.upper(), s.upper())


def alleles_to_antigens(alleles: list[str]) -> tuple[list[str], list[str]]:
    """Convert molecular alleles to serologic antigens.

    Returns (antigens, unmapped_alleles). Unmapped alleles are surfaced
    rather than dropped — in a vXM an unconvertible donor type is an
    *indeterminate*, not a silent pass.
    """
    antigens: list[str] = []
    unmapped: list[str] = []
    for raw in alleles:
        allele = normalize_allele(raw)
        antigen = SEROLOGIC_EQUIVALENTS.get(allele)
        if antigen is None:
            unmapped.append(allele)
        elif antigen not in antigens:
            antigens.append(antigen)
    return antigens, unmapped


def unacceptable_antigens(recipient: Recipient,
                          mfi_cutoff: int = DEFAULT_MFI_CUTOFF) -> dict[str, int]:
    """Antigens with antibody MFI at or above the cutoff -> {antigen: mfi}."""
    ua: dict[str, int] = {}
    for ab in recipient.antibodies:
        if ab.mfi >= mfi_cutoff:
            # keep the strongest MFI if a specificity appears more than once
            ua[ab.specificity] = max(ua.get(ab.specificity, 0), ab.mfi)
    return ua


def virtual_crossmatch(donor: Donor,
                       recipient: Recipient,
                       mfi_cutoff: int = DEFAULT_MFI_CUTOFF) -> CrossmatchResult:
    """Predict the crossmatch by comparing donor antigens to recipient UA.

    A donor antigen is incompatible if:
      * it is directly in the recipient's UA list, OR
      * its broad parent is in the UA list (broad-reactive antibody).
    A split-specific antibody does NOT flag a sibling split.
    """
    donor_antigens, unmapped = alleles_to_antigens(donor.alleles)
    ua = unacceptable_antigens(recipient, mfi_cutoff)

    hits: list[CrossmatchHit] = []
    for antigen in donor_antigens:
        if antigen in ua:
            hits.append(CrossmatchHit(antigen, antigen, ua[antigen], "direct"))
            continue
        broad = SPLIT_TO_BROAD.get(antigen)
        if broad and broad in ua:
            hits.append(CrossmatchHit(antigen, broad, ua[broad], "broad/split"))

    result = "POSITIVE" if hits else "NEGATIVE"
    return CrossmatchResult(
        donor_id=donor.record_id,
        recipient_id=recipient.record_id,
        result=result,
        hits=hits,
        donor_antigens=donor_antigens,
        unmapped_alleles=unmapped,
    )


# ---------------------------------------------------------------------------
# 3b. Eplet mismatch (HLAMatchmaker principle)
# ---------------------------------------------------------------------------
#
# Antibodies bind small surface patches (eplets), not whole antigens. A donor
# eplet is only "foreign" if the recipient carries it on NONE of their own
# alleles of the same HLA class (intra- AND inter-locus comparison). So a donor
# can be an antigen mismatch yet an eplet match, and vice versa.

def allele_locus(allele: str) -> str | None:
    """Reporting locus for an allele (A*02:01 -> "A", DRB1*03:01 -> "DR")."""
    gene = normalize_allele(allele).split("*", 1)[0]
    return _GENE_TO_LOCUS.get(gene)


def _hla_class(locus: str) -> str:
    return "I" if locus in _CLASS_I_LOCI else "II"


def eplet_risk(locus: str, n_mismatches: int) -> str:
    """Risk tier from an eplet-mismatch count: 0 = low, >= cut-off = high."""
    if n_mismatches == 0:
        return "low"
    threshold = EPLET_HIGH_RISK_THRESHOLD.get(locus)
    if threshold is not None and n_mismatches >= threshold:
        return "high"
    return "intermediate"


def eplet_mismatch(donor: Donor, recipient: Recipient) -> EpletMismatchResult:
    """Per-locus antigen vs eplet mismatch, HLAMatchmaker style.

    Unmapped alleles never silently pass: if the recipient has an unmapped
    allele of a class, that class's "self" eplet set is incomplete (we might
    overcount); if the donor has one at a locus, we might undercount. Either
    way the affected loci are reported as "indeterminate".
    """
    donor_alleles = [normalize_allele(a) for a in donor.alleles]
    recip_alleles = [normalize_allele(a) for a in recipient.alleles]
    unmapped = [a for a in dict.fromkeys(donor_alleles + recip_alleles)
                if a not in EPLETS]

    # Recipient "self" eplets, pooled per HLA class.
    self_eplets: dict[str, set[str]] = {"I": set(), "II": set()}
    recip_unmapped_class: set[str] = set()
    recip_antigens: set[str] = set()
    for a in recip_alleles:
        locus = allele_locus(a)
        if locus is None:
            continue
        if a in EPLETS:
            self_eplets[_hla_class(locus)] |= EPLETS[a]
        else:
            recip_unmapped_class.add(_hla_class(locus))
        if a in SEROLOGIC_EQUIVALENTS:
            recip_antigens.add(SEROLOGIC_EQUIVALENTS[a])

    # Group donor alleles by locus (dict.fromkeys dedupes homozygous typings).
    by_locus: dict[str, list[str]] = {}
    for a in dict.fromkeys(donor_alleles):
        locus = allele_locus(a)
        if locus is not None:
            by_locus.setdefault(locus, []).append(a)

    loci: list[LocusEpletResult] = []
    for locus in sorted(by_locus, key=lambda l: LOCUS_ORDER.index(l)):
        alleles = by_locus[locus]
        cls = _hla_class(locus)

        donor_antigens = {SEROLOGIC_EQUIVALENTS[a] for a in alleles
                          if a in SEROLOGIC_EQUIVALENTS}
        antigen_mm = len(donor_antigens - recip_antigens)

        donor_eplets: set[str] = set()
        for a in alleles:
            donor_eplets |= EPLETS.get(a, frozenset())
        mismatched = sorted(donor_eplets - self_eplets[cls])

        incomplete = (cls in recip_unmapped_class
                      or any(a not in EPLETS for a in alleles))
        risk = "indeterminate" if incomplete else eplet_risk(locus, len(mismatched))
        loci.append(LocusEpletResult(locus, antigen_mm, mismatched, risk))

    return EpletMismatchResult(donor.record_id, recipient.record_id, loci, unmapped)


# ---------------------------------------------------------------------------
# 4. I/O helpers (show real-world data ingestion)
# ---------------------------------------------------------------------------

def load_antibodies_from_csv(text: str) -> list[AntibodyResult]:
    """Parse a Luminex SAB export (columns: specificity, mfi)."""
    reader = csv.DictReader(io.StringIO(text))
    results = []
    for row in reader:
        results.append(AntibodyResult(normalize_specificity(row["specificity"]),
                                      int(row["mfi"])))
    return results


def format_report(res: CrossmatchResult, mfi_cutoff: int) -> str:
    line = "=" * 60
    out = [line,
           f" VIRTUAL CROSSMATCH   donor {res.donor_id}  x  recipient {res.recipient_id}",
           line,
           f" Donor serologic type : {', '.join(res.donor_antigens)}",
           f" MFI cutoff for UA    : {mfi_cutoff}",
           f" RESULT               : {res.result}"]
    if res.hits:
        out.append(" Donor-specific antibodies (DSA) detected:")
        for h in res.hits:
            out.append(f"   - donor {h.donor_antigen:<4} vs anti-{h.matched_specificity:<4}"
                       f"  MFI {h.mfi:>6}  [{h.match_level}]")
    else:
        out.append(" No donor-specific antibodies above cutoff.")
    if res.unmapped_alleles:
        out.append(f" ! Unmapped alleles (indeterminate): {', '.join(res.unmapped_alleles)}")
    out.append(line)
    return "\n".join(out)


def format_eplet_report(res: EpletMismatchResult) -> str:
    """Side-by-side antigen vs eplet mismatch table (as in a lab's vXM report)."""
    line = "=" * 60
    out = [line,
           f" EPLET MISMATCH   donor {res.donor_id}  x  recipient {res.recipient_id}",
           line,
           f" {'Locus':<6}{'Ag MM':>6}{'Eplet MM':>10}  {'Risk':<14}Mismatched eplets",
           " " + "-" * 58]
    for r in res.loci:
        eplets = ", ".join(r.mismatched_eplets) or "-"
        out.append(f" {r.locus:<6}{r.antigen_mismatches:>6}{r.eplet_mismatches:>10}"
                   f"  {r.risk:<14}{eplets}")
    if res.unmapped_alleles:
        out.append(f" ! No eplet data (indeterminate): {', '.join(res.unmapped_alleles)}")
    out.append(" Eplet tables and cut-offs are ILLUSTRATIVE, not the Eplet Registry.")
    out.append(line)
    return "\n".join(out)


# ---------------------------------------------------------------------------
# 5. Synthetic demonstration
# ---------------------------------------------------------------------------

def _demo() -> None:
    # --- synthetic recipient antibody profile (as if exported from Luminex) ---
    sab_csv = (
        "specificity,mfi\n"
        "B7,11200\n"     # strong
        "B5,9300\n"      # broad-reactive
        "DR7,6100\n"
        "A24,4200\n"
        "DQ2,3800\n"
        "B8,1500\n"      # below cutoff -> NOT unacceptable
    )
    recipient = Recipient("RCP-0007", load_antibodies_from_csv(sab_csv))

    donors = [
        # 1) fully compatible
        Donor("DNR-A", ["A*01:01", "A*03:01", "B*44:02", "B*35:01",
                        "C*07:01", "DRB1*04:01", "DRB1*13:01", "DQB1*06:02"]),
        # 2) incompatible by direct match (B7, A24, DQ2); note donor B8 is OK
        #    because the anti-B8 bead was below the MFI cutoff
        Donor("DNR-B", ["A*02:01", "A*24:02", "B*07:02", "B*08:01",
                        "DRB1*03:01", "DQB1*02:01"]),
        # 3) incompatible via broad/split: donor B51 caught by anti-B5 (broad)
        Donor("DNR-C", ["A*11:01", "A*32:01", "B*51:01", "B*15:01",
                        "DRB1*07:01", "DQB1*03:01"]),
    ]

    ua = unacceptable_antigens(recipient)
    print(f"Recipient {recipient.record_id} unacceptable antigens "
          f"(MFI >= {DEFAULT_MFI_CUTOFF}): {', '.join(sorted(ua))}\n")

    for donor in donors:
        res = virtual_crossmatch(donor, recipient)
        print(format_report(res, DEFAULT_MFI_CUTOFF))
        print()

    # --- eplet (HLAMatchmaker-style) demo ------------------------------------
    # "Which of my two living donors is better?" Counting antigens says the
    # 1-mismatch donor; counting eplets shows that mismatch is invisible to the
    # recipient's immune system (A23 and A24 share their surface eplets here).
    print("Antigen vs eplet mismatch: choosing between candidate donors\n")
    patient = Recipient("RCP-0012", alleles=[
        "A*01:01", "A*23:01", "B*07:02", "B*44:02",
        "DRB1*01:01", "DRB1*15:01", "DQB1*06:02"])
    for donor in [
        Donor("DNR-X (1 Ag MM)", ["A*01:01", "A*24:02", "B*07:02", "B*44:02",
                                  "DRB1*01:01", "DRB1*15:01", "DQB1*06:02"]),
        Donor("DNR-Y (2 Ag MM)", ["A*03:01", "A*11:01", "B*07:02", "B*44:02",
                                  "DRB1*01:01", "DRB1*15:01", "DQB1*06:02"]),
        Donor("DNR-Z (DQ MM)",   ["A*01:01", "A*23:01", "B*07:02", "B*44:02",
                                  "DRB1*01:01", "DRB1*03:01", "DQB1*02:01"]),
    ]:
        print(format_eplet_report(eplet_mismatch(donor, patient)))
        print()


if __name__ == "__main__":
    _demo()
