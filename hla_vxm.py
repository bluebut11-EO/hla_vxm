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
table below is a small illustrative subset. use_imgt_serology() swaps it for
the current IPD-IMGT/HLA WMDA release via the companion project
hla-serologic-converter (section 1b). A production system would also apply
the official UNOS antigen-equivalency tables and read typing/antibody data
from the lab's LIS.

Author: EunSang  |  Portfolio demonstration
"""

from __future__ import annotations

import csv
import io
import os
import re
from contextlib import closing
from contextvars import ContextVar
from dataclasses import dataclass, field

__version__ = "1.0.0"
"""Printed on every report, so a result can be traced to the code that made it."""
SOFTWARE = f"Open HLA vXM {__version__}"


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
    "B38": "B16", "B39": "B16",
    "B60": "B40", "B61": "B40",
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
    "DPB1": "DP", "DPA1": "DP",
}
_CLASS_I_LOCI = {"A", "B", "C"}
LOCUS_ORDER = ["A", "B", "C", "DR", "DQ"]


# ---------------------------------------------------------------------------
# 1b. Serology source: built-in table, or live IPD-IMGT/HLA via hla-sero
# ---------------------------------------------------------------------------
#
# Every allele -> antigen lookup in this module goes through
# allele_to_serology(), so the source can be swapped in one place.
#
#   built-in   SEROLOGIC_EQUIVALENTS / SPLIT_TO_BROAD above. Small, offline,
#              always available. The default, so importing this module never
#              touches the network or the disk.
#   IMGT/HLA   the companion project hla-serologic-converter (`hla_sero`),
#              which reads the WMDA files of an installed IPD-IMGT/HLA release
#              (rel_dna_ser / rel_ser_ser). Covers every allele, 1-4 fields,
#              G/P groups. Switch on with use_imgt_serology().
#
# hla-sero reports a status per allele; the vXM reads it conservatively:
#   mapped     -> antigen used
#   assumed    -> antigen used, but listed as a note (WMDA only inferred it)
#   null       -> not expressed: no antigen, listed as a note
#   ambiguous / not-found / unsupported / no-equivalent / unparseable
#              -> no antigen, the allele is INDETERMINATE (never a silent pass)
# DQA1, DPA1 and DPB1 have no classical serologic antigens, so they stay
# indeterminate with either source.

# Genes whose serologic labels hla-sero prints only for readability.
_NO_CLASSICAL_SEROLOGY = {"DQA1", "DPA1", "DPB1"}


@dataclass(frozen=True)
class SerologyCall:
    """One allele's serologic reading, from whichever source is active."""
    allele: str
    antigen: str | None            # None -> no antigen (see status)
    broad: str | None = None       # broad parent when the antigen is a split
    status: str = "mapped"         # "mapped" | "assumed" | "null" | "ambiguous" |
                                   # "not-found" | "no-equivalent" | "unmapped"
    note: str = ""
    candidates: tuple[str, ...] = ()   # antigens an ambiguous name could be
    resolved_as: str = ""          # "G group (161 alleles)", "exact allele", ...


class SerologyUnavailable(RuntimeError):
    """hla-sero is not installed, or no IPD-IMGT/HLA release is on disk."""


class BuiltinSerology:
    """The illustrative tables at the top of this module."""
    name = "built-in illustrative table"

    def call(self, allele: str) -> SerologyCall:
        antigen = SEROLOGIC_EQUIVALENTS.get(allele)
        resolved = "exact allele"
        if antigen is None and "*" in allele:
            # The table is 2-field; a G group is named after its first allele.
            short = two_field(allele.rstrip("G"))
            antigen = SEROLOGIC_EQUIVALENTS.get(short)
            resolved = f"read as {short}"
        if antigen is None:
            return SerologyCall(allele, None, status="not-found",
                                note="not in the built-in table")
        return SerologyCall(allele, antigen, SPLIT_TO_BROAD.get(antigen),
                            resolved_as=resolved)

    def broad(self, prefix: str, number: str) -> str | None:
        return SPLIT_TO_BROAD.get(prefix + number)


class ImgtSerology:
    """IPD-IMGT/HLA WMDA data, through hla_sero.engine.convert()."""

    def __init__(self, db) -> None:
        from hla_sero import engine          # optional dependency, imported lazily
        self._convert = engine.convert
        self._db = db
        self._cache: dict[str, SerologyCall] = {}
        self.version = db.version
        self.name = f"IPD-IMGT/HLA {db.version} (hla-sero)"

    def call(self, allele: str) -> SerologyCall:
        if allele not in self._cache:
            self._cache[allele] = self._read(allele)
        return self._cache[allele]

    def _read(self, allele: str) -> SerologyCall:
        gene = allele.split("*", 1)[0]
        if gene in _NO_CLASSICAL_SEROLOGY:
            return SerologyCall(allele, None, status="unmapped",
                                note=f"{gene} has no classical serologic antigen")
        r = self._convert(self._db, allele)
        if r.status in ("mapped", "assumed"):
            broad = r.broad if r.broad and r.broad != r.equivalent else None
            note = "WMDA 'assumed' serology" if r.status == "assumed" else ""
            return SerologyCall(allele, r.equivalent, broad, r.status, note,
                                resolved_as=r.resolved_as)
        if r.status == "null":
            return SerologyCall(allele, None, status="null",
                                note="null allele, not expressed",
                                resolved_as=r.resolved_as)
        candidates = tuple(r.equivalent.split("/")) if r.status == "ambiguous" else ()
        return SerologyCall(allele, None, status=r.status or "unmapped",
                            note=r.note, candidates=candidates,
                            resolved_as=r.resolved_as)

    def broad(self, prefix: str, number: str) -> str | None:
        parent = self._db.split_broad.get((prefix, number))
        return prefix + parent if parent else None


# The active source is held PER CONTEXT, not in a module global: Streamlit
# runs every browser session as a thread of one process, so a global would
# let one user's uploaded WMDA files (or NMDP table) decide another user's
# crossmatch. A new thread starts on the built-in table; each app run sets
# its own source before computing anything.
_SEROLOGY: ContextVar[BuiltinSerology | ImgtSerology] = ContextVar(
    "hla_vxm_serology", default=BuiltinSerology())
_imgt_loaded: dict[str, ImgtSerology] = {}      # folder or release -> backend


def serology_source() -> str:
    """Human-readable name of the active serology source."""
    return _SEROLOGY.get().name


def use_builtin_serology() -> str:
    """Switch back to the built-in illustrative table."""
    _SEROLOGY.set(BuiltinSerology())
    return _SEROLOGY.get().name


def use_imgt_serology(release: str | None = None, *,
                      folder: str | None = None,
                      update: bool = False) -> str:
    """Switch to IPD-IMGT/HLA serology from hla-serologic-converter.

    release  a specific installed release (e.g. "3.66.0"); default = current.
    folder   a folder holding the four WMDA files (tests, offline copies).
    update   let hla-sero check GitHub for a newer release first. Off by
             default: a crossmatch should not depend on the network.

    Raises SerologyUnavailable with a fix-it message when hla-sero is missing
    or no release is installed. The loaded release is cached, so calling this
    again (e.g. on every Streamlit rerun) is cheap.
    """
    try:
        from hla_sero import imgt, wmda
    except ImportError as exc:
        raise SerologyUnavailable(
            "hla-serologic-converter is not installed "
            "(pip install -r requirements.txt)") from exc

    key = f"folder:{folder}" if folder else f"release:{release}"
    if update or key not in _imgt_loaded:
        try:
            db = (wmda.load(folder) if folder else
                  imgt.load_database(release, update=update, log=lambda *_: None))
        except (imgt.UpdateError, OSError) as exc:
            raise SerologyUnavailable(
                f"no IPD-IMGT/HLA release available ({exc}). "
                "Run: hla-sero update") from exc
        _imgt_loaded[key] = ImgtSerology(db)
    _SEROLOGY.set(_imgt_loaded[key])
    return _SEROLOGY.get().name


# The four IPD-IMGT/HLA WMDA files hla-sero reads (hla_sero.wmda.FILES).
WMDA_FILES = ("rel_dna_ser.txt", "rel_ser_ser.txt", "hla_nom_g.txt", "hla_nom_p.txt")


def wmda_files_from_uploads(uploads: list[tuple[str, bytes]]) -> dict[str, bytes]:
    """Uploaded files (loose, or inside a .zip) -> {WMDA file name: bytes}.

    Matching is by base name, so a zip of the whole release folder works.
    Anything that is not one of WMDA_FILES is ignored.
    """
    import zipfile
    found: dict[str, bytes] = {}
    for name, data in uploads:
        if name.lower().endswith(".zip"):
            with zipfile.ZipFile(io.BytesIO(data)) as archive:
                for member in archive.namelist():
                    base = member.rsplit("/", 1)[-1]
                    if base in WMDA_FILES:
                        found[base] = archive.read(member)
        elif name.rsplit("/", 1)[-1] in WMDA_FILES:
            found[name.rsplit("/", 1)[-1]] = data
    return found


def use_imgt_files(files: dict[str, bytes]) -> str:
    """Switch to IPD-IMGT/HLA serology read from UPLOADED WMDA files.

    For a lab that keeps its own validated release (or works offline, as a
    desktop install will). These are public reference files, not patient
    data: they are written to a temporary folder only because hla-sero reads
    from a folder, and the folder is deleted as soon as they are loaded.
    The same content is loaded once (cached by its hash).
    """
    import hashlib
    import tempfile
    missing = [name for name in WMDA_FILES if name not in files]
    if missing:
        raise SerologyUnavailable("missing WMDA file(s): " + ", ".join(missing))
    try:
        from hla_sero import wmda
    except ImportError as exc:
        raise SerologyUnavailable(
            "hla-serologic-converter is not installed "
            "(pip install -r requirements.txt)") from exc

    digest = hashlib.sha256()
    for name in WMDA_FILES:
        digest.update(files[name])
    key = "upload:" + digest.hexdigest()
    if key not in _imgt_loaded:
        with tempfile.TemporaryDirectory(prefix="hla_vxm_wmda_") as folder:
            for name in WMDA_FILES:
                with open(f"{folder}/{name}", "wb") as fh:
                    fh.write(files[name])
            try:
                db = wmda.load(folder)
            except (OSError, ValueError, IndexError) as exc:
                raise SerologyUnavailable(
                    f"could not read the uploaded WMDA files ({exc})") from exc
        backend = ImgtSerology(db)
        backend.name = f"IPD-IMGT/HLA {db.version} (uploaded WMDA files)"
        _imgt_loaded[key] = backend
    _SEROLOGY.set(_imgt_loaded[key])
    return _SEROLOGY.get().name


# A typing entry that is already serologic, as UNet reports class I/II
# ("A11", "Cw12", "DR52", "DQ2"). Prefix -> the label both sources use.
_SEROLOGY_ENTRY_RE = re.compile(r"^(?:HLA-)?(CW|C|DR|DQ|DP|A|B)(\d{1,4})$", re.IGNORECASE)
_SEROLOGY_PREFIXES = {"A": "A", "B": "B", "C": "Cw", "CW": "Cw",
                      "DR": "DR", "DQ": "DQ", "DP": "DP"}


def serologic_entry(entry: str) -> str | None:
    """Canonical antigen if `entry` is a serologic typing (c12 -> Cw12), else None."""
    m = _SEROLOGY_ENTRY_RE.match(entry.strip())
    if not m:
        return None
    number = m.group(2)
    if len(number) <= 2:
        number = str(int(number))          # "02" -> "2"; associated "0203" kept
    return _SEROLOGY_PREFIXES[m.group(1).upper()] + number


def allele_to_serology(allele: str) -> SerologyCall:
    """Serologic reading of one typing entry from the active source.

    A molecular allele is converted. An entry that is already serologic (a
    UNet donor reports "B38") is passed through, with its broad looked up in
    the same source so broad-reactive antibodies still catch it.
    """
    antigen = serologic_entry(allele)
    if antigen is not None:
        prefix = _SEROLOGY_PREFIXES[_SEROLOGY_ENTRY_RE.match(allele.strip()).group(1).upper()]
        return SerologyCall(antigen, antigen,
                            _SEROLOGY.get().broad(prefix, antigen[len(prefix):]))
    name = normalize_allele(allele)
    if is_mac(name):
        return _mac_serology(name)
    return _SEROLOGY.get().call(name)


# ---------------------------------------------------------------------------
# 1b. NMDP allele codes (MAC) and G / P groups
# ---------------------------------------------------------------------------
# An NMDP multiple allele code stands for a list of alleles: "A*02:AB" is
# A*02:01 or A*02:02. NMDP publishes the code table (numer.v3.txt, zipped)
# and ADDS codes continuously; a code's meaning never changes once issued,
# so an older table is never wrong, only incomplete (a new code reads as
# unknown). The table is a public reference file, loaded explicitly: by
# download_mac_table() (network) or from an uploaded copy.

NMDP_MAC_URL = "https://hml.nmdp.org/mac/files/numer.v3.zip"
MAC_RE = re.compile(r"^(?:HLA-)?([A-Z]+\d?)\*(\d{2,3}):([A-Z]{2,5})$", re.IGNORECASE)
_MAC_LINE_RE = re.compile(r"^\*?\s*([A-Z]{2,5})\s+([0-9:/A-Z]*\d[0-9:/A-Z]*)\s*$")


@dataclass
class MacTable:
    """The NMDP code table: code -> its subtypes as written ("01/02").

    The real table lists every code NMDP ever issued and does not fit in a
    hosted app's memory as Python objects (it crashed Streamlit Cloud). So a
    downloaded or uploaded table is streamed into a small SQLite index on
    disk (`path`) and each code is looked up when it is needed. `codes` (in
    memory) is only for small tables built from text, e.g. in tests. The
    index holds public reference data, never patient data.
    """
    codes: dict[str, str] = field(default_factory=dict)
    updated: str = ""              # the file's "LAST UPDATED" line, if any
    source: str = ""
    path: str | None = None        # SQLite index; None = use `codes`
    count: int = 0                 # number of codes in the index

    def subtypes(self, code: str) -> tuple[str, ...] | None:
        """'AB' -> ('01', '02'); None if the code is not in the table."""
        code = code.upper()
        if self.path:
            import sqlite3
            with closing(sqlite3.connect(f"file:{self.path}?mode=ro", uri=True)) as db:
                row = db.execute("SELECT subtypes FROM mac WHERE code = ?",
                                 (code,)).fetchone()
            raw = row[0] if row else None
        else:
            raw = self.codes.get(code)
        return None if raw is None else tuple(s for s in raw.split("/") if s)

    @property
    def size(self) -> int:
        return self.count if self.path else len(self.codes)

    @property
    def label(self) -> str:
        when = f", updated {self.updated}" if self.updated else ""
        return f"NMDP codes: {self.size:,}{when} ({self.source})"


def _mac_rows(lines, found: dict):
    """Yield (code, subtypes) from numer.v3 lines; the update date goes in `found`."""
    for raw in lines:
        line = raw.strip()
        if line.upper().startswith("LAST UPDATED"):
            found["updated"] = line.split(":", 1)[-1].strip()
            continue
        match = _MAC_LINE_RE.match(line.replace("\t", " "))
        if match:
            yield match.group(1).upper(), match.group(2)


def parse_mac_table(text: str, source: str = "file") -> MacTable:
    """A small numer.v3 text -> an in-memory MacTable (tests, examples).

    For the real NMDP file use mac_table_from_upload / download_mac_table,
    which build an on-disk index instead.
    """
    found: dict = {}
    codes = dict(_mac_rows(io.StringIO(text), found))
    return MacTable(codes=codes, updated=found.get("updated", ""), source=source)


def _mac_index_dir() -> str:
    """Folder for NMDP indexes; indexes older than two days are removed."""
    import tempfile
    import time
    folder = os.path.join(tempfile.gettempdir(), "hla_vxm_nmdp")
    os.makedirs(folder, exist_ok=True)
    for name in os.listdir(folder):
        item = os.path.join(folder, name)
        try:
            if time.time() - os.path.getmtime(item) > 2 * 86400:
                os.remove(item)
        except OSError:
            pass
    return folder


def build_mac_index(lines, source: str, folder: str | None = None) -> MacTable:
    """Stream numer.v3 lines into a SQLite index; memory stays small."""
    import sqlite3
    import uuid
    path = os.path.join(folder or _mac_index_dir(), f"mac-{uuid.uuid4().hex}.sqlite")
    found: dict = {}
    with closing(sqlite3.connect(path)) as db:
        db.execute("PRAGMA journal_mode = OFF")
        db.execute("PRAGMA synchronous = OFF")
        db.execute("CREATE TABLE mac (code TEXT PRIMARY KEY, subtypes TEXT) WITHOUT ROWID")
        db.executemany("INSERT OR REPLACE INTO mac VALUES (?, ?)", _mac_rows(lines, found))
        count = db.execute("SELECT COUNT(*) FROM mac").fetchone()[0]
        db.commit()
    return MacTable(updated=found.get("updated", ""), source=source, path=path, count=count)


def _mac_lines_from_file(fileobj, name: str):
    """Text lines of numer.v3, from the .txt or from the zip NMDP distributes."""
    import zipfile
    if name.lower().endswith(".zip"):
        archive = zipfile.ZipFile(fileobj)
        member = next((m for m in archive.namelist() if m.lower().endswith(".txt")), None)
        if member is None:
            raise ValueError("no .txt file in the zip")
        fileobj = archive.open(member)
    return io.TextIOWrapper(fileobj, encoding="utf-8", errors="replace")


def mac_table_from_upload(name: str, data: bytes, source: str = "uploaded",
                          folder: str | None = None) -> MacTable:
    """An uploaded numer.v3.txt, or the zip NMDP distributes -> indexed table."""
    with _mac_lines_from_file(io.BytesIO(data), name) as lines:
        return build_mac_index(lines, source, folder)


def download_mac_table(url: str = NMDP_MAC_URL, timeout: float = 30,
                       folder: str | None = None) -> MacTable:
    """Fetch the current NMDP code table. Network: call it explicitly.

    The zip is streamed to a temporary file (never held in memory whole),
    indexed, and deleted.
    """
    import shutil
    import tempfile
    from urllib.request import urlopen
    with tempfile.TemporaryFile() as spool:
        with urlopen(url, timeout=timeout) as response:  # noqa: S310 — fixed https URL
            shutil.copyfileobj(response, spool, 1 << 20)
        spool.seek(0)
        with _mac_lines_from_file(spool, url.rsplit("/", 1)[-1]) as lines:
            return build_mac_index(lines, "NMDP download", folder)


def is_mac(entry: str) -> bool:
    """An NMDP code ("A*02:AB"). "XX" (the whole family) is read by hla-sero."""
    match = MAC_RE.match(entry.strip())
    return bool(match) and match.group(3).upper() != "XX"


def expand_mac(entry: str, table: MacTable) -> list[str] | None:
    """'A*02:AB' -> ['A*02:01', 'A*02:02']; None if the code is unknown.

    A subtype with its own first field ('01:01/02:01') replaces the family
    written before the code; a bare subtype ('01') keeps it.
    """
    match = MAC_RE.match(entry.strip())
    if not match:
        return None
    gene, family, code = match.group(1).upper(), match.group(2), match.group(3).upper()
    subtypes = table.subtypes(code)
    if subtypes is None:
        return None
    return [f"{gene}*{s}" if ":" in s else f"{gene}*{family}:{s}" for s in subtypes]


_MAC_TABLE: ContextVar[MacTable | None] = ContextVar("hla_vxm_mac_table",
                                                    default=None)  # per context, see _SEROLOGY


def use_mac_table(table: MacTable | None) -> None:
    """Make NMDP codes readable everywhere (serology, trace, crossmatch)."""
    _MAC_TABLE.set(table if table and table.size else None)


def mac_table() -> MacTable | None:
    return _MAC_TABLE.get()


@dataclass
class TypingGroups:
    """One typing entry read at allele, G and P level."""
    entry: str
    kind: str                      # "NMDP code", "G group", "P group", "allele", ...
    alleles: list[str] = field(default_factory=list)   # what the entry stands for
    g_groups: list[str] = field(default_factory=list)
    p_groups: list[str] = field(default_factory=list)
    serology: list[str] = field(default_factory=list)
    note: str = ""

    @property
    def ambiguous(self) -> bool:
        """More than one protein (P group) or antigen is possible.

        A 2-field allele spans several G groups by definition (they differ
        outside the protein), which is resolution, not ambiguity.
        """
        return len(self.p_groups) > 1 or len(self.serology) > 1

    @property
    def g_code(self) -> str | None:
        """The single G group the entry fits, if there is exactly one."""
        return self.g_groups[0] if len(self.g_groups) == 1 else None

    @property
    def p_code(self) -> str | None:
        return self.p_groups[0] if len(self.p_groups) == 1 else None


def _group_index(db) -> dict[str, dict[tuple[str, str], str]]:
    """(locus, full allele name) -> G group name / P group name."""
    index = getattr(db, "_hla_vxm_group_index", None)
    if index is None:
        index = {"G": {}, "P": {}}
        for kind, groups in (("G", db.g_groups), ("P", db.p_groups)):
            for (locus, group), members in groups.items():
                for member in members:
                    index[kind][(locus, member)] = group
        db._hla_vxm_group_index = index
    return index


def allele_groups(allele: str) -> tuple[list[str], list[str]] | None:
    """G and P groups an allele (any resolution) falls in; None without IMGT data.

    Every IMGT allele under the written name counts, so a 2-field allele may
    span several G groups (the ambiguity typing at 2 fields leaves open). An
    allele in no G group is its own G-level name (3 fields); a null allele
    has no P group (it is not expressed).
    """
    db = getattr(_SEROLOGY.get(), "_db", None)
    if db is None:
        return None
    name = normalize_allele(allele)
    if "*" not in name:
        return [], []
    locus, body = name.split("*", 1)
    index = _group_index(db)
    suffix = body[-1] if body[-1] in "GP" else ""
    if suffix:
        group_members = (db.g_groups if suffix == "G" else db.p_groups).get((locus, body), [])
        records = [db.alleles[(locus, m)] for m in group_members if (locus, m) in db.alleles]
    else:
        records = db.by_prefix.get((locus, body.rstrip("NLSQCA")), [])
        if (locus, body) in db.alleles:
            records = [db.alleles[(locus, body)]]
    g_groups: dict[str, None] = {}
    p_groups: dict[str, None] = {}
    for record in records:
        g = index["G"].get((locus, record.name))
        g_groups[f"{locus}*{g}" if g else f"{locus}*{':'.join(record.fields[:3])}"] = None
        p = index["P"].get((locus, record.name))
        if p:
            p_groups[f"{locus}*{p}"] = None
        elif not record.name.endswith("N"):
            p_groups[f"{locus}*{':'.join(record.fields[:2])}"] = None
    return list(g_groups), list(p_groups)


def typing_groups(entry: str) -> TypingGroups:
    """Read one typing entry at allele, G and P level, with its serology.

    NMDP codes are expanded with the active code table (use_mac_table).
    G / P groups need the IPD-IMGT/HLA source; with the built-in table only
    the alleles and serology are given.
    """
    text = entry.strip()
    if serologic_entry(text):
        return TypingGroups(text, "serology", serology=[serologic_entry(text)],
                            note="serologic typing: no allele, G or P level")
    name = normalize_allele(text)
    if is_mac(name):
        alleles = expand_mac(name, _MAC_TABLE.get()) if _MAC_TABLE.get() else None
        if alleles is None:
            return TypingGroups(text, "NMDP code", note=(
                "unknown NMDP code — load a newer code table" if _MAC_TABLE.get()
                else "load the NMDP code table to expand this code"))
        kind = f"NMDP code ({len(alleles)} alleles)"
    else:
        alleles = [name]
        body = name.split("*", 1)[-1]
        kind = ("G group" if body.endswith("G") else "P group" if body.endswith("P")
                else "XX code" if body.endswith(":XX") else "allele")

    found = TypingGroups(text, kind, alleles=alleles if is_mac(name) else [])
    note = ""
    for allele in alleles:
        groups = allele_groups(allele)
        if groups is None:
            note = "G / P groups need the IPD-IMGT/HLA serology source"
        else:
            for target, values in ((found.g_groups, groups[0]), (found.p_groups, groups[1])):
                target.extend(v for v in values if v not in target)
        call = _SEROLOGY.get().call(allele)
        names = [call.antigen] if call.antigen else list(call.candidates)
        found.serology.extend(n for n in names if n and n not in found.serology)
    if not is_mac(name) and len(found.g_groups) > 1:
        found.alleles = []                    # the G list itself is the ambiguity
    found.note = note
    return found


def _mac_serology(name: str) -> SerologyCall:
    """Serology of an NMDP code: one antigen if every allele agrees."""
    alleles = expand_mac(name, _MAC_TABLE.get()) if _MAC_TABLE.get() else None
    if alleles is None:
        return SerologyCall(name, None, status="not-found",
                            note="unknown NMDP code" if _MAC_TABLE.get()
                            else "NMDP code; no code table loaded")
    calls = [_SEROLOGY.get().call(a) for a in alleles]
    antigens = list(dict.fromkeys(c.antigen for c in calls if c.antigen))
    resolved = f"NMDP code ({len(alleles)} alleles)"
    unread = [c.allele for c in calls if not c.antigen]
    if len(antigens) == 1 and not unread:
        broad = next((c.broad for c in calls if c.broad), None)
        return SerologyCall(name, antigens[0], broad, resolved_as=resolved)
    candidates = tuple(dict.fromkeys(
        a for c in calls for a in ((c.antigen,) if c.antigen else c.candidates)))
    note = ("the code's alleles differ in serology" if len(antigens) > 1 else
            "no serology for " + ", ".join(unread) + " in this source")
    return SerologyCall(name, None, status="ambiguous", candidates=candidates,
                        note=note, resolved_as=resolved)


# ---------------------------------------------------------------------------
# Reference files kept on this computer (desktop app, opt-in)
# ---------------------------------------------------------------------------
# The desktop app can remember the lab's REFERENCE files (WMDA release, eplet
# table, NMDP code table, bead lot file, MFI cutoff table) between launches,
# when the user turns this on. Never patient files: only these kinds are accepted.
# The web app never calls this (a hosted server is shared by every user).

REFERENCE_KINDS = ("wmda", "eplet", "mac", "lot", "cutoff")
_REMEMBER_MARK = "remember-on"


def reference_store_dir() -> str:
    """The per-user folder for remembered reference files on this OS."""
    import sys
    from pathlib import Path
    if os.environ.get("HLA_VXM_REFERENCE_DIR"):
        return os.environ["HLA_VXM_REFERENCE_DIR"]
    if sys.platform == "win32":
        base = Path(os.environ.get("APPDATA") or Path.home() / "AppData" / "Roaming")
    elif sys.platform == "darwin":
        base = Path.home() / "Library" / "Application Support"
    else:
        base = Path(os.environ.get("XDG_DATA_HOME") or Path.home() / ".local" / "share")
    return str(base / "Open HLA vXM" / "reference")


def _kind_dir(folder: str, kind: str):
    from pathlib import Path
    if kind not in REFERENCE_KINDS:
        raise ValueError(f"not a reference file kind: {kind!r}")
    return Path(folder) / kind


def _safe_file_name(name: str) -> str:
    """The bare file name, so a stored copy can never land outside its folder."""
    base = re.split(r"[\\/]", name)[-1].strip()
    if base in ("", ".", "..") or base.startswith("."):
        raise ValueError(f"unusable file name: {name!r}")
    return base


def reference_memory_on(folder: str) -> bool:
    from pathlib import Path
    return (Path(folder) / _REMEMBER_MARK).is_file()


def set_reference_memory(folder: str, on: bool) -> None:
    """Turn remembering on, or off — off deletes every saved copy."""
    import shutil
    from pathlib import Path
    root = Path(folder)
    if on:
        root.mkdir(parents=True, exist_ok=True)
        (root / _REMEMBER_MARK).write_text("Reference files only; never patient data.\n")
    elif root.exists():
        shutil.rmtree(root)


def save_reference_files(kind: str, files: list[tuple[str, bytes]], folder: str) -> None:
    """Replace the saved copy of one kind with these (name, bytes) files."""
    import shutil
    target = _kind_dir(folder, kind)
    names = [_safe_file_name(name) for name, _ in files]
    if target.exists():
        shutil.rmtree(target)
    target.mkdir(parents=True)
    for name, (_, data) in zip(names, files):
        (target / name).write_bytes(data)


def load_reference_files(kind: str, folder: str) -> list[tuple[str, bytes]]:
    target = _kind_dir(folder, kind)
    if not target.is_dir():
        return []
    return [(p.name, p.read_bytes()) for p in sorted(target.iterdir()) if p.is_file()]


def has_reference_files(kind: str, folder: str) -> bool:
    target = _kind_dir(folder, kind)
    return target.is_dir() and any(p.is_file() for p in target.iterdir())


def forget_reference_files(kind: str, folder: str) -> None:
    import shutil
    target = _kind_dir(folder, kind)
    if target.exists():
        shutil.rmtree(target)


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
    match_level: str          # "direct", "broad/split" or "allele" (DQA1/DP)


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
    # Read-but-not-blocking findings: assumed serology, null alleles.
    serology_notes: list[str] = field(default_factory=list)
    serology_source: str = ""
    # Borderline zone (never changes the call): hits whose antibody sits just
    # above its cutoff, and donor-specific antibodies just UNDER it.
    borderline_hits: list[CrossmatchHit] = field(default_factory=list)
    near_cutoff: list[CrossmatchHit] = field(default_factory=list)
    cutoffs: str = ""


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
    upper = s.upper()
    if upper in _KNOWN_ANTIGENS:
        return _KNOWN_ANTIGENS[upper]
    # Keep the "Cw" spelling both sources use for HLA-C (cw10 -> Cw10, not CW10).
    return "Cw" + upper[2:] if upper.startswith("CW") else upper


def alleles_to_antigens(alleles: list[str]) -> tuple[list[str], list[str]]:
    """Convert molecular alleles to serologic antigens.

    Returns (antigens, unmapped_alleles). Unmapped alleles are surfaced
    rather than dropped — in a vXM an unconvertible donor type is an
    *indeterminate*, not a silent pass. A null allele is neither: it is not
    expressed, so it contributes no antigen (virtual_crossmatch notes it).
    """
    antigens: list[str] = []
    unmapped: list[str] = []
    for raw in alleles:
        call = allele_to_serology(raw)
        if call.antigen is not None:
            if call.antigen not in antigens:
                antigens.append(call.antigen)
        elif call.status != "null":
            unmapped.append(call.allele)
    return antigens, unmapped


# Genes with no classical serologic antigen. Antibodies to them are named by
# allele on SAB beads, so the crossmatch compares them ALLELE to allele.
ALLELE_LEVEL_GENES = ("DQA1", "DPA1", "DPB1")


def _allele_fields(allele: str) -> list[str]:
    return allele.partition("*")[2].rstrip("GPNLSCAQ").split(":")


def alleles_match(a: str, b: str) -> bool:
    """Same gene and equal at the LOWER resolution of the two (max 2 fields).

    'DQA1*05' matches 'DQA1*05:01:01' — a 1-field typing cannot rule the
    antibody out, so it counts as a match (the safe side for a crossmatch).
    """
    a, b = normalize_allele(a), normalize_allele(b)
    if a.partition("*")[0] != b.partition("*")[0]:
        return False
    fa, fb = _allele_fields(a), _allele_fields(b)
    n = min(len(fa), len(fb), 2)
    return fa[:n] == fb[:n]


# LIS shorthand for the allele-level genes: "DP23" means DPB1*23 (the bead is
# DPB1*23:01), "DQA5" means DQA1*05. Read at 1 field, so it matches every
# DPB1*23:xx — the safe side until the LIS reports the molecular name.
_ALLELE_SHORTHAND_RE = re.compile(r"^(?:HLA-)?(DPB|DP|DQA|DPA)(\d{1,3})$", re.IGNORECASE)
_SHORTHAND_GENES = {"DP": "DPB1", "DPB": "DPB1", "DQA": "DQA1", "DPA": "DPA1"}


def allele_level_shorthand(specificity: str) -> str | None:
    """'DP23' -> 'DPB1*23', 'DQA5' -> 'DQA1*05'; anything else -> None."""
    m = _ALLELE_SHORTHAND_RE.match(specificity.strip())
    if not m:
        return None
    return f"{_SHORTHAND_GENES[m.group(1).upper()]}*{int(m.group(2)):02d}"


def two_field(allele: str) -> str:
    """'B*52:01:01' -> 'B*52:01'; shorter names are returned as they are."""
    gene, _, fields = normalize_allele(allele).partition("*")
    return f"{gene}*{':'.join(fields.split(':')[:2])}" if fields else gene


# DQ and DP antigens are alpha/beta HETERODIMERS. Labs differ:
#   "separate"  each chain is its own target (the usual serologic reading).
#               A heterodimer bead counts for both chains (may over-call).
#   "complex"   a bead whose MOLECULAR name gives both chains is one antigen:
#               the donor must carry both (cis or trans, so any alpha x beta).
# Without a molecular name there is only the vendor's serology, so "complex"
# falls back to the chain the serologic name describes.
CHAIN_MODES = ("separate", "complex")
_CHAIN_PAIRS = {"DQA1": "DQB1", "DPA1": "DPB1"}
DIMER_JOIN = "+"


def heterodimer(specificity: str) -> tuple[str, str] | None:
    """'DQA1*05:01/DQB1*02:01' -> ('DQA1*05:01', 'DQB1*02:01'); else None."""
    alleles = [normalize_allele(a) for a in ALLELE_RE.findall(specificity)]
    by_gene = {a.partition("*")[0]: a for a in alleles}
    if len(alleles) != 2:
        return None
    for alpha, beta in _CHAIN_PAIRS.items():
        if alpha in by_gene and beta in by_gene:
            return two_field(by_gene[alpha]), two_field(by_gene[beta])
    return None


def _first_field(allele: str) -> str:
    gene, _, fields = allele.partition("*")
    return f"{gene}*{fields.split(':')[0]}"


def antibody_targets(specificity: str,
                     chain_mode: str = "separate") -> tuple[list[str], list[str]]:
    """One antibody specificity -> (crossmatch targets, parts not understood).

    Serologic names and class I / DRB / DQB1 alleles become antigens (B*07:02
    -> B7). DQA1 / DPA1 / DPB1 alleles stay alleles. A heterodimer bead
    ("DQA1*05:01/DQB1*02:01") is split into BOTH chains: the bead alone cannot
    say which chain the antibody sees, so each one counts (may over-call).
    """
    pair = heterodimer(specificity)
    if pair and chain_mode == "complex":
        return [DIMER_JOIN.join(pair)], []
    if pair:
        # Separately, at the vendor's level: beta by its serology (DQ2) or
        # first field (DPB1*23), alpha by first field (DQA1*05).
        alpha, beta = pair
        beta_target = (_first_field(beta) if beta.startswith("DPB1")
                       else to_serologic(beta) or beta)
        return [_first_field(alpha), beta_target], []
    targets: list[str] = []
    unconverted: list[str] = []
    gene = ""
    for part in re.split(r"[\s,/+]+", specificity.strip()):
        if not part:
            continue
        if "*" not in part and gene and re.fullmatch(r"\d{2,4}(?::\d{2,3})*[A-Z]?", part):
            part = f"{gene}*{part}"                   # "DPB1*04:01/04:02"
        if "*" in part:
            gene = normalize_allele(part).partition("*")[0]
        if gene in ALLELE_LEVEL_GENES and "*" in part:
            target = normalize_allele(part)
        elif allele_level_shorthand(part):
            target = allele_level_shorthand(part)
        else:
            target = to_serologic(part)
            if target is None and ALLELE_RE.fullmatch(normalize_allele(part)):
                # An allele with no serologic equivalent (C*17:02) is still a
                # valid target: compare it allele to allele with the donor.
                target = normalize_allele(part)
        if target is None:
            unconverted.append(part)
        elif target not in targets:
            targets.append(target)
    return targets, unconverted


# ---------------------------------------------------------------------------
# 2a. MFI cutoffs: one number, or a lab's table per locus, and a borderline zone
# ---------------------------------------------------------------------------
# Many labs set a cutoff per locus (DQ and DP beads behave differently from
# class I) instead of one number. The table is the lab's SOP; we only apply
# it. The borderline zone (e.g. +/-20 % of the cutoff) never changes a call:
# a bead in it is marked so a reviewer looks at it twice, and a donor-specific
# antibody just under the cutoff is listed rather than silently negative.

CUTOFF_LOCI = ("A", "B", "C", "DRB1", "DRB3", "DRB4", "DRB5",
               "DQB1", "DQA1", "DPB1", "DPA1")
CUTOFF_CLASSES = ("Class I", "Class II")
DEFAULT_BORDERLINE = 0.20
BORDERLINE_POSITIVE = "borderline positive"   # at or above the cutoff, within the zone
BORDERLINE_NEGATIVE = "borderline negative"   # under the cutoff, within the zone

# --- transplant programs ------------------------------------------------------------
# A lab serves several programs, and their SOPs differ: which antibodies
# matter (HSCT: only those against the donor's mismatched HLA, host-versus-
# graft), how a positive is used (kidney: unacceptable antigens and cPRA) and
# often the MFI cutoff itself. The program picks the comparison convention
# (HSCT = allele grade, both directions; solid organ = antigen mismatch, HvG)
# and, through a cutoff table with a Program column, its own cutoffs.
PROGRAMS = {
    "hsct": "HSCT (bone marrow / stem cells)",
    "kidney": "Kidney", "liver": "Liver", "heart": "Heart", "lung": "Lung",
    "pancreas": "Pancreas", "intestine": "Intestine",
    "other": "Other solid organ",
}
SOLID_ORGAN = "solid"        # a cutoff-table row for every solid-organ program
_PROGRAM_ALIASES = {
    "HSCT": "hsct", "HCT": "hsct", "BMT": "hsct", "BM": "hsct", "SCT": "hsct",
    "BONE MARROW": "hsct", "MARROW": "hsct", "STEM CELL": "hsct",
    "STEM CELLS": "hsct", "HEMATOPOIETIC": "hsct", "HAEMATOPOIETIC": "hsct",
    "KIDNEY": "kidney", "RENAL": "kidney", "KIDNEY-PANCREAS": "pancreas",
    "LIVER": "liver", "HEPATIC": "liver", "HEART": "heart", "CARDIAC": "heart",
    "LUNG": "lung", "HEART-LUNG": "lung", "PANCREAS": "pancreas", "ISLET": "pancreas",
    "INTESTINE": "intestine", "BOWEL": "intestine", "SMALL BOWEL": "intestine",
    "OTHER": "other",
    "SOLID": SOLID_ORGAN, "SOLID ORGAN": SOLID_ORGAN, "SOT": SOLID_ORGAN,
    "ORGAN": SOLID_ORGAN, "ORGANS": SOLID_ORGAN,
    "ALL": "", "ANY": "", "*": "",
}
_PROGRAM_HEADERS = ("PROGRAM", "PROGRAMME", "ORGAN", "TRANSPLANT", "TRANSPLANT TYPE")


def program_transplant(program: str) -> str:
    """'hsct' or 'solid_organ': the comparison convention of a program."""
    return "hsct" if program == "hsct" else "solid_organ"


def program_key(text: str) -> str | None:
    """A program name as a lab writes it -> a PROGRAMS key, SOLID_ORGAN, ''
    (every program) or None (not a program name)."""
    name = re.sub(r"[\s_]+", " ", text.strip().upper()).strip()
    if not name:
        return ""
    if name.lower() in PROGRAMS:
        return name.lower()
    name = re.sub(r"\s*(TRANSPLANT(ATION)?|TX|PROGRAMM?E?)$", "", name).strip()
    return _PROGRAM_ALIASES.get(name)


# Names a lab may write in its cutoff table -> the key used here.
_CUTOFF_ALIASES = {
    "A": "A", "B": "B", "C": "C", "CW": "C",
    "DR": "DRB1", "DRB1": "DRB1", "DR52": "DRB3", "DRB3": "DRB3",
    "DR53": "DRB4", "DRB4": "DRB4", "DR51": "DRB5", "DRB5": "DRB5",
    "DQ": "DQB1", "DQB": "DQB1", "DQB1": "DQB1", "DQA": "DQA1", "DQA1": "DQA1",
    "DP": "DPB1", "DPB": "DPB1", "DPB1": "DPB1", "DPA": "DPA1", "DPA1": "DPA1",
    "CLASS I": "Class I", "I": "Class I", "CLASS 1": "Class I",
    "CLASS II": "Class II", "II": "Class II", "CLASS 2": "Class II",
    "DEFAULT": "default", "ALL": "default", "OTHER": "default",
}
# One row may name several keys.
_CUTOFF_GROUPS = {
    "DR51/52/53": ("DRB3", "DRB4", "DRB5"), "DRB3/4/5": ("DRB3", "DRB4", "DRB5"),
    "DRB345": ("DRB3", "DRB4", "DRB5"),
}
_SERO_LOCUS_RE = re.compile(r"^(?:HLA-)?(DR|DQ|DP|Cw|A|B|C)w?(\d+)", re.IGNORECASE)
_DR_SERO_GENE = {"51": "DRB5", "52": "DRB3", "53": "DRB4"}


def specificity_locus(specificity: str) -> str | None:
    """The cutoff key for one antibody, bead or crossmatch target.

    'B52 (B*52:01)' -> 'B', 'Cw17' -> 'C', 'DR52' -> 'DRB3', 'DQ2' -> 'DQB1',
    'DQA5' -> 'DQA1', 'DP23' -> 'DPB1'. A DQ/DP heterodimer bead
    ('DQA1*05:01/DQB1*02:01') follows its BETA chain, as the vendor names it.
    """
    text = specificity.strip()
    if DIMER_JOIN in text:
        text = text.split(DIMER_JOIN)[-1]
    alleles = ALLELE_RE.findall(text)
    if alleles:
        genes = [normalize_allele(a).partition("*")[0] for a in alleles]
        gene = next((g for g in genes if g in ("DQB1", "DPB1")), genes[0])
        return gene if gene in CUTOFF_LOCI else None
    first = text.split()[0] if text.split() else ""
    shorthand = allele_level_shorthand(first)
    if shorthand:
        return shorthand.partition("*")[0]
    m = _SERO_LOCUS_RE.match(first)
    if not m:
        return None
    prefix, number = m.group(1).upper(), m.group(2)
    if prefix == "DR":
        return _DR_SERO_GENE.get(number, "DRB1")
    return {"CW": "C", "DQ": "DQB1", "DP": "DPB1"}.get(prefix, prefix)


@dataclass
class MfiCutoffs:
    """The cutoff for each antibody: per locus, per class, else the default."""
    default: int = DEFAULT_MFI_CUTOFF
    by_locus: dict[str, int] = field(default_factory=dict)   # keys: CUTOFF_LOCI / CUTOFF_CLASSES
    borderline: float = 0.0          # 0.2 = a zone of +/-20 % around each cutoff
    source: str = ""                 # e.g. "uploaded table cutoffs.csv"

    @classmethod
    def from_table(cls, table: dict[str, int], default: int = DEFAULT_MFI_CUTOFF,
                   borderline: float = 0.0, source: str = "") -> "MfiCutoffs":
        """A parsed table; its 'default' row, if any, replaces `default`."""
        rows = dict(table)
        return cls(rows.pop("default", default), rows, borderline, source)

    def for_spec(self, specificity: str) -> int:
        locus = specificity_locus(specificity)
        if locus in self.by_locus:
            return self.by_locus[locus]
        if locus:
            group = "Class I" if locus in ("A", "B", "C") else "Class II"
            if group in self.by_locus:
                return self.by_locus[group]
        return self.default

    def positive(self, specificity: str, mfi: float) -> bool:
        return mfi >= self.for_spec(specificity)

    def zone(self, specificity: str, mfi: float) -> str:
        """'' outside the zone, else BORDERLINE_POSITIVE / BORDERLINE_NEGATIVE."""
        if self.borderline <= 0:
            return ""
        cut = self.for_spec(specificity)
        if cut <= mfi < cut * (1 + self.borderline):
            return BORDERLINE_POSITIVE
        if cut * (1 - self.borderline) <= mfi < cut:
            return BORDERLINE_NEGATIVE
        return ""

    def lowered(self) -> "MfiCutoffs":
        """Every cutoff moved to the bottom of its borderline zone (no zone)."""
        factor = 1 - self.borderline
        return MfiCutoffs(round(self.default * factor),
                          {k: round(v * factor) for k, v in self.by_locus.items()},
                          0.0, self.source)

    @property
    def per_locus(self) -> bool:
        return bool(self.by_locus)

    def describe(self) -> str:
        """'3000' or '3000 (A 2000, DQB1 5000)'; the borderline zone separately."""
        if not self.by_locus:
            return str(self.default)
        order = list(CUTOFF_LOCI) + list(CUTOFF_CLASSES)
        parts = [f"{k} {self.by_locus[k]}" for k in order if k in self.by_locus]
        return f"{self.default} default ({', '.join(parts)})"

    def zone_text(self) -> str:
        return (f"±{round(self.borderline * 100)}% of the cutoff"
                if self.borderline > 0 else "off")

    def __str__(self) -> str:
        return self.describe()


def as_cutoffs(cutoff: "int | float | MfiCutoffs | None") -> MfiCutoffs:
    """Accept a plain number (the historical argument) or MfiCutoffs."""
    if isinstance(cutoff, MfiCutoffs):
        return cutoff
    return MfiCutoffs(DEFAULT_MFI_CUTOFF if cutoff is None else int(cutoff))


def parse_cutoff_table(rows: list[list[str]],
                       program: str | None = None) -> tuple[dict[str, int], list[str]]:
    """A lab's cutoff table (locus, MFI) -> ({key: cutoff}, problems).

    Accepts 'A', 'Cw', 'DR', 'DR51/52/53', 'DQ', 'DQA1', 'DP', 'Class II',
    'Default' and similar. A row that cannot be read is listed in `problems`,
    never dropped quietly: a missing locus would fall back to the default.

    An optional PROGRAM column (header 'Program' or 'Organ') gives each
    program its own cutoffs: a row for `program` overrides a 'Solid organ'
    row (any program but HSCT), which overrides a row for all programs (blank
    or 'All'). Rows for other programs are left out; with `program` None only
    the rows for all programs are used.
    """
    header, col = _program_column(rows)
    if col is None:
        return _parse_cutoff_rows(list(enumerate(rows, start=1)))
    levels: dict[int, list[tuple[int, list[str]]]] = {0: [], 1: [], 2: []}
    problems: list[str] = []
    for n, row in enumerate(rows, start=1):
        if n <= header:
            continue
        cell = row[col].strip() if col < len(row) and row[col] else ""
        rest = [c for i, c in enumerate(row) if i != col]
        if not any(c and c.strip() for c in rest):
            continue
        key = program_key(cell)
        if key is None:
            problems.append(f"Row {n}: unknown program '{cell}'")
            continue
        if key == "":
            levels[0].append((n, rest))
        elif key == SOLID_ORGAN:
            if program is not None and program != "hsct":
                levels[1].append((n, rest))
        elif key == program:
            levels[2].append((n, rest))
    table: dict[str, int] = {}
    for level in (0, 1, 2):          # the more specific row wins
        part, found = _parse_cutoff_rows(levels[level], header_ok=False)
        table.update(part)
        problems += found
    return table, problems


def cutoff_table_programs(rows: list[list[str]]) -> list[str]:
    """The programs a cutoff table names in its Program column (in file order)."""
    header, col = _program_column(rows)
    if col is None:
        return []
    found: list[str] = []
    for row in rows[header:]:
        key = program_key(row[col]) if col < len(row) and row[col] else ""
        if key and key not in found:
            found.append(key)
    return found


def _program_column(rows: list[list[str]]) -> tuple[int, int | None]:
    """(header row number, index of its Program column) or (0, None)."""
    for n, row in enumerate(rows[:5], start=1):
        cells = [(c or "").strip().upper() for c in row]
        if not any(cells):
            continue
        for i, cell in enumerate(cells):
            if cell in _PROGRAM_HEADERS:
                return n, i
        return 0, None               # the first filled row is not a header with one
    return 0, None


def _parse_cutoff_rows(numbered: list[tuple[int, list[str]]],
                       header_ok: bool = True) -> tuple[dict[str, int], list[str]]:
    table: dict[str, int] = {}
    problems: list[str] = []
    for n, row in numbered:
        cells = [c.strip() for c in row if c and c.strip()]
        if not cells:
            continue
        name = re.sub(r"\s+", " ", cells[0].upper().replace("HLA-", "")).strip()
        number = next((c for c in cells[1:]
                       if re.fullmatch(r"\d[\d,]*(\.\d+)?", c.replace(" ", ""))), None)
        if number is None:
            if header_ok and (n == 1 or name in ("LOCUS", "GENE", "LOCI")):
                continue                       # header row
            problems.append(f"Row {n}: no MFI value for '{cells[0]}'")
            continue
        keys = _CUTOFF_GROUPS.get(name.replace(" ", ""))
        if keys is None:
            key = _CUTOFF_ALIASES.get(name)
            if key is None:
                problems.append(f"Row {n}: unknown locus '{cells[0]}'")
                continue
            keys = (key,)
        value = round(float(number.replace(",", "").replace(" ", "")))
        if value <= 0:
            problems.append(f"Row {n}: cutoff must be above 0 ('{cells[0]}')")
            continue
        for key in keys:
            if key in table and table[key] != value:
                problems.append(f"Row {n}: {key} given twice ({table[key]} and "
                                f"{value}); the first is used")
                continue
            table.setdefault(key, value)
    return table, problems


def borderline_antibodies(antibodies: "list[AntibodyResult]",
                          cutoffs: MfiCutoffs) -> list[tuple["AntibodyResult", str, int]]:
    """(antibody, zone, its cutoff) for every antibody in the borderline zone."""
    found = []
    for ab in antibodies:
        zone = cutoffs.zone(ab.specificity, ab.mfi)
        if zone:
            found.append((ab, zone, cutoffs.for_spec(ab.specificity)))
    return sorted(found, key=lambda t: -t[0].mfi)


def unacceptable_antigens(recipient: Recipient,
                          mfi_cutoff: "int | MfiCutoffs" = DEFAULT_MFI_CUTOFF,
                          chain_mode: str = "separate") -> dict[str, int]:
    """Specificities with antibody MFI at or above the cutoff -> {target: mfi}.

    Targets are serologic antigens, or alleles for DQA1/DPA1/DPB1. An allele
    typed as an antibody (B*07:02) is converted; one that cannot be read is
    kept under its own name so it still shows in the UA list. With a cutoff
    table each antibody is held to its own locus' cutoff.
    """
    cutoffs = as_cutoffs(mfi_cutoff)
    ua: dict[str, int] = {}
    for ab in recipient.antibodies:
        if cutoffs.positive(ab.specificity, ab.mfi):
            targets, unconverted = antibody_targets(ab.specificity, chain_mode)
            # keep the strongest MFI if a target appears more than once
            for target in targets + unconverted:
                ua[target] = max(ua.get(target, 0), ab.mfi)
    return ua


def donor_chain(chain: str, donor: Donor) -> tuple[list[str], bool]:
    """Donor entries carrying one DQ/DP chain -> (matching entries, gene typed?).

    Molecular entries match at the lower common resolution; a serology-only
    entry ("DQ2") matches a beta chain with that serology, since it cannot
    rule the allele out.
    """
    gene = chain.partition("*")[0]
    antigen = allele_to_serology(chain).antigen
    found, typed = [], False
    for raw in donor.alleles:
        entry = raw.strip()
        if typing_gene(entry) != gene:
            continue
        typed = True
        if "*" in entry:
            if alleles_match(entry, chain):
                found.append(normalize_allele(entry))
        elif antigen and serologic_entry(entry) == antigen:
            found.append(entry)
    return found, typed


def heterodimer_hits(donor: Donor, ua: dict[str, int]) -> list["CrossmatchHit"]:
    """Hits for 'complex' targets: the donor must carry BOTH chains.

    Any alpha pairs with any beta (cis or trans), so a chain from each
    haplotype still forms the antigen. A chain the donor was not typed for
    cannot be ruled out, so it counts, and the hit says so.
    """
    hits = []
    for target, mfi in ua.items():
        if DIMER_JOIN not in target:
            continue
        alpha, beta = target.split(DIMER_JOIN)
        (a_found, a_typed), (b_found, b_typed) = donor_chain(alpha, donor), donor_chain(beta, donor)
        a_ok, b_ok = a_found or not a_typed, b_found or not b_typed
        if a_ok and b_ok:
            parts = [" / ".join(a_found) or f"{alpha.partition('*')[0]} not typed",
                     " / ".join(b_found) or f"{beta.partition('*')[0]} not typed"]
            level = "heterodimer" if a_found and b_found else "heterodimer (chain not typed)"
            hits.append(CrossmatchHit(" + ".join(parts), target, mfi, level))
    return hits


def virtual_crossmatch(donor: Donor,
                       recipient: Recipient,
                       mfi_cutoff: "int | MfiCutoffs" = DEFAULT_MFI_CUTOFF,
                       chain_mode: str = "separate") -> CrossmatchResult:
    """Predict the crossmatch by comparing donor antigens to recipient UA.

    A donor antigen is incompatible if:
      * it is directly in the recipient's UA list, OR
      * its broad parent is in the UA list (broad-reactive antibody).
    A split-specific antibody does NOT flag a sibling split.
    """
    donor_antigens: list[str] = []
    broad_of: dict[str, str | None] = {}
    unmapped: list[str] = []
    notes: list[str] = []
    allele_level: list[str] = []
    for raw in donor.alleles:
        call = allele_to_serology(raw)
        if call.antigen is None and call.allele.partition("*")[0] in ALLELE_LEVEL_GENES:
            if call.allele not in allele_level:
                allele_level.append(call.allele)      # compared allele to allele
            continue
        if call.antigen is None and call.status != "null":
            unmapped.append(call.allele)
            continue
        if call.note:
            notes.append(f"{call.allele}: {call.note}")
        if call.antigen is not None and call.antigen not in broad_of:
            donor_antigens.append(call.antigen)
            broad_of[call.antigen] = call.broad
    ua = unacceptable_antigens(recipient, mfi_cutoff, chain_mode)

    hits: list[CrossmatchHit] = []
    for antigen in donor_antigens:
        if antigen in ua:
            hits.append(CrossmatchHit(antigen, antigen, ua[antigen], "direct"))
            continue
        broad = broad_of[antigen]
        if broad and broad in ua:
            hits.append(CrossmatchHit(antigen, broad, ua[broad], "broad/split"))
    # Allele targets (DQA1/DPA1/DPB1, bead names such as Cw17 = C*17:02, alleles
    # with no serology) are compared with every MOLECULAR donor allele.
    molecular = [normalize_allele(a) for a in donor.alleles if "*" in a]
    serologic = [serologic_entry(a) for a in donor.alleles if serologic_entry(a)]
    hits += heterodimer_hits(donor, ua)
    for target, mfi in ua.items():
        if "*" not in target or DIMER_JOIN in target:
            continue
        for allele in dict.fromkeys(molecular):
            if alleles_match(allele, target):
                hits.append(CrossmatchHit(allele, target, mfi, "allele"))
        if serologic:
            # A serology-only donor (UNet "Cw17") cannot rule an allele out.
            antigen = allele_to_serology(target).antigen
            for entry in serologic:
                if antigen and entry == antigen:
                    hits.append(CrossmatchHit(entry, target, mfi, "allele (serology)"))
                elif not antigen and typing_gene(entry) == allele_gene(target):
                    notes.append(f"{entry}: serology only, cannot be compared with "
                                 f"the anti-{target} allele antibody")

    result = "POSITIVE" if hits else "NEGATIVE"
    cutoffs = as_cutoffs(mfi_cutoff)
    borderline_hits, near = [], []
    if cutoffs.borderline > 0:
        # A hit is borderline when the strongest antibody behind its target
        # is itself in the zone (a clearly positive antibody outranks it).
        strongest: dict[str, AntibodyResult] = {}
        for ab in recipient.antibodies:
            if not cutoffs.positive(ab.specificity, ab.mfi):
                continue
            targets, unconverted = antibody_targets(ab.specificity, chain_mode)
            for target in targets + unconverted:
                if target not in strongest or ab.mfi > strongest[target].mfi:
                    strongest[target] = ab
        borderline_hits = [
            h for h in hits if h.matched_specificity in strongest
            and cutoffs.zone(strongest[h.matched_specificity].specificity,
                             strongest[h.matched_specificity].mfi) == BORDERLINE_POSITIVE]
        seen = {(h.donor_antigen, h.matched_specificity) for h in hits}
        lowered = virtual_crossmatch(donor, recipient, cutoffs.lowered(), chain_mode)
        near = [h for h in lowered.hits if (h.donor_antigen, h.matched_specificity) not in seen]
    return CrossmatchResult(
        donor_id=donor.record_id,
        recipient_id=recipient.record_id,
        result=result,
        hits=hits,
        donor_antigens=donor_antigens + allele_level,
        unmapped_alleles=unmapped,
        serology_notes=notes,
        serology_source=serology_source(),
        borderline_hits=borderline_hits,
        near_cutoff=near,
        cutoffs=cutoffs.describe(),
    )


# ---------------------------------------------------------------------------
# 3a. Typing -> serology -> antibody trace
# ---------------------------------------------------------------------------
#
# Antibodies are reported in the VENDOR's serologic names: the bead panel is
# defined in them, and there are far more typed alleles than beads. Deceased
# donors are still reported in serology too. So every donor typing goes
#   G code (or allele)  ->  serology  ->  antibody list
# and an entry that leaves that path is listed with the reason and the
# comparisons that are still possible, never dropped.

@dataclass
class ComparisonPath:
    route: str                 # "candidate antigen", "read as allele", ...
    via: str                   # what was looked up: "B*15:01", "DR14"
    antigen: str | None        # serology it gives, or None
    antibodies: list[str] = field(default_factory=list)   # "anti-DR14 (6100)"


@dataclass
class TypingTrace:
    entry: str                 # as typed / reported
    resolved_as: str           # "G group (161 alleles)", "serologic typing", ...
    serology: str | None
    broad: str | None
    status: str
    antibodies: list[str] = field(default_factory=list)   # matched on the main path
    reason: str = ""           # why it left the main path ("" = it did not)
    paths: list[ComparisonPath] = field(default_factory=list)

    @property
    def outside(self) -> bool:
        return bool(self.reason)


def _antibodies_for(antigen: str | None, ua: dict[str, int]) -> list[str]:
    """Antibodies in the UA list that react with one serologic antigen."""
    if not antigen:
        return []
    call = allele_to_serology(antigen)            # serologic name -> its broad
    found = []
    for name in dict.fromkeys(filter(None, (antigen, call.broad))):
        if name in ua:
            found.append(f"anti-{name} ({ua[name]})")
    return found


_VENDOR_PREFIX = {gene: name for name, gene in _SHORTHAND_GENES.items() if name != "DPB"}


def vendor_name(target: str) -> str:
    """'DPB1*23' -> 'DP23', 'DQA1*05' -> 'DQA5'; other names unchanged."""
    gene, _, fields = target.partition("*")
    if gene in _VENDOR_PREFIX and fields.isdigit():
        return f"{_VENDOR_PREFIX[gene]}{int(fields)}"
    return target


def _allele_antibodies(allele: str, ua: dict[str, int]) -> list[str]:
    return [f"anti-{vendor_name(t)} ({m})" for t, m in ua.items()
            if "*" in t and DIMER_JOIN not in t and alleles_match(allele, t)]


def _path(route: str, via: str, ua: dict[str, int]) -> ComparisonPath:
    call = allele_to_serology(via)
    return ComparisonPath(route, via, call.antigen, _antibodies_for(call.antigen, ua))


_REASONS = {
    "ambiguous": "the alleles in this name map to different antigens",
    "not-found": "name not found in the serology source",
    "no-equivalent": "WMDA lists no serologic equivalent",
    "unsupported": "code type not supported (e.g. NMDP MAC)",
    "unparseable": "not a recognisable HLA name",
    "unmapped": "no serologic equivalent",
}


def trace_typing(donor: Donor, recipient: Recipient,
                 mfi_cutoff: "int | MfiCutoffs" = DEFAULT_MFI_CUTOFF,
                 chain_mode: str = "separate") -> list[TypingTrace]:
    """One row per donor typing entry: how it reached the antibody list.

    Entries that leave the G code -> serology path get a reason and the
    comparison paths still open (candidate antigens, the allele without its
    G, the 2-field allele, the allele family), each checked against the
    antibody list. A path is a lead for the reviewer, not a call: the
    crossmatch itself keeps such an entry indeterminate.
    """
    ua = unacceptable_antigens(recipient, mfi_cutoff, chain_mode)
    dimers = heterodimer_hits(donor, ua)
    rows: list[TypingTrace] = []
    for raw in donor.alleles:
        entry = raw.strip()
        if not entry:
            continue
        sero = serologic_entry(entry)
        if sero:
            call = allele_to_serology(entry)
            rows.append(TypingTrace(entry, "serologic typing", call.antigen,
                                    call.broad, "serologic",
                                    _antibodies_for(call.antigen, ua)))
            continue

        allele = normalize_allele(entry)
        gene = allele.partition("*")[0]
        if gene in ALLELE_LEVEL_GENES:
            # No classical serology. The vendor names these beads by the
            # first field ("DP23" = DPB1*23), so that is the comparison.
            family = vendor_name(f"{gene}*{_allele_fields(allele)[0]}")
            rows.append(TypingTrace(
                entry, "vendor name (first field)", family, None,
                "allele-level", _allele_antibodies(allele, ua)))
            continue

        call = allele_to_serology(allele)
        row = TypingTrace(entry, call.resolved_as or ("G group" if allele.endswith("G")
                                                       else "allele"),
                          call.antigen, call.broad, call.status,
                          _antibodies_for(call.antigen, ua))
        if call.status == "assumed":
            row.reason = "serology only ASSUMED by WMDA (no serologically tested allele)"
        elif call.status == "null":
            row.reason = "null allele, not expressed: nothing to compare"
        elif call.antigen is None:
            row.reason = _REASONS.get(call.status, call.status)
            if call.note and call.status != "not-found":
                row.reason += f" — {call.note}"
            for cand in call.candidates:
                row.paths.append(ComparisonPath(
                    "candidate antigen", cand, cand, _antibodies_for(cand, ua)))
            tried = {allele}
            fields = _allele_fields(allele)
            for route, via in (("read as allele, without G", allele[:-1]
                                if allele.endswith("G") else ""),
                               ("2-field allele", two_field(allele.rstrip("G"))),
                               ("allele family (first field)", f"{gene}*{fields[0]}")):
                if via and via not in tried:
                    tried.add(via)
                    row.paths.append(_path(route, via, ua))
        rows.append(row)
    # A heterodimer antibody belongs to each donor chain that formed it.
    for row in rows:
        name = normalize_allele(row.entry) if "*" in row.entry else row.entry
        for hit in dimers:
            if name in re.split(r" \+ | / ", hit.donor_antigen):
                label = f"anti-{hit.matched_specificity.replace(DIMER_JOIN, '/')} ({hit.mfi})"
                if label not in row.antibodies:
                    row.antibodies.append(label)
    return rows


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


def eplet_mismatch(donor: Donor, recipient: Recipient,
                   table: dict[str, frozenset[str]] | None = None) -> EpletMismatchResult:
    """Per-locus antigen vs eplet mismatch, HLAMatchmaker style.

    table: allele -> eplets, e.g. the lab's Eplet Registry table
    (parse_eplet_table). Default: the illustrative EPLETS demo table.

    Unmapped alleles never silently pass: if the recipient has an unmapped
    allele of a class, that class's "self" eplet set is incomplete (we might
    overcount); if the donor has one at a locus, we might undercount. Either
    way the affected loci are reported as "indeterminate".
    """
    source = EPLETS if table is None else table

    def lookup(allele: str) -> frozenset[str] | None:
        return eplets_of(allele, source)

    donor_alleles = [normalize_allele(a) for a in donor.alleles]
    recip_alleles = [normalize_allele(a) for a in recipient.alleles]
    unmapped = [a for a in dict.fromkeys(donor_alleles + recip_alleles)
                if lookup(a) is None]

    # Recipient "self" eplets, pooled per HLA class.
    self_eplets: dict[str, set[str]] = {"I": set(), "II": set()}
    recip_unmapped_class: set[str] = set()
    recip_antigens: set[str] = set()
    for a in recip_alleles:
        locus = allele_locus(a)
        if locus is None:
            continue
        if lookup(a) is not None:
            self_eplets[_hla_class(locus)] |= lookup(a)
        else:
            recip_unmapped_class.add(_hla_class(locus))
        antigen = allele_to_serology(a).antigen
        if antigen is not None:
            recip_antigens.add(antigen)

    # Group donor alleles by locus (dict.fromkeys dedupes homozygous typings).
    by_locus: dict[str, list[str]] = {}
    for a in dict.fromkeys(donor_alleles):
        locus = allele_locus(a)
        if locus is not None:
            by_locus.setdefault(locus, []).append(a)

    loci: list[LocusEpletResult] = []
    # Loci outside LOCUS_ORDER (DP) sort last instead of raising.
    for locus in sorted(by_locus, key=lambda l: (LOCUS_ORDER + [l]).index(l)):
        alleles = by_locus[locus]
        cls = _hla_class(locus)

        donor_antigens = {allele_to_serology(a).antigen for a in alleles} - {None}
        antigen_mm = len(donor_antigens - recip_antigens)

        donor_eplets: set[str] = set()
        for a in alleles:
            donor_eplets |= lookup(a) or frozenset()
        mismatched = sorted(donor_eplets - self_eplets[cls])

        incomplete = (cls in recip_unmapped_class
                      or any(lookup(a) is None for a in alleles))
        risk = "indeterminate" if incomplete else eplet_risk(locus, len(mismatched))
        loci.append(LocusEpletResult(locus, antigen_mm, mismatched, risk))

    return EpletMismatchResult(donor.record_id, recipient.record_id, loci, unmapped)


# ---------------------------------------------------------------------------
# 3b2. Antibody epitope (eplet) analysis of a single-antigen-bead panel
# ---------------------------------------------------------------------------
#
# Which eplets could the recipient's antibodies be aimed at? The
# HLAMatchmaker antibody-analysis idea, on the whole bead panel:
#
#   candidate   an eplet on at least one POSITIVE bead and on none of the
#               recipient's own alleles (an antibody is not made to self).
#   consistent  every bead carrying it is positive. An eplet that also sits
#               on negative beads cannot alone explain the reactivity.
#   explained   the fewest consistent eplets that cover the positive beads
#               (greedy set cover); positives left over are listed, never
#               hidden: they may be allele-specific, or need a second eplet.
#
# It needs the FULL panel (negatives rule eplets out), each bead's exact
# allele (molecular name; serology alone does not fix the eplets), and a real
# eplet table (HLA Eplet Registry), supplied by the lab. Class I and class II
# are analysed apart: their eplets are separate repertoires. The result is an
# interpretation aid for review, not a call.

EPLET_TOKEN_RE = re.compile(r"^[a-z]{0,4}\d{1,3}[A-Za-z]+\d*$")


@dataclass
class BeadReading:
    label: str                 # as reported: "B52 (B*52:01)"
    alleles: tuple[str, ...]   # bead allele(s); two chains for a DQ/DP bead
    mfi: int
    hla_class: str = ""        # "I" / "II"
    eplets: frozenset[str] | None = None   # None: no eplet data


@dataclass
class EpletCandidate:
    eplet: str
    hla_class: str
    positive_beads: list[str]
    negative_beads: list[str]
    min_mfi: int               # weakest positive bead carrying it
    explains: bool = False     # chosen to explain the panel

    @property
    def consistent(self) -> bool:
        return not self.negative_beads


@dataclass
class EpletAnalysis:
    cutoff: "int | MfiCutoffs"
    candidates: list[EpletCandidate] = field(default_factory=list)
    unexplained: list[str] = field(default_factory=list)    # positive beads
    no_molecular: list[str] = field(default_factory=list)   # beads skipped
    no_data: list[str] = field(default_factory=list)        # bead alleles without eplets
    self_missing: list[str] = field(default_factory=list)   # recipient alleles w/o eplets
    donor_hits: list[tuple[str, str, list[str]]] = field(default_factory=list)
    donor_no_data: list[str] = field(default_factory=list)

    @property
    def explaining(self) -> list[EpletCandidate]:
        return [c for c in self.candidates if c.explains]


def bead_spec(bead: BeadReading) -> str:
    """What a bead's cutoff is looked up by: its label, else its alleles."""
    return bead.label if specificity_locus(bead.label) else "/".join(bead.alleles)


def _gene_class(allele: str) -> str:
    return "I" if normalize_allele(allele).partition("*")[0] in ("A", "B", "C") else "II"


def eplets_of(allele: str, table: dict[str, frozenset[str]]) -> frozenset[str] | None:
    """An allele's eplets: exact name, then 2-field (G code read by its allele)."""
    name = normalize_allele(allele)
    for key in (name, two_field(name.rstrip("G")), two_field(name)):
        if key in table:
            return table[key]
    return None


def parse_eplet_table(rows: list[list[str]]) -> tuple[dict[str, frozenset[str]], list[str]]:
    """Lab eplet table -> ({allele: eplets}, rows not understood).

    Two layouts: one row per allele with its eplets in the next cell(s)
    ("A*02:01 | 62GE 107W ..."), or one row per pair ("A*02:01 | 62GE").
    A header row, if any, is skipped. Alleles are keyed at 2 fields.
    """
    table: dict[str, set[str]] = {}
    bad: list[str] = []
    for row in rows:
        cells = [_cell(c) for c in row if _cell(c)]
        if not cells:
            continue
        allele = normalize_allele(cells[0])
        tokens = [t for c in cells[1:] for t in re.split(r"[\s,;]+", c) if t]
        if not ALLELE_RE.fullmatch(allele):
            if len(table) or not any(h in cells[0].lower() for h in ("allele", "hla")):
                bad.append(" | ".join(cells))
            continue
        eplets = [t for t in tokens if EPLET_TOKEN_RE.match(t)]
        if not eplets:
            bad.append(" | ".join(cells))
            continue
        table.setdefault(two_field(allele), set()).update(eplets)
    return {a: frozenset(e) for a, e in table.items()}, bad


def beads_from_import(imported: "AntibodyImport") -> tuple[list[BeadReading], list[str]]:
    """Every imported bead (positive or not) with its allele(s).

    A bead without an allele name (vendor serology only) cannot be given
    eplets; it is returned in the second list, not dropped.
    """
    beads: list[BeadReading] = []
    skipped: list[str] = []
    for item in imported.antibodies:
        source = item.molecular or (item.specificity if "*" in item.specificity else "")
        pair = heterodimer(source)
        alleles = pair or tuple(normalize_allele(a) for a in ALLELE_RE.findall(source))
        if not alleles:
            skipped.append(item.label)
            continue
        beads.append(BeadReading(item.label, tuple(alleles), item.mfi))
    return beads, skipped


def eplet_antibody_analysis(beads: list[BeadReading],
                            table: dict[str, frozenset[str]],
                            recipient_alleles: list[str],
                            mfi_cutoff: "int | MfiCutoffs" = DEFAULT_MFI_CUTOFF,
                            donor_alleles: list[str] | None = None) -> EpletAnalysis:
    """Candidate antibody eplets from a full SAB panel (see section notes)."""
    result = EpletAnalysis(mfi_cutoff)
    cutoffs = as_cutoffs(mfi_cutoff)

    self_eplets: set[str] = set()
    for allele in recipient_alleles:
        if "*" not in allele:
            continue
        eplets = eplets_of(allele, table)
        if eplets is None:
            result.self_missing.append(normalize_allele(allele))
        else:
            self_eplets |= eplets

    usable: list[BeadReading] = []
    for bead in beads:
        sets = [eplets_of(a, table) for a in bead.alleles]
        if any(e is None for e in sets):
            result.no_data.append(bead.label)
            continue
        bead.eplets = frozenset().union(*sets)
        bead.hla_class = _gene_class(bead.alleles[0])
        usable.append(bead)

    for hla_class in ("I", "II"):
        panel = [b for b in usable if b.hla_class == hla_class]
        positive = [b for b in panel if cutoffs.positive(bead_spec(b), b.mfi)]
        negative = [b for b in panel if not cutoffs.positive(bead_spec(b), b.mfi)]
        found: dict[str, EpletCandidate] = {}
        for bead in positive:
            for eplet in bead.eplets - self_eplets:
                cand = found.setdefault(eplet, EpletCandidate(
                    eplet, hla_class, [], [], bead.mfi))
                cand.positive_beads.append(bead.label)
                cand.min_mfi = min(cand.min_mfi, bead.mfi)
        for cand in found.values():
            cand.negative_beads = [b.label for b in negative if cand.eplet in b.eplets]

        # Fewest consistent eplets covering the positives (greedy set cover).
        uncovered = {b.label for b in positive}
        pool = [c for c in found.values() if c.consistent]
        while uncovered:
            best = max(pool, default=None, key=lambda c: (
                len(uncovered & set(c.positive_beads)), len(c.positive_beads), c.min_mfi))
            if best is None or not uncovered & set(best.positive_beads):
                break
            best.explains = True
            uncovered -= set(best.positive_beads)
            pool.remove(best)
        result.unexplained += [b.label for b in positive if b.label in uncovered]
        result.candidates += sorted(found.values(), key=lambda c: (
            not c.explains, not c.consistent, -len(c.positive_beads), c.eplet))

    # Donor: which antibody eplets does the donor carry?
    if donor_alleles:
        targets = {(c.hla_class, c.eplet): c for c in result.candidates if c.consistent}
        for allele in donor_alleles:
            if "*" not in allele:
                result.donor_no_data.append(allele)       # serology: no eplets
                continue
            eplets = eplets_of(allele, table)
            if eplets is None:
                result.donor_no_data.append(normalize_allele(allele))
                continue
            klass = _gene_class(allele)
            for eplet in sorted(eplets):
                cand = targets.get((klass, eplet))
                if cand:
                    result.donor_hits.append(
                        (normalize_allele(allele), eplet, cand.positive_beads))
    return result


# ---------------------------------------------------------------------------
# 3c. Donor/recipient typing comparison (match grade, direction, haplotypes)
# ---------------------------------------------------------------------------
#
# Solid organ and haematopoietic cell transplant ask different questions of
# the same two typings:
#
#   SOLID ORGAN  - one direction only. The recipient's immune system meets the
#                  graft (host-versus-graft). Counted as antigen mismatches,
#                  classically 0-6 over A, B and DR.
#   HSCT         - both directions. The graft contains a donor immune system,
#                  so recipient alleles foreign to the DONOR (graft-versus-host)
#                  drive GVHD, while donor alleles foreign to the RECIPIENT
#                  drive rejection / graft failure. Counted allele-level as
#                  8/8, 10/10 or 12/12.
#
# Those two directions are not symmetric. With a homozygous party a mismatch
# exists in one direction only — the classic unidirectional mismatch that a
# single "mismatch count" hides.

SOT_LOCI = ("A", "B", "DRB1")
SOT_LOCI_EXTENDED = ("A", "B", "C", "DRB1", "DQB1")
HSCT_LOCI_8 = ("A", "B", "C", "DRB1")
HSCT_LOCI_10 = HSCT_LOCI_8 + ("DQB1",)
HSCT_LOCI_12 = HSCT_LOCI_10 + ("DPB1",)

# How many haplotypes a relationship is expected to share, for a consistency
# check. A parent and child share exactly one by descent; siblings may share
# 0, 1 or 2. None means "no fixed expectation".
RELATIONSHIP_EXPECTATION: dict[str, tuple[int, ...] | None] = {
    "unrelated": None,
    "sibling": (0, 1, 2),
    "parent": (1,),
    "child": (1,),
    "identical twin": (2,),
    "other relative": None,
}


@dataclass
class LocusComparison:
    gene: str                      # "A", "DRB1", ...
    recipient: list[str]
    donor: list[str]
    shared: list[str]
    hvg: list[str]                 # donor alleles the recipient lacks
    gvh: list[str]                 # recipient alleles the donor lacks
    typed: bool = True

    @property
    def matched(self) -> int:
        return len(self.shared)

    @property
    def direction(self) -> str:
        if not self.typed:
            return "not typed"
        if not self.hvg and not self.gvh:
            return "matched"
        if self.hvg and self.gvh:
            return "bidirectional"
        return "HvG only" if self.hvg else "GvH only"


@dataclass
class MatchScore:
    comparisons: list[LocusComparison] = field(default_factory=list)
    level: str = "allele"                 # "allele" | "antigen"
    untyped: list[str] = field(default_factory=list)

    @property
    def scored(self) -> list[LocusComparison]:
        return [c for c in self.comparisons if c.typed]

    @property
    def matched(self) -> int:
        return sum(c.matched for c in self.scored)

    @property
    def total(self) -> int:
        return 2 * len(self.scored)

    @property
    def hvg_mismatches(self) -> int:
        return sum(len(c.hvg) for c in self.scored)

    @property
    def gvh_mismatches(self) -> int:
        return sum(len(c.gvh) for c in self.scored)

    @property
    def label(self) -> str:
        return f"{self.matched}/{self.total}"

    @property
    def unidirectional(self) -> list[LocusComparison]:
        return [c for c in self.scored if c.direction in ("HvG only", "GvH only")]


@dataclass
class HaplotypeAssessment:
    shared_per_gene: dict[str, int] = field(default_factory=dict)
    haplotypes_shared: int | None = None      # 2, 1, 0, or None if unclear
    summary: str = ""
    consistent: bool | None = None            # vs the stated relationship
    notes: list[str] = field(default_factory=list)


def allele_gene(allele: str) -> str | None:
    """'DRB1*03:01' -> 'DRB1';  'A*02:01' -> 'A'."""
    name = normalize_allele(allele)
    gene = name.split("*", 1)[0]
    return gene if gene in _GENE_TO_LOCUS else None


def _alleles_for(alleles: list[str], gene: str, level: str) -> list[str]:
    """The party's two typings at one gene, as alleles or as antigens.

    A single reported allele is read as homozygous, which is the convention
    and also what makes unidirectional mismatches come out right.
    """
    if level == "antigen":
        # Serology-only typings (a UNet donor) count at the antigen level.
        found = [a for a in alleles if typing_gene(a) == gene]
    else:
        found = [normalize_allele(a) for a in alleles if allele_gene(a) == gene]
    if level == "antigen":
        converted = []
        for allele in found:
            antigen = allele_to_serology(allele).antigen
            if antigen is not None:
                converted.append(antigen)
        found = converted
    found = list(dict.fromkeys(found))
    if len(found) == 1:
        found = found * 2                 # homozygous
    return found[:2]


def compare_typing(donor: Donor,
                   recipient: Recipient,
                   genes: tuple[str, ...] = HSCT_LOCI_10,
                   level: str = "allele") -> MatchScore:
    """Compare two typings gene by gene, in both directions.

    HvG = donor alleles the recipient does not have (rejection direction).
    GvH = recipient alleles the donor does not have (GVHD direction).
    """
    score = MatchScore(level=level)
    for gene in genes:
        recipient_alleles = _alleles_for(recipient.alleles, gene, level)
        donor_alleles = _alleles_for(donor.alleles, gene, level)
        if not recipient_alleles or not donor_alleles:
            score.comparisons.append(
                LocusComparison(gene, recipient_alleles, donor_alleles,
                                [], [], [], typed=False))
            score.untyped.append(gene)
            continue

        # Matched POSITIONS drive the x/10 grade, so a homozygous party that
        # covers one of two donor alleles scores 1 of 2 at this gene.
        remaining = list(recipient_alleles)
        shared: list[str] = []
        for allele in donor_alleles:
            if allele in remaining:
                remaining.remove(allele)
                shared.append(allele)

        # DIRECTION is about what each immune system can see, so it compares
        # distinct alleles. A recipient homozygous for an allele the donor also
        # carries presents nothing foreign to the donor: GvH is zero, however
        # many copies sit in the typing.
        recipient_set, donor_set = set(recipient_alleles), set(donor_alleles)
        hvg = sorted(donor_set - recipient_set)
        gvh = sorted(recipient_set - donor_set)
        score.comparisons.append(
            LocusComparison(gene, recipient_alleles, donor_alleles,
                            shared, hvg, gvh))
    return score


def assess_haplotypes(score: MatchScore,
                      relationship: str = "unrelated") -> HaplotypeAssessment:
    """Infer how many haplotypes the pair appears to share.

    This is INFERENCE from two genotypes, not phasing. True haplotypes need a
    family study: segregation through parents and siblings. Two people sharing
    one allele per locus look haploidentical whether or not those alleles sit
    on one inherited haplotype.
    """
    assessment = HaplotypeAssessment()
    scored = score.scored
    if not scored:
        assessment.summary = "No locus typed in both parties."
        return assessment

    assessment.shared_per_gene = {c.gene: c.matched for c in scored}
    counts = list(assessment.shared_per_gene.values())

    if all(n == 2 for n in counts):
        assessment.haplotypes_shared = 2
        assessment.summary = ("Genotypically identical across the typed loci — "
                              "consistent with two shared haplotypes.")
    elif all(n >= 1 for n in counts):
        assessment.haplotypes_shared = 1
        assessment.summary = ("One allele shared at every typed locus — "
                              "consistent with one shared haplotype "
                              "(haploidentical).")
    else:
        assessment.haplotypes_shared = 0
        zero = [gene for gene, n in assessment.shared_per_gene.items() if n == 0]
        assessment.summary = ("No shared allele at " + ", ".join(zero)
                              + " — no single haplotype is shared across all loci.")

    expectation = RELATIONSHIP_EXPECTATION.get(relationship)
    if expectation is not None and assessment.haplotypes_shared is not None:
        assessment.consistent = assessment.haplotypes_shared in expectation
        if not assessment.consistent:
            assessment.notes.append(
                f"Sharing {assessment.haplotypes_shared} haplotype(s) is not "
                f"expected for a stated {relationship}. Check the relationship, "
                "the sample identity, and consider recombination.")

    if relationship == "unrelated" and assessment.haplotypes_shared == 2:
        assessment.notes.append(
            "An unrelated pair matching at every allele is possible but "
            "uncommon; confirm sample identity.")

    assessment.notes.append(
        "Haplotype sharing here is inferred from two genotypes. Confirming it "
        "requires a family study.")
    return assessment


def interpret(result: CrossmatchResult,
              score: MatchScore,
              transplant: str = "solid_organ",
              relationship: str = "unrelated",
              haplotypes: HaplotypeAssessment | None = None,
              eplets: EpletMismatchResult | None = None) -> list[str]:
    """Plain-language interpretation lines for the report.

    General, well-established principles only. The transplant team decides;
    nothing here is a clinical recommendation.
    """
    lines: list[str] = []

    # --- the crossmatch itself --------------------------------------------
    if result.result == "POSITIVE":
        strongest = max(h.mfi for h in result.hits)
        targets = ", ".join(sorted({h.donor_antigen for h in result.hits}))
        lines.append(
            f"Virtual crossmatch POSITIVE against {targets} "
            f"(strongest MFI {strongest}). Donor-specific antibody is present.")
        if transplant == "hsct":
            lines.append(
                "In HSCT, donor-specific antibody is a recognised risk factor "
                "for primary graft failure, particularly with haploidentical, "
                "cord blood and mismatched unrelated grafts. Selecting another "
                "donor, or desensitisation where none is available, is the "
                "usual consideration.")
        else:
            lines.append(
                "In solid organ transplant this predicts a positive physical "
                "crossmatch and carries a risk of hyperacute or early "
                "antibody-mediated rejection. Confirm by physical crossmatch "
                "per local policy before any decision.")
    elif result.unmapped_alleles:
        lines.append(
            "Crossmatch INDETERMINATE: part of the donor typing could not be "
            "converted to serologic antigens, so it was never compared. Treat "
            "as unresolved, not as compatible.")
    else:
        lines.append(
            "No donor-specific antibody above the cutoff. A virtual crossmatch "
            "predicts; it does not replace a physical crossmatch where policy "
            "requires one.")
    if result.borderline_hits:
        names = ", ".join(sorted({f"anti-{vendor_name(h.matched_specificity)} ({h.mfi})"
                                  for h in result.borderline_hits}))
        lines.append(
            f"Borderline DSA: {names} is only just above its cutoff. The call "
            "stands; consider repeat testing or a cell-based crossmatch per "
            "local policy before relying on it either way.")
    if result.near_cutoff:
        names = ", ".join(sorted({f"anti-{vendor_name(h.matched_specificity)} ({h.mfi}) "
                                  f"vs donor {h.donor_antigen}" for h in result.near_cutoff}))
        lines.append(
            f"Donor-specific antibody just UNDER the cutoff: {names}. Not called "
            "positive, but not clearly absent either; review before calling the "
            "crossmatch compatible.")

    # --- match grade -------------------------------------------------------
    if score.scored:
        loci = ", ".join(c.gene for c in score.scored)
        if transplant == "hsct":
            lines.append(
                f"Allele-level match grade {score.label} over {loci}. "
                f"Graft-versus-host direction: {score.gvh_mismatches} mismatch(es); "
                f"host-versus-graft direction: {score.hvg_mismatches}.")
            if score.gvh_mismatches:
                lines.append(
                    "Mismatch in the graft-versus-host direction is the one "
                    "associated with acute GVHD risk.")
            if score.hvg_mismatches:
                lines.append(
                    "Mismatch in the host-versus-graft direction is associated "
                    "with graft rejection and failure.")
            for comparison in score.unidirectional:
                other = ("recipient" if comparison.direction == "HvG only"
                         else "donor")
                lines.append(
                    f"{comparison.gene} is mismatched in one direction only "
                    f"({comparison.direction}), because the {other} is "
                    "homozygous there. A single mismatch count would hide this.")
        else:
            # Solid organ is reported as a mismatch count, not as a match
            # grade: "2 MM" over A, B, DR, counting donor antigens the
            # recipient lacks. Quoting both conventions at once reads as a
            # contradiction, so only the one in use is stated.
            lines.append(
                f"{score.hvg_mismatches} of {2 * len(score.scored)} possible "
                f"antigen mismatch(es) over {loci}, counting donor antigens "
                "the recipient lacks — the host-versus-graft direction, which "
                "is the one that matters for a solid organ graft.")
    if score.untyped:
        lines.append(
            "Not typed in both parties, so excluded from the score: "
            + ", ".join(score.untyped) + ".")

    # --- relationship ------------------------------------------------------
    if haplotypes and haplotypes.summary:
        lines.append(haplotypes.summary)
    if relationship == "unrelated" and transplant == "hsct":
        lines.append(
            "Unrelated donor: allele-level matching at A, B, C and DRB1 (8/8) "
            "is the usual minimum standard, with DQB1 for 10/10. DPB1 is "
            "frequently mismatched and is assessed for permissiveness rather "
            "than simple identity.")

    # --- eplet load (solid organ) -----------------------------------------
    if eplets and transplant == "solid_organ":
        high = [l.locus for l in eplets.loci if l.risk == "high"]
        if high:
            lines.append(
                "High eplet mismatch load at " + ", ".join(high)
                + " — associated with de novo DSA formation, independent of "
                  "the antigen mismatch count.")

    lines.append(
        "Interpretation support only. Reference tables here are illustrative "
        "subsets and thresholds are not locally validated; the transplant team "
        "decides.")
    return lines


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


# ---------------------------------------------------------------------------
# 4b. Tabular import (Luminex SAB exports, LIS extracts)
# ---------------------------------------------------------------------------
#
# Vendor exports disagree on column names and carry different amounts of
# preamble, so rather than one parser per vendor there are two passes:
#
#   1. HEADER pass  - find a header row using a synonym list, then read the
#                     specificity and MFI columns under it.
#   2. SCAN pass    - if no header is recognised, look at every row for an
#                     HLA-shaped token sitting next to a number.
#
# Rows that cannot be read are returned as `skipped`, never dropped: a
# silently missing antibody turns a positive crossmatch into a negative one.
#
# Identifiers are deliberately not extracted. A real LIS report carries
# patient name / MRN / DOB, and this module has no reason to touch them.

SPECIFICITY_HEADERS = (
    "specificity", "specificities", "antigen", "antigens", "antibody", "bead",
    "bead specificity", "allele", "hla", "target", "reactivity",
)
MFI_HEADERS = (
    "normalized mfi", "normalised mfi", "adjusted mfi", "trimmed mean",
    "nc adjusted", "baseline", "mfi", "nbg", "raw", "mean", "value",
)

_ALLELE_PAT = r"(?:A|B|C|DRB[1345]|DQA1|DQB1|DPA1|DPB1)\*\d{2,4}(?::\d{2,3})+[A-Z]?"
# A column that gives the molecular name beside the serologic one.
MOLECULAR_HEADERS = ("molecular", "molecular name", "allele name")
_ANTIGEN_PAT = r"(?:Cw|DRB[345]|DR|DQA|DQ|DPB|DPA|DP|A|B|C)\d{1,3}"
ALLELE_RE = re.compile(_ALLELE_PAT, re.IGNORECASE)
# A cell that is *entirely* one specificity (optionally "HLA-" prefixed).
_ONE_SPEC = rf"(?:HLA-)?(?:{_ALLELE_PAT}|{_ANTIGEN_PAT})"
# One specificity, or a DQ/DP heterodimer bead: "DQA1*05:01/DQB1*02:01".
_SPEC_OR_DIMER = rf"{_ONE_SPEC}(?:\s*[/,+]\s*{_ONE_SPEC})?"
# Serology with its molecular name, either way round: "B52 (B*52:01)" or
# "B*52:01 (B52)".
_SERO = rf"(?:HLA-)?({_ANTIGEN_PAT})"
_MOL = rf"(?:HLA-)?({_ALLELE_PAT})"
_SERO_FIRST_RE = re.compile(rf"^{_SERO}\s*[(\[]?\s*{_MOL}\s*[)\]]?$", re.IGNORECASE)
# Serology with a DQ/DP bead's two chains: "DQ2 (DQA1*05:01/DQB1*02:01)".
_DIMER = rf"(?:HLA-)?{_ALLELE_PAT}\s*[/,+]\s*(?:HLA-)?{_ALLELE_PAT}"
_SERO_DIMER_RE = re.compile(rf"^{_SERO}\s*[(\[]?\s*({_DIMER})\s*[)\]]?$", re.IGNORECASE)
_MOL_FIRST_RE = re.compile(rf"^{_MOL}\s*[(\[]?\s*{_SERO}\s*[)\]]?$", re.IGNORECASE)
SPEC_CELL_RE = re.compile(
    rf"^(?:{_SPEC_OR_DIMER}"
    rf"|(?:HLA-)?{_ANTIGEN_PAT}\s*[(\[]?\s*(?:HLA-)?{_ALLELE_PAT}\s*[)\]]?"
    rf"|(?:HLA-)?{_ALLELE_PAT}\s*[(\[]?\s*(?:HLA-)?{_ANTIGEN_PAT}\s*[)\]]?"
    rf"|(?:HLA-)?{_ANTIGEN_PAT}\s*[(\[]?\s*{_DIMER}\s*[)\]]?)$",
    re.IGNORECASE)


def split_serology_allele(cell: str) -> tuple[str, str] | None:
    """'B52 (B*52:01:01)' or 'B*52:01 (B52)' -> ('B52', 'B*52:01'); else None."""
    text = cell.strip()
    m = _SERO_DIMER_RE.match(text)
    if m and heterodimer(m.group(2)):
        return normalize_specificity(m.group(1)), "/".join(heterodimer(m.group(2)))
    m = _SERO_FIRST_RE.match(text)
    if m:
        return normalize_specificity(m.group(1)), two_field(m.group(2))
    m = _MOL_FIRST_RE.match(text)
    if m:
        return normalize_specificity(m.group(2)), two_field(m.group(1))
    return None


# A 96-well plate position. Collides with serologic names (A1, B12), so a
# column made only of these is a well column, not a specificity column.
WELL_RE = re.compile(r"[A-H](?:[1-9]|1[0-2])", re.IGNORECASE)


@dataclass
class ImportedAntibody:
    specificity: str
    mfi: int
    source_row: int           # 1-based row number in the uploaded file
    molecular: str = ""       # 2-field allele when the report gives one

    @property
    def label(self) -> str:
        """'B52 (B*52:01)' when the molecular name is known, else 'B52'."""
        if self.molecular and self.molecular != self.specificity:
            return f"{self.specificity} ({self.molecular})"
        return self.specificity


@dataclass
class SkippedRow:
    source_row: int
    content: str
    reason: str


@dataclass
class AntibodyImport:
    antibodies: list[ImportedAntibody] = field(default_factory=list)
    skipped: list[SkippedRow] = field(default_factory=list)
    method: str = "none"              # "header" | "scan" | "none"
    columns: tuple[str, str] | None = None   # detected (specificity, mfi) headers

    def to_results(self) -> list[AntibodyResult]:
        return [AntibodyResult(a.specificity, a.mfi) for a in self.antibodies]


def _cell(value: object) -> str:
    return "" if value is None else str(value).strip()


def parse_mfi(text: str) -> int | None:
    """'11,200' / '11200.0' / ' 11200 ' -> 11200; anything else -> None."""
    cleaned = text.replace(",", "").replace(" ", "").strip()
    if not cleaned:
        return None
    try:
        return int(round(float(cleaned)))
    except ValueError:
        return None


def sniff_rows(text: str) -> list[list[str]]:
    """Split delimited text (comma, semicolon, tab or pipe) into rows."""
    sample = "\n".join(text.splitlines()[:20])
    try:
        dialect = csv.Sniffer().sniff(sample, delimiters=",;\t|")
        delimiter = dialect.delimiter
    except csv.Error:
        # Sniffing fails on single-column or ragged files; pick the most common.
        counts = {d: sample.count(d) for d in ",;\t|"}
        delimiter = max(counts, key=counts.get) if any(counts.values()) else ","
    return [list(row) for row in csv.reader(io.StringIO(text), delimiter=delimiter)]


def rows_from_positions(words: list[tuple[float, float, float, str]],
                        line_tolerance: float = 3.0,
                        column_gap: float = 7.0) -> list[list[str]]:
    """Positioned words -> table rows.

    A PDF has no table; it has text at coordinates. Words sharing a baseline
    form a row, and a horizontal gap wider than `column_gap` starts a new cell.
    Kept free of any PDF library so it stays testable on plain tuples.

    Each word is (x0, x1, top, text).
    """
    return [[text for _, text in row]
            for row in cells_from_positions(words, line_tolerance, column_gap)]


def cells_from_positions(words: list[tuple[float, float, float, str]],
                         line_tolerance: float = 3.0,
                         column_gap: float = 7.0) -> list[list[tuple[float, str]]]:
    """Like rows_from_positions, but each cell keeps its horizontal centre.

    Column position is what tells a DRB4 cell from a DQB1 cell when the empty
    DRB3 cell between them has no text at all.
    """
    rows: list[list[tuple[float, str]]] = []
    for _, group in sorted(_group_by_line(words, line_tolerance).items()):
        group.sort(key=lambda w: w[0])
        cells: list[list] = []              # [x0, x1, text]
        for x0, x1, _, text in group:
            if cells and x0 - cells[-1][1] <= column_gap:
                cells[-1][1], cells[-1][2] = x1, f"{cells[-1][2]} {text}"
            else:
                cells.append([x0, x1, text])
        if any(c[2].strip() for c in cells):
            rows.append([((c[0] + c[1]) / 2, c[2]) for c in cells])
    return rows


def _group_by_line(words: list[tuple[float, float, float, str]],
                   tolerance: float) -> dict[float, list[tuple[float, float, float, str]]]:
    lines: dict[float, list[tuple[float, float, float, str]]] = {}
    for word in sorted(words, key=lambda w: w[2]):
        top = word[2]
        key = next((k for k in lines if abs(k - top) <= tolerance), top)
        lines.setdefault(key, []).append(word)
    return lines


def _header_index(cells: list[str], synonyms: tuple[str, ...]) -> int | None:
    """Column matching a synonym, scanning SYNONYMS in priority order.

    Priority is by synonym, not by column position: a report with columns
    "Bead | Specificity | MFI" must resolve to Specificity, even though the
    weaker synonym "bead" sits in an earlier column.
    """
    for synonym in synonyms:                  # ordered: most specific first
        for index, cell in enumerate(cells):
            if cell == synonym:
                return index
    for synonym in synonyms:
        for index, cell in enumerate(cells):
            if synonym in cell:
                return index
    return None


def _matches(cell: str, synonyms: tuple[str, ...]) -> bool:
    return any(synonym in cell for synonym in synonyms)


def _header_pairs(cells: list[str]) -> list[tuple[int, int, int | None]]:
    """(specificity, MFI, molecular-or-None) column groups in a header row.

    One group for a plain export. An LIS report can print Class I and Class II
    side by side ("Antibody Class I | MFI Class I | Antibody Class II | MFI
    Class II"); reading only the first pair would drop every class II antibody
    without a trace, so each MFI column gets the specificity column before it.
    Several groups are used only when EVERY MFI column has one — a "Raw MFI |
    Normalized MFI" export is still one specificity and one MFI.
    """
    mfi_cols = [i for i, c in enumerate(cells)
                if c and _matches(c, MFI_HEADERS) and not _matches(c, SPECIFICITY_HEADERS)]
    groups: list[tuple[int, int, int | None]] = []
    start = 0
    for mfi_col in mfi_cols:
        segment = [c if not _matches(c, MOLECULAR_HEADERS) else ""
                   for c in cells[start:mfi_col]]
        spec = _header_index(segment, SPECIFICITY_HEADERS)
        if spec is None:
            groups = []
            break
        molecular = next((start + i for i, c in enumerate(cells[start:mfi_col])
                          if c and _matches(c, MOLECULAR_HEADERS)), None)
        groups.append((start + spec, mfi_col, molecular))
        start = mfi_col + 1
    if len(groups) >= 2:
        return groups
    spec_col = _header_index(cells, SPECIFICITY_HEADERS)
    mfi_col = _header_index(cells, MFI_HEADERS)
    if spec_col is None or mfi_col is None or spec_col == mfi_col:
        return []
    molecular = next((i for i, c in enumerate(cells)
                      if c and i not in (spec_col, mfi_col)
                      and _matches(c, MOLECULAR_HEADERS)), None)
    return [(spec_col, mfi_col, molecular)]


def align_rows_to_header(rows: list[list[tuple[float, str]]]) -> list[list[str]]:
    """Positioned PDF cells -> rows whose cells sit under the right header.

    A text-only PDF has no empty cells, and two tables printed side by side
    may not share a baseline, so a row's 1st cell can belong to column 3.
    Under a recognised header row each cell goes to the header column whose
    centre is nearest; rows before any header are returned as they are.
    """
    out: list[list[str]] = []
    header_x: list[float] | None = None
    for row in rows:
        cells = [text for _, text in row]
        if _header_pairs([c.strip().lower() for c in cells]):
            header_x = [x for x, _ in row]
            out.append(cells)
            continue
        if header_x is None:
            out.append(cells)
            continue
        aligned = [""] * len(header_x)
        for x, text in row:
            col = min(range(len(header_x)), key=lambda i: abs(header_x[i] - x))
            aligned[col] = f"{aligned[col]} {text}".strip()
        out.append(aligned)
    return out


def parse_antibody_table(rows: list[list[str]],
                         mfi_cutoff: "int | MfiCutoffs | None" = None) -> AntibodyImport:
    """Pull (specificity, MFI) pairs out of a Luminex/LIS table.

    With `mfi_cutoff`, only specificities at or above it are returned — the
    "import the positives only" case. Everything below is still reported in
    `skipped`, so nothing disappears without a trace.
    """
    report = AntibodyImport()

    def consider(spec_text: str, mfi_text: str, line: int, raw: str,
                 molecular_text: str = "") -> None:
        spec = re.sub(r"^HLA-", "", spec_text.strip(), flags=re.IGNORECASE)
        mfi = parse_mfi(mfi_text)
        if not spec:
            return
        molecular = ""
        both = split_serology_allele(spec)
        if both:
            spec, molecular = both
        elif heterodimer(molecular_text):
            molecular = "/".join(heterodimer(molecular_text))
        elif ALLELE_RE.fullmatch(molecular_text.strip()):
            molecular = two_field(molecular_text)
        if mfi is None:
            report.skipped.append(SkippedRow(line, raw, f"Unreadable MFI: {mfi_text!r}"))
            return
        if mfi_cutoff is not None and not as_cutoffs(mfi_cutoff).positive(spec, mfi):
            report.skipped.append(SkippedRow(
                line, raw, f"Below cutoff (MFI {mfi} < {as_cutoffs(mfi_cutoff).for_spec(spec)})"))
            return
        report.antibodies.append(
            ImportedAntibody(normalize_specificity(spec), mfi, line, molecular))

    # --- pass 1: header row ------------------------------------------------
    # An LIS report puts the table under a page of preamble, so look further
    # down than a plain export would need.
    for index, row in enumerate(rows[:200]):
        cells = [_cell(c).lower() for c in row]
        if not any(cells):
            continue
        groups = _header_pairs(cells)
        if not groups:
            continue

        data = rows[index + 1:]
        # A header can still be read wrong (a "Bead" column of numbers looks
        # like a column of anything). Confirm the columns actually hold
        # specificities before trusting them; otherwise fall through to the scan.
        sample = [_cell(r[g[0]]) for r in data[:12] for g in groups if g[0] < len(r)]
        sample = [c for c in sample if c]
        if sample and not any(SPEC_CELL_RE.match(c) for c in sample):
            continue                          # a prose line, not the header

        report.method = "header"
        report.columns = (" + ".join(_cell(row[g[0]]) for g in groups),
                          " + ".join(_cell(row[g[1]]) for g in groups))

        def at(cells: list[str], col: int | None) -> str:
            return cells[col] if col is not None and col < len(cells) else ""

        for offset, data_row in enumerate(data, start=index + 2):
            cells = [_cell(c) for c in data_row]
            if not any(cells):
                continue
            raw = " | ".join(c for c in cells if c)
            for spec_col, mfi_col, mol_col in groups:
                spec, mfi = at(cells, spec_col), at(cells, mfi_col)
                if not spec or not SPEC_CELL_RE.match(spec):
                    # Prose around the table (titles, "Reviewed by: ...") is not
                    # a failed row; only flag it when it carries a number we ignored.
                    if parse_mfi(mfi) is not None:
                        report.skipped.append(
                            SkippedRow(offset, raw, f"Not a specificity: {spec!r}"))
                    continue
                consider(spec, mfi, offset, raw, at(cells, mol_col))
        return report

    # --- pass 2: scan, deciding the columns once for the whole file --------
    # Choosing per row goes wrong on a plate well ("B1"), which has the same
    # shape as a serologic antigen. Columns are consistent, single cells aren't.
    report.method = "scan"
    width = max((len(r) for r in rows), default=0)
    allele_votes = [0] * width
    spec_votes = [0] * width
    mfi_votes = [0] * width
    well_only = [True] * width
    for row in rows:
        for index in range(min(len(row), width)):
            cell = _cell(row[index])
            if not cell:
                continue
            if ALLELE_RE.fullmatch(re.sub(r"^HLA-", "", cell, flags=re.IGNORECASE)):
                allele_votes[index] += 1
            if SPEC_CELL_RE.match(cell):
                spec_votes[index] += 1
            if parse_mfi(cell) is not None:
                mfi_votes[index] += 1
            if not WELL_RE.fullmatch(cell):
                well_only[index] = False

    def pick(votes: list[int], exclude: int | None = None) -> int | None:
        best, best_count = None, 0
        for index, count in enumerate(votes):
            if index == exclude or count == 0 or well_only[index]:
                continue
            if count > best_count:
                best, best_count = index, count
        return best

    # An allele column is unambiguous, so it wins over a serologic one.
    spec_col = pick(allele_votes) if any(allele_votes) else pick(spec_votes)
    mfi_col = pick(mfi_votes, exclude=spec_col)
    if spec_col is None or mfi_col is None:
        report.method = "none"
        return report

    for line, row in enumerate(rows, start=1):
        cells = [_cell(c) for c in row]
        if not any(cells):
            continue
        spec = cells[spec_col] if spec_col < len(cells) else ""
        if not SPEC_CELL_RE.match(spec):
            continue                      # preamble, titles, totals — not data
        raw = " | ".join(c for c in cells if c)
        consider(spec, cells[mfi_col] if mfi_col < len(cells) else "", line, raw)
    if not report.antibodies and not report.skipped:
        report.method = "none"
    return report


def to_serologic(specificity: str) -> str | None:
    """Allele -> its serologic equivalent; a serologic name passes through.

    None means "cannot be compared to a donor antigen". Callers must surface
    that: an allele silently left in an unacceptable-antigen list matches
    nothing, which reads as a negative crossmatch.
    """
    spec = specificity.strip()
    if not spec:
        return None
    if "*" not in spec:
        return normalize_specificity(spec)
    return allele_to_serology(spec).antigen


def antibodies_for_crossmatch(
        imported: "AntibodyImport") -> tuple[list[AntibodyResult], list[str]]:
    """Imported rows -> (crossmatch antibodies, specificities left unconverted).

    Antibodies are serologic antigens, or alleles for DQA1/DPA1/DPB1.
    """
    strongest: dict[str, int] = {}
    unconverted: list[str] = []
    for item in imported.antibodies:
        # The vendor's serologic name: the bead panel is defined in it, and
        # many more typed alleles exist than beads. A single-allele molecular
        # name is shown, never compared. The exception is a DQ/DP bead whose
        # molecular name gives BOTH chains: it is kept, and the lab's chain
        # mode (separate / complex) decides how it is read.
        if heterodimer(item.molecular):
            targets, failed = [item.molecular], []
        else:
            targets, failed = antibody_targets(item.specificity)
        if failed and item.specificity not in unconverted:
            unconverted.append(item.specificity)
        for target in targets:
            strongest[target] = max(strongest.get(target, 0), item.mfi)
    antibodies = [AntibodyResult(name, mfi) for name, mfi
                  in sorted(strongest.items(), key=lambda kv: -kv[1])]
    return antibodies, unconverted


def extract_alleles(rows: list[list[str]]) -> list[str]:
    """Every allele-shaped token in a table, in order, deduplicated.

    Works on a typing export, a report extract, or pasted text, because it
    matches the IMGT/HLA allele shape itself rather than a column position.
    """
    found: list[str] = []
    for row in rows:
        for cell in row:
            for hit in ALLELE_RE.findall(_cell(cell)):
                allele = normalize_allele(hit)
                if allele not in found:
                    found.append(allele)
    return found


# ---------------------------------------------------------------------------
# 4b. Typing reports: lab NGS table, UNet donor summary
# ---------------------------------------------------------------------------
#
# Two report shapes are recognised, tried in this order:
#
#   LAB TABLE   a grid with one column per locus ("A | B | Bw4 | Bw6 | C",
#               "DRB1 | DRB3 | ... | DPA1") and cells like "*02:01:01 (A2)".
#               Only the "*..." allele is taken; the lab's own serology in
#               brackets is ignored and recomputed from the allele, so both
#               parties are converted by the same source.
#   UNET        DonorNet "Donor Summary": locus / value pairs ("A 11  A 30",
#               "DR52 52", "DQA1 03", "DPB1 105:01"). Class I/II values are
#               serologic, DQA1/DPA1/DPB1 are molecular without "*", and some
#               labs report 2-field typing at every locus ("A 02:01").
#
# Columns are matched by POSITION (x), not by cell index: a text-only PDF
# loses empty cells (an empty DRB3 column) and would shift every later locus.

TYPING_LOCI = ("A", "B", "C", "DRB1", "DRB3", "DRB4", "DRB5",
               "DQB1", "DQA1", "DPB1", "DPA1")
_TYPING_HEADERS = {g.upper(): g for g in TYPING_LOCI}
_LAB_IGNORED_HEADERS = {"BW4", "BW6"}

# "*02:01:01", "*02:01:02G", "*51:22", "*02:01:01 (A2)" -- one allele per cell.
_LAB_CELL_RE = re.compile(
    r"^(?:HLA-)?(?:[A-Z]{1,4}\d?)?\*\s*(\d{2,4}(?::\d{2,3}){1,3}[A-Z]?)\s*(?:\([^)]*\))?$",
    re.IGNORECASE)

# UNet label -> gene. DR51/52/53 are the DRB5/DRB3/DRB4 products.
_UNET_LABELS = {"A": "A", "B": "B", "C": "C", "DR": "DRB1",
                "DR51": "DRB5", "DR52": "DRB3", "DR53": "DRB4",
                "DQ": "DQB1", "DQB1": "DQB1", "DQA1": "DQA1",
                "DPB1": "DPB1", "DPA1": "DPA1", "BW4": None, "BW6": None}
_UNET_SEROLOGY_LABEL = {"A": "A", "B": "B", "C": "Cw", "DRB1": "DR",
                        "DRB5": "DR", "DRB3": "DR", "DRB4": "DR", "DQB1": "DQ"}
_UNET_VALUE_RE = re.compile(r"^(?:\d{1,4}(?::\d{2,3}){0,3}[A-Z]?|N-?NEGATIVE|NEGATIVE|"
                            r"POSITIVE|POS|NEG)$", re.IGNORECASE)
_UNET_FILLER = {"CLASS", "I", "II"}


@dataclass
class TypingReport:
    """Typing read from one report page, grouped by gene, two entries max."""
    source: str = "none"                       # "lab table" | "UNet" | "allele scan" | "none"
    typing: dict[str, list[str]] = field(default_factory=dict)
    notes: list[str] = field(default_factory=list)

    def entries(self) -> list[str]:
        return [e for gene in TYPING_LOCI for e in self.typing.get(gene, [])]


def _add(report: TypingReport, gene: str, entry: str) -> None:
    slot = report.typing.setdefault(gene, [])
    if len(slot) >= 2:
        report.notes.append(f"{gene}: more than two typings, '{entry}' left out")
    else:
        slot.append(entry)


def parse_lab_typing_table(rows: list[list[tuple[float, str]]]) -> TypingReport:
    """Lab NGS grid -> typing. Each row is [(x_center, cell_text), ...].

    A row of locus names sets the columns; following rows are read cell by
    cell, each cell going to the header nearest in x. Cells must look like a
    single "*" allele, so prose under the table ("DPB1*02:01:02 + ...") is
    never read as a typing.
    """
    report = TypingReport(source="lab table")
    headers: list[tuple[float, str]] = []
    for row in rows:
        names = [(x, text.strip().upper()) for x, text in row if text.strip()]
        if len(names) >= 2 and all(n in _TYPING_HEADERS or n in _LAB_IGNORED_HEADERS
                                   for _, n in names):
            headers = names
            continue
        if not headers:
            continue
        for x, text in row:
            m = _LAB_CELL_RE.match(text.strip())
            if not m:
                continue
            _, header = min(headers, key=lambda h: abs(h[0] - x))
            if header in _TYPING_HEADERS:
                gene = _TYPING_HEADERS[header]
                _add(report, gene, f"{gene}*{m.group(1).upper()}")
    return report


def parse_unet_typing(lines: list[str]) -> TypingReport:
    """UNet donor summary text -> typing.

    A line is read only if it is made entirely of label/value pairs (plus the
    words CLASS I / II), so narrative text elsewhere on the page is ignored.
    "N-Negative" means the locus is not present and adds nothing.
    """
    report = TypingReport(source="UNet")
    for line in lines:
        pairs = _unet_pairs(line)
        for label, value in pairs:
            gene = _UNET_LABELS[label.upper()]
            value = value.upper()
            if gene is None or not value[0].isdigit():
                continue                       # Bw4/Bw6, Positive, N-Negative
            if ":" in value or gene not in _UNET_SEROLOGY_LABEL:
                _add(report, gene, f"{gene}*{value}")       # molecular
            else:
                _add(report, gene, _UNET_SEROLOGY_LABEL[gene] + str(int(value)))
    return report


def _unet_pairs(line: str) -> list[tuple[str, str]]:
    """Label/value pairs of a UNet line, or [] if the line is anything else.

    A label with no value (a blank homozygous column) is skipped; any token
    that is neither label nor value marks the line as prose.
    """
    tokens = [t for t in line.split() if t.upper() not in _UNET_FILLER]
    pairs: list[tuple[str, str]] = []
    i = 0
    while i < len(tokens):
        label = tokens[i]
        if label.upper() not in _UNET_LABELS:
            return []
        if i + 1 < len(tokens) and tokens[i + 1].upper() not in _UNET_LABELS:
            if not _UNET_VALUE_RE.match(tokens[i + 1]):
                return []
            pairs.append((label, tokens[i + 1]))
            i += 2
        else:
            i += 1
    return pairs


def typing_gene(entry: str) -> str | None:
    """Gene of a typing entry, molecular or serologic.

    'DRB1*04:04:01' -> 'DRB1';  'Cw12' -> 'C';  'DR52' -> 'DRB3';  'DQ2' -> 'DQB1'.
    """
    antigen = serologic_entry(entry)
    if antigen is None:
        gene = normalize_allele(entry).split("*", 1)[0]
        return gene if gene in _TYPING_HEADERS else None
    for gene, prefix in (("A", "A"), ("B", "B"), ("C", "Cw"), ("DQB1", "DQ"), ("DPB1", "DP")):
        if antigen.startswith(prefix) and antigen[len(prefix):].isdigit():
            return gene
    return {"DR51": "DRB5", "DR52": "DRB3", "DR53": "DRB4"}.get(antigen, "DRB1")


def group_typing(entries: list[str]) -> TypingReport:
    """Free-form entries (text box, allele scan) -> typing grouped by gene."""
    report = TypingReport(source="allele scan")
    for entry in entries:
        gene = typing_gene(entry)
        if gene is None:
            report.notes.append(f"'{entry}' is not a recognised HLA typing")
        else:
            _add(report, gene, entry.strip())
    return report


def parse_typing_report(row_sets: list[list[list[tuple[float, str]]]],
                        lines: list[str]) -> TypingReport:
    """One report page -> typing: lab table, then UNet, then any alleles.

    `row_sets` are alternative readings of the same page (ruled tables first,
    then word positions); the first that yields a lab table wins.
    """
    for rows in row_sets:
        report = parse_lab_typing_table(rows)
        if report.typing:
            return report
    report = parse_unet_typing(lines)
    if report.typing:
        return report
    return group_typing(extract_alleles([[line] for line in lines]))


@dataclass
class TypingPage:
    """One PDF page: its typing, plus its text for the identifier check.

    `text` lives in memory only; callers must not store or display it.
    """
    page: int
    report: TypingReport
    text: str = field(repr=False, default="")


def read_typing_pdf(data: bytes) -> list[TypingPage]:
    """PDF bytes -> one TypingPage per page. Needs pdfplumber (imported lazily)."""
    try:
        import pdfplumber
    except ImportError as exc:
        raise ValueError("Reading PDFs needs pdfplumber (pip install pdfplumber).") from exc

    pages: list[TypingPage] = []
    with pdfplumber.open(io.BytesIO(data)) as pdf:
        for number, page in enumerate(pdf.pages, start=1):
            table_rows = [[(float(i), (cell or "").replace("\n", " "))
                           for i, cell in enumerate(row)]
                          for table in page.extract_tables() for row in table]
            words = [(w["x0"], w["x1"], w["top"], w["text"])
                     for w in page.extract_words()]
            text = page.extract_text() or ""
            report = parse_typing_report(
                [table_rows, cells_from_positions(words)], text.splitlines())
            pages.append(TypingPage(number, report, text))
    if not any(p.text.strip() for p in pages):
        raise ValueError("This PDF has no text layer - it looks like a scan. OCR "
                         "would be needed, and OCR output must be checked by eye.")
    return pages


# ---------------------------------------------------------------------------
# 4c. Identifier check (in memory only)
# ---------------------------------------------------------------------------
#
# A file can hold several patients' reports. The user types the identifiers
# of the person they mean; we only SEARCH a page for what was typed. Nothing
# is extracted from the file, stored, or returned except found / not found.

def _norm_words(text: str) -> str:
    return " " + " ".join(re.findall(r"[a-z0-9]+", text.lower())) + " "


def _date_variants(value: str) -> list[str]:
    """'1990-11-02' / '11/02/1990' -> the spellings a report may use."""
    from datetime import datetime
    for fmt in ("%Y-%m-%d", "%m/%d/%Y", "%m-%d-%Y", "%Y/%m/%d", "%m/%d/%y"):
        try:
            d = datetime.strptime(value.strip(), fmt)
            break
        except ValueError:
            continue
    else:
        return [value]
    return [d.strftime("%m/%d/%Y"), f"{d.month}/{d.day}/{d.year}",
            d.strftime("%Y-%m-%d"), d.strftime("%m-%d-%Y"), d.strftime("%d-%b-%Y")]


def identifiers_found(text: str, identifiers: dict[str, str]) -> dict[str, bool]:
    """Which of the typed identifiers appear in `text` (field -> found).

    Matching ignores case and punctuation. A name needs first AND last name,
    and matches when every word of it appears ("Jane Doe" finds "DOE, JANE");
    a single word never counts. Empty fields are skipped.
    """
    haystack = _norm_words(text)
    words = set(haystack.split())
    found: dict[str, bool] = {}
    for name, value in identifiers.items():
        value = (value or "").strip()
        if not value:
            continue
        if name == "name":
            parts = _norm_words(value).split()
            found[name] = len(parts) >= 2 and all(p in words for p in parts)
        elif name == "dob":
            found[name] = any(_norm_words(v) in haystack for v in _date_variants(value))
        else:
            found[name] = _norm_words(value) in haystack
    return found


# How much has to match before a report is accepted as this person's.
IDENTIFIERS_REQUIRED = 2


def identity_confirmed(found: dict[str, bool], deceased_donor: bool = False) -> bool:
    """Lab rule: does what was found identify the person?

    Deceased donor: the UNOS donor ID alone is enough.
    Patient or living donor: at least two identifiers must match; the name
    (first + last) counts as one.
    """
    if deceased_donor:
        return found.get("unos_id", False)
    return sum(found.values()) >= IDENTIFIERS_REQUIRED


# ---------------------------------------------------------------------------
# 4c. Luminex raw data (xPONENT export) -> normalized antibody results
# ---------------------------------------------------------------------------
#
# A raw xPONENT CSV knows nothing about HLA: it reports a fluorescence value
# per BEAD REGION per well. Turning that into antibody specificities needs a
# second input, the kit's lot-specific bead map (region -> specificity), which
# ships with the kit. This module never bundles one.
#
# The arithmetic below is the published background-subtraction used by
# single-antigen bead kits. The exact value a lab reports (raw / BC / NBG) and
# its cutoff belong to that lab's SOP and the lot's IFU, not to this file.
#
#   BC (n)  = raw(n) - raw(NC bead)                     within one well
#   NBG(n)  = BC_sample(n) - BC_negative_control_serum(n)
#
# NBG subtracts the serum's own non-specific binding, which is why a negative
# control serum well has to be identified before NBG can be computed at all.

MIN_BEAD_COUNT = 100          # below this a bead region is statistically weak

NEGATIVE_CONTROL_NAMES = ("negative control", "neg control", "negative", "nc")
POSITIVE_CONTROL_NAMES = ("positive control", "pos control", "positive", "pc")
BEAD_ID_HEADERS = ("bead id", "bead region", "region", "bead", "id")

_LOCATION_RE = re.compile(r"\(\s*\d+\s*,\s*([A-H]\d{1,2})\s*\)", re.IGNORECASE)


@dataclass
class BeadMap:
    """Lot-specific bead region -> specificity, plus the control bead roles."""
    specificities: dict[int, str] = field(default_factory=dict)
    negative_control: set[int] = field(default_factory=set)
    positive_control: set[int] = field(default_factory=set)

    def role(self, bead_id: int) -> str:
        if bead_id in self.negative_control:
            return "NC"
        if bead_id in self.positive_control:
            return "PC"
        return "antigen"


@dataclass
class Well:
    location: str                                  # "A1"
    sample: str                                    # sample name as exported
    values: dict[int, float] = field(default_factory=dict)   # bead id -> value
    counts: dict[int, int] = field(default_factory=dict)


@dataclass
class LuminexRun:
    wells: list[Well] = field(default_factory=list)
    data_type: str = ""                   # the block actually used
    available: list[str] = field(default_factory=list)

    def well(self, key: str) -> Well | None:
        for w in self.wells:
            if key in (w.location, w.sample):
                return w
        return None


@dataclass
class BeadResult:
    bead_id: int
    specificity: str | None       # None when the lot map has no entry
    role: str                     # "antigen" | "NC" | "PC"
    raw: float
    bc: float | None              # background-corrected
    nbg: float | None             # normalized against a negative control serum
    count: int | None
    flags: list[str] = field(default_factory=list)

    def value(self, kind: str) -> float | None:
        return {"raw": self.raw, "bc": self.bc, "nbg": self.nbg}.get(kind)


def parse_bead_map(rows: list[list[str]]) -> BeadMap:
    """Read a lot file: one row per bead region, with its specificity."""
    bead_map = BeadMap()
    header_at = None
    id_col = spec_col = None
    for index, row in enumerate(rows[:40]):
        cells = [_cell(c).lower() for c in row]
        if not any(cells):
            continue
        id_col = _header_index(cells, BEAD_ID_HEADERS)
        spec_col = _header_index(cells, SPECIFICITY_HEADERS)
        if id_col is not None and spec_col is not None and id_col != spec_col:
            header_at = index
            break
    if header_at is None:        # no header: assume "id, specificity"
        header_at, id_col, spec_col = -1, 0, 1

    for row in rows[header_at + 1:]:
        cells = [_cell(c) for c in row]
        if len(cells) <= max(id_col, spec_col) or not any(cells):
            continue
        try:
            bead_id = int(float(cells[id_col]))
        except ValueError:
            continue
        spec = cells[spec_col]
        lowered = spec.lower()
        if any(name in lowered for name in NEGATIVE_CONTROL_NAMES):
            bead_map.negative_control.add(bead_id)
        elif any(name in lowered for name in POSITIVE_CONTROL_NAMES):
            bead_map.positive_control.add(bead_id)
        elif spec:
            bead_map.specificities[bead_id] = re.sub(
                r"^HLA-", "", spec, flags=re.IGNORECASE)
    return bead_map


def parse_xponent_csv(text: str, data_type: str | None = None) -> LuminexRun:
    """Parse an xPONENT export into one well per row of the chosen data block.

    The export is a series of blocks, each introduced by a `DataType:` line and
    laid out with bead regions as columns:

        DataType:,Median
        Location,Sample,Total Events,1,2,3,...
        1(1,A1),Patient-01,200,1234,88,...

    `Count` is read alongside, because a bead region with too few events is a
    QC failure rather than a low result.
    """
    blocks: dict[str, list[list[str]]] = {}
    order: list[str] = []
    current: str | None = None
    for row in sniff_rows(text):
        cells = [_cell(c) for c in row]
        if not any(cells):
            continue
        if cells[0].rstrip(":").strip().lower() == "datatype":
            current = next((c for c in cells[1:] if c), "Unnamed")
            blocks.setdefault(current, [])
            if current not in order:
                order.append(current)
            continue
        if current is not None:
            blocks[current].append(cells)
    if not blocks:                      # a plain table with no DataType markers
        rows = [[_cell(c) for c in row] for row in sniff_rows(text)]
        blocks, order, current = {"Median": rows}, ["Median"], "Median"

    chosen = data_type
    if chosen not in blocks:
        chosen = next((name for name in ("Median", "Net MFI", "Result", "Avg")
                       if name in blocks), order[0])

    def read_block(name: str) -> dict[str, dict[int, float]]:
        """{well location: {bead id: value}} for one block."""
        rows = blocks.get(name, [])
        out: dict[str, dict[int, float]] = {}
        header = None
        for cells in rows:
            lowered = [c.lower() for c in cells]
            if header is None:
                if any(c.startswith("location") for c in lowered):
                    header = cells
                continue
            location = _location(cells[0] if cells else "")
            if location is None:
                continue
            values: dict[int, float] = {}
            for index, head in enumerate(header):
                if index >= len(cells) or not head.strip().isdigit():
                    continue
                number = parse_mfi(cells[index])
                if number is not None:
                    values[int(head)] = float(number)
            out[location] = values
        return out

    medians = read_block(chosen)
    counts = read_block("Count") if "Count" in blocks else {}
    samples = _sample_names(blocks.get(chosen, []))

    run = LuminexRun(data_type=chosen, available=order)
    for location, values in medians.items():
        run.wells.append(Well(
            location=location,
            sample=samples.get(location, location),
            values=values,
            counts={k: int(v) for k, v in counts.get(location, {}).items()},
        ))
    return run


def _location(cell: str) -> str | None:
    """'1(1,A1)' -> 'A1';  'A1' -> 'A1';  anything else -> None."""
    match = _LOCATION_RE.search(cell)
    if match:
        return match.group(1).upper()
    cell = cell.strip().strip('"')
    return cell.upper() if WELL_RE.fullmatch(cell) else None


def _sample_names(rows: list[list[str]]) -> dict[str, str]:
    names: dict[str, str] = {}
    header = None
    for cells in rows:
        if header is None:
            if cells and cells[0].lower().startswith("location"):
                header = [c.lower() for c in cells]
            continue
        location = _location(cells[0] if cells else "")
        if location is None:
            continue
        try:
            column = header.index("sample")
        except ValueError:
            continue
        if column < len(cells) and cells[column]:
            names[location] = cells[column]
    return names


def normalize_well(run: LuminexRun,
                   sample: str,
                   bead_map: BeadMap,
                   negative_serum: str | None = None,
                   min_count: int = MIN_BEAD_COUNT) -> list[BeadResult]:
    """Background-correct one well, and normalize it if a control serum is given.

    QC problems are attached to each bead as `flags` instead of being silently
    corrected: a weak bead region and a true negative look identical in the
    number alone.
    """
    well = run.well(sample)
    if well is None:
        raise ValueError(f"No well or sample named {sample!r}.")

    control = run.well(negative_serum) if negative_serum else None
    if negative_serum and control is None:
        raise ValueError(f"No negative-control well named {negative_serum!r}.")

    def nc_value(target: Well) -> float | None:
        values = [target.values[b] for b in bead_map.negative_control
                  if b in target.values]
        return min(values) if values else None

    sample_nc = nc_value(well)
    control_nc = nc_value(control) if control else None

    results: list[BeadResult] = []
    for bead_id in sorted(well.values):
        raw = well.values[bead_id]
        role = bead_map.role(bead_id)
        specificity = bead_map.specificities.get(bead_id)
        flags: list[str] = []

        if role == "antigen" and specificity is None:
            flags.append("not in lot file")

        count = well.counts.get(bead_id)
        if count is not None and count < min_count:
            flags.append(f"low bead count ({count} < {min_count})")

        bc = None if sample_nc is None else raw - sample_nc
        if sample_nc is None:
            flags.append("no negative-control bead - BC unavailable")

        nbg = None
        if bc is not None and control is not None and control_nc is not None:
            control_raw = control.values.get(bead_id)
            if control_raw is not None:
                nbg = bc - (control_raw - control_nc)

        results.append(BeadResult(bead_id, specificity, role, raw, bc, nbg,
                                  count, flags))
    return results


@dataclass
class AntibodyCall:
    antibodies: list[AntibodyResult] = field(default_factory=list)
    unconverted: list[str] = field(default_factory=list)  # no serologic equivalent
    excluded: list[str] = field(default_factory=list)     # dropped on QC flags


def beads_to_antibodies(results: list[BeadResult],
                        value: str = "nbg",
                        cutoff: "int | MfiCutoffs" = DEFAULT_MFI_CUTOFF,
                        skip_flagged: bool = True) -> AntibodyCall:
    """Positive antigen beads -> antibody specificities, strongest value first.

    Two things are deliberately explicit rather than silent:

    * SAB beads are named as alleles (`B*07:02`) while the crossmatch compares
      serologic antigens (`B7`). An allele with no equivalent in the table is
      returned in `unconverted` — left in the list it would simply never match
      a donor antigen, which reads as a negative crossmatch.
    * A bead that failed QC is excluded, not reported: too few events and a
      true negative look the same in the number alone.
    """
    call = AntibodyCall()
    cutoffs = as_cutoffs(cutoff)
    strongest: dict[str, int] = {}
    for bead in results:
        if bead.role != "antigen" or not bead.specificity:
            continue
        if skip_flagged and bead.flags:
            call.excluded.append(f"{bead.specificity} ({'; '.join(bead.flags)})")
            continue
        number = bead.value(value)
        if number is None or not cutoffs.positive(bead.specificity, number):
            continue

        targets, failed = antibody_targets(bead.specificity)
        if failed and bead.specificity not in call.unconverted:
            call.unconverted.append(bead.specificity)
        for name in targets:
            strongest[name] = max(strongest.get(name, 0), int(round(number)))

    call.antibodies = [AntibodyResult(name, mfi)
                       for name, mfi in sorted(strongest.items(),
                                               key=lambda kv: -kv[1])]
    return call


def run_qc(results: list[BeadResult], bead_map: BeadMap) -> list[str]:
    """Run-level checks a lab would look at before trusting any result."""
    problems: list[str] = []
    if not bead_map.negative_control:
        problems.append("Lot file defines no negative-control (NC) bead.")
    positives = [b for b in results if b.role == "PC"]
    if not positives:
        problems.append("No positive-control (PC) bead found.")
    elif max(b.raw for b in positives) < 1000:
        problems.append("Positive-control signal is low - the run may have failed.")
    weak = [b for b in results if any("low bead count" in f for f in b.flags)]
    if weak:
        problems.append(f"{len(weak)} bead region(s) with too few events "
                        f"(e.g. {', '.join(str(b.bead_id) for b in weak[:5])})")
    unmapped = [b for b in results if any("not in lot file" in f for f in b.flags)]
    if unmapped:
        problems.append(f"{len(unmapped)} bead region(s) missing from the lot file - "
                        "check that the lot number matches.")
    return problems


def format_report(res: CrossmatchResult, mfi_cutoff: "int | MfiCutoffs") -> str:
    line = "=" * 60
    out = [line,
           f" VIRTUAL CROSSMATCH   donor {res.donor_id}  x  recipient {res.recipient_id}",
           line,
           f" Donor serologic type : {', '.join(res.donor_antigens)}",
           f" MFI cutoff for UA    : {mfi_cutoff}",
           f" Serology source      : {res.serology_source}",
           f" RESULT               : {res.result}"]
    if res.hits:
        out.append(" Donor-specific antibodies (DSA) detected:")
        for h in res.hits:
            out.append(f"   - donor {h.donor_antigen:<4} vs anti-{h.matched_specificity:<4}"
                       f"  MFI {h.mfi:>6}  [{h.match_level}]")
    else:
        out.append(" No donor-specific antibodies above cutoff.")
    for h in res.borderline_hits:
        out.append(f" ~ Borderline DSA (within the zone above the cutoff): "
                   f"anti-{h.matched_specificity} MFI {h.mfi}")
    for h in res.near_cutoff:
        out.append(f" ~ Just under the cutoff: donor {h.donor_antigen} vs "
                   f"anti-{h.matched_specificity} MFI {h.mfi}")
    if res.unmapped_alleles:
        out.append(f" ! Unmapped alleles (indeterminate): {', '.join(res.unmapped_alleles)}")
    for note in res.serology_notes:
        out.append(f" ! {note}")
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
# 4c. Exportable report (PDF / XML)
# ---------------------------------------------------------------------------
# One structured report, two writers. The report carries the analysis only:
# settings, typings, antibodies, results, interpretation and the reviewer's
# comment. It never carries a patient identifier (the engine never sees one),
# so an exported file is as de-identified as the inputs it was built from.

REPORT_DISCLAIMER = (
    "Virtual crossmatch prediction for review by qualified laboratory staff. "
    "It does not replace a physical crossmatch where policy requires one, and "
    "it is not a clinical decision. Patient identifiers are not included.")


def crossmatch_verdict(result: CrossmatchResult) -> str:
    """POSITIVE, INDETERMINATE or NEGATIVE.

    Any DSA makes it POSITIVE. With no DSA, an unmapped donor allele means
    part of the donor type was never compared, so the honest call is
    INDETERMINATE, never a green NEGATIVE.
    """
    if result.result == "POSITIVE":
        return "POSITIVE"
    return "INDETERMINATE" if result.unmapped_alleles else "NEGATIVE"


VERDICT_TEXT = {
    "POSITIVE": "Predicted incompatible: donor-specific antibody above the cutoff",
    "INDETERMINATE": "Part of the donor typing could not be converted to "
                     "serologic antigens, so compatibility cannot be predicted",
    "NEGATIVE": "Predicted compatible: no donor-specific antibody above the cutoff",
}


@dataclass
class ReportSection:
    key: str                       # XML element id, e.g. "dsa"
    title: str
    columns: list[str] = field(default_factory=list)
    rows: list[list[str]] = field(default_factory=list)
    notes: list[str] = field(default_factory=list)


@dataclass
class VxmReport:
    generated: str                 # ISO 8601, local time
    verdict: str
    verdict_text: str
    settings: list[tuple[str, str]]
    sections: list[ReportSection]
    interpretation: list[str]
    comments: str = ""
    disclaimer: str = REPORT_DISCLAIMER


def build_report(*,
                 result: CrossmatchResult,
                 settings: list[tuple[str, str]],
                 donor_typing: list[str],
                 recipient_typing: list[str],
                 antibodies: list[AntibodyResult],
                 mfi_cutoff: "int | MfiCutoffs",
                 score: MatchScore | None = None,
                 transplant: str = "solid_organ",
                 haplotypes: HaplotypeAssessment | None = None,
                 trace: list[TypingTrace] | None = None,
                 eplets: EpletMismatchResult | None = None,
                 antibody_eplets: EpletAnalysis | None = None,
                 interpretation: list[str] | None = None,
                 comments: str = "",
                 generated: str | None = None) -> VxmReport:
    """Collect one analysis into a VxmReport for report_to_xml / report_to_pdf."""
    from datetime import datetime
    verdict = crossmatch_verdict(result)
    sections: list[ReportSection] = []

    def typing_rows(entries: list[str]) -> list[list[str]]:
        rows = []
        for entry in entries:
            call = allele_to_serology(entry)
            rows.append([entry, call.antigen or "-", call.broad or "", call.status])
        return rows

    sections.append(ReportSection(
        "donor_typing", "Donor HLA typing",
        ["Typing", "Serology", "Broad", "Status"], typing_rows(donor_typing)))
    if recipient_typing:
        sections.append(ReportSection(
            "recipient_typing", "Recipient HLA typing",
            ["Typing", "Serology", "Broad", "Status"], typing_rows(recipient_typing)))

    cutoffs = as_cutoffs(mfi_cutoff)
    if cutoffs.per_locus:
        section = ReportSection(
            "antibodies", "Recipient antibodies (unacceptable at or above the locus cutoff)",
            ["Specificity", "MFI", "Cutoff", "Unacceptable", "Borderline"],
            [[vendor_name(a.specificity), str(a.mfi), str(cutoffs.for_spec(a.specificity)),
              "yes" if cutoffs.positive(a.specificity, a.mfi) else "",
              cutoffs.zone(a.specificity, a.mfi)]
             for a in sorted(antibodies, key=lambda a: -a.mfi)])
    else:
        section = ReportSection(
            "antibodies", f"Recipient antibodies (unacceptable at MFI >= {cutoffs.default})",
            ["Specificity", "MFI", "Unacceptable", "Borderline"],
            [[vendor_name(a.specificity), str(a.mfi),
              "yes" if cutoffs.positive(a.specificity, a.mfi) else "",
              cutoffs.zone(a.specificity, a.mfi)]
             for a in sorted(antibodies, key=lambda a: -a.mfi)])
    if cutoffs.borderline > 0:
        section.notes.append(f"Borderline zone: {cutoffs.zone_text()}. It marks beads "
                             "for review and never changes a call.")
    sections.append(section)

    borderline = {(h.donor_antigen, h.matched_specificity) for h in result.borderline_hits}
    dsa = ReportSection(
        "dsa", "Donor-specific antibodies",
        ["Donor antigen", "Antibody", "MFI", "Match", "Borderline"],
        [[h.donor_antigen, "anti-" + vendor_name(h.matched_specificity).replace("+", "/"),
          str(h.mfi), h.match_level,
          BORDERLINE_POSITIVE if (h.donor_antigen, h.matched_specificity) in borderline else ""]
         for h in result.hits])
    if not result.hits:
        dsa.notes.append("No donor-specific antibody above the cutoff.")
    for h in result.near_cutoff:
        dsa.notes.append(f"Just under the cutoff ({BORDERLINE_NEGATIVE}): donor "
                         f"{h.donor_antigen} vs anti-{vendor_name(h.matched_specificity)}"
                         f" MFI {h.mfi}")
    if result.unmapped_alleles:
        dsa.notes.append("Unmapped donor typing (indeterminate): "
                         + ", ".join(result.unmapped_alleles))
    dsa.notes.extend(result.serology_notes)
    dsa.notes.append(f"Serology source: {result.serology_source}")
    sections.append(dsa)

    if trace:
        outside = [t for t in trace if t.outside]
        section = ReportSection(
            "typing_trace", "Typing outside the G code -> serology path",
            ["Typing", "Reason", "Comparison path", "Looked up", "Antibodies"])
        for t in outside:
            for p in t.paths or [None]:
                section.rows.append([
                    t.entry, t.reason,
                    p.route if p else "-", p.via if p else "",
                    ", ".join(p.antibodies) if p and p.antibodies else "none"])
        if not outside:
            section.notes.append("Every donor typing followed the G code -> "
                                 "serology -> antibody path.")
        elif any(p.antibodies for t in outside for p in t.paths):
            section.notes.append("A path that reaches an antibody is a lead for "
                                 "review, not a call: the entry stays indeterminate.")
        sections.append(section)

    if score is not None and score.scored:
        if transplant == "hsct":
            title = (f"Allele match grade {score.label} (GvH {score.gvh_mismatches}, "
                     f"HvG {score.hvg_mismatches})")
        else:
            title = (f"Antigen mismatches {score.hvg_mismatches}/"
                     f"{2 * len(score.scored)} (donor antigens the recipient lacks)")
        section = ReportSection(
            "match", title,
            ["Locus", "Recipient", "Donor", "Shared", "HvG", "GvH", "Direction"],
            [[c.gene, " / ".join(c.recipient) or "-", " / ".join(c.donor) or "-",
              " / ".join(c.shared) or "-", ", ".join(c.hvg) or "-",
              ", ".join(c.gvh) or "-", c.direction] for c in score.comparisons])
        if score.untyped:
            section.notes.append("Not typed in both parties: " + ", ".join(score.untyped))
        if haplotypes and haplotypes.summary:
            section.notes.append(haplotypes.summary)
        sections.append(section)

    if eplets is not None:
        section = ReportSection(
            "eplet_mismatch", "Antigen vs eplet mismatch (HLAMatchmaker principle)",
            ["Locus", "Antigen MM", "Eplet MM", "Risk", "Mismatched eplets"],
            [[r.locus, str(r.antigen_mismatches), str(r.eplet_mismatches), r.risk,
              ", ".join(r.mismatched_eplets) or "-"] for r in eplets.loci])
        if eplets.unmapped_alleles:
            section.notes.append("No eplet data (indeterminate): "
                                 + ", ".join(eplets.unmapped_alleles))
        section.notes.append("Eplet table and risk cut-offs as configured; the "
                             "built-in ones are illustrative.")
        sections.append(section)

    if antibody_eplets is not None:
        section = ReportSection(
            "antibody_eplets", "Antibody epitope (eplet) analysis",
            ["Eplet", "Class", "Explains", "Positive beads", "Also on negative beads"],
            [[c.eplet, c.hla_class, "yes" if c.explains else "",
              ", ".join(c.positive_beads), ", ".join(c.negative_beads) or "-"]
             for c in antibody_eplets.candidates if c.consistent])
        if antibody_eplets.unexplained:
            section.notes.append("Positive beads not explained: "
                                 + ", ".join(antibody_eplets.unexplained))
        for allele, eplet, beads in antibody_eplets.donor_hits:
            section.notes.append(f"Donor {allele} carries {eplet} "
                                 f"(positive beads {', '.join(beads)})")
        section.notes.append("Interpretation aid for review, not a call.")
        sections.append(section)

    return VxmReport(
        generated=generated or datetime.now().astimezone().isoformat(timespec="seconds"),
        verdict=verdict,
        verdict_text=VERDICT_TEXT[verdict],
        settings=list(settings),
        sections=sections,
        interpretation=list(interpretation or []),
        comments=comments.strip())


def report_to_xml(report: VxmReport) -> bytes:
    """The report as UTF-8 XML, for an LIS or a records system."""
    import xml.etree.ElementTree as ET
    root = ET.Element("virtualCrossmatchReport",
                      {"generated": report.generated, "schemaVersion": "1"})
    settings = ET.SubElement(root, "settings")
    for name, value in report.settings:
        ET.SubElement(settings, "setting", {"name": name}).text = value
    ET.SubElement(root, "verdict", {"result": report.verdict}).text = report.verdict_text
    for section in report.sections:
        node = ET.SubElement(root, "section", {"id": section.key, "title": section.title})
        for row in section.rows:
            row_node = ET.SubElement(node, "row")
            for column, value in zip(section.columns, row):
                ET.SubElement(row_node, "field", {"name": column}).text = value
        for note in section.notes:
            ET.SubElement(node, "note").text = note
    interpretation = ET.SubElement(root, "interpretation")
    for line in report.interpretation:
        ET.SubElement(interpretation, "line").text = line
    ET.SubElement(root, "comments").text = report.comments
    ET.SubElement(root, "disclaimer").text = report.disclaimer
    ET.indent(root)
    return ET.tostring(root, encoding="utf-8", xml_declaration=True)


_VERDICT_COLOURS = {"POSITIVE": "#b3261e", "INDETERMINATE": "#9a6700",
                    "NEGATIVE": "#1e7a46"}


class _PdfKit:
    """Shared look for every PDF this module writes (needs reportlab)."""

    def __init__(self) -> None:
        try:
            from reportlab.lib import colors
            from reportlab.lib.pagesizes import A4
            from reportlab.lib.styles import ParagraphStyle, getSampleStyleSheet
            from reportlab.lib.units import mm
            from reportlab import platypus
        except ImportError as exc:
            raise RuntimeError("PDF export needs reportlab (pip install reportlab)") from exc
        from xml.sax.saxutils import escape
        self.colors, self.mm, self.A4, self.pl, self._escape = colors, mm, A4, platypus, escape
        styles = getSampleStyleSheet()
        self.title = styles["Title"]
        self.body = ParagraphStyle("body", parent=styles["BodyText"], fontSize=9, leading=12)
        self.cell = ParagraphStyle("cell", parent=self.body, fontSize=8, leading=10)
        self.head = ParagraphStyle("head", parent=self.cell, fontName="Helvetica-Bold")
        self.h2 = ParagraphStyle("h2", parent=styles["Heading2"], fontSize=12,
                                 spaceBefore=10, spaceAfter=4)
        self.width = A4[0] - 30 * mm
        self.line = colors.HexColor("#999999")
        self.shade = colors.HexColor("#eeeeee")

    def p(self, text: str, style=None):
        return self.pl.Paragraph(self._escape(text), style or self.body)

    def heading(self, text: str):
        return self.pl.Paragraph(self._escape(text), self.h2)

    def grid(self, columns: list[str], rows: list[list[str]], widths=None, extra=()):
        data = [[self.p(c, self.head) for c in columns]] + \
               [[self.p(v, self.cell) for v in r] for r in rows]
        widths = widths or [self.width / len(columns)] * len(columns)
        table = self.pl.Table(data, colWidths=widths, repeatRows=1, hAlign="LEFT")
        table.setStyle(self.pl.TableStyle([
            ("GRID", (0, 0), (-1, -1), 0.4, self.line),
            ("BACKGROUND", (0, 0), (-1, 0), self.shade),
            ("VALIGN", (0, 0), (-1, -1), "TOP"),
            ("TOPPADDING", (0, 0), (-1, -1), 2),
            ("BOTTOMPADDING", (0, 0), (-1, -1), 2), *extra]))
        return table

    def boxed(self, rows: list, colour: str, widths=None):
        table = self.pl.Table(rows, colWidths=widths or [self.width])
        table.setStyle(self.pl.TableStyle([
            ("BOX", (0, 0), (-1, -1), 1.5, self.colors.HexColor(colour)),
            ("LEFTPADDING", (0, 0), (-1, -1), 8),
            ("TOPPADDING", (0, 0), (-1, -1), 4),
            ("BOTTOMPADDING", (0, 0), (-1, -1), 6)]))
        return table

    def section(self, title: str, flowables: list) -> list:
        """A title kept with what follows it, never alone at a page foot."""
        return [self.pl.KeepTogether([self.heading(title), *flowables[:1]]), *flowables[1:]]

    def build(self, story: list, title: str, footer: str) -> bytes:
        mm, A4 = self.mm, self.A4

        def draw_footer(canvas, doc) -> None:
            canvas.saveState()
            canvas.setFont("Helvetica", 7)
            canvas.setFillColor(self.colors.HexColor("#666666"))
            canvas.drawString(15 * mm, 9 * mm, footer)
            canvas.drawRightString(A4[0] - 15 * mm, 9 * mm, f"Page {doc.page}")
            canvas.restoreState()

        buffer = io.BytesIO()
        self.pl.SimpleDocTemplate(
            buffer, pagesize=A4, leftMargin=15 * mm, rightMargin=15 * mm,
            topMargin=15 * mm, bottomMargin=17 * mm, title=title).build(
            story, onFirstPage=draw_footer, onLaterPages=draw_footer)
        return buffer.getvalue()


def report_to_pdf(report: VxmReport) -> bytes:
    """The crossmatch report as an A4 PDF (needs reportlab), built in memory."""
    kit = _PdfKit()
    colour = _VERDICT_COLOURS[report.verdict]
    verdict = kit.pl.Paragraph(report.verdict, type(kit.body)(
        "verdict", parent=kit.body, fontSize=18, leading=22, fontName="Helvetica-Bold",
        textColor=kit.colors.HexColor(colour)))
    story = [kit.pl.Paragraph("HLA Virtual Crossmatch Report", kit.title),
             kit.p(f"Generated {report.generated}"), kit.pl.Spacer(1, 6),
             kit.boxed([[verdict], [kit.p(report.verdict_text)]], colour)]
    story += kit.section("Settings", [kit.grid(
        ["Setting", "Value"], [list(s) for s in report.settings],
        [kit.width * 0.35, kit.width * 0.65])])
    for section in report.sections:
        block = [kit.grid(section.columns, section.rows)] if section.rows else []
        block += [kit.p("- " + note, kit.cell) for note in section.notes]
        story += kit.section(section.title, block or [kit.p("-")])
    story += kit.section("Interpretation",
                         [kit.p("- " + line) for line in report.interpretation] or [kit.p("-")])
    story += kit.section("Reviewer comments", [kit.p(report.comments or "None.")])
    story += [kit.pl.Spacer(1, 10), kit.p(report.disclaimer, kit.cell)]
    return kit.build(story, "HLA Virtual Crossmatch Report",
                     f"HLA virtual crossmatch - {report.verdict} - generated {report.generated}")


# --- HLA typing report (one party) ----------------------------------------------
# Unlike the crossmatch export, this is the lab's own document for ONE person,
# so it MAY carry identifiers — but only the ones the user typed and chose to
# print, passed in by the caller. Nothing is read from a file or kept.

TYPING_REPORT_DISCLAIMER = (
    "Generated from the typing entered in the HLA virtual crossmatch tool. "
    "Serology, G and P groups follow the serology source listed above. "
    "For review and sign-out by qualified laboratory staff.")


@dataclass
class TypingReportRow:
    locus: str
    entry: str                     # "" for a second position not reported
    g_group: str
    p_group: str
    serology: str
    note: str = ""


@dataclass
class HlaTypingReport:
    party: str                     # "Donor" | "Recipient"
    generated: str
    settings: list[tuple[str, str]]
    rows: list[TypingReportRow]
    ambiguities: list[TypingGroups]
    identification: list[tuple[str, str]] = field(default_factory=list)
    notes: list[str] = field(default_factory=list)   # entries not placed in the grid
    antibodies: list[tuple[str, str, int]] = field(default_factory=list)  # class, name, MFI
    mfi_cutoff: "int | MfiCutoffs | None" = None
    cpra: str = ""
    cpra_basis: str = ""
    comments: str = ""
    disclaimer: str = TYPING_REPORT_DISCLAIMER


def _short_list(items: list[str], limit: int = 3) -> str:
    if not items:
        return "-"
    if len(items) <= limit:
        return " / ".join(items)
    return f"{' / '.join(items[:limit])} … ({len(items)})"


def antibody_class(specificity: str) -> str:
    """'I' or 'II' from a vendor name or target ("DR7", "DQA1*05", "B7")."""
    name = vendor_name(specificity).upper()
    return "II" if name.startswith(("DR", "DQ", "DP")) else "I"


def build_typing_report(party: str, entries: list[str], *,
                        settings: list[tuple[str, str]],
                        identification: list[tuple[str, str]] | None = None,
                        antibodies: list[AntibodyResult] | None = None,
                        mfi_cutoff: "int | MfiCutoffs | None" = None,
                        cpra: float | None = None, cpra_basis: str = "",
                        comments: str = "",
                        generated: str | None = None) -> HlaTypingReport:
    """One party's typing at allele / G / P / serology level, as a report.

    Recipient: `antibodies` at or above `mfi_cutoff` are listed by class as
    the positive specificities, and a cPRA the user entered (calculated
    elsewhere, e.g. the UNOS calculator) is printed with its basis.
    """
    from datetime import datetime
    rows: list[TypingReportRow] = []
    ambiguities: list[TypingGroups] = []
    grouped = group_typing(entries)       # a third entry at a gene -> a note
    for gene, typed in grouped.typing.items():
        for position in range(2):
            if position >= len(typed):
                rows.append(TypingReportRow(gene, "", "", "", "",
                                            "one typing reported (homozygous or "
                                            "not distinguished)"))
                continue
            entry = typed[position]
            groups = typing_groups(entry)
            call = allele_to_serology(entry)
            serology = call.antigen or "/".join(call.candidates) or "-"
            if call.antigen and call.broad:
                serology += f" ({call.broad})"
            g = groups.g_code or (f"{len(groups.g_groups)} possible"
                                  if groups.g_groups else "-")
            note = groups.note or ("" if groups.kind == "allele" else groups.kind)
            if call.status not in ("mapped",) and call.note:
                note = "; ".join(filter(None, (note, call.note)))
            rows.append(TypingReportRow(gene, entry, g, _short_list(groups.p_groups),
                                        serology, note))
            if groups.ambiguous or is_mac(entry):
                ambiguities.append(groups)

    positives: list[tuple[str, str, int]] = []
    if antibodies:
        for a in sorted(antibodies, key=lambda a: -a.mfi):
            if mfi_cutoff is None or as_cutoffs(mfi_cutoff).positive(a.specificity, a.mfi):
                positives.append((antibody_class(a.specificity),
                                  vendor_name(a.specificity), a.mfi))
    return HlaTypingReport(
        party=party,
        generated=generated or datetime.now().astimezone().isoformat(timespec="seconds"),
        settings=list(settings), rows=rows, ambiguities=ambiguities,
        identification=list(identification or []), notes=list(grouped.notes),
        antibodies=positives,
        mfi_cutoff=mfi_cutoff,
        cpra="" if cpra is None else f"{cpra:g}%", cpra_basis=cpra_basis.strip(),
        comments=comments.strip())


def typing_report_to_pdf(report: HlaTypingReport) -> bytes:
    """The typing report as an A4 PDF: one row per typing, grouped by locus."""
    kit = _PdfKit()
    colors, pl = kit.colors, kit.pl
    story = [pl.Paragraph(f"HLA Typing Report — {report.party}", kit.title),
             kit.p(f"Generated {report.generated}"), pl.Spacer(1, 6)]

    if report.identification:
        cells = [[kit.p(label, kit.head), kit.p(value or "-", kit.cell)]
                 for label, value in report.identification]
        pairs = [cells[i] + (cells[i + 1] if i + 1 < len(cells) else ["", ""])
                 for i in range(0, len(cells), 2)]
        w = kit.width
        table = pl.Table(pairs, colWidths=[w * .18, w * .32, w * .18, w * .32])
        table.setStyle(pl.TableStyle([
            ("BOX", (0, 0), (-1, -1), 1, colors.HexColor("#555555")),
            ("BACKGROUND", (0, 0), (0, -1), kit.shade),
            ("BACKGROUND", (2, 0), (2, -1), kit.shade),
            ("INNERGRID", (0, 0), (-1, -1), 0.3, kit.line)]))
        story += kit.section(f"{report.party} identification", [table])

    # The typing grid: two rows per locus, the locus cell spanning both.
    columns = ["Locus", "Typing", "G group", "P group", "Serology", "Note"]
    widths = [kit.width * f for f in (.09, .19, .17, .19, .13, .23)]
    rows, spans, first, shade = [], [], 0, False
    for i, r in enumerate(report.rows):
        new_locus = i == 0 or r.locus != report.rows[i - 1].locus
        if new_locus:
            first, shade = i, not shade if i else False
            spans.append(("LINEABOVE", (0, i + 1), (-1, i + 1), 1, colors.black))
        last = i + 1 == len(report.rows) or report.rows[i + 1].locus != r.locus
        if last and i > first:
            spans.append(("SPAN", (0, first + 1), (0, i + 1)))
        if shade:
            spans.append(("BACKGROUND", (1, i + 1), (-1, i + 1), colors.HexColor("#f6f6f6")))
        rows.append([r.locus if new_locus else "", r.entry or "—", r.g_group,
                     r.p_group, r.serology, r.note])
    spans.append(("VALIGN", (0, 1), (0, -1), "MIDDLE"))
    story += kit.section("HLA typing", [kit.grid(columns, rows, widths, spans)])
    for note in report.notes:
        story.append(kit.p("NOT IN THE TABLE — " + note, kit.head))
    story.append(kit.p("G group: identical in the antigen-recognition domain "
                       "(exons 2/3 class I, exon 2 class II) at the nucleotide "
                       "level. P group: identical protein in that domain.", kit.cell))

    if report.party == "Recipient":
        cutoff = ""
        if report.mfi_cutoff:
            cuts = as_cutoffs(report.mfi_cutoff)
            cutoff = (" (at or above the locus cutoff)" if cuts.per_locus
                      else f" (MFI ≥ {cuts.default})")
        by_class = {c: [(n, m) for k, n, m in report.antibodies if k == c] for c in ("I", "II")}
        longest = max(len(by_class["I"]), len(by_class["II"]), 1)
        table_rows = []
        for i in range(longest):
            row = []
            for c in ("I", "II"):
                row += list(map(str, by_class[c][i])) if i < len(by_class[c]) else ["", ""]
            table_rows.append(row)
        if not report.antibodies:
            table_rows = [["None", "", "None", "", ]]
        w = kit.width / 4
        block = [kit.grid(["Class I", "MFI", "Class II", "MFI"], table_rows, [w] * 4,
                          [("LINEAFTER", (1, 0), (1, -1), 1.2, colors.black)])]
        cpra = report.cpra or "not entered"
        block += [pl.Spacer(1, 6), kit.boxed(
            [[kit.p(f"cPRA: {cpra}", type(kit.body)(
                "cpra", parent=kit.body, fontSize=13, leading=16,
                fontName="Helvetica-Bold"))],
             [kit.p(report.cpra_basis or "Basis of the cPRA not stated.", kit.cell)]],
            "#555555")]
        unacceptable = ", ".join(n for _, n, _ in report.antibodies) or "none"
        block.append(kit.p(f"Unacceptable antigens{cutoff}: {unacceptable}", kit.cell))
        story += kit.section(f"Positive antibody specificities{cutoff}", block)

    if report.ambiguities:
        amb_rows = [[g.entry, g.kind, ", ".join(g.alleles) or "-",
                     ", ".join(g.p_groups) or "-", "/".join(g.serology) or "-",
                     f"{len(g.g_groups)}: " + ", ".join(g.g_groups[:12])
                     + (" …" if len(g.g_groups) > 12 else "")]
                    for g in report.ambiguities]
        widths = [kit.width * f for f in (.12, .14, .18, .16, .1, .3)]
        story += kit.section("Ambiguity list", [
            kit.grid(["Typing", "Kind", "Alleles", "P groups", "Serology", "G groups"],
                     amb_rows, widths),
            kit.p("NMDP codes and entries with more than one possible protein "
                  "(P group) or antigen. A 2-field allele spanning several G groups "
                  "is resolution, not ambiguity, and is not listed.", kit.cell)])

    story += kit.section("Settings", [kit.grid(
        ["Setting", "Value"], [list(s) for s in report.settings],
        [kit.width * 0.35, kit.width * 0.65])])
    story += kit.section("Comments", [kit.p(report.comments or "None.")])
    story += [pl.Spacer(1, 18), kit.p("Reviewed by: ______________________    "
                                      "Date: ______________", kit.body),
              pl.Spacer(1, 8), kit.p(report.disclaimer, kit.cell)]
    return kit.build(story, f"HLA Typing Report - {report.party}",
                     f"HLA typing report - {report.party} - generated {report.generated}")


# ---------------------------------------------------------------------------
# 4c. HLA match report: donor vs recipient typing only (no antibodies)
# ---------------------------------------------------------------------------
#
# For a donor search or work-up, the typing comparison is often wanted on its
# own: an HSCT allele match grade (both directions), or a solid-organ antigen
# mismatch count (host-versus-graft only), with the eplet comparison beside
# it. One setting, one convention: never a match grade beside a mismatch count.

MATCH_REPORT_DISCLAIMER = (
    "Typing comparison for review by qualified laboratory staff; it does not "
    "consider antibodies. Haplotype sharing is inferred from two genotypes, "
    "not phased. Eplet counts depend on the eplet table listed above. "
    "Patient identifiers are not included.")


def eplet_mismatch_both(donor: Donor, recipient: Recipient,
                        table: dict[str, frozenset[str]] | None = None,
                        ) -> tuple[EpletMismatchResult, EpletMismatchResult]:
    """Eplet mismatch in both directions.

    HvG: donor eplets the recipient lacks (what the recipient can respond to).
    GvH: recipient eplets the donor lacks (what a donor graft can respond to,
    HSCT). The same HLAMatchmaker rule, with the parties swapped.
    """
    hvg = eplet_mismatch(donor, recipient, table)
    gvh = eplet_mismatch(Donor(recipient.record_id, list(recipient.alleles)),
                         Recipient(donor.record_id, [], list(donor.alleles)), table)
    return hvg, gvh


@dataclass
class HlaMatchReport:
    transplant: str                       # "hsct" | "solid_organ"
    generated: str
    settings: list[tuple[str, str]]
    summary: list[tuple[str, str]]        # headline figures, label -> value
    score: MatchScore
    findings: list[str]                   # short notes for the reader
    relationship: str = "unrelated"
    haplotypes: HaplotypeAssessment | None = None
    eplets_hvg: EpletMismatchResult | None = None
    eplets_gvh: EpletMismatchResult | None = None   # HSCT only
    eplet_source: str = ""
    comments: str = ""
    disclaimer: str = MATCH_REPORT_DISCLAIMER

    @property
    def title(self) -> str:
        return ("HLA Match Report - HSCT (allele level)" if self.transplant == "hsct"
                else "HLA Match Report - Solid organ (antigen level)")


def _eplet_total(result: EpletMismatchResult | None) -> str:
    if result is None or not result.loci:
        return "-"
    total = sum(r.eplet_mismatches for r in result.loci)
    if any(r.risk == "indeterminate" for r in result.loci):
        return f"{total} (incomplete)"
    return str(total)


def build_match_report(donor: Donor, recipient: Recipient, *,
                       transplant: str = "hsct",
                       genes: tuple[str, ...] = HSCT_LOCI_10,
                       relationship: str = "unrelated",
                       settings: list[tuple[str, str]] | None = None,
                       eplet_table: dict[str, frozenset[str]] | None = None,
                       eplet_source: str = "",
                       include_eplets: bool = True,
                       comments: str = "",
                       generated: str | None = None) -> HlaMatchReport:
    """Donor vs recipient typing, as a report of its own.

    HSCT compares alleles in both directions (match grade, GvH, HvG). Solid
    organ compares antigens in the host-versus-graft direction only. With
    include_eplets the eplet mismatch is added: both directions for HSCT,
    host-versus-graft for solid organ. eplet_table None = the illustrative
    demo table, and eplet_source should say so.
    """
    from datetime import datetime
    hsct = transplant == "hsct"
    score = compare_typing(donor, recipient, genes, "allele" if hsct else "antigen")
    haplotypes = assess_haplotypes(score, relationship) if score.scored else None
    hvg = gvh = None
    if include_eplets:
        if hsct:
            hvg, gvh = eplet_mismatch_both(donor, recipient, eplet_table)
        else:
            hvg = eplet_mismatch(donor, recipient, eplet_table)

    if hsct:
        summary = [("Allele match grade", score.label),
                   ("Graft-versus-host mismatches", str(score.gvh_mismatches)),
                   ("Host-versus-graft mismatches", str(score.hvg_mismatches))]
        if include_eplets:
            summary += [("Eplet mismatches, GvH", _eplet_total(gvh)),
                        ("Eplet mismatches, HvG", _eplet_total(hvg))]
    else:
        summary = [("Antigen mismatches (HvG)",
                    f"{score.hvg_mismatches}/{2 * len(score.scored)}"),
                   ("Shared antigens", f"{score.matched}/{score.total}")]
        if include_eplets:
            summary.append(("Eplet mismatches (HvG)", _eplet_total(hvg)))

    findings: list[str] = []
    if score.untyped:
        findings.append("Not typed in both parties, not scored: "
                        + ", ".join(score.untyped) + ".")
    if hsct and score.unidirectional:
        findings.append(
            "Unidirectional mismatch at "
            + ", ".join(f"{c.gene} ({c.direction})" for c in score.unidirectional)
            + ": one party is homozygous there, so the mismatch exists in one "
              "direction only.")
    if haplotypes and relationship != "unrelated":
        findings.append(haplotypes.summary)
        findings += haplotypes.notes
    for result in (hvg, gvh):
        if result and result.unmapped_alleles:
            findings.append("No eplet data (loci indeterminate): "
                            + ", ".join(result.unmapped_alleles) + ".")
            break

    return HlaMatchReport(
        transplant="hsct" if hsct else "solid_organ",
        generated=generated or datetime.now().astimezone().isoformat(timespec="seconds"),
        settings=list(settings or []), summary=summary, score=score,
        findings=findings, relationship=relationship,
        haplotypes=haplotypes if relationship != "unrelated" else None,
        eplets_hvg=hvg, eplets_gvh=gvh, eplet_source=eplet_source,
        comments=comments.strip())


def match_report_to_pdf(report: HlaMatchReport) -> bytes:
    """The match report as an A4 PDF (needs reportlab), built in memory."""
    kit = _PdfKit()
    pl = kit.pl
    hsct = report.transplant == "hsct"
    story = [pl.Paragraph(report.title.replace(" - ", " — "), kit.title),
             kit.p(f"Generated {report.generated}"), pl.Spacer(1, 6)]

    big = type(kit.body)("big", parent=kit.body, fontSize=13, leading=16,
                         fontName="Helvetica-Bold")
    cells = [[kit.p(label, kit.cell) for label, _ in report.summary],
             [kit.p(value, big) for _, value in report.summary]]
    story.append(kit.boxed(cells, "#555555",
                           [kit.width / len(report.summary)] * len(report.summary)))

    if hsct:
        columns = ["Locus", "Recipient", "Donor", "Shared", "GvH (recipient-only)",
                   "HvG (donor-only)", "Direction"]
        widths = [kit.width * f for f in (.09, .18, .18, .15, .15, .13, .12)]
        rows = [[c.gene, " / ".join(c.recipient) or "-", " / ".join(c.donor) or "-",
                 " / ".join(c.shared) or "-", ", ".join(c.gvh) or "-",
                 ", ".join(c.hvg) or "-", c.direction] for c in report.score.comparisons]
        title = "Allele comparison (both directions)"
    else:
        columns = ["Locus", "Recipient", "Donor", "Shared", "Mismatched (donor-only)"]
        widths = [kit.width * f for f in (.12, .22, .22, .2, .24)]
        rows = [[c.gene, " / ".join(c.recipient) or "-", " / ".join(c.donor) or "-",
                 " / ".join(c.shared) or "-", ", ".join(c.hvg) or "-"]
                for c in report.score.comparisons]
        title = "Antigen comparison (host-versus-graft)"
    story += kit.section(title, [kit.grid(columns, rows, widths)])
    for line in report.findings:
        story.append(kit.p("• " + line, kit.cell))

    if report.haplotypes and report.haplotypes.shared_per_gene:
        hap = [[gene, str(n), {2: "both", 1: "one", 0: "none"}[n]]
               for gene, n in report.haplotypes.shared_per_gene.items()]
        story += kit.section(f"Haplotype sharing (stated: {report.relationship})", [
            kit.grid(["Locus", "Shared", "Pattern"], hap,
                     [kit.width * .2, kit.width * .2, kit.width * .6])])

    if report.eplets_hvg is not None:
        hvg = {r.locus: r for r in report.eplets_hvg.loci}
        gvh = {r.locus: r for r in report.eplets_gvh.loci} if report.eplets_gvh else {}
        loci = list(dict.fromkeys(list(hvg) + list(gvh)))
        if hsct:
            columns = ["Locus", "Eplet MM GvH", "Mismatched eplets (recipient-only)",
                       "Eplet MM HvG", "Mismatched eplets (donor-only)"]
            widths = [kit.width * f for f in (.08, .16, .3, .16, .3)]
            rows = []
            for locus in loci:
                g, h = gvh.get(locus), hvg.get(locus)
                rows.append([
                    locus,
                    f"{g.eplet_mismatches} ({g.risk})" if g else "-",
                    (", ".join(g.mismatched_eplets) or "-") if g else "-",
                    f"{h.eplet_mismatches} ({h.risk})" if h else "-",
                    (", ".join(h.mismatched_eplets) or "-") if h else "-"])
        else:
            columns = ["Locus", "Antigen MM", "Eplet MM", "Risk", "Mismatched eplets"]
            widths = [kit.width * f for f in (.1, .12, .1, .14, .54)]
            rows = [[r.locus, str(r.antigen_mismatches), str(r.eplet_mismatches),
                     r.risk, ", ".join(r.mismatched_eplets) or "-"]
                    for r in report.eplets_hvg.loci]
        story += kit.section("Eplet (epitope) comparison", [
            kit.grid(columns, rows, widths),
            kit.p("A donor eplet is a mismatch only if the recipient carries it on "
                  "none of their own alleles of the same HLA class (HLAMatchmaker "
                  "principle); GvH applies the same rule with the parties swapped. "
                  f"Eplet table: {report.eplet_source or 'not stated'}. Risk "
                  "cut-offs are illustrative, not locally validated.", kit.cell)])

    story += kit.section("Settings", [kit.grid(
        ["Setting", "Value"], [list(s) for s in report.settings],
        [kit.width * 0.35, kit.width * 0.65])])
    story += kit.section("Comments", [kit.p(report.comments or "None.")])
    story += [pl.Spacer(1, 18), kit.p("Reviewed by: ______________________    "
                                      "Date: ______________", kit.body),
              pl.Spacer(1, 8), kit.p(report.disclaimer, kit.cell)]
    return kit.build(story, report.title, f"{report.title} - generated {report.generated}")


# ---------------------------------------------------------------------------
# 4d. Antibody screening: many samples, false-positive review, DSA review
# ---------------------------------------------------------------------------
#
# A screening export holds the single antigen bead (SAB) panel of many sera.
# For each sample this section lists the positive beads, then asks of each
# one whether the reactivity behaves like an alloantibody:
#
#   LIKELY false positive   the bead is the patient's OWN allele, or every
#                           eplet on it is also on the patient's own alleles
#                           (self eplets do not elicit alloantibodies).
#   POSSIBLE false positive no eplet consistent with the panel explains the
#                           bead, or only an eplet seen on that bead alone.
#   SUPPORTED               an eplet shared with other positive beads, and on
#                           no negative bead, explains it.
#
# Both false-positive patterns are what denatured / cryptic HLA on the beads
# produces (see REFERENCES). They are LEADS for review, not calls: the
# confirmation is a laboratory one (acid-treated beads or iBeads, a second
# vendor, adsorption, a cell-based crossmatch).
#
# With a donor typing each DSA is then checked at allele level: the bead of
# the donor's own allele, else the eplets that explain the positive beads.
#
# PRIVACY. A multi-sample file names each sample (often an MRN or accession
# number). The sample cell is kept in memory only to match an ID the user
# TYPES; it is never shown, exported, logged or written anywhere. Samples are
# shown as "Sample 1..n" in file order, and that column is blanked before
# the rows are parsed, so no skipped-row text can carry it either.


@dataclass(frozen=True)
class Reference:
    key: str
    citation: str
    doi: str
    pmid: str
    topic: str
    supports: str        # what this app uses it for, in one line

    @property
    def url(self) -> str:
        return f"https://doi.org/{self.doi}"

    @property
    def short(self) -> str:
        """'Grenzi 2013' — first author's surname and the year."""
        year = re.search(r"\. (\d{4});", self.citation)
        return f"{self.citation.split(' ')[0]} {year.group(1) if year else ''}".strip()


# Published references, each checked against PubMed (PMID and DOI).
REFERENCES: dict[str, Reference] = {r.key: r for r in (
    Reference("tait2013", "Tait BD, Süsal C, Gebel HM, et al. Consensus guidelines on the "
              "testing and clinical management issues associated with HLA and non-HLA "
              "antibodies in transplantation. Transplantation. 2013;95(1):19-47.",
              "10.1097/TP.0b013e31827a19cc", "23238534", "Guidelines",
              "SAB testing, technical limits and DSA interpretation."),
    Reference("star2017", "Tambur AR, Campbell P, Claas FH, et al. Sensitization in "
              "Transplantation: Assessment of Risk (STAR) 2017 Working Group Meeting "
              "Report. Am J Transplant. 2018;18(7):1604-1614.",
              "10.1111/ajt.14752", "29603613", "Guidelines",
              "Definitions of HLA antibody testing and DSA risk assessment."),
    Reference("star2019", "Tambur AR, Campbell P, Chong AS, et al. Sensitization in "
              "transplantation: Assessment of risk (STAR) 2019 Working Group Meeting "
              "Report. Am J Transplant. 2020;20(10):2652-2668.",
              "10.1111/ajt.15937", "32342639", "Guidelines",
              "Antibody attributes, molecular mismatch and epitope-level assessment."),
    Reference("tambur2009", "Tambur AR, Ramon DS, Kaufman DB, et al. Perception versus "
              "reality?: Virtual crossmatch--how to overcome some of the technical and "
              "logistic limitations. Am J Transplant. 2009;9(8):1886-93.",
              "10.1111/j.1600-6143.2009.02724.x", "19563341", "Guidelines",
              "Virtual crossmatch performance and its caveats."),
    Reference("duq2002", "Duquesnoy RJ. HLAMatchmaker: a molecularly based algorithm for "
              "histocompatibility determination. I. Description of the algorithm. Hum "
              "Immunol. 2002;63(5):339-52.",
              "10.1016/s0198-8859(02)00382-8", "11975978", "Epitopes and eplets",
              "Self configurations are not immunogenic: the basis of the self-eplet rule."),
    Reference("duq2014", "Duquesnoy RJ, Marrari M, Mulder A, et al. First report on the "
              "antibody verification of HLA-ABC epitopes recorded in the website-based "
              "HLA Epitope Registry. Tissue Antigens. 2014;83(6):391-400.",
              "10.1111/tan.12341", "24828056", "Epitopes and eplets",
              "Antibody-verified eplets (HLA Eplet Registry)."),
    Reference("elawar2007", "El-Awar N, Lee JH, Tarsitani C, et al. HLA class I epitopes: "
              "recognition of binding sites by mAbs or eluted alloantibody confirmed with "
              "single recombinant antigens. Hum Immunol. 2007;68(3):170-80.",
              "10.1016/j.humimm.2006.11.006", "17349872", "Epitopes and eplets",
              "Shared-epitope reactivity patterns on single antigen beads."),
    Reference("kramer2019", "Kramer CSM, Israeli M, Mulder A, et al. The long and winding "
              "road towards epitope matching in clinical transplantation. Transpl Int. "
              "2019;32(1):16-24.",
              "10.1111/tri.13362", "30341790", "Epitopes and eplets",
              "Limits of eplet definitions: unexpected reactivity still occurs."),
    Reference("mccaughan2019", "McCaughan J, Xu Q, Tinckam K. Detecting donor-specific "
              "antibodies: the importance of sorting the wheat from the chaff. "
              "Hepatobiliary Surg Nutr. 2019;8(1):37-52.",
              "10.21037/hbsn.2019.01.01", "30881964", "False-positive reactivity",
              "Denatured antigen as the main source of false-positive SAB reactivity."),
    Reference("grenzi2013", "Grenzi PC, de Marco R, Silva RZR, et al. Antibodies against "
              "denatured HLA class II molecules detected in luminex-single antigen assay. "
              "Hum Immunol. 2013;74(10):1300-3.",
              "10.1016/j.humimm.2013.06.035", "23831256", "False-positive reactivity",
              "Denatured class II pattern, often against the patient's SELF alleles."),
    Reference("devriese2023", "Devriese M, Usureau C, Lion J, et al. Assessing the "
              "allogenic realness of the Cw1/12/15 pattern occurring in the LABScreen "
              "single antigen assay. HLA. 2023;102(2):157-167.",
              "10.1111/tan.15025", "37067656", "False-positive reactivity",
              "A pattern no Registry eplet explains, sometimes on self HLA: false positive."),
    Reference("oaks2014", "Oaks M, Michel K, Sulemanjee NZ, et al. Practical value of "
              "identifying antibodies to cryptic HLA epitopes in cardiac transplantation. "
              "J Heart Lung Transplant. 2014;33(7):713-20.",
              "10.1016/j.healun.2014.02.013", "24661683", "False-positive reactivity",
              "Antibodies to cryptic HLA: false-positive vXM; iBeads to confirm."),
    Reference("jacob2011", "Jacob EK, De Goey SR, Gandhi MJ. Positive virtual crossmatch "
              "with negative flow crossmatch results in two cases. Transpl Immunol. "
              "2011;25(1):77-81.",
              "10.1016/j.trim.2011.05.007", "21641997", "False-positive reactivity",
              "Antibody to denatured B*44 on the bead, not on donor cells."),
    Reference("otten2013", "Otten HG, Verhaar MC, Borst HP, et al. The significance of "
              "pretransplant donor-specific antibodies reactive with intact or denatured "
              "human leucocyte antigen in kidney transplantation. Clin Exp Immunol. "
              "2013;173(3):536-43.",
              "10.1111/cei.12127", "23627692", "False-positive reactivity",
              "DSA to denatured HLA only was not associated with graft loss."),
    Reference("visentin2015", "Visentin J, Marroc M, Guidicelli G, et al. Clinical impact "
              "of preformed donor-specific denatured class I HLA antibodies after kidney "
              "transplantation. Clin Transplant. 2015;29(5):393-402.",
              "10.1111/ctr.12529", "25683727", "False-positive reactivity",
              "Denatured-HLA DSA appeared clinically irrelevant."),
    Reference("jucaud2017", "Jucaud V, Ravindranath MH, Terasaki PI. Conformational "
              "variants of the individual HLA-I antigens on Luminex single antigen beads "
              "used in monitoring HLA antibodies: problems and solutions. Transplantation. "
              "2017;101(4):764-777.",
              "10.1097/TP.0000000000001420", "27495776", "False-positive reactivity",
              "Conformational (denatured) HLA variants on class I beads."),
    Reference("morales2008", "Morales-Buenrostro LE, Terasaki PI, Marino-Vázquez LA, et "
              "al. \"Natural\" human leukocyte antigen antibodies found in "
              "nonalloimmunized healthy males. Transplantation. 2008;86(8):1111-5.",
              "10.1097/TP.0b013e318186d87b", "18946350", "False-positive reactivity",
              "HLA antibodies without alloimmunisation (cross-reactive 'natural' antibodies)."),
    Reference("lim2024", "Lim Z, Taverniti A, Downing J, et al. Clinical applicability of "
              "2-field high-resolution and extended HLA-allele typing in deceased donor "
              "kidney allocation. HLA. 2024;104(6):e15784.",
              "10.1111/tan.15784", "39637319", "Allele-level DSA",
              "Low-resolution donor typing misassigned allele-specific DSA."),
    Reference("du2026", "Du A, Ishaq W, Flores DA, et al. Allele-specific HLA-B39 antibody "
              "reactivity in a highly-sensitized kidney transplant candidate. Hum Immunol. "
              "2026;87(1):111630.",
              "10.1016/j.humimm.2025.111630", "41371041", "Allele-level DSA",
              "An allele-specific antibody: same antigen, different alleles, no DSA."),
    Reference("schnaidt2011", "Schnaidt M, Weinstock C, Jurisic M, et al. HLA antibody "
              "specification using single-antigen beads--a technical solution for the "
              "prozone effect. Transplantation. 2011;92(5):510-5.",
              "10.1097/TP.0b013e31822872dd", "21869744", "Assay limits",
              "Prozone: a falsely negative bead can make an eplet look inconsistent."),
    Reference("tambur2015", "Tambur AR, Herrera ND, Haarberg KM, et al. Assessing antibody "
              "strength: comparison of MFI, C1q, and titer information. Am J Transplant. "
              "2015;15(9):2421-30.",
              "10.1111/ajt.13295", "25930984", "Assay limits",
              "MFI is not antibody strength; titration and C1q compared."),
    Reference("mohammed2026", "Mohammed MT, Liu W, Soliman A, et al. Nanodisc-based "
              "platform for HLA antibody identification. Adv Funct Mater. "
              "2026;36(33):e03197.",
              "10.1002/adfm.202503197", "42730135", "Assay limits",
              "HLA on beads can be denatured and expose cryptic epitopes, giving false "
              "positive and false negative reactivity; native HLA in nanodiscs."),
    Reference("weinstock2013", "Weinstock C, Schnaidt M. The complement-mediated prozone "
              "effect in the Luminex single-antigen bead assay and its impact on HLA "
              "antibody determination in patient sera. Int J Immunogenet. "
              "2013;40(3):171-7.",
              "10.1111/j.1744-313X.2012.01147.x", "22913810", "Assay limits",
              "Complement (C1) displaces the detection antibody: strong sera read weak "
              "or negative neat."),
    Reference("kim2019", "Kim HS, Choi AR, Yang M, et al. EDTA treatment for overcoming "
              "the prozone effect and for predicting C1q binding in HLA antibody testing. "
              "Ann Lab Med. 2019;39(6):572-576.",
              "10.3343/alm.2019.39.6.572", "31240886", "Assay limits",
              "EDTA treatment removed the prozone effect more often than DTT or dilution."),
    Reference("misra2023", "Misra MK, Weidner JG, Upchurch RL, et al. Spherotech-EDTA "
              "combined serum treatment reduces background more effectively as compared "
              "to One Lambda Adsorb Out and LIFECODES Serum Cleaner in Luminex-based "
              "solid-phase immunoassays for HLA antibody detection. HLA. "
              "2023;102(2):147-156.",
              "10.1111/tan.15024", "36961354", "Controls and monitoring",
              "High background: negative-control values of 500 or more, and serum "
              "treatments that lower them."),
    Reference("reed2013", "Reed EF, Rao P, Zhang Z, et al. Comprehensive assessment and "
              "standardization of solid phase multiplex-bead arrays for the detection of "
              "antibodies to HLA. Am J Transplant. 2013;13(7):1859-70.",
              "10.1111/ajt.12287", "23763485", "Controls and monitoring",
              "MFI varies with manufacturer, kit, bead and lot; about 25% variation "
              "between laboratories using one SOP."),
    Reference("bertrand2019", "Bertrand D, Farce F, Laurent C, et al. Comparison of two "
              "Luminex single-antigen bead flow cytometry assays for detection of "
              "donor-specific antibodies after renal transplantation. Transplantation. "
              "2019;103(3):597-603.",
              "10.1097/TP.0000000000002351", "29965954", "Controls and monitoring",
              "One Lambda and Immucor assays correlate but differ; positivity criteria "
              "are kit-specific."),
    Reference("milhes2026", "Milhès J, Duclercq L, Blavy S, et al. Comparison of Labscan "
              "200 and FlexMap 3D Luminex for anti-HLA antibodies monitoring. HLA. "
              "2026;107(5):e70731.",
              "10.1111/tan.70731", "42087070", "Controls and monitoring",
              "Monitoring relies on MFI change, and MFI depends on the instrument and "
              "kit supplier."),
    Reference("guidicelli2013", "Guidicelli G, Anies G, Bachelet T, et al. The complement "
              "interference phenomenon as a cause for sharp fluctuations of serum anti-HLA "
              "antibody strength in kidney transplant patients. Transpl Immunol. "
              "2013;29(1-4):17-21.",
              "10.1016/j.trim.2013.09.005", "24056164", "Controls and monitoring",
              "A drop of 75% or more in a strong antibody (MFI > 8000) between sera was "
              "a prozone, not a true fall."),
    Reference("ciurea2018", "Ciurea SO, Cao K, Fernandez-Vina M, et al. The European "
              "Society for Blood and Marrow Transplantation (EBMT) consensus guidelines "
              "for the detection and treatment of donor-specific anti-HLA antibodies "
              "(DSA) in haploidentical hematopoietic cell transplantation. Bone Marrow "
              "Transplant. 2018;53(5):521-534.",
              "10.1038/s41409-017-0062-8", "29335625", "Transplant programs",
              "HSCT: DSA are a barrier to engraftment (primary graft failure); testing, "
              "monitoring and treatment before a haploidentical transplant."),
    Reference("kobashigawa2018", "Kobashigawa J, Colvin M, Potena L, et al. The "
              "management of antibodies in heart transplantation: an ISHLT consensus "
              "document. J Heart Lung Transplant. 2018;37(5):537-547.",
              "10.1016/j.healun.2018.01.1291", "29452978", "Transplant programs",
              "Heart: sensitised candidates wait longer; de novo DSA after transplant "
              "are associated with worse outcomes."),
    Reference("levine2016", "Levine DJ, Glanville AR, Aboyoun C, et al. Antibody-mediated "
              "rejection of the lung: a consensus report of the International Society "
              "for Heart and Lung Transplantation. J Heart Lung Transplant. "
              "2016;35(4):397-406.",
              "10.1016/j.healun.2016.01.1223", "27044531", "Transplant programs",
              "Lung: antibodies to donor HLA are a key criterion of pulmonary AMR."),
    Reference("oleary2014", "O'Leary JG, Kaneku H, Demetris AJ, et al. Antibody-mediated "
              "rejection as a contributor to previously unexplained early liver "
              "allograft loss. Liver Transpl. 2014;20(2):218-27.",
              "10.1002/lt.23788", "24382837", "Transplant programs",
              "Liver: preformed DSA with high MFI that persisted on dilution was linked "
              "to AMR and early graft loss."),
    Reference("gotz2021", "Götz JK, Kiene H, Goldschmidt I, et al. Current evidence on "
              "the clinical relevance of donor-specific antibodies in paediatric liver "
              "transplantation. J Pediatr Gastroenterol Nutr. 2021;72(6):788-793.",
              "10.1097/MPG.0000000000003127", "33908737", "Transplant programs",
              "Liver: less susceptible to antibody damage than kidney; class II DSA, "
              "mainly DQ, are the more frequent."),
)}
REFERENCE_TOPICS = ("Guidelines", "Epitopes and eplets", "False-positive reactivity",
                    "Allele-level DSA", "Assay limits", "Controls and monitoring",
                    "Transplant programs")


# What to check for each program, with the published basis. Each line is a
# pointer for review, taken from the cited paper's own summary; the program's
# SOP decides. Nothing here changes a call or a cutoff.
@dataclass(frozen=True)
class ProgramGuide:
    program: str
    focus: str                                      # one line under the title
    vxm: tuple[tuple[str, tuple[str, ...]], ...]    # (what to check, reference keys)
    screening: tuple[tuple[str, tuple[str, ...]], ...]

    @property
    def label(self) -> str:
        return PROGRAMS[self.program]

    @property
    def transplant(self) -> str:
        return program_transplant(self.program)

    @property
    def references(self) -> list[Reference]:
        keys = dict.fromkeys(k for _, refs in self.vxm + self.screening for k in refs)
        return [REFERENCES[k] for k in keys]


_SOLID_VXM = (
    ("Only host-versus-graft counts: a recipient antibody against a donor antigen "
     "is a DSA. Antigen mismatches are scored A, B, DR (0-6) or with C and DQ.", ()),
    ("A virtual crossmatch has technical and logistic limits; a positive or "
     "borderline DSA is a lead for a cell-based crossmatch, not the last word.",
     ("tambur2009", "tait2013")),
    ("Preformed and de novo DSA are both barriers to long-term success; STAR gives "
     "the definitions and a risk framework for memory and primary responses.",
     ("star2017",)),
)
_SOLID_SCREEN = (
    ("The final positive list (excluded beads left out) becomes the unacceptable "
     "antigens; cPRA is calculated from them elsewhere (e.g. the OPTN calculator).",
     ("tait2013",)),
    ("Compare each serum with earlier ones: a new or rising antibody is the change "
     "to report; MFI is comparable only on the same kit, lot and instrument.",
     ("reed2013", "milhes2026")),
)
PROGRAM_GUIDES: dict[str, ProgramGuide] = {g.program: g for g in (
    ProgramGuide(
        "hsct", "Recipient antibodies against the donor's mismatched HLA: a cause "
                "of graft failure. Match is graded at allele level, both directions.",
        (("DSA against the donor's mismatched HLA are a barrier to engraftment and a "
          "cause of primary graft failure; the EBMT consensus covers testing, "
          "monitoring and treatment before a haploidentical transplant.",
          ("ciurea2018",)),
         ("DSA are more frequent in haploidentical transplants: multiparous women "
          "sensitised to their children's HLA, and a larger mismatch.", ("ciurea2018",)),
         ("Check every mismatched donor allele, DPB1, DQA1 and DPA1 included: they "
          "are compared allele to allele here, since they have no serology.", ()),
         ("Match grade (8/8, 10/10, 12/12) and the GvH / HvG direction per locus are "
          "in ③ Results → Match grade; an HvG-only mismatch is where a DSA can bind.",
          ())),
        (("Screen before a mismatched or haploidentical donor is chosen: each final "
          "positive is a possible DSA against any candidate donor carrying it.",
          ("ciurea2018",)),
         ("A strong antibody against a candidate donor's allele: confirm it before the "
          "donor choice (dilution or EDTA for a prozone, a second assay).",
          ("schnaidt2011", "kim2019")),
         ("Enter the candidate donor's typing in the Bead review tab for the allele-level "
          "DSA review.", ()))),
    ProgramGuide(
        "kidney", "Unacceptable antigens for listing, preformed DSA at offer, de novo "
                  "DSA after transplant.",
        _SOLID_VXM,
        _SOLID_SCREEN + (
            ("Likely false positives (denatured HLA) should not become unacceptable "
             "antigens without review: they cost a sensitised patient offers.",
             ("otten2013", "visentin2015")),)),
    ProgramGuide(
        "liver", "Fewer antibody-mediated losses than kidney, but strong preformed "
                 "and class II (DQ) DSA matter.",
        _SOLID_VXM + (
            ("Preformed DSA with high MFI that stayed high on dilution was linked to "
             "antibody-mediated rejection and early graft loss: titrate a strong DSA.",
             ("oleary2014",)),
            ("The liver is less susceptible to antibody damage than the kidney; class "
             "II DSA, mainly DQ, are the more frequent (paediatric series).",
             ("gotz2021",))),
        _SOLID_SCREEN + (
            ("Look at DQ and DR first in a liver patient's serum.", ("gotz2021",)),)),
    ProgramGuide(
        "heart", "Sensitised candidates wait longer; de novo DSA after transplant are "
                 "associated with worse outcomes.",
        _SOLID_VXM + (
            ("Sensitised candidates wait longer for a compatible heart, and "
             "sensitisation is rising with mechanical circulatory support.",
             ("kobashigawa2018",)),
            ("Antibodies to cryptic (denatured) HLA can make a virtual crossmatch "
             "falsely positive: see the false-positive review before calling a DSA.",
             ("oaks2014",))),
        _SOLID_SCREEN + (
            ("Report de novo DSA after transplant: they are associated with worse "
             "outcomes.", ("kobashigawa2018",)),)),
    ProgramGuide(
        "lung", "Antibodies to donor HLA are a key criterion of pulmonary "
                "antibody-mediated rejection.",
        _SOLID_VXM + (
            ("Pulmonary AMR is diagnosed from antibodies to donor HLA plus lung "
             "histology, with or without C4d: report each DSA with locus and MFI.",
             ("levine2016",)),),
        _SOLID_SCREEN + (
            ("After transplant, a donor-specific positive here is one of the AMR "
             "criteria; name it against the donor typing.", ("levine2016",)),)),
    ProgramGuide("pancreas", "Solid organ: host-versus-graft DSA. No pancreas-specific "
                             "consensus is cited here; follow the program's SOP.",
                 _SOLID_VXM, _SOLID_SCREEN),
    ProgramGuide("intestine", "Solid organ: host-versus-graft DSA. No intestine-specific "
                              "consensus is cited here; follow the program's SOP.",
                 _SOLID_VXM, _SOLID_SCREEN),
    ProgramGuide("other", "Solid organ: host-versus-graft DSA; follow the program's SOP.",
                 _SOLID_VXM, _SOLID_SCREEN),
)}
# Always listed in a screening report, whatever the findings.
CORE_REFERENCES = ("tait2013", "star2017", "star2019", "schnaidt2011")

SAMPLE_HEADERS = ("sample id", "sample", "sampleid", "sample name", "sample no",
                  "sample number", "specimen", "specimen id", "accession",
                  "accession no", "serum", "serum id", "patient id", "patient")

FP_LIKELY = "likely false positive"
FP_POSSIBLE = "possible false positive"
FP_SUPPORTED = "supported by eplets"
FP_NOT_ASSESSED = "not assessed"
_VERDICT_ORDER = (FP_LIKELY, FP_POSSIBLE, FP_NOT_ASSESSED, FP_SUPPORTED)

DSA_ALLELE = "DSA (allele level)"
DSA_EPLET = "DSA (eplet supported)"
DSA_QUESTIONABLE = "questionable DSA"
DSA_NOT_ALLELE = "not DSA at allele level"
DSA_NOT_EPLET = "not supported by eplets"
DSA_UNRESOLVED = "serologic DSA, unresolved"
DSA_POSSIBLE = "possible DSA (shared eplet)"
_DSA_ORDER = (DSA_ALLELE, DSA_EPLET, DSA_POSSIBLE, DSA_UNRESOLVED, DSA_QUESTIONABLE,
              DSA_NOT_EPLET, DSA_NOT_ALLELE)

SCREENING_DISCLAIMER = (
    "Interpretation aid for review by qualified laboratory staff, not a result. "
    "False-positive flags are leads: confirm with acid-treated beads or iBeads, a "
    "second vendor, adsorption or a cell-based crossmatch, under the laboratory's "
    "SOP. Eplet conclusions depend on the eplet table listed and assume negative "
    "beads are true negatives (prozone can break that). Sample names from the file "
    "are not included.")


@dataclass
class ScreeningSample:
    number: int                                   # file order, 1-based
    key: str = field(repr=False)                  # NEVER shown: see PRIVACY above
    panel: AntibodyImport = field(default_factory=AntibodyImport)
    # From a Luminex raw run (section 4e); empty for a vendor/LIS export.
    well: str = ""                                # plate position, not an identifier
    checks: list["ControlCheck"] = field(default_factory=list)
    qc_excluded: list[str] = field(default_factory=list)   # "label (reason)"
    controls: dict[str, tuple[float, float | None]] = field(default_factory=dict)

    @property
    def name(self) -> str:
        return f"Sample {self.number}"

    def positives(self, cutoff: "int | MfiCutoffs") -> list[ImportedAntibody]:
        cutoffs = as_cutoffs(cutoff)
        return sorted((a for a in self.panel.antibodies
                       if cutoffs.positive(a.specificity, a.mfi)), key=lambda a: -a.mfi)

    def near_cutoff(self, cutoff: "int | MfiCutoffs") -> list[tuple[ImportedAntibody, int]]:
        """Beads just UNDER their cutoff (borderline negative), with that cutoff."""
        cutoffs = as_cutoffs(cutoff)
        return sorted(((a, cutoffs.for_spec(a.specificity)) for a in self.panel.antibodies
                       if cutoffs.zone(a.specificity, a.mfi) == BORDERLINE_NEGATIVE),
                      key=lambda t: -t[0].mfi)


@dataclass
class ScreeningImport:
    samples: list[ScreeningSample] = field(default_factory=list)
    by_sample_column: bool = False      # False: the whole file is one sample
    source: str = "export"              # "export" (vendor/LIS) | "xponent" (raw run)
    value_kind: str = "mfi"             # see VALUE_LABELS
    run_checks: list["ControlCheck"] = field(default_factory=list)


def _sample_column(rows: list[list[str]]) -> tuple[int, int] | None:
    """(header row, sample column) when the antibody header row names a sample."""
    for index, row in enumerate(rows[:200]):
        cells = [_cell(c).lower() for c in row]
        if not any(cells) or not _header_pairs(cells):
            continue
        for col, cell in enumerate(cells):
            if cell in SAMPLE_HEADERS:
                return index, col
        return None
    return None


def split_samples(rows: list[list[str]]) -> ScreeningImport:
    """A screening export -> one full bead panel per sample (negatives kept).

    Rows are grouped by the sample column; a sample cell left blank under
    the first one (a block layout) belongs to the sample above it. The
    sample column is blanked before parsing (see PRIVACY above).
    """
    found = _sample_column(rows)
    if found is None:
        panel = parse_antibody_table(rows)
        samples = [ScreeningSample(1, "", panel)] if panel.antibodies or panel.skipped else []
        return ScreeningImport(samples, False)
    head, col = found

    def blank(row: list) -> list:
        return [("" if i == col else c) for i, c in enumerate(row)]

    groups: dict[str, list[tuple[int, list]]] = {}
    current = ""
    for line, row in enumerate(rows[head + 1:], start=head + 2):
        cells = [_cell(c) for c in row]
        if not any(cells):
            continue
        if col < len(cells) and cells[col]:
            current = cells[col]
        groups.setdefault(current, []).append((line, blank(row)))

    result = ScreeningImport(by_sample_column=True)
    for number, (key, items) in enumerate(groups.items(), start=1):
        panel = parse_antibody_table([blank(rows[head])] + [r for _, r in items])
        lines = [head + 1] + [line for line, _ in items]     # local -> file row
        for item in panel.antibodies:
            item.source_row = lines[item.source_row - 1]
        for item in panel.skipped:
            item.source_row = lines[item.source_row - 1]
        result.samples.append(ScreeningSample(number, key, panel))
    return result


def find_sample(imported: ScreeningImport, typed: str) -> ScreeningSample | None:
    """The sample whose ID equals what the user typed (case and spaces ignored)."""
    want = re.sub(r"\s+", "", typed).casefold()
    if not want:
        return None
    for sample in imported.samples:
        if re.sub(r"\s+", "", sample.key).casefold() == want:
            return sample
    return None


@dataclass
class BeadReview:
    label: str                    # "B44 (B*44:02)"
    specificity: str              # vendor serology, "B44"
    mfi: int
    hla_class: str
    verdict: str
    reasons: list[str]
    refs: list[str]
    pattern: str = ""             # self-allele | self-serology | self-eplets |
                                  # single-bead | unexplained | shared-eplet
    borderline: str = ""          # BORDERLINE_POSITIVE when just above its cutoff
    raw: float | None = None      # raw run only: the sample's raw MFI on this bead
    nc_serum: float | None = None # ... and the negative control serum's

    @property
    def over_nc(self) -> float | None:
        """Sample raw MFI as a multiple of the NC serum's on the same bead."""
        if self.raw is None or not self.nc_serum:
            return None
        return self.raw / max(self.nc_serum, 1.0)


@dataclass
class DsaReview:
    donor_entry: str
    antibody: str                 # the antibody specificity it meets
    mfi: int
    verdict: str
    reasons: list[str]
    refs: list[str]
    borderline: str = ""          # BORDERLINE_POSITIVE when just above its cutoff


@dataclass
class ScreeningReview:
    sample: str                   # "Sample 3"
    cutoff: "int | MfiCutoffs"
    beads: list[BeadReview]
    dsa: list[DsaReview] = field(default_factory=list)
    recipient_typed: bool = False
    donor_typed: bool = False
    eplet_source: str = ""
    notes: list[str] = field(default_factory=list)
    unmapped_donor: list[str] = field(default_factory=list)
    # Beads just under their cutoff: (label, MFI, cutoff). Not positive, listed.
    near: list[tuple[str, int, int]] = field(default_factory=list)
    near_dsa: list[str] = field(default_factory=list)
    # Section 4e: run controls, the reviewer's decisions, change from earlier sera.
    well: str = ""
    value_kind: str = "mfi"
    checks: list["ControlCheck"] = field(default_factory=list)
    qc_excluded: list[str] = field(default_factory=list)
    decisions: dict[str, str] = field(default_factory=dict)     # bead label -> decision
    history: "HistoryComparison | None" = None

    @property
    def cutoffs(self) -> MfiCutoffs:
        return as_cutoffs(self.cutoff)

    def count(self, verdict: str) -> int:
        return sum(b.verdict == verdict for b in self.beads)

    def decision(self, label: str) -> str:
        """The reviewer's call on a positive bead; positive until they say otherwise."""
        return self.decisions.get(label, DECISION_POSITIVE)

    @property
    def final_beads(self) -> list[BeadReview]:
        """The positive list as signed out: every positive bead not excluded."""
        return [b for b in self.beads if self.decision(b.label) != DECISION_EXCLUDED]

    @property
    def excluded_beads(self) -> list[BeadReview]:
        return [b for b in self.beads if self.decision(b.label) == DECISION_EXCLUDED]

    @property
    def unresolved_beads(self) -> list[BeadReview]:
        return [b for b in self.beads if self.decision(b.label) == DECISION_UNRESOLVED]

    @property
    def checks_to_review(self) -> list["ControlCheck"]:
        return [c for c in self.checks if c.status == CONTROL_REVIEW]

    @property
    def cited(self) -> list[str]:
        keys = [k for item in self.beads + self.dsa for k in item.refs]
        keys += [k for c in self.checks for k in c.refs]
        if self.history is not None:
            keys += [k for _, refs in self.history.warnings for k in refs]
        keys += [k for _, refs in screening_comments(self) for k in refs]
        return list(dict.fromkeys(list(CORE_REFERENCES) + keys))


def _own_allele(bead_allele: str, recipient: list[str]) -> str | None:
    """The patient's allele a bead chain equals, at 2 fields (1-field cannot tell)."""
    for own in recipient:
        if ":" in own and ":" in bead_allele and alleles_match(bead_allele, own):
            return own
    return None


def _few(items, n: int = 6) -> str:
    items = list(items)
    return ", ".join(items[:n]) + (f" (+{len(items) - n} more)" if len(items) > n else "")


def _bead_alleles(item: ImportedAntibody) -> tuple[str, ...]:
    source = item.molecular or (item.specificity if "*" in item.specificity else "")
    pair = heterodimer(source)
    return pair or tuple(normalize_allele(a) for a in ALLELE_RE.findall(source))


def review_screening(sample: ScreeningSample,
                     mfi_cutoff: "int | MfiCutoffs" = DEFAULT_MFI_CUTOFF, *,
                     recipient_alleles: list[str] | None = None,
                     donor_alleles: list[str] | None = None,
                     eplet_table: dict[str, frozenset[str]] | None = None,
                     eplet_source: str = "",
                     decisions: dict[str, str] | None = None,
                     value_kind: str = "mfi") -> ScreeningReview:
    """False-positive review of one sample's positive beads, and its DSA.

    `decisions` holds the reviewer's call per positive bead label (see
    DECISIONS); a bead without one stays positive.
    """
    recipient = [normalize_allele(a) for a in recipient_alleles or [] if a.strip()]
    molecular_self = [a for a in recipient if "*" in a]
    self_antigens = {allele_to_serology(a).antigen for a in recipient} - {None}
    donor = [a.strip() for a in donor_alleles or [] if a.strip()]

    beads, _ = beads_from_import(sample.panel)
    by_label = {b.label: b for b in beads}
    analysis = (eplet_antibody_analysis(beads, eplet_table, molecular_self, mfi_cutoff,
                                        [d for d in donor if "*" in d])
                if eplet_table else None)
    self_eplets: set[str] = set()
    self_known = bool(molecular_self)
    if eplet_table:
        for allele in molecular_self:
            eplets = eplets_of(allele, eplet_table)
            if eplets is None:
                self_known = False
            else:
                self_eplets |= eplets

    review = ScreeningReview(sample.name, mfi_cutoff, [], recipient_typed=bool(recipient),
                             donor_typed=bool(donor), eplet_source=eplet_source,
                             well=sample.well, value_kind=value_kind,
                             checks=list(sample.checks), qc_excluded=list(sample.qc_excluded),
                             decisions=dict(decisions or {}))
    for item in sample.positives(mfi_cutoff):
        bead = by_label.get(item.label)
        alleles = _bead_alleles(item)
        klass = _gene_class(alleles[0]) if alleles else antibody_class(item.specificity)
        verdict, reasons, refs, pattern = FP_NOT_ASSESSED, [], [], ""

        own = [(a, _own_allele(a, molecular_self)) for a in alleles]
        if alleles and all(o for _, o in own):
            verdict, pattern = FP_LIKELY, "self-allele"
            reasons.append(
                f"The bead is the patient's own {'/'.join(o for _, o in own)}. An "
                "alloantibody does not react with self HLA: reactivity to a self allele "
                "on a single antigen bead is typical of antibody to denatured (cryptic) "
                "HLA on the bead.")
            refs += ["grenzi2013", "devriese2023", "jucaud2017", "mohammed2026"]
        elif any(o for _, o in own):
            reasons.append(f"One chain ({_few(o for _, o in own if o)}) is the patient's "
                           "own; an alloantibody would see the other chain.")
        elif not alleles and item.specificity in self_antigens:
            verdict, pattern = FP_POSSIBLE, "self-serology"
            reasons.append(
                f"Same serologic antigen as the patient's own {item.specificity}, and the "
                "bead's allele is not given: self-reactivity cannot be told from an "
                "allele-specific antibody.")
            refs += ["grenzi2013", "du2026"]

        if verdict != FP_LIKELY and analysis is not None and bead is not None:
            if bead.eplets is None:
                reasons.append("Bead allele not in the eplet table: eplets not assessed.")
            elif self_known and not (bead.eplets - self_eplets):
                verdict, pattern = FP_LIKELY, "self-eplets"
                reasons.append(
                    "Every eplet on this bead is also on the patient's own alleles: there "
                    "is no foreign eplet for an alloantibody to recognise (HLAMatchmaker "
                    "principle).")
                refs += ["duq2002", "devriese2023", "kramer2019"]
            else:
                fits = [c for c in analysis.candidates
                        if c.consistent and c.hla_class == bead.hla_class
                        and bead.label in c.positive_beads]
                shared = [c for c in fits if len(c.positive_beads) > 1]
                if shared:
                    verdict, pattern = FP_SUPPORTED, "shared-eplet"
                    best = max(shared, key=lambda c: len(c.positive_beads))
                    others = len(best.positive_beads) - 1
                    reasons.append(
                        f"Eplet {best.eplet} is shared with {others} other positive "
                        f"bead{'s' if others > 1 else ''} and is on no negative bead"
                        + (f" (also fitting: {_few(c.eplet for c in shared if c is not best)})"
                           if len(shared) > 1 else "") + ".")
                    refs += ["duq2014", "elawar2007"]
                elif fits:
                    verdict, pattern = FP_POSSIBLE, "single-bead"
                    reasons.append(
                        f"Only eplet(s) {_few(c.eplet for c in fits)} fit, and no other "
                        "positive bead carries them: a single-bead pattern, either an "
                        "allele-specific antibody or antibody to denatured antigen.")
                    refs += ["mccaughan2019", "oaks2014", "du2026"]
                else:
                    verdict, pattern = FP_POSSIBLE, "unexplained"
                    foreign = sorted(bead.eplets - self_eplets)
                    reasons.append(
                        "No eplet explains it: each of its foreign eplets ("
                        f"{_few(foreign) or 'none listed'}) is also on a negative bead. "
                        "Isolated reactivity like this is typical of denatured or cryptic "
                        "HLA, of 'natural' cross-reactive antibody, or of an epitope not in "
                        "the eplet table.")
                    refs += ["mccaughan2019", "oaks2014", "jacob2011", "morales2008",
                             "kramer2019"]
        elif bead is None and verdict == FP_NOT_ASSESSED:
            reasons.append("Vendor serology only (no allele name): eplets cannot be "
                           "assigned.")
        elif analysis is None and verdict == FP_NOT_ASSESSED:
            reasons.append("No eplet table loaded: only the self-allele check was made.")
        raw, nc_serum = sample.controls.get(item.label, (None, None))
        review.beads.append(BeadReview(item.label, item.specificity, item.mfi, klass,
                                       verdict, reasons, list(dict.fromkeys(refs)), pattern,
                                       review.cutoffs.zone(item.specificity, item.mfi),
                                       raw, nc_serum))
    review.near = [(a.label, a.mfi, cut) for a, cut in sample.near_cutoff(mfi_cutoff)]

    review.beads.sort(key=lambda b: (_VERDICT_ORDER.index(b.verdict), -b.mfi))
    if not recipient:
        review.notes.append("No recipient typing: the self-allele and self-eplet checks "
                            "were not possible.")
    elif analysis is not None and analysis.self_missing:
        review.notes.append("Patient alleles missing from the eplet table: "
                            + _few(analysis.self_missing))
    if analysis is not None:
        review.notes.append("Eplet consistency assumes negative beads are true negatives; "
                            "a prozone effect can make a true eplet look inconsistent.")
    if donor:
        _review_dsa(review, sample, donor, analysis, eplet_table)
    return review


def _review_dsa(review: ScreeningReview, sample: ScreeningSample, donor: list[str],
                analysis: EpletAnalysis | None,
                eplet_table: dict[str, frozenset[str]] | None) -> None:
    cutoff = review.cutoff
    cutoffs = review.cutoffs
    flagged = {b.label: b for b in review.beads if b.verdict in (FP_LIKELY, FP_POSSIBLE)}
    xm = virtual_crossmatch(Donor("donor", donor), Recipient("sample", sample.panel.to_results()),
                            cutoff)
    review.unmapped_donor = list(xm.unmapped_alleles)

    def meets(item: ImportedAntibody, target: str) -> bool:
        if normalize_specificity(item.specificity) == target:
            return True
        targets, _ = antibody_targets(item.specificity)
        return target in targets or ("*" in target and any(
            alleles_match(a, target) for a in _bead_alleles(item)))

    def behind(entry: str, antigen: str) -> bool:
        if "*" in antigen:
            return "*" in entry and alleles_match(entry, antigen)
        return allele_to_serology(entry).antigen == antigen

    covered: set[str] = set()
    for hit in xm.hits:
        same = [it for it in sample.panel.antibodies if meets(it, hit.matched_specificity)]
        positive = [it for it in same if cutoffs.positive(it.specificity, it.mfi)]
        bad = [it for it in positive if it.label in flagged]
        for entry in [d for d in donor if behind(d, hit.donor_antigen)] or [hit.donor_antigen]:
            covered.add(normalize_allele(entry))
            verdict, reasons, refs = DSA_UNRESOLVED, [], []
            two_fields = "*" in entry and ":" in entry
            own = [it for it in same if two_fields and any(
                ":" in a and alleles_match(a, entry) for a in _bead_alleles(it))]
            own_pos = [it for it in own if cutoffs.positive(it.specificity, it.mfi)]
            if own_pos:
                # A single-bead pattern on the donor's OWN allele is what an
                # allele-specific antibody looks like: a caution, not a doubt.
                worst = [flagged[it.label] for it in own_pos if it.label in flagged
                         and flagged[it.label].pattern != "single-bead"]
                caution = [flagged[it.label] for it in own_pos if it.label in flagged
                           and flagged[it.label].pattern == "single-bead"]
                if worst and len(worst) == len(own_pos):
                    verdict = DSA_QUESTIONABLE
                    reasons.append(f"The bead of the donor's allele ({_few(b.label for b in worst)}) "
                                   f"is positive but flagged: {worst[0].reasons[0]}")
                    refs += worst[0].refs
                else:
                    verdict = DSA_ALLELE
                    reasons.append(f"The bead of the donor's own allele is positive: "
                                   f"{_few(f'{it.label} {it.mfi}' for it in own_pos)}.")
                    refs += ["tait2013"]
                    if caution:
                        reasons.append("Its reactivity is confined to this bead: an "
                                       "allele-specific antibody to the donor's allele, or "
                                       "denatured antigen; confirm with a cell-based "
                                       "crossmatch.")
                        refs += ["du2026", "mccaughan2019"]
            elif own:
                verdict = DSA_NOT_ALLELE
                reasons.append(
                    f"The bead of the donor's allele {entry} is negative "
                    f"({_few(f'{it.label} {it.mfi}' for it in own)}); the anti-"
                    f"{hit.matched_specificity} reactivity is on other allele(s): "
                    f"{_few(it.label for it in positive) or '-'}. An allele-specific "
                    "antibody does not react with this donor; confirm with a cell-based "
                    "crossmatch.")
                if "DQ" in entry or "DP" in entry:
                    reasons.append("For DQ/DP the bead's alpha/beta pairing may differ "
                                   "from the donor's.")
                refs += ["du2026", "lim2024"]
            elif two_fields and analysis is not None and eplet_table is not None \
                    and eplets_of(entry, eplet_table) is not None:
                labels = {it.label for it in positive}
                explaining = [c for c in analysis.candidates if c.consistent
                              and labels & set(c.positive_beads)]
                carried = [c.eplet for c in explaining
                           if c.eplet in eplets_of(entry, eplet_table)]
                if carried:
                    verdict = DSA_EPLET
                    reasons.append(f"No bead for the donor's allele {entry}, but it carries "
                                   f"eplet(s) {_few(carried)} that explain the positive "
                                   f"anti-{hit.matched_specificity} bead(s).")
                    refs += ["duq2014", "star2019"]
                elif explaining:
                    verdict = DSA_NOT_EPLET
                    reasons.append(f"The positive anti-{hit.matched_specificity} beads are "
                                   f"explained by eplet(s) {_few(c.eplet for c in explaining)}, "
                                   f"none of which is on the donor's {entry}: possibly an "
                                   "allele-specific antibody the donor lacks. Confirm with a "
                                   "cell-based crossmatch.")
                    refs += ["du2026", "lim2024", "kramer2019"]
                elif positive and len(bad) == len(positive):
                    verdict, refs = DSA_QUESTIONABLE, refs + [
                        k for it in bad for k in flagged[it.label].refs]
                    reasons.append(f"No eplet explains the positive anti-"
                                   f"{hit.matched_specificity} beads, and every one is "
                                   f"flagged ({_few(it.label for it in bad)}).")
                else:
                    reasons.append("No eplet explains the positive beads; see the "
                                   "false-positive review.")
            elif positive and len(bad) == len(positive):
                verdict = DSA_QUESTIONABLE
                reasons.append(f"Every positive anti-{hit.matched_specificity} bead is "
                               f"flagged as a possible false positive "
                               f"({_few(it.label for it in bad)}).")
                refs += [k for it in bad for k in flagged[it.label].refs]
            elif not two_fields:
                reasons.append(f"Donor typed at antigen or 1-field level ({entry}): an "
                               "allele-level assignment needs 2-field donor typing.")
                refs += ["lim2024", "star2017"]
            else:
                reasons.append(f"No bead for the donor's allele {entry} and no eplet data "
                               "for it.")
            review.dsa.append(DsaReview(entry, hit.matched_specificity, hit.mfi, verdict,
                                        reasons, list(dict.fromkeys(refs))))

    # A donor allele the serology source cannot read still meets its own bead.
    for entry in review.unmapped_donor:
        own_pos = [it for it in sample.positives(cutoff) if ":" in entry and any(
            ":" in a and alleles_match(a, entry) for a in _bead_alleles(it))]
        if own_pos:
            covered.add(normalize_allele(entry))
            review.dsa.append(DsaReview(
                entry, own_pos[0].specificity, own_pos[0].mfi, DSA_ALLELE,
                [f"No serology for the donor's {entry}, but its own bead is positive: "
                 f"{_few(f'{it.label} {it.mfi}' for it in own_pos)}."], ["tait2013"]))

    if analysis is not None:
        extra: dict[str, list[tuple[str, list[str]]]] = {}
        for allele, eplet, beads in analysis.donor_hits:
            if allele not in covered and not any(alleles_match(allele, c) for c in covered
                                                 if "*" in c):
                extra.setdefault(allele, []).append((eplet, beads))
        for allele, found in extra.items():
            beads = sorted({b for _, b_list in found for b in b_list})
            review.dsa.append(DsaReview(
                allele, "eplet " + _few(e for e, _ in found), 0, DSA_POSSIBLE,
                [f"Donor allele {allele} carries eplet(s) {_few(e for e, _ in found)}, which "
                 f"explain positive bead(s) {_few(beads)} though no bead of the donor's "
                 "antigen is positive. Not in the serologic crossmatch: review."],
                ["duq2014", "kramer2019"]))
    for d in review.dsa:
        if d.mfi and any(h.matched_specificity == d.antibody for h in xm.borderline_hits):
            d.borderline = BORDERLINE_POSITIVE
    review.near_dsa = [f"donor {h.donor_antigen} vs anti-{vendor_name(h.matched_specificity)} "
                       f"(MFI {h.mfi})" for h in xm.near_cutoff]
    review.dsa.sort(key=lambda d: (_DSA_ORDER.index(d.verdict), -d.mfi))


# ---------------------------------------------------------------------------
# 4e. Screening runs: controls, the final positive list, earlier sera
# ---------------------------------------------------------------------------
#
# The screening workspace has one job: the most accurate positive antibody
# list for each serum, from a One Lambda or Immucor single antigen bead run.
#
#   CONTROLS   An xPONENT raw run carries its own controls: the NC and PC
#              beads in every well, and a negative (and often a positive)
#              control SERUM well. Each sample is checked against them before
#              any bead is called (`screening_run`). The limits are the
#              laboratory's (SOP, lot IFU); the defaults are placeholders.
#   REVIEW     Every positive bead gets the false-positive review above, then
#              the REVIEWER decides: positive, unresolved or excluded. Nothing
#              leaves the positive list without that decision, and an excluded
#              bead stays listed in the report with its reason.
#   HISTORY    A sample's result can be saved as a RECORD file (CSV, no
#              identifiers: the lab files it with the patient's chart) and
#              loaded again next time, so each bead is compared with the
#              earlier sera: new, gone, rising, falling (`compare_history`).
#
# The vendor exports a value per bead; which value (raw, BC, NBG) and which
# cutoff a lab reports is its SOP, and MFI is not comparable between vendors,
# kits, lots or instruments (see REFERENCES), so each record carries them.

KIT_VENDORS = ("One Lambda LABScreen Single Antigen",
               "Immucor (Werfen) LIFECODES Single Antigen", "Other")

VALUE_LABELS = {
    "nbg": "NBG: BC minus the negative control serum's BC on the same bead",
    "bc": "BC: raw MFI minus the sample's own NC bead",
    "raw": "Raw MFI",
    "mfi": "MFI as exported by the vendor software or LIS",
}

CONTROL_PASS = "pass"
CONTROL_REVIEW = "review"
CONTROL_NOT_CHECKED = "not checked"

DECISION_POSITIVE = "positive"
DECISION_UNRESOLVED = "unresolved"
DECISION_EXCLUDED = "excluded"
DECISIONS = (DECISION_POSITIVE, DECISION_UNRESOLVED, DECISION_EXCLUDED)

# Misra 2023 took a negative-control value of 500 or more as high background.
DEFAULT_NC_BEAD_MAX = 500
# Placeholder: the lot IFU gives the positive-control acceptance value.
DEFAULT_PC_BEAD_MIN = 1000
# MFI varied about 25% between laboratories on one SOP (Reed 2013). A lab
# should set this from its own reproducibility data.
DEFAULT_CHANGE_PCT = 25
# Guidicelli 2013: a fall of >= 75% in an antibody above 8000 was a prozone.
PROZONE_STRONG_MFI = 8000
PROZONE_DROP = 0.75


@dataclass
class ControlLimits:
    """The laboratory's acceptance limits for a run; None = not checked."""
    min_count: int = MIN_BEAD_COUNT
    nc_bead_max: int | None = DEFAULT_NC_BEAD_MAX
    pc_bead_min: int | None = DEFAULT_PC_BEAD_MIN
    nc_serum_max: int | None = None      # NC serum on an antigen bead (raw)


@dataclass
class ControlCheck:
    item: str                 # "NC bead", "PC bead", "Bead count", ...
    value: str
    limit: str
    status: str               # CONTROL_PASS | CONTROL_REVIEW | CONTROL_NOT_CHECKED
    note: str = ""
    refs: list[str] = field(default_factory=list)


def _control_value(well: Well, beads: set[int], pick) -> float | None:
    values = [well.values[b] for b in beads if b in well.values]
    return pick(values) if values else None


def _bead_item(specificity: str, value: int, row: int) -> ImportedAntibody:
    """A lot-file name as the vendor reports it: 'A1 (A*01:01)' for an allele
    with a serologic antigen, the allele itself otherwise (DPB1, DQA1, dimers)."""
    name = re.sub(r"^HLA-", "", specificity.strip(), flags=re.IGNORECASE)
    if "*" in name and heterodimer(name) is None and ALLELE_RE.fullmatch(name):
        allele = two_field(normalize_allele(name))
        call = allele_to_serology(allele)
        if call.antigen and _gene_class(allele) and \
                allele.split("*")[0] not in ALLELE_LEVEL_GENES:
            return ImportedAntibody(call.antigen, value, row, molecular=allele)
        return ImportedAntibody(allele, value, row)
    return ImportedAntibody(name, value, row)


def _is_control_name(name: str, names: tuple[str, ...]) -> bool:
    lowered = name.strip().lower()
    return any(lowered == n or lowered.startswith(n + " ") or lowered.startswith(n + "-")
               or lowered.startswith(n + "_") for n in names)


def guess_control_wells(run: LuminexRun) -> tuple[str | None, str | None]:
    """(negative, positive) control serum wells, by the names labs give them
    ("NC", "Negative Control", "NS", "PC", ...). Only a guess the user confirms."""
    negative = positive = None
    for well in run.wells:
        if negative is None and _is_control_name(
                well.sample, NEGATIVE_CONTROL_NAMES + ("ns", "neg", "nhs", "ncs")):
            negative = well.location
        elif positive is None and _is_control_name(
                well.sample, POSITIVE_CONTROL_NAMES + ("ps", "pos", "pcs")):
            positive = well.location
    return negative, positive


def screening_run(run: LuminexRun, bead_map: BeadMap, *,
                  negative_serum: str | None = None,
                  positive_serum: str | None = None,
                  value: str = "nbg",
                  limits: ControlLimits | None = None,
                  cutoff: "int | MfiCutoffs" = DEFAULT_MFI_CUTOFF) -> ScreeningImport:
    """A raw xPONENT run -> one screening sample per well, controls checked.

    Control serum wells are not samples. Each sample keeps its full panel
    (negatives included) in the chosen value; a bead that fails QC (too few
    events, not in the lot file, no value) is left out of the panel and
    listed in `qc_excluded` with the reason, never dropped silently.
    """
    limits = limits or ControlLimits()
    cutoffs = as_cutoffs(cutoff)
    if value == "nbg" and not negative_serum:
        raise ValueError("NBG needs the negative control serum well; choose it, "
                         "or use BC or raw MFI.")
    nc_well = run.well(negative_serum) if negative_serum else None
    pc_well = run.well(positive_serum) if positive_serum else None
    if negative_serum and nc_well is None:
        raise ValueError(f"No well {negative_serum!r} in the run.")
    if positive_serum and pc_well is None:
        raise ValueError(f"No well {positive_serum!r} in the run.")

    result = ScreeningImport(by_sample_column=True, source="xponent", value_kind=value)
    checks = result.run_checks
    if not bead_map.negative_control:
        checks.append(ControlCheck("Lot file", "no NC bead", "NC bead named in the lot "
                                   "file", CONTROL_REVIEW, "BC and NBG need the NC bead."))
    unmapped = sorted({b for w in run.wells for b in w.values}
                      - set(bead_map.specificities) - bead_map.negative_control
                      - bead_map.positive_control)
    checks.append(ControlCheck(
        "Lot file", f"{len(unmapped)} region(s) not in it" if unmapped else "all regions",
        "every region in the lot file", CONTROL_REVIEW if unmapped else CONTROL_PASS,
        ("Check that the lot file matches the kit lot. Regions: "
         + _few(map(str, unmapped))) if unmapped else ""))

    nc_serum_raw: dict[int, float] = dict(nc_well.values) if nc_well else {}
    if nc_well is None:
        checks.append(ControlCheck("Negative control serum", "none chosen", "one well",
                                   CONTROL_NOT_CHECKED, "Without it NBG cannot be "
                                   "computed and beads cannot be compared with it."))
    else:
        antigen = {b: v for b, v in nc_well.values.items()
                   if bead_map.role(b) == "antigen" and b in bead_map.specificities}
        top = max(antigen.values()) if antigen else None
        high = ([bead_map.specificities[b] for b, v in antigen.items()
                 if v > limits.nc_serum_max] if limits.nc_serum_max is not None else [])
        checks.append(ControlCheck(
            f"Negative control serum ({nc_well.location})",
            f"highest antigen bead {top:.0f}" if top is not None else "no antigen beads",
            f"<= {limits.nc_serum_max} on every antigen bead"
            if limits.nc_serum_max is not None else "not set",
            (CONTROL_REVIEW if high else CONTROL_PASS)
            if limits.nc_serum_max is not None else CONTROL_NOT_CHECKED,
            ("Reactive beads: " + _few(high)) if high else ""))
    if pc_well is not None:
        pc_beads = normalize_well(run, pc_well.location, bead_map,
                                  negative_serum=nc_well.location if nc_well else None,
                                  min_count=limits.min_count)
        positive = [b for b in pc_beads if b.role == "antigen" and b.specificity
                    and b.value(value) is not None
                    and cutoffs.positive(b.specificity, b.value(value))]
        tested = [b for b in pc_beads if b.role == "antigen" and b.specificity]
        checks.append(ControlCheck(
            f"Positive control serum ({pc_well.location})",
            f"{len(positive)} of {len(tested)} antigen beads positive",
            "reactive as expected for the control lot",
            CONTROL_REVIEW if not positive else CONTROL_PASS,
            "" if positive else "No positive bead: the run may have failed."))

    controls = {w for w in (negative_serum, positive_serum) if w}
    number = 0
    for well in run.wells:
        if well.location in controls or well.sample in controls:
            continue
        number += 1
        sample = ScreeningSample(number, well.sample, AntibodyImport(method="raw"),
                                 well=well.location)
        beads = normalize_well(run, well.location, bead_map,
                               negative_serum=nc_well.location if nc_well else None,
                               min_count=limits.min_count)
        nc_bead = _control_value(well, bead_map.negative_control, min)
        pc_bead = _control_value(well, bead_map.positive_control, max)
        if nc_bead is None:
            sample.checks.append(ControlCheck("NC bead", "—", "in the lot file",
                                              CONTROL_REVIEW, "No NC bead value."))
        elif limits.nc_bead_max is None:
            sample.checks.append(ControlCheck("NC bead", f"{nc_bead:.0f}", "not set",
                                              CONTROL_NOT_CHECKED))
        else:
            high = nc_bead > limits.nc_bead_max
            sample.checks.append(ControlCheck(
                "NC bead", f"{nc_bead:.0f}", f"<= {limits.nc_bead_max}",
                CONTROL_REVIEW if high else CONTROL_PASS,
                "High background: non-specific binding can raise every bead. Consider "
                "serum treatment (e.g. EDTA, adsorption) and a retest." if high else "",
                ["misra2023"] if high else []))
        if pc_bead is None:
            sample.checks.append(ControlCheck("PC bead", "—", "in the lot file",
                                              CONTROL_NOT_CHECKED))
        elif limits.pc_bead_min is None:
            sample.checks.append(ControlCheck("PC bead", f"{pc_bead:.0f}", "not set",
                                              CONTROL_NOT_CHECKED))
        else:
            low = pc_bead < limits.pc_bead_min
            sample.checks.append(ControlCheck(
                "PC bead", f"{pc_bead:.0f}", f">= {limits.pc_bead_min}",
                CONTROL_REVIEW if low else CONTROL_PASS,
                "Low IgG signal: a failed well or interference such as the complement "
                "prozone effect; strong antibodies may read weak or negative. Consider "
                "EDTA treatment or dilution." if low else "",
                ["weinstock2013", "schnaidt2011", "kim2019"] if low else []))
        if nc_bead is not None and pc_bead is not None and nc_bead > 0:
            sample.checks.append(ControlCheck("PC / NC ratio", f"{pc_bead / nc_bead:.1f}",
                                              "per lot IFU", CONTROL_NOT_CHECKED))
        weak = [b for b in beads if any("low bead count" in f for f in b.flags)]
        sample.checks.append(ControlCheck(
            "Bead count", f"{len(weak)} region(s) low" if weak else "all regions",
            f">= {limits.min_count} events", CONTROL_REVIEW if weak else CONTROL_PASS,
            ("Left out of the calls: " + _few(str(b.specificity or b.bead_id) for b in weak))
            if weak else ""))

        for bead in beads:
            if bead.role != "antigen":
                continue
            name = bead.specificity or f"region {bead.bead_id}"
            number_value = bead.value(value)
            if bead.flags or not bead.specificity or number_value is None:
                reason = "; ".join(bead.flags) or f"no {value.upper()} value"
                sample.qc_excluded.append(f"{name} ({reason})")
                continue
            item = _bead_item(bead.specificity, int(round(number_value)), bead.bead_id)
            sample.panel.antibodies.append(item)
            sample.controls[item.label] = (bead.raw, nc_serum_raw.get(bead.bead_id))
        result.samples.append(sample)
    return result


def screening_comments(review: ScreeningReview) -> list[tuple[str, list[str]]]:
    """The report's interpretive comments, each with its reference keys.

    Standard sentences built from the findings, so every report words the
    same finding the same way. The reviewer's own comments come after them.
    """
    out: list[tuple[str, list[str]]] = []
    to_review = review.checks_to_review
    if review.checks:
        out.append(("Controls: " + ("; ".join(f"{c.item} {c.value} ({c.limit})"
                                              for c in to_review) + " to review."
                                    if to_review else "all checked controls within limits."),
                    [k for c in to_review for k in c.refs]))
    final, excluded = review.final_beads, review.excluded_beads
    out.append((f"{len(review.beads)} bead(s) at or above the cutoff; {len(final)} kept "
                f"in the final positive list"
                + (f" ({len(review.unresolved_beads)} unresolved)"
                   if review.unresolved_beads else "")
                + (f", {len(excluded)} excluded by the reviewer: "
                   + _few(b.label for b in excluded) if excluded else "") + ".", []))
    flagged = [b for b in final if b.verdict in (FP_LIKELY, FP_POSSIBLE)]
    if flagged:
        out.append((f"{len(flagged)} bead(s) in the positive list show a pattern typical "
                    "of reactivity to denatured or cryptic HLA (" + _few(b.label for b in flagged)
                    + "). Confirmation with acid-treated beads or iBeads, a second vendor's "
                    "kit or adsorption is advised before they are excluded.",
                    ["mccaughan2019", "oaks2014", "bertrand2019"]))
    borderline = [b for b in final if b.borderline]
    if borderline:
        out.append(("Borderline positive (within the zone above the cutoff): "
                    + _few(b.label for b in borderline)
                    + ". MFI is not antibody strength; a retest or titration may help.",
                    ["tambur2015"]))
    if review.near:
        out.append(("Just under the cutoff, not called positive: "
                    + _few(f"{label} {mfi}" for label, mfi, _ in review.near) + ".", []))
    history = review.history
    if history is not None and history.records:
        parts = []
        for status in (TREND_NEW, TREND_GONE, TREND_UP, TREND_DOWN):
            beads = [t.label for t in history.trends if t.status == status]
            if beads:
                parts.append(f"{status}: {_few(beads)}")
        out.append((f"Compared with {history.describe_previous()}: "
                    + ("; ".join(parts) if parts else "no change beyond "
                       f"±{history.change_pct:g}%") + ".", ["reed2013"]))
        for text, refs in history.warnings:
            out.append((text, refs))
    groups = final_antigens(review)
    listed = [f"{k}: {', '.join(v)}" for k, v in groups.items() if v]
    if listed:
        out.append(("Positive specificities (antigen level): " + "; ".join(listed)
                    + ". Listing them as unacceptable antigens is a clinical decision "
                      "under the program's policy.", ["tait2013"]))
    return out


def final_antigens(review: ScreeningReview) -> dict[str, list[str]]:
    """The final positive list at antigen level, by class, strongest first.

    Alleles become their serologic antigen; DQA1/DPA1/DPB1 stay alleles
    (they have no serology). Anything with no equivalent goes to "Other".
    """
    strongest: dict[str, tuple[str, int]] = {}
    for bead in review.final_beads:
        targets, failed = antibody_targets(bead.specificity)
        for name in targets or ([bead.specificity] if failed else []):
            klass = _gene_class(name) if "*" in name else antibody_class(name)
            group = {"I": "Class I", "II": "Class II"}.get(klass, klass or "Other")
            if name not in strongest or bead.mfi > strongest[name][1]:
                strongest[name] = (group, bead.mfi)
    groups: dict[str, list[str]] = {"Class I": [], "Class II": [], "Other": []}
    for name, (group, _) in sorted(strongest.items(), key=lambda kv: -kv[1][1]):
        groups.setdefault(group if group in groups else "Other", []).append(vendor_name(name))
    return groups


# --- records of earlier sera ---------------------------------------------------

RECORD_MAGIC = "#Open HLA vXM screening record"
RECORD_COLUMNS = ("Bead", "Specificity", "Allele", "Value", "Call", "Decision")

TREND_NEW = "new positive"
TREND_GONE = "no longer positive"
TREND_UP = "rising"
TREND_DOWN = "falling"
TREND_STABLE = "stable"
TREND_NEGATIVE = "negative"
TREND_NOT_BEFORE = "not tested before"
TREND_NOT_NOW = "not in this serum"
_TREND_ORDER = (TREND_NEW, TREND_UP, TREND_DOWN, TREND_GONE, TREND_STABLE,
                TREND_NOT_BEFORE, TREND_NOT_NOW, TREND_NEGATIVE)


@dataclass
class RecordBead:
    label: str
    specificity: str
    allele: str
    value: int
    call: str              # "positive" | "negative"
    decision: str          # DECISIONS, or "" for a negative bead

    @property
    def final(self) -> bool:
        return self.call == "positive" and self.decision != DECISION_EXCLUDED


@dataclass
class ScreeningRecord:
    name: str                                       # the file name, as uploaded
    settings: dict[str, str] = field(default_factory=dict)
    beads: dict[str, RecordBead] = field(default_factory=dict)   # match key -> bead

    @property
    def test_date(self) -> str:
        return self.settings.get("Test date", "")

    @property
    def label(self) -> str:
        return self.test_date or self.name


def _match_key(specificity: str, allele: str) -> str:
    """Beads are matched across sera by allele when known, else by name."""
    return (two_field(normalize_allele(allele)) if allele else
            normalize_specificity(specificity)).upper()


def screening_record_csv(review: ScreeningReview, sample: ScreeningSample, *,
                         settings: list[tuple[str, str]]) -> str:
    """One serum's full panel and calls as a record file (CSV), for the next time.

    No sample name or patient identifier is written: the laboratory files the
    record with the patient's chart, where it belongs.
    """
    buffer = io.StringIO()
    writer = csv.writer(buffer, lineterminator="\n")
    writer.writerow([RECORD_MAGIC, "1"])
    for key, value in settings:
        writer.writerow([f"#{key}", value])
    writer.writerow(list(RECORD_COLUMNS))
    positive = {b.label for b in review.beads}
    for item in sorted(sample.panel.antibodies, key=lambda a: -a.mfi):
        allele = item.molecular or (item.specificity if "*" in item.specificity else "")
        call = "positive" if item.label in positive else "negative"
        writer.writerow([item.label, item.specificity, allele, item.mfi, call,
                         review.decision(item.label) if call == "positive" else ""])
    return buffer.getvalue()


def parse_screening_record(text: str, name: str = "") -> ScreeningRecord:
    """Read a record file written by `screening_record_csv`."""
    rows = list(csv.reader(io.StringIO(text.lstrip("﻿"))))
    if not rows or not rows[0] or rows[0][0].strip() != RECORD_MAGIC:
        raise ValueError(f"{name or 'This file'} is not a screening record saved by "
                         "this program.")
    record = ScreeningRecord(name)
    header = None
    for row in rows[1:]:
        cells = [c.strip() for c in row]
        if not any(cells):
            continue
        if cells[0].startswith("#"):
            record.settings[cells[0][1:].strip()] = cells[1] if len(cells) > 1 else ""
            continue
        if header is None:
            header = [c.lower() for c in cells]
            continue
        values = dict(zip(header, cells))
        number = parse_mfi(values.get("value", ""))
        if number is None:
            continue
        bead = RecordBead(values.get("bead", ""), values.get("specificity", ""),
                          values.get("allele", ""), number,
                          values.get("call", "negative").lower(),
                          values.get("decision", "").lower())
        record.beads[_match_key(bead.specificity, bead.allele)] = bead
    if not record.beads:
        raise ValueError(f"{name or 'This record'} holds no beads.")
    return record


@dataclass
class BeadTrend:
    label: str
    history: list[int | None]          # one per earlier record, oldest first
    current: int | None
    was_positive: bool | None          # in the most recent earlier record
    is_positive: bool
    change: int | None                 # current - most recent earlier value
    pct: float | None
    status: str


@dataclass
class HistoryComparison:
    records: list[ScreeningRecord]     # oldest first
    trends: list[BeadTrend]
    change_pct: float
    warnings: list[tuple[str, list[str]]] = field(default_factory=list)

    def count(self, status: str) -> int:
        return sum(t.status == status for t in self.trends)

    def describe_previous(self) -> str:
        labels = [r.label for r in self.records]
        return ("the earlier serum " + labels[-1] if len(labels) == 1 else
                f"{len(labels)} earlier sera (most recent {labels[-1]})")

    @property
    def changed(self) -> list[BeadTrend]:
        return [t for t in self.trends if t.status not in (TREND_NEGATIVE, TREND_STABLE)]


def compare_history(review: ScreeningReview, sample: ScreeningSample,
                    records: list[ScreeningRecord], *,
                    current: dict[str, str] | None = None,
                    change_pct: float = DEFAULT_CHANGE_PCT) -> HistoryComparison:
    """Each bead of this serum against the same bead in earlier sera.

    A change counts only when it is at least `change_pct` percent of the
    earlier value, and only for a bead positive now or before: low negative
    beads move a lot in percent and mean nothing. `current` holds this
    serum's settings (Kit, Lot, Value) so a mismatch with a record is
    warned about: MFI does not compare across vendors, kits, lots or values.
    """
    current = current or {}
    records = sorted(records, key=lambda r: (r.test_date or "~", r.name))
    result = HistoryComparison(records, [], change_pct)
    final = {b.label for b in review.final_beads}
    now: dict[str, ImportedAntibody] = {}
    for item in sample.panel.antibodies:
        allele = item.molecular or (item.specificity if "*" in item.specificity else "")
        now[_match_key(item.specificity, allele)] = item
    keys = list(now) + [k for r in records for k in r.beads if k not in now]
    for key in dict.fromkeys(keys):
        item = now.get(key)
        history = [r.beads[key].value if key in r.beads else None for r in records]
        last = next((r.beads[key] for r in reversed(records) if key in r.beads), None)
        is_positive = item is not None and item.label in final
        was_positive = last.final if last is not None else None
        label = item.label if item else (last.label if last else key)
        change = pct = None
        if item is not None and last is not None:
            change = item.mfi - last.value
            pct = 100.0 * change / max(last.value, 1)
        if item is None:
            status = TREND_NOT_NOW
        elif last is None:
            status = TREND_NEW if is_positive else TREND_NOT_BEFORE
        elif is_positive and not was_positive:
            status = TREND_NEW
        elif was_positive and not is_positive:
            status = TREND_GONE
        elif not is_positive:
            status = TREND_NEGATIVE
        elif pct is not None and pct >= change_pct:
            status = TREND_UP
        elif pct is not None and pct <= -change_pct:
            status = TREND_DOWN
        else:
            status = TREND_STABLE
        result.trends.append(BeadTrend(label, history, item.mfi if item else None,
                                       was_positive, is_positive, change, pct, status))
        if (last is not None and item is not None and last.value > PROZONE_STRONG_MFI
                and item.mfi <= last.value * (1 - PROZONE_DROP)):
            result.warnings.append((
                f"{label} fell from {last.value} to {item.mfi} (>= "
                f"{PROZONE_DROP:.0%} from above {PROZONE_STRONG_MFI}). A sharp fall of a "
                "strong antibody can be a complement (prozone) effect rather than a true "
                "fall: retest after EDTA treatment or dilution before relying on it.",
                ["guidicelli2013", "weinstock2013", "kim2019"]))
    result.trends.sort(key=lambda t: (_TREND_ORDER.index(t.status), -(t.current or 0)))

    for setting, refs in (("Kit", ["bertrand2019", "reed2013"]),
                          ("Lot", ["reed2013"]), ("Value", ["reed2013"]),
                          ("Instrument", ["milhes2026"])):
        mine = current.get(setting, "").strip()
        differ = sorted({r.label for r in records
                         if r.settings.get(setting, "").strip()
                         and mine and r.settings.get(setting, "").strip() != mine})
        if differ:
            result.warnings.append((
                f"{setting} differs from {_few(differ, 3)} "
                f"({', '.join(sorted({r.settings.get(setting, '') for r in records if r.label in differ}))}"
                f" vs {mine}): MFI is not directly comparable across "
                f"{ {'Kit': 'vendors and kits', 'Lot': 'kit lots', 'Value': 'value types', 'Instrument': 'instruments'}[setting]}.",
                refs))
    return result


@dataclass
class ScreeningReport:
    generated: str
    settings: list[tuple[str, str]]
    reviews: list[ScreeningReview]
    comments: str = ""
    disclaimer: str = SCREENING_DISCLAIMER
    run_checks: list[ControlCheck] = field(default_factory=list)
    program: str = ""              # a PROGRAMS key: adds "Program checks"

    @property
    def guide(self) -> "ProgramGuide | None":
        return PROGRAM_GUIDES.get(self.program)

    @property
    def references(self) -> list[Reference]:
        keys = list(dict.fromkeys(k for r in self.reviews for k in r.cited))
        keys += [k for c in self.run_checks for k in c.refs if k not in keys]
        if self.guide:
            keys += [k for _, refs in self.guide.screening for k in refs if k not in keys]
        return [REFERENCES[k] for k in keys]


def build_screening_report(reviews: list[ScreeningReview], *,
                           settings: list[tuple[str, str]], comments: str = "",
                           generated: str | None = None,
                           run_checks: list[ControlCheck] | None = None,
                           program: str = "") -> ScreeningReport:
    from datetime import datetime
    return ScreeningReport(generated or datetime.now().astimezone().isoformat(
        timespec="seconds"), settings, reviews, comments,
        run_checks=list(run_checks or []), program=program)


def screening_report_to_pdf(report: ScreeningReport) -> bytes:
    """The screening report (one or many sera) as an A4 PDF, in memory.

    Per serum, in the order a reviewer signs it out: summary, final positive
    list, controls, bead review with the reviewer's decisions, change from
    earlier sera, DSA review, interpretation. Then the assay settings,
    comments, numbered references, sign-off and disclaimer.
    """
    kit = _PdfKit()
    pl = kit.pl
    title = "HLA Antibody Screening Report — Single Antigen Beads"
    story = [pl.Paragraph(title, kit.title), kit.p(f"Generated {report.generated}"),
             pl.Spacer(1, 6)]
    big = type(kit.body)("big", parent=kit.body, fontSize=13, leading=16,
                         fontName="Helvetica-Bold")
    number = {r.key: i for i, r in enumerate(report.references, start=1)}

    def cite(text: str, refs: list[str]) -> str:
        marks = sorted({number[k] for k in refs if k in number})
        return text + (f" [{', '.join(map(str, marks))}]" if marks else "")

    def checks_grid(checks: list[ControlCheck]):
        return kit.grid(["Control", "Value", "Limit", "Status", "Note"],
                        [[c.item, c.value, c.limit, c.status.upper(),
                          cite(c.note or "-", c.refs)] for c in checks],
                        [kit.width * f for f in (.2, .15, .16, .13, .36)])

    if report.run_checks:
        story += kit.section("Run controls", [checks_grid(report.run_checks)])

    for review in report.reviews:
        heading = review.sample + (f" (well {review.well})" if review.well else "")
        story += [kit.heading(heading)]
        summary = [("Positive beads", str(len(review.beads))),
                   ("Final positive", str(len(review.final_beads))),
                   ("Excluded", str(len(review.excluded_beads))),
                   ("Likely FP", str(review.count(FP_LIKELY))),
                   ("Possible FP", str(review.count(FP_POSSIBLE)))]
        if review.checks:
            summary.append(("Controls", "review" if review.checks_to_review else "pass"))
        if review.donor_typed:
            summary.append(("DSA to review", str(len(review.dsa))))
        story.append(kit.boxed([[kit.p(k, kit.cell) for k, _ in summary],
                                [kit.p(v, big) for _, v in summary]], "#555555",
                               [kit.width / len(summary)] * len(summary)))
        story.append(pl.Spacer(1, 6))

        groups = final_antigens(review)
        story.append(kit.p("Final positive list (antigen level)", kit.head))
        story.append(kit.grid(
            ["Class I", "Class II"] + (["Other"] if groups["Other"] else []),
            [[", ".join(groups["Class I"]) or "none", ", ".join(groups["Class II"]) or "none"]
             + ([", ".join(groups["Other"])] if groups["Other"] else [])]))
        story.append(pl.Spacer(1, 6))

        if review.checks:
            story.append(kit.p("Controls for this serum", kit.head))
            story.append(checks_grid(review.checks))
            story.append(pl.Spacer(1, 6))

        value_name = review.value_kind.upper()
        if review.beads:
            with_nc = any(b.nc_serum is not None for b in review.beads)
            story.append(kit.p("Positive beads: false-positive review and decision",
                               kit.head))
            story.append(kit.grid(
                ["Bead", value_name] + (["x NC"] if with_nc else [])
                + ["Review", "Decision", "Reason"],
                [[b.label, str(b.mfi)]
                 + ([f"{b.over_nc:.0f}" if b.over_nc is not None else "-"] if with_nc else [])
                 + [b.verdict + ("\n(borderline)" if b.borderline else ""),
                    review.decision(b.label).upper(),
                    cite(" ".join(b.reasons) or "-", b.refs)] for b in review.beads],
                [kit.width * f for f in ((.16, .07, .06, .13, .14, .44) if with_nc
                                         else (.17, .07, .14, .14, .48))]))
        else:
            story.append(kit.p(f"No bead at or above the cutoff ({review.cutoffs})."))
        if review.near:
            story.append(kit.p("Just under the cutoff (borderline negative, not called): "
                               + ", ".join(f"{label} {mfi} (cutoff {cut})"
                                           for label, mfi, cut in review.near), kit.cell))
        if review.qc_excluded:
            story.append(kit.p("Left out on QC (not called): " + ", ".join(review.qc_excluded),
                               kit.cell))

        history = review.history
        if history is not None and history.records:
            story.append(pl.Spacer(1, 6))
            story.append(kit.p(f"Change from earlier sera (significant at "
                               f"±{history.change_pct:g}%)", kit.head))
            shown = history.changed or [t for t in history.trends if t.is_positive]
            if shown:
                story.append(kit.grid(
                    ["Bead"] + [r.label for r in history.records] + ["Now", "Change", "Status"],
                    [[t.label] + [("-" if v is None else str(v)) for v in t.history]
                     + ["-" if t.current is None else str(t.current),
                        "-" if t.pct is None else f"{t.change:+d} ({t.pct:+.0f}%)", t.status]
                     for t in shown]))
            for text, refs in history.warnings:
                story.append(kit.p("! " + cite(text, refs), kit.cell))

        if review.donor_typed:
            story.append(pl.Spacer(1, 6))
            story.append(kit.p("Donor-specific antibodies, reviewed at allele level", kit.head))
            if review.dsa:
                story.append(kit.grid(
                    ["Donor", "Antibody", "MFI", "Review", "Reason"],
                    [[d.donor_entry, d.antibody,
                      str(d.mfi or "-") + ("\n(borderline)" if d.borderline else ""), d.verdict,
                      cite(" ".join(d.reasons), d.refs)] for d in review.dsa],
                    [kit.width * f for f in (.13, .13, .07, .16, .51)]))
            else:
                story.append(kit.p("No antibody at or above the cutoff meets the donor."))
            for near in review.near_dsa:
                story.append(kit.p("Donor-specific antibody just under the cutoff "
                                   "(borderline negative, not called): " + near, kit.cell))
            if review.unmapped_donor:
                story.append(kit.p("Donor entries without serology (not compared): "
                                   + ", ".join(review.unmapped_donor), kit.cell))
        story.append(pl.Spacer(1, 6))
        story.append(kit.p("Interpretation", kit.head))
        for text, refs in screening_comments(review):
            story.append(kit.p("• " + cite(text, refs), kit.cell))
        for note in review.notes:
            story.append(kit.p("• " + note, kit.cell))
    if report.guide:
        guide = report.guide
        story += kit.section(f"Program checks — {guide.label}", [kit.p(guide.focus, kit.cell)]
                             + [kit.p("• " + cite(text, list(refs)), kit.cell)
                                for text, refs in guide.screening])
    story += kit.section("Assay and settings", [kit.grid(
        ["Setting", "Value"], [list(s) for s in report.settings],
        [kit.width * 0.35, kit.width * 0.65])])
    story += kit.section("Reviewer's comments", [kit.p(report.comments or "None.")])
    story += kit.section("References", [kit.p(
        f"{i}. {r.citation} doi:{r.doi} (PMID {r.pmid})", kit.cell)
        for i, r in enumerate(report.references, start=1)])
    story += [pl.Spacer(1, 18), kit.p("Reviewed by: ______________________    "
                                      "Date: ______________", kit.body),
              pl.Spacer(1, 8), kit.p(report.disclaimer, kit.cell)]
    return kit.build(story, title, f"{title} - generated {report.generated}")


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
