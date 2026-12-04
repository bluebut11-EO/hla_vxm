"""Remembered reference files (desktop app, opt-in). Synthetic bytes only."""

from __future__ import annotations

import pytest

import hla_vxm as v


def test_off_by_default_and_round_trip(tmp_path):
    folder = str(tmp_path / "ref")
    assert not v.reference_memory_on(folder)
    v.set_reference_memory(folder, True)
    assert v.reference_memory_on(folder)
    v.save_reference_files("wmda", [("rel_dna_ser.txt", b"a"), ("rel_ser_ser.txt", b"b")], folder)
    v.save_reference_files("lot", [("lot.csv", b"1,A*02:01")], folder)
    assert v.load_reference_files("wmda", folder) == [("rel_dna_ser.txt", b"a"),
                                                      ("rel_ser_ser.txt", b"b")]
    # a new upload replaces the old copy of that kind only
    v.save_reference_files("wmda", [("wmda.zip", b"z")], folder)
    assert v.load_reference_files("wmda", folder) == [("wmda.zip", b"z")]
    assert v.load_reference_files("lot", folder) == [("lot.csv", b"1,A*02:01")]
    v.forget_reference_files("lot", folder)
    assert v.load_reference_files("lot", folder) == []
    # turning it off deletes every saved copy
    v.set_reference_memory(folder, False)
    assert not (tmp_path / "ref").exists()
    assert v.load_reference_files("wmda", folder) == []


def test_only_reference_kinds_and_bare_names(tmp_path):
    folder = str(tmp_path)
    with pytest.raises(ValueError):
        v.save_reference_files("patient", [("report.pdf", b"x")], folder)
    v.save_reference_files("eplet", [("../../evil.csv", b"x")], folder)
    assert v.load_reference_files("eplet", folder) == [("evil.csv", b"x")]
    assert not (tmp_path.parent / "evil.csv").exists()
    with pytest.raises(ValueError):
        v.save_reference_files("eplet", [("..", b"x")], folder)


def test_store_dir_follows_the_override(monkeypatch, tmp_path):
    monkeypatch.setenv("HLA_VXM_REFERENCE_DIR", str(tmp_path))
    assert v.reference_store_dir() == str(tmp_path)
    monkeypatch.delenv("HLA_VXM_REFERENCE_DIR")
    assert v.reference_store_dir().endswith("reference")


def test_has_reference_files(tmp_path):
    folder = str(tmp_path)
    assert not v.has_reference_files("mac", folder)
    v.save_reference_files("mac", [("numer.v3.txt", b"AB\t01/02\n")], folder)
    assert v.has_reference_files("mac", folder)
