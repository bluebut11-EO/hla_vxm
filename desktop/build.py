"""Build the desktop app for the platform this runs on.

    pip install -r requirements.txt -r desktop/requirements-desktop.txt
    python desktop/build.py

Output: dist/HLA-vXM/ (a folder with the HLA-vXM executable; on macOS also
dist/HLA-vXM.app). PyInstaller cannot cross-compile, so each platform is
built on that platform; .github/workflows/desktop.yml does all three.
"""
from __future__ import annotations

import sys
from pathlib import Path

import PyInstaller.__main__

ROOT = Path(__file__).resolve().parent.parent
SEP = ";" if sys.platform == "win32" else ":"     # PyInstaller --add-data separator

args = [
    str(ROOT / "desktop" / "launcher.py"),
    "--name", "HLA-vXM",
    "--noconfirm", "--clean",
    "--onedir",                  # starts much faster than --onefile
    "--windowed",                # no console window (the app has its own)
    "--distpath", str(ROOT / "dist"),
    "--workpath", str(ROOT / "build"),
    "--specpath", str(ROOT / "build"),
    # The app itself, shipped as files Streamlit runs.
    "--add-data", f"{ROOT / 'app.py'}{SEP}.",
    "--add-data", f"{ROOT / 'hla_vxm.py'}{SEP}.",
    "--paths", str(ROOT),
    # Streamlit needs its static web files and its package metadata.
    "--collect-all", "streamlit",
    "--copy-metadata", "streamlit",
    "--collect-all", "hla_sero",
    "--collect-data", "reportlab",
    "--collect-data", "pdfminer",
]
if sys.platform == "darwin":
    args += ["--osx-bundle-identifier", "org.hla-vxm.desktop"]

PyInstaller.__main__.run(args)
