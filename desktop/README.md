# HLA Virtual Crossmatch — desktop app

The same app as the web version, running **on your own computer**. The app
server listens on `127.0.0.1` only, so no other computer can reach it, and
patient files you open never leave the machine. The network is used only
for reference downloads you ask for (IPD-IMGT/HLA release, NMDP codes).

| Platform | Download | Window |
|---|---|---|
| Windows 10/11 (64-bit) | `HLA-vXM-windows.zip` | native window (Edge WebView2, built into Windows) |
| macOS 12+ (Apple silicon) | `HLA-vXM-macos.zip` | native window (WebKit) |
| Linux (x86-64, glibc 2.35+) | `HLA-vXM-linux.tar.gz` | opens in your default browser |

Builds come from the **Desktop app** workflow (GitHub → Actions → a run →
Artifacts), or from a release when a version tag is pushed.

## First launch

The builds are **not code-signed** yet, so the system asks once:

- **Windows**: unzip, open `HLA-vXM\HLA-vXM.exe`. If SmartScreen says
  "Windows protected your PC": *More info* → *Run anyway*.
- **macOS**: unzip, move `HLA-vXM.app` to Applications, then **right-click →
  Open** → *Open*. (A double-click on an unsigned app only shows a warning.)
- **Linux**: `tar -xzf HLA-vXM-linux.tar.gz && ./HLA-vXM/HLA-vXM`. Keep the
  terminal open while you work; close it (or Ctrl+C) to quit.

The first start takes 10–30 seconds. Closing the window stops the app.

## Offline laboratories

On first use the app downloads the current IPD-IMGT/HLA release. Without
internet, choose **⚙ Reference data → Serology → Upload WMDA files** and load
the release your laboratory has validated (the four WMDA files, or a zip of
the release's `wmda/` folder). NMDP codes can be uploaded the same way
(`numer.v3.zip`).

## Remembering reference files

Tick **⚙ Reference data → Remember these reference files on this computer**
and the WMDA release, eplet table, NMDP code table and bead lot file you load
are used again at the next launch. Only these reference files are saved, never
patient files, in your user folder:

| System | Folder |
|---|---|
| Windows | `%APPDATA%\Open HLA vXM\reference` |
| macOS | `~/Library/Application Support/Open HLA vXM/reference` |
| Linux | `~/.local/share/Open HLA vXM/reference` |

Untick it to delete every saved copy; **Remove** next to a file forgets that
one.

## Build it yourself

    pip install -r requirements.txt -r desktop/requirements-desktop.txt
    python desktop/build.py          # -> dist/HLA-vXM/ (and dist/HLA-vXM.app on macOS)

PyInstaller builds only for the platform it runs on. `python desktop/launcher.py`
runs the desktop version from a source checkout without building.

## Not yet

- Code signing (Apple Developer ID + notarization; a Windows code-signing
  certificate) to remove the first-launch warnings.
- An installer (MSI / DMG) and automatic updates.
- Validation for clinical use: this is a portfolio project and an
  interpretation aid, not a validated laboratory system.
