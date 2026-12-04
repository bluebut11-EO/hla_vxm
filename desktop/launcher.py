"""HLA Virtual Crossmatch — desktop launcher (Windows, macOS, Linux).

Runs the same Streamlit app as the web version, but on THIS computer only:
the server listens on 127.0.0.1 (no other machine can reach it), and the
app opens in its own window (pywebview) or, where no native window is
available, in the default browser.

    python desktop/launcher.py          # from a source checkout
    HLA-vXM(.exe)                       # the packaged app (see desktop/build.py)

Two processes: this one shows the window; a child ("--serve PORT") runs the
Streamlit server. Closing the window stops the server. The child is the same
executable, so the packaged app needs no Python installation.
"""
from __future__ import annotations

import os
import socket
import subprocess
import sys
import time
import urllib.request
from pathlib import Path

APP_TITLE = "HLA Virtual Crossmatch"


def bundle_dir() -> Path:
    """Where app.py and hla_vxm.py are: the PyInstaller bundle or the repo."""
    if getattr(sys, "frozen", False):
        return Path(getattr(sys, "_MEIPASS", Path(sys.executable).parent))
    return Path(__file__).resolve().parent.parent


def free_port() -> int:
    with socket.socket(socket.AF_INET, socket.SOCK_STREAM) as s:
        s.bind(("127.0.0.1", 0))
        return s.getsockname()[1]


# --- child: the Streamlit server ---------------------------------------------

def serve(port: int) -> None:
    """Run the Streamlit server in this process (blocks until stopped)."""
    # Imported here so PyInstaller bundles everything app.py needs: app.py is
    # shipped as a data file, so the packager cannot see its imports itself.
    import hla_vxm  # noqa: F401
    import openpyxl  # noqa: F401
    import pdfplumber  # noqa: F401
    import reportlab.platypus  # noqa: F401
    import hla_sero.engine  # noqa: F401
    import hla_sero.imgt  # noqa: F401
    import hla_sero.wmda  # noqa: F401
    from streamlit.web import cli as stcli

    # A windowed app (no console) has no stdout/stderr; Streamlit writes to
    # them, so give it somewhere harmless. Nothing is logged to disk.
    if sys.stdout is None:
        sys.stdout = open(os.devnull, "w")
    if sys.stderr is None:
        sys.stderr = open(os.devnull, "w")
    os.environ["HLA_VXM_DESKTOP"] = "1"          # app.py shows "runs locally"
    sys.argv = [
        "streamlit", "run", str(bundle_dir() / "app.py"),
        "--global.developmentMode=false",
        "--server.address=127.0.0.1",            # this computer only
        f"--server.port={port}",
        "--server.headless=true",                # the launcher opens the window
        "--server.fileWatcherType=none",
        "--browser.gatherUsageStats=false",      # no telemetry from a lab PC
        "--theme.base=light",
    ]
    sys.exit(stcli.main())


# --- parent: the window ------------------------------------------------------

def start_server(port: int) -> subprocess.Popen:
    if getattr(sys, "frozen", False):
        command = [sys.executable, "--serve", str(port)]
    else:
        command = [sys.executable, str(Path(__file__).resolve()), "--serve", str(port)]
    flags = 0
    if sys.platform == "win32":
        flags = subprocess.CREATE_NO_WINDOW     # no extra console window
    return subprocess.Popen(command, creationflags=flags)


def wait_until_ready(port: int, server: subprocess.Popen, timeout: float = 120) -> bool:
    url = f"http://127.0.0.1:{port}/_stcore/health"
    opener = urllib.request.build_opener(urllib.request.ProxyHandler({}))  # never a proxy
    deadline = time.time() + timeout
    while time.time() < deadline:
        if server.poll() is not None:
            return False                         # the server stopped (an error)
        try:
            with opener.open(url, timeout=2) as response:
                if response.status == 200:
                    return True
        except OSError:
            time.sleep(0.5)
    return False


def show_window(url: str) -> bool:
    """A native window; False if pywebview is not available here."""
    try:
        import webview
    except ImportError:
        return False
    webview.create_window(APP_TITLE, url, width=1400, height=900, min_size=(1000, 700))
    webview.start()                              # returns when the window is closed
    return True


def main() -> None:
    if len(sys.argv) >= 3 and sys.argv[1] == "--serve":
        serve(int(sys.argv[2]))
        return

    import signal
    # A plain "terminate" (logout, kill) must still stop the server child.
    signal.signal(signal.SIGTERM, lambda *_: sys.exit(0))

    port = free_port()
    server = start_server(port)
    try:
        if not wait_until_ready(port, server):
            print("The app server did not start. Run with --serve to see the error.")
            sys.exit(1)
        url = f"http://127.0.0.1:{port}"
        if not show_window(url):
            import webbrowser
            webbrowser.open(url)
            print(f"{APP_TITLE} is running at {url}")
            print("Keep this window open while you work; close it (or Ctrl+C) to quit.")
            try:
                server.wait()
            except KeyboardInterrupt:
                pass
    finally:
        server.terminate()
        try:
            server.wait(timeout=10)
        except subprocess.TimeoutExpired:
            server.kill()


if __name__ == "__main__":
    # A frozen app re-launches itself for the server; multiprocessing-style
    # guards keep that child from opening another window.
    main()
