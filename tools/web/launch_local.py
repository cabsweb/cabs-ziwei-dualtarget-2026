"""Start the DualTarget Streamlit workspace on the user's computer."""

import argparse
from importlib.util import find_spec
import json
import os
from pathlib import Path
import socket
import subprocess
import sys
from tempfile import NamedTemporaryFile
from time import monotonic, sleep
from urllib.error import URLError
from urllib.request import ProxyHandler, build_opener
import webbrowser


ROOT = Path(__file__).resolve().parents[2]
PREFERENCES = ROOT / "tmp" / "local_ui_settings.json"
ENTRYPOINT = Path(__file__).with_name("streamlit_app.py")


def load_data_dir(override=None):
    """Resolve the launcher override or the saved folder for this checkout.

    Parameters
    ----------
    override : str or None
        A folder passed by the launcher through DUALTARGET_DATA_DIR.

    Returns
    -------
    pathlib.Path
        Example: Path("/projects/dualtarget/data").
    """
    if override:
        return Path(override).expanduser().resolve()
    try:
        saved = json.loads(PREFERENCES.read_text(encoding="utf-8"))
        return Path(saved["data_dir"]).expanduser().resolve()
    except (OSError, ValueError, TypeError, KeyError, RuntimeError):
        return ROOT / "data"


def save_data_dir(value):
    """Validate and remember the user's data folder from the local UI.

    Parameters
    ----------
    value : str
        Folder typed or pasted into the local workspace.

    Returns
    -------
    pathlib.Path
        Example: Path("/research/screening-data").
    """
    if not value.strip():
        raise ValueError("Enter the folder containing the runtime data.")
    path = Path(value.strip()).expanduser().resolve()
    if not path.is_dir():
        raise ValueError("That folder does not exist or cannot be accessed.")

    # Replace the preferences atomically if the launcher or app closes mid-write.
    PREFERENCES.parent.mkdir(parents=True, exist_ok=True)
    pending = None
    try:
        with NamedTemporaryFile(
            mode="w", encoding="utf-8", dir=PREFERENCES.parent, delete=False,
        ) as stream:
            pending = Path(stream.name)
            json.dump({"data_dir": str(path)}, stream)
        pending.replace(PREFERENCES)
    finally:
        if pending is not None:
            pending.unlink(missing_ok=True)
    return path


def open_when_ready(process, address):
    """Open the default browser once the launcher's server answers locally.

    Parameters
    ----------
    process : subprocess.Popen
        Streamlit child process started by main().
    address : str
        Loopback URL, for example "http://127.0.0.1:8501".

    Returns
    -------
    bool
        Example: True if the browser accepted the URL.
    """
    deadline = monotonic() + 30
    opener = build_opener(ProxyHandler({}))
    while process.poll() is None and monotonic() < deadline:
        try:
            with opener.open(address + "/_stcore/health", timeout=1) as response:
                if response.status == 200:
                    try:
                        return webbrowser.open(address)
                    except webbrowser.Error:
                        return False
        except (OSError, URLError):
            sleep(0.25)
    return False


def main():
    """Launch Streamlit in the active Python environment.

    Returns
    -------
    int
        Example: 0 after the user stops a successful local run.
    """
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-dir", help="Override the remembered data folder for this run.")
    parser.add_argument("--port", type=int, default=8501, help="Local browser port.")
    parser.add_argument("--no-browser", action="store_true", help="Print the address without opening a browser.")
    args = parser.parse_args()
    if not 1 <= args.port <= 65535:
        parser.error("--port must be between 1 and 65535.")
    if find_spec("streamlit") is None:
        parser.error("Streamlit is missing. Install tools/web/requirements.txt in the active environment first.")
    try:
        with socket.socket() as check:
            check.bind(("127.0.0.1", args.port))
    except OSError:
        parser.error(f"Cannot use local port {args.port}. Choose another port with --port.")

    env = {**os.environ, "DUALTARGET_LOCAL_WORKSPACE": "1"}
    if args.data_dir is not None:
        env["DUALTARGET_DATA_DIR"] = str(Path(args.data_dir).expanduser().resolve())
    command = [
        sys.executable, "-m", "streamlit", "run", str(ENTRYPOINT),
        "--server.address=127.0.0.1", f"--server.port={args.port}",
        "--server.headless=true", "--global.developmentMode=false",
        "--server.fileWatcherType=none", "--browser.gatherUsageStats=false",
    ]
    address = f"http://127.0.0.1:{args.port}"
    print(f"DualTarget local workspace: {address}", flush=True)
    with subprocess.Popen(command, cwd=ROOT, env=env) as process:
        try:
            if not args.no_browser and not open_when_ready(process, address):
                print(f"Open {address} in your browser when Streamlit is ready.", flush=True)
            return process.wait()
        except KeyboardInterrupt:
            if process.poll() is None:
                process.terminate()
                try:
                    process.wait(timeout=5)
                except subprocess.TimeoutExpired:
                    process.kill()
            return 0


if __name__ == "__main__":
    raise SystemExit(main())
