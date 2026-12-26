"""Provision optional, operator-approved data on the Streamlit host."""

from hashlib import sha256
from pathlib import Path
import tempfile
from urllib.parse import urlsplit
from zipfile import ZipFile

import requests


MAX_BYTES = 800 * 1024 * 1024


def provision_data(url, checksum, allowed_files, token=None):
    """Verify a private ZIP before extracting approved runtime paths.

    Parameters
    ----------
    url, checksum : str
        Operator-provided HTTPS URL and SHA-256 digest in Streamlit Secrets.
    allowed_files : set of str
        Paths relative to the runtime data directory, from the workspace inventory.
    token : str or None
        Optional bearer token for the configured artifact host.

    Returns
    -------
    tempfile.TemporaryDirectory
        An owned workspace, for example with a path ending in
        `dualtarget-data-.../data/raw/Model.csv`.
    """
    if urlsplit(url).scheme != "https":
        raise ValueError("The data bundle URL must use HTTPS.")
    directory = tempfile.TemporaryDirectory(prefix="dualtarget-data-")
    root = Path(directory.name)
    archive_path = root / "bundle.zip"
    headers = {"Authorization": f"Bearer {token}"} if token else {}
    try:
        digest = sha256()
        received = 0
        # Keep the archive on the host, then verify it before opening it.
        with requests.get(url, headers=headers, stream=True, timeout=(10, 45)) as response:
            response.raise_for_status()
            if urlsplit(response.url).scheme != "https":
                raise ValueError("The data bundle redirected away from HTTPS.")
            with archive_path.open("wb") as destination:
                for block in response.iter_content(chunk_size=1024 * 1024):
                    received += len(block)
                    if received > MAX_BYTES:
                        raise ValueError("The data archive exceeds the host size limit.")
                    digest.update(block)
                    destination.write(block)
        if digest.hexdigest() != checksum.lower():
            raise ValueError("The data bundle checksum did not match.")
        with ZipFile(archive_path) as archive:
            extracted = 0
            for file in archive.infolist():
                name = file.filename.removeprefix("data/")
                if name not in allowed_files or file.is_dir():
                    continue
                extracted += file.file_size
                if extracted > MAX_BYTES:
                    raise ValueError("The extracted data exceed the host size limit.")
                path = root / "data" / name
                path.parent.mkdir(parents=True, exist_ok=True)
                with archive.open(file) as source, path.open("xb") as target:
                    while block := source.read(1024 * 1024):
                        target.write(block)
        archive_path.unlink()
    except Exception:
        directory.cleanup()
        raise
    return directory
