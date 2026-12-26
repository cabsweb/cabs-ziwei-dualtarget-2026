"""Provision optional, operator-approved data on the Streamlit host."""

from hashlib import sha256
from pathlib import Path, PurePosixPath
import re
import tempfile
from urllib.parse import urlsplit
from zipfile import BadZipFile, ZipFile

import requests


MAX_BYTES = 800 * 1024 * 1024


class DataBundleError(ValueError):
    """A configuration or download error safe to show to the operator."""


def download_url(url):
    """Validate a download URL and convert Hugging Face file-page URLs.

    Parameters
    ----------
    url : str
        The URL stored in the Streamlit data_bundle settings.

    Returns
    -------
    str
        Example: "https://huggingface.co/datasets/owner/data/resolve/main/runtime.zip".
    """
    if not isinstance(url, str):
        raise DataBundleError("Set data_bundle.url to an HTTPS file download URL.")
    parsed = urlsplit(url.strip())
    if parsed.scheme != "https" or not parsed.hostname:
        raise DataBundleError("Set data_bundle.url to an HTTPS file download URL.")
    if parsed.hostname == "huggingface.co":
        path = re.fullmatch(r"(/datasets/[^/]+/[^/]+)/(blob|resolve)/([^/]+/.+)",
                            parsed.path)
        if not path:
            raise DataBundleError(
                "Use the Hugging Face ZIP file's download URL, including "
                "/resolve/, the revision, and the filename."
            )
        # File pages need to resolve to bytes for the checksum to match.
        parsed = parsed._replace(path=f"{path[1]}/resolve/{path[3]}", fragment="")
    return parsed.geturl()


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
    url = download_url(url)
    if not isinstance(checksum, str) or not re.fullmatch(
        r"[a-fA-F0-9]{64}", checksum.strip()
    ):
        raise DataBundleError("Set data_bundle.sha256 to the ZIP's 64-character checksum.")
    if token is not None and not isinstance(token, str):
        raise DataBundleError("Set data_bundle.token to a quoted read token.")
    token = (token or "").strip().removeprefix("Bearer ").strip()
    directory = tempfile.TemporaryDirectory(prefix="dualtarget-data-")
    root = Path(directory.name)
    archive_path = root / "bundle.zip"
    headers = {"Authorization": f"Bearer {token}"} if token else {}
    try:
        digest = sha256()
        received = 0
        # Keep the archive on the host, then verify it before opening it.
        with requests.get(
            url, headers=headers, stream=True, timeout=(10, 90)
        ) as response:
            response.raise_for_status()
            if urlsplit(response.url).scheme != "https":
                raise DataBundleError("The download URL redirected away from HTTPS.")
            if "text/html" in response.headers.get("Content-Type", "").lower():
                raise DataBundleError(
                    "The URL returned a web page. Use the direct ZIP download "
                    "URL and check access to the private file."
                )
            with archive_path.open("wb") as destination:
                for block in response.iter_content(chunk_size=1024 * 1024):
                    received += len(block)
                    if received > MAX_BYTES:
                        raise DataBundleError("The download exceeds the 800 MiB bundle limit.")
                    digest.update(block)
                    destination.write(block)
        if digest.hexdigest() != checksum.strip().lower():
            raise DataBundleError(
                "The ZIP checksum did not match data_bundle.sha256. "
                "Check that the URL and checksum are for the same ZIP."
            )
        with ZipFile(archive_path) as archive:
            extracted = 0
            installed = set()
            for file in archive.infolist():
                parts = PurePosixPath(file.filename).parts
                if ".." in parts or file.filename.startswith("/"):
                    continue
                # Accept the data-only ZIP and a local release with one wrapper.
                name = file.filename.removeprefix("data/")
                if len(parts) > 2 and parts[1] == "data":
                    name = "/".join(parts[2:])
                if name not in allowed_files or file.is_dir():
                    continue
                if name in installed:
                    raise DataBundleError("The ZIP has duplicate entries for a runtime file.")
                extracted += file.file_size
                if extracted > MAX_BYTES:
                    raise DataBundleError("The extracted data exceed the 800 MiB bundle limit.")
                path = root / "data" / name
                path.parent.mkdir(parents=True, exist_ok=True)
                with archive.open(file) as source, path.open("xb") as target:
                    while block := source.read(1024 * 1024):
                        target.write(block)
                installed.add(name)
            if not installed:
                raise DataBundleError(
                    "The ZIP contains no recognized runtime files. Use the "
                    "Streamlit runtime ZIP with entries such as data/raw/Model.csv."
                )
        archive_path.unlink()
    except requests.HTTPError as error:
        directory.cleanup()
        status = error.response.status_code if error.response is not None else None
        if status in (401, 403, 404):
            raise DataBundleError(
                f"The download returned HTTP {status}. Check the repository, "
                "revision, and filename in data_bundle.url, and verify that "
                "data_bundle.token can read the private dataset."
            ) from None
        raise DataBundleError(
            f"The storage server returned HTTP {status or 'error'}. Try again "
            "and check that the download URL is still valid."
        ) from None
    except requests.RequestException:
        directory.cleanup()
        raise DataBundleError(
            "The server could not complete the ZIP download. Check that the "
            "download URL is reachable and try again."
        ) from None
    except BadZipFile:
        directory.cleanup()
        raise DataBundleError("The downloaded file is not a readable ZIP archive.") from None
    except Exception:
        directory.cleanup()
        raise
    return directory
