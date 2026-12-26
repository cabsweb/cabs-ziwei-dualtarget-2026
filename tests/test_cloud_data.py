"""Verify the hosted runtime downloader without network credentials."""

from hashlib import sha256
from io import BytesIO
from pathlib import Path
import unittest
from unittest.mock import MagicMock, patch
from zipfile import ZipFile

import requests

from tools.web.cloud_data import DataBundleError, provision_data


URL = "https://huggingface.co/datasets/example/runtime/blob/main/data.zip"


class CloudDataTest(unittest.TestCase):
    """Check Hugging Face links, ZIP layouts, and safe error reporting."""

    def test_hugging_face_file_page_resolves_and_extracts_runtime(self):
        """A file page is converted into a download with bearer authentication.

        Returns
        -------
        None
            Example extracted file: data/raw/Model.csv containing b"ModelID".
        """
        for name in ("data/raw/Model.csv", "DualTarget-v1.0/data/raw/Model.csv"):
            with self.subTest(entry=name):
                payload = BytesIO()
                with ZipFile(payload, "w") as archive:
                    archive.writestr(name, b"ModelID")
                    archive.writestr("data/unapproved.csv", b"ignored")
                contents = payload.getvalue()
                response = MagicMock(url="https://storage.example.test/data.zip")
                response.headers = {"Content-Type": "application/zip"}
                response.iter_content.return_value = [contents]
                with patch("tools.web.cloud_data.requests.get") as get:
                    get.return_value.__enter__.return_value = response
                    with provision_data(URL, sha256(contents).hexdigest(),
                                        {"raw/Model.csv"}, "example-token") as directory:
                        data = Path(directory) / "data"
                        self.assertEqual((data / "raw/Model.csv").read_bytes(), b"ModelID")
                        self.assertFalse((data / "unapproved.csv").exists())
                    self.assertIn("/resolve/main/", get.call_args.args[0])
                    self.assertEqual(get.call_args.kwargs["headers"],
                                     {"Authorization": "Bearer example-token"})

    def test_private_download_error_omits_sensitive_values(self):
        """A private repository access error produces safe configuration guidance.

        Returns
        -------
        None
            Example: "The download returned HTTP 404." followed by remediation.
        """
        failed = requests.Response()
        failed.status_code = 404
        response = MagicMock()
        response.raise_for_status.side_effect = requests.HTTPError(
            "https://example.test/?secret=example-token", response=failed,
        )
        with patch("tools.web.cloud_data.requests.get") as get:
            get.return_value.__enter__.return_value = response
            with self.assertRaisesRegex(DataBundleError, "HTTP 404") as raised:
                provision_data(URL, "0" * 64, {"raw/Model.csv"}, "example-token")
        self.assertNotIn("example-token", str(raised.exception))
        self.assertNotIn("https://", str(raised.exception))

    def test_browser_page_and_checksum_get_distinct_messages(self):
        """Different configuration problems produce different guidance.

        Returns
        -------
        None
            Example: a preview response reports "returned a web page".
        """
        for content_type, message in (
            ("text/html", "returned a web page"),
            ("application/zip", "checksum did not match"),
        ):
            with self.subTest(content_type=content_type):
                response = MagicMock(url="https://storage.example.test/data.zip")
                response.headers = {"Content-Type": content_type}
                response.iter_content.return_value = [b"unexpected bytes"]
                with patch("tools.web.cloud_data.requests.get") as get:
                    get.return_value.__enter__.return_value = response
                    with self.assertRaisesRegex(DataBundleError, message):
                        provision_data(URL, "0" * 64, {"raw/Model.csv"})
