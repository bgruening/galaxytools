"""Offline checks of the shipped index downloader with small fixtures."""

import hashlib
import subprocess
import sys
import tempfile
import unittest
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from threading import Thread


DOWNLOADER = Path(__file__).resolve().parents[1] / "data_manager" / "download_index.py"
FIXTURE = b"small Sylph index fixture\n"
FIXTURE_MD5 = hashlib.md5(FIXTURE, usedforsecurity=False).hexdigest()
LENGTH = str(len(FIXTURE))


class FixtureHandler(BaseHTTPRequestHandler):
    def do_GET(self):
        status, headers, content = {
            "/complete": (200, {"Content-Length": LENGTH}, FIXTURE),
            "/redirect": (301, {"Location": "/complete"}, b""),
            "/empty": (200, {"Content-Length": "0"}, b""),
            "/no-content": (204, {}, b""),
            "/partial": (206, {"Content-Length": LENGTH}, FIXTURE),
            "/content-range": (200, {"Content-Length": LENGTH, "Content-Range": f"bytes 0-25/{LENGTH}"}, FIXTURE),
            "/no-length": (200, {}, FIXTURE),
            "/invalid-length": (200, {"Content-Length": "unknown"}, FIXTURE),
            "/short": (200, {"Content-Length": LENGTH}, FIXTURE[:-1]),
            "/chunked-empty": (200, {"Transfer-Encoding": "chunked"}, b"0\r\n\r\n"),
            "/chunked-short": (200, {"Transfer-Encoding": "chunked"}, b"4\r\nab"),
            "/wrong-digest": (200, {"Content-Length": LENGTH}, b"X" + FIXTURE[1:]),
        }[self.path]
        self.send_response(status)
        for name, value in headers.items():
            self.send_header(name, value)
        self.end_headers()
        if content:
            self.wfile.write(content)

    def log_message(self, *args):
        pass


class DownloadIndexTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        server = ThreadingHTTPServer(("127.0.0.1", 0), FixtureHandler)
        cls.addClassCleanup(server.server_close)
        cls.addClassCleanup(server.shutdown)
        Thread(target=server.serve_forever, daemon=True).start()
        cls.url = f"http://127.0.0.1:{server.server_port}"

    def setUp(self):
        scratch = tempfile.TemporaryDirectory()
        self.addCleanup(scratch.cleanup)
        root = Path(scratch.name)
        self.source = root / "fixture.syl2db"
        self.destination = root / "output" / "installed.syl2db"

    def download(self, content):
        self.source.write_bytes(content)
        return self.run_downloader(self.source.as_uri(), pinned=True)

    def run_downloader(self, url, *, pinned):
        pins = [LENGTH, FIXTURE_MD5] if pinned else []
        return subprocess.run(
            [sys.executable, str(DOWNLOADER), url, str(self.destination), *pins],
            capture_output=True, text=True, timeout=10,
        )

    def test_verified_file_is_published(self):
        result = self.download(FIXTURE)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(self.destination.read_bytes(), FIXTURE)
        self.assertEqual(list(self.destination.parent.iterdir()), [self.destination])

    def test_short_transfer_is_discarded(self):
        result = self.download(FIXTURE[:-1])
        self.assertEqual(result.returncode, 1)
        self.assertIn(f"expected {len(FIXTURE)}", result.stderr)
        self.assertEqual(list(self.destination.parent.iterdir()), [])

    def test_wrong_digest_is_discarded(self):
        result = self.download(b"X" + FIXTURE[1:])
        self.assertEqual(result.returncode, 1)
        self.assertIn("Index MD5", result.stderr)
        self.assertEqual(list(self.destination.parent.iterdir()), [])

    def test_legacy_download_follows_redirect_and_checks_length(self):
        result = self.run_downloader(self.url + "/redirect", pinned=False)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(self.destination.read_bytes(), FIXTURE)
        self.assertEqual(list(self.destination.parent.iterdir()), [self.destination])

    def test_pinned_download_can_verify_a_body_without_content_length(self):
        result = self.run_downloader(self.url + "/no-length", pinned=True)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(self.destination.read_bytes(), FIXTURE)

    def assert_failed_download(self, path, error, *, pinned):
        existing = b"previously verified index\n"
        self.destination.parent.mkdir(exist_ok=True)
        self.destination.write_bytes(existing)
        result = self.run_downloader(self.url + path, pinned=pinned)
        self.assertEqual(result.returncode, 1, result.stderr)
        self.assertIn(error, result.stderr)
        self.assertEqual(self.destination.read_bytes(), existing)
        self.assertEqual(list(self.destination.parent.iterdir()), [self.destination])

    def test_bad_http_responses_preserve_existing_destination(self):
        for pinned in (False, True):
            for path, error in (
                ("/empty", "Empty index download"),
                ("/no-content", "HTTP 204"),
                ("/partial", "HTTP 206"),
                ("/content-range", "Unexpected Content-Range"),
                ("/short", "from Content-Length"),
            ):
                with self.subTest(path=path, pinned=pinned):
                    self.assert_failed_download(path, error, pinned=pinned)

    def test_legacy_requires_positive_content_length(self):
        for path in ("/no-length", "/invalid-length", "/chunked-empty"):
            with self.subTest(path=path):
                self.assert_failed_download(path, "positive HTTP Content-Length", pinned=False)

    def test_pinned_empty_chunked_truncated_chunked_and_wrong_digest_preserve_destination(self):
        for path, error in (
            ("/chunked-empty", "Empty index download"),
            ("/chunked-short", "IncompleteRead"),
            ("/wrong-digest", "Index MD5"),
        ):
            with self.subTest(path=path):
                self.assert_failed_download(path, error, pinned=True)
