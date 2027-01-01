"""store_contact_screenshot.cgi: which contact form attachments are accepted and how they are saved."""

import re

import pytest

from helpers.cgi_harness import REPO_ROOT, run_cgi

FILES_DIR = REPO_ROOT / "www" / "contact_screenshots" / "files"
MAX_FILE_SIZE = 10 * 1024 * 1024
SAVED_NAME = re.compile(r"^[0-9a-f]{8}(-[0-9a-f]{4}){3}-[0-9a-f]{12}\.(png|jpg|gif|webp|pdf)$")

PNG = b"\x89PNG\r\n\x1a\n" + b"\x00" * 20
WRONG_TYPE = "Only PNG, JPEG, GIF, WebP and PDF files can be attached."
TOO_LARGE = "The file is larger than the 10 MB limit."
NO_FILE = "No file was uploaded."


@pytest.fixture
def upload():
    """Uploads a file and removes whatever was saved afterwards."""
    saved = []

    def _upload(filename, content, field="screenshot"):
        result = run_cgi("store_contact_screenshot.cgi", files={field: (filename, content)}).json()
        if result["filename"]:
            saved.append(FILES_DIR / result["filename"])
        return result

    yield _upload
    for path in saved:
        path.unlink(missing_ok=True)


@pytest.mark.parametrize("filename, content, extension", [
    ("shot.png", PNG, "png"),
    ("photo.JPEG", b"\xff\xd8\xff\xe0" + b"\x00" * 20, "jpg"),
    ("old.gif", b"GIF89a" + b"\x00" * 20, "gif"),
    ("new.webp", b"RIFF\x00\x00\x00\x00WEBPVP8 ", "webp"),
    ("report.pdf", b"%PDF-1.7\n", "pdf"),
])
def test_allowed_types_are_saved_intact(upload, filename, content, extension):
    result = upload(filename, content)
    assert result["success"] == 1 and result["message"] == ""
    assert SAVED_NAME.match(result["filename"]) and result["filename"].endswith(f".{extension}")
    saved = FILES_DIR / result["filename"]
    assert saved.read_bytes() == content
    assert not saved.stat().st_mode & 0o111


@pytest.mark.parametrize("filename", ["shell.php", "shell.php.png", "../../cgi/evil.cgi", ".htaccess", "a b;c.png"])
def test_the_uploaded_name_is_never_used(upload, filename):
    result = upload(filename, PNG + b"<?php system($_GET['c']); ?>")
    assert SAVED_NAME.match(result["filename"]) and result["filename"].endswith(".png")


@pytest.mark.parametrize("filename, content", [
    ("shell.php", b"<?php system($_GET['c']); ?>"),
    ("shell.png", b"<?php system($_GET['c']); ?>"),
    ("script.png", b"#!/bin/sh\nid\n"),
    ("page.png", b"<html><script>alert(1)</script></html>"),
    ("drawing.svg", b"<svg xmlns='http://www.w3.org/2000/svg'></svg>"),
    ("sound.webp", b"RIFF\x00\x00\x00\x00WAVEfmt "),
    ("empty.png", b""),
])
def test_other_content_is_refused(upload, filename, content):
    assert upload(filename, content) == {"success": 0, "message": WRONG_TYPE, "filename": None}


def test_size_limit(upload):
    assert upload("max.png", PNG.ljust(MAX_FILE_SIZE, b"\x00"))["success"] == 1
    # Just over the limit (found after reading the form) and far over it (refused before reading)
    for size in (MAX_FILE_SIZE + 1, MAX_FILE_SIZE * 2):
        assert upload("big.png", PNG.ljust(size, b"\x00")) == {"success": 0, "message": TOO_LARGE, "filename": None}


def test_missing_file(upload):
    assert upload("", PNG)["message"] == NO_FILE
    assert upload("shot.png", PNG, field="files[]")["message"] == NO_FILE
    assert run_cgi("store_contact_screenshot.cgi").json()["message"] == NO_FILE
