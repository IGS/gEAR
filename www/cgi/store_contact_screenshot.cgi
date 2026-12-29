#!/opt/bin/python3

"""
Used by the contact form, this stores an optional screenshot (image or PDF).

No login is needed to use this script and the saved files are public, so nothing about the
uploaded file is trusted: its type is read from its contents, and it is saved under a random name
with an extension chosen here.

Writes a file at: ../contact_screenshots/files/<uuid>.<ext>
Output: JSON with success, message and filename. create_github_issue.cgi takes that filename.
"""

import cgi
import json
import os
import sys
from pathlib import Path
from uuid import uuid4

FILES_DIR = Path(__file__).resolve().parents[1] / "contact_screenshots" / "files"

MAX_FILE_SIZE = 10 * 1024 * 1024    # 10 MB, must match FILE_UPLOAD_LIMIT in contact.js
MAX_REQUEST_SIZE = MAX_FILE_SIZE + 64 * 1024    # allows for the multipart headers around the file


def get_file_extension(header):
    """
    Identifies an allowed file type from the first bytes of a file.

    SVG is left out on purpose, since it can contain scripts.

    Args:
        header: at least the first 12 bytes of the file.

    Returns:
        The extension to save the file with, or None if the type is not allowed.
    """
    if header.startswith(b"\x89PNG\r\n\x1a\n"):
        return "png"
    if header.startswith(b"\xff\xd8\xff"):
        return "jpg"
    if header.startswith((b"GIF87a", b"GIF89a")):
        return "gif"
    if header.startswith(b"RIFF") and header[8:12] == b"WEBP":
        return "webp"
    if header.startswith(b"%PDF-"):
        return "pdf"
    return None


def store_screenshot():
    """Validates and saves the uploaded file. Returns the result to send to the browser."""
    result = {"success": 0, "message": "", "filename": None}

    # Check the size before reading anything, so a huge upload is not written to a temp file first
    try:
        request_size = int(os.environ.get("CONTENT_LENGTH", ""))
    except ValueError:
        request_size = 0
    if request_size <= 0:
        result["message"] = "No file was uploaded."
        return result
    if request_size > MAX_REQUEST_SIZE:
        result["message"] = "The file is larger than the 10 MB limit."
        return result

    form = cgi.FieldStorage()
    fileitem = form["screenshot"] if "screenshot" in form else None
    if fileitem is None or isinstance(fileitem, list) or not fileitem.filename:
        result["message"] = "No file was uploaded."
        return result

    content = fileitem.file.read(MAX_FILE_SIZE + 1)
    if len(content) > MAX_FILE_SIZE:
        result["message"] = "The file is larger than the 10 MB limit."
        return result

    extension = get_file_extension(content[:12])
    if extension is None:
        result["message"] = "Only PNG, JPEG, GIF, WebP and PDF files can be attached."
        return result

    filename = f"{uuid4()}.{extension}"
    try:
        with open(FILES_DIR / filename, "xb") as ofh:
            ofh.write(content)
    except OSError as err:
        print(f"Could not save contact screenshot: {err}", file=sys.stderr)
        result["message"] = "The server could not save the file."
        return result

    result["success"] = 1
    result["filename"] = filename
    return result


if __name__ == "__main__":
    print("Content-Type: application/json\n\n")
    print(json.dumps(store_screenshot()))
