"""Local file-backed review viewer. Python 3.10+; no calculation endpoints."""
from __future__ import annotations

import argparse
from collections import deque
from contextlib import contextmanager
from datetime import datetime, timezone
import hashlib
from http.server import BaseHTTPRequestHandler, HTTPServer
import json
import mimetypes
import os
from pathlib import Path, PureWindowsPath
import platform
import secrets
import shutil
import subprocess
import tempfile
import threading
from urllib.parse import parse_qs, urlsplit
import uuid
import webbrowser

# Keep these on-disk identifiers stable for compatible review-file readers.
# The public application name is Tau2EMatch Group Review.
FORMAT = "fourloop.grouped-review"
PROJECT = "FourLoop grouped review"
LIMIT = 32 * 1024 * 1024
STATUSES = {"unconfirmed", "confirmed", "incorrect"}
# Historical revisions are immutable: accept the old vocabulary on read/import.
LEGACY_STATUSES = {"unassigned", "assigned", "in review", "verified", "issue"}
CHECKS = {"pending", "pass", "fail"}
TEXT_EXT = {".py", ".wl", ".wls", ".m", ".jl", ".ps1", ".sh", ".bat", ".cmd",
            ".tex", ".bib", ".md", ".toml", ".json", ".txt", ".cfg", ".yaml", ".yml",
            ".js", ".css", ".csv", ".tsv", ".dat", ".html", ".svg"}
VIEW_EXT = {".pdf", ".png", ".jpg", ".jpeg", ".gif", ".webp"}
STATIC = {"index.html", "groups-data.js", "feynman-data.js", "sources-data.js", "review-core.js", "review-app.js"}


class ReviewError(Exception):
    def __init__(self, message, status=400):
        super().__init__(message)
        self.status = status


def now():
    return datetime.now(timezone.utc).isoformat()


def canonical(value):
    return json.dumps(value, ensure_ascii=False, sort_keys=True, separators=(",", ":"))


def digest(data):
    return hashlib.sha256(data).hexdigest()


def read_groups(root):
    if not (root / "groups-data.js").is_file():
        raise ReviewError("Missing review index. Run python generate_review.py in group_review first.")
    text = (root / "groups-data.js").read_text(encoding="utf-8-sig").strip()
    prefix = "window.GROUPS = "
    if not text.startswith(prefix):
        raise ReviewError("Unrecognised groups-data.js format.")
    return json.loads(text[len(prefix):].removesuffix(";"))


def make_catalog(groups):
    checks, descriptors = {}, []
    def walk(node):
        if node["id"] in checks:
            raise ReviewError("Duplicate node ID in dataset.")
        identifiers = ["check-" + digest(canonical([c["text"], c.get("ref", "")]).encode("utf-8"))[:24]
                       for c in node.get("checks", [])]
        if len(set(identifiers)) != len(identifiers):
            raise ReviewError("Duplicate check definitions in dataset.")
        checks[node["id"]] = identifiers
        descriptors.append({"id": node["id"], "title": node["title"], "cancels": node.get("cancels", ""),
                            "checks": sorted(identifiers), "members": sorted(node.get("members", [])),
                            "values": node.get("values", [])})
        for child in node.get("children", []):
            walk(child)
    for node in groups["tree"]:
        walk(node)
    identity = {"package": groups["package"], "stamp": groups["stamp"],
                "nodes": sorted(descriptors, key=lambda n: n["id"]),
                "diagrams": {key: {k: v for k, v in d.items() if k not in {"command", "commandCwd", "resultExists", "sourceExists"}}
                             for key, d in groups["diagrams"].items()}}
    return {"dataset": {"id": digest(canonical(identity).encode("utf-8")), "package": groups["package"]},
            "checks": checks}


def empty_document(catalog):
    return {"format": FORMAT, "schema": 2, "project": PROJECT, "dataset": dict(catalog["dataset"]),
            "documentId": str(uuid.uuid4()), "createdAt": now(), "events": []}


def valid_id(value):
    try:
        return isinstance(value, str) and str(uuid.UUID(value)) == value.lower()
    except (ValueError, AttributeError):
        return False


def valid_date(value):
    try:
        return isinstance(value, str) and bool(datetime.fromisoformat(value.replace("Z", "+00:00")))
    except ValueError:
        return False


def validate_document(doc, catalog):
    def require(test, message):
        if not test:
            raise ReviewError(message)
    require(isinstance(doc, dict) and doc.get("format") == FORMAT and type(doc.get("schema")) is int
            and doc["schema"] == 2 and doc.get("project") == PROJECT, "Not a supported version 2 review file.")
    require(doc.get("dataset") == catalog["dataset"], "Dataset mismatch; review checks cannot be applied to this package.")
    require(valid_id(doc.get("documentId")) and valid_date(doc.get("createdAt")), "Invalid document metadata.")
    require(isinstance(doc.get("events"), list) and len(doc["events"]) <= 50000, "Invalid or oversized review history.")
    events = {}
    for e in doc["events"]:
        require(isinstance(e, dict) and valid_id(e.get("id")), "Invalid revision ID.")
        require(e["id"] not in events, "Duplicate revision ID.")
        node, field, value = e.get("node"), e.get("field"), e.get("value")
        require(isinstance(node, str) and node in catalog["checks"], "Unknown review node.")
        require(isinstance(field, str) and field in ["reviewer", "status", "notes"] +
                ["check:" + k for k in catalog["checks"][node]], "Unknown review field or check ID.")
        require(isinstance(value, str) and len(value) <= (1000000 if field == "notes" else 1000), "Invalid review value.")
        require(field != "status" or value in STATUSES | LEGACY_STATUSES, "Invalid review status.")
        require(not field.startswith("check:") or value in CHECKS, "Invalid check status.")
        require(isinstance(e.get("actor"), str) and len(e["actor"]) <= 1000 and valid_date(e.get("at")), "Invalid revision metadata.")
        require(isinstance(e.get("parents"), list) and all(isinstance(p, str) for p in e["parents"]), "Invalid revision ancestry.")
        require(len(e["parents"]) == len(set(e["parents"])), "Duplicate parent revision.")
        events[e["id"]] = e
    children, indegree = {}, {}
    for e in events.values():
        indegree[e["id"]] = len(e["parents"])
        for p in e["parents"]:
            prev = events.get(p)
            require(prev and p != e["id"] and prev["node"] == e["node"] and prev["field"] == e["field"], "Broken revision ancestry.")
            children.setdefault(p, []).append(e["id"])
    queue = deque(k for k, degree in indegree.items() if not degree)
    seen = 0
    while queue:
        seen += 1
        for child in children.get(queue.popleft(), []):
            indegree[child] -= 1
            if not indegree[child]:
                queue.append(child)
    require(seen == len(events), "Cyclic revision history.")
    return doc


def read_bytes(path):
    if not path.exists():
        return None
    if path.stat().st_size > LIMIT:
        raise ReviewError("Review file is larger than 32 MiB.")
    return path.read_bytes()


def revision(data):
    return "missing" if data is None else digest(data)


@contextmanager
def file_lock(path):
    # Lock a stable sidecar, since the data file itself is atomically replaced.
    lock = path.with_name(path.name + ".lock")
    with lock.open("a+b") as handle:
        handle.seek(0, 2)
        if handle.tell() == 0:
            handle.write(b"0")
            handle.flush()
        handle.seek(0)
        try:
            if os.name == "nt":
                import msvcrt
                msvcrt.locking(handle.fileno(), msvcrt.LK_NBLCK, 1)
            else:
                import fcntl
                fcntl.flock(handle.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
        except OSError as exc:
            raise ReviewError("Another window is saving this file. Retry Save.", 409) from exc
        try:
            yield
        finally:
            handle.seek(0)
            if os.name == "nt":
                msvcrt.locking(handle.fileno(), msvcrt.LK_UNLCK, 1)
            else:
                fcntl.flock(handle.fileno(), fcntl.LOCK_UN)


def atomic_write(path, payload):
    fd, name = tempfile.mkstemp(prefix="." + path.name + ".", suffix=".tmp", dir=path.parent)
    try:
        with os.fdopen(fd, "wb") as handle:
            handle.write(payload)
            handle.flush()
            os.fsync(handle.fileno())
        os.replace(name, path)
    finally:
        if os.path.exists(name):
            os.unlink(name)


def save_as_dialog(current):
    try:
        import tkinter as tk
        from tkinter import filedialog
        root = tk.Tk()
        root.withdraw()
        root.attributes("-topmost", True)
        try:
            return filedialog.asksaveasfilename(parent=root, title="Save Tau2EMatch review as",
                initialdir=str(current.parent), initialfile="indexdat.dat", defaultextension=".dat",
                filetypes=[("Group Review data", "*.dat")], confirmoverwrite=True)
        finally:
            root.destroy()
    except (ImportError, RuntimeError) as exc:
        raise ReviewError("Save as needs Python Tk and a desktop session. Install tkinter for this Python.") from exc


def project_path(root, relative):
    if not isinstance(relative, str) or not relative or "\x00" in relative:
        raise ReviewError("Invalid project path.")
    # File indexes use POSIX separators on every platform; native Path translates.
    relative = relative.replace("\\", "/")
    if relative.startswith("/") or PureWindowsPath(relative).drive or ":" in relative:
        raise ReviewError("Only paths within this review folder may be opened.")
    target = (root / relative).resolve()
    if not target.is_relative_to(root):
        raise ReviewError("The path escapes the review folder.")
    return target


def launch_process(args):
    # Fixed OS opener arguments only. Never shell=True, eval, or a calculation command.
    subprocess.Popen(args, stdin=subprocess.DEVNULL, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)


def open_native(root, relative, action, system=None):
    target = project_path(root, relative)
    system = system or platform.system()
    if system not in {"Windows", "Linux", "Darwin"}:
        raise ReviewError("Supported systems are Windows, Linux and macOS.")
    if action == "reveal":
        # Missing results can still be located by opening their nearest existing parent.
        folder = target if target.is_dir() else target.parent
        while not folder.exists() and folder != root:
            folder = folder.parent
        if system == "Windows":
            if target.is_file():
                launch_process(["explorer.exe", "/select,", str(target)])
            else:
                os.startfile(str(folder), "explore")
        elif system == "Darwin":
            launch_process(["open", "-R", str(target)] if target.is_file() else ["open", str(folder)])
        else:
            launch_process(["xdg-open", str(folder)])
        return "Opened file location." if target.exists() else "File is not present; opened its nearest existing folder."
    if action != "default":
        raise ReviewError("Only file-manager and default-application actions are available.")
    if not target.is_file():
        raise ReviewError("This file does not exist yet. Open its location instead.")
    suffix = target.suffix.lower()
    if suffix not in TEXT_EXT | VIEW_EXT:
        raise ReviewError("This file type is not a viewable document. Use the file manager.")
    if system == "Windows":
        if suffix in TEXT_EXT:
            try:
                os.startfile(str(target), "edit")
            except OSError:
                launch_process(["notepad.exe", str(target)])
                return "No associated editor; opened as text in Notepad."
        else:
            os.startfile(str(target), "open")
    elif system == "Darwin":
        launch_process(["open", "-t", str(target)] if suffix in TEXT_EXT else ["open", str(target)])
    elif suffix in TEXT_EXT:
        # Open sources with the default TEXT editor, never their script interpreter.
        if not shutil.which("xdg-mime") or not shutil.which("gio"):
            raise ReviewError("Opening source text requires xdg-mime and gio; use the file manager instead.")
        desktop = subprocess.run(["xdg-mime", "query", "default", "text/plain"],
                                 capture_output=True, text=True, check=True, timeout=5).stdout.strip()
        if not desktop or Path(desktop).name != desktop or not desktop.endswith(".desktop"):
            raise ReviewError("No default text editor is configured for text/plain.")
        data_dirs = [Path(os.environ.get("XDG_DATA_HOME", str(Path.home() / ".local/share")))]+[
            Path(p) for p in os.environ.get("XDG_DATA_DIRS", "/usr/local/share:/usr/share").split(":") if p]
        entry = next((p / "applications" / desktop for p in data_dirs if (p / "applications" / desktop).is_file()), None)
        if entry is None:
            raise ReviewError("The default text editor's desktop entry could not be found.")
        launch_process(["gio", "launch", str(entry), str(target)])
    else:
        launch_process(["xdg-open", str(target)])
    return "Requested opening in the default application."


class ReviewService:
    def __init__(self, root, project_root=None):
        self.root = Path(root).resolve()
        self.project_root = Path(project_root).resolve() if project_root is not None else self.root.parent
        self.groups = read_groups(self.root)
        self.catalog = make_catalog(self.groups)
        self.token = secrets.token_urlsafe(32)
        self.targets = {"default": self.root / "indexdat.dat"}

    def target(self, identifier):
        if not isinstance(identifier, str) or identifier not in self.targets:
            raise ReviewError("Unknown save target. Reopen the launcher's URL.")
        return self.targets[identifier]

    def load(self, identifier="default"):
        path = self.target(identifier)
        raw = read_bytes(path)
        doc = empty_document(self.catalog) if raw is None else validate_document(json.loads(raw.decode("utf-8-sig")), self.catalog)
        present = {key: bool(d.get("result")) and project_path(self.project_root, d["result"]).is_file()
                   for key, d in self.groups["diagrams"].items()}
        return {"document": doc, "catalog": self.catalog, "target": identifier, "path": str(path),
                "revision": revision(raw), "exists": raw is not None,
                "system": {"Darwin": "macOS"}.get(platform.system(), platform.system()), "present": present}

    def save(self, request, save_as=False):
        doc = validate_document(request.get("document"), self.catalog)
        identifier = request.get("target")
        path = self.target(identifier)
        expected = request.get("revision")
        if not isinstance(expected, str):
            raise ReviewError("Missing file revision.")
        if save_as:
            selected = save_as_dialog(path)
            if not selected:
                return {"cancelled": True}
            selected = Path(selected).resolve()
            if selected.suffix.lower() != ".dat":
                raise ReviewError("Choose a .dat file for review data.")
            if selected != path.resolve():
                path = selected
                expected = revision(read_bytes(path))  # Native dialog has confirmed replacement.
                identifier = secrets.token_urlsafe(16)
        saved = dict(doc, savedAt=now())
        payload = (json.dumps(saved, ensure_ascii=False, indent=2) + "\n").encode("utf-8")
        if len(payload) > LIMIT:
            raise ReviewError("Review history exceeds the 32 MiB file limit.")
        with file_lock(path):
            previous = read_bytes(path)
            if revision(previous) != expected:
                raise ReviewError("The disk file changed. Merge the latest file before saving, or use Save as.", 409)
            if previous is not None:
                atomic_write(path.with_name(path.name + ".bak"), previous)
            atomic_write(path, payload)
        self.targets[identifier] = path
        return {"target": identifier, "path": str(path), "revision": digest(payload), "savedAt": saved["savedAt"]}


def make_server(service, port=0):
    class Handler(BaseHTTPRequestHandler):
        def log_message(self, *_):
            pass  # Do not log authentication tokens from the launch URL.

        def reply(self, status, body, content_type="application/json; charset=utf-8"):
            if not isinstance(body, bytes):
                body = json.dumps(body, ensure_ascii=False).encode("utf-8")
            self.send_response(status)
            self.send_header("Content-Type", content_type)
            self.send_header("Content-Length", str(len(body)))
            self.send_header("Cache-Control", "no-store")
            self.send_header("X-Content-Type-Options", "nosniff")
            self.send_header("Cross-Origin-Resource-Policy", "same-origin")
            self.send_header("Referrer-Policy", "no-referrer")
            self.send_header("Content-Security-Policy", "default-src 'self'; script-src 'self'; style-src 'self' 'unsafe-inline'; img-src 'self' data:; connect-src 'self'; frame-ancestors 'none'; base-uri 'none'")
            self.end_headers()
            self.wfile.write(body)

        def local_request(self):
            origin = f"http://127.0.0.1:{self.server.server_port}"
            if self.headers.get("Host") != origin.removeprefix("http://"):
                raise ReviewError("Invalid local host.", 403)
            if self.headers.get("Origin", origin) != origin:
                raise ReviewError("Cross-origin requests are not allowed.", 403)

        def authorized(self):
            self.local_request()
            if not secrets.compare_digest(self.headers.get("X-Review-Token", ""), service.token):
                raise ReviewError("Open the authenticated URL printed by launcher.py.", 403)

        def do_GET(self):
            try:
                self.local_request()
                parts = urlsplit(self.path)
                if parts.path == "/api/load":
                    self.authorized()
                    self.reply(200, service.load(parse_qs(parts.query).get("target", ["default"])[0]))
                else:
                    name = parts.path.removeprefix("/") or "index.html"
                    if name not in STATIC:
                        raise ReviewError("Not found.", 404)
                    content_type = "text/javascript; charset=utf-8" if name.endswith(".js") else "text/html; charset=utf-8"
                    self.reply(200, (service.root / name).read_bytes(), content_type)
            except (ReviewError, OSError, ValueError) as exc:
                self.reply(getattr(exc, "status", 400), {"error": str(exc)})

        def do_POST(self):
            try:
                self.authorized()
                if self.headers.get_content_type() != "application/json":
                    raise ReviewError("JSON requests only.", 415)
                length = int(self.headers.get("Content-Length", "0"))
                if not 0 < length <= LIMIT:
                    raise ReviewError("Invalid request size.", 413)
                request = json.loads(self.rfile.read(length).decode("utf-8"))
                if not isinstance(request, dict):
                    raise ReviewError("Expected an object.")
                route = urlsplit(self.path).path
                if route in {"/api/save", "/api/save-as"}:
                    result = service.save(request, save_as=route.endswith("save-as"))
                elif route == "/api/validate":
                    validate_document(request.get("document"), service.catalog)
                    result = {"valid": True}
                elif route == "/api/open":
                    result = {"message": open_native(service.project_root, request.get("path"), request.get("action"))}
                elif route == "/api/source":
                    path = project_path(service.project_root, request.get("path"))
                    if path.suffix.lower() not in TEXT_EXT or not path.is_file():
                        raise ReviewError("This file is not available as text; use its native application.")
                    if path.stat().st_size > 8 * 1024 * 1024:
                        raise ReviewError("File is too large for the inline viewer; open its native application.")
                    result = {"text": path.read_text(encoding="utf-8-sig", errors="replace")}
                else:
                    raise ReviewError("Not found.", 404)
                self.reply(200, result)
            except (ReviewError, OSError, ValueError, subprocess.SubprocessError) as exc:
                self.reply(getattr(exc, "status", 400), {"error": str(exc)})
            except Exception as exc:
                self.reply(500, {"error": "Local operation failed: " + str(exc)})
    return HTTPServer(("127.0.0.1", port), Handler)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--port", type=int, default=0, help="Local port (default: choose an available port)")
    parser.add_argument("--no-browser", action="store_true", help="Print the URL without opening a browser")
    args = parser.parse_args()
    try:
        service = ReviewService(Path(__file__).resolve().parent)
    except (ReviewError, OSError, ValueError) as exc:
        parser.exit(1, f"Cannot start review: {exc}\n")
    server = make_server(service, args.port)
    url = f"http://127.0.0.1:{server.server_port}/?token={service.token}"
    print("Tau2EMatch Group Review: " + url, flush=True)
    print("Data: " + str(service.targets["default"]), flush=True)
    print("Keep this launcher running. Ctrl+C stops it.", flush=True)
    if not args.no_browser:
        timer = threading.Timer(0.2, webbrowser.open, args=(url,))
        timer.daemon = True
        timer.start()
    try:
        server.serve_forever()
    except KeyboardInterrupt:
        pass
    finally:
        server.server_close()


if __name__ == "__main__":
    main()
