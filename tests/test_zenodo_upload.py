#!/usr/bin/env python3
"""Focused standalone tests for Zenodo README generation and draft-only Bucket PUT uploader."""

from __future__ import annotations

import hashlib
import http.server
import json
import os
import pathlib
import sys
import tempfile
import threading
import urllib.parse

REPO_ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src/utils/py"))

import zenodo_generate_readme as zgen  # noqa: E402
import zenodo_upload_draft as zup  # noqa: E402


class MockZenodoState:
    def __init__(self) -> None:
        self.depositions: dict[int, dict] = {}
        self.put_calls: list[str] = []
        self.expected_token = "test_secret_token_never_logged"


def make_handler(state: MockZenodoState):
    class Handler(http.server.BaseHTTPRequestHandler):
        def log_message(self, format: str, *args) -> None:  # noqa: A002
            return

        def _auth_ok(self) -> bool:
            ua = self.headers.get("User-Agent", "")
            return (
                self.headers.get("Authorization") == f"Bearer {state.expected_token}"
                and ua.startswith("ECODA-Zenodo-Uploader/")
            )

        def _send_json(self, code: int, obj: dict) -> None:
            raw = json.dumps(obj).encode("utf-8")
            self.send_response(code)
            self.send_header("Content-Type", "application/json")
            self.send_header("Content-Length", str(len(raw)))
            self.end_headers()
            self.wfile.write(raw)

        def do_POST(self) -> None:  # noqa: N802
            if not self._auth_ok():
                self._send_json(401, {"message": "unauthorized"})
                return
            length = int(self.headers.get("Content-Length", "0"))
            body = json.loads(self.rfile.read(length).decode("utf-8"))
            if self.path == "/api/deposit/depositions":
                dep_id = 990001
                host, port = self.server.server_address
                dep = {
                    "id": dep_id,
                    "metadata": {
                        **body.get("metadata", {}),
                        "prereserve_doi": {"doi": f"10.5281/zenodo.{dep_id}", "recid": dep_id},
                    },
                    "links": {
                        "bucket": f"http://{host}:{port}/api/files/bucket-{dep_id}",
                        "html": f"https://zenodo.org/uploads/{dep_id}",
                    },
                    "files": [],
                }
                state.depositions[dep_id] = dep
                self._send_json(201, dep)
                return
            self._send_json(404, {"message": "not found"})

        def do_GET(self) -> None:  # noqa: N802
            if not self._auth_ok():
                self._send_json(401, {"message": "unauthorized"})
                return
            if self.path.startswith("/api/deposit/depositions/"):
                dep_id = int(self.path.rsplit("/", 1)[-1])
                dep = state.depositions.get(dep_id)
                if dep is None:
                    self._send_json(404, {"message": "not found"})
                    return
                self._send_json(200, dep)
                return
            self._send_json(404, {"message": "not found"})

        def do_PUT(self) -> None:  # noqa: N802
            if not self._auth_ok():
                self._send_json(401, {"message": "unauthorized"})
                return
            if self.path.startswith("/api/files/bucket-"):
                rest = self.path[len("/api/files/bucket-") :]
                dep_str, enc_name = rest.split("/", 1)
                dep_id = int(dep_str)
                fname = urllib.parse.unquote(enc_name)
                length = int(self.headers.get("Content-Length", "0"))
                data = self.rfile.read(length)
                digest = hashlib.md5(data).hexdigest()
                state.put_calls.append(fname)
                dep = state.depositions[dep_id]
                dep["files"] = [f for f in dep["files"] if f["filename"] != fname]
                dep["files"].append({"filename": fname, "filesize": len(data), "checksum": digest})
                self._send_json(200, {"key": fname, "size": len(data), "checksum": f"md5:{digest}"})
                return
            self._send_json(404, {"message": "not found"})

    return Handler


def test_generate_readme_and_manifest() -> None:
    report_path = REPO_ROOT / ".gate/zenodo_step1_size_report_20261209.json"
    if not report_path.is_file():
        return
    with tempfile.TemporaryDirectory() as tmp:
        out_dir = pathlib.Path(tmp)
        assert (
            zgen.main(
                [
                    "--size-report",
                    str(report_path),
                    "--output-dir",
                    str(out_dir),
                    "--remote-readme-path",
                    "/remote/README.md",
                ]
            )
            == 0
        )
        readme = (out_dir / "README.md").read_text(encoding="utf-8")
        manifest = json.loads((out_dir / "upload_manifest.json").read_text(encoding="utf-8"))
        assert manifest["file_count"] == 27
        assert manifest["metadata"]["license"] == "cc-by-nc-4.0"
        assert manifest["metadata"]["prereserve_doi"] is True
        orcids = [c["orcid"] for c in manifest["metadata"]["creators"]]
        assert orcids == ["0009-0009-5479-2246", "0000-0002-8036-2647", "0000-0002-2495-0671"]
        assert "syn26844071" in readme
        assert "CC-BY-NC-4.0" in readme
        assert not any(f["filename"].endswith(".md5") for f in manifest["files"])


def test_draft_uploader_and_safety() -> None:
    src_text = (REPO_ROOT / "src/utils/py/zenodo_upload_draft.py").read_text(encoding="utf-8")
    assert "actions/publish" not in src_text, "Uploader must never contain a publish endpoint"

    state = MockZenodoState()
    server = http.server.ThreadingHTTPServer(("127.0.0.1", 0), make_handler(state))
    host, port = server.server_address
    thread = threading.Thread(target=server.serve_forever, daemon=True)
    thread.start()
    try:
        with tempfile.TemporaryDirectory() as tmp:
            td = pathlib.Path(tmp)
            tok_path = td / "token"
            tok_path.write_text(state.expected_token + "\n", encoding="utf-8")
            os.chmod(tok_path, 0o644)

            # Insecure token permissions must fail closed
            failed = False
            try:
                zup.load_token(tok_path)
            except SystemExit:
                failed = True
            assert failed, "Expected load_token to reject 0644 token file"
            os.chmod(tok_path, 0o600)

            f1 = td / "README.md"
            f1.write_bytes(b"# Hello ECODA\n")
            f2 = td / "sample.h5ad"
            f2.write_bytes(b"0123456789" * 100)

            manifest = {
                "schema": "ecoda_zenodo_upload_manifest_v1",
                "file_count": 2,
                "total_bytes": f1.stat().st_size + f2.stat().st_size,
                "total_gb": 0.0,
                "metadata": {
                    "title": "Test ECODA Draft",
                    "upload_type": "dataset",
                    "description": "Test",
                    "access_right": "open",
                    "license": "cc-by-nc-4.0",
                    "prereserve_doi": True,
                    "creators": zgen.CREATORS,
                },
                "files": [
                    {"filename": "README.md", "local_path": str(f1), "bytes": f1.stat().st_size, "md5": zup.md5_file(f1)},
                    {"filename": "sample.h5ad", "local_path": str(f2), "bytes": f2.stat().st_size, "md5": zup.md5_file(f2)},
                ],
            }
            mpath = td / "manifest.json"
            mpath.write_text(json.dumps(manifest), encoding="utf-8")
            spath = td / "state.json"
            api_base = f"http://{host}:{port}/api"

            assert zup.main(["--manifest", str(mpath), "--state", str(spath), "--api-base", api_base, "--token-file", str(tok_path), "--create-draft"]) == 0
            st = json.loads(spath.read_text(encoding="utf-8"))
            assert st["deposit_id"] == 990001
            assert st["reserved_doi"] == "10.5281/zenodo.990001"

            assert zup.main(["--manifest", str(mpath), "--state", str(spath), "--api-base", api_base, "--token-file", str(tok_path), "--upload"]) == 0
            assert state.put_calls == ["README.md", "sample.h5ad"]

            # Second upload must resume & skip already-verified files
            assert zup.main(["--manifest", str(mpath), "--state", str(spath), "--api-base", api_base, "--token-file", str(tok_path), "--upload"]) == 0
            assert state.put_calls == ["README.md", "sample.h5ad"]

            # Verify must pass
            assert zup.main(["--manifest", str(mpath), "--state", str(spath), "--api-base", api_base, "--token-file", str(tok_path), "--verify"]) == 0

            # Corrupt remote checksum and ensure verify fails closed
            state.depositions[990001]["files"][0]["checksum"] = "0" * 32
            failed_verify = False
            try:
                zup.main(["--manifest", str(mpath), "--state", str(spath), "--api-base", api_base, "--token-file", str(tok_path), "--verify"])
            except SystemExit:
                failed_verify = True
            assert failed_verify, "Expected --verify to fail closed on checksum mismatch"
    finally:
        server.shutdown()
        server.server_close()


if __name__ == "__main__":
    test_generate_readme_and_manifest()
    test_draft_uploader_and_safety()
    print("ALL ZENODO UPLOAD TESTS PASSED")
