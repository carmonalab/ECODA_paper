#!/usr/bin/env python3
"""Draft-only, resumable, MD5-verifying Zenodo Bucket PUT uploader (stdlib only).

Safety guardrails:
- Reads Personal Access Token strictly from a 0600/0400 file (default ~/.config/zenodo/token)
  or ZENODO_TOKEN env var; never prints or logs the token.
- Never calls any publish endpoint; publishing stays a manual user action in Zenodo's UI.
"""

from __future__ import annotations

import argparse
import hashlib
import http.client
import json
import os
import pathlib
import ssl
import stat
import sys
import time
import urllib.parse
from typing import Any

DEFAULT_API_BASE = "https://zenodo.org/api"
USER_AGENT = "ECODA-Zenodo-Uploader/1.0 (+https://github.com/carmonalab/ECODA_paper)"
STREAM_CHUNK_BYTES = 8 * 1024 * 1024
MAX_RETRIES = 4


def load_token(token_file: pathlib.Path | None) -> str:
    if token_file is not None:
        if not token_file.is_file() or token_file.is_symlink():
            raise SystemExit(f"Token file missing or symlink: {token_file}")
        mode = stat.S_IMODE(token_file.stat().st_mode)
        if mode & (stat.S_IRWXG | stat.S_IRWXO):
            raise SystemExit(
                f"Refusing to read token file with insecure permissions ({oct(mode)}): run chmod 600 {token_file}"
            )
        token = token_file.read_text(encoding="utf-8").strip()
    else:
        token = os.environ.get("ZENODO_TOKEN", "").strip()
    if not token:
        raise SystemExit("Zenodo access token is empty")
    return token


def md5_file(path: pathlib.Path) -> str:
    h = hashlib.md5()
    with path.open("rb") as fh:
        while True:
            chunk = fh.read(STREAM_CHUNK_BYTES)
            if not chunk:
                break
            h.update(chunk)
    return h.hexdigest()


def _open_conn(parsed: urllib.parse.ParseResult, timeout: int = 300) -> http.client.HTTPConnection:
    if parsed.scheme == "https":
        return http.client.HTTPSConnection(parsed.hostname, parsed.port or 443, timeout=timeout, context=ssl.create_default_context())
    if parsed.scheme == "http":
        return http.client.HTTPConnection(parsed.hostname, parsed.port or 80, timeout=timeout)
    raise SystemExit(f"Unsupported URL scheme: {parsed.scheme!r}")


def _request_json(method: str, url: str, token: str, payload: dict[str, Any] | None = None) -> tuple[int, dict[str, Any]]:
    parsed = urllib.parse.urlparse(url)
    path = parsed.path + (f"?{parsed.query}" if parsed.query else "")
    body = json.dumps(payload).encode("utf-8") if payload is not None else None
    headers = {
        "Authorization": f"Bearer {token}",
        "Accept": "application/json",
        "User-Agent": USER_AGENT,
    }
    if body is not None:
        headers["Content-Type"] = "application/json"
        headers["Content-Length"] = str(len(body))

    last_err: str | None = None
    for attempt in range(MAX_RETRIES + 1):
        conn = _open_conn(parsed, timeout=120)
        try:
            conn.request(method, path, body=body, headers=headers)
            resp = conn.getresponse()
            raw = resp.read()
            status = resp.status
            if status in (429, 500, 502, 503, 504) and attempt < MAX_RETRIES:
                time.sleep(2 ** attempt)
                continue
            try:
                data = json.loads(raw.decode("utf-8")) if raw else {}
            except Exception:
                data = {"raw": raw.decode("utf-8", errors="replace")[:500]}
            return status, data
        except (OSError, http.client.HTTPException) as exc:
            last_err = type(exc).__name__
            if attempt < MAX_RETRIES:
                time.sleep(2 ** attempt)
                continue
            raise SystemExit(f"HTTP {method} failed after retries ({last_err}) for {parsed.path}") from None
        finally:
            conn.close()
    raise SystemExit(f"HTTP {method} failed ({last_err}) for {parsed.path}")


def _put_file_streaming(bucket_url: str, filename: str, file_path: pathlib.Path, expected_bytes: int, token: str) -> tuple[int, dict[str, Any]]:
    encoded_name = urllib.parse.quote(filename, safe="")
    url = f"{bucket_url.rstrip('/')}/{encoded_name}"
    parsed = urllib.parse.urlparse(url)
    req_path = parsed.path + (f"?{parsed.query}" if parsed.query else "")

    last_err: str | None = None
    for attempt in range(MAX_RETRIES + 1):
        conn = _open_conn(parsed, timeout=600)
        try:
            conn.putrequest("PUT", req_path)
            conn.putheader("Authorization", f"Bearer {token}")
            conn.putheader("Content-Type", "application/octet-stream")
            conn.putheader("Content-Length", str(expected_bytes))
            conn.putheader("Accept", "application/json")
            conn.putheader("User-Agent", USER_AGENT)
            conn.endheaders()

            sent = 0
            with file_path.open("rb") as fh:
                while True:
                    chunk = fh.read(STREAM_CHUNK_BYTES)
                    if not chunk:
                        break
                    conn.send(chunk)
                    sent += len(chunk)
            if sent != expected_bytes:
                raise SystemExit(f"File size changed during upload for {filename}: sent={sent} expected={expected_bytes}")

            resp = conn.getresponse()
            raw = resp.read()
            status = resp.status
            if status in (429, 500, 502, 503, 504) and attempt < MAX_RETRIES:
                time.sleep(2 ** (attempt + 1))
                continue
            try:
                data = json.loads(raw.decode("utf-8")) if raw else {}
            except Exception:
                data = {"raw": raw.decode("utf-8", errors="replace")[:500]}
            return status, data
        except (OSError, http.client.HTTPException) as exc:
            last_err = type(exc).__name__
            if attempt < MAX_RETRIES:
                time.sleep(2 ** (attempt + 1))
                continue
            raise SystemExit(f"Streaming PUT failed after retries ({last_err}) for {filename}") from None
        finally:
            conn.close()
    raise SystemExit(f"Streaming PUT failed ({last_err}) for {filename}")


def _write_json_atomic(path: pathlib.Path, obj: dict[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.parent / f".{path.name}.tmp.{os.getpid()}"
    tmp.write_text(json.dumps(obj, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    os.replace(tmp, path)


def create_draft(manifest: dict[str, Any], state_path: pathlib.Path, api_base: str, token: str) -> None:
    if state_path.exists():
        raise SystemExit(f"State file already exists (refusing to create duplicate draft): {state_path}")
    url = f"{api_base.rstrip('/')}/deposit/depositions"
    status, data = _request_json("POST", url, token, payload={"metadata": manifest["metadata"]})
    if status not in (200, 201):
        raise SystemExit(f"Create draft failed (HTTP {status}): {json.dumps(data)[:600]}")

    deposit_id = data.get("id")
    bucket_url = data.get("links", {}).get("bucket")
    html_url = data.get("links", {}).get("html") or f"https://zenodo.org/uploads/{deposit_id}"
    reserved_doi = data.get("metadata", {}).get("prereserve_doi", {}).get("doi")
    if not deposit_id or not bucket_url:
        raise SystemExit(f"Unexpected create-draft response missing id/bucket: {json.dumps(data)[:400]}")

    state = {
        "api_base": api_base.rstrip("/"),
        "deposit_id": deposit_id,
        "bucket_url": bucket_url,
        "html_url": html_url,
        "reserved_doi": reserved_doi,
    }
    _write_json_atomic(state_path, state)
    print(f"DEPOSIT_ID={deposit_id}")
    print(f"DRAFT_URL={html_url}")
    print(f"RESERVED_DOI={reserved_doi}")


def _fetch_remote_files(api_base: str, deposit_id: int, token: str) -> tuple[str, dict[str, dict[str, Any]]]:
    url = f"{api_base.rstrip('/')}/deposit/depositions/{deposit_id}"
    status, data = _request_json("GET", url, token)
    if status != 200:
        raise SystemExit(f"Failed to fetch deposition {deposit_id} (HTTP {status}): {json.dumps(data)[:500]}")
    bucket_url = data.get("links", {}).get("bucket")
    if not bucket_url:
        raise SystemExit(f"Deposition {deposit_id} missing links.bucket")
    remote: dict[str, dict[str, Any]] = {}
    for entry in data.get("files", []):
        fname = entry.get("filename") or entry.get("key")
        if fname:
            chk = str(entry.get("checksum", ""))
            if chk.startswith("md5:"):
                chk = chk[4:]
            remote[fname] = {
                "filesize": int(entry.get("filesize", entry.get("size", -1))),
                "md5": chk.lower(),
            }
    return bucket_url, remote


def upload_files(manifest: dict[str, Any], state_path: pathlib.Path, token: str, max_total_bytes: int | None = None) -> None:
    state = json.loads(state_path.read_text(encoding="utf-8"))
    api_base = state["api_base"]
    deposit_id = int(state["deposit_id"])
    bucket_url, remote = _fetch_remote_files(api_base, deposit_id, token)

    uploaded_bytes = sum(r["filesize"] for r in remote.values() if r["filesize"] > 0)
    total_files = len(manifest["files"])
    for idx, item in enumerate(manifest["files"], start=1):
        fname = item["filename"]
        local_path = pathlib.Path(item["local_path"])
        expected_bytes = int(item["bytes"])
        expected_md5 = str(item["md5"]).lower()

        if fname in remote:
            rem = remote[fname]
            if rem["filesize"] == expected_bytes and rem["md5"] == expected_md5:
                print(f"[{idx}/{total_files}] SKIP (verified remote): {fname} ({expected_bytes / 1e9:.3f} GB)", flush=True)
                continue
            raise SystemExit(
                f"Remote file {fname} exists with mismatched size/md5: remote={rem}, expected=({expected_bytes}, {expected_md5})"
            )

        if max_total_bytes is not None and uploaded_bytes + expected_bytes > max_total_bytes:
            print(
                f"[{idx}/{total_files}] STOP (max_total_bytes cap {max_total_bytes} reached before {fname})",
                flush=True,
            )
            break

        if not local_path.is_file() or local_path.is_symlink():
            raise SystemExit(f"Missing local file for upload: {local_path}")
        actual_bytes = local_path.stat().st_size
        if actual_bytes != expected_bytes:
            raise SystemExit(f"Local size mismatch for {fname}: disk={actual_bytes} manifest={expected_bytes}")

        t0 = time.time()
        print(f"[{idx}/{total_files}] PUT {fname} ({expected_bytes / 1e9:.3f} GB)...", flush=True)
        status, resp = _put_file_streaming(bucket_url, fname, local_path, expected_bytes, token)
        if status not in (200, 201):
            raise SystemExit(f"Upload failed for {fname} (HTTP {status}): {json.dumps(resp)[:600]}")

        rem_size = int(resp.get("size", resp.get("filesize", -1)))
        rem_chk = str(resp.get("checksum", ""))
        if rem_chk.startswith("md5:"):
            rem_chk = rem_chk[4:]
        rem_chk = rem_chk.lower()
        if rem_size != expected_bytes or rem_chk != expected_md5:
            raise SystemExit(
                f"Post-upload verification failed for {fname}: remote=({rem_size}, {rem_chk}) vs expected=({expected_bytes}, {expected_md5})"
            )
        uploaded_bytes += expected_bytes
        dt = max(0.01, time.time() - t0)
        mbps = (expected_bytes / 1e6) / dt
        print(f"[{idx}/{total_files}] OK {fname} (MD5 verified, {mbps:.1f} MB/s)", flush=True)


def verify_draft(manifest: dict[str, Any], state_path: pathlib.Path, token: str) -> None:
    state = json.loads(state_path.read_text(encoding="utf-8"))
    _, remote = _fetch_remote_files(state["api_base"], int(state["deposit_id"]), token)
    missing: list[str] = []
    mismatched: list[str] = []
    for item in manifest["files"]:
        fname = item["filename"]
        if fname not in remote:
            missing.append(fname)
            continue
        rem = remote[fname]
        if rem["filesize"] != int(item["bytes"]) or rem["md5"] != str(item["md5"]).lower():
            mismatched.append(f"{fname}: remote={rem} expected=({item['bytes']}, {item['md5']})")
    if missing or mismatched:
        raise SystemExit(f"Draft verification failed: missing={missing}, mismatched={mismatched}")
    print(f"VERIFIED_ALL={len(manifest['files'])} files, {manifest['total_bytes']} bytes on deposit {state['deposit_id']}")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", required=True, type=pathlib.Path)
    parser.add_argument("--state", required=True, type=pathlib.Path)
    parser.add_argument("--api-base", default=DEFAULT_API_BASE)
    parser.add_argument("--token-file", type=pathlib.Path, default=pathlib.Path.home() / ".config/zenodo/token")
    parser.add_argument("--use-env-token", action="store_true")
    parser.add_argument("--max-total-bytes", type=int, default=None)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--create-draft", action="store_true")
    group.add_argument("--upload", action="store_true")
    group.add_argument("--verify", action="store_true")
    args = parser.parse_args(argv)

    manifest = json.loads(args.manifest.read_text(encoding="utf-8"))
    token = load_token(None if args.use_env_token else args.token_file)

    if args.create_draft:
        create_draft(manifest, args.state, args.api_base, token)
    elif args.upload:
        upload_files(manifest, args.state, token, max_total_bytes=args.max_total_bytes)
    elif args.verify:
        verify_draft(manifest, args.state, token)
    return 0


if __name__ == "__main__":
    sys.exit(main())
