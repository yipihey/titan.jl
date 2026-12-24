#!/usr/bin/env python3
"""
High-compression, low-memory multi-threaded HTTP server for Titan Explorer sites (`explorer_site`).

Features (Python standard library only):
  1. Automatic `Content-Encoding: gzip` + thread-safe in-memory LRU cache keyed by `(path, ino, size, mtime_ns, query)`.
  2. `ETag` / `If-None-Match` (`304 Not Modified`) so unchanged files transfer 0 bytes.
  3. Incremental tail delta (`X-Titan-Tail: <offset>:<fnv1a32>`) for append-only `perf.csv` and `frames.json`
     (works over plain HTTP / Tailscale IPs without requiring `crypto.subtle` SecureContext).
  4. On-demand compressed multi-frame slice endpoint on `GET /data/<run>/frames.f32?frames=<spec>`:
     reads only requested frames via `os.pread`, applies lossless `uint32` inter-frame delta + 4-byteplane transpose
     (`X-Titan-Slice: u32delta-byteplanes-v1`) + `gzip`, cutting 220+ MB run loads down to ~1.5-2.6 MB.
  5. Standard HTTP `Range: bytes=start-end` (`206 Partial Content`) support and clean `BrokenPipeError` handling.
"""
import argparse
from collections import OrderedDict
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
import json
import mimetypes
import os
import re
import struct
import threading
from urllib.parse import parse_qs, unquote, urlsplit
import zlib

COMPRESSIBLE_EXTS = {".html", ".js", ".css", ".json", ".csv", ".txt", ".log", ".svg", ".f32"}
RANGE_RE = re.compile(r"^bytes=(\d+)-(\d*)$")


def fnv1a32(data: bytes) -> int:
    """Fast FNV-1a 32-bit hash matching the Explorer JS client."""
    # Process in Python; for ~1-2 MB on refresh, keep a cached prefix hash table or compute fast.
    h = 0x811C9DC5
    for b in data:
        h = ((h ^ b) * 0x01000193) & 0xFFFFFFFF
    return h


class ByteLRUCache:
    def __init__(self, max_bytes: int = 96 * 1024 * 1024):
        self.max_bytes = max_bytes
        self.cur_bytes = 0
        self.items = OrderedDict()
        self.lock = threading.Lock()

    def get(self, key):
        with self.lock:
            val = self.items.get(key)
            if val is not None:
                self.items.move_to_end(key)
            return val

    def put(self, key, val: bytes, extra=None):
        sz = len(val)
        if sz > self.max_bytes // 2:
            return
        entry = (val, extra)
        with self.lock:
            old = self.items.pop(key, None)
            if old is not None:
                self.cur_bytes -= len(old[0])
            while self.cur_bytes + sz > self.max_bytes and self.items:
                _, (ev_b, _) = self.items.popitem(last=False)
                self.cur_bytes -= len(ev_b)
            self.items[key] = entry
            self.cur_bytes += sz


CACHE = ByteLRUCache()
INDEX_CACHE = OrderedDict()
INDEX_LOCK = threading.Lock()
HASH_CACHE = OrderedDict()
HASH_LOCK = threading.Lock()


def cached_fnv1a32(file_sig, offset: int, prefix: bytes) -> str:
    key = (file_sig[0], offset)
    with HASH_LOCK:
        got = HASH_CACHE.get(key)
        if got is not None:
            HASH_CACHE.move_to_end(key)
            return got
    digest = f"{fnv1a32(prefix):08x}"
    with HASH_LOCK:
        HASH_CACHE[key] = digest
        while len(HASH_CACHE) > 256:
            HASH_CACHE.popitem(last=False)
    return digest


def load_frame_layout(run_dir: str):
    """Return `(nfields, [(off, byte_len), ...], sig)` cached by `frames.json` stat signature."""
    fjson = os.path.join(run_dir, "frames.json")
    st = os.stat(fjson)
    sig = (fjson, st.st_ino, st.st_size, st.st_mtime_ns)
    with INDEX_LOCK:
        got = INDEX_CACHE.get(sig)
        if got is not None:
            INDEX_CACHE.move_to_end(sig)
            return got
    with open(fjson, "rb") as f:
        meta = json.loads(f.read())
    nfields = len(meta.get("fields", ()))
    spans = [(int(fr["off"]), 4 * int(fr["n"]) * nfields) for fr in meta.get("frames", ())]
    res = (nfields, spans, sig)
    with INDEX_LOCK:
        INDEX_CACHE[sig] = res
        while len(INDEX_CACHE) > 32:
            INDEX_CACHE.popitem(last=False)
    return res


def parse_frame_spec(spec: str, nframes: int) -> list[int]:
    """Parse `0,24,48,1440-1444` into sorted deduplicated valid frame indices."""
    out = set()
    for part in spec.split(","):
        part = part.strip()
        if not part:
            continue
        if "-" in part:
            a_s, b_s = part.split("-", 1)
            a, b = int(a_s), int(b_s)
            if a > b:
                a, b = b, a
            lo = max(0, a)
            hi = min(nframes - 1, b)
            if lo <= hi:
                out.update(range(lo, hi + 1))
        else:
            idx = int(part)
            if 0 <= idx < nframes:
                out.add(idx)
        if len(out) > 1024:
            break
    return sorted(out)


def encode_frame_slice(f32_path: str, spans: list[tuple[int, int]], indices: list[int]) -> tuple[bytes, str, str]:
    """
    Read exact frames via `os.pread` and losslessly compress with `u32delta-byteplanes-v1`
    (when all requested frames share the same byte length) or `byteplanes-v1`.
    """
    fd = os.open(f32_path, os.O_RDONLY)
    try:
        chunks = []
        lengths = []
        for idx in indices:
            off, blen = spans[idx]
            chunk = os.pread(fd, blen, off)
            if len(chunk) != blen:
                raise ValueError(f"truncated frame {idx} in {f32_path}")
            chunks.append(chunk)
            lengths.append(blen)
    finally:
        os.close(fd)

    if not chunks:
        return b"", "byteplanes-v1", "0"

    uniform = len(set(lengths)) == 1
    len_hdr = str(lengths[0]) if uniform else ",".join(str(x) for x in lengths)

    if uniform and len(chunks) > 1 and (lengths[0] % 4 == 0):
        stride = lengths[0]
        nwords = stride // 4
        fmt = f"<{nwords}I"
        prev_w = struct.unpack(fmt, chunks[0])
        out_parts = [chunks[0]]
        for ch in chunks[1:]:
            cur_w = struct.unpack(fmt, ch)
            diff_w = [((c - p) & 0xFFFFFFFF) for c, p in zip(cur_w, prev_w)]
            out_parts.append(struct.pack(fmt, *diff_w))
            prev_w = cur_w
        raw = b"".join(out_parts)
        mode = "u32delta-byteplanes-v1"
    else:
        raw = b"".join(chunks)
        mode = "byteplanes-v1"

    bp = raw[0::4] + raw[1::4] + raw[2::4] + raw[3::4]
    return bp, mode, len_hdr


def make_handler(root_dir: str):
    root_real = os.path.realpath(root_dir)

    class ExplorerSiteHandler(BaseHTTPRequestHandler):
        protocol_version = "HTTP/1.1"

        def log_message(self, fmt, *args):
            # Keep logs concise
            BaseHTTPRequestHandler.log_message(self, fmt, *args)

        def _safe_write_response(self, code: int, headers: dict[str, str], body: bytes, head_only: bool = False):
            try:
                self.send_response(code)
                for k, v in headers.items():
                    self.send_header(k, v)
                self.send_header("Content-Length", str(len(body)))
                self.send_header("Connection", "close")
                self.end_headers()
                if not head_only and body:
                    self.wfile.write(body)
            except (BrokenPipeError, ConnectionResetError):
                pass

        def do_HEAD(self):
            self._handle(head_only=True)

        def do_GET(self):
            self._handle(head_only=False)

        def _handle(self, head_only: bool):
            parsed = urlsplit(self.path)
            rel = unquote(parsed.path)
            if rel in ("", "/"):
                rel = "/index.html"
            candidate = os.path.join(root_dir, rel.lstrip("/"))
            # Follow top-level symlinks intentionally placed in explorer_site (index.html, clock.html, chemistry.html)
            if not os.path.exists(candidate) or os.path.isdir(candidate):
                self._safe_write_response(404, {"Content-Type": "text/plain"}, b"Not found", head_only)
                return

            real = os.path.realpath(candidate)
            # Ensure target stays inside root_dir or is an explicit symlink inside root_dir
            parent_in_root = os.path.realpath(os.path.dirname(os.path.abspath(candidate))).startswith(root_real)
            if not parent_in_root:
                self._safe_write_response(403, {"Content-Type": "text/plain"}, b"Forbidden", head_only)
                return

            try:
                st = os.stat(real)
            except OSError:
                self._safe_write_response(404, {"Content-Type": "text/plain"}, b"Not found", head_only)
                return

            file_sig = (real, st.st_ino, st.st_size, st.st_mtime_ns)
            ext = os.path.splitext(real)[1].lower()
            mime = mimetypes.guess_type(real)[0] or ("application/octet-stream" if ext == ".f32" else "text/plain")
            if mime.startswith("text/") or mime == "application/json":
                mime += "; charset=utf-8"

            accept_gz = "gzip" in (self.headers.get("Accept-Encoding") or "").lower()
            qs = parse_qs(parsed.query)

            # 1. On-demand compressed multi-frame slice request on frames.f32?frames=...
            if os.path.basename(real) == "frames.f32" and "frames" in qs:
                try:
                    run_dir = os.path.dirname(candidate)
                    _, spans, idx_sig = load_frame_layout(run_dir)
                    indices = parse_frame_spec(qs["frames"][0], len(spans))
                    idx_csv = ",".join(str(i) for i in indices)
                    ckey = ("slice", file_sig, idx_sig, idx_csv, accept_gz)
                    etag = f'W/"slice-{st.st_size}-{st.st_mtime_ns}-{zlib.crc32(idx_csv.encode()):08x}"'
                    if self.headers.get("If-None-Match") == etag:
                        self._safe_write_response(304, {"ETag": etag, "Cache-Control": "no-cache"}, b"", True)
                        return
                    cached = CACHE.get(ckey)
                    if cached is not None:
                        payload, (mode, len_hdr) = cached
                    else:
                        bp, mode, len_hdr = encode_frame_slice(real, spans, indices)
                        payload = zlib.compress(bp, level=5, wbits=31) if (accept_gz and len(bp) >= 256) else bp
                        CACHE.put(ckey, payload, (mode, len_hdr))
                    hdrs = {
                        "Content-Type": "application/octet-stream",
                        "Cache-Control": "no-cache, must-revalidate",
                        "ETag": etag,
                        "X-Titan-Slice": mode,
                        "X-Titan-Frames": idx_csv,
                        "X-Titan-Lengths": len_hdr,
                    }
                    if accept_gz and (cached is not None or len(payload) > 0) and (len(indices) > 0):
                        # Verify gzip magic when accept_gz was used
                        if len(payload) >= 2 and payload[:2] == b"\x1f\x8b":
                            hdrs["Content-Encoding"] = "gzip"
                            hdrs["Vary"] = "Accept-Encoding"
                    self._safe_write_response(200, hdrs, payload, head_only)
                    return
                except Exception as exc:
                    self._safe_write_response(409, {"Content-Type": "text/plain"}, str(exc).encode("utf-8"), head_only)
                    return

            etag = f'"{st.st_ino:x}-{st.st_size:x}-{st.st_mtime_ns:x}"'
            tail_hdr = self.headers.get("X-Titan-Tail")
            range_hdr = self.headers.get("Range")

            if not tail_hdr and not range_hdr and self.headers.get("If-None-Match") == etag:
                self._safe_write_response(304, {"ETag": etag, "Cache-Control": "no-cache, must-revalidate"}, b"", True)
                return

            # 2. Incremental tail delta for append-only frames.json and perf.csv
            if tail_hdr and os.path.basename(real) in ("frames.json", "perf.csv"):
                try:
                    off_s, want_hex = tail_hdr.split(":", 1)
                    offset = int(off_s)
                    with open(real, "rb") as f:
                        full_bytes = f.read()
                    if 0 < offset <= len(full_bytes) and cached_fnv1a32(file_sig, offset, full_bytes[:offset]) == want_hex.lower():
                        suffix = full_bytes[offset:]
                        hdrs = {
                            "Content-Type": mime,
                            "Cache-Control": "no-store",
                            "ETag": etag,
                            "X-Titan-Tail-Offset": str(offset),
                        }
                        if accept_gz and len(suffix) >= 512:
                            suffix = zlib.compress(suffix, level=5, wbits=31)
                            hdrs["Content-Encoding"] = "gzip"
                            hdrs["Vary"] = "Accept-Encoding"
                        self._safe_write_response(200, hdrs, suffix, head_only)
                        return
                except Exception:
                    pass  # Fall through cleanly to full file response with X-Titan-Tail-Offset: 0

            # 3. Standard HTTP Range request (e.g. partial binary reads)
            if range_hdr:
                m = RANGE_RE.match(range_hdr.strip())
                if m and st.st_size > 0:
                    start = int(m.group(1))
                    end = int(m.group(2)) if m.group(2) else (st.st_size - 1)
                    end = min(end, st.st_size - 1)
                    if 0 <= start <= end:
                        length = end - start + 1
                        fd = os.open(real, os.O_RDONLY)
                        try:
                            chunk = os.pread(fd, length, start)
                        finally:
                            os.close(fd)
                        hdrs = {
                            "Content-Type": mime,
                            "Cache-Control": "no-cache, must-revalidate",
                            "Accept-Ranges": "bytes",
                            "Content-Range": f"bytes {start}-{start + len(chunk) - 1}/{st.st_size}",
                            "ETag": etag,
                        }
                        if accept_gz and len(chunk) >= 1024:
                            chunk = zlib.compress(chunk, level=5, wbits=31)
                            hdrs["Content-Encoding"] = "gzip"
                            hdrs["Vary"] = "Accept-Encoding"
                        self._safe_write_response(206, hdrs, chunk, head_only)
                        return

            # 4. Standard full-file response with cached gzip compression
            can_gz = accept_gz and (ext in COMPRESSIBLE_EXTS) and st.st_size >= 512 and st.st_size <= 64 * 1024 * 1024
            ckey = ("full", file_sig, can_gz)
            cached = CACHE.get(ckey)
            if cached is not None:
                body, is_gz = cached
            else:
                with open(real, "rb") as f:
                    raw = f.read()
                if can_gz:
                    body = zlib.compress(raw, level=5, wbits=31)
                    is_gz = True
                else:
                    body = raw
                    is_gz = False
                CACHE.put(ckey, body, is_gz)

            hdrs = {
                "Content-Type": mime,
                "Cache-Control": "no-cache, must-revalidate",
                "Accept-Ranges": "bytes",
                "ETag": etag,
            }
            if tail_hdr:
                hdrs["X-Titan-Tail-Offset"] = "0"
            if is_gz:
                hdrs["Content-Encoding"] = "gzip"
                hdrs["Vary"] = "Accept-Encoding"
            self._safe_write_response(200, hdrs, body, head_only)

    return ExplorerSiteHandler


def main():
    ap = argparse.ArgumentParser(description="Serve a Titan Explorer static+data site with frame-slice & gzip compression.")
    ap.add_argument("site_dir", help="Path to explorer_site directory containing index.html and data/")
    ap.add_argument("--host", default="127.0.0.1")
    ap.add_argument("--port", type=int, default=8765)
    args = ap.parse_args()

    ThreadingHTTPServer.allow_reuse_address = True
    handler = make_handler(args.site_dir)
    with ThreadingHTTPServer((args.host, args.port), handler) as httpd:
        print(f"Titan Explorer compressing server listening on http://{args.host}:{args.port}/ (root={args.site_dir})", flush=True)
        try:
            httpd.serve_forever()
        except KeyboardInterrupt:
            pass


if __name__ == "__main__":
    main()
