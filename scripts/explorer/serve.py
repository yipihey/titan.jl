"""Read-only loopback adapter for explicitly selected Titan runs."""
import csv
from decimal import Decimal
import hashlib
import json
import math
import sys
import secrets
import subprocess
import time
from http.server import BaseHTTPRequestHandler, HTTPServer
from pathlib import Path
from urllib.parse import urlsplit

PAGE = Path(__file__).resolve().parents[2] / "explorer/index.html"
LEDGERS = {"solver.csv": ("newton", "gmres", "error_estimate", "rejected_newton", "rejected_error"),
           "conservation.csv": ("dE_tot", "flux_work", "src_net", "imbalance", "rel_imbalance")}


def finite(value):
    number = float(value)
    return number if math.isfinite(number) else None


def join_steps(meta, path, names):
    """Join exact steps and accumulate the H₂ comparison over all accepted steps."""
    i = meta["scalars"].index("step")
    frames = {row["s"][i]: row for row in meta["frames"]}
    with path.open() as file:
        rows = csv.DictReader(line for line in file if line.endswith("\n"))
        derived = ()
        if path.name == "conservation.csv":
            extra = ("h2_escaped_erg", "h2_held_erg")
            header = set(rows.fieldnames or ())
            if header.intersection(extra):
                if not header.issuperset(extra):
                    raise ValueError("incomplete H₂ budget")
                names += extra
                derived = ("cumulative_imbalance_erg", "cumulative_abs_h2_erg", "imbalance_per_h2")
        columns = names + derived
        if len(frames) != len(meta["frames"]) or set(columns).intersection(meta["scalars"]):
            raise ValueError("ambiguous snapshot")
        meta["scalars"].extend(columns)
        for row in frames.values():
            row["s"].extend([None] * len(columns))
        previous = -1
        # Branches begin at their own first frame. A missing step makes
        # every later prefix incomplete, but exact step values remain useful.
        start = min(frames, default=0)
        complete = bool(derived)
        drift = escaped = Decimal(0)
        for row in rows:
            step = int(row["step"])
            if step <= previous:
                raise ValueError("unordered history")
            if complete and step > start:
                complete = (step == max(previous, start) + 1 and
                            finite(row["imbalance"]) is not None and
                            finite(row["h2_escaped_erg"]) is not None)
                if complete:
                    # Sum the recorded decimal values before rounding a
                    # prefix for JSON. No subtraction of snapshot energies.
                    drift += Decimal(row["imbalance"])
                    escaped += abs(Decimal(row["h2_escaped_erg"]))
            previous = step
            if step in frames:
                values = [finite(row[k]) for k in names]
                if derived:
                    if complete and step > start:
                        values.extend((finite(drift), finite(escaped),
                                       finite(drift / escaped) if escaped else None))
                    else:
                        values.extend([None] * len(derived))
                frames[step]["s"][-len(columns):] = values


class Run:
    def __init__(self, path, index, info):
        self.root = path.resolve(strict=True)
        self.name = f"run{index}"
        self.info = info
        self.managed = (self.root / "provenance.json").is_file()
        export = self.root / "export" if self.managed else self.root
        if export.is_symlink() or not (self.managed or (export / "frames.json").is_file()):
            raise ValueError(f"Expected a managed run or frame directory at {path}")
        self.files = {k: export / k for k in ("frames.json", "frames.f32", "perf.csv")}
        if self.managed:
            self.files.update({k: self.root / k for k in LEDGERS})

    def version(self, binary_only=False):
        # Includes the inode to detect atomic replacement, even at equal size.
        stats = []
        for path in self.files.values():
            if binary_only and path.name != "frames.f32":
                continue
            if path.is_symlink():
                raise ValueError("unexpected link")
            if path.is_file():
                s = path.stat()
                stats.append((path.name, s.st_ino, s.st_size, s.st_mtime_ns))
        return hashlib.sha256(repr(stats).encode()).hexdigest()

    def describe(self):
        status = self.info(self.root) if self.managed else {}
        state = status.get("state", "saved")
        lock = self.root / ".writer"
        if status.get("supervisor_alive") and lock.stat().st_mtime > status.get("updated", 0):
            state = "starting"
        if state in ("starting", "running") and not status.get("supervisor_alive"):
            state = "unverified"
        entry = dict(name=self.name, label=self.root.name, status=state, frames=0,
                     version=self.version(), binary_version=self.version(binary_only=True),
                     mtime=0, bytes=0, perf=self.files["perf.csv"].exists(),
                     log_step=status.get("step"), checkpoint=status.get("checkpoint"))
        if self.managed:
            raw = (self.root / "provenance.json").read_bytes()
            entry["provenance_id"] = hashlib.sha256(raw).hexdigest()
            source = json.loads(raw)
            args = source["args"]
            entry["commit"] = source["git"]
            entry["source_id"] = hashlib.sha256(json.dumps(source["files"],sort_keys=True).encode()).hexdigest()
            recipe = " ".join(args[:2]) if args[0] in ("replay","run") else args[0]
            if args[0] == "run" and args[1] in ("z19", "eulerian", "abn02"):
                epoch = "z = 19" if args[1] == "z19" else "red (+9 Myr)"
                entry["gas_epoch"] = epoch
                recipe += f" · gas at {epoch}"
            entry["label"] += f" · {recipe} · H₂ {status.get('h2_cooling','unspecified')}"
        index = self.files["frames.json"]
        if index.is_file():
            meta = json.loads(index.read_text())
            if meta["frames"]:
                last = meta["frames"][-1]
                s = dict(zip(meta["scalars"],last["s"],strict=True))
                entry.update(frames=len(meta["frames"]), step=s["step"], t_yr=s["t_yr"],
                             nz=last["n"], ng=sum(k.startswith("logE_") for k,_ in meta["fields"]))
            stats = [f.stat() for f in self.files.values() if f.is_file()]
            entry.update(bytes=sum(s.st_size for s in stats),mtime=max(s.st_mtime for s in stats),
                         data_time=index.stat().st_mtime)
        return entry

    def read(self, key, version):
        if version != self.version():
            raise ValueError("changed before read")
        data = self.files[key].read_bytes()
        if key == "frames.json" and self.managed:
            meta = json.loads(data)
            for filename, names in LEDGERS.items():
                if self.files[filename].is_file():
                    join_steps(meta, self.files[filename], names)
            data = json.dumps(meta, allow_nan=False).encode()
        if version != self.version():
            raise ValueError("changed during read")
        return data


def server(paths, port, info, *, proxy_host=None, prefix=""):
    runs = [Run(path, i, info) for i,path in enumerate(paths,1)]
    routes = {f"/data/{run.name}/{k}": (run,k) for run in runs
              for k in ("frames.json","frames.f32","perf.csv")}

    class Handler(BaseHTTPRequestHandler):
        def do_GET(self):
            request = urlsplit(self.path)
            host = self.headers.get("Host")
            if host != f"127.0.0.1:{self.server.server_port}" and not (proxy_host and host == proxy_host):
                return self.send_error(403)
            # Some proxies strip the mount path before forwarding it.
            path = request.path
            if prefix and path.startswith(prefix + "/"):
                path = path[len(prefix):]
            try:
                if path == "/":
                    data = PAGE.read_bytes()
                    mime = "text/html"
                elif path == "/data/runs.json":
                    doc = dict(schema=2, updated=time.time(),runs=[r.describe() for r in runs])
                    data = json.dumps(doc,allow_nan=False).encode()
                    mime = "application/json"
                elif path in routes:
                    run,key = routes[path]
                    data = run.read(key, request.query.removeprefix("v="))
                    mime = {"frames.json":"application/json", "frames.f32":"application/octet-stream",
                            "perf.csv":"text/csv"}[key]
                else:
                    return self.send_error(404)
            except (OSError, ValueError, KeyError, TypeError, IndexError):
                return self.send_error(409, "Run changed or data unavailable. Refresh to retry.")
            self.send_response(200)
            self.send_header("Content-Type",mime)
            self.send_header("Content-Length",str(len(data)))
            self.send_header("Cache-Control","no-store")
            self.send_header("Referrer-Policy","no-referrer")
            self.send_header("X-Robots-Tag","noindex, nofollow")
            self.send_header("X-Content-Type-Options","nosniff")
            self.send_header("Content-Security-Policy","default-src 'self'; script-src 'unsafe-inline'; style-src 'unsafe-inline'; img-src data:; frame-ancestors 'none'")
            self.end_headers()
            self.wfile.write(data)

    return HTTPServer(("127.0.0.1",port),Handler)


def funnel_host():
    """Use only a vacant public port. Never convert a private Serve route."""
    status = json.loads(subprocess.check_output(["tailscale", "status", "--json"]))
    if status.get("BackendState") != "Running":
        raise ValueError("Sign in to Tailscale on this computer before using --funnel")
    host = status["Self"]["DNSName"].rstrip(".")
    if not host:
        raise ValueError("This device has no Tailscale DNS name")
    config = json.loads(subprocess.check_output(["tailscale", "funnel", "status", "--json"]))
    for route in [config, *config.get("Foreground", {}).values()]:
        if "10000" in route.get("TCP", {}) or any(k.endswith(":10000") for k in route.get("Web", {})):
            raise ValueError("Tailscale port 10000 is occupied. Existing routes left intact.")
    return host + ":10000"


def serve(paths, port, info, *, funnel=False):
    host = funnel_host() if funnel else None
    prefix = "/titan-" + secrets.token_hex(16) if funnel else ""
    with server(paths, port, info, proxy_host=host, prefix=prefix) as http:
        print(f"http://127.0.0.1:{http.server_port}/", flush=True)
        if not funnel:
            try:
                http.serve_forever()
            except KeyboardInterrupt:
                pass
            return
        serve_funnel(http, host, prefix)


def serve_funnel(http, host, prefix):
    # Isolate the guard from signals to the viewer's process group. Closing
    # the pipe on normal exit and losing the viewer have the same effect.
    guard = Path(__file__).with_name("funnel_guard.py")
    fd = http.fileno()
    command = [sys.executable, "-I", str(guard), str(fd), prefix]
    print(f"Public explorer URL after activation: https://{host}{prefix}/", flush=True)
    with subprocess.Popen(command, stdin=subprocess.PIPE, pass_fds=(fd,),
                          start_new_session=True) as child:
        try:
            http.timeout = 1
            while child.poll() is None:
                http.handle_request()
            if child.returncode:
                raise subprocess.CalledProcessError(child.returncode, command)
        except KeyboardInterrupt:
            pass
