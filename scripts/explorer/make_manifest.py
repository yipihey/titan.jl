#!/usr/bin/env python3
"""
Write the run manifest `runs.json` that explorer/index.html reads.  Standard library only.

    make_manifest.py <dataroot> [--log NAME=PATH ...] [--label NAME=TEXT ...] [--running-age SEC]
                     [--out PATH] [--no-perf-from-log]

<dataroot>/<name>/frames.json (+ frames.f32, track.csv, perf.csv) is one run, as written by src/diagnostics/ExplorerFrame.jl.
An optional run log (run_production.jl output: RESTART / BANNER / STEP lines) is given per run with --log, or found as
<dataroot>/<name>/run.log.  The log decides the status; if <name>/perf.csv is missing and a log is known, perf.csv is written
from the STEP lines (same columns as ExplorerFrame.PERF_HEADER; a RESTART line drops the rows of the rewound steps).

Schema of runs.json (all numbers finite or null; times in seconds / years as named):
  {
    "schema": 2,
    "updated": <epoch s>, "updated_iso": "<ISO 8601>",
    "runs": [                       # running first, then newest data first
      { "name":   "prod4",          # directory name = key used by the page and in the URLs <base>/<name>/...
        "label":  "prod4 ...",      # text for menus (--label NAME=TEXT, else name + the log's BANNER summary)
        "status": "running"|"stopped",   # running = log has no end sentinel and its mtime is younger than --running-age
                                         # (default 3600 s; one production step can take ~1600 s); no log: frames.f32 mtime
        "step": <int|null>, "t_yr": <float|null>,   # last frame (frames.json)
        "log_step": <int|null>, "log_t_s": <float|null>, "wall_s": <float|null>,   # last STEP line of the log
        "frames": <int>, "nz": <int|null>, "ng": <int|null>,
        "bytes": <int>,             # frames.f32 + frames.json + track.csv + perf.csv
        "mtime": <epoch s>,         # newest of the run's data files; the page re-fetches a run when this changes
        "data_time": <epoch s>,     # age of the data for display: the log's mtime if there is a log, else frames.f32's
        "perf": <bool>,             # perf.csv exists
        "commit": "<hash>"|null,    # from the BANNER line (commit=<hex> or git=<hex>), if present
        "banner": "<BANNER text>"|null }
    ] }
"""
import argparse, datetime, json, math, os, re, sys, time

END_RE = re.compile(r"^(={3,} EXIT|DONE\b|FINISHED\b|END\b|RUN COMPLETE)", re.M)
STEP_RE = re.compile(r"^STEP\s+(\d+) t=(\S+) dt=(\S+) mode=(\S+) nit=(\d+) err=(\S+) rejN=(\d+) rejE=(\d+) rho_c=(\S+) T_c=(\S+)"
                     r"(?: max\|u\|=\S+)? wall=(\S+?)s?\s*$", re.M)
RESTART_RE = re.compile(r"^RESTART .*? step=(\d+)", re.M)
PERF_HEADER = "step,t_s,dt_s,wall_s,mode,newton_iters,err_est,rej_newton,rej_err,rho_c,T_c,time_lo_s"


def finite(x):
    return x if isinstance(x, (int, float)) and math.isfinite(x) else None


def read_head(path, n=32768):
    with open(path, "r", errors="replace") as f:
        return f.read(n)


def read_tail(path, n=131072):
    with open(path, "rb") as f:
        f.seek(0, 2); size = f.tell(); f.seek(max(0, size - n))
        return f.read().decode("utf-8", "replace")


def perf_from_log(log, out):
    """Rows of perf.csv from the STEP lines of the whole log; a RESTART to step S removes the rows with step > S."""
    rows = {}
    with open(log, "r", errors="replace") as f:
        for line in f:
            if line.startswith("RESTART"):
                m = RESTART_RE.match(line)
                if m:
                    s = int(m.group(1)); rows = {k: v for k, v in rows.items() if k <= s}
            elif line.startswith("STEP"):
                m = STEP_RE.match(line.rstrip("\n"))
                if m:
                    g = m.groups(); rows[int(g[0])] = g
    if not rows:
        return 0
    with open(out + ".tmp", "w") as f:
        print(PERF_HEADER, file=f)
        for s in sorted(rows):
            g = rows[s]
            print(",".join([g[0], g[1], g[2], g[10], g[3], g[4], g[5], g[6], g[7], g[8], g[9], "0"]), file=f)
    os.replace(out + ".tmp", out)
    return len(rows)


def scan_run(root, name, log, label, running_age, now, want_perf):
    d = os.path.join(root, name)
    fj = os.path.join(d, "frames.json")
    with open(fj) as f:
        meta = json.load(f)
    fr = meta.get("frames", [])
    sc = meta.get("scalars", [])
    last = dict(zip(sc, fr[-1]["s"])) if fr else {}
    files = [os.path.join(d, x) for x in ("frames.f32", "frames.json", "track.csv", "perf.csv")]
    files = [x for x in files if os.path.exists(x)]
    f32_path = os.path.join(d, "frames.f32")
    f32_stat = os.stat(f32_path) if os.path.exists(f32_path) else None
    f32_bytes = f32_stat.st_size if f32_stat else 0
    stats = [os.stat(x) for x in files]
    total_bytes = sum(s.st_size for s in stats)
    max_mtime_ns = max((s.st_mtime_ns for s in stats), default=0)
    e = dict(name=name, label=None, status="stopped", step=None, t_yr=finite(last.get("t_yr")), log_step=None, log_t_s=None,
             wall_s=None, frames=len(fr), nz=None, ng=None, bytes=total_bytes,
             mtime=int(max((s.st_mtime for s in stats), default=0)),
             version=f"{max_mtime_ns}:{total_bytes}:{len(fr)}",
             binary_version=f"{f32_stat.st_size}:{f32_stat.st_mtime_ns}" if f32_stat else None,
             sparse_profiles=bool(len(fr) > 96 or f32_bytes > 12_000_000),
             data_time=None, perf=False, commit=None, banner=None)
    if last.get("step") is not None:
        e["step"] = int(last["step"])
    if last.get("nz") is not None:
        e["nz"] = int(last["nz"])
    ng = sum(1 for k, _ in meta.get("fields", []) if re.fullmatch(r"L_\d+", k))
    e["ng"] = ng or None
    age = now - os.path.getmtime(os.path.join(d, "frames.f32")) if os.path.exists(os.path.join(d, "frames.f32")) else 1e30
    if log and os.path.exists(log):
        head, tail = read_head(log), read_tail(log)
        m = re.search(r"^BANNER (.*)$", head, re.M)
        if m:
            e["banner"] = m.group(1).strip()
            c = re.search(r"\b(?:commit|git)=([0-9a-fA-F]{7,40})", e["banner"])
            e["commit"] = c.group(1) if c else None
        steps = STEP_RE.findall(tail)
        if steps:
            g = steps[-1]; e["log_step"] = int(g[0]); e["log_t_s"] = finite(float(g[1])); e["wall_s"] = finite(float(g[10]))
        age = now - os.path.getmtime(log)
        ended = END_RE.search(tail) is not None
        e["status"] = "stopped" if ended or age > running_age else "running"
        if want_perf and not os.path.exists(os.path.join(d, "perf.csv")):
            if perf_from_log(log, os.path.join(d, "perf.csv")) > 0:
                e["bytes"] += os.path.getsize(os.path.join(d, "perf.csv"))
    else:
        e["status"] = "running" if age < running_age else "stopped"
    e["data_time"] = int(os.path.getmtime(log)) if log and os.path.exists(log) else int(os.path.getmtime(os.path.join(d, "frames.f32")))
    e["perf"] = os.path.exists(os.path.join(d, "perf.csv"))
    if e["perf"]:
        e["mtime"] = max(e["mtime"], int(os.path.getmtime(os.path.join(d, "perf.csv"))))
    summ = e["banner"].replace("Titan v2 production run", "").strip() if e["banner"] else ""
    summ = re.sub(r"\boutdir=\S+", "", summ).strip()
    e["label"] = label or (name + (" · " + summ if summ else ""))
    return e


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("dataroot")
    ap.add_argument("--log", action="append", default=[], metavar="NAME=PATH")
    ap.add_argument("--label", action="append", default=[], metavar="NAME=TEXT")
    ap.add_argument("--running-age", type=float, default=3600.0)
    ap.add_argument("--out", default=None, help="default <dataroot>/runs.json")
    ap.add_argument("--no-perf-from-log", action="store_true")
    a = ap.parse_args()
    logs = dict(x.split("=", 1) for x in a.log)
    labels = dict(x.split("=", 1) for x in a.label)
    now = time.time(); runs = []
    for name in sorted(os.listdir(a.dataroot)):
        d = os.path.join(a.dataroot, name)
        if not os.path.isfile(os.path.join(d, "frames.json")):
            continue
        log = logs.get(name) or (os.path.join(d, "run.log") if os.path.exists(os.path.join(d, "run.log")) else None)
        try:
            runs.append(scan_run(a.dataroot, name, log, labels.get(name), a.running_age, now, not a.no_perf_from_log))
        except Exception as ex:
            print("skip %s: %s" % (name, ex), file=sys.stderr)
    runs.sort(key=lambda e: (e["status"] != "running", -e["mtime"]))
    doc = dict(schema=2, updated=int(now), updated_iso=datetime.datetime.fromtimestamp(now).astimezone().isoformat(timespec="seconds"), runs=runs)
    out = a.out or os.path.join(a.dataroot, "runs.json")
    with open(out + ".tmp", "w") as f:
        json.dump(doc, f, ensure_ascii=False, indent=1, allow_nan=False)
    os.replace(out + ".tmp", out)
    for e in runs:
        print("%-10s %-8s frames=%-3d step=%s log_step=%s bytes=%d" % (e["name"], e["status"], e["frames"], e["step"], e["log_step"], e["bytes"]))


if __name__ == "__main__":
    main()
