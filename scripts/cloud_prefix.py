"""Check or extend a coupled cloud history with a snapshot and checkpoint at every step.

Requires Python 3.11+ and h5dump. Run from a separate directory from the
simulation. The output records digests, not copies of the checkpoint files.
"""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import re
import subprocess
import tempfile
import tomllib

INPUTS = ("Manifest.toml", "config.toml", "boundary.toml", "provenance.json")
STAGES = {"trbdf2": ("midpoint", "endpoint"), "be": ("endpoint",), "be_fallback": ("endpoint",)}


def file_digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream,"sha256").hexdigest()


def continuation_step(root,child):
    """Require identical solver, inputs and all checkpoint datasets at the join."""
    parent = json.loads((root/"provenance.json").read_text())
    meta = json.loads((child/"provenance.json").read_text())
    if (meta["args"][0]!="branch" or
            meta["parent_provenance_sha256"]!=file_digest(root/"provenance.json") or
            any(meta[k]!=parent[k] for k in ("git","files"))):
        raise ValueError("Different parent or solver")
    for name in ("config.toml","boundary.toml","Manifest.toml","changes.patch"):
        if file_digest(root/name)!=file_digest(child/name):
            raise ValueError(f"Different continuation input {name}")
    record = meta["parent"]
    step = record["step"]
    name = f"ck_{step:09d}.h5"
    if step<0 or record["file"]!=name or any(
            file_digest(base/"ck"/name)!=record["sha256"] for base in (root,child/"parent")):
        raise ValueError("Changed parent checkpoint")
    # Writing the HDF5 container again can change timestamps. Check every
    # dataset and attribute including angular history and controller state.
    if subprocess.run(["h5diff","-q",root/"ck"/name,child/"ck"/name]).returncode:
        raise ValueError("Continuation checkpoint differs from its parent")
    return step


def pinned_provenance(root,manifest,steps):
    """Only check generated filenames, never paths supplied by the manifest."""
    pinned = {}
    for line in manifest.read_text().splitlines():
        sha, name = line.split("  ",1)
        if name in pinned:
            raise ValueError("Duplicate pinned file")
        pinned[name] = sha
    names = list(INPUTS)
    names.extend(f"ck/ck_{k:09d}.h5" for k in sorted(steps))
    for name in names:
        if (root/name).is_symlink() or file_digest(root/name) != pinned.get(name):
            raise ValueError("Replay input differs from pinned "+name)
    return pinned["provenance.json"]


def history(path, expected):
    """Read exactly the requested records, ignoring even a partial following row."""
    with path.open(newline="") as f:
        lines = [f.readline()]
        keys = next(csv.reader(lines))
        rows = []
        for step, stage in expected:
            line = f.readline()
            if not line.endswith("\n"):
                raise ValueError(f"Incomplete {path.name} at step {step}")
            row = dict(zip(keys, next(csv.reader([line])), strict=True))
            if float(row["step"]) != step or row.get("stage") != stage:
                raise ValueError(f"Expected {path.name} step {step} stage {stage}")
            lines.append(line)
            rows.append(row)
    return "".join(lines).encode(), rows


def curvature(row):
    """Check a TR-BDF2 peak against the three recorded stage coordinates."""
    family = row["family"]
    weight,scale,rtol,value = (float(row[k]) for k in ("weight","scale","rtol","value"))
    coords = [float(row[k]) for k in ("before","mid","after")]
    linear = family in ("u","w")
    if not (family in ("T","rho","u","w","x","y","E") and
            all(map(math.isfinite,[weight,scale,rtol,value,*coords])) and
            0<=weight<=1 and scale>=0 and (not linear or scale>0) and rtol>0 and value>=0):
        raise ValueError("Invalid curvature term")
    a,b,c = coords if linear else (math.log(x+scale) for x in coords)
    gamma = 2-math.sqrt(2.)
    left,right = 1/gamma,1/(1-gamma)
    factor = weight*((1-gamma)/3)
    denom = rtol*scale if linear else rtol
    result = factor*abs((c-b)*right-(b-a)*left)/denom
    # Allow two ulps per log across math libraries, propagated through
    # the divided differences, plus rounding in the final arithmetic.
    uncertainty = 0 if linear else 2*factor/denom*(
        left*math.ulp(a)+(left+right)*math.ulp(b)+right*math.ulp(c))
    if not math.isfinite(result) or abs(result-value)>uncertainty+8*math.ulp(result):
        raise ValueError("Curvature disagrees with stage values")


def check_estimates(rows,solver):
    """Validate completed time checks. Stage failures can omit a check."""
    previous = math.inf
    for i,row in enumerate(rows,1):
        curvature(row)
        dt,limit = float(row["dt_s"]),float(row["limit"])
        passed = float(row["value"])<=limit
        face = row["family"] in ("u","w")
        index = int(row["component"])
        if not (int(row["check"])==i and 0<dt<previous and 0<limit<math.inf and
                int(row["k"])>=1+face and index>=0 and
                (index>0)==(row["family"] in ("E","x","y")) and
                row["accepted"]==str(passed).lower() and
                passed==(solver["mode"]=="trbdf2" and i==len(rows))):
            raise ValueError("Invalid time error check")
        previous = dt
    if solver["mode"]=="trbdf2" and (not rows or previous!=float(solver["dt_s"]) or
            float(rows[-1]["value"])!=float(solver["error_estimate"])):
        raise ValueError("Time error does not match accepted step")
    if len(rows)-(solver["mode"]=="trbdf2")>int(solver["rejected_error"]):
        raise ValueError("Excess time rejections")


def error_history(path,accepted):
    with path.open(newline="") as stream:
        lines = [stream.readline()]
        keys = next(csv.reader(lines))
        by_step = {step:[] for step in accepted}
        previous,stop = min(accepted),max(accepted)
        for line in stream:
            if not line.endswith("\n"):
                break
            row = dict(zip(keys,next(csv.reader([line])),strict=True))
            step = int(row["step"])
            if step>stop:
                break
            if step<previous or step not in by_step:
                raise ValueError("Unordered time error checks")
            previous = step
            by_step[step].append(row)
            lines.append(line)
    for k,rows in by_step.items():
        check_estimates(rows,accepted[k])
    return "".join(lines).encode()


def midpoint_history(path, accepted):
    """A step can have several TR checks before success or a BE fallback."""
    with path.open(newline="") as stream:
        lines = [stream.readline()]
        keys = next(csv.reader(lines))
        detailed = {"tr_dt","shell","group","erg","acoustic"}
        if detailed.intersection(keys) and not detailed.issubset(keys):
            raise ValueError("Incomplete radiation midpoint columns")
        last = {}
        stop = max(accepted)
        for line in stream:
            # A concurrent writer may be halfway through the next record.
            if not line.endswith("\n"):
                break
            row = dict(zip(keys, next(csv.reader([line])), strict=True))
            step = int(row["step"])
            if step > stop:
                break
            if step not in accepted or (last and step < next(reversed(last))):
                raise ValueError("Out-of-order radiation midpoint")
            expected = int(last[step]["check"])+1 if step in last else 1
            dt,ratio,limit = (float(row[k]) for k in ("dt_s","fraction","limit"))
            if not (0<dt<math.inf and ratio>=0 and 0<limit<math.inf):
                raise ValueError(f"Invalid radiation scale at step {step}")
            if "tr_dt" in row:
                erg,scale = float(row["erg"]),float(row["acoustic"])
                # The solver records +Inf for a failed local evaluation.
                # Preserve that evidence only with an infinite fraction and retry.
                invalid = erg==ratio==math.inf
                if (float(row["tr_dt"])!=(2-math.sqrt(2))*dt or int(row["shell"])<1
                        or int(row["group"])<0 or (erg>0 and int(row["group"])<2)
                        or not (invalid or (0<scale<math.inf and 0<=erg<math.inf and ratio==erg/scale))):
                    raise ValueError(f"Inconsistent radiation midpoint at step {step}")
            passed = ratio <= limit
            if int(row["check"]) != expected or row["retry"] != str(not passed).lower():
                raise ValueError(f"Inconsistent radiation check at step {step}")
            last[step] = row
            lines.append(line)
    for step, result in accepted.items():
        if result["mode"] == "trbdf2":
            check = last.get(step)
            if (not check or check["retry"] != "false" or
                    float(check["dt_s"]) != float(result["dt_s"])):
                raise ValueError(f"Missing accepted radiation midpoint at step {step}")
    return "".join(lines).encode()


def attributes(path, *names):
    args = ["h5dump", "-y", "-m", "%.17g"]
    for name in names:
        args.extend(("-a",name))
    text = subprocess.check_output([*args,path], text=True)
    values = re.findall(r"DATA \{\s*(\S+)\s*\}", text)
    if len(values) != len(names):
        raise ValueError("Missing scalar checkpoint attribute")
    return values


def performance_clock(row):
    """Explorer perf.csv used one time word before compensated clocks."""
    return float(row["t_s"]), float(row.get("time_lo_s",0))


def clock(path, *, precise=False):
    names = ["/meta/step","/meta/time","/meta/dt"]
    if precise:
        names.append("/meta/time_lo")
    step, *parts = attributes(path,*names)
    return (int(step), *map(float,parts))


def time_sum(a,b):
    """TwoSum, with the same separate roundings as solver/TargetTime.jl."""
    hi = a+b
    v = hi-a
    return hi,(a-(hi-v))+(b-v)


def clock_after(previous,dt):
    hi,error = time_sum(previous[0],dt)
    return time_sum(hi,error+previous[1])


def valid_advance(previous, current, dt):
    t, lo = previous
    end, tail = current
    if not previous < current or end + tail != end:
        return False
    # Reproduce each rounding separately. A requested output may discard
    # only the rounding of its final duration, never a tick at the epoch.
    hi,error = clock_after(previous,dt)
    return hi == end and (tail == error or (tail == 0 and math.fsum((end,-t,-lo)) == dt))


def collect(run, stop, *, input_files=INPUTS, start=0):
    # latest.toml is published after the ledger, snapshots and checkpoint.
    latest = tomllib.loads((run/"latest.toml").read_text())
    if not 0 <= start < stop <= latest["step"]:
        raise ValueError(f"Requested step {stop} outside committed history")
    out = {}
    steps = range(start+1, stop+1)
    out["solver.csv"], solver = history(run/"solver.csv", ((i,None) for i in steps))
    out["conservation.csv"], _ = history(run/"conservation.csv", ((i,None) for i in steps))
    out["diagnostics.csv"], diag = history(run/"diagnostics.csv", ((i,None) for i in range(start,stop+1)))
    accepted_by_step = dict(zip(steps,solver,strict=True))
    midpoints = run/"radiation_midpoints.csv"
    if midpoints.is_file():
        out[midpoints.name] = midpoint_history(midpoints,accepted_by_step)
    estimates = run/"step_errors.csv"
    if estimates.is_file():
        out[estimates.name] = error_history(estimates,accepted_by_step)
    stages = [(i,label) for i,row in accepted_by_step.items() for label in STAGES[row["mode"]]]
    out["h2_stages.csv"], _ = history(run/"h2_stages.csv", stages)
    central = run/"central_h2.csv"
    if central.is_file():
        out[central.name], rows = history(central, stages)
        for (i,_),row in zip(stages,rows,strict=True):
            if any(float(row[k])!=float(accepted_by_step[i][k]) for k in ("time_s","dt_s")):
                raise ValueError(f"Inconsistent central H₂ clock at step {i}")
    radiation = run/"radiation_budget.csv"
    if radiation.is_file():
        out[radiation.name], budgets = history(radiation, ((i,None) for i in steps))
        for row,accepted in zip(budgets,solver,strict=True):
            if float(row["dt_s"]) != float(accepted["dt_s"]):
                raise ValueError(f"Inconsistent radiation duration at step {row['step']}")
    hashes = []

    def record(name):
        digest = file_digest(run/name)
        hashes.append(f"{digest}  {name}\n")
        return digest

    for name in input_files:
        record(name)
    precise = "time_lo_s" in diag[0]
    if precise != ("time_lo_s" in solver[0]):
        raise ValueError("Inconsistent solver clock schema")
    for i, row in enumerate(diag,start):
        t, dt = float(row["time_s"]), float(row["dt_s"])
        path = f"ck/ck_{i:09d}.h5"
        lo = float(row.get("time_lo_s",0))
        saved = clock(run/path,precise=True) if precise else (*clock(run/path),0.)
        if not math.isfinite(t) or t+lo != t or not 0 < dt < math.inf or saved != (i,t,dt,lo):
            raise ValueError(f"Invalid or inconsistent checkpoint clock at {i}")
        if i>start:
            accepted = accepted_by_step[i]
            advance = valid_advance(previous,(t,lo),dt) if precise else previous[0] < t == previous[0]+dt
            if (float(accepted["time_s"]) != t or float(accepted["dt_s"]) != dt
                    or float(accepted.get("time_lo_s",0)) != lo or not advance):
                raise ValueError(f"Inconsistent solver clock at {i}")
        previous = t,lo
        digest = record(path)
        if i == latest["step"] and digest != latest["sha256"]:
            raise ValueError("Latest checkpoint digest mismatch")
    out["prefix.sha256"] = "".join(hashes).encode()
    return out


def recorded_span(out, minimum):
    """Read contiguous absolute checkpoint numbers, including a possible branch point."""
    lines = (out/"prefix.sha256").read_text().splitlines()
    pattern = re.compile(r"[0-9a-f]{64}  ck/ck_([0-9]{9,})\.h5")
    first = last = None
    for line in lines:
        match = pattern.fullmatch(line)
        if first is None and not match and "  ck/" not in line:
            continue
        if not match or (last is not None and int(match[1])!=last+1):
            raise ValueError("Expected consecutive checkpoint digests")
        last = int(match[1])
        if first is None:
            first = last
    if last is None or not 1 <= minimum <= last:
        raise ValueError(f"Expected a recorded checkpoint at or beyond step {minimum}")
    return first,last


def recorded_stop(out, minimum):
    return recorded_span(out,minimum)[1]


def publish(out, files, extend):
    # Compare *all* retained bytes before replacing any file. Never allow
    # an older request, a changed input or another run to rewrite a prefix.
    for name in ("radiation_budget.csv","radiation_midpoints.csv","central_h2.csv"):
        if (out/name).exists() and name not in files:
            raise ValueError(f"Missing retained {name}")
    for name, data in files.items():
        path = out/name
        old = path.read_bytes() if path.exists() or not extend else b""
        if old != data and not (extend and data.startswith(old)):
            raise ValueError(f"History mismatch in {name}")
    if extend:
        out.mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(dir=out) as tmp:
            for name, data in files.items():
                (Path(tmp)/name).write_bytes(data)
            for name in files:
                (Path(tmp)/name).replace(out/name)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path)
    parser.add_argument("stop", type=int)
    parser.add_argument("out", type=Path)
    parser.add_argument("--parent",type=Path,
                        help="Verify a continuation against this parent and use absolute step numbers.")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--at-least",action="store_true",
                      help="Verify the entire record, requiring at least STOP steps.")
    mode.add_argument("--extend", action="store_true", help="Create or extend the record. Default is verification only.")
    args = parser.parse_args()
    if any(run.resolve() in (args.out.resolve(), *args.out.resolve().parents)
           for run in (args.run,args.parent) if run):
        parser.error("Keep the record outside the managed run")
    stop = recorded_stop(args.out,args.stop) if args.at_least else args.stop
    start = continuation_step(args.parent,args.run) if args.parent else 0
    publish(args.out, collect(args.run, stop, start=start), args.extend)
    print(f"Verified through step {stop} ({stop-start+1} checkpoints)")
