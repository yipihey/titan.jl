"""Check a coupled cloud served by Titan against the original local files.

python3 -B scripts/explorer/verify.py URL run27 RUN [--ir-replay PREFIX AUDIT] [--depth-replay PREFIX AUDIT]
Requires diagnostics and profiles at the initial checkpoint and every subsequent step.
Direct Julia output has no source provenance. Its provenance_id is null.
No run data is uploaded. The URL is the explorer root, including any mount path.
"""
import argparse
import csv
from collections import defaultdict
from contextlib import nullcontext
from fractions import Fraction
import hashlib
import json
import math
from pathlib import Path
import struct
import sys
from urllib.parse import urlsplit
from urllib.request import urlopen

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import central_h2_budget as tracer
from explorer_profiles import line_fields
from cloud_prefix import STAGES

SOLVER = ("newton", "gmres", "error_estimate", "rejected_newton", "rejected_error")


def midpoint_columns(stats, attempts):
    """Only a complete series of TR checks identifies the first proposal."""
    if (stats["mode"]!="trbdf2" or int(stats["rejected_newton"]) or
            not int(stats["rejected_error"]) or len(attempts)!=1+int(stats["rejected_error"])):
        return None,None
    dt = [float(r["dt_s"]) for r in attempts]
    if (dt[-1]!=float(stats["dt_s"]) or attempts[-1]["retry"]!="false"
            or not all(0<t<math.inf for t in dt) or any(a<=b for a,b in zip(dt,dt[1:]))):
        raise ValueError("Invalid TR durations")
    retries = 0
    for i,r in enumerate(attempts,1):
        f,limit = float(r["fraction"]),float(r["limit"])
        if (int(r["check"])!=i or not 0<=f<math.inf or not 0<limit<math.inf or
                r["retry"]!=str(f>limit).lower()):
            raise ValueError("Invalid midpoint rejection")
        retries += f>limit
    return dt[0],retries


ENERGY = ("dE_tot", "flux_work", "src_net", "imbalance", "rel_imbalance",
          "h2_escaped_erg", "h2_held_erg")
TOTALS = ("cumulative_imbalance_erg", "cumulative_abs_h2_erg", "imbalance_per_h2")
RADIATION = ("centre_group1_erg","signed_erg","absolute_erg",
             "shell","group","relative","gross_erg","energy_erg")


def number(text):
    value = float(text)
    return value if math.isfinite(value) else None


def record(rows, step):
    row = next(rows, None)
    if not row or float(row["step"]) != step:
        raise ValueError(f"Expected history at step {step}")
    return row


def check_stage_energy(stats, budget, parts):
    """Reproduce the solver's Float64 quadrature, including one-stage fallback."""
    mode = stats["mode"]
    if mode not in STAGES or set(parts)!=set(STAGES[mode]):
        raise ValueError(f"Unexpected H₂ stages at step {stats['step']}")
    for kind in ("held", "escaped"):
        field = kind + "_erg_s"
        powers = [float(parts[label][field]) for label in STAGES[mode]]
        energy = tracer.integrate_powers(mode,float(stats["dt_s"]),powers)
        if energy != float(budget["h2_"+kind+"_erg"]):
            raise ValueError(f"H₂ {kind} stage energy mismatch at step {stats['step']}")


def replay_values(root, meta, entry, replay, kind="ir"):
    from cloud_prefix import pinned_provenance
    from explorer.serve import ir_fields, depth_fields
    depth = kind=="depth"
    digest = tracer.file_digest(replay[1]) if replay else None
    if meta.get(kind+"_replay_id") != digest or entry.get(kind+"_replay_id") != digest:
        raise ValueError("Scalar replay identity differs")
    if not replay:
        return [], {}
    manifest, audit = replay
    pin = tracer.file_digest(manifest)
    rows = {}
    with audit.open() as source:
        reader = csv.DictReader(source)
        fields = (depth_fields if depth else ir_fields)(reader.fieldnames or [])
        for step, row in enumerate(reader,0 if depth else 1):
            if int(row["step"]) != step or row["prefix_sha256"] != pin:
                raise ValueError("Scalar replay prefix or step differs")
            clock = tuple(float(row[k]) for k in ("time_s","time_lo_s","dt_s"))
            values = [float(row[k]) for k in fields]
            if not all(map(math.isfinite,clock+tuple(values))):
                raise ValueError("Nonfinite scalar replay")
            rows[step] = (clock, values)
    if not rows or max(rows)>entry["step"]:
        raise ValueError("Scalar replay outside published frames")
    pinned_provenance(root,manifest,range(max(rows)+1))
    return [kind+"_replay_"+key for key in fields], rows


def check_index(root, meta, entry, tracer_path=None, ir_replay=None, depth_replay=None):
    local = json.loads((root / "export/frames.json").read_bytes())
    names = local["scalars"]
    frames = meta["frames"]
    if not frames or len(local["frames"]) < len(frames) or meta["fields"] != local["fields"]:
        raise ValueError("Index or field definitions differ")
    origin = local["frames"][0]["s"][names.index("step")]
    if (origin != int(origin) or origin < 0 or len(frames) != entry["frames"] or
            entry["step"] != origin+len(frames)-1):
        raise ValueError("Expected every frame from the initial checkpoint")
    offset = 0
    drift = escaped = Fraction(0)
    stages = root / "h2_stages.csv"
    radiation = root / "radiation_budget.csv"
    identity = tracer.file_digest(tracer_path) if tracer_path else None
    if entry.get("tracer_replay_id")!=identity or meta.get("tracer_replay_id")!=identity:
        raise ValueError("Central H₂ replay identity differs")
    central = tracer_path or root/"central_h2.csv"
    solver, energy = root / "solver.csv", root / "conservation.csv"
    # Before the first accepted step, Julia publishes the initial snapshot
    # without any step ledgers. A partial ledger set is never this case.
    initial_only = len(frames) == 1 and not any(
        path.exists() for path in (solver, energy, stages, radiation))
    with ((root / "diagnostics.csv").open() as diag,
          (nullcontext(()) if initial_only else solver.open()) as stats_file,
          (nullcontext(()) if initial_only else energy.open()) as energy_file,
          (stages.open() if stages.exists() else nullcontext()) as source,
          (radiation.open() if radiation.exists() else nullcontext()) as continuum):
        diagnostics, iterations, balances = map(csv.DictReader, (diag, stats_file, energy_file))
        counters = ("h2_transfers","h2_reuses") if "h2_transfers" in (iterations.fieldnames or ()) else ()
        lines = csv.DictReader(source) if source else None
        fields = line_fields(lines.fieldnames if lines else None)
        extra = [f"h2_{stage}_{k}" for stage in ("midpoint","endpoint") for k in fields] if lines else []
        columns = [] if initial_only else list(SOLVER + counters + ENERGY + TOTALS) + extra
        checks = defaultdict(list)
        midpoint = root/"radiation_midpoints.csv"
        if not initial_only and midpoint.is_file():
            columns.extend(("tr_first_dt_s","tr_midpoint_retries"))
            with midpoint.open() as stream:
                for part in csv.DictReader(line for line in stream if line.endswith("\n")):
                    checks[int(part["step"])].append(part)
        records = csv.DictReader(continuum) if continuum else None
        if records:
            columns.extend("radiation_"+k for k in RADIATION)
        budgets = None
        if central.exists():
            columns.extend("tracer_"+k for k in tracer.FIELDS)
            budgets = {r["step"]:r for r in tracer.verified(root,central)}
            if tracer_path and not all(origin < step <= entry["step"] for step in budgets):
                raise ValueError("Central H₂ replay extends beyond published frames")
        histories = [replay_values(root,meta,entry,replay,kind)
                     for kind,replay in (("ir",ir_replay),("depth",depth_replay))]
        if any(rows for _,rows in histories) and origin != 0:
            raise ValueError("Expected replay from step zero")
        if meta["scalars"] != names + columns + [k for fields,_ in histories for k in fields]:
            raise ValueError("Unexpected diagnostic columns")
        for i, frame in enumerate(frames):
            step = int(origin) + i
            source = local["frames"][i]
            if (source["off"] != offset or frame["off"] != offset
                    or frame["n"] != source["n"] or frame["n"] <= 0):
                raise ValueError(f"Invalid profile layout at step {step}")
            offset += 4 * frame["n"] * len(meta["fields"])
            row = record(diagnostics, step)
            expected = [number(row[k]) for k in names]
            if expected != source["s"]:
                raise ValueError(f"Local diagnostics and index differ at step {step}")
            if i:
                stats, budget = record(iterations, step), record(balances, step)
                for key in ("time_s", "dt_s", "time_lo_s"):
                    if key == "time_lo_s" and key not in stats and key not in row:
                        continue
                    if float(stats[key]) != float(row[key]):
                        raise ValueError(f"Solver clock differs at step {step}")
                expected.extend(number(stats[k]) for k in SOLVER + counters)
                expected.extend(number(budget[k]) for k in ENERGY)
                # Exact sums of the CSV decimals, independent of server arithmetic.
                drift += Fraction(budget["imbalance"])
                escaped += abs(Fraction(budget["h2_escaped_erg"]))
                expected.extend((float(drift), float(escaped), float(drift/escaped) if escaped else None))
                if lines:
                    parts = {}
                    if stats["mode"] != "trbdf2":
                        expected.extend([None] * len(fields))
                    for stage in (("midpoint","endpoint") if stats["mode"] == "trbdf2" else ("endpoint",)):
                        part = record(lines, step)
                        if part["stage"] != stage:
                            raise ValueError(f"Expected {stage} at step {step}")
                        parts[stage] = part
                        expected.extend(number(part[k]) for k in fields)
                    check_stage_energy(stats, budget, parts)
                if "tr_first_dt_s" in columns:
                    expected.extend(midpoint_columns(stats,checks[step]))
                if records:
                    r = record(records,step)
                    if float(r["dt_s"]) != float(stats["dt_s"]):
                        raise ValueError(f"Radiation duration differs at step {step}")
                    expected.extend(number(r[k]) if r[k]!="missing" else None for k in RADIATION)
                if budgets is not None:
                    if not tracer_path and step not in budgets:
                        raise ValueError(f"Missing central H₂ budget at step {step}")
                    expected.extend(budgets.get(step,{}).get(k) for k in tracer.FIELDS)
            else:
                expected.extend([None] * len(columns))
            for replay_names,comparisons in histories:
                if step in comparisons:
                    clock, values = comparisons[step]
                    if clock != tuple(float(row[k]) for k in ("time_s","time_lo_s","dt_s")):
                        raise ValueError(f"Replay clock differs at step {step}")
                    expected.extend(values)
                else:
                    expected.extend([None] * len(replay_names))
            for key, actual, value in zip(meta["scalars"], frame["s"], expected, strict=True):
                if actual != value:
                    raise ValueError(f"Served {key} differs at step {step}")
    return offset


def check_cloud_frame(scalars, fields, state, clock):
    """Reconstruct selected fixed-grid primordial fields at publication precision."""
    from cloud_chemistry import M_H
    from cloud_centre import M_SUN
    from compare_cloud_forces import R_SUN
    step = scalars["step"]
    if clock != (scalars["time_s"],scalars.get("time_lo_s",0)):
        raise ValueError(f"Checkpoint clock differs at step {step}")
    # The log10 implementations can differ in the final binary64 bit.
    logn = math.log10(state["rho"][0]/M_H)
    if (scalars["T_c"]!=state["T"][0] or
            not math.isclose(scalars["logn_c"],logn,rel_tol=0.,abs_tol=math.ulp(logn))):
        raise ValueError(f"Central state differs at step {step}")
    record = struct.Struct(f"<{len(state['T'])}f")
    def compare(name, values):
        if record.pack(*values)!=fields.get(name):
            raise ValueError(f"Checkpoint differs in {name} at step {step}")
    compare("logT",map(math.log10,state["T"]))
    compare("logrho",map(math.log10,state["rho"]))
    compare("logr_o",(math.log10(r/R_SUN) for r in state["r"][1:]))
    compare("logm_o",(math.log10(m/M_SUN) for m in state["m"][1:]))
    for i,name in enumerate(("xHp","xH2","xHep","xHepp","xDp","xHD"),1):
        compare(name,state[f"x_chem_{i}"])
    # The first seven NucNet species use molar abundances Y = X/A.
    # Legacy exports may omit the complete set of mass fraction fields.
    isotopes = (("H",1),("D",2),("He3",3),("He4",4),("C",12),("N",14),("O",16))
    for i,(symbol,mass) in enumerate(isotopes,1):
        if "logX"+symbol in fields:
            abundance = state[f"Y_nuc_{i}"]
            compare("logX"+symbol,(math.log10(mass*y) if y>0 else math.nan for y in abundance))


def frame_columns(fields, n, data):
    """Read field-major Float32 columns without copying the frame."""
    width = 4*n
    if n <= 0 or len(data) != width*len(fields):
        raise ValueError("Invalid frame size")
    raw = memoryview(data)
    return {k:raw[j*width:(j+1)*width] for j,(k,_) in enumerate(fields)}


def check_profiles(root, stream, size, *, meta=None, checkpoints=None):
    with (root / "export/frames.f32").open("rb") as local:
        def matched_bytes(n):
            offset = local.tell()
            data = stream.read(n)
            if len(data)!=n or data!=local.read(n):
                raise ValueError(f"Profile mismatch in chunk starting at byte {offset}")
            return data

        def advance_to(offset):
            while local.tell()<offset:
                matched_bytes(min(offset-local.tell(),1<<20))

        if checkpoints is not None:
            from compare_cloud_states import read
            first,last = checkpoints
            keys = meta["scalars"]
            origin = int(meta["frames"][0]["s"][keys.index("step")])
            if not origin<=first<=last<origin+len(meta["frames"]):
                raise ValueError("Checkpoint range outside published frames")
            advance_to(meta["frames"][first-origin]["off"])
            for step in range(first,last+1):
                frame = meta["frames"][step-origin]
                scalars = dict(zip(keys,frame["s"],strict=True))
                n = 4*frame["n"]
                fields = frame_columns(meta["fields"],frame["n"],matched_bytes(n*len(meta["fields"])))
                _,clock,state = read(root/f"ck/ck_{step:09d}.h5",precise=True)
                check_cloud_frame(scalars,fields,state,clock)
        advance_to(size)
        if stream.read(1):
            raise ValueError("Profile bytes beyond published frames")


def verify(url, name, root, tracer_path=None, ir_replay=None, depth_replay=None, checkpoints=None):
    base = urlsplit(url)._replace(query="", fragment="").geturl().rstrip("/") + "/data/"
    with urlopen(base + "runs.json", timeout=30) as response:
        entry, = [r for r in json.load(response)["runs"] if r["name"] == name]
    source = root / "provenance.json"
    digest = hashlib.sha256(source.read_bytes()).hexdigest() if source.is_file() else None
    if entry.get("provenance_id") != digest or (digest is None and not entry.get("julia_output")):
        raise ValueError("Different run provenance")

    def fetch(key):
        return urlopen(f"{base}{name}/{key}?v={entry['version']}", timeout=30)

    with fetch("frames.json") as response:
        meta = json.load(response)
        size = check_index(root, meta, entry, tracer_path, ir_replay, depth_replay)
    with fetch("frames.f32") as response:
        check_profiles(root, response, size, meta=meta, checkpoints=checkpoints)
    result = dict(run=name, frames=entry["frames"], profile_bytes=size,
                  provenance_id=digest, version=entry["version"])
    if checkpoints is not None:
        result["checkpoint_interval"] = list(checkpoints)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("url")
    parser.add_argument("name")
    parser.add_argument("root", type=Path)
    parser.add_argument("--checkpoints",type=int,nargs=2,metavar=("FIRST","LAST"),
                        help="Verify central scalars, radii, enclosed mass, density, temperature and six species "
                             "in this inclusive range against primordial cloud HDF5 checkpoints")
    parser.add_argument("--ir-replay", nargs=2, type=Path, metavar=("PREFIX","AUDIT"))
    parser.add_argument("--depth-replay", nargs=2, type=Path, metavar=("PREFIX","AUDIT"))
    parser.add_argument("--tracer", dest="tracer_path", type=Path,
                        help="Central H₂ stage file from a separate replay")
    print(json.dumps(verify(**vars(parser.parse_args())), indent=2))
