"""Read-only loopback adapter for explicitly selected Titan runs."""
import csv
import gzip
from decimal import Decimal
import hashlib
from itertools import groupby
import json
import io
import math
import sys
import secrets
import subprocess
import time
import tomllib
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from threading import BoundedSemaphore
from pathlib import Path
from urllib.parse import urlsplit

PAGE = Path(__file__).resolve().parents[2] / "explorer/index.html"
sys.path.insert(0, str(PAGE.parents[1]/"scripts"))
import central_h2_budget as tracer
from cloud_prefix import check_estimates
import explorer_profiles as profiles
import clock_profiles
import stream_progress
# Reviews belong to a documented run, independent of menu order or directory name.
REVIEWS = json.loads(Path(__file__).with_name("reviews.json").read_text())
LEDGERS = {"solver.csv": ("newton", "gmres", "error_estimate", "rejected_newton", "rejected_error"),
           "conservation.csv": ("dE_tot", "flux_work", "src_net", "imbalance", "rel_imbalance")}


def finite(value):
    number = float(value)
    return number if math.isfinite(number) else None


def clock_stop(status):
    """Expose only finite clock data from a confirmed no-progress addition."""
    if status.get("state")!="failed" or status.get("failure_mode")!="time_resolution":
        return None
    t,dt = status.get("time_s"),status.get("attempt_dt_s")
    if not all(type(v) in (int,float) and 0<v<math.inf for v in (t,dt)) or t+dt!=t:
        return None
    return dict(time_s=t,attempt_dt_s=dt,spacing_s=math.ulp(t))


def checkpoint_config(root):
    """Only use settings from the input identified by the checkpoint."""
    config,latest = root/"config.toml",root/"latest.toml"
    if config.is_symlink() or latest.is_symlink():
        return {}, {}
    try:
        raw = config.read_bytes()
        checkpoint = tomllib.loads(latest.read_text())
        if checkpoint.get("config")==hashlib.sha256(raw).hexdigest():
            return checkpoint, tomllib.loads(raw.decode())
    except (OSError,ValueError):
        pass
    return {}, {}


def radiation_edges(edges,groups):
    """Interior photon energies in eV. A group name alone does not specify a band."""
    if type(groups) is not int or not isinstance(edges,list) or len(edges)+1 != groups:
        return None
    previous = 0
    for edge in edges:
        if type(edge) not in (float,int) or not previous < edge <= sys.float_info.max:
            return None
        previous = edge
    return edges


def central_work_inputs(root,checkpoint,config):
    """Expose only the halo core used by the fixed-grid work estimate."""
    mesh,hydro,micro = (config.get(k,{}) for k in ("mesh","hydro","microphysics"))
    if not (all(isinstance(x,dict) for x in (mesh,hydro,micro)) and
            mesh.get("mode")=="eulerian" and mesh.get("inner_mass")==0 and
            hydro.get("compatible_gravity_work") is True and
            hydro.get("gravity")=="newtonian" and hydro.get("gravity_weight","node")=="node" and
            hydro.get("hydrostatic") is False and micro.get("eos")=="free_energy" and
            micro.get("kinetics")=="primordial_coupled"):
        return None
    path = root/"boundary.toml"
    if path.is_symlink():
        return None
    try:
        data = path.read_bytes()
        if hashlib.sha256(data).hexdigest()!=checkpoint.get("boundary"):
            return None
        bc = tomllib.loads(data.decode())
        if bc.get("inner_kind")!="wall":
            return None
        if "ext_halo" not in bc:
            return {"rho":0}
        halo = bc["ext_halo"]
        r,rho = halo["r_tab"][0],halo["rho_tab"][0]
        if (type(r) in (int,float) and type(rho) in (int,float)
                and 0<r<math.inf and 0<=rho<math.inf):
            return {"r":r,"rho":rho}
    except (OSError,ValueError,KeyError,TypeError,IndexError):
        pass
    return None


def retry_stop(root,status):
    """The generic :failed return stores the next proposed half step."""
    if status.get("state")!="failed" or status.get("failure_mode")!="failed":
        return None
    checkpoint,config = checkpoint_config(root)
    try:
        if (checkpoint["step"]!=status.get("step") or
                checkpoint["file"]!=status.get("checkpoint")):
            return None
        minimum = config["solver"]["dt_min"]
    except (OSError,ValueError,KeyError,TypeError):
        return None
    retry = status.get("attempt_dt_s")
    if all(type(v) in (int,float) for v in (retry,minimum)) and 0<retry<minimum<math.inf:
        return dict(proposed_s=retry,minimum_s=minimum)
    return None


STAGES = stream_progress.STAGES
RADIATION_FIELDS = ("centre_group1_erg","signed_erg","absolute_erg",
                    "shell","group","relative","gross_erg","energy_erg")


def extend_frames(meta, columns):
    i = meta["scalars"].index("step")
    frames = {row["s"][i]: row for row in meta["frames"]}
    if len(frames) != len(meta["frames"]) or set(columns).intersection(meta["scalars"]):
        raise ValueError("ambiguous snapshot")
    meta["scalars"].extend(columns)
    for frame in frames.values():
        frame["s"].extend([None] * len(columns))
    return frames


def join_retries(meta, path, modes):
    """Reconstruct accuracy cuts only when every attempt reached the TR check."""
    if not modes or "dt_s" not in meta["scalars"]:
        return
    dt, failures, errors = (meta["scalars"].index(k) for k in
                            ("dt_s", "rejected_newton", "rejected_error"))
    frames = extend_frames(meta, ("tr_first_dt_s", "tr_midpoint_retries"))
    previous = -1
    with path.open() as file:
        groups = csv.DictReader(line for line in file if line.endswith("\n"))
        for step, group in groupby(groups, lambda r: int(r["step"])):
            if step <= previous:
                raise ValueError("Unordered TR checks")
            previous = step
            if step not in frames or modes.get(step) != "trbdf2":
                continue
            values = frames[step]["s"]
            # Stage failures can precede the first recorded midpoint.
            if values[failures] != 0 or not values[errors]:
                continue
            rows = list(group)
            if len(rows) != values[errors] + 1:
                continue
            times = [float(row["dt_s"]) for row in rows]
            if (times[-1] != values[dt] or rows[-1]["retry"] != "false"
                    or not all(0 < t < math.inf for t in times)
                    or not all(a > b for a, b in zip(times, times[1:]))):
                raise ValueError("Inconsistent TR attempt history")
            for i, r in enumerate(rows, 1):
                fraction, limit = float(r["fraction"]), float(r["limit"])
                if not (int(r["check"]) == i and 0 <= fraction < math.inf and 0 < limit < math.inf
                        and r["retry"] == str(fraction > limit).lower()):
                    raise ValueError("Invalid radiation midpoint check")
            values[-2:] = [times[0], sum(r["retry"] == "true" for r in rows)]


def join_estimates(meta,path,modes):
    """Show only complete TR-BDF2 checks paired with the saved solver step."""
    if not modes or "dt_s" not in meta["scalars"]:
        return
    frames = extend_frames(meta,())
    columns = {k:meta["scalars"].index(k) for k in ("dt_s","error_estimate","rejected_error")}
    checks = {}
    previous = -1
    with path.open() as file:
        groups = csv.DictReader(line for line in file if line.endswith("\n"))
        for step,group in groupby(groups,lambda row:int(row["step"])):
            if step<=previous:
                raise ValueError("Unordered time error checks")
            previous = step
            if step not in frames or modes.get(step)!="trbdf2":
                continue
            rows = list(group)
            if rows[-1]["accepted"]!="true":
                continue
            frame = frames[step]
            solver = {k:frame["s"][j] for k,j in columns.items()}
            check_estimates(rows,dict(mode=modes[step],**solver))
            if any(int(r["k"])>frame["n"] for r in rows):
                raise ValueError("Invalid curvature location")
            checks[step] = [dict(family=r["family"],accepted=int(r["accepted"]=="true"),
                                 **{k:int(r[k]) for k in ("check","k","component")},
                                 **{k:float(r[k]) for k in ("dt_s","rtol","limit","value","weight",
                                                           "scale","before","mid","after")}) for r in rows]
            for check,row in zip(checks[step],rows):
                if "material_value" in row:
                    if int(row["material_k"])>frame["n"]:
                        raise ValueError("Invalid material peak location")
                    check.update(material_family=row["material_family"],material_k=int(row["material_k"]),
                                 material_component=int(row["material_component"]),
                                 material_value=float(row["material_value"]))
    if checks:
        meta["step_errors"] = checks


def join_stages(meta, path, modes):
    """Only publish complete accepted stages that have matching solver rows."""
    with path.open() as file:
        rows = csv.DictReader(line for line in file if line.endswith("\n"))
        fields = profiles.line_fields(rows.fieldnames)
        frames = extend_frames(meta,[f"h2_{stage}_{k}" for stage in STAGES for k in fields])
        previous = -1
        for step, group in groupby(rows, key=lambda row: int(row["step"])):
            if step <= previous:
                raise ValueError("unordered H₂ stages")
            previous = step
            if step not in frames or step not in modes:
                continue
            records = list(group)
            expected = {"trbdf2": STAGES, "be": ("endpoint",), "be_fallback": ("endpoint",)}[modes[step]]
            stages = tuple(row["stage"] for row in records)
            if stages != expected[:len(stages)]:
                raise ValueError("unexpected H₂ stages")
            if stages == expected:
                for row in records:
                    if None in row or any(row.get(k) is None for k in fields):
                        raise ValueError("Malformed H₂ stage row")
                    if "thermal_zone" in fields and not (
                            1 <= int(row["thermal_zone"]) <= frames[step]["n"] and
                            0 <= int(row["predictions"]) < int(row["solves"]) and
                            int(row["newton"]) >= 0 and int(row["gmres"]) >= 0 and
                            0 <= float(row["first_thermal"]) < math.inf):
                        raise ValueError("Invalid H₂ stage work")
                values = [finite(row[k]) for row in records for k in fields]
                frames[step]["s"][-len(values):] = values


def join_tracer(meta, path, modes, replay=None):
    """A snapshot has one accepted budget or no data. Never interpolate."""
    frames = extend_frames(meta, ["tracer_"+name for name in tracer.FIELDS])
    time,dt = (meta["scalars"].index(k) for k in ("time_s","dt_s"))
    def publish(k,values):
        frames[k]["s"][-len(tracer.FIELDS):] = [values[name] for name in tracer.FIELDS]
    if replay is not None:
        if path.exists():
            raise ValueError("Cannot overwrite a native central H₂ budget")
        for r in replay["rows"]:
            k = r["step"]
            if k not in frames or modes.get(k)!=r["mode"]:
                raise ValueError("No matching central H₂ snapshot")
            scalars = frames[k]["s"]
            if (scalars[time],scalars[dt])!=(r["time_s"],r["dt_s"]):
                raise ValueError("Central H₂ replay clocks differ")
            publish(k,r)
        meta["tracer_replay_id"] = replay["sha256"]
        return
    for k,rows in tracer.groups(path,live=True):
        if k not in frames or k not in modes:
            continue
        if modes[k]=="trbdf2" and len(rows)==1 and rows[0]["stage"]=="midpoint":
            continue
        scalars = frames[k]["s"]
        publish(k,tracer.balance(rows,modes[k],scalars[time],scalars[dt]))


def join_radiation(meta, path, modes):
    """Join raw continuum errors only to the solver step that emitted them."""
    columns = ["radiation_"+name for name in RADIATION_FIELDS]
    frames = extend_frames(meta, columns)
    fields = {name for name,_ in meta["fields"]}
    dt = meta["scalars"].index("dt_s")
    previous = -1
    with path.open() as stream:
        for row in csv.DictReader(line for line in stream if line.endswith("\n")):
            k = int(row["step"])
            if k <= previous:
                raise ValueError("unordered continuum budgets")
            previous = k
            if k not in frames or k not in modes:
                continue
            frame = frames[k]
            duration = float(row["dt_s"])
            if not 0 < duration < math.inf or duration != frame["s"][dt]:
                raise ValueError("continuum budget and frame durations differ")
            values = [finite(row[key]) for key in RADIATION_FIELDS[:3]]
            if None in values or values[2] < 0:
                raise ValueError("invalid integrated radiation residual")
            if all(row[key]=="missing" for key in RADIATION_FIELDS[3:]):
                if values[2] != 0:
                    raise ValueError("missing location of nonzero radiation residual")
                values.extend([None]*5)
            else:
                shell, group = int(row["shell"]), int(row["group"])
                gross, energy = float(row["gross_erg"]), float(row["energy_erg"])
                relative = float(row["relative"])
                if not (1 <= shell <= frame["n"] and group >= 1 and f"logE_{group}" in fields and
                        0 <= gross <= values[2] and 0 <= energy < math.inf and
                        (energy > 0 or gross > 0) and
                        relative == (gross/energy if energy else math.inf)):
                    raise ValueError("inconsistent continuum budget")
                # JSON has no infinity. Keep the location and both operands.
                values.extend([shell,group,finite(relative),gross,energy])
            frame["s"][-len(columns):] = values


def join_steps(meta, path, names):
    """Join exact steps and accumulate the H₂ comparison over all accepted steps."""
    modes = {}
    with path.open() as file:
        rows = csv.DictReader(line for line in file if line.endswith("\n"))
        derived = ()
        header = set(rows.fieldnames or ())
        energy = path.name == "conservation.csv"
        extra = ("h2_escaped_erg", "h2_held_erg") if energy else ("h2_transfers", "h2_reuses")
        if header.intersection(extra):
            if not header.issuperset(extra):
                raise ValueError("incomplete H₂ columns")
            names += extra
            if energy:
                derived = ("cumulative_imbalance_erg", "cumulative_abs_h2_erg", "imbalance_per_h2")
        columns = names + derived
        frames = extend_frames(meta, columns)
        clocks = {k: meta["scalars"].index(k) for k in ("time_s","dt_s","time_lo_s") if k in meta["scalars"]}
        if not energy and ("time_lo_s" in clocks) != ("time_lo_s" in header):
            raise ValueError("solver and frame clock schemas differ")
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
                if not energy:
                    for key, index in clocks.items():
                        if key in row and finite(row[key]) != frames[step]["s"][index]:
                            raise ValueError("solver and frame clocks differ")
                    if "mode" in row:
                        modes[step] = row["mode"]
                values = [finite(row[k]) for k in names]
                if derived:
                    if complete and step > start:
                        values.extend((finite(drift), finite(escaped),
                                       finite(drift / escaped) if escaped else None))
                    else:
                        values.extend([None] * len(derived))
                frames[step]["s"][-len(columns):] = values
    return modes


MEMORY = ("step_allocated_bytes","step_gc_s","process_peak_rss_bytes")


def step_memory(solver,history,provenance):
    """Join only measured steps and never expose the raw sidecar."""
    def complete(stream):
        return csv.DictReader(line for line in stream if line.endswith("\n"))
    with solver.open() as stream:
        rows = complete(stream)
        if history is None and not set(MEMORY).issubset(rows.fieldnames or ()):
            return {}
        accepted = {int(r["step"]):r for r in rows}
    if history is None:
        samples = accepted.values()
    else:
        with history.open() as stream:
            samples = list(complete(stream))
    result = {}
    for r in samples:
        step = int(r["step"])
        if history is not None and r["provenance"]!=provenance:
            raise ValueError("Wrong memory history")
        if step not in accepted:
            continue
        if step in result or any(r[k]!=accepted[step][k] for k in
                                ("time_s","time_lo_s","dt_s","wall_s","newton","gmres")):
            raise ValueError("Memory sample and accepted step disagree")
        values = {k:float(r[k]) for k in (*MEMORY,"time_s","time_lo_s","dt_s","wall_s")}
        if not all(math.isfinite(v) for v in values.values()) or any(values[k]<0 for k in MEMORY):
            raise ValueError("Invalid memory counters")
        result[step] = values
    return result


def join_ledgers(meta,files):
    """Populate per-step columns and cumulative budgets on one ordered timeline."""
    modes = {}
    for filename,names in LEDGERS.items():
        if files[filename].is_file():
            modes.update(join_steps(meta,files[filename],names))
    meta.pop("step_errors",None)
    for name,join in (("h2_stages.csv",join_stages),("radiation_midpoints.csv",join_retries),
                      ("step_errors.csv",join_estimates),("radiation_budget.csv",join_radiation)):
        if files[name].is_file():
            join(meta,files[name],modes)
    return modes


def initial_profiles(source):
    """Use only bundled Figure 2 data identified by the simulation inputs."""
    command, problem = (source["args"] + [None,None])[:2]
    if command!="run" or problem not in ("abn02","eulerian","z19"):
        return None
    epoch = "z19" if problem=="z19" else "red"
    table, config = f"data/abn02_{epoch}_fig2.csv", "configs/popiii_default.toml"
    files = source["files"]
    for name in (table,config):
        if files.get(name)!=hashlib.sha256((PAGE.parents[1]/name).read_bytes()).hexdigest():
            return None
    X = tomllib.loads((PAGE.parents[1]/config).read_text())["microphysics"]["x_primordial"]
    start = figure_profiles(PAGE.parents[1]/table, X, epoch, files[table])
    # External comparison only. Never infer a start epoch from a run label.
    if epoch=="red":
        later = "third", 300000, "docs/verification/red/third/third.csv", (
            "9367bf50d968bb8741f56210b2f9b3ca586f7eba1c5f6cf0a74ec16faa971c51")
    else:
        later = "red", 9000000, "data/abn02_red_fig2.csv", (
            "ec6e9e712fcbee199fa3b3a9bbec1b2683af1126ee5564de7a9310d9c669ccfa")
    name, years, file, digest = later
    path = PAGE.parents[1]/file
    if path.is_file() and hashlib.sha256(path.read_bytes()).hexdigest()==digest:
        start["next"] = dict(figure_profiles(path,X,name,digest),nominal_yr=years)
    return start


def figure_profiles(path, X, epoch, digest):
    series = {"vr_M":"u","T_M":"logT","fH2_M":"xH2"}
    curves = {key:[] for key in series.values()}
    # Fig. 2A is number density. Compare a nominal neutral gas mass
    # density, without imposing this conversion on the dynamical state.
    radius = {"logrho":[], "logm":[]}
    log_pc_solar = math.log10(3.08567758149e18/6.957e10)
    log_particle_g = math.log10(1.22*1.6735575e-24)
    with path.open() as f:
        for row in csv.DictReader(line for line in f if not line.startswith("#")):
            if row["curve"] in ("n_r","M_r"):
                key = "logrho" if row["curve"]=="n_r" else "logm"
                y = float(row["y"]) + (log_particle_g if key=="logrho" else 0.)
                radius[key].append([float(row["x"])+log_pc_solar,y])
            key = series.get(row["curve"])
            if key:
                y = float(row["y"])
                curves[key].append([float(row["x"]), y-math.log10(X) if key=="xH2" else y])
    return dict(epoch=epoch,sha256=digest,X=X,curves=curves,radius=radius)


IR_FIELDS = ("evolved_over_replay","excess_over_bath","hd_over_bath",
             "both_delta","fixed_delta")


IR_SIGNED = ("solver_excess","excess_gap")
IR_STORAGE = ("angular_excess","storage_gap")
IR_COOLING = ("HD_erg_g_s","H2_erg_g_s","other_exchange_loss_erg_g_s",
              "compression_erg_g_s","gas_total_erg_g_s")
IR_INNER = ("inner36_cm","inner36_HD_erg_s","inner36_H2_erg_s")
HD_RATES = ("thin","vacuum","bridge","fit_emit","fit")
IR_HD = (tuple(f"centre_{k}_erg_g_s" for k in HD_RATES) +
         tuple(f"{k}_erg_s" for k in HD_RATES) +
         ("centre_HD_cm3","centre_relax_s","max_relax_s","slow_shell","tau_bound","upper_J") +
         tuple(f"tau_{j}_bound" for j in range(1,10)))


def ir_fields(names):
    if len(names)!=len(set(names)):
        raise ValueError("Duplicate IR columns")
    attached = [group for group in (IR_HD,IR_COOLING,IR_INNER) if set(group).intersection(names)]
    if attached:
        if (len(attached)!=1 or not set(attached[0]).issubset(names) or
                set(IR_FIELDS+IR_SIGNED+IR_STORAGE).intersection(names)):
            raise ValueError("Incomplete or mixed molecular replay")
        return attached[0]
    if not set(IR_FIELDS).issubset(names):
        raise ValueError("Missing shell 2 IR comparison")
    fields = IR_FIELDS
    for label,group in (("signed",IR_SIGNED),("storage",IR_STORAGE)):
        if set(group).intersection(names):
            if not set(group).issubset(names) or (group==IR_STORAGE and fields==IR_FIELDS):
                raise ValueError(f"Incomplete {label} IR comparison")
            fields += group
    return fields


DEPTH_FIELDS = ("line","tau","wavelength_um","vu","Ju","vl","Jl","above_one",
                "bound_line","abs_bound","possible_thick","transitions","spontaneous_erg_s","escape_erg_s")


def depth_fields(names):
    if len(set(names))!=len(names) or not set(DEPTH_FIELDS).issubset(names):
        raise ValueError("Missing or duplicate H₂ depth columns")
    return DEPTH_FIELDS


def check_depth(values):
    d = dict(zip(DEPTH_FIELDS,values,strict=True))
    integers = ("line","bound_line","vu","vl","Ju","Jl","above_one","possible_thick","transitions")
    if (any(x<0 or not x.is_integer() for x in (d[k] for k in integers)) or
            not 1<=d["line"]<=d["transitions"] or not 1<=d["bound_line"]<=d["transitions"] or
            not d["above_one"]<=d["possible_thick"]<=d["transitions"] or
            d["wavelength_um"]<=0 or d["spontaneous_erg_s"]<0 or
            d["abs_bound"]<abs(d["tau"]) or (d["tau"]>=1 and not d["above_one"]) or
            (d["above_one"] and abs(d["tau"])<1) or
            (d["abs_bound"]>=1)!=bool(d["possible_thick"])):
        raise ValueError("Inconsistent H₂ line depths")


def scalar_history(root,manifest,path,*,depth=False):
    from cloud_prefix import pinned_provenance
    pin = hashlib.sha256(manifest.read_bytes()).hexdigest()
    raw = path.read_bytes()
    rows = []
    reader = csv.DictReader(io.StringIO(raw.decode()))
    fields = (depth_fields if depth else ir_fields)(reader.fieldnames or ())
    for step,row in enumerate(reader,0 if depth else 1):
        if int(row["step"])!=step or row["prefix_sha256"]!=pin:
            raise ValueError("Different replay prefix or step sequence")
        values = [finite(row[name]) for name in fields]
        if None in values:
            raise ValueError("Nonfinite replay")
        if depth:
            check_depth(values)
        elif fields==IR_INNER:
            if values[0]<=0 or (rows and values[0]!=rows[0][2][0]):
                raise ValueError("Expected a fixed positive radius at face 36")
        elif fields==IR_HD:
            hd = dict(zip(fields,values))
            bounds = [hd[f"tau_{j}_bound"] for j in range(1,10)]
            if (min(bounds)<0 or hd["tau_bound"]!=max(bounds) or
                    hd["upper_J"]!=bounds.index(max(bounds))+1 or hd["centre_HD_cm3"]<0 or
                    not 0<hd["centre_relax_s"]<=hd["max_relax_s"] or
                    not hd["slow_shell"].is_integer() or hd["slow_shell"]<1):
                raise ValueError("Invalid HD optical depth or relaxation bound")
        elif fields!=IR_COOLING and (values[0]<=0 or values[1]<=-1 or
                any(v < -1 for k,v in zip(fields,values) if k in ("solver_excess","angular_excess"))):
            raise ValueError("Invalid IR comparison")
        clock = tuple(float(row[k]) for k in ("time_s","time_lo_s","dt_s"))
        if not all(map(math.isfinite,clock)) or clock[2]<=0:
            raise ValueError("Invalid replay clock")
        rows.append((step,clock,values))
    if not rows:
        raise ValueError("Empty replay")
    provenance = pinned_provenance(root,manifest,range(rows[-1][0]+1))
    return dict(rows=rows,fields=fields,provenance=provenance,sha256=hashlib.sha256(raw).hexdigest())


def join_scalar_history(meta,replay,kind="ir"):
    fields = replay["fields"]
    frames = extend_frames(meta,[kind+"_replay_"+key for key in fields])
    indices = [meta["scalars"].index(k) for k in ("time_s","time_lo_s","dt_s")]
    for step,clock,values in replay["rows"]:
        if step not in frames or tuple(frames[step]["s"][k] for k in indices)!=clock:
            raise ValueError("Replay and frame clocks differ")
        if fields==DEPTH_FIELDS and frames[step]["s"][meta["scalars"].index("h2_escape")]!=values[fields.index("escape_erg_s")]:
            raise ValueError("H₂ escape luminosity differs from the frame")
        if fields==IR_HD and values[fields.index("slow_shell")]>frames[step]["n"]:
            raise ValueError("HD relaxation shell outside the grid")
        if fields==IR_INNER and frames[step]["n"]<36:
            raise ValueError("Molecular comparison outside the grid")
        frames[step]["s"][-len(fields):] = values
    meta[kind+"_replay_id"] = replay["sha256"]


def run_catalog(runs):
    """Identify a selected parent only when both copies of its checkpoint match."""
    entries = [run.describe() for run in runs]
    for child,entry in zip(runs,entries):
        ref = entry.pop("_branch", None)
        if ref is None:
            continue
        digest,step,checksum = ref
        parents = [run for run,e in zip(runs,entries) if run is not child and
                   run.managed and e.get("provenance_id")==digest]
        if len(parents)!=1:
            continue
        parent, = parents
        name = f"ck_{step:09d}.h5"
        # Never open the original path or filename supplied by provenance.
        paths = (parent.root/"ck"/name, child.root/"parent"/"ck"/name)
        try:
            if any(p.resolve()!=p or not p.is_file() for p in paths):
                continue
            for path in paths:
                with path.open("rb") as stream:
                    if hashlib.file_digest(stream,"sha256").hexdigest()!=checksum:
                        break
            else:
                entry.update(parent_run=parent.name,parent_step=step,parent_checkpoint_id=checksum)
                entry["label"] += f" · from {parent.name} step {step}"
        except (OSError,RuntimeError):
            continue
    return entries


class Run:
    def __init__(self, path, index, info):
        self.root = path.resolve(strict=True)
        self.name = f"run{index}"
        self.info = info
        self.replay = self.heat = self.tracer = self.ir = self.depth = None
        self.progress = None
        self.managed = (self.root / "provenance.json").is_file()
        # Direct Experiment.run outputs can start at an archived checkpoint.
        # Keep missing source identity visible. A bare export stays isolated.
        self.julia_output = not self.managed and not (self.root/"frames.json").exists() and all(
            (self.root/name).is_file() for name in ("latest.toml","config.toml","boundary.toml","solver.csv"))
        export = self.root / "export" if self.managed or self.julia_output else self.root
        if export.is_symlink() or not (self.managed or (export / "frames.json").is_file()):
            raise ValueError(f"Expected a managed run or frame directory at {path}")
        self.files = {k: export / k for k in ("frames.json", "frames.f32", "perf.csv")}
        if self.managed or self.julia_output:
            self.files.update({k: self.root / k for k in (*LEDGERS, "h2_stages.csv","radiation_budget.csv",
                                                          "radiation_midpoints.csv","step_errors.csv","central_h2.csv")})
        self.snapshot = None
        self.compact = False
        if export == self.root and (export / profiles.INDEX).exists():
            self.files[profiles.INDEX] = export / profiles.INDEX
            self.compact = (export / profiles.ARCHIVE).is_file()
            self.files["frames.f32"] = export / (profiles.ARCHIVE if self.compact else profiles.BINARY)
            before = self.version(profile_inputs=())
            self.frozen_index = profiles.snapshot_index(export)
            self.snapshot, self.packed_stride = profiles.inspect_snapshot(export,index=self.frozen_index)
            self.frozen_version = self.version()
            if self.version(profile_inputs=()) != before:
                raise ValueError("Changed snapshot during initialization")

    def profile_inputs(self,inputs=None):
        if self.snapshot is not None:
            return (self.snapshot.get("regular_sphere",False), self.snapshot.get("central_work"),
                    self.snapshot.get("radiation_edges_ev"))
        if not (self.managed or self.julia_output):
            return False,None,None
        checkpoint,config = checkpoint_config(self.root) if inputs is None else inputs
        mesh = config.get("mesh")
        sphere = (isinstance(mesh,dict) and mesh.get("geometry")=="spherical"
                  and mesh.get("regular_centre") is True)
        radiation = config.get("radiation")
        edges = None
        if isinstance(radiation,dict) and radiation.get("enabled") is True:
            edges = radiation_edges(radiation.get("edges_ev"),radiation.get("ngroups"))
        work = central_work_inputs(self.root,checkpoint,config) if sphere else None
        return sphere,work,edges

    def attachments(self):
        return (("radiation",self.replay),("heat",self.heat),("tracer",self.tracer),
                ("ir",self.ir),("depth",self.depth))

    def version(self, binary_only=False, profile_inputs=None):
        # Includes the inode to detect atomic replacement, even at equal size.
        stats = []
        if not binary_only:
            stats.append(("profile_inputs",self.profile_inputs() if profile_inputs is None else profile_inputs))
            if self.managed:
                stats.append(("provenance",tracer.file_digest(self.root/"provenance.json")))
            for kind,entry in self.attachments():
                if entry:
                    stats.append((kind+"_replay",entry["sha256"]))
        for key,path in self.files.items():
            if binary_only and key != "frames.f32":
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
        inputs = checkpoint_config(self.root) if self.managed else None
        profile_inputs = self.profile_inputs(inputs)
        sphere,work,edges = profile_inputs
        entry = dict(name=self.name, label=self.root.name, status=state, frames=0,
                     profile_layout=profiles.LAYOUT, text_layout=profiles.TEXT_LAYOUT,
                     regular_sphere=sphere, version=self.version(profile_inputs=profile_inputs),
                     binary_version=self.version(binary_only=True),
                     mtime=0, bytes=0, perf=self.files["perf.csv"].exists(),
                     log_step=status.get("step"), checkpoint=status.get("checkpoint"))
        if work is not None:
            entry["central_work"] = work
        if self.snapshot is not None:
            if entry["version"] != self.frozen_version:
                # Lossless filesystem compression can replace a file. Only
                # refresh the version after verifying the original manifest
                # and every payload. Requests for old versions still fail.
                if profiles.snapshot_index(self.root) != self.frozen_index:
                    raise ValueError("Changed packed snapshot index")
                profiles.check_snapshot_files(self.root,self.frozen_index)
                if self.version() != entry["version"]:
                    raise ValueError("Changed snapshot during verification")
                self.frozen_version = entry["version"]
            entry.update(self.snapshot)
            entry.pop("radiation_edges_ev",None)
            entry["label"] += " · packed snapshot"
        if self.julia_output:
            entry["julia_output"] = True
            entry["label"] += " · Julia output · source provenance unavailable"
        if self.managed:
            stop = clock_stop(status)
            if stop:
                entry["clock_stop"] = stop
            if retry := retry_stop(self.root,status):
                entry["retry_stop"] = retry
            raw = (self.root / "provenance.json").read_bytes()
            entry["provenance_id"] = hashlib.sha256(raw).hexdigest()
            if review := REVIEWS.get(entry["provenance_id"]):
                entry["review"] = review
                entry["label"] = "⚠ " + entry["label"] + " · " + review
            for kind,item in self.attachments():
                if item:
                    entry[kind+"_replay_id"] = item["sha256"]
            source = json.loads(raw)
            args = source["args"]
            entry["commit"] = source["git"]
            entry["source_id"] = hashlib.sha256(json.dumps(source["files"],sort_keys=True).encode()).hexdigest()
            recipe = " ".join(args[:2]) if args[0] in ("replay","run") else args[0]
            _, config = inputs
            # Match the fixed initial hydrogen mass fraction in milestones.jl.
            # A replay without its verified configuration cannot supply this.
            xp = config.get("microphysics",{}).get("x_primordial")
            if type(xp) in (float,int) and math.isfinite(xp) and 0<xp<=1:
                entry["x_primordial"] = xp
            solver = config.get("solver",{})
            rtol = solver.get("dterr_rtol")
            if type(rtol) in (float,int) and math.isfinite(rtol) and rtol>0:
                entry["dterr_rtol"] = rtol
                recipe += f" · time rtol {rtol}"
            for key,label in (("compensated_atomic_lines","atomic line precision trial"),
                              ("precond_lw","LW angular preconditioner"),
                              ("correct_thermal_groups","thermal group correction")):
                if solver.get(key) is True:
                    entry[key] = True
                    recipe += " · " + label
            if entry.get("correct_thermal_groups"):
                accepted = status.get("thermal_accepted_this_process")
                trials = status.get("thermal_trials_this_process")
                if type(accepted) is int and type(trials) is int and 0<=accepted<=trials:
                    entry["thermal_accepted_this_process"] = accepted
                    entry["thermal_trials_this_process"] = trials
                    recipe += f" ({accepted}/{trials} accepted this process)"
            radiation = config.get("radiation",{})
            transient_ir = radiation.get("transient_ir") is True
            matched_ir = transient_ir and radiation.get("matched_ir") is True
            if args[0]=="branch" and isinstance(source.get("parent"),dict):
                parent = source["parent"]
                step = parent.get("step")
                digest = source.get("parent_provenance_sha256")
                if (type(step) is int and step>=0 and isinstance(digest,str) and len(digest)==64
                        and parent.get("file")==f"ck_{step:09d}.h5" and isinstance(parent.get("sha256"),str)):
                    entry["_branch"] = digest,step,parent["sha256"]
            if args[0] == "run" and args[1] in ("z19", "eulerian", "abn02"):
                epoch = "z = 19" if args[1] == "z19" else "red (+9 Myr)"
                entry["gas_epoch"] = epoch
                recipe += f" · gas at {epoch}"
                grid = []
                for i,arg in enumerate(args[2:],2):
                    option,eq,value = arg.partition("=")
                    if option=="--grade-log":
                        n = int(value if eq else args[i+1])
                        entry["grade_log"] = n
                        grid.append(f"{2*n} graded shells")
                    elif option=="--refine-band":
                        a,b,n = map(int,args[i+1:i+4])
                        entry["refine_band"] = [a,b,n]
                        grid.append(f"shells {a}–{b} split ×{n}")
                    elif option=="--refine-log":
                        count,n = map(int,args[i+1:i+3])
                        entry["refine_log"] = [count,n]
                        recipe += f" · first {count} log shells split ×{n}"
                    if option not in ("--cloud-msun","--core-cells","--bisect-log"):
                        continue
                    if not eq:
                        value = args[i+1]
                    if option=="--cloud-msun":
                        mass = float(value)
                        recipe += f" · {mass:,.0f} M☉ initial gas"
                    elif option=="--core-cells" and int(value)>1:
                        entry["core_cells"] = int(value)
                        recipe += f" · {int(value)} central shells"
                    elif option=="--bisect-log" and int(value)>0:
                        entry["bisect_log"] = int(value)
                        recipe += f" · first {int(value)} log shells bisected"
                if grid:
                    recipe = " · ".join([*grid,recipe])
                if any(arg.split("=",1)[0]=="--support-msun" for arg in args[2:]):
                    recipe += " · fitted core"
                if "transient_ir" not in radiation:
                    matched_ir = "--matched-ir" in args[2:]
                    transient_ir = matched_ir or "--transient-ir" in args[2:] or "--reconstruct-ir" in args[2:]
                if args[1]=="eulerian" and "--red-density" in args[2:]:
                    recipe += " · integrated red density"
                    entry["red_density"] = True
            if transient_ir:
                entry["transient_ir"] = True
                recipe += " · experimental time-dependent IR"
                if matched_ir:
                    entry["matched_ir"] = True
                    recipe += " with matched face power"
                rings = radiation.get("ir_rings")
                if type(rings) is int and rings>1:
                    entry["ir_rings"] = rings
                    recipe += f" · {rings} IR rings per interval"
                if radiation.get("compensated_exchange") is True:
                    entry["compensated_exchange"] = True
                    recipe += " · compensated radiation exchange"
            if config.get("hydro",{}).get("compensated_density") is True:
                entry["compensated_density"] = True
                recipe += " · compensated density"
            entry["label"] += f" · {recipe} · H₂ {status.get('h2_cooling','unspecified')}"
            if isinstance(status.get("h2_cia"),bool):
                entry["h2_cia"] = status["h2_cia"]
                if status["h2_cia"]:
                    entry["label"] += " · CIA"
            if status.get("convection_enabled") is False:
                entry["label"] += " · convection off"
        index = self.files["frames.json"]
        if index.is_file():
            meta = json.loads(index.read_text())
            if meta["frames"]:
                stride = self.packed_stride if self.snapshot is not None else profiles.fixed_stride(meta)
                if stride:
                    entry.update(profile_layout=profiles.DELTA, profile_stride=stride)
                last = meta["frames"][-1]
                s = dict(zip(meta["scalars"],last["s"],strict=True))
                if self.progress is not None:
                    # A rolling log is independent of the immutable profile
                    # version. A corrupt log must leave replay available.
                    try:
                        entry["stream_progress"] = stream_progress.latest(self.progress,s)
                    except (OSError,ValueError,TypeError,KeyError,OverflowError,csv.Error):
                        entry["stream_progress"] = {"unavailable":True}
                entry.update(frames=len(meta["frames"]), step=s["step"], t_yr=s["t_yr"],
                             nz=last["n"], ng=sum(k.startswith("logE_") for k,_ in meta["fields"]))
                if radiation_edges(edges,entry["ng"]) is not None:
                    names = {k for k,_ in meta["fields"]}
                    if all(f"logE_{g}" in names for g in range(1,entry["ng"]+1)):
                        entry["radiation_edges_ev"] = edges
            stats = [f.stat() for f in self.files.values() if f.is_file()]
            entry.update(bytes=sum(s.st_size for s in stats),mtime=max(s.st_mtime for s in stats),
                         data_time=index.stat().st_mtime)
        return entry

    def read(self, key, version, *, encoded=False):
        if version != self.version() or (self.snapshot is not None and version != self.frozen_version):
            raise ValueError("changed before read")
        data = self.files[key].read_bytes()
        if self.snapshot is not None and key == "frames.f32" and not encoded:
            data = profiles.unpack(data,self.packed_stride,compact=self.compact)
        if key == "frames.json" and (self.managed or self.julia_output):
            meta = json.loads(data)
            meta.pop("abn02",None)
            if self.managed:
                initial = initial_profiles(json.loads((self.root/"provenance.json").read_bytes()))
                if initial:
                    meta["abn02"] = initial
            meta.pop("radiation_replay",None)
            meta.pop("heat_replay",None)
            meta.pop("tracer_replay_id",None)
            meta.pop("ir_replay_id",None)
            meta.pop("depth_replay_id",None)
            modes = join_ledgers(meta,self.files)
            meta.pop("step_memory",None)
            if self.files["solver.csv"].is_file():
                history = self.files.get("memory")
                identity = tracer.file_digest(self.root/"provenance.json") if history else None
                memory = step_memory(self.files["solver.csv"],history,identity)
                if memory:
                    meta["step_memory"] = memory
            central = self.files["central_h2.csv"]
            if self.tracer or central.is_file():
                if self.tracer and tracer.file_digest(self.root/"provenance.json")!=self.tracer["provenance"]:
                    raise ValueError("Central H₂ replay provenance differs")
                join_tracer(meta,central,modes,self.tracer)
            for kind,history in (("ir",self.ir),("depth",self.depth)):
                if history:
                    if tracer.file_digest(self.root/"provenance.json")!=history["provenance"]:
                        raise ValueError(f"{kind} replay provenance differs")
                    join_scalar_history(meta,history,kind)
            if self.replay:
                self.join_replay(meta, modes)
            if self.heat:
                self.join_replay(meta, modes, heat=True)
            # Keep the growing array last. On append, all but the final ]}
            # can be reused if even the joined diagnostics are unchanged.
            meta["frames"] = meta.pop("frames")
            data = json.dumps(meta, allow_nan=False).encode()
        if version != self.version():
            raise ValueError("changed during read")
        return data

    def join_replay(self, meta, modes, *, heat=False):
        replay = self.heat if heat else self.replay
        rows = [replay["interval"]] if heat else replay["rows"]
        digest = hashlib.sha256((self.root/"provenance.json").read_bytes()).hexdigest()
        if digest != replay["provenance"]:
            raise ValueError("Different replay provenance")
        keys = meta["scalars"]
        index = keys.index("step")
        selected = {r["step"] for r in rows}
        frames = {f["s"][index]: f["s"] for f in meta["frames"]
                  if f["s"][index] in selected}
        if set(frames) != selected:
            raise ValueError("Missing replayed frame")
        for r in rows:
            k = r["step"]
            values = frames[k]
            if modes.get(k) != "trbdf2" or any(values[keys.index(field)] != r[name] for field,name in
                    (("time_s","time_s"),("dt_s","dt_s"),("error_estimate","err_est"))):
                raise ValueError("Replay and solver history disagree")
        meta["heat_replay" if heat else "radiation_replay"] = replay


def prepare_runs(paths, info, *, first_run=1, run_numbers=None, replays=(), heat_replays=(), tracer_replays=(), ir_replays=(), depth_replays=()):
    """Validate the same attachments before serving a run or freezing its joined history."""
    if type(first_run) is not int or first_run < 1:
        raise ValueError("The first run number must be a positive integer")
    if run_numbers is None:
        run_numbers = range(first_run,first_run+len(paths))
    elif (first_run != 1 or len(run_numbers) != len(paths)
          or any(type(n) is not int or n<1 for n in run_numbers)
          or len(set(run_numbers))!=len(paths)):
        raise ValueError("Supply one distinct positive number per run without --first-run")
    runs = [Run(path, i, info) for i,path in zip(run_numbers,paths)]
    def selected(root):
        matches = [r for r in runs if r.managed and r.root == root.resolve(strict=True)]
        if len(matches)!=1:
            raise ValueError("Each replay requires one distinct selected managed run")
        return matches[0]

    if replays or heat_replays or tracer_replays or ir_replays or depth_replays:
        import runpy
        scripts = PAGE.parents[1]/"scripts"
        if replays:
            check = runpy.run_path(str(scripts/"cloud_radiation.py"))["replay"]
            for root,manifest,stages in replays:
                run = selected(root)
                if run.replay:
                    raise ValueError("Each replay requires one distinct selected managed run")
                run.replay = check(run.root,manifest,stages)
        if heat_replays:
            groups = {}
            for root,manifest,path in heat_replays:
                run = selected(root)
                groups.setdefault((run,manifest.resolve(strict=True)),[]).append(path)
            check = runpy.run_path(str(scripts/"refinement_faces.py"))["replay"]
            for (run,manifest),paths in groups.items():
                if run.heat:
                    raise ValueError("Expected one checkpoint manifest per heat replay")
                run.heat = check(run.root,manifest,paths)
        for root,manifest,path in tracer_replays:
            run = selected(root)
            if run.tracer:
                raise ValueError("Expected a single central H₂ interval per run")
            run.tracer = tracer.replay(run.root,manifest,path)
        for kind,attachments in (("ir",ir_replays),("depth",depth_replays)):
            for root,manifest,path in attachments:
                run = selected(root)
                if getattr(run,kind):
                    raise ValueError(f"Expected one {kind} replay per run")
                setattr(run,kind,scalar_history(run.root,manifest,path,depth=kind=="depth"))
        for run in runs:
            if any(item for _,item in run.attachments()):
                run.files["provenance.json"] = run.root/"provenance.json"
                run.read("frames.json",run.version())
    return runs


def chemistry_page(root,*,extended=False):
    """Embed just the verified tables. Downloads retain the CSV precision."""
    tables={}
    names=("summary","history","shells","differences","sources")
    if extended:
        names+=("balances","transport")
    for name in names:
        path=root/"results"/(name+".csv")
        if path.resolve()!=path:
            raise ValueError("Unexpected chemistry table path")
        tables[name]=path.read_bytes().decode("utf8")
    content=json.dumps(tables,separators=(",",":")).replace("<","\\u003c")
    page=PAGE.with_name("chemistry.html").read_bytes()
    return page.replace(b"__TITAN_CSV__",content.encode())


def server(paths, port, info, *, proxy_host=None, prefix="", stream_progress=(), memory_logs=(),
           reversal_sha256=None, paired_sha256=None, clock_bundle=None, mesh_bundle=None,
           front_bundle=None, cloud_chemistry=False, **attachments):
    # Only explicitly pinned HTML files. No access to their parent
    # directories, checkpoints or other trial data.
    pages={}
    features={}
    metadata={}
    profiles_by_path={}
    if cloud_chemistry:
        root=PAGE.parents[1]/"docs/verification/lw-predictor/origin/chemistry"
        page=chemistry_page(root)
        if hashlib.sha256(page).hexdigest()!=(root/"replay.sha256").read_text().strip():
            raise ValueError("Changed chemistry replay")
        pages["/chemistry.html"]=page
        root=root/"span"
        page=chemistry_page(root,extended=True)
        if hashlib.sha256(page).hexdigest()!=(root/"replay.sha256").read_text().strip():
            raise ValueError("Changed chemistry extension")
        pages["/cloud-100k.html"]=page
        features["chemistry_replay"]=True
    for bundle,kind in ((clock_bundle,clock_profiles.Bundle),(mesh_bundle,clock_profiles.MeshBundle),
                        (front_bundle,clock_profiles.FrontBundle)):
        if bundle is None:
            continue
        if type(bundle) is not kind:
            raise ValueError("Unexpected cloud comparison")
        name=bundle.name
        page=PAGE.with_name("clock.html").read_bytes()
        pages[f"/{name}.html"]=page.replace(b'<main>',f'<main data-study="{name}">'.encode())
        metadata[f"/data/{name}/meta.json"]=bundle.meta
        profiles_by_path.update(dict.fromkeys(bundle.headers,bundle))
        features[name+"_replay"]=True
    folder=PAGE.parents[1]/"docs/verification/primordial-cell/stages/transport/lines/moving/turn"
    for page,flag,root,digest in (("reversal","moving_replay",folder,reversal_sha256),
                                  ("paired","paired_replay",folder/"approach/paired",paired_sha256)):
        if digest is None:
            continue
        source=root/"results/replay.html"
        if source.resolve()!=source:
            raise ValueError(f"Unexpected {page} path")
        raw=source.read_bytes()
        if hashlib.sha256(raw).hexdigest()!=digest:
            raise ValueError(f"Changed {page} replay")
        pages[f"/{page}.html"]=raw
        features[flag]=True
    runs = prepare_runs(paths, info, **attachments)
    for root,path in memory_logs:
        run, = (r for r in runs if r.managed and r.root==root.resolve(strict=True))
        if not path.is_file() or path.is_symlink() or "memory" in run.files:
            raise ValueError("Expected a unique memory log")
        step_memory(run.files["solver.csv"],path,tracer.file_digest(root/"provenance.json"))
        run.files["memory"] = path
    standalone=None
    if not runs and (profiles_by_path or cloud_chemistry):
        # There is no catalog to link back to in standalone replay.
        for name in ("/clock.html","/mesh.html","/front.html","/chemistry.html"):
            if name in pages:
                pages[name]=pages[name].replace(b'<a href="./?run=run69">',b'<a hidden href="./">')
                standalone=standalone or pages[name]
    for snapshot,leg in stream_progress:
        matches = [r for r in runs if r.root==snapshot.resolve(strict=True)]
        if (len(matches)!=1 or matches[0].progress is not None or
                not (matches[0].snapshot or {}).get("transient_ir") or
                leg.is_symlink() or (leg.exists() and not leg.is_dir())):
            raise ValueError("Expected one selected packed IR snapshot and its continuation directory")
        # The driver creates a fresh output directory only after validating
        # its parent checkpoint. A viewer may be started during this check.
        matches[0].progress = leg.parent.resolve(strict=True)/leg.name
    routes = {f"/data/{run.name}/{k}": (run,k) for run in runs
              for k in ("frames.json","frames.f32","perf.csv")}

    # A slow download must not stall the catalog or other browsers. Bound
    # outstanding connections and perform only one large compression at once.
    class Viewer(ThreadingHTTPServer):
        slots = BoundedSemaphore(8)
        compressor = BoundedSemaphore(1)

        def process_request(self, request, client_address):
            if not self.slots.acquire(blocking=False):
                self.shutdown_request(request)
                return
            try:
                super().process_request(request, client_address)
            except BaseException:
                self.slots.release()
                raise

        def process_request_thread(self, request, client_address):
            try:
                super().process_request_thread(request, client_address)
            finally:
                self.slots.release()

    class Handler(BaseHTTPRequestHandler):
        # Chromium uses ETag validators on HTTP/1.1. Close after each
        # response so idle keep-alive sockets cannot hold all eight slots.
        protocol_version = "HTTP/1.1"
        # Allow slow links to make progress, but retire abandoned clients.
        timeout = 90

        def do_GET(self):
            request = urlsplit(self.path)
            host = self.headers.get("Host")
            if host != f"127.0.0.1:{self.server.server_port}" and not (proxy_host and host == proxy_host):
                return self.send_error(403)
            # Some proxies strip the mount path before forwarding it.
            path = request.path
            if prefix and path.startswith(prefix + "/"):
                path = path[len(prefix):]
            compress = profiles.gzip_ok(self.headers.get("Accept-Encoding",""))
            layout = None
            stride = 0
            etag = None
            unchanged = False
            encoded = False
            try:
                if path == "/":
                    data = standalone or PAGE.read_bytes()
                    mime = "text/html"
                elif path in pages:
                    data = pages[path]
                    mime = "text/html"
                elif path in metadata:
                    data=metadata[path]
                    mime="application/json"
                elif path in profiles_by_path:
                    active=profiles_by_path[path]
                    data=active.read(path)
                    layout=clock_profiles.LAYOUT
                    stride=active.strides[path]
                    start=profiles.matched_prefix(data,self.headers.get("X-Titan-Prefix",""),alignment=stride)
                    data=data[start:]
                    mime="application/octet-stream"
                elif path == "/data/runs.json":
                    doc = dict(schema=2, updated=time.time(),runs=run_catalog(runs))
                    doc.update(features)
                    data = json.dumps(doc,allow_nan=False).encode()
                    mime = "application/json"
                elif path in routes:
                    run,key = routes[path]
                    version = request.query.removeprefix("v=")
                    requested = self.headers.get("X-Titan-Layout")
                    if key == "frames.f32" and requested in (profiles.LAYOUT,profiles.DELTA):
                        layout = requested
                        if layout == profiles.DELTA:
                            stride = (run.packed_stride if run.snapshot is not None else
                                      profiles.fixed_stride(json.loads(run.read("frames.json",version))))
                            if not stride:
                                raise ValueError("No fixed frame stride")
                        encoded = (compress and run.snapshot is not None and not run.compact
                                   and run.packed_stride == stride)
                    data = run.read(key, version, encoded=encoded)
                    if layout:
                        start = 0
                        # Only revalidate complete profiles, after both version checks.
                        # Hash the actual source, even for same-size rewrites. A frozen
                        # gzip file and a raw stream have distinct validator domains.
                        if "X-Titan-Prefix" not in self.headers:
                            kind = "packed" if encoded else "raw"
                            etag = f'W/"{layout}-{stride}-{kind}-{hashlib.sha256(data).hexdigest()}"'
                            unchanged = self.headers.get("If-None-Match") == etag
                        if not encoded and not unchanged:
                            start = profiles.matched_prefix(data,self.headers.get("X-Titan-Prefix",""))
                            data = profiles.planes(profiles.frame_delta(data[start:],stride))
                    elif key in ("frames.json","perf.csv") and self.headers.get("X-Titan-Layout") == profiles.TEXT_LAYOUT:
                        layout = profiles.TEXT_LAYOUT
                        start = profiles.matched_prefix(data,self.headers.get("X-Titan-Prefix",""),alignment=1)
                        data = data[start:]
                    mime = {"frames.json":"application/json", "frames.f32":"application/octet-stream",
                            "perf.csv":"text/csv"}[key]
                else:
                    return self.send_error(404)
            except (OSError, ValueError, KeyError, TypeError, IndexError, ArithmeticError):
                return self.send_error(409, "Run changed or data unavailable. Refresh to retry.")
            if compress and not unchanged and not encoded and len(data) >= 1024:
                with self.server.compressor:
                    data = gzip.compress(data,compresslevel=6,mtime=0)
                encoded = True
            self.send_response(304 if unchanged else 200)
            self.send_header("Connection","close")
            self.send_header("Vary","Accept-Encoding, X-Titan-Layout, X-Titan-Prefix")
            self.send_header("Cache-Control","private, no-cache, must-revalidate" if etag else "no-store")
            if etag:
                self.send_header("ETag",etag)
            if unchanged:
                self.end_headers()
                return
            if encoded:
                self.send_header("Content-Encoding","gzip")
            if layout:
                self.send_header("X-Titan-Layout",layout)
                if stride:
                    self.send_header("X-Titan-Stride",str(stride))
                self.send_header("X-Titan-Offset",str(start))
            self.send_header("Content-Type",mime)
            self.send_header("Content-Length",str(len(data)))
            self.send_header("Referrer-Policy","no-referrer")
            self.send_header("X-Robots-Tag","noindex, nofollow")
            self.send_header("X-Content-Type-Options","nosniff")
            self.send_header("Content-Security-Policy","default-src 'self'; script-src 'unsafe-inline'; style-src 'unsafe-inline'; img-src data:; frame-ancestors 'none'")
            self.end_headers()
            try:
                self.wfile.write(data)
            except ConnectionError:
                pass  # Browser cancelled an in-flight download.

    return Viewer(("127.0.0.1",port),Handler)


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


def serve(paths, port, info, *, funnel=False, **attachments):
    host = funnel_host() if funnel else None
    prefix = "/titan-" + secrets.token_hex(16) if funnel else ""
    with server(paths, port, info, proxy_host=host, prefix=prefix, **attachments) as http:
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
