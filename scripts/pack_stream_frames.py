"""Build a read-only explorer run from verified coupled IR frames."""
import json
import math
from pathlib import Path
import struct
import tomllib
from tempfile import TemporaryDirectory

from pack_trial_frames import Trial, identity, profiles, rows, serve, sha, write
from stream_series import restart_steps
from stream_progress import FIELDS, stage_values
from cloud_retry_cost import GAMMA, C2


def newton_pairs(folder, trial, steps, angular):
    """Read the last two completed stages of an exact single-step replay."""
    stages = rows(folder/"stages.csv")
    for v in rows(folder/"verified.csv"):
        k = int(v["step"])
        if (sha((trial/f"checkpoint-{k}"/"stream.h5").read_bytes())!=v["checkpoint"] or
                angular[k]!=v["angular"]):
            raise ValueError("Wrong Newton replay checkpoint")
        path = folder/str(k)
        solves = rows(path/"solves.csv")
        closure = {int(r["solve"]):r for r in rows(path/"closure.csv")}
        if (len(solves)!=int(v["solves"]) or
                sum(int(r["gmres"]) for r in solves)!=int(steps[k]["gmres"]) or
                any(int(r["solve"])!=i or int(r["step"])!=k for i,r in enumerate(solves,1))):
            raise ValueError("Inconsistent Newton solves")
        retained = [s for s in stages if int(s["step"])==k and s["retained"]=="1"]
        pair = []
        for s,stage,label,theta in zip(retained,serve.STAGES,("TR","BDF"),(.5,1.),strict=True):
            start,end = int(s["first"])-1,int(s["last"])
            group = solves[start:end]
            c = closure[end]
            if (not 0<=start<end<=len(solves) or s["stage"]!=label or s["outcome"]!="ok" or
                (pair and start!=previous) or int(c["step"])!=k or
                any(float(r["theta"])!=theta or r["converged"]!="true" or int(r["iteration"])!=i
                    for i,r in enumerate(group,1)) or
                sum(int(r["niters"]) for r in group)!=int(s["newton"]) or
                sum(int(r["gmres"]) for r in group)!=int(s["gmres"])):
                raise ValueError("Inconsistent retained stage")
            previous = end
            pair.append(dict(step=v["step"],stage=stage,solves=len(group),newton=s["newton"],
                             gmres=s["gmres"],relative=c["relative"],thermal=c["thermal"]))
        if previous!=len(solves):
            raise ValueError("Missing endpoint")
        yield k,pair,v


def recorded_pairs(path):
    """Group consecutive direct stage measurements without dropping partial pairs."""
    data = rows(path)
    if not data or len(data)%2:
        raise ValueError("Incomplete stage recording")
    start = int(data[0]["step"])
    for k, pair in enumerate(zip(data[::2], data[1::2], strict=True), start):
        yield k,pair


def join_stage_replay(index, trial, replay, *newton, recorded=()):
    """Expose the measured subset of stage fields on replays and recorded legs."""
    steps = {int(r["step"]):r for r in rows(trial/"steps.csv")}
    angular = {int(r["step"]):r["angular"] for r in rows(trial/"restart.csv")}
    fixed = replay/"fixed"
    matches = rows(replay/"audit/comparison.csv")
    fixed_steps = rows(fixed/"steps.csv")
    restarts = rows(fixed/"restart.csv")
    lines = rows(fixed/"lines.csv")
    columns = [f"h2_{stage}_{field}" for stage in serve.STAGES for field in FIELDS]
    frames = serve.extend_frames(index,columns)
    if not fixed_steps or len(lines)!=2*len(fixed_steps):
        raise ValueError("Incomplete H₂ replay")
    previous = int(fixed_steps[0]["step"])-1
    pairs = {}
    for i,(r,m,b) in enumerate(zip(fixed_steps,matches,restarts,strict=True)):
        k = int(r["step"])
        if (k!=previous+1 or steps.get(k)!=r or k not in frames or
            b["step"]!=r["step"] or b["angular"]!=angular[k] or
            any(r[j]!=m[j] for j in ("step","time","time_lo","dt")) or
            any(m[j]!="true" for j in ("same_time","same_state","same_data"))):
            raise ValueError("Stage trace does not match the accepted trajectory")
        previous = k
        pairs[k] = lines[2*i:2*i+2]
    stamp = identity([matches,fixed_steps,restarts,lines])
    coverage = f"{fixed_steps[0]['step']}–{previous}"
    if newton:
        extra = [pair for folder in newton for pair in newton_pairs(folder,trial,steps,angular)]
        for k,pair,_ in extra:
            if k in pairs or k not in frames:
                raise ValueError("Overlapping or absent replay step")
            pairs[k] = pair
            coverage += f", {k}"
        stamp = identity([stamp,extra])
    note = f" H₂ stage counts from exact replay at steps {coverage} only."
    replay_steps = set(pairs)
    for path in recorded:
        observed = dict(recorded_pairs(path))
        if (pairs.keys() & observed.keys() or not observed.keys() <= frames.keys() or
                not observed.keys() <= steps.keys() or not observed.keys() <= angular.keys()):
            raise ValueError("Overlapping or absent recorded step")
        pairs.update(observed)
        stamp = identity([stamp,list(observed.values())])
        span = str(min(observed)) if len(observed)==1 else f"{min(observed)}–{max(observed)}"
        note += f" Recorded directly at {span}."
    for k,pair in pairs.items():
        digest = None if k in replay_steps else angular[k]
        frames[k]["s"][-len(columns):] = stage_values(steps[k],pair,angular=digest)
    return stamp, note


def join_lw(index, raw, hashes, folder):
    """Add only the fully tied LW faces, aligned with outer shell edges."""
    manifest = rows(folder/"index.csv")
    sample = rows(folder/"faces.csv")
    note = (" Group 3 (11.2–13.59 eV) at the outer face of each shell. "
            "Only fully thin interior faces. Other faces and the initial state are missing.")
    fields = [
        ["lw_power","Measured comoving luminosity in erg s⁻¹, positive outward."+note],
        ["lw_required","Luminosity from the upwind energy and angular H/J, including the bath correction, in erg s⁻¹."+note],
        ["lw_relative","Absolute flux residual divided by max(cE left, cE right, |flux|, |bath correction|)."+note],
        ["lw_flux_ratio","|Flux + bath correction| divided by c times the larger neighboring energy density. The thin equation requires a value at most one. Missing if both energies vanish."+note],
    ]
    keys = ("lw_face_count","lw_peak_relative","lw_peak_gap","lw_peak_ratio")
    frames = serve.extend_frames(index,keys)
    if (set(frames)!=set(range(len(hashes)+1)) or len(manifest)!=len(hashes)
            or any(f[0] in {k for k,_ in fields} for f in index["fields"])):
        raise ValueError("Wrong LW frame set")
    binary = bytearray()
    cursor = 0
    c = 2.99792458e10
    for k in range(len(frames)):
        frame = frames[k]
        size = frame["n"]
        start = frame["off"]
        frame["off"] = len(binary)
        binary.extend(raw[start:start+size*4*len(index["fields"])])
        cols = [[math.nan]*size for _ in fields]
        if k:
            record = manifest[k-1]
            s = dict(zip(index["scalars"],frame["s"],strict=True))
            n = int(record["count"])
            if (int(record["step"])!=k or record["digest"]!=hashes[k-1] or
                    int(record["nz"])!=size or not 0<=n<size or
                    (float(record["time"]),float(record["time_lo"]))!=(s["time_s"],s["time_lo_s"])):
                raise ValueError("Wrong LW checkpoint or clock")
            previous = 1
            gaps,errors,ratios = [],[],[]
            for row in sample[cursor:cursor+n]:
                face = int(row["face"])
                if not (int(row["step"])==k and previous<face<=size):
                    raise ValueError("Misplaced LW face")
                previous = face
                tau,h,left,right,flux,bath,area = (float(row[x]) for x in
                    ("tau","h","left","right","flux","bath","area"))
                if not (0<=tau<=0.1 and -1<=h<=1 and 0<area<math.inf and
                        all(math.isfinite(v) for v in (left,right,flux,bath)) and min(left,right)>=0):
                    raise ValueError("Invalid LW inputs")
                upwind = h*(left if h>=0 else right)
                defect = (flux+bath)/c-upwind
                scale = max(left,right,abs(flux)/c,abs(bath)/c)
                ratio = abs(defect)/scale if scale else 0.
                target = c*upwind-bath
                if (target,c*defect,ratio)!=tuple(float(row[v]) for v in ("target","gap","relative")):
                    raise ValueError("Wrong LW equation")
                envelope = c*max(left,right)
                speed_ratio = abs(flux+bath)/envelope if envelope else math.nan
                if math.isfinite(speed_ratio):
                    ratios.append(speed_ratio)
                for col,value in zip(cols,(area*flux,area*target,ratio,speed_ratio),strict=True):
                    col[face-2] = value
                gaps.append(abs(area*(c*defect)))
                errors.append(ratio)
            if len(gaps)!=n:
                raise ValueError("Incomplete LW faces")
            frame["s"][-len(keys):] = [n,max(errors,default=None),max(gaps,default=None),
                                      max(ratios,default=None)]
            cursor += n
        for col in cols:
            binary.extend(struct.pack(f"<{size}f",*col))
    if cursor!=len(sample):
        raise ValueError("Extra LW rows")
    index["fields"].extend(fields)
    return binary,identity([manifest,sample])


def join_boundary(index, trial, path):
    """Recover the signed energy residual with the actual IR boundary flux."""
    records = rows(path)
    names = ("stream_lab_imbalance","stream_boundary_shift","imbalance","h2_escaped_erg")
    frames = serve.extend_frames(index,names)
    if set(frames)!=set(range(len(records)+1)):
        raise ValueError("Incomplete IR boundary series")
    for k,(r,s) in enumerate(zip(records,rows(trial/"steps.csv"),strict=True),1):
        keys = ("step","time","time_lo","dt","imbalance","escaped_erg")
        if int(s["step"])!=k or any(float(s[key])!=float(r[key]) for key in keys):
            raise ValueError("IR boundary table belongs to a different step history")
        tr = float(r["tr_ray"])-float(r["tr_lab"])
        bdf = float(r["bdf_ray"])-float(r["bdf_lab"])
        raw = float(r["imbalance"])
        values = [raw,math.fsum([tr,bdf]),math.fsum([raw,tr,bdf]),float(r["escaped_erg"])]
        if not all(map(math.isfinite,values)):
            raise ValueError("Nonfinite energy term")
        frames[k]["s"][-len(names):] = values
    return identity(records)


def join_energy(index, raw, paths, steps, checked, hashes):
    """Attach sparse, independently verified step records from check_stream_closure.py."""
    note = ("Signed gas residual per shell with H₂ held fixed. Each stage includes its "
            "time weight and uses the same whole-step |escaping H₂ energy| as divisor. "
            "Float32. Missing for zero escape or an unaudited step.")
    fields = [[f"gas_{key}_fraction",note] for key in ("tr","bdf")]
    if set(f[0] for f in fields).intersection(f[0] for f in index["fields"]):
        raise ValueError("Duplicate gas profiles")
    columns = ("tr_gas_erg","bdf_gas_erg","held_gas_erg","h2_refresh_erg","energy_remainder_erg")
    frames = serve.extend_frames(index,columns)
    records = {}
    observer = sha(Path(__file__).with_name("stream_energy_observer.jl").read_bytes())
    for path in paths:
        entries = json.loads(path.read_bytes())
        if not entries:
            raise ValueError("Empty energy audit")
        for r in entries:
            k = int(r["step"]["step"])
            line,band,ledger = r["line"],r["band"],r["closure"]
            if (k in records or k not in frames or k < 1 or r["step"]!=steps[k-1]
                    or r["checkpoint"]!=hashes[k-1] or line["angular"]!=checked[k-1]["angular"]
                    or line["energy_observer"]!=observer or ledger["step"]!=k or int(band["step"])!=k
                    or any(line[key]!=r["step"][key] for key in ("step","time","time_lo","dt","escaped_erg"))):
                raise ValueError("Energy audit belongs to a different step or overlaps another audit")
            records[k] = r
    binary = bytearray()
    b = (1-GAMMA)**2/(GAMMA*(2-GAMMA))
    for k in range(len(frames)):
        frame = frames[k]
        n, offset = frame["n"],frame["off"]
        frame["off"] = len(binary)
        binary.extend(raw[offset:offset+4*n*len(index["fields"])])
        if k not in records:
            binary.extend(struct.pack("<f",math.nan)*(2*n))
            continue
        r = records[k]
        line,band,ledger = r["line"],r["band"],r["closure"]
        s = dict(zip(index["scalars"],frame["s"],strict=True))
        dt, escape = s["dt_s"], s["h2_escaped_erg"]
        if (ledger["adjusted_erg"]!=s["imbalance"] or ledger["escaped_erg"]!=escape
                or ledger["continuum_erg"]!=float(band["signed_erg"])):
            raise ValueError("Mismatched energy budget")
        for name,total in (("held","held_erg"),("escape","escaped_erg")):
            value = dt*(GAMMA*(1+b)*float(line["tr_"+name])+C2*float(line["bdf_"+name]))
            if value!=float(line[total]):
                raise ValueError("Inconsistent H₂ work")
        work = []
        for part,h in (("tr",dt*GAMMA*(1+b)),("bdf",dt*C2)):
            power = r["power"][part]
            if (len(power)!=n or not all(map(math.isfinite,power)) or
                    h*math.fsum(power)!=ledger[part+"_gas_erg"]):
                raise ValueError("Inconsistent shell powers")
            terms = [h*x for x in power]
            work.extend(terms)
            binary.extend(struct.pack(f"<{n}f",*(x/abs(escape) if escape else math.nan for x in terms)))
        gas, change = math.fsum(work),escape-float(line["held_erg"])
        rest = math.fsum([s["imbalance"],-gas,-change,-ledger["continuum_erg"]])
        if (gas,change,rest)!=(ledger["gas_erg"],ledger["refresh_erg"],ledger["remaining_erg"]):
            raise ValueError("Inconsistent energy decomposition")
        frame["s"][-len(columns):] = [ledger["tr_gas_erg"],ledger["bdf_gas_erg"],gas,change,rest]
    index["fields"].extend(fields)
    return binary,identity(records),[records[k]["band"] for k in sorted(records)]


def join_transport(index, coherence, coverage):
    """Keep relative energy errors in native precision, before profile rounding."""
    keys = [f"ir_{stage}_{field}" for stage in ("first","end")
            for field in ("gap","zone","depth")]+["lw_inner_depth","lw_inner_weight"]
    index["scalars"].extend(keys)
    index["frames"][0]["s"].extend([None]*len(keys))
    samples = iter(rows(coherence))
    depth = rows(coverage)
    for k,(frame,lw) in enumerate(zip(index["frames"][1:],depth,strict=True),1):
        if int(lw["step"])!=k or int(lw["face"])!=2:
            raise ValueError("Unexpected central LW face")
        for i in (1,2):
            r = next(samples,None)
            if not r or (int(r["step"]),int(r["stage"]))!=(k,i) or not 1<=int(r["zone"])<=frame["n"]:
                raise ValueError("IR history out of sequence")
            frame["s"].extend([abs(float(r["signed_fraction"])),int(r["zone"]),float(r["depth"])])
        frame["s"].extend([float(lw["tau"]),float(lw["weight"])])
    if next(samples,None) is not None:
        raise ValueError("Unexpected extra IR stage")
    return identity([sha(path.read_bytes()) for path in (coherence,coverage)])


def append_solver_step(perf, solver, k, r, c, check, restart):
    perf.append(dict(step=k,t_s=r["time"],dt_s=r["dt"],wall_s=c["time"],mode="trbdf2",
                     newton_iters=r["niters"],err_est=r["err_est"],rej_newton=restart["newton_rejections"],
                     rej_err=restart["error_rejections"],rho_c=check["centre_rho"],T_c=check["centre_T"],
                     time_lo_s=r["time_lo"]))
    solver.append(dict(step=k,time_s=r["time"],dt_s=r["dt"],time_lo_s=r["time_lo"],mode="trbdf2",
                       newton=r["niters"],gmres=r["gmres"],error_estimate=r["err_est"],
                       rejected_newton=restart["newton_rejections"],rejected_error=restart["error_rejections"],
                       h2_transfers=restart["transfers"],h2_reuses=restart["reuses"]))


def pack(trial, frames, dest, replay=None, *newton, lw=None, recorded=(), boundary=None, energy=(), coherence=None):
    contract = tomllib.loads((frames/"contract.toml").read_text())
    if contract["format"] != "titan-stream-restart-v1" or not contract["ray_rows"]:
        raise ValueError("Expected direct ray power rows")
    source = identity({k: contract[k] for k in ("solver","methods")})
    index = json.loads((frames/"frames.json").read_bytes())
    raw = (frames/"frames.f32").read_bytes()
    checked = rows(frames/"checked.csv")
    if len(index["frames"]) != len(checked)+1 or profiles.frame_size(index) != len(raw):
        raise ValueError("Incomplete frame export")
    names = [f[0] for f in index["fields"]]
    perf, solver, hashes = [], [], []
    steps = rows(trial/"steps.csv")
    for k, (r, c, check, restart) in enumerate(zip(steps, rows(trial/"cost.csv"),
                                                   checked, rows(trial/"restart.csv"), strict=True), 1):
        bundle = trial/f"checkpoint-{k}"
        checkpoint = sha((bundle/"stream.h5").read_bytes())
        if (bundle/"sha256").read_text().strip() != checkpoint or restart["angular"] != check["angular"]:
            raise ValueError("Changed checkpoint")
        hashes.append(checkpoint)
        frame = index["frames"][k]
        s = dict(zip(index["scalars"], frame["s"], strict=True))
        if (any(int(x["step"]) != k for x in (r, c, check, restart)) or
                s["step"] != k or not 0 < float(c["time"]) < math.inf):
            raise ValueError("Different trial steps")
        for key, name in (("time","time_s"), ("time_lo","time_lo_s"), ("dt","dt_s")):
            if not float(r[key]) == float(check[key]) == s[name]:
                raise ValueError("Mismatched time")
        for key, name in (("raw","stream_emission"), ("escaped","stream_out"),
                          ("storage","stream_storage"), ("escaped","stream_fraction")):
            value = float(check[key])
            if name in ("stream_storage","stream_fraction"):
                value /= float(check["raw"])
            if value != s[name]:
                raise ValueError("Incorrect "+name)
        pos = frame["off"]+4*names.index("xH2")*frame["n"]
        if raw[pos:pos+4] != struct.pack("<f",float(check["centre_xH2"])):
            raise ValueError("Mismatched profile")
        append_solver_step(perf, solver, k, r, c, check, restart)
    stamp = dict(checkpoints=hashes, checked=sha((frames/"checked.csv").read_bytes()),
                 frame_data=sha(raw), steps=identity(solver), performance=identity(perf))
    cost_note = "First step includes compilation."
    restarts = restart_steps(trial,len(checked))
    if len(restarts)==1:
        k = restarts[0]
        stamp["resumed_at"] = k
        cost_note = f"Resumed from step {k}. Steps 1 and {k+1} include compilation."
    elif restarts:
        stamp["resumed_at"] = restarts
        starts = ", ".join(str(k+1) for k in restarts)
        cost_note = f"Steps 1, {starts} start new processes and include compilation."
    if recorded and not replay:
        raise ValueError("Supply the original stage replay before extending coverage")
    if replay:
        stamp["stage_replay"],note = join_stage_replay(index,trial,replay,*newton,recorded=recorded)
        cost_note += note
    if lw:
        raw,stamp["lw"] = join_lw(index,raw,hashes,lw)
        cost_note += " LW diagnostics cover fully thin interior faces at accepted endpoints."
    if coherence:
        if not lw:
            raise ValueError("Transport histories require LW coverage")
        stamp["transport"] = join_transport(index,coherence,lw/"coverage.csv")
    if boundary:
        stamp["boundary"] = join_boundary(index,trial,boundary)
        cost_note += " Signed imbalance uses direct IR ray power at the boundary. The unadjusted ledger is also available."
    if energy:
        if not boundary:
            raise ValueError("Energy rows require the direct IR boundary ledger")
        raw,stamp["energy"],bands = join_energy(index,raw,energy,steps,checked,hashes)
        cost_note += f" Signed gas and continuum residuals available for {len(bands)} audited steps."
    details = dict(label="ABN02 · infrared characteristics", regular_sphere=True, transient_ir=True,
                   h2_cia=True, source_id=source, provenance_id=identity(stamp),
                   review="Experimental streaming trial from Run 63’s initial state. "
                          "Direct infrared power in energy rows. Imposed comparison clocks through 23, "
                          "adaptive thereafter. "+cost_note)
    with TemporaryDirectory() as tmp:
        files = Path(tmp)
        write(files/"perf.csv", perf)
        write(files/"solver.csv", solver)
        modes = serve.join_steps(index, files/"solver.csv", serve.LEDGERS["solver.csv"])
        if energy:
            write(files/"radiation_budget.csv",bands)
            serve.join_radiation(index,files/"radiation_budget.csv",modes)
        if lw or energy:
            frames = files/"export"
            frames.mkdir()
            (frames/"frames.json").write_text(json.dumps(index,allow_nan=False))
            (frames/"frames.f32").write_bytes(raw)
        profiles.pack(Trial(frames,index,details,files/"perf.csv"),dest)
    profiles.inspect_snapshot(dest)


if __name__ == "__main__":
    import argparse
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--boundary",type=Path)
    cli.add_argument("--lw",type=Path)
    cli.add_argument("--coherence",type=Path)
    cli.add_argument("--recorded",action="append",type=Path,default=[])
    cli.add_argument("--energy",action="append",type=Path,default=[],
                     help="Audited step powers from check_stream_closure.py --export")
    for name in ("trial","frames","out"):
        cli.add_argument(name,type=Path)
    cli.add_argument("replays",type=Path,nargs="*")
    args = cli.parse_args()
    pack(args.trial,args.frames,args.out,*args.replays,lw=args.lw,recorded=args.recorded,
         boundary=args.boundary,energy=args.energy,coherence=args.coherence)
