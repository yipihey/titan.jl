"""Build a read-only explorer run from verified coupled IR frames."""
import json
import math
from pathlib import Path
import struct
import sys
import tomllib
from tempfile import TemporaryDirectory

from pack_trial_frames import Trial, identity, profiles, rows, serve, sha, write
from stream_series import restart_steps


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


def recorded_pairs(path, steps, angular):
    """Validate in-process measurements against the accepted clock and angular field."""
    digest = sha(Path(__file__).with_name("cloud_stream_observe.jl").read_bytes())
    data = rows(path)
    if not data or len(data)%2:
        raise ValueError("Incomplete stage recording")
    start = int(data[0]["step"])
    for k, pair in enumerate(zip(data[::2], data[1::2], strict=True), start):
        if k not in steps or any(r["recorder"] != digest or r["angular"] != angular[k] or
                any(r[name] != steps[k][name] for name in ("step","time","time_lo","dt")) for r in pair):
            raise ValueError("Wrong recorder, clock or angular state")
        for field, total in (("newton","niters"), ("gmres","gmres")):
            other = int(steps[k][total])-sum(int(r[field]) for r in pair)
            if other < 0 or any(int(r["other_"+field]) != other for r in pair):
                raise ValueError("Inconsistent work outside retained stages")
        yield k, pair


def join_stage_replay(index, trial, replay, *newton, recorded=()):
    """Expose the measured subset of stage fields on replays and recorded legs."""
    steps = {int(r["step"]):r for r in rows(trial/"steps.csv")}
    angular = {int(r["step"]):r["angular"] for r in rows(trial/"restart.csv")}
    fixed = replay/"fixed"
    matches = rows(replay/"audit/comparison.csv")
    fixed_steps = rows(fixed/"steps.csv")
    restarts = rows(fixed/"restart.csv")
    lines = rows(fixed/"lines.csv")
    keys = ("solves","newton","gmres","relative","thermal")
    columns = [f"h2_{stage}_{field}" for stage in serve.STAGES for field in keys]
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
        observed = dict(recorded_pairs(path, steps, angular))
        if pairs.keys() & observed.keys() or not observed.keys() <= frames.keys():
            raise ValueError("Overlapping or absent recorded step")
        pairs.update(observed)
        stamp = identity([stamp, list(observed.values())])
        span = str(min(observed)) if len(observed)==1 else f"{min(observed)}–{max(observed)}"
        note += f" Recorded directly at {span}."
    for k,pair in pairs.items():
        r = steps[k]
        values = []
        for x,stage in zip(pair,serve.STAGES,strict=True):
            if x["stage"]!=stage or x["step"]!=r["step"]:
                raise ValueError("Mismatched H₂ stage")
            work = [int(x[j]) for j in keys[:3]]
            errors = [float(x[j]) for j in keys[3:]]
            if work[0]<1 or min(work)<0 or any(not 0<=e<=float(r["balance"]) for e in errors):
                raise ValueError("Invalid stage record")
            values.extend(work+errors)
        # A failed shared endpoint may add work to the accepted attempt.
        # Keep the strict equality check for historical exact replays.
        retained = sum(int(x["newton"]) for x in pair)
        if (retained>int(r["niters"]) or (k in replay_steps and retained!=int(r["niters"])) or
            sum(int(x["gmres"]) for x in pair)>int(r["gmres"]) or
            max(float(x[j]) for x in pair for j in keys[3:])!=float(r["balance"])):
            raise ValueError("Inconsistent stage totals")
        frames[k]["s"][-len(columns):] = values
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


def pack(trial, frames, dest, replay=None, *newton, lw=None, recorded=()):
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
    for k, (r, c, check, restart) in enumerate(zip(rows(trial/"steps.csv"), rows(trial/"cost.csv"),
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
        perf.append(dict(step=k,t_s=r["time"],dt_s=r["dt"],wall_s=c["time"],mode="trbdf2",
                         newton_iters=r["niters"],err_est=r["err_est"],rej_newton=restart["newton_rejections"],
                         rej_err=restart["error_rejections"],rho_c=check["centre_rho"],T_c=check["centre_T"],
                         time_lo_s=r["time_lo"]))
        solver.append(dict(step=k,time_s=r["time"],dt_s=r["dt"],time_lo_s=r["time_lo"],mode="trbdf2",
                           newton=r["niters"],gmres=r["gmres"],error_estimate=r["err_est"],
                           rejected_newton=restart["newton_rejections"],rejected_error=restart["error_rejections"],
                           h2_transfers=restart["transfers"],h2_reuses=restart["reuses"]))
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
    details = dict(label="ABN02 · infrared characteristics", regular_sphere=True, transient_ir=True,
                   h2_cia=True, source_id=source, provenance_id=identity(stamp),
                   review="Experimental streaming trial from Run 63’s initial state. "
                          "Direct infrared power in energy rows. Imposed comparison clocks through 23, "
                          "adaptive thereafter. "+cost_note)
    with TemporaryDirectory() as tmp:
        files = Path(tmp)
        write(files/"perf.csv", perf)
        write(files/"solver.csv", solver)
        serve.join_steps(index, files/"solver.csv", serve.LEDGERS["solver.csv"])
        if lw:
            frames = files/"export"
            frames.mkdir()
            (frames/"frames.json").write_text(json.dumps(index,allow_nan=False))
            (frames/"frames.f32").write_bytes(raw)
        profiles.pack(Trial(frames,index,details,files/"perf.csv"),dest)
    profiles.inspect_snapshot(dest)


if __name__ == "__main__":
    lw = Path(sys.argv.pop(1).split("=",1)[1]) if len(sys.argv)>1 and sys.argv[1].startswith("--lw=") else None
    recorded = []
    while len(sys.argv)>1 and sys.argv[1].startswith("--recorded="):
        recorded.append(Path(sys.argv.pop(1).split("=",1)[1]))
    if len(sys.argv)<4:
        raise SystemExit("Expected [--lw=DIR] [--recorded=CSV...] TRIAL FRAMES OUT [VERIFIED_RETRIES [VERIFIED_NEWTON...]]")
    pack(*map(Path,sys.argv[1:]),lw=lw,recorded=recorded)
