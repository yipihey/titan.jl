"""Cross-check fixed-state parcel diagnostics and extract the first interior face."""
import argparse
import csv
import hashlib
import json
import math
import struct
import tempfile
from pathlib import Path
import sys
import tomllib

from explorer.serve import LEDGERS, join_steps
from cloud_parcel_pressure import pressure_share


def rows(path):
    with path.open() as stream:
        for row in csv.DictReader(stream):
            yield {key:float(val) for key,val in row.items() if val and val!="missing"}


def verify(path, run, start, stop, output, reference=None):
    cfg = tomllib.loads((run/"config.toml").read_text())
    alpha = cfg["convection"]["alpha_mlt"]
    n = tomllib.loads((run/"status.toml").read_text())["nz"]
    baseline = {} if reference is None else {
        (r["step"],r["zone"]):r for r in rows(reference) if start <= r["step"] <= stop}
    with (run/"diagnostics.csv").open() as stream:
        clocks = {}
        for row in csv.DictReader(stream):
            step = int(float(row["step"]))
            if step in clocks:
                raise ValueError("Duplicate step")
            clocks[step] = float(row["time_s"])
            if step == stop:
                break
    worst = {}
    def check(key,x,y,scale):
        err = abs(x-y)/scale if scale else abs(x-y)
        worst[key] = max(worst.get(key,0),err)
        # The two expressions independently round the scale height,
        # products, square root and quotient. Use gross terms in sums.
        if err > 32*sys.float_info.epsilon:
            raise ValueError(f"{key} mismatch at step {step}, zone {zone}: {x} vs {y}")
    first_face, peaks = [], []
    groups = []
    data = rows(path)
    for step in range(start,stop+1):
        peak = None
        group = []
        for zone in range(1,n):
            r = next(data)
            if (r["step"],r["zone"],r["time_s"]) != (step,zone,clocks[step]):
                raise ValueError("Misaligned parcel record")
            if not all(math.isfinite(x) for x in r.values()):
                raise ValueError("Nonfinite parcel")
            if (step,zone) in baseline:
                b = baseline.pop((step,zone))
                if any(r[k]!=b[k] for k in b.keys() & r.keys()):
                    raise ValueError(f"Previous balance replay disagrees at {(step,zone)}")
            w,a,U,g,L = (r[k] for k in ("speed","a","U","g","ell"))
            # First reconstruct from the acceleration law instead of
            # multiplying a temperature contrast by the EOS expansion.
            drive = a*a*r["sup"]/L
            loss = 2*a*U*w/L
            gross = abs(drive)+abs(loss)
            deficit = 4*(drive-loss)/g
            scale = 4*gross/g
            check("deficit",r["deficit"],deficit,scale)
            check("buoyancy",r["buoyancy"],drive-loss,gross)
            check("local_acc",r["local_acc"],drive-loss-w*w/L,gross+w*w/L)
            check("delta",r["delta"],8*a*a/(g*L*alpha),r["delta"])
            heat = r["rho"]*w*r["cp"]*r["T"]
            check("flux",r["flux"],heat*deficit/r["delta"],abs(heat)*scale/r["delta"])
            r.update(drive=4*drive/g,loss=4*loss/g)
            if "gas_inner" in r:
                change = r["T"] * r["theta"]
                if r["T"] != (r["T_inner"]+r["T_outer"])/2:
                    raise ValueError("Face and shell temperatures differ")
                for side in ("inner", "outer"):
                    r["q_"+side] = (pressure_share(r["eq_"+side], r["gas_"+side],
                                                    r["T_"+side], change)
                                     if change >= 0 else math.nan)
            group.append(r)
            if zone == 1:
                first_face.append(r)
            if w>0 and (peak is None or abs(deficit)>abs(peak["deficit"])):
                peak = r
        groups.append(group)
        if peak is not None:
            peaks.append(peak)
    if next(data,None) is not None or baseline:
        raise ValueError("Extra or missing parcel records")
    print("maximum scaled errors",worst)
    for subset in (first_face,peaks):
        moving = [r for r in subset if r["speed"]>0]
        if moving:
            for label,group in (("first", [r for r in moving if abs(r["deficit"])>=1]),
                                ("peak",[max(moving,key=lambda r:abs(r["deficit"]))])):
                if group:
                    r = group[0]
                    print(label,len(group),int(r["step"]),int(r["zone"]),r["deficit"],r["flux"])
    with (output/"face.csv").open("x",newline="") as stream:
        writer = csv.DictWriter(stream,fieldnames=list(first_face[0]),lineterminator="\n")
        writer.writeheader()
        writer.writerows(first_face)


    return groups


# The kth record is the outer face of zone k. The surface has no
# neighbour, so all added fields there are unavailable.
FIELDS = {
    "theta":"Linear parcel temperature excess ΔT/T at the outer face, including eddy losses. Dimensionless.",
    "deficit":"Linear density deficit −Δρ/ρ at constant pressure on the outer face. Positive means lighter. Magnitudes near one challenge the small perturbation assumption.",
    "drive":"Driving contribution to the dimensionless linear density deficit at the outer face.",
    "loss":"Radiative loss subtracted from the dimensionless linear density deficit at the outer face.",
    "speed":"Turbulent speed w at the outer face [cm/s]. A stationary face carries no heat even with nonzero contrast.",
    "flux":"Convective heat flux at the outer face [erg cm⁻² s⁻¹], positive outwards.",
    "buoyancy":"Local buoyancy contribution to dw/dt at the outer face [cm/s²], before drag and transport.",
}


def publish(path,run,start,stop,output,manifest,reference):
    if output.exists() or run.resolve() in (output.resolve(),*output.resolve().parents):
        raise ValueError("Choose a fresh directory outside the managed run")
    if not 1 <= start <= stop <= tomllib.loads((run/"latest.toml").read_text())["step"]:
        raise ValueError("Expected committed accepted steps")
    hashes = {name:h for h,name in map(str.split,manifest.read_text().splitlines())}
    def digest(file):
        with file.open("rb") as stream:
            return hashlib.file_digest(stream,"sha256").hexdigest()
    inputs = ["config.toml","boundary.toml","provenance.json"]
    inputs.extend(f"ck/ck_{i:09d}.h5" for i in range(start,stop+1))
    for name in inputs:
        if digest(run/name) != hashes[name]:
            raise ValueError(f"Changed input {name}")

    source = run/"export"
    meta = json.loads((source/"frames.json").read_text())
    fields = meta["fields"]
    stride = len(fields)*4
    columns = FIELDS.copy()
    with path.open() as stream:
        if "gas_inner" in next(csv.reader(stream)):
            for side in ("inner","outer"):
                columns["q_"+side] = (
                    f"At this zone’s outer face, LTE radiation pressure increase divided by "
                    f"the {side} shell’s gas pressure for the warm contrast ΔT = T_face θ. "
                    "Above 1 the parcel cannot balance pressure. Negative contrasts are omitted. "
                    "Check speed for active transport. This tests an assumption, not the evolved field.")
    # Recent native exports already carry the original face terms.
    # Verify them against the separate replay before adding any new
    # columns (e.g. the warm-parcel pressure test).
    native = {k[7:]:i for i,(k,_) in enumerate(fields) if k.startswith("parcel_")}
    if native and (not FIELDS.keys() <= native.keys() or "parcel_replay" in meta):
        raise ValueError("Incomplete native parcel fields or duplicate replay")
    added = [["parcel_"+k,d] for k,d in columns.items() if k not in native]
    fields.extend(added)
    for filename, names in LEDGERS.items():
        join_steps(meta,run/filename,names)
    i,j = (meta["scalars"].index(k) for k in ("step","time_s"))
    frames = [f for f in meta["frames"] if start <= f["s"][i] <= stop]
    meta["frames"] = frames
    # Publish a complete directory only after all input and layout checks.
    with tempfile.TemporaryDirectory(dir=output.parent) as temp:
        stage = Path(temp)/"profiles"
        stage.mkdir()
        groups = verify(path,run,start,stop,stage,reference)
        with (source/"frames.f32").open("rb") as raw, (stage/"frames.f32").open("xb") as dest:
            for f,group in zip(frames,groups,strict=True):
                n = f["n"]
                if (f["s"][i],f["s"][j],n) != (group[0]["step"],group[0]["time_s"],len(group)+1):
                    raise ValueError("Frame and replay differ")
                raw.seek(f["off"])
                block = raw.read(n*stride)
                if len(block) != n*stride:
                    raise ValueError("Truncated input")
                f["off"] = dest.tell()
                dest.write(block)
                for k in columns:
                    values = struct.pack(f"<{n}f",*(r[k] for r in group),math.nan)
                    if k not in native:
                        dest.write(values)
                    else:
                        offset = 4*n*native[k]
                        if block[offset:offset+4*(n-1)] != values[:-4] or not math.isnan(
                                struct.unpack_from("<f",block,offset+4*(n-1))[0]):
                            raise ValueError(f"Native {k} differs from the replay")
        # Keep solver history for the accepted-duration clock in the viewer.
        with (source/"perf.csv").open() as src, (stage/"perf.csv").open("x") as dst:
            dst.write(src.readline())
            for step,line in enumerate(src,1):
                if not line.endswith("\n") or int(line.split(",",1)[0]) != step:
                    raise ValueError("Incomplete solver history")
                if step >= start:
                    dst.write(line)
                if step == stop:
                    break
            else:
                raise ValueError("Missing final solver record")
        solver = json.loads((run/"provenance.json").read_text())
        scripts = ("cloud_contrast.jl","cloud_energy.jl","verified_cloud.jl",
                   "parcel_profiles.py","cloud_parcel_pressure.py","cloud_travel.py",
                   "explorer/serve.py","experiment.jl")
        meta["parcel_replay"] = dict(source=run.name,first=start,last=stop,
            source_id=hashlib.sha256(json.dumps(solver["files"],sort_keys=True).encode()).hexdigest(),
            solver=solver["git"],original_sha256=hashes["provenance.json"],
            analysis={k:digest(Path(__file__).parent/k) for k in scripts},
            manifest_sha256=digest(manifest),contrast_sha256=digest(path),
            location="zone outer face",precision="Float32")
        (stage/"frames.json").write_text(json.dumps(meta,allow_nan=False,separators=(",",":")))
        stage.rename(output)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("path",type=Path)
    parser.add_argument("run",type=Path)
    parser.add_argument("start",type=int)
    parser.add_argument("stop",type=int)
    parser.add_argument("output",type=Path)
    parser.add_argument("manifest",type=Path)
    parser.add_argument("--reference",type=Path)
    publish(**vars(parser.parse_args()))
