"""Build a read-only explorer snapshot from successive, fully recorded z19 runs.

Inputs are managed directories in ancestry order. The child chooses the
parent's last retained step. Solver revisions are recorded per segment.
A change to compensated atomic arithmetic requires an explicit join step.
No simulation state is written. Run from the verification checkout.
"""
import argparse
import csv
import json
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
import tomllib

from check_cloud_resume import compare_checkpoint, require
from cloud_prefix import collect, file_digest, history, performance_clock
from cloud_spectrum import checkpoint
from compare_cloud_states import check_enabled, verify_same_start
from explorer.serve import Run, finite, initial_profiles, join_ledgers
from explorer_profiles import write_snapshot


def encode(data):
    return json.dumps(data,allow_nan=False,sort_keys=True,separators=(",",":")).encode()


def provenance(root):
    info = json.loads((root/"provenance.json").read_bytes())
    require(info["patch_sha256"]==file_digest(root/"changes.patch")==sha256(b"").hexdigest(),
            "Expected a clean solver revision")
    for name,digest in info["files"].items():
        src = root/"source"/name
        require(src.resolve()==src and src.is_relative_to(root/"source") and
                file_digest(src)==digest,"Changed archived source")
    require(file_digest(root/"Manifest.toml")==info["files"]["Manifest.toml"],
            "Different dependency manifest")
    events = [json.loads(line) for line in (root/"events.jsonl").read_text().splitlines()]
    require(events and events[0]["args"]==info["args"] and all(
        event["git"]==info["git"] and (i==0 or event["args"][0]=="resume")
        for i,event in enumerate(events)),"Invalid launch history")
    return info


def join(parent,child,info,enable):
    require(info["args"][0]=="branch" and
            info["parent_provenance_sha256"]==file_digest(parent/"provenance.json"),
            "Unrelated branch")
    pin = child/"parent"
    latest = tomllib.loads((pin/"latest.toml").read_text())
    require(latest=={k:v for k,v in info["parent"].items() if k!="path"},
            "Parent pointer does not match provenance")
    step = latest["step"]
    old,new = checkpoint(parent,step),checkpoint(child,step)
    require(old.name==latest["file"] and latest["sha256"]==file_digest(old)==
            file_digest(checkpoint(pin,step)),"Parent checkpoint digest mismatch")
    for name in ("boundary","config"):
        file = name+".toml"
        require(file_digest(pin/file)==file_digest(parent/file)==latest[name],
                "Changed parent "+name)
    for file in ("boundary.toml","Manifest.toml"):
        require(file_digest(parent/file)==file_digest(child/file),"Changed "+file)
    if step==enable:
        before,after = (tomllib.loads((p/"config.toml").read_text()) for p in (parent,child))
        check_enabled(before,after,"solver","compensated_atomic_lines")
        verify_same_start(old,new,compensated_atomic_lines=True)
    else:
        require(latest["config"]==file_digest(child/"config.toml"),"Changed configuration")
        compare_checkpoint(old,new)
    return step


def concatenate(dest,data):
    header,body = data.split(b"\n",1)
    if dest.exists():
        with dest.open("rb") as stream:
            require(stream.readline()==header+b"\n","Changed ledger columns")
        with dest.open("ab") as stream:
            stream.write(body)
    else:
        dest.write_bytes(data)


def append_profiles(meta,raw,root,diagnostics):
    export = root/"export"
    source = json.loads((export/"frames.json").read_bytes())
    for name in ("fields","scalars"):
        require(source[name]==meta.setdefault(name,source[name]),"Profile schema changed")
    width = 4*len(meta["fields"])
    with (export/"frames.f32").open("rb") as stream:
        for i,row in enumerate(diagnostics):
            f = source["frames"][i]
            require(f["off"]==stream.tell() and f["n"]==float(row["nz"])>0
                    and f["s"]==[finite(row[key]) for key in meta["scalars"]],
                    "Invalid layout or frame disagrees with diagnostics")
            n = width*f["n"]
            block = stream.read(n)
            require(len(block)==n,"Incomplete binary frame")
            if i==0 and meta["frames"]:
                require(meta["frames"][-1]["s"]==f["s"] and raw[-n:]==block,
                        "Changed explorer profile at branch")
                continue
            require(float(row["step"])==len(meta["frames"]),"Gap or duplicate frame")
            meta["frames"].append(dict(f,off=len(raw)))
            raw.extend(block)


def check_performance(point,sample,solver):
    require(performance_clock(point)==(float(sample["time_s"]),float(sample["time_lo_s"])),
            "Performance clock disagrees with checkpoint")
    # wall_s and central quantities are rounded for display in perf.csv.
    pairs = (("dt_s","dt_s"),("newton_iters","newton"),("err_est","error_estimate"),
             ("rej_newton","rejected_newton"),("rej_err","rejected_error"))
    require(point["mode"]==solver["mode"] and all(float(point[k])==float(solver[v]) for k,v in pairs),
            "Performance table disagrees with solver")


def assemble(roots,starts,infos,stop,work):
    meta = dict(frames=[],lineage=[])
    raw = bytearray()
    files = {name+".csv":work/(name+".csv") for name in
             ("solver","conservation","h2_stages","radiation_budget","radiation_midpoints","step_errors")}
    for root,start,end,info in zip(roots,starts,starts[1:]+[stop],infos,strict=True):
        segment = collect(root,end,start=start)
        rows = list(csv.DictReader(segment["diagnostics.csv"].decode().splitlines()))
        append_profiles(meta,raw,root,rows)
        perf,items = history(root/"export/perf.csv",((k,None) for k in range(start+1,end+1)))
        solver = csv.DictReader(segment["solver.csv"].decode().splitlines())
        for point,sample,accepted in zip(items,rows[1:],solver,strict=True):
            check_performance(point,sample,accepted)
        concatenate(work/"perf.csv",perf)
        for name,path in files.items():
            if name in segment:
                concatenate(path,segment[name])
            else:
                require(name=="step_errors.csv","Missing "+name)
        meta["lineage"].append(dict(first=start+int(start>0),last=end,commit=info["git"],
            provenance_id=file_digest(root/"provenance.json"),config=file_digest(root/"config.toml"),
            source_id=sha256(json.dumps(info["files"],sort_keys=True).encode()).hexdigest(),
            prefix=sha256(segment["prefix.sha256"]).hexdigest(),
            parent_checkpoint=info.get("parent",{}).get("sha256"),
            compensated_atomic_lines=tomllib.loads((root/"config.toml").read_text())["solver"].get(
                "compensated_atomic_lines",False)))
    require(len(meta["frames"])==stop+1,"Incomplete trajectory")
    join_ledgers(meta,files)
    initial = initial_profiles(infos[0])
    if initial:
        meta["abn02"] = initial
    return meta,bytes(raw)


def build(roots,stop,out,enable=None):
    roots = [p.resolve(strict=True) for p in roots]
    require(roots and not out.exists() and all(not out.resolve().is_relative_to(r) for r in roots),
            "Use a new output outside all input directories")
    infos = [provenance(r) for r in roots]
    require(infos[0]["args"][:2]==["run","z19"] and "parent" not in infos[0],
            "Expected an original z19 cloud")
    starts = [0]+[join(a,b,i,enable) for a,b,i in zip(roots[:-1],roots[1:],infos[1:],strict=True)]
    require(starts==sorted(set(starts)) and starts[-1]<stop and
            (enable is None or enable in starts[1:]),"Invalid branch order or arithmetic switch")
    with TemporaryDirectory(dir=out.parent) as temp:
        work = Path(temp)
        meta,raw = assemble(roots,starts,infos,stop,work)
        entry = Run(roots[0],1,lambda _:{}).describe()
        # Identify the ordered revisions together. There is no single commit.
        entry.pop("commit",None)
        entry.pop("compensated_atomic_lines",None)
        entry.update(label=f"z19 cloud · {len(roots)} solver segments through step {stop}",
                     source_id=sha256(encode([s["source_id"] for s in meta["lineage"]])).hexdigest(),
                     provenance_id=sha256(encode(meta["lineage"])).hexdigest(),frames=stop+1)
        write_snapshot(work/"snapshot",entry,encode(meta),raw,(work/"perf.csv").read_bytes(),compact=True)
        (work/"snapshot").rename(out)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--through",type=int,required=True)
    parser.add_argument("--enable-atomic-at",type=int)
    parser.add_argument("--out",type=Path,required=True)
    parser.add_argument("runs",type=Path,nargs="+")
    args = parser.parse_args()
    build(args.runs,args.through,args.out,args.enable_atomic_at)
