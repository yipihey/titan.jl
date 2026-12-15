"""Verify an offline chemistry trial before packing a read-only binary replay."""
import csv
import hashlib
import json
import math
from pathlib import Path
import runpy
import struct
import sys
from tempfile import TemporaryDirectory

from cloud_prefix import clock_after,pinned_provenance
from compare_cloud_states import read,checkpoint_config
from explorer import serve
import explorer_profiles as profiles


def sha(data):
    return hashlib.sha256(data).hexdigest()


def identity(obj):
    return sha(json.dumps(obj,sort_keys=True).encode())


def rows(file):
    with file.open() as stream:
        return list(csv.DictReader(stream))


def write(path,data):
    with path.open("x",newline="") as stream:
        out=csv.DictWriter(stream,fieldnames=data[0],lineterminator="\n")
        out.writeheader()
        out.writerows(data)


class Trial(serve.Run):
    def __init__(self,root,meta,details,perf):
        super().__init__(root,1,None)
        if self.snapshot or self.managed or self.julia_output:
            raise ValueError("Expected a fresh isolated frame replay")
        self.index=json.dumps(meta,separators=(",",":"),allow_nan=False).encode()
        self.files["perf.csv"]=perf
        self.details=details

    def describe(self):
        return dict(super().describe(),**self.details)

    def read(self,key,version,*,encoded=False):
        if key=="frames.json" and version==self.version():
            return self.index
        return super().read(key,version,encoded=encoded)


def verify(meta,binary,inputs,anchor,trial,steps,commit):
    names=[f[0] for f in meta["fields"]]
    if profiles.frame_size(meta)!=len(binary) or len(steps)!=len(inputs)-1:
        raise ValueError("Unexpected frame dimensions")
    for i,(frame,item) in enumerate(zip(meta["frames"],inputs,strict=True)):
        s=dict(zip(meta["scalars"],frame["s"],strict=True))
        step=int(item["step"])
        path=(trial if i else anchor)/f"trial-{step}.h5"
        if item["sha"]!=sha(path.read_bytes()) or item["commit"]!=commit or step!=s["step"]:
            raise ValueError("Changed trial input")
        cfg,t,x=read(path,precise=True)
        if not i:
            control=cfg
        if cfg!=control or t!=(s["time_s"],s["time_lo_s"]) or frame["n"]!=len(x["T"]):
            raise ValueError("Configuration, clock or mesh changed")
        if i:
            r=steps[i-1]
            if (int(r["step"])!=step or step!=int(inputs[i-1]["step"])+1 or
                    clock_after(previous,float(r["dt_s"]))!=t or t<=previous or
                    s["T_c"]!=float(r["centre_K"]) or x["rho"][0]!=float(r["centre_rho"]) or
                    x["x_chem_2"][0]!=float(r["centre_xH2"])):
                raise ValueError("Checkpoint history differs from trial")
        previous=t
        for key,j in (("xHp",1),("xH2",2),("xHep",3),("xHepp",4),("xDp",5),("xHD",6)):
            a=x[f"x_chem_{j}"]
            off=frame["off"]+4*frame["n"]*names.index(key)
            if binary[off:off+4*len(a)]!=struct.pack(f"<{len(a)}f",*a):
                raise ValueError(f"Profile mismatch in {key} at {step}")
            if j in (1,3,4) and s["centre_"+key]!=a[0]:
                raise ValueError("Central abundance lost precision")
    return checkpoint_config(control)


def join_history(meta,trial,frames,steps):
    perf,work,energy=[],[],[]
    for r,c,rad in zip(steps,rows(trial/"cost.csv"),rows(trial/"radiation.csv"),strict=True):
        if r["step"]!=c["step"] or not 0<float(c["wall_s"])<math.inf:
            raise ValueError("Invalid cost")
        if (rad["step"],rad["dt_s"])!=(r["step"],r["dt_s"]):
            raise ValueError("Unmatched radiation step")
        perf.append(dict(step=r["step"],t_s=r["time_s"],dt_s=r["dt_s"],wall_s=c["wall_s"],
                         mode="trbdf2",newton_iters=r["accepted_newton"],err_est=r["err_est"],
                         rej_newton=r["rejected_newton"],rej_err=r["rejected_error"],
                         rho_c=r["centre_rho"],T_c=r["centre_K"],time_lo_s=r["time_lo_s"]))
        work.append(dict(step=r["step"],time_s=r["time_s"],time_lo_s=r["time_lo_s"],dt_s=r["dt_s"],
                         mode="trbdf2",newton=r["accepted_newton"],gmres=r["gmres"],
                         error_estimate=r["err_est"],rejected_newton=r["rejected_newton"],
                         rejected_error=r["rejected_error"],h2_transfers=r["transfers"],h2_reuses=r["reuses"]))
        if float(r["dE_tot"])+float(r["flux_work"])-float(r["src_net"])!=float(r["imbalance"]):
            raise ValueError("Energy identity failed")
        energy.append(dict(step=r["step"],dE_tot=r["dE_tot"],flux_work=r["flux_work"],
                           src_net=r["src_net"],imbalance=r["imbalance"],
                           h2_escaped_erg=r["escaped_erg"],h2_held_erg=r["held_erg"]))
    write(frames/"perf.csv",perf)
    write(frames/"solver.csv",work)
    write(frames/"conservation.csv",energy)
    modes=serve.join_steps(meta,frames/"solver.csv",serve.LEDGERS["solver.csv"])
    serve.join_steps(meta,frames/"conservation.csv",("dE_tot","flux_work","src_net","imbalance"))
    serve.join_radiation(meta,trial/"radiation.csv",modes)


def pack(solver,root,pin,anchor,trial,frames,goal,label,dest):
    source,patch=runpy.run_path(str(solver/"bin/titan"))["provenance"]()
    if patch:
        raise ValueError("Solver changed")
    meta=json.loads((frames/"frames.json").read_bytes())
    index=rows(frames/"inputs.csv")
    start=int(index[0]["step"])
    pinned_provenance(root,pin,[start,goal])
    steps=rows(trial/"sequence.csv")
    cfg=verify(meta,(frames/"frames.f32").read_bytes(),index,anchor,trial,steps,source["git"])
    if not cfg["mesh"]["regular_centre"] or cfg["mesh"]["geometry"]!="spherical":
        raise ValueError("Expected spherical cloud trial")
    for i,k in ((0,start),(-1,goal)):
        _,clock,x=read(root/"ck"/f"ck_{k:09d}.h5",precise=True)
        vals=dict(zip(meta["scalars"],meta["frames"][i]["s"],strict=True))
        if clock!=(vals["time_s"],vals["time_lo_s"]) or len(x["T"])!=vals["nz"]:
            raise ValueError("Mismatched reference clock or mesh")
    stamp=dict(prefix=sha(pin.read_bytes()),inputs=sha((frames/"inputs.csv").read_bytes()),goal=goal,label=label,
               **{k:sha((trial/f"{k}.csv").read_bytes()) for k in ("sequence","cost","radiation")})
    details=dict(label=label,commit=source["git"],source_id=identity(source["files"]),
                 provenance_id=identity(stamp),regular_sphere=True,
                 transient_ir=cfg["radiation"].get("transient_ir",False),
                 h2_cia=bool(cfg["microphysics"].get("cia_tables_sha256")),
                 review=f"Diagnostic restart with corrected helium production. From reference step {start} to the time of {goal}. Compare by time. Trial step numbers differ. First advance includes compilation.")
    with TemporaryDirectory() as scratch:
        join_history(meta,trial,Path(scratch),steps)
        profiles.pack(Trial(frames,meta,details,Path(scratch)/"perf.csv"),dest)
    profiles.inspect_snapshot(dest)
    (frames/"verified.json").write_text(json.dumps(stamp,indent=2)+"\n")


if __name__=="__main__":
    if len(sys.argv)!=10:
        raise SystemExit("SOLVER RUN PIN ANCHOR TRIAL FRAMES GOAL LABEL DEST")
    pack(*map(Path,sys.argv[1:7]),int(sys.argv[7]),sys.argv[8],Path(sys.argv[9]))
