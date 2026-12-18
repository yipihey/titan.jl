"""Verify the unchanged Run 100 control and compare inner refinement at common clocks."""
import argparse
import json
from math import fsum
from pathlib import Path
from shutil import copyfile
import subprocess

from check_supported_grid import compare_histories
from cloud_common_time import history, clock, time, work
from cloud_prefix import pinned_provenance
from cloud_slice import archive
from compare_projection_window import save


def capture(run,dest,stop):
    archive(run,0,stop,dest)
    (dest/"source/data").mkdir(parents=True)
    name = "source/data/abn02_z19_fig2.csv"
    copyfile(run/name,dest/name)
    for name in ("conservation.csv","diagnostics.csv"):
        copyfile(dest/"pin"/name,dest/name)


def compare(base, fine, out, control=None):
    histories = [history(r/"pin") for r in (base,fine)]
    last = next((i-1 for i,(x,y) in enumerate(zip(*(h[0] for h in histories),strict=True))
                 if clock(x)!=clock(y)),None)
    if last!=25 or any(len(states)!=last+2 for states,_ in histories):
        raise ValueError("End both archives at the first unequal clock")
    for root in (base,fine):
        pinned_provenance(root,root/"pin/prefix.sha256",range(last+2))
    verify_inputs(base,fine,control=control,steps=range(last+1))
    motion = []
    def record(step,pair):
        # A shell index also counts the cells interior to its outer face.
        a,b,faces = pair
        for k,j in enumerate(faces[1:],1):
            du = a.state["u"][k]-a.initial["u"][k]
            dv = b.state["u"][j]-b.initial["u"][j]
            motion.append(dict(step=step,time_s=a.time,time_lo_s=a.time_lo,
                               shell=k,child=j,r_cm=a.state["r"][k],
                               du=du,trial_du=dv,delta_du=dv-du))
    edge,shells = compare_histories(base,last,fine,last,out,history=True,bisect_log=35,observe=record)
    save_results(out,histories,last,motion,edge,shells)


def verify_inputs(base,fine,*,control=None,steps=None):
    for name in ("config.toml","boundary.toml","Manifest.toml"):
        if (fine/name).read_bytes() != (base/name).read_bytes():
            raise ValueError(f"Changed {name}")
    coarse,refined = [json.loads((r/"provenance.json").read_bytes()) for r in (base,fine)]
    if (coarse["git"]!="d8a19c711aa9bcf2eb6a3c188349d1ab57c85deb" or
            refined["git"]!="ed0646adb224b9fc80e050593ab8b1f83b91307b"):
        raise ValueError("Unexpected grid comparison revisions")
    diff = {k for k in coarse["files"].keys() | refined["files"].keys()
            if coarse["files"].get(k)!=refined["files"].get(k)}
    if (diff!={"bin/titan","scripts/experiment.jl","src/experiments/ABN02.jl"} or
            coarse["threads"]!=refined["threads"] or
            coarse["patch_sha256"]!=refined["patch_sha256"]):
        raise ValueError("Uncontrolled changes in solver or inputs")
    # Exclude output destinations, operational stop limits and explicitly
    # verified mesh controls. Keep all physical options in their given order.
    def settings(meta):
        args = meta["args"].copy()
        for opt in ("--out","--wall","--steps","--nz","--core-cells","--bisect-log"):
            if opt in args:
                i = args.index(opt)
                del args[i:i+2]
        return args
    if settings(coarse)!=settings(refined):
        raise ValueError("Changed physical launch options")
    if control is not None:
        meta = json.loads((control/"provenance.json").read_bytes())
        if (any(meta[k]!=refined[k] for k in ("git","files","threads","patch_sha256"))
                or settings(meta)!=settings(coarse)):
            raise ValueError("Unexpected control")
        for step in steps:
            name = f"ck/ck_{step:09d}.h5"
            subprocess.run(["h5diff","-q",base/name,control/name],check=True)


def save_results(out,histories,last,motion,edge,shells):
    save(out/"work.csv",(work(name,phase,states,costs,0,end)
                         for name,(states,costs) in zip(("100","101"),histories,strict=True)
                         for end,phase in ((12,"early"),(last,"shared"))))
    save(out/"clocks.csv",(dict(step=i,base_s=clock(x)[0],base_lo_s=clock(x)[1],
                                fine_s=clock(y)[0],fine_lo_s=clock(y)[1],delta_s=float(time(y)-time(x)))
                           for i,(x,y) in enumerate(zip(*(h[0] for h in histories),strict=True))))
    if len(shells)!=101:
        raise ValueError("Unexpected reference grid")
    save(out/"motion.csv",motion)
    regions=[]
    # Group the original 101 shells at the static transfer test's inner
    # edge, the end of bisection and the measured pressure fit radius.
    for lo,hi in ((1,25),(26,36),(37,edge),(edge+1,len(shells))):
        region = shells[lo-1:hi]
        peak = max((x for x in motion if lo<=x["shell"]<=hi),key=lambda x:abs(x["delta_du"]))
        values = {}
        for key in ("line_erg_s","mass_g","hydrogen","molecules"):
            x,y = [fsum(s[p+key] for s in region) for p in ("","trial_")]
            delta = fsum(s["trial_"+key]-s[key] for s in region)
            values.update({key:x,"trial_"+key:y,"delta_"+key:delta})
        regions.append(dict(first=lo,last=hi,peak_step=peak["step"],peak_shell=peak["shell"],
                            peak_delta_cm_s=peak["delta_du"],**values))
    save(out/"regions.csv",regions)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("base","fine","out"):
        parser.add_argument(name,type=Path)
    parser.add_argument("--capture",type=Path,nargs=2,help="Create BASE and FINE from the first 26 steps of both runs")
    parser.add_argument("--control",type=Path,help="Require a matching 101-shell replay on the new revision")
    args = parser.parse_args()
    if args.capture:
        for run,dest in zip(args.capture,(args.base,args.fine),strict=True):
            capture(run,dest,26)
    compare(args.base,args.fine,args.out,args.control)
