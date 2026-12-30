"""Verify the accepted schedule and compare the two transfer modes."""
import csv
from math import fsum,pi
from pathlib import Path
import subprocess
import sys

from cloud_prefix import file_digest
from compare_cloud_states import compare,read
from graded_crossing import write


def audit(root,work,out):
    def ledger(mode):
        with (work/mode/"steps.csv").open() as stream:
            return list(csv.DictReader(stream))
    modes=("full","screen")
    a,b=map(ledger,modes)
    records=[]
    for step,r,s in zip(range(6163,6196),a,b,strict=True):
        assert (r["mode"],s["mode"])==modes and int(r["step"])==step
        for key in ("step","time","time_lo","dt","reference_sha256"):
            assert r[key]==s[key]
        original=root/"ck"/f"ck_{step:09d}.h5"
        assert file_digest(original)==r["reference_sha256"]
        full,screen=(work/mode/f"step-{step}.h5" for mode in modes)
        # Rejection counters can differ. Require the full physical state.
        subprocess.run(["h5diff",original,full,"/state"],check=True)
        diffs={d["field"]:d for d in compare(full,screen,h2_opaque_core=True)}
        _,t,x=read(full,precise=True)
        _,u,y=read(screen,precise=True)
        assert t==u==(float(r["time"]),float(r["time_lo"]))
        factor=4*pi*x["r"][126]**2/3.828e33
        records.append(dict(step=step,time_s=t[0],time_lo_s=t[1],dt_s=r["dt"],
            full_L126=factor*x["F_2"][126],screen_L126=factor*y["F_2"][126],
            T_frac=diffs["T"]["max_fractional"],rho_frac=diffs["rho"]["max_fractional"],
            H2_sup=diffs["x_chem_2"]["relative_sup"],F2_sup=diffs["F_2"]["relative_sup"],
            pops_sup=diffs["h2_pops"]["relative_sup"],T126_delta=y["T"][125]-x["T"][125],
            H2_126_delta=y["x_chem_2"][125]-x["x_chem_2"][125],
            full_sha256=file_digest(full),screen_sha256=file_digest(screen)))
    peak=max(abs(t["full_L126"]) for t in records)
    print("L126 normalized",max(abs(t["screen_L126"]-t["full_L126"]) for t in records)/peak)
    for key in ("T_frac","rho_frac","H2_sup","F2_sup","pops_sup"):
        print(key,max(t[key] for t in records))
    write(out/"states.csv",records)
    write(out/"steps.csv",a+b)
    for mode,rows in zip(modes,(a,b)):
        for sample in (rows,rows[1:]):
            print(mode,len(sample),{k:fsum(float(r[k]) for r in sample)
                                     for k in ("dt","wall_s","bytes","gc_s","niters","gmres","transfers")})


if __name__=="__main__":
    audit(*map(Path,sys.argv[1:]))
