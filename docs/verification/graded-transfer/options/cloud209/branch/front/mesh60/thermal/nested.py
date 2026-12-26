"""Compare identical outer grids before and during inner collapse."""
from math import log10
import json
from pathlib import Path
import sys

from compare_cloud_states import read as checkpoint
from force_window import frames_for_steps
from graded_crossing import write
from graded_timestep import read


def grid(root):
    return checkpoint(root/"ck"/"ck_000000000.h5",precise=True)


def crossing(rows,level):
    for i,(a,b) in enumerate(zip(rows,rows[1:])):
        if a["logn_c"]<level<=b["logn_c"]:
            w = (level-a["logn_c"])/(b["logn_c"]-a["logn_c"])
            def blend(key):
                return (1-w)*a[key]+w*b[key]
            return i+1,blend("T_c"),blend("xH2"),blend("half"),blend("contrast")
    return None


def history(root,face,stop):
    rows = read(root/"diagnostics.csv")[:stop+1]
    samples = []
    for d,(f,s) in zip(rows[1:],frames_for_steps(root,1,stop),strict=True):
        if float(d["step"])!=int(s["step"]):
            raise ValueError("Mismatched diagnostics")
        h = f["logrho"][0]+log10(0.5)
        k = next(i for i,x in enumerate(f["logrho"]) if x<h)
        a = (h-f["logrho"][k-1])/(f["logrho"][k]-f["logrho"][k-1])
        r = f["logr"]
        samples.append(dict(logn_c=float(d["logn_c"]),T_c=float(d["T_c"]),xH2=f["xH2"][0],
                            half=10**(r[k-1]+a*(r[k]-r[k-1])-f["logr_o"][face-1]),
                            contrast=10**(f["logrho"][face-1]-f["logrho"][0])))
    return samples


def compare(fine,coarse,stop):
    cfg,t,a = grid(fine)
    other,u,b = grid(coarse)
    if not (cfg==other and t==u==(0.,0.) and len(a["r"])==210 and len(b["r"])==105
            and a["r"][:5]+a["r"][8:145:4]+a["r"][145:]==b["r"]):
        raise ValueError("Expected 35 quartered shells and identical outer faces")
    for root in (fine,coarse):
        if json.loads((root/"provenance.json").read_text())["git"]!="682e39d622607d96ae9c50b7fc493e02eb69af54":
            raise ValueError("Different solver revision")
        if (root/"boundary.toml").read_bytes()!=(fine/"boundary.toml").read_bytes():
            raise ValueError("Changed boundary conditions")
    x,y = history(fine,144,stop),history(coarse,39,stop)
    def cumulative(root):
        costs = [0.]
        for step,row in enumerate(read(root/"solver.csv")[:stop],1):
            if int(row["step"])!=step:
                raise ValueError("Incomplete timing record")
            costs.append(costs[-1]+float(row["wall_s"]))
        return costs
    a,b = cumulative(fine),cumulative(coarse)
    for i in range(20,90):
        level = i/4
        one,two = crossing(x,level),crossing(y,level)
        if not one or not two:
            break
        j,T,h,r,c = one
        k,U,g,s,d = two
        yield dict(logn_c=level,step209=j+1,step104=k+1,T209=T,T104=U,relative_T=U/T-1,
                   x209=h,x104=g,delta_x=g-h,half_ratio209=r,half_ratio104=s,
                   contrast209=c,contrast104=d,wall209=a[j+1],wall104=b[k+1])


if __name__=="__main__":
    fine,coarse,stop,out = sys.argv[1:]
    write(Path(out),list(compare(Path(fine),Path(coarse),int(stop))))
