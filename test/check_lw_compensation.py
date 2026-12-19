"""Compare compensated LW lines to original matched Run 104 subdivisions."""
from math import fsum
from pathlib import Path
import sys

from check_native_surface_window import solution, require, rows
from check_optical_refinement import radiation, GAMMA, B, C2
from cloud_spectrum import checkpoint
from compare_cloud_states import compare
from compare_projection_window import save


def budget(trial, initial, n, mode):
    powers = iter(rows(trial/"powers.csv"))
    records = radiation(trial,27,initial,check_inner_hp=False)
    for r,s in zip(records,rows(trial/"steps.csv"),strict=True):
        step = int(r["step"])
        require(step==s["step"] and r["dt_s"]==s["dt_s"],"Wrong step")
        by_group = [[] for _ in range(6)]
        for k in range(1,102):
            for g in range(1,7):
                p = next(powers)
                require((p["step"],p["shell"],p["group"])==(step,k,g),"Power index")
                a = r["dt_s"]*GAMMA*(1+B)*p["tr_erg_s"]
                b = r["dt_s"]*C2*p["bdf_erg_s"]
                by_group[g-1].extend((a,b))
        gross = {f"gross_{g}":fsum(map(abs,pair)) for g,pair in enumerate(by_group,1)}
        yield dict(n=n,mode=mode,step=step,seconds=r["dt_s"],peak=r["relative"],
                   shell=int(r["shell"]),group=int(r["group"]),lw_signed=fsum(by_group[2]),
                   **gross,all_signed=r["signed_erg"],all_gross=r["absolute_erg"],
                   newton=int(s["newton"]),gmres=int(s["gmres"]),transfers=int(s["transfers"]),
                   controller=r["controller"])
    require(next(powers,None) is None,"Surplus stage powers")


def audit(root,control,trial,out,counts):
    initial = checkpoint(root,1947)
    totals,steps,changes = [],[],[]
    for n in counts:
        a,b = (t/f"bins-{n}" for t in (control,trial))
        for name,folder in (("native",a),("compensated",b)):
            summary, = solution(root,folder,1947,1948,n,control=False)
            require(n==summary["accepted"] and summary["retries"]==0,"Unmatched subdivision")
            series = list(budget(folder,initial,n,name))
            steps.extend(series)
            require(len(series)==n and sum(x["gmres"] for x in series)==summary["gmres"],
                    "Incomplete work log")
            sums = {key:fsum(x[key] for x in series)
                    for key in ("lw_signed","gross_1","gross_2","gross_3","gross_4","gross_5",
                                "gross_6","all_signed","all_gross","newton","transfers")}
            peak = max(series,key=lambda r:r["peak"])
            totals.append(dict(mode=name,**summary,**sums,peak=peak["peak"],
                               shell=peak["shell"],group=peak["group"]))
        for i in range(1,n+1):
            for part in ("tr-only","step"):
                file = f"{part}-{1947+i}.h5"
                # This compares both clock words and the entire grid,
                # and includes stored low words for density and energy.
                delta = {r["field"]:r for r in compare(a/file,b/file)}
                row = dict(n=n,i=i,part=part)
                for field in ("T","rho","u","w","m","x_chem_1","x_chem_2","h2_pops",
                              "E_3","F_3","E","F","Y_nuc"):
                    r = delta[field]
                    row[field] = r["max_abs"]
                    row[field+"_rel"] = r["relative_sup"]
                changes.append(row)
    out.mkdir()
    for name,data in (("steps",steps),("totals",totals),("changes",changes)):
        save(out/(name+".csv"),data)


if __name__=="__main__":
    audit(*map(Path,sys.argv[1:5]),list(map(int,sys.argv[5:])))
