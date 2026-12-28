"""Compare pulse paths on the union of accepted clocks."""
from bisect import bisect_left
from math import fsum, isfinite, pi
from pathlib import Path
import sys

from cloud_prefix import file_digest
from compare_cloud_states import checkpoint_config, read
from graded_crossing import write
from graded_timestep import read as ledger
from refinement_cost import remaining


FIELDS = ("L125","L162","L166","L169","T_c","T110","H2_110","H2_111","H2_162")


def at(rows,t,name):
    i = bisect_left(rows,t,key=lambda row:row["seconds"])
    if i == len(rows):
        raise ValueError("No extrapolation")
    b = rows[i]
    if b["seconds"]==t:
        return b[name]
    if not i:
        raise ValueError("No extrapolation")
    a = rows[i-1]
    f = (t-a["seconds"])/(b["seconds"]-a["seconds"])
    return a[name]+f*(b[name]-a[name])


def summarize(ref,trial,fields=FIELDS):
    if ref[0]["seconds"]!=trial[0]["seconds"] or ref[-1]["seconds"]!=trial[-1]["seconds"]:
        raise ValueError("Expected matched interval")
    times = sorted({r["seconds"] for r in ref+trial})
    for key in fields:
        a,b = [[at(rows,t,key) for t in times] for rows in (ref,trial)]
        def area(v):
            return fsum((y+x)*(t1-t0)/2 for x,y,t0,t1 in zip(v,v[1:],times,times[1:]))
        delta = [y-x for x,y in zip(a,b,strict=True)]
        peak = max(map(abs,a))
        yield dict(field=key,peak_ref=max(a),peak_trial=max(b),
                   peak_ref_s=times[a.index(max(a))],peak_trial_s=times[b.index(max(b))],
                   max_abs=max(map(abs,delta)),relative_sup=max(map(abs,delta))/peak if peak else "",
                   end_delta=delta[-1],integral_fraction=area(delta)/area(a) if area(a) else "")


def accepted_errors(path,fields,labels,reference):
    """Interpolate only the fine trajectory to each trial's accepted clocks."""
    paths = {label:[] for label in labels}
    for row in ledger(path):
        paths[row["label"]].append({k:float(row[k]) for k in ("seconds",*fields)})
    fine = paths[reference]
    samples = []
    for label,rows in paths.items():
        if label==reference:
            continue
        for key in fields:
            peak = max(abs(r[key]) for r in fine)
            delta = max(abs(r[key]-at(fine,r["seconds"],key)) for r in rows)
            samples.append(dict(label=label,field=key,max_abs=delta,
                                relative_sup=delta/peak if peak else "",
                                end_delta=rows[-1][key]-fine[-1][key]))
    return paths,samples


def compare(root,out,dest,*,variants=("intermediate","trial"),
            first=3629,last=3687,target=(136594496840000.,0.),front=None,
            tolerance_factors=None,reference="reference"):
    def ck(i):
        return root/"ck"/f"ck_{i:09d}.h5"
    cfg,start,initial = read(ck(first),precise=True)
    fields = FIELDS if front is None else (*FIELDS,f"T{front}",f"H2_{front}")
    samples,work = [],[]
    paths = {}
    nominal = checkpoint_config(cfg)
    factors = {"tight":0.25} if tolerance_factors is None else tolerance_factors
    labels = [reference,*variants]
    if tolerance_factors is None and (out/"tight").exists():
        labels.append("tight")
    for label in labels:
        directory = out/label
        trial = checkpoint_config(cfg)
        trial["solver"]["dterr_rtol"] *= factors.get(label,1.)
        for r in ledger(directory/"inputs.csv"):
            if file_digest(ck(int(r["step"])))!=r["hash"]:
                raise ValueError("Changed source")
        prefix = list(range(first+1,last)) if label=="reference" else []
        files = [(i,ck(i)) for i in [first]+prefix]
        attempts = ledger(directory/"steps.csv")
        steps = [r for r in attempts if r["label"]=="both"]
        if (not steps or attempts[:-1]!=steps or attempts[-1]["label"]!="restart" or
            any(steps[-1][k]!=attempts[-1][k] for k in ("step","time","time_lo","dt_used"))):
            raise ValueError("Missing final restart check")
        files += [(int(r["step"]),directory/f"step-{r['step']}.h5") for r in steps]
        rows = []
        for j,(i,path) in enumerate(files):
            c,t,s = read(path,precise=True,include_h2=False)
            sec = remaining(start,t)
            expected = trial if j else nominal
            if i!=first+j or checkpoint_config(c)!=expected or initial["r"]!=s["r"] or (rows and sec<=rows[-1]["seconds"]):
                raise ValueError("Incompatible trajectory")
            def lum(k):
                return 4*pi*s["r"][k]**2*s["F_2"][k]/3.828e33
            row = dict(label=label,step=i,seconds=sec,L125=lum(125),L162=lum(162),
                       L166=lum(166),L169=lum(169),T_c=s["T"][0],T110=s["T"][109],
                       H2_110=s["x_chem_2"][109],H2_111=s["x_chem_2"][110],
                       H2_162=s["x_chem_2"][161],sha256=file_digest(path))
            if front is not None:
                row[f"T{front}"] = s["T"][front-1]
                row[f"H2_{front}"] = s["x_chem_2"][front-1]
            if not all(isfinite(x) for x in row.values() if isinstance(x,float)):
                raise ValueError("Nonfinite measurement")
            rows.append(row)
        if t!=target:
            raise ValueError("Missed target")
        paths[label] = rows
        samples.extend(rows)
        old = [r for r in ledger(root/"solver.csv") if int(r["step"]) in prefix]
        if [int(r["step"]) for r in old]!=prefix:
            raise ValueError("Missing archived work")
        def total(a,b):
            return sum(int(r[a]) for r in old)+sum(int(r[b]) for r in steps)
        work.append(dict(label=label,seconds=sec,accepted=len(rows)-1,
                         transfers=total("h2_transfers","transfers"),
                         gmres=total("gmres","gmres"),newton=total("newton","niters")))
    write(dest/"curves.csv",samples)
    write(dest/"errors.csv",[dict(label=label,**row) for label in variants
                             for row in summarize(paths[reference],paths[label],fields)])
    if "tight" in paths:
        write(dest/"tight-errors.csv",[
            dict(label=label,**row) for label in labels if label!="tight"
            for row in summarize(paths["tight"],paths[label],fields)])
    write(dest/"work.csv",work)


if __name__=="__main__":
    if sys.argv[1:2]==["--tie"]:
        compare(*map(Path,sys.argv[2:]),variants=("half-depth","double-depth"))
    else:
        compare(*map(Path,sys.argv[1:]))
