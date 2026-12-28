"""Check matched inputs, quadrature, exterior agreement and local error scales."""
import csv
import gzip
from math import fsum,isfinite
from pathlib import Path
from statistics import mean
import sys


def table(path):
    stream = path.open() if path.exists() else gzip.open(str(path)+".gz","rt")
    with stream:
        return list(csv.DictReader(stream))


def report(root):
    def records(kind,name):
        return table(root/kind/(name+".csv"))
    data = {k:records(k,"shells") for k in ("check","preserved")}
    times = {k:records(k,"timings") for k in data}
    work,values = (records("quad",name) for name in ("work","values"))
    def selected(rows):
        return [r for r in rows if int(r["step"])==step]
    for step in (700,1373,4916,5068):
        ref = selected(data["check"])
        cut = int(ref[0]["cut"])
        sha = selected(work)[0]["sha"]
        outputs = {}
        for kind,method in (("check","upstream"),("preserved","preserved")):
            measured = selected(times[kind])
            samples = selected(data[kind])
            if [int(r["k"]) for r in samples]!=list(range(1,210)):
                raise ValueError("Missing shells")
            for r,a in zip(samples,ref,strict=True):
                if any(r[k]!=a[k] for k in ("step","cut","k","T","r","V","net","absorbed","L")):
                    raise ValueError("Full sweeps disagree")
                if kind=="preserved" and int(r["k"])>cut+2 and any(
                        r["fast_"+k]!=r[k] for k in ("net","absorbed","L")):
                    raise ValueError("Exterior differs beyond shielding shells")
            if any(t["sha"]!=sha or int(t["cut"])!=cut for t in measured):
                raise ValueError("Inputs changed")
            def timing(name):
                group = [t for t in measured if t["name"]==name]
                if [int(t["rep"]) for t in group]!=[0,1,2] or any(
                    t["escape"]!=group[0]["escape"] for t in group):
                    raise ValueError("Missing or inconsistent repetitions")
                return mean(float(t["time"]) for t in group[1:])
            base,trial = timing("full"),timing(method)
            def change(k,r):
                return abs(float(r["fast_"+k])-float(r[k]))
            power = fsum(change("net",r)*float(r["V"]) for r in samples)
            scale = fsum(abs(float(r["net"]))*float(r["V"]) for r in samples)
            peak = max(samples,key=lambda r:change("net",r))
            outputs[method] = dict(step=step,cut=cut,method=method,full_s=base,trial_s=trial,
                speedup=base/trial,abs_net_change_over_abs_power=power/scale,
                worst_shell=int(peak["k"]),peak_change=change("net",peak),
                escape_fraction=change("L",samples[-1])/abs(float(samples[-1]["L"])),
                max_abs_pop_change=max(float(r["dp"]) for r in samples))
        for a,b in ((False,False),(False,True),(True,False),(True,True)):
            def group(rows):
                return [r for r in selected(rows) if (r["frequency"],r["angles"])==(str(a).lower(),str(b).lower())]
            job, = group(work)
            if job["sha"]!=sha:
                raise ValueError("Wrong quadrature checkpoint")
            for x,y in zip(group(values),ref,strict=True):
                if x["k"]!=y["k"] or not all(isfinite(float(x[k])) for k in ("net","absorbed","L")):
                    raise ValueError("Invalid variant")
                if not a and not b and any(x[k]!=y["fast_"+k] for k in ("net","absorbed","L")):
                    raise ValueError("Upstream result changed")
                if a and b and int(y["k"])>cut+2 and any(x[k]!=y[k] for k in ("net","absorbed","L")):
                    raise ValueError("Unexplained exterior difference")
        yield from outputs.values()


if __name__=="__main__":
    rows = list(report(Path(sys.argv[1])))
    writer = csv.DictWriter(sys.stdout,fieldnames=rows[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
