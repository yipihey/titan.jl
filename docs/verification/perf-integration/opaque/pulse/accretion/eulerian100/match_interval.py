"""Compare full versus fractional downstream assignment on the screened grid."""
import csv
import math
import sys
import tomllib
from pathlib import Path
from subprocess import run

from compare_cloud_states import compare as differences
from split_interval import ck, file_digest, history, read, remaining, window, write

FIRST = 7200
PARENT = "54762a1f98adfc3c520dea80d3aae5987d77f6a3f64a755a1113b74110f93190"
TARGET = (136594683331331.,0.)
FIELDS = ("E130","E131","E133","L130_in","L131_in","L132_in","T129_K","T131_K",
          "T133_K","tau129","xH2_131","M_surface","u_peak_kms","Tc_K")


def validate(ref,trial):
    if file_digest(ck(ref,FIRST))!=PARENT:
        raise ValueError("wrong parent checkpoint")
    for name in ("boundary.toml","config.toml"):
        if (ref/name).read_bytes()!=(trial/name).read_bytes():
            raise ValueError("changed "+name)
    for group in ("/state","/controller","/meta"):
        run(["h5diff","-q",ck(ref,FIRST),ck(trial,FIRST),group,group],check=True)


def budget(root,label,last,first=FIRST):
    steps=list(window(root/"solver.csv",first+1,last).values())
    energy=list(window(root/"conservation.csv",first+1,last).values())
    def total(rows,key):
        return math.fsum(float(r[key]) for r in rows)
    loss=total(energy,"h2_escaped_erg")
    flux=math.fsum(abs(float(r["flux_work"])) for r in energy)
    defect=math.fsum(abs(float(r["imbalance"])) for r in energy)
    return dict(run=label,last=last,steps=len(steps),elapsed_s=total(steps,"dt_s"),
                min_dt_s=min(float(r["dt_s"]) for r in steps),
                newton_retries=int(total(steps,"rejected_newton")),
                error_retries=int(total(steps,"rejected_error")),
                transfers=int(total(steps,"h2_transfers")),
                max_rel_imbalance=max(abs(float(r["rel_imbalance"])) for r in energy),
                abs_defect_erg=defect,abs_flux_work_erg=flux,defect_to_flux=defect/flux,
                h2_escaped_erg=loss,held_minus_escaped_erg=total(energy,"h2_held_erg")-loss)


def probe_results(trial,probe,out):
    run(["h5diff","-q",ck(trial,7252),probe/"n1-1.h5","/state","/state"],check=True)
    with (probe/"steps.csv").open() as stream:
        steps=list(csv.DictReader(stream))
    with (probe/"errors.csv").open() as stream:
        checks=list(csv.DictReader(stream))
    if len(steps)!=len(checks) or any(r["accepted"]!="true" for r in checks):
        raise ValueError("missing or rejected refinement step")
    summary,errors=[],[]
    for n in (1,2,4):
        group=[r for r in steps if int(r["n"])==n]
        if [int(r["i"]) for r in group]!=list(range(1,n+2)):
            raise ValueError("incomplete partition")
        a,b=group[-2:]
        for offset,row in enumerate((a,b)):
            path=probe/f"n{n}-{n+offset}.h5"
            _,t,d=read(path,precise=True)
            if (t!=(float(row["time"]),float(row["time_lo"])) or
                    d["E_1"][130]!=float(row["E131"]) or d["T"][132]!=float(row["T133"])):
                raise ValueError("probe state mismatch")
            if n>1:
                m=n//2
                for diff in differences(probe/f"n{m}-{m+offset}.h5",path):
                    errors.append(dict(n=n,after_probe=offset,**diff))
        def delta(key):
            return float(b[key])-float(a[key])
        summary.append(dict(n=n,dt_s=a["dt"],probe_s=b["dt"],dE130=delta("E130"),
                            dE131=delta("E131"),relative131=delta("E131")/float(a["E131"]),
                            dL130=delta("L130"),dT133=delta("T133"),probe_error=b["err_est"],
                            max_closure=max(float(r["closure"]) for r in group)))
    write(out/"probe.csv",summary)
    write(out/"refinement.csv",errors)
    write(out/"probe_steps.csv",steps)
    write(out/"probe_errors.csv",checks)


def recurrence(ref,trial,out):
    validate(ref,trial)
    if file_digest(ck(trial,7253))!="e6f1ded7212def21335453bacca3e5f1d184a99e0e221dcb10cafea83bcf2eaf":
        raise ValueError("replay start changed")
    start=read(ck(trial,7253),precise=True)[1]
    if start!=TARGET:
        raise ValueError("unexpected start")
    histories=[]
    costs=[]
    out.mkdir()
    for root,label,first,last in ((ref,"base",7248,7274),(trial,"full",7253,7255)):
        curve=history(root,label,last,first,extra_ir=True)
        offset=remaining(start,read(ck(root,first),precise=True)[1])
        for r in curve:
            r["elapsed_s"]+=offset
        clock=read(ck(root,last),precise=True)[1]
        if clock!=(136594683333728.28,0.006462561343570261 if label=="base" else 0.):
            raise ValueError("wrong endpoint")
        histories.extend(curve)
        costs.append(budget(root,label,last,first))
        with (root/"step_errors.csv").open() as stream:
            checks=[r for r in csv.DictReader(stream) if first<int(r["step"])<=last]
        write(out/(label+"_errors.csv"),checks)
    write(out/"profiles.csv",histories)
    write(out/"budget.csv",costs)



def compare(ref,trial,probe,out):
    validate(ref,trial)
    end=tomllib.loads((trial/"latest.toml").read_text())
    last=end["step"]
    if file_digest(ck(trial,last))!=end["sha256"]:
        raise ValueError("checkpoint checksum mismatch")
    _,clock,_=read(ck(trial,last),precise=True)
    if clock!=TARGET:
        raise ValueError(f"expected {TARGET}, got {clock}")
    with (ref/"solver.csv").open() as stream:
        final=next(int(r["step"]) for r in csv.DictReader(stream)
                   if remaining(TARGET,(float(r["time_s"]),float(r["time_lo_s"])))>=0)
    base=history(ref,"base",final,FIRST,extra_ir=True)
    full=history(trial,"full",last,FIRST,extra_ir=True)
    a,b=base[-2:]
    f=full[-1]
    if not a["elapsed_s"]<f["elapsed_s"]<=b["elapsed_s"]:
        raise ValueError("unbracketed endpoint")
    out.mkdir()
    probe_results(trial,probe,out)
    write(out/"profiles.csv",base+full)
    write(out/"budget.csv",[budget(ref,"base",final),budget(trial,"full",last)])
    write(out/"endpoint.csv",[dict(field=k,base_before=a[k],base_after=b[k],full=f[k],
                                  diff_before=f[k]-a[k],diff_after=f[k]-b[k]) for k in FIELDS])
    for label,root,stop in (("base",ref,final),("full",trial,last)):
        with (root/"step_errors.csv").open() as stream:
            checks=[r for r in csv.DictReader(stream) if FIRST<int(r["step"])<=stop]
        if [int(r["step"]) for r in checks if r["accepted"]=="true"]!=list(range(FIRST+1,stop+1)):
            raise ValueError("missing accepted error estimates")
        write(out/(label+"_errors.csv"),checks)


if __name__=="__main__":
    if sys.argv[1]=="--recurrence":
        recurrence(*map(Path,sys.argv[2:]))
    else:
        compare(*map(Path,sys.argv[1:]))
