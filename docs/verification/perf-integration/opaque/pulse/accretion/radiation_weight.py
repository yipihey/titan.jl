"""Compare the selective E weight trial to the screened and global controls."""
from math import fsum, isfinite, pi
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from analyze import analyze, ledger, write
from compare import accepted_errors, summarize, read, file_digest

LABELS = ("reference","opaque","loose","quarter")
FIELDS = ("L125","L162","T122","H2_122")


def crossing(rows,field,level):
    """A single crossing of an interior level, with its sampling interval."""
    found = []
    for a,b in zip(rows,rows[1:]):
        x,y = a[field],b[field]
        t,u = a["seconds"],b["seconds"]
        if not (t<u and isfinite(x) and isfinite(y)):
            raise ValueError("invalid history")
        if x==y==level:
            raise ValueError("plateau")
        if x<level<=y or x>level>=y:
            found.append((t+(u-t)*((level-x)/(y-x)),t,u))
    if len(found)!=1:
        raise ValueError("ambiguous or missing crossing")
    return found[0]


def phase(paths):
    control = paths["opaque"]
    for field in FIELDS:
        middle = (control[0][field]+control[-1][field])/2
        base,a,b = crossing(control,field,middle)
        for label in ("loose","quarter"):
            t,c,d = crossing(paths[label],field,middle)
            yield dict(label=label,field=field,level=middle,control_s=base,trial_s=t,
                       shift_s=t-base,lower_s=c-b,upper_s=d-a)


def budget(directory):
    rows = ledger(directory/"steps.csv")
    details = ledger(directory/"detail.csv")
    if not rows or len(rows)!=len(details) or rows[-1]["label"]!="restart":
        raise ValueError("missing final restart")
    for i,(r,d) in enumerate(zip(rows,details)):
        if r["step"]!=d["step"] or r["label"]!=d["label"] or (i<len(rows)-1 and r["label"]!="both"):
            raise ValueError("inconsistent ledger")
        if not 0<=float(r["closure"])<=1e-6:
            raise ValueError("line closure")
    rows,details = rows[:-1],details[:-1]
    denom = fsum(abs(float(r["escaped_erg"])) for r in rows)
    return dict(label=directory.name,steps=len(rows),
                retries_N=sum(int(d["reject_newton"]) for d in details),
                retries_E=sum(int(d["reject_error"]) for d in details),
                solver_s=fsum(float(r["wall"]) for r in rows),
                compile_s=fsum(float(r["compile"]) for r in rows),
                after_first_s=fsum(float(r["wall"]) for r in rows[1:]),
                after_first_bytes=sum(int(d["bytes"]) for d in details[1:]),
                allocated_bytes=sum(int(d["bytes"]) for d in details),
                max_closure=max(float(r["closure"]) for r in rows),
                abs_defect_per_escape=fsum(abs(float(r["imbalance"])) for r in rows)/denom)


def matched_profiles(out,index):
    def sample(label):
        directory = out/label
        row = ledger(directory/"steps.csv")[index]
        if row["label"]!="both":
            raise ValueError("expected an accepted step")
        return read(directory/f"step-{row['step']}.h5",precise=True)
    _,clock,a = sample("opaque")
    for label in ("quarter","loose"):
        _,t,b = sample(label)
        if t!=clock or a["r"]!=b["r"]:
            raise ValueError("unmatched clock or grid")
        for field in ("T","rho","u","x_chem_1","x_chem_2","E_1","E_2","F_1","F_2","h2_pops"):
            delta = [abs(x-y) for x,y in zip(a[field],b[field],strict=True)]
            peak = max(delta)
            yield dict(label=label,field=field,max_abs=peak,relative_sup=peak/max(map(abs,a[field])),
                       flat_index=delta.index(peak)+1 if peak else "")


def extra_curves(root,out,curves):
    for row in ledger(curves):
        label,step = row["label"],int(row["step"])
        if label=="reference":
            continue
        path = root/"ck"/"ck_000005300.h5" if step==5300 else out/label/f"step-{step}.h5"
        if file_digest(path)!=row["sha256"]:
            raise ValueError("changed pulse checkpoint")
        _,_,s = read(path,precise=True,include_h2=False)
        def ir(k):
            return 4*pi*s["r"][k]**2*s["F_1"][k]/3.828e33
        yield dict(label=label,step=step,seconds=row["seconds"],IR125=ir(125),IR162=ir(162),
                   T123=s["T"][122],H2_123=s["x_chem_2"][122])


def report(root,out,dest):
    analyze(root,out,dest,labels=LABELS)
    paths,accepted = accepted_errors(dest/"curves.csv",FIELDS,LABELS,"opaque")
    write(dest/"screened_accepted.csv",accepted)
    write(dest/"screened_errors.csv",[dict(label=label,**r) for label in ("quarter","loose")
          for r in summarize(paths["opaque"],paths[label],FIELDS)])
    extra = ("IR125","IR162","T123","H2_123")
    write(dest/"extra.csv",list(extra_curves(root,out,dest/"curves.csv")))
    more,values = accepted_errors(dest/"extra.csv",extra,LABELS[1:],"opaque")
    write(dest/"extra_accepted.csv",values)
    write(dest/"extra_errors.csv",[dict(label=label,**r) for label in ("quarter","loose")
          for r in summarize(more["opaque"],more[label],extra)])
    write(dest/"initial_step.csv",list(matched_profiles(out,0)))
    write(dest/"end_step.csv",list(matched_profiles(out,-2)))
    write(dest/"phase.csv",list(phase(paths)))
    write(dest/"budget.csv",[budget(out/label) for label in LABELS[1:]])


if __name__=="__main__":
    report(*map(Path,sys.argv[1:]))
