"""Report cost and compare all shell endpoints at the archived output clock."""
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[2]))
from compare import at, compare, ledger, read, write, summarize

FACTORS = {"x1":1, "x4":4, "x64":64, "x0.25":0.25}


def analyze(root,out,dest):
    compare(root,out,dest,reference="x1", variants=("x4","x64","x0.25"),first=4915,last=4931,
            target=(136594543667000.,0.),front=120,tolerance_factors=FACTORS)
    fields = ("T120","H2_120","L125","T_c")
    paths = {label:[] for label in FACTORS}
    for row in ledger(dest/"curves.csv"):
        paths[row["label"]].append({k:float(row[k]) for k in ("seconds",*fields)})
    write(dest/"fine.csv",[dict(label=label,**r) for label in FACTORS if label!="x0.25"
                           for r in summarize(paths["x0.25"],paths[label],fields)])
    fine = paths["x0.25"]
    samples = []
    for label, rows in paths.items():
        if label=="x0.25":
            continue
        for key in fields:
            peak = max(abs(r[key]) for r in fine)
            delta = max(abs(r[key]-at(fine,r["seconds"],key)) for r in rows)
            samples.append(dict(label=label,field=key,max_abs=delta,relative_sup=delta/peak))
    write(dest/"accepted.csv",samples)
    costs, errors = [], []
    for label in FACTORS:
        def accepted(name):
            return [r for r in ledger(out/label/name) if r["label"]=="both"]
        steps = accepted("steps.csv")
        details = accepted("detail.csv")
        if [r["step"] for r in steps]!=[r["step"] for r in details]:
            raise ValueError("Missing cost data")
        costs.append(dict(label=label,wall_s=sum(float(r["wall"]) for r in steps),
                          compile_s=sum(float(r["compile"]) for r in steps),
                          warm_bytes=sum(int(r["bytes"]) for r in details[1:]),
                          newton_retries=sum(int(r["reject_newton"]) for r in details),
                          error_retries=sum(int(r["reject_error"]) for r in details),
                          peak_dt=max(float(r["dt_used"]) for r in steps),
                          closure=max(float(r["closure"]) for r in steps)))
        end = out/label/f"step-{steps[-1]['step']}.h5"
        state = read(end,precise=True)[2]
        if label=="x1":
            ref = state
            state = read(root/"ck/ck_000004931.h5",precise=True)[2]
        name = "archive" if label=="x1" else label
        for field in ("T","x_chem_2","rho","u","F_1","F_2","E_1","E_2"):
            a,b = ref[field],state[field]
            delta = [y-x for x,y in zip(a,b,strict=True)]
            k = max(range(len(a)),key=lambda j:abs(delta[j]))
            if name=="archive" and a!=b:
                raise ValueError(f"Archived endpoint mismatch in {field}")
            errors.append(dict(label=name,field=field,index=k+1,base=a[k],trial=b[k],
                               delta=delta[k],fraction_of_peak=delta[k]/max(map(abs,a))))
    write(dest/"cost.csv",costs)
    write(dest/"endpoint.csv",errors)


if __name__ == "__main__":
    analyze(*map(Path,sys.argv[1:]))
