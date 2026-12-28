"""Match the second dissociation test at an exact two-part output time."""
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[3]))
from compare import accepted_errors, compare, ledger, write


def analyze(root,out,dest):
    factors = {"reference":1, "trial":4, "hold":1, "tight":0.25}
    compare(root,out,dest,variants=("trial","hold","tight"),first=5091,last=5118,
            target=(136594552449000.,0.),front=121,tolerance_factors=factors)
    fields = ("T121","H2_121","L125","L162","T_c")
    paths,samples = accepted_errors(dest/"curves.csv",fields,factors,"tight")
    costs = []
    for label,rows in paths.items():
        old = []
        if label=="reference":
            old = [r for r in ledger(root/"solver.csv") if 5092<=int(r["step"])<=5117]
        def accepted(name):
            return [r for r in ledger(out/label/name) if r["label"]=="both"]
        steps = accepted("steps.csv")
        details = accepted("detail.csv")
        if [r["step"] for r in steps]!=[r["step"] for r in details] or len(rows)!=1+len(old)+len(steps):
            raise ValueError("Incomplete timing records")
        costs.append(dict(label=label,wall_s=sum(float(r["wall_s"]) for r in old)+sum(float(r["wall"]) for r in steps),
                          newton_retries=sum(int(r["rejected_newton"]) for r in old)+sum(int(r["reject_newton"]) for r in details),
                          error_retries=sum(int(r["rejected_error"]) for r in old)+sum(int(r["reject_error"]) for r in details)))
    write(dest/"accepted.csv",samples)
    write(dest/"cost.csv",costs)


if __name__=="__main__":
    analyze(*map(Path,sys.argv[1:]))
