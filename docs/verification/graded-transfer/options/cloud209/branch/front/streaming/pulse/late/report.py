"""Run with scripts and the parent pulse directory on PYTHONPATH."""
from pathlib import Path
import sys
from compare import compare, ledger, summarize, write, FIELDS
from cadence import decompose
from budget import budgets
import vacuum

def report(root,replays,out):
    start,target = 4777,(136594537194000.,0.)
    compare(root,replays,out,first=start,last=4812,target=target,front=119,
            variants=("fine","intermediate","trial"))
    curves = out/"curves.csv"
    write(out/"budget.csv",list(budgets(root,replays,curves,first=start,target=target)))
    fields = (*FIELDS,"T119","H2_119")
    paths = {}
    for r in ledger(curves):
        paths.setdefault(r["label"],[]).append({k:float(r[k]) for k in ("seconds",*fields)})
    for name,fn in (("fine-errors",summarize),("cadence",decompose)):
        write(out/(name+".csv"),[dict(label=label,**row) for label,rows in paths.items()
              if label!="fine" for row in fn(paths["fine"],rows,fields)])
    vacuum.main(root,curves,out,first=start)

if __name__=="__main__":
    report(*map(Path,sys.argv[1:]))
