"""Check the common clock and report solver work after the first advance."""
from pathlib import Path
from csv import DictReader, DictWriter
from math import fsum
import sys


def rows(file):
    with file.open() as f:
        return list(DictReader(f))


def summarize(folder):
    steps, detail = [rows(folder/name) for name in ("steps.csv","detail.csv")]
    if len(steps)!=len(detail) or len(steps)<3:
        raise ValueError("Incomplete run")
    for i,(s,d) in enumerate(zip(steps,detail)):
        expected = ("both",str(955+i)) if i<len(steps)-1 else ("restart",steps[-2]["step"])
        if any((r["label"],r["step"])!=expected for r in (s,d)):
            raise ValueError("Missing stage or restart")
    if any((float(s["time"]),float(s["time_lo"]))!=(136594465397000.,0.) for s in steps[-2:]):
        raise ValueError("Different final clock")
    if steps[-2]["dt_used"]!=steps[-1]["dt_used"]:
        raise ValueError("Changed last step")
    def total(field):
        data = steps if field in steps[0] else detail
        return fsum(float(r[field]) for r in data[1:-1])
    return dict(case=folder.name,first_wall=steps[0]["wall"],first_compile=steps[0]["compile"],
                warm_steps=len(steps)-2,**{k:total(k) for k in ("dt_used","wall","bytes","gc_s",
                "niters","gmres","transfers","reject_newton","reject_error")})


if __name__=="__main__":
    writer = None
    for folder in sys.argv[1:]:
        record = summarize(Path(folder))
        if writer is None:
            writer = DictWriter(sys.stdout,fieldnames=record,lineterminator="\n")
            writer.writeheader()
        writer.writerow(record)
