"""Compare all saved data after restarting the compensated line experiment."""
from pathlib import Path
import subprocess
import sys

from cloud_spectrum import check
from compare_projection_window import records, save


def compare(reference,resumed):
    for n in (4,2):
        before,after = (d/f"n{n}" for d in (reference,resumed))
        def suffix(file):
            return (r for r in records(before/file) if int(r["step"])>1652)
        for file in ("held.csv","peaks.csv","radiation.csv"):
            expected = list(suffix(file))
            check(len(expected)==(n-1)*{"held.csv":202,"peaks.csv":13,"radiation.csv":1}[file]
                  and expected==list(records(after/file)), f"Changed {file} on restart")
        for i,a,b in zip(range(1,n),suffix("sequence.csv"),records(after/"sequence.csv"),strict=True):
            step = 1652+i
            check(int(a["step"])==step and int(a.pop("goal"))==i+1 and int(b.pop("goal"))==i,
                  "Wrong restart interval")
            # The first predictor can require a transfer in place of a
            # cached field. Compare the total number of field evaluations.
            first,second = ((int(row.pop("transfers")),int(row.pop("reuses"))) for row in (a,b))
            check(sum(first)==sum(second) and a==b, "Changed step after restart")
            for label in ("tr","trial"):
                name = f"{label}-{step}.h5"
                subprocess.run(["h5diff","-q",before/name,after/name],check=True)
            yield dict(n=n,step=step,dt_s=a["dt_s"],newton=a["accepted_newton"],gmres=a["gmres"],
                       transfers=first[0],reuses=first[1],cold_transfers=second[0],cold_reuses=second[1])


if __name__=="__main__":
    source,trial,output = map(Path,sys.argv[1:])
    save(output,compare(source,trial))
