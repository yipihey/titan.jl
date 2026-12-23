"""Join a verified archive prefix to a replay and time common-face crossings."""
from math import fsum
from pathlib import Path
import sys

from graded_crossing import compare, write
from graded_interval import read, stamp, summarize


def prefix_rows(folder,archive):
    inputs = read(folder/"inputs.csv")
    ledger = {r["step"]:r for r in read(archive/"conservation.csv")}
    solver = {r["step"]:r for r in read(archive/"solver.csv")}
    stages = {(r["step"],r["stage"]):r for r in read(archive/"h2_stages.csv")}
    for s in inputs[1:-2]:
        i = s["step"]
        w,b = solver[i],ledger[i]
        if w["mode"]!="trbdf2" or (w["time_s"],w["time_lo_s"])!=(s["time"],s["time_lo"]):
            raise ValueError("Archive and input disagree")
        closure = max(float(stages[i,stage][key]) for stage in ("midpoint","endpoint")
                      for key in ("relative","thermal"))
        yield dict(label="control",step=i,time=w["time_s"],time_lo=w["time_lo_s"],
                   dt_used=w["dt_s"],niters=w["newton"],gmres=w["gmres"],
                   transfers=w["h2_transfers"],closure=closure,imbalance=b["imbalance"],
                   held_erg=b["h2_held_erg"],escaped_erg=b["h2_escaped_erg"])


def crossings(folder):
    marks = read(folder/"markers.csv")
    inputs = read(folder/"inputs.csv")
    steps = read(folder/"steps.csv")
    start = stamp(inputs[0])
    paths = {}
    for label in ("archive","control","loose"):
        expected = (inputs[:-2] if label=="archive" else
                    [inputs[-3 if label=="control" else 0]]+[r for r in steps if r["label"]==label])
        path = paths[label] = []
        rows = [r for r in marks if r["label"]==label]
        if len(rows)!=2*len(expected):
            raise ValueError("Incomplete marker history")
        for j,row in enumerate(rows):
            ref = expected[j//2]
            if (row["step"]!=ref["step"] or stamp(row)!=stamp(ref) or
                    int(row["face"])!=15+j%2):
                raise ValueError("Marker and solver disagree")
            fields = {k:float(row[k]) for k in ("r","outer","sonic","x")}
            path.append(dict(step=int(row["step"]),face=int(row["face"]),
                             elapsed=fsum((*stamp(row),-start[0],-start[1])),**fields))
    if (paths["archive"][-2:]!=paths["control"][:2] or
            paths["archive"][:2]!=paths["loose"][:2]):
        raise ValueError("Different initial markers")
    return list(compare(paths["archive"][:-2]+paths["control"],paths["loose"],("control","loose")))


if __name__=="__main__":
    directory,run = map(Path,sys.argv[1:])
    prefix = list(prefix_rows(directory,run))
    summary = list(summarize(directory,run,prefix=prefix))
    times = crossings(directory)
    write(directory/"prefix.csv",prefix)
    write(directory/"summary.csv",summary)
    write(directory/"crossings.csv",times)
