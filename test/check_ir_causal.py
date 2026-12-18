"""Compare every radiation face and angular moment to the unrestricted replay."""
from array import array
from math import fsum, isfinite, ulp
from pathlib import Path
import sys

from cloud_ledger_balance import rows
from cloud_spectrum import check
from compare_projection_window import save


def values(path):
    a=array("d")
    a.frombytes(path.with_suffix(".bin").read_bytes())
    count=sum(1 for _ in rows(path))-int(path.name.startswith("window"))
    check(len(a)==count*506,
          "Unexpected stream length")
    check(all(map(isfinite,a)), "Nonfinite field")
    return a


def summaries(source,ref,trial):
    medium=list(rows(source/"medium.csv"))
    check(len(medium)==101,"Expected 101 shells")
    bath=medium[0]["bath"]
    expected_paths={(1,0,360,1021),(4,0,360,364),(4,1,360,364),
                    (4,0,576,1021),(4,1,576,1021)}
    check({tuple(map(int,p.stem.split("-")[1:])) for p in trial.glob("window-*.csv")}==
          expected_paths,"Missing restart comparison")
    for n in (1,4):
        full=ref/f"full-{n}-0.csv"
        control=values(full)
        shut=values(ref/f"full-{n}-1.csv")
        history=list(rows(full))
        check(len(history)==140*n and len(control)==len(shut)==len(history)*506,
              "Missing unrestricted step")
        check([(d["step"],d["j"],d["h"]) for d in history]==
              [(d["step"],d["j"],d["h"]) for d in rows(ref/f"full-{n}-1.csv")],
              "Changed physical schedule")
        travel=0.
        for i,event in enumerate(history):
            if event["step"]>=360:
                travel+=event["h"]
            for k in range(101):
                if not travel or travel<medium[k]["r"]-medium[89]["r"]:
                    idx=i*506+k+1
                    check(control[idx]==shut[idx],"Uncompressed early signal")
        for path in sorted(trial.glob(f"window-{n}-*.csv")):
            _,_,cut,start,end=path.stem.split("-")
            expected=shut if int(cut) else control
            state=values(path)
            cost=list(rows(path))
            build=cost.pop(0)
            i0=int(build["index"])
            check(history[i0]["step"]==int(start) and
                  [(v["index"],v["h"]) for v in cost]==
                  [(i+1,v["h"]) for i,v in enumerate(history) if int(start)<=v["step"]<int(end)],
                  "Clock or interval mismatch")
            dev=[0.]*4
            for j,step in enumerate(cost):
                a=j*506
                b=(j+i0)*506
                check(state[a:a+102]==expected[b:b+102],"Flux changed after restart")
                for m in range(4):
                    offset=102+101*m
                    for k in range(101):
                        x,y=state[a+offset+k],expected[b+offset+k]
                        dev[m]=max(dev[m],abs(x-y)/(bath+abs(y)))
            # One spacing at the scale of the total field. The excess can
            # vanish and is unsuitable as a relative scale by itself.
            check(max(dev)<=ulp(1.),"Changed shell moments above roundoff")
            yield dict(n=n,cut=cut,start=start,end=end,steps=len(cost),faces=len(cost)*102,
                       restored=int(build["pieces"]),original=int(history[i0-1]["pieces"]),
                       peak=int(max(v["pieces"] for v in cost+[build])),
                       terminal=dev[0],average=dev[1],pressure=dev[2],pressure_average=dev[3],
                       rebuild_s=build["seconds"],sweep_s=fsum(r["seconds"] for r in cost),
                       original_s=fsum(r["seconds"] for r in history[i0:i0+len(cost)]))


if __name__=="__main__":
    source,ref,trial,out=map(Path,sys.argv[1:])
    save(out,summaries(source,ref,trial))
