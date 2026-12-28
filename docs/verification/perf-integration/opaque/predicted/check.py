"""Verify the paired closure and interface experiments from their CSV records."""
import csv
from pathlib import Path
import sys


def read(path):
    with path.open() as stream:
        return list(csv.DictReader(stream))


def extract(source, dest):
    with dest.open("x") as out:
        writer = None
        for variant in ("archive","science","meanno","meanyes"):
            for row in read(source/(variant+".csv")):
                if int(row["k"]) in (122,123,124,147,155) and int(row["g"]) in (1,2):
                    if writer is None:
                        writer = csv.DictWriter(out,["variant",*row],lineterminator="\n")
                        writer.writeheader()
                    writer.writerow(dict(variant=variant,**row))


def check(root):
    a,b = root/"baseline",root/"upstream"
    assert read(a/"inputs.csv")==read(b/"inputs.csv")
    for x,y in zip(read(a/"work.csv"),read(b/"work.csv"),strict=True):
        assert x["matched"]==y["matched"]=="true"
        assert all(x[key]==y[key] for key in ("step","dt_used","niters","gmres","transfers"))
    for path in (a,b):
        stages = read(path/"stages.csv")
        assert len(stages)==10
        for row in stages:
            assert max(float(row[k]) for k in ("relative","thermal"))<=1e-6
            if row["point"]=="endpoint":
                assert int(row["predictions"])==1 and int(row["solves"])==2
    for name,n in (("retries",6),("slab",6),("stepno",0),("stepyes",0)):
        rows = read(root/name/"results.csv")
        assert {r["screen"] for r in rows}=={"true","false"}
        for row in rows:
            assert row["ok"]=="true" and row["mode"]=="trbdf2"
            assert int(row["error"])==n and int(row["nonlinear"])==0
            attempts = [r for r in read(root/name/"errors.csv") if r["screen"]==row["screen"]]
            assert len(attempts)==n+1 and attempts[-1]["dt_s"]==row["dt_used"]
            assert attempts[0]["dt_s"]=="3974.4537482225937"
            assert all((float(r["value"])<=float(r["limit"]))==(i==n)
                       for i,r in enumerate(attempts))
    frozen = read(root/"frozen.csv")
    assert len(frozen)==40
    for k in (122,123,124,147,155):
        for g in (1,2):
            rows = [r for r in frozen if int(r["k"])==k and int(r["g"])==g]
            assert len(rows)==4
            for field in ("dt","T","E","F"):
                assert len({r[field] for r in rows})==1



    first = root/"first"
    assert read(first/"inputs.csv")==read(root/"baseline"/"inputs.csv")
    a,b = (read(root/name/"work.csv")[1:] for name in ("baseline","first"))
    assert len(a)==len(b)==4
    for x,y in zip(a,b):
        assert y["matched"]=="true"
        assert all(x[k]==y[k] for k in ("step","dt_used","niters","transfers"))
    assert [sum(int(r["gmres"]) for r in rows) for rows in (a,b)]==[259,252]
    stages = read(first/"stages.csv")
    assert len(stages)==10 and all(max(float(r[k]) for k in ("thermal","relative"))<=1e-6 for r in stages)
    states = read(first/"states.csv")
    assert len(states)==5 and all(float(r["max_T"])<=3.14e-14 for r in states)
    peaks = read(root/"shock"/"peaks.csv")
    offsets = read(root/"shock"/"offsets.csv")
    assert sum(int(r["count"]) for r in peaks)==3813
    assert sum(int(r["count"]) for r in peaks if r["pair_hit"]=="1")==1103
    for row in peaks:
        if row["family"]=="u" or row["pair_hit"]=="-1":
            continue
        matching = [r for r in offsets if all(r[k]==row[k] for k in ("family","component"))
                    and (int(r["offset"]) in (0,1))==(row["pair_hit"]=="1")]
        assert sum(int(r["count"]) for r in matching)==int(row["count"])
    frozen = read(root/"shock"/"frozen.csv")
    assert len(frozen)==12 and all(int(r["nz100_zone"])>0 for r in frozen)


if __name__=="__main__":
    if len(sys.argv)==3:
        extract(Path(sys.argv[1]),Path(sys.argv[2]))
    else:
        check(Path(__file__).parent)
