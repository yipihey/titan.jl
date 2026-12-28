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


if __name__=="__main__":
    if len(sys.argv)==3:
        extract(Path(sys.argv[1]),Path(sys.argv[2]))
    else:
        check(Path(__file__).parent)
