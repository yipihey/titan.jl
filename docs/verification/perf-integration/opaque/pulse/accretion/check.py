"""Validate published accretion replay records using only the standard library."""
from pathlib import Path
from math import isclose, fsum
import csv

root=Path(__file__).parent


def rows(name):
    with (root/name).open() as stream:
        return list(csv.DictReader(stream))


def verify():
    steps=rows("rtol02/steps.csv")
    detail=rows("rtol02/detail.csv")
    assert len(steps)==len(detail)==52
    for s,d in zip(steps,detail,strict=True):
        assert (s["step"],s["label"])==(d["step"],d["label"])
        assert float(s["closure"])<=1e-6
    assert steps[-1]["label"]=="restart"
    for k in ("step","time","time_lo","dt_used","err_est","escaped_erg","held_erg"):
        assert steps[-1][k]==steps[-2][k]
    assert len(rows("rtol02/ali.csv"))==sum(int(s["transfers"]) for s in steps)
    ref,trial=rows("work.csv")
    assert ref["seconds"]==trial["seconds"]
    assert isclose(fsum(float(s["dt_used"]) for s in steps[:-1]),float(ref["seconds"]),rel_tol=1e-14)
    retried=[s for s,d in zip(steps[:-1],detail[:-1],strict=True)
             if int(d["reject_newton"])+int(d["reject_error"])]
    assert len(retried)==7 and round(sum(float(s["wall"]) for s in retried))==3209
    assert sum(int(s["gmres"]) for s in retried)==6146
    curves=rows("curves.csv")
    structure=rows("structure.csv")
    for work in (ref,trial):
        r=[c for c in curves if c["label"]==work["label"]]
        assert len(r)==int(work["accepted"])+1 and r[-1]["seconds"]==work["seconds"]
        assert all(float(a["seconds"])<float(b["seconds"]) for a,b in zip(r,r[1:]))
    for c,d in zip(curves,structure,strict=True):
        assert all(c[k]==d[k] for k in ("label","step","T_c"))
    crossings=rows("crossings.csv")
    assert len(crossings)==4
    for a,b in zip(crossings[:2],crossings[2:],strict=True):
        assert a["from_Rsun"]==b["from_Rsun"] and a["to_Rsun"]==b["to_Rsun"]
        assert float(b["start_s"])<=float(a["start_s"])<float(a["end_s"])<=float(b["end_s"])
    fall=rows("fall.csv")
    for r in rows("phase.csv"):
        k=r["field"]
        matches=[]
        for a,b in zip(fall,fall[1:]):
            x,y,z=float(a[k]),float(b[k]),float(r["trial"])
            if x!=y and min(x,y)<=z<=max(x,y):
                matches.append(float(a["seconds"])+(z-x)/(y-x)*(float(b["seconds"])-float(a["seconds"])))
        assert len(matches)==int(r["crossings"])
        assert isclose(matches[0],float(r["first_match_s"]))


if __name__=="__main__":
    verify()
