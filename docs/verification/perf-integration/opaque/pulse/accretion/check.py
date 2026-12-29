"""Validate published accretion replay records using only the standard library."""
from pathlib import Path
from math import isclose, fsum
import csv

root=Path(__file__).parent


def rows(name):
    with (root/name).open() as stream:
        return list(csv.DictReader(stream))


def verify_trial(ref,trial,retries):
    label=trial["label"]
    steps=rows(label+"/steps.csv")
    detail=rows(label+"/detail.csv")
    assert len(steps)==len(detail)==int(trial["accepted"])+1
    for s,d in zip(steps,detail,strict=True):
        assert (s["step"],s["label"])==(d["step"],d["label"])
        assert float(s["closure"])<=1e-6
    assert steps[-1]["label"]=="restart"
    for k in ("step","time","time_lo","dt_used","err_est","escaped_erg","held_erg"):
        assert steps[-1][k]==steps[-2][k]
    assert len(rows(label+"/ali.csv"))==sum(int(s["transfers"]) for s in steps)
    assert ref["seconds"]==trial["seconds"]
    assert isclose(fsum(float(s["dt_used"]) for s in steps[:-1]),float(ref["seconds"]),rel_tol=1e-14)
    retried=[s for s,d in zip(steps[:-1],detail[:-1],strict=True)
             if int(d["reject_newton"])+int(d["reject_error"])]
    assert len(retried)==int(retries["retried_steps"])
    assert sum(int(s["gmres"]) for s in retried)==int(retries["gmres_on_retried_steps"])
    assert isclose(fsum(float(s["wall"]) for s in retried),float(retries["wall_s_on_retried_steps"]))
    assert isclose(float(retries["retried_wall_fraction"]),
                   float(retries["wall_s_on_retried_steps"])/fsum(float(s["wall"]) for s in steps[:-1]))


def verify():
    ref,*trials=rows("work.csv")
    assert [t["label"] for t in trials]==["rtol02","loose"]
    retries={r["label"]:r for r in rows("retries.csv")}
    for t in trials:
        verify_trial(ref,t,retries[t["label"]])
    curves=rows("curves.csv")
    structure=rows("structure.csv")
    for work in (ref,*trials):
        r=[c for c in curves if c["label"]==work["label"]]
        assert len(r)==int(work["accepted"])+1 and r[-1]["seconds"]==work["seconds"]
        assert all(float(a["seconds"])<float(b["seconds"]) for a,b in zip(r,r[1:]))
    for c,d in zip(curves,structure,strict=True):
        assert all(c[k]==d[k] for k in ("label","step","T_c"))
    crossings=rows("crossings.csv")
    assert len(crossings)==6
    for a,b in zip(crossings[:2]*2,crossings[2:],strict=True):
        assert a["from_Rsun"]==b["from_Rsun"] and a["to_Rsun"]==b["to_Rsun"]
        assert max(float(a["start_s"]),float(b["start_s"])) <= min(float(a["end_s"]),float(b["end_s"]))
    fall=rows("fall.csv")
    for r in rows("phase.csv"):
        k=r["field"]
        matches=[]
        for a,b in zip(fall,fall[1:]):
            x,y,z=float(a[k]),float(b[k]),float(r["trial"])
            if x!=y and min(x,y)<=z<=max(x,y):
                matches.append(float(a["seconds"])+(z-x)/(y-x)*(float(b["seconds"])-float(a["seconds"])))
        assert len(matches)==int(r["crossings"])
        if matches:
            assert isclose(matches[0],float(r["first_match_s"]))
        else:
            assert r["first_match_s"]==""


if __name__=="__main__":
    verify()
