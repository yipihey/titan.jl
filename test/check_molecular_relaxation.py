"""Match the relaxation experiment to both hydrogen probes and their clocks."""
import math
from pathlib import Path
import sys

from check_molecular_inventory import indexed, save
from check_scatter_window import rows, clock_after, clock


def modes(early,late,diagnostic,series):
    first=rows(early/"sources.csv")
    clocks={int(r["step"]):(float(r["time"]),float(r["low"])) for r in first}
    for r in rows(series/"steps.csv"):
        n=int(r["step"])
        if n in clocks:
            assert clocks[n]==clock(r)
        clocks[n]=clock(r)
    data=indexed(diagnostic/"modes.csv","step","k")
    assert set(data)=={(str(n),str(k)) for n in clocks for k in range(1,101)}
    expected=indexed(early/"results.csv","step","k","use")
    for key,r in indexed(late,"step","k","use").items():
        if key in expected:
            assert key[0]=="235" and r==expected[key]
        expected[key]=r
    prior={}
    for n in sorted(clocks):
        group=[]
        for k in range(1,101):
            key=str(n),str(k)
            q={j:float(v) for j,v in data[key].items()}
            assert all(math.isfinite(v) for v in q.values())
            assert min(q[k] for k in ("T","rho","hm","mp","h","e","dt","tff","frozen","restoring"))>0
            a,b,c,d=(q[k] for k in ("b11","b12","b21","b22"))
            tr=a+d
            det=a*d-b*c
            assert tr>0 and det>0
            disc=(a-d)**2+4*b*c
            rate=tr/2 if disc<0 else 2*det/(tr+math.sqrt(disc))
            assert math.isclose(rate,q["restoring"],rel_tol=1e-10)
            state=expected[(*key,"true")]
            assert all(q[j]==float(state[j]) for j in ("T","dt","h","e","hm","mp"))
            assert math.isclose(q["tff"],math.sqrt(3*math.pi/(32*6.67430e-8*q["rho"])),
                                rel_tol=4*math.ulp(1.))
            # Compare successive local responses in the same Eulerian cell.
            # Skip gaps, including the interval between the IC and step 18.
            change=lag=None
            if n-1 in clocks:
                assert clock_after(clocks[n-1],q["dt"])==clocks[n]
                change=max(abs(math.log(q[j]/prior[k][j])) for j in ("hm","mp"))
                # Linear response to a sustained drift of the local steady
                # solution. Keep both off-diagonal couplings in the inverse.
                u,v=((q[j]-prior[k][j])/q["dt"] for j in ("hm","mp"))
                lag=max(abs(d*u-b*v)/q["hm"],abs(a*v-c*u)/q["mp"])/det
            prior[k]=q
            tau=1/q["restoring"]
            group.append(dict(k=k,tau=tau,over_dt=tau/q["dt"],over_ff=tau/q["tff"],
                              lag=lag,rate_ratio=q["restoring"]/q["frozen"],
                              variation=None if change is None else change*tau/q["dt"]))
        slow=max(group,key=lambda r:r["tau"])
        gravity=max(group,key=lambda r:r["over_ff"])
        differences=[r for r in group if r["variation"] is not None]
        largest=max(differences,key=lambda r:r["variation"]) if differences else None
        worst=max(differences,key=lambda r:r["lag"]) if differences else None
        yield dict(step=n,centre_s=group[0]["tau"],slow_s=slow["tau"],shell=slow["k"],
                   over_dt=slow["over_dt"],slower=sum(r["over_dt"]>1 for r in group),
                   over_ff=gravity["over_ff"],ff_shell=gravity["k"],
                   min_ratio=min(r["rate_ratio"] for r in group),
                   max_ratio=max(r["rate_ratio"] for r in group),
                   variation=largest["variation"] if largest else None,
                   where=largest["k"] if largest else None,
                   lag=worst["lag"] if worst else None,lag_shell=worst["k"] if worst else None)


if __name__=="__main__":
    if not __debug__ or len(sys.argv)!=6:
        raise SystemExit("Expected EARLY LATE_RESULTS DIAGNOSTIC SERIES NEW_CSV")
    save(Path(sys.argv[5]),list(modes(*map(Path,sys.argv[1:5]))))
