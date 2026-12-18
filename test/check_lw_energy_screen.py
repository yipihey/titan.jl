"""Screen the direct energy consequence of a proposed weak LW correction."""
import csv
import io
from pathlib import Path
import sys
import tarfile
import tempfile
import tomllib

from check_lw_exchange import C, EV, K, BASE, REPORT, band, close, indexed, numeric, rows, save, tail
from check_lw_shells import mixed_contract, snapshot
from check_ir_coupled import fields


def energy_weights(T,x2,factor):
    # For unit unshielded dose, hold material fixed. At most x2/2
    # molecules per hydrogen nucleus. Both weights are in units kT.
    assert 10<=T<=1e4 and 0<=x2<=1
    cost=C/(factor*float(tail(0,T)))
    gas=4.88*EV
    assert cost>gas
    return tuple(.5*x2*e/(K*T) for e in (gas,cost))


def checkpoints():
    contract=tomllib.loads((BASE/"contract.toml").read_text())
    for step in (170,200,230):
        yield step,snapshot(BASE/f"through{step}/checkpoint-{step}",contract)
    mixed=BASE/"transition/mixed"
    for step in (254,259,260):
        snap,_=mixed_contract(step,restart=(200,mixed/"early260/leg"),method="continuation")
        yield step,snap


def limits():
    source=indexed(REPORT/"columns/shells.csv","step","k")
    assert len(source)==600
    for step,snap in checkpoints():
        g,factor=band(snap.config["radiation"]["edges_ev"])
        assert g==3
        for i,(T,x2) in enumerate(zip(snap.state["T"],snap.state["x_chem_2"],strict=True)):
            row=numeric(source[str(step),str(i+1)])
            assert T==row["T"] and 0<row["mean"]<=1
            gas,total=energy_weights(T,x2,factor)
            yield dict(step=step,k=i+1,T=T,x2=x2,gas=gas,total=total,
                       slab_gas=gas*row["mean"],slab_total=total*row["mean"])


def decisions(tol,weights):
    for trial in ("warm","mixed","pulse"):
        running=0.
        for row in rows(REPORT/(trial+"-checks/effects.csv")):
            dose=float(row["dose"])
            peak=float(row["exposure"])
            assert 0<=dose<=peak
            original=row["accepted"]=="True"
            if original:
                running+=dose
            close(running,float(row["running"]))
            # Check the original recorded sequence, even after a failure.
            # A different decision would require a new coupled integration.
            gas,total=(running*w for w in weights)
            yield dict(trial=trial,step=row["step"],solve=row["solve"],iteration=row["iteration"],
                       original=original,peak=peak,dose=dose,running=running,
                       gas=gas,total=total,gas_ok=original and gas<=tol,
                       total_ok=original and total<=tol)


def endpoint_test(archive,trial,data,factor):
    """Project actual predictor corrections onto fixed endpoint compositions."""
    by_key={(r["step"],r["solve"],r["iteration"]):r for r in data if r["trial"]==trial}
    def table(name):
        return csv.DictReader(io.TextIOWrapper(archive.extractfile(f"{trial}/{name}.csv")))
    dt={r["step"]:float(r["dt"]) for r in table("steps")}
    increments={key:{} for key in by_key}
    for r in table("shells"):
        key=r["step"],r["solve"],r["iter"]
        if key in by_key:
            k=int(r["k"])
            assert k not in increments[key]
            increments[key][k]=dt[key[0]]*factor*abs(float(r["E"])-float(r["trial_E"]))
    running=[0.]*100
    for step in dt:
        with tempfile.TemporaryDirectory() as tmp:
            file=Path(tmp)/"step.h5"
            file.write_bytes(archive.extractfile(f"{trial}/step-{step}.h5").read())
            state=fields(file)
        weights=[energy_weights(t,x,factor)[1] for t,x in zip(state["T"],state["xH2"],strict=True)]
        assert len(weights)==100
        for key,r in by_key.items():
            if key[0]!=step:
                continue
            inc=increments[key]
            assert set(inc)==set(range(1,101))
            close(max(inc.values()),r["dose"])
            if r["original"]:
                for i,w in enumerate(weights):
                    running[i]+=inc[i+1]*w
        yield dict(trial=trial,step=step,min_T=min(state["T"]),max_x2=max(state["xH2"]),
                   max_weight=max(weights),peak_shell=running.index(max(running))+1 if any(running) else "",
                   cumulative=max(running))


def run(path):
    _,snap=next(checkpoints())
    solver=snap.config["solver"]
    tol=solver["newton_tol"]
    assert tol==solver["h2_coupling_tol"]
    _,factor=band(snap.config["radiation"]["edges_ev"])
    cold=energy_weights(10.,1.,factor)
    cells=list(limits())
    assert len(cells)==600 and all(r["gas"]<=cold[0] and r["total"]<=cold[1] for r in cells)
    data=list(decisions(tol,cold))
    assert sum(r["original"] for r in data)==37
    assert all(r["gas_ok"]==r["original"] for r in data)
    assert all(not r["original"] and r["peak"]>tol for r in data if r["trial"]=="pulse")
    assert any(r["original"] and not r["total_ok"] for r in data)
    with tarfile.open(REPORT/"replays.tar.xz") as archive:
        endpoints=[r for trial in ("warm","mixed","pulse")
                   for r in endpoint_test(archive,trial,data,factor)]
    assert len(endpoints)==8 and max(r["cumulative"] for r in endpoints)<tol
    path.mkdir()
    save(path/"endpoints.csv",endpoints)
    save(path/"screen.csv",data)
    save(path/"weights.csv",cells)
    for key in ("gas","total","slab_gas","slab_total"):
        top=max(cells,key=lambda r:r[key])
        print(key,top["step"],top["k"],top[key])
    print("Cold dose ceilings",*(tol/w for w in cold))


if __name__=="__main__":
    if not __debug__ or len(sys.argv)!=2:
        raise SystemExit("Expected NEW_DIRECTORY")
    run(Path(sys.argv[1]))
