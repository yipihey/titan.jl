"""Check the excess H₂ ledger by differencing the two v1 slab tails."""
import csv
from decimal import Decimal as D, localcontext
import gzip
import math
from pathlib import Path
import sys
import tomllib

from check_finite_ions import EPS, N, indexed, inventory, numeric, save
from check_lw_shells import BASE, K, M_H, band, rows
from check_mixed_lw import snapshot

REPORT=Path(__file__).resolve().parents[1]/"docs/verification/lw-predictor"
EV=1.602176634e-12
C=2.99792458e10


def tail(column, T):
    # Independent high-precision antiderivative, no log1p/expm1.
    x=D(column)/D("5e14")
    b=(D(K)*D(T)/D(M_H)).sqrt()/D("1e5")
    a=D("0.00085")
    return D("5e14")*(D("9.65")*b/(1+x/b)**D("0.1")+
                      D("0.070")/a*(-a*(1+x).sqrt()).exp())


def close(a,b):
    assert math.isclose(a,b,rel_tol=32*EPS), (a,b)


def audit(path):
    assert (path/"initial.csv").read_bytes()==(REPORT.parent/"primordial-cell/initial.csv").read_bytes()
    initial,=map(numeric,rows(path/"initial.csv"))
    slab,=map(numeric,rows(path/"slab.csv"))
    T,dt,m0=initial["T"],initial["dt"],initial["nH2"]
    shell=numeric(indexed(REPORT/"columns/shells.csv","step","k")["170","99"])
    assert T==shell["T"] and slab["outer"]==shell["N"]
    close(slab["width"]*m0,shell["dN"])
    config=tomllib.loads((BASE/"contract.toml").read_text())
    state=BASE/"through170/checkpoint-170"
    snap=snapshot(state,config)
    edges=snap.config["radiation"]["edges_ev"]
    g,factor=band(edges)
    assert g==3 and slab["baseline"]==snap.state["E_3"][98]
    assert slab["tol"]==snap.config["solver"]["h2_coupling_tol"]
    close(factor,slab["C"])
    close((slab["baseline"]+slab["limit"])*dt*factor,slab["tol"])
    J=tail(shell["N"],T)
    J0=tail(0,T)
    transmission=float(J/J0)
    close(transmission,slab["transmission"])
    close(slab["legacy"],(edges[2]-edges[1])*EV/6.62607015e-27/(1.1e8*float(J0)))
    close(slab["cost"],C/(factor*float(J0)))
    close(slab["gas"],4.88*EV)
    with gzip.open(REPORT/"columns/mean.csv.gz","rt") as stream:
        control={(r["mode"],int(r["N"]),int(r["step"])):r for r in csv.DictReader(stream)}
    data=indexed(path/"results.csv","mode","deplete","N","step")
    assert len(data)==4*sum(N)
    for mode,start in (("limit",slab["limit"]),("pulse",initial["change"])):
        for n in N:
            weak=float(control["weak",n,n]["nH2"])
            for deplete in (0,1):
                last=start
                events,hd,gas,light=[],[],[],[]
                for step in range(1,n+1):
                    r=numeric(data[mode,str(deplete),str(n),str(step)],("mode",))
                    inventory(r,initial)
                    m,z=r["nH2"],r["Z"]
                    if mode=="pulse" and not deplete:
                        old=control["lw",n,step]
                        assert all(r[k]==float(v) for k,v in old.items() if k.startswith("n"))
                    end=D(shell["N"])+D(slab["width"])*D(m)
                    absorbed=float((J-tail(end,T))/J)
                    assert 0<absorbed<1 and 0<z<=last
                    # Compute loss directly from integrated incident and exit
                    # fluxes. Check against the program's change in chemistry.
                    removed=(dt/n)*C*transmission*z*absorbed/slab["width"]
                    close(z+deplete*removed/transmission,last)
                    assert z<last if deplete else z==last
                    close(r["events"]*slab["cost"],removed)
                    close(r["hd_events"],r["events"]*r["nHD"]/m)
                    close(r["deposited"],4.88*EV*r["events"])
                    close(r["fluorescent"]+r["deposited"],removed)
                    last=z
                    for seq,key in zip((events,hd,gas,light),("events","hd_events","deposited","fluorescent")):
                        seq.append(r[key])
                initial_energy=transmission*start
                spent=math.fsum(gas+light)
                residual=math.fsum((initial_energy,-transmission*last,-deplete*spent))/initial_energy
                # A rounded update per substep plus the initial and final products.
                assert abs(residual)<=(n+4)*EPS
                response=(weak-m)/m0
                assert 0<response and (response<slab["tol"])==(mode=="limit")
                yield dict(mode=mode,N=n,deplete=deplete,loss=response,
                           used=spent/initial_energy,gas=math.fsum(gas),fluorescence=math.fsum(light),
                           event_density=math.fsum(events),HD_over_H2=math.fsum(hd)/math.fsum(events),
                           gas_scale=math.fsum(gas)/(initial["nH_tot"]*K*T),residual=residual)


def reject_bad_ledgers(path):
    """Reject a second attenuation, a missing fluorescent loss and a second binding charge."""
    from tempfile import TemporaryDirectory
    slab,=map(numeric,rows(path/"slab.csv"))
    first,rest=(path/"results.csv").read_text().split("\n",1)
    record,rest=rest.split("\n",1)
    with TemporaryDirectory() as folder:
        folder=Path(folder)
        for name in ("slab.csv","initial.csv"):
            (folder/name).write_bytes((path/name).read_bytes())
        for key,multiplier in (("events",slab["transmission"]),("fluorescent",0.),
                               ("deposited",1+4.48/4.88)):
            row=record.split(",")
            i=first.split(",").index(key)
            row[i]=str(float(row[i])*multiplier)
            (folder/"results.csv").write_text("\n".join((first,",".join(row),rest)))
            try:
                next(audit(folder))
            except AssertionError:
                continue
            raise AssertionError(f"Accepted inconsistent {key}")


if __name__=="__main__":
    if not __debug__ or len(sys.argv)!=3:
        raise SystemExit("Expected RUN NEW_CSV")
    with localcontext() as ctx:
        ctx.prec=60
        results=list(audit(Path(sys.argv[1])))
        reject_bad_ledgers(Path(sys.argv[1]))
    for a,b in zip(results[::2],results[1::2],strict=True):
        assert a["loss"]>b["loss"] and a["used"]>b["used"]
    save(Path(sys.argv[2]),results)
