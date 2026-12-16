"""Audit fixed-state LW and neutral-pair diagnostics against mixed checkpoints."""
from itertools import groupby
from pathlib import Path
import math
import sys

from check_mixed_lw import M_H, band, mixed_contract, rows, save, snapshot


def checked(origin, series, path):
    initial,contract=mixed_contract(origin)
    group,c=band(initial.config["radiation"]["edges_ev"])
    assert group==3
    summary=[]
    for step,entries in groupby(rows(path),key=lambda r:int(r["step"])):
        data=[{key:float(x) for key,x in r.items()} for r in entries]
        if summary:
            assert step==summary[-1]["step"]+1
        packet=snapshot(series/f"checkpoint-{step}",contract)
        s=packet.state
        assert packet.config==initial.config and len(data)==len(s["T"])
        record,=(r for r in rows(series/"steps.csv") if int(r["step"])==step)
        dt=float(record["dt"])
        column=0.
        # Bounds use the operand scale to accommodate cancellation. Allow
        # 32 roundoffs for the short product and division chains including
        # reconstruction of rounded rates from the diagnostic CSV.
        tol=32*sys.float_info.epsilon
        for i in reversed(range(len(data))):
            r=data[i]
            assert r["k"]==i+1 and r["dt"]==dt and r["T"]==s["T"][i]
            n=s["rho"][i]*(s["Y_nuc_1"][i]+2*s["Y_nuc_2"][i])/M_H
            h,m=r["nH"],r["nH2"]
            assert n==r["nH_tot"] and m==.5*n*s["x_chem_2"][i]
            column+=m*(s["r"][i+1]-s["r"][i])
            assert column==r["column"] and 0<r["shield"]<=1
            f,b=r["gross"],r["collisional_loss"]
            loss=r["unshielded_forward"]
            assert math.isclose(loss,c*s["E_3"][i]*m,rel_tol=tol)
            assert math.isclose(r["lw"],r["free"]*r["shield"],rel_tol=tol)
            assert math.isclose(1/r["neutral_s"],4*f/h+b/m,rel_tol=tol)
            # Reconstruct each production term after the implicit change.
            # The quadratic term comes from consumption of two H atoms.
            z=r["dx"]*n/2
            assert -m<z<h/2 and math.isclose(z/m,r["implicit"],rel_tol=tol)
            D=r["free"]-r["lw"]
            assert math.isclose(r["frozen"],dt*D/m,rel_tol=tol)
            growth=(f+loss+r["free"])*4*(z/h)*(1-z/h)
            decay=(b+loss)*(z/m)
            terms=(z/dt,growth,decay,-D)
            assert abs(math.fsum(terms))<=tol*sum(map(abs,terms)),(step,i+1)
        a=data[0]
        peak=max(data,key=lambda row:abs(row["dx"]))
        summary.append(dict(step=step,dt=dt,T=a["T"],column=a["column"],
            above_column=sum(r["column"]>1e20 for r in data),
            in_slab_range=sum(500<r["T"]<5000 and r["column"]<=1e20 for r in data),
            outside_T=sum(not 10<=r["T"]<=10000 for r in data),
            central_neutral_s=a["neutral_s"],
            central_loss_ratio=a["unshielded_forward"]/a["collisional_loss"],
            central_frozen=a["frozen"],central_implicit=a["implicit"],central_dx=a["dx"],
            peak_dx=peak["dx"],shell=int(peak["k"])))
    assert summary
    return summary


if __name__=="__main__":
    if not __debug__ or len(sys.argv)!=5:
        raise SystemExit("Expected ORIGIN SERIES PAIRS NEW_CSV")
    save(Path(sys.argv[4]),checked(int(sys.argv[1]),Path(sys.argv[2]),Path(sys.argv[3])))
