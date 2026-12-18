"""Compare two evaluations of the mixed IR increment at fixed material and flux.

All transport and scalar values come from saved stages. No residual is
overwritten. The source includes the IR force work in the ray equation.
"""
import math
from pathlib import Path
import sys

from check_ir_coupled import B, C_LIGHT, fields, save, shell_volume
from verification_csv import rows
from cloud_ir_profile import weights


def compare(series, checked, parent, *, integral=False):
    energy = rows(checked/"shells.csv")
    ledger = {(int(r["step"]),int(r["stage"]),int(r["zone"])):r for r in energy}
    assert len(energy)==len(ledger)>0
    incoming=fields(parent/f"step-{int(energy[0]['step'])-1}.h5",mixed=True)
    previous=incoming["2/scalar"]
    stored=incoming["2/energy"]
    for n in sorted({k[0] for k in ledger}):
        data=fields(series/f"step-{n}.h5",mixed=True,integral=integral)
        assert data["r"]==incoming["r"]
        for i in (1,2):
            f={k[2:]:v for k,v in data.items() if k.startswith(f"{i}/")}
            assert f["stored"]==stored
            scalar=f["scalar"]
            if i==1:
                scalar=[x+B*(x-y) for x,y in zip(scalar,previous,strict=True)]
            h=f["h"]
            for k in range(len(scalar)):
                row=ledger[n,i,k+1]
                volume=shell_volume(*data["r"][k:k+2])
                total=f["bath"]+f["energy"][k]
                scale=float(row["scale_erg"])/volume
                assert min(scale,total)>0
                raw=f["power_c"]
                flux=f["transport"]
                left=flux[k]-raw[k]
                right=flux[k+1]-raw[k+1]
                change=f["change"][k]
                combined=int(row["combined"])
                if integral and not combined:
                    assert f["direct"][k] == f["residual"][k]
                if not (left or right or change or combined):
                    continue
                F=-h*(right-left)/volume
                tau=h*(f["χ"][k]-f["scatter"][k])
                w,v=weights(tau)
                shift=f["shift"][k]
                assert math.isclose(shift,w*F,rel_tol=16*math.ulp(1.))
                ds=scalar[k]-previous[k]
                dr=f["ray"][k]-stored[k]
                scatter=h*f["scatter"][k]*(f["first"][k]-f["average"][k])
                # The raw ray integral gives emission minus absorption, with
                # a separately known scattering defect. For the additional
                # face forcing, storage is w F and absorption is tau v F.
                source=math.fsum([-dr,-h*raw[k+1]/volume,h*raw[k]/volume,scatter,tau*v*F])
                balance=math.fsum([ds,h*flux[k+1]/volume,-h*flux[k]/volume,source])
                integrated=math.fsum([ds,-dr,scatter,-shift])
                magnitude=math.fsum(map(abs,(ds,dr,scatter,shift,F,source,
                    h*flux[k+1]/volume,h*flux[k]/volume,h*raw[k+1]/volume,h*raw[k]/volume)))
                # Two face differences, source summation, weights and the
                # precomputed shift have independent rounding paths.
                assert abs(balance-integrated)<=48*math.ulp(1.)*magnitude
                actual=f["residual"][k]*(h/C_LIGHT)/volume
                assert math.isclose(actual/total,float(row["ir_over_local_ir"]),rel_tol=8*math.ulp(1.))
                measured=f["direct"][k]*(h/C_LIGHT)/volume if integral else actual
                if integral and combined:
                    # Independent storage uses two rounded scalar snapshots
                    # and TR extrapolation. The driver differences the high
                    # and low words separately before multiplying by volume.
                    rounding=magnitude+abs(scalar[k])+abs(previous[k])+total
                    assert abs(actual-integrated)<=64*math.ulp(1.)*rounding, (n,i,k,actual,integrated,rounding)
                # Substituting only the mean still contains cancellation
                # between gross emission and absorption in the original row.
                substituted=math.fsum([measured,-tau*(change-v*F)])
                yield dict(step=n,stage=i,zone=k+1,combined=row["combined"],tau=tau,
                    actual=actual/total,recorded=measured/total,mean_only=substituted/total,
                    integrated=integrated/total,weighted_recorded=w*measured/total,
                    mean_delta=(change-v*F)/total,source=source/scale,
                    recorded_gas=measured/scale,integrated_gas=integrated/scale,
                    storage=ds/total,transport=h*(flux[k+1]-flux[k])/volume/total,
                    scatter=scatter/total)
            previous=scalar
            stored=f["energy"]


if __name__=="__main__":
    integral=sys.argv[1:2]==["--integral"]
    if integral:
        sys.argv.pop(1)
    if not __debug__ or len(sys.argv)!=5:
        raise SystemExit("Expected [--integral] SERIES CHECKED PARENT_SERIES NEW_CSV")
    out=Path(sys.argv[4])
    assert not out.exists()
    result=list(compare(*map(Path,sys.argv[1:4]),integral=integral))
    assert result
    save(out,result)
    for name in ("actual","recorded","mean_only","integrated","recorded_gas","integrated_gas"):
        peak=max(result,key=lambda r:abs(r[name]))
        print(name,peak["step"],peak["stage"],peak["zone"],peak[name])
