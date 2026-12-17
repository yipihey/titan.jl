"""Compare the LW field and its direct chemical leverage at matched clocks.

The holding experiment changes only the energy in the local forward rate.
It neither freezes the actual radiation solve nor evolves the altered gas.
"""
import math
from pathlib import Path
import sys
import tomllib

from check_ir_mixed_trial import mixed_contract
from check_scatter_window import BASE, clock, snapshot, rows, save, clock_after
from check_line_depths import K, M_H
from lw_budget import band


def columns(snap, *, extrapolate=False, zones=100):
    """Yield shell, hydrogen density and inclusive outward H2 column."""
    s=snap.state
    r=s["r"]
    assert len(r)==zones+1 and r[0]==0
    column=0.
    for i in reversed(range(zones)):
        hydrogen=s["Y_nuc_1"][i]+2*s["Y_nuc_2"][i]
        temp=s["T"][i]
        assert r[i+1]>r[i] and 0<hydrogen<=1 and 10<=temp<math.inf
        assert temp<=1e4 or extrapolate, "LW shielding above its documented temperature range"
        assert s["E_3"][i]>=0 and s["rho"][i]>0 and 0<s["x_chem_2"][i]<=1
        density=s["rho"][i]*hydrogen/M_H
        column+=0.5*density*s["x_chem_2"][i]*(r[i+1]-r[i])
        yield i,density,column


def response(snap, *, extrapolate=False):
    group,factor=band(snap.config["radiation"]["edges_ev"])
    assert group==3
    zones=len(snap.state["T"])
    sensitivity=[0.]*zones
    for i,_,column in columns(snap,extrapolate=extrapolate,zones=zones):
        temp=snap.state["T"][i]
        x=column/5e14
        b=math.sqrt(K*temp/M_H)*1e-5
        root=math.sqrt(1+x)
        shield=0.965/(1+x/b)**1.1+0.035/root*math.exp(-8.5e-4*root)
        assert 0<shield<=1
        sensitivity[i]=factor*shield
    return sensitivity


def control():
    """Compare every reconstructed direct product with Julia's measured response."""
    contract=tomllib.loads((BASE/"contract.toml").read_text())
    samples=rows(BASE/"lw-exposure/230/shells.csv")
    assert len(samples)==1000
    peak=0.
    for j in range(10):
        snap=snapshot(BASE/f"through230/checkpoint-{221+j}",contract)
        for i,c in enumerate(response(snap)):
            row=samples[100*j+i]
            assert int(row["step"])==221+j and int(row["k"])==i+1
            energy=snap.state["E_3"][i]
            assert energy==float(row["E"])
            direct=float(row["dt"])*c*energy
            # Compare with the archived analytic product. The native test
            # separately accounts for cancellation in R(E) - R(2E).
            ref=float(row["direct"])
            assert math.isclose(direct,ref,rel_tol=32*sys.float_info.epsilon)
            peak=max(peak,abs(direct-ref)/ref if ref else 0.)
    return peak


def peak(values):
    i=max(range(len(values)),key=lambda k:abs(values[k]))
    return i+1,abs(values[i])


def measure(base,trial,parts,*,restart=None):
    if parts==1:
        assert trial.resolve()==base.resolve()
    targets=rows(base/"steps.csv")
    records=rows(trial/"steps.csv")
    assert len(records)==parts*len(targets)>0
    parent=int(targets[0]["step"])-1
    origin = parent if restart is None else restart[0]
    assert origin in (200,230)
    initial,contract=mixed_contract(parent,base if parts>1 else None,parts,restart=restart)
    _,original=mixed_contract(origin)
    previous=(initial.time,initial.time_lo)
    held=initial.state["E_3"]
    for j,row in enumerate(records):
        target=targets[j//parts]
        dt=float(row["dt"])
        assert dt==float(target["dt"])/parts and dt>0 and int(row["step"])==parent+1+j
        fine=snapshot(trial/f"checkpoint-{parent+1+j}",contract)
        assert fine.config==initial.config and fine.state["r"]==initial.state["r"]
        assert clock_after(previous,dt)==clock(row)==(fine.time,fine.time_lo)
        previous=clock(row)
        field=fine.state["E_3"]
        c=response(fine)
        if (j+1)%parts==0:
            assert previous==clock(target)
            n=parent+1+j//parts
            assert int(target["step"])==n
            h=float(target["dt"])
            # Use the same final material and the entire coarse duration
            # for all three direct sensitivities. Isolate the energy effect.
            def exposure(diff):
                return peak([h*k*e for k,e in zip(c,diff,strict=True)])
            k,direct=exposure(field)
            p,freeze=exposure([x-y for x,y in zip(held,field,strict=True)])
            if parts==1:
                yield dict(step=n,dt=h,peak_energy=max(field),direct_zone=k,direct=direct,
                           centre=h*c[0]*field[0],held_zone=p,held=freeze)
            else:
                coarse=snapshot(base/f"checkpoint-{n}",original)
                assert coarse.config==initial.config and coarse.state["r"]==initial.state["r"]
                assert previous==(coarse.time,coarse.time_lo)
                delta=[x-y for x,y in zip(coarse.state["E_3"],field,strict=True)]
                zone,change=peak(delta)
                m,error=exposure(delta)
                yield dict(step=n,trial=int(row["step"]),dt=h,peak_energy=max(field),
                           energy_zone=zone,energy_delta_over_peak=change/max(field),
                           direct_zone=k,direct=direct,difference_zone=m,difference=error,
                           held_zone=p,held=freeze)
            held=field


if __name__=="__main__":
    if not __debug__ or len(sys.argv) not in (3,5,7):
        raise SystemExit("Expected ORIGINAL [REFINED PARTS [ORIGIN PARENT_DIR]] NEW_CSV")
    print("Peak relative control error",control())
    out=Path(sys.argv[-1])
    assert not out.exists()
    base=Path(sys.argv[1])
    trial,parts=(base,1) if len(sys.argv)==3 else (Path(sys.argv[2]),int(sys.argv[3]))
    restart = (int(sys.argv[4]),Path(sys.argv[5])) if len(sys.argv)==7 else None
    save(out,list(measure(base,trial,parts,restart=restart)))
