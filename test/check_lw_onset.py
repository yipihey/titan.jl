"""Check prescribed LW histories against the same gas with no added light."""
from pathlib import Path
import sys
from check_finite_ions import EPS, check_conservation, indexed, numeric, save
from lw_budget import band

SHAPES=("constant","rise","flash")
PEAKS=(0.,0.01,0.1,0.5,0.99,1.,1.01,2.,4.,10.,100.)
SAMPLES=(2,8,32,128)


def verify(folder):
    base=numeric(indexed(folder/"initial.csv")[()])
    rows=indexed(folder/"results.csv","shape","multiple","N")
    assert len(rows)==len(SHAPES)*len(PEAKS)*len(SAMPLES)
    _,C=band([11.2,13.58993546844375])
    def state(shape,multiple,count):
        return numeric(rows[shape,str(multiple),str(count)],("shape",))
    for shape in SHAPES:
        for multiple in PEAKS:
            previous=None
            for N in SAMPLES:
                r=state(shape,multiple,N)
                control=state("constant",0.,N)
                check_conservation(r,base)
                assert 0<=r["residual"]<=64*EPS and 0<=r["flux"]<=128*EPS
                assert r["factor"]==C and r["dt"]==base["dt"] and r["tol"]==1e-6
                E0=control["E0"]
                scale=C*r["dt"]
                peak=E0+multiple*r["tol"]/scale
                assert 0<E0==r["E0"] and peak==r["peak"]
                assert r["start"]==(peak if shape=="constant" else E0)
                assert r["stop"]==(E0 if shape=="flash" else peak)
                fraction=1. if shape=="constant" else 0.5
                mean=E0+(peak-E0)*fraction
                # At most N positive summands with several products each.
                assert abs(r["dose"]/(mean*scale)-1)<=(N+12)*EPS
                def loss(field):
                    return (control[field]-r[field])/base[field]
                change=loss("nH2")
                if multiple==0:
                    assert change==loss("nHD")==0
                else:
                    assert 0<change<=fraction*multiple*r["tol"]
                yield dict(shape=shape,multiple=multiple,N=N,added=fraction*multiple*r["tol"],
                           endpoints=scale*max(r["start"],r["stop"]),peak=scale*peak,
                           end_pass=scale*max(r["start"],r["stop"])<=r["tol"],
                           peak_pass=scale*peak<=r["tol"],H2_loss=change,HD_loss=loss("nHD"),
                           refinement="" if previous is None else change-previous)
                previous=change


if __name__=="__main__":
    if not __debug__ or len(sys.argv)!=3:
        raise SystemExit("Expected INPUT NEW_CSV")
    data=list(verify(Path(sys.argv[1])))
    fine=[r for r in data if r["N"]==128]
    # A resolved weak source and a hidden flash are different tests.
    assert all(max(r["H2_loss"],r["HD_loss"])<=1e-6 for r in data if r["peak_pass"])
    assert any(r["shape"]=="flash" and r["end_pass"] and not r["peak_pass"]
               and r["H2_loss"]>1e-6 for r in fine)
    save(Path(sys.argv[2]),data)
    for key in ("end_pass","peak_pass"):
        print(key,max(r["H2_loss"] for r in fine if r[key]))
    print("last refinement",max(abs(r["refinement"]) for r in fine))
