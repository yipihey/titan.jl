"""Change only the gas pressure term on the measured dual control volume."""
import math
from pathlib import Path
import sys

from check_scatter_window import rows, save


def forces(support,thermo):
    samples=rows(thermo)
    step,={int(r["step"]) for r in samples}
    faces=[f for f in rows(support) if int(f["step"])==step]
    assert len(faces)==99
    readings={(int(r["k"]),r["case"]):r for r in samples}
    cases=("omitted","oscillator","bound_min","bound_max")
    shells=range(1,1+len(readings)//len(cases))
    assert len(readings)==len(samples)
    assert set(readings)=={(k,c) for k in shells for c in cases}
    assert len(shells)>=2
    for k in shells[:-1]:
        f={key:float(v) for key,v in faces[k-1].items()}
        assert f["face"]==k and f["gravity"]<0 and f["dual_g"]>0
        area=4*math.pi*f["radius_cm"]*f["radius_cm"]
        def pressure(a,b):
            return area*((a+f["pt"])-(b+f["pt_right"]))/f["dual_g"]
        assert pressure(f["p"],f["p_right"])==f["pressure"]
        g=-f["gravity"]
        for c in cases:
            a,b=readings[k,c],readings[k+1,c]
            assert float(a["p0"])==f["p"] and float(b["p0"])==f["p_right"]
            for held,key in (("temperature","p"),("energy","match_p")):
                new=pressure(float(a[key]),float(b[key]))
                delta=new-f["pressure"]
                yield dict(step=step,face=k,case=c,held=held,g=g,original=f["pressure"]/g,
                           changed=new/g,difference=delta/g,du_dt=f["du_dt"],
                           fixed_other_terms=f["du_dt"]+delta)


if __name__=="__main__":
    if not __debug__ or len(sys.argv)!=4:
        raise SystemExit("Expected FACES_CSV PRESSURE_CSV NEW_CSV")
    save(Path(sys.argv[3]),list(forces(*map(Path,sys.argv[1:3]))))
