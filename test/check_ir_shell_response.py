"""Check IR probes against HDF5 and a direct chord integral.

python3 -B test/check_ir_shell_response.py ROOT PIN TABLES OUT [--trial]
ROOT is the managed run or the separate matched replay.
"""
import math
from pathlib import Path
import sys

from check_radiation_trace import rows,save
from cloud_prefix import clock,file_digest
from compare_cloud_states import read

C = 2.99792458e10
A_RAD = 4*5.670374419e-5/C


def direct(r,chi,j,h,subdivisions):
    """Source in shell j only, zero incident perturbation and no scattering return.

    Integrate the emission once on the inward leg, transmit it through
    the inside twice, and add the outward leg. Split each impact ring
    into equal areas while keeping the material shells unchanged.
    """
    radius = r[j+1]
    radii = [x/radius for x in r[:j+2]]
    rates = [(x+1/h)*radius for x in chi[:j+1]]
    def contributions():
        for i in range(j+1):
            left,right = radii[i]**2,radii[i+1]**2
            width = (right-left)/subdivisions
            for k in range(subdivisions):
                l,b = left+width*k,left+width*(k+1)
                def extent(x):
                    # Area mean of sqrt(x^2 - impact^2). The last
                    # annulus ends at x exactly in real arithmetic.
                    u = math.sqrt(x*x-l)
                    v = math.sqrt(max(x*x-b,0.))
                    return (2/3)*(u*u+u*v+v*v)/(u+v)
                z = [0.,*(extent(x) for x in radii[i+1:])]
                path = z[-1]-z[-2]
                inner = math.fsum(rates[m]*(z[m-i+1]-z[m-i]) for m in range(i,j))
                depth = rates[j]*path
                leave = -math.expm1(-depth)
                # Taylor series for mean emission in one half chord.
                # The next term is bounded by depth^7/8! below 0.01.
                mean = (depth*(1/2-depth*(1/6-depth*(1/24-depth*(1/120-depth*(1/720-depth/5040)))))
                        if depth<0.01 else 1-leave/depth)
                both = 2*mean+math.exp(-2*inner)*leave**2/depth
                yield width*path*both
    return 0.75*math.fsum(contributions())/(1-radii[j]**3)/rates[j]*radius


def check(root,pin,tables,trial):
    hashes = {p:digest for digest,p in (line.split() for line in pin.read_text().splitlines())}
    def values(file):
        for row in rows(tables/(file+".csv")):
            v = {k:float(x) for k,x in row.items()}
            assert all(map(math.isfinite,v.values()))
            yield v
    coefficients = {}
    for row in values("opacity"):
        step = int(row["step"])
        v = coefficients.setdefault(step,[])
        assert row["zone"]==len(v)+1
        assert math.isclose(row["chi"],row["continuum"]+row["hd"]+row["scatter"],rel_tol=8*sys.float_info.epsilon)
        v.append(row["chi"])
    samples = iter(values("response"))
    previous = None
    for m,p in zip(values("medium"),values("parts"),strict=True):
        a,b = next(samples),next(samples)
        step,j = int(m["step"]),int(m["zone"])-1
        assert all(t["step"]==step and t["zone"]==j+1 for t in (p,a,b))
        assert a["h"]==2*b["h"]==2**-12
        if step!=previous:
            name = f"trial-{step}.h5" if trial else f"ck/ck_{step:09d}.h5"
            path = root/name
            assert file_digest(path)==hashes[name]
            _,_,s = read(path,precise=True,include_h2=False)
            assert clock(path,precise=True)==(step,m["time_s"],m["dt_s"],m["time_lo_s"])
            previous = step
        r = s["r"]
        assert len(coefficients[step])+1==len(r) and m["chi"]==coefficients[step][j]
        assert s["T"][j]==m["T"] and s["rho"][j]==m["rho"]
        assert r[j+1]==m["r_cm"] and r[j+1]-r[j]==m["dr"]
        eq = 4*A_RAD*m["T"]**4*m["weight"]
        assert math.isclose(eq,m["eq"],rel_tol=8*sys.float_info.epsilon)
        assert b["ir_to_gas"]==(b["energy"]+b["pressure"])/b["gas"]
        # Independently integrate the direct part of the unit thermal
        # probe. Report finer radial impact sampling separately.
        unit = [(m["chi"]-m["scatter"])*direct(r,coefficients[step],j,C*m["dt_s"],n)
                for n in (1,4,16)]
        # Two independent evaluations of the annulus path and
        # attenuation, including the series/direct switch at 0.01.
        assert math.isclose(unit[0],m["unit_direct"],rel_tol=1e-12), (step,j,unit,m["unit_direct"])
        yield dict(step=step,zone=j+1,direct=unit[0],refine4=unit[1],refine16=unit[2],
                   ratio=b["ir_to_gas"],eq_ratio=b["equilibrium_to_gas"],
                   probe_change=abs(a["ir_to_gas"]-b["ir_to_gas"]),
                   half_change=abs(p["half"]-b["ir_to_gas"]),
                   twice_change=abs(p["twice"]-b["ir_to_gas"]))
    assert previous is not None and next(samples,None) is None


if __name__=="__main__":
    if len(sys.argv)!=5 and not (len(sys.argv)==6 and sys.argv[5]=="--trial"):
        sys.exit(__doc__)
    root,pin,tables,out = map(Path,sys.argv[1:5])
    save(out,list(check(root,pin,tables,sys.argv[5:]==["--trial"])))
