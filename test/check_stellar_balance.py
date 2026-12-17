"""Gravity and pressure at common physical radii on the stellar test grids."""
import math
from pathlib import Path
import sys

from cloud_prefix import clock_after
from compare_projection_window import records, save

G, C = 6.67430e-8, 2.99792458e10


def support(data,i,gr):
    # Face i lies between 1-based shells i and i+1.
    a,b = data[i-1:i+1]
    r,m = a["r"],a["mass"]
    dm = (b["mass"]-(data[i-2]["mass"] if i>1 else 0))/2
    p,q = (s["gas"]+s["rad"]/3 for s in (a,b))
    g = G*m/r**2
    if gr:
        rho = (a["rho"]+b["rho"])/2
        mean = (p+q)/2
        e = sum(s["e"]+s["rad"]/s["rho"] for s in (a,b))/2
        g *= ((1+mean/(rho*C**2))*(1+4*math.pi*r**3*mean/(m*C**2))
              *(1+e/C**2)/(1-2*G*m/(r*C**2)))
    scale = 4*math.pi*r*r/(g*dm)
    return (a["gas"]-b["gas"])*scale,(p-q)*scale


def moment(profile):
    r,m = 0.,0.
    terms = []
    for s in profile:
        x,y = s["r"],s["mass"]
        assert x>r and y>m and min(s["rho"],s["T"],s["rad"],s["gas"])>0
        terms.append(0.6*(y-m)*(x**5-r**5)/(x**3-r**3))
        r,m = x,y
    return math.fsum(terms)


def audit(root,native):
    steps = list(records(root/"steps.csv"))
    final = steps[-1]
    case,n,bins = final["problem"],int(final["n"]),int(final["bins"])
    assert root.name==f"{case}-{n}-{bins}" and n%10==0
    co = case=="co"
    t = (0.,0.)
    for i,r in enumerate(steps,1):
        assert int(r["step"])==i and r["mode"]==("be" if co else "trbdf2")
        dt = float(r["dt"])
        t = clock_after(t,dt)
        assert dt>0 and t==(float(r["time"]),float(r["time_lo"]))
        d,w,s,b = (float(r[k]) for k in ("dE_tot","flux_work","src_net","imbalance"))
        assert d+w-s==b and math.isfinite(b)
    assert t[0]==(3 if co else 15000)
    profile = [{k:float(v) for k,v in r.items() if v} for r in records(root/"profile.csv")]
    a,b = profile[:n],profile[n:]
    assert len(b)==n and all(s["u"]==s["step"]==0 for s in a)
    assert all(s["step"]==len(steps) for s in b)
    for i,(s,x) in enumerate(zip(a,b,strict=True),1):
        assert i==s["k"]==x["k"]
    drift = max(abs(x["mass"]-s["mass"])/s["mass"] for s,x in zip(a,b,strict=True))
    assert all(b[0][k]==float(final[k]) for k in ("T","rho"))
    density = b[0]["rho"]/a[0]["rho"]
    inside = min(s["u"] for s in b[:2*n//5-1])
    assert inside==float(final["inner_u"])
    minimum = min(float(r["min_u"]) for r in steps)
    if bins==1 and n==100:
        suffix = "gr" if case=="gr" else "newt"
        expected = ({"rho_c_ratio":density,"u_min_seen":minimum,
                     "X_O16_ratio":b[0]["oxygen"]/a[0]["oxygen"]} if co else
                    {"fac_"+suffix:density,"umin_"+suffix:inside})
        for key,value in expected.items():
            assert float(native.split(key+" = ")[1].splitlines()[0])==value
    gas,thick = support(a,1,case=="gr")
    return dict(problem=case,n=n,bins=bins,steps=len(steps),mass_g=a[-1]["mass"],
                gas1=gas,thick1=thick,thick10=support(a,n//10,case=="gr")[1],
                thick40=support(a,2*n//5,case=="gr")[1],central_density_ratio=density,
                rms_radius_change=math.sqrt(moment(b)/moment(a))-1,
                final_inner_cm_s=inside,lowest_cm_s=minimum,
                absolute_imbalance_erg=math.fsum(abs(float(r["imbalance"])) for r in steps),
                max_relative_mass_change=drift)


if __name__=="__main__":
    if not __debug__:
        raise ValueError("Enable assertions")
    folder,output = map(Path,sys.argv[1:])
    reference = Path("docs/verification/stellar-quadrature/native.txt").read_text()
    save(output,(audit(p.parent,reference) for p in sorted(folder.glob("*/steps.csv"))))
