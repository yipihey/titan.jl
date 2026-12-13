"""Local radiation response to a sinusoidal gas temperature perturbation."""
import csv
import math
from pathlib import Path
import sys

from check_cloud_drivers import rows


def angular(a,s,y):
    """Return energy and longitudinal pressure per unit isotropic source.

    a and s are absorption and scattering depths over 1/k. y = omega/(k c).
    Positive imaginary frequency convention, isotropic elastic scattering.
    """
    t = a+s
    if s<0 or t<=0 or abs(y)>=1:
        raise ValueError("Expected positive extinction and subluminal phase speed")
    # A signed gain term is allowed only when the scattering integral
    # cannot regenerate the mode. Re(J) <= pi/2 for Re(z)>0.
    if a<0 and s*math.pi/2>=1:
        raise ValueError("Unverified stability with gain")
    z = complex(t,y)
    # J = <1/(z+i mu)>, K = <mu^2/(z+i mu)> = z*(1-z*J).
    # In thick material compute 1-z*J first. Eight terms at |z| >= 16
    # leave < 3/(19*16^16) relative tail in this difference.
    if abs(z)>=16:
        v = 1/(z*z)
        term = v
        diff = 0j
        for n in range(3,19,2):
            diff += term/n
            term *= -v
        j = (1-diff)/z
    else:
        j = complex((math.atan2(1+y,t)+math.atan2(1-y,t))/2,
                    -math.copysign(math.log1p(4*abs(y)/(t*t+(1-abs(y))**2))/4,y))
        diff = 1-z*j
    # 1-s*J rewritten to preserve the small absorption and escape terms.
    denominator = diff+complex(a,y)*j
    return j/denominator,z*diff/denominator


def moments(a,b,f,y):
    """Local two-moment equations with fixed Eddington factor f."""
    # The damping matrix has trace a+b and determinant ab+f.
    if b<=0 or not 0<f<=1 or a+b<=0 or a*b+f<=0 or abs(y)>=1:
        raise ValueError("Invalid moment coefficients")
    energy = 1/(complex(a,y)+f/complex(b,y))
    return energy,f*energy


def response(groups,slopes,length,method,omega):
    # All slopes refer to a unit fractional temperature change. Densities,
    # composition and the background intensity stay fixed in the source.
    energy = pressure = 0j
    norm = planck = 0.
    for g,d in zip(groups,slopes,strict=True):
        col = g["rho"]*length
        t = length/g["c"]
        a = col*g["absorption"]
        if method=="angular":
            j,p = angular(a,col*g["scatter"],omega*t)
        elif method=="moments":
            j,p = moments(a,col*g["transport"],g["eddington"],omega*t)
        else:
            raise ValueError("Unknown transport")
        planck += abs((j+p)*a*g["weight"])*0.75
        energy += j*t*(d["continuum"]+d["line"])
        pressure += p*t*(d["continuum"]+d["line"])
        # Bound the total across groups without relying on cancellation.
        norm += (abs(j)+abs(p))*t*(abs(d["continuum"])+abs(d["line"]))
    gas = slopes[0]["pg"]+slopes[0]["eg"]
    return dict(in_phase=(energy+pressure).real/gas,quadrature=(energy+pressure).imag/gas,
                pressure=pressure.real/slopes[0]["pg"],upper=norm/gas,
                lte=(4/3)*groups[0]["lte"]/gas,planck=planck)


def study(root,out):
    keys = ["step","zone","group"]
    data = rows(out/"groups.csv",keys)
    deriv = rows(out/"slopes.csv",keys+["h"])
    chem = rows(root/"drivers/chemistry.csv",keys[:2])
    gas = rows(root/"energy.csv",keys[:2])
    face = rows(root/"faces.csv",keys[:2])
    if len(data)!=len(chem)*6 or len(deriv)!=len(data)*2 or not data:
        raise ValueError("Incomplete spectral probe")
    for (step,zone),q in sorted(chem.items()):
        state = gas[step,zone]
        f = face[step,83]
        groups = [data[step,zone,g] for g in range(1,7)]
        first = groups[0]
        if not math.isclose(math.fsum(g["weight"] for g in groups),1,rel_tol=2e-15):
            raise ValueError("Invalid Planck weights")
        for g in groups:
            if (g["T"]!=state["T_K"] or g["rho"]!=state["rho"] or
                g["ell"]!=f["ell"] or g["speed"]!=f["speed"] or
                g["c"]!=2.99792458e10 or min(g["weight"],g["E"])<0 or
                min(g["dr"],g["ell"],g["rho"],g["lte"])<=0):
                raise ValueError("Inconsistent group or state")
        for h in (2.**-12,2.**-13):
            slopes = [deriv[step,zone,g,h] for g in range(1,7)]
            for key in ("pg","eg"):
                if slopes[0][key]<=0 or any(d[key]!=slopes[0][key] for d in slopes):
                    raise ValueError("Invalid gas slope")
            for scale in ("dr","ell"):
                for method in ("angular","moments"):
                    for frequency in ("omega","dyn"):
                        r = response(groups,slopes,first[scale],method,q[frequency])
                        if not all(map(math.isfinite,r.values())):
                            raise ValueError("Nonfinite response")
                        yield dict(step=int(step),zone=int(zone),h=h,scale=scale,method=method,
                                   frequency=frequency,**r)


if __name__=="__main__":
    result = list(study(*map(Path,sys.argv[1:])))
    writer = csv.DictWriter(sys.stdout,fieldnames=result[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(result)
