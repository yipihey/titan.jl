"""Audit H capture into n=17..500 for two spectra with identical group energy.

Input is cloud_atomic.jl output. This is a rate integral at fixed state,
without level populations, reionization or feedback into the cloud.
"""
import csv
import math
from pathlib import Path
import sys

KB, H, C = 1.380649e-16, 6.62607015e-27, 2.99792458e10
ME, MH, MP = 9.1093837015e-28, 1.6735575e-24, 1.67262192369e-24
BOHR, EV = 5.29177210903e-9, 1.602176634e-12
RY = 0.5 * 4.80320471257e-10**2 / BOHR
A_RAD = 4*5.670374419e-5/C
EDGE = 0.7551*EV
KRAMERS = 2.8153e29


def planck_share(temp):
    """Below the first edge. Use the exponential series for the high tail."""
    x = EDGE/(KB*temp)
    if x < 1:
        raise ValueError("Expected a cold spectrum")
    tail = 0.
    for j in range(1, 100):
        u = j*x
        term = math.exp(-u)*(6+u*(6+u*(3+u)))/j**4
        tail += term
        if term <= math.ulp(tail):
            return 1-tail*15/math.pi**4
    raise ValueError("Unresolved Planck fraction")


def vf96(temp):
    # Verner & Ferland, 1996, Table 1. Spontaneous Case A only.
    if not 3 <= temp <= 1.e9:
        return None
    a,b = math.sqrt(temp/3.148), math.sqrt(temp/7.036e5)
    return 7.982e-11/(a*(1+a)**0.252*(1+b)**1.748)


def occupation(x):
    return math.exp(-x)/(-math.expm1(-x))


def shell(n, temp, tr, nc, dm, panels, limit):
    # Use log photon energy relative to the edge, independent of Titan's
    # rational frequency coordinate. Integrate the spontaneous Milne
    # kernel and multiply by the photon occupation for stimulation.
    beta = RY/(n*n*KB*temp)
    xmax = min(limit, EDGE/(KB*temp)-beta)
    if xmax <= 0 or panels<=0 or panels%2:
        raise ValueError("Invalid frequency range or Simpson rule")
    dy = math.log1p(xmax/beta)/panels
    gas = bath = sp = 0.
    for i in range(panels+1):
        x = beta*math.expm1(i*dy)
        r = beta/(beta+x)
        u = math.cbrt(1/(n*n*r))
        gaunt = 1 - 0.1728*u*(2*r-1) - 0.0496*u*u*(r*r+4*r/3+1/3)
        if gaunt <= 0.1:
            raise ValueError("Outside unclipped Gaunt regime")
        w = 1 if i in (0,panels) else (4 if i%2 else 2)
        kernel = w*gaunt*math.exp(-x)
        sp += kernel
        gas += kernel*occupation(beta+x)
        bath += kernel*occupation((beta+x)*temp/tr)
    v = 4*math.pi/3*(BOHR*n*math.sqrt((7*n*n+5)/4))**3
    phi = (H**2*MH/(2*math.pi*ME*KB*temp*MP))**1.5 * n*n * math.exp(-dm-nc*v)
    scale = dy/3 * 8*math.pi*KRAMERS/(C*C*n**5)*phi
    return sp*scale,gas*scale,bath*scale


def shells(bins):
    if bins == 0:
        return [(n,1) for n in range(17,501)]
    if bins<1:
        raise ValueError("Invalid shell count")
    edges = [16.5*(500.5/16.5)**(i/bins) for i in range(bins+1)]
    return [(math.sqrt(a*b),b-a) for a,b in zip(edges,edges[1:])]


def integrate(temp, energy, nc, dm, bins, panels, limit=48.):
    tr = (energy/A_RAD)**0.25
    gas_scale = energy/(A_RAD*temp**4*planck_share(temp))
    bath_scale = energy/(A_RAD*tr**4*planck_share(tr))
    parts = [(n,w,shell(n,temp,tr,nc,dm,panels,limit)) for n,w in shells(bins)]
    sp,gas,bath = [math.fsum(w*q[k] for _,w,q in parts) for k in range(3)]
    return dict(Tr=tr, gas_scale=gas_scale, bath_scale=bath_scale, sp=sp,
                gas=gas*gas_scale, bath=bath*bath_scale,
                high_n=math.fsum(w*q[1] for n,w,q in parts if n>250)*gas_scale)


def audit(path, zone):
    with path.open() as file:
        reader = csv.DictReader(file)
        sets = {}
        for row in reader:
            if int(row["zone"])!=zone:
                continue
            group = sets.setdefault(int(row["step"]),{})
            band = int(row["band"])
            if band in group:
                raise ValueError("Duplicate band")
            group[band] = {k:float(v) for k,v in row.items()}
    if not sets:
        raise ValueError("No atomic samples")
    for step,group in sorted(sets.items()):
        actual,dark,ir = (group[g] for g in (-1,0,1))
        if sorted(group)!=list(range(-1,7)) or dark["E"]!=0 or not ir["E"]>0:
            raise ValueError("Missing radiation control")
        for k in ("T","rho","nc","dm","ne","nHp","nH","col"):
            if any(r[k]!=actual[k] for r in group.values()):
                raise ValueError("Inconsistent atomic controls")
        temp = actual["T"]
        for bins, panels in ((10,256),(0,128),(0,256)):
            values = integrate(temp,ir["E"],actual["nc"],actual["dm"],bins,panels)
            yield dict(step=step, zone=zone, T=temp, bins=bins, panels=panels,
                       field=actual["alpha"], dark=dark["alpha"], ir=ir["alpha"],
                       top_increment=ir["top"]-dark["top"],vf96=vf96(temp),**values)


if __name__=="__main__":
    for i,row in enumerate(audit(Path(sys.argv[1]),int(sys.argv[2]))):
        if not i:
            writer=csv.DictWriter(sys.stdout,fieldnames=row,lineterminator="\n")
            writer.writeheader()
        writer.writerow(row)
