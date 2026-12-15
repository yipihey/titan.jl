"""Independent HD cooling checks at saved central states of the z=19 cloud.

Usage: cloud_hd_spectrum.py RUN PREFIX MEDIUM_DIR c003501.cat LAST
MEDIUM_DIR comes from cloud_ir_medium.jl with explicit H2 lines. Energies
in the catalog reader are divided by k_B. No molecular data enter Titan.
"""
import csv
import hashlib
import math
from pathlib import Path
import sys
import tomllib

from cloud_boundary_work import records
from cloud_chemistry import M_H
from cloud_ir_balance import C_LIGHT, balance
from compare_cloud_states import read

H = 6.62607015e-27
K = 1.380649e-16
# CDMS 003501 v3, Aug 2026. Integrated intensity in nm^2 MHz at 300 K.
# https://cdms.astro.uni-koeln.de/classic/predictions/catalog/e003501.cat
CDMS_HASH = "b32fcb922cf3f8b2b0a4fcb114cea3bf012aeab77da69a14f15348ebd975fa57"
Q300 = 5.0418

# Lipovka et al. 2005, table 1. Rows are powers of log10(T/K),
# columns are powers of log10(atomic hydrogen density in cm^-3).
# https://arxiv.org/pdf/astro-ph/0503682#page=3
D = ((-42.57688, .92433, .54962, -.07676, .00275),
     (21.93385, .77952, -1.06447, .11864, -.00366),
     (-10.19097, -.54263, .62343, -.07366, .002514),
     (2.19906, .11711, -.13768, .01759, -.000666317),
     (-.17334, -.00835, .0106, -.001482, .000061926))


def titan_emission(T,nH):
    """Independent evaluation of PrimordialNet.jl over the HD collision grid."""
    if not (100 <= T <= 2000 and 0 < nH < math.inf):
        raise ValueError("Expected HD-H conditions within comparison grid")
    return hd_fit(T,nH)


def hd_fit(T,nH):
    """Unclamped emissivity per HD molecule in the two fits' common domain."""
    if not (10 <= T <= 6000 and 0 < nH < math.inf):
        raise ValueError("Outside common HD emission fit domain")
    a,b = math.log10(T),math.log10(T/1000)
    high = (-55.5725,56.649,-37.9102,12.698,-2.02424,.122393)
    low = (-23.175780,1.5035261,.40871403,.17849311,-.077291388,.10031326)
    hot = 10**sum(q*a**i for i,q in enumerate(high))
    dilute = nH*10**sum(q*b**i for i,q in enumerate(low))
    return 1/(1/hot+1/dilute)


def lipovka(T, nH):
    if not (100 <= T <= 2e4 and 1 <= nH <= 1e8):
        return None
    x, y = math.log10(T), math.log10(nH)
    return 10**math.fsum(c*x**i*y**j for i,row in enumerate(D) for j,c in enumerate(row))


def ladder(path):
    raw = path.read_bytes()
    if hashlib.sha256(raw).hexdigest() != CDMS_HASH:
        raise ValueError("Expected CDMS 003501 v3")
    lines = []
    lower = 0.
    for j,row in enumerate(raw.decode("ascii").splitlines(),1):
        mhz = float(row[:13])
        intensity = 10**float(row[21:29])
        g = int(row[41:44])
        if g != 2*j+1 or int(row[55:57]) != j or int(row[67:69]) != j-1:
            raise ValueError("Unexpected rotational ladder")
        gap = H * (mhz*1e6) / K
        # Invert the absorption intensity, including stimulated emission.
        # nm^2 MHz -> cm^2 Hz by 1e-8. Use c in cm/s.
        population = math.exp(-lower/300) * -math.expm1(-gap/300)
        A = 8*math.pi*(mhz*1e6/C_LIGHT)**2 * intensity*1e-8 * Q300/(g*population)
        lower += gap
        lines.append((lower,g,gap,A))
    return lines


def lte(lines, T, bath):
    """Net optically thin rotational loss per HD molecule in a blackbody."""
    if not (0 < T < math.inf and 0 <= bath < math.inf):
        raise ValueError("Invalid kinetic or radiation temperature")
    weights = [g*math.exp(-upper/T) for upper,g,_,_ in lines]
    Z = 1 + math.fsum(weights)
    powers = []
    for weight, (upper,g,gap,A) in zip(weights,lines,strict=True):
        # Sum downward and upward processes with the same photon occupation.
        # Evaluating populations separately also works for very cold gas.
        photon = 0. if not bath else math.exp(-gap/bath)/-math.expm1(-gap/bath)
        net = weight if not bath else weight + photon*(weight-g*math.exp(-(upper-gap)/T))
        powers.append(K * gap * A * net/Z)
    return Z, math.fsum(powers)


def compare(run, prefix, medium, cat, last):
    lines = ladder(cat)
    pin = hashlib.sha256(prefix.read_bytes()).hexdigest()
    bc = tomllib.loads((run/"boundary.toml").read_text())
    bath = bc["T_rad_outer"]
    if not bc["rad_outer"]=="cmb" or bath <= 0:
        raise ValueError("Expected a prescribed CMB bath")
    gas = (r for r in records(medium/"energy.csv") if r["zone"]=="1")
    ir = (r for r in records(medium/"medium.csv") if r["shell"]=="1")
    audit = balance(run,prefix,medium/"medium.csv",last)
    for r, m, b in zip(gas,ir,audit,strict=True):
        step = b["step"]
        _,clock,s = read(run/"ck"/f"ck_{step:09d}.h5",precise=True)
        T, rho = s["T"][0],s["rho"][0]
        if (int(r["step"])!=step or int(m["step"])!=step or
                clock!=(float(r["time_s"]),b["time_lo_s"]) or
                (T,rho)!=(float(r["T_K"]),float(r["rho"]))):
            raise ValueError("Mismatched central history")
        p, d = s["Y_nuc_1"][0],s["Y_nuc_2"][0]
        n = rho * (p+2*d) / M_H
        nHD = n * (d/p) * b["hd1"]
        nH = n*(1-s["x_chem_1"][0]-s["x_chem_2"][0])-nHD
        if not min(nHD,nH)>0:
            raise ValueError("Expected molecular deuterium and neutral hydrogen")
        spontaneous = C_LIGHT*float(m["hd_emit"])/nHD
        net = b["hd_source"]/nHD
        fit = lipovka(T,nH)
        _,vacuum = lte(lines,T,0.)
        _,background = lte(lines,T,bath)
        hd = b["hd_source"]/rho
        yield dict(prefix_sha256=pin,step=step,time_s=clock[0],time_lo_s=clock[1],
                   dt_s=float(m["dt_s"]),T_K=T,nH_cm3=nH,nHD_cm3=nHD,
                   HD_erg_g_s=hd,H2_erg_g_s=-float(r["line"]),
                   other_exchange_loss_erg_g_s=-float(r["exchange"])-hd,
                   compression_erg_g_s=float(r["work"]),gas_total_erg_g_s=float(r["total"]),
                   titan_emit=spontaneous,titan_net=net,lipovka=fit,
                   emit_over_lipovka=spontaneous/fit if fit else None,
                   cdms_lte_emit=vacuum,cdms_lte_net=background,
                   titan_attenuation=1-net/spontaneous,cdms_lte_attenuation=1-background/vacuum,
                   net_over_cdms_lte=net/background if background else None)


if __name__=="__main__":
    run, prefix, medium, cat, last = sys.argv[1:]
    rows = list(compare(Path(run),Path(prefix),Path(medium),Path(cat),int(last)))
    writer = csv.DictWriter(sys.stdout,fieldnames=rows[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
