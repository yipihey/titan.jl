"""Offline HD consistency check at pinned cloud checkpoints, independent of Titan's fits.

Usage: cloud_hd_opacity.py RUN PREFIX c003501.cat frigus.whl LAST [--explorer]
All reported opacities are for individual lines with HD thermal broadening.
The optional explorer replay includes the prefix digest and accepted steps only.
"""
import argparse
import csv
import hashlib
import math
from pathlib import Path
import sys
import tomllib

from cloud_chemistry import M_H
from cloud_hd_levels import downward, limits, populations, solve, tables, transitions
from cloud_hd_spectrum import C_LIGHT, H, K, ladder, titan_emission
from cloud_prefix import clock, pinned_provenance, valid_advance
from compare_cloud_states import read, shell_volume

M_D = 3.3444944e-24  # g, Titan.Constants


def contraction_time(rates):
    """Conservative e-fold time for two arbitrary populations at fixed rates.

    Uniformize with twice the largest exit rate, so P is at least half
    holding even for a two-level atom. The maximum row total variation
    distance of P^m bounds contraction after m events. With N Poisson(4m),
    Pr(N<m) <= exp(m-1 + 4m*(exp(-1)-1)) <= 0.080. Thus reaching 1/4
    by m events guarantees contraction below 1/e at t=4m/rate.
    """
    if not rates or any(len(row)!=len(rates) or row[i]!=0 or
                        any(not 0<=x<math.inf for x in row) for i,row in enumerate(rates)):
        raise ValueError("Expected finite nonnegative off-diagonal rates")
    exits = [math.fsum(row) for row in rates]
    rate = 2*max(exits)
    if not 0 < rate < math.inf:
        raise ValueError("Expected a positive finite relaxation rate")
    P = [[x/rate if i!=j else 1-exits[i]/rate for j,x in enumerate(row)]
         for i,row in enumerate(rates)]
    m = 1
    while True:
        # Early exit as soon as one pair is too far apart.
        if all(sum(abs(a-b) for a,b in zip(row,other)) <= .5
               for i,row in enumerate(P) for other in P[:i]):
            return 4*m/rate
        cols = list(zip(*P))
        square = [[math.fsum(map(float.__mul__,row,col)) for col in cols] for row in P]
        # Keep the stochastic normalization under repeated squaring.
        new = []
        for row in square:
            total = math.fsum(row)
            new.append([x/total for x in row])
        if new==P:
            raise ValueError("No contraction at machine precision")
        P = new
        m *= 2


def opacity(line,j,p,T,nHD):
    """Signed peak opacity per cm, stimulated emission included. j is upper J."""
    _,g,gap,A = line
    wavelength = C_LIGHT*H/(K*gap)
    b = math.sqrt(2*K*T/(M_H+M_D))
    return A*wavelength**3*nHD*(g/(2*j-1)*p[j-1]-p[j])/(8*math.pi**1.5*b)


def envelope(radii,alpha):
    """Bound |tau| at any frequency and impact parameter in a spherical grid.

    Replace each absolute line-centre opacity by the largest from that
    radius outwards. The resulting nonincreasing profile has its largest
    column along the central diameter. Bulk velocity shifts only reduce
    the local opacity relative to its peak.
    """
    if len(radii)!=len(alpha)+1 or radii[0]!=0:
        raise ValueError("Expected shells from zero radius")
    peak = 0.
    terms = []
    for i in reversed(range(len(alpha))):
        if not radii[i]<radii[i+1] or not math.isfinite(alpha[i]):
            raise ValueError("Invalid shell")
        peak = max(peak,abs(alpha[i]))
        terms.append(peak*(radii[i+1]-radii[i]))
    return 2*math.fsum(terms)


def gas(s,k):
    p,d = s["Y_nuc_1"][k],s["Y_nuc_2"][k]
    if not (p>0 and d>=0 and s["rho"][k]>0):
        raise ValueError("Expected primordial abundances and positive density")
    n = s["rho"][k]*(p+2*d)/M_H
    nHD = n*(d/p)*s["x_chem_6"][k]
    nH = n*(1-s["x_chem_1"][k]-s["x_chem_2"][k])-nHD
    if not (0 < nH < math.inf and 0 <= nHD < math.inf):
        raise ValueError("Invalid collider density")
    return s["T"][k],nH,nHD


def group_balance(T,E,edge):
    """Net fraction for the infrared group. Integrate the Planck tail by
    expanding 1/(exp(x)-1) in exp(-x). Use only the high-edge regime.
    """
    x = edge*1.602176634e-12/(K*T)
    if not (1 <= x < math.inf and 0 <= E < math.inf):
        raise ValueError("Expected a physical IR energy and edge above kT")
    tail = 0.
    i = 1
    while True:
        y = i*x
        term = math.exp(-y)*(6+6*y+3*y*y+y**3)/i**4
        if tail+term==tail:
            break
        tail += term
        i += 1
    fraction = 1-15*tail/math.pi**4
    return 1-E/(4*5.670374419e-5/C_LIGHT*T**4*fraction)


def measure(s,lines,data,bath,edge):
    radii = s["r"]
    alphas = [[] for _ in lines]
    times = []
    powers = {key:[] for key in ("thin","vacuum","bridge","fit_emit","fit")}
    for k,T in enumerate(s["T"]):
        _,nH,nHD = gas(s,k)
        coeff = downward(data,T)
        rates,_,rad = transitions(lines,coeff,T,nH,bath)
        p = populations(rates)
        times.append(contraction_time(rates))
        thin = math.fsum(K*gap*(p[j]*down-p[i]*up) for i,j,gap,up,down in rad)
        _,vacuum,_ = solve(lines,coeff,T,nH,0.)
        _,_,bridge = limits(lines,coeff,T,nH)
        fit_emit = titan_emission(T,nH)
        fit = fit_emit*group_balance(T,s["E_1"][k],edge)
        losses = dict(thin=thin,vacuum=vacuum,bridge=bridge,fit_emit=fit_emit,fit=fit)
        count = nHD*shell_volume(radii[k],radii[k+1])
        for key,loss in losses.items():
            powers[key].append(loss*count)
        if k==0:
            central = {f"centre_{key}_erg_g_s":loss*nHD/s["rho"][0] for key,loss in losses.items()}
        for j,line in enumerate(lines,1):
            alphas[j-1].append(opacity(line,j,p,T,nHD))
    bounds = [envelope(radii,a) for a in alphas]
    return dict(centre_K=s["T"][0],centre_rho=s["rho"][0],centre_HD_cm3=gas(s,0)[2],
                centre_relax_s=times[0],max_relax_s=max(times),slow_shell=times.index(max(times))+1,
                **central,**{f"{key}_erg_s":math.fsum(v) for key,v in powers.items()},
                tau_bound=max(bounds),upper_J=bounds.index(max(bounds))+1,
                **{f"tau_{j}_bound":v for j,v in enumerate(bounds,1)})


def evaluator(root,cat,wheel):
    """Load the line data and radiation boundary once for a fixed cloud."""
    lines = ladder(cat)[:9]
    data,_ = tables(wheel)
    bc = tomllib.loads((root/"boundary.toml").read_text())
    setup = tomllib.loads((root/"config.toml").read_text())
    if not setup["microphysics"]["include_deuterium"]:
        raise ValueError("Expected HD chemistry")
    edge = setup["radiation"]["edges_ev"][0]
    if bc["rad_outer"]!="cmb" or bc["T_rad_outer"]<=0:
        raise ValueError("Expected a prescribed CMB bath")
    return lambda s: measure(s,lines,data,bc["T_rad_outer"],edge)


def history(root,pin,cat,wheel,last):
    if last<1:
        raise ValueError("Need at least one accepted step")
    steps = range(last+1)
    pinned_provenance(root,pin,steps)
    evaluate = evaluator(root,cat,wheel)
    previous = grid = config = None
    for step in steps:
        f = root/"ck"/f"ck_{step:09d}.h5"
        index,t,dt,lo = clock(f,precise=True)
        cfg,epoch,s = read(f,precise=True)
        if not step:
            grid,config = s["r"],cfg
        if (step!=index or epoch!=(t,lo) or cfg!=config or grid!=s["r"] or
                (step==0 and epoch!=(0.,0.)) or (step and not valid_advance(previous,epoch,dt))):
            raise ValueError("Different clock, controls or geometry")
        previous = epoch
        yield dict(step=step,time_s=t,time_lo_s=lo,dt_s=dt if step else None,
                   **evaluate(s))
    pinned_provenance(root,pin,steps)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("run","pin","catalog","wheel"):
        parser.add_argument(name,type=Path)
    parser.add_argument("last",type=int)
    parser.add_argument("--explorer",action="store_true")
    args = parser.parse_args()
    pin = hashlib.sha256(args.pin.read_bytes()).hexdigest()
    rows = list(history(args.run,args.pin,args.catalog,args.wheel,args.last))
    if pin!=hashlib.sha256(args.pin.read_bytes()).hexdigest():
        raise ValueError("Changed checkpoint manifest")
    if args.explorer:
        rows = [dict(prefix_sha256=pin,**r) for r in rows[1:]]
    writer = csv.DictWriter(sys.stdout,fieldnames=rows[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
