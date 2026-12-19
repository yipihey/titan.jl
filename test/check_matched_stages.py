"""Reintegrate accepted two-sided IR stages from total intensities and fixed sources."""
from decimal import Decimal, localcontext
from itertools import islice
from math import exp, fsum, isfinite, pi
from pathlib import Path
import sys

from check_continuum_refinement import replay
from check_hot_background import A_RAD, C
from check_interface_factor import factor_builds
from check_precision_defect import checkpoint, peaks, profiles, read, records, save
from check_radiation_trace import B, C2, GAMMA
from cloud_ir_chords import chords
from cloud_ir_profile import response, weights
from cloud_ledger_balance import consistent, rows
from cloud_ray_balance import balance, history, weights as volumes
from cloud_spectrum import check


def directional(path,n,bath):
    high,back,lo,tail = history(path,n)
    return [float(bath+a+b) for a,b in zip(high+back,lo+tail,strict=True)]


def stage_inputs(old,tr,last):
    """TR history is an endpoint, whereas its formal sweep solves the mean."""
    mean = [(x+y)/2 for x,y in zip(old,tr,strict=True)]
    prior = [y+B*(y-x) for x,y in zip(old,tr,strict=True)]
    check(len(last)==len(old),"Missing endpoint beams")
    return ((old,mean),(prior,last))


def integrate(r,bath,medium,h,old,stored,*,incident=None):
    """Follow each ray through the centre or turning point, including both jumps.

    No transfer matrix or solver intensity differences enter the solution.
    The energy ledger uses the two directional means and the net surface
    powers on the *same* side of each interface.
    """
    n = len(medium)
    size = n*(n+1)//2
    check(h>0 and r[0]==0 and len(r)==n+1 and len(old)==len(stored)==2*size,
          "Wrong stage layout")
    for j,m in enumerate(medium,1):
        check(m["k"]==j and m["r"]==r[j] and 0<=m["tie"]<=1,"Unpaired shell")
        check((m["tie"]<1 and j<n) or m["jump"]==0,"Jump on an angular boundary")
    power,scale,volume = ([[] for _ in range(n)] for _ in range(3))
    errors = []
    low_in,low_out = bath,float("inf")
    for i in range(n):
        (area,lengths), = chords(r,i,0)
        turn = i*n-i*(i-1)//2
        incoming = [None]*n
        I = bath
        for d,shells in enumerate((range(n-1,i-1,-1),range(i,n))):
            for k in shells:
                m,L = medium[k],lengths[k-i]
                index = d*size+turn+k-i
                if d==0:
                    I -= m["jump"]
                    incoming[k] = I
                elif k>i:
                    I += medium[k-1]["jump"]
                    if incident is not None:
                        incident(i+1,k+1,I)
                low_in = min(low_in,I)
                chi = m["chi"]
                q = m["emit"]+chi*bath
                source,_ = response(L,chi,q,1/h,old[index],None,"shape")
                depth = (chi+1/h)*L
                mean = I*weights(depth)[0]+source.mean
                I = I*exp(-depth)+source.exit
                low_out = min(low_out,I)
                check(min(I,mean,stored[index])>0,"Nonpositive outgoing ray or mean")
                local = max(bath,stored[index])
                # Allow for two sweeps and both history extrapolations
                # even on central rays crossing every shell.
                consistent(mean,stored[index],local,4*n)
                errors.append(abs(mean-stored[index])/local)
                volume[k].append((area*L,mean,old[index]))
                if d:
                    power[k].append(area*(I-incoming[k]))
                    scale[k].append(area*(I+incoming[k]))
    check(low_in>0 and all(map(isfinite,errors)),"Invalid incident ray or mean")
    inner = peak_face = peak_energy = peak_target = 0.
    for k,m in enumerate(medium):
        net = fsum(power[k])
        gross = fsum(scale[k])
        # Two half paths per traversed shell and a sum over annuli.
        # Compare powers on the gross local scale, including the CMB.
        projected = pi*r[k+1]**2*m["jump"]
        consistent(m["matched"],m["predicted"]+projected,
                   abs(m["predicted"])+abs(projected),4*n)
        for key in ("matched","direct"):
            consistent(net,m[key],gross,4*n)
            peak_face = max(peak_face,abs(net-m[key])/gross)
        peak_target = max(peak_target,abs(net-m["target"])/gross)
        terms = [net,-inner]
        for v,new,prior in volume[k]:
            terms.extend([v*new/h,-v*prior/h,v*m["chi"]*new,-v*(m["emit"]+m["chi"]*bath)])
        norm = fsum(map(abs,terms))
        check(norm>0,"Missing energy scale")
        peak_energy = max(peak_energy,abs(fsum(terms))/norm)
        inner = net
    return dict(min_in_B=low_in/bath,min_out_B=low_out/bath,mean_error=max(errors),
                power_error=peak_face,target_error=peak_target,energy_error=peak_energy)


def stages(root,folder,observer,finish,*,observe=None,counts=(1,2,4),native_window=False,zone=32):
    bath = Decimal(A_RAD*54.5**4)
    initial = checkpoint(root,finish-1)
    _,_,s = read(initial,precise=True)
    r = s["r"]
    n = len(r)-1
    grid = volumes(r)
    seed = directional(initial,n,bath)
    medium = rows(observer/"medium.csv")
    beams = rows(observer/"beams.csv")
    outer = rows(observer/"surface.csv")
    for parts in counts:
        path = folder/(f"bins-{parts}" if native_window else str(parts))
        steps = path/("steps.csv" if native_window else "sequence.csv")
        prefix = "step" if native_window else "trial"
        old = seed
        before = s["F_1"]
        for seq,item in enumerate(records(steps),1):
            step = finish-1+seq
            dt = float(item["dt_s"])
            check(int(item["step"])==step,"Mismatched substep")
            tr,end = path/f"tr-only-{step}.h5",path/f"{prefix}-{step}.h5"
            tr_flux = read(tr,precise=True)[2]["F_1"]
            last_flux = read(end,precise=True)[2]["F_1"]
            mid = directional(tr,n,bath)
            last = directional(end,n,bath)
            stages = stage_inputs(old,mid,last)
            for j,(prior,stored) in enumerate(stages):
                theta = (0.5,1.)[j]
                record,surface = next(beams),next(outer)
                cells = list(islice(medium,n))
                check(len(cells)==n and all((m["parts"],m["seq"],m["theta"])==(parts,seq,theta)
                         for m in [record,surface,*cells]),"Mismatched beam measurements")
                h = C*theta*((GAMMA,C2)[j]*dt)
                check(record["h"]==h and surface["bath"]==float(bath),"Wrong time or bath")
                check(record["active"]==sum(m["tie"]<1 for m in cells),"Changed matching region")
                for k,m in enumerate(cells,1):
                    flux = last_flux[k] if j else (before[k]+tr_flux[k])/2
                    check(m["comoving"]==flux,"Wrong comoving flux")
                hook = None if observe is None else observe(surface,cells)
                metrics = integrate(r,float(bath),cells,h,prior,stored,incident=hook)
                f = end if j else tr
                data = read(f,precise=True)[2]
                angular = balance(bath,grid,history(f,n),data["E_1"],data["ir_lo"],zone)
                yield dict(parts=parts,step=step,theta=theta,**metrics,**angular,
                           active=int(record["active"]),iterations=int(record["iterations"]),
                           **{f"jump{k}":cells[k-2]["jump"] for k in (zone,zone+1)})
            old,before = last,last_flux
    check(all(next(stream,None) is None for stream in (medium,beams,outer)),"Extra measurements")


def compare(root,control,trial,observer,out,finish):
    out.mkdir()
    a,fa = replay(root,control,out/"control",finish,require_original=True)
    b,fb = replay(root,trial,out/"joint",finish,require_original=False)
    cfg,_,state = read(checkpoint(root,finish-1),precise=True)
    builds = factor_builds(trial,len(state["T"]))
    check({row["theta"] for row in builds}=={.5,1.},"A stage used no joint factors")
    save(out/"fields.csv",(dict(parts=p,**v) for p in (1,2,4)
                          for v in profiles(a[str(p)],b[str(p)])))
    save(out/"differences.csv",(dict(parts=p,**v) for p in (1,2,4)
         for v in peaks(cfg,state,{"control":fa[p],"joint":fb[p]},("control","joint"),interior=False)))
    with localcontext() as ctx:
        ctx.prec = 90
        save(out/"transport.csv",stages(root,trial,observer,finish))


if __name__=="__main__":
    if not __debug__ or len(sys.argv)!=7:
        raise SystemExit("Expected SOURCE CONTROL JOINT BEAMS NEW_OUT FINISH")
    compare(*map(Path,sys.argv[1:6]),int(sys.argv[6]))
