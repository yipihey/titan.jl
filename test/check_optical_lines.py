"""Replay the atomic terms and measure the local H-alpha Doppler depth."""
from fractions import Fraction
from math import erf, fsum, pi, sqrt
from pathlib import Path
import sys

from check_cr_transition import oracle
from check_hot_background import C
from cloud_centre import L_SUN
from cloud_chemistry import M_H
from cloud_enthalpy import K_BOLTZ
from cloud_ledger_balance import consistent, rows
from cloud_spectrum import check, checkpoint
from compare_cloud_states import read, shell_volume
from compare_projection_window import save
from verification_csv import records

EV_ERG=1.602176634e-12
H_PLANCK=6.62607015e-27


def doppler_depth(line,dr,speed):
    """Thermal profile at line centre, with stimulated emission subtracted.

    Titan's AtomTables uses the Einstein relation for the oscillator
    strength and a Gaussian Doppler profile. For these excited lower
    levels the recorded prefactor is photon energy times A_ul.
    """
    check(dr>0 and speed>0 and line["l"]>1,"Expected a nonresonant interior component")
    energy=line["ev"]*EV_ERG
    wavelength=C*H_PLANCK/energy
    a=line["pref"]/energy
    population=line["nl"]*line["g_ratio"]*line["w"]-line["nu"]
    return dr*a*wavelength**3*population/(8*pi**1.5*speed)


def doppler_factor(shear):
    """Shell average at the midpoint velocity for a linear velocity gradient."""
    x=abs(shear)/2
    return sqrt(pi)*erf(x)/(2*x) if x else 1.


def lines(data,m,dr,speed):
    energy=Fraction(m["energy"])+Fraction(m["tail"])
    parts=[0.,0.,0.]
    rounded=[0.,0.,0.]
    alpha=[]
    balmer=[]
    depth=[]
    centres=set()
    for r in data:
        check(r["band"]==2 and r["theta"]==1 and r["atom"] in (1,2,3),"Invalid transition")
        i=int(r["atom"])-1
        check(float(oracle(r,energy))==r["full"],"Changed compensated product")
        parts[i]+=r["full"]
        rounded[i]+=r["rounded"]
        if i==0 and r["photons"]==1 and r["lower_n"]==2:
            balmer.append(r["full"])
            if r["upper_n"]==3:
                alpha.append(r["full"])
                depth.append(doppler_depth(r,dr,speed))
                centres.add(r["ev"])
    check(len(alpha)==3 and len(centres)==1 and sum(parts)==m["direct"] and sum(rounded)==m["high"],
          "Incomplete atomic reconstruction")
    scale=m["volume"]/L_SUN
    return dict(H=parts[0]*scale,HeI=parts[1]*scale,HeII=parts[2]*scale,
                balmer=fsum(balmer)*scale,alpha=fsum(alpha)*scale,alpha_tau=fsum(depth))


def measure(source,atoms,exchange):
    for m,r in zip(rows(atoms/"summary.csv"),records(exchange),strict=True):
        i,k=int(r["step"]),int(r["shell"])
        check((i,k,float(r["line"]))==(m["step"],m["k"],m["lines"]),"Wrong sample")
        _,_,s=read(checkpoint(source,i))
        dr=s["r"][k]-s["r"][k-1]
        volume=shell_volume(s["r"][k-1],s["r"][k])
        consistent(volume,m["volume"],volume,8)
        check((s["T"][k-1],s["E_2"][k-1],s["radiation_lo"][6*(k-1)+1])==
              (m["temperature"],m["energy"],m["tail"]),"Wrong matter or radiation state")
        speed=sqrt(2*K_BOLTZ*m["temperature"]/M_H)
        terms=lines(rows(atoms/f"{i}.csv"),m,dr,speed)
        shear=abs(s["u"][k]-s["u"][k-1])/speed
        yield dict(step=i,shell=k,**terms,thermal_cm_s=speed,
                   shear=shear,midpoint_tau=terms["alpha_tau"]*doppler_factor(shear),
                   difference=m["lines"]-m["direct"]*m["volume"]/L_SUN)


if __name__=="__main__":
    save(Path(sys.argv[4]),measure(*map(Path,sys.argv[1:4])))
