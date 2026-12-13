"""Fixed-shell changes of gas energy, H ionization energy and a translational scale.

Usage: python3 -B scripts/cloud_binding.py RUN ENERGY_CSV ZONE STEP STEP ...
Use checkpoint differences, with no attempt to follow a mass element.
"""
import csv
import math
from pathlib import Path
import sys

from cloud_chemistry import M_H
from compare_cloud_states import read

CHI_H = 13.59843449 * 1.602176634e-12  # erg, Titan.Constants


def ledger(run, energy, zone, steps):
    if len(steps)<2 or not 0 < steps[0] or steps!=sorted(set(steps)):
        raise ValueError("Expected increasing positive steps")
    rows = {}
    with energy.open() as stream:
        for r in csv.DictReader(stream):
            n = int(r["step"])
            if int(r["zone"]) == zone and steps[0] <= n <= steps[-1]:
                if n in rows:
                    raise ValueError("Duplicate shell sample")
                rows[n] = {k:float(v) for k,v in r.items()}
    if sorted(rows)!=list(range(steps[0],steps[-1]+1)):
        raise ValueError("Incomplete history")

    k = zone-1
    def state(n):
        _,t,s = read(run/"ck"/f"ck_{n:09d}.h5")
        a = rows[n]
        if not (0<=k<len(s["T"]) and t==a["time_s"] and
                s["T"][k]==a["T_K"] and s["rho"][k]==a["rho"]):
            raise ValueError("Mismatched shell")
        # The same elemental convention as the local chemistry in Titan.
        nuclei = (s["Y_nuc_1"][k]+2*s["Y_nuc_2"][k])/M_H
        hp = s["x_chem_1"][k]
        return s["r"][k:k+2], nuclei, hp, 1.5*a["pressure"]/(a["rho"]*a["T_K"])

    old = state(steps[0])
    for i,j in zip(steps,steps[1:]):
        new = state(j)
        if old[0] != new[0]:
            raise ValueError("Expected fixed radii")
        a,b = rows[i],rows[j]
        dt = b["time_s"]-a["time_s"]
        def average(key):
            def term(n):
                left,right = rows[n-1],rows[n]
                width = right["time_s"]-left["time_s"]
                if width<=0:
                    raise ValueError("Non-increasing clock")
                return width*(left[key]+right[key])/2
            return math.fsum(term(n) for n in range(i+1,j+1))/dt
        # Difference the product, including any evolution in nuclei per gram.
        ion = ((new[2]-old[2])*old[1] + new[2]*(new[1]-old[1]))*CHI_H/dt
        cv = (old[3]+new[3])/2
        temp = cv*(b["T_K"]-a["T_K"])/dt
        change = (b["e"]-a["e"])/dt
        row = dict(zone=zone,start=i,end=j,duration_s=dt,T0=a["T_K"],T1=b["T_K"],
                   xHp0=old[2],xHp1=new[2],H_per_g0=old[1],H_per_g1=new[1],
                   de=change,H_ion=ion,temperature=temp,
                   remainder=change-ion-temp,conv=average("conv"),exchange=average("exchange"),
                   H2=average("line"),total=average("total"))
        if not all(map(math.isfinite,row.values())):
            raise ValueError("Nonfinite energy comparison")
        yield row
        old = new


if __name__=="__main__":
    for index,row in enumerate(ledger(Path(sys.argv[1]),Path(sys.argv[2]),int(sys.argv[3]),
                                      list(map(int,sys.argv[4:])))):
        if not index:
            writer=csv.DictWriter(sys.stdout,fieldnames=row,lineterminator="\n")
            writer.writeheader()
        writer.writerow(row)
