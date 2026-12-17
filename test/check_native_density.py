"""Compare the central sphere of Run 80 with the same volume in Run 84.

The radial grid stays fixed within a run. Interpolate diagnostic scalars
only, between consecutive saved clocks bracketing a first density crossing.
"""
import csv
from functools import lru_cache
import math
from pathlib import Path
import sys

from check_native_cloud_lw import read, require
from compare_cloud_states import read as checkpoint, shell_volume


def sphere(directory, record, n):
    step = int(record["step"])
    cfg,clock,s = checkpoint(directory/f"ck/ck_{step:09d}.h5",precise=True)
    require(clock==(float(record["time_s"]),float(record["time_lo_s"])) and
            (s["rho"][0],s["T"][0],s["x_chem_2"][0])==
            tuple(float(record[key]) for key in ("rho_c","T_c","xH2_c")), "History mismatch")
    r = s["r"]
    require(len(r)==71+n and r[0]==0, "Wrong central mesh")
    # The Newton mass constraint can leave a nonzero origin residual.
    # Record it and check that it cannot change the first shell mass.
    origin,first = s["m"][:2]
    require(0 < first < math.inf and first-origin==first, "Origin changes first shell mass")
    weights = [s["rho"][k]*shell_volume(r[k],r[k+1]) for k in range(n)]
    total = math.fsum(weights)
    def mean(field):
        return math.fsum(m*v for m,v in zip(weights,s[field][:n],strict=True))/total
    return dict(step=step,clock=clock,r=r[n],configuration=cfg,origin=origin,
                rho=total/shell_volume(0,r[n]),T=mean("T"),x=mean("x_chem_2"),
                u=s["u"][n],rho_c=s["rho"][0],T_c=s["T"][0],
                jeans=float(record["jeans1_over_dr"]),contrast=float(record["rho1_over_rho2"]))


def compare(coarse, fine, old_table, new_table):
    if (coarse/"boundary.toml").read_bytes()!=(fine/"boundary.toml").read_bytes():
        raise ValueError("Boundary or halo changed")
    @lru_cache(None)
    def load(n,i):
        return sphere(dirs[n],tables[n][i],n)

    dirs = {1:coarse,16:fine}
    tables = {1:read(old_table),16:read(new_table)}
    # The shell mean in the coarse calculation is also the density
    # averaged over the entire shared sphere.
    for n,table in tables.items():
        require([int(r["step"]) for r in table]==list(range(1,len(table)+1)), "History gap")
    def cross(n,target,key):
        i = next(i for i,r in enumerate(tables[n]) if float(r["rho_c"])>=target)
        # Find the surrounding samples on the same rising branch.
        while load(n,i)[key]<target:
            i+=1
        while load(n,i-1)[key]>=target:
            i-=1
        a,b = load(n,i-1),load(n,i)
        require(a[key]<target<=b[key] and a["clock"]<b["clock"] and
                a["r"]==b["r"] and a["configuration"]==b["configuration"],"Invalid bracket")
        f = math.log(target/a[key])/math.log(b[key]/a[key])
        return a,b,f

    def diff(b,a):
        return math.fsum((*b["clock"],-a["clock"][0],-a["clock"][1]))
    targets = [(k,10.**e) for k in ("rho_c","rho") for e in range(-15,-7)]
    # Also compare the final failed-grid density. This last match is
    # strictly local because the failed shell holds far more gas.
    require(int(tables[1][-1]["step"])==190, "Wrong end of coarse run")
    targets.extend([("rho_c",1e-7), ("rho_c",float(tables[1][-1]["rho_c"]))])
    for key,target in targets:
        a,b,u = cross(1,target,key)
        c,d,v = cross(16,target,key)
        require(a["r"]==c["r"] and a["configuration"]==c["configuration"],
                "Different apertures or models")
        deltas = dict(delay_lo_s=diff(c,b),delay_hi_s=diff(d,b if u==1 else a),
                      delay_s=math.fsum([diff(c,a),v*diff(d,c),-u*diff(b,a)]))
        row = dict(match=key,target=target,radius_cm=a["r"],**deltas)
        for prefix,x,y,f in (("coarse",a,b,u),("fine",c,d,v)):
            row[prefix+"_step"]=y["step"]
            row[prefix+"_weight"]=f
            row[prefix+"_max_origin_g"]=max(abs(x["origin"]),abs(y["origin"]))
            for field in ("rho","rho_c"):
                row[prefix+"_"+field]=x[field]*(y[field]/x[field])**f
            for field in ("T","x","u","T_c","jeans","contrast"):
                row[prefix+"_"+field]=y[field] if f==1 else x[field]+f*(y[field]-x[field])
        yield row


if __name__=="__main__":
    rows=list(compare(*map(Path,sys.argv[1:])))
    out=csv.DictWriter(sys.stdout,fieldnames=rows[0],lineterminator="\n")
    out.writeheader()
    out.writerows(rows)
