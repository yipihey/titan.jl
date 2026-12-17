"""Evaluate gas and force diagnostics at both sides of central nH crossings."""
import csv
import math
from pathlib import Path
from shutil import copyfile
import struct
import sys
import tomllib

from check_density_clock import YEAR, refinement
from check_native_cloud_lw import require
from cloud_chemistry import M_H
from cloud_density import audit_gravity
from cloud_heat import powers
from cloud_prefix import INPUTS,clock,valid_advance
from cloud_slice import select_frames
from compare_cloud_forces import snapshot,through_radius
from compare_cloud_states import check_control


def save(control,trial,last,dest,*,first=6):
    """Check the full prefixes first, retaining only the bracketing records."""
    require(6<=first<=last,"Invalid density range")
    rows=[r for r in refinement(control,trial,last) if r["power"]>=first]
    dest.mkdir()
    with (dest/"phase.csv").open("x") as f:
        writer=csv.DictWriter(f,fieldnames=rows[0],lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    for tag,src in (("control",control),("trial",trial)):
        root=dest/tag
        (root/"ck").mkdir(parents=True)
        for name in INPUTS:
            copyfile(src/name,root/name)
        steps=sorted({r[tag+"_step"]-i for r in rows for i in (1,0)})
        stamps={}
        for n in [0,*steps]:
            path=Path(f"ck/ck_{n:09d}.h5")
            copyfile(src/path,root/path)
            k,t,_,lo=clock(root/path,precise=True)
            require(k==n,"Wrong frame")
            stamps[n]=(t,lo)
        select_frames(src/"export",root/"export",steps,stamps)


def edge(snap):
    """Outermost face before the first drop below half the central density."""
    rho=snap.state["rho"]
    return next(i for i,v in enumerate(rho) if v<rho[0]/2)


def report(source):
    a,b=source/"control",source/"trial"
    require((a/"boundary.toml").read_bytes()==(b/"boundary.toml").read_bytes(),"Changed boundary")
    halo=tomllib.loads((a/"boundary.toml").read_text())["ext_halo"]
    with (source/"phase.csv").open() as f:
        phases=list(csv.DictReader(f))
    for phase in phases:
        target=10**int(phase["power"])
        samples=[]
        for tag in ("control","trial"):
            root=source/tag
            stop=int(phase[tag+"_step"])
            for n,side in ((stop-1,"before"),(stop,"after")):
                s=snapshot(root,n)
                x=s.state
                k,t,dt,lo=clock(root/f"ck/ck_{n:09d}.h5",precise=True)
                require(n==k and (s.time,s.time_lo)==(t,lo) and
                        math.fsum((t,lo))/YEAR==float(phase[tag+"_"+side+"_yr"]),"Wrong clock")
                if n==stop:
                    require(valid_advance(prior,(t,lo),dt),"Broken step")
                prior=t,lo
                density=x["rho"][0]*s.config["microphysics"]["x_primordial"]/M_H
                require(x["r"][0]==0 and 0<density<math.inf and
                        (density<target)==(side=="before"),"Invalid centre or density bracket")
                require(all(struct.pack("<f",v)==struct.pack("<f",w)
                            for v,w in zip(s.frame["xHD"],x["x_chem_6"],strict=True)),
                        "HD profile differs from checkpoint")
                if samples:
                    anchor=samples[0][0]
                    require(s.initial==anchor.initial,"Changed initial state")
                    if tag=="trial":
                        check_control(anchor.config,s.config)
                    else:
                        require(anchor.config==s.config,"Changed configuration")
                samples.append((s,dict(power=phase["power"],run=tag,side=side,step=n,
                    nH=density,centre_T=x["T"][0],centre_H2=x["x_chem_2"][0],
                    centre_HD=x["x_chem_6"][0],half_edge=edge(s))))
        # One fixed sphere for the entire bracket. Avoid comparing an extra
        # shell on one grid when the profile passes the diagnostic threshold.
        shell=min(r["half_edge"] for s,r in samples)
        for s,r in samples:
            force=through_radius(s,shell)
            heat=powers(s.frame,s.state,shell)
            g=audit_gravity(s,halo)
            require(g["gravity_mismatch_count"]==0,"Inconsistent gravity")
            yield dict(**r,shell=shell,r_cm=s.state["r"][shell],**g,**force,
                       h2_loss_erg_s=heat["h2_loss_erg_s"],net_conv_erg_s=heat["net_conv_erg_s"])


if __name__=="__main__":
    if sys.argv[1]=="--save":
        _,_,control,trial,last,dest,*start=sys.argv
        first, = start or ["6"]
        save(Path(control),Path(trial),int(last),Path(dest),first=int(first))
    else:
        _,dest=sys.argv
    rows=list(report(Path(dest)))
    writer=csv.DictWriter(sys.stdout,fieldnames=rows[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
