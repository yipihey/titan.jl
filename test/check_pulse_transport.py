"""Bracket epochs of the z19 cold pulse on two nested grids, without interpolation.

Run with PYTHONPATH=test:scripts on two verified cloud_slice archives from step 0.
Times in seconds, temperatures in K, radii in cm, masses in g, powers in erg/s.
"""
import argparse
from fractions import Fraction
from math import fsum, isfinite, pi
from pathlib import Path

from check_nested_pulse import history
from check_supported_grid import support_pair
from cloud_common_time import bracket
from cloud_enthalpy import measure
from cloud_face import A_RAD
from cloud_prefix import pinned_provenance
from cloud_spectrum import check
from compare_cloud_forces import snapshot
from compare_cloud_states import shell_volume
from compare_line_profiles import combine, endpoint
from compare_projection_window import save


def checkpoints(states,target):
    """Return the exact step once or both sides without interpolating."""
    check(isfinite(target) and target>0,"Invalid epoch")
    lo,hi,_=bracket(states,Fraction(target))
    return tuple(r["step"] for r in states[lo:hi+1])


def budget(s,lines,lo,hi,faces):
    """Aggregate whole shells in (lo,hi]. Turbulent exchange is separate."""
    state,f=s.state,s.frame
    r=state["r"]
    region=range(lo,hi)
    totals=combine(lines[lo:hi])
    heat=[f["cv_heat"][i]*s.mass[i] for i in region]
    conv=fsum(heat)
    left,right=faces[lo],faces[hi]
    leak=fsum([conv,-left["power_erg_s"],right["power_erg_s"]])
    error=fsum([left["error_erg_s"],right["error_erg_s"],
                *(max(abs(f["cv_heat"][i])*2**-23,2**-149)*s.mass[i] for i in region)])
    check(abs(leak)<=error,"Convective power does not balance the shell heating")
    result=dict(first=lo+1,last=hi,r_inner=r[lo],r_outer=r[hi],mass=totals["mass_g"],
                T_mass=totals["T_mass_K"],conv_left=left["power_erg_s"],conv_right=right["power_erg_s"],
                conv_heat=conv,conv_gap=leak,conv_error=error,
                turbulent=fsum(f["cv_Q"][i] for i in region),
                h2_gas_loss=totals["gas_loss_erg_s"],h2_div=totals["line_erg_s"],
                h2_absorbed=fsum(f["h2_absorbed"][i]*shell_volume(r[i],r[i+1]) for i in region))
    check(all(map(isfinite,result.values())),"Nonfinite shell budget")
    return result


def sample(root,row,bounds):
    k=row["step"]
    s=snapshot(root,k)
    check((s.time,s.time_lo)==(row["time_s"],row["time_lo_s"]),"History clock mismatch")
    rad=s.config["radiation"]
    check(rad["matched_ir"] and rad["transient_ir"] and rad["t_cmb"]==54.5 and
          rad["edges_ev"][0]==0.7551,"Unexpected IR bath")
    bath=A_RAD*rad["t_cmb"]**4
    lines=list(endpoint(root,k,s,integrals=True,pinned=True))
    lo,face,hi=bounds
    faces={}
    for j in range(lo,hi+1):
        info=measure(s,j)
        area=4*pi*s.state["r"][j]**2
        flux=s.frame["parcel_flux"][j-1]
        error=info["error_erg_s"]+area*max(abs(flux)*2**-23,2**-149)
        check(abs(area*flux-info["power_erg_s"])<=error,"Exported parcel flux differs")
        faces[j]=info
    for name,a,b in (("inner",lo,face),("outer",face,hi),
                     ("left_cell",face-1,face),("right_cell",face,face+1)):
        if hi-lo==2 and name.endswith("_cell"):
            continue
        i=face-1 if b==face else face
        x=s.state
        excess=fsum((x["E_1"][i],-bath,x["ir_lo"][i]))/bath
        check(isfinite(excess),"Invalid IR energy")
        yield dict(nz=len(s.mass),step=k,time_s=s.time,time_lo_s=s.time_lo,face=face,
                   drive=row["drive"],gas=row["fixed_gas"],region=name,
                   adjacent_K=x["T"][i],adjacent_ir_excess=excess,**budget(s,lines,a,b,faces))


def compare(coarse,fine,epochs):
    (_,_,faces),edge=support_pair(coarse,0,fine,0)
    check(edge==84 and len(faces)==102 and faces[-1]==202 and faces[67:70]==[134,136,138],
          "Unexpected fitted grid")
    for root,bounds,core in ((coarse,(67,68,69),edge),(fine,faces[67:70],faces[edge])):
        steps=sorted(int(path.stem[3:]) for path in (root/"ck").glob("ck_*.h5"))
        pinned_provenance(root,root/"pin/prefix.sha256",steps)
        rows=list(history(root,steps[-1],bounds[1],core=core))
        states=[rows[k] for k in steps if k]
        check(states,"No accepted checkpoints")
        cached={}
        for epoch in epochs:
            for k in checkpoints(states,epoch):
                if k not in cached:
                    cached[k]=list(sample(root,rows[k],bounds))
                for data in cached[k]:
                    yield dict(epoch_s=epoch,**data)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ("coarse","fine","out"):
        parser.add_argument(name,type=Path)
    parser.add_argument("epochs",type=float,nargs="+")
    args=parser.parse_args()
    save(args.out,compare(args.coarse,args.fine,args.epochs))
