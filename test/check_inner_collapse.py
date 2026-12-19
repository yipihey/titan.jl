"""Compare nested Eulerian ABN02 runs at shared ages through the molecular transition."""
import argparse
from fractions import Fraction
from math import fsum, isfinite
from pathlib import Path
from shutil import copyfile
import tomllib

from check_inner_start import verify_inputs
from check_supported_grid import nested_faces
from cloud_chemistry import D0_H2, M_H
from cloud_common_time import bracket, clock, history, required, time, work
from cloud_prefix import INPUTS, collect, file_digest, history as committed_rows, pinned_provenance
from cloud_slice import select_frames
from cloud_spectrum import check, checkpoint, density_crossing
from compare_cloud_forces import snapshot
from compare_cloud_states import read, shell_volume
from compare_line_profiles import combine, endpoint
from compare_projection_window import records, save


def capture(run,folder,stop):
    folder.mkdir()
    (folder/"pin").mkdir()
    (folder/"ck").mkdir()
    for name,raw in collect(run,stop).items():
        (folder/"pin"/name).write_bytes(raw)
    for name in INPUTS:
        copyfile(run/name,folder/name)
    copyfile(folder/"pin/diagnostics.csv",folder/"diagnostics.csv")


def select(run,root,states,steps):
    steps=sorted(steps)
    for k in steps:
        copyfile(checkpoint(run,k),checkpoint(root,k))
    select_frames(run/"export",root/"export",steps,{k:clock(states[k]) for k in steps})


def milestones(root,run,states,levels,cfg):
    """Confirm both sides with checkpoint densities and pin the actual milestone files."""
    path=root/"milestones.csv"
    indices=[density_crossing(states,cfg,n) for n in levels]
    if run is not None:
        save(path,(dict(power=n,step=k,sha256=file_digest(run/f"milestones/primordial_nH_1e{n}.h5"))
                   for n,k in zip(levels,indices,strict=True)))
    X=cfg["microphysics"]["x_primordial"]
    for n,k,mark in zip(levels,indices,records(path),strict=True):
        check(mark==dict(power=str(n),step=str(k),sha256=file_digest(checkpoint(root,k))),
              "Milestone differs from checkpoint")
        for j in (k-1,k):
            _,t,s=read(checkpoint(root,j),precise=True)
            check(t==clock(states[j]) and (s["rho"][0]*X/M_H>=10**n)==(j==k),
                  "Full density does not bracket milestone")


def evaluate(root,states,step,faces,*,deuterium=False):
    snap=snapshot(root,step)
    check((snap.time,snap.time_lo)==clock(states[step]),"Clock mismatch")
    shells=list(endpoint(root,step,snap,integrals=True))
    if deuterium:
        x=snap.state
        for i,shell in enumerate(shells):
            # Same number convention as cloud_hd_opacity.gas.
            d=shell["hydrogen"]*x["Y_nuc_2"][i]/x["Y_nuc_1"][i]
            hd=d*x["x_chem_6"][i]
            check(0<=hd<=d and d>0 and isfinite(d),"Invalid primordial deuterium")
            shell.update(deuterium=d,hd=hd)
    check(faces[0]==0 and faces[-1]==len(shells),"Incomplete grid")
    def group(lo,hi):
        cells=shells[lo:hi]
        values={k:fsum(c[k] for c in cells) for k in cells[0]}
        return dict(**values,u_cm_s=snap.state["u"][hi])
    # Also measure the entire refined region, on either mesh.
    return [group(0,faces[36])]+[group(lo,hi) for lo,hi in zip(faces,faces[1:])]


def interpolate(base,prev,before,after,nxt,w,prior,following):
    """Compare linear interpolation with two quadratic fits on unequal time grids."""
    w=float(w)
    trial={k:v+w*(after[k]-v) for k,v in before.items()}
    # In the time coordinate of the bracket [0,1], the quadratic
    # correction is the second divided difference times w(w-1).
    def fit(extra,x):
        def curve(k):
            slope=after[k]-before[k]
            return ((extra[k]-before[k])/x-slope)/(x-1)
        return {k:v+w*(w-1)*curve(k) for k,v in trial.items()}
    return base,trial,before,after,fit(prev,prior),fit(nxt,following)


def differences(values,fields):
    a,b,c,d,e,f=values
    for field in fields:
        yield dict(field=field,base=a[field],fine=b[field],change=b[field]-a[field],
                   span=abs(d[field]-c[field]),earlier_fit=e[field],later_fit=f[field])


def match(*args):
    values=[combine([r]) for r in interpolate(*args)]
    for r in values:
        # Energy scale of the reversible neutral channel already included
        # in the EOS. Never add this power to the gas energy equation.
        r["binding_erg_s"]=D0_H2*r["neutral_molecules_s"]
    return differences(values,("mass_g","T_mass_K","xH2","u_cm_s","neutral_molecules_s",
                               "net_molecules_s","line_erg_s","gas_loss_erg_s","binding_erg_s"))


def capture_limits(runs,power):
    """Stop after both density crossings and the last fine interpolation stencil."""
    def diagnostics(run):
        last=tomllib.loads((run/"latest.toml").read_text())["step"]
        return committed_rows(run/"diagnostics.csv",((i,None) for i in range(last+1)))[1]
    cfg=tomllib.loads((runs[0]/"config.toml").read_text())
    base,fine=map(diagnostics,runs)
    k=density_crossing(base,cfg,power)
    j=density_crossing(fine,cfg,power)
    lo,hi,_=bracket(fine,time(base[k]))
    check(0<lo<hi<len(fine)-1,"Need both adjacent fine steps")
    return k,max(j,hi+1)


def at_density(first,last,t0,t1,target):
    """Interpolate in first-aperture mass on a fixed grid, then form intensive quantities."""
    x,y = first[1]["mass_g"],last[1]["mass_g"]
    check(x<target<=y and t0<t1,"Common central sphere does not bracket this density")
    weight=(target-x)/(y-x)
    def value(a,b):
        return combine([{k:v+weight*(b[k]-v) for k,v in a.items()}])
    return t0+(t1-t0)*Fraction(weight),weight,[value(a,b) for a,b in zip(first,last,strict=True)]


def compare(data,out,*,runs=None,after=None,through=12,density_match=False,graded=False):
    levels=range(7 if after is None else after+1,through+1)
    check(len(levels)>0,"Expected an increasing density interval")
    roots=[data/name for name in ("cloud101","cloud137")]
    if runs:
        stops=capture_limits(runs,through)
        data.mkdir()
        for run,root,stop in zip(runs,roots,stops,strict=True):
            capture(run,root,stop)
    labels=verify_inputs(*roots,graded=graded)
    both=[history(root/"pin") for root in roots]
    states,fine=(h[0] for h in both)
    cfg=tomllib.loads((roots[0]/"config.toml").read_text())
    indices=[density_crossing(states,cfg,n) for n in levels]
    targets=[time(states[k]) for k in indices]
    grids=[]
    for i,(root,(rows,_)) in enumerate(zip(roots,both,strict=True)):
        steps=required(rows,targets)|{0}
        for n in levels:
            k=density_crossing(rows,cfg,n)
            steps.update((k-1,k))
        if i:
            for target in targets:
                lo,hi,_=bracket(rows,target)
                check(0<lo<hi<len(rows)-1,"Need both adjacent fine steps")
                steps.update((lo-1,hi+1))
        if runs:
            select(runs[i],root,rows,steps)
        pinned_provenance(root,root/"pin/prefix.sha256",steps)
        milestones(root,runs[i] if runs else None,rows,levels,cfg)
        check((root/"diagnostics.csv").read_bytes()==(root/"pin/diagnostics.csv").read_bytes(),
              "Mismatched diagnostics")
        grids.append(snapshot(root,0).state["r"])
    faces=nested_faces(*grids,35)
    check(len(faces)==102 and faces[36]==72 and faces[-1]==137,"Changed nested grid")
    moments,ages,matched=[],[],[]
    for n,k,t in zip(levels,indices,targets,strict=True):
        lo,hi,w=bracket(fine,t)
        width=time(fine[hi])-time(fine[lo])
        offsets=[float((time(fine[i])-time(fine[lo]))/width) for i in (lo-1,hi+1)]
        j=density_crossing(fine,cfg,n)
        ages.append(dict(logn=n,step=k,time_s=clock(states[k])[0],time_lo_s=clock(states[k])[1],
            left=lo,right=hi,weight=float(w),fine_cross=j,
            fine_width_s=float(width),previous=offsets[0],following=offsets[1],
            earliest_delay_s=float(time(fine[j-1])-time(states[k])),
            latest_delay_s=float(time(fine[j])-time(states[k-1]))))
        a=evaluate(roots[0],states,k,range(102))
        group=[evaluate(roots[1],fine,i,faces) for i in (lo-1,lo,hi,hi+1)]
        if density_match:
            target=10**n*M_H*shell_volume(0.,grids[0][1])/cfg["microphysics"]["x_primordial"]
            prev=evaluate(roots[0],states,k-1,range(102))
            tc,wc,coarse=at_density(prev,a,time(states[k-1]),t,target)
            local=dict(zip((lo-1,lo,hi,hi+1),group,strict=True))
            pair=[local[i] if i in local else evaluate(roots[1],fine,i,faces) for i in (j-1,j)]
            tf,wf,refined=at_density(*pair,time(fine[j-1]),time(fine[j]),target)
            ages[-1].update(coarse_weight=wc,fine_weight=wf,delay_s=float(tf-tc))
            for i,(c,f) in enumerate(zip(coarse,refined,strict=True)):
                for field in ("mass_g","T_mass_K","xH2","u_cm_s","net_molecules_s","line_erg_s"):
                    matched.append(dict(logn=n,shell=i,r_cm=grids[0][i or 36],field=field,
                                        base=c[field],fine=f[field],change=f[field]-c[field]))
        for i,rows in enumerate(zip(a,*group,strict=True)):
            for row in match(*rows,w,*offsets):
                moments.append(dict(logn=n,shell=i,r_cm=grids[0][i or 36],**row))
    out.mkdir()
    save(out/"ages.csv",ages)
    save(out/"moments.csv",moments)
    if density_match:
        save(out/"matched.csv",matched)
    def start(rows):
        return 0 if after is None else density_crossing(rows,cfg,after)
    save(out/"work.csv",(work(str(run),"first-crossing",s,c,start(s),density_crossing(s,cfg,through))
                         for run,(s,c) in zip(labels,both,strict=True)))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--density-match",action="store_true",
                        help="Also compare at equal mean density inside the original first face")
    parser.add_argument("data",type=Path)
    parser.add_argument("out",type=Path)
    parser.add_argument("runs",type=Path,nargs="*",help="Original 101-shell and 137-shell runs for capture")
    parser.add_argument("--graded",action="store_true",help="Require the 471c4992 and c345dfc6 pair")
    parser.add_argument("--after",type=int,help="Start work at this log10 n_H crossing and report subsequent decades")
    parser.add_argument("--through",type=int,default=12,help="Last log10 n_H crossing (cm^-3)")
    args=parser.parse_args()
    if len(args.runs) not in (0,2):
        parser.error("Capture requires both original runs")
    compare(**vars(args))
