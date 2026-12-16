"""Rebuild face power from the original momentum equation at 50 digits."""
from decimal import Decimal as D, localcontext
from pathlib import Path
import math
import sys
from collections import defaultdict

from check_ion_approach import inputs, measure, compare, match_resume
from check_ion_radhydro import C, GROUPS, TOL, GroupMismatch, records, save, work_divergence
from check_lw_shells import K, M_H, shield, mean_shield


def interior(a,b,ml,mr,rho,oldrho,r,area,v,dt,prior,bg):
    # An independent reconstruction for the Run 69 angular settings.
    # Retain measured F for transport. Evaluate the pressure and the
    # flux used in force work *before* they are individually rounded.
    l,x,h=r
    dl,dr=rho
    tau=.5*(dl*a["chi"]*(x-l)+dr*b["chi"]*(h-x))
    if tau<1.:
        # Blended and tied faces still use the recorded fields, checked
        # separately by the first moment and angular reconstruction.
        return D(a["work"]),D(v)*D(a["opacity"])*D(a["F"])/(2*D(C))
    f=(a["f"]+b["f"])/2
    q=D(((x+h)/(x+l))**(.5*(3*f-1)/f))
    L=D(a["f"])*D(a["E"])/q
    R=q*D(b["f"])*D(b["E"])
    m=D(ml)+D(mr)
    inertia=m/((D(dl)+D(dr))*D(C)*D(dt))
    previous=m/((D(oldrho[0])+D(oldrho[1]))*D(C)*D(dt))
    drag=m*D(a["opacity"])/2
    flux_over_c=(previous*D(prior)/D(C)+D(area)*(L-R))/(inertia+drag)
    pressure=(D(mr)*L+D(ml)*R)/m
    work=D(area)*D(v)*(pressure+D(a["dipole"])-4*D(bg)/3)
    force=D(v)*D(a["opacity"])*flux_over_c/2
    return work,force


def dissociation(new,old,r,lw,dt,rate):
    """Forward loss in the implicit abundance equation at its actual endpoint."""
    column=0.
    for k in reversed(range(len(new))):
        cell=new[k]
        width=r[k+1]-r[k]
        dn=width*cell["nH2"]
        b=math.sqrt(K*cell["T"]/M_H)*1.e-5
        f=shield(column+dn,b)
        mean=mean_shield(column,dn,b)
        assert 0<f<=mean*(1+32*math.ulp(1.)) and mean<=1
        dose=dt*rate*lw[k]["E"]
        loss=cell["h2"]*dose
        cool=10<=cell["T"]<=1.e4
        yield k+1,dict(forward=loss*f,cool=loss*f if cool else 0.,
                       averaged=loss*mean,exposure=dose*f,
                       variation=abs(cell["h2"]-old[k]["h2"]))
        column+=dn


def heating(k,new,old,mass,dt,field,energy,held):
    """Specific energy gained by the gas, using the solved transport balance."""
    a,b=old[k],new[k]
    terms=dict(compression=-.5*(a["pressure"]+b["pressure"])*b["dv"],
               viscosity=b["heat"]/mass[k],line=-dt*held[k]/mass[k])
    for g in GROUPS:
        group=field[g][k]
        tail=b["ir_lo"]-a["ir_lo"] if g==1 else 0.
        terms[f"group{g}"]=-math.fsum((group["E"],-energy[g][k],tail,group["div"]))/b["rho"]
    stored=b["energy"]-a["energy"]
    return dict(stored=stored,**terms,error=stored-math.fsum(terms.values()))


class Replay:
    def __init__(self,rate=None):
        self.probes=[]
        self.impulses=defaultdict(list)
        self.rate=rate
        self.losses=defaultdict(list)
        self.gains=defaultdict(list)

    def face(self,j,pressure,gravity,viscous,radiation):
        # At the 260 start, faces 7 and 8 bracket the comparison mass.
        # Faces 19 and 20 cross the steep compression region.
        if j in (7,8,19,20):
            a=self.new[j-1]
            row=dict(n=self.s["n"],i=self.s["i"],N=self.s["N"],j=j,mass=math.fsum(self.mass[:j]),
                     u0=self.old[j-1]["u"],u=a["u"],pressure=pressure,gravity=gravity,
                     viscous=viscous,radiation=radiation,r=a["r"],T=a["T"],rho=a["rho"],h2=a["h2"])
            self.impulses[j].append(row)

    def __call__(self,s,r,new,old,area,v,mass,dt,field,energy,flux,bath,held):
        n=len(mass)
        self.s,self.new,self.old,self.mass=s,new,old,mass
        if self.rate is not None:
            for k,row in dissociation(new,old,r,field[3],dt,self.rate):
                self.losses[k].append(row)
                self.gains[k].append(heating(k-1,new,old,mass,dt,field,energy,held))
        for key,fn in (("temperature",lambda a,b:abs(math.log(b["T"]/a["T"]))),
                       ("density",lambda a,b:abs(math.log(b["rho"]/a["rho"]))),
                       ("molecular",lambda a,b:abs(b["h2"]-a["h2"])),
                       ("ion",lambda a,b:abs(b["mp"]-a["mp"]))):
            value,k=max((fn(a,b),k+1) for k,(a,b) in enumerate(zip(old,new,strict=True)))
            s["change_"+key]=value
            s["change_"+key+"_k"]=k
        rebuilt={}
        with localcontext() as ctx:
            ctx.prec=50
            for g in GROUPS:
                left_work=left_force=left_power=D(0)
                for k,a in enumerate(field[g]):
                    if k+1==n:
                        work,force=D(a["work"]),D(0)
                    else:
                        work,force=interior(a,field[g][k+1],mass[k],mass[k+1],
                            (new[k]["rho"],new[k+1]["rho"]),(old[k]["rho"],old[k+1]["rho"]),
                            r[k:k+3],area[k+1],v[k+1],dt,flux[g][k],bath[g])
                    power=D(area[k+1])*D(a["F"])
                    # Sum the original large terms directly. This path
                    # does not use the Julia reduction to one-sided pressure.
                    net=power-left_power+work-left_work+D(mass[k])*(force+left_force)
                    dV=D(mass[k])*D(new[k]["dv"])
                    volume=D(mass[k])/D(new[k]["rho"])
                    rebuilt[k,g]=float((D(dt)*net+D(energy[g][k])*dV)/volume)
                    left_work,left_force,left_power=work,force,power
        s.update(rebuilt=0.,stored=0.,rounded=0.,roundoff=0.,roundoff_k=0,roundoff_g=0)
        def check(k,g,source,scale):
            a=field[g][k]
            left=field[g][k-1] if k else None
            rounded=work_divergence(a,left,k,area,v,mass[k],energy[g][k],new[k]["dv"],
                                    dt,mass[k]/new[k]["rho"])
            def defect(x):
                return abs(math.fsum([*source,x]))/scale
            true=rebuilt[k,g]
            errors=dict(rebuilt=defect(true),stored=defect(a["div"]),rounded=defect(rounded))
            for key,value in errors.items():
                s[key]=max(s[key],value)
            discrepancy=abs(true-a["div"])/scale
            if discrepancy>s["roundoff"]:
                s.update(roundoff=discrepancy,roundoff_k=k+1,roundoff_g=g)
            if s["n"] in (272,273,275) and g==6 and k+1 in (21,23):
                self.probes.append(dict(n=s["n"],i=s["i"],N=s["N"],k=k+1,**errors,
                    difference=discrepancy,scale=scale,div=a["div"],reference=true,
                    work=-left["work"],force=.5*mass[k]*v[k]*left["opacity"]*left["F"]/C))
            return true
        return check


def archived(folder,start,parts,args):
    replay=Replay()
    try:
        measure(folder,start,parts,274 if parts==2 else 303,*args,replay_work=replay)
    except GroupMismatch as exc:
        failed={(254,2):(273,2,2,23,6),(260,2):(272,1,2,21,6),(254,1):(275,1,1,23,6)}
        assert exc.args[:5]==failed[start,parts]
        return replay.probes[-1]
    assert (start,parts)==(260,1)


def cumulative(rows):
    """Integrate each acceleration on its own accepted substeps from clock 260."""
    columns=("pressure","gravity","viscous","radiation")
    terms={name:[] for name in columns}
    initial=prior=rows[0]["u0"]
    for r in rows:
        assert r["u0"]==prior and r["mass"]==rows[0]["mass"]
        prior=r["u"]
        for name in columns:
            terms[name].append(r[name])
        if r["i"]==r["N"]:
            totals={key:math.fsum(values) for key,values in terms.items()}
            error=math.fsum([prior,-initial,*(-x for values in terms.values() for x in values)])
            yield dict(step=r["n"]+1,j=r["j"],mass=r["mass"],initial=initial,
                       **totals,velocity=prior,error=error)


def lw_blockers(log):
    """Include the terminal observation even when a trial stalls."""
    failing=[r for r in records(log,"newton") if r["score"]>TOL]
    lw=[r for r in failing if r["row"]==14]
    other=lambda r:max(r["other"],r["force"])
    alone=[r for r in lw if other(r)<=TOL]
    return dict(above_target=len(failing),lw_largest=len(lw),lw_alone=len(alone),
                min_other=min(map(other,failing),default=None),
                max_lw_alone=max((r["score"] for r in alone),default=0.),
                possible=sum(r["score"]<=1.e-6 for r in alone))


def lw_limits(folder, costs):
    """Count blockers even if the entire LW energy row were waived."""
    for log in [folder,*sorted(folder.glob("rejected-*"))]:
        counts=lw_blockers(log)
        possible=counts.pop("possible")
        if log==folder:
            assert counts["lw_largest"]==sum(x["largest"] for x in costs)
            assert possible==sum(x["possible"] for x in costs)
        yield dict(log="accepted" if log==folder else log.name,**counts)


def study(root,previous,series,boundary,out):
    args=inputs(series,boundary)
    rad=args[1]["radiation"]
    assert (rad["flux_tie_lo"],rad["flux_tie_hi"])==(.1,1.)
    probes=[]
    history=[]
    costs=[]
    limits=[]
    losses=[]
    gains=[]
    profiles={}
    impulses=[]
    budget=[]
    for start in (254,260):
        for parts in (1,2):
            failed=archived(previous/f"{start}-{parts}",start,parts,args)
            if failed:
                probes.append(dict(start=start,run="original",**failed))
    for start,parts,end in ((254,1,303),(254,2,303),(260,1,303),(260,2,303),(260,4,278)):
        tag=f"{start}-{parts}"
        replay=Replay(args[3])
        s,p,c=measure(root/tag,start,parts,end,*args,replay_work=replay)
        for k,rows in sorted(replay.losses.items()):
            assert len(rows)==len(s)
            for last in sorted({278,end}):
                for table,data in ((losses,rows),(gains,replay.gains[k])):
                    samples=[row for row,step in zip(data,s,strict=True) if step["n"]<last]
                    totals={key:math.fsum(row[key] for row in samples) for key in data[0]}
                    table.append(dict(start=start,parts=parts,last=last,k=k,**totals))
        profiles[tag]=p
        history.extend(dict(start=start,parts=parts,**x) for x in s)
        costs.extend(dict(start=start,parts=parts,**x) for x in c)
        limits.extend(dict(start=start,parts=parts,**x) for x in lw_limits(root/tag,c))
        probes.extend(dict(start=start,run=tag,**x) for x in replay.probes)
        if start==260:
            for rows in replay.impulses.values():
                impulses.extend(dict(parts=parts,**row) for row in rows)
                budget.extend(dict(parts=parts,**row) for row in cumulative(rows))
    differences=[]
    for start,a,b in ((254,1,2),(260,1,2),(260,2,4)):
        for d in compare(start,profiles[f"{start}-{a}"],profiles[f"{start}-{b}"]):
            differences.append(dict(coarse=a,fine=b,**d))
    match_resume(root/"260-1",root/"restart",272,273)
    out.mkdir()
    save(out/"steps.csv",history)
    save(out/"cost.csv",costs)
    save(out/"limits.csv",limits)
    save(out/"dissociation.csv",losses)
    save(out/"heating.csv",gains)
    save(out/"comparison.csv",differences)
    save(out/"front.csv",probes)
    save(out/"impulses.csv",impulses)
    save(out/"budget.csv",budget)
    raw=(out/"steps.csv").read_text()
    table=(out/"budget.csv").read_text()
    assert "<" not in raw+table
    template=Path(__file__).with_name("ion_paired_view.html").read_text()
    (out/"replay.html").write_text(template.replace("__HISTORY__",raw).replace("__BUDGET__",table))


if __name__=="__main__":
    if not __debug__ or len(sys.argv)!=6:
        raise SystemExit("Expected TRIALS PREVIOUS SERIES BOUNDARY NEW_OUT")
    study(*map(Path,sys.argv[1:]))
