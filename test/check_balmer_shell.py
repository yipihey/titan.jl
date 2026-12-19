"""Check Run 104 Balmer exchange at fixed level populations and group background."""
from dataclasses import fields, replace
from itertools import groupby
from math import expm1, fsum, sqrt
from pathlib import Path
import sys

from balmer_shell import Layer, solve
from check_optical_lines import doppler_depth, lines, C, M_H, L_SUN, K_BOLTZ, EV_ERG
from cloud_ledger_balance import consistent, rows
from cloud_prefix import file_digest
from cloud_spectrum import check
from compare_cloud_states import shell_volume
from compare_projection_window import save
from verification_csv import records


def samples(replay,reference):
    """Join the signed face, opacity, atomic and shell records by step and shell."""
    for line in (reference/"products.sha256").read_text().splitlines():
        sha,name=line.split()
        check(file_digest(replay/name)==sha,"Changed replay input")
    def table(name):
        return {(r["step"],r["k"]):r for r in rows(replay/"medium"/name)}
    faces=table("faces.csv")
    budgets=table("budget.csv")
    for m,r,e in zip(rows(replay/"lines/summary.csv"),rows(reference/"gradient.csv"),
                     records(reference/"exchange.csv"),strict=True):
        i,k=int(e["step"]),int(e["shell"])
        check((i,k)==(r["step"],r["shell"])==(m["step"],m["k"]),"Mismatched event")
        b=budgets[i,k]
        a,z=faces[i,k-1]["r"],faces[i,k]["r"]
        volume=shell_volume(a,z)
        consistent(m["volume"],volume,volume,8)
        check(faces[i,k]["E"]==m["energy"] and b["line"]/L_SUN==m["lines"]==float(e["line"]),
              "Inconsistent group power")
        atoms=list(rows(replay/f"lines/{i}.csv"))
        speed=sqrt(2*K_BOLTZ*m["temperature"]/M_H)
        terms=lines(atoms,m,z-a,speed)
        check(all(v==r[key] for key,v in terms.items()),"Inconsistent line data")
        # E has two words. Use the signed net continuum term directly
        # to retain its precision near detailed balance.
        absorbed=b["emitted"]-b["continuum"]
        consistent(absorbed,b["absorption_s"]*m["energy"]*volume,absorbed,16)
        balmer={}
        for l in atoms:
            if (l["atom"],l["photons"],l["lower_n"])==(1,1,2):
                balmer.setdefault(int(l["upper_n"]),[]).append(l)
        check(sorted(balmer)==list(range(3,17)),"Incomplete Balmer series")
        # Check that the thermal frequency windows including all projected
        # shifts are disjoint. No line overlap is solved in this test.
        extent=(6*speed+max(abs(b["inner_u"]),abs(b["u"])))/C
        previous=0.
        for n,components in sorted(balmer.items()):
            (occupation,ev),={(l["occupation"],l["ev"]) for l in components}
            check(previous<ev*(1-extent),"Overlapping Balmer bins")
            previous=ev*(1+extent)
            if n>3 and e["event"]!="maximum":
                continue
            planck=1/expm1(ev*EV_ERG/(K_BOLTZ*m["temperature"]))
            scale=m["volume"]/L_SUN
            spontaneous=fsum(l["pref"]*l["nu"] for l in components)*scale
            power=fsum(l["full"] for l in components)*scale
            depth=fsum(doppler_depth(l,z-a,speed) for l in components)
            check(absorbed>0 and spontaneous>power,"Expected positive absorption")
            continuum=(spontaneous-power)*b["continuum"]/absorbed
            layer=Layer(a,z,b["inner_u"]/speed,b["u"]/speed,depth,
                        b["absorption_s"]*(z-a)/C,power,continuum)
            yield dict(step=i,shell=k,event=e["event"],n=n,ev=ev,spontaneous=spontaneous,
                       occupation=occupation,planck=planck),layer


def replay_table(path):
    """Run the same transfer test using just the archived shell inputs."""
    for r in records(path):
        tag={k:int(r[k]) for k in ("step","shell")}
        tag.update(event=r["event"],n=int(r["n"]))
        tag.update({k:float(r[k]) for k in ("ev","spontaneous","occupation","planck")})
        yield tag,Layer(**{f.name:float(r[f.name]) for f in fields(Layer)})


def measure(data):
    for tag,layer in data:
        result=solve(layer,angles=16,pieces=64,panels=2)
        coarse=solve(layer,angles=8,pieces=32,panels=1)
        thermal=(tag["spontaneous"]-layer.line)*(tag["planck"]/tag["occupation"]-1)
        alt=solve(replace(layer,continuum=thermal),angles=16,pieces=64,panels=2)
        yield dict(**tag,**vars(layer),**result,coarse=coarse["net"],planck_net=alt["net"])


def series(results):
    for step,group in groupby(results,key=lambda r:r["step"]):
        lines=list(group)
        if lines[0]["event"]!="maximum":
            continue
        check([l["n"] for l in lines]==list(range(3,17)) and
              len({l["shell"] for l in lines})==1,"Incomplete shell")
        keys=("line","net","deposit","inward","outward","coarse","planck_net")
        yield dict(step=step,shell=lines[0]["shell"],alpha=lines[0]["net"],
                   **{k:fsum(l[k] for l in lines) for k in keys})


def checks(data):
    for tag,layer in data:
        if tag["event"]!="maximum" or tag["n"]!=3:
            continue
        # Vary one integration choice at a time. Changing the line width
        # conserves the integrated cross section and total emissivity.
        for key,other in (
            ("static",replace(layer,u_inner=0.,u_outer=0.)),
            ("incident_at_source",replace(layer,line=layer.line-layer.continuum,continuum=0.)),
            ("bath",replace(layer,continuum=0.)),
            ("no_continuum",replace(layer,continuum=0.,continuum_depth=0.)),
            ("double_width",replace(layer,line_depth=layer.line_depth/2,
                u_inner=layer.u_inner/2,u_outer=layer.u_outer/2))):
            yield dict(step=tag["step"],case=key,**solve(other,angles=16,pieces=64,panels=2))
        for key,value in (("angles",32),("panels",4),("pieces",128),("wing",8.)):
            grid=dict(angles=16,pieces=64,panels=2)
            grid[key]=value
            yield dict(step=tag["step"],case=key,**solve(layer,**grid))


if __name__=="__main__":
    source,reference,out=sys.argv[1:]
    data=list(replay_table(Path(reference)) if source=="--table" else
              samples(Path(source),Path(reference)))
    out=Path(out)
    out.mkdir()
    results=list(measure(data))
    save(out/"power.csv",results)
    save(out/"series.csv",series(results))
    save(out/"checks.csv",checks(data))
