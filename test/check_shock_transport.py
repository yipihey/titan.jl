"""Validate accepted shock balances across equal two-word physical intervals."""
from math import fsum, isfinite, pi, ulp
from pathlib import Path
import sys

from check_central_energy import STAGES, POWERS, check_stage, integrate
from check_native_surface_window import solution
from check_optical_refinement import radiation
from cloud_ledger_balance import consistent, rows
from cloud_spectrum import check, checkpoint
from compare_cloud_states import read, shell_volume
from compare_projection_window import records, save

SHELLS = range(25,30)
SPEED = ("drive","cooling","drag","adv","diffusion")
FORCE = ("gravity","pressure","radiation","viscosity","momentum_adv")
SUN = 3.828e33


def verify_face(f,r,state):
    k = int(r["k"])
    j = k-1
    check(f["dt"]==r["h"] and f["r"]==state["r"][k] and f["u"]==state["u"][k] and
          f["speed"]==state["w"][k]>=0 and f["v"]==r["whi"] and
          f["lum"]==4*pi*f["r"]*f["r"]*r["Fright"],"Wrong face state")
    check((f["gravity"],f["pressure"])==(r["force_g"],r["force_p"]) and
          f["theta"]==(.5 if r["j"]==1 else 1.),"Wrong momentum or stage")
    check(f["m1"]>0 and f["m0"]>0 and f["M"]>0 and state["r"][j]<f["r"],"Invalid grid")
    # The solver uses the conservative products before subtracting
    # the continuity residual. Bound all products, sums and divisions
    # on the original speed and momentum scales, as in the stop test.
    dt = f["dt"]
    scale = abs(f["speed"])+abs(f["history"])+abs(f["v"])+dt*fsum(abs(f[k]) for k in SPEED)
    consistent(f["F"],dt*(f["time"]-fsum(f[k] for k in SPEED)),scale,32)
    stored = (f["m1"]*f["u"]-f["m0"]*f["prior_u"])/(f["M"]*dt)
    scale = abs(stored)+fsum(abs(f[k]) for k in FORCE)
    consistent(f["net"],fsum(f[k] for k in FORCE)-stored,scale,16)
    if f["speed"]==0:
        check(f["F"]>=0 and f["row"]==0,"Invalid turbulence branch")


def check_rows(capture,trial,initial,n,steps):
    held = iter(rows(trial/"held.csv"))
    powers = iter(rows(trial/"powers.csv"))
    data = {k:[] for k in SHELLS}
    _,_,before = read(initial,precise=True)
    for i,(step,ledger) in enumerate(zip(steps,rows(trial/"conservation.csv"),strict=True),1):
        idx = int(step["step"])
        check(ledger["step"]==idx,"Wrong ledger")
        accepted = {}
        for k in range(1,len(before["r"])):
            for g in range(1,7):
                p = next(powers)
                check((p["step"],p["shell"],p["group"])==(idx,k,g),"Power index mismatch")
                accepted[k,g] = p["tr_erg_s"],p["bdf_erg_s"]
        losses = []
        for part,(factor,weight) in enumerate(STAGES,1):
            name = "tr-only" if part==1 else "step"
            _,_,state = read(trial/f"{name}-{idx}.h5",precise=True)
            h = factor*step["dt_s"]
            p = next(capture["lw"])
            def power(k):
                return accepted[k,3][part-1]
            def volume(k):
                return shell_volume(state["r"][k-1],state["r"][k])
            peak = max(range(1,len(state["r"])),
                       key=lambda k:abs(power(k))/(state["E_3"][k-1]*volume(k)))
            check((p["n"],p["i"],p["part"],p["k"])==(n,i,part,peak)
                  and p["base"]==power(peak) and p["E"]==state["E_3"][peak-1]
                  and p["tail"]==state["radiation_lo"][6*(peak-1)+2]
                  and p["volume"]==volume(peak) and p["storage"]==volume(peak)/h
                  and p["continuous"]>0 and p["trial"]+p["trial_tail"]==p["trial"],
                  "Incorrect stage for Lyman-Werner response")
            # Independently normalize the correction in the two stored
            # words. Compare the remainder on the scale of the small
            # terms, since the leading word can change by one ulp.
            shift = -p["base"]/p["continuous"]
            terms = (p["E"],p["tail"],shift)
            check(fsum(terms)==p["trial"],"Wrong leading word for radiation probe")
            consistent(fsum((*terms,-p["trial"])),p["trial_tail"],
                       abs(p["tail"])+abs(shift)+abs(p["trial"]-p["E"]),3)
            last = None
            for k in range(1,len(state["r"])):
                line = next(held)
                check((line["step"],line["j"],line["k"])==(idx,part,k),"Wrong H2 index")
                losses.append(weight*h*line["loss"])
                if k not in SHELLS:
                    continue
                raw = next(capture["gas"])
                thermal = raw.pop("thermal")
                check(raw.pop("mode")=="cloud" and thermal in ("true","false"),"Wrong mode")
                r = {key:float(v) for key,v in raw.items()}
                f = next(capture["faces"])
                key = n,i,part,k
                check(all(map(isfinite,r.values())) and (r["n"],r["i"],r["j"],r["k"])==key
                      and (f["n"],f["i"],f["part"],f["k"])==key,"Wrong stage identity")
                check_stage(r,state,before,k,part,h,weight)
                verify_face(f,r,state)
                gasrow = r["combined"] if thermal=="true" else r["gas"]
                check(-line["loss"]==r["h2"] and line["residual"]-gasrow==r["replay"],
                      "Wrong held field or gas residual")
                # The replay adds held line loss after gravity and the
                # combined group terms. Allow one rounding per addition.
                scale = abs(r["storage"])+fsum(abs(r[key]) for key in POWERS)
                consistent(r["replay"],0.,scale,2+6*(thermal=="true"))
                if last:
                    check(r["flow_in"]==last["flow_out"] and r["Fleft"]==last["Fright"],
                          "Discontinuous shared face")
                last = r
                for g in range(1,7):
                    p = next(capture["groups"])
                    check((p["n"],p["i"],p["j"],p["k"],p["g"])==(*key,g) and
                          p["residual"]==accepted[k,g][part-1],"Changed radiation residual")
                species = []
                for s in (1,2):
                    x = next(capture["species"])
                    check((x["n"],x["i"],x["part"],x["k"],x["s"])==(*key,s) and
                          x["x"]==state[f"x_chem_{s}"][k-1],"Wrong species")
                    species.append(x)
                data[k].append((r,f,*species))
        consistent(fsum(losses),ledger["h2_held_erg"],fsum(map(abs,losses)),len(losses))
        before = state
    check(next(held,None) is None and next(powers,None) is None,"Extra held field or radiation")
    return data,before


def summarize(n,k,series,last):
    gas,faces,*species = list(zip(*series,strict=True))
    duration = [r["weight"]*r["h"] for r in gas]
    span = fsum(duration)
    energy = integrate("cloud",n,k,gas,last["r"][k]-last["r"][k-1])
    def mean(key):
        return fsum(dt*r[key] for dt,r in zip(duration,faces,strict=True))/span
    face = dict(n=n,k=k,seconds=span,mean_L=mean("lum")/SUN,accretion_L=mean("accretion")/SUN,
                final_L=faces[-1]["lum"]/SUN,w=faces[-1]["speed"],u=faces[-1]["u"],
                **{key:mean(key) for key in (*SPEED,"time",*FORCE,"net")})
    traces = []
    for channel in species:
        x0 = channel[0]["x0"]
        check(all(x["x0"]==x0 for x in channel),"Changing species reference")
        mass = gas[-1]["mass"]
        def increments(key):
            return [h*r[key]/mass for h,r in zip(duration,channel,strict=True)]
        rates = {key:fsum(increments(key)) for key in ("advection","mixing","chemistry","residual")}
        rates["continuity"] = -x0*fsum(h*r["massrow"] for h,r in zip(duration,gas,strict=True))/mass
        delta = channel[-1]["x"]-x0
        scale = abs(x0)+abs(channel[-1]["x"])+fsum(abs(v) for v in rates.values())
        # Includes rounding of both stage masses, history products,
        # flux differences, continuity subtraction and stage weights.
        consistent(delta,fsum(rates.values()),scale,32*len(duration))
        traces.append(dict(n=n,k=k,s=int(channel[-1]["s"]),x0=x0,change=delta,**rates))
    return energy,face,traces


def responses(n,data,stream):
    """Attach only perturbations evaluated at the actual stage abundances."""
    for idx,(gas,*_) in enumerate(data[27]):
        probes = {(k,s):[] for k in (27,28) for s in (1,2)}
        for power in (16,17,18):
            for (k,s),group in probes.items():
                raw = next(stream)
                source = data[k][idx][s+1]
                check((raw["n"],raw["i"],raw["part"],raw["k"],raw["s"])==
                      (n,gas["i"],gas["j"],k,s) and raw["spacing"]==2.**(-power) and
                      raw["x"]==source["x"] and raw["residual"]==source["residual"] and
                      raw["change"]==raw["relative"]*raw["x"] and raw["condition"]>=1,
                      "Mismatched chemistry probe")
                group.append(raw)
        for (k,s),group in probes.items():
            b = group[-1]
            yield dict(n=n,i=int(gas["i"]),part=int(gas["j"]),k=k,s=s,x=b["x"],
                       relative=b["relative"],absolute_shift=b["change"],
                       shift_ulps=b["change"]/ulp(b["x"]),
                       spread=max(abs(b["relative"]-r["relative"]) for r in group),
                       condition=b["condition"],before=b["residual"],after=b["after"])


def audit(root,window,folder,out,start,counts):
    check(counts==sorted(set(counts)) and counts[0]==1,"Expected increasing refinements from 1")
    initial = checkpoint(root,start)
    totals,energy,faces,species,probes = [],[],[],[],[]
    capture = {k:iter(rows(folder/(k+".csv"))) for k in ("faces","groups","species","response","lw")}
    capture["gas"] = iter(records(folder/"gas.csv"))
    for n in counts:
        trial = window/f"bins-{n}"
        result, = solution(root,trial,start,start+1,n)
        checks = list(radiation(trial,27,initial,check_inner_hp=False))
        steps = list(records(trial/"steps.csv"))
        steps = [dict(step=int(r["step"]),dt_s=float(r["dt_s"])) for r in steps]
        check(len(steps)==len(checks)==result["accepted"],"Incomplete budget")
        peak = max(checks,key=lambda t:t["relative"])
        totals.append(dict(**result,max_radiation=peak["relative"],peak_shell=int(peak["shell"]),
                           peak_band=int(peak["group"]),
                           max_controller=max(t["controller"] for t in checks)))
        data,last = check_rows(capture,trial,initial,n,steps)
        probes.extend(responses(n,data,capture["response"]))
        for k in SHELLS:
            e,f,s = summarize(n,k,data[k],last)
            energy.append(e)
            faces.append(f)
            species.extend(s)
    check(all(next(stream,None) is None for stream in capture.values()),"Extra samples")
    out.mkdir()
    save(out/"lw.csv",rows(folder/"lw.csv"))
    for name,table in (("totals",totals),("energy",energy),("faces",faces),
                       ("species",species),("response",probes)):
        save(out/(name+".csv"),table)


if __name__=="__main__":
    audit(*map(Path,sys.argv[1:5]),int(sys.argv[5]),list(map(int,sys.argv[6:])))
