"""Attribute the signed H₂ error estimate and check the coupled refinement.

All changes refer to x = 2 n(H₂)/n(H nuclei) in a fixed Eulerian shell.
The curvature partition is an accounting identity, not a sensitivity test.
"""
from decimal import Decimal, localcontext
from math import fsum, log1p
from pathlib import Path
import sys

from check_cloud_error import split_winner
from check_cloud_resume import compare_checkpoint
from check_h2_turnover import GAMMA, C2, history, stage_weights, contribution
from check_native_surface_window import solution
from cloud_ledger_balance import consistent, rows
from cloud_prefix import curvature
from cloud_spectrum import check, checkpoint
from compare_cloud_states import read
from compare_projection_window import records, save

CHANNELS = ("hm","ion","neutral","electron","lw","hd")
TERMS = ("chemical","advective","mixing","residual","mass_term","remainder")


def reactions(r):
    """Signed production rates of mass times x, in g/s."""
    check(0<r["nHtot"] and 0<=r["nH2"]<=r["nHtot"]/2 and
          min(r["formation"],r["dissociation"])>=0,"Bad molecular inventory")
    # Verify the exact Float64 order separately from the products formed
    # in higher precision. The solver adds logs before exponentiating.
    check(r["coefficient"]>0 and r["atomic"]>=0 and r["scaled"]>=0 and
          r["coefficient"]*(r["atomic"]*r["atomic"]-r["scaled"])==r["neutral"],
          "Different native neutral rate")
    with localcontext() as ctx:
        ctx.prec = 80
        c = Decimal(r["coefficient"])
        f = c*Decimal(r["atomic"])**2
        d = c*Decimal(r["logK"]).exp()*Decimal(r["nH2"])
        check((float(f),float(d),float(f-d))==
              (r["formation"],r["dissociation"],r["net_neutral"]),"Different gross products")
    scale = r["eval_mass"]*(2/r["nHtot"])
    rates = {k:scale*r[k] for k in (*CHANNELS,"formation","dissociation")}
    rates["neutral_roundoff"] = scale*(r["neutral"]-r["net_neutral"])
    total = fsum(rates[k] for k in CHANNELS)
    consistent(r["chemistry"],total,fsum(abs(rates[k]) for k in CHANNELS),len(CHANNELS)+4)
    return rates


def exchange(r):
    """Closed three-species reservoir test. The accepted state is never changed."""
    from fractions import Fraction as F
    from ion_cycle import stationary
    from math import exp

    ion = r["k52"]*r["nDp"]*r["nH2"]-r["k53"]*r["nHD"]*r["nHp"]
    neutral = r["k54"]*r["nD"]*r["nH2"]-r["k55"]*r["nHD"]*r["nH"]
    check(-ion-neutral==r["hd"],"HD exchange rates differ from the saved H₂ source")
    pool = F(r["nD_tot"])
    consistent(r["nD"]+r["nDp"]+r["nHD"],float(pool),float(pool),4)
    h,hp,h2 = map(F,(r["nH"],r["nHp"],r["nH2"]))
    k50,k51,k52,k53,k54,k55 = (F(r["k"+str(i)]) for i in range(50,56))
    p,q,u,v,e,f = k50*hp,k51*h,k52*h2,k53*hp,k54*h2,k55*h
    m = F(r["coefficient"])
    K2,KHD = F(exp(r["logK"])),F(exp(r["logK_HD"]))
    # As in ion_cycle, freeze the unguarded H species and the collider
    # coefficient. These are not rates of an evolving parcel.
    a,b = m*h,m*KHD
    native = stationary(pool,p,q,u,v,e,f,a,b)
    target = K2/KHD*h2/h
    paired = stationary(pool,p,q,u,p*u/(q*target),e,e/target,a,b)
    check(paired["neutral_ion"]==0,"Nonzero paired cycle")
    def current(x):
        return float(x["neutral_assoc"]+x["ion_assoc"])
    return dict(n=int(r["n"]),i=int(r["i"]),k=int(r["k"]),theta=r["theta"],T=r["T"],
                neutral_over_ion=float(e*q*v/(f*p*u)),neutral_over_required=float(e/(f*target)),
                ion_over_required=float(p*u/(q*v*target)),h2_over_balance=float(target*b/a),
                observed_exchange=-r["hd"],stationary_exchange=current(native),
                paired_exchange=current(paired),hd_fraction=r["nHD"]/float(pool),
                stationary_hd=float(native["hd"]/pool),paired_hd=float(paired["hd"]/pool))


def budget(a,b):
    history(a,b)
    x0,xg,x1 = a["previous_fraction"],a["fraction"],b["fraction"]
    full = contribution(a,b,x0,x1)
    # The TR stage advances to xg. Use the same product rule as the
    # two-stage budget but without the BDF history multiplier.
    m = (a["previous_mass"]+a["mass"])/2
    h = a["dt"]
    x = (x0+xg)/2
    tr = dict(chemical=h/m*a["chemistry"],
              advective=h/m*(a["advection"]-x*a["inflow"]),
              mixing=h/m*a["mixing"],residual=h/m*a["residual"],
              mass_term=x*fsum((h*a["inflow"],a["previous_mass"],-a["mass"]))/m)
    tr["remainder"] = fsum([xg-x0]+[-v for v in tr.values()])
    # Bound rounding of conservative products and both history updates
    # before cancellation of gross fluxes. Preserve the actual remainders.
    for r in (tr,full):
        magnitude = abs(x0)+abs(xg)+abs(x1)+fsum(abs(r[k]) for k in TERMS[:-1])
        consistent(r["remainder"],0.,magnitude,32)
    _,wa,wb = stage_weights(a,b)
    ra,rb = reactions(a),reactions(b)
    for key in ra:
        full[key] = fsum((wa*ra[key],wb*rb[key]))
        tr[key] = h/m*ra[key]
    return tr,full


def partition(peak,tr,full):
    """Split stage displacement exactly with the secant of log(x + offset)."""
    split = split_winner(dict(peak,attempt=peak["check"]))
    delta,line = split["mid_delta"],split["linear_mid"]
    base = line+float(peak["scale"])
    slope = log1p(delta/base)/delta if delta else 1/base
    # The two divided differences multiply the midpoint with a minus
    # sign. Their sum times (1-GAMMA)/3 simplifies to 1/(3 GAMMA).
    factor = -float(peak["weight"])*slope/(3*GAMMA*float(peak["rtol"]))
    parts = {k:factor*(tr[k]-GAMMA*full[k]) for k in tr}
    total = fsum(parts[k] for k in TERMS)
    # Compare the direct difference of two log estimates with the
    # secant calculation on the original (pre-subtraction) x scale.
    consistent(total,split["stage_term"],abs(factor)*base,32)
    return dict(score=split["signed_total"],log_term=split["log_term"],
                stage_term=split["stage_term"],**parts)


def validate_stage(r,state,k,n,i,theta,duration):
    check((r["n"],r["i"],r["k"],r["theta"],r["dt"])==(n,i,k,theta,duration),
          "Wrong stage index or duration")
    check((r["fraction"],r["T_end"],r["inner_cm"],r["outer_cm"])==
          (state["x_chem_2"][k-1],state["T"][k-1],state["r"][k-1],state["r"][k]),
          "Stage disagrees with checkpoint")
    m0,m1 = r["previous_mass"],r["mass"]
    check(min(m0,m1)>0 and r["eval_mass"]==theta*m1+(1-theta)*m0,"Changed stage mass")
    x = theta*r["fraction"]+(1-theta)*r["previous_fraction"]
    check(r["nH2"]==0.5*r["nHtot"]*x and r["inflow"]==r["face_in"]-r["face_out"],
          "Changed reaction state or face flux")
    storage = (m1*r["fraction"]-m0*r["previous_fraction"])/duration
    check(storage-r["advection"]-r["mixing"]-r["chemistry"]==r["residual"],
          "Changed H₂ balance")


def audit(root,window,samples,out,start,shells,counts):
    check(counts==sorted(set(counts)) and counts[0]==1 and shells,"Invalid refinement")
    pin = root/"pin"
    attempts = list(records(pin/"step_errors.csv"))
    peak, = (p for p in attempts if p["accepted"]=="true")
    check(peak==attempts[-1] and peak["family"]=="x" and int(peak["component"])==2
          and int(peak["k"]) in shells,"Expected an H₂ peak")
    proposals = []
    for j,p in enumerate(attempts,1):
        curvature(p)
        check(int(p["step"])==start+1 and int(p["check"])==j and
              (p["family"],p["component"],p["k"])==("x","2",peak["k"]) and
              (float(p["value"])<=float(p["limit"]))==(p["accepted"]=="true"),
              "Changed peak or decision")
        parts = split_winner(dict(p,attempt=j))
        proposals.append(dict(**p,**{k:parts[k] for k in ("mid_delta","log_term","stage_term","signed_total")}))
    compare_checkpoint(checkpoint(root,start+1),window/"bins-1"/f"step-{start+1}.h5")
    _,_,initial = read(checkpoint(root,start),precise=True)
    data = iter(rows(samples))
    budgets,estimates,totals,intervals,cycles = [],[],[],[],[]
    for n in counts:
        trial = window/f"bins-{n}"
        result, = solution(root,trial,start,start+1,n)
        steps = list(records(trial/"steps.csv"))
        check(len(steps)==result["accepted"]==n,"Expected one advance per subdivision")
        if n==1:
            check(float(steps[0]["proposal"])==float(attempts[0]["dt_s"]) and
                  float(steps[0]["dt_s"])==float(peak["dt_s"]) and
                  float(steps[0]["error_estimate"])==float(peak["value"]) and
                  result["retries"]==len(attempts)-1,"Changed controller trace")
        else:
            check(not result["retries"],"Subdivision also retried")
        previous = initial
        by_shell = {k:[] for k in shells}
        scores = []
        for i,s in enumerate(steps,1):
            dt = float(s["dt_s"])
            pair = {k:[] for k in shells}
            for prefix,frac,theta in (("tr-only",GAMMA,.5),("step",C2,1.)):
                _,_,state = read(trial/f"{prefix}-{start+i}.h5",precise=True)
                for k in shells:
                    r = next(data)
                    validate_stage(r,state,k,n,i,theta,frac*dt)
                    cycles.append(exchange(r))
                    pair[k].append(r)
            for k,(a,b) in pair.items():
                x0,xg,x1 = a["previous_fraction"],a["fraction"],b["fraction"]
                check(previous["x_chem_2"][k-1]==x0,"Different initial H₂ fraction")
                tr,full = budget(a,b)
                by_shell[k].append(full)
                budgets.append(dict(n=n,i=i,k=k,dt_s=dt,x0=x0,xg=xg,x1=x1,T_K=b["T_end"],**full))
                if k==int(peak["k"]):
                    if n==1:
                        check((x0,xg,x1)==tuple(float(peak[key]) for key in ("before","mid","after")),
                              "Different peak trajectory")
                    # Keep the original weight and offset at all resolutions,
                    # even if another variable controls a finer substep.
                    parts = partition(dict(peak,before=x0,mid=xg,after=x1),tr,full)
                    scores.append(abs(parts["score"]))
                    estimates.append(dict(n=n,i=i,k=k,dt_s=dt,**parts))
            previous = state
        for k,q in by_shell.items():
            integrated = {key:fsum(row[key] for row in q) for key in q[0]}
            intervals.append(dict(n=n,k=k,T_K=state["T"][k-1],x_final=state["x_chem_2"][k-1],**integrated))
        totals.append(dict(n=n,**result,peak_x_score=max(scores),
                           peak_solver_score=max(float(s["error_estimate"]) for s in steps),
                           transfers=sum(int(s["transfers"]) for s in steps)))
    check(next(data,None) is None,"Trailing stages")
    out.mkdir()
    for name,table in (("proposals",proposals),("budgets",budgets),("curvature",estimates),
                       ("intervals",intervals),("totals",totals),("cycles",cycles)):
        save(out/(name+".csv"),table)


if __name__=="__main__":
    if not __debug__:
        raise ValueError("Enable assertions for the stage history check")
    start,first,last,*counts = map(int,sys.argv[5:])
    audit(*map(Path,sys.argv[1:5]),start,range(first,last+1),counts)
