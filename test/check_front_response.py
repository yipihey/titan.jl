"""Audit local chemical conditioning using the stored nonlinear stage residuals."""
import csv
from decimal import Decimal, localcontext
from math import fsum, isfinite, ulp
from pathlib import Path
import sys

from check_front_h2 import validate_stage
from check_h2_turnover import C2, GAMMA, contribution, stage_weights
from check_native_surface_window import solution
from cloud_ledger_balance import rows
from cloud_spectrum import check
from compare_cloud_states import read
from compare_projection_window import records, save


def solve(A, b, *, trial=None):
    """Independent partial-pivot solve on exact copies of the binary64 inputs."""
    n = len(b)
    check(len(A)==n and all(len(row)==n for row in A), "Wrong matrix dimensions")
    with localcontext() as ctx:
        ctx.prec = 80
        a = [[Decimal(v) for v in row]+[Decimal(rhs)] for row,rhs in zip(A,b)]
        order = list(range(n))
        for j in range(n):
            p = max(range(j,n),key=lambda i: abs(a[i][j]))
            a[j],a[p] = a[p],a[j]
            order[j],order[p] = order[p],order[j]
            check(a[j][j]!=0,"Singular Jacobian")
            for i in range(j+1,n):
                if a[i][j]:
                    factor = a[i][j]/a[j][j]
                    a[i][j] = factor
                    for k in range(j+1,n+1):
                        a[i][k] -= factor*a[j][k]
        if trial is not None:
            # Screen against the LU backward-error scale gamma(3n)|L||U||trial|.
            # Pivoting can mix large rows into tiny ones. The reference
            # factors are recomputed independently, not taken from LAPACK.
            y = list(map(Decimal,trial))
            u = Decimal(2)**-53
            gamma = 3*n*u/(1-3*n*u)
            upper = [sum(abs(a[i][j]*y[j]) for j in range(i,n)) for i in range(n)]
            for i,p in enumerate(order):
                scale = upper[i]+sum(abs(a[i][j])*upper[j] for j in range(i))
                residual = sum(Decimal(v)*z for v,z in zip(A[p],y))-Decimal(b[p])
                check(abs(residual)<=gamma*scale,"Correction disagrees with pivoted system")
        x = [Decimal(0)]*n
        for i in reversed(range(n)):
            x[i] = (a[i][n]-sum(a[i][j]*x[j] for j in range(i+1,n)))/a[i][i]
        return list(map(float,x))


def verify(A, response):
    """Componentwise backward error. Measure forward disagreement separately."""
    b = [-r["base"]*((r["h"]/r["mass"])/r["x"]) for r in response]
    x = [r["relative"] for r in response]
    ref = solve(A,b,trial=x)
    error = 0.
    for row,rhs in zip(A,b):
        terms = [a*y for a,y in zip(row,x)]+[-rhs]
        scale = fsum(map(abs,terms))
        if scale:
            error = max(error,abs(fsum(terms))/scale)
    diff = max(abs(p-q) for p,q in zip(ref,x))
    return error,diff


def adjacent(data, key, channel, state):
    k = key[-1]
    columns = [state["T"]]+[state[f"x_chem_{s}"] for s in range(1,7)]
    r = channel["residual"]
    changes = []
    for j,col in enumerate(columns):
        a = next(data)
        check((a["n"],a["i"],a["theta"],a["k"],a["j"],a["v"])==
              (*key,j,col[k-1]),"Wrong adjacent sample")
        check((a["h"],a["mass"],a["x"],a["base"])==
              tuple(channel[t] for t in ("dt","mass","fraction","residual")),"Changed reference")
        changes.append([a["minus"]-r,a["plus"]-r])
    def spans(group):
        return min([0.]+group)<=-r<=max([0.]+group)
    species = sum(changes[1:],[])
    return dict(temperature=max(map(abs,changes[0])),molecular=max(map(abs,changes[2])),
                chemical=max(map(abs,species)),bracket=spans(species),
                bracket_T=spans(changes[0]),bracket_x=spans(changes[2]))


def stage(matrix, response, neighbours, channels, state, n, i, theta, shells):
    ids = [(k,s) for k in shells for s in range(1,7)]
    probes = {k:adjacent(neighbours,(n,i,theta,k),channels[k],state) for k in shells}
    reference = None
    for power in (16,17,18):
        sample = [next(response) for _ in ids]
        J = [list(map(float,next(matrix))) for _ in ids]
        check(all(isfinite(v) for row in J for v in row),"Nonfinite matrix")
        for (k,s),r in zip(ids,sample):
            c = channels[k]
            check((r["n"],r["i"],r["theta"],r["k"],r["s"],r["spacing"])==
                  (n,i,theta,k,s,2.**-power),"Unexpected sample order")
            check((r["x"],r["h"],r["mass"])==(state[f"x_chem_{s}"][k-1],c["dt"],c["mass"])
                  and r["x"]>0 and r["condition"]==sample[0]["condition"]>=1,"Changed linearization")
            check(s!=2 or r["base"]==c["residual"],"Different molecular equation")
            check(r["trial"]==r["x"]*(1+r["relative"])>0,"Wrong trial abundance")
        for a,b in zip(sample[::2],sample[1::2]):
            check(a["trial"]+b["trial"]<1,"Trial outside elemental budget")
        base = [r["base"] for r in sample]
        check(reference is None or base==reference,"Residual drift")
        reference = base
        backward,discrepancy = verify(J,sample)
        for j,(k,s) in enumerate(ids):
            if s!=2:
                continue
            r = sample[j]
            dx = r["x"]*r["relative"]
            block = sample[j-1:j+5]
            yield dict(n=n,i=i,k=k,theta=theta,power=power,condition=r["condition"],
                       backward=backward,discrepancy=discrepancy,relative=r["relative"],
                       max_species=max(abs(v["relative"]) for v in block),
                       dx=dx,shift_ulps=dx/ulp(r["x"]),base=r["base"],after=r["after"],**probes[k])


def summarize(samples, channels, n, k):
    data = [x for x in samples if x["n"]==n and x["k"]==k]
    central = [x for x in data if x["power"]==17]
    check(len(data)==6*n and len(central)==2*n,"Missing stages")
    weights,balances = [],[]
    for i in range(1,n+1):
        a,b = (channels[n,i,t,k] for t in (.5,1.))
        weights.extend(stage_weights(a,b)[1:])
        balances.append(contribution(a,b,a["previous_fraction"],b["fraction"]))
    # Infer what the discrete update requires from the measured transport.
    # This difference is not an independent rate evaluation.
    needed = fsum(v for r in balances for v in
                  (r["change"],-r["advective"],-r["mixing"],-r["mass_term"]))
    def integrated(name,absolute=False):
        return fsum(w*(abs(v[name]) if absolute else v[name]) for w,v in zip(weights,central))
    shifts = [max(v["dx"] for v in data[j:j+3])-min(v["dx"] for v in data[j:j+3])
              for j in range(0,len(data),3)]
    return dict(n=n,k=k,stages=len(central),condition_max=max(v["condition"] for v in data),
                backward_max=max(v["backward"] for v in data),
                discrepancy_max=max(v["discrepancy"] for v in data),
                max_species=max(v["max_species"] for v in data),
                max_relative=max(abs(v["relative"]) for v in data),
                max_dx=max(abs(v["dx"]) for v in data),
                max_ulps=max(abs(v["shift_ulps"]) for v in data),
                max_spread=max(shifts),change=fsum(r["change"] for r in balances),
                source=fsum(r["chemical"] for r in balances),required_source=needed,
                residual=integrated("base"),
                abs_before=integrated("base",True),abs_after=integrated("after",True),
                worsened=sum(abs(v["after"])>abs(v["base"]) for v in central),
                **{name:integrated(name) for name in ("temperature","molecular","chemical")},
                **{name:sum(v[name] for v in central) for name in ("bracket_T","bracket_x","bracket")})


def audit(root,window,source,probe,out,start,shells,counts):
    check(counts and counts==sorted(set(counts)) and counts[0]==1 and shells,"Invalid refinement")
    channels = {}
    for r in rows(source):
        key = r["n"],r["i"],r["theta"],r["k"]
        check(key not in channels,"Duplicate channel")
        channels[key] = r
    samples = []
    response = iter(rows(probe/"response.csv"))
    neighbours = iter(rows(probe/"adjacent.csv"))
    with (probe/"matrix.csv").open() as f:
        matrix = csv.reader(f)
        for n in counts:
            trial = window/f"bins-{n}"
            result, = solution(root,trial,start,start+1,n)
            steps = list(records(trial/"steps.csv"))
            check(len(steps)==result["accepted"]==n,"Missing substeps")
            for i,step in enumerate(steps,1):
                for prefix,frac,t in (("tr-only",GAMMA,.5),("step",C2,1.)):
                    _,_,state = read(trial/f"{prefix}-{start+i}.h5",precise=True)
                    fields = {k:channels[n,i,t,k] for k in shells}
                    for k,r in fields.items():
                        validate_stage(r,state,k,n,i,t,frac*float(step["dt_s"]))
                    samples.extend(stage(matrix,response,neighbours,fields,state,n,i,t,shells))
        check(all(next(stream,None) is None for stream in (matrix,response,neighbours)),"Extra samples")
    overview = [summarize(samples,channels,n,k) for n in counts for k in shells]
    out.mkdir()
    save(out/"stages.csv",samples)
    save(out/"conditioning.csv",overview)


if __name__=="__main__":
    root,window,source,probe,out = map(Path,sys.argv[1:6])
    start,first,last,*counts = map(int,sys.argv[6:])
    audit(root,window,source,probe,out,start,range(first,last+1),counts)
