"""Check continuum absorption, radiation impulse and timing on the Run 104 mesh."""
from math import fsum, isfinite, pi
from pathlib import Path
import sys

from check_hot_background import C
from check_optical_transport import DAY, INNER, OUTER, SUN, crossing, medium, snapshots
from cloud_ledger_balance import consistent
from cloud_spectrum import check
from compare_projection_window import save
from optical_packets import Layer, budgets, composite, nodes, transmitted
from optical_transport import Linear, QUAD, retarded
from verification_csv import records


def extract(path):
    for row in records(path):
        yield {k:row[k] for k in ("step","k","absorption_s","emitted","momentum_opacity",
                                   "dm","u","inner_u","inner_opacity")}


def assemble(blocks,rates):
    incoming,shells = medium(blocks)
    gas = iter(records(rates))
    for block in blocks:
        for previous,r,cell in zip(block[:-1],block[1:],shells,strict=True):
            values = {k:float(x) for k,x in next(gas).items()}
            check((values["step"],values["k"])==(r["step"],r["k"]) and
                  all(map(isfinite,values.values())),"Unmatched material data")
            r.update(values)
            check(r["emitted"]>=0 and r["dm"]>0,"Invalid material state")
            if previous["k"]!=INNER:
                check((previous["u"],previous["momentum_opacity"])==
                      (r["inner_u"],r["inner_opacity"]),"Discontinuous face")
            # Independently reconstruct both signed powers from the
            # archived coefficients. Count products, divisions, sums
            # and the rounding of E when omitting its stored low word.
            heat = r["absorption_s"]*cell.volume*r["E"]
            force = r["dm"]/(8*pi*C)*fsum((
                r["momentum_opacity"]*r["u"]*r["luminosity"]/r["r"]**2,
                r["inner_opacity"]*r["inner_u"]*previous["luminosity"]/previous["r"]**2))
            consistent(r["continuum"],r["emitted"]-heat,abs(heat)+r["emitted"],10)
            consistent(r["work"],-force,abs(force),16)
    check(next(gas,None) is None,"Extra material samples")
    layers = []
    for j,cell in enumerate(shells,1):
        def interp(f):
            return Linear(incoming.t,[f(b[j]) for b in blocks])
        source = interp(lambda r:fsum(r[key] for key in ("emitted","line","work","motion")))
        layers.append(Layer(cell.inner,cell.outer,cell.speed,source,cell.initial,
                            interp(lambda r:r["absorption_s"]),interp(lambda r:r["momentum_opacity"])))
    return incoming,shells,layers


def product(a,b,start):
    # Both factors are linear in time in each recorded interval.
    return fsum(w*a(t)*b(t) for x,y in zip(a.t[start:],a.t[start+1:])
                for t,w in nodes(x,y,QUAD))


def compare(samples,rates,out):
    blocks = snapshots(samples)
    incoming,shells,layers = assemble(blocks,rates)
    start = 1880-int(blocks[0][0]["step"])
    begin,end = incoming.t[start],incoming.t[-1]
    coarse = list(budgets(incoming,layers,begin,end))
    fine = list(budgets(incoming,layers,begin,end,composite(2)))
    curves,summary = [],[]
    for i,(cell,b,c) in enumerate(zip(layers,fine,coarse,strict=True),1):
        face = INNER+i
        area = 4*pi*cell.outer**2
        stored = Linear(incoming.t,[block[i]["E"]*cell.volume for block in blocks])
        power = Linear(incoming.t,[block[i]["luminosity"] for block in blocks])
        # Momentum opacity times comoving flux over c gives acceleration.
        native_kick = product(power,cell.opacity,start)/(area*C)
        b["kick"] = b.pop("weighted")/(area*C)
        b["native_kick"] = native_kick
        b["native_absorbed"] = product(stored,cell.removal,start)
        # With fixed outer luminosity, constant r²E gives U = L Δr/v.
        # Compare this storage estimate at the recorded powers only.
        b["geometry"] = area*(cell.outer-cell.inner)/cell.volume
        b["radial_estimate"] = b["geometry"]*b["native_absorbed"]
        b["native_outgoing"] = power.integral(end)-power.integral(begin)
        b["coarse_residual"] = c["residual"]
        b["delta_outgoing"] = b["outgoing"]-c["outgoing"]
        b["delta_absorbed"] = b["absorbed"]-c["absorbed"]
        b["delta_kick"] = b["kick"]-c["weighted"]/(area*C)
        light = []
        for n,t in enumerate(incoming.t[start:],start):
            frozen = retarded(incoming,shells[:i],t)[1]
            active = transmitted(incoming,layers[:i],t)
            light.append(dict(step=int(blocks[n][0]["step"]),face=face,days=t/DAY,
                              native=power.y[n]/SUN,frozen=frozen/SUN,active=active/SUN))
        if face in (58,62,65):
            curves.extend(light)
        summary.append(dict(face=face,**b,
                            response=max(abs(r["frozen"]-r["active"]) for r in light),
                            **{name+"_days":crossing(light,name,8.) for name in
                               ("native","frozen","active")}))
    check(len(summary)==OUTER-INNER,"Incomplete material interval")
    out.mkdir()
    save(out/"budget.csv",summary)
    save(out/"light.csv",curves)


if __name__=="__main__":
    samples,rates,out = map(Path,sys.argv[1:4])
    if len(sys.argv)>4:
        save(rates,extract(Path(sys.argv[4])))
    compare(samples,rates,out)
