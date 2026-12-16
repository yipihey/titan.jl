"""Verify dyadic clock coverage, inventories and integrated gross rates."""
import csv
from contextlib import ExitStack
import math
from pathlib import Path
import sys

from check_ion_refine import C2
from check_ion_trbdf2 import indexed, internal, numeric, solved, state, save


def impact(T, d):
    # Rebuild the electron impact coefficient from critical densities
    # in Titan's h2_kdiss_analytic. Retain the evolving collider densities.
    t = math.log10(max(300., min(T, 30000.))*1.e-4)
    a = 10.**(3.-.416*t-.327*t*t)
    b = 10.**(4.845-1.3*t+1.62*t*t)
    c = 10.**(5.0792*(1.-1.23e-5*(max(100., min(10000., T))-2000.)))
    n = d["nH"]/a+2*d["nH2"]/b+d["nHe"]/c
    f = n/(1.+n)
    high = math.log(1.91e-9)+.136*math.log(T)-53407.1/T
    low = math.log(4.49e-9)+.11*math.log(T)-101858./T
    return d["ne"]*d["nH2"]*math.exp(f*high+(1-f)*low)


RATES = ("impact","ionization","recombination")
QUANTITIES = ("ne","nH2","nHepp","nHm","nH2p",*RATES)


def consume(data, reference, base, key, mode, work, rejection):
    stages, inside = data
    graded = mode.startswith("q")
    if mode.isdigit() or graded:
        steps = int(mode.removeprefix("q"))
        depth = int(math.log2(steps))*(2 if graded else 1)
        stats = dict(attempts=steps,failed=0,inaccurate=0,accepted=steps,deepest=depth)
    else:
        stats = {k:int(work[k]) for k in ("attempts","failed","inaccurate","accepted","deepest")}
        steps = stats["accepted"]
    assert steps > 0 and steps+stats["failed"] <= stats["attempts"]
    rates = {k:[] for k in RATES}
    z = state(base)
    offset = 0.
    widths = []
    for i in range(steps):
        if rejection and int(rejection["i"]) == i+1:
            assert graded and offset == float(rejection["offset"]) == (i/steps)**2
            assert offset+float(rejection["width"]) == ((i+1)/steps)**2
            assert rejection["reason"] in ("midpoint","endpoint","nonpositive")
            assert bool(rejection["bad"]) == (rejection["reason"] == "nonpositive")
            return None
        mid, end, inter = next(stages), next(stages), next(inside)
        w = float(mid["width"])
        assert 0 < w <= 1
        if graded:
            assert offset == (i/steps)**2 and offset+w == ((i+1)/steps)**2
        else:
            assert math.frexp(w)[0] == .5 and offset % w == 0.
        for r in (mid,end,inter):
            assert (r["step"], r["k"], r["mode"],float(r["offset"]),float(r["width"])) == (*key,mode,offset,w)
        if mode.isdigit():
            assert w == 1./steps
        for r, phase in ((mid,"midpoint"),(end,"endpoint")):
            assert r["phase"] == phase
            d = solved(r,base)
            if mode == "512":
                prior = reference.pop((*key,mode,"tr",str(i+1),phase))
                assert all(v == r[name] for name,v in prior.items() if name in r)
            if phase == "midpoint":
                reconstructed = internal(z,d,inter,base)
                assert min(reconstructed.values()) > 0
            else:
                z = d
            assert math.isclose(float(r["impact"]),impact(base["T"],d),rel_tol=128*math.ulp(1.))
            assert all(0 < float(r[k]) < math.inf for k in RATES)
        for k in rates:
            rates[k].append(w*((1-C2)*float(mid[k])+C2*float(end[k])))
        offset += w
        widths.append(w)
    assert rejection is None and offset == 1. and min(widths) == 2.**-stats["deepest"]
    return dict(step=key[0],k=key[1],mode=mode,**stats,first=widths[0],last=widths[-1],
                **{k:z[k] for k in QUANTITIES if k in z},
                **{k:math.fsum(v)*float(work["dt"]) for k,v in rates.items()})


def verify(parent, folder, graded, strict, out):
    starts = indexed(parent/"refined2/cases.csv","step","k")
    inputs = indexed(parent/"candidate/original.csv","step","k")
    times = indexed(parent/"candidate/sources.csv","step")
    reference = {k:r for k,r in indexed(parent/"refstep/stages.csv","step","k","N","method","i","phase").items()
                 if k[2:4] == ("512","tr")}
    work = indexed(folder/"work.csv","step","k","mode")
    work.update(indexed(strict/"work.csv","step","k","mode"))
    rejects = indexed(graded/"rejected.csv","step","k","mode")
    keys = list(dict.fromkeys(k[:2] for k in work))
    modes = ("nothing","0.0001","1.0e-6","1.0e-8","relative0.0001","relative1.0e-6")
    summary, differences = [], []
    with ExitStack() as stack:
        def records(path):
            return tuple(csv.DictReader(stack.enter_context((path/name).open()))
                         for name in ("stages.csv","internal.csv"))
        data, fixed, relative = records(folder), records(graded), records(strict)
        for key in keys:
            rows = {}
            base = numeric(starts[key], ("status","row"))
            info = work[(*key,"nothing")]
            base["T"] = float(info["T"])
            assert base["T"] == float(inputs[key]["T"])
            assert float(info["dt"]) == float(times[key[:1]]["dt"])
            for mode in ("512","2048",*modes,*(f"q{2**i}" for i in range(6,13))):
                w = work.pop((*key,mode)) if mode in modes else info
                assert (w["T"],w["dt"]) == (info["T"],info["dt"])
                source = fixed if mode.startswith("q") else relative if mode.startswith("relative") else data
                result = consume(source,reference,base,key,mode,w,rejects.pop((*key,mode),None))
                if result is not None:
                    rows[mode] = result
                    summary.append(result)
            for mode, result in rows.items():
                if mode == "q4096":
                    continue
                target = rows["q4096"]
                differences.append(dict(step=key[0],k=key[1],mode=mode,
                    **{k:abs(result[k]-target[k])/target[k] for k in QUANTITIES}))
        assert all(next(it,None) is None for it in (*data,*fixed,*relative))
    assert not work and not reference and not rejects
    out.mkdir()
    save(out/"summary.csv",summary)
    save(out/"differences.csv",differences)


if __name__ == "__main__":
    verify(*map(Path,sys.argv[1:]))
