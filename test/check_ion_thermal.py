"""Audit both reaction stages, internal states and local pressure responses."""
import csv
import math
from pathlib import Path
import sys

from check_ion_adaptive import C2, impact, RATES
from check_ion_trbdf2 import EPS, indexed, internal, numeric, save, solved, state
from check_lw_dose import BASE
from cloud_dissociation import KB

ROOT = Path(__file__).resolve().parents[1]/"docs/verification/primordial-cell"
CLOUD = BASE/"transition/mixed/early292"
MODES = ("nothing","0.0001","1.0e-6")


def interval(streams, work, base):
    stages, inside = streams
    key = tuple(work[k] for k in ("step","k","mode"))
    total = {k:[] for k in (*RATES,"pressure")}
    z = state(base)
    t = 0.
    residual = discrepancy = 0.
    low, high = base["T"], base["T"]
    narrowest = 1.
    for _ in range(int(work["accepted"])):
        mid, end, inter = next(stages), next(stages), next(inside)
        width = float(mid["width"])
        assert 0 < width <= 1 and math.frexp(width)[0] == .5 and t%width == 0.
        narrowest = min(narrowest,width)
        for row in (mid,end,inter):
            assert tuple(row[k] for k in ("step","k","mode")) == key
            assert (float(row["offset"]),float(row["width"])) == (t,width)
            temp,u,p = (float(row[k]) for k in ("T","energy","pressure"))
            assert 0 < p < math.inf and 0 < temp < math.inf
            low, high = min(low,temp),max(high,temp)
            defect = abs(u-base["energy"])*base["rho"]/(base["nH_tot"]*KB*base["T"])
            if row is inter:
                left,right = float(row["lower"]),float(row["upper"])
                assert left <= base["energy"] <= right
                assert abs(u-base["energy"]) == min(base["energy"]-left,right-base["energy"])
                discrepancy = max(discrepancy,defect)
            else:
                assert defect <= 64*EPS
                residual = max(residual,defect)
                assert math.isclose(float(row["impact"]),impact(temp,state(row)),rel_tol=128*EPS)
        assert mid["phase"] == "midpoint" and end["phase"] == "endpoint"
        physical = internal(z,solved(mid,base),inter,base)
        assert min(physical.values()) > 0
        z = solved(end,base)
        for k in total:
            total[k].append(width*((1-C2)*float(mid[k])+C2*float(end[k])))
        t += width
    assert t == 1. and narrowest == 2.**-int(work["deepest"])
    return dict(**work,T0=base["T"],T=float(end["T"]),low=low,high=high,
                p0=base["pressure"],p=float(end["pressure"]),mean=math.fsum(total["pressure"]),
                energy_error=residual,internal_error=discrepancy,min_dt=narrowest*base["dt"],
                **{k:z[k] for k in ("ne","nH2","nH2p")},
                **{k:math.fsum(total[k])*base["dt"] for k in RATES})


def first_face(faces, rows):
    for n in map(str,range(279,293)):
        f=numeric(faces[n,"1"])
        modes = (*MODES,"arithmetic")
        if n in ("279","292"):
            modes += tuple("internal_"+m for m in MODES[1:])
        for mode in modes:
            left,right = (rows[n,k,mode] for k in ("1","2"))
            assert f["p"] == left["p0"] and f["p_right"] == right["p0"]
            def gradient(key):
                area=4*math.pi*f["radius_cm"]*f["radius_cm"]
                return area*((left[key]+f["pt"])-(right[key]+f["pt_right"]))/f["dual_g"]
            assert gradient("p0") == f["pressure"]
            def response(key):
                return f["du_dt"]+(gradient(key)-gradient("p0"))
            yield dict(step=n,mode=mode,original=f["du_dt"],gravity=f["gravity"],
                       endpoint=response("p"),mean=response("mean"),ratio=gradient("p")/(-f["gravity"]))


def audit_scan(folder, starts):
    root = folder/"scan"
    missing = indexed(root/"failed.csv","step","k","level")
    recon = indexed(root/"reconstruction.csv","step","k","level")
    direct = indexed(root/"direct.csv","step","k","level","N")
    output = []
    for n in ("279","292"):
        for k in ("1","2"):
            base = numeric(starts[n,k])
            for level in range(0,81,2):
                key = (n,k,str(level))
                dt = math.ldexp(base["dt"],-level)
                if key in missing:
                    row = missing.pop(key)
                    assert row["reason"] == "nonpositive" and float(row["dt"]) == dt
                    continue
                r = numeric(recon.pop(key))
                assert r["dt"] == dt and r["lower"] <= base["energy"] <= r["upper"]
                assert min(r[x] for x in ("T","pressure","mp","Tmid","Tend")) > 0
                temperatures = []
                for N in (1,8,16):
                    row = direct.pop((*key,str(N)))
                    assert float(row["dt"]) == dt
                    if row["phase"] != "resolved":
                        assert 1 <= int(row["failed"]) <= N and not row["T"]
                        temperatures.append("")
                    else:
                        assert min(float(row[x]) for x in ("T","p","mp")) > 0
                        temperatures.append(float(row["T"]))
                output.append(dict(step=n,k=k,level=level,dt=dt,Tinternal=r["T"],Tmid=r["Tmid"],
                                   Tend=r["Tend"],T1=temperatures[0],T8=temperatures[1],T16=temperatures[2]))
    assert not (missing or recon or direct)
    return output


def audit_midpoint(folder, starts, states):
    root = folder/"arithmetic"
    stages = indexed(root/"stages.csv","step","k","phase")
    inside = indexed(root/"internal.csv","step","k")
    table = indexed(root/"pressures.csv","step","k")
    for key,r in table.items():
        base = numeric(starts[key])
        mid = solved(stages.pop((*key,"midpoint")),base)
        solved(stages.pop((*key,"endpoint")),base)
        raw = inside.pop(key)
        z = internal(state(base),mid,raw,base)
        assert min(z.values()) > 0
        assert abs(float(raw["energy"])-base["energy"])*base["rho"]/(base["nH_tot"]*KB*base["T"]) <= 64*EPS
        assert float(r["Tmid"]) == (float(raw["Tgamma"])+base["T"])/2
        assert float(r["pmid"]) == (float(raw["pressure"])+base["pressure"])/2
        assert float(r["T0"]) == base["T"] and float(r["p0"]) == base["pressure"]
        p = float(r["pend"])
        states[(*key,"arithmetic")] = dict(p0=base["pressure"],p=p,
            mean=(1-C2)*float(r["pmid"])+C2*p)
    assert len(table)==28 and not stages and not inside

def audit_inside(folder, starts, data):
    root = folder/"inside"
    subset = indexed(root/"start.csv","step","k")
    work = indexed(root/"work.csv","step","k","mode")
    assert len(subset) == 9
    with (root/"stages.csv").open() as sf, (root/"internal.csv").open() as inf:
        streams = csv.DictReader(sf), csv.DictReader(inf)
        for key, start in subset.items():
            assert starts[key] == start
            for mode in MODES[1:]:
                idx = (*key,mode)
                r = interval(streams,work.pop(idx),numeric(start))
                r["mode"] = "internal_"+mode
                data[(*key,r["mode"])] = r
        assert not work and all(next(it,None) is None for it in streams)


def check(parent, root, out):
    folder = root/"energy"
    initial = indexed(parent/"refined2/cases.csv","step","k")
    fixed = indexed(ROOT/"stages/refinement/adaptive/summary.csv","step","k","mode")
    targets = indexed(CLOUD/"ions/equilibrium/targets.csv","step","k")
    faces = indexed(CLOUD/"support/faces.csv","step","face")
    starts = indexed(folder/"start.csv","step","k")
    work = indexed(folder/"work.csv","step","k","mode")
    data, coupling = {}, []
    assert len(starts) == 33
    with (folder/"stages.csv").open() as sf, (folder/"internal.csv").open() as inf:
        streams = csv.DictReader(sf),csv.DictReader(inf)
        for key, entry in starts.items():
            base = numeric(entry)
            hot = int(key[1]) <= 2 and int(key[0]) >= 279
            if hot:
                original = numeric(targets[key], ("checkpoint",))
                for k in ("T","rho","nn","nH_tot","nH2","nH","ne","nHp","nHe","nHep","nHepp","nD","nDp","nHD"):
                    assert base[k] == original[k]
                assert (base["energy"],base["pressure"]) == (original["u"],original["p"])
                assert base["nHm"] == base["nH2p"] == 0
            else:
                assert state(entry) == state(initial[key])
            for mode in MODES:
                idx = (*key,mode)
                r = data[idx] = interval(streams,work.pop(idx),base)
                if not hot:
                    control = fixed[idx]
                    coupling.append(dict(step=key[0],k=key[1],mode=mode,
                                dT=r["T"]-base["T"],dp=(r["p"]-r["p0"])/r["p0"],
                                **{k:(r[k]-float(control[k]))/float(control[k]) for k in ("ne","nH2",*RATES)}))
        assert not work and all(next(it,None) is None for it in streams)
    audit_inside(root,starts,data)
    out.mkdir()
    save(out/"states.csv",list(data.values()))
    save(out/"cool.csv",coupling)
    audit_midpoint(root,starts,data)
    save(out/"forces.csv",list(first_face(faces,data)))
    save(out/"scan.csv",audit_scan(root,starts))


if __name__ == "__main__":
    check(*map(Path,sys.argv[1:]))
