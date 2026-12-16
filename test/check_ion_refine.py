"""Check the local Newton replay against its parent at equal durations."""
from collections import Counter
import math
from pathlib import Path
import sys

from check_ion_trbdf2 import (B, GAMMA, SPECIES, indexed, internal, numeric,
                             rows, save, solved, state)

C2 = (1-GAMMA)/(2-GAMMA)
PARTS = (1, 2, 4, 8, 16)


def compare(left, right, base):
    # Normalize each change to its elemental budget. The free electron
    # count is per H nucleus. Retain relative trace differences as well.
    def change(k):
        return abs(left[k]-right[k])
    return dict(hydrogen=max(change(k)*weight for k,weight in
                             (("nH",1),("nHp",1),("nH2",2),("nHm",1),("nH2p",2),("nHD",1)))/base["nH_tot"],
                electrons=change("ne")/base["nH_tot"],
                helium=max(change(k) for k in ("nHe","nHep","nHepp"))/base["nHe_tot"],
                deuterium=max(change(k) for k in ("nD","nDp","nHD"))/base["nD_tot"],
                relative=max(change(k)/right[k] for k in SPECIES))


def clocks_test(folder, out, cases, worst):
    stages = indexed(folder/"stages.csv", "step","k","method","N","i","phase")
    inside = indexed(folder/"internal.csv", "step","k","method","N","i")
    rejects = indexed(folder/"rejected.csv", "step","k","method","N")
    table = []
    for key in sorted(worst):
        base = numeric(cases[key], ("row","status"))
        completed = {}
        for n in (2**i for i in range(10)):
            for method in ("be","tr"):
                z = state(base)
                prefix = (*key,method,str(n))
                failed = rejects.pop(prefix,None)
                if failed:
                    assert method == "tr" and 1 <= int(failed["i"]) <= n
                for i in range(1,n+1):
                    idx = (*prefix,str(i))
                    stop = failed and int(failed["i"]) == i
                    if stop and failed["reason"] == "midpoint":
                        break
                    if method == "tr":
                        mid = solved(stages.pop((*idx,"midpoint")),base)
                        inter = internal(z,mid,inside.pop(idx),base)
                        bad = [k for k,v in inter.items() if v <= 0]
                        if stop:
                            assert failed["reason"] == ("nonpositive" if bad else "endpoint")
                            break
                        assert not bad
                    z = solved(stages.pop((*idx,"endpoint")),base)
                else:
                    assert not failed
                    completed[method,n] = z
        for n in (2**i for i in range(10)):
            for method in ("be","tr"):
                result = completed.get((method,n))
                def relative(species,target):
                    if result is None or target is None:
                        return ""
                    return abs(result[species]-target[species])/target[species]
                fine = completed.get((method,2*n))
                other = completed.get(("tr",n)) if method == "be" else None
                table.append(dict(step=key[0],k=key[1],method=method,N=n,
                                  resolved=int(result is not None),
                                  electrons=relative("ne",fine),He1=relative("nHep",fine),
                                  He2=relative("nHepp",fine),cross_e=relative("ne",other),
                                  cross_He1=relative("nHep",other),cross_He2=relative("nHepp",other)))
    assert not (stages or inside or rejects)
    save(out/"steps.csv",table)


def verify(parent, cells, folder, detailed, out):
    old = indexed(cells, "step", "k")
    cases = indexed(folder/"cases.csv", "step", "k")
    assert cases.keys() == {key for key,r in old.items() if r["status"] != "resolved"}
    def subset(name, *extra):
        return {key:r for key,r in indexed(parent/name, "step", "k", *extra).items()
                if key[:2] in cases}
    starts = subset("initial.csv")
    original = subset("original.csv")
    previous = subset("stages.csv", "phase")
    clocks = indexed(parent/"sources.csv", "step")
    stages = indexed(folder/"stages.csv", "step", "k", "N", "i")
    inside = indexed(folder/"internal.csv", "step", "k")
    supply = indexed(folder/"supply.csv", "step", "k", "N")
    assert not (folder/"failed.csv").exists()
    changes, ratios, counts = [], [], Counter()
    extremes = {}
    for key, case in cases.items():
        base = numeric(case, ("row","status"))
        initial = state(base)
        setup = old[key]["status"] == "setup"
        label = "zero" if setup else "steady"
        if setup:
            assert initial["nHm"] == initial["nH2p"] == 0
            assert all(base[k] == float(v) for k,v in original[key].items() if k != "T")
        else:
            assert all(base[k] == float(starts[key][k]) for k in base)
        def read(n, i, phase):
            r = stages.pop((*key,str(n),str(i)))
            assert r["phase"] == phase
            prior = phase if n == 0 else f"be{n}_{i}"
            saved = previous.pop((*key,prior), None)
            if saved:
                assert r["retried"] == "false"
                assert all(r[k] == v for k,v in saved.items() if k != "phase")
            elif not setup and (n in (1,2,4) and i == 1 or phase == "midpoint"):
                assert r["retried"] == "true"
            return solved(r, base)
        mid = read(0,1,"midpoint")
        z = internal(initial, mid, inside.pop(key), base)
        bad = [k for k,v in z.items() if v <= 0]
        status = case["status"]
        assert (status == "nonpositive") == bool(bad)
        assert (status == "endpoint") == bool(case["row"])
        endpoint = read(0,2,"endpoint") if status == "resolved" else None
        counts[old[key]["status"], status] += 1
        last = None
        for n in PARTS:
            for i in range(1,n+1):
                current = read(n,i,"be")
            identity = dict(step=key[0], k=key[1], start=label)
            if last:
                changes.append(dict(**identity, comparison=f"{n//2}-{n}", **compare(last,current,base)))
            if n == 16 and not setup:
                for k in ("ne","nHep","nHepp"):
                    score = abs(last[k]-current[k])/current[k]
                    if k not in extremes or score > extremes[k][0]:
                        extremes[k] = score, key
            last = current
            if status == "endpoint":
                s = numeric(supply.pop((*key,str(n))))
                assert s["dt"] == C2*float(clocks[key[:1]]["dt"])
                history = {k:v+B*(v-initial[k]) for k,v in z.items()}
                assert s["j"] == history["nHepp"] and s["dp"] == history["nDp"]
                assert s["p"] == history["nHp"]+history["nH2p"]
                assert min(s["positive"],s["helium"],s["isolated"]) >= 0
                if s["j"] < 0:
                    assert s["p"]+s["dp"] > 0
                    target, rate, deficit, isolated = "He2", s["helium"], -s["j"], ""
                else:
                    assert s["p"] < 0 and s["dp"] < 0
                    target, rate, deficit = "H+D", s["positive"], -s["p"]-s["dp"]
                    isolated = s["dt"]*s["isolated"]/(-s["p"])
                ratios.append(dict(**identity, N=n, target=target, deficit=deficit,
                                   supply=s["dt"]*rate/deficit, hydrogen_only=isolated))
        if endpoint:
            changes.append(dict(**identity, comparison="TR-16", **compare(endpoint,last,base)))
    assert not (previous or stages or inside or supply)
    print(counts)
    out.mkdir()
    save(out/"comparison.csv",changes)
    save(out/"ratios.csv",ratios)
    summary = []
    for label, comparison in sorted({(r["start"],r["comparison"]) for r in changes}):
        block = [r for r in changes if (r["start"],r["comparison"]) == (label, comparison)]
        summary.append(dict(start=label, comparison=comparison, count=len(block),
                            **{k:max(r[k] for r in block)
                               for k in ("hydrogen","electrons","helium","deuterium","relative")}))
    save(out/"summary.csv",summary)
    worst = {key for _, key in extremes.values()}
    for target in ("H+D","He2"):
        peak = max((x for x in ratios if x["N"] == 16 and x["target"] == target),
                   key=lambda x:x["supply"])
        worst.add((peak["step"],peak["k"]))
    clocks_test(detailed,out,cases,worst)


if __name__ == "__main__":
    verify(*map(Path,sys.argv[1:]))
