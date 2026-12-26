"""Conditional H+ and D+ increments using the conserved charge combination.

Run with one or more ions.csv files from graded_ions.jl. The atom coefficients,
molecules, temperature, density, radiation and transport remain prescribed.
"""
import csv
from decimal import Decimal, localcontext
from math import sqrt, ulp
from pathlib import Path
import sys

from central_h2_budget import B


def sources(r, hp, dp):
    n, ratio, h2, hd = r["nH_tot"], r["d_over_h"], r["h2"], r["xHD"]
    h, d = 1-hp-h2-ratio*hd, 1-dp-hd
    atomic_h = r["ion"]*h - r["rec"]*hp
    atomic_d = r["ion"]*d - r["rec"]*dp
    cx = n*(r["k50"]*d*hp - r["k51"]*dp*h)
    fr = n*(r["k52"]*dp*h2/2 - r["k53"]*hd*hp)
    return atomic_h-ratio*(cx-fr), atomic_d+cx-fr


def stage(r, history):
    """Solve the two conservative rows at fixed coefficients, without iteration."""
    ratio, n, hd, h2 = r["d_over_h"], r["nH_tot"], r["xHD"], r["h2"]
    ion, rec, theta = r["ion"], r["rec"], r["theta"]
    lam = r["h"]*r["eval_mass"]/r["mass"]
    pred = [(m+r["h"]*r["flux_"+j])/r["mass"] for j, m in zip("HD", history)]
    a, b = [theta*p+(1-theta)*r["old_"+j] for p, j in zip(pred, "HD")]
    # Both elements use the same ionization and recombination coefficients.
    # Charge exchange and fractionation cancel in Q = hp + ratio*dp.
    U = 1-h2-ratio*hd
    V = 1-hd
    tau = theta*lam
    # At fixed Q, hp = Q - ratio*dp. The D+ derivative decreases the
    # source throughout the physical domain. Use the positive-slope
    # root of the storage residual, rationalized to avoid subtraction.
    k50, k51, k52, k53 = (r["k"+str(j)] for j in range(50, 54))
    decimal = isinstance(n, Decimal)

    def root(storage):
        Q = (storage*(a+ratio*b) + ion*(U+ratio*V))/(storage+ion+rec)
        gain = ion*V + n*Q*(k50*V+k53*hd)
        loss = ion+rec + n*(k50*(Q+ratio*V)+k51*(U-Q)+k52*h2/2+k53*hd*ratio)
        A = ratio*n*(k51-k50)
        L = storage+loss
        C = storage*b+gain
        disc = L*L+4*A*C
        dp = 2*C/(L+(disc.sqrt() if decimal else sqrt(disc)))
        hp = Q-ratio*dp
        if not (0 < hp < U and 0 < dp < V and L+2*A*dp > 0):
            raise ValueError("Root outside physical branch")
        return hp, dp

    hp, dp = root(1/tau)
    zero = root(0)
    out = [p+(x-y)/theta for p, x, y in zip(pred, (hp, dp), (a, b))]
    if not (0 < out[0] < U and 0 < out[1] < V):
        raise ValueError("Stage leaves composition simplex")
    result = {}
    at_saved = sources(r, r["hp"], r["xDp"])
    for j, x, y, p, rate, saved_rate, eq in zip("HD", out, (hp,dp), pred,
                                                sources(r,hp,dp), at_saved, zero):
        q = x-p
        spacing = ulp(float(r["end_"+j]))
        if decimal:
            spacing = Decimal(spacing)
        original = (r["old_mass"]*r["old_"+j]+r["h"]*r["flux_"+j])/r["mass"]
        result.update({j: x, "q_"+j: q, "error_"+j: q-lam*rate,
                       "zero_distance_"+j: (y-eq)/spacing,
                       "shift_"+j: (x-r["end_"+j])/spacing,
                       "raw_"+j: lam*r[j], "recomputed_"+j: lam*saved_rate,
                       "required_"+j: r["end_"+j]-original})
    result["atomic_gap"] = lam*(r["net"]/n -
        (ion*(U-r["hp"]) - rec*r["hp"]))
    result["relax"] = tau*(ion+rec)
    return result


def solve_pair(pair, digits):
    """Use binary64 for digits=0, otherwise decimal with exact binary inputs."""
    with localcontext() as ctx:
        if digits:
            ctx.prec = digits
            tr, end = pair
        else:
            tr, end = ({k:float(v) for k,v in r.items()} for r in pair)
        initial = [tr["old_mass"]*tr["old_"+j] for j in "HD"]
        first = stage(tr, initial)
        mid = [tr["mass"]*first[j] for j in "HD"]
        weight = Decimal(B) if digits else B
        history = [m+weight*(m-m0) for m, m0 in zip(mid,initial)]
        return first, stage(end,history)


def pairs(path):
    groups = {}
    with Path(path).open() as stream:
        for row in csv.DictReader(stream):
            key = tuple(int(row[k]) for k in ("nz","step","bins","bin","k"))
            group = groups.setdefault(key, {})
            theta = float(row["theta"])
            if theta in group or theta not in (0.5,1.0):
                raise ValueError("Unexpected stage")
            group[theta] = {k: Decimal(float(v)) for k,v in row.items()}
    for key, group in groups.items():
        yield key, (group[0.5],group[1.])


def report(paths):
    writer = None
    for path in paths:
        for key, pair in pairs(path):
            for digits in (0,48,80):
                for r, result in zip(pair,solve_pair(pair,digits)):
                    if writer is None:
                        writer = csv.writer(sys.stdout, lineterminator="\n")
                        writer.writerow(("nz","step","bins","bin","k","digits","theta",*result))
                    writer.writerow((*key,digits,float(r["theta"]),*map(float,result.values())))


if __name__ == "__main__":
    report(sys.argv[1:])
