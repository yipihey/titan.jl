"""Offline optically thin HD rotational balance at fixed central gas states.

Usage: cloud_hd_levels.py spectrum.csv c003501.cat frigus.whl
Rates are per molecule in erg/s. No tables or code are installed.
"""
from bisect import bisect_left
import csv
from hashlib import sha256
import math
from pathlib import Path
import sys
from zipfile import ZipFile

from cloud_hd_spectrum import K, ladder, lte, records

WHEEL = "ce7c8c93e548e9fed3d440d0814810f61ba2602476607e47ff9abd139fcaf863"
BATH = 54.5 # Run 57 outer boundary, K


def tables(path):
    if sha256(path.read_bytes()).hexdigest()!=WHEEL:
        raise ValueError("Expected the FRIGUS 4.0.1 wheel")
    with ZipFile(path) as z:
        base = "frigus-4.0.1.data/data/data/lipovka/"
        rows = z.read(base+"Rates_H_HD.dat").decode("ascii").replace("D-","e-").splitlines()
        emission = z.read(base+"hd_einstein_coeffs.dat").decode("ascii").splitlines()
    data = {}
    # Columns are initial J, rows final J. Keep only downward rates,
    # in cm^3/s. The diagonal is elastic and plays no role here.
    for i,line in enumerate(rows[12:],12):
        if len(line.split())!=1:
            continue
        matrix = [list(map(float,row.split())) for row in rows[i+2:i+12]]
        if len(matrix)!=10 or any(len(r)!=10 for r in matrix):
            raise ValueError("Wrong number of levels")
        data[float(line)] = {(j,k):matrix[k][j] for j in range(1,10) for k in range(j)}
    if list(data)!=list(range(100,2001,20)):
        raise ValueError("Unexpected collision grid")
    old = [float(row.split()[-1]) for row in emission if row and not row.startswith("#")]
    if len(old)!=9:
        raise ValueError("Missing spontaneous rates")
    return data, old


def downward(data,T):
    grid = list(data)
    if not grid[0]<=T<=grid[-1]:
        raise ValueError("No HD-H rates outside the supplied temperature grid")
    b = grid[bisect_left(grid,T)]
    if T==b:
        return data[b]
    a = grid[bisect_left(grid,T)-1]
    w = (T-a)/(b-a)
    return {k:(1-w)*value+w*data[b][k] for k,value in data[a].items()}


def populations(rates):
    """Eliminate highest levels first by redirecting incoming rates on exit.

    rates[i][j] is i -> j in s^-1. Keep off-diagonal rates only.
    Reverse substitution recovers the full statistical equilibrium.
    """
    r = [row.copy() for row in rates]
    n = len(r)
    for k in range(n-1,0,-1):
        leave = math.fsum(r[k][:k])
        if not leave>0:
            raise ValueError("Disconnected level")
        for i in range(k):
            r[i][k] /= leave
            for j in range(k):
                if i!=j:
                    r[i][j] += r[i][k]*r[k][j]
    p = [1.]
    for k in range(1,n):
        p.append(math.fsum(p[i]*r[i][k] for i in range(k)))
    total = math.fsum(p)
    return [x/total for x in p]


def transitions(lines,coeff,T,nH,bath):
    if not (0<T<math.inf and 0<=nH<math.inf and 0<=bath<math.inf):
        raise ValueError("Invalid HD environment")
    levels = [0.]+[r[0] for r in lines]
    g = [1]+[r[1] for r in lines]
    n = len(levels)
    rates = [[0.]*n for _ in levels]
    collisions, radiation = [], []
    for j in range(1,n):
        for i in range(j):
            gap = levels[j]-levels[i]
            down = nH*coeff[j,i]
            up = down*(g[j]/g[i])*math.exp(-gap/T)
            rates[i][j],rates[j][i] = up,down
            collisions.append((i,j,gap,up,down))
        i = j-1
        _,_,gap,A = lines[i]
        photon = math.exp(-gap/bath)/-math.expm1(-gap/bath) if bath else 0.
        up,down = A*photon*g[j]/g[i], A*(1+photon)
        rates[i][j] += up
        rates[j][i] += down
        radiation.append((i,j,gap,up,down))
    return rates,collisions,radiation


def solve(lines,coeff,T,nH,bath):
    rates,collisions,radiation = transitions(lines,coeff,T,nH,bath)
    p = populations(rates)
    def loss(pairs):
        return math.fsum(K*gap*(p[j]*down-p[i]*up) for i,j,gap,up,down in pairs)
    return p,loss(radiation),-loss(collisions)


def limits(lines,coeff,T,nH):
    # In vacuum each excitation out of the ground state radiates
    # its full energy before the next collision in the dilute limit.
    low = math.fsum(K*E*g*math.exp(-E/T)*coeff[j,0]
                    for j,(E,g,_,_) in enumerate(lines,1))
    _,high = lte(lines,T,0.)
    return low, high, 1/(1/(nH*low)+1/high)


def compare(path,cat,wheel):
    data, old = tables(wheel)
    catalog = ladder(cat)
    lines = catalog[:9] # same ten states as the collision data
    alternate = [(*r[:3],A) for r,A in zip(lines,old,strict=True)]
    for index,row in enumerate(records(path),1):
        T,nH = float(row["T_K"]),float(row["nH_cm3"])
        if index!=int(row["step"]):
            raise ValueError("Missing or repeated central state")
        # The spectrum derives this column from the recorded boundary.
        # Require the identical calculation here before using Run 57's bath.
        if lte(catalog,T,BATH)[1]!=float(row["cdms_lte_net"]):
            raise ValueError("Inconsistent HD spectrum or radiation temperature")
        coeff = downward(data,T)
        p,net,kinetic = solve(lines,coeff,T,nH,BATH)
        _,vacuum,_ = solve(lines,coeff,T,nH,0.)
        _,legacy,_ = solve(alternate,coeff,T,nH,BATH)
        _,short,_ = solve(lines[:-1],coeff,T,nH,BATH)
        low, high, bridge = limits(lines,coeff,T,nH)
        yield dict(step=index,**{k:row[k] for k in ("time_s","time_lo_s","T_K","nH_cm3")},
                   p0=p[0],p1=p[1],p2=p[2],p9=p[9],vacuum=vacuum,net=net,kinetic=kinetic,
                   energy_gap_per_net=(net-kinetic)/net,omit_J9_per_net=(short-net)/net,
                   alternate_A_net=legacy,titan_over_net=float(row["titan_net"])/net,
                   titan_emit_over_vacuum=float(row["titan_emit"])/vacuum,
                   lipovka_over_vacuum=float(row["lipovka"])/vacuum,
                   low_erg_cm3_s=low,lte=high,bridge=bridge,bridge_over_vacuum=bridge/vacuum,
                   titan_emit_over_bridge=float(row["titan_emit"])/bridge)


if __name__=="__main__":
    rows = list(compare(*map(Path,sys.argv[1:])))
    writer = csv.DictWriter(sys.stdout,fieldnames=rows[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
