"""Independent ideal-gas HD exchange benchmarks and fixed-temperature sensitivities."""
import math
from pathlib import Path
import sys

from cloud_boundary_work import records
from compare_projection_window import save
from hd_join_balance import check as kinetic_ratios
from hd_partition import partitions, ratios

R = 8.31446261815324  # J mol^-1 K^-1, exact SI N_A k_B rounded to binary64


def janaf(row):
    """D + H2 -> H + HD, with the same standard pressure on both sides."""
    def reaction(key):
        return math.fsum(sign*float(row[species+"_"+key])
                         for species,sign in (("H",1),("HD",1),("D",-1),("H2",-1)))
    t = float(row["T_K"])
    logk = reaction("logK")
    delta = 1000*reaction("G")
    # Three nonzero tabulated entries, rounded to 0.001 kJ/mol
    # or 0.001 dex. H2 is the exact zero reference for both columns.
    assert float(row["H2_G"])==float(row["H2_logK"])==0
    scale = R*t*math.log(10)
    rounding = 3*(0.0005 + 0.5/scale)
    if not abs(logk+delta/scale)<=rounding:
        raise ValueError("Inconsistent JANAF columns")
    return t,delta,logk


def benchmark(source, archive):
    rates = {r["T_K"]:r for r in kinetic_ratios(archive)}
    for row in records(source):
        t,delta,logk = janaf(row)
        points = rates[t]
        reference = math.exp(-delta/(R*t))
        yield dict(T_K=t,dG_J_mol=delta,logK=logk,K_G=reference,K_log=10**logk,
                   thermal=points["thermal"],exchange=points["intersection_ratio"],
                   associations=points["binding"],eos=points["eos"],
                   thermal_over_G=points["thermal"]/reference,
                   exchange_over_G=points["intersection_ratio"]/reference,
                   associations_over_G=points["binding"]/reference,
                   eos_over_G=points["eos"]/reference)


def extent(K,H,D,H2,HD):
    """Forward progress in molecules/cm³ for an isolated exchange at fixed T,V."""
    if not all(0<x<math.inf for x in (K,H,D,H2,HD)):
        raise ValueError("Need finite positive species densities and equilibrium ratio")
    def residual(q):
        return (HD+q)*(H+q)-K*(D-q)*(H2-q)
    # The residual increases strictly in the physical interval. Stop
    # at adjacent representable extents, or an exactly balanced product.
    lo,hi = -min(HD,H),min(D,H2)
    while True:
        mid = hi/2+lo/2
        if mid==lo or mid==hi:
            return min((lo,hi),key=lambda x:abs(residual(x)))
        f = residual(mid)
        if not math.isfinite(f):
            raise ValueError("Exchange products out of range")
        if not f:
            return mid
        if f<0:
            lo = mid
        else:
            hi = mid


def projected(source, archive):
    table = partitions(archive)
    for row in records(source):
        v = {k:float(x) for k,x in row.items()}
        H,D,H2,HD = (v[k] for k in ("nH","nD","nH2","nHD"))
        _,_,thermal = ratios(table,v["T"])
        Q = (H/H2)*(HD/D)
        for method,K in (("kinetic",v["fitted"]),("thermal",thermal)):
            q = extent(K,H,D,H2,HD)
            # For the recorded states all four densities remain well
            # resolved. Verify concentrations and invariants independently.
            a,b,c,d = H+q,D-q,H2-q,HD+q
            assert min(a,b,c,d)>0
            for left,right in ((a+2*c+d,H+2*H2+HD),(b+d,D+HD),(c+d,H2+HD)):
                assert abs(left-right)<=2*math.ulp(right)
            assert abs((a/c)*(d/b)-K)<=8*math.ulp(K)
            yield dict(step=int(v["step"]),T_K=v["T"],model=method,Q=Q,K=K,
                       Q_over_K=Q/K,extent_cm3=q,initial_xH2=2*H2/v["nH_tot"],
                       initial_xHD=HD/v["nD_tot"],delta_xHD=q/v["nD_tot"],
                       delta_xH2=-2*q/v["nH_tot"])


if __name__=="__main__":
    if not __debug__:
        raise ValueError("Enable assertions")
    source,archive,cycle,out = map(Path,sys.argv[1:])
    out.mkdir()
    save(out/"thermal.csv",benchmark(source,archive))
    save(out/"equilibrium.csv",projected(cycle,archive))
