"""Check the actual Run 57 spectrum, CDMS and FRIGUS files, in that order."""
import math
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from cloud_hd_levels import BATH, compare, solve, tables
from cloud_hd_spectrum import K, ladder, lte, records


def check(path,cat,wheel):
    lines = ladder(cat)
    # Partition sums to the precision of e003501.cat.
    for T,Q in ((75,1.5717),(150,2.7050),(225,3.8689),(300,5.0418)):
        assert round(lte(lines,T,0)[0],4)==Q
    assert round(lines[0][-1]*1e8,6)==5.441868
    data,_ = tables(wheel)
    assert (data[100][1,0],data[100][2,0])==(1.5e-11,5.4e-13)
    lines = lines[:9]
    # Check direction against the independently tabulated upward rates.
    # Each of the two printed rates has two significant figures.
    for j,up in ((1,1.3e-11),(2,5.8e-14)):
        E,g,_,_ = lines[j-1]
        predicted = g*math.exp(-E/100)*data[100][j,0]
        assert abs(predicted-up) <= 0.5*10**(math.floor(math.log10(up))-1) + (
            predicted*0.5*10**(math.floor(math.log10(data[100][j,0]))-1)/data[100][j,0])
    for T in (100,180,2000):
        # Synthetic density limits far from the critical densities.
        low = math.fsum(K*E*g*math.exp(-E/T)*data[T][j,0]
                        for j,(E,g,_,_) in enumerate(lines,1))
        assert abs(solve(lines,data[T],T,1e-10,0)[1]/(low*1e-10)-1)<1e-12
        Z,net = lte(lines,T,BATH)
        independent = math.fsum(K*gap*A*g*math.exp(-E/T)*
                                (1-math.expm1(gap/T)/math.expm1(gap/BATH))
                                for E,g,gap,A in lines)/Z
        assert abs(independent/net-1)<1e-13
        assert abs(solve(lines,data[T],T,1e19,BATH)[1]/net-1)<1e-12

    levels = list(compare(path,cat,wheel))
    assert len(levels)==70
    errors = []
    for row,result in zip(records(path),levels,strict=True):
        # Independent evaluation of PrimordialNet.jl in this temperature range.
        T,nH = float(row["T_K"]),float(row["nH_cm3"])
        a,b = math.log10(T),math.log10(T/1000)
        high = (-55.5725,56.649,-37.9102,12.698,-2.02424,.122393)
        low = (-23.175780,1.5035261,.40871403,.17849311,-.077291388,.10031326)
        hot = 10**sum(q*a**i for i,q in enumerate(high))
        dilute = nH*10**sum(q*b**i for i,q in enumerate(low))
        errors.append(abs(1/(1/hot+1/dilute)/float(row["titan_emit"])-1))
        # Allow roundoff in the cancelling collision fluxes and polynomials.
        assert abs(result["energy_gap_per_net"])<1e-12
    assert max(errors)<1e-12
    print("70 states checked, maximum relative emission reconstruction error",max(errors))


if __name__=="__main__":
    check(*map(Path,sys.argv[1:]))
