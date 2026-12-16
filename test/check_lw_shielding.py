"""Compare native LW rates to a local thermal spectrum on saved mixed trials."""
import math
from pathlib import Path
import sys

from check_mixed_lw import K, band, columns, mixed_contract, response, rows, save, snapshot


def planck(T, edges):
    # Integrate x^3/(exp(x)-1) as a positive sum of exponentials.
    # Euler's geometric tail from term m+1 is at most term m/(exp(lo)-1).
    lo, hi = (e*1.602176634e-12/(K*T) for e in edges)
    assert 0<lo<hi
    def tail(x):
        m=1
        total=0.
        while True:
            z=m*x
            term=math.exp(-z)*(6+z*(6+z*(3+z)))/m**4
            total+=term
            if term*math.exp(-x)<=math.ulp(total)*(-math.expm1(-x)):
                return total
            m+=1
    return (4*5.670374419e-5/2.99792458e10)*T**4*(15/math.pi**4)*(tail(lo)-tail(hi))


def compare(series, native):
    steps=rows(series/"steps.csv")
    origin=int(steps[0]["step"])-1
    assert origin in (200,230)
    initial,contract=mixed_contract(origin)
    edges=initial.config["radiation"]["edges_ev"]
    group,factor=band(edges)
    assert group==3
    samples=rows(native/"shells.csv")
    assert len(samples)==100*len(steps)>0
    for j,step in enumerate(steps):
        n=origin+1+j
        assert int(step["step"])==n
        packet=snapshot(series/f"checkpoint-{n}",contract)
        direct=response(packet)
        data=packet.state
        for i,density,column in columns(packet):
            r=samples[j*100+i]
            E,T=data["E_3"][i],data["T"][i]
            dt=float(step["dt"])
            assert (n,i+1,E,dt)==(int(r["step"]),int(r["k"]),float(r["E"]),float(r["dt"]))
            for a,b in ((direct[i]/factor,"shield"),(dt*factor*E,"unshielded"),(dt*direct[i]*E,"direct")):
                assert math.isclose(a,float(r[b]),rel_tol=32*sys.float_info.epsilon)
            if i:
                continue
            thermal=planck(T,edges[1:3])
            assert thermal>0
            f=float(r["shield"])
            yield dict(step=n,T=T,nH=density,column=column,E=E,planck=thermal,
                       over_planck=E/thermal,shield=f,direct=float(r["direct"]),
                       unshielded=float(r["unshielded"]),net=float(r["net"]),
                       net_over_shield=float(r["net"])/f)


if __name__=="__main__":
    if not __debug__ or len(sys.argv)!=4:
        raise SystemExit("Expected MIXED_SERIES NATIVE_RATES OUT_CSV")
    save(Path(sys.argv[3]),list(compare(*map(Path,sys.argv[1:3]))))
