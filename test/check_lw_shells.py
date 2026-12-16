"""Resolution of external LW shielding in the original radial columns.

Hold b and the incident spectrum fixed within a shell. Compare the
current inclusive-column sample with the integral over that shell.
"""
import math
from pathlib import Path
import sys
import tomllib

from check_mixed_lw import BASE, K, M_H, band, columns, mixed_contract, response, rows, save, snapshot

SCALE=5e14
A=8.5e-4


def shield(N,b):
    x=N/SCALE
    u=math.sqrt(1+x)
    return .965/(1+x/b)**1.1+.035*math.exp(-A*u)/u


def mean_shield(N,dN,b):
    """Evaluate [J(N)-J(N+dN)]/dN without subtracting two large tails."""
    assert N>=0 and dN>0 and b>0
    x,dx=N/SCALE,dN/SCALE
    u=math.sqrt(1+x)
    du=dx/(math.sqrt(1+x+dx)+u)
    p=.965*10*b*(1+x/b)**(-.1)
    q=.035*2/A*math.exp(-A*u)
    return (-p*math.expm1(-.1*math.log1p(dx/(b+x)))-q*math.expm1(-A*du))/dx


def samples(step,snap):
    s=snap.state
    _,c=band(snap.config["radiation"]["edges_ev"])
    actual=response(snap)
    N=0.
    for i,h,total in columns(snap):
        T=s["T"][i]
        b=math.sqrt(K*T/M_H)*1e-5
        dN=.5*h*s["x_chem_2"][i]*(s["r"][i+1]-s["r"][i])
        assert total==N+dN
        end=shield(total,b)
        assert math.isclose(c*end,actual[i],rel_tol=8*math.ulp(1.))
        mid=shield(N+dN/2,b)
        avg=mean_shield(N,dN,b)
        half=.5*(mean_shield(N,dN/2,b)+mean_shield(N+dN/2,dN/2,b))
        assert math.isclose(avg,half,rel_tol=32*math.ulp(1.))
        assert 0<end<=mid<=avg<=shield(N,b)<=1
        yield dict(step=step,k=i+1,T=T,N=N,dN=dN,end=end,mid=mid,mean=avg,
                   end_bias=end/avg-1,mid_bias=mid/avg-1)
        N=total


def refinement(row):
    N,dN,T=row["N"],row["dN"],row["T"]
    b=math.sqrt(K*T/M_H)*1e-5
    for count in (1,2,4,8,16,32,64,128,256):
        def relative(offset):
            avg=math.fsum(shield(N+(j+offset)*dN/count,b) for j in range(count))/count
            return avg/row["mean"]-1
        yield dict(k=row["k"],pieces=count,end_bias=relative(1),mid_bias=relative(.5))


def run(out):
    contract=tomllib.loads((BASE/"contract.toml").read_text())
    data=[]
    for step in (170,200,230):
        gas=snapshot(BASE/f"through{step}/checkpoint-{step}",contract)
        if step==170:
            _,c=band(gas.config["radiation"]["edges_ev"])
        data.extend(samples(step,gas))
    mixed=BASE/"transition/mixed"
    for step in (254,259,260):
        gas,_=mixed_contract(step,restart=(200,mixed/"early260/leg"),method="continuation")
        data.extend(samples(step,gas))
    assert len(data)==600
    pulse=rows(mixed/"early292/dose/coverage.csv")
    assert len(pulse)==100
    added=[]
    for a,r in zip(pulse,data[:100],strict=True):
        assert r["k"]==int(a["k"]) and r["T"]==float(a["T"])
        unshielded=c*float(a["change"])*float(a["dt"])
        end=unshielded*r["end"]
        assert math.isclose(end,float(a["direct"]),rel_tol=32*math.ulp(1.))
        added.append(dict(k=r["k"],end=end,mid=unshielded*r["mid"],mean=unshielded*r["mean"]))
    out.mkdir()
    save(out/"shells.csv",data)
    save(out/"pulse.csv",added)
    save(out/"refinement.csv",[a for r in data[:100] if r["k"] in (99,100) for a in refinement(r)])
    print("largest endpoint underestimate",min(r["end_bias"] for r in data))
    print("largest midpoint underestimate",min(r["mid_bias"] for r in data))
    print(added[:3])


if __name__=="__main__":
    if not __debug__ or len(sys.argv)!=2:
        raise SystemExit("Expected NEW_DIRECTORY")
    run(Path(sys.argv[1]))
