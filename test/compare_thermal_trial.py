"""Compare the single thermal interpolation step with ordinary subdivisions.

All paths start from the same checkpoint, at a common clock. The two-step
reference is the adaptive continuation (including its midpoint retry).
"""
import math
from pathlib import Path
import sys

from check_ir_coupled import C_LIGHT
from check_ir_mixed_trial import mixed_contract
from check_ir_restart import compare, selected
from check_scatter_window import clock, clock_after, rows, save, snapshot


def endpoints(parent,continued,trial,quarter,eighth):
    start=279
    proposed,=rows(trial/"steps.csv")
    dt=float(proposed["dt"])
    assert int(proposed["step"])==start+1 and dt==float(selected(parent,"restart",start)["dt_next"])
    initial,contract=mixed_contract(start,restart=(200,parent),method="continuation")
    # Require the replay overlap to be equal before using either duration.
    compare(parent,continued,start)
    compare(parent,continued,start+1)
    origin=initial.time,initial.time_lo
    end=clock_after(origin,dt)
    assert end==clock(proposed)
    for name,parts,folder in (("thermal",1,trial),("adaptive",2,continued),
                              ("quarter",4,quarter),("eighth",8,eighth)):
        if parts==1:
            _,shape=mixed_contract(start,restart=(200,parent),method="thermal")
        elif parts==2:
            shape=contract
        else:
            _,shape=mixed_contract(start,trial,parts,restart=(200,parent))
        at=origin
        window=range(start+1,start+parts+1)
        steps=[selected(folder,"steps",i) for i in window]
        for r in steps:
            assert float(r["dt"])==dt/parts
            at=clock_after(at,dt/parts)
            assert clock(r)==at
        packet=snapshot(folder/f"checkpoint-{start+parts}",shape)
        assert (packet.time,packet.time_lo)==at==end
        assert packet.config==initial.config and packet.state["r"]==initial.state["r"]
        costs=[selected(folder,"work",i) for i in window]
        reset=[selected(folder,"restart",i) for i in window]
        work=dict(case=name,steps=parts,time=end[0],low=end[1],duration=dt,
                  accepted_newton=sum(int(r["niters"]) for r in steps),
                  gmres=sum(int(r["gmres"]) for r in steps),
                  sweeps=sum(int(r["sweeps"]) for r in costs),
                  h2_requests=sum(int(r["transfers"])+int(r["reuses"]) for r in reset),
                  retries=sum(int(r["newton_rejections"])+int(r["error_rejections"]) for r in reset),
                  escaped_erg=math.fsum(float(r["escaped_erg"]) for r in steps))
        yield packet.state,work


def fluxes(state,case):
    """Endpoint diagnostic using the larger adjacent energy, not a face reconstruction."""
    for g in range(2,7):
        energy=state[f"E_{g}"]
        flux=state[f"F_{g}"]
        assert len(energy)==100 and len(flux)==101 and min(energy)>=0
        ratios=[]
        for i in range(1,len(energy)):
            scale=max(energy[i-1],energy[i])
            if not scale:
                assert not flux[i]
                continue
            ratios.append((abs(flux[i])/C_LIGHT/scale,i))
        peak,face=max(ratios)
        yield dict(case=case,group=g,faces=len(ratios),face=face,ratio=peak,
                   interior=max(x for x,i in ratios if i<=14),
                   above_one=sum(x>1 for x,i in ratios))


def errors(states):
    # Evaluate absolute differences against the most refined trajectory
    # and separately measure the ordinary pairwise convergence trend.
    fields=["rho","T","u","w",*[f"x_chem_{g}" for g in range(1,7)],
            *[f"{key}_{g}" for key in ("E","F") for g in range(1,7)]]
    for field in fields:
        # Include the wall in the peak norm. For face fields, sample
        # the outer face of shells 1 and 14 in the two local comparisons.
        if field=="E_1":
            # Work relative to the finest high word, so cancellation
            # between the high words retains the low-word correction.
            high=states[-1][field]
            a,b,c,d=([math.fsum((u,-v,w)) for u,v,w in zip(s[field],high,s["ir_lo"],strict=True)]
                     for s in states)
        else:
            a,b,c,d=(s[field] for s in states)
        assert len(d) in (100,101)
        i=len(d)-100
        k=i+13
        def diff(x,y):
            return max(abs(l-r) for l,r in zip(x,y,strict=True))
        large,small=diff(b,c),diff(c,d)
        scale=max(map(abs,states[-1][field]))
        for case,x in (("thermal",a),("adaptive",b),("quarter",c)):
            j=max(range(len(d)),key=lambda i:abs(x[i]-d[i]))
            yield dict(case=case,field=field,peak_reference=scale,index=j+1,
                       peak_difference=diff(x,d),normalized=diff(x,d)/scale if scale else None,
                       shell1_delta=x[i]-d[i],shell14_delta=x[k]-d[k],
                       reference_order=math.log2(large/small) if min(large,small)>0 else None)


if __name__=="__main__":
    if not __debug__ or len(sys.argv)!=7:
        raise SystemExit("Expected PARENT ADAPTIVE THERMAL QUARTER EIGHTH NEW_DIR")
    pairs=list(endpoints(*map(Path,sys.argv[1:6])))
    states,work=zip(*pairs,strict=True)
    output=Path(sys.argv[6])
    output.mkdir()
    save(output/"work.csv",work)
    save(output/"differences.csv",list(errors(states)))
    save(output/"flux.csv",[r for s,w in pairs for r in fluxes(s,w["case"])])
