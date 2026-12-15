"""Separate outer ray propagation from changes in the gas and central illumination."""
import cmath
import math
from pathlib import Path
import sys

from check_radiation_trace import B, C2, GAMMA, save, rows as records
from cloud_ir_balance import C_LIGHT
from cloud_ir_chords import chords, stages
from cloud_ir_link import directional
from cloud_ir_profile import response, weights
from cloud_ray_balance import history


def tracks(data,face,zone):
    """All incoming/outgoing half paths feeding zone, cut at an interior face."""
    n=len(data)
    assert 0<face<zone<=n
    radii=[0.]+[x["r"] for x in data]
    half=n*(n+1)//2
    for j in range(zone):
        first=j*n-j*(j-1)//2
        (area,lengths),=chords(radii,j,0)
        def segment(k,out):
            index=first+k-j+(half if out else 0)
            L=lengths[k-j]
            return index,k,L,area*L/data[k]["V"] if k==zone-1 else 0.
        inward=[segment(k,False) for k in range(n-1,max(face,j)-1,-1)]
        outward=[segment(k,True) for k in range(max(face,j),zone)]
        if j<face:
            yield None,inward
            yield j,outward
        else:
            yield None,inward+outward


def forcing(rows,old,face):
    assert all(x["wt"]==1. for x in rows[face-1:-1])
    assert all(x["gain"]==1. for x in rows[face:])
    exits=[]
    directional(rows,old,{i+1:x["gain"] for i,x in enumerate(rows)},exit_face=(face,exits))
    assert len(exits)==face
    return rows,exits


def segment(I,L,chi,emit,old,ih,balanced,bath=0.):
    """Hold the old mean, optionally restoring a steady within-path variation."""
    phi,psi=weights((chi+ih)*L)
    delta=L*(emit-chi*I+ih*(old-I))
    if not balanced:
        return I+phi*delta,I+psi*delta
    a,b=weights(chi*L)
    change=L*(emit-chi*I)
    mean=I+b*change
    correction=L*ih*(old-mean)
    exit_value=I+a*change+phi*correction
    average=mean+psi*correction
    # A steady profile is monotone. Retain as much of its variation
    # about the stored mean as keeps both ends nonnegative in total.
    if old+bath<0:
        raise ValueError("Signed stage history needs a separate test")
    drop=b*change-min(0.,a*change)
    if old+bath<drop:
        fraction=(old+bath)/drop
        exit_value=fraction*exit_value+(1-fraction)*(I+phi*delta)
        average=fraction*average+(1-fraction)*(I+psi*delta)
    return exit_value,average


def march(paths,inputs,old,theta,h,*,correct=False,balanced=False,kind=None,incident=None):
    """Excess intensities. h=∞ supplies the stationary formal solution."""
    rows,exits=inputs
    bath=rows[0]["bath"]
    ih=1/h
    new=[0.]*len(old)
    for start,path in paths:
        I=0. if start is None else exits[start]-bath
        upstream=(I+bath if incident is None else incident,0.)
        for p,k,L,_ in path:
            x=rows[k]
            if kind is None:
                I,mean=segment(I,L,x["chi"],x["emit"],old[p],ih,balanced,bath)
            else:
                src,upstream=response(L,x["chi"],x["emit"]+bath*x["chi"],ih,
                                      old[p]+bath,upstream,kind)
                d=(x["chi"]+ih)*L
                mean=weights(d)[0]*(I+bath)+src.mean-bath
                I=math.exp(-d)*(I+bath)+src.exit-bath
            assert I>=-bath
            if correct:
                mean+=(mean+bath)*(x["shift"]/x["J"])
            new[p]=old[p]+(mean-old[p])/theta
            assert new[p]>=-bath
    return new


def advance(paths,old,pair,dt,*,boundary_history=(None,None),**options):
    mid=march(paths,pair[0],old,.5,C_LIGHT*GAMMA*dt/2,incident=boundary_history[0],**options)
    history=[x+B*(x-y) for x,y in zip(mid,old,strict=True)]
    end=march(paths,pair[1],history,1.,C_LIGHT*C2*dt,incident=boundary_history[1],**options)
    return end


def measure(paths,bath,old):
    return math.fsum(w*(bath+old[p]) for _,path in paths for p,_,_,w in path if w)


def wave(cells,steps,balanced=False,*,kind=None,history=False,edges=None):
    """Driven absorbing slab. Choose length and light crossing time as units."""
    if edges is None:
        widths=[1/cells]*cells
        edges=[i/cells for i in range(cells+1)]
    else:
        widths=[b-a for a,b in zip(edges[:-1],edges[1:],strict=True)]
        assert len(widths)==cells and min(widths)>0 and edges[0]==0 and edges[-1]==1
    duration=.75
    dt=duration/steps
    frequency=2j*math.pi
    def solution(t):
        # Integrate exp(-2x) (1 + sin(2π(t-x))/4) over each cell.
        def average(i,slope):
            z=slope*widths[i]
            return cmath.exp(slope*edges[i])*(cmath.exp(z)-1)/z
        return [average(i,-2).real+(cmath.exp(frequency*t)*average(i,-2-frequency)).imag/4
                for i in range(cells)]
    def boundary(t):
        return 1+math.sin(2*math.pi*t)/4
    medium=[dict(bath=0.,chi=2.,emit=0.)]*cells
    paths=[(0,[(i,i,w,1.) for i,w in enumerate(widths)])]
    state=solution(0.)
    for i in range(steps):
        tr=(boundary(i*dt)+boundary((i+GAMMA)*dt))/2
        pair=(medium,[tr]),(medium,[boundary((i+1)*dt)])
        if history:
            start=boundary(i*dt)
            end_tr=boundary((i+GAMMA)*dt)
            old=(start,end_tr+B*(end_tr-start))
        else:
            old=(None,None)
        state=advance(paths,state,pair,dt/C_LIGHT,balanced=balanced,kind=kind,boundary_history=old)
    reference=solution(duration)
    errors=[abs(x-y) for x,y in zip(state,reference,strict=True)]
    def integral(values):
        return math.fsum(w*x for w,x in zip(widths,values,strict=True))
    return dict(cells=cells,steps=steps,balanced=balanced,
                relative_l1=integral(errors)/integral(reference),peak=max(errors))


def study(root,face=29,zone=53):
    samples={}
    for n in [1,2,4,8]:
        trace=list(stages(root/f"bins-{n}"))
        assert len(trace)==2*n
        data=trace[0][1]
        if n==1:
            initial=trace[0][2]
            paths=list(tracks(data,face,zone))
            bath=data[0]["bath"]
            assert abs(measure(paths,1.,[0.]*len(initial))-1.)<1e-12
            duration=float(records(root/"bins-1/sequence.csv")[0]["dt_s"])
        assert initial==trace[0][2]
        inputs=[]
        for key,rows,old in trace:
            assert all(x["r"]==y["r"] and x["bath"]==bath for x,y in zip(rows,data,strict=True))
            assert rows[0]["dt"]==(GAMMA if key%2 else C2)*(duration/n)
            inputs.append(forcing(rows,old,face))
        current=initial
        for i in range(n):
            current=advance(paths,current,inputs[2*i:2*i+2],duration/n,correct=True)
        measured=measure(paths,bath,current)
        saved=trace[-1][1][zone-1]["end_E"]
        state=history(root/f"bins-{n}"/f"trial-{595+n}.h5",len(data))
        half=len(state[0])
        def discrepancy(p):
            col,i=divmod(p,half)
            ref=math.fsum([float(state[col][i]),float(state[col+2][i])])
            return abs(current[p]-ref)/max(bath,bath+ref)
        error=max(discrepancy(p) for _,path in paths for p,_,_,_ in path)
        assert error<1e-12
        samples[n]=saved,measured,error
    fixed=inputs[0]
    steady=march(paths,fixed,initial,1.,math.inf)
    for n in (1,2,4,8,16,32,64,128):
        saved,replayed,error=samples.get(n,(None,None,None))
        result=dict(n=n,dt=duration/n,zone=zone,face=face,saved=saved,replayed=replayed,
                    angular_error=error,initial=measure(paths,bath,initial),
                    steady=measure(paths,bath,steady))
        for balanced,name in [(False,"flat"),(True,"balanced")]:
            evolving=initial
            stationary=steady
            for _ in range(n):
                evolving=advance(paths,evolving,(fixed,fixed),duration/n,balanced=balanced)
                stationary=advance(paths,stationary,(fixed,fixed),duration/n,balanced=balanced)
            result[name]=measure(paths,bath,evolving)
            result[name+"_steady"]=measure(paths,bath,stationary)
            if balanced:
                error=max(abs(steady[p]-stationary[p])/max(bath,bath+steady[p])
                          for _,path in paths for p,_,_,_ in path)
                assert error<1e-12
                result["steady_error"]=error
        yield result


if __name__=="__main__":
    if not __debug__ or len(sys.argv)!=4:
        raise RuntimeError("Expected TRIAL NEW_PROPAGATION_CSV NEW_WAVE_CSV with assertions")
    save(Path(sys.argv[2]),list(study(Path(sys.argv[1]))))
    save(Path(sys.argv[3]),[wave(k,n,b) for k in (8,16,32,64,128)
                            for n in (k,4*k) for b in (False,True)])
