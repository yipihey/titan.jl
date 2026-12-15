"""Verify the full distributed proposal and fixed refinements spanning the Run 63 stop."""
from decimal import localcontext
import math
from pathlib import Path
import sys

from check_cloud_ir_window import compare, verify, verify_distributed_parent
from check_radiation_trace import rows, save
from cloud_prefix import attributes, clock, clock_after, pinned_provenance
from cloud_ir_balance import C_LIGHT
from cloud_ir_chords import stages as ray_stages
from cloud_retry_cost import GAMMA
from compare_cloud_states import read
from refinement_cost import counts


def shell_budget(folder,n,first,end):
    """Integrate the excess source and the two lab powers independently.

    Include stored low parts in the endpoint difference. Each TR row
    acts for (1+B) times its stage duration, each BDF row once.
    """
    terms=[[] for x in first["T"]]
    b=(1-GAMMA)**2/(GAMMA*(2-GAMMA))
    for idx,data,_ in ray_stages(folder):
        for j,(layer,x) in enumerate(zip(terms,data,strict=True)):
            assert x["theta"]==(.5 if idx%2 else 1.)
            dt=x["dt"]*((1+b) if idx%2 else 1.)
            incoming=data[j-1]["lab_c"] if j else 0.
            transport=C_LIGHT*dt*(incoming-x["lab_c"])/x["V"]
            source=C_LIGHT*dt*(x["emit"]-x["chi"]*(x["E"]-x["bath"]))
            residual=dt*x["energy_row"]/x["V"]
            layer.append((transport,source,residual))
    for j,(layer,x) in enumerate(zip(terms,data,strict=True)):
        assert len(layer)==2*n and first["r"][j+1]==x["r"]==end["r"][j+1]
        transport,source,residual=map(math.fsum,zip(*layer,strict=True))
        change=math.fsum([end["E_1"][j],end["ir_lo"][j],-first["E_1"][j],-first["ir_lo"][j]])
        gap=math.fsum([change,-transport,-source,-residual])
        yield dict(bins=n,shell=j+1,light_s=x["r"]/C_LIGHT,
                   chi_dr=x["chi"]*(x["r"]-first["r"][j]),weight=x["wt"],
                   initial=first["E_1"][j],final=end["E_1"][j],change=change,
                   transport=transport,source=source,residual=residual,gap=gap)


def proposal(path):
    return float(attributes(path,"/meta/dt_next")[0])


def check_times(initial,folder,start,n):
    """A cap may limit a fine interval but never the first coarse proposal."""
    dt=proposal(initial)/n
    i,t,_,lo=clock(initial,precise=True)
    assert i==start and 0<dt<math.inf
    previous=initial
    expected=(t,lo)
    sequence=rows(folder/"sequence.csv")
    assert len(sequence)==n
    for j,row in enumerate(sequence,1):
        current=folder/f"trial-{start+j}.h5"
        assert (int(row["goal"]),int(row["step"]))==(j,start+j)
        assert float(row["proposal_s"])==proposal(previous)>=dt
        assert float(row["dt_s"])==float(row["cap_s"])==dt
        assert float(row["next_s"])==proposal(current)
        expected=clock_after(expected,dt)
        assert clock(current,precise=True)==(start+j,expected[0],dt,expected[1])
        assert tuple(a-b for a,b in zip(counts(current),counts(previous),strict=True))==(1,0,0)
        previous=current
    assert expected==clock_after((t,lo),proposal(initial))
    return sequence


def check(root,pin,parent,folder,out,levels,*,kind="constant"):
    step,start=759,595
    initial=parent/f"trial-{start}.h5"
    stages,states,steps,differences,results,budgets,radiation=[],[],[],[],[],[],[]
    def inputs():
        pinned_provenance(root,pin,[0,741,step])
        # Confirm the exact distributed path, even if other local trials
        # have checkpoints with the same number or the same output time.
        verify_distributed_parent(initial,start)
        _,hi,_,lo=clock(initial,precise=True)
        _,fail,_,tail=clock(root/"ck/ck_000000741.h5",precise=True)
        _,stop,_,last=clock(root/"ck/ck_000000759.h5",precise=True)
        assert (hi,lo)<(fail,tail)<(stop,last)<clock_after((hi,lo),proposal(initial))
    inputs()
    _,_,first=read(initial,precise=True)
    assert levels==[2**i for i in range(len(levels))] and levels
    for n in levels:
        path=folder/f"bins-{n}"
        series=check_times(initial,path,start,n)
        for row,rad in zip(series,rows(path/"radiation.csv"),strict=True):
            assert row["step"]==rad["step"] and row["dt_s"]==rad["dt_s"]
            assert float(rad["relative"])==float(rad["gross_erg"])/float(rad["energy_erg"])
            radiation.append(dict(bins=n,**rad))
        records,samples,_=verify(root,pin,path,step,start,parent=parent,proposal=True,kind=kind)
        assert len(records)==2*n and len(samples)==n
        assert all(x["zone"]==28 for x in records)
        stages.extend(dict(bins=n,**x) for x in records)
        states.extend(dict(bins=n,**x) for x in samples)
        steps.extend(dict(bins=n,**x) for x in series)
        _,_,end=read(path/f"trial-{start+n}.h5",precise=True)
        budgets.extend(shell_budget(path,n,first,end))
        if n>1:
            differences.extend(dict(coarse=n//2,fine=n,**x) for x in compare(previous,end))
        previous=end
        def total(field):
            return sum(int(row[field]) for row in series)
        results.append(dict(bins=n,duration_s=math.fsum(float(row["dt_s"]) for row in series),
            E28=end["E_1"][27],F28=end["F_1"][28],T27=end["T"][26],H2_28=end["x_chem_2"][27],
            f28=records[-1]["f"],max_time_error=max(float(x["err_est"]) for x in series),
            stage_retries=total("rejected_newton"),error_retries=total("rejected_error"),
            newton=total("accepted_newton"),gmres=total("gmres"),transfers=total("transfers"),
            violations=sum(x["violations"] for x in records),peak_ratio=max(x["peak_ratio"] for x in records),
            min_I=min(x["min_I"] for x in records),
            tr_error=max(x["history_error"] for x in records[::2]),
            end_error=max(x["history_error"] for x in records[1::2])))
    inputs()
    out.mkdir()
    for key,table in (("summary",results),("coupling",stages),("states",states),
                      ("sequence",steps),("changes",differences),("budget",budgets),
                      ("radiation",radiation)):
        if table:
            save(out/(key+".csv"),table)


if __name__=="__main__":
    kind="constant"
    if sys.argv[1:2] and sys.argv[1].startswith("--history="):
        kind=sys.argv.pop(1).split("=",1)[1]
        if kind not in ("shape","fit"):
            raise ValueError("Expected --history=shape or --history=fit")
    if not __debug__ or len(sys.argv)<7:
        raise RuntimeError("Expected RUN PIN PARENT TRIAL NEW_OUT BINS... with assertions")
    with localcontext() as context:
        context.prec=80
        check(*map(Path,sys.argv[1:6]),list(map(int,sys.argv[6:])),kind=kind)
