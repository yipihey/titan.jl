"""Independent reconstruction of one dark control and two illuminated solves."""
import math
from pathlib import Path
import sys
import tomllib

from check_ion_clock import digest,initial_inventory,save,source_data,verify
from check_ion_radhydro import EPS,table
from check_ion_reuse import MOTION,NEARBY,checkpoint,counted,differences


def challenge(root,source,boundary,archive,out):
    _,_,_,rate=source_data(source,boundary,260)
    common=None
    summary=[]
    last={}
    for label,reuse,exposure,driver in (("dark",False,0.,MOTION),("bright",False,.1,MOTION),
            ("held",True,.1,MOTION),("near",True,.1,NEARBY),("near-dark",True,0.,NEARBY)):
        run=root/label
        point=run/"step-1/checkpoint/latest.toml"
        header=tomllib.loads(point.read_text())
        contract=header["contract"]
        assert contract["reuse_tangent"] is reuse
        del contract["reuse_tangent"]
        assert contract["solver"].pop("scripts/ion_motion.jl")==driver
        for key in ("ion_reuse","ion_reuse_lw","ion_clock","ion_radhydro"):
            assert contract["driver"][key]==digest(Path(__file__).with_name(key+".jl"))
        flash=contract.pop("flash")
        added=flash["added"]
        assert flash["exposure"]==exposure
        assert math.isclose(added*flash["duration"]*rate,exposure,rel_tol=8*EPS)
        if common is None:
            common=header["runtime"],contract,flash["duration"]
        assert common==(header["runtime"],contract,flash["duration"])
        def prepare(snap):
            return dict(snap,E_3=[e+added for e in snap["E_3"]]),initial_inventory
        steps,rows,_,rejected,target=verify(run,source,boundary,.2,refine=prepare)
        assert target==flash["duration"] and (steps[-1]["time"],steps[-1]["time_lo"])==(target,0.)
        counts=[]
        for s in steps:
            folder=run/f"step-{s['step']}"
            counts.append(counted(folder))
            assert counts[-1]["corrections"]==s["work"]
        assert reuse or not any(r["reused"] for r in counts)
        last[label]=folder
        if label=="dark":
            # The unperturbed proposal is also the archived clock's first interval.
            assert len(steps)==1
            assert checkpoint(folder)==checkpoint(archive/"step-1")
        before=table(run/"step-1","start")
        fields=table(run/"step-1","lw")
        snap,_,_,_=source_data(source,boundary,260)
        assert all(s["E0"]==snap["E_3"][int(s["k"])-1]+added for s in fields)
        # Report the outermost cell and the more strongly shielded neighbour
        # from the earlier illumination test. Do not attribute their entire
        # abundance changes to a single chemical process.
        for k in (99,100):
            series=rows[k-1::len(before)]
            assert len(series)==len(steps) and all(r["k"]==k for r in series)
            initial=2*before[k-1]["nH2"]/(before[k-1]["rho"]*checkpoint(folder)["gas"][k-1]["totals"][0])
            summary.append(dict(case=label,k=k,seconds=target,added=added,exposure=exposure,
                steps=len(steps),rejections=len(rejected),corrections=sum(r["corrections"] for r in counts),
                reused=sum(r["reused"] for r in counts),retry=sum(r["retries"] for r in counts),
                h2_start=initial,h2_end=series[-1]["h2"],relative_loss=1-series[-1]["h2"]/initial,
                forward=math.fsum(r["forward"] for r in series)/initial,
                energy=max(r["energy"] for r in steps),group=max(r["group"] for r in steps),
                whole=max(abs(r["whole"]) for r in steps)))
    out.mkdir()
    save(out/"illumination.csv",summary)
    save(out/"difference.csv",[dict(reference=a,variant=b,**differences(last[a],last[b]))
         for a,b in (("bright","held"),("bright","near"),("dark","near-dark"))])


if __name__=="__main__":
    if not __debug__ or len(sys.argv)!=6:
        raise SystemExit("Expected ROOT SOURCE BOUNDARY CONTROL NEW_OUT")
    challenge(*map(Path,sys.argv[1:]))
