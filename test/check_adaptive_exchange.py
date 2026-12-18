"""Compare adaptive radiation corrections at the same two-part physical clock.

The managed control must reproduce every archived state and all retry
counts. The other schedules use only the final clock or explicit targets.
"""
from pathlib import Path
import subprocess
import sys

from check_accepted_exchange import audit as exchange
from check_atomic_work import work
from check_growth_window import trajectory
from check_precision_defect import fluxes, peaks
from check_thermal_grid import profiles
from cloud_common_time import history
from cloud_prefix import pinned_provenance
from cloud_spectrum import check, checkpoint
from compare_cloud_states import read
from compare_projection_window import reference_window, save, summary
from refinement_cost import stamp


def control(root,folder,ref,steps,costs):
    """Split linear work between accepted stages and discarded attempts."""
    keys={"accepted_newton":"newton","err_est":"error_estimate"}
    for i,(r,s,cost) in enumerate(zip(ref,steps,costs,strict=True)):
        k=int(r["step"])
        for field in ("step","dt_s","time_s","time_lo_s","accepted_newton","err_est",
                      "rejected_newton","rejected_error","gmres",
                      "dE_tot","src_net","flux_work","imbalance","absolute_erg","held_erg"):
            check(s[field]==r[keys.get(field,field)],f"Control {field} differs at step {k}")
        # A new H2 workspace has no previous formal result. Only the
        # first cache hit may become one additional transfer.
        extra=int(s["transfers"])-int(r["transfers"])
        check(extra==int(r["reuses"])-int(s["reuses"]) and
              (extra==0 or i==0 and extra==1),"Changed transfer requests")
        subprocess.run(["h5diff","-q",checkpoint(root,k),folder/f"trial-{k}.h5"],check=True)
        accepted=cost["accepted"]
        wasted=int(s["gmres"])-accepted
        rejected=int(s["rejected_newton"])+int(s["rejected_error"])
        check(wasted>=0 and (rejected or wasted==0),"Unexplained GMRES work")
        yield dict(step=k,dt_s=s["dt_s"],rejected=rejected,accepted_gmres=accepted,
                   discarded_gmres=wasted,live_transfers=r["transfers"],live_reuses=r["reuses"],
                   extra_transfer=extra,wall_s=r["wall_s"])


def compare(data,out,methods):
    root=data/"span"
    pin=root/"pin"
    diag,costs=history(pin)
    first,last=(int(float(r["step"])) for r in (diag[0],diag[-1]))
    pinned_provenance(root,pin/"prefix.sha256",range(first,last+1))
    ref=reference_window(pin,first,last,slice_clock=stamp(diag[0],"time"))
    managed=summary("managed",ref)
    check(managed["be"]==0,"Expected TR-BDF2 throughout")
    config,_,initial=read(checkpoint(root,first),precise=True)
    out.mkdir()
    results,stages,errors=[],[],[]
    endpoints,flux={},{}
    for name in methods:
        folder=data/name
        targets=[stamp(r,"time") for r in ref] if name=="matched" else None
        steps,endpoints[name]=trajectory(root,folder,first,diag[0],ref,targets=targets)
        if name=="baseline":
            save(out/"control.csv",control(root,folder,ref,steps,costs))
        verify=summary(name,steps)
        check(verify["duration_s"]==managed["duration_s"],"Duration mismatch")
        flux[name]=fluxes(initial,folder,steps)
        bands,peak=[],[]
        exchange(folder,len(steps),bands,peak)
        for rows,table in ((bands,stages),(peak,errors)):
            table.extend(dict(method=name,**r) for r in rows)
        results.append(dict(**work(name,folder,steps),
            **{k:verify[k] for k in ("duration_s","rejected_newton","rejected_error",
                                     "abs_per_escape","absolute_line_gap_erg")},
            signed_per_escape=verify["imbalance_erg"]/verify["escaped_erg"],
            gas=max(r["gas"] for r in bands),
            cap_count=sum(float(s["cap_s"])<float(s["proposal_s"]) for s in steps),
            next_s=steps[-1]["next_s"]))
    save(out/"effort.csv",results)
    save(out/"bands.csv",stages)
    save(out/"local.csv",errors)
    pairs=[("baseline",n) for n in methods[1:]]
    if "matched" in methods:
        pairs.append(("native","matched"))
    save(out/"profiles.csv",(dict(left=a,right=b,**row) for a,b in pairs
         for row in profiles(endpoints[a],endpoints[b])))
    save(out/"flux.csv",(row for pair in pairs for row in peaks(config,initial,flux,pair,interior=False)))


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions for this verification")
    methods=("baseline","native")
    if sys.argv[3:]==["--matched"]:
        methods+=("matched",)
    elif sys.argv[3:]:
        raise SystemExit("Use ROOT OUT [--matched]")
    compare(Path(sys.argv[1]),Path(sys.argv[2]),methods)
