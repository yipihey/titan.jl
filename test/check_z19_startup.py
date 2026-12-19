"""Check a new z=19 start and compare to the archived 101-shell cloud."""
from math import fsum
from pathlib import Path
import sys

from abn02_initial import audit
from check_cloud_resume import require
from cloud_lineage import provenance
from cloud_prefix import file_digest, pinned_provenance
from cloud_spectrum import checkpoint
from compare_cloud_states import compare, verify_same_start
from compare_projection_window import save
from verification_csv import rows


def initial(reference,candidate):
    info=provenance(candidate)
    require(info["args"][:2]==["run","z19"] and "parent" not in info,"Expected a fresh z19 run")
    pinned_provenance(reference,reference/"pin/prefix.sha256",range(13))
    for name in ("Manifest.toml","boundary.toml"):
        require(file_digest(reference/name)==file_digest(candidate/name),"Changed "+name)
    verify_same_start(checkpoint(reference,0),checkpoint(candidate,0),compensated_atomic_lines=True)
    # Check the underlying Figure 2 interpolation and initial gas and halo
    # forces independently of the two solver builds.
    faces=list(audit(candidate,(1,12)))
    require(len(faces)==101,"Different initial grid")
    return faces


def budget(ledgers):
    diag=rows(ledgers/"diagnostics.csv")
    work=rows(ledgers/"solver.csv")
    energy=rows(ledgers/"conservation.csv")
    require(len(diag)==13 and len(work)==len(energy)==12,"Expected 12 cloud steps")
    for k,(d,s,e) in enumerate(zip(diag[1:],work,energy,strict=True),1):
        require(float(d["step"])==int(s["step"])==int(e["step"])==k,"Step mismatch")
        require(all(float(d[t])==float(s[t]) for t in ("time_s","time_lo_s","dt_s")),
                "Ledger clock mismatch")
    def total(key):
        return fsum(float(r[key]) for r in energy)
    return dict(newton=sum(int(s["newton"]) for s in work),
                gmres=sum(int(s["gmres"]) for s in work),
                rejected=sum(int(s["rejected_newton"])+int(s["rejected_error"]) for s in work),
                be=sum(s["mode"]!="trbdf2" for s in work),
                escaped_erg=total("h2_escaped_erg"),imbalance_erg=total("imbalance"),
                absolute_over_work=fsum(abs(float(r["imbalance"])) for r in energy)/
                                   fsum(abs(float(r["flux_work"])) for r in energy))


def check(reference,candidate,out):
    faces=initial(reference,candidate)
    data=[]
    for i in range(13):
        # compare() requires both clock parts and the fixed radii to match.
        result=compare(checkpoint(reference,i),checkpoint(candidate,i),
                       compensated_atomic_lines=True)
        for row in result:
            if row["field"] in ("rho","T","u","w","x_chem_2","E_1","h2_pops","Y_nuc"):
                data.append(dict(step=i,**row))
    work=[dict(run="reference",**budget(reference/"pin")),
          dict(run="candidate",**budget(candidate))]
    out.mkdir()
    save(out/"fields.csv",data)
    save(out/"budget.csv",work)
    save(out/"forces.csv",faces)


if __name__=="__main__":
    check(*map(Path,sys.argv[1:]))
