"""Check the Run 63 typed predictor trial at a single identical physical step."""
from pathlib import Path
import sys

from check_guarded_lw import digest, rows, save
from compare_cloud_states import checkpoint_config, differences, read

OLD=Path(__file__).resolve().parents[1]/"docs/verification/z19-ion-secant/newton/secant/predictor/215"
START="a9271f0ba57a886410e6c0aa4612a9c3cc36c583e8147135aaebfe07cabf9e13"
REFERENCE="fcc3ee39be7f72918a0844c8e8a1c5396eb247b6c740d0be1591841da1f7285c"


def compare(a,b,left,right,time):
    assert left.keys()==right.keys() and left["r"]==right["r"]
    low=(left["ir_lo"],right["ir_lo"]) if "ir_lo" in left else None
    for name in left:
        parts=low if name in ("E","E_1") else None
        yield dict(reference=a,trial=b,**differences(time,name,left[name],right[name],parts))


def check(folder,out):
    reference=folder/"ck_000000215.h5"
    assert digest(reference)==REFERENCE
    assert digest(folder/"ck_000000214.h5")==START
    conf,clock,x=read(reference,precise=True)
    settings=checkpoint_config(conf)
    assert settings["solver"]["h2_iteration"]=="secant"
    assert settings["solver"]["h2_coupling_tol"]==1e-6
    ref,old=rows(OLD/"summary.csv")
    assert ref["path"]=="reference" and old["path"]=="depth2"
    energy=[]
    states={"original":x}
    for name,method,factor in (("direct","secant2",1),("tight1","secant",10),("tight2","secant2",10)):
        run=folder/name
        s,=rows(run/"sequence.csv")
        assert s["step"]=="215" and s["mode"]=="trbdf2"
        assert (float(s["time_s"]),float(s["time_lo_s"]))==clock
        assert float(s["dt_s"])==float(ref["duration_s"])
        assert s["rejected_error"]==s["rejected_newton"]=="0"
        config,end,fields=read(run/"trial-215.h5",precise=True)
        actual=checkpoint_config(config)
        assert end==clock and actual["solver"]["h2_iteration"]==method
        limit=actual["solver"]["h2_coupling_tol"]
        assert limit==settings["solver"]["h2_coupling_tol"]/factor
        actual["solver"].update(h2_iteration="secant",h2_coupling_tol=1e-6)
        assert actual==settings
        states[name]=fields
        imb=float(s["imbalance"])
        assert imb==float(s["dE_tot"])+float(s["flux_work"])-float(s["src_net"])
        escaped=float(s["escaped_erg"])
        gap=escaped-float(s["held_erg"])
        if name=="direct":
            assert int(s["gmres"])==int(old["gmres"])
            assert int(s["transfers"])==int(old["transfers"])+1 and s["reuses"]=="0"
            assert escaped==float(old["escaped_erg"]) and imb==float(old["imbalance_erg"])
            assert gap==float(old["escaped_minus_held_erg"])
        energy.append(dict(case=name,method=method,limit=limit,newton=s["accepted_newton"],
                           gmres=s["gmres"],transfers=s["transfers"],reuses=s["reuses"],
                           escaped=escaped,imbalance=imb,gap=gap,remainder=imb-gap,
                           abs_per_escape=abs(imb)/escaped))
    fields=[]
    for a,b in (("original","direct"),("original","tight1"),("direct","tight2"),("tight1","tight2")):
        fields.extend(compare(a,b,states[a],states[b],clock[0]))
    # Independently reproduce the full earlier profile comparison. It
    # contains maxima, their positions and both values there for 49 fields.
    historical={r["field"]:r for r in rows(OLD/"matched.csv")}
    for row in fields:
        if row["trial"]=="direct":
            reference=historical.pop(row["field"])
            for key,value in row.items():
                if key in reference and key!="field":
                    assert reference[key]=="" if value is None else float(reference[key])==value
    assert not historical
    out.mkdir()
    save(out/"profiles.csv",fields)
    save(out/"energy.csv",energy)


if __name__=="__main__":
    if not __debug__ or len(sys.argv)!=3:
        raise SystemExit("Expected RUNS NEW_OUT")
    check(*map(Path,sys.argv[1:]))
