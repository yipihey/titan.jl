"""Negative controls for the opt-in LW predictor audit on the mixed replay."""
from pathlib import Path
import shutil
import sys
import tempfile
import tomllib

from check_guarded_lw import permissions, rows, save
from check_lw_chain import solve_block
from check_stream_lw_blocks import check


def rejected(f):
    try:
        f()
    except AssertionError:
        return
    raise AssertionError("Fault was accepted")


def audit(config,trial):
    cfg=tomllib.loads(config.read_text())
    budget=cfg["solver"]["newton_max_iter"]
    tol=cfg["solver"]["newton_tol"]
    keys,summary=permissions(trial,cfg)
    assert len(keys)==len(summary)==9
    check(trial,None,tol,"Val{:response}()",budget=budget,early=keys)
    # The ordinary verifier must never silently allow a relaxation.
    rejected(lambda: solve_block(trial,budget))
    rejected(lambda: check(trial,None,tol,"Val{:response}()",budget=budget,early=set(list(keys)[1:])))
    with tempfile.TemporaryDirectory() as tmp:
        p=Path(tmp)
        for name in ("block","shells","decisions","steps","sensitivity"):
            shutil.copyfile(trial/(name+".csv"),p/(name+".csv"))
        assert permissions(p,cfg)==(keys,summary)
        for file,key,x in (("decisions","exposure","0"),("decisions","dose","0"),
                           ("decisions","running","0"),("decisions","accepted","false"),
                           ("sensitivity","motion","2e-6"),("sensitivity","matter","2e-6"),
                           ("sensitivity","impulse","2e-6"),("sensitivity","energy","2e-6"),
                           ("sensitivity","failures","1"),("sensitivity","gap","2e-6")):
            path=p/(file+".csv")
            data=rows(trial/path.name)
            data[int(file=="sensitivity")][key]=x
            path.unlink()
            save(path,data)
            rejected(lambda: permissions(p,cfg))
            shutil.copyfile(trial/path.name,path)
        assert permissions(p,cfg)==(keys,summary)
    print("Rejected unmarked predictions, an incomplete decision record and ten altered measurements")


if __name__=="__main__":
    if not __debug__ or len(sys.argv)!=3:
        raise SystemExit("Expected CONFIG MIXED_TRIAL")
    audit(*map(Path,sys.argv[1:]))
