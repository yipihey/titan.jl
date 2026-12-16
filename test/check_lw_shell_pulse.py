"""Verify balances, timestep convergence and pulse losses for all column rules."""
import gzip
from pathlib import Path
import sys

from check_finite_ions import light, save
from check_stream_red import BASE


def audit(folder):
    root=BASE/"transition/mixed/early292"
    control=Path(__file__).resolve().parents[1]/"docs/verification/primordial-cell"
    assert (folder/"full/results.csv").read_bytes()==gzip.decompress((control/"light.csv.gz").read_bytes())
    data={}
    for name in ("full","mid","mean"):
        assert (folder/name/"initial.csv").read_bytes()==(control/"initial.csv").read_bytes()
        data[name]=list(light(root,folder/name))
    for a,b,c in zip(*data.values(),strict=True):
        assert a["mode"]==b["mode"]==c["mode"] and a["N"]==b["N"]==c["N"]
        if a["mode"]=="lw":
            assert c["H2"]<b["H2"]<a["H2"]<0
        yield dict(mode=a["mode"],N=a["N"],end=a["H2"],mid=b["H2"],mean=c["H2"],
                   end_order=a["order"],mid_order=b["order"],mean_order=c["order"])


if __name__=="__main__":
    if not __debug__ or len(sys.argv)!=3:
        raise SystemExit("Expected RUNS NEW_CSV")
    save(Path(sys.argv[2]),list(audit(Path(sys.argv[1]))))
