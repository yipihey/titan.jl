"""Verify the pure-fluid comparisons at exact SCVH nodes."""
from collections import defaultdict
from pathlib import Path
import sys

from check_mixed_lw import rows
from check_scvh_components import close
from scvh_core import TABLES, numeric, table, save
from scvh_energy import OFFSET


def reference(directory):
    for element,name in zip(("H","He"),TABLES,strict=True):
        columns=[table(directory/name,k) for k in range(2,12)]
        ts,planes=columns[0]
        for i,t in enumerate(ts):
            if not 4.18<=t<=4.74:
                continue
            for j,p in enumerate(planes[i][0]):
                if 9.6<=p<=11.6:
                    yield (element,t,p),[data[i][1][j] for _,data in columns]


def check(directory,raw):
    def key(r):
        return r["element"],float(r["t"]),float(r["p"])
    terms=defaultdict(dict)
    for r in rows(raw/"terms.csv"):
        group=terms[key(r)]
        mode=r["coulomb"],r["hs"]
        assert mode not in group
        y=numeric(r,("element","coulomb","hs"))
        close(y["dp"],0,1)
        close(y["du"],0,1)
        group[mode]=y
    for (label,cols),row in zip(reference(directory),rows(raw/"native.csv"),strict=True):
        assert key(row)==label
        el,t,p=label
        a,b,r,s,e,rt,rp,st,sp,ad=cols
        ref={"rho":10**r,"P":10**p,"u":10**e,"ad":ad,
             "cV":10**s*(st-sp*rt/rp),"gamma1":1/(rp+rt*ad)}
        y=numeric(row,("element",))
        for field,value in ref.items():
            assert value>0
            close(y[field],value,value)
        assert min(y[k] for k in ("pressure","cv","gamma","chi_r","chi_t"))>0
        # Both derivatives follow an iteratively equilibrated gas.
        # Use Titan's test_phase2.jl LTE consistency criterion.
        cv_gap=y["entropy_cv"]/y["cv"]-1
        assert abs(cv_gap)<=1e-10
        close(y["maxwell"],0,1)
        available=min(a,b,1-a-b if el=="H" else 1-a-2*b)>=0
        result=dict(element=el,logT=t,logP=p,matched=int(available),
                    cv_gap=cv_gap,maxwell=y["maxwell"],fd=y["fd"])
        for model,field in (("pressure","P"),("energy","u"),("cv","cV"),("gamma","gamma1"),("grad","ad")):
            result["lte_"+model]=y[model]/ref[field]-1
        group=terms.pop(label,{})
        assert bool(group)==available
        for model,field in (("pressure","P"),("energy","u")):
            # Normalize by the tabulated quantity at fixed density and T.
            base=ref[field]
            if available:
                a0,c,h,both=(group[z][model] for z in (("false","false"),("true","false"),
                                                       ("false","true"),("true","true")))
                close(c+h-a0,both,base if field=="P" else max(base,OFFSET))
                parts=(a0/base-1,(c-a0)/base,(h-a0)/base,both/base-1)
            else:
                parts=("",)*4
            for name,value in zip(("bare","coulomb","hs","matched"),parts,strict=True):
                result[name+"_"+model]=value
        yield result
    assert not terms


if __name__=="__main__":
    if not __debug__ or len(sys.argv)!=4:
        raise SystemExit("Expected SCVH95 RAW NEW_CSV")
    data=list(check(*map(Path,sys.argv[1:3])))
    assert len(data)==176 and sum(r["matched"] for r in data)==164
    save(Path(sys.argv[3]),data)
