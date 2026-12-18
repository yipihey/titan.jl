"""Check the joint isotope reconstruction and the matching Newton traces."""
import csv
from fractions import Fraction
from math import fsum, ulp
from pathlib import Path
import sys
import tomllib

from check_burning_grid import inspect, trace, JOINT, TYPED
from cloud_prefix import file_digest
from cloud_spectrum import check
from compare_cloud_states import read, differences
from compare_projection_window import save

ROOT = Path(__file__).resolve().parents[1]
MODES = ("gravity","finer","bounded",*JOINT)


def records(path):
    with path.open() as stream:
        return list(csv.DictReader(stream))


def inventory(w):
    # Compare 19 species with an exact sum of binary64 operands.
    masses = list(map(int,(w/"masses.txt").read_text().split()))
    check(len(masses)==19 and masses[:4]==[1,2,3,4],"Unexpected network")
    def sample(label,path,step,has_lines):
        _,_,s = read(path,precise=True,include_h2=has_lines)
        Y = [s[f"Y_nuc_{i+1}"] for i in range(len(masses))]
        delta = [float(sum(A*Fraction(y) for A,y in zip(masses,col,strict=True))-1)
                 for col in zip(*Y,strict=True)]
        i = max(range(len(delta)),key=lambda i:abs(delta[i]))
        return dict(label=label,step=step,k=i+1,excess=delta[i],min_D=min(Y[1]))
    lib = ROOT/"test/fixtures/abn02"
    for label,entry in tomllib.loads((lib/"library.toml").read_text()).items():
        f = lib/(label+".h5")
        check(file_digest(f)==entry["sha256"],"Wrong historical state")
        yield sample(label,f,entry["step"],False)
    for folder in ("sample","surface"):
        path = w/folder
        hashes = {k:v for v,k in (r.split() for r in (path/"inputs.sha256").read_text().splitlines())}
        for f in sorted((path/"ck").glob("*.h5")):
            check(file_digest(f)==hashes["ck/"+f.name],"Wrong Run 98 state")
            yield sample("run98",f,int(f.stem[3:]),True)


def decisions(w,mode):
    events = records(w/(mode+"-mask.csv"))
    stages = [r for r in trace(w,mode) if r["i"]==13]
    dt = float(next(r["dt_used"] for r in records(w/mode/"steps.csv")
                    if r["n"]=="8" and r["i"]=="13"))
    check(len(stages)==2 and {float(e["theta"]) for e in events}=={0.5,1.},"Incomplete Newton trace")
    for s,theta in zip(stages,[0.5,1.0],strict=True):
        trial = [e for e in events if float(e["theta"])==theta]
        # Rejected preconditioner reuse can require a second GMRES
        # prediction before a single Newton correction is tried.
        order = [(int(e["it"]),e["phase"]) for e in trial]
        for i in range(1,5):
            if order[:2]==[(i,"predict")]*2:
                order.pop(0)
            check(order[:2]==[(i,"predict"),(i,"solve")],"Missing Newton decision")
            order = order[2:]
        check(order==[(4,"accept")],"Missing final merit")
        check(all(int(e["mask"])==int(mode=="gravity") for e in trial),"Projection changed")
        e = {k:float(v) for k,v in trial[-1].items() if k!="phase"}
        check(e["weighted"]==e["relative"]*e["weight"]<=e["peak"]<=e["limit"],
              "Unexpected final merit")
        # First stage effective weight is 1/sqrt(2) for TR-BDF2.
        h = dt*(2**-0.5 if theta==0.5 else 1-2**-0.5)
        integral = h*e["residual"]
        check(abs(integral-s["at27"])<=8*ulp(integral),"Accepted row differs from independent trace")
        yield dict(mode=mode,stage=s["stage"],predictions=len(trial)-5,mol=integral,**e)


def check_helium(w):
    """Reassemble the same accepted equation from independently saved stages."""
    rows = records(w/"guard-rows.csv")
    check([(r["name"],int(r["stage"]),int(r["j"])) for r in rows]==
          [(m,s,j) for m in ("helium","guard") for s in (1,2) for j in range(1,20)],
          "Incomplete isotope trace")
    for mode in ("helium","guard"):
        events = records(w/f"{mode}-mask.csv")
        for stage,theta in enumerate((0.5,1.),1):
            e, = [e for e in events if float(e["theta"])==theta and e["phase"]=="accept"]
            r, = [r for r in rows if int(r["stage"])==stage and int(r["j"])==3 and r["name"]==mode]
            check(float(e["residual"])*float(r["dt"])==float(r["at32"]) and float(e["Y"])==float(r["Y32"])
                  and float(e["weighted"])<=float(e["peak"])<=float(e["limit"]),"Incorrect helium trace")
            yield dict(mode=mode,stage=stage,it=e["it"],mask=e["mask"],Y=e["Y"],
                       residual=e["residual"],scaled=e["relative"],weighted=e["weighted"],
                       peak=e["peak"],limit=e["limit"],mol=r["at32"],absolute=r["absolute"])
    # Confirm that the three largest helium residuals are in shell 32.
    parent = records(w/"helium.csv")
    check(len(parent)==3000,"Expected 15 steps with two stages in 100 shells")
    largest = sorted(parent,key=lambda r:abs(float(r["residual"])),reverse=True)[:3]
    check([(int(r["i"]),int(r["stage"]),int(r["k"])) for r in largest]==
          [(11,1,32),(10,1,32),(8,1,32)],"Unmatched dominant helium rows")
    for r in rows:
        if r["name"]=="helium" and int(r["j"])==3:
            stage = [float(s["residual"]) for s in parent if s["stage"]==r["stage"] and s["i"]=="11"]
            check(float(r["at32"])==stage[31],"Inconsistent parent replay")


def species(w,mode,t):
    data = [r for r in records(w/f"{mode}-species.csv") if int(r["n"])==t["n"]]
    check([(int(r["i"]),int(r["j"])) for r in data]==
          [(i,j) for i in range(1,t["steps"]+1) for j in range(1,20)],"Missing nuclear species")
    for j in range(1,20):
        series = data[j-1::19]
        first = series[0]
        check(all(r["name"]==first["name"] and r["A"]==first["A"] for r in series),
              "Inconsistent isotope order")
        def total(key):
            return fsum(float(r[key]) for r in series)
        if j<=3:
            check(total("gap")==t[("H_gap","D_gap","He3_gap")[j-1]],"Inconsistent isotope totals")
        yield dict(mode=mode,n=t["n"],j=j,species=first["name"],A=first["A"],
                   stored=total("stored"),inflow=total("inflow"),reaction=total("reaction"),
                   signed=total("gap"),gross=fsum(abs(float(r["gap"])) for r in series))


def compare(w,out):
    out.mkdir()
    save(out/"inputs.csv",inventory(w))
    save(out/"decisions.csv",(r for m in ("gravity","bounded","balanced") for r in decisions(w,m)))
    save(out/"helium.csv",check_helium(w))
    samples = records(w/"old.csv")+records(w/"new.csv")+records(w/"guards.csv")
    compare_transport(w,out,MODES,samples,original_pairs())


def original_pairs():
    for n in (1,2,4,8,16,32):
        new = "balanced" if n<=8 else "refined"
        guard = "guard" if n<=8 else "guardfine"
        yield (new,guard,n,n)
        yield ("bounded",new,n,n)
        yield ("gravity" if n<=8 else "finer",new,n,n)
        if n>1:
            yield ("balanced" if n<=16 else "refined",new,n//2,n)
            yield ("guard" if n<=16 else "guardfine",guard,n//2,n)


def compare_transport(w,out,modes,samples,pairs):
    nuclides = []
    states,summary,profiles = {},[],[]
    grids = {}
    original = None
    for mode in modes:
        totals,steps,settings,states[mode],faces = inspect(w,mode)
        grids[mode] = totals
        if original is None:
            original = settings
        check(original==settings,"Different physical configurations")
        data = [r for r in samples if r["mode"]==mode]
        check([(int(r["n"]),int(r["i"]),int(r["stage"])) for r in data]==
              [(r["n"],r["i"],s) for r in steps for s in (1,2)],"Stage order changed")
        for t in totals:
            nuclides.extend(species(w,mode,t))
            n = t["n"]
            rows = [r for r in data if int(r["n"])==n]
            peak = max(rows,key=lambda r:abs(float(r["increment"])))
            def maximum(key):
                return max(float(r[key]) for r in rows)
            def total(key):
                return fsum(float(r[key]) for r in rows)
            check(min(float(r["D28"]) for r in rows)==next(
                f["min_D"] for f in faces if f["n"]==n and f["face"]==28),"Unmatched flux")
            check(float(rows[0]["initial"])==float(samples[0]["initial"]),"Changed input")
            if mode in (*JOINT,*TYPED):
                check(maximum("overshoot")==0 and abs(float(peak["increment"]))<=19*ulp(1.),
                      "Joint reconstruction broke its bounds or donor total")
            summary.append(dict(mode=mode,n=n,steps=t["steps"],gmres=t["gmres"],retries=t["retries"],
                face=peak["j"],increment=peak["increment"],gross_g=total("flux_g"),
                transported_g=total("transport_g"),overshoot=maximum("overshoot"),
                worst_face=maximum("worst_face"),worst_cell=maximum("cell"),end_cell=rows[-1]["cell"],
                H_gap=t["H_gap"],He3_gap=t["He3_gap"],mass_gap=t["mass_gap"],
                D_gap=t["D_gap"],D_destroyed=t["D_destroyed"],fraction=t["D_gap"]/t["D_destroyed"],
                absolute=t["D_abs"]/t["D_destroyed"],dp=t["dp"],centre_K=t["centre_K"],
                imbalance=t["imbalance"],gross=t["absolute"]))
    for left,right,na,nb in pairs:
        ta,a = states[left][na]
        tb,b = states[right][nb]
        check(ta==tb and a["r"]==b["r"] and a.keys()==b.keys(),"Unmatched comparison")
        for key in a:
            profiles.append(dict(left=left,right=right,na=na,nb=nb,
                                 **differences(ta[0],key,a[key],b[key])))
    save(out/"isotopes.csv",nuclides)
    save(out/"summary.csv",summary)
    save(out/"profiles.csv",profiles)
    return grids


if __name__=="__main__":
    compare(*map(Path,sys.argv[1:]))
