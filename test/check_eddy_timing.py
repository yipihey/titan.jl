"""Check the frozen speed study and summarize early contacts with zero.

python3 -B test/check_eddy_timing.py ACOUSTIC_DIR TIMING_CSV
"""
import math
from pathlib import Path
import sys

from check_cloud_diffusion import rows


def refine(row):
    """Independent bisection for a positive driving term at a stiff face."""
    w0,a,b,c = (row[k] for k in ("w","a","b","c"))
    if min(w0,a,b,c) <= 0:
        raise ValueError("Expected positive eddy coefficients")
    gamma = 2-math.sqrt(2)
    weight = (1-gamma)**2/(gamma*(2-gamma))
    def stage(old,h,theta):
        def residual(value):
            mid = old+theta*(value-old)
            return value-old-h*(a-b*mid-c*mid**2)
        lo,hi = 0.,max(old,a/b)
        if residual(lo) >= 0:
            return 0.
        while math.nextafter(lo,hi) < hi:
            mid = (lo+hi)/2
            if residual(mid) > 0:
                hi = mid
            else:
                lo = mid
        return lo
    print("Step / linear relaxation time",row["dt"]*math.sqrt(b*b+4*a*c))
    for n in (1,2,4,8,16,32,64):
        errors = []
        for method,theta in (("endpoint",1.),("midpoint",0.5)):
            w,h = w0,row["dt"]/n
            for _ in range(n):
                mid = stage(w,h*gamma,theta)
                w = stage(mid+weight*(mid-w),h*(1-gamma)/(2-gamma),1.)
            if n == 1 and not math.isclose(w,row[method],rel_tol=16*sys.float_info.epsilon):
                raise ValueError("Bisection differs from quadratic solve")
            errors.append(abs(w-row["exact"])/max(w0,row["exact"]))
        print(n,*errors)


def check(acoustic, path):
    data = rows(path)
    if data.keys() != {(i,k) for i in range(310,377) for k in range(1,100)}:
        raise ValueError("Incomplete timing interval")
    # The two replays invert the same transport terms using different
    # summation orders. Bound roundoff using incoming and outgoing rates
    # before cancellation, including when a net tendency is near zero.
    for name, file, label in (
        ("diff",acoustic/"diffusion/trial/diffusion.csv","diffusion"),
        ("adv",acoustic.parent/"face/parcels.csv","adv"),
    ):
        count = 0
        for key, ref in rows(file).items():
            if key[0] == 377:
                continue
            r = data[key]
            if r["w"] != ref["w"]:
                raise ValueError(f"Changed initial speed at {key}")
            scale = abs(r["a"])+r["b"]*r["w"]+r["c"]*r["w"]**2
            if abs(r[name]-ref[label]) > 32*sys.float_info.epsilon*scale:
                raise ValueError(f"Changed {name} at {key}")
            count += 1
        print(name,count,"transport checks")
    for method in ("endpoint","midpoint"):
        err = []
        mid_zero = final_zero = 0
        for key, r in data.items():
            if min(r["exact"],r[method],r[method+"_mid"]) < 0:
                raise ValueError(f"Negative speed at {key}")
            mid_zero += r[method+"_mid"] == 0 < min(r["w"],r["exact"])
            final_zero += r[method] == 0 < r["exact"]
            scale = max(r["w"],r["exact"])
            if scale > 0:
                err.append((abs(r[method]-r["exact"])/scale,key))
            elif r[method] != 0:
                raise ValueError(f"Nonzero result at stationary zero at {key}")
        print(method,"early zeros in stage 1 and stage 2",mid_zero,final_zero)
        print(method,"largest scaled speed error",max(err))
    for step in (310,317,320,324,350):
        row = data[step,1]
        print(step,*(row[k] for k in ("w","exact","endpoint","midpoint")))
    refine(data[317,1])


if __name__ == "__main__":
    check(*(Path(arg).resolve() for arg in sys.argv[1:]))
