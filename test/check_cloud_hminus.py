"""Check cold H- chemistry against the recorded explorer and the v1 continuation."""
import csv
import math
from pathlib import Path
import struct
import sys

from check_cloud_drivers import rows
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from cloud_chemistry import CHANNELS,rate
from force_window import saved_frames


def fit(T):
    # AAZN97 reaction 14. Temperature in the polynomial is in eV.
    x = math.log(T/11605.)
    return math.fsum(a*x**i for i,a in enumerate((
        -18.01849334,2.3608522,-0.28274430,0.0162331664,-0.0336501203,
        0.0117832978,-0.00165619470,0.000106827520,-0.00000263128581)))


def reduced(T):
    return fit(T)+0.754195*1.602176634e-12/(1.380649e-16*T)


def check(run,folder):
    a,b = (rows(folder/name,["step","zone"]) for name in ("original.csv","paired.csv"))
    if set(a)!=set(b) or len(a)!=138:
        raise ValueError("Expected 69 matched pairs")
    m = (reduced(6000)-reduced(3000))/math.log(2.)
    for step,_,frame in saved_frames(run,1,69):
        for z in (83,84):
            x,y = a[step,z],b[step,z]
            T = x["T"]
            if any(x[n]!=y[n] for n in ("rho","T","nH","ne","nHt","x2","threshold")):
                raise ValueError("Changed input")
            if T>=3000 and x!=y:
                raise ValueError("Changed hot state")
            for name in (*CHANNELS,"net"):
                # Float32 fraction plus an independently stored binary exponent.
                f,e = math.frexp(x[name])
                stored = math.ldexp(struct.unpack("<f",struct.pack("<f",f))[0],e)
                if stored!=rate(frame,name,z-1):
                    raise ValueError(f"Rate mismatch {step} {z} {name}")
            for field,expected in (("logT",T),("logne",x["ne"]),("logxHm",x["nHm"]/x["nHt"])):
                if struct.pack("<f",math.log10(expected))!=struct.pack("<f",frame[field][z-1]):
                    raise ValueError("Abundance or temperature mismatch")
            # Paired inverse changes by exactly the same factor as the
            # forward fit for the same chemical potentials.
            factor = reduced(3000)+m*math.log(T/3000)-reduced(T) if T<3000 else 0.
            error = max(abs(math.log(y[n]/x[n])-factor) for n in ("forward","reverse","input"))
            yield dict(step=step,zone=z,T=T,log_error=error,
                       original_ratio=x["nHm"]/x["ne"],paired_ratio=y["nHm"]/y["ne"],
                       hm_net=x["hm"],paired_hm=y["hm"],net=x["net"],paired_net=y["net"],
                       # Positive cross sections require T^1.5 exp(chi/kT) k14
                       # to be nondecreasing. Compare against the hot anchor.
                       integral_ratio=math.exp(reduced(T)-reduced(3000))*(T/3000)**1.5,
                       paired_integral_ratio=math.exp(reduced(T)+factor-reduced(3000))*(T/3000)**1.5)


if __name__=="__main__":
    result = list(check(*map(Path,sys.argv[1:])))
    writer = csv.DictWriter(sys.stdout,fieldnames=result[0],lineterminator="\n")
    writer.writeheader()
    writer.writerows(result)
