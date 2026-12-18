"""Frequency response of a spherical shell with fixed extinction and a modulated source."""
from cmath import exp, phase
from itertools import product
from math import fsum, pi, sqrt, ulp
from pathlib import Path
import sys

from check_hot_background import C
from cloud_ledger_balance import rows
from cloud_spectrum import check
from compare_projection_window import save
from ir_static_reference import quadrature


def total(terms):
    values = list(terms)
    return complex(fsum(x.real for x in values),fsum(x.imag for x in values))


def response(chi,lengths,w):
    # The near and far leg of the emitting shell make separate contributions.
    # Lengths are half chords. The far contribution crosses the inner region
    # twice and must still pass through the near side of the emitting shell.
    outer,source,inner = lengths
    tau = (chi+1j*w)*source
    emitted = chi/(chi+1j*w)*(1-exp(-tau))
    return emitted*exp(-outer)*(1+exp(-tau-2*inner))


def measure(r,chi,source,period,order,*,finite=False):
    k = source-1
    R = r[-1]
    w = (2*pi/period)/R
    points = list(quadrature(order)) if not finite else []
    def ray(i,z):
        path = [z[j+1]-z[j] for j in range(i,len(chi))]
        def depth(a,b):
            return total((chi[j]+1j*w)*path[j-i] for j in range(a,b))
        return response(chi[k],(depth(k+1,len(chi)),path[k-i],depth(i,k)),w)
    def terms():
        for i in range(source):
            area = (r[i+1]-r[i])*(r[i+1]+r[i])
            heights = [(x-r[i+1])*(x+r[i+1]) for x in r]
            if finite:
                # Integrate z over the annulus before evaluating transfer.
                for m in range(order):
                    a,b = area*(m/order)**2,area*((m+1)/order)**2
                    def mean(h):
                        x,y = sqrt(h+a),sqrt(h+b)
                        return (2/3)*(x+y-x*y/(x+y))
                    z = [0.]*(i+1)+[mean(h) for h in heights[i+1:]]
                    yield (b-a)/R**2 * ray(i,z)
            else:
                # b²=r_outer²-area*t² removes the square-root singularity.
                for t,weight in points:
                    z = [0.]*(i+1)+[sqrt(h+area*t*t) for h in heights[i+1:]]
                    yield 2*t*weight*area/R**2 * ray(i,z)
    return total(terms())


def analytic():
    # An emitting unit sphere has optical length 2*mu*sqrt(1-b²).
    for chi,period in product((.1,1.,10.),(1,4,64)):
        mu = chi+2j*pi/period
        x = 2*mu
        exact = chi/mu*(1-2*(1-(1+x)*exp(-x))/(x*x))
        value = measure([0.,1.],[chi],1,period,128)
        check(abs(exact-value)<128*ulp(1.),"Uniform sphere integral")
        yield dict(chi=chi,period=period,real=exact.real,imag=exact.imag,error=abs(exact-value))


def trial(path,out):
    medium = list(rows(path/"medium.csv"))[:32]
    check([x["k"] for x in medium]==list(range(1,33)), "Shell order")
    r = [0.]+[x["r"] for x in medium]
    chi = [x["chi"] for x in medium]
    out.mkdir()
    save(out/"uniform.csv",analytic())
    point,annular,refs = {},{},[]
    for k,p in product((30,32),(1,4,64)):
        v = measure(r,chi,k,p,128)
        rough = measure(r,chi,k,p,64)
        check(abs(v-rough)<=128*ulp(1.),"Unresolved impact quadrature")
        point[k,p] = v
        for n in (1,4,16):
            a = measure(r,chi,k,p,n,finite=True)
            annular[k,p,n] = a
            refs.append(dict(source=k,period=p,rings=n,real=v.real,imag=v.imag,
                angle_gap=abs(v-rough),ring_real=a.real,ring_imag=a.imag,ring_error=abs(a-v)/abs(v)))
    save(out/"reference.csv",refs)
    result = []
    grid = product((1,4,16),(1,4,16),(30,32),(1,4,64),(8,32,128,512,2048))
    for row,(n,m,k,p,steps) in zip(rows(path/"transfer.csv"),grid,strict=True):
        check((row["rings"],row["pieces"],row["source"],row["period"],row["steps"])==
              (n,m,k,p,steps) and row["seconds"]==p*r[-1]/C, "Wrong schedule")
        check(row["segments"]==n*(528+(m-1)*(30+31+32)) and row["low"]>0 and
              0<=row["mismatch"]<=row["segments"]*ulp(1.), "Failed periodic sweep")
        v = complex(row["real"],row["imag"])
        exact = point[k,p]
        ring = annular[k,p,n]
        result.append(dict(source=k,period=p,rings=n,pieces=m,steps=steps,segments=int(row["segments"]),
                           error=abs(v-exact)/abs(exact),magnitude=abs(v)/abs(exact),
                           phase_deg=phase(v/exact)*180/pi,segment_error=abs(v-ring)/abs(ring)))
    save(out/"errors.csv",result)


if __name__=="__main__":
    trial(*map(Path,sys.argv[1:]))
