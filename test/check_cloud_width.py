"""Verify a cloud_width.py replay and compare both stencils with a uniform sphere."""
import csv
from decimal import Decimal, localcontext
import math
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"))
from cloud_width import G, archive, binding_drop, lengths


def energy_derivative(lo, r, hi, inner, outer, enclosed, *, transfer=False):
    """Pressure drop at fixed masses or mass-transfer cost at fixed radii.

    Use M/(4π) throughout, and divide W by (4π)^2 G. Moving this face
    leaves all other shell energies unchanged by spherical symmetry.
    """
    with localcontext() as ctx:
        ctx.prec = 80
        a, x, b, d, e, m = map(Decimal, (lo,r,hi,inner,outer,enclosed/(4*math.pi)))
        left, right = d*(x**3-a**3)/3, e*(b**3-x**3)/3

        def shell(u,v,base,mass):
            rho = 3*mass/(v**3-u**3)
            # Integrate -rho * [base+rho*(s³-u³)/3] * s ds.
            return -rho*((base-rho*u**3/3)*(v**2-u**2)/2+rho*(v**5-u**5)/15)

        def energy(y):
            return shell(a,y,m-left,left)+shell(y,b,m,right)

        if transfer:
            # W is quadratic in shell masses. A symmetric transfer
            # differentiates it exactly, even at a finite increment.
            def shifted(q):
                return shell(a,x,m-left,left-q)+shell(x,b,m-q,right+q)
            q = min(left,right)/4
            return 4*math.pi*G*float((shifted(q)-shifted(-q))/(2*q))

        # A symmetric step of 1e-20 shell widths gives nominal errors
        # of order 1e-40 from truncation and 1e-60 from subtraction.
        h = min(x-a,b-x)*Decimal("1e-20")
        return 4*math.pi*G*float((energy(x+h)-energy(x-h))/(2*h*x*x))


def sphere(lo, r, hi):
    # Set rho=1 and 4 pi G rho/3=1. Then g(r)=r and P=P0-r²/2.
    # The cell pressure is its volume average. P0 drops out.
    def r2(a, b):
        return 3*(b**5-a**5)/(5*(b**3-a**3))
    drop = (r2(r,hi)-r2(lo,r))/2
    dr, dm = lengths(lo,r,hi,1,1)
    binding = binding_drop(lo,r,hi,1,1,4*math.pi*r**3/3)/(4*math.pi*G/3)
    # The pressure difference subtracts two cell averages, so bound its
    # absolute roundoff on the scale of the larger squared radius.
    assert abs(binding-drop) <= 64*sys.float_info.epsilon*hi**2
    return dm/dr, drop/(r*dr), drop/(r*dm)


def benchmark(q):
    # Analytic geometry tests. Only arithmetic roundoff is allowed.
    def check(x, y):
        assert math.isclose(x,y,rel_tol=16*sys.float_info.epsilon), (x,y)
    for j in (1,2,4,8,16,32):
        ratio, radial, mass = sphere(j-1,j,j+1)
        check(ratio,1+1/(3*j*j))
        check(radial,ratio*mass)
        print("uniform radius",j,ratio,radial,mass)
    check(sphere(0,1,2)[2],27/35)
    check(sphere(0,1,math.cbrt(2))[0],2/(3*math.cbrt(2)))
    # Equal masses with a sevenfold density contrast at the first face.
    dr, dm = lengths(0,1,2,7,1)
    check(dr,1)
    check(dm,14/24)
    for lo,r,hi,d,e,central in ((0,1,2,7,1,0),(.3,1,1.1,.5,4,.1),
                                  (7,8,10,3,.25,132), (2,9,13,1,10,15)):
        mass = central+d*4*math.pi*(r**3-lo**3)/3
        inputs = lo,r,hi,d,e,mass
        check(binding_drop(*inputs),energy_derivative(*inputs))
    for level in range(4):
        b = q**(1/2**level)
        print("log mesh",1+99*2**level,*sphere(0,1,b))
        print("matched outer face",1+99*2**level,*sphere(1/b,1,b))
        # Extend inward by the fewest extra log intervals that halve
        # the first radius at least once per level. Keep every old face.
        extra = math.ceil(level*math.log(2)/math.log(b))
        fraction = b**-extra
        assert fraction <= 2**-level < fraction*b
        print("inward extension",1+99*2**level+extra,0.03*fraction,
              "first absolute error / g(original first face)",
              fraction*abs(sphere(0,1,b)[2]-1))


def check(path, reference):
    with path.open() as stream:
        records = [{k:float(v) for k,v in r.items()} for r in csv.DictReader(stream)]
    assert [(r["step"],r["zone"]) for r in records] == [
        (s,j) for s in range(310,378) for j in range(1,6)]
    assert all(all(map(math.isfinite,r.values())) for r in records)
    with reference.open() as stream:
        pressure = {int(r["step"]):float(r["pressure_acc"]) for r in csv.DictReader(stream)}
    # Rebuild the grid from the gas volumes alone and use the energy
    # derivative in place of both analytic shell force integrals.
    errors = []
    for i,cells in enumerate(archive(reference.with_name("energy.csv"))):
        volume = mass = 0.
        radii = [0.]
        for c in cells:
            volume += c["mass_g"]/c["rho"]
            radii.append(math.cbrt(3*volume/(4*math.pi)))
        for j in range(1,6):
            r = records[5*i+j-1]
            a,b = cells[j-1:j+1]
            mass += a["mass_g"]
            force = energy_derivative(*radii[j-1:j+2],a["rho"],b["rho"],mass)
            # Subtract just the gas part of the original nodal force.
            dual = (a["mass_g"]+b["mass_g"])/2
            gas = G*mass*dual/(4*math.pi*radii[j]**4)
            ratio = 1+(force-gas)/r["gravity_drop"]
            errors.append(abs(ratio-r["gvar_ratio"]))
    # Three rounded radii and differencing over a minimum fractional
    # width > 0.2, plus the two polynomials and mass/area products.
    assert len(errors)==340 and max(errors) <= 64*sys.float_info.epsilon
    print("maximum binding force discrepancy / node force",max(errors))
    for r in records:
        # Roundoff after scale height cancellation, products and powers.
        # These are assembly tests in units of the gross terms.
        tol = 64*sys.float_info.epsilon
        assert abs(r["gap"]) <= tol
        if r["zone"] == 1:
            assert math.isclose(r["pressure_acc"],pressure[r["step"]],rel_tol=tol)
        gross = abs(r["drive"]/r["dm_over_dr"])+abs(r["loss"])
        assert abs(r["flux_mass_width"]-(r["drive"]/r["dm_over_dr"]-r["loss"])) <= tol*gross
    print("maximum baseline error",max(abs(r["gap"]) for r in records))
    print("maximum r/H",max(r["r_over_H"] for r in records))
    print("maximum length change",max(abs(r["length_ratio"]-1) for r in records))
    for j in range(1,6):
        rows = [r for r in records if r["zone"]==j]
        widths = [r["dm_over_dr"] for r in rows]
        assert len(set(r["r_cm"] for r in rows)) == 1
        assert all((r["flux_mass_width"]<0)==(r["flux_v1_geometry"]<0) for r in rows)
        inward = [int(r["step"]) for r in rows if r["flux_mass_width"]<0]
        changes = sum((r["flux_mass_width"]<0)!=(r["flux"]<0) for r in rows)
        print("face",j,min(widths),max(widths),"inward",len(inward),"first",min(inward,default=None),
              "changes",changes)
        ulps = [r["gravity_ulps"] for r in rows]
        print("gravity drop in ulps",min(ulps),max(ulps))
        for key in ("gfv_ratio","gvar_ratio"):
            print(key,min(r[key] for r in rows),max(r[key] for r in rows))
    benchmark(records[1]["r_cm"]/records[0]["r_cm"])


if __name__ == "__main__":
    check(*map(Path,sys.argv[1:]))
