"""Factor the first-face work error on the two archived fixed grids."""
import csv
import math
from pathlib import Path
import sys
import tomllib

from check_native_cloud_lw import read, require
from check_cloud_width import energy_derivative, sphere
from compare_cloud_states import read as checkpoint
from force_window import G


def projection(radii, density, halo, cs):
    """Use the three shell means alone, independent of the recorded flux."""
    r,b,c = radii
    x,y,z = density
    q = b/r
    # The donor for infall is shell 2. Its slope is harmonic in radial
    # midpoint coordinates. At an extremum van Leer has zero slope.
    left,right = 2*(y-x)/b,2*(z-y)/(c-r)
    slope = 2*left*right/(left+right) if left*right>0 else 0.
    face = y-slope*(b-r)/2
    uniform = 3*(1-1/q)
    transport = face/x
    gas = uniform*transport
    external = 1.5*q*q*face/(x+(q**3-1)*y)
    binding = (gas*x+external*halo)/(x+halo)
    scale = 10*math.pi*G*r*r/(27*cs*cs)
    geometry = scale*x*(1-uniform)
    donor = scale*x*uniform*(1-transport)
    dark = scale*halo*(1-external)
    return dict(q=q,uniform=uniform,transport=transport,geometry=geometry,donor=donor,
                halo=dark,predicted=geometry+donor+dark,ratio=binding)


def audit(run,source,shell):
    boundary = tomllib.loads((run/"boundary.toml").read_text())
    halo = boundary["ext_halo"]
    energy = read(source/"energy.csv")
    gravity = read(source/"gravity.csv")
    require(len(energy)==3*len(gravity),"Incomplete energy table")
    for i,g in enumerate(gravity):
        step = int(g["step"])
        rows = energy[i*3:i*3+3]
        require([(int(row["step"]),int(row["zone"])) for row in rows]==
                [(step,k) for k in range(1,4)],"Incomplete shell data")
        _,clock,s = checkpoint(run/f"ck/ck_{step:09d}.h5",precise=True)
        r,b,c = s["r"][1:4]
        density = [float(row["rho"]) for row in rows]
        a = rows[0]
        u,cs,work = (float(a[k]) for k in ("u_outer","cs","work"))
        require(clock[0]==float(a["time_s"]) and s["r"][0]==0<r<b<c and
                b<=halo["r_tab"][0] and density==s["rho"][:3] and
                s["u"][1]==u<0 and work>0,"Outside assumptions")
        p = projection((r,b,c),density,halo["rho_tab"][0],cs)
        drain = -float(g["assembled"])/work
        binding = float(g["binding"])/float(g["kinetic"])
        # Check the reduction including actual mass constraint residuals
        # and finite subtraction in the original halo jump.
        full = (1-binding)*float(g["g"])*r*5/(18*cs**2)
        # The first cell has zero limited slope, so the outward donor is
        # the first shell mean. Forcing gravity to match the advected
        # mass would make g switch between these two limits at rest.
        outward = p["ratio"]/p["transport"]
        # Differentiate the two-shell binding energy independently of
        # the Julia implementation, retaining the original nodal halo.
        t = next(shell)
        require((int(t["nz"]),int(t["step"]))==(len(s["rho"]),step)
                and t["rate"]==g["rate"],"Mass flux differs")
        beta = 2*math.pi*G*halo["rho_tab"][0]/3
        args = (0.,r,b,*density[:2],s["m"][1])
        accel = 4*math.pi*r*r/float(g["dual"])*energy_derivative(*args)+2*beta*r
        jump = energy_derivative(*args,transfer=True)+beta*b*b/2
        # Use the same arithmetic allowance as check_shell_work.py for
        # geometric factors and the independent energy derivatives.
        tol = 64*sys.float_info.epsilon
        require(math.isclose(float(t["g"]),accel,rel_tol=tol)
                and math.isclose(float(t["jump"]),jump,rel_tol=tol),
                "GVAR derivative mismatch")
        require(abs(p["predicted"]-drain)<=tol*max(1,abs(drain))
                and abs(full-drain)<=tol*max(1,abs(drain)), "Work factorization mismatch")
        yield dict(nz=len(s["rho"]),step=step,rho=density[0],jeans=g["jeans"],
                   **p,measured=drain,binding=binding,closure=full-drain,
                   difference=p["predicted"]-drain,outward=outward,
                   shell_force=accel/float(g["g"]),shell_drain=-float(t["heat"])/work)


if __name__=="__main__":
    root,md,trial = map(Path,sys.argv[1:])
    shell = iter(read(trial))
    rows = [*audit(root/"matched/z71-collapse",md/"centre",shell),
            *audit(root/"density/z86-collapse",md/"density",shell)]
    require(next(shell,None) is None,"Extra trial rows")
    for q in (rows[0]["q"],1.5):
        hse = sphere(0.,1.,q)[2]
        print("radius ratio",q,"uniform hydrostatic pressure / gravity",hse,file=sys.stderr)
    out = csv.DictWriter(sys.stdout,fieldnames=rows[0],lineterminator="\n")
    out.writeheader()
    out.writerows(rows)
