"""Compare equal-time fixed-grid cloud checkpoints using h5dump, independent of Julia.

Usage: compare_cloud_states.py [--refine-time | --vary-diffusion | --momentum] REFERENCE TRIAL > differences.csv
The two checkpoints must share initial and boundary data (check run provenance).
With --refine-time only solver.dterr_rtol may change and must decrease.
With --vary-diffusion only convection.alpha_t may change.
With --momentum only radiation.flux_tie_hi may change from positive to zero.
With --compensated-density only hydro.compensated_density may be enabled.
With --balanced-isotopes only the paired flux and isotope projection may change.
With --h2-opaque-core only continuum-dominated H₂ core screening may be enabled.
With --h2-precond-reuse only same-stage preconditioner reuse may be enabled.
With --chemistry-factor only the chemistry curvature multiplier may change from one.
With --compensated-exchange only radiation.compensated_exchange may be enabled.
With --transient-ir only radiation.transient_ir may be enabled. Compare shared fields.
With --no-convection only convection.enabled may change from true to false.
With --split-core the trial subdivides the original central sphere.
Only positive faces and shells outside the sphere are compared in that mode.
The first largest absolute change is reported with both signed values and a
one-based index. For individual E_g and F_g fields this denotes the shell
and face respectively. For aggregate matrices it is the flat h5dump position.
Identical fields have no change location. relative_sup is normalized by the
reference peak and is undefined when that peak is zero.
For v2.2 transient IR, E and E_1 differences include the low part.
Displayed endpoint energies are rounded and may coincide. ir_lo
reports the low parts separately, zero for an older reference.
For v2.4 density comparisons include the low part rho_lo.
For v2.3 all group energies include the low parts stored in E_lo.
"""
import argparse
import csv
import math
from pathlib import Path
import re
import subprocess
import sys
import tomllib

from force_window import frames_for_steps
from cloud_prefix import attributes

FIELDS = ("r", "m", "rho", "T", "u", "w", "E", "F", "x_chem", "Y_nuc", "h2_pops")


def checkpoint_time(version,meta):
    t = float(meta["time"])
    if version=='"titan-v2.0"':
        lo = 0.
    elif version in ('"titan-v2.1"', '"titan-v2.2"', '"titan-v2.3"', '"titan-v2.4"') and "time_lo" in meta:
        lo = float(meta["time_lo"])
    else:
        raise ValueError("Unknown checkpoint format or missing low clock")
    if not math.isfinite(t) or not math.isfinite(lo) or t+lo!=t:
        raise ValueError("Invalid checkpoint clock")
    return t,lo


def read(path, *, include_h2=True, precise=False):
    """Require populations by default. None follows the checkpoint level count."""
    if include_h2 is None:
        levels = int(attributes(path,"/meta/nh2lev")[0])
        if levels<0:
            raise ValueError("Invalid H2 level count")
        include_h2 = levels>0
    fields = FIELDS if include_h2 else tuple(k for k in FIELDS if k != "h2_pops")
    args = ["h5dump", "-y", "-m", "%.17g", "-a", "/config_toml", "-a", "/format_version", "-g", "/meta"]
    for name in fields:
        args.extend(("-d", "/state/"+name))
    dump = subprocess.check_output([*args, path], text=True)
    # h5dump prints round-trip decimal doubles without array indices (-y).
    keys = re.findall(r'^ *(?:ATTRIBUTE|DATASET) "([^"]+)"', dump, re.M)
    shapes = re.findall(r"^   DATASPACE  SIMPLE \{ \( ([0-9, ]+) \)", dump, re.M)
    if (keys[:2]!=["config_toml","format_version"] or len(shapes)!=len(fields)
            or keys[-len(fields):]!=["/state/"+k for k in fields]):
        raise ValueError("Unexpected field order or shape")
    sections = re.findall(r"DATA \{\n(.*?)\n\s*\}", dump, re.S)
    if len(sections)!=len(keys) or len(set(keys))!=len(keys):
        raise ValueError("Unexpected checkpoint format")
    config,version = sections[:2]
    meta = dict(zip(keys[2:-len(fields)],sections[2:-len(fields)],strict=True))
    clock = checkpoint_time(version.strip(),meta)
    data = {}
    for name, shape, block in zip(fields, shapes, sections[-len(fields):],strict=True):
        dims = tuple(map(int,shape.split(",")))
        values = list(map(float, block.split(",")))
        if len(values)!=math.prod(dims) or not values or not all(map(math.isfinite,values)):
            raise ValueError("Invalid "+name)
        data[name] = values
        if name in ("E", "F", "x_chem", "Y_nuc"):
            for col in range(dims[1]):
                data[f"{name}_{col+1}"] = values[col::dims[1]]
    # Config.jl omits the transient_ir key when the default is false.
    cfg = checkpoint_config(config)
    radiation = cfg["radiation"]
    density = version.strip()=='"titan-v2.4"'
    if density != cfg.get("hydro",{}).get("compensated_density",False):
        raise ValueError("Inconsistent density checkpoint")
    wide = radiation.get("compensated_exchange",False)
    transient = radiation.get("transient_ir",False)
    if (not density and wide!=(version.strip()=='"titan-v2.3"')) or (wide and not transient):
        raise ValueError("Inconsistent compensated checkpoint")

    def remainder(key,expected,values):
        output = subprocess.check_output(
            ["h5dump","-y","-m","%.17g","-d","/state/"+key,path], text=True)
        shape,=re.findall(r"DATASPACE  SIMPLE \{ \( ([0-9, ]+) \)",output)
        block, = re.findall(r"DATA \{\n(.*?)\n\s*\}", output, re.S)
        tail = list(map(float,block.split(",")))
        if tuple(map(int,shape.split(",")))!=expected or len(tail)!=len(values) or any(
                not math.isfinite(lo) or hi+lo!=hi for hi,lo in zip(values,tail)):
            raise ValueError("Invalid low parts in "+key)
        return tail

    if density:
        data["rho_lo"] = remainder("rho_lo",(len(data["rho"]),),data["rho"])
    if wide:
        shape = (len(data["E_1"]),radiation["ngroups"])
        data["radiation_lo"] = remainder("E_lo",shape,data["E"])
        data["ir_lo"] = data["radiation_lo"][::shape[1]]
    elif transient and (density or version.strip()=='"titan-v2.2"'):
        data["ir_lo"] = remainder("ir_lo",(len(data["E_1"]),),data["E_1"])
    return config, clock if precise else clock[0], data


def shell_volume(a, b):
    """Spherical shell in cm³ from checkpoint radii, factored for thin cells."""
    if not 0 <= a < b < math.inf:
        raise ValueError("Invalid shell radii")
    return (4*math.pi/3)*(b-a)*(b*b+b*a+a*a)


def checkpoint_frames(root, first, last):
    """Pair accepted records and profiles with the exact same checkpoint clock."""
    config = None
    for frame, step in frames_for_steps(root, first, last):
        saved, clock, state = read(root/"ck"/f"ck_{int(step['step']):09d}.h5")
        if clock != float(step["t_s"]) or config is not None and saved != config:
            raise ValueError("Mismatched clock or configuration")
        config = saved
        yield frame, step, state


def check_control(base, trial, *, diffusion=False, momentum=False):
    """Allow exactly one declared, finite change. Preserve the input dictionaries."""
    if diffusion and momentum:
        raise ValueError("Select only one control")
    if momentum:
        group,name = "radiation","flux_tie_hi"
    elif diffusion:
        group,name = "convection","alpha_t"
    else:
        group,name = "solver","dterr_rtol"
    def split(config):
        controls = config[group].copy()
        value = controls.pop(name)
        if type(value) not in (int, float) or not math.isfinite(value):
            raise ValueError(f"Invalid {group}.{name}")
        return value, dict(config, **{group:controls})

    r, a = split(base)
    s, b = split(trial)
    if momentum:
        valid,requirement = r>0 and s==0,"change from positive to zero"
    elif diffusion:
        valid,requirement = min(r,s)>=0 and r!=s,"differ and be nonnegative"
    else:
        valid,requirement = 0<s<r,"decrease and remain positive"
    if not valid or a != b:
        raise ValueError(f"Only {group}.{name} may change and it must {requirement}")


def checkpoint_config(block):
    # h5dump encloses the multiline attribute in one pair of double quotes.
    raw = block.strip()
    if not raw.startswith('"') or not raw.endswith('"'):
        raise ValueError("Expected a quoted configuration")
    return tomllib.loads(raw[1:-1])


def outer_fields(a,b):
    """Align HDF5 blocks exactly when only the first sphere is split."""
    n,m = len(a["r"])-1,len(b["r"])-1
    cells = 1+m-n
    if not (m>n>=2 and a["r"][0]==b["r"][0]==0 and a["r"][1:]==b["r"][cells:]
            and all(x<y for x,y in zip(b["r"],b["r"][1:]))):
        raise ValueError("Expected subdivision of the central sphere alone")
    for name,x in a.items():
        y = b[name]
        face = name in ("r","m","u","w","F") or name.startswith("F_")
        # h5dump lists trailing components contiguously at each shell or face.
        width,rem = divmod(len(x),n+int(face))
        if rem or not width or len(y)!=width*(m+int(face)):
            raise ValueError("Different component counts for "+name)
        yield name,x[width:],y[cells*width:]


def compare(ref, trial, *, refine_time=False, vary_diffusion=False, momentum=False, split_core=False,
            no_convection=False, transient_ir=False, compensated_exchange=False, compensated_density=False,
            balanced_isotopes=False, chemistry_factor=None, h2_precond_reuse=False, h2_opaque_core=False):
    cfg, clock, a = read(ref,precise=True,include_h2=None if balanced_isotopes else True)
    other, stop, b = read(trial,precise=True,include_h2=None if balanced_isotopes else True)
    if sum((refine_time,vary_diffusion,momentum,split_core,no_convection,transient_ir,
            compensated_exchange,compensated_density,balanced_isotopes,h2_precond_reuse,h2_opaque_core,chemistry_factor is not None))>1:
        raise ValueError("Select only one control")
    if refine_time or vary_diffusion or momentum:
        check_control(checkpoint_config(cfg), checkpoint_config(other),diffusion=vary_diffusion,momentum=momentum)
    elif h2_precond_reuse or h2_opaque_core:
        key = "h2_precond_reuse" if h2_precond_reuse else "h2_opaque_core"
        base,control = checkpoint_config(cfg),checkpoint_config(other)
        if base["solver"].get(key,False) is not False:
            raise ValueError(f"Expected {key} disabled in the reference")
        base["solver"][key] = True
        if control["solver"].get(key) is not True or base!=control:
            raise ValueError(f"Expected only {key} to change")
    elif chemistry_factor is not None:
        base,control = checkpoint_config(cfg),checkpoint_config(other)
        if not 0 < chemistry_factor < math.inf or chemistry_factor == 1:
            raise ValueError("Expected a finite, positive, non-unit chemistry factor")
        if base["solver"].get("chemistry_rtol_factor",1) != 1:
            raise ValueError("Expected an unscaled reference")
        base["solver"]["chemistry_rtol_factor"] = chemistry_factor
        if base != control:
            raise ValueError("Expected only the requested chemistry factor change")
    elif balanced_isotopes:
        base,control = checkpoint_config(cfg),checkpoint_config(other)
        if (base["hydro"].get("balanced_isotope_flux",False) is not False or
                base["solver"].get("isotope_projection","extended")!="extended"):
            raise ValueError("Expected original isotope transport in the reference")
        base["hydro"]["balanced_isotope_flux"] = True
        base["solver"]["isotope_projection"] = "underflow"
        if base!=control or control["hydro"]["balanced_isotope_flux"] is not True:
            raise ValueError("Expected only the paired isotope changes")
    elif compensated_density:
        base,control=checkpoint_config(cfg),checkpoint_config(other)
        if base["hydro"].get("compensated_density",False) is not False:
            raise ValueError("Expected the original density solver")
        base["hydro"]["compensated_density"]=True
        if base!=control or control["hydro"]["compensated_density"] is not True:
            raise ValueError("Only compensated_density may be enabled")
    elif compensated_exchange:
        base,control=checkpoint_config(cfg),checkpoint_config(other)
        if base["radiation"].get("transient_ir") is not True or base["radiation"].get("compensated_exchange",False) is not False:
            raise ValueError("Expected the original transient IR solver")
        base["radiation"]["compensated_exchange"]=True
        if base!=control or control["radiation"]["compensated_exchange"] is not True:
            raise ValueError("Only compensated_exchange may be enabled")
    elif transient_ir:
        base,control = checkpoint_config(cfg),checkpoint_config(other)
        if (base["radiation"].get("transient_ir",False) is not False
                or control["radiation"].get("transient_ir") is not True):
            raise ValueError("Expected a stationary reference and a transient IR trial")
        base["radiation"]["transient_ir"] = True
        if base != control:
            raise ValueError("Other inputs changed with transient IR")
    elif no_convection:
        base,control = checkpoint_config(cfg),checkpoint_config(other)
        if base["convection"]["enabled"] is not True or control["convection"]["enabled"] is not False:
            raise ValueError("Expected a convection-on reference and convection-off trial")
        base["convection"]["enabled"] = False
        if base != control or any(b["w"]):
            raise ValueError("Changed other controls or retained turbulent velocity")
    elif cfg != other:
        raise ValueError("Different configuration")
    if clock != stop or (not split_core and a["r"] != b["r"]):
        raise ValueError("Different elapsed time or grid")
    if "rho_lo" in a or "rho_lo" in b:
        for data in (a,b):
            data.setdefault("rho_lo",[0.]*len(data["rho"]))
    if "ir_lo" in a or "ir_lo" in b:
        for data in (a,b):
            data.setdefault("ir_lo", [0.] * len(data["E_1"]))
            if "radiation_lo" not in data and ("radiation_lo" in a or "radiation_lo" in b):
                width=len(data["E"])//len(data["ir_lo"])
                data["radiation_lo"]=[0.]*len(data["E"])
                data["radiation_lo"][::width]=data["ir_lo"]
    if a.keys() != b.keys():
        raise ValueError("Different group or species counts")
    pairs = list(outer_fields(a,b)) if split_core else [(name,a[name],b[name]) for name in a]
    tails = {name:(x,y) for name,x,y in pairs if name in ("ir_lo","radiation_lo","rho_lo")}
    low = {"rho":tails.get("rho_lo"),"E":tails.get("ir_lo"),"E_1":tails.get("ir_lo")}
    if "radiation_lo" in tails:
        low["E"]=tails["radiation_lo"]
        width=len(low["E"][0])//len(tails["ir_lo"][0])
        for i in range(width):
            low[f"E_{i+1}"]=tuple(t[i::width] for t in low["E"])
    for name,x,y in pairs:
        if len(x) != len(y):
            raise ValueError("Different shapes for "+name)
        yield differences(clock[0], name, x, y, low.get(name))


def differences(time, name, x, y, low=None):
    gap = [abs(i-j) for i,j in zip(x,y,strict=True)]
    if low is not None:
        left,right = low
        width,rem = divmod(len(x),len(left))
        if rem or not width:
            raise ValueError("Different field and remainder shell counts")
        for k,(a,b) in enumerate(zip(left,right,strict=True)):
            i = k*width
            gap[i] = abs(math.fsum((x[i], -y[i], a, -b)))
    peak = max(gap)
    where = gap.index(peak) if peak else None
    scale = max(map(abs,x))
    return dict(time_s=time, field=name, entries=len(x), changed=sum(d!=0 for d in gap),
                reference_max_abs=scale, max_abs=peak, relative_sup=peak/scale if scale else None,
                max_fractional=max(d/v for d,v in zip(gap,x)) if name in ("rho","T") else None,
                trial_max_abs=max(map(abs,y)),
                max_abs_index=where+1 if where is not None else None,
                reference_at_change=x[where] if where is not None else None,
                trial_at_change=y[where] if where is not None else None)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    control = parser.add_mutually_exclusive_group()
    control.add_argument("--refine-time", action="store_true")
    control.add_argument("--vary-diffusion", action="store_true")
    control.add_argument("--compensated-density", action="store_true")
    control.add_argument("--balanced-isotopes", action="store_true")
    control.add_argument("--h2-opaque-core", action="store_true")
    control.add_argument("--h2-precond-reuse", action="store_true")
    control.add_argument("--chemistry-factor", type=float)
    control.add_argument("--compensated-exchange", action="store_true")
    control.add_argument("--transient-ir", action="store_true")
    control.add_argument("--momentum", action="store_true")
    control.add_argument("--split-core", action="store_true")
    control.add_argument("--no-convection", action="store_true")
    parser.add_argument("reference", type=Path)
    parser.add_argument("trial", type=Path)
    args = parser.parse_args()
    writer = None
    for row in compare(args.reference, args.trial, refine_time=args.refine_time,
                       vary_diffusion=args.vary_diffusion,momentum=args.momentum,split_core=args.split_core,
                       no_convection=args.no_convection,transient_ir=args.transient_ir,
                       compensated_exchange=args.compensated_exchange,compensated_density=args.compensated_density,
                       balanced_isotopes=args.balanced_isotopes, chemistry_factor=args.chemistry_factor,
                       h2_precond_reuse=args.h2_precond_reuse,h2_opaque_core=args.h2_opaque_core):
        if writer is None:
            writer = csv.DictWriter(sys.stdout, fieldnames=row, lineterminator="\n")
            writer.writeheader()
        writer.writerow(row)
