# Pressure sensitivity at the last BDF2 stage of the two core replays.
# Usage: julia --project=SOLVER scripts/pressure_precision.jl REPLAYS TABLES NEW_CSV
using Titan
using Titan.Residuals
using Titan.MeshMotion: face_area, zone_volume
include("experiment.jl")
const RH = Titan.Residuals

# Match _eval_eos_cr's coupled branch. Hold the individual model atom
# outputs fixed, including when perturbing one primitive by one spacing.
function pressure_parts(s,c,k,cr,::Type{S}; density=s.rho[k], temperature=s.T[k],
                        nuclei=s.Y_nuc[:,k], chemistry=s.x_chem[:,k]) where S
    rho,T = S(density),S(temperature)
    Y,x = S.(nuclei),S.(chemistry)
    X,He,doh,nn = RH._chem_comp_from_nuc(S,rho,c,Y)
    d = RH.species_densities(rho,X,He,x[RH.I_HP],x[RH.I_H2],x[RH.I_HEP],x[RH.I_HEPP];
        xDp=x[RH.I_DP],xHD=x[RH.I_HD],include_D=true,d_over_h=doh)
    ions = RH._coupled_metal_comp(rho,c,Y)
    hi = ions === nothing ? Titan.FreeEnergyEOS.empty_heavy_ions(S) :
        RH.metal_ions_fixed_hhe(rho,T,d.nH2,d.nH,d.nHp,d.nHe,d.nHep,d.nHepp,d.ne,ions;
            par=RH.DEFAULT_HSPAR,mode=c.microphysics.metal_eos_mode)
    _,p = RH.eos_nonlte_dens(rho,T,d.nH2,d.nH,d.nHp,d.nHe,d.nHep,d.nHepp;
        nD=d.nD,nDp=d.nDp,nHD=d.nHD,n_n=nn,hi,
        cr_E_exc=S(cr.H.E_exc)+S(cr.He1.E_exc)+S(cr.He2.E_exc),
        cr_P_ub=S(cr.H.P_ub)+S(cr.He1.P_ub)+S(cr.He2.P_ub))
    t = Titan.TDC.tdc_pturb(S(s.w[k]),S(s.w[k+1]),rho,RH._tdc_par(c))
    (;p,t)
end

function pressure_zone(s,c,cols,k)
    p,_,_,cr = RH._eval_eos_cr(s.rho[k],s.T[k],c;
        Y_nuc=s.Y_nuc[:,k],x_chem=s.x_chem[:,k],E_g=s.E[:,k],
        dr=s.r[k+1]-s.r[k],N_col_H=cols[1][k],N_col_He1=cols[2][k],N_col_He2=cols[3][k])
    base=pressure_parts(s,c,k,cr,Float64)
    base.p == p || error("EOS path mismatch at shell $k")
    ref=pressure_parts(s,c,k,cr,BigFloat)
    total(q) = q.p+q.t
    rho_shift = total(pressure_parts(s,c,k,cr,BigFloat;density=nextfloat(s.rho[k]))) - total(ref)
    T_shift = total(pressure_parts(s,c,k,cr,BigFloat;temperature=nextfloat(s.T[k]))) - total(ref)
    (;base,ref,rho_shift,T_shift,cr)
end

function endpoint(table,n)
    header, data... = readlines(table)
    names = Symbol.(split(header, ','))
    rows = [NamedTuple{Tuple(names)}(split(line, ',')) for line in data]
    endpoints = filter(r -> parse(Int,r.bins)==n && r.point=="endpoint", rows)
    r = last(endpoints)
    parse(Int,r.bin)==n || error("Incomplete replay")
    (;r...,accepted_step=parse(Int,r.step)-1+length(endpoints))
end

function audit(s,c,row,k)
    c.microphysics.kinetics == :primordial_coupled && c.microphysics.include_deuterium &&
        c.mesh.geometry == :spherical && c.mesh.mode == :eulerian && !c.hydro.hydrostatic ||
        error("Expected a coupled, dynamic spherical cloud with deuterium")
    cols = RH.state_lyman_cols(s,c)
    l = pressure_zone(s,c,cols,k)
    r = pressure_zone(s,c,cols,k+1)
    mass(i) = s.rho[i]*zone_volume(s.r[i],s.r[i+1],true)
    M = (mass(k)+mass(k+1))/2
    A = face_area(s.r[k+1],true)
    s.time == parse(Float64,row.time_s) && s.step == row.accepted_step &&
        M == parse(Float64,row.eval_g) && s.u[k+1] == parse(Float64,row.new_u) ||
        error("Checkpoint and momentum stage differ")
    pl,pr = l.base.p+l.base.t, r.base.p+r.base.t
    pl > 0 && pr > 0 && eps(pl)==eps(pr) || error("Pressure spacings differ")
    jump = pl-pr
    pressure = A*jump/M
    pressure == parse(Float64,row.pressure) || error("Pressure path mismatch")
    excess = parse(Float64,row.excess_accel)
    quantum = A*eps(pl)/M
    units = jump/eps(pl)
    isinteger(units) || error("Pressure difference off lattice")
    # Nearest possible pressure jump at fixed geometry and fixed other forces.
    nearest = round(units-excess/quantum)
    ideal = pr + nearest*eps(pl)
    eps(ideal) == eps(pr) && ideal-pr == nearest*eps(pl) ||
        error("Nearest jump crosses pressure range")
    sum_jump = (BigFloat(l.base.p)-r.base.p)+(BigFloat(l.base.t)-r.base.t)
    ref_jump = (l.ref.p+l.ref.t)-(r.ref.p+r.ref.t)
    accel(dp) = Float64(dp*A/M)
    eos_shift = accel(ref_jump-jump)
    (;step=s.step,face=k,time_s=s.time,gas_l=l.base.p,gas_r=r.base.p,
        turb_l=l.base.t,turb_r=r.base.t,pressure,excess,quantum,units,
        nearest_excess=excess+(nearest-units)*quantum,
        sum_shift=accel(sum_jump-jump),eos_shift,ref_excess=excess+eos_shift,
        rho_left=accel(l.rho_shift),rho_right=-accel(r.rho_shift),
        T_left=accel(l.T_shift),T_right=-accel(r.T_shift))
end

function main(inputs,stages,out)
    ispath(out) && error("Choose a fresh output")
    rows = NamedTuple[]
    for grid in ("base","fine"), bins in (1,2,4)
        name = "bins-$bins.h5"
        path = joinpath(inputs,grid,name)
        digest = Experiment.digest(path)
        "$digest  $name" in readlines(joinpath(stages,grid,"files.sha256")) ||
            error("Input digest mismatch for $path")
        s,c = load_checkpoint(path)
        row = endpoint(joinpath(stages,grid,"momentum.csv"),bins)
        face = parse(Int,get(row,:face,"1"))
        check(bits) = setprecision(() -> audit(s,c,row,face),BigFloat,bits)
        a = check(128)
        all(isfinite,values(a)) || error("Nonfinite pressure result for $path")
        a == check(256) || error("Reference does not stabilize for $path")
        push!(rows,(;grid,bins,a...))
    end
    foreach(r -> Experiment.append_row(out,r),rows)
end
abspath(PROGRAM_FILE)==(@__FILE__) && main(ARGS...)
