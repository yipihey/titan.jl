# Compare first-step boundary transport in fresh z19 runs. Read only the
# initial pair of checkpoints, which can be audited during a longer run.
# julia --project=. scripts/initial_bath.jl NEW_DIR ZERO_FLUX MOVING_BATH
include("h2_interval.jl")
using Titan.Constants: A_RAD
using Titan.MultigroupRad: planck_dB_group_fracs!

function startup(dir)
    a,cfg = load_checkpoint(joinpath(dir,"ck","ck_000000000.h5"))
    b,cfg1 = load_checkpoint(joinpath(dir,"ck","ck_000000001.h5"))
    cfg == cfg1 && a.step == 0 && a.time == 0 && b.step == 1 && a.r == b.r ||
        error("Expected the first two states on one grid")
    bc = Experiment.read_boundary(joinpath(dir,"boundary.toml"))
    bc.rad_outer === :cmb && bc.T_rad_outer == cfg.radiation.t_cmb > 0 &&
        cfg.mesh.mode === :eulerian && bc.u_outer == a.u[end] ||
        error("Expected the fixed-grid background experiment")
    row = first(rows(joinpath(dir,"solver.csv")))
    row["mode"] == "trbdf2" && row["step"] == "1" &&
        parse(Float64,row["dt_s"]) == b.time > 0 || error("Expected TR-BDF2 with recorded step size")
    e0 = endpoint(a,cfg,bc)
    e1 = endpoint(b,cfg,bc)
    (;a,b,cfg,bc,dE=e1.total-e0.total,dRad=e1.rad-e0.rad)
end

function audit_startup(out,zero_dir,moving_dir)
    x,y = startup(zero_dir),startup(moving_dir)
    x.cfg == y.cfg && x.b.time == y.b.time &&
        read(joinpath(zero_dir,"boundary.toml")) == read(joinpath(moving_dir,"boundary.toml")) ||
        error("Different controls, step size or boundary")
    for name in fieldnames(typeof(x.a))
        name === :F && continue
        isequal(getfield(x.a,name),getfield(y.a,name)) || error("Initial $name differs")
    end
    s = y.a
    T = y.bc.T_rad_outer
    w = planck_dB_group_fracs!(zeros(s.ngroups),T,s.ngroups,y.cfg.radiation.edges_ev)
    dipole = (4/3)*A_RAD*T^4 .* w
    all(iszero,x.a.F) && s.F == dipole * transpose(-s.u) ||
        error("Expected zero flux and the comoving blackbody dipole")
    # For gamma = 2-sqrt(2), the old endpoint has quadrature weight
    # gamma*A_BDF/2 = 1/(2sqrt(2)). The change in subsequent stage
    # solutions also contributes, so this term alone is a prediction.
    area = 4π*s.r[end]^2
    predicted = area * (-(4/3)*s.u[end]*A_RAD*T^4) * y.b.time / (2sqrt(2.0))
    predicted > 0 || error("Expected inflow")
    result = (;zero=basename(zero_dir),moving=basename(moving_dir),nz=s.nz,dt_s=y.b.time,
        predicted_erg=predicted,zero_dE_erg=Float64(x.dE),moving_dE_erg=Float64(y.dE),
        zero_dRad_erg=Float64(x.dRad),moving_dRad_erg=Float64(y.dRad),
        observed_fraction=Float64((x.dE-y.dE)/predicted))
    Experiment.append_row(joinpath(mkdir(out),"startup.csv"),result)
    println(result)
end

abspath(PROGRAM_FILE)==(@__FILE__) && audit_startup(ARGS...)
