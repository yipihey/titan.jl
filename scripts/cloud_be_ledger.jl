# Reconstruct single-stage backward Euler on the fixed Run 60 mesh.
include("cloud_ledger_rows.jl")

function be_rows(lit,root,prefix,out,first_step,last_step)
    pin = joinpath(prefix,"prefix.sha256")
    verify_cloud_inputs(root,pin,first_step-1,last_step)
    state,cfg,bc = Experiment.restore(root)
    cfg.hydro.compatible_gravity_work && cfg.mesh.mode==:eulerian &&
        bc.outer_kind==:inflow && cfg.hydro.gravity==:newtonian || error("Expected Run 60 gravity")
    L = Experiment.check_layout(state,cfg)
    tables = replay_tables(lit,cfg)
    solver = readlines(joinpath(prefix,"solver.csv"))
    fields = split(solver[1],',')
    a = archived_cloud_state(root,cfg,first_step-1)
    for step in first_step:last_step
        b = archived_cloud_state(root,cfg,step)
        data = Dict(zip(fields,split(solver[step+1],',')))
        parse(Int,data["step"])==step && data["mode"] in ("be","be_fallback") &&
            parse(Float64,data["dt_s"])==b.dt && a.r==b.r || error("Expected BE at $step")
        old = build_old_stage(a,cfg)
        u = ledger_stage(b,old,cfg,bc,L,b.dt,1.,1.)
        # Endpoints save the refreshed populations. The held shell field
        # is unavailable. Bound its effect using the recorded L1 change.
        lines = H2Coupling(tables,b.nz)
        sink = _line_snapshot(b,old,cfg,bc,L,b.dt,1.,nothing)
        Titan.Trbdf2._transfer!(lines,sink,cfg,bc)
        isequal(lines.ws.pops,b.h2_pops) || error("Different H2 populations at $step")
        fresh = diff(lines.ws.luminosity)
        local_error = u.gas .+ b.dt .* fresh
        peak = argmax(abs.(local_error))
        acoustic = u.mass .* u.cs .^ 2
        relative = abs.(local_error) ./ acoustic
        start,stop = (_energy_components(s,cfg,bc.ext_halo) for s in (a,b))
        delta(key) = Float64(getproperty(stop,key)-getproperty(start,key))
        # The gas residual already includes (1−2θ)Q(b−a) with θ=1.
        # Remove that same term from the raw gravitational discrepancy.
        temporal = -self_quadratic(a,b)
        row = (;step,dt=b.dt,gas_row=u.matter,momentum=u.momentum,
            gravity=u.gravity,gravity_boundary=u.boundary,temporal,
            gas_storage=u.internal,dgas=delta(:E_int),dgrav=delta(:E_grav),
            dkin=delta(:E_kin),dturb=delta(:E_turb),drad=delta(:E_rad),
            radiation=sum(u.continuum),absolute=sum(abs,u.continuum),
            centre=u.continuum[1,1],rad_storage=sum(u.stored),
            escaped=last(lines.ws.luminosity),gross_line=sum(abs,fresh),
            peak,peak_erg=local_error[peak],peak_radius=b.r[peak+1],
            peak_T=b.T[peak],peak_mass=u.mass[peak],
            peak_scaled=argmax(relative),max_scaled=maximum(relative))
        Experiment.append_row(out,row)
        a = b
    end
    verify_cloud_inputs(root,pin,first_step-1,last_step)
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    ispath(ARGS[4]) && error("Use a new output file")
    be_rows(ARGS[1:4]...,parse.(Int,ARGS[5:6])...)
end
