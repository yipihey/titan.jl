# A diagnostic backward Euler stage, separate from accepted simulation steps.
using Titan
using Titan.Residuals, Titan.H2Lines, Titan.NewtonKrylov
include("experiment.jl")
include("gravity_power.jl")
include("h2_inputs.jl")

function evaluate_stage(st,old,cfg,bc,L,dt;thermal=nothing,kwargs...)
    sc = compute_scales(st,cfg;dt,rad_therm_fixed=thermal)
    δ = zeros((st.nz+1)*L.neqn)
    R = similar(δ)
    diag_out = Dict{Symbol,Any}()
    residual!(R,δ,st,old,sc,cfg,bc,L,dt,1.0;diag_out,kwargs...)
    R,diag_out
end

function transfer(st,cfg,bc,L,dt,tables,ws)
    # The diagnostic predates explicit level populations in SimState.
    prep = hasproperty(st,:nh2lev) && st.nh2lev>0 ? (;prepare_h2=true) : (;)
    _,sink = evaluate_stage(st,build_old_stage(st,cfg),cfg,bc,L,dt;prep...)
    gas = [Residuals._line_colliders(cfg,st.rho[k],view(st.x_chem,:,k),view(st.Y_nuc,:,k)) for k in 1:st.nz]
    n = map(name->getproperty.(gas,name),(:nH,:nH2,:nHe,:nHp,:ne))
    pt = Titan.MultigroupOpacity.get_opacity_table(st.ngroups,cfg.radiation.edges_ev).pt
    input = (;ρ=st.rho,T=st.T,κ=sink[:kap_P],emiss=sink[:emiss],edges=cfg.radiation.edges_ev)
    continuum = Titan.Trbdf2._line_continuum(input,tables.model.transitions)
    field = material_field!(ws,tables,st.r,st.rho,st.T,n...,continuum;u=st.u,T_cmb=cfg.radiation.t_cmb,tol=1e-12)
    field,pt.g_ir
end

function check_rows(st,old,cfg,bc,L,dt,ir)
    # Removing analytic H₂ exchange changes both gas and IR equally and
    # oppositely. Only the line divergence remains in the combined equation.
    initial = build_old_stage(st,cfg)
    for total in (false,true)
        thermal = fill(total,st.nz)
        base,_ = evaluate_stage(st,initial,cfg,bc,L,dt;thermal)
        line,sink = evaluate_stage(st,old,cfg,bc,L,dt;thermal)
        gas = L.it:L.neqn:st.nz*L.neqn
        rad = idx_E(L,ir):L.neqn:st.nz*L.neqn
        other = setdiff(eachindex(base),gas,rad)
        @assert line[other] == base[other]
        expected = sink[:h2_loss] .* old.dV
        diff = line[gas]-base[gas]
        total || (diff .+= line[rad]-base[rad])
        err = sum(abs,diff-expected)/sum(abs,expected)
        println((;total,err,delta_ir=sum(line[rad]-base[rad]),gas_sum=sum(diff),line_power=sum(expected)))
        flush(stdout)
    end
end

function check_stage(args)
    root,out = args[1:2]
    nz = parse(Int,args[3])
    tables = H2Inputs.load(root)
    st,cfg,bc = Titan.ABN02.production(:eulerian;nz)
    L = EqLayout(cfg)
    dt = parse(Float64,args[4])
    mkdir(out)
    Experiment.toml(joinpath(out,"study.toml"),Dict("argv"=>args, "dt_s"=>dt, "nz"=>nz,
        "method"=>"diagnostic backward Euler", "accepted_steps"=>0,
        "tables_sha256"=>Experiment.digest(H2Inputs.TABLES),
        "source"=>readchomp(`git rev-parse HEAD`),
        "dirty"=>!isempty(readchomp(`git status --porcelain`))))
    for compatible in (false,true)
        d = Titan.Config.config_to_dict(cfg)
        d["hydro"]["compatible_gravity_work"] = compatible
        trial = Titan.Config.config_from_dict(d)
        dir = mkdir(joinpath(out,string(compatible)))
        Experiment.initialize(dir,(;st,cfg=trial,bc))
        for lines in (false,true)
            measure(st,trial,bc,L,dt,tables,lines,dir)
        end
    end
end

function measure(st,cfg,bc,L,dt,tables,lines,dir)
    nz = st.nz
    ws = H2ALIWorkspace(nz,tables.model)
    field,ir = lines ? transfer(st,cfg,bc,L,dt,tables,ws) : (nothing,0)
    guess = copy(st)
    snapshot(s) = Titan.EnergyLedger.energy_snapshot(s,cfg;ext_halo=bc.ext_halo)
    start = snapshot(st)
    for iteration in 1:3
        old = build_old_stage(st,cfg;h2_field=field)
        lines && iteration == 1 && check_rows(st,old,cfg,bc,L,dt,ir)
        nk = NKWorkspace(L.neqn,nz+1;max_gmres=cfg.solver.gmres_max_iter)
        timed = @timed newton_solve!(guess,old,nk,cfg,bc,L,dt,1.0)
        sol = timed.value
        sol.converged || error("Newton failed at radiation iteration $iteration, $sol")
        held,escaped,changed = 0.0,0.0,missing
        if lines
            _,sink = evaluate_stage(guess,old,cfg,bc,L,dt)
            field,ir = transfer(guess,cfg,bc,L,dt,tables,ws)
            dv = [zone_volume(guess.r[k],guess.r[k+1],true) for k in 1:nz]
            loss = dv .* sink[:h2_loss]
            flux = diff(ws.luminosity)
            held,escaped = sum(loss),last(ws.luminosity)
            changed = sum(abs,loss-flux)/sum(abs,flux)
        end
        ledger = Titan.EnergyLedger.check_step_energy(st,guess,cfg,bc,dt,1.0)
        stop = snapshot(guess)
        dU = stop.E_grav-start.E_grav
        gravity_work = dt*gravity_power(st,guess,bc,1.0)
        imbalance = ledger.imbalance + dt*held
        row = (;lines,compatible=cfg.hydro.compatible_gravity_work,iteration,dt,sol.niters,sol.dmax,
            sol.trueres,Tc=guess.T[1],ρc=guess.rho[1],held,escaped,changed,
            d_int=stop.E_int-start.E_int,d_kin=stop.E_kin-start.E_kin,d_turb=stop.E_turb-start.E_turb,
            d_rad=stop.E_rad-start.E_rad,dU,gravity_work,gravity_gap=dU+gravity_work,
            ledger.dE_tot,ledger.flux_work,ledger.src_net,imbalance,
            seconds=timed.time,allocated=timed.bytes,peak=Int(Sys.maxrss()))
        println(row)
        flush(stdout)
        Experiment.append_row(joinpath(dir,"stage.csv"),row)
    end
end
abspath(PROGRAM_FILE) == (@__FILE__) && check_stage(ARGS)
