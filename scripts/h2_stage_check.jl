# A diagnostic backward Euler stage, separate from accepted simulation steps.
using Titan
using Titan.Residuals, Titan.H2Lines, Titan.NewtonKrylov
include("experiment.jl")
include("h2_inputs.jl")

function evaluate_stage(st,old,cfg,bc,L,dt;thermal=nothing)
    sc = compute_scales(st,cfg;dt,rad_therm_fixed=thermal)
    δ = zeros((st.nz+1)*L.neqn)
    R = similar(δ)
    diag_out = Dict{Symbol,Any}()
    residual!(R,δ,st,old,sc,cfg,bc,L,dt,1.0;diag_out)
    R,diag_out
end

function transfer(st,cfg,bc,L,dt,tables,ws)
    _,sink = evaluate_stage(st,build_old_stage(st,cfg),cfg,bc,L,dt)
    gas = [Residuals._line_colliders(cfg,st.rho[k],view(st.x_chem,:,k),view(st.Y_nuc,:,k)) for k in 1:st.nz]
    n = map(name->getproperty.(gas,name),(:nH,:nH2,:nHe,:nHp,:ne))
    pt = Titan.MultigroupOpacity.get_opacity_table(st.ngroups,cfg.radiation.edges_ev).pt
    χ = st.rho .* sink[:kap_P][pt.g_ir,:]
    field = material_field!(ws,tables,st.r,st.rho,st.T,n...,χ;u=st.u,T_cmb=cfg.radiation.t_cmb,tol=1e-12)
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
    Experiment.initialize(out,(;st,cfg,bc))
    ws = H2ALIWorkspace(nz,tables.model)
    field,ir = transfer(st,cfg,bc,L,dt,tables,ws)
    guess = copy(st)
    for iteration in 1:3
        old = build_old_stage(st,cfg;h2_field=field)
        iteration == 1 && check_rows(st,old,cfg,bc,L,dt,ir)
        nk = NKWorkspace(L.neqn,nz+1;max_gmres=cfg.solver.gmres_max_iter)
        timed = @timed newton_solve!(guess,old,nk,cfg,bc,L,dt,1.0)
        sol = timed.value
        sol.converged || error("Newton failed at radiation iteration $iteration, $sol")
        _,sink = evaluate_stage(guess,old,cfg,bc,L,dt)
        field,ir = transfer(guess,cfg,bc,L,dt,tables,ws)
        dv = [Titan.MeshMotion.zone_volume(guess.r[k],guess.r[k+1],true) for k in 1:nz]
        held = dv .* sink[:h2_loss]
        flux = diff(ws.luminosity)
        ledger = Titan.EnergyLedger.check_step_energy(st,guess,cfg,bc,dt,1.0)
        row = (;iteration,dt,sol.niters,sol.dmax,sol.trueres,Tc=guess.T[1],ρc=guess.rho[1],
            held=sum(held),escaped=last(ws.luminosity),changed=sum(abs,held-flux)/sum(abs,flux),
            imbalance=ledger.imbalance+dt*sum(held),seconds=timed.time,allocated=timed.bytes,peak=Sys.maxrss())
        println(row)
        flush(stdout)
        Experiment.append_row(joinpath(out,"stage.csv"),row)
    end
end
abspath(PROGRAM_FILE) == (@__FILE__) && check_stage(ARGS)
