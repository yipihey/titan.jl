# julia --project=SOLVER scripts/h2_exchange.jl TABLE_ROOT RUN PREFIX_SHA256 LAST_STEP NEW_DIR
# LAST_STEP covers 0 through LAST_STEP. A comma-separated list selects only those steps.
# Fixed-state residual comparisons. Never advance or overwrite the simulation.
using Titan
using Titan.Constants: H_PLANCK, EV_ERG
using Titan.Residuals: build_old_stage, idx_E, _resid_ws
using Titan.Trbdf2: H2Coupling, check_h2_mode, _line_snapshot, _transfer!, _with_lines
include(joinpath(dirname(Base.active_project()),"scripts","experiment.jl"))
include("replay_tables.jl")
include("verified_cloud.jl")

# Analytic cooling requires the legacy continuum. For CIA inputs, use
# two additional residuals on that same legacy continuum to isolate the
# positive control. Never infer an IR source by differencing opacities.
function legacy_control(cfg;analytic=false)
    d = Titan.Config.config_to_dict(cfg)
    hasproperty(cfg.microphysics,:cia_tables_sha256) && (d["microphysics"]["cia_tables_sha256"] = "")
    if analytic
        d["microphysics"]["include_h2_ali"] = false
        d["microphysics"]["h2_tables_sha256"] = ""
    end
    Titan.Config.config_from_dict(d)
end

function exchange(st,cfg,bc,lines,groups)
    check_h2_mode(st,cfg,lines)
    old = build_old_stage(st,cfg)
    L = EqLayout(cfg)
    snapshot(h,c=cfg) = _line_snapshot(st,h,c,bc,L,st.dt_next,1.,nothing)
    # Λ_line holds the explicit group sources (HD and atomic lines).
    # The residual reuses its workspace, so capture each value immediately.
    sources() = _resid_ws(Float64,st.nz,L.ng,L.ns,st.nnuc).Λ_line
    base = snapshot(old)
    group_lines = copy(sources())
    field = _transfer!(lines,base,cfg,bc)
    full = snapshot(_with_lines(old,field,st.nz))
    isequal(group_lines,sources()) || error("ALI changed group line sources")
    legacy = uses_cia(cfg) ? snapshot(old,legacy_control(cfg)) : base
    isequal(group_lines,sources()) || error("CIA changed group line sources")
    control = snapshot(old,legacy_control(cfg;analytic=true))
    any(!iszero,sources() .- group_lines) || error("Inactive analytic positive control")
    for key in (:kap_P,:kap_E,:emiss,:chi_m)
        isequal(base[key],full[key]) && isequal(legacy[key],control[key]) ||
            error("Continuum $key changed at step $(st.step)")
    end
    # Compare ALL rows, including both radiation moments and boundaries.
    V = full[:h2_volume]
    loss = V .* full[:h2_loss]
    gas = L.it:L.neqn:st.nz*L.neqn
    # Gravity work and any trapped radiation transport are added after
    # the line term, so gas-row differences can include roundoff.
    result = full[:residual] .- base[:residual]
    gas_error = sum(abs,result[gas] .- loss)
    result[gas] .= 0
    all(iszero,result) || error("Nonthermal residual change at step $(st.step) index $(findfirst(!iszero,result))")
    ir = idx_E(L,1):L.neqn:st.nz*L.neqn
    delta = legacy[:residual] .- control[:residual]
    analytic = sum(delta[ir])
    delta[ir] .= 0
    delta[gas] .= 0
    all(iszero,delta) || error("Analytic control changed additional rows")

    ws = lines.ws
    p = ws.pops
    net = V .* ws.Λ_net
    returned = V .* ws.Λ_cont
    # Bin *net line production*, before continuum absorption. A fraction of
    # the ro-vibrational lines can be above the first continuum group edge.
    band = zeros(L.ng)
    nH2 = lines.last.inputs.n[2]
    for k in eachindex(V), (i,tr) in enumerate(lines.tables.model.transitions)
        den = p[tr.l,k]*tr.Blu - p[tr.u,k]*tr.Bul
        band[groups[i]] += V[k]*nH2[k]*tr.ΔE*(p[tr.u,k]*tr.Aul*ws.β_eff[i,k] - den*ws.J_eff[i,k])
    end
    scale = sum(abs,net)
    (;step=st.step,time_s=st.time,nz=st.nz,T1_K=first(st.T),rho1_cgs=first(st.rho),
      analytic_control_erg_s=analytic,ir_lines=count(==(1),groups),lines=length(groups),
      ir_net_erg_s=first(band),above_ir_net_erg_s=sum(band[2:end]),net_erg_s=sum(net),
      continuum_return_erg_s=sum(returned),absolute_return_erg_s=sum(abs,returned),
      gas_loss_erg_s=sum(loss),escaped_erg_s=last(ws.luminosity),
      residual_l1=gas_error/scale,material_l1=sum(abs,loss .- (net .- returned))/scale,
      closure_l1=sum(abs,loss .- diff(ws.luminosity))/scale,
      max_population_change=maximum(abs,p .- st.h2_pops))
end

function audit(tables,root,manifest,last_step,out)
    steps = occursin(',',last_step) ? parse.(Int,split(last_step,',')) : (0:parse(Int,last_step))
    all(>=(0),steps) || error("Expected nonnegative steps")
    verify_cloud_inputs(root,manifest,steps)
    cfg = Titan.load_config(joinpath(root,"config.toml"))
    bc = Experiment.read_boundary(joinpath(root,"boundary.toml"))
    data = replay_tables(tables,cfg)
    groups = [1+searchsortedlast(cfg.radiation.edges_ev,H_PLANCK*tr.ν/EV_ERG)
              for tr in data.model.transitions]
    mkdir(out)
    lines = nothing
    for step in steps
        st,c = load_checkpoint(joinpath(root,@sprintf("ck/ck_%09d.h5",step)))
        st.step == step && cfg == c || error("Checkpoint mismatch at step $step")
        isnothing(lines) && (lines = H2Coupling(data,st.nz))
        row = exchange(st,cfg,bc,lines,groups)
        all(isfinite,values(row)) || error("Nonfinite exchange at step $step")
        Experiment.append_row(joinpath(out,"exchange.csv"),row)
    end
    verify_cloud_inputs(root,manifest,steps)
end

if abspath(PROGRAM_FILE) == @__FILE__
    audit(ARGS...)
end
