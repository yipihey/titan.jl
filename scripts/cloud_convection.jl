# Replay endpoint thermodynamics in the checkout that produced the cloud.
# julia --project=SOLVER scripts/cloud_convection.jl TABLE_ROOT OUT RUN STEP [...]
using Titan
using Titan.Constants: A_RAD
using Titan.PrimordialNet: I_H2
using Titan.Residuals: EqLayout, _resid_ws
using Titan.Trbdf2: H2Coupling
using Titan.ExplorerFrame: explorer_frame
using Titan.TDC: tdc_mlt_w
include("experiment.jl")
include("replay_tables.jl")

# Inspect the effect of the existing velocity smoothing at fixed state.
# The tracer flux is the mixing part of the m*xH₂ row, not a molecular
# mass flux. The linear comparison changes only the diffusivity factor.
function mixing_faces(s,cfg,sink)
    L = EqLayout(cfg)
    ws = _resid_ws(Float64,s.nz,L.ng,L.ns,s.nnuc)
    ws.wθ == s.w && ws.dθ == s.rho && ws.D_if == sink[:D_if] ||
        error("Mixing workspace does not describe the checkpoint")
    actual = zeros(s.nz+1)
    linear = similar(actual)
    fill!(linear,0.)
    raw = zeros(s.nz+1)
    for j in 2:s.nz
        a,b = j-1,j
        area = 4π*s.r[j]*s.r[j]
        rho = (s.rho[a]+s.rho[b])/2
        dr = (s.r[b]+s.r[b+1])/2 - (s.r[a]+s.r[b])/2
        conductance(D) = area*rho*D/dr
        conductance(ws.D_if[j]) == ws.C_mix[j] || error("Conductance mismatch at face $j")
        raw[j] = cfg.convection.alpha_d/3 * ws.ell_if[j] * max(s.w[j],0.)
        dx = ws.xθ[I_H2,b] - ws.xθ[I_H2,a]
        actual[j] = -ws.C_mix[j]*dx
        linear[j] = -conductance(raw[j])*dx
    end
    dm = sink[:h2_volume] .* s.rho
    (;actual,linear,raw,chem=ws.dx_dt[I_H2,:],rate=-diff(actual)./dm,linear_rate=-diff(linear)./dm)
end

# Reproduce the opacity interpolation used by the active solver. Older
# solvers save the two zone coefficients, newer ones save the face value.
function eddy_optical_depth(sink,rho,j)
    pair(v) = (v[j-1]+v[j])/2
    haskey(sink,:kap_if) != haskey(sink,:kap_tot) || error("Expected one eddy opacity representation")
    kap = haskey(sink,:kap_if) ? sink[:kap_if][j] : pair(sink[:kap_tot])
    tau = kap*pair(rho)*sink[:ell_if][j]
    0 <= tau < Inf || error("Invalid eddy optical depth at node $j")
    tau
end

# The explorer checks the *exact* H₂ populations. A different Julia
# optimization level may change the last bit even on the same machine.
function warn_replay_optimization(dir)
    path = joinpath(dir,"latest.toml")
    isfile(path) || return
    record = Experiment.TOML.parsefile(path)
    recorded = get(get(record,"runtime",Dict()),"opt_level",nothing)
    current = Int(Base.JLOptions().opt_level)
    if recorded !== nothing && recorded != current
        @warn "Exact H₂ population checks may differ at -O$current. Replay this run with -O$recorded."
    end
end

function inspect_cloud(root,out,dir,steps; observe=nothing)
    warn_replay_optimization(dir)
    bc = Experiment.read_boundary(joinpath(dir,"boundary.toml"))
    tables = replay_tables(root,dir)
    export_dir = joinpath(dir,"export")
    keys,_,names,frames = Titan.ExplorerFrame._read_index(joinpath(export_dir,"frames.json"))
    idx = only(findall(==("step"),names))
    mkdir(out)
    for step in steps
        path = joinpath(dir,"ck","ck_$(lpad(step,9,'0')).h5")
        s,cfg = load_checkpoint(path)
        s.step == step && cfg.mesh.regular_centre && s.r[1] == 0 && cfg.convection.enabled ||
            error("Expected regular centre with convection at step $step")
        lines = H2Coupling(tables,s.nz)
        sink = Dict{Symbol,Any}()
        replay = explorer_frame(s,cfg;bc,lines,sink) # also verifies endpoint populations
        saved = only(f for f in frames if f.s[idx]==step)
        saved.n == s.nz || error("Frame grid mismatch")
        open(joinpath(export_dir,"frames.f32")) do io
            seek(io,saved.off)
            vals = Vector{Float32}(undef,s.nz)
            for key in keys
                read!(io,vals)
                key in ("logrho","logT","logTrad","logm_o","xH2","h2_line_net","L_conv","cv_sup","cv_w","cv_Dmix") || continue
                v = only(v for (name,_,v) in replay.fields if name==key)
                isequal(vals,Float32.(v)) || error("Different $key in frame $step")
            end
        end
        mix = mixing_faces(s,cfg,sink)
        isnothing(observe) || observe(out,s,cfg,bc,sink)
        # Include the outer interface of every shell except the boundary.
        for k in 1:s.nz-1
            j = k+1
            pair(v) = (v[k]+v[j])/2
            power(i) = 4π*s.r[i]^2*sink[:F_conv][i]
            dm = sink[:h2_volume][k]*s.rho[k]
            a,U,sup = sink[:a_if][j],sink[:U_if][j],sink[:sup_if][j]
            loss = 2U*s.w[j]/a
            # This is the local steady root at fixed coefficients. The
            # actual w equation also includes time and nonlocal transport.
            w_local = tdc_mlt_w(a,U,sup)
            E = sum(view(s.E,:,k))
            p = sink[:p_gas][k]
            row = (;step,zone=k,time_s=s.time,r_outer_cm=s.r[j],dm_g=dm,
                rho=s.rho[k],T_K=s.T[k],Trad_K=(E/A_RAD)^0.25,p_gas=p,
                LTE_over_E=A_RAD*s.T[k]^4/E,LTE_over_3p=A_RAD*s.T[k]^4/(3p),
                cp=sink[:cp][k],delta=sink[:delta][k],
                tau_blob=eddy_optical_depth(sink,s.rho,j),
                sup,loss,w=s.w[j],w_local,F_conv=sink[:F_conv][j],
                conv_erg_g_s=(power(k)-power(j))/dm,
                h2_loss_erg_g_s=sink[:h2_loss][k]/s.rho[k],
                cs_tdc_cm_s=pair(sink[:cs_tdc]),D_cm2_s=sink[:D_if][j],linear_D_cm2_s=mix.raw[j],
                h2_tracer_g_s=mix.actual[j],linear_tracer_g_s=mix.linear[j],
                mix_dxH2_s=mix.rate[k],linear_mix_dxH2_s=mix.linear_rate[k],
                chemical_dxH2_s=mix.chem[k])
            Experiment.append_row(joinpath(out,"convection.csv"),row)
            k==1 && println(row)
        end
    end
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    inspect_cloud(ARGS[1:3]...,parse.(Int,ARGS[4:end]))
end
