# Replay endpoint thermodynamics in the checkout that produced the cloud.
# julia --project=SOLVER scripts/cloud_convection.jl TABLE_ROOT OUT RUN STEP [...]
using Titan
using Titan.Constants: A_RAD
using Titan.Trbdf2: H2Coupling
using Titan.ExplorerFrame: explorer_frame
using Titan.TDC: tdc_mlt_w
include("experiment.jl")

function inspect_cloud(root,out,dir,steps; observe=nothing)
    bc = Experiment.read_boundary(joinpath(dir,"boundary.toml"))
    tables = Experiment.H2Inputs.load(root)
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
                key in ("logrho","logT","logTrad","logm_o","xH2","h2_line_net","L_conv","cv_sup","cv_w") || continue
                v = only(v for (name,_,v) in replay.fields if name==key)
                isequal(vals,Float32.(v)) || error("Different $key in frame $step")
            end
        end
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
                tau_blob=pair(sink[:kap_tot])*pair(s.rho)*sink[:ell_if][j],
                sup,loss,w=s.w[j],w_local,F_conv=sink[:F_conv][j],
                conv_erg_g_s=(power(k)-power(j))/dm,
                h2_loss_erg_g_s=sink[:h2_loss][k]/s.rho[k])
            Experiment.append_row(joinpath(out,"convection.csv"),row)
            k==1 && println(row)
        end
    end
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    inspect_cloud(ARGS[1:3]...,parse.(Int,ARGS[4:end]))
end
