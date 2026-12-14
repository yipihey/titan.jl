# Offline only. Test rejection of a positive midpoint whose implied
# non-IR group energy would be negative at frozen transport and opacity.
include("cloud_saved_stages.jl")
using SHA: sha256
using Titan.Residuals: idx_E
using Titan.Constants: C_LIGHT

const attempt_file = Ref{String}()

function feasible_midpoint(st,L,cfg,dt,sink)
    cfg.mesh.mode === :eulerian && cfg.radiation.transient_ir || error("Need fixed Run 57 grid")
    w = _resid_ws(Float64,st.nz,L.ng,L.ns,st.nnuc)
    w.En == st.E && w.dmθ == sink[:dm] || error("Unexpected stage workspace")
    # At fixed opacity, emission, fluxes and work, the storage and
    # absorption terms are affine in the positive TR endpoint energy.
    # If even E=0 overshoots, count only that unavoidable excess.
    peak = nothing
    for k in 1:st.nz
        mass = w.dmθ[k]
        acoustic = mass*sink[:cs][k]^2
        0 < acoustic < Inf || error("Invalid acoustic scale")
        floor_power = largest = 0.
        group = 0
        for g in 2:L.ng
            rate = C_LIGHT*w.kap_E[g,k]
            slope = w.dVn[k]/dt + 0.5*mass*rate
            i = (k-1)*L.neqn + idx_E(L,g)
            excess = sink[:residual][i] - slope*st.E[g,k]
            isfinite(excess) && slope>0 || error("Invalid midpoint")
            floor_power += max(0.,excess)
            if excess > largest
                largest,group = excess,g
            end
        end
        erg = dt*(1+B_BDF)*floor_power
        fraction = erg/acoustic
        if isnothing(peak) || fraction > peak.fraction
            peak = (;shell=k,group,erg,acoustic,fraction)
        end
    end
    limit = cfg.solver.dterr_rtol
    retry = peak.fraction > limit
    Experiment.append_row(attempt_file[],(;tr_dt=dt,peak...,limit,retry))
    !retry
end

function install_trial(;monitor_only=false)
    path = joinpath(pkgdir(Titan),"src","solver","H2Coupling.jl")
    src = read(path,String)
    bytes2hex(sha256(src))=="e0b99754b387378e4a8915c595753f1d456a57d2351c1568aa217f6250effd2c" ||
        error("Expected Run 57 H2 solver")
    body = join(split(src,'\n')[211:243],"\n")
    marker = "_accept_ir!(st,old,sink,θ)"
    count(marker,body)==1 || error("Unexpected stage code")
    # Reuse rollback and halving for this trial only. The solver counts
    # this as a Newton rejection. Record the real reason separately.
    # In monitor mode attempts.csv still records the proposed decision.
    gate = "(θ != 0.5 || Main.feasible_midpoint(st,L,cfg,dt,sink)" *
           (monitor_only ? " || true" : "") * ") && "
    Base.include_string(Titan.Trbdf2,replace(body,marker=>gate*marker),"midpoint_trial")
end

function run_trial(lit,root,pin,out,steps)
    inputs = sort!(unique(vcat(steps.-1,steps)))
    verify_cloud_inputs(root,pin,inputs)
    tables = replay_tables(lit,root)
    mkdir(out)
    for k in steps
        dir = joinpath(out,string(k))
        attempt_file[] = joinpath(dir,"attempts.csv")
        # Work bound only. Incomplete or fallback steps fail the experiment.
        refine_cloud_step(tables,root,dir,k,[1];radiation=true,sensitivity_limit=8)
    end
    verify_cloud_inputs(root,pin,inputs)
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    install_trial()
    Base.invokelatest(run_trial,ARGS[1:4]...,parse.(Int,ARGS[5:end]))
end
