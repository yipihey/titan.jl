# One optional correction of group 2 on combined rows before each H2
# refresh. Only in this offline comparison. Reuse all solver checks.
include("formation_split.jl")
using Titan.Residuals: idx_E
const TS = Titan.Trbdf2
const proposals = NamedTuple[]

function correct_group2(st,old,nk,cfg,bc,L,dt,θ,before,status,iteration)
    check = nk.step_check
    @assert check !== nothing && check.combined==before[:rad_therm]
    @assert cfg.radiation.compensated_exchange && size(st.E_lo,1)==L.ng
    mask = trues(length(nk.floor_mask))
    idx(k) = (k-1)*L.neqn+idx_E(L,2)
    for k in 1:st.nz
        mask[idx(k)] = !check.combined[k] || nk.floor_mask[idx(k)]
    end
    trial = copy(st)
    tol = cfg.solver.newton_tol
    change = TS._thermal_proposal!(trial,L,dt,θ,before[:residual],before[:dm],before[:cs],
        before[:kap_E],check.combined,mask,tol,tol-status.dmax;include_ir=false)
    for k in 1:st.nz,g in 1:L.ng
        (g==2 && !mask[idx(k)]) && continue
        @assert (trial.E[g,k],trial.E_lo[g,k])==(st.E[g,k],st.E_lo[g,k])
    end
    result = TS._check_thermal_trial!(st,trial,old,nk,cfg,bc,L,dt,θ,before,status,check,change)
    after,updated = isnothing(result) ? (before,status) : result
    group(s) = sum(k->abs(s[:residual][idx(k)]),1:st.nz)
    gross(s) = TS._radiation_residual_sum(s[:residual],L,st.nz)
    push!(proposals,(;dt,θ,iteration,change,taken=Int(!isnothing(result)),eligible=count(!,mask),
        group_before=group(before),group_after=group(after),all_before=gross(before),all_after=gross(after)))
    after,updated
end

@assert Threads.nthreads()==BLAS.get_num_threads()==1
file = joinpath(pkgdir(Titan),"src","solver","ThermalClosure.jl")
@assert Experiment.digest(file)=="c76f263f433caaa444891b3e95f785dc12573d49e8ba7ceb09fabd251ce02ca6"
install_split(true)
observe_lines(;before_refresh="sink,status = Main.correct_group2(st,coupled,nk,cfg,bc,L,dt,θ,sink,status,iteration)")
Base.invokelatest(run_split,ARGS...,"group2")
for row in proposals
    Experiment.append_row(joinpath(ARGS[3],"proposals.csv"),row)
end
