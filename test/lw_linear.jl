# Change only the metric for the Krylov direction. All nonlinear
# convergence, line search, radiation and timestep checks remain native.
include("../scripts/refine_cloud_step.jl")
include("../scripts/verified_cloud.jl")
include("../scripts/cloud_window_steps.jl")
include("../scripts/cloud_gas_rows.jl")
using LinearAlgebra: BLAS
const NK = Titan.NewtonKrylov
const relaxed = Ref(false)
const reductions = Int[]

function linear_weights(st,L,trace,original)
    relaxed[] || return original
    # Compare against the same fractional scale used in the time
    # estimator. Apply it to LW alone, including face fluxes.
    trial = NK._trial_weights(st,L,trace)
    result = copy(original)
    for j in 1:st.nz+1, row in (Titan.Residuals.idx_E(L,3),Titan.Residuals.idx_F(L,3))
        i = (j-1)*L.neqn+row
        @assert 0<=trial[i]<=original[i]
        result[i] = trial[i]
    end
    push!(reductions,count(result .< original))
    result
end

function install_linear(root)
    file,code = source_function(root,"solver/NewtonScaling.jl","_row_weights";
        supported=("1d8811d54c97fed49b21dec771d794b8c747b608de27786e2b8852dd17da784a",))
    @assert count("1e-10",code)==2
    Base.include_string(NK,replace(code,"1e-10"=>"0.05","_row_weights"=>"_trial_weights"),file)
    file,code = source_function(root,"solver/NewtonKrylov.jl","newton_solve!";
        supported=("1ee9b634beacd23ba899952cb1fb763b973551356c14737204903f22ce25d9f8",))
    for (old,new) in ("has_fm_r = any(nk.floor_mask)"=>"has_fm_r = any(nk.floor_mask)\n                linear = Main.linear_weights(st,L,trace_x_weight,w_row)",
                      "ωg_i = w_row[i] /"=>"ωg_i = linear[i] /")
        @assert count(old,code)==1
        code=replace(code,old=>new)
    end
    Base.include_string(NK,code,file)
end

function run_linear(lit,root,out,numbers...)
    @assert BLAS.get_num_threads()==Threads.nthreads()==1
    cfg=Titan.load_config(joinpath(root,"config.toml"))
    bc=Experiment.read_boundary(joinpath(root,"boundary.toml"))
    @assert cfg.radiation.edges_ev[2:3]==[11.2,13.58993546844375] && cfg.solver.precond_lw
    mkdir(out)
    for (j,number) in enumerate(numbers)
        i=parse(Int,number)
        expected=archived_cloud_state(root,cfg,i)
        for mode in (j==1 ? ("warm","control","linear") : ("control","linear"))
            dir=mkdir(joinpath(out,"$number-$mode"))
            state=archived_cloud_state(root,cfg,i-1)
            relaxed[]=mode=="linear"
            empty!(reductions)
            advance_window(lit,root,dir,state,cfg,bc,[_clock(expected)],k->!relaxed[];balanced=true)
            @assert _clock(state)==_clock(expected)
            if relaxed[]
                @assert minimum(reductions)>0
                Experiment.append_row(joinpath(out,"weights.csv"),
                    (;step=i,calls=length(reductions),fewest=minimum(reductions),most=maximum(reductions)))
            else
                @assert isequal(state,expected) && isempty(reductions)
            end
        end
    end
end
@assert Base.isprecompiled(Base.PkgId(Titan))
install_linear(ARGS[2])
Base.invokelatest(run_linear,ARGS...)
