# Change only the metric for the Krylov direction. All nonlinear
# convergence, line search, radiation and timestep checks remain native.
include("../scripts/refine_cloud_step.jl")
include("../scripts/verified_cloud.jl")
include("../scripts/cloud_window_steps.jl")
include("../scripts/cloud_gas_rows.jl")
include("lw_error_terms.jl")
using LinearAlgebra: BLAS
const NK = Titan.NewtonKrylov
const relaxed = Ref(false)
const reductions = Int[]
const setup_ns = UInt64[]
const transfer_ns = UInt64[]

# Measure only the extra angular preconditioner and the molecular line
# sweeps. The other work in a step includes radiation residuals and Jv.
function install_timers(root)
    file,code = source_function(root,"solver/GMRES.jl","gmres_solve!";
        supported=("e331490899eeee2c8832d0b5d9a9e50e910c46ca5f3795a5c8b00b31cf2b7995",))
    first = "response = _lw_response("
    last = "nk.lw_factor = _angular_factor(nk,L,response)"
    @assert count(first,code)==count(last,code)==1
    Base.include_string(NK,replace(code,first=>"start_ns = time_ns()\n"*first,
        last=>last*"\npush!(Main.setup_ns,time_ns()-start_ns)"),file)
    file,code = source_function(root,"solver/H2Coupling.jl","_transfer!";
        supported=("c0b821a6b40d93c573dcd0a8b81ecafd4ed82ce43271195b89c793939a77f947",))
    first = "continuum = _line_continuum("
    last = "lines.last = _LastTransfer("
    @assert count(first,code)==count(last,code)==1
    Base.include_string(Titan.Trbdf2,replace(code,first=>"start_ns = time_ns()\n"*first,
        last=>"push!(Main.transfer_ns,time_ns()-start_ns)\n"*last),file)
end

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
            empty!(setup_ns)
            empty!(transfer_ns)
            empty!(history)
            advance_window(lit,root,dir,state,cfg,bc,[_clock(expected)],k->!relaxed[];balanced=true)
            @assert _clock(state)==_clock(expected)
            if timed_setup
                @assert !isempty(setup_ns) && !isempty(transfer_ns)
                @assert !isempty(history)
                for row in history
                    Experiment.append_row(joinpath(dir,"errors.csv"),row)
                end
                Experiment.append_row(joinpath(out,"timers.csv"),(;step=i,mode,
                    assemblies=length(setup_ns),setup_s=sum(setup_ns)*1e-9,
                    transfers=length(transfer_ns),transfer_s=sum(transfer_ns)*1e-9))
            end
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
const timed_setup = first(ARGS)=="--time-setup"
if timed_setup
    popfirst!(ARGS)
    install_timers(ARGS[2])
    install_error_trace()
end
install_linear(ARGS[2])
Base.invokelatest(run_linear,ARGS...)
