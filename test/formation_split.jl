# Isolated Newtonian energy conditioning experiment. Never continue these
# trial checkpoints in a normal driver. No accepted state is modified.
include("../scripts/refine_cloud_step.jl")
include("../scripts/verified_cloud.jl")
include("../scripts/cloud_window_steps.jl")
include("isotope_arithmetic.jl")
include("held_line_rows.jl")
using LinearAlgebra: BLAS

function install_split(paired)
    define_reference(;install=true)
    restore_error_reference()
    # e = (e-C) + C. Retain C times the continuity row even off the
    # nonlinear solution. The derivative path uses the same expression.
    marker = "conv_div + cond_div - turb_xch -\n                        rad_xch - src_nuc + src_nu"
    edits = [marker=>marker*" + (Main.E0_H*cfg.microphysics.x_primordial/Main.Titan.Constants.M_H)*R[off+L.id]"]
    paired && return install_factored(edits)
    change_method(Titan.Residuals,"src/hydro/ResidualAssembly.jl",
        ("7e488dfb5af5743429208859c5c1d89c7e7f5e25f86445a7d41f5ae661f24c3e",),
        "@noinline function _residual_core!(",edits)
end

function run_split(lit,root,out,mode;start=623,finish=627,bins=1)
    pin = joinpath(root,"pin","prefix.sha256")
    @assert start<finish && bins>0
    stop,cfg,bc = verified_replay_context(root,pin,start:finish)
    s = archived_cloud_state(root,cfg,start)
    @assert cfg.hydro.compatible_gravity_work && cfg.hydro.gravity===:newtonian
    @assert cfg.hydro.compensated_density && cfg.radiation.compensated_exchange
    @assert cfg.mesh.mode===:eulerian && cfg.mesh.regular_centre && s.r[1]==0
    @assert cfg.microphysics.include_deuterium && cfg.microphysics.include_nucnet
    @assert cfg.microphysics.eos===:free_energy && cfg.microphysics.kinetics===:primordial_coupled
    control = mode=="control"
    goals = if bins>1
        @assert finish==start+1 && !control
        [Titan.State.clock_after(_clock(s)...,stop.dt*(i/bins)) for i in 1:bins]
    elseif control
        [_clock(archived_cloud_state(root,cfg,i)) for i in start+1:finish]
    else
        [_clock(stop)]
    end
    mkdir(out)
    function record(mid,b,L,lines,res,ledger)
        save_checkpoint(joinpath(out,"tr-$(b.step).h5"),mid,cfg)
        record_lines(out,b,L,lines,res)
    end
    advance_window(lit,root,out,s,cfg,bc,goals,_->control;balanced=true,
                   record_thermal=true,observe_stage=record)
    @assert _clock(s)==_clock(stop)
    verify_cloud_inputs(root,pin,start:finish)
end

if abspath(PROGRAM_FILE)==@__FILE__
    @assert Threads.nthreads()==BLAS.get_num_threads()==1
    mode = basename(ARGS[3])
    @assert mode in ("control","split","paired")
    mode!="control" && install_split(mode=="paired")
    observe_lines()
    opts=length(ARGS)==3 ? (;) : (;start=parse(Int,ARGS[4]),finish=parse(Int,ARGS[5]),bins=parse(Int,ARGS[6]))
    Base.invokelatest(run_split,ARGS[1:3]...,mode;opts...)
end
