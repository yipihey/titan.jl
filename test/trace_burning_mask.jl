# Probe the actual projection and final merit for a depleted isotope.
using Titan, LinearAlgebra
using Titan.NewtonKrylov: NKWorkspace
using Titan.Trbdf2: advance_step!
include(joinpath(pkgdir(Titan),"scripts","experiment.jl"))
include("burning_fixture.jl")
include("isotope_arithmetic.jl")
include("balanced_faces.jl")

function capture(phase,nk,L,it,theta,st,old,weight,scale,residual,d,limit,peak)
    k,j = helium ? (32,3) : (27,2)
    idx = (k-1)*L.neqn+L.iy0+j
    r,s,w = residual[idx],scale[idx],weight[idx]
    @assert s>0
    Experiment.append_row(output,(;theta,it,phase,Y=st.Y_nuc[j,k],previous=old.Y_nuc[j,k],
       mask=Int(nk.floor_mask[idx]),delta=d[idx],residual=r,scale=s,weight=w,
       relative=abs(r)/s,weighted=w*(abs(r)/s),limit,peak))
end

function instrument()
    mask = "if _augment_active_floor_mask!(nk, st, L, underflow_guard;"
    solve = "merit0 = 0.0\n            @inbounds for i in 1:n"
    accept = "return (converged = true, niters = it, dmax = (qs_conv"
    change_method(Titan.NewtonKrylov,"src/solver/NewtonKrylov.jl",
      ("1ee9b634beacd23ba899952cb1fb763b973551356c14737204903f22ce25d9f8",),
      "function newton_solve!(",[
        mask=>"Main.capture(:predict,nk,L,it,θ,st,old,w_row,row_mer,nk.R0,nk.δ,0.05*max(tol,trueres),trueres)\n"*mask,
        solve=>"Main.capture(:solve,nk,L,it,θ,st,old,w_row,row_mer,nk.R0,nk.δ,tol,trueres)\n"*solve,
        accept=>"Main.capture(:accept,nk,L,it,θ,st,old,_row_weights(st,L,trace_x_weight),row_mer,nk.R_try,nk.δ,tr_cap,tr_f)\n"*accept])
end

function replay(dir)
    (;cfg,bc) = fixture("deuterium",true)
    step = helium ? 11 : 13
    a,c = Titan.load_checkpoint(joinpath(dir,"end-$(step-1).h5"))
    tr,d = Titan.load_checkpoint(joinpath(dir,"tr-$step.h5"))
    target,e = Titan.load_checkpoint(joinpath(dir,"end-$step.h5"))
    @assert c==d==e==cfg
    L = Experiment.check_layout(a,cfg)
    nk = NKWorkspace(L.neqn,a.nz+1;max_gmres=cfg.solver.gmres_max_iter)
    mid = copy(a)
    r = advance_step!(a,nk,cfg,bc,L;dt_cap=target.dt,st_g_out=mid)
    @show r.ok r.niters r.err_est isequal(mid,tr) isequal(a,target)
    @assert r.ok && r.mode==:trbdf2 && a.dt==target.dt && (a.time,a.time_lo)==(target.time,target.time_lo)
    if guard
        @assert !ispath(output*".tr.h5") && !ispath(output*".end.h5")
        save_checkpoint(output*".tr.h5",mid,cfg)
        save_checkpoint(output*".end.h5",a,cfg)
    else
        @assert isequal(mid,tr) && isequal(a,target)
    end
end

const output = ARGS[3]
const helium = length(ARGS)==4
const guard = helium && ARGS[4]=="guard"
@assert length(ARGS)==3 || (helium && ARGS[4] in ("helium","guard") && ARGS[2]=="balanced")
@assert Threads.nthreads()==BLAS.get_num_threads()==1 && !ispath(output)
@assert ARGS[2] in ("gravity","bounded","balanced")
ARGS[2]=="bounded" && install_graded(false)
ARGS[2]=="balanced" && install_balanced()
guard && isotope_projection()
instrument()
Base.invokelatest(replay,joinpath(ARGS[1],ARGS[2],"8"))
