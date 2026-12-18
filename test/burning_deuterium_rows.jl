# Reassemble unweighted isotope balances on accepted source states.
using Titan, LinearAlgebra
using Titan.Trbdf2: _line_snapshot, GAMMA, C2, B_BDF, combine_bdf2_old
using Titan.Residuals: build_old_stage, _resid_ws
include(joinpath(pkgdir(Titan),"scripts","experiment.jl"))
include("burning_fixture.jl")
include("isotope_arithmetic.jl")
include("balanced_faces.jl")

function measure(label,root,n,out,isotope;typed=false)
    dir = joinpath(root,string(n))
    _,c = Titan.load_checkpoint(joinpath(dir,"end-1.h5"))
    (;st,cfg,bc) = fixture(label,c.hydro.compatible_gravity_work;joint=typed)
    @assert cfg==c && !ispath(out)
    L = Experiment.check_layout(st,cfg)
    a = st
    for i in 1:count(startswith("end-"),readdir(dir))
        mid,c1 = Titan.load_checkpoint(joinpath(dir,"tr-$i.h5"))
        b,c2 = Titan.load_checkpoint(joinpath(dir,"end-$i.h5"))
        @assert c1==c2==cfg && b.step==st.step+i
        old = build_old_stage(a,cfg)
        hist = combine_bdf2_old(a,mid,cfg;bc,old_n=old)
        for (stage,s,h,dt,theta,weight) in ((1,mid,old,GAMMA*b.dt,0.5,1+B_BDF),
                                         (2,b,hist,C2*b.dt,1.,1.))
            sink = _line_snapshot(s,h,cfg,bc,L,dt,theta,nothing)
            w = _resid_ws(Float64,s.nz,L.ng,L.ns,s.nnuc)
            for j in (typed ? (2,3) : (isotope,)), k in 1:s.nz
                r = sink[:residual][(k-1)*L.neqn+L.iy0+j]
                row = (;n,i,stage,k,dt,r_cm=s.r[k+1],rho=s.rho[k],T=s.T[k],
                     mass=w.dmn[k],old=h.Y_nuc[j,k],Y=s.Y_nuc[j,k],reaction=weight*dt*w.dmθ[k]*w.Ydot_z[j,k],
                     residual=weight*dt*r,delta_Y=dt*r/w.dmn[k])
                Experiment.append_row(out,typed ? (;j,row...) : row)
            end
        end
        a=b
        println(i)
        flush(stdout)
    end
end

# Isolated replay of the same step with exactly one mask policy changed.
# Keep both alternatives separate and evaluate the original equations.
function guard_rows(root,out)
    @assert !ispath(out)
    dir = joinpath(root,"balanced","8")
    (;cfg,bc) = fixture("deuterium",true)
    load(file) = begin
        b,c = Titan.load_checkpoint(file)
        @assert cfg==c
        b
    end
    a = load(joinpath(dir,"end-10.h5"))
    ref = load(joinpath(dir,"end-11.h5"))
    L = Experiment.check_layout(a,cfg)
    for name in ("helium","guard")
        file = joinpath(root,"guard-mask.csv")
        mid,b = name=="guard" ? (load(file*".tr.h5"),load(file*".end.h5")) :
                                (load(joinpath(dir,"tr-11.h5")),ref)
        @assert b.step==ref.step==a.step+1 && b.dt==ref.dt && (b.time,b.time_lo)==(ref.time,ref.time_lo)
        old = build_old_stage(a,cfg)
        hist = combine_bdf2_old(a,mid,cfg;bc,old_n=old)
        for (stage,s,h,dt,theta,weight) in ((1,mid,old,GAMMA*b.dt,0.5,1+B_BDF),
                                          (2,b,hist,C2*b.dt,1.,1.))
            sink = _line_snapshot(s,h,cfg,bc,L,dt,theta,nothing)
            for j in 1:L.ny
                rows = [weight*dt*sink[:residual][(k-1)*L.neqn+L.iy0+j] for k in 1:s.nz]
                k = argmax(abs.(rows))
                Experiment.append_row(out,(;name,stage,j,k,peak=rows[k],absolute=sum(abs,rows),
                    signed=sum(rows),at32=rows[32],Y32=s.Y_nuc[j,32],dt=weight*dt))
            end
        end
    end
end
@assert Threads.nthreads()==BLAS.get_num_threads()==1
if ARGS[1]=="--guard"
    install_balanced()
    Base.invokelatest(guard_rows,ARGS[2],ARGS[3])
    exit()
end
mode = basename(ARGS[2])
if first(ARGS)=="--typed"
    @assert length(ARGS)==3 && mode in TYPED_BURNING_TRIALS
    burning_arithmetic(mode)
    for n in (8,16,32)
        Base.invokelatest(measure,"deuterium",ARGS[2],n,joinpath(ARGS[3],"$mode-$n.csv"),2;typed=true)
    end
    exit()
end
@assert mode in ("gravity","bounded","allfaces","balanced")
mode in ("bounded","allfaces") && install_graded(mode=="allfaces")
mode=="balanced" && install_balanced()
isotope = length(ARGS)==5 ? parse(Int,ARGS[5]) : 2
@assert isotope in (2,3)
Base.invokelatest(measure,ARGS[1],ARGS[2],parse(Int,ARGS[3]),ARGS[4],isotope)
