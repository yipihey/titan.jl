# Reassemble unweighted isotope balances on accepted source states.
using Titan, LinearAlgebra
using Titan.Trbdf2: _line_snapshot, GAMMA, C2, B_BDF, combine_bdf2_old
using Titan.Residuals: build_old_stage, _resid_ws
include(joinpath(pkgdir(Titan),"scripts","experiment.jl"))
include("burning_fixture.jl")
include("isotope_arithmetic.jl")
include("graded_face.jl")

function measure(label,root,n,out)
    dir = joinpath(root,string(n))
    _,c = Titan.load_checkpoint(joinpath(dir,"end-1.h5"))
    (;st,cfg,bc) = fixture(label,c.hydro.compatible_gravity_work)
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
            j = 2
            for k in 1:s.nz
                r = sink[:residual][(k-1)*L.neqn+L.iy0+j]
                row = (;n,i,stage,k,dt,r_cm=s.r[k+1],rho=s.rho[k],T=s.T[k],
                     mass=w.dmn[k],old=h.Y_nuc[j,k],Y=s.Y_nuc[j,k],reaction=weight*dt*w.dmθ[k]*w.Ydot_z[j,k],
                     residual=weight*dt*r,delta_Y=dt*r/w.dmn[k])
                Experiment.append_row(out,row)
            end
        end
        a=b
        println(i)
        flush(stdout)
    end
end
@assert Threads.nthreads()==BLAS.get_num_threads()==1
mode = basename(ARGS[2])
@assert mode in ("gravity","bounded","allfaces")
mode!="gravity" && install_graded(mode=="allfaces")
Base.invokelatest(measure,ARGS[1],ARGS[2],parse(Int,ARGS[3]),ARGS[4])
