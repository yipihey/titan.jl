# Frozen endpoint opacity comparison against the actual upstream assembly.
include(joinpath(dirname(Base.active_project()),"scripts","experiment.jl"))
using Titan, ForwardDiff, Printf
using Titan.Trbdf2: _line_snapshot
using Titan.Residuals: _absorbing_front_chi, build_old_stage, _resid_ws
using Titan.Constants: C_LIGHT
using Titan.MultigroupRad: interface_chi
include("replay_tables.jl")

function sample_faces(root,step,out)
    path = joinpath(root,"ck",@sprintf("ck_%09d.h5",step))
    s,c = load_checkpoint(path)
    bc = Experiment.read_boundary(joinpath(root,"boundary.toml"))
    L = Experiment.check_layout(s,c)
    sink = _line_snapshot(s,build_old_stage(s,c),c,bc,L,s.dt,1.,nothing)
    w = _resid_ws(Float64,s.nz,L.ng,L.ns,s.nnuc)
    w.dmθ==sink[:dm] || error("Stale workspace")
    Experiment.append_row(joinpath(out,"inputs.csv"),(;nz=s.nz,step,hash=Experiment.digest(path)))
    for g in 1:L.ng, j in 2:s.nz
        i = j-1
        a,b = w.chi_m[g,i],w.chi_m[g,j]
        sa,sb = w.sig_s_m[g,i],w.sig_s_m[g,j]
        m,p,A = w.dmθ[i],w.dmθ[j],w.Aθ[j]
        h,slab = w.h_edd[g,j],c.radiation.slab_flux
        E,D = w.Eθ[g,i],w.Eθ[g,j]
        front(x,y) = _absorbing_front_chi(x,y,sa,sb,m,p,A,h,slab,
            E,D,w.emiss[g,i],w.emiss[g,j],w.kap_E[g,i],w.kap_E[g,j])
        old = _absorbing_front_chi(a,b,sa,sb,m,p,A,h,slab)
        base = interface_chi(a,b,m,p,A,slab)
        new = front(a,b)
        new==w.avchi[g,j] || error("Unexpected face opacity")
        inward = a-sa>b-sb
        deriv = inward ? ForwardDiff.derivative(x->front(x,b),a) : ForwardDiff.derivative(x->front(a,x),b)
        isfinite(deriv) || error("Non-finite face derivative")
        if old!=new || deriv<0
            row = (;nz=s.nz,step,g,j,a,b,sa,sb,m,p,A,h,E,D,old,new,base,deriv,
                   dacc=(new-old)*w.Fθ[g,j]/C_LIGHT)
            Experiment.append_row(joinpath(out,"faces.csv"),row)
        end
    end
    println((s.nz,step,L.ng))
end

function run_faces(lit,out,args...)
    mkdir(out)
    for arg in args
        root,steps = split(arg,":")
        replay_tables(lit,root)
        for step in parse.(Int,split(steps,","))
            sample_faces(root,step,out)
        end
    end
end

run_faces(ARGS...)
