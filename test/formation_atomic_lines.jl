# Attribute the group 2 response on copies of the peak-shell states.
include("measure_formation_group2.jl")
using Titan.Residuals: _eval_eos_cr
const tracing_atom = Ref(false)
const transitions = NamedTuple[]

function observe_atom()
    bb = "dL = ln.ΔE * bA * (n_lev[ln.u] * (one(S) + nbar) - n_lev[ln.l] * ln.g_ratio * w_ul * nbar)"
    two = "dL = tp.ΔE * tp.A2 * (n_lev[tp.u] - n_lev[tp.l] * rev)"
    function hook(t,kind,rate,ratio,atten,stim,absorb)
        """
        if Main.tracing_atom[] && g==2
            push!(Main.transitions,(;Z=cr.Z,kind=$kind,l=$t.l,u=$t.u,nl=cr.shell_n[$t.l],nu=cr.shell_n[$t.u],
                photon=$t.ΔE,rate=$rate,ratio=$ratio,atten=$atten,stim=$stim,absorb=$absorb,
                upper=n_lev[$t.u],lower=n_lev[$t.l],dL))
        end
        """
    end
    change_method(Titan.ModelAtom,"src/kinetics/AtomSolve.jl",
        ("8c29409460ac2a922a3dbdbf506076c9dcc54940d78dcc164a4d4424336d74ae",),
        "function _solve_atom_qss_impl(",[
        bb=>bb*"\n"*hook("ln",1,"bA","ln.g_ratio","w_ul","nbar","nbar"),
        two=>two*"\n"*hook("tp",2,"tp.A2","1.","1.","0.","rev")])
end

function atomic_lines(w,k,cfg,θ,E2)
    e = copy(w.Eθ[:,k])
    e[2] = E2
    H,He,ion = θ==1. ? (w.N_col_H_n,w.N_col_He1_n,w.N_col_He2_n) :
                       (w.N_col_H_θ,w.N_col_He1_θ,w.N_col_He2_θ)
    empty!(transitions)
    tracing_atom[] = true
    try
        _,_,_,cr = _eval_eos_cr(w.dθ[k],w.Tθ[k],cfg;Y_nuc=view(w.Yθ,:,k),x_chem=view(w.xθ,:,k),
            E_g=e,dr=w.rθ[k+1]-w.rθ[k],N_col_H=H[k],N_col_He1=He[k],N_col_He2=ion[k])
        total(z) = foldl(+, (r.dL for r in transitions if r.Z==z);init=0.)
        @assert (total(1),total(0),total(2))==(cr.H.Λ_bb_g[2],cr.He1.Λ_bb_g[2],cr.He2.Λ_bb_g[2])
        total(1)+total(0)+total(2),copy(transitions)
    finally
        tracing_atom[] = false
    end
end

function line_changes(lit,root,work,out,names)
    pin = joinpath(root,"pin","prefix.sha256")
    stop,cfg,bc = verified_replay_context(root,pin,623:627)
    replay_tables(lit,root)
    L = Experiment.check_layout(stop,cfg)
    for name in names
        dir = joinpath(work,name)
        a = archived_cloud_state(root,cfg,623)
        for r in numeric_table(joinpath(dir,"radiation.csv"))
            step,k = Int(r.step),Int(r.shell)
            mid,c = load_checkpoint(joinpath(dir,"tr-$step.h5"))
            b,d = load_checkpoint(joinpath(dir,"trial-$step.h5"))
            @assert c==d==cfg && a.step+1==b.step==step
            start = build_old_stage(a,cfg)
            history = combine_bdf2_old(a,mid,cfg;bc,old_n=start)
            for (j,st,old,dt,θ) in ((1,mid,start,GAMMA*b.dt,.5),(2,b,history,C2*b.dt,1.))
                x = radiation_point(st,old,cfg,bc,L,dt,θ).details[k]
                slope = Titan.Trbdf2._group_slope(x.V/x.dt,x.theta,x.mass,x.opacity)
                rootE = Base.TwicePrecision{Float64}(x.high,x.tail)-x.residual/slope
                shifted = θ*rootE.hi+(1-θ)*x.old
                w = _resid_ws(Float64,st.nz,L.ng,L.ns,st.nnuc)
                y,pre = atomic_lines(w,k,cfg,θ,x.mean)
                @assert y==x.lines
                z,post = atomic_lines(w,k,cfg,θ,shifted)
                @assert length(pre)==length(post)
                for (a0,b0) in zip(pre,post)
                    a0==b0 && continue
                    fixed(t) = (t.Z,t.kind,t.l,t.u,t.photon,t.rate,t.ratio,t.atten)
                    @assert fixed(a0)==fixed(b0)
                    row = (;name,step,j,k,y,z,a0...,next_upper=b0.upper,next_lower=b0.lower,
                           next_stim=b0.stim,next_absorb=b0.absorb,next_dL=b0.dL)
                    Experiment.append_row(out,row)
                end
            end
            a=b
        end
    end
    verify_cloud_inputs(root,pin,623:627)
end

@assert Threads.nthreads()==BLAS.get_num_threads()==1
observe_transport()
observe_atom()
Base.invokelatest(line_changes,ARGS[1:4]...,ARGS[5:end])
