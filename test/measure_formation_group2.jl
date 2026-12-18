# Reassemble accepted radiation rows with a fresh workspace and the
# original solver. None of the H2 powers enters the radiation rows.
include("../scripts/cloud_refined_balance.jl")
include("isotope_arithmetic.jl")
using Titan.Constants: C_LIGHT
using LinearAlgebra: BLAS
const optical = Dict{Int,NamedTuple}()

function observe_transport()
    marker = "R[off + ie] = rad_tr_g + xch_g"
    change_method(Titan.Residuals,"src/hydro/ResidualAssembly.jl",
        ("7e488dfb5af5743429208859c5c1d89c7e7f5e25f86445a7d41f5ae661f24c3e",),
        "@noinline function _residual_core!(",[marker=>marker*"\n"*"""
                if g==2
                    Main.optical[k] = (;storage,stream=Aθ[k+1]*Fθ[g,k+1]-Aθ[k]*Fθ[g,k],
                        advection=E_adv_f[k+1]-E_adv_f[k],wk,edge_div,rad_tr_g,xch_g)
                end
            """])
end

function radiation_point(st,old,cfg,bc,L,dt,θ)
    empty!(optical)
    sink = _line_snapshot(st,old,cfg,bc,L,dt,θ,nothing)
    w = _resid_ws(Float64,st.nz,L.ng,L.ns,st.nnuc)
    @assert !haskey(sink,:h2_loss) && length(optical)==st.nz && w.rθ==st.r==old.r
    @assert w.En==st.E && w.E_lo==st.E_lo && w.dmθ==sink[:dm]
    residual = [sink[:residual][(k-1)*L.neqn+idx_E(L,g)] for g in 1:L.ng, k in 1:st.nz]
    details = map(1:st.nz) do k
        x = optical[k]
        @assert x.rad_tr_g+x.xch_g==residual[2,k]
        (;x...,combined=Int(sink[:rad_therm][k]),dt,theta=θ,V=w.dVn[k],mass=w.dmθ[k],
          high=st.E[2,k],tail=st.E_lo[2,k],old=old.E[2,k],old_tail=old.ir.energy_lo[2,k],
          mean=w.Eθ[2,k],opacity=w.kap_E[2,k],emiss=w.emiss[2,k],lines=w.Λ_line[2,k],
          residual=residual[2,k])
    end
    (;rows=sink[:residual],residual,details)
end

function audit_stage(out,id,k,st,old,cfg,bc,L,stage)
    x = stage.details[k]
    slope = Titan.Trbdf2._group_slope(x.V/x.dt,x.theta,x.mass,x.opacity)
    root = Base.TwicePrecision{Float64}(x.high,x.tail)-x.residual/slope
    @assert isfinite(root.hi) && root.hi>0 && root.hi+root.lo==root.hi
    file = joinpath(out,"response.csv")
    Experiment.append_row(file,(;id...,k,trial="base",x...))
    for (trial,hi,lo) in (("local",root.hi,root.lo),("lower",prevfloat(x.high),0.),
                         ("upper",nextfloat(x.high),0.))
        copy_st = copy(st)
        copy_st.E[2,k],copy_st.E_lo[2,k] = hi,lo
        y = radiation_point(copy_st,old,cfg,bc,L,x.dt,x.theta).details[k]
        Experiment.append_row(file,(;id...,k,trial,y...))
    end
end

function audit_group(lit,root,work,out,names)
    pin = joinpath(root,"pin","prefix.sha256")
    stop,cfg,bc = verified_replay_context(root,pin,623:627)
    @assert cfg.radiation.compensated_exchange && cfg.microphysics.include_h2_ali
    @assert cfg.radiation.edges_ev[1:2]==[0.7551,11.2]
    L = Experiment.check_layout(stop,cfg)
    replay_tables(lit,root)
    mkdir(out)
    for name in names
        dir = joinpath(work,name)
        a = archived_cloud_state(root,cfg,623)
        for r in numeric_table(joinpath(dir,"radiation.csv"))
            step = Int(r.step)
            mid,c = load_checkpoint(joinpath(dir,"tr-$step.h5"))
            b,d = load_checkpoint(joinpath(dir,"trial-$step.h5"))
            @assert c==d==cfg && a.step+1==b.step==step && b.dt==r.dt_s
            @assert _clock(b)==Titan.State.clock_after(_clock(a)...,b.dt)
            start = build_old_stage(a,cfg)
            history = combine_bdf2_old(a,mid,cfg;bc,old_n=start)
            t = radiation_point(mid,start,cfg,bc,L,GAMMA*b.dt,0.5)
            u = radiation_point(b,history,cfg,bc,L,C2*b.dt,1.)
            h1,h2 = (GAMMA*b.dt)*(1+B_BDF),C2*b.dt
            lines = (;midpoint_rows=t.rows,endpoint_rows=u.rows)
            res = (;ok=true,mode=:trbdf2,dt_used=b.dt)
            budget = Experiment.radiation_budget(b,L,lines,res)
            @assert all(getproperty(budget,key)==getproperty(r,key) for key in keys(budget))
            g2 = sum(k->abs(h1*t.residual[2,k])+abs(h2*u.residual[2,k]),1:b.nz)
            shell = budget.shell
            id = (;name,step)
            Experiment.append_row(joinpath(out,"budget.csv"),(;name,budget...,g2))
            audit_stage(out,(;id...,j=1,seconds=h1),shell,mid,start,cfg,bc,L,t)
            audit_stage(out,(;id...,j=2,seconds=h2),shell,b,history,cfg,bc,L,u)
            a = b
        end
        @assert _clock(a)==_clock(stop)
    end
    verify_cloud_inputs(root,pin,623:627)
end

if abspath(PROGRAM_FILE)==@__FILE__
    @assert Threads.nthreads()==BLAS.get_num_threads()==1
    observe_transport()
    Base.invokelatest(audit_group,ARGS[1:4]...,ARGS[5:end])
end
