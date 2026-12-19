# Resolve the gas, turbulent, momentum and chemistry rows on the same
# two accepted stages. All source instrumentation is local to this process.
include("central_energy.jl")
include("tdc_stage_budget.jl")
using Titan.PrimordialNet: I_HP
using Titan.Residuals: idx_x
using Titan.Trbdf2: _group_slope
using LinearAlgebra: cond

# Independent conditioning check for the large local residual in the
# Lyman-Werner band. Keep all gas variables and other groups fixed.
function lw_probe(folder,n,i,part,st,old,cfg,bc,L,h,θ)
    g=3
    base=_line_snapshot(st,old,cfg,bc,L,h,θ,nothing)
    w=_resid_ws(Float64,st.nz,L.ng,L.ns,st.nnuc)
    row(k)=(k-1)*L.neqn+idx_E(L,g)
    residual(k)=base[:residual][row(k)]
    # The residual can be large compared with the stored energy
    # when emission and absorption almost cancel in a thick zone.
    @assert all(>(0),view(st.E,g,:)) && g<=size(st.E_lo,1)
    k=argmax(k->abs(residual(k))/(st.E[g,k]*w.dVn[k]),1:st.nz)
    E=st.E[g,k]
    volume=w.dVn[k]
    storage=volume/h
    continuous=_group_slope(storage,θ,w.dmθ[k],w.kap_E[g,k])
    slope=continuous-θ*volume*base[:line_slope][g,k]
    tail=st.E_lo[g,k]
    function probe(x,lo=0.)
        trial=copy(st)
        trial.E[g,k]=x
        trial.E_lo[g,k]=lo
        _line_snapshot(trial,old,cfg,bc,L,h,θ,nothing)[:residual][row(k)]
    end
    low=probe(prevfloat(E))
    high=probe(nextfloat(E))
    # Band 3 uses the low word in storage and continuum exchange.
    # Atomic line power responds only to a changed high word here.
    # Test the local linear correction without writing to the state.
    x=Base.TwicePrecision{Float64}(E,tail)+(-residual(k)/continuous)
    post=probe(x.hi,x.lo)
    Experiment.append_row(joinpath(folder,"lw.csv"),
        (;n,i,part,k,E,tail,volume,storage,continuous,slope,low,base=residual(k),high,
          trial=x.hi,trial_tail=x.lo,post))
end

# A stiff source can have a substantial residual in units of the net
# change even very close to its root. Estimate this distinction at the
# two sides of the shock. Only scratch copies enter the probes.
function response(folder,n,i,part,st,old,cfg,bc,L,h,θ)
    ids=[(k,s) for k in (27,28) for s in (I_HP,I_H2)]
    x=[st.x_chem[s,k] for (k,s) in ids]
    function sample(dx)
        trial=copy(st)
        for (a,(k,s)) in enumerate(ids)
            trial.x_chem[s,k]=x[a]*(1+dx[a])
            @assert 0<trial.x_chem[s,k]<1
        end
        @assert all(k->trial.x_chem[I_HP,k]+trial.x_chem[I_H2,k]<1,(27,28))
        sink=_line_snapshot(trial,old,cfg,bc,L,h,θ,nothing)
        [sink[:residual][(k-1)*L.neqn+idx_x(L,s)] for (k,s) in ids]
    end
    base=sample(zeros(4))
    # Central differences in relative abundance, bracketing the
    # cube root of machine epsilon. Re-evaluate the nonlinear rows.
    for spacing in (2.0^-16,2.0^-17,2.0^-18)
        J=zeros(4,4)
        for a in eachindex(x)
            d=zeros(4)
            d[a]=spacing
            J[:,a]=(sample(d)-sample(-d))/(2*spacing)
        end
        shift=-(J\base)
        post=sample(shift)
        condition=cond(J)
        for (a,(k,s)) in enumerate(ids)
            Experiment.append_row(joinpath(folder,"response.csv"),
                (;n,i,part,k,s,spacing,x=x[a],residual=base[a],relative=shift[a],
                  change=x[a]*shift[a],after=post[a],condition))
        end
    end
    @assert x==[st.x_chem[s,k] for (k,s) in ids]
end

function tracer_flux(w,old,sink,L,s,k,x0,h)
    x=view(w.xθ,s,:)
    face(j)=vanleer_face(x,w.rθ,w.rcθ,w.ur[j],j,length(x))
    flow(j)=w.dmdt[j]*face(j)
    mix(j)=-w.C_mix[j]*(x[j]-x[j-1])
    rate=(w.dmn[k]*w.xn[s,k]-old.dm[k]*old.x_chem[s,k])/h
    chemistry=w.dmθ[k]*w.dx_dt[s,k]
    mixing=mix(k)-mix(k+1)
    residual=sink[:residual][(k-1)*L.neqn+idx_x(L,s)]
    @assert rate+(flow(k+1)-flow(k))-mixing-chemistry==residual
    # Remove the same reference abundance from each inflowing and
    # outflowing mass element, leaving the fraction change at fixed k.
    relative(j)=w.dmdt[j]*(face(j)-x0)
    (;s,x0,x=w.xn[s,k],advection=relative(k)-relative(k+1),mixing,chemistry,residual)
end

function record_shock(io,flux,mode,n,i,part,st,old,cfg,bc,L,h,θ,weight,anchor,lines,idx;
                      folder,shells)
    function capture(n,i,part,s,L,sink)
        w=_resid_ws(Float64,s.nz,L.ng,L.ns,s.nnuc)
        f=sink[:momentum]
        @assert w.ur==w.uθ && w.rθ==s.r && w.wn==s.w
        for k in shells
            j=k+1
            key=(;n,i,part,k)
            t=stage_data(s,old,cfg,bc,L,h,θ,j;sink)
            @assert t.values.M==mass(w.dmθ,j)
            ac=(-w.dmdt[j])*G_NEWTON*w.mθ[j]/s.r[j]
            # Momentum unknown is M u. The assembled net includes its
            # time derivative, so it is a residual at a solved stage.
            Experiment.append_row(joinpath(folder,"faces.csv"),
                (;key...,t.values...,r=s.r[j],accretion=ac,
                  u=s.u[j],prior_u=old.u[j],gravity=f.gravity[k],pressure=f.pressure[k],
                  radiation=f.radiation[k],viscosity=f.viscosity[k],momentum_adv=f.advection[k],
                  net=f.net[k],delta=(w.del_z[k]+w.del_z[j])/2,ell=w.ell_if[j],
                  U=w.U_if[j],a=w.a_if[j],alpha=cfg.convection.alpha_mlt))
            for species in (I_HP,I_H2)
                c=tracer_flux(w,old,sink,L,species,k,anchor.x_chem[species,k],h)
                Experiment.append_row(joinpath(folder,"species.csv"),(;key...,c...))
            end
        end
    end
    snapshot(io,flux,mode,n,i,part,st,old,cfg,bc,L,h,θ,weight,anchor,lines,idx;
             shells,record=capture,bands=joinpath(folder,"groups.csv"))
    response(folder,n,i,part,st,old,cfg,bc,L,h,θ)
    lw_probe(folder,n,i,part,st,old,cfg,bc,L,h,θ)
end

function sample_shock(lit,root,window,folder,start,counts)
    @assert Threads.nthreads()==BLAS.get_num_threads()==1
    pin=joinpath(root,"pin","prefix.sha256")
    target,cfg,bc=verified_replay_context(root,pin,start:start+1)
    @assert cfg.hydro.compatible_gravity_work && cfg.mesh.mode==:eulerian
    @assert cfg.convection.enabled && cfg.microphysics.include_h2_ali
    replay_tables(lit,cfg)
    a=archived_cloud_state(root,cfg,start)
    mkdir(folder)
    flux=joinpath(folder,"boundary.csv")
    open(joinpath(folder,"gas.csv"),"w") do io
        for n in counts
            b=series(io,window,"cloud",n,a,cfg,bc;dir=joinpath(window,"bins-$n"),
                     stage_prefix="tr-only-",end_prefix="step-",observe=record_shock,
                     folder,flux,shells=25:29)
            @assert _clock(b)==_clock(target) && (n!=1 || isequal(b,target))
            println("Verified $n subdivisions through step ",b.step)
            flush(stdout)
        end
    end
    verify_cloud_inputs(root,pin,start:start+1)
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    observe_energy()
    Base.invokelatest(sample_shock,ARGS[1:4]...,parse(Int,ARGS[5]),parse.(Int,ARGS[6:end]))
end
