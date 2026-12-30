# Fixed-grid endpoint budget. Evaluate the archived solver, without advancing it.
using Titan, Printf
import Titan.Residuals as Res
include(joinpath(pkgdir(Titan),"scripts","experiment.jl"))
include(joinpath(pkgdir(Titan),"scripts","replay_tables.jl"))

function snapshot(st,cfg,bc,L)
    old=Res.build_old_stage(st,cfg;ir_snapshot=true)
    sc=Res.compute_scales(st,cfg)
    delta=zeros((st.nz+1)*L.neqn)
    row=similar(delta)
    Res.residual!(row,delta,st,old,sc,cfg,bc,L,st.dt_next,1.;
                  prepare_h2=true,diag_out=Dict{Symbol,Any}())
    w=Res._resid_ws(Float64,st.nz,L.ng,L.ns,st.nnuc)
    @assert w.en==old.e_int && w.Tθ==st.T && w.dθ==st.rho
    grav=zeros(length(row))
    Res.add_gravity_work!(grav,L,w.rθ,w.mθ,w.uθ,w.dmθ,w.dmdt,bc.ext_halo)
    (;old,sc,row,w,grav)
end

function rates(s,cfg,L,k,net)
    (;old,sc,row,w,grav)=s
    @assert !sc.rad_therm[k]
    off=(k-1)*L.neqn
    m=old.dm[k]
    h2=-Float64(net)/w.dθ[k]
    total=(w.en[k]*row[off+L.id]-row[off+L.it])/m+h2
    f=w.dmdt
    u=w.uθ
    function ke(j)
        q=f[j]>=0 ? j-1 : j
        f[j]*(u[q+1]-u[q])^2/8
    end
    kin=(w.dm_z[k]*(u[k+1]-u[k])*((u[k]+u[k+1])/2-w.u_z[k])+ke(k)-ke(k+1))/m
    adv(j)=f[j]*(w.e_face[j]-w.en[k])
    div(F)=(w.Aθ[k]*F[k]-w.Aθ[k+1]*F[k+1])/m
    exchange(g)=Res._group_exchange(w,old,g,k,1.,cfg.radiation.compensated_exchange)-
                w.Λ_line[g,k]/w.dθ[k]
    Y=view(w.Yθ,:,k)
    Ye,z2y,_,_=Res.comp_moments(cfg,Y)
    nu=Res.eps_nu(w.dθ[k],w.Tθ[k],Ye,z2y)
    parts=(;gravity=-grav[off+L.it]/m,kin,visc=-w.av_heat[k]/m,pressure=w.pθ[k]*div(u),
            advect=(adv(k)-adv(k+1))/m,conv=div(w.F_conv),turb=w.Q_gas[k]/m,
            conduction=div(w.F_cond),nuclear=w.eps_n_z[k],neutrinos=-nu,h2,
            ir=exchange(1),other_groups=sum(exchange,2:L.ng))
    gap=total-sum(values(parts))
    (;parts...,total,gap)
end

function energy(st,cfg,k,temperature)
    _,e,_=Res.eval_eos(st.rho[k],temperature,cfg;Y_nuc=view(st.Y_nuc,:,k),
        x_chem=view(st.x_chem,:,k),E_g=view(st.E,:,k),dr=st.r[k+1]-st.r[k],
        N_col_H=st.H[k],N_col_He1=st.He1[k],N_col_He2=st.He2[k])
    e
end

function context(st,cfg)
    H,He1,He2=Res.state_lyman_cols(st,cfg)
    (;st.T,st.rho,st.Y_nuc,st.x_chem,st.E,st.r,H,He1,He2)
end

function report(root,lit,out,first,last,lo=131,hi=135)
    @assert first<last && 1<lo<=hi
    @assert Threads.nthreads()==Experiment.BLAS.get_num_threads()==1
    (;cfg,bc)=Experiment.restore(root)
    @assert cfg.hydro.compatible_gravity_work && cfg.microphysics.include_neutrinos
    replay_tables(lit,cfg)
    dir=joinpath(root,"export")
    names,_,scalars,frames=Titan.ExplorerFrame._read_index(joinpath(dir,"frames.json"))
    idx(key)=only(findall(==(key),scalars))
    mkdir(out)
    prev=nothing
    open(joinpath(dir,"frames.f32")) do io
        for step in first:last
            st,saved=load_checkpoint(joinpath(root,"ck",@sprintf("ck_%09d.h5",step)))
            f=only(f for f in frames if f.s[idx("step")]==step)
            @assert saved==cfg && st.step==step && f.s[idx("time_s")]==st.time && f.n==st.nz
            j=only(findall(==("h2_line_net"),names))
            seek(io,f.off+(j-1)*f.n*sizeof(Float32))
            net=read!(io,Vector{Float32}(undef,f.n))
            L=Experiment.check_layout(st,cfg)
            s=snapshot(st,cfg,bc,L)
            current=context(st,cfg)
            @assert hi<st.nz && cfg.mesh.mode===:eulerian && cfg.mesh.geometry===:spherical
            for k in lo:hi
                r=rates(s,cfg,L,k,net[k])
                e=energy(current,cfg,k,st.T[k])
                @assert e==s.old.e_int[k]
                row=(;step,k,st.time,st.time_lo,T=st.T[k],rho=st.rho[k],xH2=st.x_chem[2,k],e,r...)
                # Solver face fluxes use positive outward mass flow. Record them
                # separately so internal interfaces can be cancelled exactly.
                w=s.w
                flux=(;step,k,dm=s.old.dm[k],inner=w.dmdt[k],outer=w.dmdt[k+1],
                      e_inner=w.e_face[k],e_outer=w.e_face[k+1])
                @assert all(isfinite,values(flux)) && flux.dm>0
                Experiment.append_row(joinpath(out,"flux.csv"),flux)
                # The Planck mean in Explorer can differ from the energy mean
                # in the incident IR field. Keep line exchange separate.
                continuum=Res._group_exchange(w,s.old,1,k,1.,cfg.radiation.compensated_exchange)
                line=-w.Λ_line[1,k]/w.dθ[k]
                ir=(;step,k,E=w.Eθ[1,k],kap_E=w.kap_E[1,k],emiss=w.emiss[1,k],
                    continuum,line)
                @assert all(isfinite,values(ir)) && continuum+line==r.ir
                Experiment.append_row(joinpath(out,"lines.csv"),ir)
                @assert all(isfinite,values(row))
                Experiment.append_row(joinpath(out,"rates.csv"),row)
                if prev!==nothing
                    e0=energy(prev,cfg,k,prev.T[k])
                    dt=st.dt
                    # Evaluate T first and last, keeping density, composition,
                    # radiation and columns together in the other increment.
                    a=energy(prev,cfg,k,st.T[k])-e0
                    b=e-energy(current,cfg,k,prev.T[k])
                    diff=(;step,k,dt,dT=st.T[k]-prev.T[k],de=e-e0,
                           temperature=(a+b)/2,other=e-e0-(a+b)/2,order_spread=abs(a-b))
                    Experiment.append_row(joinpath(out,"changes.csv"),diff)
                end
            end
            prev=current
        end
    end
end
length(ARGS) in (5,7) || error("Expected ROOT LIT OUT FIRST LAST [INNER_SHELL OUTER_SHELL]")
report(ARGS[1:3]...,parse.(Int,ARGS[4:end])...)
