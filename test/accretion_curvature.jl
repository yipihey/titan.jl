# Recover every term of the existing estimator from saved intermediate
# and endpoint states. No Newton solves or changes to accepted states.
using Titan
using LinearAlgebra: BLAS
include(joinpath(pkgdir(Titan),"scripts","experiment.jl"))
include("../scripts/replay_tables.jl")
include("../scripts/cloud_error_terms.jl")
include("../scripts/cloud_colliders.jl")
import Titan.PrimordialNet as Net

# Locate a sign change of the full local H2 source. Resolve the bracket
# to adjacent floats so the comparison has no chemical tolerance.
function stationary(rate,upper)
    a,b=0.,upper
    @assert rate(a)>0 && rate(b)<0
    while nextfloat(a)<b
        m=(a+b)/2
        f=rate(m)
        @assert isfinite(f)
        iszero(f) && return m
        f>0 ? (a=m) : (b=m)
    end
    abs(rate(a))<=abs(rate(b)) ? a : b
end

function molecular_sample(st,cfg,k)
    d0=colliders(st,cfg,k)
    x=st.x_chem[I_H2,k]
    T=st.T[k]
    par=Titan.FreeEnergyEOS.eos_parameters(cfg.microphysics)
    material=Titan.Residuals._coupled_metal_comp(st.rho[k],cfg,view(st.Y_nuc,:,k))
    col=zeros(length(st.T))
    Titan.Residuals._accum_h2_col!(col,st.r,st.rho,st.x_chem,cfg.microphysics.x_primordial,
                                   false;Y_nuc=st.Y_nuc)
    pt=Net.get_photo_table(cfg.radiation.ngroups,cfg.radiation.edges_ev)
    b=zeros(pt.ng)
    Titan.Residuals.planck_group_fracs!(b,T,pt.ng,cfg.radiation.edges_ev)
    E=view(st.E,:,k)
    function source(y)
        # Hold the radiation, shielding column, ions and HD fixed.
        # Two free H atoms disappear per additional molecule.
        xH=d0.xH+(x-y)
        d=merge(d0,(;xH,nH=d0.nH_tot*xH,nH2=0.5*d0.nH_tot*y))
        (;nH,nHp,nH2,nHe,nHep,nHepp)=d
        hi=isnothing(material) ? Net.empty_heavy_ions(Float64) :
            Titan.Residuals.metal_ions_fixed_hhe(st.rho[k],T,nH2,nH,nHp,nHe,nHep,nHepp,d.ne,
                                                material;par,mode=cfg.microphysics.metal_eos_mode)
        ne=d.ne+hi.ne_I
        eq=Net.equilibrium_constants(T,nH2,nH,nHp,nHe,nHep,nHepp,ne;par)
        a=Net._molecular_intermediates(T,d,nH,ne,eq,E,b,pt,true,Float64)
        q=Net._neutral_h2(T,d,nH,ne,eq,E,pt,col[k],a.Btot,Float64)
        fr,nx=Net._hd_exchange(T,d.nD,d.nDp,d.nHD,nH,nHp,nH2)
        total=a.R_H2_Hm+a.R_H2_H2p+q.R_H2_3b+q.R_H2_lw-fr-nx
        (;total,q,eq,ne,hi,hm=a.R_H2_Hm,ion=a.R_H2_H2p,hd=-fr-nx)
    end
    # Keep the original sample immutable while evaluating trial
    # fractions. Never share the source's locals with this scope.
    saved=source(x)
    @assert d0.nH>0 && d0.nH2>0 && saved.q.R_3b_neu>0 && saved.q.nH_mol>0
    root=stationary(y->source(y).total,prevfloat(x+d0.xH))
    @assert saved==source(x)
    # Validate the reduced source evaluation at the recorded abundance
    # against the unsplit network, including the deuterium return terms.
    X,Y,d_over_h,_=Titan.Residuals._chem_comp_from_nuc(Float64,st.rho[k],cfg,view(st.Y_nuc,:,k))
    cols=ntuple(_->similar(col),3)
    Titan.Residuals.accum_lyman_cols!(cols...,nothing,nothing,nothing,st.r,st.rho,st.x_chem,
        cfg.microphysics.x_primordial,cfg.microphysics.y_primordial,true,false;Y_nuc=st.Y_nuc)
    channels=Ref{NamedTuple}()
    rhs=Net.primordial_rhs(st.rho[k],T,st.x_chem[1:4,k]...,E,b,pt;X,Y,d_over_h,hi=saved.hi,
        xDp=st.x_chem[I_DP,k],xHD=st.x_chem[I_HD,k],include_D=true,N_H2_col=col[k],par,
        dr=st.r[k+1]-st.r[k],N_col_H=cols[1][k],N_col_He1=cols[2][k],N_col_He2=cols[3][k],
        h2_sources=channels)
    @assert channels[]==(hm=saved.hm,ion=saved.ion,neutral=saved.q.R_H2_3b_neu,
                         electron=saved.q.R_H2_e,lw=saved.q.R_H2_lw,hd=saved.hd)
    @assert rhs.dx_H2==(2/d0.nH_tot)*saved.total
    (;k,T,rho=st.rho[k],x,d0.nH_tot,d0.nH,d0.nH2,available=saved.q.nH_mol,
      lnK=saved.eq.lnK_H2,collider=saved.q.R_3b_neu,net=saved.q.R_H2_3b_neu,
      saved.hm,saved.ion,saved.hd,electron=saved.q.R_H2_e,
      lw=saved.q.R_H2_lw,saved.total,root,saved.ne,base_ne=d0.ne)
end

function tr_material(before,mid)
    @assert before.r==mid.r
    (;r=before.r,E=(before.E+mid.E)/2,rho=(before.rho+mid.rho)/2,T=(before.T+mid.T)/2,
      x_chem=(before.x_chem+mid.x_chem)/2,Y_nuc=(before.Y_nuc+mid.Y_nuc)/2)
end

const terms=NamedTuple[]
function record_term(family,k,component,value,weight,scale,before,mid,after)
    track(family,k,component,value,weight,scale,before,mid,after)
    push!(terms,(;family,k,component,value,weight,scale,before,mid,after))
end

function trace_curvature(seed,folder,parts,io,chemistry)
    before,cfg=seed
    path=joinpath(folder,string(parts))
    header,lines...=readlines(joinpath(path,"sequence.csv"))
    @assert length(lines)==parts
    for (index,line) in enumerate(lines)
        data=Dict(zip(split(header,','),split(line,',')))
        step=parse(Int,data["step"])
        mid,c=Titan.load_checkpoint(joinpath(path,"tr-only-$step.h5"))
        after,d=Titan.load_checkpoint(joinpath(path,"trial-$step.h5"))
        @assert cfg==c==d && step==after.step==before.step+1
        @assert after.dt==parse(Float64,data["dt_s"])
        @assert (after.time,after.time_lo)==parse.(Float64,(data["time_s"],data["time_lo_s"]))
        empty!(history)
        empty!(terms)
        err=Titan.Trbdf2.estimate_error(before,mid,after,cfg;dt=after.dt)
        @assert err==parse(Float64,data["err_est"])==maximum(t->t.value,terms)
        @assert all(t->t.step==step,history)
        k=peaks_from_history(:x).k
        for (label,st) in ((:before,before),(:material,tr_material(before,mid)),(:tr,mid),(:after,after))
            data=molecular_sample(st,cfg,k)
            Experiment.append_row(chemistry,(;scheme=basename(folder),parts,index,step,
                                             dt=after.dt,label,data...))
        end
        for t in terms
            println(io,join((basename(folder),parts,index,step,after.dt,cfg.solver.dterr_rtol,
                             err,values(t)...),','))
        end
        before=after
    end
end

peaks_from_history(family)=only(t for t in history if t.family==family)

function curvature(tables,checkpoint,root,output,chemistry)
    @assert BLAS.get_num_threads()==Threads.nthreads()==1 && !ispath(output) && !ispath(chemistry)
    seed=Titan.load_checkpoint(checkpoint)
    replay_tables(tables,last(seed))
    open(output,"w") do io
        println(io,"scheme,parts,index,step,dt,rtol,emax,family,k,component,value,weight,scale,before,mid,after")
        for scheme in ("resolve","joint"), parts in (1,2,4)
            trace_curvature(seed,joinpath(root,scheme),parts,io,chemistry)
        end
    end
end

install_error_trace(observer=record_term)
Base.invokelatest(curvature,ARGS...)
