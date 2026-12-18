# Recover the local three-atom input without modifying the production
# residual. Replicate each recorded group 2 cooling value before analysis.
include("../scripts/cloud_refined_balance.jl")
include("../scripts/cloud_gas_rows.jl")
using LinearAlgebra: BLAS
import Titan.ModelAtom as Atoms

function install_reader()
    path,src=pinned_method(joinpath(pkgdir(Titan),"src/hydro/Residuals.jl"),"_eval_eos_cr";
        supported=("26f064bd87bf19b58197aef4f48ccc4caef2af3ce2e23f9e12ecd9af3982ec96",))
    start="cr_out = if ng_cr <= CR_SUMMARY_MAXG"
    @assert count(start,src)==2
    output="""return (;T=Tgas,ne=ne_c,d.nH,d.nHp,d.nHe,d.nHep,d.nHepp,
                dr=dr_cr,N_col_H,N_col_He1,N_col_He2,nc,α3_H,α3_He,dmu_H,dmu_He1,dmu_He2)"""
    Base.include_string(Titan.Residuals,replace(src,"function _eval_eos_cr("=>"function _read_triplet(",
                                                start=>output*"\n                "*start),path)
end

function atom_solution(x,E,edges)
    Atoms.solve_cr_triplet(x.T,x.ne,x.nH,x.nHp,x.nHe,x.nHep,x.nHepp,E,length(E),edges;
        x.dr,x.N_col_H,x.N_col_He1,x.N_col_He2,x.nc,x.α3_H,x.α3_He,x.dmu_H,x.dmu_He1,x.dmu_He2)
end

function extract_stage(file,st,old,cfg,bc,L,dt,theta,source)
    sink=_line_snapshot(st,old,cfg,bc,L,dt,theta,nothing)
    w=_resid_ws(Float64,st.nz,L.ng,L.ns,st.nnuc)
    cols=theta==1 ? (w.N_col_H_n,w.N_col_He1_n,w.N_col_He2_n) :
                     (w.N_col_H_θ,w.N_col_He1_θ,w.N_col_He2_θ)
    for k in findall(sink[:rad_therm])
        E=copy(w.Eθ[:,k])
        x=Titan.Residuals._read_triplet(w.dθ[k],w.Tθ[k],cfg;
            Y_nuc=sink[:h2_Y][:,k],x_chem=sink[:h2_x][:,k],E_g=E,dr=st.r[k+1]-st.r[k],
            N_col_H=cols[1][k],N_col_He1=cols[2][k],N_col_He2=cols[3][k])
        @assert all(isfinite,x)
        for band in (0,2)
            original=source[(theta,k,band)]
            @assert original.step==1144 && original.prior==old.E[2,k]
            if band==0
                @assert E[2]==original.mean && original.line==w.Λ_line[2,k]
            end
            E[2]=original.mean
            r=atom_solution(x,E,cfg.radiation.edges_ev)
            H,He1,He2=r.H.Λ_bb_g[2],r.He1.Λ_bb_g[2],r.He2.Λ_bb_g[2]
            @assert H+He1+He2==original.line
            Experiment.append_row(file,(;theta,k,band,x...,volume=w.dVθ[k],dm=w.dmθ[k],
                (Symbol("E",g)=>E[g] for g in eachindex(E))...,H,He1,He2,original.line))
        end
    end
end

function extract(lit,root,folder,out)
    @assert Threads.nthreads()==BLAS.get_num_threads()==1 && !ispath(out)
    _,cfg,bc=verified_replay_context(root,joinpath(root,"pin","prefix.sha256"),1143:1146)
    replay_tables(lit,root)
    init=archived_cloud_state(root,cfg,1143)
    mid,c=Titan.load_checkpoint(joinpath(folder,"tr-only-1144.h5"))
    last,d=Titan.load_checkpoint(joinpath(folder,"trial-1144.h5"))
    @assert c==d==cfg && init.r==mid.r==last.r && last.dt==init.dt_next
    source=Dict((r.theta,Int(r.k),Int(r.band))=>r for r in numeric_table(joinpath(folder,"material.csv"))
                if r.g==2 && r.band in (0,2))
    L=Experiment.check_layout(init,cfg)
    old=build_old_stage(init,cfg)
    bdf=Titan.Trbdf2.combine_bdf2_old(init,mid,cfg;bc,old_n=old)
    extract_stage(out,mid,old,cfg,bc,L,Titan.Trbdf2.GAMMA*last.dt,0.5,source)
    extract_stage(out,last,bdf,cfg,bc,L,Titan.Trbdf2.C2*last.dt,1.,source)
    @assert length(numeric_table(out))==length(source)
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    install_reader()
    Base.invokelatest(extract,ARGS...)
end
