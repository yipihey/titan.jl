import Titan.ModelAtom as Atoms

function install_reader()
    path,src=pinned_method(joinpath(pkgdir(Titan),"src/hydro/Residuals.jl"),"_eval_eos_cr";
        supported=("26f064bd87bf19b58197aef4f48ccc4caef2af3ce2e23f9e12ecd9af3982ec96",
                   "b657dd233f9b6890fea0b9f8576b88f5e435d9e64cb8f271afcfbb25dd00c66f",
                   "31859f2fec22ec109ad00b51ce366bbbb071019ab2c350aff613350acc7646c1"))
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

function atomic_inputs(w,st,cfg,sink,k,theta)
    cols=theta==1 ? (w.N_col_H_n,w.N_col_He1_n,w.N_col_He2_n) :
                     (w.N_col_H_θ,w.N_col_He1_θ,w.N_col_He2_θ)
    E=copy(w.Eθ[:,k])
    x=Titan.Residuals._read_triplet(w.dθ[k],w.Tθ[k],cfg;
        Y_nuc=sink[:h2_Y][:,k],x_chem=sink[:h2_x][:,k],E_g=E,dr=st.r[k+1]-st.r[k],
        N_col_H=cols[1][k],N_col_He1=cols[2][k],N_col_He2=cols[3][k])
    @assert all(isfinite,x)
    x,E
end
