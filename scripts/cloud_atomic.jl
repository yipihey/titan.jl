# Frozen-state hydrogen diagnostic. The saved field must reproduce the
# residual's hydrogen atom before interpreting any change of spectrum.
include("cloud_energy.jl")
include("verified_cloud.jl")
using Titan.Constants: A_RAD, EV_ERG, K_BOLTZ, DEFAULT_MG6_EDGES_EV
using Titan.ModelAtom: get_cr_atoms, solve_atom_qss, _atom_ws
using Titan.MultigroupRad: planck_frac_scaled
using Titan.Residuals: _chem_comp_from_nuc, DEFAULT_HSPAR, HI_DATA, lnZ_atom
using Titan.PrimordialNet: species_densities, equilibrium_constants, I_HP, I_H2, I_HEP, I_HEPP, I_DP, I_HD

function atomic_fields(s,cfg,w,sink,k,cr,out)
    T,rho = s.T[k],s.rho[k]
    x = view(s.x_chem,:,k)
    X,Y,d_over_h,_ = _chem_comp_from_nuc(Float64,rho,cfg,view(w.Yθ,:,k))
    d = species_densities(rho,X,Y,x[I_HP],x[I_H2],x[I_HEP],x[I_HEPP];
        include_D=true,d_over_h,xDp=x[I_DP],xHD=x[I_HD])
    ne = d.ne
    ne==sink[:ne][k] && ne>0 && d.nHp>0 || error("Expected primordial gas with free electrons")
    nc = ne + d.nH + d.nH2 + d.nHe + d.nHep
    par = DEFAULT_HSPAR
    α3 = par.α_ub_H^3
    eq = equilibrium_constants(T,d.nH2,d.nH,d.nHp,d.nHe,d.nHep,d.nHepp,ne;par)
    _,mu_H,mu_Hp,_,_,_,mu_e = eq.dμ
    dm = (mu_H + (lnZ_atom(HI_DATA,T,nc,α3)-eq.lnZH_id)) - mu_Hp - mu_e
    col = w.N_col_H_n[k]
    ref = w.cr_trips[k].H
    ng = cr.ng
    invnorm = [inv(A_RAD*T^4*planck_frac_scaled(cr.lo_ev[g]*EV_ERG/(K_BOLTZ*T),
                    cr.hi_ev[g]*EV_ERG/(K_BOLTZ*T))) for g in 1:ng]
    base = s.E[:,k]
    for b in -1:ng
        field = b == -1 ? base : [g==b ? base[g] : 0. for g in 1:ng]
        a = solve_atom_qss(cr,T,ne,d.nH,d.nHp,field,field.*invnorm,invnorm;
            N_col=col,nc,α3,dmu_nonub=dm)
        if b == -1
            a.net_ion==ref.net_ion && a.α_tot==ref.α_tot &&
                all(g -> a.Λ_bb_g[g]==ref.Λ_bb_g[g],1:ng) ||
                error("Hydrogen response differs at $(s.step), $k")
        end
        ws = _atom_ws(Float64,cr.N,ng)
        injection = view(ws.P,cr.N+1,1:cr.N)
        top = sum(i -> injection[i],cr.top_indices)
        row = (;step=s.step,zone=k,band=b,T,rho,ne,nH=d.nH,nHp=d.nHp,nc,dm,col,
               E=sum(field),alpha=a.α_tot,excited=a.α_B,effective=a.α_eff_ne/ne,
               input=sum(injection)/ne,top=top/ne,ground=injection[1]/ne,
               ion=a.S_eff*d.nH,rec=a.α_eff_ne*d.nHp,net=a.net_ion,
               lines=-a.Λ_bb_tot/rho,second=-a.Λ_bb_g[2]/rho)
        all(isfinite,values(row)) || error("Invalid hydrogen result")
        Experiment.append_row(out,row)
    end
end

function inspect_hydrogen(root,manifest,out,k,steps)
    ispath(out) && error("Choose a new file")
    verify_cloud_inputs(root,manifest,steps)
    st,cfg,bc = Experiment.restore(root)
    L = Experiment.check_layout(st,cfg)
    cfg.microphysics.include_deuterium && st.nspecies==6 && 1<=k<st.nz-1 ||
        error("Expected primordial interior pair")
    L.ng==6 && Tuple(cfg.radiation.edges_ev)==DEFAULT_MG6_EDGES_EV &&
        DEFAULT_HSPAR.α_ub_H==1 || error("Expected the standard six groups and H occupation model")
    cr = first(get_cr_atoms(L.ng,cfg.radiation.edges_ev))
    for step in steps
        s,c = load_checkpoint(joinpath(root,@sprintf("ck/ck_%09d.h5",step)))
        c==cfg && s.step==step && s.r==st.r || error("Unexpected state")
        (;w,sink) = gas_endpoint(s,cfg,bc,L,k+1)
        for i in k:k+1
            atomic_fields(s,cfg,w,sink,i,cr,out)
        end
    end
    verify_cloud_inputs(root,manifest,steps)
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    length(ARGS)>=5 || error("Expected RUN MANIFEST NEW_CSV INNER_ZONE STEPS...")
    inspect_hydrogen(ARGS[1:3]...,parse(Int,ARGS[4]),parse.(Int,ARGS[5:end]))
end
