# Save the exact hydrogen balance matrix after the ordinary triplet solve.
include("optical_lines.jl")
using Titan.Constants: C_LIGHT

function hydrogen_matrix(out,step,x,E,r)
    cr=r.models[1]
    @assert length(E)==cr.ng==6 && -x.dmu_H<=500 && r.H.n_lev[1]>0
    kT=K_BOLTZ*x.T
    norm=[inv(A_RAD*x.T^4*Atoms.planck_frac_scaled(cr.lo_ev[g]*EV_ERG/kT,
                cr.hi_ev[g]*EV_ERG/kT)) for g in eachindex(E)]
    h=Atoms.solve_atom_qss(cr,x.T,x.ne,x.nH,x.nHp,E,E.*norm,norm;
        N_col=x.N_col_H,nc=x.nc,α3=x.α3_H,dmu_nonub=x.dmu_H)
    @assert isequal(h.n_lev,r.H.n_lev) && isequal(h.Λ_bb_g,r.H.Λ_bb_g)
    @assert h.net_ion==r.H.net_ion && h.n_tail==r.H.n_tail
    ws=Atoms._atom_ws(Float64,cr.N,cr.ng)
    tail=first(Atoms._eos_tail_sums(cr,x.T,kT,x.nc,x.α3_H))
    g=2
    # Fix the ion and electron reservoirs, so that only bound-free
    # absorption changes with the level populations.
    net=0.
    for (i,density) in enumerate(h.n_lev)
        net+=density*ws.I_abs[i,g]-(x.ne*x.nHp)*ws.I_st[i,g]
        Experiment.append_row(joinpath(out,"levels.csv"),
            (;step,i,n=cr.shell_n[i],density,tail=i in cr.top_indices ? tail : 0.,
              absorption=ws.I_abs[i,g]*norm[g]*E[g]))
    end
    @assert net*norm[g]/C_LIGHT==h.α_bf_net_g[g]
    Experiment.append_row(joinpath(out,"material.csv"),
        (;step,x.T,x.ne,x.nH,x.nHp,h.n_tail,h.net_ion))
    @assert size(ws.P)==(cr.N+1,cr.N+1)
    for j in axes(ws.P,2),i in axes(ws.P,1)
        p=ws.P[i,j]
        i==j && continue
        @assert isfinite(p) && p>=0
        p==0 && continue
        Experiment.append_row(joinpath(out,"rates.csv"),(;step,i,j,p))
    end
end

install_reader()
Base.invokelatest(optical_lines,ARGS...;observe=hydrogen_matrix)
