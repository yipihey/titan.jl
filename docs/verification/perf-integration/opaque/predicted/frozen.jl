# Compare radiation operators at the identical archived state with zero update.
include(abspath("scripts/graded_line_options.jl"))
using Titan.Residuals: idx_E, idx_F

function frozen(lit,root,out)
    replay_tables(lit,root)
    bc = Experiment.read_boundary(joinpath(root,"boundary.toml"))
    st,cfg = load_checkpoint(joinpath(root,"ck/ck_000005324.h5"))
    @assert st.step==5324
    L = Experiment.check_layout(st,cfg)
    dt = GAMMA*st.dt_next
    snap = _line_snapshot(st,build_old_stage(st,cfg),cfg,bc,L,dt,0.5,nothing)
    w = _resid_ws(Float64,st.nz,L.ng,L.ns,st.nnuc)
    for k in 1:st.nz, g in 1:L.ng
        energy = snap[:residual][(k-1)*L.neqn+idx_E(L,g)]
        flux = snap[:residual][k*L.neqn+idx_F(L,g)]
        row = (;k,g,dt,T=st.T[k],E=st.E[g,k],F=st.F[g,k+1],energy,flux,
                kap_E=snap[:kap_E][g,k],emiss=snap[:emiss][g,k],
                chi_m=snap[:chi_m][g,k],sig_s=snap[:sig_s][g,k],
                f=snap[:f_edd][g,k],line=w.Λ_line[g,k])
        Experiment.append_row(out,row)
    end
end
frozen(ARGS...)
