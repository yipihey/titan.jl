# Audit number and mass conventions without changing either physical network.
include("graded_reference.jl")
using Titan.Constants: M_H, M_D, M_HE, N_AVOG

function inventory(st,cfg,k)
    (;rho,d,Y_nuc) = reference_composition(st,cfg,k)
    yp,yd,y3,y4 = Y_nuc[R.I_P],Y_nuc[R.I_D],Y_nuc[R.I_HE3],Y_nuc[R.I_HE4]
    X = yp + 2yd
    Y = 3y3 + 4y4
    # Preserve Titan's atomic masses and D/H, and partition X only once.
    # This is a comparison, not a replacement for the nuclear abundance scale.
    ratio = d.nD_tot/d.nH_tot
    n1 = rho*X/(M_H+ratio*M_D)
    h_mass = (M_H*d.nH_tot + M_D*d.nD_tot)/rho
    he_mass = M_HE*d.nHe_tot/rho
    n_baryon = rho*N_AVOG
    (;step=st.step,k,rho,T=st.T[k],yp,yd,y3,y4,X,Y,ratio,
      nH=d.nH_tot,nD=d.nD_tot,nHe=d.nHe_tot,excess_X=h_mass-X,excess_Y=he_mass-Y,
      h_ratio=d.nH_tot/n1,protium_ratio=d.nH_tot/(n_baryon*yp),
      deuterium_ratio=d.nD_tot/(n_baryon*yd),helium_ratio=d.nHe_tot/(n_baryon*(y3+y4)),
      reference_erg_g=E0_H*(d.nH_tot+d.nD_tot)/rho,
      partition_erg_g=E0_H*n1*(1+ratio)/rho,nuclear_erg_g=E0_H*N_AVOG*(yp+yd))
end

function audit_inventory(lit,root,out,steps...)
    replay_tables(lit,root)
    last,cfg,_ = Experiment.restore(root;exact_runtime=true)
    cfg.microphysics.include_deuterium || error("Expected explicit deuterium")
    mkdir(out)
    for step in parse.(Int,steps)
        path = joinpath(root,"ck",@sprintf("ck_%09d.h5",step))
        sha = Experiment.digest(path)
        st,c = load_checkpoint(path)
        c == cfg && st.step == step <= last.step && st.nnuc == R.NNUC_NS &&
            sha == Experiment.digest(path) || error("Incompatible checkpoint")
        for k in (1,st.nz)
            Experiment.append_row(joinpath(out,"inventory.csv"),(;inventory(st,cfg,k)...,sha))
        end
    end
end

abspath(PROGRAM_FILE)==(@__FILE__) && audit_inventory(ARGS...)
