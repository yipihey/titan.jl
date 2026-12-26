# Sample the actual face speeds used by the archived stellar estimator.
include("refine_cloud_step.jl")
using Titan.StellarDiagnostics: sound_speed, surfaces
using Titan.Constants: M_SUN, R_SUN
using Titan.PrimordialNet: I_H2, I_HP, I_HEP, I_HD

function surface_profiles(lit,root,out,first_step,last_step,mode="")
    mode in ("","--flux") || error("Expected optional --flux")
    replay_tables(lit,root)
    _,cfg,_ = Experiment.restore(root;exact_runtime=true)
    mkdir(out)
    for step in parse(Int,first_step):parse(Int,last_step)
        st,c = load_checkpoint(joinpath(root,"ck",@sprintf("ck_%09d.h5",step)))
        c==cfg && st.r[1]==st.u[1]==0 || error("Unexpected configuration or origin")
        diag = surfaces(st,cfg)
        old = mode=="--flux" ? build_old_stage(st,cfg) : nothing
        Experiment.append_row(joinpath(out,"criterion.csv"),(;step,diag...))
        for k in 1:st.nz
            row = (;step,k,r=st.r[k+1]/R_SUN,m=st.m[k+1]/M_SUN,rho=st.rho[k],
                    T=st.T[k],xH2=st.x_chem[I_H2,k],u=st.u[k+1],cs=sound_speed(st,cfg,k),
                    xHp=st.x_chem[I_HP,k],xHep=st.x_chem[I_HEP,k],
                    xHD=st.x_chem[I_HD,k],w=st.w[k+1])
            if old !== nothing
                row = (;row...,p=old.p_gas[k],e=old.e_int[k],pt=old.P_turb[k],
                       flux=sum(view(st.F,:,k+1)),erad=sum(view(st.E,:,k)))
            end
            Experiment.append_row(joinpath(out,"zones.csv"),row)
        end
    end
end

abspath(PROGRAM_FILE)==(@__FILE__) && surface_profiles(ARGS...)
