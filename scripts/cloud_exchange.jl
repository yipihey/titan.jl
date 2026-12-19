# Decompose the signed exchange column in cloud_energy.jl on the same
# endpoint. Separate the continuum opacity (including induced processes),
# emissivity and grouped lines from the explicitly transported H₂ lines.
include("cloud_energy.jl")
include("verified_cloud.jl")

function inspect_exchange(root,manifest,out,first,last,k)
    verify_cloud_inputs(root,manifest,first,last)
    function observe(st,cfg,bc,w)
        for i in k:k+1, g in 1:st.ngroups
            E = st.E[g,i]
            atoms = w.cr_trips[i]
            H,He,Heplus = (a.Λ_bb_g[g] for a in (atoms.H,atoms.He1,atoms.He2))
            # In the spectral calculation HD contributes in group 1.
            # All higher groups contain only bound-bound and two-photon terms.
            g == 1 || w.Λ_line[g,i] == H+He+Heplus || error("Unidentified line source")
            row = (;step=st.step,time_s=st.time,zone=i,group=g,T=st.T[i],rho=st.rho[i],
                   E,kap_E=w.kap_E[g,i],absorption=C_LIGHT*w.kap_E[g,i]*E,
                   emission=-w.emiss[g,i],lines=-w.Λ_line[g,i]/st.rho[i],
                   H=-H/st.rho[i],He=-He/st.rho[i],Heplus=-Heplus/st.rho[i])
            all(isfinite,values(row)) || error("Nonfinite exchange at step $(st.step)")
            Experiment.append_row(joinpath(out,"groups.csv"),row)
        end
    end
    energy_history(root,out,first,last,k+1;observe,first_shell=k)
    verify_cloud_inputs(root,manifest,first,last)
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    length(ARGS)==6 || error("Expected RUN MANIFEST NEW_OUT FIRST LAST INNER_ZONE")
    inspect_exchange(ARGS[1:3]...,parse.(Int,ARGS[4:6])...)
end
