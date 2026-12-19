# Sampled diagnostic events are labelled by their criterion. No threshold here
# changes a numerical step, declares ignition or terminates the calculation.
const MASS_MARKS = (0.001,0.002,0.005,0.01,0.02,0.05,0.1,0.2,0.5,1,2,5,10,15,20,30,50,75,100,150,200)
function criteria(st, cfg, s)
    labels=String[]
    nH = st.rho[1]*cfg.microphysics.x_primordial/Titan.Constants.M_H
    for power in 6:23
        nH >= 10.0^power && push!(labels,"primordial_nH_1e$power")
    end
    for power in (6,7,8)
        maximum(st.T) >= 10.0^power && push!(labels,"Tmax_1e$power")
    end
    st.T[1] >= 1e6 && push!(labels,"central_T_1e6")
    s.has_protostar == 1 || return labels
    push!(labels,"protostar_criterion")
    for mass in MASS_MARKS
        s.M_surface >= mass && push!(labels,"surface_mass_$mass")
    end
    j = Int(s.j_surface)
    k = findlast(>=(0.5),view(st.x_chem,Titan.PrimordialNet.I_HP,:))
    if k !== nothing && k >= j+5 && st.r[k+1]/Titan.Constants.R_SUN > 10*max(s.R_surface,0.1)
        push!(labels,"extended_ionized_region")
    end
    Lrad = 4π * st.r[j+1]^2 * sum(view(st.F,:,j+1)) / Titan.Constants.L_SUN
    s.L_nuc >= 100 && s.L_nuc >= 0.5*max(Lrad,1.0) && push!(labels,"nuclear_half_radiative")
    if j < st.nz && s.M_surface >= 1 && s.Mdot_surface <= 0 && maximum(view(st.u,j+1:st.nz)) > 1e5
        push!(labels,"outflow_at_surface")
    end
    labels
end

function milestones!(dir,st,cfg,s)
    dir = joinpath(dir,"milestones")
    mkpath(dir)
    for label in criteria(st,cfg,s)
        path = joinpath(dir,label*".h5")
        isfile(path) || save_checkpoint(path,st,cfg)
    end
end
