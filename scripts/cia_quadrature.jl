# Compare means over the actual CIA support to the six-group opacity nodes.
include("cia_inputs.jl")
using Titan.CollisionInduced: Spectrum, brackets, coefficient
using Titan.Constants: C_LIGHT, H_PLANCK, EV_ERG, K_BOLTZ, SIGMA_SB
using Titan.MultigroupOpacity: default_opac_mg6, _b_group_scaled_bs
using Titan.CollisionInduced: panels


function means(spectrum,ids,grid,pt,g,T)
    s,w = grid
    lo = pt.lo_ev[g]*EV_ERG/H_PLANCK
    b = brackets(spectrum,T)
    norm = 4SIGMA_SB*T^4*_b_group_scaled_bs(pt,g,T)
    k1 = k2 = k3 = 0.
    for (i,q) in enumerate(ids)
        ν = s[i]*C_LIGHT
        B = 2H_PLANCK*ν^3/C_LIGHT^2*exp(-H_PLANCK*(ν-lo)/(K_BOLTZ*T))/(-expm1(-H_PLANCK*ν/(K_BOLTZ*T)))
        a = w[i]*C_LIGHT*4π*B/norm
        k1 += a*coefficient(spectrum.molecular,q,b[1])
        k2 += a*coefficient(spectrum.helium,q,b[2])
        k3 += a*coefficient(spectrum.atomic,q,b[3])
    end
    (k1,k2,k3)
end

function study(root)
    pt = default_opac_mg6().pt
    for g in 1:2
        I = pt.g_start[g]:pt.g_start[g+1]-1
        widths = [0,400,200,100,50,25,8]
        grids = [(pt.ν_nodes[I] ./ C_LIGHT,pt.w_dν[I] ./ C_LIGHT)]
        for width in widths[2:end]
            push!(grids,panels(pt.lo_ev[g]*EV_ERG/H_PLANCK/C_LIGHT,pt.hi_ev[g]*EV_ERG/H_PLANCK/C_LIGHT,width))
        end
        spectrum = CIAInputs.load(root,reduce(vcat,first.(grids)))
        offsets = cumsum([0;length.(first.(grids))])
        for T in (54.5,100.,175.,200.,400.,825.,1000.,1250.,1800.,2250.,3000.,3500.,5000.,7000.,9000.)
            answers = [means(spectrum,offsets[i]+1:offsets[i+1],grid,pt,g,T) for (i,grid) in enumerate(grids)]
            for (i,answer) in enumerate(answers)
                row = (g,T,widths[i],length(grids[i][1]),answer...,((answer ./ last(answers)) .- 1)...)
                println(join(row,','))
            end
        end
    end
end

if abspath(PROGRAM_FILE)==@__FILE__
    println("group,T_K,panel_cm_inverse,nodes,H2_H2,H2_He,H2_H,error_H2_H2,error_H2_He,error_H2_H")
    study(only(ARGS))
end
