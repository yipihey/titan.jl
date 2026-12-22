# Independent dilute-gas reference, without modifying rates or the EOS.
using Titan.Constants: M_H, M_D, M_H2, D0_H2_ERG, D0_HD_ERG, K_BOLTZ
using Titan.PrimordialNet: hd_k50, hd_k51, hd_k52, hd_k53, hd_k54, hd_k55

# Zúñiga et al. (2021), doi:10.1021/acs.jpca.1c06468, Tables 6 and 7,
# present-bl columns. Temperature (K) and equilibrium bound-level sums
# including nuclear spin weights. No interpolation or extrapolation.
const BOUND_LEVELS = ((1000.,24.59958,97.63808),
                      (2000.,52.05356,212.1389),
                      (4000.,134.5068,571.6614),
                      (6000.,267.9022,1164.111),
                      (10000.,722.5085,3206.224))

function hd_ratios(T,H2,HD)
    # Q = n(HD)n(H) / (n(D)n(H₂)). Ground-state H and D have the
    # same electronic degeneracy, with nuclear spin multiplicities 2,3.
    translation = ((M_D+M_H)*M_H/(M_D*M_H2))^1.5
    three_body = exp((D0_HD_ERG-D0_H2_ERG)/(K_BOLTZ*T))
    bound = three_body*translation*(2/3)*(HD/H2)
    neutral = hd_k54(T)/hd_k55(T)
    # Eliminate n(D+) and n(H+) using D + H+ <=> D+ + H.
    charged = (hd_k50(T)/hd_k51(T))*(hd_k52(T)/hd_k53(T))
    (;T,H2,HD,bound,three_body,neutral,charged)
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    for (i,data) in enumerate(BOUND_LEVELS)
        result = hd_ratios(data...)
        i==1 && println(join(keys(result),","))
        println(join(values(result),","))
    end
end
