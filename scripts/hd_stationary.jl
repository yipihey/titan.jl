# Frozen hydrogen reservoir. a,b link D and D⁺, c,d link D⁺ and HD,
# e,f link D and HD. Parallel paths between the same two species add.
function hd_stationary(a,b,c,d,e,f)
    all(x->isfinite(x) && x>=0,(a,b,c,d,e,f)) || error("Invalid transition rate")
    # Cofactors of the rate matrix, normalized to one deuterium nucleus.
    D = b*d+(b+c)*f
    Dp = a*(d+f)+e*d
    HD = a*c+e*(b+c)
    total = D+Dp+HD
    0<total<Inf || error("No unique stationary state")
    (;D=D/total,Dp=Dp/total,HD=HD/total)
end

stationary_hd(a,b,c,d,e,f) = hd_stationary(a,b,c,d,e,f).HD
