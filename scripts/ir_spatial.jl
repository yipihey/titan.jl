"""Offline two spatial moments of signed intensity on a half chord."""
module SpatialIR

# For a stationary exponential, exit = mean + beta * slope, where
# slope = 3 integral (2u-1) I(u) du on [0,1]. Both vanish linearly in
# x after subtracting the mean. Divide their series by x first.
const NUM = ntuple(i -> 1/(Float64(factorial(i-1))*(i+1)),18)
const DEN = ntuple(i -> 3/(Float64(factorial(i-1))*(i+1)*(i+2)),18)
function fit(x)
    if x<1
        return evalpoly(-x,NUM)/evalpoly(-x,DEN)
    end
    e=exp(-x)
    w=-expm1(-x)/x
    (w-e)/(3*(w-2*(w-e)/x))
end

# P and O are upstream and downstream intensities. Q is the integrated
# emissivity. All are relative to one constant bath. Test the transport
# equation with 1 and 2u-1, then use O=m+beta*a to close the two rows.
# Separate the steady transmission so that it decays exponentially.
@inline function raw(P,Q,m0,a0,x,y)
    b=fit(x)
    z=x+y
    d=z*(z+1+3b)+6b
    T=exp(-x)*(x*(x+1+3b)+6b)+(1-3b)*y
    h=Q+y*m0
    O=(T*P+(z+6b)*h+z*b*y*a0)/d
    m=((z+6b)*P+(z+3b)*h-b*y*a0)/d
    a=(3*(m-P)+y*a0)/(z+3b)
    O,m,a
end

# Find the closest admissible exit, subject to BOTH transport rows.
# For a nonnegative intensity, |a|<=3m since |2u-1|<=1.
# Substituting m=(H-O)/z in the two inequalities gives an interval
# for the total exit. An empty interval is a failed stage.
function feasible(P,Q,m0,a0,x,y,bath,O)
    i=P+bath
    s=Q+x*bath
    old=m0+bath
    z=x+y
    H=i+s+y*old
    # In terms of m, the two slope bounds are D/(1+z) <= m <= D.
    # Compute the distance to the cone before dividing by three so a
    # stored extremal slope gives exactly zero on the following step.
    D=i+(s+y*((3old-a0)/3))/2
    lower=D/(1+z)
    D>=0 && H>=z*lower || return nothing
    # At a binding slope constraint use the equality directly. Computing
    # a from the second row can put the next state outside the cone.
    if O+bath>H-z*lower
        return H-z*lower-bath,lower-bath,-3lower
    elseif H>=z*D
        return H-z*D-bath,D-bath,3D
    end
    m=H/z
    -bath,m-bath,(y*a0+3*(2m-i))/z
end

end
