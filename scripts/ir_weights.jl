using ForwardDiff: value

# w = integral exp(-t*u) du, v = integral (1-exp(-t*u))/t du
# on u in [0,1]. Return 1-w separately to resolve small optical depths.
# v(t) = sum (-t)^n/(n+2)!. At the solver's split of 1/2, the first
# omitted value and derivative terms are below 9e-20 and 3e-18.
const RAMP = ntuple(i->1/factorial(i+1),16)
@inline function ray_weights(t)
    if value(t)<0.5
        # Differentiating (t*v)/t cancels the leading slope at small t.
        v = evalpoly(-t,RAMP)
        return one(t)-t*v,v,t*v
    end
    w = (one(t)-exp(-t))/t
    w,(one(t)-w)/t,one(t)-w
end
