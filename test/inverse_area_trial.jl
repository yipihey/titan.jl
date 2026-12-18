# Diagnostic only. Change a single mass flux expression in an isolated Julia
# process. The same method supplies the ordinary and ForwardDiff evaluations.
include("isotope_arithmetic.jl")
using LinearAlgebra: BLAS
using ForwardDiff: value

const inverse_area_trial = Ref(false)

@inline function inverse_area_density(d,r,v,j,n)
    i = value(v)>=0 ? j-1 : j
    (i==1 || i==n) && return d[i]
    left,right = d[i]-d[i-1],d[i+1]-d[i]
    ((value(left)>0 && value(right)>0) || (value(left)<0 && value(right)<0)) || return d[i]
    mean_x(k) = -3/(r[k]^2+r[k]*r[k+1]+r[k+1]^2)
    x = mean_x(i)
    low,high = -1/r[i]^2,-1/r[i+1]^2
    a,b = left/(x-mean_x(i-1)),right/(mean_x(i+1)-x)
    slope = 2*a*(b/(a+b))
    for limit in (left/(x-low),right/(high-x))
        abs(value(limit))<abs(value(slope)) && (slope=limit)
    end
    d[i]+slope*((j==i ? low : high)-x)
end

function install_density(extra=Pair{String,String}[])
    original = "vanleer_face(dθ, rθ, rcθ, ur[j], j, nz)"
    trial = "Main.inverse_area_density(dθ,rθ,ur[j],j,nz)"
    change_method(Titan.Residuals,"src/hydro/ResidualAssembly.jl",
        ("7e488dfb5af5743429208859c5c1d89c7e7f5e25f86445a7d41f5ae661f24c3e",),
        "@noinline function _residual_core!(",
        [original=>"Main.inverse_area_trial[] ? $trial : $original", extra...])
end
