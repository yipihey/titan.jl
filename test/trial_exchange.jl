# Process-local arithmetic experiment on the existing Run 93 equations.
module ExchangeTrial
using Titan
using Titan.Constants: C_LIGHT
using Titan.Residuals: value
using SHA: sha256

@inline function accurate(kappa,mean,emit,new,old,theta)
    theta==0.5 || theta==1.0 || error("Expected trapezoid or BDF stage")
    # The stage average was already rounded for the material coefficients.
    # Recover its low word for the explicit absorption product via TwoSum.
    low=0.
    if theta==0.5
        a,b=0.5*new,0.5*old
        d=mean-a
        low=(a-(mean-d))+(b-d)
    end
    p=C_LIGHT*kappa
    fma(p,mean,-emit)+fma(fma(C_LIGHT,kappa,-p),mean,p*low)
end

@inline function exchange(kappa,mean,emit,new,old,theta)
    # Preserve the derivative of the original product, including the
    # material response. As in gas storage, correct only the primal.
    y=accurate(value(kappa),value(mean),value(emit),value(new),old,theta)
    kappa isa Float64 && return y
    x=C_LIGHT*kappa*mean-emit
    (x-value(x))+y
end

function install()
    path=joinpath(pkgdir(Titan),"src","hydro","ResidualAssembly.jl")
    src=read(path,String)
    @assert bytes2hex(sha256(src))=="23c728bfa85f916a57c920ffa01f59a0ab90150e2bb3ae502ed56b50563b7f45"
    body=src[first(findfirst("@noinline function _residual_core!",src)):end]
    old="C_LIGHT * kap_E[g, k] * Eθ[g, k] - emiss[g, k]"
    @assert count(old,body)==2
    code="Main.ExchangeTrial.exchange(kap_E[g,k],Eθ[g,k],emiss[g,k],En[g,k],old.E[g,k],θ)"
    Base.include_string(Titan.Residuals,replace(body,old=>code),path)
end
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    ExchangeTrial.install()
    include("thermal_retry_trace.jl")
end
