# Run against f5335992 to audit the 15-argument radiation momentum closure.
using Titan, ForwardDiff
using Titan.Constants: C_LIGHT
using Titan.MultigroupRad: interface_chi
using Titan.Residuals: _absorbing_front_chi

function front_limits()
    # No scattering. Unit face area. Half columns are 1 and 0.1 g/cm².
    # Keep the streaming and energy-ratio weights fixed while changing opacity.
    front(x) = _absorbing_front_chi(0.25,x,0.,0.,2.,0.2,1.,0.6,true,
                                    4.,1.,0.,0.,0.25,x)
    x = 7.65
    println("chi,front,slab,dfront,central_difference")
    for p in (x-0.1,x,x+0.1)
        h = cbrt(eps(Float64))*p
        deriv = ForwardDiff.derivative(front,p)
        fd = (front(p+h)-front(p-h))/(2*h)
        println(join((p,front(p),interface_chi(0.25,p,2.,0.2,1.,true),deriv,fd),","))
    end
    # Exact local continuum source balance in each cell, with a gradient.
    # This checks the algebraic limit only. No assumption about a global LTE solution.
    balanced(e) = _absorbing_front_chi(1.,10.,0.,0.,200.,200.,1.,0.001,true,
                                        e,1.,C_LIGHT*e,C_LIGHT*10,1.,10.)
    slab = interface_chi(1.,10.,200.,200.,1.,true)
    println("energy_ratio,balanced,slab")
    for e in (1.,2.,4.)
        println(join((e,balanced(e),slab),","))
    end
end

front_limits()
