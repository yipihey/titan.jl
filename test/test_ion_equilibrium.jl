using Test
include("compare_ion_equilibrium.jl")


function response(r,model,helium)
    a=IE.solve(r,model;helium)
    # The reported cv includes relaxation of the active populations.
    # Independently perturb the specific energy and fully solve again.
    # A symmetric difference has O(h²) truncation and O(tol/h) solve
    # error. Use the cube root of the solve tolerance in thermal units.
    h=cbrt(1e-11)
    scale=r.nH_tot*IE.K_BOLTZ*a.T/r.rho
    t(sign)=IE.solve(merge(r,(;u=r.u+sign*h*scale)),model;helium,initial=a.x).T
    @test isapprox((t(1)-t(-1))/(2*h*a.T),1/a.cv;rtol=64*h^2)
    # Moving the start by a factor of 1000 is a numerical test, not a
    # bound on the equilibrium abundance. Include an energy perturbation.
    x=IE.seed(r,model)
    x[3:4].*=1000
    x[7]=log(1.1)
    b=IE.solve(r,model;helium,initial=x,tol=1e-12)
    for key in (:T,:p,:cv)
        @test isapprox(getproperty(a,key),getproperty(b,key);rtol=1e-9)
    end
    for key in keys(a.gas)
        @test isapprox(a.gas[key],b.gas[key];rtol=1e-9)
    end
    @test a.cv>0 && a.err<=1e-11
    @test abs(a.pressure_error)<=1e-11 && abs(a.energy_error)<=2e-11
end

function checks(input,levels)
    models=spectra(levels)
    data=target.(readlines(input)[2:end])
    @testset "Endpoint inversion and differential heat capacity" begin
        for i in (1,13,length(data)-99,length(data)-87)
            r=data[i]
            @test r.k in (1,13)
            for helium in (true,false),model in models
                response(r,model,helium)
            end
        end
    end
end

length(ARGS)==2 || error("Expected TARGETS LEVELS")
checks(ARGS...)
