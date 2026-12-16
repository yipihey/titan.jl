# Challenge the five-variable inversion with a different start and a
# separate check of the thermal and chemical directional derivatives.
include("compare_hydrogen_energy.jl")
using Test

function check(series)
    targets=readlines(joinpath(IONS,"equilibrium/targets.csv"))[2:end]
    cols=zeros(3)
    @testset "Local energy and reaction Jacobian" begin
        replay(series) do n,k,x,trace
            n in (279,285,292) || return
            d=x.d
            k==100 && fill!(cols,0.)
            h=cols[1]
            cols .+= x.interval[3] .* (d.nH,d.nHe,d.nHep)
            k in (1,7,13) || return
            row=split(targets[100*(n-279)+k],',')
            rho,u,nn=parse.(Float64,row[[5,6,19]])
            ref=(;rho,u,nn)
            columns=(h,cols[2],cols[3])
            fixed=HI.solve(x,columns)
            for oscillator in (false,true)
                f(y)=thermal(x,columns,ref,y,oscillator)
                y=SVector(fixed.h,fixed.e,fixed.m,fixed.p,x.T)
                alt=SVector(d.nH,d.ne,d.nH2,d.nHp,1.05*x.T)
                r=MI.invert(f,y,64eps())
                q=MI.invert(f,alt,64eps())
                for key in (:T,:pressure,:h,:e,:p,:m)
                    @test isapprox(getproperty(r,key),getproperty(q,key);rtol=1e-10)
                end
                # Center the difference on the converged state. Hold the two
                # kinetic scales fixed while varying the log densities
                # and temperature along a single direction.
                y0=SVector(r.h,r.e,r.m,r.p,r.T)
                v=SVector(0.25,-0.5,1.,-0.75,0.5)
                scales=SVector(1.,1.,r.scale,r.proton_scale,1.)
                g(t)=f(y0 .* exp.(t .* v)).raw ./ scales
                ad=ForwardDiff.derivative(g,0.)
                a=cbrt(eps())
                fd=(g(a)-g(-a))/(2a)
                for j in eachindex(ad)
                    @test isapprox(fd[j],ad[j];atol=128a^2,rtol=128a^2)
                end
            end
        end
    end
end
check(only(ARGS))
