# Independent finite differences of the thirteen-equation response.
include("common_ion_potential.jl")
using Test

function derivatives(series,levels,results)
    models=spectra(levels)
    targets=readlines(joinpath(IONS,"equilibrium/targets.csv"))[2:end]
    header,data...=readlines(results)
    names=Tuple(Symbol.(split(header,',')))
    @assert length(data)==728
    prior=(nHm=0.,nH2p=0.)
    cols=zeros(3)
    @testset "Implicit reaction derivatives at fixed gas energy" begin
        replay(series) do n,k,x,trace
            n in (279,285,292) || return
            k==100 && fill!(cols,0.)
            d=x.d
            columns=Tuple(cols)
            cols .+= x.interval[3] .* (d.nH,d.nHe,d.nHep)
            k in (1,7,13) || return
            values=split(targets[100*(n-279)+k],',')
            u,nn=parse.(Float64,values[[6,19]])
            ref=(;u,nn)
            for j in 2:5
                model=models[j]
                cells=split(data[52*(n-279)+4*(13-k)+j-1],',')
                @assert (n,k,model.name)==(parse(Int,cells[1]),parse(Int,cells[2]),Symbol(cells[3]))
                # Use the actual Newton unknowns. The two conditional
                # rate outputs agree with them only to solve tolerance.
                row=NamedTuple{names}(Tuple(cells))
                y=SVector{13}(parse.(Float64,(row.h,row.e,row.m,row.p,row.nD,row.nDp,row.nHD,
                    row.nHe,row.nHep,row.nHepp,row.T,row.trial_hm,row.trial_mp)))
                f(z)=material(x,columns,prior,ref,model,z)
                r=f(y)
                @test maximum(abs,r.defects)<=64eps()
                @test maximum(abs,r.defects)==parse(Float64,row.err)
                scales=SVector(r.scales...,1.,1.,1.)
                v=SVector(1.,0.5,-0.75,-1.,0.3,-0.4,0.7,0.1,-0.9,0.2,0.4,-0.2,0.1)
                g(t)=f(y .* exp.(t .* v)).raw ./ scales
                ad=ForwardDiff.derivative(g,0.)
                tol=128cbrt(eps())^2
                for a in (eps()^0.2,eps()^0.2/2)
                    fd=(8*(g(a)-g(-a))-(g(2a)-g(-2a)))/(12a)
                    for i in eachindex(ad)
                        @test isapprox(ad[i],fd[i];atol=tol,rtol=tol)
                    end
                end
            end
        end
    end
end
derivatives(ARGS...)
