# Exercise the same update expressions as the isolated mixed trial.
# Include the pinned solver's final assembly of the temperature row.
using Test, ForwardDiff
using ForwardDiff: value
using Titan.Constants: C_LIGHT
using Titan.Trbdf2: B_BDF
import Titan
include("../scripts/ir_characteristics.jl")
const CT=Characteristics

function between(text,start,stop)
    @assert count(start,text)==1
    tail=last(split(text,start))
    @assert occursin(stop,tail)
    first(split(tail,stop))
end
let
    trial=read(joinpath(@__DIR__,"../scripts/stream_mixed_absorption.jl"),String)
    correction=between(trial,"correction=\"\"\"","\"\"\"")
    assembly=read(joinpath(pkgdir(Titan),"src/hydro/ResidualAssembly.jl"),String)
    marker="R[off + ie] = rad_tr_g + xch_g"
    finish=marker*between(assembly,marker,"\n            end")
    # Give the test a nonzero existing thermal exchange. The total
    # thermal row has already cancelled it at the assembly point.
    Base.include_string(Main,"""
    function probe_pair(increment,tau,combined,θ)
        k=ie=1
        off=0
        L=(;it=2)
        sc=(;rad_therm=[combined])
        dt=inv(C_LIGHT)/(θ==0.5 ? 1+B_BDF : 1.)
        dθ=[1.]
        kap_E=reshape([tau/2],1,1)
        rws=(;mol_ir=[(0.,tau/2)])
        ir_power=[0.,0.]
        transport_c=[zero(increment),-increment/C_LIGHT]
        rad_tr_g=3.
        xch_g=2.
        R=[zero(increment+tau),combined ? 4. : 4. - xch_g]
        diag_out=Dict(:characteristics=>(;absorbed=[zero(increment+tau)]))
        $correction
        $finish
        (radiation=R[1],gas=combined ? R[2]-R[1] : R[2],
         transfer=diag_out[:characteristics].absorbed[1])
    end
    """)
end

@testset "Conservative transfer in separate and combined temperature rows" begin
    for thermal in (false,true), θ in (0.5,1.), tau in (0.,1e-9,0.5,2.,1e4),
            change in (-3.,0.,4.)
        result=probe_pair(change,tau,thermal,θ)
        expected=iszero(tau) ? 0. : Float64(1+expm1(-BigFloat(tau))/BigFloat(tau))
        @test result.transfer≈change*expected rtol=16eps()
        @test result.gas≈2-change*expected atol=32eps()
        @test result.radiation≈5+change*expected atol=32eps()
        @test result.radiation+result.gas≈7. atol=16eps()
        f(x)=probe_pair(x,tau,thermal,θ)
        @test ForwardDiff.derivative(x->f(x).gas,change)≈-expected atol=16eps()
        @test ForwardDiff.derivative(x->f(x).radiation,change)≈expected atol=16eps()
    end
    @test_throws ErrorException probe_pair(1.,-1.,true,1.)
end

if !isempty(ARGS)
    @testset "Observed mixed shell corrections in both row forms" begin
        lines=readlines(only(ARGS))
        @test length(lines)==4
        for line in lines[2:end], thermal in (false,true)
            d=Dict(zip(split(first(lines),','),parse.(Float64,split(line,','))))
            r=probe_pair(d["raw"],d["tau"],thermal,1.)
            @test r.transfer≈d["absorption"] rtol=16eps()
            @test r.gas-2≈-d["absorption"] atol=8eps()
            @test r.radiation-5≈d["absorption"] atol=8eps()
        end
    end
end
