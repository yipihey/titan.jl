using Test, ForwardDiff
include("../scripts/cloud_ir_characteristics.jl")
include("../scripts/ir_fluence.jl")
include("../scripts/ir_flight.jl")

const FIXED="--fixed" in ARGS
filter!(!=("--fixed"),ARGS)
const Candidate=FIXED ? IRFlight : IRFluence

function sweep!(fast,out,old,geo,χ,q,h,bath,p;boundary=0.)
    if fast
        Candidate.advance!(out,old,geo,χ,q,h,bath;pressure=p,boundary)
    else
        CT.advance!(out,old,geo.disk,χ,q,h,bath;pressure=p,boundary,projection=Val(:moment))
    end
end

function signal(f,p)
    vcat(f.energy,f.average,f.power_c,p.terminal,p.average)
end

@testset "Integrated face illumination" begin
    geo=Rays.geometry([0.,1e-14,0.011,0.3,1.])
    g=geo.disk
    old,a,b=(CT.Field(g) for _ in 1:3)
    pa,pb=CT.Pressure(geo),CT.Pressure(geo)
    # Leave several bright and dark strips in the old field.
    χ=[3.,.3,.1,0.]
    q=[1.,0.,-.01,0.]
    for i in 1:8
        CT.advance!(a,old,g,χ,q,i/128,1.;boundary=iseven(i) ? 1. : 0.,projection=Val(:moment))
        old,a=a,old
    end
    for h in (0.5,2.,nextfloat(2.),3.,1e10), incoming in (0.,1.,-.5),
        opacity in (zero(χ),χ,1000χ)
        source=iszero(opacity) ? abs.(q) : q
        sweep!(false,a,old,geo,opacity,source,h,1.,pa;boundary=incoming)
        sweep!(true,b,old,geo,opacity,source,h,1.,pb;boundary=incoming)
        @test isequal(a.pieces,b.pieces) && isequal(a.ends,b.ends)
        @test isequal(pa.terminal,pb.terminal) && isequal(a.energy,b.energy)
        for (x,y) in ((a.average,b.average),(a.power_c,b.power_c),(pa.average,pb.average))
            @test isapprox(x,y;rtol=64eps())
        end
    end
    function response(x,fast)
        p=CT.Pressure(geo,eltype(x))
        f=CT.Field(g,eltype(x))
        sweep!(fast,f,old,geo,x[1:4],x[5:8],3.,1.,p;boundary=.25)
        signal(f,p)
    end
    x=vcat(χ .+ .05,q)
    J=ForwardDiff.jacobian(y->response(y,true),x)
    @test isapprox(J,ForwardDiff.jacobian(y->response(y,false),x);rtol=64eps())
    dx=[.4,-.2,.3,.1,.5,.7,-.4,.2]
    δ=cbrt(eps())
    fd=(response(x+δ*dx,true)-response(x-δ*dx,true))/(2δ)
    @test isapprox(J*dx,fd;rtol=32δ^2)
end

function timing(f,args)
    # Warm both dispatch paths, alternate order to reduce timing bias.
    for fast in (false,true)
        f(fast,args...)
    end
    ns=[Int[],Int[]]
    for i in 1:6, fast in (iseven(i),isodd(i))
        start=time_ns()
        f(fast,args...)
        push!(ns[1+fast],time_ns()-start)
    end
    map(ns) do v
        sort!(v)
        (v[3]+v[4])/2e9
    end
end

function compare_trial(old,geo,χ,q,h,bath)
    T=eltype(χ)
    f=CT.Field(geo.disk,T)
    p=CT.Pressure(geo,T)
    args=(f,old,geo,χ,q,h,bath,p)
    normal,fast=timing(sweep!,args)
    sweep!(false,args...)
    original=signal(f,p)
    sweep!(true,args...)
    trial=signal(f,p)
    # Relative norm per output, not against the largest power alone.
    n=length(q)
    groups=(1:n,n+1:2n,2n+1:3n+1,3n+2:4n+1,4n+2:5n+1)
    function error(part)
        maximum(groups) do group
            a,b=part.(original[group]),part.(trial[group])
            scale=maximum(abs,a)
            iszero(scale) ? maximum(abs,b) : maximum(abs,a.-b)/scale
        end
    end
    primal=error(ForwardDiff.value)
    tangent=T==Float64 ? 0. : error(z->ForwardDiff.partials(z)[1])
    FIXED && @test reinterpret(UInt64,original)==reinterpret(UInt64,trial)
    (;normal,fast,primal,tangent)
end

function audit(path,out)
    data=h5open(read,path)
    geo=Rays.geometry(data["r"])
    g=geo.disk
    old,a,b=(CT.Field(g) for _ in 1:3)
    pa,pb=CT.Pressure(geo),CT.Pressure(geo)
    n=length(g.volume)
    ispath(out) && error("Need a fresh output directory")
    mkdir(out)
    for k in eachindex(data["1"]["h"]), i in 1:2
        stage=data[string(i)]
        h,bath=stage["h"][k],stage["bath"][k]
        χ,q=stage["χ"][:,k],stage["q"][:,k]
        sweep!(false,a,old,geo,χ,q,h,bath,pa)
        sweep!(true,b,old,geo,χ,q,h,bath,pb)
        for (key,v) in (("energy",a.energy),("average",a.average),("power_c",a.power_c),("pressure",pa.average))
            @test isequal(stage[key][:,k],v)
        end
        @test isequal(a.energy,b.energy) && isequal(pa.terminal,pb.terminal)
        @test isequal(a.pieces,b.pieces) && isequal(a.ends,b.ends)
        FIXED && @test isequal(signal(a,pa),signal(b,pb))
        function gap(x,y)
            scale=maximum(abs,x)
            maximum(abs,x.-y)/(iszero(scale) ? 1. : scale)
        end
        J=gap(a.average,b.average)
        K=gap(pa.average,pb.average)
        P=gap(a.power_c,b.power_c)
        check=residuals(g,old,b,h,χ,q)
        @test max(J,K,P,check.peak)<=n*eps()
        Experiment.append_row(joinpath(out,"intervals.csv"),(;k,i,h,diameters=h/(2last(geo.r)),J,K,P,check.peak))
        if k in (23,26,27,35,40,60,75,85,95) && i==2
            for dual in (false,true)
                lane(x)=dual ? ForwardDiff.Dual.(x,x.*sin.(1:n)) : x
                t=compare_trial(old,geo,lane(χ),lane(q),h,bath)
                @test max(t.primal,t.tangent)<=n*eps()
                Experiment.append_row(joinpath(out,"cost.csv"),(;k,i,dual,t...))
            end
        end
        CT.reduce_history!(a,128)
        old,a=a,old
    end
end

function prescribed(path,out)
    data=h5open(read,path)
    @assert data["format"]=="titan-endpoint-ir-v1"
    geo=Rays.geometry(data["r_cm"])
    g=geo.disk
    bath=data["bath_erg_cm3"]
    n=length(g.volume)
    old,a=CT.Field(g),CT.Field(g)
    p=CT.Pressure(geo)
    exposed=CT.Exposure(g)
    mkdir(out)
    count=0
    for (i,h) in enumerate(data["cdt_cm"])
        k=cld(i,2)
        χ,q=data["chi_cm_inv"][:,k],data["emit_erg_cm4"][:,k]
        count+=h>2last(geo.r)
        if k in (40,75,84,90,95,98,105,150,202,266,332,595,741,759)
            CT.prepare!(exposed,old,h)
            for dual in (false,true)
                lane(x)=dual ? ForwardDiff.Dual.(x,x.*sin.(1:n)) : x
                t=compare_trial(exposed.input,geo,lane(χ),lane(q),h,bath)
                @test max(t.primal,t.tangent)<=n*eps()
                Experiment.append_row(joinpath(out,"sample.csv"),
                    (;k,i,dual,diameters=h/(2last(geo.r)),pieces=length(old.pieces),
                     prepared=length(exposed.input.pieces),t...))
            end
        end
        sweep!(false,a,old,geo,χ,q,h,bath,p)
        CT.reduce_history!(a,128)
        old,a=a,old
    end
    println((;count,intervals=length(data["cdt_cm"])))
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    @testset "Coupled cloud replay" begin
        if length(ARGS)==3 && first(ARGS)=="--prescribed"
            prescribed(ARGS[2:3]...)
        else
            audit(ARGS...)
        end
    end
end
