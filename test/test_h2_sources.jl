using Test, Titan, Titan.Residuals, Titan.ExplorerFrame
using Titan.PrimordialNet: primordial_rhs
using Titan.Constants: M_H

# The atomic response contains independent arrays in immutable containers.
# Compare their contents recursively, including all chemical derivatives.
same_result(x::Union{Number,AbstractArray},y) = isequal(x,y)
same_result(x,y) = typeof(x) === typeof(y) &&
    all(i->same_result(getfield(x,i),getfield(y,i)),1:fieldcount(typeof(x)))

@testset "Signed H₂ chemistry" begin
    for T in (500.,10000.), include_D in (true,false)
        ρ = 1e-12
        function sample(sink)
            primordial_rhs(ρ,T,1e-5,0.1,1e-6,0.,Float64[],Float64[];
                           include_D, xDp=1e-5,xHD=0.01,h2_sources=sink)
        end
        r = Ref{Titan.Residuals._H2Sources}()
        rhs = sample(r)
        equal = same_result(rhs,sample(nothing))
        @test equal
        @test (r[].neutral > 0) == (T == 500.)
        @test iszero(r[].lw)
        @test iszero(r[].hd) == !include_D
        @test abs(sum(values(r[])) - 0.5*(ρ*0.75/M_H)*rhs.dx_H2) <=
              8eps()*sum(abs,values(r[]))
    end
    st,cfg,bc = Titan.ABN02.production(:eulerian;nz=8)
    L = EqLayout(cfg)
    δ = zeros((st.nz+1)*L.neqn)
    old,sc = build_old_stage(st,cfg),compute_scales(st,cfg)
    function evaluate(sink)
        R = similar(δ)
        residual!(R,δ,st,old,sc,cfg,bc,L,st.dt_next,1.;diag_out=sink)
        R
    end
    sink = Dict{Symbol,Any}()
    a = evaluate(nothing)
    @test all(isfinite,a)
    @test a == evaluate(sink)
    cols = Dict(k=>v for (k,d,v) in explorer_frame(st,cfg;bc,sink).fields)
    fields = Dict(k=>v for (k,d,v) in ExplorerFrame._h2_sources(sink))
    for (key,v) in fields
        @test ldexp.(cols["frac_$key"],Int.(cols["exp2_$key"])) == v
    end
    @test length(fields) == 7
    net = pop!(fields,"h2_rate_net")
    @test net == 0.5 .* sink[:nH_tot] .* sink[:dxH2_dt]
    @test all(abs.(sum(values(fields)) .- net) .<= 8eps() .* sum(abs.(v) for v in values(fields)))
end
