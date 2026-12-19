# Use the exact archived cloud states to compare the open angular closure
# with the pre-reflection solver and exercise the cached boundary change.
include("experiment.jl")
using Titan, Test
using Titan.Residuals: LRespCache, build_old_stage, compute_scales, residual!
using Titan.Constants: C_LIGHT
using Printf: @sprintf

module Original
using Titan: Constants
const source = "5f07fbdb853a6bb066cceea646afd9d338e7360a:src/radiation/BezierVEF.jl"
Base.include_string(@__MODULE__, read(`git show $source`, String), source)
end

function check_cloud(st, cfg, bc)
    @assert bc.rad_outer === :cmb && bc.rad_inner === :reflect
    L = Experiment.check_layout(st,cfg)
    old, sc = build_old_stage(st,cfg), compute_scales(st,cfg)
    cache = LRespCache(st.nz)
    b = (;(k=>getfield(bc,k) for k in fieldnames(BoundarySpec))...)
    mirror = BoundarySpec(;b...,rad_outer=:reflect)
    function factors(boundary, freeze)
        z = zeros((st.nz+1)*L.neqn)
        sink = Dict{Symbol,Any}()
        residual!(similar(z),z,st,old,sc,cfg,boundary,L,st.dt_next,1.;
            prepare_h2=true,diag_out=sink,freeze_nonlocal=freeze,eos_nuc_pre=cache)
        copy(sink[:f_edd]),copy(sink[:h_edd])
    end
    bath = factors(bc,true)
    @test bath == factors(bc,false)
    r, chi, source, Eout, Ein = cache.vef_key[1:5]
    f, h = zeros(st.nz), zeros(st.nz+1)
    for g in 1:L.ng
        boundary = Original.BezierVEF.bezier_eddfac!(f,h,r,chi[:,g],source[:,g];
            I_in=Ein[g]*C_LIGHT/(4π),I_out=Eout[g]*C_LIGHT/(4π))
        @test f == bath[1][g,:] && h == bath[2][g,:]
        @test boundary.g_out == cache.vef_val[3][g]
    end
    reflected = factors(mirror,true)
    @test reflected == factors(mirror,false)
    @test reflected != bath
    @test all(isfinite,reflected[1]) && all(isfinite,reflected[2])
    @test factors(bc,true) == bath
    println((;st.step,L.ng,st.nz,mirror_change=maximum(abs,reflected[1]-bath[1]),
             wall_flux_factor=maximum(abs, reflected[2][:,end])))
    flush(stdout)
end

function audit(root, steps)
    _,cfg,bc = Experiment.restore(root)
    @testset "Open cloud and cached mirror" begin
        for step in steps
            file = joinpath(root,@sprintf("ck/ck_%09d.h5",step))
            hash = Experiment.digest(file)
            st,c = load_checkpoint(file)
            @assert st.step == step && c == cfg
            check_cloud(st,cfg,bc)
            @test Experiment.digest(file) == hash
        end
    end
end
audit(ARGS[1],parse.(Int,ARGS[2:end]))
