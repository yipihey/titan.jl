# Check new Eulerian exports with a checkpoint for every frame. Never run a
# residual here. The reference values come from stored state and boundaries.
using Titan, Titan.Constants, Titan.ExplorerFrame, Titan.Gravity, Test, Printf
include(joinpath(@__DIR__, "../../../scripts/experiment.jl"))

function verify(dir)
    (;bc,cfg) = Experiment.restore(dir)
    cfg.hydro.gravity == :newtonian && cfg.mesh.mode == :eulerian ||
        error("Expected a Newtonian Eulerian run")
    ex = joinpath(dir,"export")
    keys,_,names,frames = ExplorerFrame._read_index(joinpath(ex,"frames.json"))
    @test !isempty(frames)
    open(joinpath(ex,"frames.f32")) do io
        for frame in frames
            row = Dict(zip(names, frame.s))
            file = @sprintf("ck_%09d.h5",Int(row["step"]))
            st,c = load_checkpoint(joinpath(dir,"ck",file))
            @test cfg == c
            @test (st.step,st.time,st.nz) == (row["step"],row["time_s"],frame.n)
            @test st.T[1] == row["T_c"]
            @test position(io) == frame.off
            a = read!(io, Matrix{Float32}(undef,st.nz,length(keys)))
            field(k) = view(a,:,findfirst(==(k),keys))
            @test field("logT") == Float32.(log10.(st.T))
            @test field("logrho") == Float32.(log10.(st.rho))
            @test field("xH2") == Float32.(st.x_chem[Titan.PrimordialNet.I_H2,:])
            @test field("logr_o") == Float32.(log10.(st.r[2:end] ./ R_SUN))
            @test field("logm_o") == Float32.(log10.(st.m[2:end] ./ M_SUN))
            for j in 2:st.nz
                halo = isnothing(bc.ext_halo) ? 0.0 : halo_mass(bc.ext_halo,st.r[j])
                expected = -G_NEWTON * (halo + st.m[j]) / st.r[j]^2
                @test field("mom_gravity")[j-1] == Float32(expected)
            end
            @test isnan(last(field("mom_gravity")))
            if row["has_protostar"] == 1
                # Core faces exclude the diagnostic boundary itself. The ratio
                # measures momentum change including transport, not acceleration.
                interior = 1:Int(row["j_hydrostatic"])-2
                ratio = abs.(field("mom_net")[interior] ./ field("mom_gravity")[interior])
                terms = ("gravity","pressure","radiation","advection","viscosity")
                rounded = [sum(Float64(field("mom_$k")[i]) for k in terms) for i in interior]
                naive = abs.(rounded ./ field("mom_gravity")[interior])
                isempty(ratio) || @info "interior |net/gravity|" file length(ratio) extrema(ratio) maximum(naive)
            end
        end
        @test eof(io)
    end
end
for dir in ARGS
    @testset "$dir" begin
        verify(dir)
    end
end
