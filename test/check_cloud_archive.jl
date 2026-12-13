# julia --project=SOLVER test/check_cloud_archive.jl RUN PIN
# Exercise reference loading at the pair of half-steps in the Run 56 audit.
using Test
include("../scripts/cloud_masked_rows.jl")

function check_archive(root,pin)
    verify_cloud_inputs(root,pin,102,104)
    cfg = Titan.load_config(joinpath(root,"config.toml"))
    @testset "Separate trial and archive" begin
        st = archived_cloud_state(root,cfg,102)
        ref = archived_cloud_state(root,cfg,102)
        @test st !== ref && isequal(st,ref)
        original = ref.T[1]
        st.T[1] = nextfloat(original)
        @test ref.T[1]==original && !isequal(st,ref)
        a = archived_cloud_state(root,cfg,103)
        b = archived_cloud_state(root,cfg,104)
        @test st.step==102 && a.step==103 && b.step==104
        @test a.dt==b.dt
        @test Titan.State.clock_after(st.time,st.time_lo,a.dt+b.dt)==(b.time,b.time_lo)
        @test_throws ErrorException archived_cloud_state(root,nothing,102)
        @test isequal(ref,archived_cloud_state(root,cfg,102))
    end
end

abspath(PROGRAM_FILE)==(@__FILE__) && check_archive(ARGS...)
