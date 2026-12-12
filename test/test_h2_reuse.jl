# Optional, pass the verified v1 table directory as the sole argument.
using Test, Titan
using Titan.Trbdf2, Titan.Residuals
include("../scripts/h2_inputs.jl")

@testset "Exact H₂ field reuse" begin
    tables = H2Inputs.load(only(ARGS))
    st,cfg,bc = Titan.ABN02.production(:eulerian;nz=12,h2_tables=tables)
    lines = H2Coupling(tables,st.nz)
    initialize_h2!(st,cfg,bc,lines)
    sink = Trbdf2._line_snapshot(st,build_old_stage(st,cfg),cfg,bc,EqLayout(cfg),
                                 st.dt_next,1.0,nothing)
    baseline = lines.last
    @test Trbdf2._transfer!(lines,deepcopy(sink),cfg,bc) === baseline.field
    @test (lines.transfers,lines.reuses) == (1,1)
    @test lines.ws.pops == st.h2_pops

    # The key owns all transport arrays. Even a one-ulp difference matters.
    key = baseline.inputs
    target = deepcopy(key)
    fill!(target.κ,0)
    target.κ[2,:] .= 1
    placed = Trbdf2._line_continuum(target,tables.model.transitions)
    @test size(placed.χ,1) == 231
    @test count(>(0),placed.χ[:,1]) == 50
    for i in 1:12
        x = deepcopy(key)
        (r,u,ρ,T,n,κ,emiss,edges) = x
        a = (r,u,ρ,T,n...,κ,emiss,edges)[i]
        a[2] = nextfloat(a[2])
        @test !isequal(x,key)
    end
    altered = deepcopy(sink)
    altered[:emiss][1,2] *= 2
    changed = Trbdf2._transfer_inputs(altered,cfg,bc)
    @test changed.κ == key.κ
    @test changed.emiss[1,2] == 2key.emiss[1,2] > 0
    # Perturb only the second band. The first band's opacity is unchanged.
    altered[:kap_P][2,2] = nextfloat(altered[:kap_P][2,2])
    altered[:emiss][1,2] = key.emiss[1,2]
    @test !isequal(Trbdf2._transfer_inputs(altered,cfg,bc),key)
    @test !isequal(merge(key,(T_cmb=nextfloat(key.T_cmb),)),key)
    sink[:h2_T][2] = nextfloat(sink[:h2_T][2])
    @test key.T[2] != sink[:h2_T][2]
    Trbdf2._transfer!(lines,sink,cfg,bc)
    @test (lines.transfers,lines.reuses) == (2,1)
    @test lines.last.inputs.T == sink[:h2_T]

    # After an exception, the workspace cannot be presumed intact.
    bad = deepcopy(sink)
    bad[:h2_r][3] = bad[:h2_r][2]
    @test_throws ArgumentError Trbdf2._transfer!(lines,bad,cfg,bc)
    @test isnothing(lines.last)
    Trbdf2._transfer!(lines,sink,cfg,bc)
    @test (lines.transfers,lines.reuses) == (4,1)
    sink[:h2_T][2] = key.T[2]
    Trbdf2._transfer!(lines,sink,cfg,bc)
    @test lines.ws.pops == st.h2_pops
    corrupt = copy(st)
    corrupt.h2_pops[1,1] = nextfloat(corrupt.h2_pops[1,1])
    @test_throws ErrorException Titan.ExplorerFrame.explorer_frame(corrupt,cfg;bc,lines)
    @test (lines.transfers,lines.reuses) == (5,2)
end
