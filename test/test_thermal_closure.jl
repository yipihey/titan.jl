using Titan, Test
using Titan.Config: TitanConfig, SolverConfig, MicrophysicsConfig, config_to_dict,
                    config_from_dict, validate_config
using Titan.Residuals: EqLayout, idx_E
using Titan.State: SimState

@testset "Local radiation correction inside the gas check" begin
    TR = Titan.Trbdf2
    solver = SolverConfig(correct_thermal_groups=true)
    @test !haskey(config_to_dict(TitanConfig())["solver"],"correct_thermal_groups")
    @test_throws ArgumentError validate_config(TitanConfig(;solver))
    micro = MicrophysicsConfig(include_h2_ali=true,h2_tables_sha256=repeat("0",64))
    cfg = TitanConfig(;solver,microphysics=micro)
    @test validate_config(config_from_dict(config_to_dict(cfg)))==cfg
    bad = config_to_dict(cfg)
    bad["mesh"]["mode"]="lagrangian"
    @test_throws ArgumentError validate_config(config_from_dict(bad))
    L = EqLayout(cfg)
    st = SimState(2,cfg)
    st.r .= [0.,1.,2.]
    st.E .= 1.
    n = 3*L.neqn
    rows,mask = zeros(n),falses(n)
    dm = ones(2)
    cs = ones(2)
    κ = fill(1/Titan.Constants.C_LIGHT,L.ng,2)
    mask[idx_E(L,3)] = true
    # With h=V and cκ=1 the TR slope is 1.5 and the BDF slope is 2.
    h = Titan.MeshMotion.zone_volume(0.,1.,true)
    for k in 1:2, g in 1:L.ng
        rows[(k-1)*L.neqn+idx_E(L,g)] = 0.375
    end
    rows[idx_E(L,4)] = 3. # Negative root
    rows[idx_E(L,5)] = 1. # Above the remaining update budget
    rows[idx_E(L,6)] = Inf
    for (θ,expected) in ((0.5,0.25),(1.,0.1875))
        trial = copy(st)
        delta = TR._thermal_proposal!(trial,L,h,θ,rows,dm,cs,κ,[true,false],mask,0.5,0.25)
        @test delta==expected
        @test trial.E[2,1]==1-expected
        @test all(==(1.),trial.E[[1,3,4,5,6],1])
        @test all(==(1.),trial.E[:,2])
        @test all(==(1.),st.E)
        @test TR._thermal_proposal!(trial,L,h,θ,rows,dm,cs,κ,[true,false],mask,0.5,0.)==0
    end
    # The separate gas check uses the full tolerance, while the
    # correction may spend only the remaining update budget.
    combined = falses(2)
    cs[2] = 2.
    rows[L.it] = -0.5
    rows[L.neqn+L.it] = nextfloat(2.)
    @test !TR._held_gas_closed(rows,combined,dm,cs,L,1.,0.5)
    trial = copy(st)
    @test TR._thermal_proposal!(trial,L,1.,1.,rows,dm,cs,κ,combined,mask,0.5,0.25)>0
    @test trial.E[:,1] == st.E[:,1]
    @test trial.E[1,2] == st.E[1,2]
    @test trial.E[2,2] < st.E[2,2]
    @test !any(combined)
    rows[L.neqn+L.it] = 2.
    @test TR._held_gas_closed(rows,combined,dm,cs,L,1.,0.5)
    @test TR._thermal_proposal!(copy(st),L,1.,1.,rows,dm,cs,κ,combined,mask,0.5,0.25)==0
end
