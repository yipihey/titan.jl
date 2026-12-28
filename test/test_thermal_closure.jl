using Titan, Test
using Titan.Config: TitanConfig, SolverConfig, MicrophysicsConfig, config_to_dict,
                    config_from_dict, validate_config
using Titan.Residuals: EqLayout, idx_E
using Titan.State: SimState
import ForwardDiff

@testset "Atomic line response at fixed populations" begin
    MA = Titan.ModelAtom
    edges = collect(Float64,Titan.Constants.DEFAULT_MG6_EDGES_EV)
    T = 1.0e4
    E = fill(1.,6)
    args = (T,1.e6,1.e9,1.e6,1.e8,1.e5,1.e3)
    summary(e,track) = MA.solve_cr_triplet_summary(args...,e,6,edges;track_line_slope=track)
    a,b = summary(E,false),summary(E,true)
    @test a.line_slope === nothing
    @test a.buf == b.buf
    @test all(isfinite,b.line_slope) && any(<(0),b.line_slope)
    for seed in (0.,1.)
        D = [ForwardDiff.Dual(e,seed) for e in E]
        # Copy the first buffer before the next temporary ring allocation.
        raw = copy(summary(D,false).buf)
        tracked = summary(D,true)
        @test isequal(raw,tracked.buf)
        @test tracked.line_slope ≈ b.line_slope
    end
    # Zero gas element and no radiation give a zero direct slope.
    @test MA.solve_cr_triplet_summary(T,1.,0.,0.,0.,0.,0.,zeros(6),6,edges;
                                      track_line_slope=true).line_slope == zeros(6)
end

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
    @testset "Combined and separate rows include the signed direct atomic response" begin
        slopes=zeros(L.ng,2)
        slopes[2,1]=-1/h
        slopes[4,1]=3/h
        for θ in (0.5,1.), combined in (true,false)
            trial=copy(st)
            # Trigger the correction on a separate gas row as well.
            rows[L.it] = 1.0
            rows[idx_E(L,2)] = rows[idx_E(L,4)] = 0.125
            TR._thermal_proposal!(trial,L,h,θ,rows,dm,cs,κ,[combined,false],mask,0.5,0.25;
                                  line_slope=slopes)
            @test trial.E[2,1] ≈ 1-0.125/(1+2θ)
            @test trial.E[4,1] == 1.0 # Nonpositive total slope
        end
        fill!(rows,0.)
    end
    @testset "One residual refresh within the joint correction budget" begin
        # The frozen slope is 2. A coupled slope of 3/2 leaves a quarter
        # of the residual per pass. At tolerance 0.2 the energy bound
        # lies between the first and second remaining residuals.
        function candidate(slope; dmax=0., switch=false)
            trial = copy(st)
            calls = Ref(0)
            function sample(s)
                r = zeros(n)
                r[idx_E(L,2)] = 0.25 + slope*(s.E[2,1]-1)
                Dict(:residual=>r,:dm=>dm,:cs=>cs,:kap_E=>κ,
                     :rad_therm=>[!(switch && calls[]>0),false])
            end
            initial = sample(st)
            result = TR._thermal_candidate!(trial,L,h,1.,initial,mask,0.2,dmax,false) do s
                calls[] += 1
                sample(s)
            end
            result,calls[],trial
        end
        result,count,trial = candidate(2.)
        @test count==1 && result[2]==0.125
        result,count,trial = candidate(1.5)
        @test count==2 && trial.E[2,1]==1-0.125-0.03125
        @test result[2] >= 1-trial.E[2,1]
        @test TR._held_gas_closed(result[1],L,h,0.2)
        @test candidate(1.5;dmax=0.06)[1:2]==(nothing,1)
        @test candidate(1.5;switch=true)[1:2]==(nothing,1)
        @test candidate(1.125)[1:2]==(nothing,2)
        @test all(==(1.),st.E)
    end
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

    @testset "Transient infrared energy and rollback" begin
        options = config_to_dict(cfg)
        options["radiation"]["transient_ir"] = true
        state = SimState(2,validate_config(config_from_dict(options)))
        state.r .= st.r
        state.E .= 1.
        state.ir_lo[1] = 2.0^-56
        fill!(rows,0.)
        i = idx_E(L,1)
        function propose(shift; room=0.25, include_ir=true)
            test = copy(state)
            rows[i] = -2shift
            delta = TR._thermal_proposal!(test,L,h,1.,rows,dm,cs,κ,[true,false],
                                          mask,0.5,room;include_ir)
            @test test.ir_history == state.ir_history
            delta,test
        end
        tiny = 2.0^-55
        delta,test = propose(-tiny)
        @test delta == tiny
        @test test.E == state.E
        @test test.ir_lo[1] == -state.ir_lo[1]
        @test state.ir_lo[1] == 2.0^-56
        delta,test = propose(-0.25)
        @test delta == 0.25
        @test test.E[1,1] == 0.75
        @test test.ir_lo == state.ir_lo
        for shift in (-2.,-Inf,Inf,NaN,nextfloat(0.25))
            @test isequal(propose(shift),(0.,state))
        end
        @test isequal(propose(tiny;room=0.),(0.,state))
        mask[i] = true
        @test isequal(propose(-tiny),(0.,state))
        mask[i] = false
        # The fallback still corrects an eligible non-IR row.
        rows[idx_E(L,2)] = 0.375
        delta,test = propose(-0.25;include_ir=false)
        @test delta == 0.1875
        @test test.E[2,1] == 1-delta
        @test test.E[1,:] == state.E[1,:] && test.ir_lo == state.ir_lo
    end
end
