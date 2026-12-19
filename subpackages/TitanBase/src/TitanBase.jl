"""
TitanBase — Layer 1 foundation package for Titan.jl v2:
physical constants, shared ForwardDiff Dual tags, configuration, composition,
simulation state, HDF5 checkpoint I/O, block-pentadiagonal linear solver,
mesh kinematics, spherical/1PN gravity, and Bézier VEF / time-ray multigroup radiation helpers.
"""
module TitanBase

using PrecompileTools

include("../../../src/Constants.jl")
include("../../../src/Config.jl")
include("../../../src/Composition.jl")
include("../../../src/State.jl")
include("../../../src/IO.jl")
include("../../../src/solver/BlockSolver.jl")
include("../../../src/hydro/MeshMotion.jl")
include("../../../src/hydro/Gravity.jl")
include("../../../src/radiation/BezierVEF.jl")
include("../../../src/radiation/TimeRays.jl")
include("../../../src/radiation/MultigroupRad.jl")

export Constants, Config, Composition, State, IO,
       BlockSolver, MeshMotion, Gravity, BezierVEF, TimeRays, MultigroupRad

@setup_workload begin
    cfg0 = Config.TitanConfig()
    edges6 = collect(Float64, Constants.DEFAULT_MG6_EDGES_EV)
    @compile_workload begin
        Config.validate_config(cfg0)
        st0 = State.SimState(3, cfg0)
        ps = BlockSolver.PentaSolver(4, 4)
        E5 = ntuple(_ -> zeros(Float64, 4, 4, 4), 5)
        for k in 1:4, i in 1:4
            E5[3][i, i, k] = 2.0
        end
        BlockSolver.factorize!(ps, E5)
        rhs = ones(Float64, 16)
        sol = zeros(Float64, 16)
        BlockSolver.solve!(sol, ps, rhs)

        for S in (Float64, Constants._NKJvDual, Constants._NKBandDual)
            b = Vector{S}(undef, 6)
            db = Vector{S}(undef, 6)
            MultigroupRad.planck_group_fracs!(b, convert(S, 300.0), 6, edges6)
            MultigroupRad.planck_dB_group_fracs!(db, convert(S, 300.0), 6, edges6)
            r_s  = S[convert(S, x) for x in (0.0, 1.0e14, 2.0e14, 3.0e14)]
            chi  = fill(convert(S, 1.0e-15), 3)
            src  = fill(convert(S, 1.0e-18), 3)
            fedd = fill(convert(S, 1.0 / 3.0), 3)
            hedd = fill(convert(S, 0.5), 4)
            BezierVEF.bezier_eddfac!(fedd, hedd, r_s, chi, src; inner_reflect = true, spherical = true)
        end
        foreach(empty!, BezierVEF._SLOT_BEZIER_WS)
    end
end

end # module TitanBase
