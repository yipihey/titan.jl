"""
TitanSolver — Layer 3 implicit radiation-hydrodynamics solver package for Titan.jl v2:
coupled ALE/Eulerian/Lagrangian residual assembly, matrix-free Newton-Krylov + 5-color
block-pentadiagonal preconditioner, TR-BDF2 adaptive step integrator, global energy ledger,
and driver loop.
"""
module TitanSolver

using PrecompileTools
import TitanBase: Constants, Config, Composition, State, IO,
                  MeshMotion, Gravity, BezierVEF, TimeRays, MultigroupRad
import TitanMicrophysics: DualIFT, FermiDirac, FreeEnergyEOS, LteCache,
                          NucNet, Neutrinos, HighTOpacity, AtomicData, LyaPressure,
                          ModelAtom, H2Levels, H2Lines, PrimordialNet, CollisionInduced,
                          MultigroupOpacity, TDC, LinearResponse, Mixing
import TitanHydro: Residuals

include("../../../src/solver/BlockSolver.jl")
include("../../../src/solver/NewtonKrylov.jl")
include("../../../src/solver/Trbdf2.jl")
include("../../../src/hydro/EnergyLedger.jl")
include("../../../src/solver/Driver.jl")

export BlockSolver, NewtonKrylov, Trbdf2, EnergyLedger, Driver

@setup_workload begin
    @compile_workload begin
        ps = BlockSolver.PentaSolver(4, 4)
        E5 = ntuple(_ -> zeros(Float64, 4, 4, 4), 5)
        for k in 1:4, i in 1:4
            E5[3][i, i, k] = 2.0
        end
        BlockSolver.factorize!(ps, E5)
        rhs = ones(Float64, 16)
        sol = zeros(Float64, 16)
        BlockSolver.solve!(sol, ps, rhs)
    end
end

end # module TitanSolver
