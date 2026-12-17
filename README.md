# Titan.jl v2

A clean, pure-Julia 1D implicit spherical/planar multigroup radiation-hydrodynamics (RHD) solver for Population III star formation, primordial protostellar evolution, supermassive star collapse, and pair-instability supernovae.

> **Historical v1 archive:** The legacy Fortran-77 port and early prototype branches (`origin/popiii-proto`, commit `2bbb72e`) are preserved verbatim at git tag `v1-archive`, with historical notebooks, reports, and data moved under `archive/`.

---

## Running and developing v2

Start with the [run guide](docs/RUNS.md) and [development map](AGENTS.md).
The [ABN02 verification index](docs/verification/README.md)
links the continuous runs, solver revisions and reproducible comparisons.
See the [ABN02 convection investigation](docs/verification/cloud-convection.md)
for the current limits of the low-density collapse experiments.
Use `bin/titan test smoke` for quick checks and `bin/titan run eulerian --out runs/cloud --steps 1`
for a managed run. Keep the Mach-based core, accretion surface and photosphere distinct.

## Core Architecture

Titan.jl v2 is built from first principles around strict mathematical invariants:

- **Julia solver with explicit physical state and typed settings**
  - Every physical and numerical option lives in typed, validated structs (`TitanConfig`) serialized cleanly to/from TOML (`configs/popiii_default.toml`).
  - The solver passes primary state and Newton workspaces explicitly. Transient caches use worker slots and task-local scratch.
- **Unified Helmholtz Thermodynamics (`FreeEnergyEOS.jl` + `LteCache.jl`)**
  - Single Helmholtz free-energy model (Saumon–Chabrier–Van Horn / Potekhin unbounding, Chabrier–Potekhin Coulomb OCP, relativistic Fermi–Dirac electrons + $e^\pm$ pairs, arbitrary primordial $(X, Y, Z)$ and 19-isotope `NucNet` cores) driving **both** LTE and non-LTE kinetics.
  - Non-nested parametric stack-allocated dual numbers (`SDual{N,T}`) evaluate exact chemical-potential derivatives (`delta_mu_ex_7`) inside `ForwardDiff` residuals with strictly 1-level AD nesting.
  - Continuous non-LTE $\to$ LTE limit with **zero EOS jump** in $(p, e, \Gamma_1, \kappa_{E,g}, \kappa_{P,g}, \chi_{R,g})$.
- **Implicit Multigroup RHD (`Residuals.jl`, `MultigroupRad.jl`, `BezierVEF.jl`, `Trbdf2.jl`, `NewtonKrylov.jl`)**
  - Runtime `N`-group radiation (`N = 1` grey or `N = 6` Pop III default: `IR | optical | LW | H I | He I | He II`) executing one unified code path directly from the initial condition (no grey $\to$ multigroup shell handoff).
  - Strictly positive primary unknowns $(\rho, T, E_g)$ via exponential and global $C^2$ rational `posmap` coordinates, element-conserving softmax coupled species (`H⁺, H₂, He⁺, He²⁺` + optional `D⁺, HD`), and exact $C^\infty$ M-matrix upwind flux tying across extreme Wien-tail gradients.
  - Single generic `Float64`/`Dual` Bézier variable Eddington factor solver (`BezierVEF.jl`).
  - Compatible internal-energy gas row (`ECOMPAT`) + lab-frame radiation energy rows + exact static `ExternalHalo` dark-matter potential closing the discrete energy ledger (`EnergyLedger.jl` / `ETOTMON`) to machine precision.
  - Ruiz-equilibrated pentadiagonal block preconditioner (`BlockSolver.jl`) + matrix-free ForwardDiff `J·v` GMRES (`NewtonKrylov.jl`) + TR-BDF2 / Backward-Euler time stepping (`Trbdf2.jl`) + bit-identical HDF5 checkpoints (`IO.jl`).
- **Primordial Non-LTE Microphysics & Direct Multigroup Opacities**
  - `PrimordialNet.jl`: Coupled implicit `H⁺, H₂, He⁺, He²⁺` (+ optional `D⁺, HD`) with exact `FreeEnergyEOS` detailed balance, algebraic IFT trace intermediates (`H⁻, H₂⁺, Li⁺`), and branch-free shifted-weight photoionization rates.
  - `MultigroupOpacity.jl`: Direct smooth `N`-group continuum opacities (`χ_R, κ_P, κ_E, emiss`) from kinetic populations + Potekhin unbounding + exact analytical `K_*_noexp` Milne recombination emissivity (zero `NLOIT`, zero `mg_linetab!`), blending smoothly into `HighTOpacity.jl` above $T \approx 2\times 10^5\ \mathrm{K}$.
  - `ModelAtom.jl`: Compact H I ($n=1..5$), He I, He II ($n=1..5$) with exact detailed balance.
  - ABN02 defaults to analytic H₂ cooling. The [managed runs](docs/RUNS.md) also support coupled H₂ line transfer with external tables. See [physics limits](docs/MISSING_PHYSICS.md).
  - `LyaPressure.jl`: Opt-in $C^\infty$ AD-safe Ly$\alpha$ trapping and radiation-pressure force multiplier.
- **Convection, Nuclear Burning, Neutrinos & GR Gravity**
  - `TDC.jl` + `LinearResponse.jl` + `Mixing.jl`: Time-dependent convection with $C^\infty$ regularized Fischer–Burmeister complementarity, Henyey radiative losses, exact telescoping gas–turbulence energy exchange, and conservative diffusive mixing.
  - `NucNet.jl` + `Neutrinos.jl`: 19-isotope H/He/C/O/Si/$^{56}\mathrm{Ni}$ nuclear network with photodisintegration & Chugunov screening, plus Itoh+96 thermal neutrino cooling.
  - `Gravity.jl`: Newtonian, clamp-free TOV/1PN general-relativistic gravity, and $C^1$ static `ExternalHalo` dark-matter halos.

---

## Repository Layout

```text
configs/
  popiii_default.toml     Default 6-group Pop III RHD configuration
data/
  abn02_red_fig2.csv      Digitized Abel, Bryan & Norman (2002) Fig. 2 halo + z=19 DM profile
  kaptable_stellar.bin.gz Z=0 OPAL stellar opacity table
src/
  Titan.jl                Top-level module & PrecompileTools workload
  Constants.jl            CODATA/IAU CGS physical constants & MG6 edges
  Config.jl               Typed configuration structs & TOML I/O
  State.jl                Explicit SimState & step-controller state
  IO.jl                   Bit-identical HDF5 checkpointing
  eos/                    FermiDirac.jl, FreeEnergyEOS.jl, LteCache.jl
  hydro/                  MeshMotion.jl, Gravity.jl, Residuals.jl, EnergyLedger.jl
  radiation/              BezierVEF.jl, MultigroupRad.jl
  opacity/                AtomicData.jl, HighTOpacity.jl, MultigroupOpacity.jl, LyaPressure.jl
  kinetics/               ModelAtom.jl, H2Levels.jl, H2Lines.jl, PrimordialNet.jl, NucNet.jl, Neutrinos.jl
  convection/             TDC.jl, LinearResponse.jl, Mixing.jl
  solver/                 BlockSolver.jl, NewtonKrylov.jl, Trbdf2.jl, Driver.jl
benchmarks/
  abn02_popiii.jl         End-to-end ABN02 6-group primordial collapse & mesh convergence study
test/
  runtests.jl             Phase 0 gates + Phases 1–4 verification suites
  test_phase1.jl          Implicit RHD core (SOD, SUBC, SUPC, Noh, Ensman94 N=1 & N=6)
  test_phase2.jl          Unified EOS, TDC, NucNet, Neutrinos (OP03, s5_zams15, Woods17 SMS, PISN)
  test_phase3.jl          Primordial non-LTE kinetics, 6-group opacities (Omukai98/01, Whalen04)
  test_phase4.jl          ABN02 6-group collapse, ExternalHalo, mesh convergence & hygiene gates
archive/                  Preserved v1 reference scripts, notebooks, reports, and data
```

---

## Quickstart

### Run the Complete Verification Suite (All 4 Hard CI Gates)

```bash
julia -t 2 --project=. -e 'using Pkg; Pkg.test()'
```

Verification targets include the following checks. See each suite for the applicable states and tolerances.
1. **Exact AD Jacobian (`nkcheck < 1e-6`)** across every equation and zone (including 24-unknown/zone coupled states).
2. **Closed Discrete Energy Ledger (`ETOTMON`)** across gas, kinetic, radiation, turbulent, nuclear, neutrino, and self + DM gravitational work.
3. **Bit-Identical HDF5 Restart** with zero workspace serialization.
4. **Continuous Non-LTE $\to$ LTE Limit** matching `FreeEnergyEOS` thermodynamics and Kirchhoff emission to machine/tolerance precision.

### Run the End-to-End ABN02 Pop III 6-Group Benchmark

```bash
# Default mesh-convergence comparison (nz = 24 vs 48 to t = 1.5e12 s ≈ 47.5 kyr)
julia -t 2 --project=. benchmarks/abn02_popiii.jl

# Custom zone counts and stop time [s]
julia -t 4 --project=. benchmarks/abn02_popiii.jl 32 64 1.5e12
```

### Programmatic Usage

```julia
using Titan

cfg = load_config("configs/popiii_default.toml")
st  = SimState(64, cfg)
# ... initialize st.r, st.m, st.rho, st.T, st.E, st.x_chem ...
bc  = BoundarySpec(inner_kind = :wall, outer_kind = :constant_p,
                   rad_inner = :reflect, rad_outer = :cmb)
L   = EqLayout(cfg)
nk  = NKWorkspace(L.neqn, st.nz + 1)

res = advance_step!(st, nk, cfg, bc, L)
save_checkpoint("checkpoint.h5", st, cfg)
```
