# Explorer frame recorder gates (v2-prod-rec): src/diagnostics/ExplorerFrame.jl
#   E1  short production-physics run: recording on vs off gives a bit-identical final state and checkpoint
#   E2  residual vector bit-identical with the diagnostic sink passed vs not passed (several (δ, θ, dt))
#   E3  sum_g L_g == L to round-off; sum_g E_g consistent with the grey T_rad; tau monotone inward; all multigroup fields present
#   E4  frames.f32 size == fields x n x 4 x frames; frames.json parses (independent mini parser) and offsets are right; the file
#       reproduces an independent evaluation of the recorded states; perf.csv has one row per step
#   E5  restart truncation: frames/perf rows with step > S dropped; no duplicates / out-of-order frames; stale tail removed
#   E6  isothermal LTE bath: f_g = 1/3 (the tolerance of test_vef_lte T1)
#   E7  star state with burning: sum of the per-process luminosities == L_nuc; convective fields finite
# Standalone: `julia --project=. test/test_explorer_frame.jl`.  TITAN_EXPL_ONLY=E1,E3,... selects gates.
using Test
using Titan
using Titan.Constants
using Titan.Config
using Titan.State
using Titan.IO
using Titan.NucNet
using Titan.FreeEnergyEOS
using Titan.MultigroupRad
using Titan.PrimordialNet
using Titan.Residuals
using Titan.NewtonKrylov
using Titan.Trbdf2
using Titan.ExplorerFrame

if !isdefined(@__MODULE__, :_state_abn02)      # helpers (state builders) of the production gates; run no gate
    withenv("TITAN_GATES_ONLY" => "NONE") do
        include(joinpath(@__DIR__, "test_production_gates.jl"))
    end
end

const _EX_ONLY = get(ENV, "TITAN_EXPL_ONLY", "")
_ex_on(name) = isempty(_EX_ONLY) || name in split(_EX_ONLY, ",")
const _EX_SCRATCH = get(ENV, "TITAN_EXPL_SCRATCH",
                        isdir("/zpool") ? "/zpool/nvme/data/tabel_scratch/titan_popiii/explorer/rec/test" :
                                          joinpath(tempdir(), "titan_v2prod_explorer_test"))
mkpath(_EX_SCRATCH)
_bits(a) = reinterpret(UInt64, vec(Float64.(a)))
const _EX_STEPS = parse(Int, get(ENV, "TITAN_EXPL_STEPS", "6"))
const _EX_NZ = parse(Int, get(ENV, "TITAN_EXPL_NZ", "6"))

# Minimal JSON reader (independent of the writer's own index parser): numbers, strings, null, arrays, objects.
function _json(s::AbstractString)
    i = Ref(1)
    ws() = (while i[] <= lastindex(s) && isspace(s[i[]]); i[] = nextind(s, i[]); end)
    function val()
        ws(); c = s[i[]]
        if c == '{'
            d = Dict{String,Any}(); i[] += 1; ws()
            s[i[]] == '}' && (i[] += 1; return d)
            while true
                ws(); k = str(); ws(); @assert s[i[]] == ':'; i[] += 1
                d[k] = val(); ws()
                s[i[]] == ',' ? (i[] += 1) : (@assert s[i[]] == '}'; i[] += 1; return d)
            end
        elseif c == '['
            a = Any[]; i[] += 1; ws()
            s[i[]] == ']' && (i[] += 1; return a)
            while true
                push!(a, val()); ws()
                s[i[]] == ',' ? (i[] += 1) : (@assert s[i[]] == ']'; i[] += 1; return a)
            end
        elseif c == '"'
            return str()
        elseif startswith(SubString(s, i[]), "null")
            i[] += 4; return nothing
        else
            j = i[]; while j <= lastindex(s) && s[j] in "+-.0123456789eE"; j += 1; end
            v = parse(Float64, s[i[]:j-1]); i[] = j; return v
        end
    end
    function str()
        @assert s[i[]] == '"'; i[] += 1; io = IOBuffer()
        while s[i[]] != '"'
            if s[i[]] == '\\'; i[] += 1; end
            print(io, s[i[]]); i[] = nextind(s, i[])
        end
        i[] += 1; return String(take!(io))
    end
    v = val(); ws(); @assert i[] > lastindex(s); return v
end

"""Run `nsteps` accepted steps; with `rec` the recorder hook of run_production.jl (`record_step!`), keeping copies of the recorded states."""
function _run(nsteps; rec = nothing, snap_every = 2, nz = _EX_NZ)
    st, cfg, bc = _state_abn02(nz = nz, nsteps = 0)
    L = EqLayout(cfg)
    nk = NKWorkspace(L.neqn, nz + 1; max_gmres = cfg.solver.gmres_max_iter)
    saved = Pair{Int,SimState}[]
    for _ in 1:nsteps
        rej0 = st.ctrl.n_reject_newton; rje0 = st.ctrl.n_reject_err
        tw = time()
        res = advance_step!(st, nk, cfg, bc, L)
        @assert res.ok
        if rec !== nothing
            record_step!(rec, st, cfg, res, time() - tw, st.ctrl.n_reject_newton - rej0, st.ctrl.n_reject_err - rje0;
                         bc, L, snap_every, log = s -> error(s))
            st.step % snap_every == 0 && push!(saved, st.step => copy(st))
        end
    end
    return st, cfg, bc, L, saved
end

@testset "Explorer frame recorder (v2-prod-rec)" begin
    # Frame descriptions use UTF-8 chemistry labels, units and Unicode symbols.
    @test _json("""["H₂","cm⁻³","κ",null]""") == Any["H₂","cm⁻³","κ",nothing]
    # states shared by E1, E2-E5
    local stA, cfgA, bcA, LA, rundir, rec, saved
    if any(_ex_on, ("E1", "E2", "E3", "E4", "E5"))
        rundir = mktempdir(_EX_SCRATCH)
        stA, cfgA, bcA, LA, _ = _run(_EX_STEPS)                       # recording OFF
        rec = recorder_open(joinpath(rundir, "export"); restart_step = 0)
        stB, cfgB, bcB, LB, saved = _run(_EX_STEPS; rec)              # recording ON
        @test length(saved) == _EX_STEPS ÷ 2
    end

    _ex_on("E1") && @testset "E1 recording on/off: bit-identical final state and checkpoint" begin
        for f in (:r, :m, :u, :F, :w, :rho, :T, :E, :x_chem, :Y_nuc)
            @test _bits(getfield(stA, f)) == _bits(getfield(stB, f))
        end
        @test reinterpret(UInt64, stA.time) == reinterpret(UInt64, stB.time)
        @test reinterpret(UInt64, stA.dt_next) == reinterpret(UInt64, stB.dt_next)
        @test isequal(stA, stB)
        pa = joinpath(rundir, "ckA.h5"); pb = joinpath(rundir, "ckB.h5")
        save_checkpoint(pa, stA, cfgA); save_checkpoint(pb, stB, cfgB)
        # HDF5 object headers can carry different wall-clock timestamps.
        # Require both serialized solutions to reproduce the original state,
        # including controller history and signed zeros.
        for file in (pa,pb)
            restored, params = load_checkpoint(file)
            @test isequal(restored, stA)
            @test params == cfgA
        end
        @test stA.step == _EX_STEPS
    end

    _ex_on("E2") && @testset "E2 residual bit-identical with sinks passed vs not" begin
        st, cfg, bc = stA, cfgA, bcA
        L = LA
        old = build_old_stage(st, cfg); sc = compute_scales(st, cfg)
        nb = st.nz + 1
        for (θ, dt, amp) in ((1.0, 1.0e5, 0.0), (1.0, 3.0e6, 1e-3), (0.5, 1.0e6, 1e-3))
            δ = amp .* [sin(0.37i + 0.2) for i in 1:(L.neqn * nb)]
            R0 = zeros(L.neqn * nb); R1 = zeros(L.neqn * nb)
            residual!(R0, δ, st, old, sc, cfg, bc, L, dt, θ)
            sink = Dict{Symbol,Any}()
            residual!(R1, δ, st, old, sc, cfg, bc, L, dt, θ; diag_out = sink)
            @test _bits(R0) == _bits(R1)
            @test haskey(sink, :chi_m) && haskey(sink, :f_edd) && haskey(sink, :kapR) && haskey(sink, :nHm) && haskey(sink, :eps_proc)
        end
    end

    _ex_on("E3") && @testset "E3 multigroup consistency" begin
        bc = bcA
        for (s, st) in saved
            fd = explorer_frame(st, cfgA; bc = bcA)
            F = Dict(f[1] => f[3] for f in fd.fields)
            ng = st.ngroups; n = st.nz
            @test length(fd.fields) == length(unique(f[1] for f in fd.fields))        # unique keys
            for g in 1:ng, key in ("logE_$g", "logTrad_$g", "L_$g", "f_$g", "logkap_$g", "logkapP_$g", "logtau_$g")
                @test haskey(F, key) && length(F[key]) == n
            end
            for g in 1:ng
                fc = abs.(st.F[g, 2:end]) ./ C_LIGHT
                adjacent = max.(st.E[g, 1:end-1], st.E[g, 2:end])
                @test isnan(last(F["logFratio_$g"]))
                for (values, raw) in ((F["logFc_$g"], fc),
                                      (F["logFratio_$g"][1:end-1], fc[1:end-1] ./ adjacent))
                    @test isequal(isfinite.(values), isfinite.(raw) .& (raw .> 0))
                    good = isfinite.(values)
                    @test 10. .^ values[good] ≈ raw[good]
                end
            end
            Lsum = sum(F["L_$g"] for g in 1:ng)
            @test maximum(abs.(Lsum .- F["L"])) <= 1e-12 * maximum(abs.(F["L"]))
            Eg = sum(10.0 .^ F["logE_$g"] for g in 1:ng)
            Etot = (10.0 .^ F["logTrad"]) .^ 4 .* A_RAD
            @test maximum(abs.(Eg .- Etot) ./ Etot) <= 1e-12
            @test maximum(abs.(Eg .- vec(sum(st.E; dims = 1))) ./ Eg) <= 1e-12
            for key in ["logtau"; ["logtau_$g" for g in 1:ng]]
                τ = F[key]
                @test all(isfinite, τ)
                @test all(diff(τ) .<= 0)                    # optical depth increases inward (index 1 = centre)
            end
            for g in 1:ng
                @test all(x -> 0.0 <= x <= 1.0, F["f_$g"])
            end
            @test all(isfinite, fd.scalars[1:2]) && fd.scalars[1] == s
            @test fd.scalars[findfirst(==("nz"), fd.scal_names)] == n
        end
    end

    _ex_on("E4") && @testset "E4 file format" begin
        ex = joinpath(rundir, "export")
        meta = _json(read(joinpath(ex, "frames.json"), String))
        nf = length(meta["fields"]); ns = length(meta["scalars"]); fr = meta["frames"]
        n = _EX_NZ
        @test length(fr) == _EX_STEPS ÷ 2
        @test filesize(joinpath(ex, "frames.f32")) == nf * n * 4 * length(fr)
        @test [Int(f["off"]) for f in fr] == [nf * n * 4 * (i - 1) for i in 1:length(fr)]
        @test all(f -> Int(f["n"]) == n && length(f["s"]) == ns, fr)
        @test all(f -> length(f) == 2 && f[1] isa String && f[2] isa String, meta["fields"])
        @test meta["scalars"][1] == "step" && [Int(f["s"][1]) for f in fr] == [s for (s, _) in saved]
        raw = reinterpret(Float32, read(joinpath(ex, "frames.f32")))
        for (i, (s, st)) in enumerate(saved)
            fd = explorer_frame(st, cfgA; bc = bcA)
            @test [[k,d] for (k,d,_) in fd.fields] == meta["fields"]
            blk = reshape(raw[(i - 1) * nf * n + 1:i * nf * n], n, nf)
            for (j, f) in enumerate(fd.fields)
                ref = (x -> (y = Float32(x); isfinite(y) ? y : Float32(NaN))).(f[3])
                @test reinterpret(UInt32, blk[:, j]) == reinterpret(UInt32, ref)
            end
            sv = fr[i]["s"]
            @test sv[findfirst(==("time_s"),meta["scalars"])] == st.time
            @test sv[findfirst(==("time_lo_s"),meta["scalars"])] == st.time_lo
            F = Dict(k=>v for (k,_,v) in fd.fields)
            for k in 1:n-1
                parts = [F["mom_$term"][k] for term in (:pressure,:gravity,:radiation,:advection,:viscosity)]
                # Five rounded terms plus the conversion from force to acceleration.
                @test abs(sum(parts)-F["mom_net"][k]) <= 10eps(sum(abs,parts))
            end
            @test all(k -> (sv[k] === nothing && !isfinite(fd.scalars[k])) || (sv[k] !== nothing && sv[k] == fd.scalars[k]), 1:ns)
        end
        lines = readlines(joinpath(ex, "track.csv"))
        @test length(lines) == 1 + length(fr) && split(lines[1], ",") == meta["scalars"]
        perf = readlines(joinpath(ex, "perf.csv"))
        @test length(perf) == 1 + _EX_STEPS && [parse(Int, split(l, ",")[1]) for l in perf[2:end]] == collect(1:_EX_STEPS)
        @test all(l -> length(split(l, ",")) == length(split(perf[1], ",")), perf)
    end

    _ex_on("E5") && @testset "E5 restart truncation" begin
        ex = joinpath(rundir, "export")
        nf = length(rec.keys); n = _EX_NZ; fb = nf * n * 4
        S = _EX_STEPS - 2                                            # restart from the checkpoint of step S
        # stale tail from a crash between the f32 append and the index write
        open(joinpath(ex, "frames.f32"), "a") do io; write(io, zeros(UInt8, 123)); end
        rec2 = recorder_open(ex; restart_step = S)
        steps = [Int(f.s[1]) for f in rec2.frames]
        @test steps == [s for (s, _) in saved if s <= S]
        @test filesize(joinpath(ex, "frames.f32")) == fb * length(steps)
        perf = readlines(joinpath(ex, "perf.csv"))
        @test [parse(Int, split(l, ",")[1]) for l in perf[2:end]] == collect(1:S)
        # re-recording from the restart point: no duplicates, increasing steps, contiguous offsets
        sS = findfirst(p -> p.first > S, saved)
        for (s, st) in saved[sS:end]
            record_frame!(rec2, st, cfgA; bc = bcA)
        end
        meta = _json(read(joinpath(ex, "frames.json"), String))
        st2 = [Int(f["s"][1]) for f in meta["frames"]]
        @test st2 == [s for (s, _) in saved] && issorted(st2) && allunique(st2)
        @test [Int(f["off"]) for f in meta["frames"]] == [fb * (i - 1) for i in 1:length(st2)]
        @test filesize(joinpath(ex, "frames.f32")) == fb * length(st2)
        prior = read(joinpath(ex, "frames.f32"))
        @test_throws ErrorException record_frame!(rec2,stA,cfgA;bc=bcA)
        fd = explorer_frame(stA,cfgA;bc=bcA)
        fd.scal_names[end] = "different_quantity"
        @test_throws ErrorException record_frame!(rec2,stA,cfgA;bc=bcA,frame=fd)
        @test read(joinpath(ex, "frames.f32")) == prior
        @test_throws Base.IOError export_checkpoint_dir([],ex,identity)
        # reopening with restart_step = 0 (fresh start) drops everything
        rec3 = recorder_open(ex; restart_step = 0)
        @test isempty(rec3.frames) && filesize(joinpath(ex, "frames.f32")) == 0
        @test length(readlines(joinpath(ex, "perf.csv"))) == 1
        orphan = mktempdir(rundir)
        write(joinpath(orphan,"frames.f32"),prior)
        @test_throws ErrorException recorder_open(orphan)
        @test read(joinpath(orphan,"frames.f32")) == prior
    end

    _ex_on("E6") && @testset "E6 isothermal LTE bath: f_g = 1/3" begin
        ρ = 1e-6; T = 1.5e3; nz = 8                                  # test_vef_lte T1 state, tolerance 2e-9
        mesh = MeshConfig(geometry = :spherical, mode = :lagrangian, regular_centre = false)
        cfg = _prod_cfg(; mesh)
        ng = cfg.radiation.ngroups
        comp = FreeEnergyEOS._comp_from_xyz(ρ, 0.75, 0.25, 0.0)
        eq = FreeEnergyEOS.equilibrate_comp(ρ, T, comp)
        @test eq.ok
        x = [eq.nHp / comp.nH_tot, 2eq.nH2 / comp.nH_tot, eq.nHep / comp.nHe_tot, eq.nHepp / comp.nHe_tot]
        b_g = zeros(ng); planck_group_fracs!(b_g, T, ng, cfg.radiation.edges_ev)
        function bath(R)
            st = SimState(nz, cfg; nnuc = NucNet.NS)
            st.r .= collect(range(0.1R, R; length = nz + 1))
            st.rho .= ρ; st.T .= T
            for k in 1:nz
                st.x_chem[I_HP, k] = x[1]; st.x_chem[I_H2, k] = x[2]; st.x_chem[I_HEP, k] = x[3]; st.x_chem[I_HEPP, k] = x[4]
                st.x_chem[I_DP, k] = x[1]; st.x_chem[I_HD, k] = 1e-14
                for g in 1:ng; st.E[g, k] = A_RAD * T^4 * b_g[g]; end
                st.m[k + 1] = st.m[k] + ρ * (4π / 3) * (st.r[k + 1]^3 - st.r[k]^3)
            end
            bc = BoundarySpec(inner_kind = :wall, outer_kind = :wall, rad_inner = :reflect, rad_outer = :cmb, T_rad_outer = T)
            return st, bc
        end
        st, bc = bath(1e12)
        F0 = Dict(f[1] => f[3] for f in explorer_frame(st, cfg; bc).fields)
        χmax = maximum(10.0^maximum(F0["logkap_$g"]) for g in 1:ng if b_g[g] > 1e-12)
        st, bc = bath(30.0 / (ρ * χmax))
        F = Dict(f[1] => f[3] for f in explorer_frame(st, cfg; bc).fields)
        worst = 0.0
        for g in 1:ng
            b_g[g] < 1e-12 && continue
            worst = max(worst, maximum(abs.(F["f_$g"] .- 1 / 3)))
        end
        @info "E6: worst |f_g - 1/3| over groups with b_g > 1e-12 = $worst"
        @test worst <= 2e-9
    end

    _ex_on("E7") && @testset "E7 star state: burning luminosities and convective fields" begin
        st, cfg, bc = _state_star(nz = 24)
        sink = Dict{Symbol,Any}()
        fd = explorer_frame(st, cfg; bc,sink)
        S = Dict(zip(fd.scal_names, fd.scalars)); F = Dict(f[1] => f[3] for f in fd.fields)
        @test F["baryon_error"] == [Titan.ExplorerFrame._baryon_error(st.Y_nuc,k) for k in 1:st.nz]
        @test S["L_nuc"] > 0
        parts = S["L_pp"] + S["L_D"] + S["L_He3"] + S["L_CNO"] + S["L_3a"] + S["L_heavy"]
        @test abs(parts - S["L_nuc"]) <= 1e-12 * abs(S["L_nuc"])
        for k in ("cv_w", "cv_PtP", "cv_Dmix", "cv_lmix", "cv_sup", "cv_Fconv_Ftot", "cv_mach", "logxHm", "logkap", "logkapP", "Gamma")
            @test haskey(F, k) && any(isfinite, F[k])
        end
        power = (4π .* st.r.^2) .* sink[:F_conv]
        dm = build_old_stage(st,cfg).dm
        @test F["cv_heat"] ≈ (power[1:end-1] .- power[2:end]) ./ dm
        @test any(>(0),F["cv_heat"]) && any(<(0),F["cv_heat"])
        @test F["cv_Q"] == sink[:Q_gas]
        @test occursin("positive into gas",only(d for (k,d,_) in fd.fields if k=="cv_Q"))
        @test maximum(F["cv_w"]) > 0 && maximum(F["L_conv"]) > 0
        for key in ("theta","drive","loss","deficit","buoyancy","speed","flux","renewal","radiative")
            @test isnan(F["parcel_"*key][end])
        end
        @test F["parcel_flux"][1:end-1] == sink[:F_conv][2:end-1]
        @test F["parcel_speed"][1:end-1] == st.w[2:end-1]
        for k in 1:st.nz-1
            j = k+1
            ell = sink[:ell_if][j]
            w = st.w[j]
            a,U = sink[:a_if][j],sink[:U_if][j]
            pair(v) = (v[k]+v[j])/2
            theta = F["parcel_theta"][k]
            @test F["parcel_deficit"][k] == pair(sink[:delta])*theta
            @test F["parcel_renewal"][k]*ell ≈ 2w
            @test F["parcel_radiative"][k]*ell ≈ 4U*a
            @test F["parcel_buoyancy"][k] ≈ a^2*(sink[:sup_if][j]-2U*w/a)/ell
            @test F["parcel_flux"][k] ≈ pair(st.rho)*w*pair(sink[:cp])*pair(st.T)*theta
        end
        @test maximum(abs.(sum(F["L_$g"] for g in 1:cfg.radiation.ngroups) .- F["L"])) <= 1e-12 * maximum(abs.(F["L"]))
    end

    _ex_on("E8") && @testset "E8 cost of a frame relative to a residual evaluation (info)" begin
        st, cfg, bc = _state_abn02(nz = 100, nsteps = 0)
        L = EqLayout(cfg); old = build_old_stage(st, cfg); sc = compute_scales(st, cfg)
        δ = zeros(L.neqn * (st.nz + 1)); R = similar(δ)
        residual!(R, δ, st, old, sc, cfg, bc, L, 1e6, 1.0); explorer_frame(st, cfg; bc)          # compile
        tr = minimum(@elapsed(residual!(R, δ, st, old, sc, cfg, bc, L, 1e6, 1.0)) for _ in 1:3)
        tf = minimum(@elapsed(explorer_frame(st, cfg; bc)) for _ in 1:3)
        @info "E8: nz=100 residual! = $(round(tr; digits = 3)) s, explorer_frame = $(round(tf; digits = 3)) s, ratio = $(round(tf / tr; digits = 2))"
        @test tf > 0
    end
end

module H2SourceTests
include("test_h2_sources.jl")
end
