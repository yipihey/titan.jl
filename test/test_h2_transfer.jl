module H2TransferChecks
using Test, ForwardDiff, Titan
using Titan.Constants, Titan.MultigroupRad, Titan.H2Levels, Titan.H2Lines

include("line_excess.jl")
include("test_cia.jl")

@testset "H₂ line continua follow the radiation bands" begin
    spectrum = Titan.Trbdf2._line_continuum
    edges = [0.7551]
    transitions = [(;ν=e*EV_ERG/H_PLANCK) for e in (0.75,0.7552)]
    x = (;T=[5.,5.],ρ=[2.,3.],κ=[1. 4.; -3. 0.],emiss=[1. 1.; 7. 7.],edges)
    c = spectrum(x,transitions)
    @test c.χ == [2. 12.; -6. 0.]
    # At 5 K both the unscaled Planck intensity and the second group's
    # fraction round to zero. Integrate the Wien tail at high precision.
    # Omitted harmonics are smaller by exp(-1752), below BigFloat precision.
    ν = BigFloat(transitions[2].ν)
    kT = BigFloat(K_BOLTZ)*5
    z = BigFloat(first(edges))*EV_ERG/kT
    b = 15/big(π)^4*exp(-z)*(z^3 + 3z^2 + 6z + 6)
    B = 2H_PLANCK*ν^3/C_LIGHT^2/expm1(H_PLANCK*ν/kT)
    @test Float64(b) == Float64(B) == 0
    # Rounding the two frequencies before subtraction costs O(z*eps()).
    for k in 1:2
        expected = x.ρ[k]*x.emiss[2,k]*B/(4SIGMA_SB*5^4*b)
        @test c.jν[2,k] ≈ Float64(expected) rtol=4Float64(z)*eps()
        @test c.jν[2,k] > 0
    end
    # In LTE, every transition must recover κρ Bν independently of the
    # partition. Include a grey configuration with unused default edges.
    for ng in (1,2), T in (300.,3000.,1e6)
        weights = planck_group_fracs!(zeros(ng),T,ng,edges)
        κ = reshape(collect(1.:ng),ng,1)
        emiss = κ .* weights .* (4SIGMA_SB*T^4)
        c = spectrum((;T=[T],ρ=[2.],κ,emiss,edges),transitions)
        for (i,tr) in enumerate(transitions)
            @test c.χ[i,1] == 2min(i,ng)
            @test c.jν[i,1] ≈ c.χ[i,1]*H2Lines._planck_Bnu(tr.ν,T) rtol=128eps()
        end
    end
end

@testset "Implicit stage power and thermal scales" begin
    solver = Titan.Trbdf2
    @test_throws ArgumentError Titan.Config.validate_config(TitanConfig(solver=SolverConfig(h2_iteration=:secant)))
    @test_throws ArgumentError Titan.Config.validate_config(TitanConfig(solver=SolverConfig(h2_local_start=true)))
    # Deliberately equal integrated energies with opposite local errors.
    sink = Dict(:h2_volume=>[1.,2.],:h2_loss=>[3.,-1.],:dm=>[1.,4.],:cs=>[2.,3.],:rad_pressure_erg_s=>-7.)
    ws = (;luminosity=[0.,2.,1.])
    counts = (;newton=4,gmres=27,predictions=0,first_refresh=nothing)
    b, defect = solver._line_balance(sink,ws,2.,1;counts...)
    @test defect == [-0.5,1/18]
    @test b.held == b.escaped == 1.0
    @test b.rad_pressure_erg_s == -7.0
    @test b.relative ≈ 2/3
    @test b.thermal == 0.5
    @test b.thermal_zone == 1 && b.first_thermal == b.thermal
    # A held gas retry can precede the first radiation refresh.
    retried,_ = solver._line_balance(sink,ws,2.,2;counts...)
    @test retried.solves == 2 && retried.first_thermal == retried.thermal == b.thermal
    updated,_ = solver._line_balance(sink,ws,1.,3;newton=7,gmres=91,predictions=1,
                                     first_refresh=retried)
    @test updated.first_thermal == 0.5 && updated.thermal == 0.25
    @test (updated.newton,updated.gmres,updated.predictions) == (7,91,1)
    moved,_ = solver._line_balance(sink,(;luminosity=[0.,3.,2.]),1.,4;
                                    counts...,first_refresh=retried)
    @test moved.first_relative == retried.relative == 2/3
    @test moved.first_thermal_zone == 1 && moved.thermal_zone == 2
    @test moved.thermal == 1/36 && moved.relative == 1/4
    dark = (;luminosity=zeros(3))
    @test isinf(first(solver._line_balance(sink,dark,2.,1;counts...)).relative)
    fill!(sink[:h2_loss],0)
    @test first(solver._line_balance(sink,dark,2.,1;counts...)).relative == 0.0
    @test solver._line_secant_weight([1.,-2.], [2.,-4.]) == 1.
    @test solver._line_secant_weight([1.,-2.], [-2.,4.]) == -1/3
    @test solver._line_secant_weight(defect,defect) == 0.
    @test solver._line_secant_weight([Inf],[0.]) == 0.
end

@testset "Constant-source transport from vacuum to diffusion" begin
    segment = H2Lines._segment
    @test segment(7.0, 1.0, 0.0, 2.0, 0.0, 3.0) == (7.0,7.0,0.0)
    for τ in (1e-22, 1e-16, 1e-8, prevfloat(1/64), 1/64, 0.5, 1.0, 40.0, 1e18)
        # BigFloat resolves the cancellation in the analytic mean. At the
        # series boundary subtraction costs up to 7 bits in Float64.
        t = BigFloat(τ)
        q = -expm1(-t)
        mean = Float64(1 - q/t)
        out,avg,diag = segment(0.0, τ, 0.25, 1.0, 0.75, 1.0)
        @test out ≈ Float64(q) rtol=4eps()
        @test avg ≈ mean rtol=128eps()
        @test diag ≈ 0.25mean rtol=128eps()
        _,transmitted,_ = segment(1.0, τ, 1.0, 0.0, 0.0, 0.0)
        @test transmitted ≈ Float64(q/t) rtol=4eps()
    end
end


@testset "Annular chords integrate shell volumes" begin
    for r in ([0.,1.,1.001,3.,1e6], [1.,2.,12.,100.]), n in (1,3,8)
        rays = H2Lines._rays(r,nothing,n)
        for k in 1:length(r)-1
            V = Titan.MeshMotion.zone_volume(r[k],r[k+1],true)
            @test 2sum(ray.area*ray.path[k] for ray in rays) ≈ V rtol=32eps()
        end
    end
end

# Uniform sphere of unit radius, constant source and thermal speed one.
# Integrate the analytical brightness over the projected disk, then do
# an independent frequency integral at 1/100 of a Doppler width.
function disk(t)
    # 2∫₀¹ μ (1-exp(-t μ)) dμ. Use its convergent series near t=0.
    t < 0.1 && return 2sum((-1)^(i+1)*t^i/(factorial(i)*(i+2)) for i in 1:12)
    1-2*(1-(1+t)*exp(-t))/t^2
end

function sphere(m,n,α,η,c,B,bg)
    ws = H2ALIWorkspace(1,m)
    rays = H2Lines._rays([0.,1.],nothing,n)
    grid = H2Lines._grid([M_H/K_BOLTZ],nothing,8)
    coeff = H2Lines._coefficients(m,[1.],0.)
    coeff.B .= B
    coeff.bg .= bg
    coeff.α[1,1] = α
    coeff.η[1,1] = η
    nb,nt = length(grid.v),length(m.transitions)
    scratch = (;I=zeros(nb,nt),D=zeros(nb,nt),Ic=zeros(nt),profile=zeros(nb))
    H2Lines._formal!(ws,coeff,m,rays,grid,[c],[4π/3],scratch,true)
    # Only the first transition has nonzero emissivity or opacity.
    ws.luminosity[end]/(4π^2*m.transitions[1].ν/C_LIGHT)
end

@testset "H2Levels & H2Lines Tangent-Ray ALI with Continuum" begin
    m = DEFAULT_H2_MODEL
    @test maximum(lv.v for lv in m.levels) == 4
    @test count(lv -> lv.v >= 3, m.levels) > 20
    @test isempty(m.transitions)  # ExoMol RACPPK table not bundled (docs/MISSING_PHYSICS.md)

    # Calling h2_populations! without external tables throws an explicit error
    ws0 = H2Workspace(m)
    @test_throws ErrorException h2_populations!(zeros(length(m.levels)), ws0,
                                                2000.0, 1e4, 1e2, 1e3, 0.0, 0.0)

    # Build a small 4-level (para J=0,2; ortho J=1,3) tabulated model to verify GTH + ALI machinery
    sub_levs = [m.levels[m.idx_of[1, J + 1]] for J in 0:3]
    sub_levs = [H2Level(i, lv.v, lv.J, lv.E_cm, lv.E_erg, lv.g, lv.ortho)
                for (i, lv) in enumerate(sub_levs)]
    function _mk_tr(u, l, Aul)
        ΔE = sub_levs[u].E_erg - sub_levs[l].E_erg
        ν  = ΔE / H_PLANCK
        Bul = Aul * C_LIGHT^2 / (2.0 * H_PLANCK * ν^3)
        Blu = Bul * (sub_levs[u].g / sub_levs[l].g)
        return H2Transition(u, l, Aul, ν, ΔE, Bul, Blu)
    end
    # S(0): J=2->0 (para) and S(1): J=3->1 (ortho), Wolniewicz+98 A-values
    trs = [_mk_tr(3, 1, 2.94e-11), _mk_tr(4, 2, 4.76e-10)]
    idx_of = zeros(Int, 1, 4)
    for i in 1:4; idx_of[1, i] = i; end
    m_sub = H2Model(sub_levs, trs, idx_of, [2, 4], [1, 3])
    @testset "Whole-ray Doppler support" begin
        # The hottest inner shell is invisible to the outer rays. Resolve
        # exact endpoints and the bins a single Float64 spacing inside.
        v = sort!(unique!(vcat(collect(-32.0:32.0),prevfloat(6.),nextfloat(-6.))))
        widths = [4.,1.,0.5]
        for points in (v,filter(>=(0),v))
            grid = (;v=points,widths,weights=ones(length(points)))
            for shift in ([0.,0.,0.],[0.,9.,-3.],[0.,-9.,3.]), first in 1:3
                ray = (;first,shift)
                spans = fill(1:0,3)
                active = H2Lines._ray_bins(ray,grid,spans)
                @test active == H2Lines._ray_bins(ray,grid)
                for k in first:3
                    @test spans[k] == H2Lines._ray_bins((;first=k,shift),grid)
                end
                selected = findall(b->any(abs((b-leg*shift[k])/widths[k])<6
                                          for k in first:3 for leg in (-1,1)),points)
                @test all(in(active),selected)
                # Production uses a one-sided grid only at rest. With
                # motion a one-sided test can start inside the gap
                # between the two legs and retain unused bins there.
                if points === v || all(iszero,shift)
                    @test active == minimum(selected):maximum(selected)
                end
            end
        end
        # Deliberately separated profiles with a gap. Compare both passes
        # to transport on the entire grid including all continuum wings.
        grid = (;v,widths,weights=ones(length(v)))
        rays = H2Lines._rays([0.,1.,2.,3.],[0.,24.,-7.,2.],2)
        volume = (4π/3).*diff([0.,1.,8.,27.])
        coeff = H2Lines._coefficients(m_sub,ones(3),0.;spectral=true)
        coeff.bg .= (1.,2.)
        coeff.α .= [1.0,-0.04]
        coeff.η .= [0.2,0.5]
        continuum = H2Lines.SpectralContinuum([0.2 0.0 -0.04; -0.1 0.3 0.1],fill(0.4,2,3))
        function compare_grid(grid,rays,diagnostics)
            local nb = length(grid.v)
            work,full = H2ALIWorkspace(3,m_sub),H2ALIWorkspace(3,m_sub)
            scratch = (;I=fill(NaN,nb,2),D=fill(NaN,nb,2),Ic=fill(NaN,2),profile=fill(NaN,nb))
            H2Lines._formal!(work,coeff,m_sub,rays,grid,continuum,volume,scratch,diagnostics)
            for ray in rays
                I = repeat(transpose(coeff.bg),nb,1)
                D,Ic = zeros(nb,2),copy(coeff.bg)
                for leg in (-1,1)
                    H2Lines._leg!(full,ray,grid,coeff,continuum,volume,m_sub,zeros(nb),I,D,Ic,leg,diagnostics)
                end
            end
            for name in (:Jbar,:Lstar,:β_eff,:J_eff,:Λ_cont,:luminosity)
                @test isequal(getproperty(work,name),getproperty(full,name))
            end
        end
        static = H2Lines._rays([0.,1.,2.,3.],nothing,1)
        for diagnostics in (false,true)
            compare_grid(grid,rays,diagnostics)
            # First illuminated after two intervening continuum segments.
            # An inner contribution still heats the exterior on the way out.
            compare_grid((;v=[8.,12.],widths,weights=[2.,2.]),static,diagnostics)
            compare_grid((;v=[0.,3.,6.,9.,12.],widths,weights=[1.,2.,2.,2.,2.]),static,diagnostics)
            # Include a completely empty ray, with no scratch initialization.
            compare_grid((;v=[30.],widths,weights=[1.]),static,diagnostics)
        end
        nb = length(v)
        # Compare both population inputs directly with the final sweep.
        # The second case takes the shared unit-weight path on both legs.
        for factor in (1.0,eps()/128)
            thin = H2Lines.SpectralContinuum(factor .* continuum.χ,continuum.jν)
            lines = merge(coeff,(;α=factor .* coeff.α))
            work = H2ALIWorkspace(3,m_sub)
            scratch = (;I=zeros(nb,2),D=zeros(nb,2),Ic=zeros(2),profile=zeros(nb))
            fill!(work.Jbar,NaN)
            fill!(work.Lstar,NaN)
            H2Lines._formal!(work,lines,m_sub,rays,grid,thin,volume,scratch,false)
            @test all(isnan,work.Jbar) && all(isnan,work.Lstar)
            beta,J = copy(work.β_eff),copy(work.J_eff)
            H2Lines._formal!(work,lines,m_sub,rays,grid,thin,volume,scratch,true)
            @test isequal(beta,work.β_eff) && isequal(J,work.J_eff)
            @test all(isfinite,work.Jbar) && all(isfinite,work.Lstar)
        end
    end
    @testset "Doppler-shifted excess outside the local line profile" begin
        # One outward ray carrying excess at seven local Doppler widths.
        # The local line vanishes, but continuum absorption still removes
        # part of the incoming excess. Check both sides of the energy budget.
        grid = (;v=[7.0],widths=[1.0],weights=[1.0])
        ray = (;path=[1.0],area=1.0,shift=[0.0],first=1)
        coeff = H2Lines._coefficients(m_sub,[1.0],0.0)
        coeff.B .= 2.0
        coeff.α .= 1.0
        coeff.η .= 3.0
        # The grid spans both continuum wings and the local profile,
        # including samples exactly six widths from line centre.
        # The incident intensity at a given frequency is independent
        # of the other bins. Splitting the sweep must preserve each bit.
        function traverse(v,I,D,c,diagnostics)
            sample_grid = (;v,widths=[1.0],weights=ones(length(v)))
            probe = H2ALIWorkspace(1,m_sub)
            H2Lines._leg!(probe,ray,sample_grid,coeff,[c],[1.0],m_sub,zeros(length(v)),
                          I,D,ones(2),1,diagnostics)
            I,D
        end
        v = [-8.,-6.,-5.,0.,3.,6.,7.,9.]
        for c in (0.,1e-30,0.7), diagnostics in (false,true)
            intensity = reshape(collect(1.:16.),8,2)
            excess = intensity .- 1.
            swept,carried = traverse(v,copy(intensity),copy(excess),c,diagnostics)
            for i in eachindex(v)
                a,b = traverse([v[i]],intensity[i:i,:],excess[i:i,:],c,diagnostics)
                @test isequal(swept[i:i,:],a)
                @test isequal(carried[i:i,:],b)
            end
        end
        for c in (0.0,1e-12,0.7,100.0)
            work = H2ALIWorkspace(1,m_sub)
            I,D = [4.0 1.0],[3.0 0.0]
            H2Lines._leg!(work,ray,grid,coeff,[c],[1.0],m_sub,zeros(1),I,D,ones(2),1,true)
            scale = 4π*trs[1].ν/C_LIGHT
            @test I[1] ≈ 2+2exp(-c) rtol=4eps()
            @test D[1] == 3exp(-c)
            @test work.luminosity[end] ≈ scale*3exp(-c) rtol=4eps()
            @test work.Λ_cont[1] ≈ scale*3*(-expm1(-c)) rtol=4eps()
            @test all(iszero,work.J_eff)
        end
        # With zero local line profile both transitions must follow
        # their own prescribed continua on the very same ray.
        spectra = H2Lines.SpectralContinuum(reshape([-0.2,0.7],2,1),reshape([2.,3.],2,1))
        work = H2ALIWorkspace(1,m_sub)
        I,D = [4.0 1.0],[3.0 0.0]
        H2Lines._leg!(work,ray,grid,coeff,spectra,[1.0],m_sub,zeros(1),I,D,ones(2),1,true)
        @test I[1] ≈ 4exp(0.2) + 2expm1(0.2)/0.2
        @test I[2] ≈ exp(-0.7) - 3expm1(-0.7)/0.7
        @test D[1] ≈ 3exp(0.2)
        @test D[2] == 0
    end

    C_sub = zeros(Float64, 4, 4)
    C_sub[3, 1] = 1e-6; C_sub[4, 2] = 1e-6
    C_sub[2, 1] = 1e-8; C_sub[4, 3] = 1e-8

    ws = H2Workspace(m_sub)
    p1 = zeros(4)
    r1 = h2_populations!(p1, ws, 1200.0, 1e6, 1e5, 1e5, 0.0, 0.0; model = m_sub, C_deexc = C_sub)
    @test isapprox(sum(p1), 1.0; atol = 1e-13)
    @test all(p1 .>= 0.0)
    @test r1.Λ_rad > 0.0
    @test abs(r1.Λ_rad - r1.Λ_coll) / max(abs(r1.Λ_rad), 1e-30) < 1e-10

    # Exact LTE zero at J = B_ν(T)
    T_lte = 2000.0
    Btr = [(2.0 * H_PLANCK * tr.ν^3 / C_LIGHT^2) / expm1(min(H_PLANCK * tr.ν / (K_BOLTZ * T_lte), 700.0))
           for tr in m_sub.transitions]
    rlte = h2_populations!(p1, ws, T_lte, 1e6, 1e5, 1e5, 0.0, 1e2;
                           model = m_sub, C_deexc = C_sub, Jbar = Btr)
    @test abs(rlte.Λ_rad) < 1e-12 * max(1.0, abs(r1.Λ_rad))

    # Analytic GA08/HM79 cooling vanishes identically in LTE and is smooth across 6000 K
    b6 = zeros(6)
    planck_group_fracs!(b6, 2000.0, 6, collect(DEFAULT_MG6_EDGES_EV))
    @test abs(h2_cooling_analytic(2000.0, 1e6, 1e5, 1e5, 1.0, 1.0, A_RAD * 2000.0^4 * b6[1], b6[1])) < 1e-25
    @test h2_cooling_analytic(2000.0, 1e6, 1e5, 1e5, 1.0, 1.0, 0.0, b6[1]) > 0.0
    @test isfinite(ForwardDiff.derivative(t -> h2_cooling_analytic(t, 1e6, 1e5, 1e5, 1.0, 1.0, 0.0, b6[1]), 7500.0))

    # H2Lines 1D spherical tangent-ray ALI including continuum opacity chi_c
    nz = 6
    r  = collect(range(0.0, 1.0e15; length = nz + 1))
    T_vec  = fill(1200.0, nz)
    nH_v   = fill(1e6, nz)
    nH2_v  = fill(1e5, nz)
    nHe_v  = fill(1e5, nz)
    nHp_v  = fill(1e1, nz)
    ne_v   = fill(1e1, nz)
    chic_thin  = fill(1e-22, nz)
    chic_thick = fill(1e-12, nz) # τ_c ~ 1e3 >> 1
    Cz = [C_sub for _ in 1:nz]

    @testset "Spectral continuum inputs" begin
        work = H2ALIWorkspace(nz,m_sub)
        run_spectral(c;kwargs...) = solve_h2_ali!(work,r,T_vec,nH_v,nH2_v,nHe_v,nHp_v,ne_v,c;
            model=m_sub,C_deexc_zones=Cz,tol=1e-12,kwargs...)
        χ = fill(1e-15,nz)
        spectra = H2Lines.SpectralContinuum(repeat(χ',2,1),
            [χ[k]*H2Lines._planck_Bnu(tr.ν,T_vec[k]) for tr in trs,k in 1:nz])
        @test run_spectral(χ).converged
        reference = copy(work.luminosity)
        @test run_spectral(spectra).converged
        @test work.luminosity ≈ reference rtol=1e-12
        @testset "Opaque interior preserves exterior quadrature" begin
            # Transparent shells and inner cavities must retain the full sweep.
            baseline = deepcopy(work)
            @test run_spectral(spectra;opaque_core=true).converged
            @test work.Λ_net == baseline.Λ_net
            @test work.luminosity == baseline.luminosity
            velocity = [0.,2e5,-3e5,2e5,-1e5,2e5,0.]
            depths = [1e5,1e5,1e5,1e5,1e5,1e-3]
            χthick = depths ./ diff(r)
            c = H2Lines.SpectralContinuum(repeat(χthick',2,1),
                [χthick[k]*H2Lines._planck_Bnu(tr.ν,T_vec[k]) for tr in trs,k in 1:nz])
            grid = H2Lines._grid(T_vec,velocity,2)
            prefix(edges) = H2Lines._opaque_prefix(edges,grid.widths,nH2_v,c,trs)
            @test prefix(r) == 3
            @test prefix(r .+ 1.) == 0
            for (a,b) in zip(H2Lines._rays(r,velocity,2),H2Lines._rays(r,velocity,2,3))
                @test a.area == b.area
                @test b.first == max(4,a.first)
                @test a.path[4:end] == b.path[4:end]
                @test a.shift[4:end] == b.shift[4:end]
            end
            full = run_spectral(c;u=velocity,rays_per_shell=2)
            saved = deepcopy(work)
            fast = run_spectral(c;u=velocity,rays_per_shell=2,opaque_core=true)
            @test full.converged && fast.converged
            @test (full.rays,full.bins) == (fast.rays,fast.bins)
            @test work.Λ_cont[1:3] == work.Λ_net[1:3]
            @test all(iszero,work.luminosity[1:4])
            @test work.luminosity[end] ≈ saved.luminosity[end] rtol=1e-12
            @test work.Jbar[:,6] ≈ saved.Jbar[:,6] rtol=1e-12
        end
        @test_throws DimensionMismatch run_spectral(H2Lines.SpectralContinuum(zeros(nz,2),spectra.jν))
        @test_throws ArgumentError run_spectral(spectra;emission_chi=χ)
        spectra.jν[1,1] = -1
        @test_throws ArgumentError run_spectral(spectra)
    end

    @testset "Tabulated spin mixture" begin
        function table(pairs,k)
            H2Levels.H2CollisionTable([100.,400.],pairs,repeat([k 4k],length(pairs),1))
        end
        react = table([(2,1),(4,3)],1.e-14)
        rot = table([(3,1),(4,2)],1.e-12)
        slow = table([(3,1),(4,2)],1.e-13)
        tables = H2Levels.H2Tables(m_sub,(H=react,He=rot,Hp=react,H2o=rot,H2p=slow))
        @test_throws ArgumentError table([(1,2)],1.e-14)
        @test_throws ArgumentError table([(2,1),(2,1)],1.e-14)
        @test_throws ArgumentError table([(2,1)],0.)
        Q = similar(C_sub)
        for (T,factor) in ((50.,1.),(200.,2.),(800.,4.))
            H2Levels.downward!(Q,tables,T,0.,1.,0.,0.,0.25)
            @test Q[3,1] ≈ factor*(0.25e-12+0.75e-13) rtol=32eps()
        end
        work = H2ALIWorkspace(nz,m_sub)
        run(H,Hp;kwargs...) = solve_h2_ali!(work,r,T_vec,H,nH2_v,nHe_v,Hp,ne_v,chic_thin;
                                            tables,tol=1e-12,kwargs...)
        @test_throws ArgumentError run(nH_v,nHp_v;C_deexc_zones=Cz)
        wrong = H2Model(sub_levs,reverse(trs),idx_of,[2,4],[1,3])
        @test_throws ArgumentError run(nH_v,nHp_v;model=wrong)
        @test run(nH_v,nHp_v).converged
        previous = copy(work.pops)
        @test run(nH_v,nHp_v;warm_start=true).niters == 1
        @test maximum(abs,work.pops-previous) < 1e-12
        @test run(zeros(nz),zeros(nz)).converged
        @test all(k->sum(work.pops[m_sub.ortho_idx,k]) ≈ 0.75,1:nz)

        @testset "Implicit material response with held radiation" begin
            ρ = fill(2e-18,nz)
            χ = fill(1e-15,nz)
            mat = H2MaterialWorkspace(m_sub)
            compute(;kw...) = material_field!(work,tables,r,ρ,T_vec,nH_v,nH2_v,nHe_v,nHp_v,ne_v,χ;tol=1e-12,kw...)
            @test_throws ErrorException compute(max_iter=1)
            field = compute()
            f(v) = material_cooling!(mat,field,1,v...)
            v = [ρ[1],T_vec[1],nH_v[1],nH2_v[1],nHe_v[1],nHp_v[1]]
            # Compare to the transfer solution on a scale set by the two
            # terms before continuum subtraction, even in an opaque shell.
            @test abs(f(v)-(work.Λ_net[1]-work.Λ_cont[1])) < 1e-11*(abs(work.Λ_net[1])+abs(work.Λ_cont[1]))
            @test field.absorbed[1] != 0
            ref = f(v)
            @test_throws DimensionMismatch H2Lines.H2Stage(field,nz+1)
            stage = H2Lines.H2Stage(field,nz)
            held(v) = material_cooling!(stage,1,v...)
            @test_throws ArgumentError held([0.0;v[2:end]])
            @test_throws ArgumentError ForwardDiff.hessian(held,v)
            @test_throws ArgumentError ForwardDiff.hessian(f,v)
            @test held(v) == ref
            @test ForwardDiff.gradient(held,v) == ForwardDiff.gradient(f,v)
            @test held(v) == ref
            # Reuse the same tangent in other directions, then change the
            # base point. No approximate cache match is permitted.
            for j in eachindex(v)
                u = copy(v)
                u[j] *= 1.01
                @test held(u) == f(u)
                @test ForwardDiff.gradient(held,u) == ForwardDiff.gradient(f,u)
            end
            work.J_eff .= NaN
            work.β_eff .= NaN
            work.Λ_cont .= NaN
            @test f(v) == ref
            @test ForwardDiff.derivative(x->material_cooling!(mat,field,1,x,v[2:end]...),v[1]) ≈ -field.absorbed[1]/v[1]
            for temp in (180.,1200.)
                v[2] = temp
                d = ForwardDiff.gradient(f,v).*v
                # The derivative and central differences must agree within
                # the O(h²) error of the finite difference in log variables.
                h = 1e-5
                for j in eachindex(v)
                    lo,hi = copy(v),copy(v)
                    lo[j] *= exp(-h)
                    hi[j] *= exp(h)
                    @test abs(d[j]-(f(hi)-f(lo))/(2h)) <= 100h^2*maximum(abs,d)
                end
            end
            v[4] = 0.0
            @test f(v) == -field.absorbed[1]
            @test ForwardDiff.gradient(f,v)[4] > 0.0
            @test_throws ArgumentError material_cooling!(mat,field,1,v...;tol=0.0)
            @test_throws ErrorException material_cooling!(mat,field,1,ρ[1],100.,1.,1.,1.,1.;max_iter=1)
            @test_throws ErrorException H2Levels._gth_solve!(zeros(2),zeros(2,2),zeros(2,2))
        end
    end

    # (a) Isothermal LTE: T_cmb = T => Λ_net == 0 identically!
    ali = H2ALIWorkspace(nz, m_sub)
    stats = solve_h2_ali!(ali, r, T_vec, nH_v, nH2_v, nHe_v, nHp_v, ne_v, chic_thin;
                  T_cmb = 1200.0, model = m_sub, C_deexc_zones = Cz, max_iter = 10, tol = 1e-8)
    @test stats.converged
    # Compare the residual with spontaneous emission in the same gas. An
    # absolute cgs threshold could be larger than the signal itself.
    @test maximum(abs, ali.Λ_net) < 1e-10 * nH2_v[1] * r1.Λ_rad
    @test_throws DimensionMismatch solve_h2_ali!(ali, r[2:end], T_vec, nH_v, nH2_v, nHe_v, nHp_v, ne_v, chic_thin;
                                                model=m_sub, C_deexc_zones=Cz)
    @test_throws DimensionMismatch solve_h2_ali!(ali, r, T_vec, nH_v, nH2_v, nHe_v, nHp_v, ne_v, chic_thin;
                                                model=m_sub, C_deexc_zones=Cz[1:end-1])

    # (b) Optically thin escape (T_cmb = 54.5 K): Λ_net > 0 and Λ_net == Λ_coll!
    ali2 = H2ALIWorkspace(nz, m_sub)
    solve_h2_ali!(ali2, r, T_vec, nH_v, nH2_v, nHe_v, nHp_v, ne_v, chic_thin;
                  T_cmb = 54.5, model = m_sub, C_deexc_zones = Cz, max_iter = 15, tol = 1e-6)
    @test all(ali2.Λ_net .> 0.0)
    @test maximum(abs.(ali2.Λ_net .- ali2.Λ_coll) ./ max.(abs.(ali2.Λ_net), 1e-30)) < 1e-3

    # (c) Optically thick continuum chi_c suppresses net cooling toward LTE!
    ali3 = H2ALIWorkspace(nz, m_sub)
    solve_h2_ali!(ali3, r, T_vec, nH_v, nH2_v, nHe_v, nHp_v, ne_v, chic_thick;
                  T_cmb = 54.5, model = m_sub, C_deexc_zones = Cz, max_iter = 15, tol = 1e-6)
    @test ali3.Λ_net[1] < 0.05 * ali2.Λ_net[1]
    @testset "Absolute emerging luminosity and continuum subtraction" begin
        for c in (0.0,0.7)
            α,η,B,bg = 3.,12.,2.,0.5
            expected = 0.01sum(-1000:1000) do i
                phi = exp(-(i/100)^2)/sqrt(π)
                χ = c+α*phi
                S = (η*phi + c*B)/χ
                (S-bg)*disk(2χ) - (B-bg)*disk(2c)
            end
            err = [abs(sphere(m_sub,n,α,η,c,B,bg)/expected - 1) for n in (16,64,256)]
            @info "uniform sphere" c err
            # Mean-chord error is second order except for the limb.
            @test all(err[2:end] .< err[1:end-1]/4)
            @test err[end] < 1e-4
        end
        # Zero opacity with nonzero emission has a finite free-streaming
        # limit. Volume/area = 4/3, including both legs. Retain weak signals.
        @test sphere(m_sub,8,0.,1e-22,0.,1.,1.) ≈ 4e-22/3 rtol=64eps()
    end

    @testset "Signed shell energy, moving gas and final populations" begin
        V = [Titan.MeshMotion.zone_volume(r[k],r[k+1],true) for k in 1:nz]
        vel = [0.0,-2e5,1e5,-4e5,0.,3e5,1e5]
        temperatures = [1700.,2000.,1300.,700.,400.,200.]
        function budget!(work,velocity,χ;kwargs...)
            solve_h2_ali!(work,r,temperatures,nH_v,nH2_v,nHe_v,nHp_v,ne_v,χ;
               u=velocity,T_cmb=600.,model=m_sub,C_deexc_zones=Cz,tol=1e-12,kwargs...)
        end
        for velocity in (nothing,vel), c in (0.,1e-15,1e-12)
            χ = fill(c,nz)
            work = H2ALIWorkspace(nz,m_sub)
            stats = budget!(work,velocity,χ)
            @test stats.converged
            @test work.luminosity[1] == 0
            @test all(work.β_eff .>= 0) && all(work.J_eff .>= 0)
            @test maximum(abs,work.Lstar + work.β_eff .- 1) < 256eps()
            @test c > 0 ? any(!iszero,work.Λ_cont) : all(iszero,work.Λ_cont)
            # Each shell separately. Allow for all summands and for a
            # cancellation between local absorption and emission in LTE.
            terms = (work.Λ_net .- work.Λ_cont).*V
            scale = sum(abs,work.Λ_net .* V) + sum(abs,work.Λ_cont .* V)
            @test sum(abs,terms .- diff(work.luminosity)) <= 1e-10scale
            @test any(<(0),work.Λ_net) || c > 0
            saved = copy(work.luminosity)
            @test budget!(work,velocity,χ;warm_start=true).converged
            @test work.luminosity ≈ saved rtol=1e-10
        end
        # The net extinction and the spontaneous source have separate
        # signs in the non-LTE IR group. Test attenuation, exact zero, and
        # amplification with the same finite, positive continuum emission.
        gain = H2ALIWorkspace(nz,m_sub)
        χneg = fill(-1e-17,nz)
        @test_throws ArgumentError budget!(gain,vel,χneg)
        @test_throws ArgumentError budget!(gain,vel,χneg;emission_chi=χneg)
        @test_throws DimensionMismatch budget!(gain,vel,χneg;emission_chi=zeros(nz-1))
        for c in (-1e-17,0.,1e-17)
            @test budget!(gain,vel,fill(c,nz);emission_chi=fill(1e-16,nz)).converged
            @test all(gain.J_eff .>= 0)
            terms = (gain.Λ_net .- gain.Λ_cont).*V
            scale = sum(abs,gain.Λ_net .* V) + sum(abs,gain.Λ_cont .* V)
            @test sum(abs,terms .- diff(gain.luminosity)) <= 1e-10scale
        end
        cold = H2ALIWorkspace(nz,m_sub)
        @test !budget!(cold,vel,zeros(nz);max_iter=1).converged
        @test_throws ArgumentError budget!(cold,vel,zeros(nz);rays_per_shell=0)
        @test_throws ArgumentError budget!(cold,vel,zeros(nz);samples_per_width=0)
        # Reflection reverses the spectrum but preserves the frequency sum.
        @test budget!(cold,vel,zeros(nz)).converged
        L = copy(cold.luminosity)
        @test budget!(cold,-vel,zeros(nz)).converged
        @test cold.luminosity ≈ L rtol=256eps()
    end

end

end
