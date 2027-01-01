using Titan, Test, ForwardDiff
using Titan.PrimordialNet: unpack_species_softmax
using Titan.Residuals: _lr_flip!, _lr_species, _lresp_flip_mask

@testset "Response coordinates round trip through the neutral fraction" begin
    function roundtrip(x)
        n = length(x)
        mask = _lresp_flip_mask(x,n,n==6)
        z = _lr_flip!([one(eltype(x)),one(eltype(x)),x...],mask)
        collect(_lr_species(z,n,n==6,mask))[1:n]
    end
    # H+ and H2 from step 328, zone 2. Repeat the same rounding case
    # in the other flipped pairs, including the reversed order for He.
    for (a,b) in ((0.522145099759839,0.02814133203477479),
                  (0.5,0.125), (nextfloat(0.5),0.125), (prevfloat(1.),1e-30),
                  (0.75,0.25), (1.,0.))
        for n in (4,6)
            x = [a,b,b,a,a,b][1:n]
            @test roundtrip(x) == x
            J = ForwardDiff.jacobian(roundtrip,x)
            @test all(J[i,j] == (i==j) for i in 1:n, j in 1:n)
        end
    end
end

@testset "Chemical coordinates preserve the saved composition" begin
    # The first and third pairs moved away from their starting
    # values by the zero increment at step 280, zone 7 and zone 9.
    x = [0.47475710517123665, 0.026223779414278663,
         9.435204040481038e-5, 1.0013786467651021e-5,
         0.46153907604854955, 0.015685942801569083]
    function unpack(d)
        sp = unpack_species_softmax(x,d,true)
        [sp.xHp,sp.xH2,sp.xHep,sp.xHepp,sp.xDp,sp.xHD]
    end
    @test unpack(zeros(6)) == x
    noD = unpack_species_softmax(x[1:4],zeros(4),false)
    @test [noD.xHp,noD.xH2,noD.xHep,noD.xHepp] == x[1:4]
    @test (noD.xD,noD.xDp,noD.xHD) == (0.,0.,0.)

    # At the origin the positive map has slope one and the normalized
    # pair has derivative diag(x) - x*x'. Allow rounding the two products.
    J = ForwardDiff.jacobian(unpack,zeros(6))
    for j in 1:6, i in 1:6
        want = (i==j ? x[i] : 0.0) - (cld(i,2)==cld(j,2) ? x[i]*x[j] : 0.)
        @test abs(J[i,j]-want) <= 2eps(want)
    end
end

@testset "Chemical normalization away from the origin" begin
    # Evaluate the same positive weights in high precision. Exercise
    # both normalizations, including almost complete removal of a dominant
    # species and the trace-species guard.
    positive(d) = d>=0 ? 1+d+(d/(1+d))^2/2 : inv(1-d+(d/(1-d))^2/2)
    cases = ((0.5,0.25), (prevfloat(1.),1e-30), (1e-60,1e-250), (0.,0.))
    for (a,b) in cases, da in (-1e30,-8.,-2.,-1e-15,0.,1e-15,0.3,1e30), db in (-1.,0.,1.)
        result = unpack_species_softmax([a,b,a,b],[da,db,da,db],false)
        weights = [BigFloat(max(1-a-b,1e-300)),
                   BigFloat(max(a,1e-300))*positive(BigFloat(da)),
                   BigFloat(max(b,1e-300))*positive(BigFloat(db))]
        expected = Float64.(weights ./ sum(weights))
        got = [result.xH,result.xHp,result.xH2]
        @test all(isfinite,got) && all(>=(0),got) && iszero.(got)==iszero.(expected)
        # Twelve roundings cover the rational map, the two weights,
        # the changes about one, the reciprocal and final scaling.
        @test all(abs.(got .- expected) .<= 12 .* eps.(expected))
    end
end

@testset "Simplex common-mode decoupling at small neutral complement and ceiling wall" begin
    remap = Titan.NewtonKrylov._remap_simplex_pair
    wall  = Titan.NewtonKrylov.SIMPLEX_COMP_WALL
    clamp_pair = Titan.Residuals._clamp_simplex_pair

    # 1. Exact zero and 1e-15 tiny-step preservation
    @test remap(1.0e-4, 0.9998, 0.0, 0.0, false, false) == (0.0, 0.0)
    d1_tiny, d2_tiny = remap(0.25, 0.5, 1.0e-15, -2.0e-15, false, false)
    @test isapprox(d1_tiny, 1.0e-15; rtol = 1.0e-12)
    @test isapprox(d2_tiny, -2.0e-15; rtol = 1.0e-12)

    # 2. Exact α -> 0+ ForwardDiff tangent consistency across interior c0 down to 1e-13
    for c0 in (0.5, 1.0e-4, 1.0e-9, 1.0e-13)
        x1 = 1.0e-4 * (1.0 - c0)
        x2 = (1.0 - c0) - x1
        x0_vec = [x1, x2, x1, x2]
        J0 = ForwardDiff.jacobian(d -> begin
            sp = unpack_species_softmax(x0_vec, d, false)
            [sp.xHep, sp.xHepp]
        end, zeros(4))[:, 3:4]
        for (δ1, δ2) in ((15.0, 15.00024), (-50.0, -49.9), (0.3, -1.2))
            α = 1.0e-7
            r1, r2 = remap(x1, x2, α * δ1, α * δ2, false, false)
            sp = unpack_species_softmax(x0_vec, (0.0, 0.0, r1, r2), false)
            slope_num = ([sp.xHep, sp.xHepp] .- [x1, x2]) ./ α
            slope_ad  = J0 * [δ1, δ2]
            @test isapprox(slope_num, slope_ad; rtol = 1.0e-5, atol = 10.0 * eps(1.0) / α)
        end
    end

    # 3. SIMPLEX_COMP_WALL ceiling: unfeasible common-mode ionization push dbar >> 1
    #    must not crush the He+ <-> He++ ratio mode δ2 - δ1.
    x1_w, x2_w = clamp_pair(1.0165e-4, 1.0 - 1.0165e-4, 1.0e-250)
    @test 1.0 - x1_w - x2_w == wall
    Δ = 2.4e-4
    for d_common in (12.0, 3000.0)
        r1, r2 = remap(x1_w, x2_w, d_common - Δ, d_common, false, false)
        sp = unpack_species_softmax([0.5, 0.1, x1_w, x2_w], (0.0, 0.0, r1, r2), false)
        x1_n, x2_n = clamp_pair(sp.xHep, sp.xHepp, 1.0e-250)
        @test isapprox((x1_n / x2_n) / (x1_w / x2_w), exp(-Δ); rtol = 1.0e-5)
        @test wall <= (1.0 - x1_n - x2_n) <= wall + 2.0 * eps(1.0)
    end

    # 4. Multi-decade recombination wake-up out of SIMPLEX_COMP_WALL preserves both
    #    linear c0 wake-up and uncrushed He+ <-> He++ ratio update.
    dbar_rec = -1.0e9
    r1_rec, r2_rec = remap(x1_w, x2_w, dbar_rec + 0.10, dbar_rec, false, false)
    sp_rec = unpack_species_softmax([0.5, 0.1, x1_w, x2_w], (0.0, 0.0, r1_rec, r2_rec), false)
    @test isapprox(sp_rec.xHe, wall * (1.0 + 1.0e9); rtol = 1.0e-4)
    @test isapprox((sp_rec.xHep / sp_rec.xHepp) / (x1_w / x2_w), Titan.Residuals.posmap(0.10); rtol = 1.0e-4)

    # 5. Active-set ceiling projection masks dominant vertex on 2-species ceiling push (5-10 ULPs)
    #    so +1e7 common-mode spikes cannot pollute GMRES, while releasing immediately on recombination.
    cfg_as = Titan.Config.TitanConfig(
        radiation = Titan.Config.RadiationConfig(enabled = false, ngroups = 0),
        microphysics = Titan.Config.MicrophysicsConfig(eos = :ideal, opacity = :constant, kinetics = :primordial_coupled,
                                                       include_deuterium = false, include_h2_ali = false,
                                                       include_nucnet = false, include_neutrinos = false),
        convection = Titan.Config.ConvectionConfig(enabled = false),
    )
    L_as  = Titan.Residuals.EqLayout(cfg_as)
    st_as = Titan.State.SimState(1, cfg_as)
    st_as.x_chem[3, 1] = 8.4e-6
    st_as.x_chem[4, 1] = 1.0 - 8.4e-6 - 7.0 * eps(0.5)   # 7 ULPs (~7.77e-16 <= 10 * wall)
    nk_as = Titan.NewtonKrylov.NKWorkspace(L_as.neqn, 2; max_gmres = 10)
    fill!(nk_as.floor_mask, false)
    nk_as.δ[L_as.ix0 + 3] = 3.6e7
    nk_as.δ[L_as.ix0 + 4] = 3.6e7
    @test Titan.NewtonKrylov._augment_active_floor_mask!(nk_as, st_as, L_as, 1.0e-250)
    @test !nk_as.floor_mask[L_as.ix0 + 3]
    @test nk_as.floor_mask[L_as.ix0 + 4]
    fill!(nk_as.floor_mask, false)
    nk_as.δ[L_as.ix0 + 3] = -1.0e6
    nk_as.δ[L_as.ix0 + 4] = -1.0e6
    @test !Titan.NewtonKrylov._augment_active_floor_mask!(nk_as, st_as, L_as, 1.0e-250)
    @test !nk_as.floor_mask[L_as.ix0 + 4]

    # 6. Symmetric trace-radiation (E_g) active-set spike projection & QSS pothole wake-lift:
    cfg_rad = Titan.Config.TitanConfig(
        radiation = Titan.Config.RadiationConfig(enabled = true, ngroups = 6),
        microphysics = Titan.Config.MicrophysicsConfig(eos = :ideal, opacity = :constant, kinetics = :none,
                                                       include_deuterium = false, include_h2_ali = false,
                                                       include_nucnet = false, include_neutrinos = false),
        convection = Titan.Config.ConvectionConfig(enabled = false),
    )
    L_rad  = Titan.Residuals.EqLayout(cfg_rad)
    st_rad = Titan.State.SimState(1, cfg_rad)
    st_rad.r .= [0.0, 1.0e10]
    st_rad.rho[1] = 4.5e-16
    st_rad.T[1]   = 650.0
    st_rad.m .= [0.0, st_rad.rho[1] * (4.0 * π / 3.0) * 1.0e30]
    st_rad.E[:, 1] .= [3.0e-7, 7.0e-14, 2.0e-23, 4.0e-25, 3.0e-29, 5.0e-39]
    old_rad = Titan.Residuals.build_old_stage(st_rad, cfg_rad)
    nk_rad  = Titan.NewtonKrylov.NKWorkspace(L_rad.neqn, 2; max_gmres = 10)
    w_rad   = Titan.NewtonKrylov._row_weights(st_rad, L_rad, 1.0e-8)
    rm_rad  = ones(Float64, nk_rad.n)
    ie3     = L_rad.iE0 + 5
    rm_rad[ie3] = 1.0e8
    nk_rad.E[3][ie3, ie3, 1] = 1.0e5

    # (a) Positive Krylov spike (+7.2e9) on equilibrated E3 with R0 > 0 is projected:
    fill!(nk_rad.floor_mask, false); fill!(nk_rad.δ, 0.0)
    nk_rad.R0[ie3] = 40.0
    nk_rad.δ[ie3]  = 7.2e9
    @test Titan.NewtonKrylov._augment_active_floor_mask!(nk_rad, st_rad, L_rad, 1.0e-250;
              old = old_rad, w_row = w_rad, row_mer = rm_rad, tol = 1.0e-6, trueres = 1.0e-3)
    @test nk_rad.floor_mask[ie3]

    # (b) Positive Krylov spike (+4.6e11 >> 20 * d_qss) when d_qss = (-R0)/e_dd = 0.2 is projected:
    fill!(nk_rad.floor_mask, false); fill!(nk_rad.δ, 0.0)
    nk_rad.R0[ie3] = -2.0e4   # d_qss = 0.2, wr = 6.7e-7 * 2e4 = 1.33e-2 <= 0.05 * 1e-6 * 1e8 = 5.0
    nk_rad.δ[ie3]  = 4.6e11
    @test Titan.NewtonKrylov._augment_active_floor_mask!(nk_rad, st_rad, L_rad, 1.0e-250;
              old = old_rad, w_row = w_rad, row_mer = rm_rad, tol = 1.0e-6, trueres = 1.0e-3)
    @test nk_rad.floor_mask[ie3]

    # (c) Wrong-sign negative spike (-5.2e4) when R0 < 0 on equilibrated E3 is projected:
    fill!(nk_rad.floor_mask, false); fill!(nk_rad.δ, 0.0)
    nk_rad.R0[ie3] = -10.0
    nk_rad.δ[ie3]  = -5.2e4
    @test Titan.NewtonKrylov._augment_active_floor_mask!(nk_rad, st_rad, L_rad, 1.0e-250;
              old = old_rad, w_row = w_rad, row_mer = rm_rad, tol = 1.0e-6, trueres = 1.0e-3)
    @test nk_rad.floor_mask[ie3]

    # (d) Genuine free-streaming/QSS wake-up (d_qss = +1.0e5 >= δ/20) remains unmasked, whereas optically thin
    #     storage-only false wake-up (e_dd = 1.0 << 0.25*A*c*E, d_stream = 5.3e-4 << δ = 1.2e5) is projected:
    fill!(nk_rad.floor_mask, false); fill!(nk_rad.δ, 0.0)
    A_esc_1 = 4.0 * π * st_rad.r[2]^2
    e_esc_1 = 0.25 * A_esc_1 * Titan.Constants.C_LIGHT * st_rad.E[3, 1]
    rm_rad[ie3] = 1.0e18
    nk_rad.E[3][ie3, ie3, 1] = 1.0
    nk_rad.R0[ie3] = -1.0e5 * e_esc_1
    nk_rad.δ[ie3]  = 1.2e5
    @test !Titan.NewtonKrylov._augment_active_floor_mask!(nk_rad, st_rad, L_rad, 1.0e-250;
               old = old_rad, w_row = w_rad, row_mer = rm_rad, tol = 1.0e-6, trueres = 1.0e-3)
    @test !nk_rad.floor_mask[ie3]
    nk_rad.R0[ie3] = -1.0e5
    @test Titan.NewtonKrylov._augment_active_floor_mask!(nk_rad, st_rad, L_rad, 1.0e-250;
              old = old_rad, w_row = w_rad, row_mer = rm_rad, tol = 1.0e-6, trueres = 1.0e-3)
    @test nk_rad.floor_mask[ie3]
    rm_rad[ie3] = 1.0e8

    # (e) Near convergence (trueres = 3e-6 -> w_tr_cap = 1.5e-7 < w_rad[ie3] = 6.67e-7), semi-active coupled
    #     (E_g, F_g) cells remain unmasked so flux redistribution cannot deadlock Armijo line search:
    fill!(nk_rad.floor_mask, false); fill!(nk_rad.δ, 0.0)
    nk_rad.E[3][ie3, ie3, 1] = 1.0e5
    nk_rad.R0[ie3] = 40.0
    nk_rad.δ[ie3]  = -80.0
    @test !Titan.NewtonKrylov._augment_active_floor_mask!(nk_rad, st_rad, L_rad, 1.0e-250;
               old = old_rad, w_row = w_rad, row_mer = rm_rad, tol = 1.0e-6, trueres = 3.0e-6)
    @test !nk_rad.floor_mask[ie3]

    # (f) QSS pothole wake-lift heals 1e-100*escl < E_g <= 1e-18*escl potholes without waking dead Wien-tail groups:
    st_rad.E[3, 1] = 2.0e-31                     # pothole (~6.7e-25 * escl)
    st_rad.E[6, 1] = 5.0e-39                     # dead Wien tail
    ie6 = L_rad.iE0 + 11
    diag_esc = max(1.0e27, 0.25 * A_esc_1 * Titan.Constants.C_LIGHT)
    nk_rad.E[3][ie3, ie3, 1] = 2.0e-31 * diag_esc
    nk_rad.R0[ie3] = -1.0e-22 * diag_esc         # dE = 1.0e-22
    nk_rad.E[3][ie6, ie6, 1] = 5.0e-39 * diag_esc
    nk_rad.R0[ie6] = -5.0e-39 * diag_esc         # dE = 5.0e-39 (not waking)
    @test Titan.NewtonKrylov._lift_waking_floor_guesses!(st_rad, old_rad, nk_rad, L_rad, 1.0e10, 1.0e-250; fresh_band = true)
    @test isapprox(st_rad.E[3, 1], 1.0e-22; rtol = 1.0e-12)
    @test st_rad.E[6, 1] == 5.0e-39
end

@testset "He III cavity trace neutral He0 linear Newton tangent vs sub-ULP wall filter" begin
    edges = collect(Titan.Constants.DEFAULT_MG6_EDGES_EV)
    pt = Titan.PrimordialNet.get_photo_table(6, edges)
    T = 30560.0
    rho = 4.0e-13
    bg = zeros(Float64, 6)
    Titan.MultigroupRad.planck_group_fracs!(bg, T, 6, edges)
    # Irradiated He III cavity (E5, E6 strongly suprathermal from central ~90 kK Pop III ZAMS star, xHe_eq ~ 5e-14)
    Eg = Titan.Constants.A_RAD * (9.0e4)^4 .* [0.02, 0.25, 0.08, 0.30, 0.18, 0.17] .* 1.0e-3
    xHp0, xH20 = 1.0 - 5.0e-16, 1.0e-20
    xHep0 = 5.2e-7

    # 1. At resolved physical trace neutral fraction cHe = 2e-11 >> xHe_eq ~ 7e-14 >> SIMPLEX_COMP_MIN,
    #    He I ionization must be unattenuated (w_He1 === 1.0) so log-simplex common-mode Newton step
    #    has unit linear slope (-dcHe_dt / (∂dcHe_dt/∂dcm) ≈ 1.0, never 1/5 = 0.20 from a c^5 filter!).
    cHe_res = 2.0e-11
    xHepp_res = (1.0 - cHe_res) - xHep0
    f_dcHe(dcm) = begin
        _, xHep, xHepp = Titan.PrimordialNet._simplex_pair(xHep0, xHepp_res, dcm, dcm)
        bg_d = [b + 0.0 * dcm for b in bg]
        Eg_d = [e + 0.0 * dcm for e in Eg]
        rhs = Titan.PrimordialNet.primordial_rhs(rho, T, xHp0 + 0.0 * dcm, xH20 + 0.0 * dcm, xHep, xHepp, Eg_d, bg_d, pt; dr = 1.0e13)
        rhs.dx_He
    end
    val_res = f_dcHe(0.0)
    der_res = ForwardDiff.derivative(f_dcHe, 0.0)
    @test val_res < -1.0e-6
    @test isapprox(-val_res / der_res, 1.0; rtol = 5.0e-3)

    # 2. At the IEEE-754 SIMPLEX_COMP_WALL floor (cHe ≈ 5.55e-16) when true xHe_eq << 1e-16,
    #    the sub-ULP filter attenuates single-ULP mantissa noise by > 5000x.
    Eg_hard = Eg .* 1.0e4
    x1_w, x2_w = Titan.Residuals._clamp_simplex_pair(1.0e-8, 1.0 - 1.0e-8, 1.0e-250)
    rhs_wall = Titan.PrimordialNet.primordial_rhs(rho, 1.5e5, xHp0, xH20, x1_w, x2_w, Eg_hard, bg, pt; dr = 1.0e13)
    sp_wall = Titan.PrimordialNet.species_densities(rho, 0.75, 0.25, xHp0, xH20, x1_w, x2_w)
    raw_wall = abs(rhs_wall.cr_trip.He1.net_ion) / sp_wall.nHe_tot
    @test raw_wall > 0.0
    @test abs(rhs_wall.dx_He) < 2.0e-4 * raw_wall
end
