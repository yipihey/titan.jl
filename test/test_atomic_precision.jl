module TestAtomicPrecision
using Test, ForwardDiff
using Titan
using Titan.Config: TitanConfig, MicrophysicsConfig, RadiationConfig, SolverConfig,
                    config_to_dict, config_from_dict, validate_config
using Titan.ModelAtom: _single_power, _double_power, solve_cr_triplet_summary
using Titan.Residuals: _atomic_remainder
using Titan.Constants: A_RAD, EV_ERG, K_BOLTZ
import Titan.ModelAtom as Atoms

@testset "Atomic emission and absorption near detailed balance" begin
    # n_u=1 and n_l=3 or 4 balance the forward and reverse rates
    # at occupation 1/2. Include both adjacent binary64 inputs.
    for e in (0.,prevfloat(0.5),0.5,nextfloat(0.5),1.)
        oneph = Float64(_single_power(e,1.,1.,1.,1.,3.,1.,1.,1.))
        twoph = Float64(_double_power(e,1.,1.,1.,4.,1.,1.,1.))
        x = BigFloat(e)
        @test oneph==Float64(1+x-3*x)
        @test twoph==Float64(1-4*x*x)
    end
    # Carry the low words and the rounding of the high-word average.
    for θ in (0.5,1.), E in (0.,1.e-40,9.,7600.,1.e20)
        prior = nextfloat(E)
        lo,old = eps(E)/4,-eps(prior)/8
        mean = θ*E+(1-θ)*prior
        tail = _atomic_remainder(E,lo,prior,old,mean,θ)
        exact = θ*(BigFloat(E)+lo)+(1-θ)*(BigFloat(prior)+old)
        @test tail==Float64(exact-mean)
    end
end

@testset "Atomic populations, rates and derivatives" begin
    edges = collect(Float64,Titan.Constants.DEFAULT_MG6_EDGES_EV)
    function atom(E,wide)
        solve_cr_triplet_summary(1.e4,1.e6,1.e9,1.e6,1.e8,1.e5,1.e3,E,6,edges;
                                 track_line_slope=true,compensated_lines=wide)
    end
    @test_throws DimensionMismatch atom(ones(2),true)
    E = [9.,7.6e3,1.,1.,1.,1.]
    a,b = atom(E,false),atom(E,true)
    @test a.line_slope==b.line_slope
    for name in (:H,:He1,:He2)
        left,right = getproperty(a,name),getproperty(b,name)
        @test left.E_exc==right.E_exc
        @test left.net_ion==right.net_ion
        @test all(isapprox(left.Λ_bb_g[g],right.Λ_bb_g[g];rtol=1e-12,atol=0.0) for g in 1:6)
    end
    reference = copy(b.buf)
    for seed in (0.,1.)
        d = [ForwardDiff.Dual(x,seed) for x in E]
        raw = copy(atom(d,false).buf)
        wide = atom(d,true)
        @test ForwardDiff.value.(wide.buf)==reference
        @test ForwardDiff.partials.(wide.buf)==ForwardDiff.partials.(raw)
    end
end

@testset "Run 104 shell 21 LW balance at the first TR half-step of 1948" begin
    # Saved rate inputs, in cgs. Reconstruct every active group 3 power
    # at the computed populations, keeping the products in BigFloat.
    T = 59457.72144820624
    E = [14.693765179859131,20602.74261693631,9360.747626101012,
         38779.81483161473,25226.197296187747,570.687954177324]
    prior,old_lo = 9344.69706507295,-5.884082281407491e-13
    endpoint,end_lo = 9376.798187129072,-8.930800069846122e-13
    stage = (BigFloat(prior)+old_lo+BigFloat(endpoint)+end_lo)/2
    args = (T,1.5417812415017448e20,1.8306202469274167e19,1.4270317606475599e20,
            2.147818712122695e18,1.126073981036936e19,1.052996300992845e17,
            E,6,collect(Float64,Titan.Constants.DEFAULT_MG6_EDGES_EV))
    opt = (;dr=6.440209387663693e10,N_col_H=3.4243450308499656e30,
           N_col_He1=6.370521104296696e29,N_col_He2=1.4628457866863057e30,
           nc=1.8589294165590953e20,dmu_H=0.2600300827220792,
           dmu_He1=0.22967672676176495,dmu_He2=0.5270197210352797)
    r = Atoms.solve_cr_triplet(args...;opt...)
    q = solve_cr_triplet_summary(args...;opt...,track_line_slope=true,compensated_lines=true)
    g = 3
    kt = K_BOLTZ*T
    invroot = inv(sqrt(T))
    terms = BigFloat[]
    for (a,sol,col) in zip(r.models,(r.H,r.He1,r.He2),(opt.N_col_H,opt.N_col_He1,opt.N_col_He2))
        lo = a.lo_ev[g]*EV_ERG
        norm = inv(A_RAD*T^4*Atoms.planck_frac_scaled(lo/kt,a.hi_ev[g]*EV_ERG/kt))
        @test all(l.g_mid!=g for l in a.twoph)
        for l in a.lines
            l.g_line==g || continue
            b = l.is_res ? Atoms._voigt_beta(col*(l.sigma0_T1*invroot),l.av_T1*invroot) : 1.
            b>0 || continue
            pref = l.ΔE*(b*l.Aul)
            w = Atoms._exp_neg_safe(opt.nc*l.dv_ub)
            occ = stage*norm*Atoms._exp_neg_safe((l.ΔE-lo)/kt)/(-expm1(-l.ΔE/kt))
            push!(terms,pref*(sol.n_lev[l.u]*(1+occ)-BigFloat(sol.n_lev[l.l])*l.g_ratio*w*occ))
        end
    end
    @test length(terms)==39
    # Exercise the same post-cache stage correction as the residual.
    old = (E=copy(E),ir=(energy_lo=zeros(6),))
    w = (;En=copy(E),E_lo=zeros(6),Eθ=E,cr_trips=[q],Λ_line=zeros(6))
    old.E[g],old.ir.energy_lo[g] = prior,old_lo
    w.En[g],w.E_lo[g] = endpoint,end_lo
    @test (prior+endpoint)/2 == E[g]
    w.Λ_line[g] = q.H.Λ_bb_g[g]+q.He1.Λ_bb_g[g]+q.He2.Λ_bb_g[g]
    Titan.Residuals._correct_atomic_lines!(w,old,0.5)
    power = w.Λ_line[g]
    # Allow one rounding per sum, the line products and the tail update.
    @test abs(power-sum(terms)) <= (length(terms)+2)*eps()*sum(abs,terms)
end

@testset "Hot stellar interior He II / He I MG6 bands (g = 4..6) detailed balance" begin
    T = 223173.39
    E = [57.46, 1.519e5, 1.064e5, 9.512e5, 5.468e6, 1.209e7]
    prior, old_lo = 5.4679995e6, -1.25e-10
    endpoint, end_lo = 5.4680005e6, 2.50e-10
    stage = (BigFloat(prior) + old_lo + BigFloat(endpoint) + end_lo) / 2
    args = (T, 7.6e17, 1.0e11, 5.7e17, 1.0e11, 2.0e15, 7.4e16,
            E, 6, collect(Float64, Titan.Constants.DEFAULT_MG6_EDGES_EV))
    opt = (; dr = 2.0e11, N_col_H = 1.0e24, N_col_He1 = 1.0e25, N_col_He2 = 1.0e27,
           nc = 8.4e17, dmu_H = 0.01, dmu_He1 = 0.01, dmu_He2 = 0.02)
    r = Atoms.solve_cr_triplet(args...; opt...)
    q = solve_cr_triplet_summary(args...; opt..., track_line_slope = true, compensated_lines = true)
    g = 5
    kt = K_BOLTZ * T
    invroot = inv(sqrt(T))
    terms = BigFloat[]
    for (a, sol, col) in zip(r.models, (r.H, r.He1, r.He2), (opt.N_col_H, opt.N_col_He1, opt.N_col_He2))
        lo = a.lo_ev[g] * EV_ERG
        norm = inv(A_RAD * T^4 * Atoms.planck_frac_scaled(lo / kt, a.hi_ev[g] * EV_ERG / kt))
        for tp in a.twoph
            tp.g_mid == g || continue
            pref = tp.ΔE * tp.A2
            w = Atoms._exp_neg_safe(opt.nc * tp.dv_ub)
            rg = stage * norm
            boltz2 = Atoms._exp_neg_safe((tp.ΔE - 2 * lo) / kt)
            push!(terms, pref * (BigFloat(sol.n_lev[tp.u]) - BigFloat(sol.n_lev[tp.l]) * tp.g_ratio * w * rg * rg * boltz2))
        end
        for l in a.lines
            l.g_line == g || continue
            b = l.is_res ? Atoms._voigt_beta(col * (l.sigma0_T1 * invroot), l.av_T1 * invroot) : 1.0
            b > 0 || continue
            pref = l.ΔE * (b * l.Aul)
            w = Atoms._exp_neg_safe(opt.nc * l.dv_ub)
            occ = stage * norm * Atoms._exp_neg_safe((l.ΔE - lo) / kt) / (-expm1(-l.ΔE / kt))
            push!(terms, pref * (sol.n_lev[l.u] * (1 + occ) - BigFloat(sol.n_lev[l.l]) * l.g_ratio * w * occ))
        end
    end
    @test !isempty(terms)
    old = (E = copy(E), ir = (energy_lo = zeros(6),))
    w = (; En = copy(E), E_lo = zeros(6), Eθ = copy(E), cr_trips = [q], Λ_line = zeros(6))
    old.E[g], old.ir.energy_lo[g] = prior, old_lo
    w.En[g], w.E_lo[g] = endpoint, end_lo
    @test (prior + endpoint) / 2 == E[g]
    w.Λ_line[g] = q.H.Λ_bb_g[g] + q.He1.Λ_bb_g[g] + q.He2.Λ_bb_g[g]
    Titan.Residuals._correct_atomic_lines!(w, old, 0.5)
    power = w.Λ_line[g]
    @test abs(power - sum(terms)) <= (length(terms) + 4) * eps() * sum(abs, terms)
end

@testset "Explicit MG6 arithmetic and checkpoint compatibility" begin
    cfg = TitanConfig(solver=SolverConfig(correct_thermal_groups=true,compensated_atomic_lines=true),
                      radiation=RadiationConfig(compensated_exchange=true,transient_ir=true),
                      microphysics=MicrophysicsConfig(include_h2_ali=true,h2_tables_sha256=repeat("0",64)))
    @test !haskey(config_to_dict(TitanConfig())["solver"],"compensated_atomic_lines")
    @test validate_config(config_from_dict(config_to_dict(cfg)))==cfg
    for (section,key) in (("solver","correct_thermal_groups"),("radiation","compensated_exchange"))
        d = config_to_dict(cfg)
        d[section][key] = false
        @test_throws ArgumentError validate_config(config_from_dict(d))
    end
    d = config_to_dict(cfg)
    d["radiation"]["edges_ev"] = [0.8,11.2,13.6,24.6,54.4]
    @test_throws ArgumentError validate_config(config_from_dict(d))
end
end
