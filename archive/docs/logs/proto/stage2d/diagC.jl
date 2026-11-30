# Stage 2d (c): the diagB state (zie1 S16 restart, hook at the first matgen, LRESPTEST=<this file>): χ, nlo_base, n2_lte, τ (outside in) with the n2_lte fix; evaluate only.
using Printf
mat = Main.LRESP_MAT; TX = Main.TX; PM = Main.PM; TF = Main.TF; G2 = PM.G2O; CN = PM.CNn
dc = TX.context(); dbase = dc.base; ngrs = dc.ngrs; ngre = dc.ngre; dn = dbase[:, 3]; tn = dbase[:, 5]
println("DIAGC ngrs ", ngrs, " ngre ", ngre, " ZONE0 ", TX.ZONE0[])
let τ = 0.0, nbad = 0, first = 0
    for k in ngre:-1:ngrs+1
        (dn[k] > 0 && tn[k] > 0) || continue
        TX.ZONE[] = k; χ = TX.material_opac(mat, dn[k], tn[k])[1]
        (isfinite(χ) && χ > 0) || (nbad += 1; first == 0 && (first = k))
        τ += χ * dn[k] * (dbase[k+1, 1] - dbase[k, 1])
        k - ngrs <= 28 && k - ngrs in (1, 2, 3, 4, 5, 6, 10, 15, 20, 22, 24, 25, 26) && @printf("DIAGC k %3d rho %.4g T %.4g chi(ZONE=k) %.5g tau %.5g\n", k, dn[k], tn[k], χ, τ)
    end
    @printf("DIAGC tau at the centre %.6g ; non-finite/non-positive chi zones: %d (first %d)\n", τ, nbad, first)
end
for (ρ, T) in ((31.32, 1.142e8), (7.451, 1.385e8), (22.9, 9.95e7))
    nH = ρ / CN.μH(); EQ_ = PM.EQ
    y = EQ_.composition(ρ, min(T, 1e6)); xp = y[1]; xh2 = y[3]; n1e = nH * max(1 - xp - 2xh2, 0.0)
    z1, z2 = EQ_.composition_he(ρ, min(T, 1e6)); nee2 = nH * (xp + z1 + 2z2); nHee2 = nH * max(PM.PC.yHe - z1 - z2, 0.0)
    n2g = G2.n2_lte(T, n1e, nee2, n1e + nHee2 + nH * xh2)
    b = try PM.nlo_base(ρ, T) catch e; sprint(showerror, e) end
    @printf("DIAGC rho %.4g T %.4g n_e %.4g | n2_lte %.4g (finite %s) | nlo_base %s\n", ρ, T, nee2, n2g, isfinite(n2g), string(b))
end
println("DIAGC nlo_base NaN scan, T = 1.142e8: ", [(ρ, any(isnan, PM.nlo_base(ρ, 1.142e8))) for ρ in (2.0, 10.0, 20.0, 31.32)])
println("DIAGC nlo_base NaN scan, rho = 31.32: ", [(T, any(isnan, PM.nlo_base(31.32, T))) for T in (1e6, 1e7, 1e8, 1.4e8)])
