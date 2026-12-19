# Observe a pinned residual in a separate replay process.
include("isotope_arithmetic.jl")

function observe_energy(;extra=Pair{String,String}[])
    # All powers are positive into the gas. Capture temporaries that are
    # overwritten before residual! returns, retaining the original rows.
    pre = """
    if diag_out !== nothing
        diag_out[:central] = Vector{NamedTuple}(undef,nz)
        diag_out[:gain] = zeros(ng,nz)
        diag_out[:transport] = zeros(ng,nz)
    end
    """
    row = """
    if diag_out !== nothing
        diag_out[:central][k] = (;pressure=-pθ[k]*(Aθ[k+1]*uθ[k+1]-Aθ[k]*uθ[k]),
              visc=-av_heat[k],kinetic=-e_kin_t,kin_adv=-e_kin_adv,history=-old.kstar[k]/dt,
              convection=-conv_div,conduction=-cond_div,turbulent=turb_xch,
              nuclear=src_nuc,neutrinos=-src_nu)
    end
    """
    gravity = "if cfg.hydro.compatible_gravity_work\n        bc.outer_kind"
    before = "diag_out===nothing || (diag_out[:prior] = copy(R[L.it:neqn:nz*neqn]))\n    "
    after = """
    if diag_out !== nothing
        diag_out[:post] = copy(R[L.it:neqn:nz*neqn])
        diag_out[:gravity] = diag_out[:prior] .- diag_out[:post]
    end
    """
    rad = """
    if diag_out !== nothing
        diag_out[:gain][g,k] = xch_g
        diag_out[:transport][g,k] = -rad_tr_g
    end
    """
    tags = ("# 6e. COMPATIBLE", "if line_loss !== nothing", gravity, "# 6f. MULTIGROUP",
            "R[off + ie] = rad_tr_g + xch_g")
    change_method(Titan.Residuals,"src/hydro/ResidualAssembly.jl",
        ("7e488dfb5af5743429208859c5c1d89c7e7f5e25f86445a7d41f5ae661f24c3e",
         "06fbaf6cf12b5bf13a78d07d359762111a05490e7a4ec07f773ceb2fbbc220ad",
         "051b0994a0d74d8a4554285b327b4200132e6e5794343c6853544112e46d6dbf"),
        "@noinline function _residual_core!(", vcat([tag=>code*tag for (tag,code) in
            zip(tags,(pre,row,before,after,rad))],extra))
end
