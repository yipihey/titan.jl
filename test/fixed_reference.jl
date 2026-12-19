# Diagnostic only. Never load this file from the simulation driver.
using Titan.FreeEnergyEOS: E0_H

# Apply a constant specific energy offset only to this coupled Newtonian
# problem. The EOS neutral option by itself would also subtract a variable
# abundance-dependent term, changing the response to nuclear burning.
function reference_method(source,name;install)
    a=first(findfirst("function $name(",source))
    b=first(findnext("\nend\n",source,a))
    method=source[a:b+3]
    marker="cs = sqrt(max((5.0 / 3.0) * p / rho, zero(p / rho)))"
    @assert count("u, p = eos_nonlte_dens(",method)==2 && count(marker,method)==1
    code=replace(method,"n_n = nn_c,"=>"n_n = nn_c, neutral_reference=true,")
    @assert count("neutral_reference=true",code)==2
    delta="""
    @assert has_nuc && inc_D && cfg.hydro.gravity===:newtonian
    # Account for the original nonnegative H and D complements even
    # in a Newton trial outside the simplex. Their excess vanishes
    # for nonnegative complements. Preserve the original AD policy.
    h=one(xDp)-x_chem[I_HP]-x_chem[I_H2]-doh_c*xHD
    d0=one(xDp)-xDp-xHD
    extraH=Main.Titan.PrimordialNet._compl_nn(h,straight_through)-h
    extraD=Main.Titan.PrimordialNet._compl_nn(d0,straight_through)-d0
    dx=(NUC_AA[I_P]*Y_nuc[I_P]-cfg.microphysics.x_primordial)+NUC_AA[I_D]*Y_nuc[I_D]
    u += Main.E0_H/M_H*(dx+X_c*(doh_c+extraH+doh_c*extraD))
    """
    code=replace(code,marker=>delta*marker)
    install ? code : replace(code,"function $name("=>"function _fixed_zero_probe(")
end

function define_reference(;install=false)
    file=joinpath(pkgdir(Titan),"src/hydro/Residuals.jl")
    @assert Experiment.digest(file) in ("45fa558b8aa3b8a812ea7cb7bf402efc5d496474893c2893b22d0950162807e6",
                                         "ea8e879dc680e604e686217d4d2d5dbfc45a69804d3c11c586374f3de9dfb6b2",
                                         "ffdd58f65137874f1b56e0aa07d536d81db1af0858b4477e21b69b771ca41a6b",
                                         "26f064bd87bf19b58197aef4f48ccc4caef2af3ce2e23f9e12ecd9af3982ec96",
                                         "31859f2fec22ec109ad00b51ce366bbbb071019ab2c350aff613350acc7646c1")
    source=read(file,String)
    names=install ? ("_eval_eos_cr","_eval_eos_cr_thermo") : ("_eval_eos_cr",)
    for name in names
        Base.include_string(Titan.Residuals,reference_method(source,name;install),file)
    end
end
