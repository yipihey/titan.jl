# Change only the chosen reverse rate, in both the abundance and density
# forms, including the differentiated residual. Never alter the package,
# the saved state, the binding energies or any physics switch on disk.
function hd_probe(model)
    file = joinpath(pkgdir(Titan),"src","kinetics","PrimordialNet.jl")
    sha = Experiment.digest(file)
    # The arithmetic trial loads a separate project with unchanged
    # reaction coefficients. It needs no in-memory rate replacement.
    if model == "product"
        sha == "a0253d219338f3dcaab984f94c4ef81cdd41cced84d77edf7d0f149579c52044" ||
            error("Expected the direct reverse-product trial")
        return sha
    end
    sha == "ec89d2ce032b537a55c57b0aa834c3dc4d82cd5241a73dd2ee7bffc2518322ed" ||
        error("Unexpected chemistry source")
    model == "control" && return sha
    source = read(file,String)
    start = first(findfirst("function primordial_rhs(",source))
    stop = last(findnext("\nend\n",source,start))
    body = source[start:stop]
    if model == "association"
        # K_HD = K_H2 k55/k54 for neutral collisional dissociation alone.
        # Leave the H⁻ and photon inverses unchanged to isolate this pair.
        old = "_xexp(lnK_HD, "
        new = "_xexp(eqk.lnK_H2 + log(hd_k55(T)/hd_k54(T)), "
    elseif model == "reverse"
        old = "hd_k55(T) * "
        new = "(hd_k54(T) * exp((D0_H2_ERG - D0_HD_ERG)/kT)) * "
    else
        error("Unknown probe")
    end
    count(old,body) == 2 || error("Expected two rate expressions")
    Base.include_string(Titan.PrimordialNet,replace(body,old=>new),"hd_probe_"*model)
    sha
end
