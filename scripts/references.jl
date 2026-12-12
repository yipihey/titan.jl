const LIBRARY = joinpath(@__DIR__,"..","test","fixtures","abn02")
function reference(label,rtol)
    entries = TOML.parsefile(joinpath(LIBRARY,"library.toml"))
    function checked(name)
        meta = entries[name]
        file = joinpath(LIBRARY,name*".h5")
        digest(file) == meta["sha256"] || error("Changed reference $name")
        s,c = load_checkpoint(file)
        s.step == meta["step"] || error("Wrong step in $name")
        check_layout(s,c)
        s,c
    end
    st,cfg = checked(label)
    cloud,_ = checked("cloud")
    p = Titan.ABN02.production(:eulerian)
    cloud.r == p.st.r || error("Input grid changed")
    # Historical implicit Eulerian rows have small nonzero residuals. A checksum
    # protects exact stored values. This independent check detects grid mixups.
    all(abs.(st.r .- cloud.r) .<= 1e-8 .* max.(cloud.r, cloud.r[2])) ||
        error("Inconsistent reference grid")
    (cloud.u[end],cloud.rho[end],cloud.T[end]) == (p.bc.u_outer,p.bc.rho_outer,p.bc.T_outer) ||
        error("Inflow changed")
    (;st,cfg=with_tolerance(cfg,rtol),bc=p.bc)
end
