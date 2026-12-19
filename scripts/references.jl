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
    # These fixtures prescribed the last initial cell as their inflow.
    # Compare that state with the original recipe and keep the archived
    # values, even when new production runs sample the outer face.
    (cloud.u[end],cloud.rho[end],cloud.T[end]) == (p.st.u[end],p.st.rho[end],p.st.T[end]) ||
        error("Historical inflow changed")
    names = fieldnames(BoundarySpec)
    data = NamedTuple{names}(map(k->getfield(p.bc,k),names))
    bc = BoundarySpec(;data...,u_outer=cloud.u[end],rho_outer=cloud.rho[end],T_outer=cloud.T[end])
    (;st,cfg=with_tolerance(cfg,rtol),bc)
end
