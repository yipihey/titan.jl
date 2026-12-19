# One replay process. No changes to solver checkouts or checkpoints.
include("ir_interface_kernel.jl")

function install_interface()
    path = joinpath(pkgdir(Titan),"src/hydro/ResidualAssembly.jl")
    # The atomic solver adds the line slope to the material diagnostics.
    # Its two IR methods are identical to the Run 100 methods.
    supported = ("7e488dfb5af5743429208859c5c1d89c7e7f5e25f86445a7d41f5ae661f24c3e",
                 "06fbaf6cf12b5bf13a78d07d359762111a05490e7a4ec07f773ceb2fbbc220ad",
                 "051b0994a0d74d8a4554285b327b4200132e6e5794343c6853544112e46d6dbf")
    _,advance = pinned_method(path,"_ir_advance!";supported)
    _,finish = pinned_method(path,"_ir_history!";supported)
    marker = "match = _match_ir!(w,stage.grid,out,exits,bath,h,χ,edge,cfg)"
    @assert count(marker,advance)==1
    advance = replace(advance,marker=>"""
        @assert iszero(value(edge)) && cfg.radiation.reconstruct_ir
        match = Main.match_power(w,stage.grid,cfg,bath,χ,h,trial,out)
        copyto!(trial,match.trial)
        copyto!(out.power_c,match.predicted)
        TimeRays.moments!(out,grid)
    """)
    # IR powers remain the incident predictions in the mixed face
    # residual. The trial history already carries the matched powers.
    finish = first(split(finish,"    match = get(sink")) * """
        match = sink[:ir_match]
        tol = max(sink[:ir_bath],maximum(abs,out.energy))*length(out.energy)*eps()
        valid = max(match.pressure,match.mismatch) <= tol
        sink[:ir_shift] = valid ? zero(out.energy) : nothing
    end
    """
    Base.include_string(Titan.Residuals,advance*"\n"*finish,path)
end
