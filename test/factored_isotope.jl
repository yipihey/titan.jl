# Process-local test of the same nuclear species balance in different
# arithmetic. Keep the mass residual, mixing and reaction terms intact.
include("envelope_energy.jl")
include("fixed_reference.jl")
using Titan.Trbdf2: B_BDF

@inline history_y(yg,yn,mn,ms) = yg+(B_BDF*(mn/ms))*(yg-yn)
@inline function conservative_y(m,y,old,h,lo,hi,inflow,outflow,continuity)
    m*(y-old)/h + (outflow*(hi-old)-inflow*(lo-old)) + old*continuity
end

function change_method(mod,path,digest,marker,edits)
    file=joinpath(pkgdir(Titan),path)
    @assert Experiment.digest(file)==digest
    source=read(file,String)
    a=first(findfirst(marker,source))
    b=first(findnext("\nend\n",source,a))
    method=source[a:b+3]
    for (from,to) in edits
        @assert count(from,method)==1
        method=replace(method,from=>to)
    end
    Base.include_string(mod,method,file)
end

function install_factored()
    change_method(Titan.Trbdf2,"src/solver/StageHistory.jl",
        "e766f1aa6a2267a5e9f1c07600cb7ca57815c2266527ebf2fdde89a98d57ad9c",
        "function combine_bdf2_old(",[
        "mY = _cb(dm_g[k] * st_g.Y_nuc[i, k], dm_n[k] * st_n.Y_nuc[i, k])\n        Y_s[i, k] = mY / dm_s[k]" =>
        "Y_s[i,k] = Main.history_y(st_g.Y_nuc[i,k],st_n.Y_nuc[i,k],dm_n[k],dm_s[k])"])
    change_method(Titan.EnergyLedger,"src/hydro/EnergyLedger.jl",
        "cc2c733430ca93d38fb75ae089d22a46fae1c7e6119e5e7729d97ccf88c5a49c",
        "function _incoming_energy(",[
        "[_cb(mg*v[i],mn*u[i])/_cb(mg,mn) for i in eachindex(v)]" =>
        "field===:Y_nuc && return [Main.history_y(v[i],u[i],mn,_cb(mg,mn)) for i in eachindex(v)]\n        [_cb(mg*v[i],mn*u[i])/_cb(mg,mn) for i in eachindex(v)]"])
    change_method(Titan.Residuals,"src/hydro/ResidualAssembly.jl",
        "fec71132b27e1c045e33c4283cbfca4f8a4428c3e23863198ecca2c68fab03f7",
        "@noinline function _residual_core!(",[
        "(dmn[k] * Yn[i, k] - old.dm[k] * old.Y_nuc[i, k]) / dt +\n                              (dmdt[k + 1] * Yf_row[k + 1] - dmdt[k] * Yf_row[k])" =>
        "Main.conservative_y(dmn[k], Yn[i,k], old.Y_nuc[i,k], dt, Yf_row[k], Yf_row[k+1], dmdt[k], dmdt[k+1], R[off+L.id])"])
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    @assert Base.isprecompiled(Base.PkgId(Titan))
    arm,lit,root,out=ARGS
    @assert arm in ("factored","both")
    cfg=Titan.load_config(joinpath(root,"config.toml"))
    @assert cfg.microphysics.kinetics==:primordial_coupled && cfg.microphysics.eos==:free_energy
    @assert cfg.microphysics.include_deuterium && cfg.microphysics.include_nucnet
    @assert cfg.hydro.gravity==:newtonian && cfg.mesh.mode==:eulerian
    arm=="both" && define_reference(;install=true)
    install_factored()
    Base.invokelatest(refine_window,lit,root,out,244,245,45,[8];control=false,
                      radiation_budget=true,observe_step=record_gas)
end
