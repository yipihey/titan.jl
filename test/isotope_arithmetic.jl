# Pinned, process-local isotope transport experiments.
include("fixed_reference.jl")
using Titan.Trbdf2: B_BDF

@inline history_y(yg,yn,mn,ms) = yg+(B_BDF*(mn/ms))*(yg-yn)
@inline function conservative_y(m,y,old,h,lo,hi,inflow,outflow,continuity)
    m*(y-old)/h + (outflow*(hi-old)-inflow*(lo-old)) + old*continuity
end

function change_method(mod,path,digest,marker,edits)
    file=joinpath(pkgdir(Titan),path)
    @assert Experiment.digest(file) in digest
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

# A constant reference offset in gas storage must not alter the
# radiation weighting of a comparison at the same physical state.
function restore_error_reference()
    path="src/solver/ErrorControl.jl"
    digest=Experiment.digest(joinpath(pkgdir(Titan),path))
    peak="36e1e37fc1bc526a26291c82f0a31cba4ae91a1e83066fa6e52e83fc69c275c9"
    change_method(Titan.Trbdf2,path,
        ("bedefb4152c51647b76c2739b2e91a11be1f28a67743d8b10f8d54f33be0742b",peak),
        digest==peak ? "function error_peak(" : "function estimate_error(",[
            "ρk * eint_z[k]" =>
            "ρk * (eint_z[k] + Main.E0_H*cfg.microphysics.x_primordial/Main.Titan.Constants.M_H)"])
end

function install_factored(extra=Pair{String,String}[])
    change_method(Titan.Trbdf2,"src/solver/StageHistory.jl",
        ("e766f1aa6a2267a5e9f1c07600cb7ca57815c2266527ebf2fdde89a98d57ad9c",
         "2cca552356fee6f669b83715c5f86ca70e42a7e5aa85b659338a67835c1c98c8",
         "db4ef1cad8edc74e40c4fc2620980c2f39b8effb3fca84b0cd42dd89bea266d2",
         "f94603b27e9202829900da8aa4684c101544c008a8c7047e9111cb93f36a0b7a"),
        "function combine_bdf2_old(",[
        "mY = _cb(dm_g[k] * st_g.Y_nuc[i, k], dm_n[k] * st_n.Y_nuc[i, k])\n        Y_s[i, k] = mY / dm_s[k]" =>
        "Y_s[i,k] = Main.history_y(st_g.Y_nuc[i,k],st_n.Y_nuc[i,k],dm_n[k],dm_s[k])"])
    change_method(Titan.EnergyLedger,"src/hydro/EnergyLedger.jl",
        ("cc2c733430ca93d38fb75ae089d22a46fae1c7e6119e5e7729d97ccf88c5a49c",
         "246543d32c813c5b2aa0ec106e6619b5b4a6282235c06e255a48cf48cec57100",
         "fc261c7ae90e4170bf577d51aef47129d299cd60f9cefb4c4b74a125a3cb9c10"),
        "function _incoming_energy(",[
        "[_cb(mg*v[i],mn*u[i])/_cb(mg,mn) for i in eachindex(v)]" =>
        "field===:Y_nuc && return [Main.history_y(v[i],u[i],mn,_cb(mg,mn)) for i in eachindex(v)]\n        [_cb(mg*v[i],mn*u[i])/_cb(mg,mn) for i in eachindex(v)]"])
    change_method(Titan.Residuals,"src/hydro/ResidualAssembly.jl",
        ("fec71132b27e1c045e33c4283cbfca4f8a4428c3e23863198ecca2c68fab03f7",
         "245683830694da8c96c02b5450115f652057c8de850836299760430803280905",
         "ab99813c5e85e0c77ba8e10ca8a8fe4ff95ccf799107ad8219a04f8ed4df6f50",
         "7e488dfb5af5743429208859c5c1d89c7e7f5e25f86445a7d41f5ae661f24c3e",
         "051b0994a0d74d8a4554285b327b4200132e6e5794343c6853544112e46d6dbf"),
        "@noinline function _residual_core!(",[
        "(dmn[k] * Yn[i, k] - old.dm[k] * old.Y_nuc[i, k]) / dt +\n                              (dmdt[k + 1] * Yf_row[k + 1] - dmdt[k] * Yf_row[k])" =>
        "Main.conservative_y(dmn[k], Yn[i,k], old.Y_nuc[i,k], dt, Yf_row[k], Yf_row[k+1], dmdt[k], dmdt[k+1], R[off+L.id])",
        extra...])
end
