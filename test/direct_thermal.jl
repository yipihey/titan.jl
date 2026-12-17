# Process-local experiment. Keep the existing thermalized rows and add
# only separate gas rows that fail the very same dimensional gas test.
function direct_thermal_source()
    file=joinpath(pkgdir(Titan),"src/solver/ThermalClosure.jl")
    @assert Experiment.digest(file)=="8e0efd59af4eb7fd03f04ce775999258caee0338d82ed0072536bfc63a9dbcad"
    src=read(file,String)
    src=src[first(findfirst("function _correct_thermal_groups!",src)):end]
    marker = "trial = copy(st)"
    subset = "check.combined,nk.floor_mask"
    @assert count(marker,src)==count(subset,src)==1
    code = """
    trial = copy(st)
    selected = copy(check.combined)
    for k in 1:st.nz
        gas = before[:residual][(k-1)*L.neqn+L.it]
        energy = before[:dm][k]*before[:cs][k]^2
        selected[k] |= abs(gas)*dt>tol*energy
    end
    """
    file,replace(src,marker=>code,subset=>"selected,nk.floor_mask")
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    include("native_surface_window.jl")
    file,src=direct_thermal_source()
    Base.include_string(Titan.Trbdf2,src,file)
    Base.invokelatest(refine_window,ARGS...,244,245,45,[1,2,4,8];control=false)
end
