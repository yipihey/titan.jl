# Offline limiting cases. No new parcel equation or managed run option.
# Each invocation starts from an archival checkpoint in a fresh process.
abspath(PROGRAM_FILE)==(@__FILE__) || error("Use a separate Julia process")
include("refine_cloud_step.jl")
include("verified_cloud.jl")
include("cloud_gas_rows.jl")

const zone_sha = "987d480e605a9a64bebb5c7d9a35a6e2bdf9610ac144ac8534be50881bd07557"

function install_limit(root,arm)
    arm in ("control","response","ambient","both") || error("Unknown limit")
    function change(name,from,to;prefix="",occurrences=1)
        file,src = source_function(root,"hydro/ZoneResponse.jl",name;supported=(zone_sha,))
        count(from,src)==occurrences || error("Unrecognized implementation")
        Base.include_string(Titan.Residuals,prefix*replace(src,from=>to),file)
    end
    if arm in ("response","both")
        # Gas pressure sets the turnover frequency and the derivative.
        # lrad remains true in the kinetic and EOS calls.
        change("_zone_conv_thermo_lresp_core","include_rad = lrad","include_rad = false";occurrences=2)
    end
    if arm in ("ambient","both")
        change("_eval_tdc_block!",
            "Pambient_z[k] = lrad ? pθ[k] + first(_radiation_moments(f_edd, Eθ, k)) : pθ[k]",
            "Pambient_z[k] = pθ[k]";prefix="@noinline ")
    end
end

function replay(lit,root,pin,out,arm,k,face,bins,limit)
    verify_cloud_inputs(root,pin,k-1,k)
    tables = replay_tables(lit,root)
    mkdir(out)
    Experiment.toml(joinpath(out,"probe.toml"),Dict("arm"=>arm,"step"=>k,"face"=>face,
        "zone_sha256"=>zone_sha,"prefix_sha256"=>Experiment.digest(pin),"bins"=>bins))
    install_limit(root,arm)
    # A smaller explicit budget can reproduce a stopped prefix.
    Base.invokelatest(refine_cloud_step,tables,root,joinpath(out,"trial"),k,bins;
        sensitivity_limit=limit,shells=true,momentum_face=face,save_substeps=true)
    verify_cloud_inputs(root,pin,k-1,k)
end
length(ARGS)>=9 || error("Expected TABLES RUN PIN NEW_OUT ARM STEP INNER_ZONE LIMIT BINS...")
replay(ARGS[1:5]...,parse(Int,ARGS[6]),parse(Int,ARGS[7]),parse.(Int,ARGS[9:end]),parse(Int,ARGS[8]))
