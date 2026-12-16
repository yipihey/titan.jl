# Isolated comparison. Load with -L before ir_mixed_trial.jl. Preserve
# the pinned mixed solver for the reference and all non-IR equations.
@assert basename(PROGRAM_FILE)=="ir_mixed_trial.jl" && length(ARGS)==7
include("ir_integral_row.jl")

function trial_read(path::String,cfg,initial,contract)
    # Include the actual parent and both experimental sources in the
    # output contract. This branch cannot enter a reference continuation.
    state=invoke(trial_read,NTuple{4,Any},path,cfg,initial,contract)
    for name in ("ir_integral_trial.jl","ir_integral_row.jl")
        contract["methods"][name]=Experiment.digest(joinpath(@__DIR__,name))
    end
    contract["integral_parent"]=Experiment.digest(joinpath(path,"stream.h5"))
    state
end

# Reuse the exact mixed transport sweep. Return its final source and
# input to the energy equation without adding mutable shared scratch.
function integral_sweep_source()
    src=pinned("ir_mixed_trial.jl","a251d328fb9a7544c570b95a8f8221bca7ced7296fe590b0e343c00c42abb35a")
    sweep=src[first(findfirst("function trial_sweep!",src)):first(findfirst("function adjust_history",src))-1]
    amend(sweep,"function trial_sweep!"=>"function integral_sweep!",
          "    out.power_c\nend"=>"""
            absorption=w.dθ .* view(w.kap_E,1,:) .+ getindex.(w.mol_ir,2)
            (;power=out.power_c,input,out,h,scatter,absorption,seed)
        end""")
end

function load_fragment(name::String,src)
    if name=="stream_mixed_probe.jl"
        Base.include_string(Main,integral_sweep_source(),@__FILE__)
        # Save the direct opacity evaluation alongside the integrated
        # residual, even when the two differ substantially.
        src=amend(src,
            "Main.trial_sweep!"=>"Main.integral_sweep!",
            "Base.include_string(Titan.Residuals,replace(rows,"=>"""
            rows=Main.amend(rows,
                "ir_power = if old.ir !== nothing"=>"ir_data = if old.ir !== nothing",
                "if lrad\\n        _sink!(diag_out, :chi_m"=> "ir_power = isnothing(ir_data) ? nothing : ir_data.power\\n    if lrad\\n        _sink!(diag_out, :chi_m")
            Base.include_string(Titan.Residuals,replace(rows,""",
            "energy=>exchange*energy"=>"""energy=>exchange*energy*Main.integral_update""",
            "(;transport=copy(transport_c))"=>"(;transport=copy(transport_c),direct=diag_out[:direct_ir])")
    elseif name=="cloud_ir_coupled.jl"
        src=amend(src,":ray,:defect,:pass)"=>":ray,:defect,:pass,:direct)")
    end
    invoke(load_fragment,Tuple{Any,Any},name,src)
end

const integral_update="""

    if g==1 && ir_power!==nothing
        if diag_out!==nothing
            k==1 && (diag_out[:direct_ir]=zeros(T,nz))
            diag_out[:direct_ir][k]=R[off+ie]
        end
        if k<=length(sc.rad_therm) && sc.rad_therm[k]
            R[off+ie]=Main.integral_balance(ir_data,transport_c,storage,dt,k)
        end
    end
"""
