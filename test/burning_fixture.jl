# Historical burning states have no radiation remainders, line levels
# or density tails. Preserve their input grid, gas and controller.
const TYPED_BURNING_TRIALS = ("joint","joint_restored")

# The energy reference and isotope arithmetic are process-local. Install
# the same operators for an evolution or for measuring its residuals.
function burning_arithmetic(mode)
    mode in ("paired","restored","combined","joint_restored") || return
    define_reference(;install=true)
    install_factored()
    mode=="paired" || restore_error_reference()
end

function fixture(label,compatible; joint=false)
    (;st,cfg,bc) = Experiment.reference(label,-1.)
    @assert !cfg.hydro.compatible_gravity_work
    if compatible
        values = Titan.Config.config_to_dict(cfg)
        values["hydro"]["compatible_gravity_work"] = true
        if joint
            values["hydro"]["balanced_isotope_flux"] = true
            values["solver"]["isotope_projection"] = "underflow"
        end
        cfg = Titan.Config.config_from_dict(values)
    end
    (;st,cfg,bc)
end
