# Historical burning states have no radiation remainders, line levels
# or density tails. Preserve their input grid, gas and controller.
function fixture(label,compatible)
    (;st,cfg,bc) = Experiment.reference(label,-1.)
    @assert !cfg.hydro.compatible_gravity_work
    if compatible
        values = Titan.Config.config_to_dict(cfg)
        values["hydro"]["compatible_gravity_work"] = true
        cfg = Titan.Config.config_from_dict(values)
    end
    (;st,cfg,bc)
end
