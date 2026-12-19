# Experimental coupled replay for the pinned Run 102 solver only.
include("formation_controller.jl")
include("isotope_arithmetic.jl")
include("line_rate_candidate.jl")

function install_trial()
    install_products()
    change_method(Titan.Residuals,"src/hydro/ResidualAssembly.jl",
        ("06fbaf6cf12b5bf13a78d07d359762111a05490e7a4ec07f773ceb2fbbc220ad",),
        "@noinline function _residual_core!(",[tail_edit()])
    # After the mandatory gas check try one additional guarded
    # correction. A failed optional attempt leaves the state intact.
    extra = """
    check = nk.step_check
    if check !== nothing
        lines.thermal_trials += 1
        polish = _correct_thermal_groups!(st,coupled,nk,cfg,bc,L,dt,θ,sink,status,check)
        if polish !== nothing
            sink,status = polish
            lines.thermal_accepted += 1
        end
    end
    """
    observe_lines(before_refresh=extra)
    install_error_trace()
end

if abspath(PROGRAM_FILE)==@__FILE__
    install_trial()
    Base.invokelatest(refine_controller,ARGS...;experiment=true)
end
