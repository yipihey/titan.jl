# Offline sensitivity only. Extend the binding-volume prescription in
# the trace rates to a common potential at finite ion concentrations.
include("test_common_potential.jl")
include("dissolution_constants.jl")

function dissolved_material(x,cols,prior,ref,model,y)
    r=material(x,cols,prior,ref,model,y,dissolved_constants(model,y))
    d=r.d
    nc=d.ne+d.nH+d.nH2+d.nHe+d.nHep+d.nD+d.nHD
    # Homogeneous in number densities of degree two, linear in T.
    # Thus P_extra = f_extra and U_extra = 0 at fixed composition.
    direct=dissolution(r.T,nc,r.ions.nHm,r.ions.nH2p)
    (;r...,pressure=r.pressure+direct,direct)
end

dissolved_potential(r,ref,model)=reaction_potential(r,ref,model;excess=dissolution)

if abspath(PROGRAM_FILE)==(@__FILE__)
    if length(ARGS)==4
        consistency(ARGS...;response=dissolved_material,potential=dissolved_potential,
                    diagnostics=r->(;r.direct))
    elseif length(ARGS)==3
        derivatives(ARGS...;response=dissolved_material)
    else
        error("Expected SERIES LEVELS [HOT_CSV OUT_DIRECTORY | RESULTS_CSV]")
    end
end
