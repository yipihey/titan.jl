# Measure individual group residuals and the bolometric sum separately.
include("background_balance.jl")

function groups(edges; n=32, v=-1e5, τ=1e-8)
    (;st,R,L,E,radius) = radiation_rows(n,τ,v,true;edges)
    A = 4π*radius^2
    scale = -(4/3)*v*E
    energies = [sum(R[idx_E(L,g):L.neqn:n*L.neqn])/(A*scale) for g in 1:st.ngroups]
    fluxes = [maximum(abs(R[(j-1)*L.neqn+idx_F(L,g)]*C_LIGHT/(4π*st.r[j]^2*scale))
                      for j in 2:n) for g in 1:st.ngroups]
    outer = [R[n*L.neqn+idx_F(L,g)]/scale for g in 1:st.ngroups]
    (;energies,fluxes,outer)
end

function group_report()
    println("layout,group,energy,interior_max,outer")
    for (layout,edges) in (("grey",Float64[]),("production",RadiationConfig().edges_ev),
                           ("thermal",[0.002,0.01,0.02,0.03,0.05]))
        (;energies,fluxes,outer) = groups(edges)
        for g in eachindex(energies)
            println(join((layout,g,energies[g],fluxes[g],outer[g]),','))
        end
        println(join((layout,"combined",sum(energies),maximum(fluxes),sum(outer)),','))
    end
end
abspath(PROGRAM_FILE)==(@__FILE__) && group_report()
