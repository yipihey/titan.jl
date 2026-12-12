# Inspect weights at the original state without a Newton update.
using Titan
include(joinpath(dirname(pathof(Titan)),"../scripts/experiment.jl"))
p = Experiment.reference("massive",-1.0)
L = EqLayout(p.cfg)
w = Titan.NewtonKrylov._row_weights(p.st,L,1e-8)
println("zone,xHp,xH2,hydrogen_ion_weight")
for j in (1,12,15,42,84)
    println(join((j,p.st.x_chem[1,j],p.st.x_chem[2,j],w[(j-1)*L.neqn+L.ix0+1]),","))
end
