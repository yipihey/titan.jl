include("experiment.jl")
using Titan
using Titan.StellarDiagnostics: surfaces
using Printf

function compare(left,right)
    a,b = Experiment.restore(left), Experiment.restore(right)
    @printf("times [s] %.17g %.17g\n",a.st.time,b.st.time)
    a.st.time == b.st.time || error("Compare at matching physical times. Set --until for each run.")
    println("same config = ",a.cfg == b.cfg)
    println("same boundaries = ",Experiment.boundary_dict(a.bc) == Experiment.boundary_dict(b.bc))
    println("identical state and controller = ",isequal(a.st,b.st))
    summary(p) = (;rho_c=p.st.rho[1], T_c=p.st.T[1], surfaces(p.st,p.cfg)...)
    x,y = summary(a),summary(b)
    println("quantity                 left            right           right-left")
    for k in keys(x)
        @printf("%-24s %.8g %.8g %+.8g\n",string(k),Float64(x[k]),Float64(y[k]),Float64(y[k])-Float64(x[k]))
    end
    if a.st.r == b.st.r
        for field in (:rho,:u,:T,:E,:F,:w,:Y_nuc,:x_chem)
            v,w=getfield(a.st,field),getfield(b.st,field)
            size(v)==size(w) && println("max abs Δ",field," = ",maximum(abs,v.-w;init=0.0))
        end
    end
end
compare(ARGS...)
