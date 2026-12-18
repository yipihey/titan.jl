# Nonuniform-grid analogue of the harmonic van Leer reconstruction.
# Source cell k, downstream neighbour d, upstream neighbour u.
using ForwardDiff: value
@inline function graded_face(q,r,rc,v,j,n)
    direction = value(v)>=0 ? 1 : -1
    k = direction==1 ? j-1 : j
    (k==1 || k==n) && return q[k]
    d,u = k+direction,k-direction
    upstream = (q[k]-q[u])/(rc[k]-rc[u])
    downstream = (q[d]-q[k])/(rc[d]-rc[k])
    a,b = value(upstream),value(downstream)
    ((a>0 && b>0) || (a<0 && b<0)) || return q[k]
    # Multiply both weights by a common scale by taking the ratio
    # of the smaller to the larger. Avoid forming a product of slopes.
    left = r[j]-rc[k]
    right = rc[d]-r[j]
    if abs(a)<=abs(b)
        x,y = left*(upstream/downstream),right
    else
        x,y = left,right*(downstream/upstream)
    end
    # Both have the same sign. Evaluate from the nearer endpoint in
    # abundance to retain a small complement when x/(x+y) rounds to 1.
    delta = q[d]-q[k]
    abs(value(x))<=abs(value(y)) ? q[k]+delta*(x/(x+y)) : q[d]-delta*(y/(x+y))
end

function install_graded(all_fields)
    if all_fields
        file = joinpath(pkgdir(Titan),"src/hydro/MeshMotion.jl")
        @assert Experiment.digest(file)=="c8c448e93b4d3c3820349f835054d8587006d8178cb5b812cbdc2c2e1ec170b4"
        Base.include_string(Titan.MeshMotion,
            "@inline vanleer_face(q,r,rc,v,j::Int,n::Int) = Main.graded_face(q,r,rc,v,j,n)",file)
    else
        change_method(Titan.Residuals,"src/hydro/ResidualAssembly.jl",
            ("ab99813c5e85e0c77ba8e10ca8a8fe4ff95ccf799107ad8219a04f8ed4df6f50",),
            "@noinline function _residual_core!(",[
                "vanleer_face(Ys_row, rθ, rcθ, ur[j], j, nz)" =>
                "Main.graded_face(Ys_row, rθ, rcθ, ur[j], j, nz)"])
    end
end
