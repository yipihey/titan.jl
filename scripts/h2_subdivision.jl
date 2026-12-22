# Subdivide each shell for the transfer integral only. Preserve piecewise
# constant temperature, composition and density and linear face velocities.
function split_faces(x,n)
    n == 1 && return copy(x)
    sub = Float64[]
    for k in 1:length(x)-1
        append!(sub,range(x[k],x[k+1];length=n+1)[1:n])
    end
    push!(sub,last(x))
end
