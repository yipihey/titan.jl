# One sparse de-excitation table per collider. Units before taking natural
# logs are K and cm³/s. Indices refer to the energy-sorted H2Model.
struct H2CollisionTable
    logT::Vector{Float64}
    pairs::Vector{Tuple{Int,Int}}
    logk::Matrix{Float64}  # pair × temperature

    function H2CollisionTable(T, pairs, rates)
        length(T) >= 2 && all(>(0),diff(T)) && all(x -> 0 < x < Inf,T) ||
            throw(ArgumentError("Expected increasing positive collider temperatures"))
        !isempty(pairs) && allunique(pairs) && all(p -> p[1] > p[2] > 0,pairs) ||
            throw(ArgumentError("Expected distinct downward transitions"))
        size(rates) == (length(pairs),length(T)) && all(x -> 0 < x < Inf,rates) ||
            throw(ArgumentError("Expected positive rates at every tabulated temperature"))
        new(log.(T),pairs,log.(rates))
    end
end

struct H2Tables
    model::H2Model
    collisions::NamedTuple{(:H,:He,:Hp,:H2o,:H2p),NTuple{5,H2CollisionTable}}
    source_sha256::String
end
H2Tables(model,collisions) = H2Tables(model,collisions,"")

# Reproduce v1's log-log interpolation, holding the endpoint coefficients
# outside the measured grid. Detailed balance still uses the gas temperature.
function _add_collider!(Q, table, logT, density)
    iszero(density) && return
    t = table.logT
    # Search on the primal value. At a knot use the right derivative,
    # including zero slope at the upper end where the table is held.
    v = pval(logT)
    x = v < first(t) ? first(t) : v >= last(t) ? last(t) : logT
    i = min(searchsortedlast(t,pval(x)),length(t)-1)
    w = (x-t[i])/(t[i+1]-t[i])
    for (j,(u,l)) in enumerate(table.pairs)
        Q[u,l] += density * exp((1-w)*table.logk[j,i] + w*table.logk[j,i+1])
    end
end

"""Overwrite Q with downward rates [s⁻¹] at gas T [K] and number densities [cm⁻³]."""
function downward!(Q,tables::H2Tables,T,nH,nH2,nHe,nHp,xo)
    n = length(tables.model.levels)
    size(Q) == (n,n) || throw(DimensionMismatch("Collision matrix and level set differ"))
    0 < pval(T) < Inf && all(x -> 0 <= pval(x) < Inf,(nH,nH2,nHe,nHp)) && 0 <= pval(xo) <= 1 ||
        throw(ArgumentError("Invalid H₂ collider state"))
    fill!(Q,0.0)
    for (table,density) in zip(values(tables.collisions),(nH,nHe,nHp,xo*nH2,(1-xo)*nH2))
        _add_collider!(Q,table,log(T),density)
    end
    Q
end
