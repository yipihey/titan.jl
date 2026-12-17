# Common offline H₂ predictor. The caller supplies history from one stage only.
using Titan.H2Lines: H2MaterialField
using LinearAlgebra: svd

function accelerated(f,r,history)
    # Columns are differences from the current residual. Choose affine
    # coefficients minimizing the Euclidean norm of the signed thermal defect.
    # A direction below roundoff at matrix scale cannot be resolved.
    D = reduce(hcat,[d-r for (_,d) in history])
    U,S,V = svd(D)
    minimum(S)>maximum(size(D))*eps(Float64)*maximum(S) || return nothing
    weights = -(V*((U'*r)./S))
    all(isfinite,weights) || return nothing
    beta,J = copy(f.β),copy(f.J)
    base = f.absorbed ./ f.ρ
    absorbed = copy(base)
    for ((prev,_),a) in zip(history,weights)
        @. beta += a*(prev.β-f.β)
        @. J += a*(prev.J-f.J)
        @. absorbed += a*(prev.absorbed/prev.ρ-base)
    end
    absorbed .*= f.ρ
    all(x->0<=x<Inf,beta) && all(x->0<=x<Inf,J) && all(isfinite,absorbed) || return nothing
    H2MaterialField(f.tables,beta,J,f.ortho,f.ρ,absorbed)
end

function history_field!(past,depth,field,defect,small,remaining)
    # Reserve one gas solve with the unmodified field after any prediction.
    proposal = field
    method = :fresh
    if !small && !isempty(past) && remaining>=2
        if length(past)>=2
            candidate = accelerated(field,defect,past)
            if candidate!==nothing
                method = :anderson
                proposal = candidate
            end
        end
        if proposal===field
            p,d = last(past)
            weight = Titan.Trbdf2._line_secant_weight(defect,d)
            proposal = Titan.Trbdf2._line_prediction(field,p,weight)
            method = proposal===field ? :fresh : :secant
        end
    end
    push!(past,(field,defect))
    length(past)>depth && popfirst!(past)
    proposal,method
end
