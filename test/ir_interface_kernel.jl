# Offline experiment on prescribed material. At a face apply +b to the
# outward rays entering the next shell and -b to the inward rays entering
# the previous shell. Both sides then transmit the same corrected power.

using Titan.Residuals: _ir_face_power, _face_tie, value
using LinearAlgebra: lu, cond
import Titan.TimeRays as IR

# Homogeneous response to a unit change on one interface. At the
# tangent the entire inward perturbation becomes the outward one.
function response(g,T,faces,rows=faces)
    m = last(rows)
    @assert m>=last(faces)
    M = zeros(eltype(T),m,m)
    for j in faces, i in 1:(j-1)*g.rings
        a = g.area[i]
        t = g.turn[i]
        x = -a*one(eltype(T))
        for k in j-1:-1:t
            x *= T[g.offset[i]+k]
            k>t && (M[k,j] -= x)
        end
        for k in t:m-1
            k==j && (x += a)
            x *= T[g.offset[i]+k]
            M[k+1,j] += x
        end
        M[j,j] += a
    end
    M[rows,faces]
end

# Response to paired changes of incident intensity. For a given ray
# the nearer face (towards the origin) sees the direct jump less the
# part that returns through the tangent. The interval between the two
# faces has the same transmission in either direction. Compute this
# difference *before* rounding the exponential near unity.
function reciprocal_response(g,depth,T,faces;allrows=false)
    n = length(g.volume)
    lastface = last(faces)
    m = allrows ? n+1 : lastface
    cols = zeros(Int,m)
    cols[faces] .= eachindex(faces)
    result = zeros(eltype(T),allrows ? m : length(faces),length(faces))
    for i in eachindex(g.turn)
        t = g.turn[i]
        τ = zero(eltype(T))
        for j in t+1:lastface
            τ += depth[g.offset[i]+j-1]
            cj = cols[j]
            !allrows && iszero(cj) && continue
            x = -g.area[i]*expm1(-2τ)
            for k in j:(iszero(cj) ? lastface : m)
                k>j && (x *= T[g.offset[i]+k-1])
                ck = cols[k]
                if cj!=0 && (allrows || ck!=0)
                    result[allrows ? k : ck,cj] += x
                end
                if k>j && ck!=0
                    result[allrows ? j : cj,ck] += x
                end
            end
        end
    end
    result
end

# Start afresh from the direct solution at each pressure iteration.
# Keep the pre-correction prediction and the achieved power distinct.
function apply_jumps(g,raw,power,T,W,b)
    trial = copy(raw)
    predicted = copy(power)
    n = length(g.volume)
    for i in eachindex(g.area)
        a = g.area[i]
        t = g.turn[i]
        x = zero(eltype(b))
        for k in n:-1:t
            l = g.offset[i]+k
            x -= b[k+1]
            trial[l,1],trial[l,3] = IR._store(raw[l,1],raw[l,3]+W[l]*x)
            x *= T[l]
            k>t && (predicted[k] -= a*x)
        end
        for k in t:n
            l = g.offset[i]+k
            if k>t
                predicted[k] += a*x
                x += b[k]
            end
            trial[l,2],trial[l,4] = IR._store(raw[l,2],raw[l,4]+W[l]*x)
            x *= T[l]
        end
        predicted[end] += a*x
    end
    trial,predicted
end

function match_power(w,geo,cfg,bath,χ::Vector{S},h,raw,dest;
                     fixed=nothing,audit=false,reciprocal=false) where S
    g = geo.disk
    n = length(χ)
    project(x) = S===Float64 ? value(x) : x
    f = view(w.f_edd,1,:)
    IR.factors!(f,geo,dest,bath)
    weights = [_face_tie(w,1,j,cfg.radiation) for j in 2:n]
    faces = [j for j in 2:n if value(weights[j-1])<1]
    area = cumsum(g.area)[g.rings:g.rings:end]
    target(j) = isnothing(fixed) ? project(_ir_face_power(w,j,f[j],weights[j-1],0.)) : fixed[j]
    b = zeros(S,n+1)
    pressure = 0.
    iterations = 0
    trial,predicted = raw,dest.power_c
    condition = 1.
    if !isempty(faces)
        depth = [(χ[k]+inv(h))*g.length[g.offset[i]+k] for i in eachindex(g.turn) for k in g.turn[i]:n]
        T = exp.(-depth)
        W = -expm1.(-depth) ./ depth
        norm = area[faces.-1]
        M = (reciprocal ? reciprocal_response(g,depth,T,faces) : response(g,T,faces)) ./ norm
        audit && (condition = cond(M))
        factor = lu(M)
        for iter in 1:8
            lab = target.(faces)
            b[faces] .= factor \ ((lab .- dest.power_c[faces]) ./ norm)
            trial,predicted = apply_jumps(g,raw,dest.power_c,T,W,b)
            field = IR.field(g,trial)
            IR.moments!(field,g)
            IR.factors!(f,geo,field,bath)
            iterations = iter
            pressure = maximum(abs.(target.(faces).-lab)./norm)
            # A stationary value may still have a nonstationary derivative.
            S===Float64 && iszero(pressure) && break
        end
    end
    lab = copy(predicted)
    mismatch = 0.
    for j in faces
        lab[j] = target(j)
        mismatch = max(mismatch,abs(lab[j]-predicted[j]-area[j-1]*b[j])/area[j-1])
    end
    (;trial,predicted,lab,b,condition,pressure,mismatch,iterations,faces)
end

# Reintegrate segment by segment, inserting jumps into the incoming
# intensity itself. This path does not use the response matrix, W or T.
function check_beams(g,history,h,bath,χ,q,b,trial;power=nothing)
    n = length(χ)
    defect = 0.
    incoming = Inf
    minimum_index = 0
    incoming_ray = zeros(n+1)
    minimum_exit = Inf
    for i in eachindex(g.turn)
        t = g.turn[i]
        x = 0.
        for d in 1:2
            cells = d==1 ? (n:-1:t) : (t:1:n)
            for k in cells
                l = g.offset[i]+k
                x += d==1 ? -b[k+1] : k>t ? b[k] : 0.
                if bath+x<incoming
                    incoming,minimum_index = bath+x,k
                end
                d==1 && (incoming_ray[k+1]=x)
                L = g.length[l]
                ex,_,source,m,lo = IR.reconstructed_segment(x,history[l,d],history[l,d+2],
                                                            q[k]*L,χ[k]*L,L/h,bath)
                x = ex*x+source
                minimum_exit = min(minimum_exit,bath+x)
                if d==2 && power!==nothing
                    power[k+1] += g.area[i]*(x-incoming_ray[k+1])
                end
                err = (trial[l,d]-m)+(trial[l,d+2]-lo)
                defect = max(defect,abs(err)/(bath+abs(m)))
            end
        end
    end
    stats = (;incoming,minimum_index,segment_error=defect)
    power===nothing ? stats : (;stats...,minimum_exit)
end
