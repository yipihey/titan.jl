# A single frequency interval in velocity units works for every transition.
# α and η below are integrated over velocity, not over frequency.
function _coefficients(model,T,T_cmb,emission_chi=nothing; spectral=false)
    nt,n = length(model.transitions),length(T)
    B = spectral ? nothing : [_planck_Bnu(tr.ν,t) for tr in model.transitions, t in T]
    bg = [_planck_Bnu(tr.ν,T_cmb) for tr in model.transitions]
    (;B,bg,emission_chi,α=zeros(nt,n),η=zeros(nt,n))
end

function _update_lines!(coeff,model,pops,nH2)
    @inbounds for k in eachindex(nH2)
        scale = H_PLANCK*C_LIGHT/(4π)*nH2[k]
        for (i,tr) in enumerate(model.transitions)
            coeff.α[i,k] = scale*(pops[tr.l,k]*tr.Blu - pops[tr.u,k]*tr.Bul)
            coeff.η[i,k] = scale*pops[tr.u,k]*tr.Aul
        end
    end
end

# Move away from zero in optical depth. When x and d have the same
# sign, the two terms in q(x) - exp(-x)*q(d) have that sign too.
@inline function _attenuation_change(x,d,e,q,w)
    # Once positive transmission has rounded to zero, both terms
    # involving weights of the added depth vanish. Keep the original
    # order of the remaining ratio and product, including signed zero.
    if e isa Float64 && e == 0.0 && d isa Float64 && isfinite(d) && d > 0.0
        return -e, -d/(x+d)*q
    end
    _,qd,wd = _weights(d)
    difference = abs(x) < 1 ? x*(q-w) : q-e
    -e*(d*qd), -d/(x+d)*(difference+e*d*wd)
end

# w(t)-w(c) with t=c+a. Subtract t*w(t)=1-q(t) and its continuum
# counterpart, dividing by the larger depth. For two small depths,
# evaluate the divided difference of the same series by Horner's rule.
@inline function _mean_change(a,c,t,w,wc,dq)
    # Both Horner tails before the -1/6 coefficient have magnitude
    # < 1/16. Here each correction is < 2^-58, less than half the
    # spacing of 1/6. Preserve the final product even for tiny lines.
    if t isa Float64 && c isa Float64 && max(abs(t),abs(c)) <= _UNIT_ROUNDING
        return a*_W_SERIES[2]
    end
    if max(abs(t),abs(c)) < _THIN_DEPTH
        p,dd = last(_W_SERIES),0.0
        @inbounds for i in length(_W_SERIES)-1:-1:1
            dd = muladd(c,dd,p)
            p = muladd(t,p,_W_SERIES[i])
        end
        return a*dd
    end
    abs(t) > abs(c) ? (-dq-a*wc)/t : (-dq-a*w)/c
end

# Propagate excess above the continuum solution. The incident excess D
# has its own ray history. Compute changes in transmission and its mean
# without subtracting intensities, even when the line has negative depth.
@inline function _excess(D,Ic,S,a,j,c,e,q,w,ec,qc,wc)
    a == 0 && return e*D + q*j, q*D + w*j
    t = a+c
    if signbit(c) != signbit(t)
        # The two depths straddle zero, so q(t)-q(c) is well conditioned
        # in terms of w. Scale the exponential by the larger transmission.
        de = a > 0 ? ec*expm1(-a) : -e*expm1(a)
        dq = c*wc-t*w
    elseif signbit(a) == signbit(c)
        de,dq = _attenuation_change(c,a,ec,qc,wc)
    else
        loss,mean_loss = _attenuation_change(t,-a,e,q,w)
        de,dq = -loss,-mean_loss
    end
    # S is continuum emissivity times path length. Reference the smaller
    # intensity for absorption. For an amplifying medium or zero extinction,
    # use the incident continuum directly and never divide by extinction.
    if S >= c*Ic
        dw = _mean_change(a,c,t,w,wc,dq)
        return e*D + q*(j-a*Ic) + dq*(S-c*Ic), q*D + w*(j-a*Ic) + dw*(S-c*Ic)
    end
    B = S/c
    e*D + de*(Ic-B) + q*(j-a*B), q*D + dq*(Ic-B) + w*(j-a*B)
end

# Fast specialization of `_excess` when `_opaque_profile` holds (`c >= 746.0` and `a + c >= 746.0`,
# so `e === 0.0`, `ec === 0.0`, `signbit(c) == signbit(t) == false`, and `max(t, c) >= 746.0 >> _THIN_DEPTH`).
# Bitwise `===` identical to `_excess(D, Ic, S, a, j, c, 0.0, q, w, 0.0, qc, wc)`.
@inline function _excess_opaque(D,Ic,S,a,j,c,q,w,qc,wc)
    a == 0 && return 0.0*D + q*j, q*D + w*j
    isfinite(a) || return _excess(D,Ic,S,a,j,c,0.0,q,w,0.0,qc,wc)
    t = a+c
    if !signbit(a)
        de = -0.0
        dq = -a/(c+a)*qc
    else
        de = 0.0
        dq = -a/(t-a)*q
    end
    if S >= c*Ic
        dw = abs(t) > abs(c) ? (-dq-a*wc)/t : (-dq-a*w)/c
        return 0.0*D + q*(j-a*Ic) + dq*(S-c*Ic), q*D + w*(j-a*Ic) + dw*(S-c*Ic)
    end
    B = S/c
    0.0*D + de*(Ic-B) + q*(j-a*B), q*D + dq*(Ic-B) + w*(j-a*B)
end

"""Prescribed continuum at each transition and shell, in cm⁻¹ and erg cm⁻³ s⁻¹ sr⁻¹ Hz⁻¹."""
struct SpectralContinuum
    χ::Matrix{Float64}
    jν::Matrix{Float64}
end

# Outside this shell's profile the continuum still acts on the incident
# line excess. Keep the original order of the two diagnostic sums.
@inline function _wings!(I,D,i,bins,weights,c,S,ec,qc,power,absorption,diagnostics)
    if c != 0 || S != 0
        @inbounds for b in bins
            I[b,i] = I[b,i]*ec + S*qc
            if diagnostics
                absorption += weights[b]*(qc*D[b,i])
                D[b,i] *= ec
                power += weights[b]*D[b,i]
            end
        end
    elseif diagnostics
        @inbounds for b in bins
            power += weights[b]*D[b,i]
        end
    end
    power,absorption
end

# For a fixed transition α and continuum depth c are constant across
# velocity bins. The Gaussian is nonnegative, so the signed total depth
# lies between c and α*maxpath+c, including gain and cancellation.
# Test both endpoints with the same product ordering as the bin loop.
@inline _unit_profile(α,c,maxpath) = c isa Float64 && α isa Float64 &&
    maxpath isa Float64 && abs(c) <= _UNIT_ROUNDING &&
    abs(α*maxpath+c) <= _UNIT_ROUNDING

# The Gaussian and path length are nonnegative. For either sign of α,
# rounded total depths are monotone between c and α*maxpath+c. If
# both endpoints round to c, the continuum weights already apply in
# every bin. Keep the signed line depth for the source and excess.
@inline _continuum_profile(α,c,maxpath) = c isa Float64 && α isa Float64 &&
    maxpath isa Float64 && isfinite(c) && α*maxpath+c == c

# At 746 = ceil(1075 log(2)), exp(-t) is below half the smallest
# Float64 subnormal and expm1(-t) rounds to -1. The two mean weights
# remain finite. Test both endpoints to include lines with gain.
@inline _opaque_profile(α,c,maxpath) = c isa Float64 && α isa Float64 &&
    maxpath isa Float64 && c >= 746.0 && α*maxpath+c >= 746.0

# Only J_eff and β_eff enter the population solve. Compute the other
# two moments with the final populations on the diagnostic pass.
@inline function _bins!(I,D,i,lo,hi,profile,weights,ds,α,η,c,S,ec,qc,wc,base,power,absorption,
                        ::Val{diagnostics},::Val{mode},unit_beta) where {diagnostics,mode}
    unit = mode === :unit
    J = L = beta = Je = 0.0
    @inbounds for b in lo:hi
        ϕ = profile[b]
        Δv = weights[b]
        a = α*(ϕ*ds)
        j = η*(ϕ*ds)
        e,q,w = mode === :variable ? _weights(a+c) :
                mode === :thin ? _thin_weights(a+c) :
                mode === :opaque ? _opaque_weights(a+c) : (ec,qc,wc)
        incident = I[b,i]
        I[b,i] = incident*e + (j+S)*q
        external = incident*q + S*w
        avg = external + j*w
        wt = Δv*ϕ
        diagnostics && (J += wt*avg)
        if a > 0
            diagnostics && (L += wt*(a*w))
            unit || (beta += wt*(q+c*w))
            Je += wt*external
        else
            # No positive local opacity to split off. Use ordinary
            # Lambda iteration for this part of the profile.
            unit || (beta += wt)
            Je += wt*avg
        end
        if diagnostics
            Dout,Davg = mode === :opaque ?
                _excess_opaque(D[b,i],base,S,a,j,c,q,w,qc,wc) :
                _excess(D[b,i],base,S,a,j,c,e,q,w,ec,qc,wc)
            D[b,i] = Dout
            power += Δv*Dout
            absorption += Δv*Davg
        end
    end
    J,L,unit ? unit_beta : beta,Je,power,absorption
end

# The ALI iterations and the final luminosity sweep have different inner
# loops. Specialize on this choice once per ray leg.
function _leg!(ws,ray,grid,coeff,χc,volume,model,profile,I,D,Ic,leg,diagnostics::Bool,
               spans=nothing,tr_range::AbstractUnitRange{Int}=1:length(model.transitions),
               Λ_cont_out::AbstractVector{Float64}=ws.Λ_cont,
               lum_out::AbstractVector{Float64}=ws.luminosity,
               d_span::UnitRange{Int}=1:0)
    # Construct literal tags at the call sites. Passing Val(diagnostics)
    # here boxes the ray and grid arguments for dynamic dispatch.
    if diagnostics
        return _leg!(ws,ray,grid,coeff,χc,volume,model,profile,I,D,Ic,leg,Val(true),spans,tr_range,Λ_cont_out,lum_out,d_span)
    else
        return _leg!(ws,ray,grid,coeff,χc,volume,model,profile,I,D,Ic,leg,Val(false),spans,tr_range,Λ_cont_out,lum_out,d_span)
    end
end

# One leg of a projected annulus. At a given transition the incident
# continuum and the line-free solution are flat across its narrow band.
function _leg!(ws,ray,grid,coeff,χc,volume,model,profile,I,D,Ic,leg,::Val{diagnostics},spans,
               tr_range::AbstractUnitRange{Int}=1:length(model.transitions),
               Λ_cont_out::AbstractVector{Float64}=ws.Λ_cont,
               lum_out::AbstractVector{Float64}=ws.luminosity,
               d_span::UnitRange{Int}=1:0) where diagnostics
    n = ws.nz
    inward = leg == -1
    previous = 1:0
    @inbounds for k in (inward ? (n:-1:ray.first) : (ray.first:n))
        # Entering the cloud, bins outside the envelope have only seen
        # continuum. Leaving it, population moments only need bins that
        # can still hit a line (`p_span = spans[k]`), while the diagnostic
        # sweep also carries any active nonzero line excess `d_span`
        # (which resets to `lo:hi` whenever an opaque shell has `ec == 0`
        # across all transitions in `tr_range`).
        p_span = spans === nothing ? eachindex(grid.v) : spans[k]
        active = if spans === nothing || !diagnostics || inward
            p_span
        elseif isempty(d_span)
            p_span
        elseif isempty(p_span)
            d_span
        else
            min(first(p_span), first(d_span)):max(last(p_span), last(d_span))
        end
        if spans !== nothing && inward && active != previous
            for i in tr_range
                if isempty(previous)
                    fill!(view(I,active,i),Ic[i])
                else
                    fill!(view(I,first(active):first(previous)-1,i),Ic[i])
                    fill!(view(I,last(previous)+1:last(active),i),Ic[i])
                end
            end
            previous = active
        end
        ds = ray.path[k]
        fraction = ray.area*ds/volume[k]
        if !(χc isa SpectralContinuum)
            c = χc[k]*ds
            ec,qc,wc = _weights(c)
            emission = coeff.emission_chi === nothing ? c : coeff.emission_chi[k]*ds
        end
        # One profile for all transitions, including their Doppler shifts.
        # The shifted Gaussian has contiguous support inside `p_span`.
        lo,hi = last(active)+1,last(active)
        unit_beta = peak = 0.0
        for b in p_span
            x = (grid.v[b]-leg*ray.shift[k])/grid.widths[k]
            profile[b] = abs(x) < _PROFILE_WIDTHS ? exp(-x*x)/(sqrt(π)*grid.widths[k]) : 0.0
            if profile[b] != 0
                peak = max(peak,profile[b])
                if !diagnostics
                    # In the unit case q = 1 and |c*w| ≤ eps()/8, so
                    # q+c*w rounds to 1. Both opacity branches add
                    # the same term in the same order for every line.
                    unit_beta += grid.weights[b]*profile[b]
                end
                lo = min(lo,b)
                hi = b
            end
        end
        maxpath = peak*ds
        all_ec_zero = diagnostics && (spans !== nothing)
        for i in tr_range
            tr = model.transitions[i]
            α,η = coeff.α[i,k],coeff.η[i,k]
            if χc isa SpectralContinuum
                c = χc.χ[i,k]*ds
                ec,qc,wc = _weights(c)
                S = χc.jν[i,k]*ds
            else
                S = emission*coeff.B[i,k]
            end
            if all_ec_zero && !(c != 0.0 && ec == 0.0)
                all_ec_zero = false
            end
            base = Ic[i]
            absorption = power = 0.0
            power,absorption = _wings!(I,D,i,first(active):lo-1,grid.weights,c,S,ec,qc,power,absorption,diagnostics)
            # Keep the mode literal in each branch so Julia specializes the
            # inner loop (avoiding >16-arg tuple splat allocation). Only population sweeps can skip the excess terms.
            J,L,beta,Je,power,absorption = if !diagnostics && _unit_profile(α,c,maxpath)
                _bins!(I,D,i,lo,hi,profile,grid.weights,ds,α,η,c,S,ec,qc,wc,base,power,absorption,Val(diagnostics),Val(:unit),unit_beta)
            elseif _continuum_profile(α,c,maxpath)
                _bins!(I,D,i,lo,hi,profile,grid.weights,ds,α,η,c,S,ec,qc,wc,base,power,absorption,Val(diagnostics),Val(:continuum),unit_beta)
            elseif _opaque_profile(α,c,maxpath)
                _bins!(I,D,i,lo,hi,profile,grid.weights,ds,α,η,c,S,ec,qc,wc,base,power,absorption,Val(diagnostics),Val(:opaque),unit_beta)
            elseif max(abs(c),abs(α*maxpath+c)) < _THIN_DEPTH
                _bins!(I,D,i,lo,hi,profile,grid.weights,ds,α,η,c,S,ec,qc,wc,base,power,absorption,Val(diagnostics),Val(:thin),unit_beta)
            else
                _bins!(I,D,i,lo,hi,profile,grid.weights,ds,α,η,c,S,ec,qc,wc,base,power,absorption,Val(diagnostics),Val(:variable),unit_beta)
            end
            power,absorption = _wings!(I,D,i,hi+1:last(active),grid.weights,c,S,ec,qc,power,absorption,diagnostics)
            ws.β_eff[i,k] += fraction*beta
            ws.J_eff[i,k] += fraction*Je
            if diagnostics || (inward && spans !== nothing)
                Ic[i] = ec*base + S*qc
            end
            if diagnostics
                ws.Jbar[i,k] += fraction*J
                ws.Lstar[i,k] += fraction*L
                # 4π directions, projected area of the annulus and dν/dv.
                scale = 4π*ray.area*(tr.ν/C_LIGHT)
                Λ_cont_out[k] += scale*c*absorption/volume[k]
                # No ray crosses the inner face of its tangent shell. That
                # chord turns inside the shell and cancels in the flux sum.
                if !inward
                    lum_out[k+1] += scale*power
                elseif k > ray.first
                    lum_out[k] -= scale*power
                end
            end
        end
        if diagnostics && spans !== nothing
            if all_ec_zero
                d_span = lo <= hi ? (lo:hi) : (1:0)
            elseif lo <= hi
                d_span = isempty(d_span) ? (lo:hi) : (min(first(d_span), lo):max(last(d_span), hi))
            end
        end
    end
    return d_span
end

# A bin outside every profile on both legs sees only continuum. Its
# incident excess starts at zero and stays zero, so it contributes to
# neither the line moments nor the excess energy sums. Keep the whole
# interval between extremes, including gaps and local continuum wings.
# Expand from both ends of the sorted grid using the exact arithmetic
# of the profile test. Computing shift ± 6*width can round differently.
# Save the envelope for shells k through the surface, on both legs.
# It can only grow as k decreases. The innermost entry covers the ray.
function _ray_bins(ray,grid,spans=nothing)
    lo,hi = lastindex(grid.v)+1,firstindex(grid.v)-1
    for k in length(grid.widths):-1:ray.first
        shift = abs(ray.shift[k])
        width = grid.widths[k]
        while lo>firstindex(grid.v) && (grid.v[lo-1]+shift)/width > -_PROFILE_WIDTHS
            lo -= 1
        end
        while hi<lastindex(grid.v) && (grid.v[hi+1]-shift)/width < _PROFILE_WIDTHS
            hi += 1
        end
        spans === nothing || (spans[k] = lo:hi)
    end
    lo:hi
end

@noinline function _formal_chunk_nodiag!(ws,coeff,model,rays,grid,χc,volume,I,D,Ic_all,i1::Int,i2::Int)
    i1 <= i2 || return nothing
    tr_range = i1:i2
    profile = Vector{Float64}(undef,length(grid.v))
    spans = Vector{UnitRange{Int}}(undef,ws.nz)
    for ray in rays
        active = _ray_bins(ray,grid,spans)
        isempty(active) && continue
        @inbounds for i in tr_range
            Ic_all[i] = coeff.bg[i]
        end
        for leg in (-1,1)
            _leg!(ws,ray,grid,coeff,χc,volume,model,profile,I,D,Ic_all,leg,Val(false),spans,tr_range)
        end
    end
    return nothing
end

@noinline function _formal_chunk_diag!(ws,coeff,model,rays,grid,χc,volume,I,D,Ic_all,
                                       Λ_cont_part::Matrix{Float64},lum_part::Matrix{Float64},
                                       tid::Int,i1::Int,i2::Int)
    i1 <= i2 || return nothing
    tr_range = i1:i2
    profile = Vector{Float64}(undef,length(grid.v))
    spans = Vector{UnitRange{Int}}(undef,ws.nz)
    Λc_w = view(Λ_cont_part,:,tid)
    lum_w = view(lum_part,:,tid)
    for ray in rays
        active = _ray_bins(ray,grid,spans)
        isempty(active) && continue
        @inbounds for i in tr_range
            Ic_all[i] = coeff.bg[i]
            fill!(view(D,active,i),0.0)
        end
        d_span = 1:0
        for leg in (-1,1)
            d_span = _leg!(ws,ray,grid,coeff,χc,volume,model,profile,I,D,Ic_all,leg,Val(true),spans,tr_range,Λc_w,lum_w,d_span)
        end
    end
    return nothing
end

function _formal!(ws,coeff,model,rays,grid,χc,volume,scratch,diagnostics)
    for x in (ws.β_eff,ws.J_eff)
        fill!(x,0.0)
    end
    if diagnostics
        fill!(ws.Jbar,0.0)
        fill!(ws.Lstar,0.0)
        fill!(ws.Λ_cont,0.0)
        fill!(ws.luminosity,0.0)
    end
    (;I,D,Ic,profile) = scratch
    nt = length(model.transitions)
    if Threads.nthreads() > 1 && nt >= 16
        nw = min(nt, Threads.nthreads())
        blk = nt >= 16 * nw ? max(16, round(Int, nt / (nw * 16)) * 16) : cld(nt, nw)
        if !diagnostics
            titan_pfor(nw) do tid
                i1 = (tid - 1) * blk + 1
                i2 = tid == nw ? nt : min(nt, tid * blk)
                _formal_chunk_nodiag!(ws,coeff,model,rays,grid,χc,volume,I,D,Ic,i1,i2)
            end
        else
            Λ_cont_part = zeros(ws.nz, nw)
            lum_part = zeros(ws.nz + 1, nw)
            titan_pfor(nw) do tid
                i1 = (tid - 1) * blk + 1
                i2 = tid == nw ? nt : min(nt, tid * blk)
                _formal_chunk_diag!(ws,coeff,model,rays,grid,χc,volume,I,D,Ic,Λ_cont_part,lum_part,tid,i1,i2)
            end
            @inbounds for tid in 1:nw
                for k in 1:ws.nz
                    ws.Λ_cont[k] += Λ_cont_part[k, tid]
                end
                for j in 1:(ws.nz + 1)
                    ws.luminosity[j] += lum_part[j, tid]
                end
            end
        end
    else
        spans = Vector{UnitRange{Int}}(undef,ws.nz)
        for ray in rays
            active = _ray_bins(ray,grid,spans)
            isempty(active) && continue
            copyto!(Ic,coeff.bg)
            if diagnostics
                fill!(view(D,active,:),0.0)
            end
            d_span = 1:0
            for leg in (-1,1)
                d_span = _leg!(ws,ray,grid,coeff,χc,volume,model,profile,I,D,Ic,leg,diagnostics,spans,1:nt,ws.Λ_cont,ws.luminosity,d_span)
            end
        end
    end
    (!diagnostics || all(isfinite,ws.Jbar)) && all(isfinite,ws.J_eff) && all(isfinite,ws.β_eff) ||
        error("Nonfinite H₂ intensity or diagonal response")
end
