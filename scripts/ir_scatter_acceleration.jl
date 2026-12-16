# Only a preconditioner for the isotropic source. No approximate intensities
# enter the angular history, pressure or face powers.
#
# For a perturbation switched on at the start of an interval, a transparent
# infinite uniform medium gives a mean response h/2. In the steady limit
# the same response per unit source approaches 1/chi. The shifted formal
# operator chi + 2/h matches these limits. Use it on the signed correction
# with zero incoming radiation, independently of the accepted old profile.
function scatter_response!(response,g,chi,h,source)
    fill!(response,zero(eltype(response)))
    n=length(response)
    top=0
    for j in 1:n
        top+=n-j+1
        incoming=zero(eltype(response))
        for order in (n:-1:j,j:n), k in order
            len=g.length[top-(n-k)]
            a=chi[k]+2/h
            incoming,mean=Rays.segment(incoming,source[k]/a,a*len)
            response[k]+=g.area[j]*len*mean
        end
    end
    response ./= g.volume
end

# A mismatch of isotropic sources sigma*r deposits h*sigma*r in the
# interval energy ledger. Normalize by the local positive angular energy,
# including the incoming bath, before taking the worst shell.
function scatter_defect(r,scatter,h,bath,energy)
    maximum(eachindex(r)) do k
        total=bath+value(energy[k])
        total>0 || error("Nonpositive total IR energy")
        h*value(scatter[k])*abs(value(r[k]))/total
    end
end

# Approximate (I - Lambda*sigma)\r by iteration. An inaccurate response
# costs another full time-dependent sweep. The inner solve cannot accept
# an interval. Fall back to ordinary source iteration if it does not
# contract or would produce a negative scattering intensity.
function scatter_prediction(g,chi,h,bath,scatter,seed,out,tol,limit)
    r=out.average.-seed
    step=copy(r)
    response=similar(step)
    source=similar(step)
    previous=scatter_defect(r,scatter,h,bath,out.energy)
    for i in 1:limit
        @. source=scatter*step
        scatter_response!(response,g,chi,h,source)
        @. source=r+response-step
        remaining=scatter_defect(source,scatter,h,bath,out.energy)
        if remaining<=tol
            predicted=out.average.+response
            all(x->value(x)>=-bath,predicted) && return predicted,i
            return copy(out.average),i
        end
        remaining<previous || return copy(out.average),i
        previous=remaining
        @. step=r+response
    end
    copy(out.average),limit
end
