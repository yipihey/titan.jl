# Independent alternative for prescribed-source accuracy tests.
# Infer a common time derivative from adjacent means on a ray.
include("ir_history_shape.jl")

function fit_sweep!(out,old,g,χ,q,h,boundary)
    n = length(χ)
    fill!(out.power_c,0.)
    fill!(out.change,0.)
    top = 0
    for j in 1:n
        top += n-j+1
        I = upwind = boundary
        length_factor = 0.
        for (side,order,src,lo,dest,tail) in
                ((1,n:-1:j,old.inward,old.in_lo,out.inward,out.in_lo),
                 (2,j:n,old.outward,old.out_lo,out.outward,out.out_lo))
            for k in order
                idx = top-(n-k)
                L = g.length[idx]
                x,y,Q = χ[k]*L,L/h,q[k]*L
                w,v,_ = ray_weights(x)
                M = src[idx]+lo[idx]
                e = exp(-x)
                # Given mean M and integrated emission B, the incident
                # intensity is (M-vB)/w and the exit is e M/w + H B.
                H = x<0.5 ? (w-v)/w : (w-e)/(x*w)
                # Match the incident value to the preceding exit when
                # both cells have the same unknown temporal derivative.
                rate = (w*upwind+v*Q-M)/(L*v+w*length_factor)
                B = Q-L*rate
                # For a physical old mean, bound only the reconstructed
                # slope by nonnegative endpoint intensities. Negative
                # extrapolated histories have no positive reconstruction.
                if M>=0
                    B = clamp(B,-e*M/(w*H),M/v)
                end
                upwind = e*M/w+H*Q
                length_factor = L*H
                if side==1
                    out.outward[idx] = I
                end
                # Exact implicit integral for matched emission plus the
                # constant mismatch. All test intensities include the bath.
                t,_,s,m,low = segment_update(I,M,0.,B,x,y,0.)
                wa,va,_ = ray_weights(x+y)
                I = t*I+s+wa*(Q-B)
                m += va*(Q-B)
                side==2 && (out.power_c[k+1] += g.area[j]*(I-out.outward[idx]))
                dest[idx],tail[idx] = m,low
                out.change[k] += g.area[j]*L*(m-M+low)
            end
        end
    end
    out.change ./= g.volume
    Rays.moments!(out,g)
    out
end

comparison_sweeps() = ((:constant,Rays.advance!),(:shape,shaped(0.)),(:fit,fit_sweep!))
