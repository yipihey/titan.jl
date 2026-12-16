# The fixed-grid mixed closure is an isolated numerical experiment.
# The local change is driven by extra power through the faces during
# THIS quadrature interval. Any earlier angular error stays in the ledger.
include("ir_mixed_response.jl")

@inline function interval_increment(tau,ds,dr,scatter_error)
    # At a root, ds-dr+scatter_error = w(tau)*F. Use the scalar
    # unknown to expose that change to the pressure and absorption
    # equations before the face fluxes have been assembled.
    ir_difference_mean(tau,zero(ds),ds-dr+scatter_error)
end

function mixed_means!(mean_change,w,old,En,cfg,theta,input,out,seed,h,scatter)
    n=length(mean_change)
    factor=theta==0.5 ? 1+B_BDF : 1.
    shell(k)=w.dθ[k]*w.chi_m[1,k]*(w.rθ[k+1]-w.rθ[k])
    left=false
    for k in 1:n
        right=k<n && value(Titan.Residuals.flux_tie_weight(0.5*(shell(k)+shell(k+1)),
                    cfg.radiation.flux_tie_lo,cfg.radiation.flux_tie_hi))!=1
        if left || right
            tau=h*(w.dθ[k]*w.kap_E[1,k]+w.mol_ir[k][2])
            ds=factor*((En[1,k]-old.E[1,k])+(w.ir_lo[k]-old.ir.energy_lo[k]))
            dr=out.energy[k]-input.energy[k]
            err=h*scatter[k]*(seed[k]-out.average[k])
            mean_change[k]=interval_increment(tau,ds,dr,err)
        end
        left=right
    end
    mean_change
end

function mixed_endpoint(a)
    n=length(a.out.energy)
    shift=zeros(n)
    for k in 1:n
        extra(j)=a.transport[j]-a.out.power_c[j]
        change=extra(k+1)-extra(k)
        iszero(change) && continue
        tau=a.h*(a.χ[k]-a.scatter[k])
        tau>=0 || error("Negative true absorption depth in mixed interval")
        shift[k]=-a.h*change/a.out.grid.volume[k]*first(ray_weights(tau))
    end
    shift
end

# The normalized angular shape I/J is held fixed as in split_streaming!.
# Apply the same factor to both ends of every linear segment. Check the
# new total intensity before changing any piece. No positivity clipping.
function project_increment!(f,shift,bath)
    n=length(f.energy)
    length(shift)==n || throw(DimensionMismatch())
    all(iszero,shift) && return true
    ratio=zeros(n)
    for k in 1:n
        J=bath+f.energy[k]
        0<J<Inf && 0<J+shift[k]<Inf || return false
        ratio[k]=shift[k]/J
    end
    for write in (false,true)
        id=stop=0
        for j in 1:n, order in (n:-1:j,j:n), k in order
            id+=1
            start=stop+1
            stop=f.ends[id]
            iszero(ratio[k]) && continue
            for m in start:stop
                p=f.pieces[m]
                mean=p.mean+ratio[k]*(bath+p.mean)
                half=p.half*(1+ratio[k])
                isfinite(half) && abs(half)<=bath+mean<Inf || return false
                write && (f.pieces[m]=CT.Piece(p.stop,mean,half))
            end
        end
    end
    f.energy .+= shift
    true
end
