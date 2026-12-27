# Project each refined parent's discrete total energy, including binding.
# All operations are offline. Use the same dual masses as EnergyLedger.
using Titan.Constants: G_NEWTON
const Wide = Base.TwicePrecision{Float64}

function mechanical(st,j,bc)
    halo = bc.ext_halo===nothing ? 0. : halo_potential(bc.ext_halo,st.r[j])
    self = j==1 ? 0. : -G_NEWTON*st.m[j]/st.r[j]
    halo+self+0.5*st.u[j]^2+st.w[j]^2
end

function gas(st,k,T,cols,cfg)
    H,He1,He2 = map(v->v===nothing ? nothing : v[k],cols)
    _,u,_ = eval_eos(st.rho[k],T,cfg;Y_nuc=view(st.Y_nuc,:,k),x_chem=view(st.x_chem,:,k),
        E_g=view(st.E,:,k),dr=st.r[k+1]-st.r[k],N_col_H=H,N_col_He1=He1,N_col_He2=He2)
    u
end

function balance!(s,t,idx,cfg,bc)
    old,new = Rays.disk(s.r),Rays.disk(t.r)
    parent = state_lyman_cols(s,cfg)
    child = state_lyman_cols(t,cfg)
    f = Rays.field(new,t.ir_history)
    Rays.moments!(f,new)
    for k in 1:s.nz
        js = idx[k]:idx[k+1]-1
        length(js)>1 || continue
        # Preserve the parent mean and carry the angular variation about
        # that mean. The original mismatch of the two representations
        # stays constant within the parent. Do not reset the bath.
        mean = sum(new.volume[js].*f.energy[js])/sum(new.volume[js])
        for j in js
            value = Wide(s.E[1,k],s.E_lo[1,k]) + (f.energy[j]-mean)
            t.E[1,j],t.E_lo[1,j] = value.hi,value.lo
            t.E[1,j]>0 || error("Nonpositive IR energy")
        end
        # Temperature is the primitive recovered from the integral of
        # gas plus mechanical energy. Radiation is conserved separately.
        weights = new.volume[js]./sum(new.volume[js])
        ref = gas(s,k,s.T[k],parent,cfg)
        node(st,i) = 0.5*(mechanical(st,i,bc)+mechanical(st,i+1,bc))
        delta = sum(w*(node(t,j)-node(s,k)) for (w,j) in zip(weights,js))
        residual(T) = delta+sum(w*(gas(t,j,T,child,cfg)-ref) for (w,j) in zip(weights,js))
        lo = hi = s.T[k]
        left = right = residual(lo)
        # Bracket on the positive-temperature branch, then bisect to
        # adjacent representable temperatures without a solver tolerance.
        while left>0
            lo *= 0.5
            lo>0 || error("No lower temperature bracket")
            left = residual(lo)
        end
        while right<0
            hi *= 2
            isfinite(hi) || error("No upper temperature bracket")
            right = residual(hi)
        end
        while nextfloat(lo)<hi
            mid = lo+(hi-lo)/2
            value = residual(mid)
            isfinite(value) || error("Nonfinite parent energy")
            if value>0
                hi,right = mid,value
            else
                lo,left = mid,value
            end
        end
        isfinite(left) && isfinite(right) || error("Invalid energy bracket")
        t.T[js] .= abs(left)<=abs(right) ? lo : hi
    end
    t
end
