# Perturb a copy of the scalar EOS argument only. These are spacings of
# stored gas energy at fixed density and composition, not new solutions.
function energy_spacing(st,cfg,cols,k)
    H,He1,He2 = cols
    col(x) = x===nothing ? nothing : x[k]
    function energy(T)
        _,specific,_ = eval_eos(st.rho[k],T,cfg;Y_nuc=view(st.Y_nuc,:,k),
            x_chem=view(st.x_chem,:,k),E_g=view(st.E,:,k),dr=st.r[k+1]-st.r[k],
            N_col_H=col(H),N_col_He1=col(He1),N_col_He2=col(He2))
        specific
    end
    T = st.T[k]
    dm = st.rho[k]*Titan.MeshMotion.zone_volume(st.r[k],st.r[k+1],true)
    probe_spacing(energy,T,dm)
end

function probe_spacing(energy,T,dm)
    e = energy(T)
    # Sample a geometric sequence. Rounding can make this map
    # non-monotone, so this gives an upper bound on the first change.
    function probe(sign)
        count = 1
        while true
            trial = nextfloat(T,sign*count)
            jump = dm*(energy(trial)-e)
            isfinite(jump) && trial>0 || error("Invalid EOS probe")
            !iszero(jump) && return count,jump
            count = Base.checked_mul(count,2)
        end
    end
    nd,down = probe(-1)
    nu,up = probe(1)
    (;nd,down,nu,up,e)
end
