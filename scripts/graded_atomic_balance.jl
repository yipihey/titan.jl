# Conditional H I equilibrium in the archived atomic model, offline only.
include("graded_reference.jl")
using Printf: @sprintf

function atomic_probe(st,cfg,cols,k,T_ratio,rho_ratio)
    (;rho,T,d) = reference_composition(st,cfg,k)
    x = copy(st.x_chem[:,k])
    hp = x[R.I_HP]
    free = (d.nH+d.nHp)/d.nH_tot
    H,He1,He2 = map(c->isnothing(c) ? nothing : c[k],cols)
    function imbalance(h,t,r)
        x[R.I_HP] = h
        _,_,_,a = R._eval_eos_cr(r,t,cfg;Y_nuc=view(st.Y_nuc,:,k),x_chem=x,
            E_g=view(st.E,:,k),dr=st.r[k+1]-st.r[k],
            N_col_H=H,N_col_He1=He1,N_col_He2=He2)
        f = a.H.S_eff*(free-h)
        b = a.H.α_eff_ne*h
        0 < min(f,b) && isfinite(f+b) || error("Invalid atomic rates")
        (f-b)/(f+b)
    end
    function root(t,r)
        # Avoid zero-electron and zero-neutral limits. Require an interior
        # crossing and stop when there is no intermediate binary64 value.
        lo,hi = hp/2,(hp+free)/2
        imbalance(lo,t,r)>0>imbalance(hi,t,r) || error("Unbracketed balance")
        while nextfloat(lo)<hi
            mid = (lo+hi)/2
            if imbalance(mid,t,r)>0
                lo = mid
            else
                hi = mid
            end
        end
        hi
    end
    actual = imbalance(hp,T,rho)
    balance = root(T,rho)
    swapped_T = root(T*T_ratio,rho)
    swapped_rho = root(T,rho*rho_ratio)
    both = root(T*T_ratio,rho*rho_ratio)
    (;hp,actual,balance,swapped_T,swapped_rho,both)
end

function atomic_balance(lit,root,data,out)
    replay_tables(lit,root)
    cfg = Titan.load_config(joinpath(root,"config.toml"))
    initial,_ = load_checkpoint(joinpath(root,"ck","ck_000000000.h5"))
    nz = initial.nz
    n = Dict(137=>2,209=>4)[nz]
    ispath(out) && error("Choose a fresh file")
    lines = readlines(joinpath(data,"inner_heat.csv"))
    rows = [Dict(zip(split(first(lines),','),split(line,','))) for line in lines[2:end]]
    for target in (1e22,1.4e22,2e22), band in (1,9)
        sample(z) = only(x for x in rows if x["match"]=="central" && parse(Int,x["nz"])==z &&
            parse(Float64,x["target"])==target && parse(Int,x["band"])==band)
        a,b = sample(nz),sample(nz==137 ? 209 : 137)
        ratio(key) = parse(Float64,b[key])/parse(Float64,a[key])
        T_ratio,rho_ratio = ratio("T"),ratio("nH")
        for side in ("left","right")
            step = parse(Int,a[side])
            path = joinpath(root,"ck",@sprintf("ck_%09d.h5",step))
            st,c = load_checkpoint(path)
            c==cfg && st.step==step && st.r==initial.r || error("Different input")
            cols = state_lyman_cols(st,cfg)
            for k in ((band-1)*n+1):band*n
                mass = st.rho[k]*Titan.MeshMotion.zone_volume(st.r[k],st.r[k+1],true)
                result = atomic_probe(st,cfg,cols,k,T_ratio,rho_ratio)
                Experiment.append_row(out,(;nz,target,band,step,k,mass,T=st.T[k],rho=st.rho[k],
                                           T_ratio,rho_ratio,result...))
            end
        end
    end
end

abspath(PROGRAM_FILE)==(@__FILE__) && atomic_balance(ARGS...)
