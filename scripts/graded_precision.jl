# Standalone audit. Capture the actual radiation inputs for the saved shell
# and repeat the six molecular channels at higher arithmetic precision.
include("graded_front.jl")
import Titan.PrimordialNet as P
import Titan.PrimordialNet: primordial_rhs
const inputs = Dict{Tuple{Float64,Float64},Any}()
const original = Tuple{Any,Any,Any,Any,Any,Any,AbstractVector,AbstractVector,Union{Nothing,P.GroupPhotoTable}}

function primordial_rhs(rho::Float64,T::Float64,hp,h2,hep,hepp,E::AbstractVector,b::AbstractVector,
                        pt::P.GroupPhotoTable;kwargs...)
    rhs = invoke(primordial_rhs,original,rho,T,hp,h2,hep,hepp,E,b,pt;kwargs...)
    if get(kwargs,:h2_sources,nothing)!==nothing
        # Copy scalars now. The CR atom can return a view of reused scratch.
        cr = rhs.cr_trip
        atom = cr isa P.CRTripletThermo ?
            (;ion=cr.S_eff_H,rec=cr.α_eff_ne_H,net=cr.net_ion_H) :
            (;ion=cr.H.S_eff,rec=cr.H.α_eff_ne,net=cr.H.net_ion)
        inputs[(rho,T)] = (;rho,T,hp,h2,hep,hepp,E=copy(E),b=copy(b),pt,atom,kwargs...)
    end
    rhs
end

function molecular_state(a,S)
    a.include_D || error("Need HD exchange")
    T = S(a.T)
    d = P.species_densities(S(a.rho),S(a.X),S(a.Y),S(a.hp),S(a.h2),S(a.hep),S(a.hepp);
        xDp=S(a.xDp),xHD=S(a.xHD),include_D=true,d_over_h=S(a.d_over_h))
    ne = a.hi.active ? d.ne+S(a.hi.ne_I) : d.ne
    eq = P.equilibrium_constants(T,d.nH2,d.nH,d.nHp,d.nHe,d.nHep,d.nHepp,ne;par=a.par)
    E = S.(a.E)
    ions = P._molecular_intermediates(T,d,d.nH,ne,eq,E,S.(a.b),a.pt,true,S)
    h = P._neutral_h2(T,d,d.nH,ne,eq,E,a.pt,S(a.N_H2_col),ions.Btot,S)
    (;T,d,ne,eq,E,ions,h)
end

function channels(a,S;with_hd=false)
    (;T,d,ne,eq,E,ions,h) = molecular_state(a,S)
    fr,nx = P._hd_exchange(T,d.nD,d.nDp,d.nHD,d.nH,d.nHp,d.nH2)
    rates = (;hm=ions.R_H2_Hm,ion=ions.R_H2_H2p,neutral=h.R_H2_3b_neu,
             electron=h.R_H2_e,lw=h.R_H2_lw,hd=-fr-nx)
    net = rates.hm+rates.ion+h.R_H2_3b+rates.lw-fr-nx
    if with_hd
        # The atomic coefficients enter only the D+ row. Do not use
        # that row in a conditional solve holding xDp fixed.
        d.nD_tot>1e-80 || error("Expected the density form of HD kinetics")
        exchange = P._deuterium_rates(T,d.nD,d.nDp,d.nHD,d.nD_tot,ions.k56_revden,
            d.nH,d.nHp,d.nH2,ne,eq,ions,h,zero(S),zero(S),E,a.pt,S)
        exchange.R_fr==fr && exchange.R_nx==nx || error("Inconsistent exchange")
        return [(2/d.nH_tot)*net,exchange.hd/d.nD_tot]
    end
    (;rates,net,forward=h.R_3b_neu*h.nH_mol^2)
end

# Hold all other variables fixed. Only xH₂ and the complementary neutral
# fraction vary. This scalar balance is not an equilibrium of the network.
function resolution(a,target)
    x = BigFloat(a.h2)
    spacing = BigFloat(eps(a.h2))
    rate(z) = channels(merge(a,(;h2=z)),BigFloat).net
    y = rate(x)
    left,right = rate(x-spacing),rate(x+spacing)
    slope = (right-left)/2
    left>y>right || error("Need a locally decreasing source")
    function solve(goal)
        z = x+(goal-y)*spacing/slope
        for _ in 1:4
            z -= (rate(z)-goal)*spacing/slope
        end
        rem = rate(z)-goal
        abs(rem)<=eps(Float64)*abs(y) || error("Unresolved local root")
        z,rem
    end
    balanced,zero_error = solve(0)
    required,_ = solve(target)
    lo = channels(merge(a,(;T=prevfloat(a.T))),BigFloat).net
    hi = channels(merge(a,(;T=nextfloat(a.T))),BigFloat).net
    (;xH2=a.h2,spacing=Float64(spacing),left=Float64(left),right=Float64(right),
      balance_ulps=Float64((balanced-x)/spacing),remainder=Float64(zero_error),
      lower_T=Float64(lo),upper_T=Float64(hi),target,
      difference_ulps=Float64((required-balanced)/spacing),same_float=Float64(balanced)==Float64(required))
end

function precision_audit(lit,root,out,steps...)
    replay_tables(lit,root)
    latest,cfg,bc = Experiment.restore(root;exact_runtime=true)
    !ispath(out) && !ispath(out*".balance") || error("Need fresh output")
    for spec in steps
        raw = split(spec,',')
        step = parse(Int,first(raw))
        # Optional per-shell source in tracer g/s, used only to compare
        # source resolution with the scale of an actual transport budget.
        targets = parse.(Float64,raw[2:end])
        step<=latest.step || error("Unpublished step")
        path = joinpath(root,"ck",@sprintf("ck_%09d.h5",step))
        sha = Experiment.digest(path)
        st,c = load_checkpoint(path)
        c==cfg && st.step==step && sha==Experiment.digest(path) || error("Checkpoint mismatch")
        L = Experiment.check_layout(st,cfg)
        empty!(inputs)
        s = _line_snapshot(st,build_old_stage(st,cfg),cfg,bc,L,C2*st.dt,1.,nothing)
        n = st.nz==101 ? 1 : st.nz==137 ? 2 : error("Unknown grid")
        isempty(targets) || length(targets)==n || error("One target per shell required")
        for k in 1:n
            a = inputs[(st.rho[k],st.T[k])]
            ref = channels(a,Float64)
            ref.rates==s[:h2_sources][k] || error("Channel mismatch")
            2/s[:nH_tot][k]*ref.net==s[:dxH2_dt][k] || error("Net mismatch")
            for bits in (53,128,256)
                setprecision(BigFloat,max(128,bits)) do
                    p = bits==53 ? ref : channels(a,BigFloat)
                    wide_sum = sum(BigFloat.(values(p.rates)))
                    rates = map(Float64,p.rates)
                    row = (;st.nz,step,k,bits,rates...,net=Float64(p.net),sum=Float64(wide_sum),
                           forward=Float64(p.forward),nH=s[:nH_tot][k],mass=s[:dm][k],sha)
                    Experiment.append_row(out,row)
                    if bits>53
                        target = isempty(targets) ? 0.0 : targets[k]*row.nH/(2*row.mass)
                        Experiment.append_row(out*".balance",(;st.nz,step,k,bits,resolution(a,target)...))
                    end
                end
            end
        end
    end
end

abspath(PROGRAM_FILE)==(@__FILE__) && precision_audit(ARGS...)
