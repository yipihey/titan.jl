# Offline thermodynamic diagnostic. No registration of HD data in Titan.
using SHA, ForwardDiff
include("hd_partition_check.jl")
using Titan.Constants: C_LIGHT,H_PLANCK,M_E,M_P
import Titan.FreeEnergyEOS as Gas

function hd_inputs(dir)
    function verified(file,digest)
        data = read(joinpath(dir,file))
        bytes2hex(sha256(data))==digest || error("HD input mismatch: $file")
        eachline(IOBuffer(data))
    end
    states = verified("HD.states","c7cc707794ed6781816c14f1b2e8a3ee9e266d2b219ffd5bf878ff70eaaa44b4")
    rows = verified("1H-2H__ADJSAAM.pf","ec6ba391fb08a73ae14ff4cfa311032da6f876fc1dd08658783630ff1a07ef00")
    levels = map(enumerate(states)) do (i,line)
        id,energy,g,J,_,_,kind = split(line)
        weight = parse(Int,g)
        parse(Int,id)==i && weight==6*(2*parse(Int,J)+1) && kind in ("b","qb") ||
            error("Unexpected HD state $i")
        (;E=parse(Float64,energy)*H_PLANCK*C_LIGHT,g=weight,bound=kind=="b")
    end
    bound = filter(s->s.bound,levels)
    length(levels)==466 && length(bound)==402 && first(bound).E==0 || error("Incomplete HD table")
    pf = map(enumerate(rows)) do (i,line)
        t,z = parse.(Float64,split(line))
        t==i && z>0 || error("Invalid HD partition row")
        z
    end
    length(pf)==9000 || error("Incomplete partition file")
    (;levels,bound,pf)
end

function hd_moments(levels,T)
    z = e = e2 = zero(T)
    for s in levels
        x = s.E/(K_BOLTZ*T)
        w = s.g*exp(-x)
        z += w
        e += w*x
        e2 += w*x*x
    end
    (;z,energy=K_BOLTZ*T*(e/z),cv=e2/z-(e/z)^2)
end

# The published nuclear weights for H, D, H₂ and HD must be on the same
# basis. Titan currently uses H atomic and H₂ molecular levels for D and HD.
# Savin (2002), rounded charge-transfer threshold in K.
# Change D and HD together to leave HD dissociation relative to H+D intact.
const D_THRESHOLD_K = 43.
function free_shift(T,D,HD,levels,par)
    logratio = log(hd_moments(levels,T).z)-Gas.lnZ_H2(T,zero(T);par)
    -K_BOLTZ*(T*(D*log(1.5)+HD*logratio)+D_THRESHOLD_K*(D+HD))
end

function exchange_ratios(T,n,levels,par)
    # Unit abundance quotient at zero extent for both reactions.
    # Conserved neutral exchange and charge transfer, respectively.
    function potential(y,charge,shift)
        m = charge ? zero(y) : y
        c = charge ? y : zero(y)
        h2,h,hp,D,dp,HD = n .* (1-m,1+y,1-c,1-y,1+c,1+m)
        f = Gas.f_total(T,h2,h,hp,n,0.,0.;nD=D,nDp=dp,nHD=HD,par)
        shift && (f += free_shift(T,D,HD,levels,par))
        f/(n*K_BOLTZ*T)
    end
    ratio(c,s) = exp(-ForwardDiff.derivative(y->potential(y,c,s),0.))
    (;eos=ratio(false,false),corrected=ratio(false,true),
      charge_eos=ratio(true,false),charge_corrected=ratio(true,true))
end

function verify_hd(tables,dir,out)
    inputs = hd_inputs(dir)
    H2Inputs.read_lines(joinpath(tables,"H2lines"))
    par = Gas._RACPPK_HSPAR
    mkdir(out)
    # The ExoMol pf includes quasi-bound states. Report the residual using
    # Titan's constants without fitting a different wavenumber conversion.
    check = map(eachindex(inputs.pf)) do i
        t = Float64(i)
        hd_moments(inputs.levels,t).z/inputs.pf[i]-1
    end
    worst = argmax(abs.(check))
    println("Largest full-table relative difference: ",check[worst]," at ",worst," K")
    open(joinpath(out,"spectrum.csv"),"w") do io
        for (t,z2,zd) in BOUND_LEVELS
            levels = inputs.bound
            m = hd_moments(levels,t)
            h2 = exp(Gas.lnZ_H2(t,0.;par))
            target = hd_ratios(t,h2,m.z).bound
            dense = exchange_ratios(t,1e19,levels,par)
            dilute = exchange_ratios(t,1e8,levels,par)
            shift(T) = free_shift(T,1.,1.,levels,par)
            du = shift(t)-t*ForwardDiff.derivative(shift,t)
            ref = m.energy-first(Gas._h2_ep(t,0.;par))-2*K_BOLTZ*D_THRESHOLD_K
            cv = ForwardDiff.derivative(T->hd_moments(levels,T).energy,t)/K_BOLTZ
            row = (;t,h2,hd=m.z,delta_h2=h2/z2-1,delta_hd=m.z/zd-1,
                   reference=hd_ratios(t,z2,zd).bound,target,dense...,dilute=dilute.corrected,
                   energy_change=du,energy_check=(du-ref)/(K_BOLTZ*t),cv_check=cv-m.cv)
            t==first(BOUND_LEVELS)[1] && println(io,join(keys(row),","))
            println(io,join(values(row),","))
        end
    end
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    include("h2_inputs.jl")
    verify_hd(ARGS...)
end
