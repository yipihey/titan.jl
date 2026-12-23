# Conditional H+, H2, D+, HD balance. No change to live rate functions.
include("graded_precision.jl")
include("hd_spectrum.jl")
using LinearAlgebra
using Titan.Constants: K_BOLTZ
using Titan.FreeEnergyEOS: eos_parameters

function bath_rows(path)
    lines = readlines(path)
    names = Tuple(Symbol.(split(first(lines),',')))
    rows = [NamedTuple{names}(Tuple(parse.(Float64,split(line,',')))) for line in lines[2:end]]
    groups = Dict{NTuple{4,Int},Any}()
    for block in Iterators.partition(rows,4)
        getcol(k) = [getproperty(r,k) for r in block]
        getcol(:j)==[1,2,5,6] || error("Wrong species order")
        r = first(block)
        key = (Int(r.step),Int(r.bins),Int(r.bin),Int(r.k))
        for name in names
            name in (:j,:old_x,:flux,:x,:stage_x,:dx) && continue
            allequal(getcol(name)) || error("Different $name within stage")
        end
        E = [getproperty(r,Symbol("E",j)) for j in 1:6]
        b = [getproperty(r,Symbol("b",j)) for j in 1:6]
        a = (;r.rho,r.T,r.X,r.Y,r.hep,r.hepp,r.d_over_h,r.N_H2_col,E,b,
              pt=P.DEFAULT_PHOTO_MG6,hi=(;active=true,r.ne_I),include_D=true,
              par=eos_parameters((;h2_spectrum=:racppk)))
        s = (;r,a,x=getcol(:x),old=getcol(:old_x),y=getcol(:stage_x),flux=getcol(:flux))
        rates(s,s.y,:fit,Float64)==getcol(:dx) || error("Stage rate mismatch at $key")
        push!(get!(groups,key,Any[]),s)
    end
    groups
end

function rates(s,y,mode,S)
    hp,h2,xDp,xHD = y
    a = merge(s.a,(;hp,h2,xDp,xHD))
    (;T,d,ne,eq,E,ions,h) = molecular_state(a,S)
    r = s.r
    z = P._deuterium_rates(T,d.nD,d.nDp,d.nHD,d.nD_tot,ions.k56_revden,
        d.nH,d.nHp,d.nH2,ne,eq,ions,h,S(r.ion),S(r.rec),E,a.pt,S)
    cx,fr,nx = z.R_cx,z.R_fr,z.R_nx
    if mode === :table
        # Savin Table 1, linear interpolation of both printed columns.
        25000<=T<=35000 || error("Outside table bracket")
        t = (T-30000)/5000
        k50 = (122+8*t)/S(10)^10
        k51 = (123+(t<0 ? 9 : 7)*t)/S(10)^10
        cx = k50*d.nD*d.nHp-k51*d.nDp*d.nH
    elseif mode in (:neutral,:ionic,:bound)
        # Each trial changes only the indicated reverse rates. The bound
        # trial applies the independent dilute quotient to both paths.
        K = mode===:neutral ? P.hd_k50(T)/P.hd_k51(T)*P.hd_k52(T)/P.hd_k53(T) :
            mode===:ionic ? P.hd_k54(T)/P.hd_k55(T) : S(s.bound)
        if mode!==:ionic
            nx = P.hd_k54(T)*(d.nD*d.nH2-d.nHD*d.nH/K)
        end
        if mode!==:neutral
            k53 = P.hd_k52(T)*P.hd_k50(T)/(P.hd_k51(T)*K)
            fr = P.hd_k52(T)*d.nDp*d.nH2-k53*d.nHD*d.nHp
        end
    elseif mode !== :fit
        error("Unknown trial")
    end
    atomic = S(r.ion)*d.nH-S(r.rec)*d.nHp
    dh = (atomic-cx+fr)/d.nH_tot
    mol = ions.R_H2_Hm+ions.R_H2_H2p+h.R_H2_3b+h.R_H2_lw-fr-nx
    dp = z.dp+(cx-z.R_cx)-(fr-z.R_fr)
    hd = z.hd+(fr-z.R_fr)+(nx-z.R_nx)
    [dh,(2/d.nH_tot)*mol,dp/d.nD_tot,hd/d.nD_tot]
end

function balance(s,history,mode)
    r = s.r
    p = (history+BigFloat(r.h)*s.flux)/r.mass
    factor = BigFloat(r.h)*r.eval_mass/r.mass
    function residual(x)
        y = r.theta*x+(1-r.theta)*BigFloat.(s.old)
        minimum(y)>0 && y[1]+y[2]+r.d_over_h*y[4]<1 && y[3]+y[4]<1 ||
            error("Outside chemical simplex")
        x-p-factor*rates(s,y,mode,BigFloat)
    end
    x = BigFloat.(s.x)
    for it in 0:12
        v = residual(x)
        # Resolve the increments to better than binary64 roundoff.
        if all(abs.(v) .<= eps(Float64)*abs.(x-p))
            minimum(x)>0 && x[1]+x[2]+r.d_over_h*x[4]<1 && x[3]+x[4]<1 ||
                error("Unphysical stage endpoint")
            # Adding the ion equations cancels both exchange currents.
            # Check the resulting scalar charge balance independently.
            ratio = BigFloat(r.d_over_h)
            y = r.theta*x+(1-r.theta)*BigFloat.(s.old)
            reservoir = 1+ratio-y[2]-2ratio*y[4]
            charge(z) = z[1]+ratio*z[3]
            tau = factor*r.theta
            prior = r.theta*charge(p)+(1-r.theta)*charge(BigFloat.(s.old))
            expected = (prior+tau*r.ion*reservoir)/(1+tau*(BigFloat(r.ion)+r.rec))
            return (;x,y,q=x-p,err=maximum(abs,v),charge_error=abs(expected-charge(y)),it)
        end
        J = zeros(BigFloat,4,4)
        for j in 1:4
            width = cbrt(eps(BigFloat))*x[j]
            lo,hi = copy(x),copy(x)
            lo[j] -= width
            hi[j] += width
            J[:,j] = (residual(hi)-residual(lo))/(hi[j]-lo[j])
        end
        x -= J \ v
    end
    error("Unresolved $mode stage at $(r.T) K")
end

function ir_response(s,y)
    hp,h2,dp,hd = Float64.(y)
    a = s.a
    d = P.species_densities(a.rho,a.X,a.Y,hp,h2,a.hep,a.hepp;
        xDp=dp,xHD=hd,include_D=true,d_over_h=a.d_over_h)
    g = a.pt.g_ir
    E,b = a.E[g],a.b[g]
    # The archived solver transports H2 separately. Only HD contributes
    # to this molecular part of the IR group.
    net,(emission,absorption) = Titan.Residuals._molecular_ir(a.T,d,d.ne+a.hi.ne_I,E,b,false,true)
    net==P.hd_cooling(a.T,d.nH,d.nH2,d.nHD,E,b) || error("IR source mismatch")
    (;emission,absorption,net)
end

function response(lit,path,out,hd_dir=nothing)
    Experiment.H2Inputs.load(lit)
    levels = isnothing(hd_dir) ? nothing : hd_inputs(hd_dir).bound
    groups = bath_rows(path)
    mkdir(out)
    for key in sort!(collect(keys(groups)))
        stages = groups[key]
        [s.r.theta for s in stages]==[0.5,1.] || error("Incomplete pair")
        modes = all(s->25000<=s.r.T<=35000,stages) ?
            (:fit,:table,:neutral,:ionic) : (:fit,:neutral,:ionic)
        if levels !== nothing
            modes = (modes...,:bound)
            stages = map(stages) do s
                T = s.r.T
                1<=T<=9000 || error("Outside HD partition check")
                z2 = exp(Gas.lnZ_H2(T,0.;par=s.a.par))
                ratios = hd_ratios(T,z2,hd_moments(levels,T).z)
                Experiment.append_row(joinpath(out,"ratios.csv"),(;theta=s.r.theta,ratios...))
                (;s...,ratios.bound)
            end
        end
        for bits in (192,256), mode in modes
            setprecision(BigFloat,bits) do
                first_stage = first(stages)
                initial = BigFloat(first_stage.r.old_mass)*first_stage.old
                history = initial
                for s in stages
                    v = balance(s,history,mode)
                    r = s.r
                    if bits==256
                        Experiment.append_row(joinpath(out,"ir.csv"),
                            (;nz=Int(r.nz),step=key[1],bins=key[2],bin=key[3],k=key[4],
                             r.theta,mode=String(mode),charge_error=Float64(v.charge_error),
                             ir_response(s,v.y)...))
                    end
                    for (i,j) in enumerate((1,2,5,6))
                        row = (;nz=Int(r.nz),step=key[1],bins=key[2],bin=key[3],k=key[4],
                               r.theta,mode=String(mode),bits,j,v.it,err=Float64(v.err),
                               x=Float64(v.x[i]),q=Float64(v.q[i]),
                               delta=Float64(r.theta*(v.x[i]-s.x[i])))
                        Experiment.append_row(joinpath(out,"response.csv"),row)
                    end
                    current = r.mass*v.x
                    history = current+B_BDF*(current-initial)
                end
            end
        end
    end
end

abspath(PROGRAM_FILE)==(@__FILE__) && response(ARGS...)
