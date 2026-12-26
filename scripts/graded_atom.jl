# Independent normalized level balance for the H I, He II and He I atoms.
# Only in this standalone process, copy the matrix before its scratch is reused.
include("graded_precision.jl")
import Titan.FreeEnergyEOS as EOS
import Titan.ModelAtom as Atom
import Titan.ModelAtom: solve_atom_qss
using Titan.Constants: K_BOLTZ, A_RAD
using Titan.MultigroupRad: planck_group_fracs!
using Titan.FreeEnergyEOS: equilibrate

const capture_atoms = Ref(false)
const matrices = Any[]
function solve_atom_qss(cr::Atom.CRAtom,T::Float64,ne,nb,ni,E::AbstractVector,
                        scale::AbstractVector,norm::AbstractVector;kwargs...)
    sig = Tuple{Atom.CRAtom,Any,Any,Any,Any,AbstractVector,AbstractVector,AbstractVector}
    res = invoke(solve_atom_qss,sig,cr,T,ne,nb,ni,E,scale,norm;kwargs...)
    if capture_atoms[]
        nc,α3 = kwargs[:nc],kwargs[:α3]
        -kwargs[:dmu_nonub]-nc*α3*cr.v_ub[1] <= 500 || error("Scaled recombination matrix")
        rates = copy(Atom._atom_ws(Float64,cr.N,cr.ng).P)
        push!(matrices,(;cr,T,ne,nb,ni,nc,α3,rates,ion=res.S_eff,rec=res.α_eff_ne,
                          levels=copy(res.n_lev),tail=res.n_tail))
    end
    res
end

function normalized_atom(a,bits)
    setprecision(BigFloat,bits) do
        n = a.cr.N
        rates = BigFloat.(a.rates)
        size(rates)==(n+1,n+1) && minimum(rates)>=0 || error("Invalid transition matrix")
        # Unknowns are all resolved level populations. Replace the ground
        # equation by conservation including the unresolved Rydberg tail.
        A = zeros(BigFloat,n,n)
        rhs = zeros(BigFloat,n,2)
        A[1,:] .= 1
        rhs[1,1] = 1
        cr = a.cr
        tail = sum((BigFloat(g)/cr.g_top*exp(-(BigFloat(E)-cr.E_top)/(BigFloat(K_BOLTZ)*a.T)-
                    BigFloat(a.nc)*a.α3*(BigFloat(v)-cr.v_top)) for (E,g,v) in cr.eos_tail);
                    init=BigFloat(0))
        A[1,cr.top_indices] .+= tail
        for i in 2:n
            for j in 1:n+1
                i==j && continue
                A[i,i] += rates[i,j]
                j<=n && (A[i,j] = -rates[j,i])
            end
            rhs[i,2] = rates[n+1,i]
        end
        response = A \ rhs
        # Sum continuum currents directly, independently of the ground
        # branching fractions used for recombination in solve_atom_qss.
        ion = sum(response[:,1].*rates[1:n,n+1])
        rec = sum(rates[n+1,1:n])-sum(response[:,2].*rates[1:n,n+1])
        levels = response[:,1]*a.nb+response[:,2]*a.ni
        extra = sum(levels[cr.top_indices])*tail
        l1 = (sum(abs,levels-a.levels)+abs(extra-a.tail))/a.nb
        map(Float64,(;ion,rec,l1,minimum_fraction=minimum(levels)/a.nb,
                      normalization=abs(sum(levels)+extra-a.nb)/a.nb))
    end
end

function check_atoms(f,out,id)
    empty!(matrices)
    capture_atoms[] = true
    try
        f()
    finally
        capture_atoms[] = false
    end
    length(matrices)==3 || error("Missing atomic rate matrix")
    for (species,a) in zip(("H","He2","He1"),matrices)
        for bits in (128,256)
            v = normalized_atom(a,bits)
            row = (;id...,species,bits,N=a.cr.N,a.T,a.ne,a.nb,a.ni,
                    saved_ion=a.ion,saved_rec=a.rec,v...)
            Experiment.append_row(joinpath(out,"atoms.csv"),row)
        end
    end
end

function dense_lte(out,rho,T;refine=false)
    eq = equilibrate(rho,T;X=0.75,Y=0.25,Z=0.)
    eq.ok || error("Equilibrium failed")
    if refine
        comp = EOS._comp_from_xyz(rho,0.75,0.25,0.)
        residual(z) = EOS._chem_resid_comp(z,T,comp)
        z0 = eq.z - EOS._ift_factor_w(eq.z,T,comp) \ residual(eq.z)
        eq = equilibrate(rho,T;z0)
        eq.ok || error("Refined equilibrium failed")
    end
    nH,nHe = rho*0.75/P.M_H,rho*0.25/P.M_HE
    pt = P.DEFAULT_PHOTO_MG6
    b = zeros(6)
    planck_group_fracs!(b,T,6,pt.edges_ev)
    E = A_RAD*T^4 .* b
    check_atoms(out,(;rho,refine,eq.rnorm)) do
        primordial_rhs(rho,T,eq.nHp/nH,2*eq.nH2/nH,eq.nHep/nHe,eq.nHepp/nHe,E,b,pt;dr=1e14)
    end
end

function atom_stage(out,info,shells,st,old,cfg,bc,L,h,θ)
    empty!(inputs)
    _line_snapshot(st,old,cfg,bc,L,h,θ,nothing)
    w = _resid_ws(Float64,st.nz,L.ng,L.ns,st.nnuc)
    for k in shells
        a = inputs[(w.dθ[k],w.Tθ[k])]
        check_atoms(out,(;st.nz,info.step,k,theta=θ,a.rho)) do
            primordial_rhs(a.rho,a.T,a.hp,a.h2,a.hep,a.hepp,a.E,a.b,a.pt;
                X=a.X,Y=a.Y,d_over_h=a.d_over_h,hi=a.hi,par=a.par,
                xDp=a.xDp,xHD=a.xHD,include_D=true,N_H2_col=a.N_H2_col,
                dr=a.dr,N_col_H=a.N_col_H,N_col_He1=a.N_col_He1,N_col_He2=a.N_col_He2)
        end
        first(matrices).ion==a.atom.ion && first(matrices).rec==a.atom.rec ||
            error("Atomic inputs did not reproduce")
    end
end

function replay_atoms(lit,root,out,step)
    function observe(before,stage,st,cfg,bc,L,info,lines,res,ledger)
        shells = st.nz==101 ? (1:1) : st.nz==137 ? (1:2) : error("Unknown grid")
        old = build_old_stage(before,cfg)
        bdf = combine_bdf2_old(before,stage,cfg;bc,old_n=old)
        atom_stage(out,info,shells,stage,old,cfg,bc,L,GAMMA*info.dt_used,0.5)
        atom_stage(out,info,shells,st,bdf,cfg,bc,L,C2*info.dt_used,1.)
    end
    refine_cloud_step(replay_tables(lit,root),root,out,parse(Int,step),[1];observe)
end

function equilibrium_scan(out)
    mkdir(out)
    for (rho,T) in ((1e-3,1.5e4),(0.02269639849313753,29887.83600883243),
                    (0.022786083797999117,30203.36513383139),(0.05,50000.))
        for refine in (false,true)
            dense_lte(out,rho,T;refine)
        end
    end
    # Pairwise detailed balance requires agreement between the direct
    # neutral reaction and the two-step path via D+. No rate is changed.
    temperatures = [100.,200.,500.,1000.,2000.,5000.,10000.,15000.,50000.]
    for grid in ("coarse","fine")
        path = joinpath(@__DIR__,"..","docs","verification","graded-start",
                        "dissociation","core",grid,"ions.csv")
        lines = readlines(path)
        col = only(findall(==("T"),split(first(lines),',')))
        append!(temperatures,(parse(Float64,split(line,',')[col]) for line in lines[2:end]))
    end
    for T in sort!(unique!(temperatures))
        # In this network HD and H2 share the non-binding part of ln K.
        binding = exp((P.D0_HD_ERG-P.D0_H2_ERG)/(K_BOLTZ*T))
        rates = (;T,k50=P.hd_k50(T),k51=P.hd_k51(T),k52=P.hd_k52(T),
                   k53=P.hd_k53(T),k54=P.hd_k54(T),k55=P.hd_k55(T),binding)
        Experiment.append_row(joinpath(out,"exchange.csv"),rates)
    end
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    length(ARGS)==1 ? equilibrium_scan(only(ARGS)) : replay_atoms(ARGS...)
end
