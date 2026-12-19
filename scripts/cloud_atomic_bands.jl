# Hold all six group energies fixed. Split only the first group, using
# either the solver's intra-band shape or a Planck-shaped test field.
using Titan, Printf
using Titan.Constants
using Titan.ModelAtom: build_hydrogenic_lres, build_cr_atom, solve_atom_qss
using Titan.MultigroupRad: planck_frac_scaled

function read_controls(path,zone,steps)
    raw = readlines(path)
    names = Tuple(Symbol.(split(first(raw),',')))
    data = Dict{Int,Dict{Int,NamedTuple}}()
    for line in raw[2:end]
        row = NamedTuple{names}(Tuple(parse.(Float64,split(line,','))))
        row.zone==zone && row.step in steps || continue
        group = get!(data,Int(row.step),Dict{Int,NamedTuple}())
        haskey(group,row.band) && error("Duplicate control")
        group[Int(row.band)] = row
    end
    for step in steps
        rows = data[step]
        sort!(collect(keys(rows))) == collect(-1:6) || error("Incomplete spectrum")
        for q in values(rows)
            all(k->q[k]==rows[1][k],(:T,:rho,:nH,:nHp,:ne,:nc,:dm,:col)) ||
                error("Mixed controls")
        end
        rows[0].E==0 && sum(rows[b].E for b in 1:6) ≈ rows[-1].E || error("Incorrect input energy")
    end
    data
end

function norms(cr,T)
    kT = K_BOLTZ*T
    [planck_frac_scaled(cr.lo_ev[g]*EV_ERG/kT, cr.hi_ev[g]*EV_ERG/kT) for g in 1:cr.ng]
end

function probe(cr,q,split,shape)
    t = q[1]
    bins = split+1
    # A diagnostic shape temperature. Normalize to the exact band
    # energy below since a finite band can miss part of the high tail.
    tr = (t.E/A_RAD)^0.25
    temp = shape==:gas ? t.T : tr
    fractions = norms(cr,temp)[1:bins] .* exp.(-cr.lo_ev[1:bins].*(EV_ERG/(K_BOLTZ*temp)))
    weights = fractions ./ sum(fractions)
    field = vcat(t.E .* weights,[q[b].E for b in 2:6])
    invnorm = inv.((A_RAD*t.T^4).*norms(cr,t.T))
    solve(E) = solve_atom_qss(cr,t.T,t.ne,t.nH,t.nHp,E,E.*invnorm,invnorm;
                              N_col=t.col,nc=t.nc,α3=1.,dmu_nonub=t.dm)
    actual = solve(field)
    off = copy(field)
    off[1:bins] .= 0.
    control = solve(off)
    energy_error = sum(field[1:bins])/t.E-1
    abs(energy_error)<=bins*eps() || error("Band energy changed")
    result = (;step=Int(t.step),T=t.T,Tr=tr,bins,shape,energy_error,
               alpha=actual.α_tot,without_ir=control.α_tot,increment=actual.α_tot-control.α_tot,
               net=actual.net_ion,lines=-actual.Λ_bb_tot/t.rho)
    all(isfinite,v for v in values(result) if v isa Number) || error("Nonfinite rate")
    result
end

function compare_bands(path,zone,steps)
    data = read_controls(path,zone,steps)
    atom = build_hydrogenic_lres(1;n_lres=5,nmax=16,coll=:chianti)
    edges = collect(DEFAULT_MG6_EDGES_EV)
    # Begin at the lowest included H edge, the n=500 threshold. Refine
    # logarithmically through 0.7551 eV, preserving all other edges.
    start = Titan.ModelAtom.RY_ERG/(EV_ERG*500^2)
    header = true
    for split in (0,1,2,4,8,16,32,64,128)
        sub = split==0 ? Float64[] : exp.(range(log(start),log(edges[1]),length=split+1)[1:end-1])
        cr = build_cr_atom(atom,6+split,vcat(sub,edges))
        for step in steps, shape in (:gas,:bath)
            result = probe(cr,data[step],split,shape)
            header && println(join(keys(result),","))
            header = false
            println(join(values(result),","))
        end
    end
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    length(ARGS)>=3 || error("Expected ATOMIC_CSV ZONE STEP...")
    compare_bands(ARGS[1],parse(Int,ARGS[2]),parse.(Int,ARGS[3:end]))
end
