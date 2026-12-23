# Screen potential thin-line shortcuts at frozen, archived populations.
include("compare_h2_sweeps.jl")
const HL = Titan.H2Lines

function screen_columns(input,tables,out)
    (;x,spectrum,st,sha) = input
    model = tables.model
    nt,n = length(model.transitions),st.nz
    grid = HL._grid(x.T,x.u,2)
    rays = HL._rays(x.r,x.u,1)
    volume = [HL.zone_volume(x.r[k],x.r[k+1],true) for k in 1:n]
    n2 = x.n[2]
    p = st.h2_pops
    all(isfinite,p) && minimum(p)>=0 && maximum(sum(p,dims=1))<=1+1e-12 || error("Invalid populations")
    coeff = HL._coefficients(model,x.T,x.T_cmb;spectral=true)
    HL._update_lines!(coeff,model,p,n2)
    nb = length(grid.v)
    scratch = (;I=zeros(nb,nt),D=zeros(nb,nt),Ic=zeros(nt),profile=zeros(nb))
    ws = HL.H2ALIWorkspace(n,model)
    HL._formal!(ws,coeff,model,rays,grid,spectrum,volume,scratch,true)
    peak = 1 ./ (sqrt(π).*grid.widths)
    chord = hcat((ray.path for ray in rays)...).*2
    column = maximum(transpose(chord)*n2)
    weighted = maximum(transpose(chord)*(n2.*peak))
    depth = (abs.(coeff.α).*transpose(peak))*chord
    continuum = abs.(spectrum.χ)*chord
    gas = zeros(n)
    for (i,t) in enumerate(model.transitions)
        bound = HL.H_PLANCK*HL.C_LIGHT/(4π)*max(t.Blu,t.Bul)*weighted
        tau = maximum(view(depth,i,:))
        tau <= bound*(1+1e-12) || error("Exceeded population-independent bound")
        spontaneous = cmb = net = gross = thin_error = cmb_error = 0.0
        for k in 1:n
            a = p[t.u,k]*t.Aul
            b = p[t.l,k]*t.Blu-p[t.u,k]*t.Bul
            scale = n2[k]*volume[k]*t.ΔE
            local_loss = scale*a
            background = scale*(a-b*coeff.bg[i])
            actual = scale*(a*ws.β_eff[i,k]-b*ws.J_eff[i,k])
            gas[k] += actual
            spontaneous += local_loss
            cmb += background
            net += actual
            gross += abs(actual)
            thin_error += abs(local_loss-actual)
            cmb_error += abs(background-actual)
        end
        row = (;step=st.step,sha,column,i,t.u,t.l,bound,tau,continuum=maximum(view(continuum,i,:)),
               spontaneous,cmb,net,gross,thin_error,cmb_error)
        Experiment.append_row(joinpath(out,"lines.csv"),row)
    end
    absorbed = sum(ws.Λ_cont.*volume)
    println((;st.step,column,gas=sum(gas),absorbed,escaped=last(ws.luminosity)))
    flush(stdout)
    # Attribute the same sweep to individual annuli before cancellation.
    cuts = (1e-6,1e-4,1e-2)
    spans = Vector{UnitRange{Int}}(undef,n)
    loss = zeros(n)
    counts = zeros(Int,2,length(cuts))
    err = zeros(2,length(cuts))
    work = 0
    for (j,ray) in enumerate(rays)
        HL._formal!(ws,coeff,model,[ray],grid,spectrum,volume,scratch,true)
        HL._ray_bins(ray,grid,spans)
        # Active velocity bins in both legs of the population sweep.
        visits = 2 * sum(k->length(spans[k]),ray.first:n)
        work += nt*visits
        col = sum(k->chord[k,j]*n2[k]*peak[k],ray.first:n)
        for (i,t) in enumerate(model.transitions)
            limit = HL.H_PLANCK*HL.C_LIGHT/(4π)*max(t.Blu,t.Bul)*col
            difference = 0.0
            for k in ray.first:n
                a = p[t.u,k]*t.Aul
                b = p[t.l,k]*t.Blu-p[t.u,k]*t.Bul
                scale = n2[k]*t.ΔE
                actual = scale*volume[k]*(a*ws.β_eff[i,k]-b*ws.J_eff[i,k])
                thin = scale*ray.area*chord[k,j]*(a-b*coeff.bg[i])
                loss[k] += actual
                difference += abs(actual-thin)
            end
            for (m,d) in enumerate((limit,depth[i,j])), (l,cut) in enumerate(cuts)
                if d+continuum[i,j]<cut
                    counts[m,l] += visits
                    err[m,l] += difference
                end
            end
        end
    end
    discrepancy = sum(abs,loss.-gas)/sum(abs,gas)
    isfinite(discrepancy) || error("Invalid annular decomposition")
    for (l,cut) in enumerate(cuts)
        row = (;step=st.step,cut,work,column_bins=counts[1,l],population_bins=counts[2,l],
               column_error=err[1,l],population_error=err[2,l],absolute_gas=sum(abs,gas),
               discrepancy,net=sum(gas),absorbed)
        Experiment.append_row(joinpath(out,"rays.csv"),row)
    end
end

function column_history(lit,root,out,steps...)
    tables = Experiment.H2Inputs.load(lit)
    mkdir(out)
    for step in steps
        screen_columns(inputs(root,parse(Int,step),tables,lit),tables,out)
    end
end

abspath(PROGRAM_FILE)==(@__FILE__) && column_history(ARGS...)
