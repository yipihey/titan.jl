include("../scripts/ion_equilibrium.jl")
include("../scripts/experiment.jl")
const IE=IonEquilibrium

function spectra(path)
    header,data...=readlines(path)
    @assert header=="high_erg,low_erg,g" && length(data)==423
    lower=IE.Spectrum(:bound_min)
    upper=IE.Spectrum(:bound_max)
    for line in data
        high,low,g=parse.(Float64,split(line,','))
        @assert high>=low>=0 && g>0
        push!(lower.levels,(high,g))
        push!(upper.levels,(low,g))
    end
    [IE.Spectrum(:omitted),IE.Spectrum(:original),IE.Spectrum(:oscillator),lower,upper]
end

function target(line)
    cells=split(line,',')
    step,k=parse.(Int,cells[1:2])
    T,rho,u,p,nH_tot,nH2,nH,nHp,nHe,nHep,nHepp,nD,nDp,nHD,ne,nn,cr_E_exc,cr_P_ub=
        parse.(Float64,cells[4:end])
    (;step,k,T,rho,u,p,nH_tot,nH2,nH,nHp,nHe,nHep,nHepp,nD,nDp,nHD,ne,nn,cr_E_exc,cr_P_ub)
end

function compare(input,levels,out)
    models=spectra(levels)
    @assert !ispath(out)
    header,data...=readlines(input)
    @assert header=="step,k,checkpoint,T,rho,u,p,nH_tot,nH2,nH,nHp,nHe,nHep,nHepp,nD,nDp,nHD,ne,nn,cr_E_exc,cr_P_ub"
    for line in data
        r=target(line)
        # Same central shells as the earlier final-state pressure test.
        r.k<=13 || continue
        for helium in (false,true), model in models
            t=IE.solve(r,model;helium)
            row=(;step=r.step,k=r.k,case=model.name,helium,T0=r.T,p0=r.p,u0=r.u,
                T=t.T,p=t.p,u=t.u,t.gas...,extra=t.extra,cv=t.cv,iterations=t.iter,
                gradient=t.err,pressure_error=t.pressure_error,energy_error=t.energy_error)
            Experiment.append_row(out,row)
        end
    end
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    length(ARGS)==3 || error("Expected TARGETS LEVELS NEW_CSV")
    compare(ARGS...)
end
