include("../scripts/ion_equilibrium.jl")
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
