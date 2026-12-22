# Manufactured controller inputs, no gas integration. Run against either project.
using Titan
using Titan.Trbdf2: error_peak

function fixture(n,density)
    s,cfg,_ = Titan.ABN02.production(:eulerian;nz=11+n)
    s.u .= 0.
    s.r .= vcat(0:3,3 .+ (1:n)./n,5:12).*1e13
    s.rho .= density
    s.rho[1:3] .= 2e-7
    s.m[1] = 0.
    for k in 1:s.nz
        s.m[k+1] = s.m[k]+4π/3*(s.r[k+1]^3-s.r[k]^3)*s.rho[k]
    end
    @assert s.m[3] > 2*Titan.Constants.M_SUN
    s,cfg
end

function collar(n,speed)
    s,cfg = fixture(n,1.5e-13)
    s.u[4:4+n] .= speed
    s.T .= 5000.
    s.T[1:3] .= 12000.
    s.x_chem[1,4:3+n] .= 0.1
    s.x_chem[2,4:3+n] .= 0.
    mid,final = copy(s),copy(s)
    mid.x_chem[1,4:3+n] .= 0.2
    final.x_chem[1,4:3+n] .= 0.8
    p = error_peak(s,mid,final,cfg;dt=1e4)
    @assert p.family == :x && p.component == 1
    p
end

function halo(n,flux)
    s,cfg = fixture(n,1e-17)
    @assert cfg.radiation.enabled && s.ngroups>0
    s.T .= 500.
    s.E .= 1e-6/s.ngroups
    s.F .= 0.
    s.F[1,4:4+n] .= flux
    mid = copy(s)
    mid.E[1,4:3+n] .*= 2.
    p = error_peak(s,mid,s,cfg;dt=1e10)
    @assert p.family == :E && p.component == 1
    p
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    println("probe,pieces,speed_or_flux,column_g_cm2,weight,error")
    for n in (1,2,4)
        for speed in (-1e8,0.)
            p = collar(n,speed)
            println(join(("ionization",n,speed,1.5/n,p.weight,p.value),","))
        end
        for flux in (0.,1e-18,100.)
            p = halo(n,flux)
            println(join(("radiation",n,flux,1e-4/n,p.weight,p.value),","))
        end
    end
end
