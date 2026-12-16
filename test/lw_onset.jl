# Fixed gas temperature, full local chemical advance. The radiation
# histories here are imposed tests, never written into a checkpoint.
include("finite_ion_pulse.jl")
using Titan.Constants: EV_ERG, H_PLANCK, C_LIGHT

function exposure_case(input,shape,multiple,N)
    (;x,d,prior,dt,cols,tol)=input
    g=x.pt.g_lw
    width=(x.pt.hi_ev[g]-x.pt.lo_ev[g])*EV_ERG/H_PLANCK
    factor=1.38e-12*C_LIGHT/(4π*1e-21*width)
    E0=x.E[g]
    increment=multiple*tol/(dt*factor)
    power(t)=shape===:constant ? 1.0 : shape===:rise ? t : 1-abs(2t-1)
    E(t)=E0+increment*power(t)
    # For even N all breakpoints are substep boundaries. Midpoint
    # illumination gives the exact fluence for each linear segment.
    @assert iseven(N)
    field=copy(x.E)
    z=d
    ions=prior
    residual=flux=dose=0.
    for k in 1:N
        field[g]=E((k-0.5)/N)
        dose+=dt/N*factor*field[g]
        y=merge(x,(;d=z,E=field,interval=(dt/N,x.interval[2],x.interval[3])))
        r,err,_=trace_step(y,cols,ions)
        residual=max(residual,maximum(abs,r.defects))
        flux=max(flux,err.minus,err.plus,err.h2,err.hp,err.electron)
        z=r.d
        ions=Cell.ion_pair(r.ions)
    end
    @assert residual<=64eps() && flux<=128eps()
    (;shape,multiple,N,tol,dt,factor,E0,start=E(0.),stop=E(1.),peak=E0+increment,
      dose,residual,flux,z.nH,z.ne,z.nH2,z.nHp,z.nD,z.nDp,z.nHD,z.nHe,z.nHep,z.nHepp,ions...)
end

function onset(path)
    mkdir(path)
    input=illumination_input(path)
    for shape in (:constant,:rise,:flash), multiple in (0.,0.01,0.1,0.5,0.99,1.,1.01,2.,4.,10.,100.),
        N in (2,8,32,128)
        Experiment.append_row(joinpath(path,"results.csv"),exposure_case(input,shape,multiple,N))
    end
end

abspath(PROGRAM_FILE)==(@__FILE__) && onset(only(ARGS))
