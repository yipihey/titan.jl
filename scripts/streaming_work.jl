# Radiation pressure work on a vacuum solution at r=1. Only the
# reconstruction is under test. Supply the exact angular moments.
using Titan
using Titan.Residuals: _radiation_face_energy
using Titan.MultigroupRad: vefq

function streaming_work(n, u, source)
    # The four shells centred around r=1 contain both reconstruction stencils.
    r = [1.0+i/n for i in -2:2]
    rc = [(a+b)/2 for (a,b) in zip(r,r[2:end])]
    # Uniform surface brightness fills mu in [mu0,1]. For a point
    # source hold luminosity fixed instead. E(1)=1 in both cases.
    mu0(x) = sqrt(1-(source/x)^2)
    f(x) = (1+mu0(x)+mu0(x)^2)/3
    primitive(x) = source==0 ? 3x : (x^3-(x^2-source^2)^(3/2))/(1-mu0(1))
    E = [(primitive(b)-primitive(a))/(b^3-a^3) for (a,b) in zip(r,r[2:end])]
    fl,fr = f(rc[2]),f(rc[3])
    q = vefq(fl,fr,r[2],r[3],r[4],true)
    face = _radiation_face_energy(E,r,rc,u,3,4)
    pressure = if isdefined(Titan.Residuals,:_thin_work_pressure)
        Titan.Residuals._thin_work_pressure(fl,fr,rc[2],r[3],rc[3],face)
    else
        # af78d1e applies the spherical correction to the face energy.
        Titan.Residuals._donor_pressure(fl,fr,q,u,face)
    end
    # Independent interpolation of the dimensionless moment at r=1.
    prediction = face*(fl+fr)/2
    exact = f(1)
    (;source,n,u,exact,face,q,pressure,error=pressure-exact,
      prediction,prediction_error=prediction-exact)
end

function streaming_report(io)
    header = true
    for source in (0.,0.5), u in (-1.,1.), n in (8,16,32,64,128,256,512)
        row = streaming_work(n,u,source)
        all(isfinite,values(row)) || error("Nonfinite result")
        header && println(io,join(keys(row),","))
        header = false
        println(io,join(values(row),","))
    end
end

abspath(PROGRAM_FILE)==(@__FILE__) && streaming_report(stdout)
