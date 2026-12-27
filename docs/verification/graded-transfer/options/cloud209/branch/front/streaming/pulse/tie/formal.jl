# Replay the native tangencies, retaining absolute moments at the selected
# interface. Run on the same frozen medium with two source representations.
using Titan.BezierVEF: bezier_layers!, bzcoef
using Titan.Constants: C_LIGHT, L_SUN

function layers(shells, smooth)
    nz = length(shells)
    r = [0.; first.(shells)]
    chi = getindex.(shells,2)
    S = last.(shells)
    rp = zeros(2nz+1)
    rp[1:2:end] .= r
    rp[2:2:end] .= (r[2:end]+r[1:end-1])/2
    sl = repeat(S;inner=2)
    cl,sr = copy(sl),copy(sl)
    smooth && bezier_layers!(sl,cl,sr,S,chi.*diff(r),nz)
    return (;rp,chi,sl,cl,sr)
end

formal(shells, zone, bath, smooth) = integrate(layers(shells,smooth),zone,bath)

function integrate(grid, zone, bath)
    (;rp,chi,sl,cl,sr) = grid
    nz = length(chi)
    face = 2zone+1
    R = rp[face]
    J = H = mu0 = sum0 = dif0 = 0.
    for j in face:-1:1
        p = rp[j]
        z(l) = sqrt((rp[l]-p)*(rp[l]+p))
        depth(l) = chi[(l+1)÷2]*(z(l+1)-z(l))
        I = bath
        inward = bath
        for l in 2nz:-1:j
            ex,a,b,c = bzcoef(depth(l))
            I = ex*I+a*sl[l]+b*sr[l]+c*cl[l]
            l==face && (inward=I)
        end
        for l in j:face-1
            ex,a,b,c = bzcoef(depth(l))
            I = ex*I+a*sr[l]+b*sl[l]+c*cl[l]
        end
        mu = z(face)/R
        s,d = I+inward,I-inward
        J += (mu-mu0)*(sum0+s)/4
        H += (mu-mu0)*((2mu0+mu)*dif0+(mu0+2mu)*d)/12
        mu0,sum0,dif0 = mu,s,d
    end
    return H/J, (4π*R)^2*H/L_SUN
end

function snapshots(visit,root)
    medium = Dict{Int,Vector{NTuple{3,Float64}}}()
    for line in Iterators.drop(eachline(joinpath(root,"medium.csv")),1)
        fields = split(line,',')
        shells = get!(medium,parse(Int,fields[1]),NTuple{3,Float64}[])
        @assert parse(Int,fields[2])==length(shells)+1
        push!(shells,Tuple(parse.(Float64,fields[3:5])))
    end
    for line in Iterators.drop(eachline(joinpath(root,"faces.csv")),1)
        f = split(line,',')
        step,zone = parse.(Int,f[1:2])
        bath = parse(Float64,f[3])*C_LIGHT/(4π)
        shells = pop!(medium,step)
        visit(step,zone,bath,shells,parse(Float64,f[4]))
    end
    @assert isempty(medium)
end

function main(root)
    println("step,zone,h_bezier,L_bezier,h_constant,L_constant")
    snapshots(root) do step,zone,bath,shells,original
        h,L = formal(shells,zone,bath,true)
        hc,Lc = formal(shells,zone,bath,false)
        @assert isapprox(h,original; rtol=1e-12)
        println(join((step,zone,h,L,hc,Lc),","))
    end
end
abspath(PROGRAM_FILE) == (@__FILE__) && main(ARGS[1])
