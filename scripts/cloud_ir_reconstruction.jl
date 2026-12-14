# Offline prescribed-medium experiment only. Reconstruct a continuous
# source on the same projected disk and paths used in cloud_ir_diffusion.
include("cloud_ir_diffusion.jl")

# ∫₀¹ d exp(-d t) t^k dt. Below unity the Taylor remainder after
# order 18 is smaller than 1/19!. Above unity use integration by parts.
function moments4(d)
    if d < 1
        return ntuple(4) do k
            term = d
            total = term/(k+1)
            for i in 1:18
                term *= -d/i
                total += term/(k+i+1)
            end
            total
        end
    end
    e = exp(-d)
    a = -expm1(-d)/d-e
    b = 2a/d-e
    c = 3b/d-e
    (a,b,c,4c/d-e)
end

# Controls in traversal order. Return the intensity relative to the
# exit source, preserving the term of order 1/d for large depth.
function exit_offset(offset,B,d)
    a,b,c,e,f = B
    u,v,w,z = e-f,c-e,b-c,a-b
    p,q,r,s = moments4(d)
    exp(-d)*(offset+(a-f)) + 4u*p + 6(v-u)*q +
        4((w-v)-(v-u))*r + ((z-w)-2(w-v)+(v-u))*s
end

function radial_source(r,S)
    # Linear in r² through neighbouring shell volume means. At the
    # outside boundary extrapolate from the last two means.
    n = length(S)
    x = (3/5).*diff(r.^5)./diff(r.^3)
    function sample(k,x0)
        i = clamp(k-1,1,n-1)
        slope = (S[i+1]-S[i])/(x[i+1]-x[i])
        S[i]+slope*(x0-x[i]),slope
    end
    [sample(k,r[k]^2) for k in eachindex(r)],
    [first(sample(k,(r[k]^2+r[k+1]^2)/2)) for k in 1:n]
end

function smooth_flux(n,a)
    r = collect(0:n)./n
    grid = Rays.disk(r)
    S = 2 .- (3/5).*diff(r.^5)./diff(r.^3)
    surfaces,tangent = radial_source(r,S)
    power = zeros(n+1)
    storage = zeros(n)
    # Projected-area mean of z on each spherical face. Multiplying
    # dS/d(r²) by 2z gives the derivative along the chord.
    function controls(j,k,L)
        function at(i)
            x = Rays.height(r[i],r[j])
            y = Rays.height(r[i],r[j+1])
            z = (2/3)*(x+y-x*y/(x+y))
            value,slope = surfaces[i]
            value,2z*slope
        end
        lo,left = j==k ? (tangent[k],0.) : at(k)
        hi,right = at(k+1)
        b,c = lo+L*left/4,hi-L*right/4
        # All five Bernstein polynomials integrate to 1/5. The last
        # degree of freedom fixes the path mean while retaining the
        # same intensity source and slope on both sides of a face.
        middle = S[k] + ((S[k]-lo)+(S[k]-hi)+(S[k]-b)+(S[k]-c))
        B = (lo,b,middle,c,hi)
        minimum(B)>0 || error("Nonpositive control in the smooth test")
        B
    end
    top = 0
    for j in 1:n
        top += n-j+1
        A = grid.area[j]
        offset = 1-first(surfaces[end])
        # The analytic incoming boundary is S(1) = 1. Keep the offset
        # because extrapolating the field need not give exactly 1.
        for direction in (-1,1)
            for k in (direction<0 ? (n:-1:j) : (j:n))
                L = grid.length[top-(n-k)]
                B = controls(j,k,L)
                direction<0 && (B=reverse(B))
                i = direction<0 ? k+1 : k
                direction<0 && (power[i] -= A*offset)
                out = exit_offset(offset,B,a*L)
                # Integrate over this segment. The exit and entry
                # source values cancel exactly with those on the return
                # path. Remove that pair before rounding the smaller sum.
                storage[k] += A*(offset-out)
                offset = out
                direction>0 && (power[k+1] += A*out)
            end
        end
    end
    # Surface source contributions cancel between the two directions.
    measured = power[n÷2+1]/π
    defect = maximum(abs,diff(power)+storage)/maximum(abs,power)
    (;n,a,tau=a/n,measured,ratio=measured*(3a),defect)
end

if abspath(PROGRAM_FILE)==(@__FILE__)
    println("n,a,tau,measured,ratio,defect")
    for a in (128.,1024.,2.0^20,2.0^38), n in (16,32,64,128,256,512,1024)
        println(join(values(smooth_flux(n,a)),','))
    end
end
