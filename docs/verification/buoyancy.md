# Finite differences near convection onset

At solver revision `6e05d49`, the production test passed 346 of 347
checks. The ABN02 derivative check D1 failed for the convective
velocity at node 38. This is the 100-zone test with analytic molecular
cooling after two accepted steps. The test uses the next proposal
4.5e6 s and backward Euler residual. The derivative is along a
normalized probe in solver coordinates. Nuclear reactions, neutrinos
and deuterium are enabled. This fixture is separate from the line
transfer calculation.

The original mask left eight of 99 interior velocity rows. Node 38
has nonzero velocity 0.0005044920221198464 cm/s and directional
derivative 0.8022815084474069 by automatic differentiation. Its best
relative error on the original six spacings was 2.27e−8. Its best
adjacent pair had maximum error 2.72e−6, above the 2e−6 limit.

| Spacing | Relative error |
|---:|---:|
| 1e−3 | 5.309e−3 |
| 3e−4 | 1.766e−4 |
| 1e−4 | 2.723e−6 |
| 3e−5 | 2.268e−8 |
| 1e−5 | 2.982e−10 |
| 3e−6 | 3.775e−11 |
| 1e−6 | 1.032e−10 |
| 1e−7 | 7.203e−10 |
| 1e−8 | 6.890e−9 |

From 1e−4 through 1e−5 the error decreases by a factor of
about 9,130 over a decade. This corresponds to order 3.96 for
the fourth-order stencil. Further refinement eventually increases
the error. The original grid ended while the truncation term was
still falling rapidly.

The revised D1 test keeps the original best-error requirement
on the original six spacings. For this class of rows it extends
the same spacing sequence by a decade, into the measured minimum.
It requires three consecutive errors below the original 2e−6
threshold anywhere on the extended grid. It repeats both checks
with the sine and cosine phase shifted by π/2. This changes where
a plateau may be demonstrated, and can admit a row that failed
the original pair criterion. All active rows use the same grid
and both directions. The solver, masks and other equations are
unchanged. This test cannot establish derivatives at the masked
complementarity corners.

## Reproduce the spacing sweep

Use the archived manifest and Julia 1.12.6. The probe below calls
the test helpers directly. Run `bin/titan test production` separately
with the normal environment for the full suite.

```sh
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 TITAN_GATES_ONLY=probe \
julia --compiled-modules=existing --startup-file=no -O0 -t1 --project=. -e '
include("test/test_production_gates.jl")
s,c,b = _state_abn02(nz=100,nsteps=2)
hs = [1e-2,3e-3,1e-3,3e-4,1e-4,3e-5,1e-5,3e-6,1e-6,3e-7,1e-7,3e-8,1e-8]
m = _fd5_check(s,c,b,s.dt_next,1.;eps_list=hs)
for j in 2:s.nz
    abs(s.w[j]) < 1e-12 && continue
    i = (j-1)*m.L.neqn+m.L.iw
    for (h,d) in zip(hs,m.fd[i,:])
        err = abs(m.Jv[i]-d)/max(abs(m.Jv[i]),abs(d),1e-10*m.per_eq_scale[m.L.iw],1e-30)
        println((j,s.w[j],m.Jv[i],h,d,err))
    end
end'
```
