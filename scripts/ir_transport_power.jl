# Power divided by c. The blended face equation is
# R = (1-w) M + w (L-P), for momentum residual M, lab power L,
# ray power P and Titan's existing streaming weight w. Use L-wR
# in both neighboring energy rows. This elementary row operation
# leaves the roots unchanged. Expand to avoid subtracting the much
# larger lab power near w=1. At w=0 the original lab row is exact.
@inline function ir_transport_power(w,lab,ray,momentum)
    (1-w)*((1+w)*lab-w*momentum)+w*w*ray
end
