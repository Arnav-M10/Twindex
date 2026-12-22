# Two repairs to TaylorModels.jl 0.13.1, needed to run `validated_integ3`. Neither changes the
# mathematics; both only let the package's own code run where it would otherwise throw.
#
# Why this routine: `validated_integ` (and `validated_integ2`) do not enclose the terms cut at
# order Q in the initial-value variables, nor propagate earlier remainders, so on boxes of visible
# width they miss true solutions. `validated_integ3` keeps these errors in the remainders.
#
# 1. `evaluate` of its output at an interval is ambiguous: name the package's own routine.
for N in 1:60, C in (Float64, Interval{Float64})
    @eval TaylorModels.evaluate(tm::TaylorModel1{TaylorModelN{$N,$C,Float64},Float64},
                                a::Interval{Float64}) = TaylorModels.__evaluate!(zero(tm[0]), tm, a)
end

# 2. `_validation3!` refers to an undefined `t0` when a step shrinks to zero, so the integration
#    throws and loses the part already validated. The current time there is `t[0]`.
let path = joinpath(pkgdir(TaylorModels), "src", "valid_integ", "validated_integ3.jl"),
    source = read(path, String),
    body = source[findfirst("function _validation3!(f!,", source)[1]:end],
    wrong = "_ulp_step(t0, sign_tstep)"

    count(wrong, body) == 1 || error("TaylorModels.jl has changed: review this repair")
    Core.eval(ValidatedInteg,
              Meta.parse(replace(body, wrong => "_ulp_step(t[0], sign_tstep)"), 1)[1])
end
