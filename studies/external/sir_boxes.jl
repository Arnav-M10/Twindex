# The natural competitor on the SIR pavings: parametric Taylor models (TaylorModels.jl).
# For each excluded leaf of a Twindex paving, integrate the SIR system over the whole leaf with
# beta and gamma as constant states, expanded to order Q, and ask whether some enclosure at a
# measurement time is disjoint from its data interval (floating-point intervals, no certificate).
#
# Run: julia studies/external/sir_boxes.jl leaves.json b Q part parts
# leaves.json: [[beta_lo, beta_hi, gamma_lo, gamma_hi], ...] as fraction strings.
using TaylorModels, TaylorModels.ValidatedInteg, IntervalArithmetic, JSON3

# TaylorModels.jl 0.13.1: `validated_integ` (and `validated_integ2`) do not enclose the terms cut
# at order Q in the initial-value variables, nor propagate earlier remainders, so on boxes of
# visible width they miss true solutions. `validated_integ3` keeps every truncation and rounding
# error in the remainders; as shipped it stops on an ambiguous `evaluate`, which these methods
# (the package's own routine) resolve.
for N in 1:60, C in (Float64, Interval{Float64})
    @eval TaylorModels.evaluate(tm::TaylorModel1{TaylorModelN{$N,$C,Float64},Float64},
                                a::Interval{Float64}) = TaylorModels.__evaluate!(zero(tm[0]), tm, a)
end

const DATA = [8, 26, 76, 225, 298, 258, 233, 189, 128, 68, 29, 14, 4]

function sir!(dx, x, p, t)
    new = x[3] * x[1] * x[2]
    dx[1] = -new
    dx[2] = new - x[4] * x[2]
    dx[3] = zero(x[3])
    dx[4] = zero(x[4])
    nothing
end

"First day whose enclosure excludes the box, or 0; stops integrating at the horizon."
function excluding_day(box, b, Q, horizon; T=10, abstol=1e-12)
    iv(a) = interval(BigInt(numerator(a)) // BigInt(denominator(a)))
    f(a, c) = interval(inf(interval(Float64, a)), sup(interval(Float64, c)))
    X0 = [interval(Float64, 760 // 763), interval(Float64, 3 // 763), f(box[1], box[2]),
          f(box[3], box[4])]
    sp = JetSpace(2Q, ["ξ$i" for i in 1:4])
    sol = ValidatedInteg.validated_integ3(sir!, X0, 0.0, Float64(horizon), Q, T, abstol, sp;
                          maxsteps=4000, parse_eqs=false)
    nb = Vector(symmetric_box(4))
    tv = expansion_point(sol)
    for day in 1:horizon
        enc = nothing
        for n in 2:lastindex(sol)
            dom = domain(sol, n)
            if issubset_interval(interval(Float64(day)), interval(tv[n]) + dom)
                δ = intersect_interval(interval(Float64(day)) - interval(tv[n]), dom)
                q = evaluate(evaluate(sol[n][2], δ), nb)
                enc = enc === nothing ? q : intersect_interval(enc, q)
            end
        end
        enc === nothing && return 0
        lo, hi = (DATA[day] - b) // 763, (DATA[day] + b) // 763
        (inf(enc) > hi || sup(enc) < lo) && return day
    end
    return 0
end

frac(s) = (p = split(s, '/'); length(p) == 2 ? parse(BigInt, p[1]) // parse(BigInt, p[2]) :
           parse(BigInt, s) // 1)

function attempt(box, b, Q, horizon)
    try
        return excluding_day(box, b, Q, horizon)
    catch
        return 0
    end
end

function main()
    boxes = [frac.(String.(collect(x))) for x in JSON3.read(read(ARGS[1], String))]
    b, Q, part, parts = parse.(Int, ARGS[2:5])
    attempt(boxes[1], b, Q, 5)                      # compile before timing
    done, total, t0 = 0, 0, time()
    for k in part:parts:length(boxes)
        total += 1
        done += attempt(boxes[k], b, Q, 13) > 0
    end
    println(JSON3.write((b=b, Q=Q, excluded=done, leaves=total,
                         seconds=round(time() - t0, digits=1))))
end

abspath(PROGRAM_FILE) == @__FILE__() && main()
