# Independent check of a Twindex twin pair with TaylorModels.jl's validated integrator.
# Reads the plain problem written by export_problem.py; uses nothing from Twindex.
# For each twin: integrate the ODE with interval initial values (states and the
# constant states that carry exact rationals), enclose the solution at every
# (integer, rescaled) measurement time, and check the enclosure lies inside
# [y - b, y + b]. Prints one JSON line per twin.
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

hexf(s) = parse(Float64, s)

function check(tw; orderQ=1, orderT=12, abstol=1e-20, maxsteps=50_000)
    N = tw.nvars
    body = join(tw.rhs, "\n    ")
    f! = eval(Meta.parse("function (dx, x, p, t)\n    $body\n    nothing\nend"))
    X0 = [interval(hexf(b[1]), hexf(b[2])) for b in tw.box]
    smax = Float64(maximum(m.s for m in tw.measurements))
    sp = JetSpace(2orderQ, ["ξ$i" for i in 1:N])
    t0 = time()
    sol = Base.invokelatest(ValidatedInteg.validated_integ3, f!, X0, 0.0, smax, orderQ, orderT, abstol, sp;
                            maxsteps=maxsteps, parse_eqs=false)
    elapsed = time() - t0
    tv = expansion_point(sol)
    nb = Vector(symmetric_box(N))
    reached = sup(interval(tv[end]) + domain(sol, lastindex(sol)))
    results = []
    for m in tw.measurements
        s = Float64(m.s)
        enc = nothing
        if m.s == 0
            enc = X0[m.state]
        else
            for n in 2:lastindex(sol)
                dom = domain(sol, n)
                absI = interval(tv[n]) + dom
                if issubset_interval(interval(s), absI)
                    δ = intersect_interval(interval(s) - interval(tv[n]), dom)
                    q = evaluate(evaluate(sol[n][m.state], δ), nb)
                    enc = enc === nothing ? q : intersect_interval(enc, q)
                end
            end
        end
        lo, hi = hexf(m.lo), hexf(m.hi)
        ok = enc !== nothing && inf(enc) >= lo && sup(enc) <= hi
        push!(results, (s=m.s, ok=ok, enc=enc === nothing ? nothing : [inf(enc), sup(enc)],
                        width=enc === nothing ? nothing : diam(enc), bound=[lo, hi]))
    end
    return (theta=tw.theta, steps=length(sol),
            excluded=any(r -> r.enc !== nothing && (r.enc[1] > r.bound[2] || r.enc[2] < r.bound[1]), results), reached=reached, seconds=round(elapsed, digits=2),
            all_ok=all(r.ok for r in results), max_enclosure_width=maximum(r -> something(r.width, Inf), results),
            failures=[r for r in results if !r.ok])
end

for tw in JSON3.read(read(ARGS[1], String))
    r = try
        check(tw)
    catch e
        (theta=tw.theta, error=sprint(showerror, e)[1:min(end, 300)])
    end
    println(JSON3.write(r)); flush(stdout)
end
