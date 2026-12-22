# A complete paving of the SIR box by parametric Taylor models, to compare leaf counts and time
# with studies/sir_paving.py. Bisects the side that is widest relative to the parameter box.
# With lo hi, keeps the slab beta in [lo, hi] as the Twindex paving does; otherwise tries to
# prove the feasible set empty.
#
# Run: julia studies/external/sir_paving_tm.jl b Q max_seconds rule [lo hi]
# rule: "widest" (above) or "moves", the rule of the Twindex search: the side whose parameter
# moves the solution most, up to the first day on which the centre misses the datum by 1.5 b.
include("sir_boxes.jl")

"Daily I(t), in pupils, by RK4 (floating point, only to choose the side to bisect)."
function simulate(beta, gamma; n=200)
    f(s, i) = (-beta * s * i, beta * s * i - gamma * i)
    s, i, h, out = 760 / 763, 3 / 763, 1 / n, Float64[]
    for _ in 1:13
        for _ in 1:n
            a = f(s, i); b = f(s + h/2 * a[1], i + h/2 * a[2])
            c = f(s + h/2 * b[1], i + h/2 * b[2]); d = f(s + h * c[1], i + h * c[2])
            s += h/6 * (a[1] + 2b[1] + 2c[1] + d[1]); i += h/6 * (a[2] + 2b[2] + 2c[2] + d[2])
        end
        push!(out, 763i)
    end
    return out
end

function side(x, b, rule)
    rule == "widest" && return (x[2] - x[1]) / 3 >= (x[4] - x[3]) / (9 // 10) ? 1 : 3
    beta, gamma = Float64(x[1] + x[2]) / 2, Float64(x[3] + x[4]) / 2
    r, q, mid = Float64(x[2] - x[1]) / 2, Float64(x[4] - x[3]) / 2, simulate(beta, gamma)
    last = something(findfirst(abs.(mid .- DATA) .> 1.5b), 13)
    move(p, m) = maximum(max.(abs.(p .- mid), abs.(m .- mid))[1:last])
    return move(simulate(beta + r, gamma), simulate(beta - r, gamma)) >=
           move(simulate(beta, gamma + q), simulate(beta, gamma - q)) ? 1 : 3
end

function pave(b, Q, limit, rule, keep)
    root = [1 // 1, 4 // 1, 1 // 10, 1 // 1]
    attempt(BigInt.(numerator.(root)) .// BigInt.(denominator.(root)), b, Q, 3)
    empty!(ERRORS)
    t0, stack, out, tried = time(), [Rational{BigInt}.(root)], 0, 0
    while !isempty(stack) && time() - t0 < limit
        x = pop!(stack)
        !isempty(keep) && keep[1] <= x[1] && x[2] <= keep[2] && continue
        tried += 1
        if attempt(x, b, Q, 13) > 0
            out += 1
            continue
        end
        j = side(x, b, rule)
        at = (x[j] + x[j+1]) / 2
        for edge in keep
            x[1] < edge < x[2] && ((j, at) = (1, edge))
        end
        left, right = copy(x), copy(x)
        left[j+1], right[j] = at, at
        push!(stack, left, right)
    end
    println(JSON3.write((b=b, Q=Q, rule=rule, finished=isempty(stack), excluded=out, tried=tried, errors=ERRORS,
                         seconds=round(time() - t0, digits=1))))
end

pave(parse(Int, ARGS[1]), parse(Int, ARGS[2]), parse(Float64, ARGS[3]), ARGS[4],
     frac.(ARGS[5:end]))
