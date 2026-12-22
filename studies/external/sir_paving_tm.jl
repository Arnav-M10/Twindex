# A complete paving of the SIR box by parametric Taylor models, to compare leaf counts and time
# with studies/sir_paving.py. Bisects the side that is widest relative to the parameter box.
# With lo hi, keeps the slab beta in [lo, hi] as the Twindex paving does; otherwise tries to
# prove the feasible set empty.
#
# Run: julia studies/external/sir_paving_tm.jl b Q max_seconds [lo hi]
include("sir_boxes.jl")

function pave(b, Q, limit, keep)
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
        j = (x[2] - x[1]) / 3 >= (x[4] - x[3]) / (9 // 10) ? 1 : 3
        at = (x[j] + x[j+1]) / 2
        for edge in keep
            x[1] < edge < x[2] && ((j, at) = (1, edge))
        end
        left, right = copy(x), copy(x)
        left[j+1], right[j] = at, at
        push!(stack, left, right)
    end
    println(JSON3.write((b=b, Q=Q, finished=isempty(stack), excluded=out, tried=tried, errors=ERRORS,
                         seconds=round(time() - t0, digits=1))))
end

pave(parse(Int, ARGS[1]), parse(Int, ARGS[2]), parse(Float64, ARGS[3]), frac.(ARGS[4:end]))
