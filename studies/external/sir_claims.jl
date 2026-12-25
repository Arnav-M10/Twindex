# TaylorModels.jl proves the sharp claims about the SIR model again, on its own boxes.
#
# Claims (studies/results/best_fit, studies/results/ranges/claims.json): no parameter of the box
# meets the bound just below the best fit, and none outside the stated ranges of beta and gamma
# meets +-40 pupils. A box is excluded when the validated enclosure at one measurement time misses
# its data interval; otherwise its relatively longer side is halved. Nothing of Twindex is used
# but the data and the claims.
#
# Run: julia studies/external/sir_claims.jl claims.json name Q     (one JSON line per claim)
# claims.json: {name: {"bound": "a/b", "regions": [[beta_lo, beta_hi, gamma_lo, gamma_hi], ...]}}
include("sir_boxes.jl")

const LONG = (3 // 1, 9 // 10)                      # sides of the whole parameter box

function cover(region, b, Q)
    todo, excluded, tried = [region], 0, 0
    while !isempty(todo)
        box = pop!(todo)
        tried += 1
        if attempt(box, b, Q, 13) > 0
            excluded += 1
            continue
        end
        w = ((box[2] - box[1]) / LONG[1], (box[4] - box[3]) / LONG[2])
        maximum(w) < 1 // big(2)^30 && error("no proof near $(Float64.(box))")
        if w[1] >= w[2]
            m = (box[1] + box[2]) / 2
            push!(todo, [box[1], m, box[3], box[4]], [m, box[2], box[3], box[4]])
        else
            m = (box[3] + box[4]) / 2
            push!(todo, [box[1], box[2], box[3], m], [box[1], box[2], m, box[4]])
        end
        if tried % 50 == 0
            println(stderr, "tried $tried, excluded $excluded, waiting $(length(todo))")
        end
    end
    return excluded
end

function claim()
    name, Q = ARGS[2], parse(Int, ARGS[3])
    c = JSON3.read(read(ARGS[1], String))[name]
    b = frac(String(c.bound))
    regions = [frac.(String.(collect(r))) for r in c.regions]
    t0 = time()
    boxes = [cover(r, b, Q) for r in regions]
    println(JSON3.write((claim=name, bound=c.bound, regions=c.regions, Q=Q, boxes=boxes,
                         errors=ERRORS, seconds=round(time() - t0))))
end

claim()
