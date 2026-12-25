# Independent re-check of an infeasibility proof for the model with a stage in bed
# (S' = -beta S I, I' = beta S I - gamma I, B' = gamma I - delta B; B observed) by parametric
# Taylor models (TaylorModels.jl), which share no code, candidate or theory with Twindex.
#
# Input: boxes [[beta_lo, beta_hi, gamma_lo, gamma_hi, delta_lo, delta_hi, day], ...] as fraction
# strings (day: integrate only to this day; any day's exclusion is enough), which tile the parameter box (checked exactly by studies/stage_tm_check.py). Each box
# is integrated with the three parameters as constant states; it is excluded if the enclosure of
# B on some day is disjoint from the data interval. A box that is not excluded is bisected along
# its relatively widest side, up to a given number of attempts per input box.
#
# Run: julia studies/external/stage_boxes_tm.jl boxes.json b Q part parts max_attempts out.json
# The output is saved after every box; the same command continues an interrupted run.
using TaylorModels, TaylorModels.ValidatedInteg, IntervalArithmetic, JSON3

include("taylormodels_fixes.jl")

const DATA = [8, 26, 76, 225, 298, 258, 233, 189, 128, 68, 29, 14, 4]
const WIDTH = (5 // 1, 14 // 5, 19 // 10)            # sides of the full box

function stage!(dx, x, p, t)
    new = x[4] * x[1] * x[2]
    out = x[5] * x[2]
    dx[1] = -new
    dx[2] = new - out
    dx[3] = out - x[6] * x[3]
    dx[4] = zero(x[4])
    dx[5] = zero(x[5])
    dx[6] = zero(x[6])
    nothing
end

"First day whose enclosure of B excludes the box, or 0."
function excluding_day(box, b, Q; T=10, abstol=1e-12, horizon=13)
    f(a, c) = interval(inf(interval(Float64, a)), sup(interval(Float64, c)))
    X0 = [interval(Float64, 759 // 763), interval(Float64, 1 // 763), interval(Float64, 3 // 763),
          f(box[1], box[2]), f(box[3], box[4]), f(box[5], box[6])]
    sp = JetSpace(2Q, ["ξ$i" for i in 1:6])
    sol = ValidatedInteg.validated_integ3(stage!, X0, 0.0, Float64(horizon), Q, T, abstol, sp;
                          maxsteps=6000, parse_eqs=false)
    nb = Vector(symmetric_box(6))
    tv = expansion_point(sol)
    for day in 1:horizon
        enc = nothing
        for n in 2:lastindex(sol)
            dom = domain(sol, n)
            if issubset_interval(interval(Float64(day)), interval(tv[n]) + dom)
                δ = intersect_interval(interval(Float64(day)) - interval(tv[n]), dom)
                q = evaluate(evaluate(sol[n][3], δ), nb)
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
show_frac(q) = denominator(q) == 1 ? string(numerator(q)) : "$(numerator(q))/$(denominator(q))"

const ERRORS = Dict{String,Int}()

function attempt(box, b, Q, horizon)
    try
        return excluding_day(box, b, Q; horizon=horizon)
    catch e
        e isa InterruptException && rethrow()
        key = first(sprint(showerror, e), 80)
        ERRORS[key] = get(ERRORS, key, 0) + 1
        return 0
    end
end

function main()
    boxes = [frac.(String.(collect(x))) for x in JSON3.read(read(ARGS[1], String))]
    b, Q, part, parts, limit = parse.(Int, ARGS[2:6])
    attempt(boxes[1][1:6], b, Q, 2)                      # compile before timing
    empty!(ERRORS)
    out, rows, before = ARGS[7], Any[], 0.0
    if isfile(out)                                       # resume a run that was interrupted
        old = JSON3.read(read(out, String))
        (old.b, old.Q, old.part, old.parts, old.limit) == (b, Q, part, parts, limit) ||
            error("$out belongs to another run")
        append!(rows, old.rows)
        before = old.seconds
        for (key, n) in old.errors
            ERRORS[String(key)] = n
        end
    end
    finished, t0 = Set(r.index for r in rows), time()
    save() = (write(out * ".tmp", JSON3.write((b=b, Q=Q, part=part, parts=parts, limit=limit, rows=rows,
                  errors=ERRORS, seconds=round(before + time() - t0, digits=1))));
              mv(out * ".tmp", out; force=true))
    for k in part:parts:length(boxes)
        k - 1 in finished && continue
        horizon = Int(boxes[k][7])
        stack, pieces, tried, open = [boxes[k][1:6]], Vector{Vector{String}}(), 0, Vector{Vector{String}}()
        while !isempty(stack)
            x = pop!(stack)
            if tried >= limit
                push!(open, show_frac.(x))
                continue
            end
            tried += 1
            if attempt(x, b, Q, horizon) > 0
                push!(pieces, show_frac.(x))
                continue
            end
            j = argmax([(x[2i] - x[2i-1]) / WIDTH[i] for i in 1:3])
            at = (x[2j-1] + x[2j]) / 2
            left, right = copy(x), copy(x)
            left[2j], right[2j-1] = at, at
            push!(stack, left, right)
        end
        push!(rows, (index=k - 1, tried=tried, excluded=pieces, open=open))
        save()
        if length(rows) % 20 == 0
            println(stderr, "part $part: $(length(rows)) boxes, $(round(time() - t0)) s"); flush(stderr)
        end
    end
    save()
end

abspath(PROGRAM_FILE) == @__FILE__() && main()
