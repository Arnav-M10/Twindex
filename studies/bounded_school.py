"""Budgeted paired runs. Keep the live frontier as unresolved leaves."""

import sys
import time

import combine_search as s
from audit_saved import audit
from flu_models import problem
from order_search import Model

from twindex.ode_bounds import make_certificate_bounds_ode


def run(key, mode, seconds):
    t = time.process_time()
    p = problem(key, 20)
    model = Model(p)
    s.SINGLE = mode == "single"
    s.TOL = 1e-5
    tree = {"status": "unresolved"}
    todo = [(p.box, tree, 0)]
    cs = []
    while todo and time.process_time() - t < seconds and len(cs) < 60:
        box, node, depth = todo.pop()
        if depth >= 35:
            todo.append((box, node, depth))
            break
        ok, _, c = s.decide(model, box, 2, (4, 8, 16, 32), True)
        if ok:
            node.update(status="outside", candidate=len(cs))
            cs.append(c)
        else:
            j = max(
                range(len(box)), key=lambda i: (box[i][1] - box[i][0]) / (p.box[i][1] - p.box[i][0])
            )
            x, y = box[j]
            mid = (x + y) / 2
            kids = [{"status": "unresolved"} for _ in range(2)]
            node.clear()
            node.update(split=j, at=str(mid), children=kids)
            for side, kid in zip(((mid, y), (x, mid)), reversed(kids), strict=True):
                todo.append((box[:j] + (side,) + box[j + 1 :], kid, depth + 1))
        print(len(cs), len(todo), time.process_time() - t, flush=True)
    obj = make_certificate_bounds_ode(p, [], tree, p.box[0][1] - p.box[0][0] if todo else 0)
    obj["candidates"] = cs
    print("search_cpu", time.process_time() - t, flush=True)
    audit(key + "-" + mode, obj)


if __name__ == "__main__":
    run(sys.argv[1], sys.argv[2], float(sys.argv[3]))
