"""Intersection ledger for the graph, stack curves, and split matter surfaces."""
from math import prod

from fan import cox_terms, sr_ideal


def records(chow):
    d,h = chow.d,chow.h
    q2,q3 = chow.q
    deg = chow.degrees
    classes = {
        "graph_x_1": q2*q3*h*d["x"]*(d["y"]+d["f1"]+d["f2"]),
        "graph_x_2": q2*q3*h*d["x"]*((deg[10]-3)*h+d["y"]),
        "graph_t_1": q2*q3*h*d["t"]*d["y"],
        "graph_t_2": q2*q3*h*d["t"]*(deg[1]*h+d["y"]),
        "graph_s_1": q2*q3*h*d["s"]*(d["e0"]+d["x"]),
        "graph_s_2": q2*q3*h*d["s"]*(deg[1]*h+d["x"]),
        "graph_y_1": q2*q3*h*d["y"]*(d["e0"]+d["f0"]+d["f1"]+d["x"]),
        "graph_y_2": q2*q3*h*d["y"]*(deg[3]*h+d["x"]),
    }
    status = dict.fromkeys(classes,"class_only")
    status["graph_t_1"] = "certified_on_reference"
    status["graph_x_1"] = "certified_on_graph_member"
    status["graph_x_2"] = "certified_on_graph_member"
    sr = sr_ideal(chow.rays,chow.cones)
    for k in ("e0","e1","f0","f1","f2"):
        other = q3 if k.startswith("e") else q2
        line = d[k]*other*h**2
        classes[k+"_line"] = line*chow.p
        status[k+"_line"] = "uniform_line_cycle_on_general_smooth_member"
        if k.startswith("e"):
            classes[k+"_conic"] = 2*classes[k+"_line"]
            status[k+"_conic"] = "degree_scaling_on_general_smooth_member"
            for i, degree in deg.items():
                if degree > 0:
                    name = f"{k}_d{i}_curve"
                    classes[name] = degree*classes[k+"_line"]
                    status[name] = "degree_scaling_for_expected_dimension_total_cycle"
        for v in ("x","y","s","t"):
            if any(set(m) <= {k,v} for m in sr):
                continue
            needed = [i for i,term in cox_terms(True) if {k,v}.isdisjoint(term)]
            if 8 not in needed:
                name = f"{k}_section_{v}"
                classes[name] = line*d[v]
                status[name] = ("certified_by_X18B" if (k,v) in
                                {("e0","y"),("e1","y"),("f1","y"),("f2","y")} else "class_only")

    x_total = q2*q3*d["f1"]*(deg[6]*h+d["x"])*(deg[7]*h+d["x"])
    y_total = q2*q3*d["f1"]*(deg[6]*h+d["y"])*(deg[9]*h+d["y"])
    y_line = classes["f1_section_y"]
    x_line = classes["f1_line"]-y_line
    split = {"split_x_total":x_total,"split_y_total":y_total,
             "split_x_line":x_line,"split_y_line":y_line,
             "split_x_residual":x_total-x_line,"split_y_residual":y_total-y_line}
    classes.update(split)
    status.update(dict.fromkeys(split,"certified_reduced_cycle_on_reference"))
    return {name: {"status":status[name],**chow.pair(classes[name])} for name in sorted(classes)}
