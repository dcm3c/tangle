"""Write .poly twins of the generated Kelvin half-model (our own geometry).

Upper half-disk r=20 with an anti-periodic diameter through the origin; Kelvin
exterior half-disk r=5 with its own anti-periodic diameter; periodic Kelvin arcs
pairing main 0-90 <-> exterior 90-180 and main 90-180 <-> exterior 0-90.

  kelvin_half.poly   exterior centred at (30,0): apart from the main disk
  kelvin_touch.poly  exterior centred at (25,0): it TOUCHES the main disk at
                     (20,0), so that node ends both arcs of one periodic pair
                     and both anti-periodic diameters

usage: python make_kelvin_poly.py <outdir>
"""
import sys

out_dir = sys.argv[1]


def write(fn, cx, comment):
    touch = (cx - 5 == 20)
    pts = [(0, 0), (20, 0), (0, 20), (-20, 0), (cx, 0), (cx + 5, 0), (cx, 5)]
    if not touch:
        pts.append((cx - 5, 0))
    left = 2 if touch else len(pts)           # exterior's left end (1-based)
    coil0 = len(pts) + 1
    pts += [(5, 6), (9, 6), (9, 10), (5, 10)]
    L = [f"# {fn} - {comment}", f"{len(pts)} 2 0 1"]
    L += [f"{i + 1} {x} {y} 0" for i, (x, y) in enumerate(pts)]
    segs = [(4, 1, 20), (1, 2, 20),            # main diameter, anti-periodic
            (left, 5, 21), (5, 6, 21),         # exterior diameter, anti-periodic
            (coil0, coil0 + 1, 1), (coil0 + 1, coil0 + 2, 1),
            (coil0 + 2, coil0 + 3, 1), (coil0 + 3, coil0, 1)]
    L.append(f"{len(segs)} 1")
    L += [f"{i + 1} {a} {b} {m}" for i, (a, b, m) in enumerate(segs)]
    L += ["0", "3", "1 0 12 1 1", "2 7 8 2 0.5", f"3 {cx} 2 1 0.2"]
    arcs = [(2, 3, 10), (3, 4, 11),            # main 0-90 (A), 90-180 (B)
            (6, 7, 11), (7, left, 10)]         # exterior 0-90 (B), 90-180 (A)
    L.append(f"{len(arcs)} 1")
    L += [f"{i + 1} {a} {b} 90 5 {m}" for i, (a, b, m) in enumerate(arcs)]
    decl = [(10, 0), (11, 0), (20, 1), (21, 1)]
    L.append(f"{len(decl)}")
    L += [f"{i + 1} {m} {m} {t}" for i, (m, t) in enumerate(decl)]
    open(f"{out_dir}/{fn}", "w", newline="\n").write("\n".join(L) + "\n")


write("kelvin_half.poly", 30, "Kelvin half-model, exterior apart from the main disk")
write("kelvin_touch.poly", 25, "Kelvin half-model, exterior TOUCHING the main disk at (20,0)")
print("written")
