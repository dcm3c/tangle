"""Derive two fixtures from kelvin_half.fem (our own generated Kelvin half-model).

  kelvin_arcround.fem  the two arcs of periodic pair KelvinA get angles that
                       differ only in the last digits (90.00000000000001 and
                       89.99999999999999, max segment 5), so ceil(angle/maxseg)
                       is 19 for one and 18 for the other.
  kelvin_touch.fem     the exterior half-disk is moved 5 to the left so that it
                       TOUCHES the main half-disk at (20,0): that node is then an
                       end of both arcs of pair KelvinA (and of both diameters).

usage: python make_kelvin_variants.py kelvin_half.fem <outdir>
"""
import sys

src, out = sys.argv[1], sys.argv[2]
raw = open(src, 'rb').read().decode('utf-8')
nl = '\r\n' if '\r\n' in raw else '\n'
L = raw.split(nl)


def section(lines, name):
    i = next(k for k, l in enumerate(lines) if l.startswith('[' + name + ']'))
    return i, int(lines[i].split('=')[1])


# --- kelvin_arcround -------------------------------------------------------
A = list(L)
i, n = section(A, 'NumArcSegments')
rows = [A[i + 1 + k].split('\t') for k in range(n)]
assert rows[0][:5] == ['1', '2', '90', '5', '1'] and rows[3][:5] == ['6', '7', '90', '5', '1']
rows[0][2] = '90.00000000000001'    # first arc of KelvinA: ceil(18.000000000000004) = 19
rows[3][2] = '89.99999999999999'    # second arc:           ceil(17.999999999999996) = 18
for k in range(n):
    A[i + 1 + k] = '\t'.join(rows[k])
open(out + '/kelvin_arcround.fem', 'wb').write(nl.join(A).encode('utf-8'))

# --- kelvin_touch ----------------------------------------------------------
T = list(L)
i, n = section(T, 'NumPoints')
pts = [T[i + 1 + k].split('\t') for k in range(n)]
# exterior half-disk points are 4..7: centre (30,0), (35,0), (30,5), (25,0)
assert [p[:2] for p in pts[4:8]] == [['30', '0'], ['35', '0'], ['30', '5'], ['25', '0']]
for k in (4, 5, 6):
    pts[k][0] = str(int(pts[k][0]) - 5)          # centre (25,0), (30,0), (25,5)
del pts[7]                                        # (25,0) -> coincides with main (20,0) = point 1
T[i] = f'[NumPoints] = {n - 1}'
T[i + 1:i + 1 + n] = ['\t'.join(p) for p in pts]


def remap(v):                                     # old point index -> new
    v = int(v)
    return str(1 if v == 7 else (v - 1 if v > 7 else v))


for name in ('NumSegments', 'NumArcSegments'):
    i, n = section(T, name)
    for k in range(n):
        w = T[i + 1 + k].split('\t')
        w[0], w[1] = remap(w[0]), remap(w[1])
        T[i + 1 + k] = '\t'.join(w)
i, n = section(T, 'NumBlockLabels')
w = T[i + n].split('\t')
assert w[:2] == ['30', '2']
w[0] = '25'                                       # exterior label moves with its region
T[i + n] = '\t'.join(w)
open(out + '/kelvin_touch.fem', 'wb').write(nl.join(T).encode('utf-8'))
print("written")
