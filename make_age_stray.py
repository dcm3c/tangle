# age_stray.fem: age_sector.fem with one extra, unconnected input point placed
# outside the model (beyond the outer radius, inside the bounding box) and
# listed FIRST, so every other point's index moves up by one.
#
# The point is on no triangle, so the mesher's "jettison unused vertices" step
# removes it and renumbers everything after it. Through 0.4.23 that step did
# not renumber the air-gap ring lists: every sliding-band reference then
# pointed at a different node (the inner ring at the outer ring's radius, the
# outer ring at the stator bore), with no error. The band of age_stray.fem,
# compared by node position, must be the same as age_sector.fem's (the two
# meshes differ slightly elsewhere, because the extra point changes the
# insertion order).
#
#   python make_age_stray.py age_sector.fem age_stray.fem
import sys
src, dst = sys.argv[1], sys.argv[2]
L = open(src).read().split('\n')
out = []; i = 0
while i < len(L):
    l = L[i]
    key = l.split('=')[0].strip().lower() if '=' in l else ''
    if key == '[numpoints]':
        n = int(l.split('=')[1]); out.append('[NumPoints] = %d' % (n + 1))
        first = L[i + 1].split('\t')
        out.append('\t'.join(['19', '19'] + first[2:]))
        out += L[i + 1:i + 1 + n]; i += 1 + n; continue
    if key in ('[numsegments]', '[numarcsegments]'):
        n = int(l.split('=')[1]); out.append(l)
        for r in L[i + 1:i + 1 + n]:
            t = r.split('\t'); t[0] = str(int(t[0]) + 1); t[1] = str(int(t[1]) + 1); out.append('\t'.join(t))
        i += 1 + n; continue
    out.append(l); i += 1
open(dst, 'w', newline='\n').write('\n'.join(out))
