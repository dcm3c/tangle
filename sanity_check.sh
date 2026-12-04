#!/bin/bash
# sanity_check.sh -- run tangle over the full test battery and flag any mesh that
# is INVALID (inverted or degenerate triangles) or fails to terminate. Run this
# after any mesh-affecting change to confirm nothing regressed.
#
#   ./sanity_check.sh                 # ./tangle.exe (or ./tangle), -pq30, 60s timeout
#   ANGLE=33 ./sanity_check.sh        # different quality angle
#   TANGLE=./other.exe ./sanity_check.sh
#
# This checks VALIDITY + TERMINATION only (the "did I break it" guard). It does
# NOT check byte-identity against a reference -- that's a separate, stricter test.
# Known residual NOT caught here: test_orig at -pq33aA (FEMM path) still caps the
# Steiner budget; see CLAUDE.md.

cd "$(dirname "$0")" || exit 1

TANGLE="${TANGLE:-./tangle.exe}"
[ -x "$TANGLE" ] || TANGLE=./tangle
TIMEOUT="${TIMEOUT:-60}"
ANGLE="${ANGLE:-30}"

# .poly battery: normal + hard + ex/ + test_orig. Missing files are skipped.
# (ex/box is deliberately omitted: its 'outer box' is a single segment, so it
#  encloses no area -- Triangle and tangle both produce an empty mesh, and
#  tangle now reports that as an error rather than writing empty output.)
POLY="myExample rmb motor1 motor2 roters1b CircleOnBoundary bubbles dslim1 \
bigGrid2 grid2 grid3 grid4 lrk two_circles wedge_pbc adjpbc nearline vf test_orig kelvin_half kelvin_touch corridor_spur \
ex/A ex/airfoil_exterior ex/airfoil_interior ex/double_hex ex/double_hex3 ex/la"

# .fem battery: native FEMM reader; outputs <base>.node/.ele (no .1.).
# 2horseAGE is the PBC+AGE exerciser (5 anti-periodic pairs + air gap element).
FEM="Antunes lrk my_SPM_motor roters1b bigModel TinyTriAngleTest 2horseAGE 2horseAGE_dup kelvin_half kelvin_half_auxfirst age_sector age_stray kelvin_arcround kelvin_touch"

# Other FEMM physics (heat .feh, electrostatics .fee): BdryFormat numbering for
# periodic/anti-periodic differs per physics type and nothing else covers it.
OTHER="heat_rad.feh heat_per.feh heat_anti.feh strips.fee"

# Inputs that MUST be refused, as input:expected-exit pairs. pbc_mismatch: a
# periodic boundary whose two sides cannot be paired is a mesh error (4), never a
# silent natural boundary. badseg_idx / badarc_idx: a segment or arc naming a
# vertex outside the vertex list is a parse error (3); before the check it was
# undefined behavior (segfault or runaway memory in the arc chordizer).
NEG_POLY="pbc_mismatch:4 badseg_idx:3 badarc_idx:3"
# FEMM inputs that MUST be refused. age_twocopy: one air-gap property shared by
# two copies of a machine (non-concentric arcs); age_span100: a single clean band
# spanning 100 degrees, which cannot tile a circle. Both overran the AGE ring
# buffers and died with heap corruption after writing output (before 0.4.22).
# pbc_foursegs / pbc_oneseg: a periodic property on four segments, or on one. It
# must be on exactly two; these used to mesh with only a console warning and the
# boundary silently left open (natural), i.e. a wrong answer.
NEG_FEM="age_twocopy:3 age_span100:3 pbc_foursegs:3 pbc_oneseg:3"

# Fast O(n) validity check. Prints "<tris> <inverted> <degenerate>" or "ERR".
chk() {  # $1=node $2=ele
  python - "$1" "$2" <<'PY'
import sys
try:
    V={}
    L=open(sys.argv[1]).read().split('\n'); nn=int(L[0].split()[0]); i=1; c=0
    while c<nn:
        t=L[i].split(); i+=1
        if not t or t[0].startswith('#'): continue
        V[int(t[0])]=(float(t[1]),float(t[2])); c+=1
    L=open(sys.argv[2]).read().split('\n'); ne=int(L[0].split()[0]); i=1; c=0
    inv=deg=0
    while c<ne:
        t=L[i].split(); i+=1
        if not t or t[0].startswith('#'): continue
        a,b,cc=int(t[1]),int(t[2]),int(t[3]); c+=1
        p,q,r=V[a],V[b],V[cc]
        ar=(q[0]-p[0])*(r[1]-p[1])-(q[1]-p[1])*(r[0]-p[0])
        if ar<-1e-12: inv+=1
        elif abs(ar)<1e-12: deg+=1
    print(f"{ne} {inv} {deg}")
except Exception:
    print("ERR")
PY
}

pass=0; fail=0; skip=0

run_case() {  # $1=input-arg  $2=flags  $3=node  $4=ele  $5=label
  local arg="$1" flags="$2" node="$3" ele="$4" label="$5"
  rm -f "$node" "$ele" "${node%.node}.pbc"   # stale .pbc would let a pairing check pass vacuously
  local t0 t1 e
  t0=$(date +%s.%N)
  timeout "$TIMEOUT" $TANGLE $flags "$arg" >/dev/null 2>&1; e=$?
  t1=$(date +%s.%N)
  local dt; dt=$(awk "BEGIN{printf \"%.2f\", $t1-$t0}")
  if [ $e -eq 124 ]; then
    printf "%-26s %10s %6s %6s  %6ss  *** HANG ***\n" "$label" - - - "$dt"; fail=$((fail+1)); return
  fi
  if [ $e -ne 0 ]; then
    printf "%-26s %10s %6s %6s  %6ss  *** exit=%d ***\n" "$label" - - - "$dt" "$e"; fail=$((fail+1)); return
  fi
  if [ ! -f "$ele" ]; then
    printf "%-26s %10s %6s %6s  %6ss  *** NO OUTPUT ***\n" "$label" - - - "$dt"; fail=$((fail+1)); return
  fi
  local out; out=$(chk "$node" "$ele")
  local tris inv deg; read tris inv deg <<< "$out"
  if [ "$tris" = "ERR" ]; then
    printf "%-26s %10s %6s %6s  %6ss  *** check error ***\n" "$label" - - - "$dt"; fail=$((fail+1)); return
  fi
  if [ "${inv:-0}" != "0" ] || [ "${deg:-0}" != "0" ]; then
    printf "%-26s %10s %6s %6s  %6ss  <<< FAIL (invalid)\n" "$label" "$tris" "$inv" "$deg" "$dt"; fail=$((fail+1))
  else
    printf "%-26s %10s %6s %6s  %6ss  ok\n" "$label" "$tris" "$inv" "$deg" "$dt"; pass=$((pass+1))
  fi
}

echo "tangle = $TANGLE   |   -pq${ANGLE}   |   timeout ${TIMEOUT}s"
printf "%-26s %10s %6s %6s  %7s  %s\n" "case" "tris" "inv" "deg" "time" "status"
printf -- "----------------------------------------------------------------------\n"

for f in $POLY; do
  [ -f "${f}.poly" ] || { skip=$((skip+1)); continue; }
  run_case "$f" "-pq${ANGLE} -e -Q" "${f}.1.node" "${f}.1.ele" "$f"
done
for f in $FEM; do
  [ -f "${f}.fem" ] || { skip=$((skip+1)); continue; }
  run_case "${f}.fem" "" "${f}.node" "${f}.ele" "${f}.fem"
done
for f in $OTHER; do
  [ -f "$f" ] || { skip=$((skip+1)); continue; }
  run_case "$f" "" "${f%.*}.node" "${f%.*}.ele" "$f"
done
for fx in $NEG_POLY; do
  f=${fx%%:*}; want=${fx##*:}
  [ -f "${f}.poly" ] || { skip=$((skip+1)); continue; }
  rm -f "${f}.1.node" "${f}.1.ele"
  timeout "$TIMEOUT" $TANGLE -pq${ANGLE} -Q "${f}.poly" >/dev/null 2>&1; e=$?
  if [ $e -eq "$want" ] && [ ! -f "${f}.1.node" ]; then
    printf "%-26s %10s %6s %6s  %7s  ok (refused, exit %d)\n" "$f" - - - - "$e"; pass=$((pass+1))
  else
    extra=""; [ -f "${f}.1.node" ] && extra=", output written"
    printf "%-26s %10s %6s %6s  %7s  <<< FAIL (expected exit %d, got %d%s)\n" "$f" - - - - "$want" "$e" "$extra"; fail=$((fail+1))
  fi
done
for fx in $NEG_FEM; do
  f=${fx%%:*}; want=${fx##*:}
  [ -f "${f}.fem" ] || { skip=$((skip+1)); continue; }
  rm -f "${f}.node" "${f}.ele" "${f}.pbc"
  timeout "$TIMEOUT" $TANGLE -Q "${f}.fem" >/dev/null 2>&1; e=$?
  if [ $e -eq "$want" ] && [ ! -f "${f}.node" ]; then
    printf "%-26s %10s %6s %6s  %7s  ok (refused, exit %d)\n" "${f}.fem" - - - - "$e"; pass=$((pass+1))
  else
    extra=""; [ -f "${f}.node" ] && extra=", output written"
    printf "%-26s %10s %6s %6s  %7s  <<< FAIL (expected exit %d, got %d%s)\n" "${f}.fem" - - - - "$want" "$e" "$extra"; fail=$((fail+1))
  fi
done

# ---- Pairing / periodic-boundary checks on the outputs produced above ----
# These guard bugs that leave a VALID mesh behind (so the checks above pass)
# while the .pbc is wrong: the AGE ring shift after a node merge, and the
# Kelvin-corner desync that silently unpaired an anti-periodic diameter.
check() {  # $1=label $2=0/1 ok $3=detail
  if [ "$2" = 1 ]; then printf "%-26s %s  ok
" "$1" "$3"; pass=$((pass+1))
  else printf "%-26s %s  <<< FAIL
" "$1" "$3"; fail=$((fail+1)); fi
}
# .pbc summary: "<pairs> <types> <axis-nodes> <axis-paired>" (axis = nodes on y=0)
pbcinfo() {  # $1=node $2=pbc (may be missing)
  python - "$1" "$2" <<'PY2'
import sys,os
L=open(sys.argv[1]).read().splitlines(); n=int(L[0].split()[0])
ax={int(L[i].split()[0]) for i in range(1,n+1) if abs(float(L[i].split()[2]))<1e-9}
pr=set(); ty=set(); m=0
if os.path.exists(sys.argv[2]):
    P=open(sys.argv[2]).read().splitlines(); m=int(P[0])
    for i in range(1,m+1):
        t=P[i].split(); pr.add(int(t[1])); pr.add(int(t[2])); ty.add(t[3])
print(m, "+".join(sorted(ty)) or "-", len(ax), len(ax&pr))
PY2
}
printf -- "----------------------------------------------------------------------
"
if [ -f 2horseAGE.pbc ] && [ -f 2horseAGE_dup.pbc ]; then
  ok=1; for e in node ele pbc; do cmp -s "2horseAGE.$e" "2horseAGE_dup.$e" || ok=0; done
  check "2horseAGE_dup == 2horseAGE" $ok "node/ele/pbc byte-identical after merging the duplicate point"
fi
# kelvin_arcround: the two arcs of one periodic pair differ only in the last
# digits of their angle; a per-arc ceil() gave 19 vs 18 chords and refused the
# pair. kelvin_touch (.fem and .poly): the exterior circle TOUCHES the main
# boundary, so one node ends both arcs of a pair; refinement used to cascade at
# that node and leave unmatched periodic segments (exit 4).
for f in kelvin_half kelvin_half_auxfirst kelvin_arcround kelvin_touch kelvin_half.1 kelvin_touch.1; do
  [ -f "$f.node" ] || continue
  read m ty ax axp <<< "$(pbcinfo $f.node $f.pbc)"
  [ "$ax" -gt 0 ] && [ "$ax" = "$axp" ] && ok=1 || ok=0
  check "$f axis pairing" $ok "$axp of $ax y=0 nodes paired, $m pairs ($ty)"
done
if [ -f kelvin_half.pbc ] && [ -f kelvin_half_auxfirst.pbc ]; then
  ok=1; cmp -s kelvin_half.ele kelvin_half_auxfirst.ele || ok=0; cmp -s kelvin_half.pbc kelvin_half_auxfirst.pbc || ok=0
  check "kelvin_half order-indep." $ok "same .ele and .pbc whichever boundary property comes first"
fi
heatcheck() {  # $1=base $2=expected types ("-" = no .pbc at all)
  [ -f "$1.node" ] || return
  read m ty ax axp <<< "$(pbcinfo $1.node $1.pbc)"
  if [ "$2" = "-" ]; then [ "$m" = 0 ] && ok=1 || ok=0; else [ "$m" -gt 0 ] && [ "$ty" = "$2" ] && ok=1 || ok=0; fi
  check "$1 pairing" $ok "$m pairs, types $ty (expected $2)"
}
# age_stray = age_sector plus one unconnected point listed FIRST (make_age_stray.py).
# The point is on no triangle, so the jettison step removes it and renumbers the
# rest; through 0.4.23 the air-gap ring lists were not renumbered and every band
# reference pointed at the wrong node (inner ring on the outer circle), exit 0.
# The two meshes differ slightly (insertion order), so compare the band rows by
# node POSITION: radius@angle of each of the four nodes, plus the weights.
bandrows() {  # $1=node $2=pbc
  python - "$1" "$2" <<'PY4'
import sys, math
L = open(sys.argv[1]).read().splitlines(); n = int(L[0].split()[0])
V = {}
for r in L[1:n+1]:
    t = r.split(); V[int(t[0])] = (float(t[1]), float(t[2]))
P = open(sys.argv[2]).read().splitlines(); m = int(P[0]); k = m + 1
nage = int(P[k]); k += 1; rows = []
for a in range(nage):
    cnt = int(P[k+1].split()[8]); k += 2
    for j in range(cnt + 1):
        t = P[k+j].split()
        rows.append(" ".join("%.4f@%.4f" % (math.hypot(*V[int(i)]), math.degrees(math.atan2(V[int(i)][1], V[int(i)][0]))) for i in t[0::2]) + " " + " ".join(t[1::2]))
    k += cnt + 1
print(len(rows)); print(chr(10).join(sorted(rows)))
PY4
}
if [ -f age_sector.pbc ] && [ -f age_stray.pbc ]; then
  a=$(bandrows age_sector.node age_sector.pbc); b=$(bandrows age_stray.node age_stray.pbc)
  [ -n "$a" ] && [ "$a" = "$b" ] && ok=1 || ok=0
  check "age_stray band == age_sector" $ok "$(echo "$b" | head -1) band rows compared by node position"
fi

# seg_in_hole: a segment wholly inside a hole. With -j its vertices are jettisoned
# and the segment must be dropped from the output .poly; it used to be written with
# an out-of-range endpoint (index -1 internally, read out of range by the RCM pass).
if [ -f seg_in_hole.poly ]; then
  rm -f seg_in_hole.1.node seg_in_hole.1.ele seg_in_hole.1.poly
  timeout "$TIMEOUT" $TANGLE -pjq${ANGLE} -Q seg_in_hole.poly >/dev/null 2>&1
  res=$(python - seg_in_hole.1.node seg_in_hole.1.poly <<'PY5'
import sys
try:
    N = int(open(sys.argv[1]).readline().split()[0])
    L = [l for l in open(sys.argv[2]).read().splitlines() if l and not l.startswith('#')]
    nv = int(L[0].split()[0]); i = 1 + nv
    ns = int(L[i].split()[0])
    bad = sum(1 for l in L[i+1:i+1+ns] if min(map(int, l.split()[1:3])) < 1 or max(map(int, l.split()[1:3])) > N)
    print(ns, bad)
except Exception:
    print("0 -1")
PY5
)
  read ns bad <<< "$res"
  [ "$bad" = 0 ] && [ "$ns" -gt 0 ] && ok=1 || ok=0
  check "seg_in_hole -j segments" $ok "$ns output segments, $bad with an endpoint that is not a node"
fi

heatcheck heat_rad  -    # radiation (BdryFormat 3) is NOT periodic
heatcheck heat_per  0    # heat periodic is 4
heatcheck heat_anti 1    # heat anti-periodic is 5
heatcheck strips    0    # .fee periodic is 3

# .pbc node numbers must index the .node file written alongside it (same base,
# -z or not). wedge_pbc is a periodic ROTATION about the origin, so every pair
# must join two nodes of equal radius; an off-by-one in the .pbc numbering (it
# was always 0-based while .node is 1-based without -z) breaks that at once.
if [ -f wedge_pbc.1.node ] && [ -f wedge_pbc.1.pbc ]; then
  res=$(python - wedge_pbc.1.node wedge_pbc.1.pbc <<'PY3'
import sys, math
L = open(sys.argv[1]).read().splitlines(); n = int(L[0].split()[0])
V = {}
for r in L[1:n+1]:
    t = r.split(); V[int(t[0])] = (float(t[1]), float(t[2]))
P = open(sys.argv[2]).read().splitlines(); m = int(P[0]); bad = 0
for r in P[1:m+1]:
    t = r.split(); a, b = int(t[1]), int(t[2])
    if a not in V or b not in V or abs(math.hypot(*V[a]) - math.hypot(*V[b])) > 1e-6 * math.hypot(*V[a]):
        bad += 1
print(m, bad)
PY3
)
  read m bad <<< "$res"
  [ "${bad:-1}" = 0 ] && [ "${m:-0}" -gt 0 ] && ok=1 || ok=0
  check "wedge_pbc .pbc numbering" $ok "$m pairs, $bad not equal-radius in .node numbering"
fi

# A bare -a applies the regions' own area limits whether or not -A is given, as
# Triangle does. Through 0.4.28 "-pq30a" without -A ignored them silently.
if [ -f myExample.poly ]; then
  "$TANGLE" -pq30Q myExample.poly >/dev/null 2>&1;  n0=$(head -1 myExample.1.node | cut -d' ' -f1)
  "$TANGLE" -pq30aQ myExample.poly >/dev/null 2>&1; n1=$(head -1 myExample.1.node | cut -d' ' -f1)
  cp myExample.1.node myExample.bare_a.node
  "$TANGLE" -pq30aAQ myExample.poly >/dev/null 2>&1
  cmp -s myExample.bare_a.node myExample.1.node && [ "${n1:-0}" -gt "${n0:-0}" ] && ok=1 || ok=0
  rm -f myExample.bare_a.node
  check "region area limit with bare -a" $ok "$n0 nodes without -a, $n1 with -a; same nodes as -aA"
fi

printf -- "----------------------------------------------------------------------\n"
printf "PASS=%d  FAIL=%d  SKIP=%d\n" "$pass" "$fail" "$skip"
[ "$fail" -eq 0 ]
