# The tangle C interface

**Status: experimental.** The interface works and is tested, but names, fields
and behaviour may still change. Nothing here is promised stable yet.

`tangle_c.h` lets a program hand tangle a planar straight line graph (PSLG) as
plain arrays and get the mesh back as plain arrays, with no files and no
separate process. It plays the role that `triangulate()` plays for Shewchuk's
Triangle, and is meant to be easy to bind from other languages (Cython, cffi,
ctypes, Rust, ...).

It covers plain PSLG meshing only: points, segments, holes and regions, with
quality and area limits. Tangle's other features (arcs, size limits, periodic
boundaries, FEMM files) are not reachable through it. See
[What is not covered](#what-is-not-covered).

## Contents

- [Quick start](#quick-start)
- [Building](#building)
- [The two structs](#the-two-structs)
- [The two functions](#the-two-functions)
- [Options](#options)
- [Return codes and errors](#return-codes-and-errors)
- [Rules of use](#rules-of-use)
- [Coming from Triangle](#coming-from-triangle)
- [Calling from Python](#calling-from-python)
- [Design notes](#design-notes)
- [What is not covered](#what-is-not-covered)
- [Known limitations](#known-limitations)
- [Testing](#testing)
- [Open questions](#open-questions)

## Quick start

A unit square, meshed with a 30 degree minimum angle and no triangle larger
than 0.01:

```c
#include <stdio.h>
#include "tangle_c.h"

int main(void)
{
    static const double xy[8]  = { 0,0,  1,0,  1,1,  0,1 };
    static const int    seg[8] = { 0,1,  1,2,  2,3,  3,0 };
    TangleInput  in;
    TangleResult out;
    int rc, i;

    tangle_input_init(&in);
    tangle_result_init(&out);
    in.pointlist   = xy;   in.npoints   = 4;
    in.segmentlist = seg;  in.nsegments = 4;

    rc = tangle_triangulate(&in, "pq30a0.01", &out);
    if (rc != TANGLE_OK) {
        fprintf(stderr, "tangle failed (%d): %s", rc, out.message);
    } else {
        printf("%d points, %d triangles\n", out.npoints, out.ntriangles);
        for (i = 0; i < out.ntriangles; i++)
            printf("%d %d %d\n", out.trianglelist[3*i], out.trianglelist[3*i+1],
                                 out.trianglelist[3*i+2]);
    }
    tangle_free_result(&out);      /* in every case */
    return rc;
}
```

## Building

The interface is three files next to the mesher: `tangle_c.h`, `tangle_c.cpp`,
and the mesher's own `float256.cpp`. **`tangle_c.cpp` includes `tangle.cpp`**,
so compile `tangle_c.cpp` and `float256.cpp`, and do not compile `tangle.cpp`
as well (that would define everything twice).

Static, linked into a C program:

```bash
gcc -c myprog.c
g++ -O3 -std=c++17 -c tangle_c.cpp float256.cpp
g++ -static -o myprog myprog.o tangle_c.o float256.o
```

The final link uses `g++` because the mesher is C++ and needs its runtime.

As a shared library on Windows (MinGW):

```bash
g++ -O3 -std=c++17 -shared -static -DTANGLE_C_BUILD_DLL -o tangle_c.dll tangle_c.cpp float256.cpp
```

`TANGLE_C_BUILD_DLL` marks the two functions for export. A C or C++ program
that links against the DLL may define `TANGLE_C_USE_DLL` before including the
header. On Linux and macOS neither macro is needed; build with `-shared -fPIC`.

Requirements are the mesher's: C++17 with `<filesystem>`. The `-municode` flag
that the command-line build needs on Windows is **not** needed here, because
this build has no `main`.

## The two structs

Both structs begin with `struct_size`, which the init macros fill in. Always
initialise with the macro before setting any field:

```c
tangle_input_init(&in);      /* zero everything, set struct_size */
tangle_result_init(&out);
```

### `TangleInput`: what to mesh

Everything in it belongs to the caller. The library reads it and never writes
to it or keeps a pointer to it after the call returns. All pointers are `const`.

| field | type | meaning |
| --- | --- | --- |
| `pointlist` | `const double*` | 2 per point: x, y. Required. |
| `npoints` | `int` | number of points |
| `pointattributelist` | `const double*` | optional; `npointattributes` values per point |
| `npointattributes` | `int` | attributes per point, 0 if none |
| `pointmarkerlist` | `const int*` | optional; one marker per point. `NULL` means all 0. |
| `segmentlist` | `const int*` | 2 per segment: indices of its end points |
| `nsegments` | `int` | number of segments |
| `segmentmarkerlist` | `const int*` | optional; one marker per segment. `NULL` means all 0. |
| `holelist` | `const double*` | 2 per hole: any point inside the hole |
| `nholes` | `int` | number of holes |
| `regionlist` | `const double*` | 4 per region: x, y, attribute, maximum area |
| `nregions` | `int` | number of regions |
| `clean_tolerance` | `double` | input cleaning, see below. 0 by default. |

Notes:

- Segments, holes and regions are used only with the `p` option. Without it,
  only the points are triangulated, as in Triangle.
- A region is a point inside an area bounded by segments. Its **attribute** is
  given to every triangle in that area and returned with the `A` option. Its
  **maximum area** applies with the bare `a` option; a value of 0 or less means
  no limit for that region.
- `clean_tolerance` controls merging of near-coincident input points and
  splitting of segments that cross. `0` merges exact duplicates only, which is
  always done. A positive value is a distance in the model's units. A negative
  value asks for the automatic tolerance, one millionth of the model's size.

### `TangleResult`: the mesh

Everything in it belongs to the library. Read it, copy what you need, then
call `tangle_free_result()`. Never `free()` these arrays yourself and never
write a pointer of your own into this struct.

| field | type | filled | meaning |
| --- | --- | --- | --- |
| `pointlist` | `double*` | always | 2 per point |
| `npoints` | `int` | always | number of points |
| `pointattributelist` | `double*` | if the input had attributes | `npointattributes` per point |
| `npointattributes` | `int` | always | same as the input's |
| `pointmarkerlist` | `int*` | always | one marker per point |
| `trianglelist` | `int*` | always | 3 point indices per triangle |
| `ntriangles` | `int` | always | number of triangles |
| `triangleattributelist` | `double*` | with `A` | the region attribute of each triangle |
| `ntriangleattributes` | `int` | always | 1 with `A`, else 0 |
| `neighborlist` | `int*` | with `n` | 3 triangle indices per triangle; -1 where there is none |
| `segmentlist` | `int*` | with `p` | 2 point indices per segment, after splitting |
| `segmentmarkerlist` | `int*` | with `p` | one marker per segment |
| `nsegments` | `int` | always | number of segments (0 without `p`) |
| `edgelist` | `int*` | with `e` | 2 point indices per edge |
| `edgemarkerlist` | `int*` | with `e` | one marker per edge |
| `nedges` | `int` | always | number of edges (0 without `e`) |
| `message` | `char*` | always | error text on failure, empty string on success |

Notes:

- An array that was not asked for is `NULL` and its count is 0.
- The input points come back too, possibly renumbered or merged, along with
  the points tangle added. Do not assume output point `i` is input point `i`:
  cleaning, the `j` option and the `R` option all change the numbering.
- Segments come back split: one input segment may be several output segments,
  each with the original's marker.
- **Point markers do not flag the boundary.** A point you supplied comes back
  with the marker you gave it, 0 if you gave none. A point tangle adds on a
  segment takes that segment's marker, and any other added point gets 0. So a
  point on the outer boundary is 0 unless you marked it or its segment.
  Triangle differs: it also gives an unmarked point the marker of a segment
  it ends, and sets any still-unmarked boundary point to 1. To find the
  boundary here, ask for edges (`e`) and use `edgemarkerlist`, where every
  boundary edge is at least 1; its two end points are boundary points.
- An edge's marker is its segment's marker if it lies on a segment. A boundary
  edge always gets at least 1. An interior edge that is not on a segment gets 0.
- Points that tangle adds have attributes of 0.
- The numbers are exactly what the command-line tool writes to its `.node`,
  `.ele`, `.neigh`, `.edge` and `.poly` files for the same input and options
  with `-z`.

## The two functions

```c
int  tangle_triangulate(const TangleInput *in, const char *options, TangleResult *out);
void tangle_free_result(TangleResult *out);
```

**`tangle_triangulate`** meshes `in` as directed by `options` and fills `out`.
It returns `TANGLE_OK` (0) or an error code. On error `out` holds no mesh, only
a message. `options` may be `NULL` or empty, which triangulates the points with
no options. Whatever `out` held before the call is overwritten without being
freed, so free a result before reusing its struct.

**`tangle_free_result`** releases everything the library put in `out` and
resets the struct to empty. It is safe on a struct that was only initialised,
and safe to call twice.

## Options

The option string uses the letters of the tangle command line and of Triangle.
A leading `-` and spaces are allowed. Numbers follow their letter directly and
must be plain decimals (`a0.5`, not `a5e-1`).

**Used:**

| option | effect |
| --- | --- |
| `p` | mesh a PSLG: use the segments, holes and regions |
| `q` / `qN` | quality mesh with minimum angle N degrees. Default 20. Capped at 33.8. |
| `aN` | no triangle larger than area N |
| `a` | apply the maximum areas given per region |
| `A` | return each triangle's region attribute |
| `e` | return the edges |
| `n` | return each triangle's neighbours |
| `Y` | add no points on segments |
| `j` | drop points that end up on no triangle |
| `O` | ignore the holes |
| `R` | renumber the points to reduce matrix bandwidth (reverse Cuthill-McKee). Not a Triangle option. |

A bare `a` applies the regions' limits with or without `A`, as in Triangle
(tangle 0.4.29 and later; earlier versions needed `A` as well). With a number,
`aN` applies N everywhere and ignores the regions' limits, unless `A` is also
given, in which case the smaller of N and the region's own limit applies.

**Accepted and ignored**, because they concern files, console output or
numbering, none of which exist here: `z Q V B N E P I X`.

**Refused** with `TANGLE_ERR_OPTION`:

| option | Triangle meaning | why refused |
| --- | --- | --- |
| `r` | refine an existing mesh | not implemented |
| `v` | Voronoi diagram | not implemented |
| `c` | enclose the convex hull | not implemented |
| `D` | conforming Delaunay | not implemented |
| `S` | limit on added points | not implemented |
| `u` | user-defined size test | not implemented |
| `o2` | six-node triangles | not implemented |
| `i`, `F`, `l` | choice of algorithm | not implemented |
| `s`, `w` | segment splitting, weights | not implemented |
| `C` | check the mesh | clashes with the tangle command line, where `C` cleans the input. Use `clean_tolerance`. |
| `g`, `x` | (tangle file outputs) | no files here |
| anything else | | unknown |

## Return codes and errors

| code | name | meaning |
| --- | --- | --- |
| 0 | `TANGLE_OK` | success |
| 1 | `TANGLE_ERR_USAGE` | bad call: a `NULL` struct, a struct not initialised, a negative count, a count with a `NULL` array |
| 3 | `TANGLE_ERR_PARSE` | bad data: a segment index out of range, a coordinate that is not a finite number |
| 4 | `TANGLE_ERR_MESH` | meshing failed: fewer than 3 points, no area enclosed, a segment that could not be enforced |
| 5 | `TANGLE_ERR_OPTION` | an option that is refused, unknown or malformed |
| 6 | `TANGLE_ERR_INTERNAL` | out of memory, or an unexpected internal error |

Codes 0 to 5 are the exit codes of the command-line tool. Code 2 (file not
found) cannot occur here.

On any failure, `out->message` holds the same text the command-line tool would
have printed, ending in a newline. There is one exception: if `out` itself is
`NULL` or was not initialised, the library cannot write to it, so it returns
`TANGLE_ERR_USAGE` and leaves `out` alone.

The library prints nothing. Everything the mesher would write to the console
is collected during the call. On failure it becomes the message; on success it
is discarded.

## Rules of use

1. **Initialise both structs with the macros** before setting fields.
2. **Indices start at 0**, in and out, always.
3. **Call `tangle_free_result()` after every call**, successful or not.
4. **Do not free the result's arrays yourself**, and do not pass a
   `TangleInput` to the free function (it will not compile).
5. **Free a result before reusing its struct** for another call.
6. **The input must stay valid for the duration of the call** only. The
   library keeps nothing afterwards.
7. **Calls may be made from any thread**, but they run one at a time.

## Coming from Triangle

| Triangle | tangle |
| --- | --- |
| one `struct triangulateio` for input and output | `TangleInput` and `TangleResult` |
| `triangulate(switches, &in, &out, &vorout)` | `tangle_triangulate(&in, options, &out)` |
| caller frees each output array | `tangle_free_result(&out)` |
| caller must preset output pointers to `NULL` | nothing to preset |
| `numberofpoints`, `numberoftriangles`, ... | `npoints`, `ntriangles`, ... |
| array names `pointlist`, `trianglelist`, `segmentmarkerlist`, ... | the same names |
| indices start at 1 unless `z` | always 0; `z` is ignored |
| unknown options ignored | refused |
| `out.holelist` and `out.regionlist` alias the input's | not present in the result |
| attributes of new points are interpolated | they are 0 |
| unmarked points on the boundary get marker 1 | they stay 0; use the edge markers |
| an unmarked point takes the marker of a segment it ends | it stays 0 |
| `numberofcorners` | not present; always 3 |
| `r`, `v`, `c`, `o2`, `D`, ... | refused |
| `C` checks the mesh | refused; see `clean_tolerance` |
| `A` with no regions: no attributes returned | one attribute per triangle, all 0 |
| `aN` with regions: region limits ignored | the same, unless `A` is given too |

The mesh itself is tangle's. It honours the same angle and area limits, but
the triangles differ from Triangle's and there are usually somewhat more of
them.

## Calling from Python

A minimal `ctypes` binding, as an illustration of how the structs map. A real
package would more likely use Cython or cffi and NumPy arrays.

```python
import ctypes as C

lib = C.CDLL("./tangle_c.dll")          # libtangle_c.so on Linux
D, I = C.POINTER(C.c_double), C.POINTER(C.c_int)

class TangleInput(C.Structure):
    _fields_ = [("struct_size", C.c_size_t),
                ("pointlist", D), ("pointattributelist", D), ("pointmarkerlist", I),
                ("npoints", C.c_int), ("npointattributes", C.c_int),
                ("segmentlist", I), ("segmentmarkerlist", I), ("nsegments", C.c_int),
                ("holelist", D), ("nholes", C.c_int),
                ("regionlist", D), ("nregions", C.c_int),
                ("clean_tolerance", C.c_double)]

class TangleResult(C.Structure):
    _fields_ = [("struct_size", C.c_size_t),
                ("pointlist", D), ("pointattributelist", D), ("pointmarkerlist", I),
                ("npoints", C.c_int), ("npointattributes", C.c_int),
                ("trianglelist", I), ("triangleattributelist", D), ("neighborlist", I),
                ("ntriangles", C.c_int), ("ntriangleattributes", C.c_int),
                ("segmentlist", I), ("segmentmarkerlist", I), ("nsegments", C.c_int),
                ("edgelist", I), ("edgemarkerlist", I), ("nedges", C.c_int),
                ("message", C.c_char_p)]

lib.tangle_triangulate.argtypes = [C.POINTER(TangleInput), C.c_char_p, C.POINTER(TangleResult)]
lib.tangle_triangulate.restype = C.c_int
lib.tangle_free_result.argtypes = [C.POINTER(TangleResult)]
lib.tangle_free_result.restype = None

def mesh(points, segments, options="pq30"):
    """points: [(x, y), ...]; segments: [(i, j), ...]. Returns (points, triangles)."""
    xy = (C.c_double * (2 * len(points)))(*[c for p in points for c in p])
    sg = (C.c_int * (2 * len(segments)))(*[i for s in segments for i in s])
    tin = TangleInput(struct_size=C.sizeof(TangleInput))      # other fields are zero
    out = TangleResult(struct_size=C.sizeof(TangleResult))
    tin.pointlist, tin.npoints = xy, len(points)
    tin.segmentlist, tin.nsegments = sg, len(segments)
    rc = lib.tangle_triangulate(C.byref(tin), options.encode(), C.byref(out))
    try:
        if rc != 0:
            raise RuntimeError(f"tangle error {rc}: {out.message.decode().strip()}")
        pts = [(out.pointlist[2*i], out.pointlist[2*i+1]) for i in range(out.npoints)]
        tris = [tuple(out.trianglelist[3*i:3*i+3]) for i in range(out.ntriangles)]
        return pts, tris
    finally:
        lib.tangle_free_result(C.byref(out))

pts, tris = mesh([(0, 0), (1, 0), (1, 1), (0, 1)], [(0, 1), (1, 2), (2, 3), (3, 0)], "pq30a0.01")
print(len(pts), "points,", len(tris), "triangles")
```

The `xy` and `sg` buffers must stay alive until the call returns, which holding
them in local variables does.

## Design notes

These are the reasons behind the choices, for anyone who wants to change them.

### Why two structs and not one

Triangle uses one struct for both directions, and most of the trouble people
have with it comes from that:

- Some of Triangle's output pointers are newly allocated and some are copies
  of the caller's input pointers (the hole and region lists). Free everything
  in `out` and you free your own input twice.
- The caller must set certain output pointers to `NULL` beforehand, or Triangle
  writes through whatever happens to be there.
- Many fields mean nothing in one direction, so each needs a note saying when
  it is read and when it is written.

Splitting by direction turns ownership into something the compiler checks:

- `TangleInput` is all `const`: the library cannot modify the caller's data.
- `TangleResult` is all library-owned, and `tangle_free_result()` takes only
  that type, so handing it your own arrays is a compile error, not a crash.
- Each struct has only the fields that make sense for it.

For someone writing a binding it also fits how the data flows: the input
struct can point straight at existing buffers with no copy, and the result
struct is copied out and released.

### Why the library owns and frees the result

On Windows a DLL can have its own C runtime and its own heap. Memory allocated
on one side and freed on the other corrupts the heap. Triangle's convention,
where it allocates and the caller frees, has this problem. Here every
allocation and every free happens inside the library.

### Why indices always start at 0

Triangle's library numbers from 1 unless given `z`, a habit from its file
formats. In an array interface that is a trap: C, Python and NumPy all count
from 0, and a caller who forgets `z` gets a mesh that is wrong by one index.
Wrappers around Triangle typically add `z` themselves for this reason. Fixing
the base at 0 removes the mistake, and accepting `z` silently keeps existing
option strings working.

### Why unsupported options are refused

The command-line tool ignores letters it does not know. For a library that is
the wrong way to fail: a caller who asks for a Voronoi diagram or six-node
triangles and quietly receives a plain mesh has a bug that may not show up
until much later. A clear error at the call is cheaper.

### Why `C` is refused and cleaning is a field

`C` means "check the result" in Triangle and "clean the input, with an optional
tolerance" in tangle. An existing Triangle option string containing `C` would
silently change the geometry being meshed. Refusing the letter and offering
`clean_tolerance` removes the ambiguity. The field also avoids parsing a
tolerance out of the option string, where a value like `1e-9` reads badly.

### Why `struct_size`

It lets the structs grow. Fields are only ever added at the end. The library
copies only as many bytes as the caller's struct has, treats the rest as zero,
and never writes past the caller's size. A program built against today's
header keeps working against a later library, and a later feature (periodic
pairs, for example) becomes a new optional field instead of a new function.
This is the same convention the Windows API uses for its `cbSize` fields.

### Why `tangle_c.cpp` includes `tangle.cpp`

The mesher's pipeline function is internal to `tangle.cpp`. Including the file
reaches it without changing a line of the mesher, so the command-line tool and
the existing library build are exactly what they were. The cost is the unusual
build rule (do not also compile `tangle.cpp`). If the interface stops being
experimental, the tidier arrangement is to export the pipeline from
`tangle.cpp` and compile the two files separately.

### Why errors come back as text

The mesher's messages are specific ("segment 12 references vertex 40 but there
are 30 vertices") and worth passing on. They are written to the C++ error
stream throughout the mesher. The wrapper redirects that stream into a buffer
for the duration of the call, which collects them without touching the mesher.

### Why a lock

The mesher keeps one tolerance in a global variable, scaled to the model being
meshed, and the message capture redirects a process-wide stream. Two calls at
once would interfere, so the wrapper serialises them. Calls from several
threads are safe but do not run in parallel.

### Why the count names are short

The array names are Triangle's, so the correspondence is obvious. The counts
use `npoints` and `ntriangles` in place of `numberofpoints` and
`numberoftriangles`, following the sketch in the request that prompted this
interface. The two structs use the same names for the same things.

## What is not covered

The interface carries only what a plain `.poly` file carries. These tangle
features have no fields here:

| feature | where to find it |
| --- | --- |
| arc segments | `.poly` extension, command line |
| size limits per point and per segment | `.poly` extension, command line |
| periodic and anti-periodic boundary pairs | `.poly` extension, command line |
| air gap elements (sliding bands) | FEMM files only |
| FEMM `.fem` / `.fee` / `.feh` / `.fec` input | command line, or `tangle_mesh_fem()` in `tangle_mesh.h` |

Periodic pairs, arcs and size limits could be added as optional fields without
breaking existing callers, since the mesher already accepts them from
non-FEMM input. The air gap element is harder, because its checks live inside
the FEMM reader.

## Known limitations

- **Warnings are lost on success.** If a request is adjusted, the adjustment is
  silent. The case that matters: a minimum angle above 33.8 degrees is capped
  at 33.8 without notice.
- **Console capture is process-wide.** During a call, anything else in the same
  process that writes to the C++ `std::cerr` or `std::cout` of the same runtime
  (from another thread) is collected into the message buffer and not printed.
  A separately built DLL has its own streams and is not affected.
- **Counts are `int`.** Meshes beyond about 700 million points or triangles are
  refused.
- **No parallelism** across calls, because of the lock.
- **Tested on Windows only.** Built here with MinGW; a user reports that it
  builds and runs with MSVC (Visual Studio 2022) from a Cython wrapper. Linux
  and macOS builds have not been tried.

## Testing

Two programs come with the interface.

`tangle_c_test.c` is a driver in plain C (it compiles as strict C99, which is
the check that the header is usable from C):

```bash
gcc -c tangle_c_test.c
g++ -O3 -std=c++17 -c tangle_c.cpp float256.cpp
g++ -static -o tangle_c_test tangle_c_test.o tangle_c.o float256.o

./tangle_c_test --selftest              # interface checks, PASS/FAIL lines
./tangle_c_test pq30 myExample.poly     # mesh a plain .poly and dump the arrays
```

The self-test covers the numbering, every refused option, missing and
uninitialised structs, bad counts, non-finite input, mesh failures returning
text, a good call after a failed one, holes, region attributes with a
per-region area limit, input cleaning, and that arrays not asked for are
`NULL`.

`test_tangle_c.py` compares the interface with the command-line tool:

```bash
python test_tangle_c.py
```

For every plain `.poly` in the directory and in `ex/`, and six option strings,
it meshes the file both ways and requires the same exit code and, on success,
exactly the same points, markers, triangles, attributes, neighbours, segments
and edges. Files that use tangle's `.poly` extensions are skipped. At the time
of writing: 228 runs identical, 18 refused identically by both, 6 files
skipped.

## Open questions

Things worth settling before calling the interface stable:

1. **Should warnings be returned on success?** Returning them in `message`
   would stop the silent cap on the minimum angle, at the cost of "empty
   message means success" no longer being true.
2. **Count names.** `npoints` or Triangle's `numberofpoints`? The short form is
   used now.
3. **A version query.** There is no function reporting the tangle version,
   because the version exists only as a comment in `tangle.cpp`. Triangle's
   library has none either; it prints its version only in the help text.
4. **Which extensions to add first,** if any: periodic pairs, arcs or size
   limits.
5. **Separate compilation.** Whether to export the pipeline from `tangle.cpp`
   so that `tangle_c.cpp` no longer needs to include it.
