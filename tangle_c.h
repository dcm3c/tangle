/* SPDX-License-Identifier: MIT
 * Copyright (c) 2026 David Meeker
 *
 * tangle_c.h - plain C interface to the tangle mesher.
 *
 * EXPERIMENTAL: the interface may still change between releases.
 *
 * Meshes a planar straight line graph held in memory and returns the mesh in
 * memory, in the manner of triangulate() in Shewchuk's Triangle. The array
 * names follow Triangle's `struct triangulateio`.
 *
 * Build: compile tangle_c.cpp and float256.cpp (tangle_c.cpp includes
 * tangle.cpp, so do not compile tangle.cpp as well):
 *
 *     g++ -O3 -std=c++17 -c tangle_c.cpp float256.cpp
 *
 * Minimal use:
 *
 *     TangleInput in;
 *     TangleResult out;
 *     tangle_input_init(&in);
 *     tangle_result_init(&out);
 *     in.pointlist = xy;        in.npoints = n;
 *     in.segmentlist = seg;     in.nsegments = m;
 *     if (tangle_triangulate(&in, "pq30", &out) != TANGLE_OK)
 *         fprintf(stderr, "%s", out.message);
 *     ...
 *     tangle_free_result(&out);
 *
 * OWNERSHIP
 *
 * Everything in a TangleInput belongs to the caller; the library only reads
 * it. Everything in a TangleResult belongs to the library; release it with
 * tangle_free_result() and never with free().
 *
 * INDEXING
 *
 * Every index, in and out, starts at 0. (Triangle's library starts at 1 unless
 * given the z switch; here z is accepted and has no effect.)
 *
 * OPTIONS
 *
 * The same letters as the tangle command line and Triangle, with or without a
 * leading '-':
 *
 *     p      mesh a PSLG: use the segments, holes and regions. Without it only
 *            the points are triangulated.
 *     q, qN  quality mesh, minimum angle N degrees (default 20).
 *     aN     no triangle larger than area N.
 *     a      apply the area limits given per region in regionlist.
 *     A      return the region attribute of each triangle.
 *     e      return the edges.
 *     n      return the neighbours of each triangle.
 *     Y      no new vertices on segments.
 *     j      drop vertices that are on no triangle.
 *     O      ignore holes.
 *     R      renumber vertices (reverse Cuthill-McKee). Not in Triangle.
 *
 * Accepted and ignored, because they only affect files, console output or
 * numbering: z Q V B N E P I X.
 *
 * REFUSED with TANGLE_ERR_OPTION, because tangle does not implement them and
 * silently ignoring them would return the wrong thing: r (refine a mesh),
 * v (Voronoi), c (convex hull), D, S, u, o (six-node triangles), i, F, l, s,
 * w, and anything else not listed. C is refused too: it means "check" in
 * Triangle and "clean the input" on the tangle command line. Use the
 * clean_tolerance field instead.
 *
 * OTHER DIFFERENCES FROM TRIANGLE
 *
 *   - The mesh is tangle's, not Triangle's: it honours the same angle and area
 *     limits with different triangles.
 *   - Vertices that tangle adds get point attributes of 0 (Triangle
 *     interpolates them).
 *   - Point markers are returned as given and do not flag the boundary
 *     (Triangle sets unmarked boundary points to 1). Use the e option:
 *     every boundary edge has a marker of at least 1.
 *   - Not thread-safe internally; calls are serialised by a lock.
 */
#ifndef TANGLE_C_H
#define TANGLE_C_H

#include <stddef.h>
#include <string.h>   /* memset, for the init macros */

#ifdef __cplusplus
extern "C" {
#endif

#if defined(_WIN32) && defined(TANGLE_C_BUILD_DLL)
#  define TANGLE_C_API __declspec(dllexport)
#elif defined(_WIN32) && defined(TANGLE_C_USE_DLL)
#  define TANGLE_C_API __declspec(dllimport)
#else
#  define TANGLE_C_API
#endif

/* Return codes. The first six are the tangle command line's exit codes. */
#ifndef TANGLE_STATUS_DEFINED
#define TANGLE_STATUS_DEFINED
enum TangleStatus {
    TANGLE_OK          = 0,  /* success */
    TANGLE_ERR_USAGE   = 1,  /* bad call: null pointer, bad struct_size, bad count */
    TANGLE_ERR_NO_FILE = 2,  /* not returned by this interface */
    TANGLE_ERR_PARSE   = 3,  /* bad input data: index out of range, non-finite number */
    TANGLE_ERR_MESH    = 4,  /* meshing failed */
    TANGLE_ERR_OPTION  = 5   /* unsupported or malformed option */
};
#endif
#define TANGLE_ERR_INTERNAL 6    /* out of memory or an unexpected internal error */

/* In both structs, fields are only ever added at the end, and struct_size
 * tells the library which version the caller was built with. */

/* The PSLG to mesh. Set up with tangle_input_init(); leave unused arrays NULL
 * with a count of 0. Owned by the caller and never modified. */
typedef struct TangleInput {
    size_t  struct_size;          /* set by tangle_input_init(); do not change */

    const double *pointlist;          /* 2 per point: x, y */
    const double *pointattributelist; /* optional: npointattributes per point */
    const int    *pointmarkerlist;    /* optional: 1 per point */
    int     npoints;
    int     npointattributes;

    const int    *segmentlist;        /* 2 per segment: point indices */
    const int    *segmentmarkerlist;  /* optional: 1 per segment */
    int     nsegments;

    const double *holelist;           /* 2 per hole: a point inside it */
    int     nholes;

    const double *regionlist;         /* 4 per region: x, y, attribute, maximum */
    int     nregions;                 /* area (<= 0: no limit for that region)  */

    /* Tolerance for merging near-coincident input points and splitting
     * crossing segments. 0 = exact duplicates only (the default), < 0 =
     * automatic (1e-6 of the model size), > 0 = that distance. */
    double  clean_tolerance;
} TangleInput;

/* The mesh. Set up with tangle_result_init(); filled by tangle_triangulate();
 * released by tangle_free_result(). Arrays not asked for are NULL. */
typedef struct TangleResult {
    size_t  struct_size;          /* set by tangle_result_init(); do not change */

    double *pointlist;            /* 2 per point */
    double *pointattributelist;   /* npointattributes per point, or NULL */
    int    *pointmarkerlist;      /* 1 per point: as given; an added point */
    int     npoints;              /* takes its segment's marker. Boundary  */
    int     npointattributes;     /* points are NOT set to 1: see edges.   */

    int    *trianglelist;         /* 3 per triangle: point indices */
    double *triangleattributelist;/* with A: 1 per triangle */
    int    *neighborlist;         /* with n: 3 per triangle; -1 = none */
    int     ntriangles;
    int     ntriangleattributes;  /* 1 with A, else 0 */

    int    *segmentlist;          /* with p: 2 per segment, after splitting */
    int    *segmentmarkerlist;    /* with p: 1 per segment */
    int     nsegments;

    int    *edgelist;             /* with e: 2 per edge */
    int    *edgemarkerlist;       /* with e: 1 per edge; a segment's marker, */
    int     nedges;               /* at least 1 on the boundary, else 0      */

    /* On failure, the error text; on success an empty string. NULL only if
     * the call could not use the struct at all. */
    char   *message;
} TangleResult;

/* Zero a struct and set its struct_size. Call before first use. */
#define tangle_input_init(p) \
    do { memset((p), 0, sizeof(TangleInput)); (p)->struct_size = sizeof(TangleInput); } while (0)
#define tangle_result_init(p) \
    do { memset((p), 0, sizeof(TangleResult)); (p)->struct_size = sizeof(TangleResult); } while (0)

/* Mesh `in` according to `options` and put the result in `out`. Returns
 * TANGLE_OK or an error code; on error `out` holds no mesh, only a message.
 * Whatever `out` held before is overwritten, not freed. Call
 * tangle_free_result(out) afterwards in every case. */
TANGLE_C_API int tangle_triangulate(const TangleInput *in, const char *options, TangleResult *out);

/* Release everything tangle_triangulate() put in `out`. Safe on a struct that
 * was only initialised, and safe to call twice. */
TANGLE_C_API void tangle_free_result(TangleResult *out);

#ifdef __cplusplus
}
#endif

#endif /* TANGLE_C_H */
