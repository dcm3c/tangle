/* SPDX-License-Identifier: MIT
 * Copyright (c) 2026 David Meeker
 *
 * tangle_c_test.c - test driver and example for tangle_c.h, in plain C.
 *
 *     gcc -c tangle_c_test.c
 *     g++ -O3 -std=c++17 -c tangle_c.cpp float256.cpp
 *     g++ -static -o tangle_c_test tangle_c_test.o tangle_c.o float256.o
 *
 *     tangle_c_test <options> <file.poly>      mesh a plain .poly, dump the result
 *     tangle_c_test --selftest                 interface checks; prints PASS/FAIL lines
 *
 * The dump is compared with the command-line tool's output by test_tangle_c.py.
 * Only plain .poly content is read (points, segments, holes, regions): a file
 * with size-limit columns, arcs or periodic declarations exits with status 77.
 */
#include "tangle_c.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* ---- a small line reader for .poly ------------------------------------ */

static char g_line[4096];

/* Next line that holds something other than a comment; 0 at end of file. */
static int next_line(FILE *f)
{
    while (fgets(g_line, sizeof g_line, f)) {
        char *h = strchr(g_line, '#');
        char *p;
        if (h) *h = 0;
        for (p = g_line; *p == ' ' || *p == '\t' || *p == '\r' || *p == '\n'; p++) {}
        if (*p) return 1;
    }
    return 0;
}

/* Split g_line into at most max numbers; returns how many there were. */
static int fields(double *v, int max)
{
    int n = 0;
    char *p = g_line, *e;
    for (;;) {
        double d = strtod(p, &e);
        if (e == p) break;
        if (n < max) v[n] = d;
        n++;
        p = e;
    }
    return n;
}

static void unsupported(const char *what)
{
    fprintf(stderr, "unsupported: %s\n", what);
    exit(77);
}

static void bad(const char *what)
{
    fprintf(stderr, "cannot read .poly: %s\n", what);
    exit(2);
}

/* The caller's own arrays. TangleInput only points at them. */
typedef struct Model {
    double *pts, *attrs, *holes, *regions;
    int *ptmark, *segs, *segmark;
} Model;

/* Read a plain .poly into `m` and point `in` at it. Indices become 0-based. */
static void read_poly(const char *name, Model *m, TangleInput *in)
{
    FILE *f = fopen(name, "r");
    double v[16];
    int i, a, n, np, na, nm, ns, sm, nh, nr, base = 1;

    if (!f) bad("cannot open");
    if (!next_line(f) || fields(v, 16) < 4) bad("header");
    np = (int)v[0]; na = (int)v[2]; nm = (int)v[3];
    if (np == 0) unsupported("points in a separate .node file");
    m->pts = (double *)malloc(sizeof(double) * 2 * np);
    m->ptmark = (int *)malloc(sizeof(int) * np);
    m->attrs = na ? (double *)malloc(sizeof(double) * na * np) : NULL;
    for (i = 0; i < np; i++) {
        if (!next_line(f)) bad("points");
        n = fields(v, 16);
        if (n < 3 + na + (nm ? 1 : 0)) bad("point line");
        if (n > 3 + na + (nm ? 1 : 0)) unsupported("size-limit column on a point");
        if (i == 0) base = (int)v[0];
        m->pts[2 * i] = v[1];
        m->pts[2 * i + 1] = v[2];
        for (a = 0; a < na; a++) m->attrs[na * i + a] = v[3 + a];
        m->ptmark[i] = nm ? (int)v[3 + na] : 0;
    }
    if (base != 0) base = 1;

    if (!next_line(f) || (n = fields(v, 16)) < 1) bad("segment header");
    ns = (int)v[0]; sm = (n > 1) ? (int)v[1] : 0;
    m->segs = (int *)malloc(sizeof(int) * 2 * (ns ? ns : 1));
    m->segmark = (int *)malloc(sizeof(int) * (ns ? ns : 1));
    for (i = 0; i < ns; i++) {
        if (!next_line(f)) bad("segments");
        n = fields(v, 16);
        if (n < 3 + (sm ? 1 : 0)) bad("segment line");
        if (n > 3 + (sm ? 1 : 0)) unsupported("size-limit column on a segment");
        m->segs[2 * i] = (int)v[1] - base;
        m->segs[2 * i + 1] = (int)v[2] - base;
        m->segmark[i] = sm ? (int)v[3] : 0;
    }

    if (!next_line(f) || fields(v, 16) < 1) bad("hole header");
    nh = (int)v[0];
    m->holes = (double *)malloc(sizeof(double) * 2 * (nh ? nh : 1));
    for (i = 0; i < nh; i++) {
        if (!next_line(f) || fields(v, 16) < 3) bad("holes");
        m->holes[2 * i] = v[1];
        m->holes[2 * i + 1] = v[2];
    }

    nr = 0;
    if (next_line(f) && fields(v, 16) >= 1) nr = (int)v[0];
    m->regions = (double *)malloc(sizeof(double) * 4 * (nr ? nr : 1));
    for (i = 0; i < nr; i++) {
        if (!next_line(f)) bad("regions");
        n = fields(v, 16);
        if (n < 4) bad("region line");
        m->regions[4 * i] = v[1];
        m->regions[4 * i + 1] = v[2];
        m->regions[4 * i + 2] = v[3];
        m->regions[4 * i + 3] = (n > 4) ? v[4] : -1.0;
    }
    /* Anything after the regions is a tangle extension (arcs, periodic pairs). */
    if (next_line(f) && fields(v, 16) >= 1 && v[0] != 0.0)
        unsupported("arcs or periodic declarations");
    fclose(f);

    in->pointlist = m->pts;           in->npoints = np;
    in->pointattributelist = m->attrs; in->npointattributes = na;
    in->pointmarkerlist = m->ptmark;
    in->segmentlist = m->segs;        in->nsegments = ns;
    in->segmentmarkerlist = m->segmark;
    in->holelist = m->holes;          in->nholes = nh;
    in->regionlist = m->regions;      in->nregions = nr;
}

static void free_model(Model *m)
{
    free(m->pts); free(m->ptmark); free(m->attrs);
    free(m->segs); free(m->segmark); free(m->holes); free(m->regions);
}

static void dump(const TangleResult *o)
{
    int i, a;
    printf("points %d %d\n", o->npoints, o->npointattributes);
    for (i = 0; i < o->npoints; i++) {
        printf("%.17g %.17g", o->pointlist[2 * i], o->pointlist[2 * i + 1]);
        for (a = 0; a < o->npointattributes; a++)
            printf(" %.17g", o->pointattributelist[o->npointattributes * i + a]);
        printf(" %d\n", o->pointmarkerlist[i]);
    }
    printf("triangles %d %d\n", o->ntriangles, o->ntriangleattributes);
    for (i = 0; i < o->ntriangles; i++) {
        printf("%d %d %d", o->trianglelist[3 * i], o->trianglelist[3 * i + 1], o->trianglelist[3 * i + 2]);
        if (o->ntriangleattributes) printf(" %.17g", o->triangleattributelist[i]);
        printf("\n");
    }
    printf("neighbors %d\n", o->neighborlist ? o->ntriangles : 0);
    if (o->neighborlist)
        for (i = 0; i < o->ntriangles; i++)
            printf("%d %d %d\n", o->neighborlist[3 * i], o->neighborlist[3 * i + 1], o->neighborlist[3 * i + 2]);
    printf("segments %d\n", o->nsegments);
    for (i = 0; i < o->nsegments; i++)
        printf("%d %d %d\n", o->segmentlist[2 * i], o->segmentlist[2 * i + 1], o->segmentmarkerlist[i]);
    printf("edges %d\n", o->nedges);
    for (i = 0; i < o->nedges; i++)
        printf("%d %d %d\n", o->edgelist[2 * i], o->edgelist[2 * i + 1], o->edgemarkerlist[i]);
}

/* ---- interface checks -------------------------------------------------- */

static int g_fail = 0;

static void check(const char *name, int ok)
{
    printf("%s %s\n", ok ? "PASS" : "FAIL", name);
    if (!ok) g_fail++;
}

static const double sq_pts[8] = { 0, 0, 1, 0, 1, 1, 0, 1 };
static const int sq_seg[8] = { 0, 1, 1, 2, 2, 3, 3, 0 };
static const int sq_seg1[8] = { 1, 2, 2, 3, 3, 4, 4, 1 };     /* 1-based: wrong here */

static void square(TangleInput *in)
{
    tangle_input_init(in);
    in->pointlist = sq_pts; in->npoints = 4;
    in->segmentlist = sq_seg; in->nsegments = 4;
}

static int expect(const char *name, const char *opt, const TangleInput *in, int want, const char *text)
{
    TangleResult out;
    int rc, ok;
    tangle_result_init(&out);
    rc = tangle_triangulate(in, opt, &out);
    ok = (rc == want) && out.message != NULL;
    if (ok && want != TANGLE_OK)
        ok = out.ntriangles == 0 && out.trianglelist == NULL && out.pointlist == NULL
             && out.message[0] != 0 && (!text || strstr(out.message, text) != NULL);
    if (ok && want == TANGLE_OK) ok = out.message[0] == 0 && out.ntriangles > 0;
    if (!ok) printf("  rc=%d want=%d message=%s\n", rc, want, out.message ? out.message : "(null)");
    check(name, ok);
    tangle_free_result(&out);
    tangle_free_result(&out);               /* twice must be harmless */
    return ok;
}

static int selftest(void)
{
    TangleInput in;
    TangleResult out;
    int i, k, ok, rc, hi;
    static const char *refused[] = { "pr", "pv", "pc", "pD", "pS5", "pu", "po2", "pi", "pF", "pl",
                                     "ps", "pw", "pC", "pg", "px", "p?", "pq3.4.5", "pa1e9" };

    square(&in);
    expect("square", "pq30", &in, TANGLE_OK, NULL);
    expect("leading dash, z and ignored options", "-pzq30QVBNEPIX", &in, TANGLE_OK, NULL);
    expect("NULL options: points only", NULL, &in, TANGLE_OK, NULL);
    in.segmentlist = sq_seg1;
    expect("1-based indices are refused", "pq30", &in, TANGLE_ERR_PARSE, "references vertex 4");
    expect("z does not change the numbering", "pzq30", &in, TANGLE_ERR_PARSE, "references vertex 4");

    square(&in);
    for (i = 0; i < (int)(sizeof refused / sizeof refused[0]); i++) {
        char name[64];
        sprintf(name, "options \"%s\" refused", refused[i]);
        expect(name, refused[i], &in, TANGLE_ERR_OPTION, "Error");
    }

    /* index ranges of every output array */
    tangle_result_init(&out);
    rc = tangle_triangulate(&in, "pq30a0.01enA", &out);
    ok = rc == TANGLE_OK && out.ntriangleattributes == 1 && out.npoints > 4 && out.nedges > 0
         && out.nsegments >= 4 && out.neighborlist && out.edgemarkerlist && out.triangleattributelist;
    hi = out.npoints - 1;
    for (k = 0; ok && k < 3 * out.ntriangles; k++)
        ok = out.trianglelist[k] >= 0 && out.trianglelist[k] <= hi
             && out.neighborlist[k] >= -1 && out.neighborlist[k] < out.ntriangles;
    for (k = 0; ok && k < 2 * out.nsegments; k++) ok = out.segmentlist[k] >= 0 && out.segmentlist[k] <= hi;
    for (k = 0; ok && k < 2 * out.nedges; k++) ok = out.edgelist[k] >= 0 && out.edgelist[k] <= hi;
    if (ok) ok = out.npoints - out.nedges + out.ntriangles == 1;      /* Euler, for a disc */
    check("array ranges and Euler count", ok);
    tangle_free_result(&out);

    /* arrays not asked for are NULL */
    tangle_result_init(&out);
    rc = tangle_triangulate(&in, "pq30", &out);
    check("arrays not asked for are NULL",
          rc == TANGLE_OK && !out.neighborlist && !out.edgelist && !out.edgemarkerlist
          && !out.triangleattributelist && out.nedges == 0 && out.ntriangleattributes == 0
          && !out.pointattributelist && out.segmentlist);
    tangle_free_result(&out);

    /* points only: no p, segments ignored */
    tangle_result_init(&out);
    rc = tangle_triangulate(&in, "", &out);
    check("points only (no p): 2 triangles, no segments returned",
          rc == TANGLE_OK && out.ntriangles == 2 && out.nsegments == 0 && out.segmentlist == NULL);
    tangle_free_result(&out);

    /* argument errors */
    check("NULL out", tangle_triangulate(&in, "p", NULL) == TANGLE_ERR_USAGE);
    tangle_result_init(&out);
    rc = tangle_triangulate(NULL, "p", &out);
    check("NULL in", rc == TANGLE_ERR_USAGE && out.message && out.message[0]);
    tangle_free_result(&out);
    memset(&out, 0, sizeof out);            /* not initialised: struct_size 0 */
    check("out not initialised", tangle_triangulate(&in, "p", &out) == TANGLE_ERR_USAGE && out.message == NULL);
    tangle_free_result(&out);
    in.struct_size = 0;
    expect("in not initialised", "p", &in, TANGLE_ERR_USAGE, "tangle_input_init");
    square(&in); in.npoints = -1;
    expect("negative count", "p", &in, TANGLE_ERR_USAGE, "negative");
    in.npoints = 4; in.pointlist = NULL;
    expect("NULL pointlist", "p", &in, TANGLE_ERR_USAGE, "pointlist is NULL");
    in.pointlist = sq_pts; in.npoints = 2; in.nsegments = 0;
    expect("two points: mesh failure with text", "p", &in, TANGLE_ERR_MESH, "at least 3");
    {
        double nanpts[8], zero = 0.0;
        memcpy(nanpts, sq_pts, sizeof nanpts);
        nanpts[3] = zero / zero;
        square(&in); in.pointlist = nanpts;
        expect("NaN coordinate", "p", &in, TANGLE_ERR_PARSE, "not a finite number");
    }
    {
        /* all points on one line: nothing to mesh, and the next call still works */
        static const double line[6] = { 0, 0, 1, 0, 2, 0 };
        tangle_input_init(&in); in.pointlist = line; in.npoints = 3;
        expect("collinear points: mesh failure", "", &in, TANGLE_ERR_MESH, "Error");
        square(&in);
        expect("call after a failure succeeds", "pq30", &in, TANGLE_OK, NULL);
    }
    {
        /* cleaning: a point 1e-9 from point 0 merges only with a tolerance */
        static const double p5[10] = { 0, 0, 1, 0, 1, 1, 0, 1, 1e-9, 1e-9 };
        int n0, n1, rc1;
        tangle_input_init(&in); in.pointlist = p5; in.npoints = 5;
        in.segmentlist = sq_seg; in.nsegments = 4;
        tangle_result_init(&out); rc = tangle_triangulate(&in, "pj", &out); n0 = out.npoints; tangle_free_result(&out);
        in.clean_tolerance = 1e-6;
        tangle_result_init(&out); rc1 = tangle_triangulate(&in, "pj", &out); n1 = out.npoints; tangle_free_result(&out);
        check("clean_tolerance merges a near-duplicate point", rc == TANGLE_OK && rc1 == TANGLE_OK && n0 == 5 && n1 == 4);
    }
    {
        /* hole and region: square in a square, inner one a hole, then a region */
        static const double p8[16] = { 0, 0, 4, 0, 4, 4, 0, 4, 1, 1, 3, 1, 3, 3, 1, 3 };
        static const int s8[16] = { 0, 1, 1, 2, 2, 3, 3, 0, 4, 5, 5, 6, 6, 7, 7, 4 };
        static const double hole[2] = { 2, 2 };
        static const double regs[8] = { 2, 2, 7, 0.05, 0.5, 0.5, 3, -1 };
        int inside = 0, t, n7 = 0, n3 = 0, nh;
        tangle_input_init(&in); in.pointlist = p8; in.npoints = 8; in.segmentlist = s8; in.nsegments = 8;
        in.holelist = hole; in.nholes = 1;
        tangle_result_init(&out);
        rc = tangle_triangulate(&in, "pq30", &out);
        for (t = 0; rc == TANGLE_OK && t < out.ntriangles; t++) {
            double cx = 0, cy = 0;
            for (k = 0; k < 3; k++) { cx += out.pointlist[2 * out.trianglelist[3 * t + k]] / 3; cy += out.pointlist[2 * out.trianglelist[3 * t + k] + 1] / 3; }
            if (cx > 1 && cx < 3 && cy > 1 && cy < 3) inside++;
        }
        nh = out.ntriangles;
        check("hole is left empty", rc == TANGLE_OK && nh > 0 && inside == 0);
        tangle_free_result(&out);
        in.nholes = 0; in.regionlist = regs; in.nregions = 2;
        tangle_result_init(&out);
        rc = tangle_triangulate(&in, "pq30aA", &out);
        for (t = 0; rc == TANGLE_OK && t < out.ntriangles; t++) {
            if (out.triangleattributelist[t] == 7.0) n7++;
            if (out.triangleattributelist[t] == 3.0) n3++;
        }
        /* inner region: area 4, limit 0.05, so at least 80 triangles there */
        check("region attributes and per-region area limit",
              rc == TANGLE_OK && n7 >= 80 && n3 > 0 && n7 + n3 == out.ntriangles);
        t = out.ntriangles;
        tangle_free_result(&out);
        /* a bare `a` applies the region limit without A too, and returns no attributes */
        tangle_result_init(&out);
        rc = tangle_triangulate(&in, "pq30a", &out);
        check("bare a applies region limits without A",
              rc == TANGLE_OK && out.ntriangles == t && out.triangleattributelist == NULL
              && out.ntriangleattributes == 0);
        tangle_free_result(&out);
    }

    printf("%s: %d failure(s)\n", g_fail ? "SELFTEST FAILED" : "SELFTEST OK", g_fail);
    return g_fail ? 1 : 0;
}

int main(int argc, char **argv)
{
    TangleInput in;
    TangleResult out;
    Model m;
    int rc;

    if (argc == 2 && strcmp(argv[1], "--selftest") == 0) return selftest();
    if (argc != 3) {
        fprintf(stderr, "usage: tangle_c_test <options> <file.poly>\n       tangle_c_test --selftest\n");
        return 1;
    }
    memset(&m, 0, sizeof m);
    tangle_input_init(&in);
    tangle_result_init(&out);
    read_poly(argv[2], &m, &in);
    rc = tangle_triangulate(&in, argv[1], &out);
    if (rc != TANGLE_OK) fprintf(stderr, "%s", out.message ? out.message : "");
    else dump(&out);
    tangle_free_result(&out);
    free_model(&m);
    return rc;
}
