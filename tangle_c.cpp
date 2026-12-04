// SPDX-License-Identifier: MIT
// Copyright (c) 2026 David Meeker
//
// tangle_c.cpp - plain C interface to the tangle mesher. See tangle_c.h.
//
// This file INCLUDES tangle.cpp, built as a library, so that the mesher itself
// needs no change to be reached from here. Compile this file and float256.cpp;
// do not also compile tangle.cpp.
//
//     g++ -O3 -std=c++17 -c tangle_c.cpp float256.cpp
//
// Everything here is conversion: arrays to a Mesh, the switch string to
// Options, runMeshPipeline(), and the Mesh back to arrays.

#ifndef TANGLE_AS_LIBRARY
#define TANGLE_AS_LIBRARY
#endif
#include "tangle.cpp"

#define TANGLE_STATUS_DEFINED      // tangle.cpp has just defined enum TangleStatus
#include "tangle_c.h"

#include <cstdlib>
#include <cstring>
#include <mutex>
#include <new>
#include <sstream>

namespace {

// The mesher keeps one scale-dependent tolerance in a global and reports
// through std::cerr, so one call at a time.
std::mutex g_tangleCallLock;

// Collects what the mesher writes to std::cerr and std::cout for the duration
// of a call, so a host process sees nothing on its console and the error text
// can be handed back.
struct ConsoleCapture {
    std::ostringstream text;
    std::streambuf* oldErr;
    std::streambuf* oldOut;
    ConsoleCapture(): oldErr(std::cerr.rdbuf(text.rdbuf())), oldOut(std::cout.rdbuf(text.rdbuf())) {}
    ~ConsoleCapture(){ std::cerr.rdbuf(oldErr); std::cout.rdbuf(oldOut); }
};

struct ApiError {
    int code;
    std::string text;
};

template<class T> T* allocArray(size_t n){
    // malloc(0) may return NULL; an empty array is reported as NULL with a
    // zero count instead.
    if(n==0) return nullptr;
    T* p=static_cast<T*>(std::malloc(n*sizeof(T)));
    if(!p) throw std::bad_alloc();
    return p;
}

char* dupMessage(const std::string& s){
    char* p=static_cast<char*>(std::malloc(s.size()+1));
    if(p) std::memcpy(p, s.c_str(), s.size()+1);
    return p;
}

void freeArrays(TangleResult& io){
    std::free(io.pointlist);             io.pointlist=nullptr;
    std::free(io.pointattributelist);    io.pointattributelist=nullptr;
    std::free(io.pointmarkerlist);       io.pointmarkerlist=nullptr;
    std::free(io.trianglelist);          io.trianglelist=nullptr;
    std::free(io.triangleattributelist); io.triangleattributelist=nullptr;
    std::free(io.neighborlist);          io.neighborlist=nullptr;
    std::free(io.segmentlist);           io.segmentlist=nullptr;
    std::free(io.segmentmarkerlist);     io.segmentmarkerlist=nullptr;
    std::free(io.edgelist);              io.edgelist=nullptr;
    std::free(io.edgemarkerlist);        io.edgemarkerlist=nullptr;
    std::free(io.message);               io.message=nullptr;
    io.npoints=io.npointattributes=0;
    io.ntriangles=io.ntriangleattributes=0;
    io.nsegments=io.nedges=0;
}

// Check the switch string and return the part to hand to parseOptions().
// Anything tangle does not implement is refused rather than ignored: a caller
// who asked for a Voronoi diagram must not quietly get a plain mesh.
std::string checkSwitches(const char* switches){
    std::string out;
    const std::string s = switches ? switches : "";
    size_t i=0;
    auto number=[&](char sw){
        // digits with at most one '.', and at least one digit
        size_t start=i; int dots=0, digits=0;
        while(i<s.size() && (std::isdigit((unsigned char)s[i]) || s[i]=='.')){
            if(s[i]=='.') dots++; else digits++;
            i++;
        }
        if(i==start) return;                    // bare switch: fine
        if(dots>1 || digits==0)
            throw ApiError{TANGLE_ERR_OPTION, std::string("Error: switch '")+sw+"' is followed by '"
                           +s.substr(start,i-start)+"', which is not a number.\n"};
        out.append(s, start, i-start);
    };
    while(i<s.size()){
        char c=s[i++];
        if(c=='-' || c==' ' || c=='\t') continue;
        switch(c){
            case 'p': case 'A': case 'e': case 'n': case 'Y': case 'j':
            case 'O': case 'R':
                out+=c; break;
            case 'q': case 'a':
                out+=c; number(c);
                if(i<s.size() && (s[i]=='e' || s[i]=='E') && i+1<s.size()
                   && (std::isdigit((unsigned char)s[i+1]) || s[i+1]=='-' || s[i+1]=='+')
                   && out.size()>1 && std::isdigit((unsigned char)out.back()))
                    throw ApiError{TANGLE_ERR_OPTION, std::string("Error: switch '")+c+"' takes a plain "
                                   "decimal number; scientific notation is not supported.\n"};
                break;
            // Console, file and numbering switches: nothing to do for an
            // in-memory call, where every index starts at 0.
            case 'z': case 'Q': case 'V': case 'B': case 'N': case 'E': case 'P': case 'I': case 'X':
                break;
            case 'C':
                throw ApiError{TANGLE_ERR_OPTION,
                    "Error: switch 'C' is not accepted here. It means \"check the mesh\" in Triangle "
                    "and \"clean the input\" on the tangle command line. To clean the input, set "
                    "clean_tolerance in the input struct.\n"};
            default: {
                const char* what=nullptr;
                switch(c){
                    case 'r': what="refining an existing mesh"; break;
                    case 'v': what="Voronoi output"; break;
                    case 'c': what="enclosing the convex hull"; break;
                    case 'D': what="conforming Delaunay output"; break;
                    case 'S': what="a limit on added points"; break;
                    case 'u': what="a user-defined size test"; break;
                    case 'o': what="higher-order elements"; break;
                    case 'i': case 'F': case 'l': what="choosing the triangulation algorithm"; break;
                    case 's': what="forcing segments by splitting"; break;
                    case 'w': what="weighted triangulation"; break;
                    case 'g': case 'x': what="this file output"; break;
                }
                std::string m=std::string("Error: switch '")+c+"' is not supported";
                if(what) m+=std::string(" (tangle does not implement ")+what+")";
                throw ApiError{TANGLE_ERR_OPTION, m+".\n"};
            }
        }
    }
    return out;
}

bool finite2(const double* p){ return std::isfinite(p[0]) && std::isfinite(p[1]); }

void buildMesh(const TangleInput& in, const Options& opts, Mesh& mesh){
    const int first = 0;            // every index starts at 0
    if(in.npoints<0 || in.npointattributes<0 || in.nsegments<0
       || in.nholes<0 || in.nregions<0)
        throw ApiError{TANGLE_ERR_USAGE, "Error: a count in the input struct is negative.\n"};
    if(in.npoints>0 && !in.pointlist)
        throw ApiError{TANGLE_ERR_USAGE, "Error: npoints is set but pointlist is NULL.\n"};
    if(in.npointattributes>0 && in.npoints>0 && !in.pointattributelist)
        throw ApiError{TANGLE_ERR_USAGE, "Error: npointattributes is set but "
                                         "pointattributelist is NULL.\n"};

    const int np=in.npoints, na=in.npointattributes;
    mesh.vertices.resize(np);
    for(int i=0;i<np;i++){
        if(!finite2(in.pointlist+2*i)){
            std::ostringstream m;
            m<<"Error: point "<<i+first<<" has a coordinate that is not a finite number.\n";
            throw ApiError{TANGLE_ERR_PARSE, m.str()};
        }
        Point& p=mesh.vertices[i];
        p.x=in.pointlist[2*i]; p.y=in.pointlist[2*i+1];
        p.id=i+first;
        p.marker=in.pointmarkerlist ? in.pointmarkerlist[i] : 0;
        p.attribs.assign(in.pointattributelist ? in.pointattributelist+(size_t)na*i : nullptr,
                         in.pointattributelist ? in.pointattributelist+(size_t)na*(i+1) : nullptr);
    }
    if(!opts.pslg) return;          // points only, as in Triangle without -p

    if(in.nsegments>0 && !in.segmentlist)
        throw ApiError{TANGLE_ERR_USAGE, "Error: nsegments is set but segmentlist is NULL.\n"};
    if(in.nholes>0 && !in.holelist)
        throw ApiError{TANGLE_ERR_USAGE, "Error: nholes is set but holelist is NULL.\n"};
    if(in.nregions>0 && !in.regionlist)
        throw ApiError{TANGLE_ERR_USAGE, "Error: nregions is set but regionlist is NULL.\n"};

    mesh.segments.resize(in.nsegments);
    for(int i=0;i<in.nsegments;i++){
        Segment& sg=mesh.segments[i];
        sg.v0=in.segmentlist[2*i]-first; sg.v1=in.segmentlist[2*i+1]-first;
        for(int v : {sg.v0, sg.v1}){
            if(v<0 || v>=np){
                std::ostringstream m;
                m<<"Error: segment "<<i+first<<" references vertex "<<v+first<<" but there are "
                 <<np<<" vertices, numbered from 0.\n";
                throw ApiError{TANGLE_ERR_PARSE, m.str()};
            }
        }
        sg.marker=in.segmentmarkerlist ? in.segmentmarkerlist[i] : 0;
    }
    mesh.holes.resize(in.nholes);
    for(int i=0;i<in.nholes;i++){
        if(!finite2(in.holelist+2*i))
            throw ApiError{TANGLE_ERR_PARSE, "Error: a hole has a coordinate that is not a finite number.\n"};
        mesh.holes[i]={in.holelist[2*i], in.holelist[2*i+1]};
    }
    mesh.regions.resize(in.nregions);
    for(int i=0;i<in.nregions;i++){
        const double* r=in.regionlist+4*i;
        if(!finite2(r) || !std::isfinite(r[2]) || std::isnan(r[3]))
            throw ApiError{TANGLE_ERR_PARSE, "Error: a region has a value that is not a finite number.\n"};
        mesh.regions[i]={r[0], r[1], r[2], r[3]>0.0 ? r[3] : -1.0};
    }
}

void exportMesh(const Mesh& mesh, const Options& opts, int nAttribs, TangleResult& out){
    const int first = 0;
    const size_t nv=mesh.vertices.size(), nt=mesh.triangles.size();
    if(nv>(size_t)INT_MAX/3 || nt>(size_t)INT_MAX/3)
        throw ApiError{TANGLE_ERR_INTERNAL, "Error: the mesh is too large for int counts.\n"};

    out.npoints=(int)nv;
    out.npointattributes=nAttribs;
    out.pointlist=allocArray<double>(2*nv);
    out.pointmarkerlist=allocArray<int>(nv);
    out.pointattributelist=allocArray<double>((size_t)nAttribs*nv);
    for(size_t i=0;i<nv;i++){
        const Point& p=mesh.vertices[i];
        out.pointlist[2*i]=p.x; out.pointlist[2*i+1]=p.y;
        out.pointmarkerlist[i]=p.marker;
        // Vertices added by the mesher carry no attributes: report 0.
        for(int a=0;a<nAttribs;a++)
            out.pointattributelist[(size_t)nAttribs*i+a] = a<(int)p.attribs.size() ? p.attribs[a] : 0.0;
    }

    out.ntriangles=(int)nt;
    out.trianglelist=allocArray<int>(3*nt);
    for(size_t i=0;i<nt;i++)
        for(int j=0;j<3;j++) out.trianglelist[3*i+j]=mesh.triangles[i].v[j]+first;
    if(opts.regions){
        out.ntriangleattributes=1;
        out.triangleattributelist=allocArray<double>(nt);
        for(size_t i=0;i<nt;i++) out.triangleattributelist[i]=mesh.triangles[i].region_attrib;
    }
    if(opts.neighbors){
        out.neighborlist=allocArray<int>(3*nt);
        for(size_t i=0;i<nt;i++)
            for(int j=0;j<3;j++){
                int nb=mesh.triangles[i].neighbors[j];
                out.neighborlist[3*i+j] = nb<0 ? -1 : nb+first;
            }
    }

    if(opts.pslg){
        const size_t ns=mesh.segments.size();
        out.nsegments=(int)ns;
        out.segmentlist=allocArray<int>(2*ns);
        out.segmentmarkerlist=allocArray<int>(ns);
        for(size_t i=0;i<ns;i++){
            out.segmentlist[2*i]=mesh.segments[i].v0+first;
            out.segmentlist[2*i+1]=mesh.segments[i].v1+first;
            out.segmentmarkerlist[i]=mesh.segments[i].marker;
        }
    }

    if(opts.edges){
        // Edge markers by the rule writeEdgeFile uses: a segment's own marker;
        // a boundary edge gets at least 1; an interior non-segment edge gets 0.
        const size_t ne=mesh.edges.size();
        std::unordered_map<std::pair<int,int>,int,PairHash> segMarker;
        segMarker.reserve(mesh.segments.size()*2+8);
        for(auto& sg:mesh.segments) segMarker[edgeKey(sg.v0,sg.v1)]=sg.marker;
        const bool haveFlags=(mesh.edge_boundary.size()==ne);
        std::unordered_map<std::pair<int,int>,int,PairHash> edgeCount;
        if(!haveFlags)
            for(auto& t:mesh.triangles){
                if(t.v[0]<0) continue;
                for(int j=0;j<3;j++) edgeCount[edgeKey(t.v[j],t.v[(j+1)%3])]++;
            }
        out.nedges=(int)ne;
        out.edgelist=allocArray<int>(2*ne);
        out.edgemarkerlist=allocArray<int>(ne);
        for(size_t i=0;i<ne;i++){
            int a=mesh.edges[i].first, b=mesh.edges[i].second;
            auto key=edgeKey(a,b);
            bool isBoundary = haveFlags ? (mesh.edge_boundary[i]!=0) : (edgeCount[key]==1);
            int marker=0;
            auto it=segMarker.find(key);
            if(it!=segMarker.end()){
                marker=it->second;
                if(marker==0 && isBoundary) marker=1;
            } else if(isBoundary) marker=1;
            out.edgelist[2*i]=a+first; out.edgelist[2*i+1]=b+first;
            out.edgemarkerlist[i]=marker;
        }
    }
}

// The structs as first released. A later, larger struct must still accept a
// caller built against these.
const size_t TANGLE_INPUT_MIN_SIZE  = sizeof(TangleInput);
const size_t TANGLE_RESULT_MIN_SIZE = sizeof(TangleResult);

} // namespace

extern "C" int tangle_triangulate(const TangleInput* in, const char* options, TangleResult* out)
{
    if(!out) return TANGLE_ERR_USAGE;
    if(out->struct_size<TANGLE_RESULT_MIN_SIZE) return TANGLE_ERR_USAGE;   // cannot even hold a message

    // Work on a full-size local copy of each struct, so fields a caller's older
    // struct does not have read as zero and are never written through.
    const size_t outSize=std::min(out->struct_size, sizeof(TangleResult));
    TangleResult result;
    std::memset(&result, 0, sizeof(result));
    result.struct_size=out->struct_size;

    int rc=TANGLE_OK;
    std::string message;
    {
        std::lock_guard<std::mutex> lock(g_tangleCallLock);
        ConsoleCapture console;
        try{
            if(!in) throw ApiError{TANGLE_ERR_USAGE, "Error: the input struct is NULL.\n"};
            if(in->struct_size<TANGLE_INPUT_MIN_SIZE)
                throw ApiError{TANGLE_ERR_USAGE, "Error: the input struct was not set up with "
                                                 "tangle_input_init() (struct_size is too small).\n"};
            TangleInput input;
            std::memset(&input, 0, sizeof(input));
            std::memcpy(&input, in, std::min(in->struct_size, sizeof(TangleInput)));

            Options opts=parseOptions(checkSwitches(options));
            opts.quiet=true;
            if(std::isnan(input.clean_tolerance))
                throw ApiError{TANGLE_ERR_USAGE, "Error: clean_tolerance is not a number.\n"};
            if(input.clean_tolerance!=0.0){
                opts.clean_pslg=true;
                opts.clean_tol = input.clean_tolerance>0.0 ? input.clean_tolerance : -1.0;
            }

            Mesh mesh;
            buildMesh(input, opts, mesh);
            rc=runMeshPipeline(mesh, opts);
            if(rc==TANGLE_OK) exportMesh(mesh, opts, input.npointattributes, result);
            message=console.text.str();
            if(rc==TANGLE_OK) message.clear();          // warnings are not returned on success
            else if(message.empty()) message="Error: meshing failed.\n";
        }
        catch(const ApiError& e){ rc=e.code; message=e.text; }
        catch(const std::bad_alloc&){ rc=TANGLE_ERR_INTERNAL; message="Error: out of memory.\n"; }
        catch(const std::exception& e){
            rc=TANGLE_ERR_INTERNAL; message=std::string("Error: internal error: ")+e.what()+"\n";
        }
        catch(...){ rc=TANGLE_ERR_INTERNAL; message="Error: internal error.\n"; }
    }

    if(rc!=TANGLE_OK) freeArrays(result);       // a partly built result is not returned
    result.message=dupMessage(message);
    std::memcpy(out, &result, outSize);
    return rc;
}

extern "C" void tangle_free_result(TangleResult* out)
{
    if(!out || out->struct_size<TANGLE_RESULT_MIN_SIZE) return;
    TangleResult local;
    std::memset(&local, 0, sizeof(local));
    const size_t n=std::min(out->struct_size, sizeof(TangleResult));
    std::memcpy(&local, out, n);
    freeArrays(local);
    std::memcpy(out, &local, n);
}
