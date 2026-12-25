// Adelaide for Open CASCADE: triangle meshes of planar CAD faces.
#pragma once

#include "adelaide/adelaide.hpp"

#include <TopoDS_Face.hxx>

#include <vector>

namespace adelaide {

/// A planar face and the material that it is made of.
struct MaterialFace {
    TopoDS_Face face;
    int matID = 0;
};

/// Fills a planar face with triangles whose edges are about h long. They are counter-clockwise
/// about the face normal, so a REVERSED face gives reversed triangles.
///
/// If h is a function, it is also called for places between a curved edge and its chords, which
/// can be a little outside the face.
///
/// The edges are sampled with sampleFace. They get more points where these are too coarse to keep
/// them apart, or to keep the area of the face, see Options::maxHalvings. Segment::edge in the
/// result is the index of the edge in TopExp::MapShapes(face, TopAbs_EDGE, map).
TriMesh triangulate(const TopoDS_Face& face, const SizeField& h, const Options& options = {});

/// Fills several faces of one plane with one mesh, in which every triangle has the matID of its
/// face. Faces can touch each other, fill each other's holes, or lie apart.
///
/// Where two faces touch they must share the edge, as they do after BRepAlgoAPI_BuilderAlgo;
/// otherwise the error is Crossing. A common edge is sampled once, so the triangles on both sides
/// have the same points. The triangles are counter-clockwise about the normal of the first face,
/// whichever way the others are turned.
///
/// Segment::edge is the index in one map for all faces: call TopExp::MapShapes(face,
/// TopAbs_EDGE, map) for one after the other.
TriMesh triangulate(const std::vector<MaterialFace>& faces, const SizeField& h,
                    const Options& options = {});

/// Turns the edges of a face into a 1D mesh with segments at most h long.
///
/// The points start with the vertices of the face: vertex i of TopExp::MapShapes(face,
/// TopAbs_VERTEX, map) is point i - 1. A corner in the middle of an edge, as in a polyline, gets a
/// point too. The direction in which a face uses an edge does not matter for the points on it, so
/// faces that share an edge get the same ones if h is a number. A function may have to be lowered
/// in one face because of what it is in there, see SizeField::maxGrowth: then use sampleFaces.
/// halvings[e], if there, tells how often to halve the pieces of edge e.
Mesh1D sampleFace(const TopoDS_Face& face, const SizeField& h,
                  const std::vector<int>& halvings = {});

/// The same for several faces of one plane, with their matID on both sides of the segments. The
/// maps are filled with the shapes of one face after the other.
Mesh1D sampleFaces(const std::vector<MaterialFace>& faces, const SizeField& h,
                   const std::vector<int>& halvings = {});

} // namespace adelaide
