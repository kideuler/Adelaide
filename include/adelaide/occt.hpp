// Adelaide for Open CASCADE: triangle meshes of CAD faces.
#pragma once

#include "adelaide/adelaide.hpp"

#include <TopoDS_Face.hxx>
#include <TopoDS_Shape.hxx>

#include <vector>

namespace adelaide {

/// A face and the material that it is made of.
struct MaterialFace {
    TopoDS_Face face;
    int matID = 0;
};

/// Fills a face with triangles whose edges are about h long. Its surface may be curved: then all
/// points of the mesh are on it. The triangles are counter-clockwise about the face normal, so a
/// REVERSED face gives reversed triangles.
///
/// Where the surface bends too much for h, the edges are shorter, see Options::maxTurn. If h is a
/// function, it is also called for places near the face that are not on it.
///
/// Edges get more points where h is too coarse to keep them apart, see Options::maxHalvings.
/// Segment::edge in the result is the index of the edge in TopExp::MapShapes(face, TopAbs_EDGE,
/// map).
TriMesh triangulate(const TopoDS_Face& face, const SizeField& h, const Options& options = {});

/// Fills several faces with one mesh, in which every triangle has the matID of its face. They can
/// be all faces of a solid, or those of several solids, or they can lie apart.
///
/// Where two faces touch they must share the edge, as they do after BRepBuilderAPI_Sewing or
/// BRepAlgoAPI_BuilderAlgo; otherwise the error is Crossing. A common edge is sampled once, so the
/// triangles on both sides have the same points.
///
/// The triangles are counter-clockwise about the normal of their face. But if all faces are in one
/// plane, they are so about the normal of the first one, whichever way the others are turned.
///
/// Segment::edge is the index in one map for all faces: call TopExp::MapShapes(face,
/// TopAbs_EDGE, map) for one after the other.
TriMesh triangulate(const std::vector<MaterialFace>& faces, const SizeField& h,
                    const Options& options = {});

/// Fills all faces of a shape, for example of a solid: triangulate(facesOf(shape), h, options).
TriMesh triangulate(const TopoDS_Shape& shape, const SizeField& h, const Options& options = {});

/// The faces of a shape, each of them once, even if it is between two solids. matID is the number
/// of the face, starting with 1, which is its index in TopExp::MapShapes(shape, TopAbs_FACE, map).
std::vector<MaterialFace> facesOf(const TopoDS_Shape& shape);

/// Turns the edges of a face into a 1D mesh with segments at most h long. It tells nothing about
/// the surface between them: if that is curved, only triangulate(face) can fill it.
///
/// The points start with the vertices of the face: vertex i of TopExp::MapShapes(face,
/// TopAbs_VERTEX, map) is point i - 1. A corner in the middle of an edge, as in a polyline, gets a
/// point too. The direction in which a face uses an edge does not matter for the points on it, so
/// faces that share an edge get the same ones if h is a number. A function may have to be lowered
/// in one face because of what it is in there, see SizeField::maxGrowth: then use sampleFaces.
/// halvings[e], if there, tells how often to halve the pieces of edge e.
Mesh1D sampleFace(const TopoDS_Face& face, const SizeField& h,
                  const std::vector<int>& halvings = {});

/// The same for several faces, with their matID on both sides of the segments. They must be in one
/// plane, else the error is NotPlanar. The maps are filled with the shapes of one face after the
/// other.
Mesh1D sampleFaces(const std::vector<MaterialFace>& faces, const SizeField& h,
                   const std::vector<int>& halvings = {});

} // namespace adelaide
