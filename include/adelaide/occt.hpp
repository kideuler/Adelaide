// Adelaide for Open CASCADE: triangle meshes of planar CAD faces.
#pragma once

#include "adelaide/adelaide.hpp"

#include <TopoDS_Face.hxx>

namespace adelaide {

/// Fills a planar face with triangles whose edges are about h long. They are counter-clockwise
/// about the face normal, so a REVERSED face gives reversed triangles.
///
/// The edges are sampled with sampleFace. Where the samples are too coarse to keep edges apart,
/// those edges are sampled more finely, up to options.maxRetries times. Segment::edge in the
/// result is the index of the edge in TopExp::MapShapes(face, TopAbs_EDGE, map).
TriMesh triangulate(const TopoDS_Face& face, double h, const Options& options = {});

/// Turns the edges of a face into a 1D mesh with segments at most h long.
///
/// The points start with the vertices of the face: vertex i of TopExp::MapShapes(face,
/// TopAbs_VERTEX, map) is point i - 1. The direction in which a face uses an edge does not matter
/// for the points on it, so faces that share an edge get the same ones.
/// refinement[e], if there, tells how often the pieces of edge e are to be halved.
Mesh1D sampleFace(const TopoDS_Face& face, double h, const std::vector<int>& refinement = {});

} // namespace adelaide
