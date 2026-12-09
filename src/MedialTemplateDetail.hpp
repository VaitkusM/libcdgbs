#pragma once

// Internals of the medial-template code shared by its sources
// (MedialTemplate.cpp, TemplateLattice.cpp). Not installed.

#include "libcdgbs/MedialTemplate.hpp"

#include <vector>

namespace libcdgbs {
namespace detail {

double polylineLength(const std::vector<Geometry::Point2D> &poly);
/// Point at arc-length fraction t along a polyline.
Geometry::Point2D polylineAt(const std::vector<Geometry::Point2D> &poly, double t);

/// elevateTemplate, also reporting where the new vertices come from: for
/// every old vertex the new index of the corner it persists as, for every
/// old edge the new vertex on it (boundary edges), for every old face its
/// new vertex; -1 where there is none.
MedialTemplate elevateWithProvenance(const MedialTemplate &tpl, std::vector<int> *corner_new,
                                     std::vector<int> *edge_vertex,
                                     std::vector<int> *face_vertex);

} // namespace detail
} // namespace libcdgbs
