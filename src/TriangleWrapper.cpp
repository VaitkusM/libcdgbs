#include "libcdgbs/TriangleWrapper.hpp"
#include <triangle.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <iomanip>
#include <map>
#include <sstream>
#include <stdexcept>
#include <vector>

namespace {
  // Whether p is inside the closed polygon (by the number of crossings of a ray to the right).
  bool insidePolygon(const std::vector<std::array<double, 2>>& polygon, const std::array<double, 2>& p) {
    bool inside = false;
    for (size_t i = 0, j = polygon.size() - 1; i < polygon.size(); j = i++) {
      const auto& a = polygon[i];
      const auto& b = polygon[j];
      if ((a[1] > p[1]) != (b[1] > p[1]) && p[0] < a[0] + (b[0] - a[0]) * (p[1] - a[1]) / (b[1] - a[1])) { inside = !inside; }
    }
    return inside;
  }

  // A point inside the polygon: the middle of the first stretch that a horizontal line has
  // inside it. (A few lines are tried: one can pass through a vertex.)
  bool interiorPoint(const std::vector<std::array<double, 2>>& polygon, std::array<double, 2>& inside) {
    if (polygon.size() < 3) { return false; }
    double lo = polygon[0][1], hi = lo;
    for (const auto& p : polygon) {
      lo = std::min(lo, p[1]);
      hi = std::max(hi, p[1]);
    }
    for (const double part : {0.5, 0.37, 0.63, 0.21, 0.79, 0.11, 0.89}) {
      const double y = lo + part * (hi - lo);
      std::vector<double> xs;
      for (size_t i = 0, j = polygon.size() - 1; i < polygon.size(); j = i++) {
        const auto& a = polygon[i];
        const auto& b = polygon[j];
        if ((a[1] > y) != (b[1] > y)) { xs.push_back(a[0] + (b[0] - a[0]) * (y - a[1]) / (b[1] - a[1])); }
      }
      std::sort(xs.begin(), xs.end());
      if (xs.size() >= 2 && xs[1] > xs[0]) {
        const std::array<double, 2> found{0.5 * (xs[0] + xs[1]), y};
        if (insidePolygon(polygon, found)) {
          inside = found;
          return true;
        }
      }
    }
    return false;
  }
} // namespace

namespace libcdgbs {
  Mesh TriangleWrapper::triangulate_loop(
    std::vector<std::vector<std::vector<Eigen::Vector3d>>> const& loops,
    double L_target,
    double min_angle,
    double area_factor
  ) {
    // Prepare the input struct
    struct triangulateio in{}, out{};
    std::map<std::pair<double, double>, int> index;
    std::vector<std::array<double, 2>> pts2D;
    std::vector<std::pair<int, int>> segs;
    std::vector<Eigen::Vector3d> holes;
    size_t samples = 0; // of all loops so far

    for (size_t loop_idx = 0; loop_idx < loops.size(); ++loop_idx) {
      auto const& loop = loops[loop_idx];
      Eigen::Vector3d cog(0.0, 0.0, 0.0);
      size_t num_pts = 0;
      for (size_t si = 0; si < loop.size(); ++si) {
        const auto& sub = loop[si];
        for (size_t i = 0; i < sub.size() - 1; ++i) {
          cog += sub[i];
          ++num_pts;
        }

        for (size_t i = 0; i + 1 < sub.size() - 1; ++i) {
          auto const& P = sub[i], & Q = sub[i + 1];
          std::pair<double, double> a{ P.x(),P.y() }, b{ Q.x(),Q.y() };
          // get or create index for a
          int ia = index.count(a) ? index[a] : (index[a] = pts2D.size(), pts2D.push_back({ a.first,a.second }), int(pts2D.size() - 1));
          // same for b
          int ib = index.count(b) ? index[b] : (index[b] = pts2D.size(), pts2D.push_back({ b.first,b.second }), int(pts2D.size() - 1));

          if (si > 0 && i == 0) { // connecting to previous subcurve
            auto prevP = loop[si - 1][loop[si - 1].size() - 2];
            std::pair<double, double> key{ prevP.x(), prevP.y() };
            int idx = index[key];
            segs.emplace_back(idx, ia);
          }

          segs.emplace_back(ia, ib);

          if (si == loop.size() - 1 && i == sub.size() - 3) { // closing loop at last subcurve
            auto nextP = loop.front().front();
            std::pair<double, double> key{ nextP.x(), nextP.y() };
            int idx = index[key];
            segs.emplace_back(ib, idx);
          }
        }
      }
      cog /= num_pts;
      // The points are numbered as they come, and the callers count on point k being sample
      // k of the boundary: two samples at one place would be one point, and every later
      // number would be another sample's.
      samples += num_pts;
      if (pts2D.size() != samples) {
        throw std::runtime_error("two samples of the domain boundary are at the same place");
      }
      if (loop_idx > 0) { // skip first loop
        // Triangle removes what it reaches from this point: it must be IN the hole. The mean
        // of the samples is, for a convex hole; for one that is not (a C, an L) it can lie
        // in the domain, which would then be removed in place of the hole.
        std::vector<std::array<double, 2>> polygon;
        for (const auto& sub : loop) {
          for (size_t i = 0; i + 1 < sub.size(); ++i) { polygon.push_back({sub[i].x(), sub[i].y()}); }
        }
        std::array<double, 2> seed{cog.x(), cog.y()};
        if (!insidePolygon(polygon, seed) && interiorPoint(polygon, seed)) {
          cog = Eigen::Vector3d(seed[0], seed[1], 0.0);
        }
        holes.push_back(cog);
      }
      // // close the loop
      // if (!loop.empty() && !loop.front().empty()) {
      //   auto const& F = loop.front().front();
      //   auto const& L = loop.back().back();
      //   auto fa = std::make_pair(F.x(), F.y());
      //   auto lb = std::make_pair(L.x(), L.y());
      //   int ifa = index[fa], ilb = index[lb];
      //   if (ifa != ilb) segs.emplace_back(ilb, ifa);
      // }
    }

    // fill in.pointlist
    // (Held by vectors: Triangle reports a failure by throwing.)
    in.numberofpoints = int(pts2D.size());
    std::vector<double> point_list(pts2D.size() * 2);
    in.pointlist = point_list.data();
    for (int i = 0; i < in.numberofpoints; ++i) {
      in.pointlist[2 * i] = pts2D[i][0];
      in.pointlist[2 * i + 1] = pts2D[i][1];
    }

    // fill in.segmentlist
    in.numberofsegments = int(segs.size());
    std::vector<int> segment_list(segs.size() * 2);
    in.segmentlist = segment_list.data();
    for (int i = 0; i < in.numberofsegments; ++i) {
      in.segmentlist[2 * i] = segs[i].first;
      in.segmentlist[2 * i + 1] = segs[i].second;
    }
    in.segmentmarkerlist = nullptr;

    std::vector<double> hole_list;
    if (holes.size() > 0) {
      in.numberofholes = int(holes.size());
      hole_list.resize(holes.size() * 2);
      in.holelist = hole_list.data();
      for (int i = 0; i < in.numberofholes; ++i) {
        in.holelist[2 * i] = holes[i].x();
        in.holelist[2 * i + 1] = holes[i].y();
      }
    }
    in.numberofregions = 0;

    out.pointlist = nullptr;
    out.pointattributelist = nullptr;
    out.pointmarkerlist = nullptr;
    out.trianglelist = nullptr;
    out.triangleattributelist = nullptr;
    out.segmentlist = nullptr;
    out.segmentmarkerlist = nullptr;

    // 1) Call triangle 
    // Recompute options for this run: no‐Steiner on loops + quality + area limit
    double A = (std::sqrt(3.0) / 4.0) * L_target * L_target;
    if (area_factor > 0.0 && std::isfinite(area_factor)) { A *= area_factor; }
    const double angle = !(min_angle > 0.0) ? 0.0 : std::min(min_angle, 33.0);
    // (Triangle reads plain decimals only, no exponents.)
    std::ostringstream opts;
    opts << "QpzYD" << std::fixed;
    if (angle >= 0.001) { opts << "q" << std::setprecision(3) << angle; }
    // The area with six decimals, as always -- unless that would write it
    // as zero, which Triangle refuses: then with the decimals that four
    // digits of it need.
    int decimals = 6;
    if (A > 0.0 && A < 5e-7) {
      for (double shown = A * 1e6; shown < 1000.0 && decimals < 300; shown *= 10.0) { ++decimals; }
    }
    opts << "a" << std::setprecision(decimals) << A;
    triangulate(const_cast<char*>(opts.str().c_str()), &in, &out,
      (struct triangulateio*)nullptr);

    // std::cout << "Triangle status code: " << status << std::endl;

    // 2) Build an OpenMesh TriMesh
    Mesh mesh;
    std::vector<Mesh::VertexHandle> vh;
    vh.reserve(out.numberofpoints);
    for (int i = 0; i < out.numberofpoints; ++i) {
      // In double precision, as Triangle has them: the points of the boundary are the points
      // that were given, to the last bit, and a corner of the mesh is the corner of the
      // domain's curves. (They were once rounded to single precision here.)
      vh.push_back(mesh.add_vertex({out.pointlist[2 * i], out.pointlist[2 * i + 1], 0.0}));
    }
    for (int i = 0; i < out.numberoftriangles; ++i) {
      mesh.add_face({
        vh[out.trianglelist[3 * i]],
        vh[out.trianglelist[3 * i + 1]],
        vh[out.trianglelist[3 * i + 2]]
        });
    }

    // Garbage collection to remove deleted faces
    mesh.request_face_status();
    mesh.request_vertex_status();
    mesh.request_edge_status();
    mesh.request_halfedge_status();

    if(false){// Detect and split boundary triangles
      std::vector<Mesh::FaceHandle> faces_to_split;
      for (auto f : mesh.faces()) {
        bool all_boundary = true;
        std::vector<Mesh::VertexHandle> face_vertices;
        for (auto v : mesh.fv_range(f)) {
          face_vertices.push_back(v);
          if (!mesh.is_boundary(v)) {
            all_boundary = false;
            break;
          }
        }
        if (all_boundary) {
          faces_to_split.push_back(f);
        }
      }

      for (auto f : faces_to_split) {
        std::vector<Mesh::VertexHandle> face_vertices;
        for (auto v : mesh.fv_range(f)) {
          face_vertices.push_back(v);
        }

        // Compute centroid
        Mesh::Point centroid(0.0f, 0.0f, 0.0f);
        for (auto v : face_vertices) {
          centroid += mesh.point(v);
        }
        centroid /= 3.0f;

        // Add centroid as a new vertex
        auto centroid_vh = mesh.add_vertex(centroid);

        // Replace the original face with three new faces
        mesh.delete_face(f, false);
        for (size_t i = 0; i < 3; ++i) {
          mesh.add_face(face_vertices[i], face_vertices[(i + 1) % 3], centroid_vh);
        }
      }
    }
    mesh.garbage_collection();

    //Checking if any vertex is orphaned
    for (auto v : mesh.vertices()) {
      if (mesh.is_isolated(v)) {
        std::cerr << "Orphaned vertex: " << "idx " << v.idx() << ", (x,y,z)" << mesh.point(v) << std::endl;
      }
    }

    // 4) Clean up
    trifree(reinterpret_cast<int*>(out.pointlist));
    trifree(reinterpret_cast<int*>(out.pointattributelist));
    trifree(out.pointmarkerlist);
    trifree(out.trianglelist);
    trifree(reinterpret_cast<int*>(out.triangleattributelist));
    trifree(out.segmentlist);
    trifree(out.segmentmarkerlist);

    return mesh;
  }

} // namespace libcdgbs
