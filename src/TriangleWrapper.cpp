#include "libcdgbs/TriangleWrapper.hpp"
#include <triangle.h>
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <iomanip>
#include <map>
#include <sstream>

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
      if (loop_idx > 0) { // skip first loop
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

    // The corners: where a side of a loop of several sides starts.
    std::vector<char> corner(pts2D.size(), 0);
    for (const auto& loop : loops) {
      if (loop.size() < 2) { continue; }
      for (const auto& sub : loop) {
        if (sub.empty()) { continue; }
        const auto found = index.find({sub.front().x(), sub.front().y()});
        if (found != index.end()) { corner[std::size_t(found->second)] = 1; }
      }
    }

    // fill in.pointlist
    in.numberofpoints = int(pts2D.size());
    in.pointlist = (double*)std::malloc(in.numberofpoints * 2 * sizeof(double));
    for (int i = 0; i < in.numberofpoints; ++i) {
      in.pointlist[2 * i] = pts2D[i][0];
      in.pointlist[2 * i + 1] = pts2D[i][1];
    }

    // fill in.segmentlist
    in.numberofsegments = int(segs.size());
    in.segmentlist = (int*)std::malloc(in.numberofsegments * 2 * sizeof(int));
    for (int i = 0; i < in.numberofsegments; ++i) {
      in.segmentlist[2 * i] = segs[i].first;
      in.segmentlist[2 * i + 1] = segs[i].second;
    }
    in.segmentmarkerlist = nullptr;

    if (holes.size() > 0) {
      in.numberofholes = int(holes.size());
      in.holelist = (double*)std::malloc(in.numberofholes * 2 * sizeof(double));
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
      // The corners of the loops as they were given, to the last bit: a corner of the mesh is
      // then the corner of the domain's curves. (Triangle puts the points it was given first.)
      //
      // All other points are rounded to single precision, as all points once were. That
      // rounding is noise of some 1e-8 of the size, and it is kept on purpose: on a domain
      // with exact symmetries (a square, a regular polygon) it makes sure that no vertex of
      // the mesh is at exactly the same distance from two sides, which the extraction of the
      // medial axis (MedialTemplate.cpp) is not written for -- not in the interior, and not
      // on the boundary (the middle of a side of a square).
      if (i < int(corner.size()) && corner[std::size_t(i)]) {
        vh.push_back(mesh.add_vertex({out.pointlist[2 * i], out.pointlist[2 * i + 1], 0.0}));
      } else {
        vh.push_back(mesh.add_vertex({float(out.pointlist[2 * i]), float(out.pointlist[2 * i + 1]), 0.0f}));
      }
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
    free(in.pointlist);
    free(in.segmentlist);
    free(in.holelist);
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
