// The input of the medial-template code (libcdgbs/MedialTemplate.hpp),
// filled from a SurfGBS: its domain mesh, the domain boundary curves and
// the harmonic (s, h) parameters.

#include "libcdgbs/MedialTemplate.hpp"
#include "libcdgbs/SurfGBS.hpp"

#include <cstddef>

using namespace libcdgbs;

bool SurfGBS::template_domain(TemplateDomain& domain, const Mesh* surface) const
{
  domain = TemplateDomain();

  // Loops other than the perimeter (holes) are not handled by the template
  // code yet.
  if (num_loops != 1 || num_sides.size() != 1) {
    return false;
  }
  const size_t nv = meshDomain.n_vertices();
  const size_t sides = num_sides[0];
  if (nv == 0 || sides == 0 || s_coords.size() != nv || h_coords.size() != nv) {
    return false;
  }
  if (domain_boundary_curves.size() != 1 || domain_boundary_curves[0].size() != sides) {
    return false;
  }
  if (surface && surface->n_vertices() != nv) {
    return false;
  }
  for (size_t v = 0; v < nv; ++v) {
    if (s_coords[v].size() != 1 || s_coords[v][0].size() != sides ||
        h_coords[v].size() != 1 || h_coords[v][0].size() != sides) {
      return false;
    }
  }

  domain.points.reserve(nv);
  domain.world.reserve(nv);
  for (const auto& v : meshDomain.vertices()) {
    const auto& p = meshDomain.point(v);
    domain.points.push_back(Geometry::Point2D(p[0], p[1]));
    if (surface) {
      const auto& q = surface->point(surface->vertex_handle(v.idx()));
      domain.world.push_back(Geometry::Point3D(q[0], q[1], q[2]));
    }
    else {
      domain.world.push_back(Geometry::Point3D(p[0], p[1], 0.0));
    }
  }

  domain.tris.reserve(meshDomain.n_faces());
  for (const auto& f : meshDomain.faces()) {
    std::array<size_t, 3> tri{0, 0, 0};
    size_t k = 0;
    for (const auto& v : meshDomain.fv_range(f)) {
      if (k < 3) {
        tri[k] = size_t(v.idx());
      }
      ++k;
    }
    if (k != 3) {
      domain = TemplateDomain();
      return false;
    }
    domain.tris.push_back(tri);
  }

  domain.boundary.resize(sides);
  for (size_t i = 0; i < sides; ++i) {
    domain.boundary[i].reserve(domain_boundary_curves[0][i].size());
    for (const auto& q : domain_boundary_curves[0][i]) {
      domain.boundary[i].push_back(Geometry::Point2D(q[0], q[1]));
    }
  }

  domain.s.assign(sides, std::vector<double>(nv, 0.0));
  domain.h = domain.s;
  for (size_t v = 0; v < nv; ++v) {
    for (size_t i = 0; i < sides; ++i) {
      domain.s[i][v] = s_coords[v][0][i];
      domain.h[i][v] = h_coords[v][0][i];
    }
  }
  return true;
}
