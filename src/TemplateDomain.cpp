// The input of the medial-template code (libcdgbs/MedialTemplate.hpp),
// filled from a SurfGBS: its domain mesh, the domain boundary curves and
// the harmonic (s, h) parameters.

#include "libcdgbs/MedialTemplate.hpp"
#include "libcdgbs/SurfGBS.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>

using namespace libcdgbs;

bool SurfGBS::gbs_exterior_part(TemplateExteriorPart& exterior) const
{
  const size_t nv = meshDomain.n_vertices();
  exterior.points.assign(nv, Geometry::Point3D(0.0, 0.0, 0.0));
  exterior.sum.assign(nv, 0.0);
  if (nv == 0 || blend_functions.size() != nv) {
    exterior = TemplateExteriorPart();
    return false;
  }
  // As in evaluate_mesh_gbs, without the division by the sum.
  for (size_t v = 0; v < nv; ++v) {
    for (size_t loop = 0; loop < num_loops; ++loop) {
      for (size_t side = 0; side < num_sides[loop]; ++side) {
        for (size_t row = 0; row < num_rows[loop][side]; ++row) {
          for (size_t col = 0; col < num_cols[loop][side]; ++col) {
            const double weight = blend_functions[v][loop][side][row][col];
            exterior.points[v] += ribbons[loop][side].controlPoint(col, row) * weight;
            exterior.sum[v] += weight;
          }
        }
      }
    }
    if (displacement && displacement_correction.size() == nv) {
      exterior.points[v] += displacement_correction[v];
    }
  }
  return true;
}

TemplateBoundary SurfGBS::template_boundary() const
{
  // The ribbon and its own parameter for a side of the template domain: a
  // periodic loop is one side over all its ribbons, ribbon r covering
  // [r / N, (r + 1) / N).
  struct Place {
    size_t loop = 0, ribbon = 0;
    double u = 0.0;
  };
  const SurfGBS* self = this;
  const auto place = [self](size_t side, double s) {
    Place out;
    size_t first = 0;
    for (size_t loop = 0; loop < self->num_loops; ++loop) {
      const bool closed = loop < self->periodic.size() && self->periodic[loop];
      const size_t count = closed ? 1 : self->num_sides[loop];
      if (side < first + count) {
        out.loop = loop;
        if (closed) {
          const double n = double(self->num_sides[loop]);
          const double t = (s - std::floor(s)) * n;
          out.ribbon = std::min(size_t(t), self->num_sides[loop] - 1);
          out.u = t - double(out.ribbon);
        }
        else {
          out.ribbon = side - first;
          out.u = std::min(std::max(s, 0.0), 1.0);
        }
        return out;
      }
      first += count;
    }
    return out;
  };
  // A C1 loop of Bezier ribbons (merge_inner_c1) is blended as ONE periodic
  // C1 cubic spline through the two middle columns of every ribbon (see
  // compute_blend_functions); the end columns of the ribbons are not used.
  const auto c1Loop = [self](size_t loop) {
    return loop < self->periodic.size() && self->periodic[loop] &&
           !(loop < self->periodic_ribbon.size() && self->periodic_ribbon[loop]);
  };
  // Row `row` of that spline at s, or (difference = true) row 1 - row 0.
  const auto c1Row = [self](size_t loop, double s, bool difference) {
    const size_t count = self->num_sides[loop];
    const std::vector<double> basis = periodicC1CubicBSplineBasis(s, count);
    Geometry::Point3D sum(0.0, 0.0, 0.0);
    for (size_t r = 0; r < count; ++r) {
      for (size_t c = 0; c < 2; ++c) {
        const auto& ribbon = self->ribbons[loop][r];
        Geometry::Point3D term = ribbon.controlPoint(c + 1, 0);
        if (difference) {
          term = ribbon.controlPoint(c + 1, 1) - term;
        }
        sum += term * basis[2 * r + c];
      }
    }
    return sum;
  };
  TemplateBoundary boundary;
  boundary.point = [self, place, c1Loop, c1Row](size_t side, double s) {
    const Place at = place(side, s);
    if (c1Loop(at.loop)) {
      return c1Row(at.loop, s, false);
    }
    return self->ribbons[at.loop][at.ribbon].eval(at.u, 0.0);
  };
  boundary.cross = [self, place, c1Loop, c1Row](size_t side, double s) -> Geometry::Vector3D {
    const Place at = place(side, s);
    if (c1Loop(at.loop)) {
      // The blend sum_k B^d_k(h / drawback) row_k has the cross derivative
      // (d / drawback) (row 1 - row 0): cross_derivative_scale times the
      // V-degree of the ribbon.
      const double deg_v =
        double(std::max<size_t>(self->ribbons[at.loop][at.ribbon].basisV().degree(), 1));
      return c1Row(at.loop, s, true) * (self->cross_derivative_scale(at.loop, at.ribbon) * deg_v);
    }
    Geometry::VectorMatrix derivatives;
    self->ribbons[at.loop][at.ribbon].eval(at.u, 0.0, 1, derivatives);
    return derivatives[0][1] * self->cross_derivative_scale(at.loop, at.ribbon);
  };
  return boundary;
}

bool SurfGBS::template_domain(TemplateDomain& domain, const Mesh* surface) const
{
  domain = TemplateDomain();

  const size_t nv = meshDomain.n_vertices();
  if (num_loops == 0 || num_sides.size() != num_loops || nv == 0 ||
      s_coords.size() != nv || h_coords.size() != nv ||
      domain_boundary_curves.size() != num_loops) {
    return false;
  }
  if (surface && surface->n_vertices() != nv) {
    return false;
  }
  for (size_t loop = 0; loop < num_loops; ++loop) {
    if (num_sides[loop] == 0 || domain_boundary_curves[loop].size() != num_sides[loop]) {
      return false;
    }
  }
  for (size_t v = 0; v < nv; ++v) {
    if (s_coords[v].size() != num_loops || h_coords[v].size() != num_loops) {
      return false;
    }
    for (size_t loop = 0; loop < num_loops; ++loop) {
      if (s_coords[v][loop].size() != num_sides[loop] ||
          h_coords[v][loop].size() != num_sides[loop]) {
        return false;
      }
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

  // The sides of all loops, one after the other. A periodic loop (a closed
  // ribbon, or the Bezier ribbons of a C1 loop, which share one (s, h)
  // pair) is ONE side: its polylines are joined into a closed one and its
  // parameters are those stored for its first ribbon.
  for (size_t loop = 0; loop < num_loops; ++loop) {
    const bool closed = loop < periodic.size() && periodic[loop];
    TemplateDomain::Loop entry;
    entry.first = domain.boundary.size();
    entry.count = closed ? 1 : num_sides[loop];
    entry.periodic = closed;
    domain.loops.push_back(entry);

    if (closed) {
      domain.boundary.emplace_back();
      auto& poly = domain.boundary.back();
      for (size_t side = 0; side < num_sides[loop]; ++side) {
        const auto& curve = domain_boundary_curves[loop][side];
        // The first sample of a ribbon repeats the last of the one before.
        for (size_t k = (side == 0 ? 0 : 1); k < curve.size(); ++k) {
          poly.push_back(Geometry::Point2D(curve[k][0], curve[k][1]));
        }
      }
      if (!poly.empty() && (poly.back() - poly.front()).norm() > 0.0) {
        poly.push_back(poly.front());
      }
    }
    else {
      for (size_t side = 0; side < num_sides[loop]; ++side) {
        domain.boundary.emplace_back();
        auto& poly = domain.boundary.back();
        poly.reserve(domain_boundary_curves[loop][side].size());
        for (const auto& q : domain_boundary_curves[loop][side]) {
          poly.push_back(Geometry::Point2D(q[0], q[1]));
        }
      }
    }

    for (size_t side = 0; side < entry.count; ++side) {
      domain.s.emplace_back(nv, 0.0);
      domain.h.emplace_back(nv, 0.0);
      // The h the GBS blends of the side are evaluated at: the deformed
      // one on a deformed side (compute_blend_functions, get_mu).
      const bool deformed = loop < side_deformed.size() && side < side_deformed[loop].size() &&
                            side_deformed[loop][side] && h_coords_deformed.size() == nv;
      for (size_t v = 0; v < nv; ++v) {
        domain.s.back()[v] = s_coords[v][loop][side];
        domain.h.back()[v] = deformed ? h_coords_deformed[v][loop][side] : h_coords[v][loop][side];
      }
    }
  }
  // A domain without holes has the default loop table.
  if (num_loops == 1 && !domain.loops[0].periodic) {
    domain.loops.clear();
  }
  return true;
}
