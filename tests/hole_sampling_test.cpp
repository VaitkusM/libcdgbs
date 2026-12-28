// Test of InputParams::uniform_hole_sampling: the holes sampled at uniform
// parameters, with the same number of samples on every side of a hole.
//
//  - Without the option nothing changes (the samples of every loop are those
//    of a patch read without it).
//  - With it: the perimeter is sampled as before; sample k of the K of a hole
//    is at the loop parameter k / K; the patch is evaluated, with the
//    harmonic and with the implicit parameters.
//  - With the implicit parameters the s of a hole is then the angle around
//    its circle, in turns from the start of the loop, at every interior
//    vertex -- and without the option it is not (where the samples of the
//    hole are not at equal steps of its parameter).
//
// Run from the tests directory (the examples are read as ../examples/...).

#include "libcdgbs/SurfGBS.hpp"
#include "libcdgbs/TriangleWrapper.hpp"

#include <algorithm>
#include <cmath>
#include <functional>
#include <iostream>
#include <sstream>
#include <limits>
#include <string>
#include <vector>

namespace {

using libcdgbs::Mesh;
using libcdgbs::SurfGBS;

int failures = 0;

void check(bool ok, const std::string& what) {
    if (!ok) {
        ++failures;
        std::cout << "FAILED: " << what << std::endl;
    }
}

struct Built {
    SurfGBS surf;
    Mesh mesh;
    bool ok = false;
};

// @p stretch: the ribbons as read, stretched by this factor along x and
// loaded again (the sides of a hole then differ in length).
void build(Built& b, const std::string& file, const std::function<void(SurfGBS::InputParams&)>& set, double stretch = 1.0) {
    std::ostringstream quiet;
    std::streambuf* const err = std::cerr.rdbuf(quiet.rdbuf());
    std::streambuf* const out = std::cout.rdbuf(quiet.rdbuf());
    SurfGBS::InputParams params;
    // (The holes as circles: the s of a hole is checked as the angle around its circle below.
    // Holes that are ellipses: hole_test.cpp.)
    params.simple_domain_min_ellipse = std::numeric_limits<double>::infinity();
    set(params);
    const std::string path = "../examples/" + file;
    const bool mlp = file.size() > 4 && file.compare(file.size() - 4, 4, ".mlp") == 0;
    b.ok = mlp ? b.surf.readMLP(path, params) : b.surf.readMGBS(path, params);
    if (b.ok && stretch != 1.0) {
        auto loops = b.surf.ribbons;
        for (auto& loop : loops) {
            for (auto& ribbon : loop) {
                const auto n = ribbon.numControlPoints();
                for (std::size_t i = 0; i < n[0]; ++i) {
                    for (std::size_t j = 0; j < n[1]; ++j) { ribbon.controlPoint(i, j)[0] *= stretch; }
                }
            }
        }
        b.ok = b.surf.load_ribbons(loops, params);
    }
    b.ok = b.ok && b.surf.compute_domain_boundary() &&
           b.surf.compute_domain_mesh() && b.surf.compute_local_parameters() && b.surf.compute_blend_functions() &&
           b.surf.evaluate_mesh(b.mesh, true);
    std::cerr.rdbuf(err);
    std::cout.rdbuf(out);
}

// The loop parameter of every sample of a loop but the last (which is the
// first again): (side + t) / N.
std::vector<double> loopParameters(const SurfGBS& surf, std::size_t loop) {
    std::vector<double> u;
    const std::size_t n = surf.num_sides[loop];
    for (std::size_t side = 0; side < n; ++side) {
        const auto& params = surf.domain_boundary_params[loop][side];
        for (std::size_t i = 0; i + 1 < params.size(); ++i) { u.push_back((double(side) + params[i]) / double(n)); }
    }
    return u;
}

const double kPi = 3.14159265358979323846;

} // namespace

int main() {
    using P = SurfGBS::InputParams;
    check(!P().uniform_hole_sampling, "off by default");

    struct Case {
        const char* file;
        const char* name;
        std::function<void(P&)> set;
        std::size_t holes;
        double stretch = 1.0;
        /// The sides of a hole get different numbers of samples without the option.
        bool unequal = false;
    };
    const std::vector<Case> cases{
        {"VShape_hole.mgbs", "VShape_hole (a closed ribbon)", [](P& p) { p.target_length = 8.0; }, 1},
        {"H1_CBP_MLP71.mgbs", "H1_CBP_MLP71", [](P& p) { p.target_length = 4.0; }, 1},
        {"threeloops.mlp", "threeloops (two holes merged to closed ribbons)", [](P& p) { p.target_length = 6.0; }, 2},
        {"threeloops.mlp", "threeloops, unmerged (two holes of four sides)",
         [](P& p) {
             p.target_length = 6.0;
             p.merge_smooth_corners = false;
             p.merge_inner_c1 = true;
         },
         2},
        {"threeloops.mlp", "threeloops stretched, unmerged (holes with longer and shorter sides)",
         [](P& p) {
             p.target_length = 2.0;
             p.merge_smooth_corners = false;
             p.merge_inner_c1 = true;
         },
         2, 3.0, true},
        {"threeloops.mlp", "threeloops, merged C0 (sides of several ribbons)",
         [](P& p) {
             p.target_length = 6.0;
             p.merge_continuity = 0;
         },
         2},
    };
    for (const Case& c : cases) {
        for (const bool implicit : {false, true}) {
            const std::string name = std::string(c.name) + (implicit ? ", implicit" : ", harmonic");
            Built plain, uniform, again;
            build(plain, c.file, [&](P& p) {
                c.set(p);
                p.implicit_parameters = implicit;
            }, c.stretch);
            build(uniform, c.file, [&](P& p) {
                c.set(p);
                p.implicit_parameters = implicit;
                p.uniform_hole_sampling = true;
            }, c.stretch);
            build(again, c.file, [&](P& p) {
                c.set(p);
                p.implicit_parameters = implicit;
                p.uniform_hole_sampling = false;
            }, c.stretch);
            check(plain.ok && uniform.ok && again.ok, name + ": evaluated");
            if (!plain.ok || !uniform.ok || !again.ok) { continue; }
            check(plain.surf.num_loops == c.holes + 1 && uniform.surf.num_loops == c.holes + 1, name + ": the loops");
            check(implicit == plain.surf.implicit_parameters_applied && implicit == uniform.surf.implicit_parameters_applied,
                  name + ": the parameters asked for" +
                      (uniform.surf.implicit_parameters_problem.empty() ? "" : " (" + uniform.surf.implicit_parameters_problem + ")"));

            // Off is the default: the same samples, the same surface.
            check(plain.surf.domain_boundary_params == again.surf.domain_boundary_params, name + ": off, the samples of the default");
            bool same_surface = plain.mesh.n_vertices() == again.mesh.n_vertices();
            for (const auto v : plain.mesh.vertices()) {
                same_surface = same_surface && plain.mesh.point(v) == again.mesh.point(again.mesh.vertex_handle(v.idx()));
            }
            check(same_surface, name + ": off, the surface of the default");

            // The perimeter is sampled as before.
            check(uniform.surf.domain_boundary_params[0] == plain.surf.domain_boundary_params[0] &&
                      uniform.surf.boundary_points[0] == plain.surf.boundary_points[0],
                  name + ": the perimeter is sampled as before");

            for (std::size_t loop = 1; loop < uniform.surf.num_loops; ++loop) {
                const std::string hole = name + ", hole " + std::to_string(loop);
                const SurfGBS& surf = uniform.surf;
                // The same number of samples on every side, at uniform parameters.
                bool equal = true, uniform_in_side = true;
                for (std::size_t side = 0; side < surf.num_sides[loop]; ++side) {
                    const auto& params = surf.domain_boundary_params[loop][side];
                    equal = equal && params.size() == surf.domain_boundary_params[loop][0].size();
                    for (std::size_t i = 0; i < params.size(); ++i) {
                        uniform_in_side = uniform_in_side && std::abs(params[i] - double(i) / double(params.size() - 1)) <= 1e-14;
                    }
                }
                check(equal, hole + ": as many samples on every side");
                check(uniform_in_side, hole + ": the samples of a side at uniform parameters");
                // Sample k of K at the loop parameter k / K.
                const std::vector<double> u = loopParameters(surf, loop);
                double worst = 0.0;
                for (std::size_t k = 0; k < u.size(); ++k) { worst = std::max(worst, std::abs(u[k] - double(k) / double(u.size()))); }
                check(u.size() >= 8 && worst <= 1e-14, hole + ": sample k of K at k / K (off by " + std::to_string(worst) + ")");
                // No fewer samples than without the option.
                check(u.size() >= loopParameters(plain.surf, loop).size(), hole + ": no fewer samples than before");
                std::cout << hole << ": " << surf.num_sides[loop] << " side(s), samples per side";
                for (std::size_t side = 0; side < surf.num_sides[loop]; ++side) {
                    std::cout << " " << plain.surf.domain_boundary_params[loop][side].size();
                }
                std::cout << " -> " << surf.domain_boundary_params[loop][0].size() << " each" << std::endl;
                if (c.unequal) {
                    std::size_t least = std::size_t(-1), most = 0;
                    for (std::size_t side = 0; side < surf.num_sides[loop]; ++side) {
                        least = std::min(least, plain.surf.domain_boundary_params[loop][side].size());
                        most = std::max(most, plain.surf.domain_boundary_params[loop][side].size());
                    }
                    check(least < most, hole + ": (the case) sides with different numbers of samples without the option");
                    check(surf.domain_boundary_params[loop][0].size() == most, hole + ": every side as many samples as the longest");
                }
                // The samples are on the curve of the hole: its ribbons at these parameters.
                double off_curve = 0.0;
                for (std::size_t side = 0; side < surf.num_sides[loop]; ++side) {
                    const auto& params = surf.domain_boundary_params[loop][side];
                    for (std::size_t i = 0; i < params.size(); ++i) {
                        const auto p = surf.ribbons[loop][side].eval(params[i], 0.0);
                        const auto& q = surf.boundary_points[loop][side][i];
                        off_curve = std::max(off_curve, std::hypot(std::hypot(p[0] - q[0], p[1] - q[1]), p[2] - q[2]));
                    }
                }
                check(off_curve <= 1e-12, hole + ": the samples are the points of the ribbons at their parameters");

                if (!implicit) { continue; }
                // The s of the hole is the angle around its circle, in turns
                // from the start of the loop, at every interior vertex ...
                const auto angleFraction = [&](const SurfGBS& g, const Mesh::Point& q) {
                    const auto& circle = g.simple_domain_shape.holes[loop - 1];
                    const double angle = std::atan2(q[1] - circle.center[1], q[0] - circle.center[0]);
                    double turns = std::fmod(circle.turn * (angle - circle.start_angle) + 20 * kPi, 2 * kPi) / (2 * kPi);
                    return turns < 1 ? turns : 0.0;
                };
                // (Distances on the circle of s: 0 and 1 are the same place.)
                const auto apart = [](double a, double b) {
                    const double d = std::abs(a - b);
                    return std::min(d, 1.0 - d);
                };
                double with = 0.0, without = 0.0;
                std::size_t interior = 0;
                for (const auto v : surf.meshDomain.vertices()) {
                    if (surf.meshDomain.is_boundary(v)) { continue; }
                    ++interior;
                    with = std::max(with, apart(surf.s_coords[v.idx()][loop][0], angleFraction(surf, surf.meshDomain.point(v))));
                }
                for (const auto v : plain.surf.meshDomain.vertices()) {
                    if (plain.surf.meshDomain.is_boundary(v)) { continue; }
                    without = std::max(without, apart(plain.surf.s_coords[v.idx()][loop][0],
                                                      angleFraction(plain.surf, plain.surf.meshDomain.point(v))));
                }
                check(interior > 20 && with <= 1e-12, hole + ": s is the angle itself (off by " + std::to_string(with) + ")");
                // ... which it is not without the option, unless the hole is
                // sampled at equal steps of its parameter anyway.
                const std::vector<double> before = loopParameters(plain.surf, loop);
                double uneven = 0.0;
                for (std::size_t k = 0; k < before.size(); ++k) {
                    uneven = std::max(uneven, std::abs(before[k] - double(k) / double(before.size())));
                }
                if (uneven > 1e-6) {
                    check(without > 1e-7, hole + ": without the option s is the angle mapped (differs by " + std::to_string(without) + ")");
                }
                std::cout << hole << ": " << u.size() << " samples (" << before.size() << " without the option, off the uniform "
                          << "parameters by up to " << uneven << "); s differs from the angle by " << with << " with, " << without
                          << " without" << std::endl;
                // On the hole itself s is the loop parameter of the sample, and h is 0.
                double on_hole = 0.0, h_on_hole = 0.0;
                std::size_t k = 0;
                for (std::size_t side = 0; side < surf.num_sides[loop]; ++side) {
                    const auto& vertices = surf.domain_boundary_vertices[loop][side];
                    for (std::size_t i = 0; i + 1 < vertices.size(); ++i, ++k) {
                        on_hole = std::max(on_hole, apart(surf.s_coords[vertices[i].idx()][loop][0], u[k]));
                        h_on_hole = std::max(h_on_hole, std::abs(surf.h_coords[vertices[i].idx()][loop][0]));
                    }
                }
                check(on_hole <= 1e-14 && h_on_hole == 0.0, hole + ": on the hole, s is the parameter of the sample and h is 0");
            }
            // The surface is finite, and the boundary vertices of the holes are on their curves.
            bool finite = true;
            for (const auto v : uniform.mesh.vertices()) {
                const auto q = uniform.mesh.point(v);
                finite = finite && std::isfinite(q[0]) && std::isfinite(q[1]) && std::isfinite(q[2]);
            }
            check(finite, name + ": a finite surface");
            // (Where it has them without the option: the holes of
            // merge_inner_c1 are approximated by a C1 loop.)
            double size = 1.0;
            const auto offTheHoles = [&size](const Built& b) {
                double off = 0.0;
                for (std::size_t loop = 1; loop < b.surf.num_loops; ++loop) {
                    for (std::size_t side = 0; side < b.surf.num_sides[loop]; ++side) {
                        const auto& vertices = b.surf.domain_boundary_vertices[loop][side];
                        for (std::size_t i = 0; i < vertices.size(); ++i) {
                            const auto q = b.mesh.point(b.mesh.vertex_handle(vertices[i].idx()));
                            const auto& p = b.surf.boundary_points[loop][side][i];
                            off = std::max(off, std::hypot(std::hypot(q[0] - p[0], q[1] - p[1]), q[2] - p[2]));
                            size = std::max(size, std::abs(p[0]) + std::abs(p[1]) + std::abs(p[2]));
                        }
                    }
                }
                return off;
            };
            const double off_before = offTheHoles(plain), off = offTheHoles(uniform);
            if (off_before <= 1e-9 * size) {
                check(off <= 1e-9 * size, name + ": the patch has the samples of the holes on its boundary (off by " +
                                              std::to_string(off) + ")");
            } else {
                check(off <= 2.0 * off_before, name + ": the patch is as near the samples of the holes as before (" +
                                                   std::to_string(off) + ", before " + std::to_string(off_before) + ")");
            }
        }
    }

    // A hole that is not convex. Triangle removes what it reaches from a point given in the
    // hole; the mean of the hole's samples is no such point for a C: it lies in the domain.
    {
        using V = Eigen::Vector3d;
        const auto polyline = [](const std::vector<V>& corners, int steps) {
            std::vector<V> points;
            for (std::size_t k = 0; k < corners.size(); ++k) {
                const V a = corners[k], b = corners[(k + 1) % corners.size()];
                for (int i = 0; i < steps; ++i) { points.push_back(a + (b - a) * (double(i) / steps)); }
            }
            points.push_back(corners.front());
            return points;
        };
        const auto area = [](const std::vector<V>& corners) {
            double sum = 0.0;
            for (std::size_t k = 0; k < corners.size(); ++k) {
                const V a = corners[k], b = corners[(k + 1) % corners.size()];
                sum += a.x() * b.y() - b.x() * a.y();
            }
            return std::abs(sum) / 2.0;
        };
        const std::vector<V> outer{V(0, 0, 0), V(12, 0, 0), V(12, 12, 0), V(0, 12, 0)};
        // A C open to the right: its mean is in the opening.
        const std::vector<V> c{V(3, 3, 0), V(9, 3, 0), V(9, 4, 0), V(4, 4, 0), V(4, 8, 0), V(9, 8, 0), V(9, 9, 0), V(3, 9, 0)};
        libcdgbs::TriangleWrapper wrapper;
        const libcdgbs::Mesh mesh = wrapper.triangulate_loop({{polyline(outer, 6)}, {polyline(c, 4)}}, 1.0);
        double meshed = 0.0;
        for (const auto f : mesh.faces()) {
            std::vector<V> p;
            for (const auto v : f.vertices()) { p.push_back(V(mesh.point(v)[0], mesh.point(v)[1], 0)); }
            meshed += std::abs((p[1] - p[0]).cross(p[2] - p[0]).z()) / 2.0;
        }
        check(std::abs(meshed - (area(outer) - area(c))) < 1e-9,
              "a hole that is not convex is the part left out of the mesh (meshed " + std::to_string(meshed) + " of " +
                  std::to_string(area(outer) - area(c)) + ")");
    }

    if (failures == 0) {
        std::cout << "hole_sampling_test: all checks passed" << std::endl;
        return 0;
    }
    std::cout << "hole_sampling_test: " << failures << " check(s) failed" << std::endl;
    return 1;
}
