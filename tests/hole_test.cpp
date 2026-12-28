// The holes of the simplified domain as ellipses, and what belongs to them in
// the implicit parameters:
//
//  - SimpleDomain::fitEllipse (Fitzgibbon's direct least-squares fit) and
//    Options::min_ellipse, which decides between the circle and the ellipse;
//  - the samples, the parameter and the inside of an elliptic hole, and
//    ellipses given by hand (SimpleDomainGiven);
//  - the four distances of SimpleDomain::HoleDistance;
//  - HoleWeight::Partner ("M6") and FarSides::Depth ("M8"), against the
//    formulas of the note "Ellipszis lyukak" (v1.4) written out here;
//  - the examples with holes under the defaults.
//
// Run from the tests directory (the examples are read as ../examples/...).

#include "libcdgbs/SimpleDomain.hpp"
#include "libcdgbs/SurfGBS.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <iostream>
#include <limits>
#include <sstream>
#include <string>
#include <vector>

namespace {

using libcdgbs::SimpleDomain;
using libcdgbs::SimpleDomainGiven;
using libcdgbs::simplifyDomain;
using libcdgbs::SurfGBS;
using Vec3 = SimpleDomain::Vec3;
using Edge = SimpleDomain::Edge;
using Loop = SimpleDomain::Loop;
using Hole = SimpleDomain::Circle;

const double kPi = 3.14159265358979323846;
const double kInfinity = std::numeric_limits<double>::infinity();

int failures = 0;

void check(bool ok, const std::string& what) {
    if (!ok) {
        ++failures;
        std::cerr << "FAILED: " << what << std::endl;
    }
}

void checkNear(double value, double expected, double tol, const std::string& what) {
    if (!(std::abs(value - expected) <= tol)) {
        ++failures;
        std::cerr << "FAILED: " << what << ": " << value << ", expected " << expected << std::endl;
    }
}

std::string num(double x) {
    std::ostringstream out;
    out << x;
    return out.str();
}

// ---- Shapes ----------------------------------------------------------------

struct Ellipse {
    double cx = 0, cy = 0, a = 1, b = 1, angle = 0;
    Vec3 at(double t) const {
        const double u = a * std::cos(t), v = b * std::sin(t);
        return Vec3(cx + std::cos(angle) * u - std::sin(angle) * v, cy + std::sin(angle) * u + std::cos(angle) * v, 0);
    }
    // The coordinates of a point in the frame of the axes.
    void local(const Vec3& p, double& u, double& v) const {
        const double x = p[0] - cx, y = p[1] - cy;
        u = std::cos(angle) * x + std::sin(angle) * y;
        v = -std::sin(angle) * x + std::cos(angle) * y;
    }
    double f(const Vec3& p) const {
        double u, v;
        local(p, u, v);
        return u * u / (a * a) + v * v / (b * b) - 1;
    }
};

// A closed polygon as a loop of straight sides with `per_side` + 1 samples each.
Loop polygonLoop(const std::vector<Vec3>& corners, std::size_t per_side) {
    Loop loop;
    for (std::size_t k = 0; k < corners.size(); ++k) {
        const Vec3 &p = corners[k], &q = corners[(k + 1) % corners.size()];
        Edge edge;
        for (std::size_t i = 0; i <= per_side; ++i) { edge.push_back(p + (q - p) * (double(i) / double(per_side))); }
        loop.push_back(edge);
    }
    return loop;
}

// An ellipse as a loop of `sides` sides with `per_side` + 1 samples each, at
// uniform eccentric anomalies from `start` on, running counter-clockwise
// (turn = 1) or clockwise (-1).
Loop ellipseLoop(const Ellipse& e, std::size_t sides, std::size_t per_side, double start, double turn) {
    const std::size_t total = sides * per_side;
    Loop loop;
    for (std::size_t side = 0; side < sides; ++side) {
        Edge edge;
        for (std::size_t i = 0; i <= per_side; ++i) {
            const std::size_t k = (side * per_side + i) % total;
            edge.push_back(e.at(start + turn * 2 * kPi * double(k) / double(total)));
        }
        loop.push_back(edge);
    }
    return loop;
}

std::vector<Vec3> square(double size) {
    return {Vec3(0, 0, 0), Vec3(size, 0, 0), Vec3(size, size, 0), Vec3(0, size, 0)};
}

double signedArea(const Loop& loop) {
    std::vector<Vec3> p;
    for (const Edge& edge : loop) {
        for (std::size_t i = 0; i + 1 < edge.size(); ++i) { p.push_back(edge[i]); }
    }
    double area = 0;
    for (std::size_t i = 0; i < p.size(); ++i) {
        const Vec3 &a = p[i], &b = p[(i + 1) % p.size()];
        area += 0.5 * (a[0] * b[1] - a[1] * b[0]);
    }
    return area;
}

// The mean distance of the points of an ellipse from its centre, uniformly in the eccentric anomaly.
double meanRadius(double a, double b) {
    const int n = 200000;
    double sum = 0;
    for (int k = 0; k < n; ++k) {
        const double t = 2 * kPi * (k + 0.5) / n;
        sum += std::hypot(a * std::cos(t), b * std::sin(t));
    }
    return sum / n;
}

// The distance of a point from an ellipse, by search along it.
double bruteDistance(const Ellipse& e, const Vec3& p) {
    const int n = 4000;
    int best = 0;
    double best_distance = kInfinity;
    for (int k = 0; k < n; ++k) {
        const double distance = (e.at(2 * kPi * k / n) - p).norm();
        if (distance < best_distance) {
            best_distance = distance;
            best = k;
        }
    }
    double lo = 2 * kPi * (best - 1) / n, hi = 2 * kPi * (best + 1) / n;
    const double ratio = 0.5 * (std::sqrt(5.0) - 1);
    for (int iteration = 0; iteration < 200; ++iteration) {
        const double x1 = hi - ratio * (hi - lo), x2 = lo + ratio * (hi - lo);
        if ((e.at(x1) - p).norm() < (e.at(x2) - p).norm()) {
            hi = x2;
        } else {
            lo = x1;
        }
    }
    return (e.at(0.5 * (lo + hi)) - p).norm();
}

// The simple radial distance as the note "A simple radial tavolsag" has it in its pseudocode.
double noteRadial(const Ellipse& e, const Vec3& p) {
    double u, v;
    e.local(p, u, v);
    const double a = e.a, b = e.b, c2 = a * a - b * b;
    const double s = u * u + v * v + c2;
    const double A = std::sqrt((s + std::sqrt(s * s - 4 * c2 * u * u)) / 2), B = std::sqrt(A * A - c2);
    const double ct = u / A, st = v / B;
    const double d0 = std::sqrt(((A - a) * ct) * ((A - a) * ct) + ((B - b) * st) * ((B - b) * st));
    const double N = std::sqrt((b * ct) * (b * ct) + (a * st) * (a * st));
    const double cph = ((A - a) * b * ct * ct + (B - b) * a * st * st) / (d0 * N);
    const double rho = N * N * N / (a * b);
    const double w = std::sqrt(rho * rho + d0 * d0 + 2 * rho * d0 * cph);
    return (d0 * d0 + 2 * rho * d0 * cph) / (w + rho);
}

Ellipse ellipseOf(const Hole& hole) {
    Ellipse e;
    e.cx = hole.center[0];
    e.cy = hole.center[1];
    e.a = hole.semiMajor();
    e.b = hole.semiMinor();
    e.angle = hole.axisAngle();
    return e;
}

// ---- The fit ---------------------------------------------------------------

// The sum of f^2 over the points for the conic of an ellipse, normalized to
// 4 A C - B^2 = 1 in the coordinates of the fit (the points in [-1, 1]^2: the
// condition is not invariant under scaling).
double algebraicCost(const Ellipse& e, const std::vector<Vec3>& points) {
    Eigen::Vector2d low = points[0].head<2>(), high = low;
    for (const Vec3& p : points) {
        low = low.cwiseMin(p.head<2>());
        high = high.cwiseMax(p.head<2>());
    }
    const Eigen::Vector2d middle = 0.5 * (low + high);
    const double sigma = 0.5 * (high - low).maxCoeff();
    // In those coordinates the ellipse has the semi-axes a / sigma, b / sigma, and
    // f = u^2 / a^2 + v^2 / b^2 - 1 has 4 A C - B^2 = 4 / (a b)^2.
    const double a = e.a / sigma, b = e.b / sigma;
    const double scale = a * b / 2;
    double cost = 0;
    for (const Vec3& p : points) {
        const double x = (p[0] - e.cx) / sigma, y = (p[1] - e.cy) / sigma;
        const double u = std::cos(e.angle) * x + std::sin(e.angle) * y, v = -std::sin(e.angle) * x + std::cos(e.angle) * y;
        const double f = scale * (u * u / (a * a) + v * v / (b * b) - 1);
        cost += f * f;
    }
    (void)middle;
    return cost;
}

// The closed, uniform, quadratic B-spline of four control points (the hole of the note), sampled.
std::vector<Vec3> splineHole(const std::array<Vec3, 4>& P, int per_segment) {
    std::vector<Vec3> points;
    for (int j = 0; j < 4; ++j) {
        for (int i = 0; i < per_segment; ++i) {
            const double t = double(i) / per_segment;
            points.push_back(P[j] * ((1 - t) * (1 - t) / 2) + P[(j + 1) % 4] * ((-2 * t * t + 2 * t + 1) / 2) + P[(j + 2) % 4] * (t * t / 2));
        }
    }
    return points;
}

void testFit() {
    check(SimpleDomain::Options().min_ellipse == 0.05 && SurfGBS::InputParams().simple_domain_min_ellipse == 0.05 &&
              SurfGBS().simple_domain_min_ellipse == 0.05,
          "the threshold of the ellipses is 0.05 by default");

    // Points of an ellipse: the ellipse itself.
    const Ellipse cases[] = {{0, 0, 3, 2, 0}, {5, -2, 4, 1, 0.7}, {-3, 8, 2.5, 2.4, -1.2}, {100, 50, 30, 4, 1.5}, {1e-3, 2e-3, 5e-4, 2e-4, 0.3},
                             {2, 1, 6, 0.75, -0.4}};
    for (const Ellipse& e : cases) {
        for (int count : {5, 8, 40, 200}) {
            const std::string name = "ellipse " + num(e.a) + " x " + num(e.b) + " of " + std::to_string(count) + " points";
            std::vector<Vec3> points;
            // (Unevenly spread, and not from an end of an axis.)
            for (int k = 0; k < count; ++k) { points.push_back(e.at(0.3 + 2 * kPi * (k + 0.3 * std::sin(1.7 * k)) / count)); }
            Hole fitted;
            fitted.start_angle = 0.123;
            fitted.turn = -1;
            fitted.samples = 77;
            check(SimpleDomain::fitEllipse(points, fitted), name + ": fitted");
            const double tol = 1e-8 * e.a;
            check(fitted.ellipse, name + ": an ellipse");
            checkNear(fitted.center[0], e.cx, tol, name + ": centre x");
            checkNear(fitted.center[1], e.cy, tol, name + ": centre y");
            checkNear(fitted.major, e.a, tol, name + ": major semi-axis");
            checkNear(fitted.minor, e.b, tol, name + ": minor semi-axis");
            // (The direction of the major axis, a line: the angle up to half turns.)
            checkNear(std::abs(std::remainder(fitted.axis_angle - e.angle, kPi)), 0.0, 1e-7 * e.a / (e.a - e.b), name + ": the direction of the major axis");
            check(fitted.axis_angle > -kPi / 2 - 1e-12 && fitted.axis_angle <= kPi / 2 + 1e-12, name + ": the angle in (-pi/2, pi/2]");
            checkNear(fitted.radius, meanRadius(e.a, e.b), 1e-8 * e.a, name + ": the mean radius");
            check(fitted.start_angle == 0.123 && fitted.turn == -1 && fitted.samples == 77, name + ": the rest is left");
        }
    }
    // A circle.
    {
        std::vector<Vec3> points;
        for (int k = 0; k < 30; ++k) { points.push_back(Vec3(2 + 3 * std::cos(0.21 * k * k), -1 + 3 * std::sin(0.21 * k * k), 0)); }
        Hole fitted;
        check(SimpleDomain::fitEllipse(points, fitted), "circle: fitted");
        checkNear(fitted.major, 3.0, 1e-9, "circle: major");
        checkNear(fitted.minor, 3.0, 1e-9, "circle: minor");
        checkNear(fitted.radius, 3.0, 1e-9, "circle: radius");
        checkNear(fitted.center[0], 2.0, 1e-9, "circle: centre x");
        checkNear(fitted.center[1], -1.0, 1e-9, "circle: centre y");
    }
    // Points that are on no ellipse: the fit is the least-squares one of all
    // ellipses under 4 A C - B^2 = 1 -- no ellipse nearby does better --, and it
    // goes with the points under a motion and a scaling.
    {
        const std::array<Vec3, 4> controls[] = {
            {Vec3(60, 20, 0), Vec3(-40, 50, 0), Vec3(-70, -30, 0), Vec3(30, -60, 0)},
            {Vec3(120, 0, 0), Vec3(0, 40, 0), Vec3(-120, 0, 0), Vec3(0, -40, 0)},
            {Vec3(90, 10, 0), Vec3(-20, 70, 0), Vec3(-90, 20, 0), Vec3(40, -55, 0)}};
        int index = 0;
        for (const auto& P : controls) {
            const std::string name = "spline hole " + std::to_string(index++);
            const std::vector<Vec3> points = splineHole(P, 32);
            Hole fitted;
            check(SimpleDomain::fitEllipse(points, fitted), name + ": fitted");
            const Ellipse e = ellipseOf(fitted);
            const double cost = algebraicCost(e, points);
            double worst = 0, mean = 0;
            for (const Vec3& p : points) {
                const double distance = bruteDistance(e, p);
                worst = std::max(worst, distance);
                mean += distance / double(points.size());
            }
            std::cout << name << ": semi-axes " << e.a << " x " << e.b << ", the points are " << mean << " from it on average, " << worst
                      << " at most" << std::endl;
            check(worst < 0.08 * e.a, name + ": the ellipse follows the points");
            bool least = true;
            for (int parameter = 0; parameter < 5; ++parameter) {
                for (double step : {-1e-2, -1e-4, 1e-4, 1e-2}) {
                    Ellipse other = e;
                    if (parameter == 0) { other.cx += step * e.a; }
                    if (parameter == 1) { other.cy += step * e.a; }
                    if (parameter == 2) { other.a *= 1 + step; }
                    if (parameter == 3) { other.b *= 1 + step; }
                    if (parameter == 4) { other.angle += step; }
                    least = least && algebraicCost(other, points) >= cost * (1 - 1e-9);
                }
            }
            check(least, name + ": no ellipse next to it has a smaller sum of squares");
            // Moved, turned and scaled.
            const double turn = 0.83, scale = 0.037;
            std::vector<Vec3> moved;
            for (const Vec3& p : points) {
                moved.push_back(Vec3(scale * (std::cos(turn) * p[0] - std::sin(turn) * p[1]) + 5, scale * (std::sin(turn) * p[0] + std::cos(turn) * p[1]) - 3, 0));
            }
            Hole again;
            check(SimpleDomain::fitEllipse(moved, again), name + ", moved: fitted");
            // (The box that the points are scaled to turns with them, and the
            // condition with it: the same ellipse only nearly.)
            checkNear(again.major, scale * fitted.major, 0.02 * scale * fitted.major, name + ", moved: major");
            checkNear(again.minor, scale * fitted.minor, 0.02 * scale * fitted.minor, name + ", moved: minor");
            // Moved and scaled only: the same ellipse.
            std::vector<Vec3> shifted;
            for (const Vec3& p : points) { shifted.push_back(Vec3(scale * p[0] + 5, scale * p[1] - 3, 0)); }
            Hole same;
            check(SimpleDomain::fitEllipse(shifted, same), name + ", shifted: fitted");
            checkNear(same.major, scale * fitted.major, 1e-9 * scale * fitted.major, name + ", shifted: major");
            checkNear(same.minor, scale * fitted.minor, 1e-9 * scale * fitted.minor, name + ", shifted: minor");
            checkNear(same.center[0], scale * fitted.center[0] + 5, 1e-9, name + ", shifted: centre x");
            checkNear(same.center[1], scale * fitted.center[1] - 3, 1e-9, name + ", shifted: centre y");
            checkNear(std::abs(std::remainder(same.axis_angle - fitted.axis_angle, kPi)), 0.0, 1e-9, name + ", shifted: axis");
        }
    }
    // Refused, with nothing changed.
    {
        Hole untouched;
        untouched.radius = 7;
        const auto refused = [&](const std::vector<Vec3>& points, const std::string& what) {
            Hole hole = untouched;
            check(!SimpleDomain::fitEllipse(points, hole) && !hole.ellipse && hole.radius == 7 && hole.major == 0 && hole.center == untouched.center,
                  what + " are refused, and nothing is changed");
        };
        const Ellipse e{0, 0, 3, 2, 0};
        refused({}, "no points");
        refused({e.at(0), e.at(1), e.at(2), e.at(3)}, "four points");
        std::vector<Vec3> line;
        for (int k = 0; k < 10; ++k) { line.push_back(Vec3(k, 2.0 * k + 1, 0)); }
        refused(line, "points on a line");
        refused(std::vector<Vec3>(10, Vec3(1, 2, 0)), "points in one place");
        std::vector<Vec3> bad;
        for (int k = 0; k < 10; ++k) { bad.push_back(e.at(k)); }
        bad[3][0] = std::numeric_limits<double>::quiet_NaN();
        refused(bad, "points that are not numbers");
        bad[3][0] = kInfinity;
        refused(bad, "points that are not finite");
    }
}

// ---- Circle or ellipse; samples, parameter, inside --------------------------

void testHoles() {
    const std::size_t per_side = 12;
    for (const double turn : {1.0, -1.0}) {
        for (const std::size_t sides : {std::size_t(1), std::size_t(4), std::size_t(5)}) {
            for (const Ellipse& e : {Ellipse{10, 9, 4, 1.5, 0.6}, Ellipse{9, 11, 3, 2.7, -1.0}, Ellipse{10, 10, 2.5, 2.5, 0.0}}) {
                const std::string name = std::string(turn > 0 ? "counter-clockwise" : "clockwise") + " hole of " + std::to_string(sides) + " side(s), " +
                                         num(e.a) + " x " + num(e.b);
                const std::vector<Loop> loops = {polygonLoop(square(20), 8), ellipseLoop(e, sides, per_side, 0.4, turn)};
                const std::size_t total = sides * per_side;
                // As a circle (no ellipses), and as an ellipse (every hole).
                SimpleDomain::Options never, always, standard;
                never.min_ellipse = kInfinity;
                always.min_ellipse = 0;
                SimpleDomain round, oval, usual;
                std::vector<Loop> as_circle = loops, as_ellipse = loops, as_usual = loops;
                std::string why;
                check(simplifyDomain(as_circle, round, never, &why), name + ": simplified with a circle (" + why + ")");
                check(simplifyDomain(as_ellipse, oval, always, &why), name + ": simplified with an ellipse (" + why + ")");
                check(simplifyDomain(as_usual, usual, standard, &why), name + ": simplified (" + why + ")");
                if (round.holes.size() != 1 || oval.holes.size() != 1 || usual.holes.size() != 1) {
                    check(false, name + ": one hole");
                    continue;
                }
                const Hole &circle = round.holes[0], &ellipse = oval.holes[0];
                check(!circle.ellipse && circle.radius > 0 && circle.semiMajor() == circle.radius && circle.semiMinor() == circle.radius &&
                          circle.axisAngle() == 0,
                      name + ": the circle");
                // The decision: by the major axis of the best ellipse against the diameter of the circle.
                const double measure = std::abs(1 - e.a / circle.radius);
                const bool exact_circle = e.a == e.b;
                if (!exact_circle) {
                    check(ellipse.ellipse, name + ": an ellipse with the threshold 0");
                    checkNear(ellipse.major, e.a, 1e-8, name + ": its major semi-axis");
                    checkNear(ellipse.minor, e.b, 1e-8, name + ": its minor semi-axis");
                    checkNear(ellipse.center[0], e.cx, 1e-8, name + ": its centre");
                    checkNear(ellipse.center[1], e.cy, 1e-8, name + ": its centre");
                    checkNear(ellipse.radius, meanRadius(e.a, e.b), 1e-8, name + ": its mean radius");
                    for (const double factor : {0.98, 1.02}) {
                        SimpleDomain::Options at;
                        at.min_ellipse = measure * factor;
                        SimpleDomain shape;
                        std::vector<Loop> copy = loops;
                        check(simplifyDomain(copy, shape, at) && shape.holes.size() == 1 && shape.holes[0].ellipse == (factor < 1),
                              name + ": " + (factor < 1 ? "an ellipse just above the threshold" : "a circle just below the threshold") + " (" + num(measure) + ")");
                    }
                    check(usual.holes[0].ellipse == (measure > 0.05), name + ": by default an ellipse if it differs by more than 0.05 (" + num(measure) + ")");
                }
                // A hole that stays a circle is the circle it always was, to the last bit.
                if (!usual.holes[0].ellipse) {
                    const Hole& h = usual.holes[0];
                    check(h.center == circle.center && h.radius == circle.radius && h.start_angle == circle.start_angle && h.turn == circle.turn &&
                              h.samples == circle.samples && as_usual == as_circle,
                          name + ": below the threshold, the circle and its samples as before");
                }
                if (!ellipse.ellipse) { continue; }
                // The samples of the ellipse: on it, uniformly in the eccentric
                // anomaly from the first one, the way the loop ran, closed.
                check(ellipse.samples == total && ellipse.turn == turn, name + ": samples and direction");
                const Ellipse fitted = ellipseOf(ellipse);
                double off = 0, step = 0, at_sample = 0;
                std::size_t index = 0;
                for (std::size_t side = 0; side < sides; ++side) {
                    const Edge& edge = as_ellipse[1][side];
                    check(edge.size() == per_side + 1, name + ": the sides keep their samples");
                    for (std::size_t i = 0; i < edge.size(); ++i, ++index) {
                        off = std::max(off, std::abs(fitted.f(edge[i])));
                        step = std::max(step, (edge[i] - ellipse.eval(double(index % total) / double(total))).norm());
                        if (index < total) {
                            // (0 and 1 are one place.)
                            const double parameter = ellipse.parameter(edge[i]), wanted = double(index) / double(total);
                            at_sample = std::max(at_sample, std::abs(std::remainder(parameter - wanted, 1.0)));
                        }
                    }
                    --index;
                    check(edge.back() == as_ellipse[1][(side + 1) % sides].front(), name + ": a side ends where the next begins");
                }
                checkNear(off, 0.0, 1e-12, name + ": the samples are on the ellipse");
                checkNear(step, 0.0, 1e-12, name + ": sample i is eval(i / samples)");
                checkNear(at_sample, 0.0, 1e-12, name + ": the parameter of sample i is i / samples");
                check((signedArea(as_ellipse[1]) > 0) == (turn > 0), name + ": the samples run the way the loop did");
                // (The loop was sampled uniformly in the anomaly from 0.4: it is where it was.)
                double moved = 0;
                for (std::size_t side = 0; side < sides; ++side) {
                    for (std::size_t i = 0; i < as_ellipse[1][side].size(); ++i) { moved = std::max(moved, (as_ellipse[1][side][i] - loops[1][side][i]).norm()); }
                }
                checkNear(moved, 0.0, 1e-7, name + ": samples that were on the ellipse stay");

                // The parameter off the ellipse: constant along the hyperbolas
                // with its foci, which are the lines (A cos t, B sin t) with
                // A^2 - B^2 = a^2 - b^2.
                double worst = 0;
                const double c2 = e.a * e.a - e.b * e.b;
                for (int k = 0; k < 40; ++k) {
                    const double t = 0.05 + 2 * kPi * k / 40;
                    const double on_ellipse = ellipse.parameter(fitted.at(t));
                    for (const double B : {0.3 * e.b, 0.9 * e.b, 1.5 * e.b, 4 * e.b}) {
                        Ellipse confocal = fitted;
                        confocal.b = B;
                        confocal.a = std::sqrt(B * B + c2);
                        worst = std::max(worst, std::abs(std::remainder(ellipse.parameter(confocal.at(t)) - on_ellipse, 1.0)));
                    }
                }
                checkNear(worst, 0.0, 1e-11, name + ": the parameter is that of the confocal hyperbola through the point");
                // In [0, 1), rising the way the loop runs.
                bool in_range = true, rising = true;
                for (int k = 0; k < 200; ++k) {
                    const double a = ellipse.parameter(ellipse.eval(k / 200.0)), b = ellipse.parameter(ellipse.eval((k + 0.5) / 200.0));
                    in_range = in_range && a >= 0 && a < 1;
                    rising = rising && std::remainder(b - a, 1.0) > 0;
                }
                check(in_range && rising, name + ": the parameter is in [0, 1) and rises along the loop");
                check(ellipse.parameter(ellipse.center) == 0.0, name + ": no parameter at the centre: 0");

                // Inside and outside.
                bool covers = true;
                for (int k = 0; k < 60; ++k) {
                    const double t = 2 * kPi * k / 60;
                    Ellipse inner = fitted, outer = fitted;
                    inner.a *= 0.999;
                    inner.b *= 0.999;
                    outer.a *= 1.001;
                    outer.b *= 1.001;
                    covers = covers && ellipse.covers(inner.at(t)) && !ellipse.covers(outer.at(t)) && !oval.contains(inner.at(t)) && oval.contains(outer.at(t));
                }
                check(covers && ellipse.covers(ellipse.center), name + ": what the hole covers is not in the domain");
            }
        }
    }
    // Refused.
    {
        std::vector<Loop> loops = {polygonLoop(square(20), 8), ellipseLoop({10, 10, 4, 2, 0}, 1, 24, 0, 1)};
        const std::vector<Loop> before = loops;
        SimpleDomain shape;
        std::string why;
        SimpleDomain::Options negative;
        negative.min_ellipse = -0.1;
        check(!simplifyDomain(loops, shape, negative, &why) && !why.empty() && loops == before, "a negative threshold is refused (" + why + ")");
        negative.min_ellipse = std::numeric_limits<double>::quiet_NaN();
        check(!simplifyDomain(loops, shape, negative, &why) && loops == before, "a threshold that is not a number is refused");
        // An ellipse through the perimeter: the circle of the hole instead, which fits
        // (as it did before there were ellipses; testReviewed() has more of this).
        std::vector<Loop> wide = {polygonLoop(square(20), 8), ellipseLoop({10, 10, 12, 2, 0}, 1, 24, 0, 1)};
        check(simplifyDomain(wide, shape, SimpleDomain::Options(), &why) && shape.holes.size() == 1 && !shape.holes[0].ellipse,
              "an ellipse through the perimeter: the circle instead");
    }
}

// ---- Ellipses given --------------------------------------------------------

void testGiven() {
    const Ellipse e{10, 9, 4, 1.5, 0.6};
    for (const double turn : {1.0, -1.0}) {
        const std::string way = turn > 0 ? "counter-clockwise" : "clockwise";
        const std::vector<Loop> loops = {polygonLoop(square(20), 8), ellipseLoop(e, 2, 10, 1.1, turn)};
        for (const bool fitted_ellipse : {false, true}) {
            SimpleDomain::Options options;
            options.min_ellipse = fitted_ellipse ? 0.0 : kInfinity;
            SimpleDomain fitted;
            std::vector<Loop> fitted_loops = loops;
            check(simplifyDomain(fitted_loops, fitted, options) && fitted.holes.size() == 1 && fitted.holes[0].ellipse == fitted_ellipse, way + ": fitted");
            if (fitted.holes.size() != 1) { continue; }
            SimpleDomainGiven given;
            for (const auto& side : fitted.sides) { given.sides.push_back({side.parabola, side.points}); }
            const Vec3 first = fitted.holes[0].eval(0) - fitted.holes[0].center;
            const double direction = std::atan2(first[1], first[0]);
            struct Case {
                const char* name;
                double radius, other, angle;   // as given
                bool ellipse;
                double major, minor, axis;     // as expected
            };
            const Case cases[] = {
                {"an ellipse", 5.0, 2.0, 0.3, true, 5.0, 2.0, 0.3},
                {"an ellipse given by its minor axis", 2.0, 5.0, 0.3, true, 5.0, 2.0, 0.3 + kPi / 2},
                {"an ellipse given with a wide angle", 5.0, 2.0, 0.3 + 3 * kPi, true, 5.0, 2.0, 0.3},
                {"a circle (no other radius)", 3.0, 0.0, 0.7, false, 3.0, 3.0, 0.0},
                {"a circle (two equal radii)", 3.0, 3.0, 0.7, false, 3.0, 3.0, 0.0},
            };
            for (const Case& c : cases) {
                const std::string name = way + ", " + (fitted_ellipse ? "an ellipse fitted" : "a circle fitted") + ", " + c.name + " given";
                given.holes.assign(1, {});
                given.holes[0].center = Vec3(9, 10, 0);
                given.holes[0].radius = c.radius;
                given.holes[0].other_radius = c.other;
                given.holes[0].axis_angle = c.angle;
                std::vector<Loop> placed = loops;
                SimpleDomain shape;
                std::string why;
                check(simplifyDomain(placed, given, shape, options, &why), name + ": simplified (" + why + ")");
                if (shape.holes.size() != 1) { continue; }
                const Hole& hole = shape.holes[0];
                check(hole.ellipse == c.ellipse && hole.center == Vec3(9, 10, 0) && hole.turn == turn && hole.samples == 20, name + ": the hole");
                checkNear(hole.semiMajor(), c.major, 1e-14, name + ": major");
                checkNear(hole.semiMinor(), c.minor, 1e-14, name + ": minor");
                if (c.ellipse) {
                    checkNear(std::abs(std::remainder(hole.axis_angle - c.axis, kPi)), 0.0, 1e-12, name + ": axis");
                    check(hole.axis_angle > -kPi / 2 && hole.axis_angle <= kPi / 2, name + ": the angle in (-pi/2, pi/2]");
                    checkNear(hole.radius, meanRadius(c.major, c.minor), 1e-8, name + ": the mean radius");
                } else {
                    check(hole.radius == c.major, name + ": the radius");
                }
                // The first sample: in the direction it was in from the centre of the fitted hole.
                const Vec3 start = hole.eval(0) - hole.center;
                checkNear(std::abs(std::remainder(std::atan2(start[1], start[0]) - direction, 2 * kPi)), 0.0, 1e-12, name + ": the direction of the first sample");
                check(placed[1][0][0] == hole.eval(0) || (placed[1][0][0] - hole.eval(0)).norm() < 1e-13, name + ": the first sample");
                const Ellipse on = ellipseOf(hole);
                double off = 0;
                for (const Edge& edge : placed[1]) {
                    for (const Vec3& p : edge) { off = std::max(off, std::abs(on.f(p))); }
                }
                checkNear(off, 0.0, 1e-12, name + ": the samples are on it");
                check((signedArea(placed[1]) > 0) == (turn > 0), name + ": the way of the loop");
            }
            // The fitted ellipse given again: the fitted samples, to the last bit; and with
            // its centre moved, the same samples moved with it.
            if (fitted_ellipse) {
                const Hole& hole = fitted.holes[0];
                given.holes.assign(1, {});
                given.holes[0].center = hole.center;
                given.holes[0].radius = hole.major;
                given.holes[0].other_radius = hole.minor;
                given.holes[0].axis_angle = hole.axis_angle;
                std::vector<Loop> placed = loops;
                SimpleDomain shape;
                check(simplifyDomain(placed, given, shape, options) && placed == fitted_loops && shape.holes[0].start_angle == hole.start_angle &&
                          shape.holes[0].radius == hole.radius,
                      way + ": the fitted ellipse given again gives the fitted samples");
                given.holes[0].center = hole.center + Vec3(0.5, -0.25, 0);
                std::vector<Loop> shifted = loops;
                check(simplifyDomain(shifted, given, shape, options) && shape.holes[0].start_angle == hole.start_angle,
                      way + ": the fitted ellipse moved keeps the place its samples start at");
                double worst = 0;
                for (std::size_t side = 0; side < shifted[1].size(); ++side) {
                    for (std::size_t i = 0; i < shifted[1][side].size(); ++i) {
                        worst = std::max(worst, (shifted[1][side][i] - fitted_loops[1][side][i] - Vec3(0.5, -0.25, 0)).norm());
                    }
                }
                checkNear(worst, 0.0, 1e-12, way + ": the fitted ellipse moved has its samples moved with it");
            }
            // A circle given for a fitted circle: as it always was.
            if (!fitted_ellipse) {
                given.holes.assign(1, {});
                given.holes[0].center = fitted.holes[0].center;
                given.holes[0].radius = fitted.holes[0].radius;
                std::vector<Loop> placed = loops;
                SimpleDomain shape;
                check(simplifyDomain(placed, given, shape, options) && placed == fitted_loops && shape.holes[0].start_angle == fitted.holes[0].start_angle,
                      way + ": the fitted circle given again gives the fitted samples");
            }
            // Refused.
            const auto refused = [&](double radius, double other, double angle, const std::string& what) {
                given.holes.assign(1, {});
                given.holes[0].center = Vec3(9, 10, 0);
                given.holes[0].radius = radius;
                given.holes[0].other_radius = other;
                given.holes[0].axis_angle = angle;
                std::vector<Loop> placed = loops;
                SimpleDomain shape;
                std::string why;
                check(!simplifyDomain(placed, given, shape, options, &why) && !why.empty() && placed == loops && shape.holes.empty(),
                      way + ": " + what + " is refused (" + why + ")");
            };
            refused(3.0, -1.0, 0.0, "a negative other radius");
            refused(3.0, std::numeric_limits<double>::quiet_NaN(), 0.0, "an other radius that is not a number");
            refused(3.0, 2.0, kInfinity, "an angle that is not finite");
            refused(0.0, 2.0, 0.0, "no radius");
            refused(15.0, 2.0, 0.0, "an ellipse through the perimeter");
        }
    }
}

// ---- The distances ---------------------------------------------------------

// A square with one hole, fitted as an ellipse; the distance of a point from the hole.
struct Holed {
    SimpleDomain shape;
    Ellipse ellipse;
    bool ok = false;
    double distance(const Vec3& p, SimpleDomain::HoleDistance kind, bool* defined = nullptr) const {
        SimpleDomain::ParameterOptions options;
        options.hole_distance = kind;
        std::vector<std::vector<double> > s, h;
        SimpleDomain::ParameterDetails details;
        const bool fine = shape.computeParameters(p, {}, {1}, options, s, h, nullptr, &details);
        if (defined) { *defined = fine; }
        return details.distance.size() == 5 ? details.distance[4] : std::numeric_limits<double>::quiet_NaN();
    }
};

Holed holed(const Ellipse& e, double size, double min_ellipse = 0.0) {
    Holed result;
    std::vector<Loop> loops = {polygonLoop(square(size), 8), ellipseLoop(e, 1, 64, 0.2, -1)};
    SimpleDomain::Options options;
    options.min_ellipse = min_ellipse;
    result.ok = simplifyDomain(loops, result.shape, options) && result.shape.holes.size() == 1;
    if (result.ok) { result.ellipse = ellipseOf(result.shape.holes[0]); }
    return result;
}

void testDistances() {
    using Kind = SimpleDomain::HoleDistance;
    check(SimpleDomain::ParameterOptions().hole_distance == Kind::Radial && SurfGBS::InputParams().implicit_hole_distance == Kind::Radial &&
              SurfGBS().implicit_hole_distance == Kind::Radial,
          "the distance from a hole is the radial one by default");

    for (const double ratio : {1.2, 2.0, 5.0, 8.0}) {
        const double b = 3.0, a = ratio * b, size = 8 * a;
        const Ellipse e{size / 2 + 1, size / 2 - 2, a, b, 0.5};
        const std::string name = "a : b = " + num(ratio);
        const Holed domain = holed(e, size);
        check(domain.ok && domain.shape.holes[0].ellipse, name + ": fitted as an ellipse");
        if (!domain.ok) { continue; }
        const Ellipse& fitted = domain.ellipse;
        checkNear(fitted.a, a, 1e-8, name + ": major");
        checkNear(fitted.b, b, 1e-8, name + ": minor");

        double euclid_error = 0, radial_error = 0, algebraic_error = 0, gradient_error = 0, radial_mean = 0, radial_worst = 0, signs = 0;
        std::size_t count = 0;
        // Points all around: on confocal ellipses, from inside the hole to far outside.
        for (const double B : {0.5 * b, 0.9 * b, 1.0001 * b, 1.05 * b, 1.3 * b, 2 * b, 4 * b, 8 * b}) {
            Ellipse confocal = fitted;
            confocal.b = B;
            confocal.a = std::sqrt(B * B + a * a - b * b);
            for (int k = 0; k < 72; ++k) {
                const Vec3 p = confocal.at(0.013 + 2 * kPi * k / 72);
                const bool inside = B < b;
                const double exact = bruteDistance(fitted, p) * (inside ? -1 : 1);
                // Euclidean: the distance from the nearest point, negative inside.
                euclid_error = std::max(euclid_error, std::abs(domain.distance(p, Kind::Euclidean) - exact));
                // Radial: the note's expression (where that has a value: off the edge), negative inside.
                const double radial = domain.distance(p, Kind::Radial);
                if (!inside) {
                    radial_error = std::max(radial_error, std::abs(radial - noteRadial(fitted, p)) / std::abs(exact));
                    radial_mean += std::abs(radial / exact - 1);
                    radial_worst = std::max(radial_worst, std::abs(radial / exact - 1));
                    ++count;
                }
                // Algebraic: f over the mean of its values one unit beyond the four ends of the axes.
                double u, v;
                fitted.local(p, u, v);
                const double f = u * u / (a * a) + v * v / (b * b) - 1;
                const double unit = 0.25 * (2 * ((a + 1) * (a + 1) / (a * a) - 1) + 2 * ((b + 1) * (b + 1) / (b * b) - 1));
                algebraic_error = std::max(algebraic_error, std::abs(domain.distance(p, Kind::Algebraic) - f / unit));
                // Over the gradient.
                const double gradient = std::hypot(2 * u / (a * a), 2 * v / (b * b));
                gradient_error = std::max(gradient_error, std::abs(domain.distance(p, Kind::AlgebraicGradient) - f / gradient));
                for (const Kind kind : {Kind::Euclidean, Kind::Algebraic, Kind::AlgebraicGradient, Kind::Radial}) {
                    const double d = domain.distance(p, kind);
                    if (!((inside && d < 0) || (!inside && d > 0))) { signs += 1; }
                }
            }
        }
        checkNear(euclid_error, 0.0, 1e-9 * a, name + ": the Euclidean distance is the distance from the nearest point");
        // (Relative to the distance, with points as near the edge as 1e-4 of the minor
        // axis; the note's expressions lose digits there in the differences they take.)
        checkNear(radial_error, 0.0, 1e-7, name + ": the radial distance is the note's");
        checkNear(algebraic_error, 0.0, 1e-9, name + ": the algebraic distance is f, scaled");
        checkNear(gradient_error, 0.0, 1e-9, name + ": the algebraic distance over the gradient");
        check(signs == 0, name + ": negative inside the hole, positive outside");
        radial_mean /= double(count);
        std::cout << name << ": radial / Euclidean - 1 is " << radial_mean << " on average, " << radial_worst << " at most" << std::endl;
        // (The note measures 0.001, 0.020 and 0.048 at most for a : b = 2, 5 and 8.)
        const double bound = ratio <= 1.2 ? 1e-4 : ratio <= 2.0 ? 0.002 : ratio <= 5.0 ? 0.03 : 0.06;
        check(radial_worst <= bound, name + ": the radial distance is near the Euclidean one (" + num(radial_worst) + ")");

        // On the edge: 0, all four; and next to it all but the plain algebraic
        // one are the distance, to the first order.
        double on_edge = 0, first_order = 0;
        for (int k = 0; k < 48; ++k) {
            const double t = 0.07 + 2 * kPi * k / 48;
            const Vec3 q = fitted.at(t);
            for (const Kind kind : {Kind::Euclidean, Kind::Algebraic, Kind::AlgebraicGradient, Kind::Radial}) {
                on_edge = std::max(on_edge, std::abs(domain.distance(q, kind)));
            }
            // (Along the normal: (b cos t, a sin t) in the frame of the axes.)
            Ellipse normal = fitted;
            normal.cx = 0;
            normal.cy = 0;
            normal.a = fitted.b;
            normal.b = fitted.a;
            const Vec3 n = normal.at(t).normalized();
            for (const double step : {1e-5 * b, -1e-5 * b}) {
                for (const Kind kind : {Kind::Euclidean, Kind::AlgebraicGradient, Kind::Radial}) {
                    first_order = std::max(first_order, std::abs(domain.distance(q + step * n, kind) / step - 1));
                }
            }
        }
        checkNear(on_edge, 0.0, 1e-12, name + ": 0 on the edge of the hole");
        checkNear(first_order, 0.0, 1e-4, name + ": next to the edge, the distance from it");
        // The algebraic distance: 1 on average one unit beyond the four ends of the axes.
        double at_ends = 0;
        for (int k = 0; k < 4; ++k) {
            Ellipse beyond = fitted;
            beyond.a += 1;
            beyond.b += 1;
            at_ends += domain.distance(beyond.at(k * kPi / 2), Kind::Algebraic) / 4;
        }
        checkNear(at_ends, 1.0, 1e-9, name + ": the algebraic distance is 1 on average one unit beyond the ends of the axes");
        // Smooth across the edge of the hole (no bend where the sign changes): the radial distance along a line through it.
        {
            const Vec3 q = fitted.at(0.9);
            const Vec3 across = (q - Vec3(fitted.cx, fitted.cy, 0)).normalized();
            const double step = 1e-3 * b;
            const double before = domain.distance(q - step * across, Kind::Radial), at = domain.distance(q, Kind::Radial),
                         after = domain.distance(q + step * across, Kind::Radial);
            checkNear((after - at) / (at - before), 1.0, 1e-2, name + ": the radial distance has no bend on the edge");
        }
        // Not defined between the foci (inside the hole); the parameters fail there.
        {
            bool defined = true;
            const Vec3 centre(fitted.cx, fitted.cy, 0);
            domain.distance(centre, Kind::Radial, &defined);
            check(!defined, name + ": the radial distance has no value at the centre of an ellipse");
        }
    }

    // A circle: the radial distance is the Euclidean one, exactly the distance
    // from the circle, whether the hole is kept as a circle or taken as an ellipse.
    for (const double min_ellipse : {kInfinity, 0.0}) {
        const Ellipse e{20, 22, 4, 4, 0};
        const Holed domain = holed(e, 40, min_ellipse);
        const std::string name = std::string("a circle ") + (min_ellipse > 0 ? "kept" : "as an ellipse");
        check(domain.ok, name + ": fitted");
        if (!domain.ok) { continue; }
        double worst = 0, algebraic = 0;
        for (int k = 0; k < 100; ++k) {
            const Vec3 p(3 + 0.34 * k, 37 - 0.29 * k, 0);
            const double exact = std::hypot(p[0] - 20, p[1] - 22) - 4;
            worst = std::max(worst, std::abs(domain.distance(p, Kind::Radial) - exact));
            worst = std::max(worst, std::abs(domain.distance(p, Kind::Euclidean) - exact));
            // (The ellipse with a = b: (r^2 / R^2 - 1) / ((2 R + 1) / R^2), and (r^2 - R^2) / (2 r).)
            const double r = exact + 4;
            algebraic = std::max(algebraic, std::abs(domain.distance(p, Kind::Algebraic) - (r * r - 16) / 9));
            algebraic = std::max(algebraic, std::abs(domain.distance(p, Kind::AlgebraicGradient) - (r * r - 16) / (2 * r)));
        }
        checkNear(worst, 0.0, min_ellipse > 0 ? 1e-9 : 1e-7, name + ": the radial and the Euclidean distance are the distance from the circle");
        checkNear(algebraic, 0.0, min_ellipse > 0 ? 1e-9 : 1e-7, name + ": the algebraic distances of a circle");
    }
}

// ---- The weights -----------------------------------------------------------

// The options with the far sides by depth ("M8"), which are not the default.
SimpleDomain::ParameterOptions byDepth() {
    SimpleDomain::ParameterOptions options;
    options.far_sides = SimpleDomain::FarSides::Depth;
    return options;
}

// h of the note "Ellipszis lyukak" (v1.4), section 6, from the distances d
// (the sides, then the holes), the chords of the sides and r of the holes:
// its h is 1 on the curve, so the library's is 1 - h.
struct NoteH {
    std::vector<double> side, hole;
};

NoteH noteM8(const std::vector<double>& d, std::size_t N, const std::vector<double>& chord, const std::vector<double>& r, double c) {
    const std::size_t K = d.size() - N;
    std::vector<double> w(N), T(K);
    double sum_w = 0, sum_T = 0;
    for (std::size_t j = 0; j < N; ++j) {
        w[j] = 1 / (d[(j + N - 1) % N] * d[j]);
        sum_w += w[j];
    }
    for (std::size_t l = 0; l < K; ++l) {
        T[l] = 1 / (d[N + l] * (d[N + l] + r[l]));
        sum_T += T[l];
    }
    NoteH h;
    for (std::size_t i = 0; i < N; ++i) {
        const double L = (chord[(i + N - 1) % N] + chord[(i + 1) % N]) / 2, g = 1 + c * d[i] / L;
        const auto far = [&](std::size_t k) {
            const std::size_t ahead = (k + N - i) % N;
            return std::min(ahead, N - ahead) > 2;
        };
        double Dt = sum_T;
        for (std::size_t j = 0; j < N; ++j) { Dt += w[j] * (far((j + N - 1) % N) ? g : 1) * (far(j) ? g : 1); }
        h.side.push_back((w[i] + w[(i + 1) % N]) / Dt);
    }
    for (std::size_t l = 0; l < K; ++l) { h.hole.push_back(T[l] / (sum_w + sum_T)); }
    return h;
}

// A domain of `corners` with two elliptic holes.
struct TwoHoles {
    SimpleDomain shape;
    std::vector<double> chord;
    bool ok = false;
};

TwoHoles twoHoles(const std::vector<Vec3>& corners, const Ellipse& first, const Ellipse& second) {
    TwoHoles result;
    std::vector<Loop> loops = {polygonLoop(corners, 6), ellipseLoop(first, 1, 48, 0.3, -1), ellipseLoop(second, 1, 48, 1.3, 1)};
    std::string why;
    result.ok = simplifyDomain(loops, result.shape, SimpleDomain::Options(), &why) && result.shape.holes.size() == 2;
    if (!result.ok) { std::cerr << "twoHoles: " << why << std::endl; }
    for (std::size_t k = 0; k < corners.size(); ++k) { result.chord.push_back((corners[(k + 1) % corners.size()] - corners[k]).norm()); }
    return result;
}

void testWeights() {
    using Weight = SimpleDomain::HoleWeight;
    using Far = SimpleDomain::FarSides;
    {
        const SimpleDomain::ParameterOptions options;
        const SurfGBS::InputParams params;
        const SurfGBS surf;
        check(options.hole_weight == Weight::Partner && options.hole_partner == 1.0 && options.far_sides == Far::Pullback && options.repulsion == 1.0 &&
                  options.pullback == 2.0,
              "the defaults of the options: the partner of the holes and the far sides by the pullback");
        check(params.implicit_hole_weight == Weight::Partner && params.implicit_hole_partner == 1.0 && params.implicit_far_sides == Far::Pullback &&
                  params.implicit_repulsion == 1.0 && surf.implicit_hole_weight == Weight::Partner && surf.implicit_hole_partner == 1.0 &&
                  surf.implicit_far_sides == Far::Pullback && surf.implicit_repulsion == 1.0,
              "the same defaults in InputParams and SurfGBS");
    }

    // Perimeters of 4 to 9 sides (a hairpin among them: far sides that are near), with two holes.
    struct Domain {
        const char* name;
        std::vector<Vec3> corners;
        Ellipse first, second;
        std::vector<Vec3> probes;
    };
    std::vector<Domain> domains;
    domains.push_back({"square", square(40), {12, 14, 5, 2, 0.4}, {28, 26, 3, 2.9, 0.0}, {}});
    domains.push_back({"pentagon", {Vec3(0, 0, 0), Vec3(40, 0, 0), Vec3(48, 25, 0), Vec3(20, 44, 0), Vec3(-8, 25, 0)},
                       {12, 14, 5, 2, 0.4}, {28, 22, 3, 2, -0.7}, {}});
    domains.push_back({"hexagon", {Vec3(0, 0, 0), Vec3(30, -6, 0), Vec3(52, 10, 0), Vec3(50, 34, 0), Vec3(22, 44, 0), Vec3(-6, 28, 0)},
                       {14, 14, 5, 2, 0.4}, {32, 26, 4, 2, -0.7}, {}});
    // (A U: the two legs face each other across a narrow gap.)
    domains.push_back({"hairpin of eight sides", {Vec3(0, 0, 0), Vec3(60, 0, 0), Vec3(60, 14, 0), Vec3(20, 14, 0), Vec3(20, 18, 0), Vec3(60, 18, 0),
                                                  Vec3(60, 32, 0), Vec3(0, 32, 0)},
                       {8, 16, 4, 1.8, 1.5}, {40, 7, 5, 2.2, 0.1}, {}});
    domains.push_back({"nonagon", {Vec3(0, 0, 0), Vec3(20, -8, 0), Vec3(42, -6, 0), Vec3(58, 8, 0), Vec3(60, 28, 0), Vec3(46, 44, 0), Vec3(24, 48, 0),
                                   Vec3(4, 40, 0), Vec3(-8, 20, 0)},
                       {16, 14, 6, 2, 0.4}, {36, 28, 4, 2.5, -0.7}, {}});
    for (Domain& domain : domains) {
        const std::string name = domain.name;
        const std::size_t N = domain.corners.size();
        const TwoHoles made = twoHoles(domain.corners, domain.first, domain.second);
        check(made.ok && made.shape.holes[0].ellipse, name + ": the domain");
        if (!made.ok) { continue; }
        const SimpleDomain& shape = made.shape;
        // Points of the domain: a grid over its box, those inside, away from the boundary by a little.
        Vec3 low = domain.corners[0], high = low;
        for (const Vec3& c : domain.corners) {
            low = low.cwiseMin(c);
            high = high.cwiseMax(c);
        }
        std::vector<Vec3> points;
        for (int i = 1; i < 24; ++i) {
            for (int j = 1; j < 24; ++j) {
                const Vec3 p(low[0] + (high[0] - low[0]) * (i + 0.37) / 24.5, low[1] + (high[1] - low[1]) * (j + 0.21) / 24.5, 0);
                if (shape.contains(p)) { points.push_back(p); }
            }
        }
        check(points.size() > 100, name + ": points in the domain (" + std::to_string(points.size()) + ")");

        const std::vector<std::size_t> hole_sides = {1, 1};
        for (const double partner : {1.0, 0.5, 2.0, 0.0}) {
            for (const double c : {1.0, 0.0, 2.5}) {
                const std::string with = name + ", r = " + num(partner) + ", c = " + num(c);
                SimpleDomain::ParameterOptions options = byDepth();
                options.hole_partner = partner;
                options.repulsion = c;
                const std::vector<double> r = {partner * shape.holes[0].radius, partner * shape.holes[1].radius};
                double worst = 0, unity = 0, least_unity = 1, m8_above_m6 = 0;
                bool range = true;
                for (const Vec3& p : points) {
                    std::vector<std::vector<double> > s, h;
                    SimpleDomain::ParameterDetails details;
                    if (!shape.computeParameters(p, {}, hole_sides, options, s, h, nullptr, &details) || details.distance.size() != N + 2) {
                        check(false, with + ": parameters");
                        break;
                    }
                    const NoteH note = noteM8(details.distance, N, made.chord, r, c), m6 = noteM8(details.distance, N, made.chord, r, 0.0);
                    double ws = 0;
                    for (std::size_t i = 0; i < N; ++i) {
                        worst = std::max(worst, std::abs((1 - h[0][i]) - note.side[i]));
                        ws += 0.5 * note.side[i];
                        m8_above_m6 = std::max(m8_above_m6, note.side[i] - m6.side[i]);
                        range = range && h[0][i] >= 0 && h[0][i] <= 1;
                    }
                    for (std::size_t l = 0; l < 2; ++l) {
                        worst = std::max(worst, std::abs((1 - h[l + 1][0]) - note.hole[l]));
                        ws += note.hole[l];
                        range = range && h[l + 1][0] >= 0 && h[l + 1][0] <= 1;
                    }
                    unity = std::max(unity, std::abs(ws - 1));
                    least_unity = std::min(least_unity, ws);
                }
                checkNear(worst, 0.0, 1e-12, with + ": h of the sides and of the holes is that of the note");
                check(range, with + ": h is in [0, 1]");
                check(m8_above_m6 <= 1e-15, with + ": the repulsion does not raise the note's h of a side");
                // WS' = half the sum over the sides + the sum over the holes: 1
                // without far sides (M6), at most 1 with them.
                if (c == 0 || N <= 5) {
                    checkNear(unity, 0.0, 1e-12, with + ": the shares add up to 1 (each corner counted for two sides)");
                } else {
                    check(least_unity < 1 - 1e-6 && least_unity > 0.5, with + ": with far sides the shares add up to less than 1 (" + num(least_unity) + " at least)");
                }
            }
        }

        // Nothing is far in a perimeter of five sides or fewer, or with c = 0: the very numbers.
        {
            SimpleDomain::ParameterOptions depth = byDepth(), none = byDepth(), cut;
            none.repulsion = 0;
            cut.far_sides = Far::Pullback;
            bool same_as_none = true, same_as_cut = true, differs = false;
            for (const Vec3& p : points) {
                std::vector<std::vector<double> > s, h, s0, h0, s1, h1;
                const bool ok = shape.computeParameters(p, {}, hole_sides, depth, s, h) && shape.computeParameters(p, {}, hole_sides, none, s0, h0) &&
                                shape.computeParameters(p, {}, hole_sides, cut, s1, h1);
                if (!ok) {
                    check(false, name + ": parameters");
                    break;
                }
                same_as_none = same_as_none && h == h0 && s == s0;
                // (Without h-widths below 1 the pullback of the cut sides does nothing.)
                same_as_cut = same_as_cut && h0 == h1 && s0 == s1;
                differs = differs || h != h0;
            }
            check(same_as_cut, name + ": without a repulsion, as with the pullback (which does nothing without h-widths)");
            if (N <= 5) {
                check(same_as_none, name + ": no side is far in a perimeter of " + std::to_string(N) + " sides");
            } else {
                check(differs, name + ": far sides change h in a perimeter of " + std::to_string(N) + " sides");
            }
            // s is not touched by any of it.
            SimpleDomain::ParameterOptions square_weight = depth;
            square_weight.hole_weight = Weight::Square;
            bool s_same = true;
            for (const Vec3& p : points) {
                std::vector<std::vector<double> > s, h, s2, h2;
                s_same = s_same && shape.computeParameters(p, {}, hole_sides, depth, s, h) && shape.computeParameters(p, {}, hole_sides, square_weight, s2, h2) && s == s2;
            }
            check(s_same, name + ": s does not depend on the weight of the holes");
        }

        // The partner with r = 0 is the weight 1 / d^2 without the root; the former weight has the root.
        {
            SimpleDomain::ParameterOptions zero, former;
            zero.hole_partner = 0;
            former.hole_weight = Weight::Square;
            double sides = 0, holes = 0;
            for (const Vec3& p : points) {
                std::vector<std::vector<double> > s, h, s2, h2;
                if (!shape.computeParameters(p, {}, hole_sides, zero, s, h) || !shape.computeParameters(p, {}, hole_sides, former, s2, h2)) {
                    check(false, name + ": parameters");
                    break;
                }
                for (std::size_t i = 0; i < N; ++i) { sides = std::max(sides, std::abs(h[0][i] - h2[0][i])); }
                for (std::size_t l = 1; l <= 2; ++l) { holes = std::max(holes, std::abs(h[l][0] - h2[l][0] * h2[l][0])); }
            }
            checkNear(sides, 0.0, 1e-13, name + ": r = 0: h of the sides is that of the weight 1 / d^2");
            checkNear(holes, 0.0, 1e-13, name + ": r = 0: h of a hole is the square of the former one (which has the root)");
        }

        // On the boundary. A side: its h is 0, that of the holes and of the
        // sides that are not its neighbours 1. A hole: its h is 0, all others 1.
        // (With the far sides by depth, and with the pullback.)
        for (const bool by_depth : {true, false}) {
            const SimpleDomain::ParameterOptions options = by_depth ? byDepth() : SimpleDomain::ParameterOptions();
            bool on_side = true, on_hole = true, at_corner = true;
            for (std::size_t i = 0; i < N; ++i) {
                for (const double u : {0.0, 0.3, 0.77, 1.0}) {
                    const SimpleDomain::On on{0, i, u};
                    std::vector<std::vector<double> > s, h;
                    if (!shape.computeParameters(shape.sides[i].eval(u), {}, hole_sides, options, s, h, &on)) {
                        on_side = false;
                        continue;
                    }
                    on_side = on_side && h[0][i] == 0 && h[1][0] == 1 && h[2][0] == 1;
                    for (std::size_t k = 0; k < N; ++k) {
                        const std::size_t ahead = (k + N - i) % N;
                        if (std::min(ahead, N - ahead) > 1) { on_side = on_side && h[0][k] == 1; }
                    }
                    if (u == 0) { at_corner = at_corner && h[0][(i + N - 1) % N] == 0; }
                    if (u == 1) { at_corner = at_corner && h[0][(i + 1) % N] == 0; }
                }
            }
            for (std::size_t l = 0; l < 2; ++l) {
                for (int k = 0; k < 12; ++k) {
                    const SimpleDomain::On on{l + 1, 0, 0.0};
                    std::vector<std::vector<double> > s, h;
                    if (!shape.computeParameters(shape.holes[l].eval(k / 12.0), {}, hole_sides, options, s, h, &on)) {
                        on_hole = false;
                        continue;
                    }
                    on_hole = on_hole && h[l + 1][0] == 0 && h[2 - l][0] == 1;
                    for (std::size_t i = 0; i < N; ++i) { on_hole = on_hole && h[0][i] == 1; }
                    checkNear(std::abs(std::remainder(s[l + 1][0] - k / 12.0, 1.0)), 0.0, 1e-12, name + ": s of a hole on the hole");
                }
            }
            check(on_side, name + ": on a side, h is 0 for the side and 1 for the holes and the sides beyond its neighbours");
            check(at_corner, name + ": at a corner, h is 0 for both of its sides");
            check(on_hole, name + ": on a hole, h is 0 for the hole and 1 for everything else");
        }

        // h of a hole starts linearly at its edge with a partner -- about
        // (the sum of the other weights) * r * d --, and level with r = 0.
        {
            const Hole& hole = shape.holes[0];
            const Ellipse e = ellipseOf(hole);
            Ellipse normal = e;
            normal.cx = normal.cy = 0;
            normal.a = e.b;
            normal.b = e.a;
            const Vec3 q = e.at(0.8), n = normal.at(0.8).normalized();
            const auto holeH = [&](double distance, double partner) {
                SimpleDomain::ParameterOptions options = byDepth();
                options.hole_partner = partner;
                std::vector<std::vector<double> > s, h;
                shape.computeParameters(q + distance * n, {}, hole_sides, options, s, h);
                return h[1][0];
            };
            const double step = 1e-4 * e.b;
            const double slope = holeH(step, 1.0) / step, slope_again = holeH(2 * step, 1.0) / (2 * step);
            check(slope > 0 && std::abs(slope_again / slope - 1) < 1e-2, name + ": with a partner, h of a hole starts linearly (" + num(slope) + ")");
            check(holeH(step, 0.0) / step < 1e-2 * slope, name + ": without (r = 0), level");
        }

        // With h-widths below 1: the sides more than two away are nearer by g,
        // the pieces of the neighbours and everything else as they are.
        if (N >= 6) {
            SimpleDomain::ParameterOptions options = byDepth();
            options.repulsion = 1.5;
            std::vector<SimpleDomain::HWidth> widths(N, {0.6, 0.45});
            bool as_defined = true, finite = true;
            std::size_t checked = 0;
            for (const Vec3& p : points) {
                std::vector<std::vector<double> > s, h;
                SimpleDomain::ParameterDetails details;
                if (!shape.computeParameters(p, widths, hole_sides, options, s, h, nullptr, &details)) {
                    finite = false;
                    break;
                }
                for (std::size_t i = 0; i < N; ++i) {
                    const auto& view = details.views[0][i];
                    // (The side, its next neighbour in two pieces, the others, the previous one in two pieces, the two holes.)
                    if (view.size() != N + 2 + 2) {
                        as_defined = false;
                        continue;
                    }
                    const double L = (made.chord[(i + N - 1) % N] + made.chord[(i + 1) % N]) / 2, g = 1 + 1.5 * details.distance[i] / L;
                    for (const auto& entry : view) {
                        if (entry.loop != 0) { continue; }
                        const std::size_t ahead = (entry.side + N - i) % N;
                        const bool far = std::min(ahead, N - ahead) > 2;
                        const bool whole = entry.from == 0.0 && entry.to == 1.0;
                        if (far) {
                            as_defined = as_defined && whole && std::abs(entry.distance * g - details.distance[entry.side]) <= 1e-12 * details.distance[entry.side];
                        } else if (whole) {
                            as_defined = as_defined && entry.distance == details.distance[entry.side];
                        }
                        ++checked;
                    }
                    finite = finite && h[0][i] >= 0 && h[0][i] <= 1;
                }
            }
            check(finite, name + ", with h-widths: parameters in [0, 1]");
            check(as_defined && checked > 0, name + ", with h-widths: the far sides are nearer by g, the others as they are");
            // The pullback, the default.
            SimpleDomain::ParameterOptions cut;
            check(cut.far_sides == Far::Pullback, "the pullback is the default");
            bool pulled = true;
            for (const Vec3& p : points) {
                std::vector<std::vector<double> > s, h;
                SimpleDomain::ParameterDetails details;
                if (!shape.computeParameters(p, widths, hole_sides, cut, s, h, nullptr, &details)) {
                    pulled = false;
                    break;
                }
                // (All but the pieces of the two neighbours, by 1 + pullback d / L with L of the near pieces.)
                const auto& view = details.views[0][0];
                for (const auto& entry : view) {
                    if (entry.loop != 0 || entry.side == 0 || entry.side == 1 || entry.side == N - 1) { continue; }
                    pulled = pulled && entry.distance < details.distance[entry.side];
                }
            }
            check(pulled, name + ", with h-widths: FarSides::Pullback pulls back all sides but the neighbours");
        }

        // With the corners weighted by angle: defined, in range, and the boundary values stay.
        for (const bool by_depth : {true, false}) {
            SimpleDomain::ParameterOptions options = by_depth ? byDepth() : SimpleDomain::ParameterOptions();
            options.angle_weighted_corners = true;
            bool fine = true;
            for (std::size_t k = 0; k < points.size(); k += 7) {
                std::vector<std::vector<double> > s, h;
                fine = fine && shape.computeParameters(points[k], {}, hole_sides, options, s, h);
                for (std::size_t i = 0; fine && i < N; ++i) { fine = h[0][i] >= 0 && h[0][i] <= 1; }
            }
            const SimpleDomain::On on{0, 0, 0.4};
            std::vector<std::vector<double> > s, h;
            fine = fine && shape.computeParameters(shape.sides[0].eval(0.4), {}, hole_sides, options, s, h, &on) && h[0][0] == 0 && h[1][0] == 1;
            check(fine, name + ": with the corners weighted by angle");
        }
    }

    // Refused.
    {
        const TwoHoles made = twoHoles(square(40), {12, 14, 5, 2, 0.4}, {28, 26, 3, 2.9, 0.0});
        std::vector<std::vector<double> > s, h;
        const Vec3 p(20, 8, 0);
        for (const double bad : {-0.5, std::numeric_limits<double>::quiet_NaN(), kInfinity}) {
            SimpleDomain::ParameterOptions options;
            options.repulsion = bad;
            check(made.ok && !made.shape.computeParameters(p, {}, {1, 1}, options, s, h), "a repulsion of " + num(bad) + " is refused");
            options = SimpleDomain::ParameterOptions();
            options.hole_partner = bad;
            check(made.ok && !made.shape.computeParameters(p, {}, {1, 1}, options, s, h), "a partner of " + num(bad) + " is refused");
        }
        // (Also where they are not used.)
        SimpleDomain::ParameterOptions options;
        check(made.ok && made.shape.computeParameters(p, {}, {1, 1}, options, s, h), "the defaults are accepted");
    }
}

// ---- What the review of 2026-12-28 found ------------------------------------

void testReviewed() {
    // A slot: its best ellipse is longer than the slot. In the middle of the domain the hole
    // is that ellipse; with an end next to a side, where the ellipse would cross the
    // perimeter and the circle does not, all holes are circles, as they were without ellipses.
    {
        const auto slot = [](double cx, double cy) {
            return polygonLoop({Vec3(cx - 3, cy - 1, 0), Vec3(cx - 3, cy + 1, 0), Vec3(cx + 3, cy + 1, 0), Vec3(cx + 3, cy - 1, 0)}, 10);
        };
        std::vector<Loop> middle = {polygonLoop(square(20), 8), slot(10, 10)};
        SimpleDomain shape;
        std::string why;
        check(simplifyDomain(middle, shape, SimpleDomain::Options(), &why) && shape.holes.size() == 1 && shape.holes[0].ellipse,
              "a slot in the middle: an ellipse (" + why + ")");
        if (shape.holes.size() == 1) {
            std::cout << "slot of 6 x 2: ellipse " << 2 * shape.holes[0].major << " x " << 2 * shape.holes[0].minor << std::endl;
            check(shape.holes[0].major > 3.3 && shape.holes[0].major < 3.7, "the ellipse of a slot is about a sixth longer than the slot");
        }
        const std::vector<Loop> at_side = {polygonLoop(square(20), 8), slot(3.3, 10)};
        SimpleDomain::Options circles;
        circles.min_ellipse = kInfinity;
        std::vector<Loop> with_circles = at_side, by_default = at_side;
        SimpleDomain round, fallen;
        check(simplifyDomain(with_circles, round, circles, &why), "a slot next to a side, as a circle: simplified (" + why + ")");
        check(simplifyDomain(by_default, fallen, SimpleDomain::Options(), &why), "a slot next to a side: simplified (" + why + ")");
        check(fallen.holes.size() == 1 && !fallen.holes[0].ellipse && round.holes.size() == 1 && fallen.holes[0].radius == round.holes[0].radius &&
                  fallen.holes[0].center == round.holes[0].center && by_default == with_circles,
              "... with the circle that it has without ellipses, where the ellipse would cross the perimeter");
        // Where neither fits, the reason is that of the ellipse, and nothing is changed.
        std::vector<Loop> neither = {polygonLoop(square(20), 8), slot(3.3, 1.5)};
        const std::vector<Loop> before = neither;
        check(!simplifyDomain(neither, shape, SimpleDomain::Options(), &why) && !why.empty() && neither == before && shape.holes.empty() && shape.sides.empty(),
              "a slot in a corner, where neither fits: refused (" + why + ")");
    }
    // A point of the domain's mesh can lie just inside a hole: between an edge of its polygon
    // and its arc. The parameters are in [0, 1] there, with either weight, also with h-widths
    // and their fade; h of the hole goes by the size of the distance.
    {
        const TwoHoles made = twoHoles({Vec3(0, 0, 0), Vec3(30, -6, 0), Vec3(52, 10, 0), Vec3(50, 34, 0), Vec3(22, 44, 0), Vec3(-6, 28, 0)},
                                       {14, 14, 5, 2, 0.4}, {32, 26, 4, 2, -0.7});
        check(made.ok, "inside a hole: the domain");
        if (made.ok) {
            const Ellipse e = ellipseOf(made.shape.holes[0]);
            Ellipse normal = e;
            normal.cx = normal.cy = 0;
            normal.a = e.b;
            normal.b = e.a;
            bool fine = true;
            double asymmetry = 0;
            for (const bool faded : {false, true}) {
                for (const SimpleDomain::HoleWeight weight : {SimpleDomain::HoleWeight::Partner, SimpleDomain::HoleWeight::Square}) {
                    SimpleDomain::ParameterOptions options;
                    options.hole_weight = weight;
                    options.cut_fade = faded ? 0.5 : 0.0;
                    const std::vector<SimpleDomain::HWidth> widths(6, {faded ? 0.8 : 1.0, faded ? 0.7 : 1.0});
                    for (int k = 0; k < 24; ++k) {
                        const double t = 0.1 + 2 * kPi * k / 24;
                        const Vec3 q = e.at(t), n = normal.at(t).normalized();
                        double h_of[2] = {0, 0};
                        for (int side = 0; side < 2; ++side) {
                            std::vector<std::vector<double> > s, h;
                            if (!made.shape.computeParameters(q + (side == 0 ? -1e-3 : 1e-3) * n, widths, {1, 1}, options, s, h)) {
                                fine = false;
                                continue;
                            }
                            for (const auto& loop : h) {
                                for (const double x : loop) { fine = fine && x >= 0 && x <= 1; }
                            }
                            h_of[side] = h[1][0];
                        }
                        if (weight == SimpleDomain::HoleWeight::Partner && !faded) { asymmetry = std::max(asymmetry, std::abs(h_of[0] / h_of[1] - 1)); }
                    }
                }
            }
            check(fine, "just inside a hole the parameters are defined and in [0, 1]");
            checkNear(asymmetry, 0.0, 0.02, "h of a hole is the same a little inside and a little outside its edge");
        }
    }
    // A circle given by hand does not depend on what the hole would have been fitted as.
    {
        const Ellipse e{10, 9, 4, 1.5, 0.6};
        // (Unevenly sampled, so that the first sample is not where the fitted ellipse begins.)
        Loop hole;
        Edge edge;
        for (int k = 0; k <= 30; ++k) { edge.push_back(e.at(0.9 + 2 * kPi * ((k % 30) + 0.4 * std::sin(0.7 * (k % 30))) / 30)); }
        hole.push_back(edge);
        const std::vector<Loop> loops = {polygonLoop(square(20), 8), hole};
        std::vector<std::vector<Loop> > placed;
        for (const double min_ellipse : {0.0, kInfinity}) {
            SimpleDomain::Options options;
            options.min_ellipse = min_ellipse;
            SimpleDomain fitted, shape;
            std::vector<Loop> fitted_loops = loops, given_loops = loops;
            check(simplifyDomain(fitted_loops, fitted, options) && fitted.holes[0].ellipse == (min_ellipse == 0.0), "given circle: fitted");
            SimpleDomainGiven given;
            for (const auto& side : fitted.sides) { given.sides.push_back({side.parabola, side.points}); }
            given.holes.assign(1, {});
            given.holes[0].center = Vec3(10.5, 9.5, 0);
            given.holes[0].radius = 2.0;
            check(simplifyDomain(given_loops, given, shape, options) && !shape.holes[0].ellipse, "given circle: simplified");
            placed.push_back(given_loops);
        }
        check(placed.size() == 2 && placed[0] == placed[1], "a circle given by hand has the same samples whether its hole was fitted as an ellipse or not");
    }
    // A very thin ellipse: the parameter beside the segment between its foci.
    {
        Hole thin;
        thin.ellipse = true;
        thin.major = 1000;
        thin.minor = 1;
        thin.radius = 640;
        thin.turn = 1;
        double worst = 0;
        for (int k = 1; k < 40; ++k) {
            const double t = kPi * k / 40;  // (the upper half: beside the foci for t about pi / 2)
            for (const double B : {1.0, 1.5, 4.0}) {
                const double A = std::sqrt(B * B + 1000.0 * 1000.0 - 1.0);
                const double got = thin.parameter(Vec3(A * std::cos(t), B * std::sin(t), 0));
                worst = std::max(worst, std::abs(std::remainder(got - t / (2 * kPi), 1.0)));
            }
        }
        checkNear(worst, 0.0, 1e-12, "the parameter around an ellipse of 1000 : 1");
    }
}

// ---- The examples ----------------------------------------------------------

bool read(SurfGBS& surf, const std::string& name, const SurfGBS::InputParams& params) {
    const std::string file = "../examples/" + name;
    const auto ends = [&](const std::string& ext) {
        return name.size() >= ext.size() && name.compare(name.size() - ext.size(), ext.size(), ext) == 0;
    };
    if (ends(".mgbs")) { return surf.readMGBS(file, params); }
    if (ends(".mlp")) { return surf.readMLP(file, params); }
    return false;
}

// How far the patch is from the samples of the boundary at the boundary vertices of the loops [from, to).
double offBoundary(const SurfGBS& surf, std::size_t from, std::size_t to) {
    double worst = 0;
    for (std::size_t loop = from; loop < to && loop < surf.num_loops; ++loop) {
        for (std::size_t side = 0; side < surf.num_sides[loop]; ++side) {
            const auto& vertices = surf.domain_boundary_vertices[loop][side];
            const auto& points = surf.boundary_points[loop][side];
            if (vertices.size() != points.size()) { return kInfinity; }
            for (std::size_t i = 0; i < vertices.size(); ++i) {
                const auto p = surf.meshSurface.point(vertices[i]);
                worst = std::max(worst, (Eigen::Vector3d(p[0], p[1], p[2]) - points[i]).norm());
            }
        }
    }
    return worst;
}

bool build(SurfGBS& surf, const std::string& example, const SurfGBS::InputParams& params) {
    std::ostringstream quiet;
    std::streambuf* const err = std::cerr.rdbuf(quiet.rdbuf());
    std::streambuf* const out = std::cout.rdbuf(quiet.rdbuf());
    const bool built = read(surf, example, params) && surf.compute_domain_boundary() && surf.compute_domain_mesh() &&
                       surf.compute_local_parameters() && surf.compute_blend_functions() &&
                       surf.evaluate_mesh(surf.meshSurface, true, SurfGBS::GBS);
    std::cerr.rdbuf(err);
    std::cout.rdbuf(out);
    return built;
}

void testExamples() {
    const char* names[] = {"H1_CBP_MLP71.mgbs", "Palack_V3.mgbs", "VShape_hole.mgbs", "threeloops.mlp"};
    std::size_t ellipses = 0, circles = 0;
    for (const char* example : names) {
        for (const int variant : {0, 1, 2, 3, 4}) {
            // 0: the defaults; 1: every hole an ellipse; 2: harmonic parameters on the simplified domain; 3: the Euclidean distance;
            // 4: the far sides by depth.
            SurfGBS::InputParams params;
            params.target_length = 6.0;
            params.simple_domain = true;
            params.implicit_parameters = variant != 2;
            if (variant == 1) { params.simple_domain_min_ellipse = 0.0; }
            if (variant == 3) { params.implicit_hole_distance = SimpleDomain::HoleDistance::Euclidean; }
            if (variant == 4) { params.implicit_far_sides = SimpleDomain::FarSides::Depth; }
            const std::string name = std::string(example) +
                                     (variant == 0 ? "" : variant == 1 ? ", all ellipses" : variant == 2 ? ", harmonic" : variant == 3 ? ", Euclidean" : ", far sides by depth");
            SurfGBS surf;
            const bool built = build(surf, example, params);
            check(built, name + ": built");
            if (!built) { continue; }
            check(surf.simple_domain_applied, name + ": the domain is simplified (" + surf.simple_domain_problem + ")");
            if (!surf.simple_domain_applied) { continue; }
            if (variant != 2 && !surf.implicit_parameters_applied) {
                // (A hole with corners has no implicit parameters, as before.)
                std::cout << name << ": no implicit parameters (" << surf.implicit_parameters_problem << ")" << std::endl;
                check(surf.implicit_parameters_problem.find("corners") != std::string::npos, name + ": why there are no implicit parameters");
                continue;
            }
            const SimpleDomain& shape = surf.simple_domain_shape;
            check(shape.holes.size() + 1 == surf.num_loops, name + ": the holes");
            for (std::size_t k = 0; k < shape.holes.size(); ++k) {
                const Hole& hole = shape.holes[k];
                if (variant == 0) {
                    (hole.ellipse ? ellipses : circles) += 1;
                    std::cout << name << ", hole " << k + 1 << ": " << (hole.ellipse ? "an ellipse, " : "a circle, ") << hole.semiMajor() << " x "
                              << hole.semiMinor() << std::endl;
                }
                if (variant == 1) { check(hole.ellipse, name + ": hole " + std::to_string(k + 1) + " is an ellipse"); }
                // The samples of the domain are on it.
                const Ellipse e = ellipseOf(hole);
                double off = 0;
                for (const auto& curve : surf.domain_boundary_curves[k + 1]) {
                    for (const auto& p : curve) { off = std::max(off, std::abs(e.f(Vec3(p[0], p[1], 0)))); }
                }
                checkNear(off, 0.0, 1e-9, name + ": the samples of hole " + std::to_string(k + 1) + " are on its curve");
            }
            // The parameters: in range everywhere; on a hole, h of the hole is 0.
            bool range = true, on_holes = true;
            for (std::size_t v = 0; v < surf.s_coords.size(); ++v) {
                for (std::size_t loop = 0; loop < surf.s_coords[v].size(); ++loop) {
                    for (std::size_t side = 0; side < surf.s_coords[v][loop].size(); ++side) {
                        const double s = surf.s_coords[v][loop][side], h = surf.h_coords[v][loop][side];
                        range = range && s >= -1e-9 && s <= 1 + 1e-9 && h >= -1e-9 && h <= 1 + 1e-9;
                    }
                }
            }
            for (std::size_t loop = 1; loop < surf.num_loops; ++loop) {
                for (std::size_t side = 0; side < surf.num_sides[loop]; ++side) {
                    for (const auto vertex : surf.domain_boundary_vertices[loop][side]) {
                        on_holes = on_holes && std::abs(surf.h_coords[std::size_t(vertex.idx())][loop][side]) <= 1e-12;
                    }
                }
            }
            check(range, name + ": s and h are in [0, 1]");
            check(on_holes, name + ": h of a hole is 0 on the hole");
            // The patch: finite, and on the boundary curves at the samples of the holes.
            bool finite = true;
            Eigen::Vector3d low(kInfinity, kInfinity, kInfinity), high = -low;
            for (auto v : surf.meshSurface.vertices()) {
                const auto p = surf.meshSurface.point(v);
                finite = finite && std::isfinite(p[0]) && std::isfinite(p[1]) && std::isfinite(p[2]);
                low = low.cwiseMin(Eigen::Vector3d(p[0], p[1], p[2]));
                high = high.cwiseMax(Eigen::Vector3d(p[0], p[1], p[2]));
            }
            check(finite, name + ": the patch is finite");
            const double size = (high - low).norm();
            // The boundary: as near its samples as with the holes as circles
            // and the former weights. (The implicit s of a side is not the
            // parameter of its ribbon along the side, so the boundary vertices
            // of the perimeter are on the boundary curves, but not at their
            // samples; with the harmonic parameters they are.)
            if (variant == 2) { checkNear(offBoundary(surf, 0, 1), 0.0, 1e-6 * size, name + ": the patch has the samples of the perimeter"); }
            SurfGBS::InputParams former = params;
            former.simple_domain_min_ellipse = kInfinity;
            former.implicit_hole_weight = SimpleDomain::HoleWeight::Square;
            former.implicit_far_sides = SimpleDomain::FarSides::Pullback;
            SurfGBS before;
            if (build(before, example, former)) {
                const double off = offBoundary(surf, 1, surf.num_loops), off_before = offBoundary(before, 1, before.num_loops);
                const double outer = offBoundary(surf, 0, 1), outer_before = offBoundary(before, 0, 1);
                std::cout << name << ": the patch is " << off << " from the samples of the holes (as circles: " << off_before << "), " << outer
                          << " from those of the perimeter (" << outer_before << "); size " << size << std::endl;
                check(off <= 1.5 * off_before + 1e-6 * size, name + ": the patch is as near the samples of the holes as with circles");
                check(outer <= 1.5 * outer_before + 1e-6 * size, name + ": the patch is as near the samples of the perimeter as with circles");
            } else {
                check(false, name + ": built with circles");
            }
        }
    }
    std::cout << "examples: " << ellipses << " hole(s) became ellipses, " << circles << " stayed circles" << std::endl;
    check(ellipses + circles >= 4, "examples: holes were simplified");
}

} // namespace

int main() {
    testFit();
    testHoles();
    testGiven();
    testDistances();
    testWeights();
    testReviewed();
    testExamples();
    if (failures) {
        std::cerr << failures << " check(s) failed" << std::endl;
        return 1;
    }
    std::cout << "all checks passed" << std::endl;
    return 0;
}
