// SimpleDomain::SideParameter::Calibrated: the blended s with one of its
// distances scaled by a factor along the side,
//
//     s = c d[i-1] / (c d[i-1] + d[i+1]),  c = c_i(tau),
//
// on the parabolas that bulge into the domain:
//
//  - the calibrations of the sides (which sides, what is left of the spline);
//  - s on the side itself, on the two neighbours and next to them, and
//    between; the other sides and h as they are;
//  - a side that turns by more than 170 degrees: s rises along it where the
//    blended s does not;
//  - smoothness where the confocal parameter leaves [0, 1];
//  - with a re-parameterization, calibrations given and not given, a
//    perimeter that runs the other way, and in SurfGBS on the examples;
//  - the factor from the formula instead of the spline (Calibration::Direct),
//    and its three ways on beyond the ends.
//
// Run from the tests directory (the examples are read as ../examples/...).

#include "libcdgbs/SimpleDomain.hpp"
#include "libcdgbs/SurfGBS.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

namespace {

using libcdgbs::SimpleDomain;
using libcdgbs::SimpleDomainGiven;
using libcdgbs::simplifyDomain;
using libcdgbs::SurfGBS;
using Vec3 = SimpleDomain::Vec3;
using Loop = SimpleDomain::Loop;
using Params = std::vector<std::vector<double> >;
using Side = SimpleDomain::SideParameter;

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

// ---- Domains given by their curves ------------------------------------------

struct Curve {
    bool parabola;
    Vec3 a, b, c;   // a straight side: from a to c
};

Vec3 at(const Curve& curve, double t) {
    if (!curve.parabola) { return (1 - t) * curve.a + t * curve.c; }
    return (1 - t) * (1 - t) * curve.a + 2 * t * (1 - t) * curve.b + t * t * curve.c;
}

Curve line(double x0, double y0, double x1, double y1) { return {false, Vec3(x0, y0, 0), Vec3((x0 + x1) / 2, (y0 + y1) / 2, 0), Vec3(x1, y1, 0)}; }
Curve arc(double x0, double y0, double xm, double ym, double x1, double y1) { return {true, Vec3(x0, y0, 0), Vec3(xm, ym, 0), Vec3(x1, y1, 0)}; }

// The simplified domain with these sides (`mirror`: reflected in the x axis, so that it runs the other way).
bool domainOf(std::vector<Curve> curves, SimpleDomain& shape, bool mirror = false) {
    if (mirror) {
        for (Curve& curve : curves) {
            for (Vec3* p : {&curve.a, &curve.b, &curve.c}) { (*p)[1] = -(*p)[1]; }
        }
    }
    std::vector<Loop> loops(1);
    SimpleDomainGiven given;
    for (const Curve& curve : curves) {
        auto& edge = loops[0].emplace_back();
        for (int k = 0; k <= 24; ++k) { edge.push_back(at(curve, k / 24.0)); }
        given.sides.push_back({curve.parabola, {curve.a, curve.b, curve.c}});
    }
    std::string why;
    const bool fine = simplifyDomain(loops, given, shape, SimpleDomain::Options(), &why);
    if (!fine) { std::cerr << "no domain: " << why << std::endl; }
    return fine;
}

// A square, 10 wide, with a notch from its right side: side 2 is a parabola from (10, 4) to (10, 6) with its tip at
// (3, 5), which turns by 172 degrees.  Sides: 0 bottom, 1 and 3 the right side below and above the notch, 4 top, 5 left.
std::vector<Curve> notched() {
    return {line(0, 0, 10, 0), line(10, 0, 10, 4), arc(10, 4, -4, 5, 10, 6), line(10, 6, 10, 10), line(10, 10, 0, 10), line(0, 10, 0, 0)};
}
// A quadrilateral with a mildly curved side that bulges in (side 2, the top; it turns by about 64 degrees), whose
// neighbours lean away from it (the corners at its ends are of 106 degrees), and a side that bulges out (side 0, a
// reversed parabola).
std::vector<Curve> leaning() {
    return {arc(-12, 0, 5, -1.5, 22, 0), line(22, 0, 13, 8), arc(13, 8, 5, 3, -3, 8), line(-3, 8, -12, 0)};
}

const std::vector<SimpleDomain::HWidth> kNoWidths;

SimpleDomain::ParameterOptions optionsFor(Side side) {
    SimpleDomain::ParameterOptions options;
    options.side_parameter = side;
    return options;
}

bool inside(const std::vector<Curve>& curves, const Vec3& p) {
    // By the winding of the sampled perimeter.
    double angle = 0;
    for (const Curve& curve : curves) {
        for (int k = 0; k < 48; ++k) {
            const Vec3 u = at(curve, k / 48.0) - p, v = at(curve, (k + 1) / 48.0) - p;
            angle += std::atan2(u[0] * v[1] - u[1] * v[0], u.dot(v));
        }
    }
    return std::abs(angle) > 3.0;
}

// ---- The tests --------------------------------------------------------------

void testDefaults() {
    check(SimpleDomain::ParameterOptions().side_parameter == Side::Blended, "the blended s is the default as before");
    check(SurfGBS::InputParams().implicit_side_parameter == Side::Blended, "... and in SurfGBS");
    // The levelling off: the parameter itself within [0, 1], an eighth beyond at most, and smooth at the ends.
    using Calibration = SimpleDomain::SideCalibration;
    for (const double t : {0.0, 0.3, 1.0}) { check(Calibration::level(t) == t, "level: the parameter itself on the side"); }
    checkNear(Calibration::level(-0.25), -0.125, 1e-15, "level: an eighth beyond the start");
    checkNear(Calibration::level(-7.0), -0.125, 1e-15, "level: ... and no farther");
    checkNear(Calibration::level(1.25), 1.125, 1e-15, "level: an eighth beyond the end");
    checkNear(Calibration::level(40.0), 1.125, 1e-15, "level: ... and no farther");
    for (const double end : {0.0, 1.0, -0.25, 1.25}) {
        // (First and second differences across the end, against those of what is on either side.)
        const double step = 1e-4;
        const double before = (Calibration::level(end) - Calibration::level(end - step)) / step, after = (Calibration::level(end + step) - Calibration::level(end)) / step;
        checkNear(before, after, 1e-6, "level: no bend at " + std::to_string(end));
        const double second = (Calibration::level(end + step) - 2 * Calibration::level(end) + Calibration::level(end - step)) / (step * step);
        checkNear(second, 0.0, 2e-3, "level: no jump of the curvature at " + std::to_string(end));
    }
    for (int k = -100; k < 200; ++k) {
        check(Calibration::level((k + 1) / 100.0) >= Calibration::level(k / 100.0), "level: it rises");
    }
}

void testCalibrations() {
    for (const bool mirror : {false, true}) {
        const std::string way = mirror ? "clockwise" : "counter-clockwise";
        SimpleDomain notch, lean;
        check(domainOf(notched(), notch, mirror) && domainOf(leaning(), lean, mirror), way + ": the domains");
        if (notch.sides.size() != 6 || lean.sides.size() != 4) { continue; }
        for (const SimpleDomain::Distance distance : {SimpleDomain::Distance::Radial, SimpleDomain::Distance::Algebraic, SimpleDomain::Distance::Euclidean}) {
            SimpleDomain::ParameterOptions options = optionsFor(Side::Calibrated);
            options.distance = distance;
            const std::string with = way + ", distance " + std::to_string(int(distance));
            const auto of_notch = notch.sideCalibrations(options), of_lean = lean.sideCalibrations(options);
            check(of_notch.size() == 6 && of_lean.size() == 4, with + ": one per side");
            if (of_notch.size() != 6 || of_lean.size() != 4) { continue; }
            // Only the parabolas that bulge into the domain.
            for (std::size_t i = 0; i < 6; ++i) { check(of_notch[i].applied == (i == 2), with + ": the notch alone is calibrated (side " + std::to_string(i) + ")"); }
            check(lean.sides[0].reversed(lean.perimeter_inward) && !lean.sides[2].reversed(lean.perimeter_inward), with + ": which parabola is reversed");
            for (std::size_t i = 0; i < 4; ++i) { check(of_lean[i].applied == (i == 2), with + ": the side that bulges in alone (side " + std::to_string(i) + ")"); }
            for (const auto* calibration : {&of_notch[2], &of_lean[2]}) {
                check(calibration->values.size() == 65 && calibration->second.size() == 65, with + ": 65 values");
                check(calibration->residual < 2e-3, with + ": what the spline leaves is small: " + std::to_string(calibration->residual));
                if (calibration->values.size() != 65) { continue; }
                // The spline goes through its values, and beyond the ends it carries on without a bend.
                for (std::size_t k = 0; k <= 64; ++k) { checkNear(calibration->eval(k / 64.0), calibration->values[k], 1e-12, with + ": through its values"); }
                for (const double end : {0.0, 1.0}) {
                    const double step = 1e-5;
                    const double before = (calibration->eval(end) - calibration->eval(end - step)) / step, after = (calibration->eval(end + step) - calibration->eval(end)) / step;
                    checkNear(before, after, 1e-3 * (1 + std::abs(before)), with + ": carried on beyond the end");
                }
            }
            for (const auto& none : {of_notch[0], of_lean[0], of_lean[1]}) {
                check(none.values.empty() && none.second.empty() && none.eval(0.4) == 0.0, with + ": nothing for the others");
            }
        }
    }
}

// s of side `i` at p; h of every side into `h` if given.
double sAt(const SimpleDomain& shape, const SimpleDomain::ParameterOptions& options, const Vec3& p, std::size_t i, const SimpleDomain::On* on = nullptr,
           std::vector<double>* h = nullptr, std::vector<double>* all = nullptr, SimpleDomain::ParameterDetails* details = nullptr) {
    Params s, hh;
    if (!shape.computeParameters(p, kNoWidths, {}, options, s, hh, on, details)) { return std::numeric_limits<double>::quiet_NaN(); }
    if (h) { *h = hh[0]; }
    if (all) { *all = s[0]; }
    return s[0][i];
}

void testValues() {
    for (const bool mirror : {false, true}) {
        const double flip = mirror ? -1.0 : 1.0;
        const auto place = [&](double x, double y) { return Vec3(x, flip * y, 0); };
        for (const int which : {0, 1}) {
            const std::vector<Curve> curves = which == 0 ? notched() : leaning();
            const std::size_t side = 2, n = curves.size();
            SimpleDomain shape;
            if (!domainOf(curves, shape, mirror)) {
                check(false, "values: the domain");
                continue;
            }
            const std::string name = std::string(which == 0 ? "the notch" : "the leaning sides") + (mirror ? ", clockwise" : "");
            SimpleDomain::ParameterOptions calibrated = optionsFor(Side::Calibrated), blended = optionsFor(Side::Blended);
            calibrated.side_calibration = shape.sideCalibrations(calibrated);
            const double residual = calibrated.side_calibration[side].residual;
            // On the side: its parameter -- exactly where the point is known to be on it, within what the spline leaves otherwise.
            double worst = 0;
            for (int k = 1; k < 200; ++k) {
                const double t = k / 200.0;
                const Vec3 q = shape.sides[side].eval(t);
                const SimpleDomain::On on{0, side, t};
                check(sAt(shape, calibrated, q, side, &on) == t, name + ": on the side, known to be there, s is the parameter");
                worst = std::max(worst, std::abs(sAt(shape, calibrated, q, side) - t));
            }
            check(worst <= 1.5 * residual + 1e-9, name + ": on the side s is the parameter within the residual: " + std::to_string(worst) + " against " + std::to_string(residual));
            // The blended s is not: that is what the calibration is for.
            double blended_off = 0;
            for (int k = 1; k < 200; ++k) { blended_off = std::max(blended_off, std::abs(sAt(shape, blended, shape.sides[side].eval(k / 200.0), side) - k / 200.0)); }
            check(blended_off > 20 * worst && blended_off > 0.01, name + ": ... which the blended s is not: " + std::to_string(blended_off));
            // On the neighbours 0 and 1, and next to them a slope: 1 - s (or s) in proportion to the distance.
            for (const std::size_t neighbour : {side - 1, side + 1}) {
                for (const double u : {0.2, 0.5, 0.8}) {
                    const Vec3 q = shape.sides[neighbour].eval(u);
                    const SimpleDomain::On on{0, neighbour, u};
                    const double wanted = neighbour < side ? 0.0 : 1.0;
                    check(sAt(shape, calibrated, q, side, &on) == wanted, name + ": 0 and 1 on the neighbours");
                    // (Into the domain: to the left of the side, or to the right in the mirror.)
                    const Vec3 along = (shape.sides[neighbour].eval(u + 1e-4) - shape.sides[neighbour].eval(u - 1e-4)).normalized();
                    const Vec3 inward(-flip * along[1], flip * along[0], 0);
                    const double near1 = std::abs(sAt(shape, calibrated, q + 1e-3 * inward, side) - wanted), near2 = std::abs(sAt(shape, calibrated, q + 2e-3 * inward, side) - wanted);
                    check(near1 > 1e-6 && near2 / near1 > 1.9 && near2 / near1 < 2.1, name + ": reached with a slope (" + std::to_string(near1) + ", " + std::to_string(near2) + ")");
                }
            }
            // Inside: strictly between 0 and 1; h and the s of the other sides as with the blended s; the details.
            int points = 0;
            for (int ix = -50; ix < 90; ++ix) {
                for (int iy = -6; iy < 44; ++iy) {
                    const Vec3 p = place(0.25 * ix + 0.11, 0.25 * iy + 0.07);
                    Vec3 back = p;
                    back[1] *= flip;
                    if (!inside(curves, back)) { continue; }
                    std::vector<double> h1, h0, s1, s0;
                    SimpleDomain::ParameterDetails details;
                    const double s = sAt(shape, calibrated, p, side, nullptr, &h1, &s1, &details), s_blended = sAt(shape, blended, p, side, nullptr, &h0, &s0);
                    // (Where the distances themselves are not defined there is no s of either kind.)
                    if (!std::isfinite(s_blended)) { continue; }
                    if (!std::isfinite(s)) {
                        check(false, name + ": defined wherever the blended s is");
                        continue;
                    }
                    ++points;
                    // (A point of the grid can be on a neighbour, within rounding: 0 or 1 there.)
                    const bool on_neighbour = details.distance.size() == n && (details.distance[side - 1] < 1e-9 || details.distance[side + 1] < 1e-9);
                    check(on_neighbour ? s >= 0 && s <= 1 : s > 0 && s < 1, name + ": strictly between 0 and 1 inside");
                    check(h1 == h0, name + ": h is not touched");
                    for (std::size_t j = 0; j < n; ++j) {
                        if (j != side) { check(s1[j] == s0[j], name + ": the other sides keep the blended s"); }
                    }
                    check(details.foot.size() == n && details.foot_weight.size() == n && details.foot_weight[side] > 0, name + ": the details have the factor");
                    if (details.foot.size() == n) {
                        // The formula, from the distances and the factor of the details.
                        const double c = details.foot_weight[side], before = details.distance[side - 1], after = details.distance[side + 1];
                        checkNear(s, c * before / (c * before + after), 1e-12, name + ": the formula");
                        checkNear(std::log(c), calibrated.side_calibration[side].eval(SimpleDomain::SideCalibration::level(details.foot[side])), 1e-9, name + ": the factor at the levelled parameter");
                        for (std::size_t j = 0; j < n; ++j) {
                            if (j != side) { check(details.foot[j] == 0 && details.foot_weight[j] == 0, name + ": nothing in the details for the other sides"); }
                        }
                    }
                    // The same without the calibrations given.
                    if (points % 37 == 0) { checkNear(sAt(shape, optionsFor(Side::Calibrated), p, side), s, 1e-13, name + ": the same when the calibrations are made on the way"); }
                }
            }
            check(points > 200, name + ": points inside (" + std::to_string(points) + ")");
            // Calibrations that do not belong to the domain: refused.
            SimpleDomain::ParameterOptions wrong = calibrated;
            wrong.side_calibration.pop_back();
            Params s, h;
            check(!shape.computeParameters(place(1, 1), kNoWidths, {}, wrong, s, h), name + ": calibrations of another number of sides are refused");
        }
    }
}

// The notch turns by 172 degrees: along a curve beside it the calibrated s rises all the way and stays near the
// parameter of the side, which the blended one is far from.
void testDeepSide() {
    SimpleDomain shape;
    if (!domainOf(notched(), shape)) {
        check(false, "deep side: the domain");
        return;
    }
    SimpleDomain::ParameterOptions calibrated = optionsFor(Side::Calibrated), blended = optionsFor(Side::Blended);
    calibrated.side_calibration = shape.sideCalibrations(calibrated);
    for (const double offset : {0.05, 0.2, 0.5}) {
        int falls = 0;
        double before = -1, least_step = 1, worst = 0, blended_worst = 0;
        for (int k = 4; k <= 196; ++k) {
            const double t = k / 200.0;
            const Vec3 q = shape.sides[2].eval(t), along = (shape.sides[2].eval(t + 1e-5) - shape.sides[2].eval(t - 1e-5)).normalized();
            const Vec3 p = q + offset * Vec3(-along[1], along[0], 0);   // to the left of the side: into the domain
            const double s = sAt(shape, calibrated, p, 2), b = sAt(shape, blended, p, 2);
            if (before >= 0) {
                if (s <= before) { ++falls; }
                least_step = std::min(least_step, s - before);
            }
            before = s;
            worst = std::max(worst, std::abs(s - t));
            blended_worst = std::max(blended_worst, std::abs(b - t));
        }
        const std::string at_offset = "deep side, " + std::to_string(offset) + " off it";
        check(falls == 0 && least_step > 0, at_offset + ": the calibrated s rises all along (" + std::to_string(falls) + " falls)");
        check(worst < 0.1, at_offset + ": and stays near the parameter of the side: " + std::to_string(worst));
        check(blended_worst > 2 * worst && blended_worst > 0.15, at_offset + ": the blended s does not: " + std::to_string(blended_worst));
    }
}

// Where the neighbours lean away from the side, the confocal parameter leaves [0, 1] inside the domain: s is
// twice continuously differentiable across the parabolas where it does.
void testSmoothness() {
    SimpleDomain shape;
    if (!domainOf(leaning(), shape)) {
        check(false, "smoothness: the domain");
        return;
    }
    SimpleDomain::ParameterOptions calibrated = optionsFor(Side::Calibrated);
    calibrated.side_calibration = shape.sideCalibrations(calibrated);
    // Along a line under the side, which the lines tau = 0 and tau = 1 cross.
    const auto point = [](double x) { return Vec3(x, 6.5, 0); };
    const auto tau = [&](double x) {
        SimpleDomain::ParameterDetails details;
        sAt(shape, calibrated, point(x), 2, nullptr, nullptr, nullptr, &details);
        return details.foot[2];
    };
    // (Side 2 runs from right to left: tau falls with x.)
    check(tau(14.3) < 0 && tau(9.0) > 0 && tau(-4.3) > 1 && tau(1.0) < 1, "smoothness: tau leaves [0, 1] on the line: " + std::to_string(tau(14.3)) + ", " + std::to_string(tau(-4.3)));
    int places = 0;
    for (const double wanted : {0.0, 1.0, -0.25, 1.25}) {
        // Where tau has this value (by bisection), if it has on the line.
        double lo = wanted < 0.5 ? 9.0 : -4.5, hi = wanted < 0.5 ? 14.5 : 1.0;
        if ((tau(lo) - wanted) * (tau(hi) - wanted) > 0) { continue; }
        ++places;
        for (int k = 0; k < 60; ++k) {
            const double mid = (lo + hi) / 2;
            ((tau(mid) - wanted) * (tau(lo) - wanted) > 0 ? lo : hi) = mid;
        }
        const double x = (lo + hi) / 2;
        // The second difference on either side of the place, at two steps: with a jump of the first derivative
        // there it would grow as the step shrinks; with one of the second, the two sides would differ.
        const auto second = [&](double at, double step) {
            return (sAt(shape, calibrated, point(at + step), 2) - 2 * sAt(shape, calibrated, point(at), 2) + sAt(shape, calibrated, point(at - step), 2)) / (step * step);
        };
        const double across_coarse = second(x, 1e-2), across_fine = second(x, 1e-3);
        const double left = second(x - 2e-2, 1e-2), right = second(x + 2e-2, 1e-2);
        const double scale = 1e-3 + std::abs(left) + std::abs(right);
        check(std::abs(across_fine) < 3 * scale && std::abs(across_fine - across_coarse) < 0.5 * scale,
              "smoothness: no bend of s where tau is " + std::to_string(wanted) + ": " + std::to_string(across_coarse) + ", " + std::to_string(across_fine));
        check(std::abs(left - right) < 0.5 * scale, "smoothness: no jump of its second derivative there: " + std::to_string(left) + ", " + std::to_string(right));
    }
    check(places >= 2, "smoothness: the line crosses tau = 0 and tau = 1 (" + std::to_string(places) + " places looked at)");
}

// The re-parameterization applies as to any s: on a calibrated side it brings the parameter of the side to what is wanted.
void testReparameterized() {
    SimpleDomain shape;
    if (!domainOf(notched(), shape)) {
        check(false, "re-parameterized: the domain");
        return;
    }
    SimpleDomain::ParameterOptions options = optionsFor(Side::Calibrated);
    options.reparameterization = SimpleDomain::Reparameterization::ArcLength;
    const auto splines = shape.sideSplines(options);
    check(splines.size() == 6 && splines[2].applied, "re-parameterized: the notch has its function");
    if (splines.size() != 6) { return; }
    options.side_spline = splines;
    options.side_calibration = shape.sideCalibrations(options);
    double worst = 0, plain_off = 0;
    for (int k = 1; k < 100; ++k) {
        const double t = k / 100.0;
        const Vec3 q = shape.sides[2].eval(t);
        worst = std::max(worst, std::abs(sAt(shape, options, q, 2) - shape.sides[2].arcFraction(t)));
        plain_off = std::max(plain_off, std::abs(t - shape.sides[2].arcFraction(t)));
    }
    check(worst < 0.01, "re-parameterized: on the side s is the arc length: off by " + std::to_string(worst));
    check(plain_off > 0.1, "re-parameterized: ... which the parameter of this parabola is far from: " + std::to_string(plain_off));
    // With the blended s the same side has no such function: its s does not rise along the side.
    SimpleDomain::ParameterOptions blended = optionsFor(Side::Blended);
    blended.reparameterization = SimpleDomain::Reparameterization::ArcLength;
    const auto of_blended = shape.sideSplines(blended);
    check(of_blended.size() == 6 && !of_blended[2].applied, "re-parameterized: the blended s of the notch cannot be re-parameterized");
}

bool build(SurfGBS& surf, const std::string& example, const SurfGBS::InputParams& params) {
    std::ostringstream quiet;
    std::streambuf* const err = std::cerr.rdbuf(quiet.rdbuf());
    std::streambuf* const out = std::cout.rdbuf(quiet.rdbuf());
    const bool built = surf.readMGBS("../examples/" + example, params) && surf.compute_domain_boundary() && surf.compute_domain_mesh() &&
                       surf.compute_local_parameters() && surf.compute_blend_functions() && surf.evaluate_mesh(surf.meshSurface, true, SurfGBS::GBS);
    std::cerr.rdbuf(err);
    std::cout.rdbuf(out);
    return built;
}

void testExamples() {
    for (const char* example : {"pd-pocket.mgbs", "patch-1.mgbs", "VShape_hole.mgbs"}) {
        SurfGBS::InputParams params;
        params.target_length = 6.0;
        params.simple_domain = true;
        params.implicit_parameters = true;
        SurfGBS blended, calibrated;
        const bool first = build(blended, example, params);
        params.implicit_side_parameter = Side::Calibrated;
        const bool second = build(calibrated, example, params);
        const std::string name = example;
        check(first && second && blended.implicit_parameters_applied && calibrated.implicit_parameters_applied, name + ": built with both");
        if (!first || !second || !calibrated.implicit_parameters_applied) { continue; }
        const SimpleDomain& shape = calibrated.simple_domain_shape;
        const auto options = calibrated.implicit_parameter_options();
        check(options.side_parameter == Side::Calibrated && options.side_calibration.size() == shape.sides.size(), name + ": the options have the calibrations");
        if (options.side_calibration.size() != shape.sides.size()) { continue; }
        std::size_t taken = 0;
        for (std::size_t i = 0; i < shape.sides.size(); ++i) {
            const bool bulges_in = shape.sides[i].parabola && !shape.sides[i].reversed(shape.perimeter_inward);
            check(options.side_calibration[i].applied == bulges_in, name + ": the parabolas that bulge in are calibrated (side " + std::to_string(i) + ")");
            if (options.side_calibration[i].applied) {
                ++taken;
                check(options.side_calibration[i].residual < 5e-3, name + ": side " + std::to_string(i) + ": what the spline leaves: " + std::to_string(options.side_calibration[i].residual));
            }
        }
        std::cout << name << ": " << taken << " of " << shape.sides.size() << " sides calibrated" << std::endl;
        // The parameters of the vertices: in [0, 1]; the calibrated sides differ, the others and every h do not.
        bool in_range = true, others_same = true, differs = false, h_same = true;
        for (std::size_t v = 0; v < calibrated.s_coords.size(); ++v) {
            for (std::size_t i = 0; i < shape.sides.size(); ++i) {
                const double s = calibrated.s_coords[v][0][i];
                in_range = in_range && s >= 0 && s <= 1;
                h_same = h_same && calibrated.h_coords[v][0][i] == blended.h_coords[v][0][i];
                if (options.side_calibration[i].applied) { differs = differs || s != blended.s_coords[v][0][i]; }
                else { others_same = others_same && s == blended.s_coords[v][0][i]; }
            }
        }
        check(in_range, name + ": s in [0, 1] at every vertex");
        check(h_same, name + ": h as with the blended s");
        check(others_same, name + ": the other sides keep the blended s");
        check(differs == (taken > 0), name + ": the calibrated sides have another s");
        // On the boundary samples of a calibrated side s is the parameter of its curve at the sample.
        for (std::size_t i = 0; i < shape.sides.size(); ++i) {
            if (!options.side_calibration[i].applied) { continue; }
            const auto& vertices = calibrated.domain_boundary_vertices[0][i];
            double off = 0;
            for (std::size_t k = 0; k < vertices.size(); ++k) {
                off = std::max(off, std::abs(calibrated.s_coords[std::size_t(vertices[k].idx())][0][i] - shape.sampleParameter(i, k, vertices.size() - 1)));
            }
            checkNear(off, 0.0, 1e-12, name + ": side " + std::to_string(i) + ": s at its samples is the parameter of the side");
        }
        // The patch is one, and finite.
        bool finite = calibrated.meshSurface.n_vertices() == blended.meshSurface.n_vertices() && calibrated.meshSurface.n_vertices() > 0;
        for (const auto v : calibrated.meshSurface.vertices()) {
            const auto p = calibrated.meshSurface.point(v);
            finite = finite && std::isfinite(p[0]) && std::isfinite(p[1]) && std::isfinite(p[2]);
        }
        check(finite, name + ": the patch is evaluated");
    }
}

// Calibration::Direct: the factor from the formula at every point, and how it goes on beyond the ends.
void testDirect() {
    using Form = SimpleDomain::Calibration;
    using Ends = SimpleDomain::CalibrationEnds;
    check(SimpleDomain::ParameterOptions().calibration == Form::Spline && SimpleDomain::ParameterOptions().calibration_ends == Ends::Quadratic,
          "direct: the spline is the default, and the quadratic ends");
    check(SurfGBS::InputParams().implicit_calibration == Form::Spline && SurfGBS::InputParams().implicit_calibration_ends == Ends::Quadratic, "... and in SurfGBS");
    for (const bool lean : {false, true}) {
        const std::vector<Curve> curves = lean ? leaning() : notched();
        const std::string name = lean ? "direct, leaning: " : "direct, notched: ";
        SimpleDomain shape;
        if (!domainOf(curves, shape)) {
            check(false, name + "the domain");
            continue;
        }
        const std::size_t side = 2;
        SimpleDomain::ParameterOptions spline = optionsFor(Side::Calibrated);
        spline.side_calibration = shape.sideCalibrations(spline);
        SimpleDomain::ParameterOptions direct = spline;
        direct.calibration = Form::Direct;
        const auto& calibration = spline.side_calibration[side];
        check(calibration.applied, name + "side 2 is calibrated");
        if (!calibration.applied) { continue; }
        // The values at the ends are those of the spline there; and with the slope and the second derivative they
        // give the formula's log c a little inside the side (a point next to the side, where tau is its parameter).
        checkNear(calibration.start[0], calibration.eval(0.0), 1e-9, name + "log c at the start");
        checkNear(calibration.end[0], calibration.eval(1.0), 1e-9, name + "log c at the end");
        for (const double step : {2e-4, 5e-4}) {
            for (const bool at_end : {false, true}) {
                const double t = at_end ? 1 - step : step;
                const Vec3 q = shape.sides[side].eval(t), ahead = shape.sides[side].eval(t + 1e-5);
                Vec3 normal(-(ahead - q)[1], (ahead - q)[0], 0);
                normal.normalize();
                Vec3 p = q + 1e-8 * normal;
                if (!inside(curves, q + 1e-3 * normal)) { p = q - 1e-8 * normal; }
                SimpleDomain::ParameterDetails details;
                sAt(shape, direct, p, side, nullptr, nullptr, nullptr, &details);
                const std::array<double, 3>& f = at_end ? calibration.end : calibration.start;
                const double x = at_end ? -step : step;
                checkNear(std::log(details.foot_weight[side]), f[0] + f[1] * x + 0.5 * f[2] * x * x, 2e-5,
                          name + "the Taylor polynomial at " + (at_end ? "the end" : "the start") + ", " + std::to_string(step) + " inside");
            }
        }
        // Over the domain: where tau is on the side, the spline's s to within what the spline leaves; in (0, 1); the
        // other sides and h as they are.
        double gap = 0, beyond_gap = 0;
        int inside_count = 0, beyond_count = 0;
        bool in_range = true, rest_same = true;
        for (int j = 0; j < 60; ++j) {
            for (int i = 0; i < 60; ++i) {
                const Vec3 p(-12 + 34 * (i + 0.5) / 60, 0 + 10 * (j + 0.5) / 60, 0);
                if (!inside(curves, p)) { continue; }
                Params s0, h0, s1, h1;
                SimpleDomain::ParameterDetails details;
                if (!shape.computeParameters(p, kNoWidths, {}, spline, s0, h0, nullptr, &details) || !shape.computeParameters(p, kNoWidths, {}, direct, s1, h1)) {
                    check(false, name + "the parameters at a point");
                    continue;
                }
                const double tau = details.foot[side];
                in_range = in_range && s1[0][side] > 0 && s1[0][side] < 1;
                for (std::size_t k = 0; k < shape.sides.size(); ++k) {
                    rest_same = rest_same && h0[0][k] == h1[0][k] && (k == side || shape.sides[k].parabola || s0[0][k] == s1[0][k]);
                }
                if (tau >= 0 && tau <= 1) {
                    ++inside_count;
                    gap = std::max(gap, std::abs(s1[0][side] - s0[0][side]));
                } else {
                    ++beyond_count;
                    beyond_gap = std::max(beyond_gap, std::abs(s1[0][side] - s0[0][side]));
                }
            }
        }
        check(inside_count > 100, name + "points with tau on the side");
        checkNear(gap, 0.0, 1e-4, name + "the spline's s where tau is on the side");
        check(in_range, name + "s strictly between 0 and 1");
        check(rest_same, name + "h and the straight sides as they are");
        if (lean) {
            check(beyond_count > 20, name + "points beyond the ends (" + std::to_string(beyond_count) + ")");
            checkNear(beyond_gap, 0.0, 0.05, name + "close to the spline's s beyond the ends too");
        }
        // Next to the side s is the parameter of the side, closer than the spline brings it.
        double off = 0;
        for (int k = 1; k < 40; ++k) {
            const double t = k / 40.0;
            const Vec3 q = shape.sides[side].eval(t), ahead = shape.sides[side].eval(t + 1e-5);
            Vec3 normal(-(ahead - q)[1], (ahead - q)[0], 0);
            normal.normalize();
            Vec3 p = q + 1e-7 * normal;
            if (!inside(curves, q + 1e-3 * normal)) { p = q - 1e-7 * normal; }
            off = std::max(off, std::abs(sAt(shape, direct, p, side) - t));
        }
        checkNear(off, 0.0, 2e-6, name + "next to the side s is its parameter");
    }
    // Across the lines tau = 0 and tau = 1 (the leaning domain, along the line of testSmoothness): clamped ends bend s
    // there, linear ones do not, quadratic ones leave the second derivative without a jump.
    SimpleDomain shape;
    if (!domainOf(leaning(), shape)) { return; }
    SimpleDomain::ParameterOptions options = optionsFor(Side::Calibrated);
    options.side_calibration = shape.sideCalibrations(options);
    options.calibration = Form::Direct;
    const auto point = [](double x) { return Vec3(x, 6.5, 0); };
    const auto tau = [&](double x) {
        SimpleDomain::ParameterDetails details;
        sAt(shape, options, point(x), 2, nullptr, nullptr, nullptr, &details);
        return details.foot[2];
    };
    int places = 0;
    for (const double wanted : {0.0, 1.0}) {
        double lo = wanted < 0.5 ? 9.0 : -4.5, hi = wanted < 0.5 ? 14.5 : 1.0;
        if ((tau(lo) - wanted) * (tau(hi) - wanted) > 0) { continue; }
        ++places;
        for (int k = 0; k < 60; ++k) {
            const double mid = (lo + hi) / 2;
            ((tau(mid) - wanted) * (tau(lo) - wanted) > 0 ? lo : hi) = mid;
        }
        const double x = (lo + hi) / 2;
        const double slope_of_log_c = wanted < 0.5 ? options.side_calibration[2].start[1] : options.side_calibration[2].end[1];
        for (const Ends ends : {Ends::Clamped, Ends::Linear, Ends::Quadratic}) {
            options.calibration_ends = ends;
            const std::string name = std::string("direct, ") + (ends == Ends::Clamped ? "clamped" : ends == Ends::Linear ? "linear" : "quadratic") + " ends, tau " + std::to_string(wanted) + ": ";
            const auto value = [&](double at) { return sAt(shape, options, point(at), 2); };
            const double step = 1e-3;
            // (No jump of the value: the two one-sided limits by extrapolation.)
            checkNear(2 * value(x - step) - value(x - 2 * step), 2 * value(x + step) - value(x + 2 * step), 1e-5, name + "s is continuous");
            const double before = (value(x - step) - value(x - 2 * step)) / step, after = (value(x + 2 * step) - value(x + step)) / step;
            const double second_left = (value(x - 1e-2) - 2 * value(x - 2e-2) + value(x - 3e-2)) / 1e-4, second_right = (value(x + 3e-2) - 2 * value(x + 2e-2) + value(x + 1e-2)) / 1e-4;
            // (What the second derivative alone changes the slope by over the three steps between the two.)
            const double drift = 3 * step * (std::abs(second_left) + std::abs(second_right));
            if (ends == Ends::Clamped) {
                if (std::abs(slope_of_log_c) > 0.05) { check(std::abs(after - before) > 10 * drift + 1e-6, name + "the slope of s jumps: " + std::to_string(before) + ", " + std::to_string(after)); }
            } else {
                checkNear(after, before, 2 * drift + 1e-6, name + "the slope of s does not jump");
            }
            if (ends == Ends::Quadratic) {
                const double scale = 1e-3 + std::abs(second_left) + std::abs(second_right);
                check(std::abs(second_left - second_right) < 0.5 * scale, name + "no jump of the second derivative: " + std::to_string(second_left) + ", " + std::to_string(second_right));
            }
        }
    }
    check(places == 2, "direct: the line crosses tau = 0 and tau = 1");
    // In SurfGBS: the patch with the formula is next to the one with the spline.
    for (const char* example : {"pd-pocket.mgbs", "VShape_hole.mgbs"}) {
        SurfGBS::InputParams params;
        params.target_length = 6.0;
        params.simple_domain = true;
        params.implicit_parameters = true;
        params.implicit_side_parameter = Side::Calibrated;
        SurfGBS spline, direct;
        const bool first = build(spline, example, params);
        params.implicit_calibration = Form::Direct;
        const bool second = build(direct, example, params);
        const std::string name = std::string(example) + ", direct: ";
        check(first && second && direct.implicit_parameters_applied, name + "built");
        if (!first || !second || !direct.implicit_parameters_applied) { continue; }
        check(direct.implicit_parameter_options().calibration == Form::Direct, name + "the options say so");
        double gap = 0;
        bool h_same = true;
        for (std::size_t v = 0; v < direct.s_coords.size(); ++v) {
            for (std::size_t i = 0; i < direct.s_coords[v][0].size(); ++i) {
                gap = std::max(gap, std::abs(direct.s_coords[v][0][i] - spline.s_coords[v][0][i]));
                h_same = h_same && direct.h_coords[v][0][i] == spline.h_coords[v][0][i];
            }
        }
        check(h_same, name + "h as with the spline");
        checkNear(gap, 0.0, 0.02, name + "s next to the spline's");
        std::cout << name << "s differs from the spline's by at most " << gap << std::endl;
    }
}

}  // namespace

int main() {
    testDefaults();
    testCalibrations();
    testValues();
    testDeepSide();
    testSmoothness();
    testReparameterized();
    testExamples();
    testDirect();
    if (failures) {
        std::cerr << failures << " check(s) failed" << std::endl;
        return 1;
    }
    std::cout << "calibrated s: all checks passed" << std::endl;
    return 0;
}
