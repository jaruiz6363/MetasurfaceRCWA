// The shapes beyond rectangles along the axes and circles: rectangles at an angle, ellipses,
// polygons, and shapes nested inside others. Each check compares two descriptions of the same
// structure, or one structure with its image under a symmetry, so it needs no reference data.
// Their agreement with S4 is check `shapes_s4`.
//
// 1. The same shape described two ways, Laurent's rule (where the Fourier coefficients alone
//    decide the result): a rectangle turned by 180 degrees, or by 90 with its widths swapped,
//    against the rectangle; the rectangle as a polygon; a circle as an ellipse of equal axes; a
//    circle with a circle of the same material inside it, against the circle alone.
// 2. A turn of the whole problem by 90 degrees about z, normal-vector rule: on a square lattice, a
//    fin at 30 degrees lit with x polarization and the fin at 120 degrees lit with y polarization
//    are the same problem turned, so each order (m, n) of the first carries the power of order
//    (-n, m) of the second. Likewise a triangle turned by 90 degrees.
// 3. Energy: lossless layers of every kind, nested ones included, at conical incidence conserve
//    power, normal-vector rule.
// 4. Mirror symmetry: a symmetric layer of the new shapes solved with symmetry against the full
//    solve; a fin at 30 degrees, which has no mirror the cell shares, gives the same either way.
// 5. Shapes that overlap other than by nesting, and a polygon of two corners, are refused.
#include "rcwa/rcwa.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <map>
#include <stdexcept>
#include <string>
#include <utility>

namespace {

using rcwa::cd;
using rcwa::eps_from_nk;
using rcwa::Shape;

int failures = 0;

void report(const char* what, double worst, double tol) {
    const bool ok = worst <= tol;
    failures += !ok;
    std::printf("%-74s %.1e  %s\n", what, worst, ok ? "ok" : "FAIL");
}

// A square lattice of one patterned layer on glass, light from the air.
rcwa::Stack cell(const std::vector<Shape>& shapes, double period = 400, double period_y = 400) {
    rcwa::Stack s{period, 1.0, eps_from_nk(1.46), {}};
    s.period_y = period_y;
    s.layers.push_back({500, 1.0, {}, shapes});
    return s;
}

// The worst difference in any order's R or T, and in its complex amplitudes.
double difference(const rcwa::Result& a, const rcwa::Result& b) {
    double worst = a.orders.size() == b.orders.size() ? 0.0 : INFINITY;
    for (size_t i = 0; i < a.orders.size() && i < b.orders.size(); ++i) {
        const rcwa::Order &x = a.orders[i], &y = b.orders[i];
        if (x.m != y.m || x.n != y.n) return INFINITY;
        for (double e : {x.R - y.R, x.T - y.T, std::abs(x.rs - y.rs), std::abs(x.rp - y.rp), std::abs(x.ts - y.ts),
                         std::abs(x.tp - y.tp)})
            worst = std::max(worst, std::abs(e));
    }
    return worst;
}

const rcwa::Incidence kIncidences[] = {{633, 0, 0, 1.0, 0.0}, {633, 25, 0, 0.0, 1.0}, {633, 30, 40, 0.6, cd(0, 0.8)}};

double same_structure(const rcwa::Stack& a, const rcwa::Stack& b, const rcwa::Options& o) {
    double worst = 0;
    for (const rcwa::Incidence& in : kIncidences) worst = std::max(worst, difference(rcwa::solve(a, in, o), rcwa::solve(b, in, o)));
    return worst;
}

// Power by order, for the turn check.
std::map<std::pair<int, int>, std::pair<double, double>> powers(const rcwa::Result& r) {
    std::map<std::pair<int, int>, std::pair<double, double>> p;
    for (const rcwa::Order& o : r.orders) p[{o.m, o.n}] = {o.R, o.T};
    return p;
}

double turned(const rcwa::Stack& a, const rcwa::Stack& b, const rcwa::Options& o) {
    // x polarization at normal incidence is p (-x in the engine's p); y is s.
    const rcwa::Result ra = rcwa::solve(a, {633, 0, 0, 0.0, 1.0}, o), rb = rcwa::solve(b, {633, 0, 0, 1.0, 0.0}, o);
    const auto pa = powers(ra), pb = powers(rb);
    double worst = 0;
    for (const auto& [mn, rt] : pa) {
        const auto it = pb.find({-mn.second, mn.first});
        if (it == pb.end()) return INFINITY;
        worst = std::max({worst, std::abs(rt.first - it->second.first), std::abs(rt.second - it->second.second)});
    }
    return worst;
}

bool refused(const std::vector<Shape>& shapes) {
    try {
        rcwa::solve(cell(shapes), {633, 0, 0, 1.0, 0.0}, {});
    } catch (const std::invalid_argument&) {
        return true;
    }
    return false;
}

}  // namespace

int main() {
    const cd tio2 = eps_from_nk(2.4), si = eps_from_nk(3.5), lossy = eps_from_nk(2.0, 0.1);
    rcwa::Options laurent;
    laurent.max_order = 5;
    laurent.laurent_only = true;
    laurent.symmetry = false;
    rcwa::Options nv;
    nv.max_order = 5;

    std::printf("1. The same shape two ways (Laurent)\n");
    const Shape bar = Shape::rectangle(180, 210, 250, 90, tio2);
    report("rectangle turned by 180 degrees", same_structure(cell({bar}), cell({Shape::rectangle(180, 210, 250, 90, tio2, 180)}), laurent), 1e-11);
    report("rectangle turned by 90 degrees, widths swapped", same_structure(cell({bar}), cell({Shape::rectangle(180, 210, 90, 250, tio2, 90)}), laurent), 1e-11);
    report("rectangle as a polygon", same_structure(cell({bar}), cell({Shape::polygon({{55, 165}, {305, 165}, {305, 255}, {55, 255}}, tio2)}), laurent), 1e-11);
    report("rectangle as a polygon, clockwise, on a 400 by 300 lattice",
           same_structure(cell({bar}, 400, 300), cell({Shape::polygon({{55, 255}, {305, 255}, {305, 165}, {55, 165}}, tio2)}, 400, 300), laurent), 1e-11);
    report("circle as an ellipse of equal axes, turned, on a 400 by 300 lattice",
           same_structure(cell({Shape::circle(200, 150, 110, si)}, 400, 300), cell({Shape::ellipse(200, 150, 110, 110, si, 33)}, 400, 300), laurent), 1e-11);
    report("ellipse turned by 90 degrees, axes swapped",
           same_structure(cell({Shape::ellipse(200, 200, 150, 60, si, 20)}), cell({Shape::ellipse(200, 200, 60, 150, si, 110)}), laurent), 1e-11);
    report("circle with a circle of the same material inside, against the circle",
           same_structure(cell({Shape::circle(200, 200, 150, si)}), cell({Shape::circle(200, 200, 150, si), Shape::circle(230, 190, 60, si)}), laurent), 1e-11);

    std::printf("2. The whole problem turned by 90 degrees (normal vectors)\n");
    report("fin at 30 degrees in x polarization against the fin at 120 in y",
           turned(cell({Shape::rectangle(200, 200, 260, 80, tio2, 30)}), cell({Shape::rectangle(200, 200, 260, 80, tio2, 120)}), nv), 1e-11);
    report("ellipse at 30 degrees, the same",
           turned(cell({Shape::ellipse(200, 200, 140, 50, tio2, 30)}), cell({Shape::ellipse(200, 200, 140, 50, tio2, 120)}), nv), 1e-11);
    // (x, y) -> (-y, x) about the cell's center.
    report("triangle, against it turned",
           turned(cell({Shape::polygon({{100, 120}, {320, 160}, {150, 300}}, tio2)}),
                  cell({Shape::polygon({{280, 100}, {240, 320}, {100, 150}}, tio2)}), nv), 1e-11);

    std::printf("3. Energy, lossless, every kind (normal vectors)\n");
    {
        const std::vector<Shape> all = {
            Shape::rectangle(100, 100, 150, 50, si, 35),
            Shape::ellipse(300, 120, 70, 35, tio2, -20),
            Shape::polygon({{60, 230}, {170, 250}, {120, 370}}, si),
            Shape::circle(290, 290, 90, tio2),
            Shape::circle(290, 290, 45, 1.0),                      // a ring
            Shape::rectangle(290, 290, 30, 30, si, 10),            // with a block in its hole
        };
        double worst = 0;
        for (const rcwa::Incidence& in : kIncidences) {
            const rcwa::Result r = rcwa::solve(cell(all), in, nv);
            worst = std::max(worst, std::abs(r.R + r.T - 1));
        }
        report("R + T = 1, six shapes in one layer, three nested", worst, 1e-11);
    }

    std::printf("4. Mirror symmetry (normal vectors)\n");
    {
        rcwa::Options full = nv;
        full.symmetry = false;
        const std::vector<Shape> symmetric = {
            Shape::ellipse(200, 200, 140, 60, tio2),
            Shape::rectangle(0, 0, 100, 100, si, 45),
            Shape::circle(200, 0, 70, si), Shape::circle(200, 0, 30, 1.0),
            Shape::polygon({{-40, 170}, {40, 170}, {0, 250}}, tio2),
        };
        double worst = 0;
        for (const rcwa::Incidence& in : {rcwa::Incidence{633, 0, 0, 1.0, 0.0}, rcwa::Incidence{633, 25, 0, 0.0, 1.0}})
            worst = std::max(worst, difference(rcwa::solve(cell(symmetric), in, nv), rcwa::solve(cell(symmetric), in, full)));
        report("symmetric layer (ellipse, diamond, ring, triangle): symmetric against full", worst, 1e-11);
        const std::vector<Shape> fin = {Shape::rectangle(200, 200, 260, 80, tio2, 30)};
        report("fin at 30 degrees: no mirror, symmetry on and off agree",
               difference(rcwa::solve(cell(fin), {633, 0, 0, 1.0, 0.0}, nv), rcwa::solve(cell(fin), {633, 0, 0, 1.0, 0.0}, full)), 0);
    }

    std::printf("5. Refused\n");
    report("two circles that overlap", !refused({Shape::circle(150, 200, 100, si), Shape::circle(260, 200, 100, si)}), 0);
    report("a circle that covers an earlier one", !refused({Shape::circle(200, 200, 40, si), Shape::circle(200, 200, 100, tio2)}), 0);
    report("a fin across a circle's edge", !refused({Shape::circle(200, 200, 100, si), Shape::rectangle(290, 200, 100, 30, tio2, 20)}), 0);
    report("a polygon of two corners", !refused({Shape::polygon({{0, 0}, {100, 100}}, si)}), 0);
    report("touching shapes are allowed", refused({Shape::rectangle(100, 200, 100, 100, si), Shape::rectangle(200, 200, 100, 100, tio2)}), 0);

    std::printf("%d failure(s)\n", failures);
    return failures != 0;
}
