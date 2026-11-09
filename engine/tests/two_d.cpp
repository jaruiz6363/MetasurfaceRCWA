// 2D patterns, checked within the engine:
//
// 1. Stripes. A 1D grating written as a 2D stack (its segments are stripes along y, any y period)
//    must give the 1D engine's answer: the orders (m, 0) the same, every other order no power.
// 2. Energy. Lossless posts (circles and rectangles, two patterned layers, a rectangular lattice)
//    must send all the power into their orders, R + T = 1, for any orders kept, TE and TM, at
//    normal, oblique and conical incidence.
//
// Each is run with Laurent's rule throughout and with the default factorization: Li's rule in 1D,
// the normal-vector method in 2D (which on stripes must reduce to Li's rule exactly).
#include "rcwa/rcwa.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>

namespace {

using rcwa::eps_from_nk;

int stripes(bool laurent) {
    // Two offset gratings with an absorbing segment and a film between.
    rcwa::Stack s1{800, 1.0, eps_from_nk(1.5), {}};
    s1.layers.push_back({300, 1.0, {{0.0, 0.5, eps_from_nk(3.5)}}});
    s1.layers.push_back({150, eps_from_nk(1.45), {}});
    s1.layers.push_back({200, 1.0, {{0.25, 0.6, eps_from_nk(2.0, 0.1)}}});
    rcwa::Stack s2 = s1;
    s2.period_y = 550;

    int failures = 0;
    for (double th : {0.0, 30.0})
        for (double ph : {0.0, 40.0})
            for (int pol = 0; pol < 2; ++pol) {
                const rcwa::Incidence in{633, th, ph, pol ? 0.0 : 1.0, pol ? 1.0 : 0.0};
                rcwa::Options o1{7};
                o1.laurent_only = laurent;
                rcwa::Options o2 = o1;
                o2.max_order_y = 2;
                const rcwa::Result r1 = rcwa::solve(s1, in, o1), r2 = rcwa::solve(s2, in, o2);
                double worst = 0;
                for (const rcwa::Order& b : r2.orders) {
                    double R = 0, T = 0;
                    if (b.n == 0)
                        for (const rcwa::Order& a : r1.orders)
                            if (a.m == b.m) R = a.R, T = a.T;
                    worst = std::max({worst, std::abs(b.R - R), std::abs(b.T - T)});
                }
                const bool ok = worst < 1e-11;
                failures += !ok;
                std::printf("stripes  theta %4.1f phi %4.1f %s  worst |d| against 1D %.1e  %s\n", th, ph,
                            pol ? "TM" : "TE", worst, ok ? "ok" : "FAIL");
            }
    return failures;
}

int energy(bool laurent) {
    // Silicon-like posts on glass under a layer of offset rectangular blocks, rectangular lattice.
    rcwa::Stack st{600, 1.0, eps_from_nk(1.5), {}};
    st.period_y = 500;
    rcwa::Layer blocks{120, eps_from_nk(1.45), {}, {}};
    blocks.shapes.push_back(rcwa::Shape::rectangle(450, 100, 200, 150, eps_from_nk(2.0)));
    rcwa::Layer posts{400, 1.0, {}, {}};
    posts.shapes.push_back(rcwa::Shape::circle(300, 250, 140, eps_from_nk(3.5)));
    posts.shapes.push_back(rcwa::Shape::circle(20, 30, 60, eps_from_nk(2.4)));  // crosses the cell's corner
    st.layers = {blocks, posts};

    int failures = 0;
    for (int M : {0, 2, 4})
        for (double th : {0.0, 30.0})
            for (double ph : {0.0, 40.0})
                for (int pol = 0; pol < 2; ++pol) {
                    rcwa::Options o{M};
                    o.laurent_only = laurent;
                    const rcwa::Result r = rcwa::solve(st, {633, th, ph, pol ? 0.0 : 1.0, pol ? 1.0 : 0.0}, o);
                    const double e = std::abs(r.R + r.T - 1);
                    const bool ok = e < 1e-10;
                    failures += !ok;
                    if (!ok || (th == 30.0 && ph == 40.0))
                        std::printf("energy   %-8s orders -%d..%d by -%d..%d theta %4.1f phi %4.1f %s  R %.6f T %.6f"
                                    "  |R+T-1| %.1e  %s\n",
                                    laurent ? "Laurent" : "default", M, M, M, M, th, ph, pol ? "TM" : "TE", r.R, r.T, e,
                                    ok ? "ok" : "FAIL");
                }
    return failures;
}

}  // namespace

int main() {
    const int failures = stripes(true) + stripes(false) + energy(true) + energy(false);
    std::printf("%s\n", failures ? "FAILED" : "stripes agree with 1D to 1e-11; R + T = 1 to 1e-10 for posts");
    return failures ? 1 : 0;
}
