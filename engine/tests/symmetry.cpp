// Mirror symmetry: the solve in the even and odd parts of the field (Options::symmetry, the
// default) must give the full solve's answer, every order's R, T and complex amplitudes, for
// structures with one, two or no mirrors used: normal incidence (both mirrors), incidence in the
// xz or yz plane (one), and conical incidence or an off-center post (none). Prints the speed-up
// at normal incidence.
//
// The tolerance is 1e-10, not rounding, for the off-center post at normal incidence (6e-11): it
// keeps a mirror about its own center, which the sampled normal field breaks very slightly, so the
// full solve has pairs of modes whose eigenvalues differ by about 1e-11 and takes them as equal
// (see degenerate_eigenspaces). The symmetric solve puts the two in different parts. Every case
// with exact symmetry agrees to 5e-14.
#include "rcwa/rcwa.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <string>

namespace {

using rcwa::eps_from_nk;

struct Case {
    std::string name;
    rcwa::Stack stack;
};

std::vector<Case> cases() {
    std::vector<Case> out;
    {
        rcwa::Stack s{500, 1.0, eps_from_nk(1.5), {}};
        s.period_y = 500;
        rcwa::Layer L{400, 1.0, {}, {}};
        L.shapes.push_back(rcwa::Shape::circle(250, 250, 120, eps_from_nk(3.5)));
        s.layers.push_back(L);
        out.push_back({"silicon_posts", s});
    }
    {
        // Two patterned layers on a rectangular lattice: an absorbing block at the cell's corner
        // over a post at its center and a block crossing it, with a film between.
        rcwa::Stack s{600, eps_from_nk(1.45), 1.0, {}};
        s.period_y = 500;
        rcwa::Layer a{150, 1.0, {}, {}};
        a.shapes.push_back(rcwa::Shape::rectangle(0, 0, 300, 200, eps_from_nk(2.0, 0.3)));
        s.layers.push_back(a);
        s.layers.push_back({100, eps_from_nk(1.6), {}, {}});
        rcwa::Layer b{300, 1.0, {}, {}};
        b.shapes.push_back(rcwa::Shape::circle(300, 250, 110, eps_from_nk(2.4)));
        b.shapes.push_back(rcwa::Shape::rectangle(0, 250, 120, 400, eps_from_nk(3.0)));
        s.layers.push_back(b);
        out.push_back({"two_layers", s});
    }
    {
        rcwa::Stack s{700, 1.0, eps_from_nk(1.5), {}};
        s.period_y = 700;
        rcwa::Layer L{250, 1.0, {{0.3, 0.7, eps_from_nk(3.5)}}, {}};
        s.layers.push_back(L);
        out.push_back({"stripes", s});
    }
    {
        rcwa::Stack s{500, 1.0, eps_from_nk(1.5), {}};
        s.period_y = 500;
        rcwa::Layer L{400, 1.0, {}, {}};
        L.shapes.push_back(rcwa::Shape::circle(200, 250, 120, eps_from_nk(3.5)));  // off center in x
        s.layers.push_back(L);
        out.push_back({"off_center", s});
    }
    return out;
}

double worst(const rcwa::Result& a, const rcwa::Result& b) {
    double w = 0;
    for (const auto& x : a.orders)
        for (const auto& y : b.orders)
            if (x.m == y.m && x.n == y.n)
                w = std::max({w, std::abs(x.R - y.R), std::abs(x.T - y.T), std::abs(x.rs - y.rs), std::abs(x.rp - y.rp),
                              std::abs(x.ts - y.ts), std::abs(x.tp - y.tp)});
    return w;
}

}  // namespace

int main() {
    struct Angle {
        double theta, phi;
    };
    const Angle angles[] = {{0, 0}, {0, 30}, {30, 0}, {30, 90}, {30, 40}};
    const double pols[][2] = {{1, 0}, {0, 1}, {0.6, 0.8}};
    int failures = 0;
    for (const Case& c : cases()) {
        double w = 0;
        for (const Angle& a : angles)
            for (const auto& pol : pols) {
                const rcwa::Incidence in{633, a.theta, a.phi, pol[0], pol[1]};
                rcwa::Options on{4}, off{4};
                off.symmetry = false;
                w = std::max(w, worst(rcwa::solve(c.stack, in, on), rcwa::solve(c.stack, in, off)));
            }
        const bool ok = w < 1e-10;
        if (!ok) ++failures;
        std::printf("%-14s worst %.1e  %s\n", c.name.c_str(), w, ok ? "ok" : "FAIL");
    }

    // Speed: the posts at normal incidence, one polarization (one part of the field).
    const Case posts = cases().front();
    for (int M : {6, 8}) {
        rcwa::Options on{M}, off{M};
        off.symmetry = false;
        const rcwa::Incidence in{633, 0, 0, 0.0, 1.0};
        using clock = std::chrono::steady_clock;
        const auto t0 = clock::now();
        const auto a = rcwa::solve(posts.stack, in, off);
        const auto t1 = clock::now();
        const auto b = rcwa::solve(posts.stack, in, on);
        const auto t2 = clock::now();
        const double tf = std::chrono::duration<double>(t1 - t0).count(), ts = std::chrono::duration<double>(t2 - t1).count();
        std::printf("silicon_posts M %d: full %.2f s, symmetric %.2f s (%.0fx), worst %.1e\n", M, tf, ts, tf / ts, worst(a, b));
    }
    return failures ? 1 : 0;
}
