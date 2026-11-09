// Patterned layers against S4, the efficiency of every order, two ways:
//
// 1. Laurent's rule in both, the same orders kept. Two correct RCWA codes with the same truncation
//    and the same factorization agree to rounding; a difference is a bug, not the method. This
//    covers TM, conical incidence, absorbing segments and several layers.
// 2. The engine with Li's rule against S4 extrapolated to infinitely many orders. In TM, Laurent's
//    rule converges like 1/M, so 2 R(200) - R(100) estimates the limit; Li's rule converges much
//    faster, and the two must meet there.
//
//   grating write <dir>   writes each case as <dir>/<case>.json, for references/gratings/run_s4.py
//   grating show <dir>    prints the engine (Li) and S4 extrapolated side by side
//   grating check <dir>   compares with <dir>/<case>.csv, which run_s4.py writes from S4
//
// Permittivities are written in the exp(-i w t) convention, losses positive, as both codes take them.
#include "rcwa/rcwa.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <iterator>
#include <map>
#include <sstream>
#include <string>
#include <tuple>
#include <vector>

namespace {

using rcwa::cd;
using rcwa::eps_from_nk;

struct Angle {
    double theta, phi;
};

struct Case {
    std::string name, what;
    double wavelength;
    rcwa::Stack stack;
    // False for metals: in TM, Laurent's rule then has not settled even at -400..400 orders (it
    // drifts away from the limit), so S4 cannot be extrapolated and only check 1 applies.
    bool laurent_converges = true;
};

const Angle kAngles[] = {{0, 0}, {20, 0}, {50, 0}, {20, 30}, {50, 60}};
const int kOrders[] = {5, 15};
const double kSameRuleTol = 1e-9;
const int kExtrapolationM[] = {100, 200};  // must match EXTRAPOLATION_M in run_s4.py
const int kConvergedM = 50;                // the engine, with Li's rule
// Li's rule itself is converged to about 1.5e-4 at -50..50 orders (two_segments, theta 50, TM,
// order -1: T 0.254160, and 0.254020 at -200..200, where S4 extrapolated gives 0.254023).
const double kConvergedTol = 2e-4;

std::vector<Case> cases() {
    std::vector<Case> c;
    {
        rcwa::Stack s{800, 1.0, eps_from_nk(1.5), {}};
        s.layers.push_back({300, 1.0, {{0.0, 0.5, eps_from_nk(3.5)}}});
        c.push_back({"dielectric_ridges", "air / ridges n 3.5, half filled, 300 nm / glass", 633, s});
    }
    {
        rcwa::Stack s{800, 1.0, eps_from_nk(1.5), {}};
        s.layers.push_back({300, 1.0, {{0.0, 0.5, eps_from_nk(3.5)}}});
        s.layers.push_back({150, eps_from_nk(1.45), {}});
        s.layers.push_back({200, 1.0, {{0.25, 0.6, eps_from_nk(2.0)}}});
        c.push_back({"three_layers", "two offset gratings with a film between (the energy test)", 633, s});
    }
    {
        rcwa::Stack s{500, 1.0, eps_from_nk(1.5), {}};
        s.layers.push_back({100, 1.0, {{0.3, 0.7, eps_from_nk(0.18, 3.0)}}});
        c.push_back({"metal_lamellar", "air / gold-like ridges (0.18 + 3.0i), 40% filled, 100 nm / glass", 633, s,
                     false});
    }
    {
        rcwa::Stack s{1000, eps_from_nk(1.45), eps_from_nk(1.0), {}};
        s.layers.push_back({250, eps_from_nk(1.45), {{0.1, 0.3, eps_from_nk(2.0, 0.05)}, {0.5, 0.8, eps_from_nk(3.0)}}});
        s.layers.push_back({400, eps_from_nk(1.6), {}});
        c.push_back({"two_segments", "glass / two unequal, one absorbing, segments per period / film / air", 700, s});
    }
    return c;
}

std::string json_eps(cd e) {
    std::ostringstream o;
    o.precision(17);
    o << "[" << e.real() << ", " << e.imag() << "]";
    return o.str();
}

void write_json(const Case& c, const std::string& path) {
    std::ofstream f(path);
    f.precision(17);
    const rcwa::Stack& s = c.stack;
    f << "{ \"name\": \"" << c.name << "\",\n  \"what\": \"" << c.what << "\",\n";
    f << "  \"source\": \"MetasurfaceRCWA engine/tests/grating.cpp\",\n";
    f << "  \"wavelength\": " << c.wavelength << ", \"period\": " << s.period << ",\n";
    f << "  \"eps_incident\": " << json_eps(s.eps_incident) << ", \"eps_exit\": " << json_eps(s.eps_exit) << ",\n";
    f << "  \"layers\": [";
    for (size_t i = 0; i < s.layers.size(); ++i) {
        const rcwa::Layer& l = s.layers[i];
        f << (i ? ",\n" : "\n") << "    { \"thickness\": " << l.thickness << ", \"eps\": " << json_eps(l.eps)
          << ", \"segments\": [";
        for (size_t j = 0; j < l.segments.size(); ++j)
            f << (j ? ", " : "") << "{ \"x0\": " << l.segments[j].x0 << ", \"x1\": " << l.segments[j].x1
              << ", \"eps\": " << json_eps(l.segments[j].eps) << " }";
        f << "] }";
    }
    f << "\n  ],\n  \"angles\": [";
    for (size_t i = 0; i < std::size(kAngles); ++i)
        f << (i ? ", " : "") << "[" << kAngles[i].theta << ", " << kAngles[i].phi << "]";
    f << "],\n  \"max_orders\": [";
    for (size_t i = 0; i < std::size(kOrders); ++i) f << (i ? ", " : "") << kOrders[i];
    f << "] }\n";
}

// theta, phi, pol, M, m -> R, T. Orders S4 leaves out carry no power.
using Key = std::tuple<double, double, std::string, int, int>;
using Table = std::map<Key, std::pair<double, double>>;

Table read_csv(const std::string& path) {
    std::ifstream f(path);
    if (!f) throw std::runtime_error("cannot read " + path);
    std::string line;
    std::getline(f, line);
    if (line != "theta,phi,pol,M,m,R,T") throw std::runtime_error(path + ": unexpected header " + line);
    Table rows;
    while (std::getline(f, line)) {
        if (line.empty()) continue;
        std::vector<std::string> v;
        std::stringstream ss(line);
        std::string x;
        while (std::getline(ss, x, ',')) v.push_back(x);
        if (v.size() != 7) throw std::runtime_error(path + ": bad row " + line);
        rows[{std::stod(v[0]), std::stod(v[1]), v[2], std::stoi(v[3]), std::stoi(v[4])}] = {std::stod(v[5]),
                                                                                             std::stod(v[6])};
    }
    return rows;
}

std::pair<double, double> lookup(const Table& t, const Angle& a, const char* pol, int M, int m) {
    const auto it = t.find({a.theta, a.phi, pol, M, m});
    return it == t.end() ? std::pair<double, double>{0.0, 0.0} : it->second;
}

// S4 at infinitely many orders, from its two largest truncations, assuming 1/M convergence.
std::pair<double, double> extrapolated(const Table& t, const Angle& a, const char* pol, int m) {
    const auto lo = lookup(t, a, pol, kExtrapolationM[0], m), hi = lookup(t, a, pol, kExtrapolationM[1], m);
    const double r = double(kExtrapolationM[1]) / kExtrapolationM[0];
    return {(r * hi.first - lo.first) / (r - 1), (r * hi.second - lo.second) / (r - 1)};
}

rcwa::Incidence incidence(const Case& c, const Angle& a, const char* pol) {
    const bool te = pol[1] == 'E';
    return {c.wavelength, a.theta, a.phi, te ? 1.0 : 0.0, te ? 0.0 : 1.0};
}

// The worst difference in any R or T over all angles, both polarizations and every order.
struct Worst {
    double d = 0;
    std::string where;
    size_t compared = 0;
};

template <class Ref>
Worst compare(const Case& c, const rcwa::Options& opt, Ref ref) {
    Worst w;
    for (const Angle& a : kAngles)
        for (const char* pol : {"TE", "TM"})
            for (const rcwa::Order& o : rcwa::solve(c.stack, incidence(c, a, pol), opt).orders) {
                const auto [R, T] = ref(a, pol, o.m);
                ++w.compared;
                for (double e : {o.R - R, o.T - T})
                    if (!(std::abs(e) <= w.d)) {
                        w.d = std::isnan(e) ? INFINITY : std::abs(e);
                        char buf[96];
                        std::snprintf(buf, sizeof buf, "theta %g phi %g %s order %+d", a.theta, a.phi, pol, o.m);
                        w.where = buf;
                    }
            }
    return w;
}

}  // namespace

int main(int argc, char** argv) {
    if (argc != 3) {
        std::cerr << "usage: grating write|show|check <dir>  or  grating limit <file>\n";
        return 2;
    }
    const std::string cmd = argv[1], dir = argv[2];
    if (cmd == "write") {
        for (const Case& c : cases()) write_json(c, dir + "/" + c.name + ".json");
        return 0;
    }
    if (cmd == "limit") {  // the engine's converged answer for the metal, for the MEEP comparison (minutes)
        std::ofstream f(dir);
        f.precision(10);
        f << "theta,pol,side,order,M100,M200,extrapolated\n";
        for (const Case& c : cases()) {
            if (c.laurent_converges) continue;
            for (double theta : {0.0, 20.0, 50.0})
                for (const char* pol : {"TE", "TM"}) {
                    const Angle a{theta, 0};
                    const auto lo = rcwa::solve(c.stack, incidence(c, a, pol), {100}).orders;
                    const auto hi = rcwa::solve(c.stack, incidence(c, a, pol), {200}).orders;
                    for (const rcwa::Order& h : hi)
                        for (const rcwa::Order& l : lo)
                            if (l.m == h.m) {
                                if (h.R > 1e-12)
                                    f << theta << "," << pol << ",R," << h.m << "," << l.R << "," << h.R << ","
                                      << 2 * h.R - l.R << "\n";
                                if (h.T > 1e-12)
                                    f << theta << "," << pol << ",T," << h.m << "," << l.T << "," << h.T << ","
                                      << 2 * h.T - l.T << "\n";
                            }
                }
        }
        return 0;
    }
    if (cmd == "show") {
        for (const Case& c : cases()) {
            if (!c.laurent_converges) continue;
            const Table ref = read_csv(dir + "/" + c.name + ".csv");
            for (const Angle& a : kAngles)
                for (const char* pol : {"TE", "TM"})
                    for (const rcwa::Order& o : rcwa::solve(c.stack, incidence(c, a, pol), {kConvergedM}).orders) {
                        const auto [R, T] = extrapolated(ref, a, pol, o.m);
                        if (std::max({o.R, o.T, R, T}) > 1e-6)
                            std::printf("%-18s %4g %4g %s %+3d  R %.6f %.6f  T %.6f %.6f\n", c.name.c_str(), a.theta,
                                        a.phi, pol, o.m, o.R, R, o.T, T);
                    }
        }
        return 0;
    }
    if (cmd != "check") return 2;

    int failures = 0;
    auto report = [&](const Case& c, const std::string& what, const Worst& w, double tol) {
        const bool ok = w.d <= tol;
        failures += !ok;
        std::printf("%-18s %-30s %4zu efficiencies, worst |d| %.1e (%s)  %s\n", c.name.c_str(), what.c_str(),
                    w.compared, w.d, w.where.c_str(), ok ? "ok" : "FAIL");
    };
    for (const Case& c : cases()) {
        const Table ref = read_csv(dir + "/" + c.name + ".csv");
        for (int M : kOrders) {
            rcwa::Options opt{M};
            opt.laurent_only = true;
            report(c, "Laurent, orders -" + std::to_string(M) + ".." + std::to_string(M),
                   compare(c, opt, [&](const Angle& a, const char* pol, int m) { return lookup(ref, a, pol, M, m); }),
                   kSameRuleTol);
        }
        if (!c.laurent_converges) {
            std::printf("%-18s %-30s (S4 does not converge in TM; see MEEP)\n", c.name.c_str(),
                        "Li -50..50, S4 extrapolated");
            continue;
        }
        report(c, "Li -50..50, S4 extrapolated",
               compare(c, {kConvergedM},
                       [&](const Angle& a, const char* pol, int m) { return extrapolated(ref, a, pol, m); }),
               kConvergedTol);
    }
    std::printf("%s\n", failures ? "FAILED" : "every order agrees with S4");
    return failures ? 1 : 0;
}
