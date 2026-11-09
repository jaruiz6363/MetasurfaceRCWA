// 2D patterns against S4: posts, blocks, rectangles at an angle, ellipses, polygons and nested
// shapes, Laurent's rule in both (S4's default), the same orders kept. Two correct RCWA codes with
// the same truncation and the same factorization agree to rounding; a difference is a bug, not the
// method.
//
//   posts write <dir>   writes each case as <dir>/<case>.json, for references/posts/run_s4.py
//   posts check <dir>   compares with <dir>/<case>.csv, which run_s4.py writes from S4
//
// S4 picks its orders by circular truncation; the CSV lists every order it kept (power or not), and
// the engine is given exactly that set. Permittivities are in the exp(-i w t) convention.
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
using rcwa::Shape;

struct Angle {
    double theta, phi;
};

struct Case {
    std::string name, what;
    double wavelength;
    rcwa::Stack stack;
};

const Angle kAngles[] = {{0, 0}, {30, 0}, {30, 40}};
const int kNumBasis[] = {41, 101};  // S4's number of orders kept
const double kTol = 1e-9;

std::vector<Case> cases() {
    std::vector<Case> c;
    {
        rcwa::Stack s{500, 1.0, eps_from_nk(1.5), {}};
        s.period_y = 500;
        rcwa::Layer L{400, 1.0, {}, {}};
        L.shapes.push_back(Shape::circle(250, 250, 120, eps_from_nk(3.5)));
        s.layers.push_back(L);
        c.push_back({"silicon_posts", "air / posts n 3.5, r 120, 400 nm, square lattice 500 / glass", 633, s});
    }
    {
        rcwa::Stack s{400, eps_from_nk(1.46), 1.0, {}};
        s.period_y = 400;
        rcwa::Layer L{600, 1.0, {}, {}};
        L.shapes.push_back(Shape::circle(200, 200, 100, eps_from_nk(2.4)));
        s.layers.push_back(L);
        c.push_back({"tio2_posts", "glass / TiO2-like posts n 2.4, r 100, 600 nm, square lattice 400 / air (a metalens cell)",
                     633, s});
    }
    {
        rcwa::Stack s{600, 1.0, eps_from_nk(1.5), {}};
        s.period_y = 500;
        rcwa::Layer blocks{120, eps_from_nk(1.45), {}, {}};
        blocks.shapes.push_back(Shape::rectangle(450, 100, 200, 150, eps_from_nk(2.0, 0.1)));
        rcwa::Layer posts{400, 1.0, {}, {}};
        posts.shapes.push_back(Shape::circle(300, 250, 140, eps_from_nk(3.5)));
        posts.shapes.push_back(Shape::circle(20, 30, 60, eps_from_nk(2.4)));
        s.layers = {blocks, posts};
        c.push_back({"two_layers", "absorbing blocks over posts (one crossing the cell corner), lattice 600 by 500", 633,
                     s});
    }
    {
        rcwa::Stack s{400, 1.0, eps_from_nk(1.5), {}};
        s.period_y = 400;
        rcwa::Layer L{50, 1.0, {}, {}};
        L.shapes.push_back(Shape::circle(200, 200, 100, eps_from_nk(0.18, 3.0)));
        s.layers.push_back(L);
        c.push_back({"metal_disks", "air / gold-like disks (0.18 + 3.0i), r 100, 50 nm, square lattice 400 / glass", 633,
                     s});
    }
    {
        // A geometric-phase metasurface cell: a TiO2 fin turned by 30 degrees.
        rcwa::Stack s{400, eps_from_nk(1.46), 1.0, {}};
        s.period_y = 400;
        rcwa::Layer L{600, 1.0, {}, {}};
        L.shapes.push_back(Shape::rectangle(200, 200, 260, 80, eps_from_nk(2.4), 30));
        s.layers.push_back(L);
        c.push_back({"tio2_fins", "glass / TiO2 fins n 2.4, 260 by 80, turned 30 degrees, 600 nm, square lattice 400 / air", 633, s});
    }
    {
        rcwa::Stack s{500, 1.0, eps_from_nk(1.5), {}};
        s.period_y = 400;
        rcwa::Layer L{400, 1.0, {}, {}};
        L.shapes.push_back(Shape::ellipse(130, 200, 100, 45, eps_from_nk(3.5), -20));
        L.shapes.push_back(Shape::circle(370, 200, 110, eps_from_nk(2.4)));
        L.shapes.push_back(Shape::circle(380, 190, 50, 1.0));
        s.layers.push_back(L);
        c.push_back({"ellipses_rings", "air / an ellipse turned -20 degrees and a ring, 400 nm, lattice 500 by 400 / glass", 633, s});
    }
    {
        rcwa::Stack s{500, eps_from_nk(1.46), 1.0, {}};
        s.period_y = 450;
        rcwa::Layer tri{300, 1.0, {}, {}};
        tri.shapes.push_back(Shape::polygon({{80, 60}, {420, 120}, {200, 380}}, eps_from_nk(3.5)));
        rcwa::Layer core{350, eps_from_nk(1.45), {}, {}};
        core.shapes.push_back(Shape::circle(250, 225, 160, eps_from_nk(2.4)));
        core.shapes.push_back(Shape::rectangle(250, 225, 120, 120, eps_from_nk(2.0, 0.1), 20));
        core.shapes.push_back(Shape::polygon({{240, 215}, {270, 225}, {250, 250}, {225, 240}}, 1.0));
        s.layers = {tri, core};
        c.push_back({"polygons_nested", "glass / a triangle; a circle holding a turned absorbing square holding a hole, lattice 500 by 450 / air", 633, s});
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
    f << "  \"source\": \"MetasurfaceRCWA engine/tests/posts.cpp\",\n";
    f << "  \"wavelength\": " << c.wavelength << ", \"period\": [" << s.period << ", " << s.period_y << "],\n";
    f << "  \"eps_incident\": " << json_eps(s.eps_incident) << ", \"eps_exit\": " << json_eps(s.eps_exit) << ",\n";
    f << "  \"layers\": [";
    for (size_t i = 0; i < s.layers.size(); ++i) {
        const rcwa::Layer& l = s.layers[i];
        f << (i ? ",\n" : "\n") << "    { \"thickness\": " << l.thickness << ", \"eps\": " << json_eps(l.eps)
          << ", \"shapes\": [";
        for (size_t k = 0; k < l.shapes.size(); ++k) {
            const Shape& sh = l.shapes[k];
            const char* kinds[] = {"rectangle", "circle", "ellipse", "polygon"};
            f << (k ? ", " : "") << "{ \"kind\": \"" << kinds[int(sh.kind)] << "\", \"cx\": " << sh.cx
              << ", \"cy\": " << sh.cy;
            if (sh.kind == Shape::Kind::circle) {
                f << ", \"r\": " << sh.sx;
            } else if (sh.kind == Shape::Kind::polygon) {
                f << ", \"vertices\": [";
                for (size_t v = 0; v < sh.vertices.size(); ++v)
                    f << (v ? ", " : "") << "[" << sh.vertices[v][0] << ", " << sh.vertices[v][1] << "]";
                f << "]";
            } else {
                // rectangle: full widths; ellipse: semi-axes
                f << ", \"" << (sh.kind == Shape::Kind::rectangle ? "wx" : "rx") << "\": " << sh.sx << ", \""
                  << (sh.kind == Shape::Kind::rectangle ? "wy" : "ry") << "\": " << sh.sy
                  << ", \"angle\": " << sh.angle_deg;
            }
            f << ", \"eps\": " << json_eps(sh.eps) << " }";
        }
        f << "] }";
    }
    f << "\n  ],\n  \"angles\": [";
    for (size_t i = 0; i < std::size(kAngles); ++i)
        f << (i ? ", " : "") << "[" << kAngles[i].theta << ", " << kAngles[i].phi << "]";
    f << "],\n  \"num_basis\": [";
    for (size_t i = 0; i < std::size(kNumBasis); ++i) f << (i ? ", " : "") << kNumBasis[i];
    f << "] }\n";
}

// theta, phi, pol, NumBasis -> every order S4 kept: (m, n) -> R, T
using Key = std::tuple<double, double, std::string, int>;
using Table = std::map<Key, std::map<std::pair<int, int>, std::pair<double, double>>>;

Table read_csv(const std::string& path) {
    std::ifstream f(path);
    if (!f) throw std::runtime_error("cannot read " + path);
    std::string line;
    std::getline(f, line);
    if (line != "theta,phi,pol,num_basis,m,n,R,T") throw std::runtime_error(path + ": unexpected header " + line);
    Table t;
    while (std::getline(f, line)) {
        if (line.empty()) continue;
        std::vector<std::string> v;
        std::stringstream ss(line);
        std::string x;
        while (std::getline(ss, x, ',')) v.push_back(x);
        if (v.size() != 8) throw std::runtime_error(path + ": bad row " + line);
        t[{std::stod(v[0]), std::stod(v[1]), v[2], std::stoi(v[3])}][{std::stoi(v[4]), std::stoi(v[5])}] = {
            std::stod(v[6]), std::stod(v[7])};
    }
    return t;
}

}  // namespace

int main(int argc, char** argv) {
    if (argc != 3) {
        std::cerr << "usage: posts write|check <dir>\n";
        return 2;
    }
    const std::string cmd = argv[1], dir = argv[2];
    if (cmd == "write") {
        for (const Case& c : cases()) write_json(c, dir + "/" + c.name + ".json");
        return 0;
    }
    if (cmd != "check") return 2;

    int failures = 0;
    for (const Case& c : cases()) {
        const Table ref = read_csv(dir + "/" + c.name + ".csv");
        for (int nb : kNumBasis) {
            double worst = 0;
            std::string where;
            size_t compared = 0, kept = 0;
            for (const Angle& a : kAngles)
                for (const char* pol : {"TE", "TM"}) {
                    const auto& s4 = ref.at({a.theta, a.phi, pol, nb});
                    rcwa::Options o;
                    o.laurent_only = true;
                    for (const auto& [mn, rt] : s4) o.orders.push_back(mn);
                    kept = o.orders.size();
                    const bool te = pol[1] == 'E';
                    const rcwa::Result r =
                        rcwa::solve(c.stack, {c.wavelength, a.theta, a.phi, te ? 1.0 : 0.0, te ? 0.0 : 1.0}, o);
                    for (const rcwa::Order& x : r.orders) {
                        const auto& [R, T] = s4.at({x.m, x.n});
                        ++compared;
                        for (double e : {x.R - R, x.T - T})
                            if (!(std::abs(e) <= worst)) {
                                worst = std::isnan(e) ? INFINITY : std::abs(e);
                                char buf[96];
                                std::snprintf(buf, sizeof buf, "theta %g phi %g %s order (%+d, %+d)", a.theta, a.phi,
                                              pol, x.m, x.n);
                                where = buf;
                            }
                    }
                }
            const bool ok = worst <= kTol;
            failures += !ok;
            std::printf("%-14s %3zu orders  %4zu efficiencies, worst |d| %.1e (%s)  %s\n", c.name.c_str(), kept,
                        compared, worst, where.c_str(), ok ? "ok" : "FAIL");
        }
    }
    std::printf("%s\n", failures ? "FAILED" : "every order agrees with S4 to 1e-9");
    return failures ? 1 : 0;
}
