// atoms.hpp — the meta-atoms a metasurface library can be made of, and the solves that make one
// (engine/tools/library), written in the format metasurface.hpp reads.
//
// A META-ATOM is one element in each cell of the lattice, set by named parameters (lengths in nm,
// angles in degrees). It stands on the substrate in a layer `height` thick, made of the atom's
// material and surrounded by the top medium; a hole is the reverse, a hole of the top medium in a
// film of the atom's material.
//
//   post     radius                a round post
//   hole     radius                a round hole in a film
//   ring     radius, ratio         a round post with a round hole in its center; ratio is the
//                                  hole's radius over the post's, 0 to below 1
//   square   width                 a square post, its sides along the lattice
//   cross    length, width         two arms along the lattice, length tip to tip, width across
//   fin      length, width, angle  a rectangular post, length along its axis, that axis at angle
//                                  from x, counterclockwise
//   ellipse  rx, ry, angle         an elliptical post, semi-axis rx along its axis, ry across
//   stack    radius1, radius2      two layers of round posts, one above the other: on the
//                                  substrate a layer `height` thick of posts of radius1, then a
//                                  spacer `spacer` thick of the top medium, then a layer `height2`
//                                  thick of posts of radius2, all in the top medium (a cladding);
//                                  the posts of both layers on the same lattice sites
//   quad     radius1 .. radius4    four round posts in each cell, at its quarter points (P/4, P/4),
//                                  (3P/4, P/4), (3P/4, 3P/4), (P/4, 3P/4), counterclockwise; 1 and
//                                  3 (one diagonal) `height` tall, 2 and 4 (the other) `height2`,
//                                  taller, all in the top medium (a cladding), of one material.
//                                  Solved as two layers: all four posts, then the tall ones alone.
//                                  The posts are P/2 apart, so each radius must be under P/4.
//                                  Every post is on a mirror line of the lattice (x and y = P/4
//                                  and 3P/4): C2v, no mixing of x and y at normal incidence, but
//                                  x and y polarizations see different posts
//   pair     radius1, radius2      two round posts in each cell: radius1 at its corner, `height`
//                                  tall, radius2 at its center, `height2` (taller); the posts are
//                                  P / sqrt 2 apart. C4v whatever the radii
//
// A size of 0 is no atom: bare substrate (for a hole, an unbroken film). An atom must not reach
// its neighbors: in a square lattice its extent along x and y is under the period, in a
// hexagonal one its circumscribed circle has a radius under half the period.
//
// SYMMETRY. Each library states the symmetry its cells share, lattice and atom together
// (metasurface.hpp): round atoms keep the lattice's, C4v (square) or C6v (hexagonal); a square or
// a cross keeps C4v in a square lattice and C2v in a hexagonal one; a fin or an ellipse keeps C2v
// when every angle in the library is a multiple of 90 degrees, and C2 otherwise.
//
// A hexagonal lattice (period = the distance between neighbors) is solved as its rectangular cell,
// period by period * sqrt(3), with an atom at the center and one at the corners, turned alike, and
// orders chosen to keep the lattice's symmetry (lattice_options).
#pragma once

#include "metasurface/metasurface.hpp"
#include "rcwa/rcwa.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace ms {

struct AtomKind {
    std::string name;
    std::vector<std::string> parameters;
};

inline const std::vector<AtomKind>& atom_kinds() {
    static const std::vector<AtomKind> kinds{
        {"post", {"radius"}},           {"hole", {"radius"}},          {"ring", {"radius", "ratio"}},
        {"square", {"width"}},          {"cross", {"length", "width"}}, {"fin", {"length", "width", "angle"}},
        {"ellipse", {"rx", "ry", "angle"}}, {"stack", {"radius1", "radius2"}},
        {"quad", {"radius1", "radius2", "radius3", "radius4"}}, {"pair", {"radius1", "radius2"}},
    };
    return kinds;
}

inline const AtomKind& atom_kind(const std::string& name) {
    std::string known;
    for (const AtomKind& k : atom_kinds()) {
        if (k.name == name) return k;
        known += (known.empty() ? "" : ", ") + k.name;
    }
    throw std::invalid_argument("no meta-atom " + name + " (there are " + known + ")");
}

namespace detail {

inline std::string number(double x) {
    char t[32];
    std::snprintf(t, sizeof t, "%g", x);
    return t;
}

inline std::string values(const AtomKind& k, const std::vector<double>& q) {
    std::string s = k.name;
    for (size_t i = 0; i < q.size(); ++i) s += " " + k.parameters[i] + "=" + std::to_string(q[i]);
    return s;
}

}  // namespace detail

// The shapes of one atom centered at (cx, cy), in the atom's material (a hole: in the top medium).
// Throws if the parameters make no atom of that kind.
inline std::vector<rcwa::Shape> atom_shapes(const std::string& atom, const std::vector<double>& q, double cx, double cy,
                                            rcwa::cd eps_atom, rcwa::cd eps_top) {
    const AtomKind& k = atom_kind(atom);
    if (q.size() != k.parameters.size()) throw std::invalid_argument(atom + " takes " + std::to_string(k.parameters.size()) + " parameters");
    for (size_t i = 0; i < q.size(); ++i)
        if (q[i] < 0 && k.parameters[i] != "angle") throw std::invalid_argument("a negative size: " + detail::values(k, q));
    std::vector<rcwa::Shape> s;
    if (atom == "stack" || atom == "quad" || atom == "pair") throw std::invalid_argument("a " + atom + " is two layers (atom_layers)");
    if (atom == "post" || atom == "hole") {
        if (q[0] > 0) s.push_back(rcwa::Shape::circle(cx, cy, q[0], atom == "hole" ? eps_top : eps_atom));
    } else if (atom == "ring") {
        if (q[1] >= 1) throw std::invalid_argument("a ring's ratio must be under 1: " + detail::values(k, q));
        if (q[0] > 0) s.push_back(rcwa::Shape::circle(cx, cy, q[0], eps_atom));
        if (q[0] > 0 && q[1] > 0) s.push_back(rcwa::Shape::circle(cx, cy, q[0] * q[1], eps_top));
    } else if (atom == "square") {
        if (q[0] > 0) s.push_back(rcwa::Shape::rectangle(cx, cy, q[0], q[0], eps_atom));
    } else if (atom == "cross") {
        const double h = q[0] / 2, a = q[1] / 2;
        if (q[1] > q[0]) throw std::invalid_argument("a cross's width must not exceed its length: " + detail::values(k, q));
        if (a == 0) return s;
        if (a == h) {
            s.push_back(rcwa::Shape::rectangle(cx, cy, q[0], q[0], eps_atom));
            return s;
        }
        const double c[12][2] = {{h, -a}, {h, a}, {a, a}, {a, h}, {-a, h}, {-a, a},
                                 {-h, a}, {-h, -a}, {-a, -a}, {-a, -h}, {a, -h}, {a, -a}};
        std::vector<std::array<double, 2>> v;
        for (const auto& p : c) v.push_back({cx + p[0], cy + p[1]});
        s.push_back(rcwa::Shape::polygon(v, eps_atom));
    } else if (atom == "fin") {
        if (q[0] > 0 && q[1] > 0) s.push_back(rcwa::Shape::rectangle(cx, cy, q[0], q[1], eps_atom, q[2]));
    } else if (atom == "ellipse") {
        if (q[0] > 0 && q[1] > 0) s.push_back(rcwa::Shape::ellipse(cx, cy, q[0], q[1], eps_atom, q[2]));
    }
    return s;
}

// How far the atom reaches from its center: along x, along y, and in any direction.
inline void atom_extent(const std::string& atom, const std::vector<double>& q, double* hx, double* hy, double* r) {
    const double deg = kPi / 180;
    if (atom == "post" || atom == "hole" || atom == "ring") {
        *hx = *hy = *r = q[0];
    } else if (atom == "stack") {
        *hx = *hy = *r = std::max(q[0], q[1]);
    } else if (atom == "square") {
        *hx = *hy = q[0] / 2;
        *r = q[0] / std::sqrt(2.0);
    } else if (atom == "cross") {
        *hx = *hy = q[0] / 2;
        *r = std::hypot(q[0], q[1]) / 2;
    } else if (atom == "fin") {
        const double c = std::abs(std::cos(q[2] * deg)), s = std::abs(std::sin(q[2] * deg));
        *hx = (q[0] * c + q[1] * s) / 2;
        *hy = (q[0] * s + q[1] * c) / 2;
        *r = std::hypot(q[0], q[1]) / 2;
    } else if (atom == "ellipse") {
        const double c = std::cos(q[2] * deg), s = std::sin(q[2] * deg);
        *hx = std::sqrt(q[0] * q[0] * c * c + q[1] * q[1] * s * s);
        *hy = std::sqrt(q[0] * q[0] * s * s + q[1] * q[1] * c * c);
        *r = std::max(q[0], q[1]);
    } else {
        atom_kind(atom);  // throws
    }
}

// The patterned layer: one atom per cell (two in a hexagonal lattice's rectangular cell).
inline rcwa::Layer atom_layer(const std::string& atom, const std::vector<double>& q, double height, double period,
                              bool hexagonal, rcwa::cd eps_atom, rcwa::cd eps_top) {
    double hx, hy, r;
    atom_extent(atom, q, &hx, &hy, &r);
    if (hexagonal ? r >= period / 2 : std::max(hx, hy) >= period / 2)
        throw std::invalid_argument("the atom reaches its neighbors: " + detail::values(atom_kind(atom), q));
    const double period_y = hexagonal ? period * std::sqrt(3.0) : period;
    rcwa::Layer L{height, atom == "hole" ? eps_atom : eps_top, {}, {}};
    L.shapes = atom_shapes(atom, q, period / 2, period_y / 2, eps_atom, eps_top);
    if (hexagonal)
        for (const rcwa::Shape& s : atom_shapes(atom, q, 0, 0, eps_atom, eps_top)) L.shapes.push_back(s);
    return L;
}

// The solver's options for a lattice. Square: harmonics -orders..orders in x and in y. Hexagonal,
// solved as its rectangular cell with atoms at the center and corners: the cell's orders (m, n)
// with m + n odd carry nothing and are left out, and the rest are the points of the hexagonal
// reciprocal lattice within a circle, m^2 + n^2 / 3 <= orders^2, so that the truncation keeps the
// lattice's turns by 60 degrees and its mirrors, as the folding of azimuths assumes.
inline rcwa::Options lattice_options(int orders, bool hexagonal, bool laurent) {
    rcwa::Options o{orders};
    o.laurent_only = laurent;
    if (hexagonal) {
        const int ny = int(std::floor(orders * std::sqrt(3.0)));
        o.max_order_y = ny;
        for (int m = -orders; m <= orders; ++m)
            for (int n = -ny; n <= ny; ++n)
                if ((m + n) % 2 == 0 && 3 * m * m + n * n <= 3 * orders * orders) o.orders.push_back({m, n});
    }
    return o;
}

// The symmetry every cell of a library shares, from the atom and the grid of its parameters.
inline Symmetry atom_symmetry(const std::string& atom, const std::vector<std::vector<double>>& grids, bool hexagonal) {
    if (atom == "post" || atom == "hole" || atom == "ring" || atom == "stack") return hexagonal ? Symmetry{6, true} : Symmetry{4, true};
    if (atom == "square" || atom == "cross") return hexagonal ? Symmetry{2, true} : Symmetry{4, true};
    // A quad's posts lie on the lines x = P/4, 3P/4 and y = P/4, 3P/4, and with the period P/2
    // apart each of those lines is a mirror of the whole lattice whatever the radii: C2v.
    if (atom == "quad") return Symmetry{2, true};
    if (atom == "pair") return Symmetry{4, true};  // a quarter turn about either post keeps the lattice
    if (atom == "fin" || atom == "ellipse") {
        for (double a : grids.at(2))
            if (std::abs(a / 90 - std::round(a / 90)) > 1e-12) return Symmetry{2, false};
        return Symmetry{2, true};
    }
    atom_kind(atom);  // throws
    return Symmetry{1, false};
}

// What a library is made of. Indices are n or n + ik, one per wavelength.
struct LibrarySpec {
    std::string atom = "post";
    std::vector<std::vector<double>> params;  // a grid per parameter, in the atom's order
    std::vector<double> wavelengths, thetas{0.0}, phis{0.0};
    std::vector<rcwa::cd> n_atom, n_substrate, n_top;
    double period = 400, height = 600;
    double height2 = 0, spacer = 0;  // a stack's second layer and the spacer below it
    bool hexagonal = false;
    bool from_substrate = true;  // light comes from the substrate, as in a metalens; else from the top
    bool laurent = false;        // Laurent's rule instead of normal vectors (2D)
    int orders = 8;              // harmonics -orders..orders in x (and y)
    int threads = 0;             // 0: one per hardware thread
};

// One row of a library: the power transmitted for s in and for p in (every order), and the zero
// order's Jones matrix.
struct LibraryRow {
    double T_s = 0, T_p = 0;
    Jones j{};
};

namespace detail {

// Every combination of the grids, the last fastest.
inline std::vector<std::vector<double>> combinations(const std::vector<std::vector<double>>& grids) {
    std::vector<std::vector<double>> out{{}};
    for (const auto& g : grids) {
        std::vector<std::vector<double>> next;
        for (const auto& head : out)
            for (double x : g) {
                next.push_back(head);
                next.back().push_back(x);
            }
        out = next;
    }
    return out;
}

}  // namespace detail

// The layers of one atom from the substrate up: its patterned layer, or for a stack the first
// layer of posts, the spacer and the second layer.
inline std::vector<rcwa::Layer> atom_layers(const LibrarySpec& s, const std::vector<double>& q, rcwa::cd eps_atom, rcwa::cd eps_top) {
    if (s.atom == "pair") {
        if (q.size() != 2) throw std::invalid_argument("pair takes 2 parameters");
        if (s.hexagonal) throw std::invalid_argument("a pair is for a square lattice");
        if (!(s.height > 0 && s.height2 > s.height)) throw std::invalid_argument("a pair needs height2 > height > 0");
        if (q[0] < 0 || q[1] < 0 || q[0] >= s.period / 2 || q[1] >= s.period / 2 || q[0] + q[1] >= s.period / std::sqrt(2.0))
            throw std::invalid_argument("a pair's posts reach each other: radius1=" + std::to_string(q[0]) + " radius2=" + std::to_string(q[1]));
        // The short post at the corner (0, 0), the tall one at the center: mirrors and quarter
        // turns through the origin, which the solver finds.
        const double h = s.period / 2;
        rcwa::Layer low{s.height, eps_top, {}, {}}, high{s.height2 - s.height, eps_top, {}, {}};
        if (q[0] > 0) low.shapes.push_back(rcwa::Shape::circle(0, 0, q[0], eps_atom));
        if (q[1] > 0) {
            low.shapes.push_back(rcwa::Shape::circle(h, h, q[1], eps_atom));
            high.shapes.push_back(rcwa::Shape::circle(h, h, q[1], eps_atom));
        }
        return {low, high};
    }
    if (s.atom == "quad") {
        if (q.size() != 4) throw std::invalid_argument("quad takes 4 parameters");
        if (s.hexagonal) throw std::invalid_argument("a quad is for a square lattice");
        if (!(s.height > 0 && s.height2 > s.height)) throw std::invalid_argument("a quad needs height2 > height > 0");
        // At (0, 0), (P/2, 0), (P/2, P/2), (0, P/2): the lattice of the header's quarter points,
        // moved by (-P/4, -P/4) so the mirrors pass through the cell's origin, where the solver
        // finds them and splits the fields by parity (several times faster).
        const double h = s.period / 2;
        const double at[4][2] = {{0, 0}, {h, 0}, {h, h}, {0, h}};
        rcwa::Layer low{s.height, eps_top, {}, {}}, high{s.height2 - s.height, eps_top, {}, {}};
        for (int i = 0; i < 4; ++i) {
            if (q[i] < 0 || q[i] >= s.period / 4) throw std::invalid_argument("a quad's radii must be from 0 to under period / 4");
            if (q[i] == 0) continue;
            low.shapes.push_back(rcwa::Shape::circle(at[i][0], at[i][1], q[i], eps_atom));
            if (i % 2 == 1) high.shapes.push_back(rcwa::Shape::circle(at[i][0], at[i][1], q[i], eps_atom));
        }
        return {low, high};
    }
    if (s.atom != "stack") return {atom_layer(s.atom, q, s.height, s.period, s.hexagonal, eps_atom, eps_top)};
    if (q.size() != 2) throw std::invalid_argument("stack takes 2 parameters");
    if (!(s.height > 0 && s.height2 > 0 && s.spacer >= 0)) throw std::invalid_argument("a stack needs height, height2 and spacer");
    return {atom_layer("post", {q[0]}, s.height, s.period, s.hexagonal, eps_atom, eps_top), {s.spacer, eps_top, {}, {}},
            atom_layer("post", {q[1]}, s.height2, s.period, s.hexagonal, eps_atom, eps_top)};
}

// Solves the library: rows by wavelength, each parameter, theta and phi, phi fastest.
inline std::vector<LibraryRow> solve_library(const LibrarySpec& s) {
    const AtomKind& kind = atom_kind(s.atom);
    if (s.params.size() != kind.parameters.size()) throw std::invalid_argument(s.atom + " takes the parameters " + [&] {
            std::string n;
            for (const auto& p : kind.parameters) n += (n.empty() ? "" : ", ") + p;
            return n;
        }());
    const size_t W = s.wavelengths.size();
    if (s.n_atom.size() != W || s.n_substrate.size() != W || s.n_top.size() != W)
        throw std::invalid_argument("give one index per wavelength");
    const double period_y = s.hexagonal ? s.period * std::sqrt(3.0) : s.period;
    const auto atoms = detail::combinations(s.params);
    std::vector<rcwa::Job> jobs;
    for (size_t w = 0; w < W; ++w)
        for (const auto& q : atoms) {
            const rcwa::cd e_sub = s.n_substrate[w] * s.n_substrate[w], e_top = s.n_top[w] * s.n_top[w];
            rcwa::Stack st{s.period, s.from_substrate ? e_sub : e_top, s.from_substrate ? e_top : e_sub, {}};
            st.period_y = period_y;
            st.layers = atom_layers(s, q, s.n_atom[w] * s.n_atom[w], e_top);  // listed from the incident side
            if (!s.from_substrate) std::reverse(st.layers.begin(), st.layers.end());
            const rcwa::Options o = lattice_options(s.orders, s.hexagonal, s.laurent);
            for (double th : s.thetas)
                for (double ph : s.phis) {
                    // At theta = 0 the engine's s is y whatever phi; the row's s and p are the
                    // limit of z x k and k x s as theta -> 0 along phi instead, so that the rows
                    // turn with phi as at every other theta: s = cos phi y + sin phi p0,
                    // p = -sin phi y + cos phi p0, with p0 = -x the engine's p there.
                    const double c = th == 0 ? std::cos(ph * kPi / 180) : 1.0, n = th == 0 ? std::sin(ph * kPi / 180) : 0.0;
                    jobs.push_back({st, {s.wavelengths[w], th, ph, c, n}, o});
                    jobs.push_back({st, {s.wavelengths[w], th, ph, -n, c}, o});
                }
        }
    const std::vector<rcwa::Result> results = rcwa::solve_all(jobs, s.threads);
    const auto zero_order = [](const rcwa::Result& res) {
        for (const auto& o : res.orders)
            if (o.m == 0 && o.n == 0) return o;
        return rcwa::Order{};
    };
    std::vector<LibraryRow> rows;
    for (size_t k = 0; k < results.size(); k += 2) {
        const rcwa::Order a = zero_order(results[k]), b = zero_order(results[k + 1]);  // s in, p in
        // The transmitted zero order, also along z at theta = 0, into the same s and p.
        const double c = jobs[k].inc.te.real(), n = jobs[k].inc.tm.real();
        rows.push_back({results[k].T, results[k + 1].T,
                        {c * a.ts + n * a.tp, c * b.ts + n * b.tp, -n * a.ts + c * a.tp, -n * b.ts + c * b.tp}});
    }
    return rows;
}

// Writes the library in the format load() reads.
inline void write_library(const LibrarySpec& s, const std::vector<LibraryRow>& rows, const std::string& path) {
    const AtomKind& kind = atom_kind(s.atom);
    std::ofstream f(path);
    if (!f) throw std::runtime_error("cannot write " + path);
    const auto indices = [](const std::vector<rcwa::cd>& v) {
        std::string t;
        for (const auto& n : v) t += (t.empty() ? "" : ",") + std::to_string(n.real()) + (n.imag() != 0 ? "+" + std::to_string(n.imag()) + "i" : "");
        return t;
    };
    std::string names;
    for (const auto& p : kind.parameters) names += p + ",";
    f << "# metasurface library, angle mode (engine/tools/library.cpp)\n"
      << "# atom=" << s.atom << "\n# symmetry=" << symmetry_name(atom_symmetry(s.atom, s.params, s.hexagonal))
      << "\n# lattice=" << (s.hexagonal ? "hexagonal" : "square") << "\n# period=" << s.period
      << "\n# height=" << (s.atom == "stack" ? s.height + s.spacer + s.height2 : (s.atom == "quad" || s.atom == "pair") ? s.height2 : s.height)
      << (s.atom == "stack" ? "\n# layers=" + detail::number(s.height) + "," + detail::number(s.spacer) + "," + detail::number(s.height2) : "")
      << ((s.atom == "quad" || s.atom == "pair") ? "\n# heights=" + detail::number(s.height) + "," + detail::number(s.height2) : "")
      << "\n# incident=" << indices(s.from_substrate ? s.n_substrate : s.n_top)
      << "\n# exit=" << indices(s.from_substrate ? s.n_top : s.n_substrate) << "\n# " << (s.atom == "post" ? "post" : "material")
      << "=" << indices(s.n_atom) << "\n# surround=" << indices(s.n_top)
      << "\n# from=" << (s.from_substrate ? "substrate" : "top") << "\n# rule=" << (s.laurent ? "laurent" : "normal-vector")
      << "\n# orders=" << s.orders << "\n# units=nm\n";
    f << "wavelength," << names << "theta,phi,T_s,T_p,tss_re,tss_im,tsp_re,tsp_im,tps_re,tps_im,tpp_re,tpp_im\n";
    size_t k = 0;
    for (double lam : s.wavelengths)
        for (const auto& q : detail::combinations(s.params))
            for (double th : s.thetas)
                for (double ph : s.phis) {
                    const LibraryRow& r = rows.at(k++);
                    char line[400];
                    std::string head;
                    std::snprintf(line, sizeof line, "%g,", lam);
                    head = line;
                    for (double x : q) {
                        std::snprintf(line, sizeof line, "%.10g,", x);
                        head += line;
                    }
                    std::snprintf(line, sizeof line, "%g,%g,%.10f,%.10f,%.10f,%.10f,%.10f,%.10f,%.10f,%.10f,%.10f,%.10f\n", th, ph,
                                  r.T_s, r.T_p, r.j[0].real(), r.j[0].imag(), r.j[1].real(), r.j[1].imag(), r.j[2].real(),
                                  r.j[2].imag(), r.j[3].real(), r.j[3].imag());
                    f << head << line;
                }
}

}  // namespace ms
