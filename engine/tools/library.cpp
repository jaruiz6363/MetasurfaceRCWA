// A metasurface library: the zero-order transmission of a lattice of meta-atoms (round posts,
// holes, rings, squares, crosses, fins, ellipses, stacks, quads; engine/include/metasurface/atoms.hpp), as a
// function of the atom's parameters and the wavelength. The atoms stand on the substrate, in the
// top medium; light comes from the substrate, as in a metalens, or from the top. A stack is two
// layers of round posts in the top medium (a cladding), one above the other with a spacer between.
//
//   library key=value ...
//     atom=post (or hole, ring, square, cross, fin, ellipse, stack)
//     the atom's parameters, each a list or from:to:step, e.g. radius=0:180:5, or for a fin
//     length=200 width=40:120:20 angle=0:180:15 (angle defaults to 0); radii= is radius=
//     period=400 height=600 post=2.4 substrate=1.46 top=1   lengths in nm; indices n or n+ki
//       (post= is the atom's material, whatever the atom)
//     a stack: radius1= and radius2= the posts of the first layer (on the substrate) and of the
//       second, height= and height2= their heights, spacer= the top medium between them
//     a quad: radius1= .. radius4= its four posts, height= the short ones (1, 3), height2= the tall
//     a pair: radius1= the short post (corner), radius2= the tall one (center), height=, height2=
//     lattice=square | hexagonal   from=substrate | top   rule=normal-vector | laurent
//     wavelengths=633[,532,...]   orders=8 (harmonics -8..8 by -8..8)   threads=0 (all)
//     thetas=0:30:5 phis=0,15,30,45   angles in degrees: the angle mode, below   out=library.csv
// post, substrate and top may each be a list, one index per wavelength.
//
// ANGLE MODE (thetas given, or any atom but post): the zero order's full 2 x 2 Jones matrix, for
// incidence at theta from the normal in the incident medium and in the plane at azimuth phi from
// the lattice's x axis, for a metasurface surface in a ray tracer (docs/METASURFACE.md). Each row
// is one wavelength, set of parameters, theta and phi: t_ss, t_sp, t_ps, t_pp, the first index
// the transmitted wave's, the second the incident wave's, in the engine's s (z x k) and p (k x s);
// at theta = 0 their limit along phi, s = (-sin phi, cos phi, 0), so that the rows turn with phi
// at every theta (the engine itself takes s = y there). Phases at x = y = 0 and the exit side.
// Two solves per row, s in and p in. Lines starting # before the column names record the atom, the symmetry its cells share
// (phis need only cover 0 to 180 / n for Cnv, 360 / n for Cn), the lattice, the media and the
// solver, as key=value. An atom other than post without thetas: theta 0 and phi 0 only.
//
// POST TABLE (atom=post, no thetas): per wavelength and radius, T (power, every transmitted
// order), T00, the zero order's complex transmission t (E along y in, E along y out; a round post
// does not mix polarizations at normal incidence) and its phase, unwrapped along the radius and
// relative to the first radius. t refers to the exit side of the posts (x = y = 0), in exp(-i w t).
//
// A hexagonal lattice (period = the distance between neighbors) is solved as its rectangular cell,
// period by period * sqrt(3), with an atom at the center and one at the corners. Its orders are the
// hexagonal reciprocal lattice within a circle, keeping the lattice's symmetry
// (atoms.hpp, lattice_options).
#include "metasurface/atoms.hpp"
#include "rcwa/rcwa.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

constexpr double pi = 3.14159265358979323846;

rcwa::cd parse_index(const std::string& s) {
    const auto plus = s.find_first_of("+-", 1);
    if (plus == std::string::npos) return std::stod(s);
    const std::string k = s.substr(plus);
    if (k.back() != 'i') throw std::invalid_argument("an index is n or n+ki: " + s);
    return rcwa::cd(std::stod(s.substr(0, plus)), std::stod(k.substr(0, k.size() - 1)));
}

std::vector<double> parse_list(const std::string& s) {
    std::vector<double> v;
    if (s.find(':') != std::string::npos) {
        const auto a = s.find(':'), b = s.find(':', a + 1);
        const double from = std::stod(s.substr(0, a)), to = std::stod(s.substr(a + 1, b - a - 1)), step = std::stod(s.substr(b + 1));
        for (int i = 0; from + i * step <= to + 1e-9 * step; ++i) v.push_back(from + i * step);
        return v;
    }
    size_t at = 0;
    while (at <= s.size()) {
        const size_t comma = s.find(',', at);
        v.push_back(std::stod(s.substr(at, comma - at)));
        if (comma == std::string::npos) break;
        at = comma + 1;
    }
    return v;
}

// One index, or one per wavelength.
std::vector<rcwa::cd> parse_indices(const std::string& s, size_t wavelengths) {
    std::vector<rcwa::cd> v;
    size_t at = 0;
    while (at <= s.size()) {
        const size_t comma = s.find(',', at);
        v.push_back(parse_index(s.substr(at, comma - at)));
        if (comma == std::string::npos) break;
        at = comma + 1;
    }
    if (v.size() == 1) v.resize(wavelengths, v[0]);
    if (v.size() != wavelengths) throw std::invalid_argument("give one index, or one per wavelength: " + s);
    return v;
}

}  // namespace

int main(int argc, char** argv) {
    std::map<std::string, std::string> arg{{"atom", "post"}, {"period", "400"}, {"height", "600"}, {"post", "2.4"},
                                           {"substrate", "1.46"}, {"top", "1"}, {"wavelengths", "633"},
                                           {"radii", ""}, {"height2", ""}, {"spacer", ""}, {"orders", "8"}, {"threads", "0"},
                                           {"lattice", "square"}, {"from", "substrate"},
                                           {"rule", "normal-vector"}, {"thetas", ""}, {"phis", "0"},
                                           {"out", "library.csv"}};
    for (const ms::AtomKind& k : ms::atom_kinds())
        for (const std::string& p : k.parameters) arg[p] = "";
    for (int i = 1; i < argc; ++i) {
        const std::string a = argv[i];
        const auto eq = a.find('=');
        if (eq == std::string::npos || !arg.count(a.substr(0, eq))) {
            std::fprintf(stderr, "unknown argument: %s (see the comment at the top of tools/library.cpp)\n", argv[i]);
            return 2;
        }
        arg[a.substr(0, eq)] = a.substr(eq + 1);
    }
    try {
        const std::string atom = arg["atom"];
        const ms::AtomKind& kind = ms::atom_kind(atom);
        if (!arg["radii"].empty()) arg["radius"] = arg["radii"];
        if (atom == "post" && arg["radius"].empty()) arg["radius"] = "0:180:5";
        if (arg["angle"].empty()) arg["angle"] = "0";
        // Parameters this atom does not take must not be given.
        for (const ms::AtomKind& k : ms::atom_kinds())
            for (const std::string& p : k.parameters) {
                const bool ours = std::find(kind.parameters.begin(), kind.parameters.end(), p) != kind.parameters.end();
                if (!ours && !arg[p].empty() && !(p == "angle" && arg[p] == "0"))
                    throw std::invalid_argument(atom + " takes no " + p);
                if (ours && arg[p].empty()) throw std::invalid_argument(atom + " needs " + p + "=");
            }

        ms::LibrarySpec s;
        s.atom = atom;
        for (const std::string& p : kind.parameters) s.params.push_back(parse_list(arg[p]));
        s.period = std::stod(arg["period"]);
        s.height = std::stod(arg["height"]);
        if (atom == "quad" || atom == "pair") {
            if (arg["height2"].empty() || !arg["spacer"].empty())
                throw std::invalid_argument("a " + atom + " needs height2= (its tall posts) and takes no spacer=");
            s.height2 = std::stod(arg["height2"]);
        } else {
            if ((atom == "stack") == arg["height2"].empty() || (atom == "stack") == arg["spacer"].empty())
                throw std::invalid_argument("height2= and spacer= are for a stack, and a stack needs both");
            if (atom == "stack") {
                s.height2 = std::stod(arg["height2"]);
                s.spacer = std::stod(arg["spacer"]);
            }
        }
        s.wavelengths = parse_list(arg["wavelengths"]);
        s.n_atom = parse_indices(arg["post"], s.wavelengths.size());
        s.n_substrate = parse_indices(arg["substrate"], s.wavelengths.size());
        s.n_top = parse_indices(arg["top"], s.wavelengths.size());
        const std::string lattice = arg["lattice"], from = arg["from"];
        if (lattice != "square" && lattice != "hexagonal") throw std::invalid_argument("lattice is square or hexagonal");
        if (from != "substrate" && from != "top") throw std::invalid_argument("from is substrate or top");
        if (arg["rule"] != "normal-vector" && arg["rule"] != "laurent") throw std::invalid_argument("rule is normal-vector or laurent");
        s.hexagonal = lattice == "hexagonal";
        s.from_substrate = from == "substrate";
        s.laurent = arg["rule"] == "laurent";
        s.orders = std::stoi(arg["orders"]);
        s.threads = std::stoi(arg["threads"]);

        if (atom != "post" || !arg["thetas"].empty()) {
            if (!arg["thetas"].empty()) {
                s.thetas = parse_list(arg["thetas"]);
                s.phis = parse_list(arg["phis"]);
            }
            const std::vector<ms::LibraryRow> rows = ms::solve_library(s);
            ms::write_library(s, rows, arg["out"]);
            std::printf("%zu solves written to %s (symmetry %s)\n", 2 * rows.size(), arg["out"].c_str(),
                        ms::symmetry_name(ms::atom_symmetry(s.atom, s.params, s.hexagonal)).c_str());
            return 0;
        }

        // The post table, at normal incidence.
        const std::vector<double>& radii = s.params[0];
        std::vector<rcwa::Job> jobs;
        for (size_t w = 0; w < s.wavelengths.size(); ++w)
            for (double r : radii) {
                const rcwa::cd e_sub = s.n_substrate[w] * s.n_substrate[w], e_top = s.n_top[w] * s.n_top[w];
                rcwa::Stack st{s.period, s.from_substrate ? e_sub : e_top, s.from_substrate ? e_top : e_sub, {}};
                st.period_y = s.hexagonal ? s.period * std::sqrt(3.0) : s.period;
                st.layers.push_back(ms::atom_layer("post", {r}, s.height, s.period, s.hexagonal, s.n_atom[w] * s.n_atom[w], e_top));
                jobs.push_back({st, {s.wavelengths[w], 0.0, 0.0, 1.0, 0.0}, ms::lattice_options(s.orders, s.hexagonal, s.laurent)});
            }
        const std::vector<rcwa::Result> results = rcwa::solve_all(jobs, s.threads);
        std::ofstream f(arg["out"]);
        if (!f) throw std::runtime_error("cannot write " + arg["out"]);
        f << "wavelength,radius,T,T00,t_re,t_im,phase_deg\n";
        size_t k = 0;
        for (double lam : s.wavelengths) {
            double first = 0, last = 0;
            for (size_t i = 0; i < radii.size(); ++i, ++k) {
                const rcwa::Result& res = results[k];
                rcwa::Order zero{};
                for (const auto& o : res.orders)
                    if (o.m == 0 && o.n == 0) zero = o;
                double ph = std::arg(zero.ts) * 180 / pi;
                if (i == 0) first = ph;
                else ph += 360 * std::round((last - ph) / 360);  // unwrap along the radius
                last = ph;
                char line[200];
                std::snprintf(line, sizeof line, "%g,%g,%.10f,%.10f,%.10f,%.10f,%.6f\n", lam, radii[i], res.T, zero.T,
                              zero.ts.real(), zero.ts.imag(), ph - first);
                f << line;
            }
        }
        std::printf("%zu solves written to %s\n", jobs.size(), arg["out"].c_str());
    } catch (const std::exception& e) {
        std::fprintf(stderr, "library: %s\n", e.what());
        return 1;
    }
    return 0;
}
