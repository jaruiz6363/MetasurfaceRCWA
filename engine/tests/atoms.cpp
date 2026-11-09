// Meta-atom libraries (engine/include/metasurface/atoms.hpp, metasurface.hpp): each kind of atom
// solved into a small library, written, loaded back and looked up, against direct solves.
//
// 1. The fold by the stated symmetry: at azimuths outside the range the library covers, which
//    fold onto its grid, the lookup must equal a direct solve at that azimuth. This checks the
//    symmetry each atom claims (C4v, C6v, C2v, C2) and the sign change a mirror makes.
// 2. At the library's own grid points the lookup returns the solve, to the 10 decimals written.
// 3. The symmetry written for each atom, and the lookup refusing a point outside the library or a
//    wrong number of parameters.
// 4. Atoms that make no sense are refused: a cross wider than long, a ring whose hole is as large
//    as the ring, an atom reaching its neighbors, an unknown atom.
// 5. The example libraries, round posts and supercells, written before atoms, still load, as
//    round posts (C4v) and supercells (C1v).
//
//   atoms [examples/libraries]
#include "metasurface/atoms.hpp"
#include "metasurface/metasurface.hpp"
#include "rcwa/rcwa.hpp"

#include <cmath>
#include <cstdio>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

int failures = 0;

void check(bool ok, const std::string& what) {
    std::printf("%s %s\n", ok ? "  ok  " : "  FAIL", what.c_str());
    if (!ok) ++failures;
}

double diff(const ms::Jones& a, const ms::Jones& b) {
    double d = 0;
    for (size_t k = 0; k < 4; ++k) d = std::max(d, std::abs(a[k] - b[k]));
    return d;
}

// The zero order's Jones matrix, solved directly, as solve_library solves it.
ms::Jones direct(const ms::LibrarySpec& s, const std::vector<double>& q, double theta, double phi) {
    ms::LibrarySpec one = s;
    one.params.clear();
    for (double x : q) one.params.push_back({x});
    one.thetas = {theta};
    one.phis = {phi};
    one.wavelengths = {s.wavelengths[0]};
    one.n_atom = {s.n_atom[0]};
    one.n_substrate = {s.n_substrate[0]};
    one.n_top = {s.n_top[0]};
    return ms::solve_library(one).at(0).j;
}

struct Case {
    std::string name, atom;
    bool hexagonal;
    std::vector<std::vector<double>> params;
    std::vector<double> phis;
    std::string symmetry;
    std::vector<double> queries;  // azimuths outside the range, folding onto the grid
    bool laurent = false;
    double tol = 1e-9;
};

}  // namespace

int main(int argc, char** argv) {
    const std::vector<Case> cases{
        {"round posts, square", "post", false, {{90}}, {0, 15, 30, 45}, "C4v", {105, 60, 330}},
        {"rings, square", "ring", false, {{150}, {0.5}}, {0, 15, 30, 45}, "C4v", {75, 195}},
        {"holes, hexagonal, Laurent's rule", "hole", true, {{120}}, {0, 15, 30}, "C6v", {45, 75, 195, 315}, true},
        {"holes, hexagonal", "hole", true, {{120}}, {0, 15, 30}, "C6v", {45, 75, 195, 315}, false, 1e-7},
        {"squares, hexagonal", "square", true, {{160}}, {0, 30, 60, 90}, "C2v", {120, 240, 330}},
        {"crosses, square", "cross", false, {{260}, {80}}, {0, 15, 30, 45}, "C4v", {60, 165, 285}},
        {"fins at 0 degrees, square", "fin", false, {{260}, {80}, {0}}, {0, 30, 60, 90}, "C2v", {150, 240, 300}},
        {"fins at 30 degrees, square", "fin", false, {{260}, {80}, {30}}, {0, 30, 60, 90, 120, 150, 180}, "C2", {210, 300, -90}},
        {"ellipses at 25 degrees, hexagonal", "ellipse", true, {{120}, {60}, {25}}, {0, 60, 120, 180}, "C2", {240, 300}},
    };
    const std::string file = "atoms_check.csv";
    for (const Case& c : cases) {
        std::printf("%s\n", c.name.c_str());
        ms::LibrarySpec s;
        s.atom = c.atom;
        s.params = c.params;
        s.wavelengths = {633};
        s.thetas = {0, 20};
        s.phis = c.phis;
        s.n_atom = {2.4};
        s.n_substrate = {1.46};
        s.n_top = {1.0};
        s.period = 400;
        s.height = 500;
        s.hexagonal = c.hexagonal;
        s.orders = 4;
        s.laurent = c.laurent;
        const std::vector<ms::LibraryRow> rows = ms::solve_library(s);
        ms::write_library(s, rows, file);
        const auto lib = ms::load(file);
        check(lib->error.empty(), "loads" + (lib->error.empty() ? "" : ": " + lib->error));
        if (!lib->error.empty()) continue;
        check(ms::symmetry_name(lib->symmetry) == c.symmetry, "symmetry " + ms::symmetry_name(lib->symmetry) + ", expected " + c.symmetry);
        check(lib->atom == c.atom && lib->names == ms::atom_kind(c.atom).parameters, "atom and parameter names");
        std::vector<double> q;
        for (const auto& g : c.params) q.push_back(g[0]);

        // 2. On the grid: the rows as solved, to the decimals written.
        double worst = 0;
        size_t k = 0;
        for (double th : s.thetas)
            for (double ph : s.phis) {
                ms::Jones j;
                if (!ms::jones(*lib, 633, q, th, ph, &j)) worst = 1;
                else worst = std::max(worst, diff(j, rows[k].j));
                ++k;
            }
        char line[200];
        std::snprintf(line, sizeof line, "the grid points: %.1e", worst);
        check(worst < 1e-9, line);

        // 1. Folded azimuths against direct solves.
        for (double ph : c.queries) {
            ms::Jones j;
            const bool found = ms::jones(*lib, 633, q, 20, ph, &j);
            const double d = found ? diff(j, direct(s, q, 20, ph)) : 1;
            std::snprintf(line, sizeof line, "phi %g folded, against a direct solve: %.1e", ph, d);
            check(d < c.tol, line);
        }
    }

    // 3. The lookup's refusals.
    {
        std::printf("lookup refusals\n");
        ms::LibrarySpec s;
        s.atom = "fin";
        s.params = {{200}, {60, 80}, {0, 30}};
        s.wavelengths = {633};
        s.n_atom = {2.4};
        s.n_substrate = {1.46};
        s.n_top = {1.0};
        s.orders = 3;
        ms::write_library(s, ms::solve_library(s), file);
        const auto lib = ms::load(file);
        ms::Jones j;
        check(lib->error.empty() && ms::symmetry_name(lib->symmetry) == "C2", "a fin library at 0 and 30 degrees is C2");
        check(ms::jones(*lib, 633, {200, 70, 15}, 0, 0, &j), "inside the grid: found");
        check(!ms::jones(*lib, 633, {200, 90, 15}, 0, 0, &j), "a width outside the grid: none");
        check(!ms::jones(*lib, 633, {200, 70}, 0, 0, &j), "two parameters for a fin: none");
        check(!ms::jones(*lib, 633, 70, 0, 0, &j), "one parameter for a fin: none");
        check(!ms::choose(*lib, 633).ok, "no choice of atoms from a library of several parameters, so far");
    }

    // 4. Atoms refused.
    std::printf("atoms refused\n");
    const auto refused = [](const std::string& atom, const std::vector<double>& q, bool hex) {
        try {
            ms::atom_layer(atom, q, 500, 400, hex, 2.4 * 2.4, 1.0);
        } catch (const std::invalid_argument&) {
            return true;
        }
        return false;
    };
    check(refused("cross", {100, 120}, false), "a cross wider than long");
    check(refused("ring", {150, 1.0}, false), "a ring whose hole is as large as the ring");
    check(refused("fin", {400, 60, 0}, false) && !refused("fin", {380, 60, 0}, false), "a fin reaching its neighbors along x");
    check(refused("square", {300}, true) && !refused("square", {300}, false), "a square reaching its hexagonal neighbors");
    check(refused("triangle", {100}, false), "an unknown atom");
    check(refused("post", {-10}, false), "a negative radius");

    // 5. Libraries from before atoms.
    if (argc > 1) {
        std::printf("libraries from before atoms\n");
        const std::string dir = argv[1];
        const auto posts = ms::load(dir + "/tio2_300.csv");
        check(posts->error.empty() && posts->atom == "post" && ms::symmetry_name(posts->symmetry) == "C4v" &&
                  posts->names == std::vector<std::string>{"radius"},
              "tio2_300.csv: round posts, C4v" + (posts->error.empty() ? "" : ": " + posts->error));
        const auto zones = ms::load(dir + "/tio2_300_supercells.csv");
        check(zones->error.empty() && zones->supercell && ms::symmetry_name(zones->symmetry) == "C1v",
              "tio2_300_supercells.csv: supercells, C1v" + (zones->error.empty() ? "" : ": " + zones->error));
    }
    std::remove(file.c_str());
    std::printf("%d failure(s)\n", failures);
    return failures == 0 ? 0 : 1;
}
