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
// 6. The geometric phase: fins chosen for a circular channel give, solved directly, the target
//    phase; the fin turns by half the phase; and the zone average keeps only the converted light.
// 7. At normal incidence the rows are the limit of oblique incidence along their azimuth (the frame
//    of s and p turns with phi there too), for every atom.
// 8. The choice for two targets: the same target twice gives the one-target choice on the
//    diagonal; each pair's atom costs no more than the one-target choices; and the design orders
//    of the example posts chosen for 532 and 633 nm.
// 9. A stack (two layers of posts) whose second layer is empty: its first layer and the top medium.
// 10. The choice for any number of targets: one target is choose(), two are choose_pair(), the
//    same target three times gives the one-target choice on the diagonal, and with three
//    wavelengths no cell's atom costs more than the one-target choices.
// 11. The smallest feature of every atom, in both lattices, against a brute force over sampled
//    outlines; and the choice under a limit on it: a limit of 0 changes nothing, every atom chosen
//    (for one target or three) meets the limit, and a limit no atom meets gives no choice.
//
//   atoms [examples/libraries]
#include "metasurface/atoms.hpp"
#include "metasurface/metasurface.hpp"
#include "rcwa/rcwa.hpp"

#include <algorithm>
#include <array>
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

// The outline of an atom centered at the origin, as points: n along each piece's boundary (a
// polygon's corners among them).
std::vector<std::array<double, 2>> outline(const std::string& atom, const std::vector<double>& q, int n) {
    std::vector<std::array<double, 2>> pts;
    const auto polygon = [&](const std::vector<std::array<double, 2>>& v) {
        for (size_t i = 0; i < v.size(); ++i) {
            const auto& a = v[i];
            const auto& b = v[(i + 1) % v.size()];
            const int m = n / int(v.size());
            for (int k = 0; k < m; ++k) pts.push_back({a[0] + (b[0] - a[0]) * k / m, a[1] + (b[1] - a[1]) * k / m});
        }
    };
    const auto turned = [](double x, double y, double deg) {
        const double c = std::cos(deg * ms::kPi / 180), s = std::sin(deg * ms::kPi / 180);
        return std::array<double, 2>{c * x - s * y, s * x + c * y};
    };
    if (atom == "post" || atom == "hole" || atom == "ring") {
        for (int k = 0; k < n; ++k) pts.push_back({q[0] * std::cos(2 * ms::kPi * k / n), q[0] * std::sin(2 * ms::kPi * k / n)});
    } else if (atom == "square" || atom == "fin") {
        const double a = q[0] / 2, b = (atom == "fin" ? q[1] : q[0]) / 2, t = atom == "fin" ? q[2] : 0;
        polygon({turned(a, b, t), turned(-a, b, t), turned(-a, -b, t), turned(a, -b, t)});
    } else if (atom == "ellipse") {
        for (int k = 0; k < n; ++k)
            pts.push_back(turned(q[0] * std::cos(2 * ms::kPi * k / n), q[1] * std::sin(2 * ms::kPi * k / n), q[2]));
    } else if (atom == "cross") {
        const double h = q[0] / 2, a = q[1] / 2;
        polygon({{h, -a}, {h, a}, {a, a}, {a, h}, {-a, h}, {-a, a}, {-h, a}, {-h, -a}, {-a, -a}, {-a, -h}, {a, -h}, {a, -a}});
    }
    return pts;
}

// 11a. smallest_feature against a brute force: the gaps as the least distance between sampled
//      outlines of the atom and its copies at every site within two periods, the solid widths and
//      openings by hand; for every atom in both lattices, and a few by hand.
void smallest_features() {
    struct F { std::string atom; std::vector<double> q; double period; bool hex; };
    const std::vector<F> fs{
        {"post", {130}, 300, false},           {"post", {55}, 300, true},           {"hole", {120}, 300, false},
        {"ring", {120, 0.4}, 300, false},      {"ring", {100, 0.8}, 300, true},     {"square", {210}, 300, false},
        {"square", {150}, 300, true},          {"cross", {250, 60}, 300, false},    {"cross", {170, 50}, 300, true},
        {"fin", {230, 100, 0}, 300, false},    {"fin", {230, 100, 30}, 300, false}, {"fin", {260, 60, 57}, 300, false},
        {"fin", {200, 70, 20}, 300, true},     {"ellipse", {130, 50, 0}, 300, false},
        {"ellipse", {125, 70, 33}, 300, false}, {"ellipse", {120, 40, 75}, 300, true},
    };
    double worst = 0;
    bool ok = true;
    for (const F& f : fs) {
        const auto pts = outline(f.atom, f.q, 1500);
        const double hy = f.hex ? f.period * std::sqrt(3.0) / 2 : f.period;
        double gap = 1e300;
        for (int i = -2; i <= 2; ++i)
            for (int j = -2; j <= 2; ++j) {
                if (i == 0 && j == 0) continue;
                const double dx = f.hex ? f.period * (i + 0.5 * (j & 1)) : f.period * i, dy = hy * j;
                for (const auto& a : pts)
                    for (const auto& b : pts) gap = std::min(gap, std::hypot(b[0] + dx - a[0], b[1] + dy - a[1]));
            }
        double width;  // the narrowest solid part or opening
        if (f.atom == "post" || f.atom == "hole") width = 2 * f.q[0];
        else if (f.atom == "ring") width = std::min({2 * f.q[0], f.q[0] * (1 - f.q[1]), 2 * f.q[0] * f.q[1]});
        else if (f.atom == "square") width = f.q[0];
        else if (f.atom == "cross") width = f.q[1];
        else if (f.atom == "fin") width = std::min(f.q[0], f.q[1]);
        else width = 2 * std::min(f.q[0], f.q[1]);
        const double want = std::min(gap, width), got = ms::smallest_feature(f.atom, f.q, f.period, f.hex);
        worst = std::max(worst, std::abs(got - want));
        ok = ok && got <= want + 1e-9 && want - got < 0.02;  // the sampled outlines can only be farther apart
    }
    char line[200];
    std::snprintf(line, sizeof line, "%zu atoms, both lattices, against sampled outlines: worst difference %.1e nm", fs.size(), worst);
    check(ok, line);
    const double hex_post = ms::smallest_feature("post", {100}, 300, true), gap_post = ms::smallest_feature("post", {130}, 300, false);
    const double fin = ms::smallest_feature("fin", {230, 100, 0}, 300, false), none = ms::smallest_feature("post", {0}, 300, false);
    const double stack = ms::smallest_feature("stack", {150, 60}, 400, false);
    check(hex_post == 100 && gap_post == 40 && fin == 70 && std::isinf(none) && stack == 100,
          "by hand: posts 100 and 40 nm, a fin 70 nm from its neighbor, no atom none, a stack its tighter layer");
}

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
        {"stacked posts, square", "stack", false, {{90}, {120}}, {0, 15, 30, 45}, "C4v", {105, 60, 330}},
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
        if (c.atom == "stack") {
            s.height2 = 300;
            s.spacer = 400;
        }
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

        // 1. Folded azimuths against direct solves, oblique and at normal incidence (where the
        //    rows' s and p are their limit along phi).
        for (double th : {20.0, 0.0})
            for (double ph : c.queries) {
                ms::Jones j;
                const bool found = ms::jones(*lib, 633, q, th, ph, &j);
                const double d = found ? diff(j, direct(s, q, th, ph)) : 1;
                std::snprintf(line, sizeof line, "theta %g, phi %g folded, against a direct solve: %.1e", th, ph, d);
                check(d < c.tol, line);
            }

        // 7. Normal incidence is the limit of oblique incidence along each phi: the frame turns
        //    with phi at theta = 0 too, so a row at theta = 0 is the row at theta -> 0.
        worst = 0;
        for (double ph : c.phis) worst = std::max(worst, diff(direct(s, q, 0, ph), direct(s, q, 0.01, ph)));
        std::snprintf(line, sizeof line, "theta 0 against theta 0.01 at each phi: %.1e", worst);
        check(worst < 1e-3, line);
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
        ms::Channel ch;
        check(!ms::parse_channel("x+iy>z", &ch) && !ms::parse_channel("circular", &ch) && ms::parse_channel("x", &ch) &&
                  ch.name == "x>x",
              "channels: x is x>x; z and circular are not channels");
    }

    // 6. The geometric phase: fins 230 by 100, 700 tall, in a 300 lattice, at angles every 7.5
    //    degrees, normal incidence, chosen for a circular channel. Each chosen fin, solved directly,
    //    must give the target phase in that channel, to the lookup's interpolation in angle (5
    //    degrees with steps of 15, 2.6 with 7.5, 1.4 with 5); the fin must turn by half the phase;
    //    and the zone average must hold the converted light. The unconverted light averages out;
    //    the other conversion leaves 0.024 of amplitude, because in a square lattice a turned fin
    //    is not exactly the fin turned (its conversion varies by 8% with angle, its phase by 3.5
    //    degrees from twice the angle).
    {
        std::printf("geometric phase\n");
        ms::LibrarySpec s;
        s.atom = "fin";
        s.params = {{230}, {100}, {}};
        for (int k = 0; k <= 24; ++k) s.params[2].push_back(7.5 * k);
        s.wavelengths = {633};
        s.n_atom = {2.4};
        s.n_substrate = {1.46};
        s.n_top = {1.0};
        s.period = 300;
        s.height = 700;
        s.orders = 4;
        ms::write_library(s, ms::solve_library(s), file);
        const auto lib = ms::load(file);
        const double scale = std::sqrt(1.0 / 1.46);
        for (const char* name : {"x+iy>x-iy", "x-iy>x+iy"}) {
            ms::Channel ch;
            ms::parse_channel(name, &ch);
            const ms::Choice c = ms::choose(*lib, 633, ch);
            if (!c.ok) {
                check(false, std::string(name) + ": a choice");
                continue;
            }
            double worst = 0, amin = 1e9, amax = 0, turn = 0;
            for (int k = 0; k < 12; ++k) {
                const double psi = 2 * ms::kPi * (k + 0.5) / 12;
                const ms::cd a = ms::channel_amplitude(direct(s, ms::atom_for(c, psi), 0, 0), ch) * scale;
                worst = std::max(worst, std::abs(std::remainder(std::arg(a) - psi, 2 * ms::kPi)));
                amin = std::min(amin, std::abs(a));
                amax = std::max(amax, std::abs(a));
            }
            for (size_t b = 0; b < c.atoms.size(); ++b) turn += std::remainder(c.atoms[(b + 1) % c.atoms.size()][2] - c.atoms[b][2], 180.0);
            char line[200];
            std::snprintf(line, sizeof line, "%s: chosen fins solved directly give the target phase within %.2f degrees", name,
                          worst * 180 / ms::kPi);
            check(worst * 180 / ms::kPi < 3.5, line);
            std::snprintf(line, sizeof line, "%s: the fin turns %.1f degrees over a 2 pi zone (+-180: the geometric phase)", name, turn);
            check(std::abs(std::abs(turn) - 180) < 1e-6, line);
            std::snprintf(line, sizeof line, "%s: converted amplitude %.3f to %.3f", name, amin, amax);
            check(amin > 0.7 && amax - amin < 0.1, line);

            // The zone average in the circular channels.
            const auto Z = ms::zone_average(*lib, c);
            ms::Jones z;
            ms::jones(*Z, 633, 0.0, 0, 0, &z);
            ms::Channel other, same_in, same_out;
            const std::string n = name, in = n.substr(0, 4), out = n.substr(5);
            ms::parse_channel(out + ">" + in, &other);
            ms::parse_channel(in + ">" + in, &same_in);
            ms::parse_channel(out + ">" + out, &same_out);
            const double design = std::abs(ms::channel_amplitude(z, ch)) * scale;
            const double unconverted = std::max(std::abs(ms::channel_amplitude(z, same_in)), std::abs(ms::channel_amplitude(z, same_out))) * scale;
            const double reverse = std::abs(ms::channel_amplitude(z, other)) * scale;
            std::snprintf(line, sizeof line, "%s: zone average, design channel %.3f, unconverted %.1e, other conversion %.3f", name,
                          design, unconverted, reverse);
            check(design > 0.7 && unconverted < 1e-3 && reverse < 0.04, line);
        }
    }

    // 9. A stack whose second layer is empty is its first layer followed by the top medium, as thick
    //    as the spacer and the second layer: the same Jones matrix times e^{i kz d}, light from
    //    either side (which checks the order of the layers).
    std::printf("stacked posts\n");
    for (bool from_substrate : {true, false})
        for (double th : {0.0, 20.0}) {
            ms::LibrarySpec s;
            s.atom = "stack";
            s.wavelengths = {633};
            s.n_atom = {2.4};
            s.n_substrate = {1.46};
            s.n_top = {1.0};
            s.period = 400;
            s.height = 500;
            s.height2 = 300;
            s.spacer = 400;
            s.orders = 4;
            s.from_substrate = from_substrate;
            ms::LibrarySpec post = s;
            post.atom = "post";
            const double n_in = from_substrate ? 1.46 : 1.0, d = s.spacer + s.height2;
            const double kz = 2 * ms::kPi / 633 * std::sqrt(1.0 - std::pow(n_in * std::sin(th * ms::kPi / 180), 2));
            const ms::Jones a = direct(s, {90, 0}, th, 30), b = direct(post, {90}, th, 30);
            ms::Jones moved;
            for (size_t k = 0; k < 4; ++k) moved[k] = b[k] * std::polar(1.0, kz * d);
            char line[200];
            std::snprintf(line, sizeof line, "light from the %s, theta %g: an empty second layer, %.1e", from_substrate ? "substrate" : "top",
                          th, diff(a, moved));
            check(diff(a, moved) < 1e-9, line);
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

        // 8. The choice for two targets, with the example posts.
        std::printf("two targets\n");
        const int bins = 120;
        ms::Target t532{532, {}}, t633{633, {}};
        const ms::PairChoice same = ms::choose_pair(*posts, t633, t633, bins);
        const ms::Choice one = ms::choose(*posts, 633, ms::Channel{}, bins);
        bool diagonal = same.ok && one.ok;
        for (int b = 0; diagonal && b < bins; ++b) diagonal = same.atoms[size_t(b) * bins + size_t(b)] == one.atoms[size_t(b)];
        check(diagonal, "the same target twice: on the diagonal, the one-target choice");

        const ms::PairChoice two = ms::choose_pair(*posts, t532, t633, bins);
        const ms::Choice c532 = ms::choose(*posts, 532, ms::Channel{}, bins);
        std::vector<ms::cd> a1, a2;
        bool least = two.ok && c532.ok;
        for (int b1 = 0; least && b1 < bins; ++b1)
            for (int b2 = 0; least && b2 < bins; ++b2) {
                // The chosen atom costs no more than the one-target choices for either phase.
                const std::vector<std::vector<double>> q{two.atoms[size_t(b1) * bins + size_t(b2)], c532.atoms[size_t(b1)], one.atoms[size_t(b2)]};
                ms::amplitudes(*posts, q, 532, ms::Channel{}, &a1);
                ms::amplitudes(*posts, q, 633, ms::Channel{}, &a2);
                const ms::cd e1 = std::polar(1.0, 2 * ms::kPi * (b1 + 0.5) / bins), e2 = std::polar(1.0, 2 * ms::kPi * (b2 + 0.5) / bins);
                const auto cost = [&](size_t i) { return std::norm(a1[i] - e1) + std::norm(a2[i] - e2); };
                least = cost(0) <= cost(1) && cost(0) <= cost(2);
            }
        check(least, "532 and 633 nm: each pair's atom costs no more than either one-target choice");

        // The design orders at normal incidence: posts trace only a curve through the pairs, so
        // both wavelengths lose (0.41 at 532 nm and 0.71 at 633 nm, against 0.95 and 0.96 alone).
        double power[2];
        for (int k = 1; k <= 2; ++k) {
            const auto Z = ms::zone_average(*posts, two, k);
            const double w = k == 1 ? 532 : 633;
            ms::Jones j;
            double ni, ne;
            ms::media(*posts, w, &ni, &ne);
            power[k - 1] = Z->error.empty() && ms::jones(*Z, w, 0.0, 0, 0, &j) ? std::norm(ms::channel_amplitude(j, ms::Channel{})) * ne / ni : -1;
        }
        char line[200];
        std::snprintf(line, sizeof line, "design orders: %.3f at 532 nm, %.3f at 633 nm", power[0], power[1]);
        check(std::abs(power[0] - 0.407) < 0.002 && std::abs(power[1] - 0.706) < 0.002, line);

        // 10. The choice for any number of targets: one target is choose(); the same target three
        //     times gives the one-target choice on the diagonal; with 532, 633 and 700 nm each
        //     cell's atom costs no more than the one-target choices; and two targets give
        //     choose_pair's design orders.
        std::printf("several targets\n");
        const int nb = 12;
        const ms::MultiChoice m1 = ms::choose_targets(*posts, {t633}, nb);
        const ms::Choice c1 = ms::choose(*posts, 633, ms::Channel{}, nb);
        check(m1.ok && m1.atoms == c1.atoms, "one target: choose()");
        const ms::MultiChoice thrice = ms::choose_targets(*posts, {t633, t633, t633}, nb);
        bool diag = thrice.ok && thrice.atoms.size() == size_t(nb * nb * nb);
        for (int b = 0; diag && b < nb; ++b) diag = thrice.atoms[size_t((b * nb + b) * nb + b)] == c1.atoms[size_t(b)];
        check(diag, "the same target three times: on the diagonal, the one-target choice");

        const ms::Target t700{700, {}};
        const ms::MultiChoice three = ms::choose_targets(*posts, {t532, t633, t700}, nb);
        const double ws[3] = {532, 633, 700};
        std::vector<ms::Choice> alone;
        for (double w : ws) alone.push_back(ms::choose(*posts, w, ms::Channel{}, nb));
        bool cheapest = three.ok;
        std::vector<std::vector<ms::cd>> a(3);
        for (int b0 = 0; cheapest && b0 < nb; ++b0)
            for (int b1 = 0; cheapest && b1 < nb; ++b1)
                for (int b2 = 0; cheapest && b2 < nb; ++b2) {
                    const int bs[3] = {b0, b1, b2};
                    const std::vector<std::vector<double>> q{three.atoms[size_t((b0 * nb + b1) * nb + b2)], alone[0].atoms[size_t(b0)],
                                                             alone[1].atoms[size_t(b1)], alone[2].atoms[size_t(b2)]};
                    for (int k = 0; k < 3; ++k) ms::amplitudes(*posts, q, ws[k], ms::Channel{}, &a[size_t(k)]);
                    const auto cost = [&](size_t i) {
                        double c = 0;
                        for (int k = 0; k < 3; ++k) c += std::norm(a[size_t(k)][i] - std::polar(1.0, 2 * ms::kPi * (bs[k] + 0.5) / nb));
                        return c;
                    };
                    cheapest = cost(0) <= cost(1) && cost(0) <= cost(2) && cost(0) <= cost(3);
                }
        check(cheapest, "532, 633 and 700 nm: each cell's atom costs no more than any one-target choice");

        const ms::MultiChoice m2 = ms::choose_targets(*posts, {t532, t633}, bins);
        bool same_orders = m2.ok && m2.atoms == two.atoms;
        for (int k = 1; same_orders && k <= 2; ++k) {
            ms::Jones x, y;
            const double w = k == 1 ? 532 : 633;
            same_orders = ms::jones(*ms::zone_average(*posts, m2, k), w, 0.0, 0, 0, &x) &&
                          ms::jones(*ms::zone_average(*posts, two, k), w, 0.0, 0, 0, &y) && diff(x, y) == 0;
        }
        check(same_orders, "two targets: choose_pair's atoms and design orders");

        // 11. The smallest feature, and the choice under a limit on it.
        std::printf("smallest feature\n");
        smallest_features();
        const double limit = 80;
        const ms::Choice free = ms::choose(*posts, 633), held = ms::choose(*posts, 633, ms::Channel{}, 3600, limit);
        check(ms::choose(*posts, 633, ms::Channel{}, 3600, 0).atoms == free.atoms, "a limit of 0: the choice without one");
        bool within = held.ok, changed = false;
        for (size_t b = 0; b < held.atoms.size(); ++b) {
            within = within && ms::smallest_feature(*posts, held.atoms[b]) >= limit - 1e-9;
            changed = changed || held.atoms[b] != free.atoms[b];
        }
        bool before = false;  // without the limit, some atom is under it
        for (const auto& q : free.atoms) before = before || ms::smallest_feature(*posts, q) < limit;
        check(within && changed && before, "posts chosen at 633 nm with an 80 nm limit: every atom within it");
        const ms::MultiChoice three_held = ms::choose_targets(*posts, {t532, t633, t700}, nb, limit);
        within = three_held.ok;
        for (const auto& q : three_held.atoms) within = within && ms::smallest_feature(*posts, q) >= limit - 1e-9;
        check(within, "three targets with the same limit: every atom within it");
        check(!ms::choose(*posts, 633, ms::Channel{}, 3600, 200).ok && !ms::choose_targets(*posts, {t633}, nb, 200).ok,
              "a limit no atom meets: no choice");
    }
    std::remove(file.c_str());
    std::printf("%d failure(s)\n", failures);
    return failures == 0 ? 0 : 1;
}
