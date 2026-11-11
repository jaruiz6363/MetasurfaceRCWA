// metasurface.hpp — a metasurface library (engine/tools/library, angle mode) and the choice of
// meta-atoms for a target phase: everything a ray tracer's metasurface surface needs that is not
// the ray tracer's own. docs/METASURFACE.md gives the model.
//
// THE LIBRARY. A CSV file: "# key=value" lines (lattice, period, height, incident, exit, atom,
// symmetry, ...), the column names, then one row per wavelength, meta-atom parameters, theta and
// phi on a complete grid, each with the zero order's Jones matrix t_ss, t_sp, t_ps, t_pp (first
// index out, second in). The columns are wavelength, the atom's parameters by name (radius for a
// round post; engine/include/metasurface/atoms.hpp lists the atoms), theta, phi, T_s, T_p and the
// Jones matrix. Lengths in nm, angles in degrees. s is z x k and p is k x s, for the incident wave
// and the transmitted one alike (the engine's convention, engine/include/rcwa/rcwa.hpp); at
// theta = 0, s = (-sin phi, cos phi, 0), the limit along the row's phi, so that the frame turns
// with phi at every theta (y at phi = 0, as the engine has it). A ray at normal incidence takes
// phi = 0.
//
// SYMMETRY. The file states the symmetry its cells share, lattice and meta-atom together, as Cn or
// Cnv: unchanged by turns of 360 / n degrees about z and, for Cnv, by the mirror y -> -y too (and
// so by mirrors every 180 / n degrees). A turn leaves the Jones matrix in s and p as it is; a
// mirror changes the sign of t_sp and t_ps. So the library need only cover phi from 0 to 180 / n
// (Cnv) or 360 / n (Cn), and any azimuth is folded into that range. Round posts are C4v in a
// square lattice and C6v in a hexagonal one; a fin turned by 30 degrees is C2. A file without the
// key, a post library from before atoms, is taken to be round posts.
//
// INTERPOLATION. Linear in each of wavelength, the parameters, theta and phi, of each entry's
// magnitude and phase (the phase along the shorter arc), so an atom's fast phase change with its
// size does not pull its magnitude down between grid points as linear interpolation of the
// complex value would.
#pragma once

#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <complex>
#include <cstdio>
#include <fstream>
#include <functional>
#include <limits>
#include <map>
#include <memory>
#include <mutex>
#include <sstream>
#include <string>
#include <tuple>
#include <vector>

namespace ms {

using cd = std::complex<double>;
constexpr double kPi = 3.14159265358979323846;

// t_ss, t_sp, t_ps, t_pp.
using Jones = std::array<cd, 4>;

// The symmetry of a library's cells: unchanged by turns of 360 / turns degrees about z and, if
// mirror, by the mirror y -> -y. Written Cn or Cnv, n = turns.
struct Symmetry {
    int turns = 4;
    bool mirror = true;
};

inline std::string symmetry_name(const Symmetry& s) { return "C" + std::to_string(s.turns) + (s.mirror ? "v" : ""); }

inline bool parse_symmetry(const std::string& t, Symmetry* s) {
    if (t.size() < 2 || t[0] != 'C' || !std::isdigit(static_cast<unsigned char>(t[1]))) return false;
    const std::string rest = t.substr(2);
    if (t[1] == '0' || (rest != "" && rest != "v")) return false;
    s->turns = t[1] - '0';
    s->mirror = rest == "v";
    return true;
}

// The azimuths a library of this symmetry covers: 0 to this many degrees.
inline double azimuth_range(const Symmetry& s) { return (s.mirror ? 180.0 : 360.0) / s.turns; }

struct Library {
    bool hexagonal = false;
    // A supercell library (engine/tools/supercell): the design order of a zone of N posts. Its one
    // parameter is 1 / N, its phi the azimuth from the zone's grating vector, folded by the one
    // mirror y -> -y (C1v) into 0..180. The file holds each Jones matrix in the engine's s and p,
    // which turn with the azimuth (s at 180 is minus s at 0); load() puts them in a basis fixed to
    // the grating, so that they can be interpolated in phi: in, e1 = the grating's y made normal
    // to the incident ray and e2 = k x e1; out, f1 and f2 the same for the order's direction.
    bool supercell = false;
    std::string atom = "post";                   // the meta-atom (atoms.hpp), or "supercell"
    std::vector<std::string> names;              // its parameters, as the columns name them
    Symmetry symmetry;
    double period = 0, height = 0;
    std::vector<double> n_incident, n_exit;      // per wavelength
    std::vector<double> wavelength, theta, phi;  // the grids, ascending
    std::vector<std::vector<double>> params;     // a grid per parameter, ascending
    std::vector<Jones> data;                     // by wavelength, each parameter, theta, phi; phi fastest
    std::string error;                           // why loading failed, if it did

    // A library of one parameter (round posts, supercells): the entry at grid points w, r, t, p.
    const Jones& at(size_t w, size_t r, size_t t, size_t p) const {
        return data[((w * params[0].size() + r) * theta.size() + t) * phi.size() + p];
    }
};

namespace detail {

inline std::vector<double> numbers(const std::string& s) {
    std::vector<double> v;
    std::stringstream in(s);
    std::string item;
    while (std::getline(in, item, ',')) v.push_back(std::stod(item));  // a complex index: its real part
    return v;
}

// Index of x in the ascending grid g, or -1.
inline int find(const std::vector<double>& g, double x) {
    for (size_t i = 0; i < g.size(); ++i)
        if (std::abs(g[i] - x) <= 1e-9 * (1 + std::abs(x))) return int(i);
    return -1;
}

inline void insert_sorted(std::vector<double>& g, double x) {
    if (find(g, x) >= 0) return;
    g.insert(std::upper_bound(g.begin(), g.end(), x), x);
}

// The bracket of x in g: i and the weight f of g[i + 1]; false if x is outside g.
inline bool bracket(const std::vector<double>& g, double x, size_t* i, double* f) {
    if (g.size() == 1) {
        *i = 0;
        *f = 0;
        return std::abs(x - g[0]) <= 1e-9 * (1 + std::abs(x));
    }
    if (x < g.front() - 1e-9 * (1 + std::abs(x)) || x > g.back() + 1e-9 * (1 + std::abs(x))) return false;
    size_t k = 0;
    while (k + 2 < g.size() && x > g[k + 1]) ++k;
    *i = k;
    *f = std::min(1.0, std::max(0.0, (x - g[k]) / (g[k + 1] - g[k])));
    return true;
}

// Between a and b, weight f of b: magnitude and phase each linearly, the phase the shorter way.
// Where one is zero, or they are opposite (b = -a, a sign the symmetry sets, as for t_sp at
// azimuths mirrored about a mirror plane, zero in between), linearly through zero: the shorter way
// is undefined there, and the entry does pass through zero.
inline cd blend(cd a, cd b, double f) {
    if (f == 0) return a;
    if (f == 1) return b;
    const double ma = std::abs(a), mb = std::abs(b);
    if (ma == 0 || mb == 0 || std::abs(a + b) <= 1e-12 * (ma + mb)) return a + f * (b - a);
    double d = std::arg(b) - std::arg(a);
    d -= 2 * kPi * std::round(d / (2 * kPi));
    return std::polar(ma + f * (mb - ma), std::arg(a) + f * d);
}

inline Jones blend(const Jones& a, const Jones& b, double f) {
    return {blend(a[0], b[0], f), blend(a[1], b[1], f), blend(a[2], b[2], f), blend(a[3], b[3], f)};
}

// A supercell library's Jones matrices from the engine's s and p (s = z x k, or y where k is along
// z; p = k x s; the same for the order) into the grating-fixed basis of Library::supercell. Rows
// whose order is evanescent stay as they are (zero).
inline void to_grating_basis(Library& L) {
    using V = std::array<double, 3>;
    const auto dot = [](const V& a, const V& b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; };
    const auto cross = [](const V& a, const V& b) {
        return V{a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
    };
    const auto unit = [&](V a) { const double n = std::sqrt(dot(a, a)); return V{a[0] / n, a[1] / n, a[2] / n}; };
    const auto normal_to = [&](const V& d) {   // the grating's y made normal to d
        const V y{0, 1, 0};
        const double c = dot(y, d);
        return unit(V{y[0] - c * d[0], y[1] - c * d[1], y[2] - c * d[2]});
    };
    const auto engine_s = [&](const V& d) {
        const V s = cross(V{0, 0, 1}, d);
        return dot(s, s) > 1e-24 ? unit(s) : V{0, 1, 0};
    };
    const double deg = kPi / 180;
    const std::vector<double>& inverse_n = L.params[0];
    for (size_t w = 0; w < L.wavelength.size(); ++w)
        for (size_t r = 0; r < inverse_n.size(); ++r)
            for (size_t t = 0; t < L.theta.size(); ++t)
                for (size_t p = 0; p < L.phi.size(); ++p) {
                    const double th = L.theta[t] * deg, ph = L.phi[p] * deg;
                    const V k{std::sin(th) * std::cos(ph), std::sin(th) * std::sin(ph), std::cos(th)};
                    const double ni = L.n_incident[w], ne = L.n_exit[w];
                    const double tx = (ni * k[0] + L.wavelength[w] * inverse_n[r] / L.period) / ne, ty = ni * k[1] / ne;
                    if (tx * tx + ty * ty >= 1) continue;
                    const V d{tx, ty, std::sqrt(1 - tx * tx - ty * ty)};
                    const V s = engine_s(k), pk = cross(k, s), s1 = engine_s(d), p1 = cross(d, s1);
                    const V e1 = normal_to(k), e2 = cross(k, e1), f1 = normal_to(d), f2 = cross(d, f1);
                    const double M[2][2] = {{dot(s, e1), dot(s, e2)}, {dot(pk, e1), dot(pk, e2)}};   // engine in <- fixed in
                    const double Q[2][2] = {{dot(f1, s1), dot(f1, p1)}, {dot(f2, s1), dot(f2, p1)}};   // fixed out <- engine out
                    Jones& j = L.data[((w * inverse_n.size() + r) * L.theta.size() + t) * L.phi.size() + p];
                    const cd J[2][2] = {{j[0], j[1]}, {j[2], j[3]}};
                    cd F[2][2] = {};
                    for (int a = 0; a < 2; ++a)
                        for (int b = 0; b < 2; ++b)
                            for (int c = 0; c < 2; ++c)
                                for (int e = 0; e < 2; ++e) F[a][b] += Q[a][c] * J[c][e] * M[e][b];
                    j = {F[0][0], F[0][1], F[1][0], F[1][1]};
                }
}

// A supercell library may leave azimuths out where they cost too much (a wide zone off the mirror):
// each one missing is filled from the azimuths on either side, at the same wavelength, width and
// theta, as the surface would interpolate them. Every (wavelength, width, theta) needs phi 0 and 180.
inline void fill_phi(Library& L, const std::vector<bool>& seen) {
    const size_t P = L.phi.size();
    for (size_t base = 0; base < L.data.size(); base += P) {
        if (!seen[base] || !seen[base + P - 1]) throw std::runtime_error("a supercell width without phi 0 and 180");
        for (size_t p = 1; p + 1 < P; ++p) {
            if (seen[base + p]) continue;
            size_t a = p - 1, b = p + 1;
            while (!seen[base + a]) --a;
            while (!seen[base + b]) ++b;
            const double f = (L.phi[p] - L.phi[a]) / (L.phi[b] - L.phi[a]);
            for (int e = 0; e < 4; ++e) L.data[base + p][e] = blend(L.data[base + a][e], L.data[base + b][e], f);
        }
    }
}

}  // namespace detail

// Reads a library; on failure, Library::error says why and the data are empty.
inline std::shared_ptr<const Library> load(const std::string& path) {
    auto lib = std::make_shared<Library>();
    std::ifstream f(path);
    if (!f) {
        lib->error = "cannot open " + path;
        return lib;
    }
    try {
        std::string line;
        bool columns = false;
        struct Row { double w; std::vector<double> q; double t, p; Jones j; };
        std::vector<Row> rows;
        std::map<std::string, std::string> keys;
        while (std::getline(f, line)) {
            if (!line.empty() && line.back() == '\r') line.pop_back();
            if (line.empty()) continue;
            if (line[0] == '#') {
                const auto eq = line.find('=');
                if (eq != std::string::npos) {
                    size_t a = 1;
                    while (a < eq && line[a] == ' ') ++a;
                    keys[line.substr(a, eq - a)] = line.substr(eq + 1);
                }
                continue;
            }
            if (!columns) {
                // wavelength, the parameters, theta, phi, ...; a supercell library: posts, wavelength, theta, phi, ...
                lib->supercell = line.rfind("posts,wavelength,theta,phi,", 0) == 0;
                const size_t angles = line.find(",theta,phi,");
                if (lib->supercell) {
                    lib->names = {"1/N"};
                } else if (line.rfind("wavelength,", 0) == 0 && angles != std::string::npos && angles > 10) {
                    std::stringstream in(line.substr(11, angles - 11));
                    std::string name;
                    while (std::getline(in, name, ',')) lib->names.push_back(name);
                } else {
                    lib->error = "not a library in angle mode (engine/tools/library thetas=...) or of supercells: " + path;
                    return lib;
                }
                columns = true;
                continue;
            }
            const std::vector<double> v = detail::numbers(line);
            const size_t P = lib->names.size();
            if (v.size() != P + 13) throw std::runtime_error("a row without " + std::to_string(P + 13) + " numbers: " + line);
            const double* m = &v[P + 5];
            const Jones j{cd(m[0], m[1]), cd(m[2], m[3]), cd(m[4], m[5]), cd(m[6], m[7])};
            if (lib->supercell) rows.push_back({v[1], {1.0 / v[0]}, v[2], v[3], j});
            else rows.push_back({v[0], std::vector<double>(v.begin() + 1, v.begin() + 1 + long(P)), v[P + 1], v[P + 2], j});
        }
        if (!columns) throw std::runtime_error("no column names");
        for (const char* k : {"lattice", "period", "height", "incident", "exit"})
            if (!keys.count(k)) throw std::runtime_error(std::string("the header has no ") + k);
        lib->hexagonal = keys["lattice"] == "hexagonal";
        lib->period = std::stod(keys["period"]);
        lib->height = std::stod(keys["height"]);
        lib->atom = lib->supercell ? "supercell" : keys.count("atom") ? keys["atom"] : "post";
        if (keys.count("symmetry")) {
            if (!parse_symmetry(keys["symmetry"], &lib->symmetry)) throw std::runtime_error("symmetry is Cn or Cnv: " + keys["symmetry"]);
        } else {
            lib->symmetry = lib->supercell ? Symmetry{1, true} : lib->hexagonal ? Symmetry{6, true} : Symmetry{4, true};
        }
        if (!lib->supercell && (lib->hexagonal ? 6 : 4) % lib->symmetry.turns != 0)
            throw std::runtime_error("a " + keys["lattice"] + " lattice cannot have the symmetry " + keys["symmetry"]);
        lib->params.resize(lib->names.size());
        for (const Row& r : rows) {
            detail::insert_sorted(lib->wavelength, r.w);
            for (size_t i = 0; i < r.q.size(); ++i) detail::insert_sorted(lib->params[i], r.q[i]);
            detail::insert_sorted(lib->theta, r.t);
            detail::insert_sorted(lib->phi, r.p);
        }
        lib->n_incident = detail::numbers(keys["incident"]);
        lib->n_exit = detail::numbers(keys["exit"]);
        if (lib->n_incident.size() == 1) lib->n_incident.resize(lib->wavelength.size(), lib->n_incident[0]);
        if (lib->n_exit.size() == 1) lib->n_exit.resize(lib->wavelength.size(), lib->n_exit[0]);
        if (lib->n_incident.size() != lib->wavelength.size() || lib->n_exit.size() != lib->wavelength.size())
            throw std::runtime_error("the media's indices do not match the wavelengths");
        size_t n = lib->wavelength.size() * lib->theta.size() * lib->phi.size();
        for (const auto& g : lib->params) n *= g.size();
        if (rows.size() > n || (!lib->supercell && rows.size() != n))
            throw std::runtime_error("the rows are not a complete grid of wavelength, the parameters, theta and phi");
        lib->data.assign(n, Jones{});
        std::vector<bool> seen(n, false);
        for (const Row& r : rows) {
            size_t k = size_t(detail::find(lib->wavelength, r.w));
            for (size_t i = 0; i < r.q.size(); ++i) k = k * lib->params[i].size() + size_t(detail::find(lib->params[i], r.q[i]));
            k = (k * lib->theta.size() + size_t(detail::find(lib->theta, r.t))) * lib->phi.size() + size_t(detail::find(lib->phi, r.p));
            if (seen[k]) throw std::runtime_error("a row appears twice");
            seen[k] = true;
            lib->data[k] = r.j;
        }
        if (lib->supercell) {
            detail::to_grating_basis(*lib);
            detail::fill_phi(*lib, seen);
        }
        const double fold = azimuth_range(lib->symmetry);
        if (lib->theta.front() != 0) throw std::runtime_error("the library needs theta = 0");
        if (lib->phi.size() > 1 && (lib->phi.front() > 1e-9 || lib->phi.back() < fold - 1e-9))
            throw std::runtime_error("phi must run from 0 to " + std::to_string(int(fold)) + " degrees for the symmetry " +
                                     symmetry_name(lib->symmetry));
    } catch (const std::exception& e) {
        auto bad = std::make_shared<Library>();
        bad->error = path + ": " + e.what();
        return bad;
    }
    return lib;
}

// The Jones matrix of the meta-atom with parameters q (in the library's order) at wavelength w
// (nm), for incidence at theta from the normal (degrees, in the incident medium) in the plane at
// azimuth phi from the lattice's x axis. False if w, a parameter or theta is outside the library.
inline bool jones(const Library& L, double w, const std::vector<double>& q, double theta, double phi, Jones* out) {
    if (q.size() != L.params.size()) return false;
    // Fold the azimuth: turns, then a mirror.
    const double turn = 360.0 / L.symmetry.turns, half = turn / 2;
    double a = std::fmod(phi, turn);
    if (a < 0) a += turn;
    bool mirrored = false;
    if (L.symmetry.mirror && a > half) {
        a = turn - a;
        mirrored = true;
    }
    if (L.phi.size() == 1) a = L.phi[0];  // a library at one azimuth: taken as it is
    // The grids from the outermost: wavelength, the parameters, theta, phi.
    std::vector<const std::vector<double>*> g{&L.wavelength};
    std::vector<double> x{w};
    for (size_t k = 0; k < q.size(); ++k) g.push_back(&L.params[k]), x.push_back(q[k]);
    g.push_back(&L.theta), x.push_back(theta);
    g.push_back(&L.phi), x.push_back(a);
    const size_t D = g.size();
    std::vector<size_t> i(D), stride(D);
    std::vector<double> f(D);
    for (size_t d = 0; d < D; ++d)
        if (!detail::bracket(*g[d], x[d], &i[d], &f[d])) return false;
    stride[D - 1] = 1;
    for (size_t d = D - 1; d > 0; --d) stride[d - 1] = stride[d] * g[d]->size();
    // Blended from the innermost grid out: phi, theta, the last parameter, ..., wavelength.
    const std::function<Jones(size_t, size_t)> at = [&](size_t d, size_t base) -> Jones {
        if (d == D) return L.data[base];
        const Jones lo = at(d + 1, base + i[d] * stride[d]);
        if (f[d] == 0) return lo;
        return detail::blend(lo, at(d + 1, base + std::min(i[d] + 1, g[d]->size() - 1) * stride[d]), f[d]);
    };
    Jones j = at(0, 0);
    if (mirrored) {
        j[1] = -j[1];
        j[2] = -j[2];
    }
    *out = j;
    return true;
}

// A library of one parameter: the post of radius r (nm), or for a supercell library 1 / N.
inline bool jones(const Library& L, double w, double r, double theta, double phi, Jones* out) {
    return jones(L, w, std::vector<double>{r}, theta, phi, out);
}

// The media's indices at wavelength w (nm), linearly between the library's.
inline void media(const Library& L, double w, double* n_incident, double* n_exit) {
    size_t i;
    double f;
    if (!detail::bracket(L.wavelength, w, &i, &f)) {
        i = w < L.wavelength.front() ? 0 : L.wavelength.size() - 1;
        f = 0;
    }
    const size_t j = std::min(i + 1, L.wavelength.size() - 1);
    *n_incident = L.n_incident[i] + f * (L.n_incident[j] - L.n_incident[i]);
    *n_exit = L.n_exit[i] + f * (L.n_exit[j] - L.n_exit[i]);
}

// THE DESIGN CHANNEL: the polarization the target phase is meant for, going in and coming out, at
// normal incidence. Written "in>out", each x, y, x+iy or x-iy (field components along the lattice's
// x and y, in exp(-i w t), normalized; x+iy turns from x towards y in time); "y" is "y>y".
//   y>y (the default), x>x   an atom that keeps a linear polarization, such as a round post
//   x+iy>x-iy, x-iy>x+iy     the geometric (Pancharatnam-Berry) phase of a turned fin: circular in,
//                            the opposite circular out, the phase twice the fin's angle
// The channel's amplitude is out^H J in, J in x and y. At normal incidence the engine's s is y and
// its p is -x, in and out, so J_xx = t_pp, J_xy = -t_ps, J_yx = -t_sp, J_yy = t_ss.
struct Channel {
    std::array<cd, 2> in{0.0, 1.0}, out{0.0, 1.0};  // x and y components
    std::string name = "y>y";
};

inline bool parse_channel(const std::string& text, Channel* c) {
    const auto vector = [](const std::string& s, std::array<cd, 2>* v) {
        const double h = std::sqrt(0.5);
        if (s == "x") *v = {1.0, 0.0};
        else if (s == "y") *v = {0.0, 1.0};
        else if (s == "x+iy") *v = {h, cd(0, h)};
        else if (s == "x-iy") *v = {h, cd(0, -h)};
        else return false;
        return true;
    };
    const size_t gt = text.find('>');
    const std::string a = gt == std::string::npos ? text : text.substr(0, gt), b = gt == std::string::npos ? text : text.substr(gt + 1);
    if (!vector(a, &c->in) || !vector(b, &c->out)) return false;
    c->name = a + ">" + b;
    return true;
}

// The amplitude of channel ch in the Jones matrix j (the engine's s and p, at normal incidence).
inline cd channel_amplitude(const Jones& j, const Channel& ch) {
    const cd J[2][2] = {{j[3], -j[2]}, {-j[1], j[0]}};
    cd a = 0;
    for (int o = 0; o < 2; ++o)
        for (int i = 0; i < 2; ++i) a += std::conj(ch.out[size_t(o)]) * J[o][i] * ch.in[size_t(i)];
    return a;
}

// THE CHOICE OF META-ATOMS. For a target phase psi, the atom whose amplitude in the design channel
// at normal incidence and the design wavelength, scaled so its square is the power transmitted
// (a sqrt(n_exit / n_incident)), is nearest e^{i psi} in the complex plane: nearest in phase and
// transmission together. Tabulated over psi in `bins` steps, searching every combination of the
// parameters on a grid finer than the library's: 20 steps to each of its intervals for a library
// of one parameter, 8 for more. For a fin library in a circular channel the search finds both the
// width that converts best and the angle that gives the phase. Every choice takes min_feature
// (nm, 0 for none): it searches only the atoms whose smallest feature is at least that, so a
// fabrication limit is part of the choice, not a cut made after it; a choice from none is not ok.
struct Choice {
    std::vector<std::vector<double>> atoms;  // per phase bin, the atom's parameters
    bool ok = false;
};

// THE SMALLEST FEATURE of an atom in its lattice: the narrowest part of it that must be made,
// solid or empty. That is the least of
//   its solid widths   a post's diameter, a ring's wall (r (1 - ratio)) and outer diameter, a
//                      square's or fin's narrower side, a cross's arm width, an ellipse's minor
//                      axis, the wall between two holes;
//   its openings       a hole's diameter, a ring's hole;
//   its gaps           the least distance between the atom and its copy at each neighboring
//                      lattice site (square: the 4 sites along the sides and the diagonals, by
//                      symmetry; hexagonal: the 6 of the first two rings), exactly, for every
//                      atom: translates of a convex shape K are dist(d, K - K) apart, K - K being
//                      K doubled for the centrally symmetric shapes here; a cross is two arms,
//                      each pair's difference again a rectangle.
// A stack takes the least over its two layers. An atom of size 0 (no atom, or a layer left empty)
// has nothing to make: its features are infinite, and so is a supercell's (not an atom). A ray
// tracer's choice can then leave out every atom whose smallest feature is under what can be
// made, min_feature below.
namespace detail {

// The distance from (x, y) to the centered rectangle of half sides a, b (0 inside).
inline double to_rectangle(double x, double y, double a, double b) {
    return std::hypot(std::max(0.0, std::abs(x) - a), std::max(0.0, std::abs(y) - b));
}

// The distance from (x, y) to the centered ellipse of semi-axes a along x and b along y (0
// inside): the nearest point (a cos t, b sin t) in the first quadrant, where the distance's
// derivative in t, x a sin t - y b cos t + (b^2 - a^2) sin t cos t, changes sign once; found by
// bisection, a fixed 200 steps so that a port finds the same.
inline double to_ellipse(double x, double y, double a, double b) {
    x = std::abs(x);
    y = std::abs(y);
    if ((x / a) * (x / a) + (y / b) * (y / b) <= 1) return 0;
    double lo = 0, hi = kPi / 2;
    for (int k = 0; k < 200; ++k) {
        const double t = 0.5 * (lo + hi);
        if (x * a * std::sin(t) - y * b * std::cos(t) + (b * b - a * a) * std::sin(t) * std::cos(t) < 0) lo = t;
        else hi = t;
    }
    const double t = 0.5 * (lo + hi);
    return std::hypot(x - a * std::cos(t), y - b * std::sin(t));
}

// (x, y) turned by -angle degrees: into the frame of a shape turned by angle.
inline void unturn(double angle, double* x, double* y) {
    const double c = std::cos(angle * kPi / 180), s = std::sin(angle * kPi / 180);
    const double u = c * *x + s * *y, v = -s * *x + c * *y;
    *x = u;
    *y = v;
}

// The neighboring lattice sites, one of each pair +-d.
inline std::vector<std::array<double, 2>> neighbors(double period, bool hexagonal) {
    const double P = period, h = std::sqrt(3.0) / 2;
    if (hexagonal) return {{P, 0}, {P / 2, P * h}, {-P / 2, P * h}, {0, 2 * P * h}, {1.5 * P, P * h}, {1.5 * P, -P * h}};
    return {{P, 0}, {0, P}, {P, P}, {P, -P}};
}

}  // namespace detail

inline double smallest_feature(const std::string& atom, const std::vector<double>& q, double period, bool hexagonal) {
    const double inf = std::numeric_limits<double>::infinity();
    const auto sites = detail::neighbors(period, hexagonal);
    // A round atom of radius r: its diameter (solid, or a hole's opening) and the wall or gap
    // between it and its neighbors.
    const auto round = [&](double r) {
        if (!(r > 0)) return inf;
        double f = 2 * r;
        for (const auto& d : sites) f = std::min(f, std::hypot(d[0], d[1]) - 2 * r);
        return f;
    };
    if (atom == "post" || atom == "hole") return round(q.at(0));
    if (atom == "stack") return std::min(round(q.at(0)), round(q.at(1)));
    if (atom == "ring") {
        const double r = q.at(0), ratio = q.at(1);
        if (!(r > 0)) return inf;
        double f = std::min(round(r), r * (1 - ratio));
        if (ratio > 0) f = std::min(f, 2 * r * ratio);
        return f;
    }
    if (atom == "square" || atom == "fin" || atom == "ellipse") {
        // Half sides (or semi-axes) a along the shape's axis, b across, turned by angle.
        double a, b, angle = 0;
        if (atom == "square") a = b = q.at(0) / 2;
        else if (atom == "fin") a = q.at(0) / 2, b = q.at(1) / 2, angle = q.at(2);
        else a = q.at(0), b = q.at(1), angle = q.at(2);
        if (!(a > 0 && b > 0)) return inf;
        double f = 2 * std::min(a, b);
        for (const auto& d : sites) {
            double x = d[0], y = d[1];
            detail::unturn(angle, &x, &y);
            f = std::min(f, atom == "ellipse" ? detail::to_ellipse(x, y, 2 * a, 2 * b) : detail::to_rectangle(x, y, 2 * a, 2 * b));
        }
        return f;
    }
    if (atom == "cross") {
        // Two arms, half sides (h, a) along x and (a, h) along y; the difference of two arms is a
        // rectangle of their half sides summed.
        const double h = q.at(0) / 2, a = q.at(1) / 2;
        if (!(a > 0)) return inf;
        const double arms[2][2] = {{h, a}, {a, h}};
        double f = 2 * a;
        for (const auto& d : sites)
            for (const auto& u : arms)
                for (const auto& v : arms) f = std::min(f, detail::to_rectangle(d[0], d[1], u[0] + v[0], u[1] + v[1]));
        return f;
    }
    return inf;  // a supercell, or an atom without a rule
}

inline double smallest_feature(const Library& L, const std::vector<double>& q) {
    return L.supercell ? std::numeric_limits<double>::infinity() : smallest_feature(L.atom, q, L.period, L.hexagonal);
}

// The atoms the choice searches: every combination of the parameters on the finer grid, the last
// parameter fastest; with min_feature (nm), only those whose smallest feature is at least that.
inline std::vector<std::vector<double>> candidates(const Library& L, double min_feature = 0) {
    const int sub = L.params.size() == 1 ? 20 : 8;
    std::vector<std::vector<double>> fine;  // each parameter's finer grid
    for (const auto& g : L.params) {
        std::vector<double> f;
        for (size_t i = 0; i < g.size(); ++i)
            for (int k = 0; k < (i + 1 < g.size() ? sub : 1); ++k)
                f.push_back(g[i] + (i + 1 < g.size() ? (g[i + 1] - g[i]) * k / sub : 0.0));
        fine.push_back(f);
    }
    std::vector<std::vector<double>> qs{{}};  // every combination, the last parameter fastest
    for (const auto& f : fine) {
        std::vector<std::vector<double>> next;
        for (const auto& head : qs)
            for (double x : f) {
                next.push_back(head);
                next.back().push_back(x);
            }
        qs = next;
    }
    if (min_feature > 0) {
        std::vector<std::vector<double>> kept;
        for (auto& q : qs)
            if (smallest_feature(L, q) >= min_feature - 1e-9) kept.push_back(std::move(q));
        qs = std::move(kept);
    }
    return qs;
}

// Their amplitudes in channel ch at normal incidence and wavelength w, scaled so the square is the
// power transmitted; false if w is not in the library.
inline bool amplitudes(const Library& L, const std::vector<std::vector<double>>& qs, double w, const Channel& ch,
                       std::vector<cd>* ts) {
    double ni, ne;
    media(L, w, &ni, &ne);
    const double scale = std::sqrt(ne / ni);
    ts->clear();
    for (const auto& q : qs) {
        Jones j;
        if (!jones(L, w, q, 0, 0, &j)) return false;
        ts->push_back(channel_amplitude(j, ch) * scale);
    }
    return true;
}

inline Choice choose(const Library& L, double design_nm, const Channel& ch = Channel{}, int bins = 3600, double min_feature = 0) {
    Choice c;
    if (L.params.empty() || L.supercell) return c;
    const auto qs = candidates(L, min_feature);
    if (qs.empty()) return c;  // nothing can be made
    std::vector<cd> ts;
    if (!amplitudes(L, qs, design_nm, ch, &ts)) return c;
    c.atoms.resize(size_t(bins));
    for (int b = 0; b < bins; ++b) {
        const cd target = std::polar(1.0, 2 * kPi * (b + 0.5) / bins);
        size_t best = 0;
        for (size_t i = 1; i < ts.size(); ++i)
            if (std::norm(ts[i] - target) < std::norm(ts[best] - target)) best = i;
        c.atoms[size_t(b)] = qs[best];
    }
    c.ok = true;
    return c;
}

// The atom chosen for target phase psi (radians).
inline const std::vector<double>& atom_for(const Choice& c, double psi) {
    const int bins = int(c.atoms.size());
    double u = std::fmod(psi / (2 * kPi), 1.0);
    if (u < 0) u += 1;
    return c.atoms[size_t(std::min(bins - 1, int(u * bins)))];
}

// A library of one parameter: the post radius (or the one size) for psi.
inline double post_for(const Choice& c, double psi) { return atom_for(c, psi)[0]; }

// THE CHOICE FOR TWO TARGETS. A lens corrected for two wavelengths needs at each point one phase
// at the first and another at the second, each only modulo 2 pi; the same holds for two channels
// (x and y, or the two circular polarizations) at one wavelength. A target is a wavelength and a
// channel. For each pair of target phases (psi_1, psi_2), tabulated in `bins` steps each, the atom
// whose scaled amplitudes a_1, a_2 (as choose() scales them) minimize
//     |a_1 - e^{i psi_1}|^2 + |a_2 - e^{i psi_2}|^2,
// among the same candidates choose() searches. A library of one parameter traces only a curve
// through the pairs, so most pairs get a poor atom; atoms of more parameters, and taller ones,
// reach more of them (docs/METASURFACE.md, Choosing atoms for two targets).
struct Target {
    double wavelength_nm = 0;
    Channel channel;
};

struct PairChoice {
    int bins = 0;                            // steps per target phase
    std::vector<std::vector<double>> atoms;  // bins x bins, psi_2 fastest
    bool ok = false;
};

// THE CHOICE FOR ANY NUMBER OF TARGETS (three wavelengths, say) is the same with the sum over
// every target, |a_1 - e^{i psi_1}|^2 + ... + |a_K - e^{i psi_K}|^2, tabulated in bins^K cells,
// the last target's phase fastest. One target is choose(), two are choose_pair(). The work is
// bins^K times the candidates: three targets in 36 steps over a stack's 385 x 385 candidates take
// some 7 x 10^9 sums.
struct MultiChoice {
    std::vector<Target> targets;
    int bins = 0;                            // steps per target phase
    std::vector<std::vector<double>> atoms;  // bins^K, the last target's phase fastest
    bool ok = false;
};

inline MultiChoice choose_targets(const Library& L, const std::vector<Target>& targets, int bins, double min_feature = 0) {
    MultiChoice c;
    c.targets = targets;
    const size_t K = targets.size();
    if (L.params.empty() || L.supercell || bins < 1 || K == 0) return c;
    const auto qs = candidates(L, min_feature);
    if (qs.empty()) return c;
    std::vector<std::vector<cd>> a(K);
    for (size_t k = 0; k < K; ++k)
        if (!amplitudes(L, qs, targets[k].wavelength_nm, targets[k].channel, &a[k])) return c;
    const size_t B = size_t(bins);
    std::vector<cd> e(B);
    for (int b = 0; b < bins; ++b) e[size_t(b)] = std::polar(1.0, 2 * kPi * (b + 0.5) / bins);
    size_t outer = 1;  // the cells of every target but the last
    for (size_t k = 0; k + 1 < K; ++k) outer *= B;
    c.bins = bins;
    c.atoms.resize(outer * B);
    std::vector<double> head(qs.size());  // per candidate, the cost of every target but the last
    std::vector<size_t> digit(K);
    for (size_t o = 0; o < outer; ++o) {
        for (size_t k = K - 1, rest = o; k-- > 0; rest /= B) digit[k] = rest % B;
        std::fill(head.begin(), head.end(), 0.0);
        for (size_t k = 0; k + 1 < K; ++k)
            for (size_t i = 0; i < qs.size(); ++i) head[i] += std::norm(a[k][i] - e[digit[k]]);
        const std::vector<cd>& last = a[K - 1];
        for (size_t b = 0; b < B; ++b) {
            size_t best = 0;
            double least = head[0] + std::norm(last[0] - e[b]);
            for (size_t i = 1; i < qs.size(); ++i) {
                const double d = head[i] + std::norm(last[i] - e[b]);
                if (d < least) {
                    least = d;
                    best = i;
                }
            }
            c.atoms[o * B + b] = qs[best];
        }
    }
    c.ok = true;
    return c;
}

// The atom chosen for the target phases psis (radians), one per target.
inline const std::vector<double>& atom_for(const MultiChoice& c, const std::vector<double>& psis) {
    size_t cell = 0;
    for (double psi : psis) {
        double u = std::fmod(psi / (2 * kPi), 1.0);
        if (u < 0) u += 1;
        cell = cell * size_t(c.bins) + size_t(std::min(c.bins - 1, int(u * c.bins)));
    }
    return c.atoms[cell];
}

inline PairChoice choose_pair(const Library& L, const Target& t1, const Target& t2, int bins = 120, double min_feature = 0) {
    MultiChoice m = choose_targets(L, {t1, t2}, bins, min_feature);
    PairChoice c;
    c.bins = m.bins;
    c.atoms = std::move(m.atoms);
    c.ok = m.ok;
    return c;
}

// The atom chosen for the target phases psi_1 and psi_2 (radians).
inline const std::vector<double>& atom_for(const PairChoice& c, double psi_1, double psi_2) {
    const auto bin = [&](double psi) {
        double u = std::fmod(psi / (2 * kPi), 1.0);
        if (u < 0) u += 1;
        return size_t(std::min(c.bins - 1, int(u * c.bins)));
    };
    return c.atoms[bin(psi_1) * size_t(c.bins) + bin(psi_2)];
}

// THE ZONE AVERAGE. Where the phase wraps, every 2 pi zone holds the same run of atoms, and the
// field after them, J(atom(psi)) as a function of the target phase psi, repeats with psi: it is a
// sum of orders c_m e^{i m psi}, order m focusing as a diffractive surface's order m does. The
// design order is m = 1, and its Jones matrix is the average over a zone
//     c_1 = (1 / 2 pi) integral over psi of J(atom(psi)) e^{-i psi},
// at each wavelength, theta and phi: |c_1|^2 is the power that order gets, and its phase what the
// atoms add to the design phase. It does not depend on the offset (the average is over every psi).
// It is the whole Jones matrix of the order, whatever the channel: for fins chosen for a circular
// channel, the light of the other circular polarization goes to order -1 and the unconverted light
// to order 0, so c_1 keeps only the converted part, as it should.
// Returned as a library of one parameter, 0, on the library's own wavelengths, thetas and phis, so
// jones() interpolates and folds it as it does the atoms; the average is over the choice's bins.
//
// FOR TWO TARGETS the atoms depend on two phases, and along a lens corrected for two wavelengths
// psi_1 and psi_2 wrap at different rates (their gradients in the ratio of the wavelengths), so
// over any stretch of the lens the atoms run through every pair. The field is then a sum of orders
// c_mn e^{i (m psi_1 + n psi_2)}, and the design order for target 1 is (1, 0), the average over
// every pair
//     c_10 = < J(atom(psi_1, psi_2)) e^{-i psi_1} >,
// and for target 2 the order (0, 1), with e^{-i psi_2}. Orders such as (m, n) = (-4, 6), whose
// gradient m + n lambda_1 / lambda_2 nearly matches the design order's, focus near it; they are
// weak, and left out here.
//
// In general: the average of J(atoms[b]) e^{-i psis[b]} over b.
inline std::shared_ptr<const Library> zone_average(const Library& L, const std::vector<std::vector<double>>& atoms,
                                                   const std::vector<double>& psis) {
    auto Z = std::make_shared<Library>();
    if (atoms.empty() || atoms.size() != psis.size()) {
        Z->error = "no choice of atoms";
        return Z;
    }
    Z->hexagonal = L.hexagonal;
    Z->atom = L.atom;
    Z->names = L.names;
    Z->symmetry = L.symmetry;
    Z->period = L.period;
    Z->height = L.height;
    Z->n_incident = L.n_incident;
    Z->n_exit = L.n_exit;
    Z->wavelength = L.wavelength;
    Z->params = {{0.0}};
    Z->theta = L.theta;
    Z->phi = L.phi;
    const size_t n = atoms.size();
    Z->data.assign(L.wavelength.size() * L.theta.size() * L.phi.size(), Jones{});
    for (size_t w = 0; w < L.wavelength.size(); ++w)
        for (size_t t = 0; t < L.theta.size(); ++t)
            for (size_t p = 0; p < L.phi.size(); ++p) {
                Jones sum{};
                for (size_t b = 0; b < n; ++b) {
                    Jones j;
                    jones(L, L.wavelength[w], atoms[b], L.theta[t], L.phi[p], &j);
                    const cd undo = std::polar(1.0 / double(n), -psis[b]);
                    for (int k = 0; k < 4; ++k) sum[size_t(k)] += j[size_t(k)] * undo;
                }
                Z->data[(w * L.theta.size() + t) * L.phi.size() + p] = sum;
            }
    return Z;
}

inline std::shared_ptr<const Library> zone_average(const Library& L, const Choice& c) {
    std::vector<double> psis;
    for (size_t b = 0; b < c.atoms.size(); ++b) psis.push_back(2 * kPi * (double(b) + 0.5) / double(c.atoms.size()));
    return c.ok ? zone_average(L, c.atoms, psis) : zone_average(L, std::vector<std::vector<double>>{}, {});
}

// The design order for target 1 or 2 of a choice for two targets.
inline std::shared_ptr<const Library> zone_average(const Library& L, const PairChoice& c, int target) {
    std::vector<double> psis;
    for (int b1 = 0; b1 < c.bins; ++b1)
        for (int b2 = 0; b2 < c.bins; ++b2) psis.push_back(2 * kPi * ((target == 1 ? b1 : b2) + 0.5) / c.bins);
    return c.ok && (target == 1 || target == 2) ? zone_average(L, c.atoms, psis) : zone_average(L, std::vector<std::vector<double>>{}, {});
}

// The design order for target k (1 to K) of a choice for K targets: the average over every cell
// of J(atom) e^{-i psi_k}.
inline std::shared_ptr<const Library> zone_average(const Library& L, const MultiChoice& c, int target) {
    const size_t K = c.targets.size();
    if (!c.ok || target < 1 || size_t(target) > K) return zone_average(L, std::vector<std::vector<double>>{}, {});
    size_t stride = 1;  // cells between steps of target k's phase
    for (size_t k = size_t(target); k < K; ++k) stride *= size_t(c.bins);
    std::vector<double> psis;
    for (size_t cell = 0; cell < c.atoms.size(); ++cell)
        psis.push_back(2 * kPi * (double(cell / stride % size_t(c.bins)) + 0.5) / c.bins);
    return zone_average(L, c.atoms, psis);
}

// A zone of N posts (the zone's width over the period) samples the phase in N steps, each post's
// field constant across its cell: order 1 keeps sinc(pi / N) of its amplitude (averaged over where
// the posts fall in the zone; an ideal post gives the N-level grating's sinc^2 efficiency). Fewer
// than one post per zone cannot make the order at all.
inline double sampling(double posts_per_zone) {
    if (!(posts_per_zone > 1)) return 0;
    if (std::isinf(posts_per_zone)) return 1;
    const double u = kPi / posts_per_zone;
    return std::sin(u) / u;
}

// Libraries by file name, loaded once; choices and zone averages by library, design wavelength,
// channel and smallest feature (min_feature, nm, 0 for none), made once. A host may call from
// several threads: the caches are filled under a lock and never changed after; what they hand out
// is shared and read only.
class Cache {
public:
    std::shared_ptr<const Library> library(const std::string& path) {
        std::lock_guard<std::mutex> lock(m_);
        auto& p = libs_[path];
        if (!p) p = load(path);
        return p;
    }
    std::shared_ptr<const Choice> choice(const std::shared_ptr<const Library>& L, double design_nm, const Channel& ch = Channel{},
                                         double min_feature = 0) {
        std::lock_guard<std::mutex> lock(m_);
        auto& p = choices_[{L.get(), design_nm, ch.name, min_feature}];
        if (!p) p = std::make_shared<Choice>(choose(*L, design_nm, ch, 3600, min_feature));
        return p;
    }
    std::shared_ptr<const Library> zones(const std::shared_ptr<const Library>& L, double design_nm, const Channel& ch = Channel{},
                                         double min_feature = 0) {
        const auto c = choice(L, design_nm, ch, min_feature);
        std::lock_guard<std::mutex> lock(m_);
        auto& p = zones_[{L.get(), design_nm, ch.name, min_feature}];
        if (!p) p = zone_average(*L, *c);
        return p;
    }
    std::shared_ptr<const PairChoice> pair_choice(const std::shared_ptr<const Library>& L, const Target& t1, const Target& t2,
                                                  double min_feature = 0) {
        std::lock_guard<std::mutex> lock(m_);
        auto& p = pairs_[{L.get(), t1.wavelength_nm, t1.channel.name, t2.wavelength_nm, t2.channel.name, 0, min_feature}];
        if (!p) p = std::make_shared<PairChoice>(choose_pair(*L, t1, t2, 120, min_feature));
        return p;
    }
    // The design order of target 1 or 2.
    std::shared_ptr<const Library> pair_zones(const std::shared_ptr<const Library>& L, const Target& t1, const Target& t2, int target,
                                              double min_feature = 0) {
        const auto c = pair_choice(L, t1, t2, min_feature);
        std::lock_guard<std::mutex> lock(m_);
        auto& p = pair_zones_[{L.get(), t1.wavelength_nm, t1.channel.name, t2.wavelength_nm, t2.channel.name, target, min_feature}];
        if (!p) p = zone_average(*L, *c, target);
        return p;
    }
    std::shared_ptr<const MultiChoice> targets_choice(const std::shared_ptr<const Library>& L, const std::vector<Target>& targets,
                                                      int bins, double min_feature = 0) {
        std::lock_guard<std::mutex> lock(m_);
        auto& p = multi_[{L.get(), targets_key(targets), bins, 0, min_feature}];
        if (!p) p = std::make_shared<MultiChoice>(choose_targets(*L, targets, bins, min_feature));
        return p;
    }
    // The design order of target k (1 to K).
    std::shared_ptr<const Library> targets_zones(const std::shared_ptr<const Library>& L, const std::vector<Target>& targets, int bins,
                                                 int target, double min_feature = 0) {
        const auto c = targets_choice(L, targets, bins, min_feature);
        std::lock_guard<std::mutex> lock(m_);
        auto& p = multi_zones_[{L.get(), targets_key(targets), bins, target, min_feature}];
        if (!p) p = zone_average(*L, *c, target);
        return p;
    }

private:
    static std::string targets_key(const std::vector<Target>& targets) {
        std::string s;
        char t[40];
        for (const Target& x : targets) {
            std::snprintf(t, sizeof t, "%.17g ", x.wavelength_nm);
            s += t + x.channel.name + ";";
        }
        return s;
    }
    using MultiKey = std::tuple<const Library*, std::string, int, int, double>;
    std::map<MultiKey, std::shared_ptr<const MultiChoice>> multi_;
    std::map<MultiKey, std::shared_ptr<const Library>> multi_zones_;
    using Key = std::tuple<const Library*, double, std::string, double>;
    using PairKey = std::tuple<const Library*, double, std::string, double, std::string, int, double>;
    std::mutex m_;
    std::map<std::string, std::shared_ptr<const Library>> libs_;
    std::map<Key, std::shared_ptr<const Choice>> choices_;
    std::map<Key, std::shared_ptr<const Library>> zones_;
    std::map<PairKey, std::shared_ptr<const PairChoice>> pairs_;
    std::map<PairKey, std::shared_ptr<const Library>> pair_zones_;
};

}  // namespace ms
