// metasurface.hpp — a metasurface post library (engine/tools/library, angle mode) and the choice of
// posts for a target phase: everything a ray tracer's metasurface surface needs that is not the
// ray tracer's own. docs/METASURFACE.md gives the model.
//
// THE LIBRARY. A CSV file: "# key=value" lines (lattice, period, height, incident, exit, ...), the
// column names, then one row per wavelength, radius, theta and phi on a complete grid, each with
// the zero order's Jones matrix t_ss, t_sp, t_ps, t_pp (first index out, second in). Lengths in
// nm, angles in degrees. s is z x k (y at theta = 0) and p is k x s, for the incident wave and the
// transmitted one alike (the engine's convention, engine/include/rcwa/rcwa.hpp).
//
// SYMMETRY. Round posts: a square lattice is unchanged by turns of 90 degrees and by mirrors every
// 45, a hexagonal one by turns of 60 and mirrors every 30. A turn leaves the Jones matrix in s and
// p as it is; a mirror changes the sign of t_sp and t_ps. So the library need only cover phi from
// 0 to 45 (square) or 30 (hexagonal), and any azimuth is folded into that range.
//
// INTERPOLATION. Linear in each of wavelength, radius, theta and phi, of each entry's magnitude
// and phase (the phase along the shorter arc), so a post's fast phase change with radius does not
// pull its magnitude down between grid points as linear interpolation of the complex value would.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <fstream>
#include <map>
#include <memory>
#include <mutex>
#include <sstream>
#include <string>
#include <vector>

namespace ms {

using cd = std::complex<double>;
constexpr double kPi = 3.14159265358979323846;

// t_ss, t_sp, t_ps, t_pp.
using Jones = std::array<cd, 4>;

struct Library {
    bool hexagonal = false;
    // A supercell library (engine/tools/supercell): the design order of a zone of N posts. Its
    // "radius" is 1 / N, its phi the azimuth from the zone's grating vector, folded by the one
    // mirror y -> -y into 0..180. The file holds each Jones matrix in the engine's s and p, which
    // turn with the azimuth (s at 180 is minus s at 0); load() puts them in a basis fixed to the
    // grating, so that they can be interpolated in phi: in, e1 = the grating's y made normal to the
    // incident ray and e2 = k x e1; out, f1 and f2 the same for the order's direction.
    bool supercell = false;
    double period = 0, height = 0;
    std::vector<double> n_incident, n_exit;      // per wavelength
    std::vector<double> wavelength, radius, theta, phi;  // the grid, ascending
    std::vector<Jones> data;                     // [((w * R + r) * T + t) * P + p]
    std::string error;                           // why loading failed, if it did

    const Jones& at(size_t w, size_t r, size_t t, size_t p) const {
        return data[((w * radius.size() + r) * theta.size() + t) * phi.size() + p];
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
inline cd blend(cd a, cd b, double f) {
    if (f == 0) return a;
    if (f == 1) return b;
    const double ma = std::abs(a), mb = std::abs(b);
    if (ma == 0 || mb == 0) return a + f * (b - a);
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
    for (size_t w = 0; w < L.wavelength.size(); ++w)
        for (size_t r = 0; r < L.radius.size(); ++r)
            for (size_t t = 0; t < L.theta.size(); ++t)
                for (size_t p = 0; p < L.phi.size(); ++p) {
                    const double th = L.theta[t] * deg, ph = L.phi[p] * deg;
                    const V k{std::sin(th) * std::cos(ph), std::sin(th) * std::sin(ph), std::cos(th)};
                    const double ni = L.n_incident[w], ne = L.n_exit[w];
                    const double tx = (ni * k[0] + L.wavelength[w] * L.radius[r] / L.period) / ne, ty = ni * k[1] / ne;
                    if (tx * tx + ty * ty >= 1) continue;
                    const V d{tx, ty, std::sqrt(1 - tx * tx - ty * ty)};
                    const V s = engine_s(k), pk = cross(k, s), s1 = engine_s(d), p1 = cross(d, s1);
                    const V e1 = normal_to(k), e2 = cross(k, e1), f1 = normal_to(d), f2 = cross(d, f1);
                    const double M[2][2] = {{dot(s, e1), dot(s, e2)}, {dot(pk, e1), dot(pk, e2)}};   // engine in <- fixed in
                    const double Q[2][2] = {{dot(f1, s1), dot(f1, p1)}, {dot(f2, s1), dot(f2, p1)}};   // fixed out <- engine out
                    Jones& j = L.data[((w * L.radius.size() + r) * L.theta.size() + t) * L.phi.size() + p];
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
        struct Row { double w, r, t, p; Jones j; };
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
                lib->supercell = line.rfind("posts,wavelength,theta,phi,", 0) == 0;
                if (!lib->supercell && line.rfind("wavelength,radius,theta,phi,", 0) != 0) {
                    lib->error = "not a library in angle mode (engine/tools/library thetas=...) or of supercells: " + path;
                    return lib;
                }
                columns = true;
                continue;
            }
            const std::vector<double> v = detail::numbers(line);
            if (v.size() != 14) throw std::runtime_error("a row without 14 numbers: " + line);
            const Jones j{cd(v[6], v[7]), cd(v[8], v[9]), cd(v[10], v[11]), cd(v[12], v[13])};
            if (lib->supercell) rows.push_back({v[1], 1.0 / v[0], v[2], v[3], j});
            else rows.push_back({v[0], v[1], v[2], v[3], j});
        }
        for (const char* k : {"lattice", "period", "height", "incident", "exit"})
            if (!keys.count(k)) throw std::runtime_error(std::string("the header has no ") + k);
        lib->hexagonal = keys["lattice"] == "hexagonal";
        lib->period = std::stod(keys["period"]);
        lib->height = std::stod(keys["height"]);
        for (const Row& r : rows) {
            detail::insert_sorted(lib->wavelength, r.w);
            detail::insert_sorted(lib->radius, r.r);
            detail::insert_sorted(lib->theta, r.t);
            detail::insert_sorted(lib->phi, r.p);
        }
        lib->n_incident = detail::numbers(keys["incident"]);
        lib->n_exit = detail::numbers(keys["exit"]);
        if (lib->n_incident.size() == 1) lib->n_incident.resize(lib->wavelength.size(), lib->n_incident[0]);
        if (lib->n_exit.size() == 1) lib->n_exit.resize(lib->wavelength.size(), lib->n_exit[0]);
        if (lib->n_incident.size() != lib->wavelength.size() || lib->n_exit.size() != lib->wavelength.size())
            throw std::runtime_error("the media's indices do not match the wavelengths");
        const size_t n = lib->wavelength.size() * lib->radius.size() * lib->theta.size() * lib->phi.size();
        if (rows.size() > n || (!lib->supercell && rows.size() != n))
            throw std::runtime_error("the rows are not a complete grid of wavelength, radius, theta and phi");
        lib->data.assign(n, Jones{});
        std::vector<bool> seen(n, false);
        for (const Row& r : rows) {
            const size_t k = ((size_t(detail::find(lib->wavelength, r.w)) * lib->radius.size() + size_t(detail::find(lib->radius, r.r))) *
                                  lib->theta.size() + size_t(detail::find(lib->theta, r.t))) * lib->phi.size() + size_t(detail::find(lib->phi, r.p));
            if (seen[k]) throw std::runtime_error("a row appears twice");
            seen[k] = true;
            lib->data[k] = r.j;
        }
        if (lib->supercell) {
            detail::to_grating_basis(*lib);
            detail::fill_phi(*lib, seen);
        }
        const double fold = lib->supercell ? 180 : lib->hexagonal ? 30 : 45;
        if (lib->theta.front() != 0) throw std::runtime_error("the library needs theta = 0");
        if (lib->phi.size() > 1 && (lib->phi.front() > 1e-9 || lib->phi.back() < fold - 1e-9))
            throw std::runtime_error("phi must run from 0 to " + std::to_string(int(fold)) + " degrees for this lattice");
    } catch (const std::exception& e) {
        auto bad = std::make_shared<Library>();
        bad->error = path + ": " + e.what();
        return bad;
    }
    return lib;
}

// The Jones matrix of the post of radius r (nm) at wavelength w (nm), for incidence at theta from
// the normal (degrees, in the incident medium) in the plane at azimuth phi from the lattice's x
// axis. False if w, r or theta is outside the library.
inline bool jones(const Library& L, double w, double r, double theta, double phi, Jones* out) {
    // Fold the azimuth: turns, then a mirror.
    const double turn = L.supercell ? 360 : L.hexagonal ? 60 : 90, half = turn / 2;
    double a = std::fmod(phi, turn);
    if (a < 0) a += turn;
    bool mirrored = false;
    if (a > half) {
        a = turn - a;
        mirrored = true;
    }
    if (L.phi.size() == 1) a = L.phi[0];  // a library at one azimuth: taken as it is
    size_t iw, ir, it, ip;
    double fw, fr, ft, fp;
    if (!detail::bracket(L.wavelength, w, &iw, &fw) || !detail::bracket(L.radius, r, &ir, &fr) ||
        !detail::bracket(L.theta, theta, &it, &ft) || !detail::bracket(L.phi, a, &ip, &fp))
        return false;
    const auto step = [](const std::vector<double>& g, size_t i) { return std::min(i + 1, g.size() - 1); };
    const size_t w1 = step(L.wavelength, iw), r1 = step(L.radius, ir), t1 = step(L.theta, it), p1 = step(L.phi, ip);
    using detail::blend;
    const auto in_phi = [&](size_t w_, size_t r_, size_t t_) { return blend(L.at(w_, r_, t_, ip), L.at(w_, r_, t_, p1), fp); };
    const auto in_theta = [&](size_t w_, size_t r_) { return blend(in_phi(w_, r_, it), in_phi(w_, r_, t1), ft); };
    const auto in_radius = [&](size_t w_) { return blend(in_theta(w_, ir), in_theta(w_, r1), fr); };
    Jones j = blend(in_radius(iw), in_radius(w1), fw);
    if (mirrored) {
        j[1] = -j[1];
        j[2] = -j[2];
    }
    *out = j;
    return true;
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

// THE CHOICE OF POSTS. For a target phase psi, the post whose normal-incidence transmission at the
// design wavelength, scaled so its square is the power transmitted (t sqrt(n_exit / n_incident)),
// is nearest e^{i psi} in the complex plane. Tabulated over psi in `bins` steps on a radius grid
// 20 times finer than the library's.
struct Choice {
    std::vector<double> radius;  // per phase bin
    bool ok = false;
};

inline Choice choose(const Library& L, double design_nm, int bins = 3600) {
    Choice c;
    if (L.radius.empty()) return c;
    double ni, ne;
    media(L, design_nm, &ni, &ne);
    const double scale = std::sqrt(ne / ni);
    std::vector<double> rs;
    std::vector<cd> ts;
    for (size_t i = 0; i < L.radius.size(); ++i) {
        const int sub = i + 1 < L.radius.size() ? 20 : 1;
        for (int k = 0; k < sub; ++k) {
            const double r = L.radius[i] + (i + 1 < L.radius.size() ? (L.radius[i + 1] - L.radius[i]) * k / sub : 0.0);
            Jones j;
            if (!jones(L, design_nm, r, 0, 0, &j)) return c;
            rs.push_back(r);
            ts.push_back(j[0] * scale);
        }
    }
    c.radius.resize(size_t(bins));
    for (int b = 0; b < bins; ++b) {
        const cd target = std::polar(1.0, 2 * kPi * (b + 0.5) / bins);
        size_t best = 0;
        for (size_t i = 1; i < ts.size(); ++i)
            if (std::norm(ts[i] - target) < std::norm(ts[best] - target)) best = i;
        c.radius[size_t(b)] = rs[best];
    }
    c.ok = true;
    return c;
}

inline double post_for(const Choice& c, double psi) {
    const int bins = int(c.radius.size());
    double u = std::fmod(psi / (2 * kPi), 1.0);
    if (u < 0) u += 1;
    return c.radius[size_t(std::min(bins - 1, int(u * bins)))];
}

// THE ZONE AVERAGE. Where the phase wraps, every 2 pi zone holds the same run of posts, and the
// field after them, J(post(psi)) as a function of the target phase psi, repeats with psi: it is a
// sum of orders c_m e^{i m psi}, order m focusing as a diffractive surface's order m does. The
// design order is m = 1, and its Jones matrix is the average over a zone
//     c_1 = (1 / 2 pi) integral over psi of J(post(psi)) e^{-i psi},
// at each wavelength, theta and phi: |c_1|^2 is the power that order gets, and its phase what the
// posts add to the design phase. It does not depend on the offset (the average is over every psi).
// Returned as a library of one radius, 0, on the library's own wavelengths, thetas and phis, so
// jones() interpolates and folds it as it does the posts; the average is over the choice's bins.
inline std::shared_ptr<const Library> zone_average(const Library& L, const Choice& c) {
    auto Z = std::make_shared<Library>();
    if (!c.ok) {
        Z->error = "no choice of posts";
        return Z;
    }
    Z->hexagonal = L.hexagonal;
    Z->period = L.period;
    Z->height = L.height;
    Z->n_incident = L.n_incident;
    Z->n_exit = L.n_exit;
    Z->wavelength = L.wavelength;
    Z->radius = {0.0};
    Z->theta = L.theta;
    Z->phi = L.phi;
    const size_t bins = c.radius.size();
    Z->data.assign(L.wavelength.size() * L.theta.size() * L.phi.size(), Jones{});
    for (size_t w = 0; w < L.wavelength.size(); ++w)
        for (size_t t = 0; t < L.theta.size(); ++t)
            for (size_t p = 0; p < L.phi.size(); ++p) {
                Jones sum{};
                for (size_t b = 0; b < bins; ++b) {
                    Jones j;
                    jones(L, L.wavelength[w], c.radius[b], L.theta[t], L.phi[p], &j);
                    const cd undo = std::polar(1.0 / double(bins), -2 * kPi * (double(b) + 0.5) / double(bins));
                    for (int k = 0; k < 4; ++k) sum[size_t(k)] += j[size_t(k)] * undo;
                }
                Z->data[(w * L.theta.size() + t) * L.phi.size() + p] = sum;
            }
    return Z;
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

// Libraries by file name, loaded once; choices and zone averages by library and design wavelength,
// made once. A host may call from several threads: the caches are filled under a lock and never
// changed after; what they hand out is shared and read only.
class Cache {
public:
    std::shared_ptr<const Library> library(const std::string& path) {
        std::lock_guard<std::mutex> lock(m_);
        auto& p = libs_[path];
        if (!p) p = load(path);
        return p;
    }
    std::shared_ptr<const Choice> choice(const std::shared_ptr<const Library>& L, double design_nm) {
        std::lock_guard<std::mutex> lock(m_);
        auto& p = choices_[{L.get(), design_nm}];
        if (!p) p = std::make_shared<Choice>(choose(*L, design_nm));
        return p;
    }
    std::shared_ptr<const Library> zones(const std::shared_ptr<const Library>& L, double design_nm) {
        const auto c = choice(L, design_nm);
        std::lock_guard<std::mutex> lock(m_);
        auto& p = zones_[{L.get(), design_nm}];
        if (!p) p = zone_average(*L, *c);
        return p;
    }

private:
    std::mutex m_;
    std::map<std::string, std::shared_ptr<const Library>> libs_;
    std::map<std::pair<const Library*, double>, std::shared_ptr<const Choice>> choices_;
    std::map<std::pair<const Library*, double>, std::shared_ptr<const Library>> zones_;
};

}  // namespace ms
