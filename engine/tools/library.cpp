// A metasurface post library: the zero-order transmission of a lattice of round posts, as a
// function of radius and wavelength, at normal incidence. The posts stand on the substrate, in the
// top medium; light comes from the substrate, as in a metalens, or from the top.
//
//   library key=value ...
//     period=400 height=600 post=2.4 substrate=1.46 top=1   lengths in nm; indices n or n+ki
//     lattice=square | hexagonal   from=substrate | top   rule=normal-vector | laurent
//     wavelengths=633[,532,...]   radii=0:180:5 (from:to:step; 0 is no post)
//     orders=8 (harmonics -8..8 by -8..8)   threads=0 (all)   out=library.csv
//     thetas=0:30:5 phis=0,15,30,45   angles in degrees: the angle mode, below
// post, substrate and top may each be a list, one index per wavelength.
//
// Writes, per wavelength and radius: T (power, every transmitted order), T00, the zero order's
// complex transmission t (E along y in, E along y out; a round post does not mix polarizations at
// normal incidence) and its phase, unwrapped along the radius and relative to the first radius.
// t refers to the exit side of the posts (x = y = 0), in exp(-i w t).
//
// A hexagonal lattice (period = the distance between neighbors) is solved as its rectangular cell,
// period by period * sqrt(3), with a post at the center and one at the corners; orders in y go to
// orders * sqrt(3) to keep the same resolution. The cell's extra orders (m + n odd) carry nothing.
//
// ANGLE MODE (thetas given): the zero order's full 2 x 2 Jones matrix, for incidence at theta from
// the normal in the incident medium and in the plane at azimuth phi from the lattice's x axis, for
// a metasurface surface in a ray tracer (docs/METASURFACE.md). Each row is one wavelength, radius,
// theta and phi: t_ss, t_sp, t_ps, t_pp, the first index the transmitted wave's, the second the
// incident wave's, in the engine's s (z x k; y at theta = 0) and p (k x s), phases at x = y = 0
// and the exit side. Two solves per row, s in and p in. Lines starting # before the column names
// record the lattice, the media and the solver, as key=value.
#include "rcwa/rcwa.hpp"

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
    std::map<std::string, std::string> arg{{"period", "400"}, {"height", "600"}, {"post", "2.4"},
                                           {"substrate", "1.46"}, {"top", "1"}, {"wavelengths", "633"},
                                           {"radii", "0:180:5"}, {"orders", "8"}, {"threads", "0"},
                                           {"lattice", "square"}, {"from", "substrate"},
                                           {"rule", "normal-vector"}, {"thetas", ""}, {"phis", "0"},
                                           {"out", "library.csv"}};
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
        const double period = std::stod(arg["period"]), height = std::stod(arg["height"]);
        const std::vector<double> lambdas = parse_list(arg["wavelengths"]), radii = parse_list(arg["radii"]);
        const std::vector<rcwa::cd> posts = parse_indices(arg["post"], lambdas.size()),
                                    subs = parse_indices(arg["substrate"], lambdas.size()),
                                    tops = parse_indices(arg["top"], lambdas.size());
        for (double r : radii)
            if (r < 0 || r >= period / 2) throw std::invalid_argument("radii must lie in [0, period / 2)");
        const std::string lattice = arg["lattice"], from = arg["from"];
        if (lattice != "square" && lattice != "hexagonal") throw std::invalid_argument("lattice is square or hexagonal");
        if (from != "substrate" && from != "top") throw std::invalid_argument("from is substrate or top");
        if (arg["rule"] != "normal-vector" && arg["rule"] != "laurent") throw std::invalid_argument("rule is normal-vector or laurent");
        const bool hex = lattice == "hexagonal", up = from == "substrate";
        const double period_y = hex ? period * std::sqrt(3.0) : period;
        const int orders = std::stoi(arg["orders"]);

        const bool angles = !arg["thetas"].empty();
        const std::vector<double> thetas = angles ? parse_list(arg["thetas"]) : std::vector<double>{0.0},
                                  phis = angles ? parse_list(arg["phis"]) : std::vector<double>{0.0};

        // The jobs: per wavelength, radius, theta and phi, s in (and in the angle mode p in).
        std::vector<rcwa::Job> jobs;
        for (size_t w = 0; w < lambdas.size(); ++w)
            for (double r : radii)
                for (double th : thetas)
                    for (double ph : phis) {
                        const rcwa::cd n_post = posts[w], n_sub = subs[w], n_top = tops[w];
                        rcwa::Stack st{period, up ? n_sub * n_sub : n_top * n_top, up ? n_top * n_top : n_sub * n_sub, {}};
                        st.period_y = period_y;
                        rcwa::Layer L{height, n_top * n_top, {}, {}};
                        if (r > 0) {
                            L.shapes.push_back(rcwa::Shape::circle(period / 2, period_y / 2, r, n_post * n_post));
                            if (hex) L.shapes.push_back(rcwa::Shape::circle(0, 0, r, n_post * n_post));
                        }
                        st.layers.push_back(L);
                        rcwa::Options o{orders};
                        o.laurent_only = arg["rule"] == "laurent";
                        if (hex) o.max_order_y = int(std::lround(orders * std::sqrt(3.0)));
                        jobs.push_back({st, {lambdas[w], th, ph, 1.0, 0.0}, o});
                        if (angles) jobs.push_back({st, {lambdas[w], th, ph, 0.0, 1.0}, o});
                    }
        const std::vector<rcwa::Result> results = rcwa::solve_all(jobs, std::stoi(arg["threads"]));
        const auto zero_order = [](const rcwa::Result& res) {
            for (const auto& o : res.orders)
                if (o.m == 0 && o.n == 0) return o;
            return rcwa::Order{};
        };

        std::ofstream f(arg["out"]);
        if (!f) throw std::runtime_error("cannot write " + arg["out"]);
        if (angles) {
            const auto both = [](const std::vector<rcwa::cd>& v) {
                std::string s;
                for (const auto& n : v) s += (s.empty() ? "" : ",") + std::to_string(n.real()) + (n.imag() != 0 ? "+" + std::to_string(n.imag()) + "i" : "");
                return s;
            };
            f << "# metasurface library, angle mode (engine/tools/library.cpp)\n"
              << "# lattice=" << lattice << "\n# period=" << period << "\n# height=" << height
              << "\n# incident=" << both(up ? subs : tops) << "\n# exit=" << both(up ? tops : subs)
              << "\n# post=" << both(posts) << "\n# surround=" << both(tops) << "\n# from=" << from
              << "\n# rule=" << arg["rule"] << "\n# orders=" << orders << "\n# units=nm\n";
            f << "wavelength,radius,theta,phi,T_s,T_p,tss_re,tss_im,tsp_re,tsp_im,tps_re,tps_im,tpp_re,tpp_im\n";
            size_t k = 0;
            for (double lam : lambdas)
                for (double r : radii)
                    for (double th : thetas)
                        for (double ph : phis) {
                            const rcwa::Order s = zero_order(results[k]), p = zero_order(results[k + 1]);
                            char line[400];
                            std::snprintf(line, sizeof line,
                                          "%g,%g,%g,%g,%.10f,%.10f,%.10f,%.10f,%.10f,%.10f,%.10f,%.10f,%.10f,%.10f\n", lam, r,
                                          th, ph, results[k].T, results[k + 1].T, s.ts.real(), s.ts.imag(), p.ts.real(),
                                          p.ts.imag(), s.tp.real(), s.tp.imag(), p.tp.real(), p.tp.imag());
                            f << line;
                            k += 2;
                        }
            std::printf("%zu solves written to %s\n", jobs.size(), arg["out"].c_str());
            return 0;
        }
        f << "wavelength,radius,T,T00,t_re,t_im,phase_deg\n";
        size_t k = 0;
        for (double lam : lambdas) {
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
