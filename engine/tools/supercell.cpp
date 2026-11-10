// A supercell library for the metasurface surface (docs/METASURFACE.md, "Supercells"): the design
// order of a zone N posts wide, solved as a whole grating, after Arbabi et al., "Increasing
// efficiency of high numerical aperture metasurfaces using the grating averaging technique"
// (Sci. Rep. 2020).
//
//   supercell library=tio2_300.csv design=633 posts=3,4,5,6,8,10,12 phases=4
//             thetas=0:25:5 phis=0:180:30 orders=5 threads=4 out=tio2_300_supercells.csv
//
// THE ZONE. One period of a blazed grating along x, N posts of the library's lattice (square only)
// wide and one post high: post k at x = (k + 1/2) a realizes the target phase
// psi_k = phi_g + 2 pi (k + 1/2) / N, chosen as the surface chooses (metasurface.hpp, choose, at
// the design wavelength). Its order (1, 0) is the design order: the phase rises along +x, so the
// order leaves towards +x as the surface's ray does along the phase gradient.
//
// THE AVERAGE. Where the posts fall in a real zone is arbitrary, so the order's coefficient is
// averaged over the grating's phase phi_g, less the phase phi_g gives it (Arbabi's Eq. 1):
//     c_1 = < t_1(phi_g) e^{-i phi_g} >.
// Moving phi_g by 2 pi / N moves the posts by one place and t_1 e^{-i phi_g} not at all, so phi_g
// runs over [0, 2 pi / N) in `phases` steps. Ideal posts give c_1 = sinc(pi / N); real ones add
// what the posts do to each other within the zone, which the single-post library cannot.
//
// INCIDENCE. theta from the normal in the incident medium; phi the azimuth of the plane of
// incidence from the grating's +x (the direction the phase rises). The zone is unchanged by the
// mirror y -> -y, so phi runs from 0 to 180; a mirror changes the sign of t_sp and t_ps.
//
// The rows: posts, wavelength, theta, phi, the design order's power for s and p in (T1_s, T1_p,
// of the averaged coefficients), and c_1 as a Jones matrix t_ss, t_sp, t_ps, t_pp in the engine's
// s and p of each wave (s = z x k, p = k x s), first index out. The header copies the library's
// lattice and media and adds design=, phases= and orders=.
//
// A RUN IN PIECES. Each N is solved and appended to the file when it is done, so a stopped run
// keeps the widths it finished; run again with the same arguments and it skips them.
#include "rcwa/rcwa.hpp"
#include "metasurface/metasurface.hpp"

#include <cctype>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

constexpr double pi = 3.14159265358979323846;
using rcwa::cd;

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

cd parse_index(const std::string& s) {
    const auto plus = s.find_first_of("+-", 1);
    if (plus == std::string::npos) return std::stod(s);
    const std::string k = s.substr(plus);
    return cd(std::stod(s.substr(0, plus)), std::stod(k.substr(0, k.size() - 1)));
}

// One index per wavelength from a header value "n1,n2,..." (or one for all).
std::vector<cd> indices(const std::string& s, size_t wavelengths) {
    std::vector<cd> v;
    size_t at = 0;
    while (at <= s.size()) {
        const size_t comma = s.find(',', at);
        v.push_back(parse_index(s.substr(at, comma - at)));
        if (comma == std::string::npos) break;
        at = comma + 1;
    }
    if (v.size() == 1) v.resize(wavelengths, v[0]);
    if (v.size() != wavelengths) throw std::invalid_argument("the library's indices do not match its wavelengths: " + s);
    return v;
}

std::map<std::string, std::string> header(const std::string& path) {
    std::ifstream f(path);
    std::map<std::string, std::string> keys;
    std::string line;
    while (std::getline(f, line) && !line.empty() && line[0] == '#') {
        if (line.back() == '\r') line.pop_back();
        const auto eq = line.find('=');
        if (eq == std::string::npos) continue;
        size_t a = 1;
        while (a < eq && line[a] == ' ') ++a;
        keys[line.substr(a, eq - a)] = line.substr(eq + 1);
    }
    return keys;
}

}  // namespace

int main(int argc, char** argv) {
    std::map<std::string, std::string> arg{{"library", ""}, {"design", "633"}, {"posts", "3,4,5,6,8,10,12"},
                                           {"phases", "4"}, {"thetas", "0:25:5"}, {"phis", "0:180:30"},
                                           {"orders", "5"}, {"threads", "4"}, {"out", "supercells.csv"}};
    for (int i = 1; i < argc; ++i) {
        const std::string a = argv[i];
        const auto eq = a.find('=');
        if (eq == std::string::npos || !arg.count(a.substr(0, eq))) {
            std::fprintf(stderr, "unknown argument: %s (see the comment at the top of tools/supercell.cpp)\n", argv[i]);
            return 2;
        }
        arg[a.substr(0, eq)] = a.substr(eq + 1);
    }
    try {
        const auto lib = ms::load(arg["library"]);
        if (!lib->error.empty()) throw std::runtime_error(lib->error);
        if (lib->hexagonal) throw std::invalid_argument("supercells are made for a square lattice only");
        auto keys = header(arg["library"]);
        if (lib->atom != "post") throw std::invalid_argument("supercells are built of round posts so far, not " + lib->atom);
        for (const char* k : {"post", "surround", "from"})
            if (!keys.count(k)) throw std::invalid_argument(std::string("the library's header has no ") + k);
        const size_t W = lib->wavelength.size();
        const std::vector<cd> posts_n = indices(keys["post"], W), surround = indices(keys["surround"], W),
                              n_in = indices(keys["incident"], W), n_out = indices(keys["exit"], W);
        const double a = lib->period, design = std::stod(arg["design"]);
        const ms::Choice choice = ms::choose(*lib, design);
        if (!choice.ok) throw std::runtime_error("no choice of posts at the design wavelength");
        const std::vector<double> Ns = parse_list(arg["posts"]), thetas = parse_list(arg["thetas"]), phis = parse_list(arg["phis"]);
        const int M = std::stoi(arg["phases"]), orders = std::stoi(arg["orders"]);
        for (double N : Ns)
            if (N < 2 || N != std::floor(N)) throw std::invalid_argument("posts are whole numbers, 2 or more");

        // One zone width at a time, each appended to the file as it is done, so a stopped run keeps
        // the widths it finished and a run again skips them (the same arguments, the same file).
        const std::string out = arg["out"];
        std::map<int, size_t> have;   // rows already in the file, per N
        {
            std::ifstream in(out);
            std::string line;
            while (std::getline(in, line))
                if (!line.empty() && std::isdigit(static_cast<unsigned char>(line[0]))) ++have[std::stoi(line)];
        }
        const size_t rows = W * thetas.size() * phis.size();
        if (have.empty()) {
            std::ofstream f(out);
            if (!f) throw std::runtime_error("cannot write " + out);
            f << "# metasurface supercells (engine/tools/supercell.cpp)\n";
            for (const char* k : {"lattice", "period", "height", "incident", "exit", "post", "surround", "from", "rule"})
                if (keys.count(k)) f << "# " << k << '=' << keys[k] << '\n';
            f << "# design=" << design << "\n# phases=" << M << "\n# orders=" << orders << "\n# units=nm\n";
            f << "posts,wavelength,theta,phi,T1_s,T1_p,tss_re,tss_im,tsp_re,tsp_im,tps_re,tps_im,tpp_re,tpp_im\n";
        }
        const auto first = [](const rcwa::Result& res) {
            for (const auto& o : res.orders)
                if (o.m == 1 && o.n == 0) return o;
            return rcwa::Order{};
        };
        for (double Nd : Ns) {
            const int N = int(Nd);
            if (have.count(N)) {
                if (have[N] != rows) throw std::runtime_error(out + " holds part of N = " + std::to_string(N) + "; remove its rows and run again");
                std::printf("N = %d: already in %s\n", N, out.c_str());
                continue;
            }
            // The jobs: per phase, wavelength, theta, phi; s in and p in.
            std::vector<rcwa::Job> jobs;
            for (int j = 0; j < M; ++j) {
                const double phig = 2 * pi / N * j / M;
                for (size_t w = 0; w < W; ++w) {
                    rcwa::Stack st{N * a, n_in[w] * n_in[w], n_out[w] * n_out[w], {}};
                    st.period_y = a;
                    rcwa::Layer L{lib->height, surround[w] * surround[w], {}, {}};
                    for (int k = 0; k < N; ++k) {
                        const double r = ms::post_for(choice, phig + 2 * pi * (k + 0.5) / N);
                        if (r > 0) L.shapes.push_back(rcwa::Shape::circle((k + 0.5) * a, a / 2, r, posts_n[w] * posts_n[w]));
                    }
                    st.layers.push_back(L);
                    rcwa::Options o{orders * N};
                    o.max_order_y = orders;
                    if (keys["rule"] == "laurent") o.laurent_only = true;
                    for (double th : thetas)
                        for (double ph : phis) {
                            jobs.push_back({st, {lib->wavelength[w], th, ph, 1.0, 0.0}, o});
                            jobs.push_back({st, {lib->wavelength[w], th, ph, 0.0, 1.0}, o});
                        }
                }
            }
            std::printf("N = %d: %zu solves\n", N, jobs.size());
            std::fflush(stdout);
            const std::vector<rcwa::Result> results = rcwa::solve_all(jobs, std::stoi(arg["threads"]));

            std::string text;
            const size_t per_phase = rows * 2;
            for (size_t w = 0; w < W; ++w)
                for (size_t t = 0; t < thetas.size(); ++t)
                    for (size_t p = 0; p < phis.size(); ++p) {
                        ms::Jones c{};
                        for (int j = 0; j < M; ++j) {
                            const size_t k = j * per_phase + ((w * thetas.size() + t) * phis.size() + p) * 2;
                            const rcwa::Order s = first(results[k]), q = first(results[k + 1]);
                            const cd undo = std::polar(1.0 / M, -2 * pi / N * j / M);
                            c[0] += s.ts * undo;
                            c[1] += q.ts * undo;
                            c[2] += s.tp * undo;
                            c[3] += q.tp * undo;
                        }
                        // The order's power: |c|^2 n_out cos_out / (n_in cos_in).
                        const double ni = n_in[w].real(), no = n_out[w].real(), lam = lib->wavelength[w];
                        const double th = thetas[t] * pi / 180, ph = phis[p] * pi / 180;
                        const double kx = ni * std::sin(th) * std::cos(ph) + lam / (N * a), ky = ni * std::sin(th) * std::sin(ph);
                        const double c2 = 1 - (kx * kx + ky * ky) / (no * no);
                        const double flux = c2 > 0 ? no * std::sqrt(c2) / (ni * std::cos(th)) : 0.0;
                        char line[400];
                        std::snprintf(line, sizeof line, "%d,%g,%g,%g,%.10f,%.10f,%.10f,%.10f,%.10f,%.10f,%.10f,%.10f,%.10f,%.10f\n", N,
                                      lam, thetas[t], phis[p], (std::norm(c[0]) + std::norm(c[2])) * flux,
                                      (std::norm(c[1]) + std::norm(c[3])) * flux, c[0].real(), c[0].imag(), c[1].real(),
                                      c[1].imag(), c[2].real(), c[2].imag(), c[3].real(), c[3].imag());
                        text += line;
                    }
            std::ofstream f(out, std::ios::app);
            f << text;
            if (!f.flush()) throw std::runtime_error("cannot write " + out);
            std::printf("N = %d: written\n", N);
            std::fflush(stdout);
        }
        std::printf("written to %s\n", arg["out"].c_str());
    } catch (const std::exception& e) {
        std::fprintf(stderr, "supercell: %s\n", e.what());
        return 1;
    }
    return 0;
}
