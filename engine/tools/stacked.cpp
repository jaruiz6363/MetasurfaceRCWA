// Two post layers stacked with a spacer, against the product of the single layers' transmissions:
// the "noninteracting" model of multilayer metasurfaces (Zhou et al., Nano Lett. 18, 7529 (2018),
// where t = t1 t2). Square lattice, round posts in a uniform medium (PDMS in the paper), normal
// incidence; layer 1 on the incident side, its posts on the same lattice sites as layer 2's.
//
//   stacked key=value ...
//     period=600 height=750 post=3.547 medium=1.4 wavelength=1180   lengths in nm
//     radii=100:250:10 (both layers, every pair)   spacers=500,1000,2000,5000
//     skip=  radius ranges left out (resonances), e.g. 126:142,200:214
//     orders=8 threads=4 out=stacked.csv
//
// Writes per spacer and pair: the stacked t, the product t1 t2 exp(i k n s) (the spacer's phase),
// their difference |t - t1 t2 e^iks|, and the errors in |t|^2 and in phase (degrees). Prints the
// worst and rms over the pairs per spacer, for the product and for the product with the light
// that bounces between the layers, t1 t2 e^iks / (1 - r1 r2 e^2iks): exact when only the zero
// order propagates in the medium and the spacer is thick enough for the evanescent orders to die
// (each layer is the same seen from either side, so r1 from below is r1).
#include "rcwa/rcwa.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <map>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace {

constexpr double pi = 3.14159265358979323846;

std::vector<double> parse_list(const std::string& s) {
    std::vector<double> v;
    size_t at = 0;
    while (at < s.size()) {
        const size_t comma = std::min(s.find(',', at), s.size());
        const std::string item = s.substr(at, comma - at);
        const auto a = item.find(':');
        if (a == std::string::npos) v.push_back(std::stod(item));
        else {
            const auto b = item.find(':', a + 1);
            const double from = std::stod(item.substr(0, a)), to = std::stod(item.substr(a + 1, b - a - 1));
            const double step = b == std::string::npos ? 0 : std::stod(item.substr(b + 1));
            if (step <= 0) v.insert(v.end(), {from, to});  // a range "from:to" (for skip)
            else for (int i = 0; from + i * step <= to + 1e-9 * step; ++i) v.push_back(from + i * step);
        }
        at = comma + 1;
    }
    return v;
}

rcwa::Order zero_order(const rcwa::Result& r) {
    for (const auto& o : r.orders)
        if (o.m == 0 && o.n == 0) return o;
    return {};
}

}  // namespace

int main(int argc, char** argv) {
    std::map<std::string, std::string> arg{{"period", "600"},   {"height", "750"}, {"post", "3.547"},
                                           {"medium", "1.4"},   {"wavelength", "1180"}, {"radii", "100:250:10"},
                                           {"spacers", "500,1000,2000,5000"}, {"skip", ""},
                                           {"orders", "8"},     {"threads", "4"}, {"out", "stacked.csv"}};
    for (int i = 1; i < argc; ++i) {
        const std::string a = argv[i];
        const auto eq = a.find('=');
        if (eq == std::string::npos || !arg.count(a.substr(0, eq))) {
            std::fprintf(stderr, "unknown argument: %s (see the comment at the top of tools/stacked.cpp)\n", argv[i]);
            return 2;
        }
        arg[a.substr(0, eq)] = a.substr(eq + 1);
    }
    try {
        const double period = std::stod(arg["period"]), height = std::stod(arg["height"]);
        const double n_post = std::stod(arg["post"]), n = std::stod(arg["medium"]), lambda = std::stod(arg["wavelength"]);
        const std::vector<double> all = parse_list(arg["radii"]), spacers = parse_list(arg["spacers"]);
        const std::vector<double> skip = parse_list(arg["skip"]);
        std::vector<double> radii;
        for (double r : all) {
            bool keep = true;
            for (size_t i = 0; i + 1 < skip.size(); i += 2) keep = keep && !(r >= skip[i] && r <= skip[i + 1]);
            if (keep) radii.push_back(r);
        }
        const rcwa::Options opt{std::stoi(arg["orders"])};
        const rcwa::Incidence inc{lambda, 0, 0, 1.0, 0.0};
        auto posts = [&](double r) {
            rcwa::Layer L{height, n * n, {}, {}};
            L.shapes.push_back(rcwa::Shape::circle(period / 2, period / 2, r, n_post * n_post));
            return L;
        };
        auto stack = [&](std::vector<rcwa::Layer> layers) {
            rcwa::Stack st{period, n * n, n * n, std::move(layers)};
            st.period_y = period;
            return st;
        };

        std::vector<rcwa::Job> jobs;
        for (double r : radii) jobs.push_back({stack({posts(r)}), inc, opt});
        for (double s : spacers)
            for (double r1 : radii)
                for (double r2 : radii) jobs.push_back({stack({posts(r1), {s, n * n, {}, {}}, posts(r2)}), inc, opt});
        const std::vector<rcwa::Result> res = rcwa::solve_all(jobs, std::stoi(arg["threads"]));

        std::ofstream f(arg["out"]);
        if (!f) throw std::runtime_error("cannot write " + arg["out"]);
        f << "spacer,r1,r2,t_re,t_im,product_re,product_im,difference,dT,dphase_deg,bounces_difference\n";
        std::printf("%g nm, %zu radii (%zu pairs): t against t1 t2 exp(i k n s)\n", lambda, radii.size(),
                    radii.size() * radii.size());
        std::printf("  spacer (nm)  |difference| worst / rms   |t|^2 worst   phase worst (deg)   with bounces worst / rms\n");
        size_t k = radii.size();
        for (double s : spacers) {
            const rcwa::cd spacer = std::polar(1.0, 2 * pi * n * s / lambda);
            double worst = 0, sum = 0, worst_T = 0, worst_ph = 0, worst_b = 0, sum_b = 0;
            for (size_t i = 0; i < radii.size(); ++i)
                for (size_t j = 0; j < radii.size(); ++j, ++k) {
                    const rcwa::Order one = zero_order(res[i]), two = zero_order(res[j]);
                    const rcwa::cd t = zero_order(res[k]).ts;
                    const rcwa::cd p = one.ts * two.ts * spacer;
                    const rcwa::cd b = p / (1.0 - one.rs * two.rs * spacer * spacer);
                    const double d = std::abs(t - p), dT = std::norm(t) - std::norm(p), db = std::abs(t - b);
                    const double dph = std::arg(t / p) * 180 / pi;
                    worst = std::max(worst, d);
                    sum += d * d;
                    worst_T = std::max(worst_T, std::abs(dT));
                    worst_ph = std::max(worst_ph, std::abs(dph));
                    worst_b = std::max(worst_b, db);
                    sum_b += db * db;
                    char line[260];
                    std::snprintf(line, sizeof line, "%g,%g,%g,%.8f,%.8f,%.8f,%.8f,%.8f,%.8f,%.5f,%.3e\n", s,
                                  radii[i], radii[j], t.real(), t.imag(), p.real(), p.imag(), d, dT, dph, db);
                    f << line;
                }
            const double pairs = double(radii.size() * radii.size());
            std::printf("  %10g   %.4f / %.4f            %.4f        %5.2f               %.1e / %.1e\n", s, worst,
                        std::sqrt(sum / pairs), worst_T, worst_ph, worst_b, std::sqrt(sum_b / pairs));
        }
    } catch (const std::exception& e) {
        std::fprintf(stderr, "stacked: %s\n", e.what());
        return 1;
    }
    return 0;
}
