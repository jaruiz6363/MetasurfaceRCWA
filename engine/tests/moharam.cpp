// The binary dielectric grating of M. G. Moharam et al., JOSA A 12, 1068 (1995), Figs. 2 and 3:
// ridges of n = 2.04 in air, fill 0.5 (the paper does not say; it fits), on a substrate of 2.04,
// light from air at 10 degrees: TE, TM, and conical (phi 30 degrees, psi 45). DE1 is the
// transmitted first order on the side of kx = k0 (sin theta - lambda / period), the engine's m = -1.
// The paper's incident p points the other way from the engine's (its u at psi = 0 is along +x at
// normal incidence; the engine's p is -x), so psi = 45 degrees is te = 1/sqrt2, tm = -1/sqrt2.
//
// The paper gives curves only. Checked here: the converged values of Fig. 3 for depth 0.5 lambda,
// read off the figure (to about 0.01), and energy conservation to 1e-10 as the paper asks.
//
//   moharam [fig2 <out.csv>]   fig2: also the curves of Fig. 2, DE1 against depth 0-5 and 45-50
//                              (6006 solves, about 20 minutes on 8 threads)
#include "rcwa/rcwa.hpp"

#include <cmath>
#include <cstdio>
#include <fstream>
#include <string>
#include <vector>

namespace {

const double n = 2.04, s = std::sqrt(0.5);
const char* names[] = {"TE", "TM", "conical"};

rcwa::Job job(double period, double d, int pol) {
    rcwa::Stack st{period, 1.0, n * n, {}};
    st.layers.push_back({d, 1.0, {{0.0, 0.5, n * n}}, {}});
    const rcwa::Incidence inc[] = {{1.0, 10.0, 0.0, 1.0, 0.0}, {1.0, 10.0, 0.0, 0.0, 1.0}, {1.0, 10.0, 30.0, s, -s}};
    return {st, inc[pol], rcwa::Options{period > 5 ? 80 : 30}};
}

double de1(const rcwa::Result& r) {
    for (const auto& o : r.orders)
        if (o.m == -1) return o.T;
    return 0;
}

}  // namespace

int main(int argc, char** argv) {
    // Fig. 3, d = 0.5 lambda: the converged DE1 read off the figure.
    struct Case {
        double period;
        double fig[3];
    };
    const Case cases[] = {{1.0, {0.29, 0.47, 0.32}}, {10.0, {0.36, 0.36, 0.36}}};
    int failures = 0;
    for (const Case& c : cases)
        for (int pol = 0; pol < 3; ++pol) {
            const rcwa::Job j = job(c.period, 0.5, pol);
            const rcwa::Result r = rcwa::solve(j.stack, j.inc, j.opt);
            const bool ok = std::abs(de1(r) - c.fig[pol]) < 0.015 && std::abs(r.R + r.T - 1) < 1e-10;
            if (!ok) ++failures;
            std::printf("period %4.1f lambda, d 0.5 lambda, %-7s DE1 %.4f [Fig. 3: %.2f]  R + T - 1 %8.1e  %s\n",
                        c.period, names[pol], de1(r), c.fig[pol], r.R + r.T - 1, ok ? "ok" : "FAIL");
        }

    if (argc > 2 && std::string(argv[1]) == "fig2") {
        std::vector<double> depths;
        for (int i = 0; i <= 500; ++i) depths.push_back(0.01 * i);
        for (int i = 0; i <= 500; ++i) depths.push_back(45 + 0.01 * i);
        std::vector<rcwa::Job> jobs;
        for (double period : {1.0, 10.0})
            for (double d : depths)
                for (int pol = 0; pol < 3; ++pol) jobs.push_back(job(period, d, pol));
        const auto res = rcwa::solve_all(jobs, 8);
        std::ofstream f(argv[2]);
        f << "period,d,TE,TM,conical\n";
        size_t k = 0;
        for (double period : {1.0, 10.0})
            for (double d : depths) {
                char line[120];
                std::snprintf(line, sizeof line, "%g,%g,%.6f,%.6f,%.6f\n", period, d, de1(res[k]), de1(res[k + 1]),
                              de1(res[k + 2]));
                f << line;
                k += 3;
            }
        std::printf("Fig. 2 curves written to %s\n", argv[2]);
    }
    return failures ? 1 : 0;
}
