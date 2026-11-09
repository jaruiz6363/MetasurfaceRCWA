// A published multilayer device: the plasmonic refractive-index sensor of J. Schlipf and I. A.
// Fischer, Opt. Express 29, 36201 (2021), Table 1. An aluminum nanohole array (holes filled with
// the analyte, index n) on SiO2 / Si 20 nm / Ge 20 nm / Ge 480 nm / Si substrate (the stack of
// Augel et al., ACS Photonics 5, 4586 (2018), as in the authors' code). The photodiode's optical
// responsivity is R_opt = A lambda / (hc/e), with A the power absorbed in Ge (the authors' example
// counts both Ge layers), at 1300 nm and n = 1.35; FOM* = |dR_opt/dn| / R_opt with dn = 0.002
// (n = 1.349 and 1.351).
//
// Materials as in the authors' code: Al Lorentz-Drude (Rakic et al., Appl. Opt. 37, 5271
// (1998)), SiO2 Sellmeier (Malitson, JOSA 55, 1205 (1965)), Ge (Nunley et al., JVST B 34,
// 061205 (2016)) and Si (Schinke et al., AIP Adv. 5, 067168 (2015)) interpolated linearly in
// eps = (n + ik)^2 on their tables (references/schlipf).
//
// The check is against the authors' own code, RigorousCoupledWaveAnalysis.jl, which uses
// Laurent's rule and square truncation -N..N like the engine's laurent_only: its R, T and power
// flow into every layer, for the six devices at the three indices, N = 5 and 10
// (references/schlipf/rcwa_jl_N*.csv, from run_rcwa_jl.jl), must agree to rounding. R_opt and
// FOM* are printed against Table 1 for the record: neither code reproduces the table at its
// stated settings (docs/CHECKS.md).
//
//   schlipf <dir> [converged]   dir: references/schlipf; converged: R_opt and FOM* also at
//                               N = 15 and 20, and by the normal-vector method (many minutes)
#include "rcwa/rcwa.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

namespace {

using cd = std::complex<double>;

struct Table {
    std::vector<double> lambda;  // nm
    std::vector<cd> eps;
    cd at(double l) const {  // linear in eps, flat beyond the ends
        if (l <= lambda.front()) return eps.front();
        if (l >= lambda.back()) return eps.back();
        const size_t i = size_t(std::upper_bound(lambda.begin(), lambda.end(), l) - lambda.begin());
        const double w = (l - lambda[i - 1]) / (lambda[i] - lambda[i - 1]);
        return eps[i - 1] + w * (eps[i] - eps[i - 1]);
    }
};

Table read_table(const std::string& path) {
    std::ifstream f(path);
    if (!f) throw std::runtime_error("cannot read " + path);
    Table t;
    std::string line;
    std::getline(f, line);  // l n k
    double l, n, k;
    while (f >> l >> n >> k) {
        t.lambda.push_back(1000 * l);
        t.eps.push_back(cd(n, k) * cd(n, k));
    }
    return t;
}

// Rakic's Lorentz-Drude aluminum (exp(-i w t), Im eps > 0), energies in eV.
cd aluminum(double lambda_nm) {
    const double wp = 14.98, f0 = 0.523, g0 = 0.047;
    const double osc[4][3] = {{0.227, 0.333, 0.162}, {0.050, 0.312, 1.544}, {0.166, 1.351, 1.188}, {0.030, 3.382, 3.473}};
    const double w = 1239.8 / lambda_nm;  // as in the authors' code
    const cd i(0, 1);
    cd eps = 1.0 - f0 * wp * wp / (w * (w + i * g0));
    for (const auto& o : osc) eps += o[0] * wp * wp / (o[2] * o[2] - w * w - i * w * o[1]);
    return eps;
}

cd silica(double lambda_nm) {
    const double l2 = std::pow(lambda_nm / 1000, 2);
    return 1 + 0.6961663 * l2 / (l2 - 0.0684043 * 0.0684043) + 0.4079426 * l2 / (l2 - 0.1162414 * 0.1162414) +
           0.8974794 * l2 / (l2 - 9.896161 * 9.896161);
}

struct Design {
    const char* name;
    double pitch, d, h_al, h_sio2;
    double fom, r_opt;  // published
};

const Design designs[] = {
    {"Augel et al.", 950, 480, 100, 50, 49, 189}, {"r=10", 940, 695, 87, 77, 15, 276},
    {"r=30", 946, 699, 89, 56, 26, 244},          {"r=100", 951, 703, 114, 4, 48, 202},
    {"r=300", 957, 739, 103, 5, 82, 173},         {"r=1000", 956, 682, 97, 0, 116, 118},
};

constexpr double lambda = 1300, hc = 1239.84198;  // nm, eV nm

rcwa::Stack device(const Design& g, double n, const Table& ge, const Table& si) {
    rcwa::Stack st{g.pitch, n * n, si.at(lambda), {}};
    st.period_y = g.pitch;
    rcwa::Layer nha{g.h_al, aluminum(lambda), {}, {}};
    nha.shapes.push_back(rcwa::Shape::circle(g.pitch / 2, g.pitch / 2, g.d / 2, n * n));
    st.layers.push_back(nha);
    if (g.h_sio2 > 0) st.layers.push_back({g.h_sio2, silica(lambda), {}, {}});
    st.layers.push_back({20, si.at(lambda), {}, {}});
    st.layers.push_back({20, ge.at(lambda), {}, {}});
    st.layers.push_back({480, ge.at(lambda), {}, {}});
    return st;
}

struct Reference {
    std::string design;
    double n, R, T;
    std::vector<double> flows;  // into the top of each layer, negative downward
};

std::vector<Reference> read_reference(const std::string& path) {
    std::ifstream f(path);
    if (!f) throw std::runtime_error("cannot read " + path);
    std::vector<Reference> out;
    std::string line;
    std::getline(f, line);
    while (std::getline(f, line)) {
        std::stringstream s(line);
        std::string cell;
        Reference r;
        std::getline(s, r.design, ',');
        std::getline(s, cell, ',');
        r.n = std::stod(cell);
        std::getline(s, cell, ',');
        r.R = std::stod(cell);
        std::getline(s, cell, ',');
        r.T = std::stod(cell);
        while (std::getline(s, cell, ',')) r.flows.push_back(std::stod(cell));
        out.push_back(r);
    }
    return out;
}

// R_opt in mA/W from the absorbed powers, counting both Ge layers as the authors' example does
// (or only the 480 nm one).
double r_opt(const rcwa::Result& r, bool both) {
    const size_t L = r.absorbed.size();
    return 1000 * (r.absorbed[L - 1] + (both ? r.absorbed[L - 2] : 0.0)) * lambda / hc;
}

}  // namespace

int main(int argc, char** argv) {
    if (argc < 2) {
        std::fprintf(stderr, "usage: schlipf <references/schlipf> [converged]\n");
        return 2;
    }
    const std::string dir = argv[1];
    const bool converged = argc > 2 && std::string(argv[2]) == "converged";
    const Table ge = read_table(dir + "/ge_nunley.txt"), si = read_table(dir + "/si_schinke.txt");

    // 1. The authors' code, the same rule and orders: R, T and every layer's power flow.
    int failures = 0;
    for (int N : {5, 10}) {
        const std::vector<Reference> ref = read_reference(dir + "/rcwa_jl_N" + std::to_string(N) + ".csv");
        std::vector<rcwa::Job> jobs;
        for (const Reference& r : ref) {
            const Design& g = *std::find_if(std::begin(designs), std::end(designs), [&](const Design& d) {
                return r.design == d.name || (r.design == "Augel" && std::string(d.name) == "Augel et al.");
            });
            rcwa::Options o{N};
            o.laurent_only = true;
            o.absorption = true;
            jobs.push_back({device(g, r.n, ge, si), {lambda, 0, 0, 1.0, 0.0}, o});
        }
        const auto res = rcwa::solve_all(jobs, 4);
        double worst = 0;
        for (size_t i = 0; i < ref.size(); ++i) {
            worst = std::max({worst, std::abs(res[i].R - ref[i].R), std::abs(res[i].T - ref[i].T)});
            double into = 1 - res[i].R;  // power into the top of each layer
            for (size_t k = 0; k < ref[i].flows.size(); ++k) {
                worst = std::max(worst, std::abs(into + ref[i].flows[k]));
                into -= res[i].absorbed[k];
            }
        }
        const bool ok = worst < 1e-9;
        if (!ok) ++failures;
        std::printf("RigorousCoupledWaveAnalysis.jl, N %2d, %zu devices: worst difference in R, T, flows %.1e  %s\n", N,
                    ref.size(), worst, ok ? "ok" : "FAIL");
    }

    // 2. For the record: R_opt and FOM* against the paper's Table 1, which neither code reproduces
    // at the stated settings (see docs/CHECKS.md).
    std::vector<int> orders{10};
    if (converged) orders = {10, 15, 20};
    for (int N : orders)
        for (const bool laurent : {true, false}) {
            if (!converged && !laurent) continue;
            std::vector<rcwa::Job> jobs;
            for (const Design& g : designs)
                for (double n : {1.349, 1.35, 1.351}) {
                    rcwa::Options o{N};
                    o.laurent_only = laurent;
                    o.absorption = true;
                    jobs.push_back({device(g, n, ge, si), {lambda, 0, 0, 1.0, 0.0}, o});
                }
            const auto res = rcwa::solve_all(jobs, N > 15 ? 2 : 4);
            std::printf("%s, N %d: R_opt mA/W both Ge (480 nm Ge only) [Table 1]; FOM* /RIU [Table 1]\n",
                        laurent ? "Laurent" : "normal-vector", N);
            for (size_t k = 0; k < std::size(designs); ++k) {
                const double r = r_opt(res[3 * k + 1], true), r_i = r_opt(res[3 * k + 1], false);
                const double fom = std::abs(r_opt(res[3 * k + 2], true) - r_opt(res[3 * k], true)) / 0.002 / r;
                std::printf("  %-12s %7.1f (%6.1f) [%3.0f];  %6.1f [%3.0f]\n", designs[k].name, r, r_i, designs[k].r_opt,
                            fom, designs[k].fom);
            }
            std::fflush(stdout);
        }
    return failures ? 1 : 0;
}
