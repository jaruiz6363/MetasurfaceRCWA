// Complex amplitudes (Order::rs, rp, ts, tp) against the Airy formulas for a film: s and p, 0 to
// 80 degrees, a lossless and an absorbing film, from air and from glass. The film is solved as a
// uniform layer and, as a check of the patterned path, as a 2D layer by the eigenvectors.
#include "rcwa/rcwa.hpp"

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdio>

namespace {

using cd = std::complex<double>;
const cd I(0, 1);
constexpr double pi = 3.14159265358979323846;

struct Airy {
    cd rs, rp, ts, tp;
};

// Incident medium n1 (real), film n2, thickness d, exit n3; exp(-i w t), the p convention of Order.
Airy airy(double n1, cd n2, double d, cd n3, double theta_deg, double lambda) {
    const double u = n1 * std::sin(theta_deg * pi / 180);  // n sin(theta), the same in every medium
    const auto ncos = [&](cd n) {  // n cos(theta), Im >= 0
        cd c = std::sqrt(n * n - u * u);
        if (c.imag() < 0) c = -c;
        return c;
    };
    const cd c1 = ncos(n1), c2 = ncos(n2), c3 = ncos(n3);
    const cd e = std::exp(2.0 * I * (2 * pi / lambda) * c2 * d), h = std::exp(I * (2 * pi / lambda) * c2 * d);
    // s: r = (ni cos_i - nj cos_j) / (sum), t = 2 ni cos_i / (sum).
    const auto rs = [](cd a, cd b) { return (a - b) / (a + b); };
    const auto ts = [](cd a, cd b) { return 2.0 * a / (a + b); };
    // p, with nc = n cos: r = (nj^2 nc_i - ni^2 nc_j) / (nj^2 nc_i + ni^2 nc_j),
    // t = 2 ni nj nc_i / (the same sum), which are the forms in Order's comment times n / n.
    const auto rp = [](cd ni, cd nci, cd nj, cd ncj) { return (nj * nj * nci - ni * ni * ncj) / (nj * nj * nci + ni * ni * ncj); };
    const auto tp = [](cd ni, cd nci, cd nj, cd ncj) { return 2.0 * ni * nj * nci / (nj * nj * nci + ni * ni * ncj); };
    Airy a;
    const cd r12s = rs(c1, c2), r23s = rs(c2, c3);
    a.rs = (r12s + r23s * e) / (1.0 + r12s * r23s * e);
    a.ts = ts(c1, c2) * ts(c2, c3) * h / (1.0 + r12s * r23s * e);
    const cd r12p = rp(n1, c1, n2, c2), r23p = rp(n2, c2, n3, c3);
    a.rp = (r12p + r23p * e) / (1.0 + r12p * r23p * e);
    a.tp = tp(n1, c1, n2, c2) * tp(n2, c2, n3, c3) * h / (1.0 + r12p * r23p * e);
    return a;
}

}  // namespace

int main() {
    struct Case {
        const char* name;
        double n1;
        cd n2;
        double d;
        cd n3;
    };
    const Case cases[] = {
        {"film", 1.0, 2.0, 180, 1.5},
        {"absorbing", 1.0, cd(2.4, 0.3), 120, cd(1.45, 0.0)},
        {"from_glass", 1.5, 1.38, 100, 1.0},  // beyond 41.8 degrees, total internal reflection
    };
    const double lambda = 600;
    int failures = 0;
    for (const Case& c : cases) {
        double worst = 0;
        for (int way = 0; way < 2; ++way)
            for (int deg = 0; deg <= 80; deg += 5) {
                rcwa::Stack st{0.7 * lambda, c.n1 * c.n1, c.n3 * c.n3, {}};
                rcwa::Options opt{0};
                if (way == 1) {  // the same film as a 2D layer, by the eigenvectors, with orders kept
                    st.period_y = 0.6 * lambda;
                    opt = rcwa::Options{2};
                    opt.force_eigen = true;
                }
                st.layers.push_back({c.d, c.n2 * c.n2, {}, {}});
                const Airy a = airy(c.n1, c.n2, c.d, c.n3, deg, lambda);
                for (int pol = 0; pol < 2; ++pol) {
                    const rcwa::Result r = rcwa::solve(st, {lambda, double(deg), 0, pol ? 0.0 : 1.0, pol ? 1.0 : 0.0}, opt);
                    const auto zero = *std::find_if(r.orders.begin(), r.orders.end(), [](const rcwa::Order& o) { return o.m == 0 && o.n == 0; });
                    const cd r_ = pol ? zero.rp : zero.rs, t_ = pol ? zero.tp : zero.ts;
                    const cd cross_r = pol ? zero.rs : zero.rp, cross_t = pol ? zero.ts : zero.tp;
                    worst = std::max({worst, std::abs(r_ - (pol ? a.rp : a.rs)), std::abs(t_ - (pol ? a.tp : a.ts)),
                                      std::abs(cross_r), std::abs(cross_t)});
                }
            }
        const bool ok = worst < 1e-12;
        if (!ok) ++failures;
        std::printf("%-11s worst %.1e  %s\n", c.name, worst, ok ? "ok" : "FAIL");
    }
    return failures ? 1 : 0;
}
