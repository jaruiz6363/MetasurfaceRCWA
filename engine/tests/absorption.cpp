// The power absorbed in each layer (Options::absorption, Result::absorbed):
//
// 1. Uniform stacks against characteristic matrices (Born and Wolf): the tangential fields carried
//    from the exit side up through each layer give the flux at every interface, so the power
//    absorbed in each layer. s and p, 0 to 80 degrees, several absorbing layers.
// 2. Patterned stacks: R + T + the sum of the absorbed powers must be 1, lossless layers must
//    absorb nothing, and the symmetric and full solves must agree.
#include "rcwa/rcwa.hpp"

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdio>
#include <vector>

namespace {

using cd = std::complex<double>;
const cd I(0, 1);
constexpr double pi = 3.14159265358979323846;
using rcwa::eps_from_nk;

struct Film {
    cd n;
    double d;
};

// Absorbed fraction per film, by characteristic matrices: [E; H] at a film's top = M [E; H] at its
// bottom, M = [[cos b, -i sin b / Y], [-i Y sin b, cos b]], with Y = n cos (s) or n / cos (p).
std::vector<double> matrices(double n1, const std::vector<Film>& films, cd n3, double theta_deg, double lambda, bool p) {
    const double u = n1 * std::sin(theta_deg * pi / 180);
    const auto ncos = [&](cd n) {
        cd c = std::sqrt(n * n - u * u);
        if (c.imag() < 0) c = -c;
        return c;
    };
    const auto Y = [&](cd n) { return p ? n * n / ncos(n) : ncos(n); };
    cd E = 1.0, H = Y(n3);  // at the bottom: the transmitted wave alone
    std::vector<double> flux{(E * std::conj(H)).real()};
    for (auto f = films.rbegin(); f != films.rend(); ++f) {
        const cd b = 2 * pi / lambda * ncos(f->n) * f->d, y = Y(f->n);
        const cd E2 = std::cos(b) * E - I * std::sin(b) / y * H, H2 = -I * y * std::sin(b) * E + std::cos(b) * H;
        E = E2;
        H = H2;
        flux.push_back((E * std::conj(H)).real());
    }
    // At the top, incident + reflected: E = a (1 + r), H = Y1 a (1 - r) gives the incident flux.
    const cd y1 = Y(n1), a = (E + H / y1) / 2.0;
    const double incident = (a * std::conj(y1 * a)).real();
    std::reverse(flux.begin(), flux.end());  // from the top
    std::vector<double> absorbed;
    for (size_t k = 0; k + 1 < flux.size(); ++k) absorbed.push_back((flux[k] - flux[k + 1]) / incident);
    return absorbed;
}

}  // namespace

int main() {
    int failures = 0;
    {
        const double lambda = 633;
        const std::vector<Film> films{{cd(2.4, 0.02), 120}, {1.46, 200}, {cd(0.18, 3.0), 25}, {cd(3.7, 0.1), 300}};
        const cd n3 = cd(1.5, 0.0);
        rcwa::Stack st{0.7 * lambda, 1.0, n3 * n3, {}};
        for (const Film& f : films) st.layers.push_back({f.d, f.n * f.n, {}, {}});
        double worst = 0, closure = 0;
        for (int deg = 0; deg <= 80; deg += 5)
            for (int pol = 0; pol < 2; ++pol) {
                rcwa::Options opt{0};
                opt.absorption = true;
                const rcwa::Result r = rcwa::solve(st, {lambda, double(deg), 0, pol ? 0.0 : 1.0, pol ? 1.0 : 0.0}, opt);
                const std::vector<double> ref = matrices(1.0, films, n3, deg, lambda, pol == 1);
                double sum = 0;
                for (size_t k = 0; k < ref.size(); ++k) {
                    worst = std::max(worst, std::abs(r.absorbed[k] - ref[k]));
                    sum += r.absorbed[k];
                }
                closure = std::max(closure, std::abs(r.R + r.T + sum - 1));
            }
        const bool ok = worst < 1e-12 && closure < 1e-12;
        if (!ok) ++failures;
        std::printf("uniform stack: per layer %.1e, R + T + absorbed - 1 %.1e  %s\n", worst, closure, ok ? "ok" : "FAIL");
    }
    {
        // Absorbing posts under a lossless film, over an absorbing film, on a lossy substrate.
        rcwa::Stack st{500, 1.0, eps_from_nk(1.5, 0.01), {}};
        st.period_y = 450;
        st.layers.push_back({150, eps_from_nk(1.38), {}, {}});
        rcwa::Layer posts{300, 1.0, {}, {}};
        posts.shapes.push_back(rcwa::Shape::circle(250, 225, 120, eps_from_nk(2.5, 0.1)));
        st.layers.push_back(posts);
        st.layers.push_back({80, eps_from_nk(2.0, 0.2), {}, {}});
        double closure = 0, lossless = 0, symmetric = 0;
        for (double th : {0.0, 30.0})
            for (double ph : {0.0, 40.0})
                for (int pol = 0; pol < 2; ++pol) {
                    rcwa::Options on{4}, off{4};
                    on.absorption = off.absorption = true;
                    off.symmetry = false;
                    const rcwa::Incidence in{633, th, ph, pol ? 0.0 : 1.0, pol ? 1.0 : 0.0};
                    const rcwa::Result a = rcwa::solve(st, in, on), b = rcwa::solve(st, in, off);
                    double sum = 0;
                    for (size_t k = 0; k < a.absorbed.size(); ++k) {
                        sum += a.absorbed[k];
                        symmetric = std::max(symmetric, std::abs(a.absorbed[k] - b.absorbed[k]));
                    }
                    closure = std::max(closure, std::abs(a.R + a.T + sum - 1));
                    lossless = std::max(lossless, std::abs(a.absorbed[0]));
                }
        const bool ok = closure < 1e-11 && lossless < 1e-11 && symmetric < 1e-11;
        if (!ok) ++failures;
        std::printf("posts: R + T + absorbed - 1 %.1e, lossless film %.1e, symmetric vs full %.1e  %s\n", closure,
                    lossless, symmetric, ok ? "ok" : "FAIL");
    }
    return failures ? 1 : 0;
}
