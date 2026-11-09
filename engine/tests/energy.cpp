// Patterned layers: a lossless grating must send all the power into its orders, R + T = 1, for any
// number of orders kept, either polarization, and conical incidence. This checks the patterned
// path's bookkeeping only; its accuracy is checked against published numbers.
#include "rcwa/rcwa.hpp"

#include <cmath>
#include <cstdio>

int main() {
    using rcwa::eps_from_nk;
    // A binary grating of silicon-like ridges (n 3.5) on glass, half filled, two of them stacked
    // and offset, as a multilayer.
    rcwa::Stack st;
    st.period = 800;
    st.eps_incident = 1.0;
    st.eps_exit = eps_from_nk(1.5);
    st.layers.push_back({300, 1.0, {{0.0, 0.5, eps_from_nk(3.5)}}});
    st.layers.push_back({150, eps_from_nk(1.45), {}});
    st.layers.push_back({200, 1.0, {{0.25, 0.6, eps_from_nk(2.0)}}});

    int failures = 0;
    for (int M : {0, 5, 15})
        for (double th : {0.0, 20.0, 50.0})
            for (double ph : {0.0, 30.0})
                for (int pol = 0; pol < 2; ++pol) {
                    const rcwa::Incidence in{633, th, ph, pol ? 0.0 : 1.0, pol ? 1.0 : 0.0};
                    const rcwa::Result r = rcwa::solve(st, in, {M, false});
                    const double e = std::abs(r.R + r.T - 1);
                    const bool ok = e < 1e-10;
                    failures += !ok;
                    if (!ok || (th == 20.0 && ph == 30.0))
                        std::printf("orders -%d..%d theta %4.1f phi %4.1f %s  R %.6f T %.6f  |R+T-1| %.1e %s\n", M, M,
                                    th, ph, pol ? "TM" : "TE", r.R, r.T, e, ok ? "ok" : "FAIL");
                }
    std::printf("%s\n", failures ? "FAILED" : "R + T = 1 to 1e-10 in every case");
    return failures ? 1 : 0;
}
