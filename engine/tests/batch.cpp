// solve_all against solve: a wavelength sweep of the silicon posts and of a 1D grating, solved one
// by one and on threads, must give bit-identical results in the same order. A job that throws must
// reach the caller. Prints the speed-up.
//
//   batch [M [threads]]   orders -M..M by -M..M (default 4); threads 0: all (default)
#include "rcwa/rcwa.hpp"

#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <stdexcept>
#include <thread>

namespace {

using rcwa::eps_from_nk;

std::vector<rcwa::Job> sweep(int M) {
    rcwa::Stack posts{500, 1.0, eps_from_nk(1.5), {}};
    posts.period_y = 500;
    rcwa::Layer L{400, 1.0, {}, {}};
    L.shapes.push_back(rcwa::Shape::circle(250, 250, 120, eps_from_nk(3.5)));
    posts.layers.push_back(L);

    rcwa::Stack ridges{800, 1.0, eps_from_nk(1.5), {}};
    ridges.layers.push_back({300, 1.0, {{0.0, 0.5, eps_from_nk(3.5, 0.01)}}});

    std::vector<rcwa::Job> jobs;
    for (int i = 0; i < 32; ++i) {
        const double lam = 550 + 10 * i;
        jobs.push_back({posts, {lam, 20, 30, 0.0, 1.0}, {M}});
        jobs.push_back({ridges, {lam, 20, 0, 0.0, 1.0}, {10 * M}});
    }
    return jobs;
}

bool same(const rcwa::Result& a, const rcwa::Result& b) {
    if (a.R != b.R || a.T != b.T || a.orders.size() != b.orders.size()) return false;
    for (size_t i = 0; i < a.orders.size(); ++i) {
        const auto &x = a.orders[i], &y = b.orders[i];
        if (x.m != y.m || x.n != y.n || x.R != y.R || x.T != y.T) return false;
    }
    return true;
}

}  // namespace

int main(int argc, char** argv) {
    const int M = argc > 1 ? std::atoi(argv[1]) : 4;
    const int threads = argc > 2 ? std::atoi(argv[2]) : 0;
    const auto jobs = sweep(M);
    using clock = std::chrono::steady_clock;

    auto t0 = clock::now();
    std::vector<rcwa::Result> serial;
    for (const auto& j : jobs) serial.push_back(rcwa::solve(j.stack, j.inc, j.opt));
    auto t1 = clock::now();
    const auto parallel = rcwa::solve_all(jobs, threads);
    auto t2 = clock::now();

    int failures = 0;
    for (size_t i = 0; i < jobs.size(); ++i)
        if (!same(serial[i], parallel[i])) {
            std::printf("job %zu differs\n", i);
            ++failures;
        }
    const double ts = std::chrono::duration<double>(t1 - t0).count(), tp = std::chrono::duration<double>(t2 - t1).count();
    std::printf("%zu jobs, M %d: one by one %.2f s, on %d threads %.2f s (%.1fx); identical: %s\n", jobs.size(), M,
                ts, threads > 0 ? threads : static_cast<int>(std::thread::hardware_concurrency()), tp, ts / tp,
                failures ? "NO" : "yes");

    auto bad = jobs;
    bad[5].stack.eps_incident = eps_from_nk(1.0, 0.1);  // a lossy incident medium is refused
    try {
        rcwa::solve_all(bad, threads);
        std::printf("a job that throws: not reported  FAIL\n");
        ++failures;
    } catch (const std::invalid_argument& e) {
        std::printf("a job that throws: reported (%s)\n", e.what());
    }
    return failures ? 1 : 0;
}
