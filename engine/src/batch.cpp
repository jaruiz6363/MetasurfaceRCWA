// Independent solves on several threads. solve() keeps no state between calls, so the jobs share
// nothing; each thread takes the next job from a counter until none are left.
#include "rcwa/rcwa.hpp"

#include <algorithm>
#include <atomic>
#include <exception>
#include <thread>

namespace rcwa {

std::vector<Result> solve_all(const std::vector<Job>& jobs, int threads) {
    const size_t n = jobs.size();
    std::vector<Result> results(n);
    std::vector<std::exception_ptr> errors(n);
    size_t workers = threads > 0 ? static_cast<size_t>(threads) : std::max(1u, std::thread::hardware_concurrency());
    workers = std::min(workers, n);

    std::atomic<size_t> next{0};
    auto work = [&] {
        for (size_t i = next++; i < n; i = next++) {
            try {
                results[i] = solve(jobs[i].stack, jobs[i].inc, jobs[i].opt);
            } catch (...) {
                errors[i] = std::current_exception();
            }
        }
    };
    std::vector<std::thread> pool;
    for (size_t t = 1; t < workers; ++t) pool.emplace_back(work);
    work();  // the calling thread is one of the workers
    for (auto& t : pool) t.join();

    for (auto& e : errors)
        if (e) std::rethrow_exception(e);
    return results;
}

}  // namespace rcwa
