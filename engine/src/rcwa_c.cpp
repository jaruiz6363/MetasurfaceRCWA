// The C interface (rcwa_c.h) over rcwa.hpp.
#define RCWA_C_BUILD
#include "rcwa/rcwa_c.h"
#include "rcwa/rcwa.hpp"

#include <exception>
#include <memory>
#include <string>
#include <vector>

struct rcwa_stack {
    rcwa::Stack stack;
};

struct rcwa_result {
    rcwa::Result result;
};

namespace {

thread_local std::string last_error;

int fail(const std::string& why) {
    last_error = why;
    return -1;
}

rcwa::Layer* layer_of(rcwa_stack* s, int layer) {
    if (!s) { fail("no stack"); return nullptr; }
    if (layer < 0 || size_t(layer) >= s->stack.layers.size()) { fail("no layer " + std::to_string(layer)); return nullptr; }
    return &s->stack.layers[size_t(layer)];
}

rcwa::Incidence incidence_of(const rcwa_incidence& in) {
    return {in.wavelength, in.theta_deg, in.phi_deg, rcwa::cd(in.te_re, in.te_im), rcwa::cd(in.tm_re, in.tm_im)};
}

rcwa::Options options_of(const rcwa_options* o) {
    rcwa::Options opt;
    if (!o) return opt;
    opt.max_order = o->max_order;
    opt.max_order_y = o->max_order_y;
    opt.laurent_only = o->laurent_only != 0;
    opt.symmetry = o->symmetry != 0;
    opt.absorption = o->absorption != 0;
    opt.force_eigen = o->force_eigen != 0;
    for (int i = 0; o->orders && i < o->n_orders; ++i) opt.orders.emplace_back(o->orders[2 * i], o->orders[2 * i + 1]);
    return opt;
}

void copy_order(const rcwa::Order& o, rcwa_order* out) {
    *out = {o.m, o.n, o.R, o.T,
            o.rs.real(), o.rs.imag(), o.rp.real(), o.rp.imag(),
            o.ts.real(), o.ts.imag(), o.tp.real(), o.tp.imag()};
}

}  // namespace

extern "C" {

int rcwa_version(void) { return RCWA_C_VERSION; }

const char* rcwa_last_error(void) { return last_error.c_str(); }

rcwa_stack* rcwa_stack_new(double period_x, double period_y, double eps_incident_re, double eps_incident_im,
                           double eps_exit_re, double eps_exit_im) {
    try {
        auto s = std::make_unique<rcwa_stack>();
        s->stack.period = period_x;
        s->stack.period_y = period_y;
        s->stack.eps_incident = rcwa::cd(eps_incident_re, eps_incident_im);
        s->stack.eps_exit = rcwa::cd(eps_exit_re, eps_exit_im);
        return s.release();
    } catch (const std::exception& e) {
        fail(e.what());
        return nullptr;
    }
}

void rcwa_stack_free(rcwa_stack* stack) { delete stack; }

int rcwa_stack_add_layer(rcwa_stack* stack, double thickness, double eps_re, double eps_im) {
    if (!stack) return fail("no stack");
    try {
        stack->stack.layers.push_back({thickness, rcwa::cd(eps_re, eps_im), {}, {}});
        return int(stack->stack.layers.size()) - 1;
    } catch (const std::exception& e) {
        return fail(e.what());
    }
}

int rcwa_layer_add_segment(rcwa_stack* stack, int layer, double x0, double x1, double eps_re, double eps_im) {
    rcwa::Layer* l = layer_of(stack, layer);
    if (!l) return -1;
    try {
        l->segments.push_back({x0, x1, rcwa::cd(eps_re, eps_im)});
        return 0;
    } catch (const std::exception& e) {
        return fail(e.what());
    }
}

int rcwa_layer_add_rectangle(rcwa_stack* stack, int layer, double cx, double cy, double wx, double wy,
                             double eps_re, double eps_im) {
    rcwa::Layer* l = layer_of(stack, layer);
    if (!l) return -1;
    try {
        l->shapes.push_back(rcwa::Shape::rectangle(cx, cy, wx, wy, rcwa::cd(eps_re, eps_im)));
        return 0;
    } catch (const std::exception& e) {
        return fail(e.what());
    }
}

int rcwa_layer_add_rotated_rectangle(rcwa_stack* stack, int layer, double cx, double cy, double wx, double wy,
                                     double angle_deg, double eps_re, double eps_im) {
    rcwa::Layer* l = layer_of(stack, layer);
    if (!l) return -1;
    try {
        l->shapes.push_back(rcwa::Shape::rectangle(cx, cy, wx, wy, rcwa::cd(eps_re, eps_im), angle_deg));
        return 0;
    } catch (const std::exception& e) {
        return fail(e.what());
    }
}

int rcwa_layer_add_circle(rcwa_stack* stack, int layer, double cx, double cy, double r, double eps_re, double eps_im) {
    rcwa::Layer* l = layer_of(stack, layer);
    if (!l) return -1;
    try {
        l->shapes.push_back(rcwa::Shape::circle(cx, cy, r, rcwa::cd(eps_re, eps_im)));
        return 0;
    } catch (const std::exception& e) {
        return fail(e.what());
    }
}

int rcwa_layer_add_ellipse(rcwa_stack* stack, int layer, double cx, double cy, double rx, double ry, double angle_deg,
                           double eps_re, double eps_im) {
    rcwa::Layer* l = layer_of(stack, layer);
    if (!l) return -1;
    try {
        l->shapes.push_back(rcwa::Shape::ellipse(cx, cy, rx, ry, rcwa::cd(eps_re, eps_im), angle_deg));
        return 0;
    } catch (const std::exception& e) {
        return fail(e.what());
    }
}

int rcwa_layer_add_polygon(rcwa_stack* stack, int layer, const double* xy, int n, double eps_re, double eps_im) {
    rcwa::Layer* l = layer_of(stack, layer);
    if (!l) return -1;
    if (!xy || n < 3) return fail("a polygon needs at least 3 corners");
    try {
        std::vector<std::array<double, 2>> v(static_cast<size_t>(n));
        for (int i = 0; i < n; ++i) v[size_t(i)] = {xy[2 * i], xy[2 * i + 1]};
        l->shapes.push_back(rcwa::Shape::polygon(std::move(v), rcwa::cd(eps_re, eps_im)));
        return 0;
    } catch (const std::exception& e) {
        return fail(e.what());
    }
}

void rcwa_options_default(rcwa_options* options) {
    if (options) *options = {0, -1, 0, 1, 0, 0, nullptr, 0};
}

rcwa_result* rcwa_solve(const rcwa_stack* stack, const rcwa_incidence* incidence, const rcwa_options* options) {
    if (!stack || !incidence) {
        fail("no stack or no incidence");
        return nullptr;
    }
    try {
        auto r = std::make_unique<rcwa_result>();
        r->result = rcwa::solve(stack->stack, incidence_of(*incidence), options_of(options));
        return r.release();
    } catch (const std::exception& e) {
        fail(e.what());
        return nullptr;
    }
}

int rcwa_solve_batch(const rcwa_stack* const* stacks, const rcwa_incidence* incidences, const rcwa_options* options,
                     int count, int threads, rcwa_result** results) {
    if (count < 0 || (count > 0 && (!stacks || !incidences || !results))) return fail("no problems");
    try {
        std::vector<rcwa::Job> jobs;
        jobs.reserve(size_t(count));
        for (int i = 0; i < count; ++i) {
            if (!stacks[i]) return fail("no stack " + std::to_string(i));
            jobs.push_back({stacks[i]->stack, incidence_of(incidences[i]), options_of(options ? &options[i] : nullptr)});
        }
        std::vector<rcwa::Result> solved = rcwa::solve_all(jobs, threads);
        std::vector<std::unique_ptr<rcwa_result>> out(static_cast<size_t>(count));
        for (int i = 0; i < count; ++i) {
            out[size_t(i)] = std::make_unique<rcwa_result>();
            out[size_t(i)]->result = std::move(solved[size_t(i)]);
        }
        for (int i = 0; i < count; ++i) results[i] = out[size_t(i)].release();
        return 0;
    } catch (const std::exception& e) {
        return fail(e.what());
    }
}

void rcwa_result_free(rcwa_result* result) { delete result; }

double rcwa_result_R(const rcwa_result* result) { return result ? result->result.R : 0.0; }

double rcwa_result_T(const rcwa_result* result) { return result ? result->result.T : 0.0; }

int rcwa_result_order_count(const rcwa_result* result) { return result ? int(result->result.orders.size()) : 0; }

int rcwa_result_order(const rcwa_result* result, int i, rcwa_order* order) {
    if (!result || !order) return fail("no result or no order");
    if (i < 0 || size_t(i) >= result->result.orders.size()) return fail("no order " + std::to_string(i));
    copy_order(result->result.orders[size_t(i)], order);
    return 0;
}

int rcwa_result_find_order(const rcwa_result* result, int m, int n, rcwa_order* order) {
    if (!result || !order) return fail("no result or no order");
    for (const rcwa::Order& o : result->result.orders)
        if (o.m == m && o.n == n) {
            copy_order(o, order);
            return 0;
        }
    return fail("order (" + std::to_string(m) + ", " + std::to_string(n) + ") was not kept");
}

int rcwa_result_absorbed_count(const rcwa_result* result) { return result ? int(result->result.absorbed.size()) : 0; }

double rcwa_result_absorbed(const rcwa_result* result, int layer) {
    if (!result || layer < 0 || size_t(layer) >= result->result.absorbed.size()) return 0.0;
    return result->result.absorbed[size_t(layer)];
}

}  // extern "C"
