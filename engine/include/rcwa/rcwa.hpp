// RCWA (Fourier modal method) for stacks of layers periodic in x (1D gratings) or in x and y (2D:
// posts, holes, metasurface cells), by scattering matrices.
//
// Units: lengths in any one unit (the wavelength, periods, thicknesses and shapes share it).
// Permittivities are given in the exp(-i w t) convention, losses positive: eps = (n + ik)^2.
// Internally the engine works in exp(+j w t) (Rumpf's formulation) and conjugates on entry.
#pragma once

#include <array>
#include <complex>
#include <utility>
#include <vector>

namespace rcwa {

using cd = std::complex<double>;

// Relative permittivity from the complex index n + ik.
cd eps_from_nk(double n, double k = 0.0);

// A piece of a 1D-patterned layer: x from x0 to x1, as fractions of the period (0..1).
struct Segment {
    double x0, x1;
    cd eps;
};

// A shape in a 2D-patterned layer, in length units, centered at (cx, cy) in the unit cell (which
// runs from 0 to the period in x and y). It may cross the cell's edge, but must fit in one cell.
//
// Shapes must not overlap, with one exception: a shape may lie wholly inside an earlier shape of
// the same layer, and then replaces that shape's material within it. A ring is a circle with a
// smaller circle of the layer's material inside it; a hollow or core-shell post, a square ring or a
// split ring are made the same way. A shape that lies partly inside another, or wholly covers an
// earlier one, is refused.
struct Shape {
    enum class Kind { rectangle, circle, ellipse, polygon } kind;
    double cx, cy;
    double sx, sy;  // rectangle: full widths along its axes; circle: sx is the radius; ellipse: semi-axes
    cd eps;
    double angle_deg = 0;  // rectangle, ellipse: its first axis (sx) from the x axis, counterclockwise
    std::vector<std::array<double, 2>> vertices;  // polygon: the corners, in length units, in order

    static Shape rectangle(double cx, double cy, double wx, double wy, cd eps, double angle_deg = 0) {
        return {Kind::rectangle, cx, cy, wx, wy, eps, angle_deg, {}};
    }
    static Shape circle(double cx, double cy, double r, cd eps) { return {Kind::circle, cx, cy, r, 0.0, eps, 0.0, {}}; }
    static Shape ellipse(double cx, double cy, double rx, double ry, cd eps, double angle_deg = 0) {
        return {Kind::ellipse, cx, cy, rx, ry, eps, angle_deg, {}};
    }
    // A simple polygon (its edges do not cross), the corners in either order; (cx, cy) is set to
    // their mean.
    static Shape polygon(std::vector<std::array<double, 2>> vertices, cd eps) {
        double x = 0, y = 0;
        for (const auto& v : vertices) x += v[0], y += v[1];
        const double n = vertices.empty() ? 1.0 : double(vertices.size());
        return {Kind::polygon, x / n, y / n, 0.0, 0.0, eps, 0.0, std::move(vertices)};
    }
};

struct Layer {
    double thickness;
    cd eps;                         // the layer's permittivity; outside the segments or shapes
    std::vector<Segment> segments;  // 1D pattern (in 2D, stripes along y)
    std::vector<Shape> shapes;      // 2D pattern; needs Stack::period_y
};

struct Stack {
    double period;             // x period
    cd eps_incident;           // must be lossless
    cd eps_exit;
    std::vector<Layer> layers; // from the incident side
    double period_y = 0.0;     // y period; 0: periodic in x only (1D)
};

struct Incidence {
    double wavelength;
    double theta_deg;          // from the z axis, in the incident medium
    double phi_deg = 0.0;      // from the x axis; nonzero is conical incidence
    cd te = 1.0;               // s amplitude
    cd tm = 0.0;               // p amplitude
};

struct Options {
    int max_order = 0;         // harmonics -max_order..max_order in x
    bool force_eigen = false;  // solve uniform layers by eigenvectors too (a check of that path)
    bool laurent_only = false; // Laurent's rule throughout, instead of Li's inverse rule (1D) or the
                               // normal-vector method (2D): converges slowly in TM, but is what S4
                               // does by default (a check against it).
    int max_order_y = -1;      // 2D: harmonics -max_order_y..max_order_y in y; -1: as in x
    // 2D: when every layer is mirror symmetric about x = 0 (or y = 0) and the incidence lies in
    // that mirror plane, solve the even and odd parts of the field separately, in bases a half
    // (one mirror) or a quarter (two) of the size. The same result, much faster.
    bool symmetry = true;
    bool absorption = false;   // also the power absorbed in each layer (Result::absorbed)
    // An explicit set of orders (m, n) to keep instead, e.g. the ones another code kept. It must
    // include (0, 0); in 1D every n must be 0.
    std::vector<std::pair<int, int>> orders;
};

// Complex amplitudes are of the electric field, in exp(-i w t) like the input, for the incident
// field te s + tm p (not normalized by its size). Each wave's s is along z x k (y when k is along
// z, as for the incident wave) and p along k x s / n, so the incident wave's p, the reflected
// wave's and the transmitted wave's each turn with their own k: at normal incidence the incident
// and transmitted p are -x and the reflected p is +x. With this convention a bare interface
// gives the Fresnel coefficients r_p = (n2 cos1 - n1 cos2) / (n2 cos1 + n1 cos2) and
// t_p = 2 n1 cos1 / (n2 cos1 + n1 cos2). Phases refer to x = y = 0, to the top of the stack for
// reflection and to its bottom for transmission. For an evanescent order p is complex and the
// amplitudes are a formal decomposition.
struct Order {
    int m;                     // diffraction order: kx = kx_incident + m 2 pi / period
    double R, T;
    int n = 0;                 // 2D: ky = ky_incident + n 2 pi / period_y
    cd rs = 0, rp = 0;         // reflected field: its s and p amplitudes
    cd ts = 0, tp = 0;         // transmitted field
};

struct Result {
    double R = 0, T = 0;       // summed over orders
    std::vector<Order> orders;
    // With Options::absorption: the power absorbed in each layer, from the incident side, as a
    // fraction of the incident power; R + T + their sum is 1.
    std::vector<double> absorbed;
};

Result solve(const Stack& stack, const Incidence& inc, const Options& opt);

// One problem of a batch: each wavelength, angle or post size is its own job, with its own stack
// (the permittivities change with wavelength).
struct Job {
    Stack stack;
    Incidence inc;
    Options opt;
};

// Solves independent jobs on several threads; the results are in the jobs' order and identical to
// solving them one by one. threads 0: one per hardware thread. Each thread holds one job's
// matrices, so memory grows with the threads: about 0.12 GB each at orders -8..8 by -8..8 and
// 0.7 GB at -12..12 by -12..12 (2D). If a job throws, the first such exception (in job order) is
// rethrown once all threads have finished.
std::vector<Result> solve_all(const std::vector<Job>& jobs, int threads = 0);

}  // namespace rcwa
