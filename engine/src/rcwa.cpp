// Rumpf's scattering-matrix RCWA (R. C. Rumpf, PIER B 35, 241 (2011)), in exp(+j w t).
//
// 1D (periodic in x): Li's factorization rules (L. Li, JOSA A 13, 1870 (1996)): Ex, normal to the
// interfaces, takes the inverse rule; Ey and Ez the Laurent rule.
// 2D (periodic in x and y): the normal-vector method (Schuster et al., JOSA A 24, 2880 (2007)).
#include "rcwa/rcwa.hpp"

#include <Eigen/Dense>
#include <Eigen/Eigenvalues>

#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>
#include <string>

namespace rcwa {

namespace {

using Mat = Eigen::MatrixXcd;
using Vec = Eigen::VectorXcd;
constexpr double pi = 3.14159265358979323846;
const cd j(0.0, 1.0);
using Index = Eigen::Index;

struct SMatrix {
    Mat S11, S12, S21, S22;
};

// Redheffer star product: A then B.
SMatrix star(const SMatrix& A, const SMatrix& B) {
    const Index n = A.S11.rows();
    const Mat I = Mat::Identity(n, n);
    const Mat D = A.S12 * (I - B.S11 * A.S22).inverse();
    const Mat F = B.S21 * (I - A.S22 * B.S11).inverse();
    return {A.S11 + D * B.S11 * A.S21, D * B.S12, F * A.S21, B.S22 + F * A.S22 * B.S12};
}

// The harmonics kept: harmonic i carries exp(+j (p_i Gx x + q_i Gy y)) as in Rumpf's convolution
// matrices. In exp(+j w t) its field goes as exp(-j (kx x + ky y)), so kx = kix - p Gx, and its
// physical order is (-p, -q).
struct Harmonics {
    std::vector<int> p, q;
    Index zero = 0;  // the index of (0, 0)
    Index size() const { return static_cast<Index>(p.size()); }
};

double sinc(double u) { return std::abs(u) < 1e-8 ? 1.0 - u * u / 6 : std::sin(u) / u; }

double wrap(double d, double period) { return d - period * std::round(d / period); }

// ---- Shapes in length units ----------------------------------------------------------------------
// Rectangles at an angle, ellipses and polygons have their Fourier coefficients computed here, in
// length units; rectangles along the axes and circles keep the cell-unit formulas of
// patch_coefficient, so their results are unchanged. The outlines also serve the normal field and
// the check that shapes nest rather than overlap.

using Point = std::array<double, 2>;

bool in_length_units(const Shape& s) {
    return s.kind == Shape::Kind::ellipse || s.kind == Shape::Kind::polygon ||
           (s.kind == Shape::Kind::rectangle && s.angle_deg != 0);
}

// cos and sin of the shape's angle: its first axis u = (c, s), the second v = (-s, c).
Point axes(const Shape& s) {
    const double a = s.angle_deg * pi / 180;
    return {std::cos(a), std::sin(a)};
}

// A polygon's corners relative to its center, counterclockwise.
std::vector<Point> polygon_corners(const Shape& s) {
    if (s.vertices.size() < 3) throw std::invalid_argument("a polygon needs at least 3 corners");
    std::vector<Point> v;
    for (const Point& p : s.vertices) v.push_back({p[0] - s.cx, p[1] - s.cy});
    double area2 = 0;
    for (size_t i = 0; i < v.size(); ++i) {
        const Point &a = v[i], &b = v[(i + 1) % v.size()];
        area2 += a[0] * b[1] - b[0] * a[1];
    }
    if (!(std::abs(area2) > 0)) throw std::invalid_argument("a polygon has no area");
    if (area2 < 0) std::reverse(v.begin(), v.end());
    return v;
}

// The shape's outline relative to its center, counterclockwise: exact for rectangles and polygons,
// a polygon of `round` corners for circles and ellipses.
std::vector<Point> outline(const Shape& s, int round) {
    if (s.kind == Shape::Kind::polygon) return polygon_corners(s);
    const auto [c, sn] = axes(s);
    const auto place = [&](double u, double v) { return Point{u * c - v * sn, u * sn + v * c}; };
    if (s.kind == Shape::Kind::rectangle) {
        const double a = s.sx / 2, b = s.sy / 2;
        return {place(-a, -b), place(a, -b), place(a, b), place(-a, b)};
    }
    const double rx = s.sx, ry = s.kind == Shape::Kind::circle ? s.sx : s.sy;
    std::vector<Point> v;
    for (int i = 0; i < round; ++i) {
        const double t = 2 * pi * i / round;
        v.push_back(place(rx * std::cos(t), ry * std::sin(t)));
    }
    return v;
}

struct Nearest {
    double d;       // the distance to the outline
    Point q;        // the nearest point on it
    Point normal;   // the normal of the edge it lies on
    Point away;     // the unit vector from the nearest point to (x, y); where several edges are
                    // equally near (on a bisector inside a corner), the direction of the sum of
                    // theirs, so that the field keeps the shape's symmetries (unless they cancel)
};

Nearest nearest_on(const std::vector<Point>& v, double x, double y) {
    // Edge i's nearest point to (x, y); false for an edge of no length.
    const auto on_edge = [&](size_t i, Point* q, Point* normal) {
        const Point &a = v[i], &b = v[(i + 1) % v.size()];
        const double ex = b[0] - a[0], ey = b[1] - a[1], l2 = ex * ex + ey * ey;
        if (!(l2 > 0)) return false;
        const double t = std::clamp(((x - a[0]) * ex + (y - a[1]) * ey) / l2, 0.0, 1.0);
        *q = {a[0] + t * ex, a[1] + t * ey};
        const double l = std::sqrt(l2);
        *normal = {ey / l, -ex / l};
        return true;
    };
    Nearest best{INFINITY, {0, 0}, {1, 0}, {1, 0}};
    Point q, normal;
    for (size_t i = 0; i < v.size(); ++i) {
        if (!on_edge(i, &q, &normal)) continue;
        const double d = std::hypot(x - q[0], y - q[1]);
        if (d < best.d) best = {d, q, normal, {1, 0}};
    }
    if (best.d > 0 && best.d < INFINITY) {
        best.away = {(x - best.q[0]) / best.d, (y - best.q[1]) / best.d};
        const double tie = 1e-9 * (1 + best.d);
        double sx = 0, sy = 0;
        for (size_t i = 0; i < v.size(); ++i) {
            if (!on_edge(i, &q, &normal)) continue;
            const double d = std::hypot(x - q[0], y - q[1]);
            if (d <= best.d + tie) sx += (x - q[0]) / d, sy += (y - q[1]) / d;
        }
        const double s = std::hypot(sx, sy);
        if (s > 1e-6) best.away = {sx / s, sy / s};
    }
    return best;
}

bool inside_polygon(const std::vector<Point>& v, double x, double y) {
    bool in = false;
    for (size_t i = 0, k = v.size() - 1; i < v.size(); k = i++)
        if ((v[i][1] > y) != (v[k][1] > y) && x < (v[k][0] - v[i][0]) * (y - v[i][1]) / (v[k][1] - v[i][1]) + v[i][0])
            in = !in;
    return in;
}

// Negative inside the shape, positive outside, zero on its boundary, for a point (du, dv) from its
// center; `corners` is a polygon's from polygon_corners. The sign is exact; near the boundary the
// size is the distance to it within a factor of order one.
double side_of(const Shape& s, const std::vector<Point>& corners, double du, double dv) {
    const auto [c, sn] = axes(s);
    const double u = du * c + dv * sn, v = -du * sn + dv * c;
    switch (s.kind) {
    case Shape::Kind::circle: return std::hypot(du, dv) - s.sx;
    case Shape::Kind::ellipse: return (std::hypot(u / s.sx, v / s.sy) - 1) * std::min(s.sx, s.sy);
    case Shape::Kind::rectangle: return std::max(std::abs(u) - s.sx / 2, std::abs(v) - s.sy / 2);
    default: {
        const double d = nearest_on(corners, du, dv).d;
        return inside_polygon(corners, du, dv) ? -d : d;
    }
    }
}

// The integral of exp(-j (kx x + ky y)) over the shape, in length units, the shape in its place.
cd shape_transform(const Shape& s, const std::vector<Point>& corners, double kx, double ky) {
    const cd at = std::exp(-j * (kx * s.cx + ky * s.cy));
    const auto [c, sn] = axes(s);
    const double ku = kx * c + ky * sn, kv = -kx * sn + ky * c;
    switch (s.kind) {
    case Shape::Kind::rectangle: return s.sx * s.sy * sinc(ku * s.sx / 2) * sinc(kv * s.sy / 2) * at;
    case Shape::Kind::circle:
    case Shape::Kind::ellipse: {
        const double rx = s.sx, ry = s.kind == Shape::Kind::circle ? s.sx : s.sy;
        const double g = std::hypot(ku * rx, kv * ry);
        return pi * rx * ry * (g < 1e-8 ? 1.0 : 2 * std::cyl_bessel_j(1, g) / g) * at;
    }
    default: {
        // By the divergence theorem, a sum over the edges: each edge e from a to b, midpoint m,
        // gives (kx ey - ky ex) exp(-j k.m) sinc(k.e / 2), and the sum times j / |k|^2.
        const double k2 = kx * kx + ky * ky;
        cd sum = 0;
        double area2 = 0;
        for (size_t i = 0; i < corners.size(); ++i) {
            const Point &a = corners[i], &b = corners[(i + 1) % corners.size()];
            const double ex = b[0] - a[0], ey = b[1] - a[1], mx = (a[0] + b[0]) / 2, my = (a[1] + b[1]) / 2;
            area2 += a[0] * b[1] - b[0] * a[1];
            sum += (kx * ey - ky * ex) * std::exp(-j * (kx * mx + ky * my)) * sinc((kx * ex + ky * ey) / 2);
        }
        return (k2 == 0 ? cd(area2 / 2) : j / k2 * sum) * at;
    }
    }
}

// For each shape of a 2D layer, the shape it lies inside (the innermost), or -1. A shape may lie
// wholly inside an earlier one; any other overlap is refused. Decided from points on each shape's
// boundary: those of shape i strictly inside shape k, and strictly outside.
std::vector<int> containers(const Layer& L, const Stack& st) {
    const size_t n = L.shapes.size();
    std::vector<int> in(n, -1);
    if (n < 2) return in;
    const double Lx = st.period, Ly = st.period_y, tol = 1e-9 * std::max(Lx, Ly);
    std::vector<std::vector<Point>> corners(n), samples(n);
    for (size_t i = 0; i < n; ++i) {
        const Shape& s = L.shapes[i];
        if (s.kind == Shape::Kind::polygon) corners[i] = polygon_corners(s);
        const std::vector<Point> v = outline(s, 64);
        for (size_t e = 0; e < v.size(); ++e) {
            const Point &a = v[e], &b = v[(e + 1) % v.size()];
            for (int t = 0; t < 4; ++t) samples[i].push_back({a[0] + (b[0] - a[0]) * t / 4, a[1] + (b[1] - a[1]) * t / 4});
        }
    }
    // Where shape i's boundary lies relative to shape k: inside (-1), outside (+1), across (0), or
    // on it throughout (2).
    const auto where = [&](size_t i, size_t k) {
        const Shape &a = L.shapes[i], &b = L.shapes[k];
        bool inside = false, outside = false;
        for (const Point& p : samples[i]) {
            const double m = side_of(b, corners[k], wrap(a.cx + p[0] - b.cx, Lx), wrap(a.cy + p[1] - b.cy, Ly));
            inside = inside || m < -tol;
            outside = outside || m > tol;
        }
        return inside && outside ? 0 : inside ? -1 : outside ? 1 : 2;
    };
    for (size_t i = 1; i < n; ++i)
        for (size_t k = 0; k < i; ++k) {
            const int a = where(i, k);
            const std::string pair = "shapes " + std::to_string(k) + " and " + std::to_string(i) + " of a layer";
            if (a == 0 || a == 2) throw std::invalid_argument(pair + " overlap; a shape may only lie wholly inside an earlier one");
            if (a < 0) {
                in[i] = int(k);  // the latest is the innermost
            } else if (where(k, i) != 1) {
                throw std::invalid_argument(pair + ": the later one covers the earlier; list the outer shape first");
            }
        }
    return in;
}

// A layer's profile f(x, y): a background value and patches, each a shape with its own value, on
// the value under it (the background, or the shape it lies inside). Lengths are in units of the
// periods (the cell is the unit square), except for shapes in length units (in_length_units).
struct Patch {
    Shape::Kind kind;
    double cx, cy, sx, sy;
    cd value, under;
    bool length_units = false;
    Shape shape{};
    std::vector<Point> corners;
    double lx = 1, ly = 1;  // the periods, for shapes in length units
};

// Fourier coefficient (dp, dq) of the indicator of a patch over the unit cell. In 1D (two_d false),
// y does not enter: rectangles are stripes.
cd patch_coefficient(const Patch& s, int dp, int dq, bool two_d, double aspect) {
    if (s.length_units)
        return shape_transform(s.shape, s.corners, 2 * pi * dp / s.lx, 2 * pi * dq / s.ly) / (s.lx * s.ly);
    const double gx = 2 * pi * dp, gy = 2 * pi * dq;  // in units of 1 / period
    const cd phase = std::exp(-j * (gx * s.cx + gy * s.cy));
    if (s.kind == Shape::Kind::rectangle) {
        const double fy = two_d ? s.sy * sinc(gy * s.sy / 2) : 1.0;
        return s.sx * sinc(gx * s.sx / 2) * fy * phase;
    }
    // A circle of radius r (in units of the x period; the cell is 1 by 1 / aspect in those units,
    // where aspect = period_x / period_y, and y lengths were scaled by it).
    // In cell units: x' = x, y' = y aspect; the circle becomes an ellipse with semi-axes r and
    // r aspect. Its coefficient is that of a unit circle at the scaled frequency.
    const double r = s.sx;
    const double g = std::hypot(gx * r, gy * r * aspect);
    const double area = pi * r * r * aspect;
    const double shape = g < 1e-8 ? 1.0 : 2 * std::cyl_bessel_j(1, g) / g;
    return area * shape * phase;
}

// Toeplitz matrix over the harmonics kept, from the coefficients f(dp, dq).
template <class F>
Mat toeplitz(const Harmonics& h, F f) {
    const auto biggest = [](const std::vector<int>& v) {
        return std::abs(*std::max_element(v.begin(), v.end(), [](int a, int b) { return std::abs(a) < std::abs(b); }));
    };
    const int P = 2 * biggest(h.p), Q = 2 * biggest(h.q);
    std::vector<cd> table((2 * P + 1) * (2 * Q + 1));
    for (int dp = -P; dp <= P; ++dp)
        for (int dq = -Q; dq <= Q; ++dq) table[(dp + P) * (2 * Q + 1) + dq + Q] = f(dp, dq);
    const Index n = h.size();
    Mat C(n, n);
    for (Index r = 0; r < n; ++r)
        for (Index c = 0; c < n; ++c) C(r, c) = table[(h.p[r] - h.p[c] + P) * (2 * Q + 1) + h.q[r] - h.q[c] + Q];
    return C;
}

class Profile {
public:
    Profile(cd background, std::vector<Patch> patches, bool two_d, double aspect)
        : f0_(background), patches_(std::move(patches)), two_d_(two_d), aspect_(aspect) {}

    cd coefficient(int dp, int dq) const {
        cd a = (dp == 0 && dq == 0) ? f0_ : cd(0.0);
        for (const Patch& s : patches_) a += (s.value - s.under) * patch_coefficient(s, dp, dq, two_d_, aspect_);
        return a;
    }

    // Convolution (Toeplitz) matrix over the harmonics kept.
    Mat convolution(const Harmonics& h) const {
        return toeplitz(h, [this](int dp, int dq) { return coefficient(dp, dq); });
    }

private:
    cd f0_;
    std::vector<Patch> patches_;
    bool two_d_;
    double aspect_;
};

// The branch of sqrt with Re >= 0, and Im > 0 when it is (numerically) imaginary: in exp(+j w t)
// a mode exp(-lambda z) then decays or propagates forward.
cd forward_root(cd e) {
    cd l = std::sqrt(e);
    if (std::abs(l.real()) <= 1e-12 * std::abs(l) && l.imag() < 0) l = -l;
    return l;
}

// kz in a homogeneous medium of permittivity e (exp(+j w t)): Rumpf's conj(sqrt(conj(e) - kx^2 - ky^2)).
Vec kz_of(cd e, const Vec& kx, const Vec& ky) {
    Vec kz(kx.size());
    for (Index i = 0; i < kx.size(); ++i)
        kz(i) = std::conj(std::sqrt(std::conj(e) - kx(i) * kx(i) - ky(i) * ky(i)));
    return kz;
}

// Q of a homogeneous medium, mu = 1.
Mat q_homogeneous(cd e, const Vec& kx, const Vec& ky) {
    const Index n = kx.size();
    Mat Q = Mat::Zero(2 * n, 2 * n);
    for (Index i = 0; i < n; ++i) {
        Q(i, i) = kx(i) * ky(i);
        Q(i, n + i) = e - kx(i) * kx(i);
        Q(n + i, i) = ky(i) * ky(i) - e;
        Q(n + i, n + i) = -ky(i) * kx(i);
    }
    return Q;
}

struct Modes {
    Mat W, V;
    Vec lambda;  // modes go as exp(-lambda k0 z)
};

Modes homogeneous_modes(cd e, const Vec& kx, const Vec& ky) {
    const Index n = kx.size();
    const Vec kz = kz_of(e, kx, ky);
    Vec lambda(2 * n);
    lambda << j * kz, j * kz;
    Mat Q = q_homogeneous(e, kx, ky);
    Mat V = Q * lambda.cwiseInverse().asDiagonal();
    return {Mat::Identity(2 * n, 2 * n), V, lambda};
}

// The layer's patches in cell units (x over period, y over period_y), permittivities in exp(+j w t).
std::vector<Patch> patches_of(const Layer& L, const Stack& st, bool invert) {
    const bool two_d = st.period_y > 0;
    auto value = [&](cd e) { return invert ? 1.0 / std::conj(e) : std::conj(e); };
    std::vector<Patch> out;
    const cd background = value(L.eps);
    for (const Segment& s : L.segments) {
        if (!(s.x0 >= 0 && s.x1 <= 1 && s.x0 < s.x1)) throw std::invalid_argument("segment outside the period");
        out.push_back({Shape::Kind::rectangle, (s.x0 + s.x1) / 2, 0.5, s.x1 - s.x0, 1.0, value(s.eps), background});
    }
    if (L.shapes.empty()) return out;
    if (!two_d) throw std::invalid_argument("shapes need a 2D stack (period_y > 0)");
    const std::vector<int> in = containers(L, st);
    for (size_t i = 0; i < L.shapes.size(); ++i) {
        const Shape& s = L.shapes[i];
        if (!(s.sx > 0 && (s.sy > 0 || s.kind == Shape::Kind::circle)) && s.kind != Shape::Kind::polygon)
            throw std::invalid_argument("a shape's size must be positive");
        const cd under = in[i] < 0 ? background : value(L.shapes[size_t(in[i])].eps);
        Patch p{s.kind, s.cx / st.period, s.cy / st.period_y, s.sx / st.period, s.sy / st.period_y, value(s.eps), under};
        if (in_length_units(s)) {
            p.length_units = true;
            p.shape = s;
            if (s.kind == Shape::Kind::polygon) p.corners = polygon_corners(s);
            p.lx = st.period;
            p.ly = st.period_y;
        } else if (s.kind == Shape::Kind::circle) {
            p.sy = 0.0;  // a circle keeps its radius in units of the x period; patch_coefficient scales y
        }
        out.push_back(std::move(p));
    }
    return out;
}

// The normal-vector method (Schuster et al., JOSA A 24, 2880 (2007)) needs a unit vector field n
// normal to every interface in the layer; away from them any smooth continuation will do, and the
// choice changes only how fast the result converges, not its limit. What enters is the projector
// w n n^T, and it should be smooth where eps is: a discontinuous one (a radial field flips sign at
// the cell's edge and is singular at a post's center) made the convergence oscillate. So:
// - around a circle, n is radial and the weight w is 1 at the circle, tapering smoothly (cos^2)
//   to 0 at its center and at the cell's inscribed circle about it;
// - in and near a rectangle, n is the normal of the nearest edge (w = 1). A rectangle as wide as
//   the cell (a stripe) has no edges in that direction, so a 1D grating gets n = x everywhere
//   and Li's rule.
// Each point takes the field of the shape whose boundary is nearest.
struct NormalField {
    // Convolution matrices of w nx nx, w nx ny and w ny ny.
    Mat xx, xy, yy;
};

// A 2D layer's shapes in length units, its segments as stripes along y.
std::vector<Shape> shapes_of(const Layer& L, const Stack& st) {
    std::vector<Shape> shapes = L.shapes;
    for (const Segment& s : L.segments)
        shapes.push_back(Shape::rectangle((s.x0 + s.x1) / 2 * st.period, st.period_y / 2, (s.x1 - s.x0) * st.period,
                                          st.period_y, s.eps));
    return shapes;
}

// Whether a 2D layer is unchanged by the mirror x -> -x (in_x) or y -> -y about the cell's origin
// (the same mirror as about its center, by periodicity): every shape has a mirror image among them.
// A shape's mirror image under x -> -x (in_x) or y -> -y.
Shape mirrored(const Shape& s, bool in_x) {
    Shape m = s;
    (in_x ? m.cx : m.cy) *= -1;
    m.angle_deg = -s.angle_deg;
    for (Point& v : m.vertices) v[in_x ? 0 : 1] *= -1;
    return m;
}

// Whether two shapes are the same, to tol, their centers compared modulo the periods.
bool same_shape(const Shape& a, const Shape& b, double Lx, double Ly, double tol) {
    if (a.kind != b.kind || a.eps != b.eps || std::abs(wrap(a.cx - b.cx, Lx)) > tol ||
        std::abs(wrap(a.cy - b.cy, Ly)) > tol)
        return false;
    const auto eq = [&](double x, double y) { return std::abs(x - y) <= tol; };
    const auto apart = [](double deg) {  // modulo 180 degrees
        const double r = std::abs(std::fmod(deg, 180.0));
        return std::min(r, 180 - r);
    };
    switch (a.kind) {
    case Shape::Kind::circle: return eq(a.sx, b.sx);
    case Shape::Kind::rectangle:
    case Shape::Kind::ellipse:
        if (a.kind == Shape::Kind::ellipse && eq(a.sx, a.sy)) return eq(b.sx, b.sy) && eq(a.sx, b.sx);
        return (eq(a.sx, b.sx) && eq(a.sy, b.sy) && apart(a.angle_deg - b.angle_deg) <= 1e-9) ||
               (eq(a.sx, b.sy) && eq(a.sy, b.sx) && apart(a.angle_deg - b.angle_deg - 90) <= 1e-9);
    default: {
        if (a.vertices.size() != b.vertices.size()) return false;
        for (const Point& p : a.vertices) {
            const bool found = std::any_of(b.vertices.begin(), b.vertices.end(), [&](const Point& q) {
                return eq(p[0] - a.cx, q[0] - b.cx) && eq(p[1] - a.cy, q[1] - b.cy);
            });
            if (!found) return false;
        }
        return true;
    }
    }
}

bool mirror_symmetric(const Layer& L, const Stack& st, bool in_x) {
    const double Lx = st.period, Ly = st.period_y, tol = 1e-9 * std::max(Lx, Ly);
    const std::vector<Shape> shapes = shapes_of(L, st);
    for (const Shape& s : shapes) {
        const Shape m = mirrored(s, in_x);
        const bool found =
            std::any_of(shapes.begin(), shapes.end(), [&](const Shape& t) { return same_shape(m, t, Lx, Ly, tol); });
        if (!found) return false;
    }
    return true;
}

NormalField normal_field(const Layer& L, const Stack& st, const Harmonics& h) {
    const double Lx = st.period, Ly = st.period_y;
    const std::vector<Shape> shapes = shapes_of(L, st);
    const double inscribed = 0.5 * std::min(Lx, Ly);
    std::vector<std::vector<Point>> outlines(shapes.size());
    for (size_t k = 0; k < shapes.size(); ++k)
        if (in_length_units(shapes[k])) outlines[k] = outline(shapes[k], 128);
    const auto normal = [&](double x, double y) {
        double best = INFINITY, nx = 1, ny = 0, w = 1;
        for (size_t k = 0; k < shapes.size(); ++k) {
            const Shape& s = shapes[k];
            const double du = wrap(x - s.cx, Lx), dv = wrap(y - s.cy, Ly);
            double d, ux, uy, ws = 1;
            if (in_length_units(s)) {
                // n from the nearest point of the outline (a fine polygon for an ellipse); inside an
                // ellipse, weighted by sin^2 of its normalized radius, as inside a circle.
                const Nearest q = nearest_on(outlines[k], du, dv);
                d = q.d;
                if (d > 1e-12 * std::max(Lx, Ly)) {
                    ux = q.away[0];
                    uy = q.away[1];
                } else {
                    ux = q.normal[0];
                    uy = q.normal[1];
                }
                if (s.kind == Shape::Kind::ellipse) {
                    const auto [c, sn] = axes(s);
                    const double rho = std::hypot((du * c + dv * sn) / s.sx, (-du * sn + dv * c) / s.sy);
                    if (rho <= 1) ws = std::pow(std::sin(pi / 2 * rho), 2);
                }
            } else if (s.kind == Shape::Kind::circle) {
                const double r = s.sx, rho = std::hypot(du, dv);
                d = std::abs(rho - r);
                ux = rho > 0 ? du / rho : 1.0;
                uy = rho > 0 ? dv / rho : 0.0;
                if (rho <= r) {
                    ws = std::pow(std::sin(pi / 2 * rho / r), 2);
                } else if (r < 0.95 * inscribed) {
                    ws = rho >= inscribed ? 0.0 : std::pow(std::cos(pi / 2 * (rho - r) / (inscribed - r)), 2);
                }
            } else {
                const double a = s.sx / 2, b = s.sy / 2;
                const bool edges_x = s.sx < Lx * (1 - 1e-12), edges_y = s.sy < Ly * (1 - 1e-12);
                if (!edges_x && !edges_y) continue;
                const bool inside = (!edges_x || std::abs(du) <= a) && (!edges_y || std::abs(dv) <= b);
                if (inside) {
                    const double ex = edges_x ? a - std::abs(du) : INFINITY;
                    const double ey = edges_y ? b - std::abs(dv) : INFINITY;
                    d = std::min(ex, ey);
                    ux = ex <= ey ? 1.0 : 0.0;
                    uy = ex <= ey ? 0.0 : 1.0;
                } else {
                    const double qx = edges_x ? du - std::clamp(du, -a, a) : 0.0;
                    const double qy = edges_y ? dv - std::clamp(dv, -b, b) : 0.0;
                    d = std::hypot(qx, qy);
                    ux = qx / d;
                    uy = qy / d;
                }
            }
            if (d < best) best = d, nx = ux, ny = uy, w = ws;
        }
        return std::array<double, 3>{nx, ny, w};
    };

    // Sampled at the centers of a grid fine enough for the coefficients needed, then transformed
    // (x first, then y).
    const auto biggest = [](const std::vector<int>& v) {
        return std::abs(*std::max_element(v.begin(), v.end(), [](int a, int b) { return std::abs(a) < std::abs(b); }));
    };
    const int P = 2 * biggest(h.p), Q = 2 * biggest(h.q);
    const int G = std::max(256, 16 * std::max(P, Q));
    std::vector<double> fxx(size_t(G) * G), fxy(fxx.size()), fyy(fxx.size());
    for (int iy = 0; iy < G; ++iy)
        for (int ix = 0; ix < G; ++ix) {
            const auto [nx, ny, w] = normal((ix + 0.5) / G * Lx, (iy + 0.5) / G * Ly);
            const size_t k = size_t(iy) * G + ix;
            fxx[k] = w * nx * nx;
            fxy[k] = w * nx * ny;
            fyy[k] = w * ny * ny;
        }
    // The samples are placed symmetrically about the origin, but rounding can break a tie (on a
    // square post's diagonal, say) differently at a point and at its mirror image. A symmetric
    // layer gets an exactly symmetric field: nx ny is odd under either mirror, the others even.
    for (const bool in_x : {true, false}) {
        if (!mirror_symmetric(L, st, in_x)) continue;
        for (int iy = 0; iy < G; ++iy)
            for (int ix = 0; ix < G; ++ix) {
                const size_t k = size_t(iy) * G + ix;
                const size_t m = in_x ? size_t(iy) * G + (G - 1 - ix) : size_t(G - 1 - iy) * G + ix;
                if (m <= k) continue;
                fxx[k] = fxx[m] = 0.5 * (fxx[k] + fxx[m]);
                fyy[k] = fyy[m] = 0.5 * (fyy[k] + fyy[m]);
                const double a = 0.5 * (fxy[k] - fxy[m]);
                fxy[k] = a;
                fxy[m] = -a;
            }
    }
    const auto transform = [&](const std::vector<double>& f) {
        // a(dp, iy) = sum_x f exp(-j 2 pi dp x'), then over y.
        std::vector<cd> ex(size_t(2 * P + 1) * G), ey(size_t(2 * Q + 1) * G);
        for (int dp = -P; dp <= P; ++dp)
            for (int i = 0; i < G; ++i) ex[size_t(dp + P) * G + i] = std::exp(-j * (2 * pi * dp * (i + 0.5) / G));
        for (int dq = -Q; dq <= Q; ++dq)
            for (int i = 0; i < G; ++i) ey[size_t(dq + Q) * G + i] = std::exp(-j * (2 * pi * dq * (i + 0.5) / G));
        std::vector<cd> a(size_t(2 * P + 1) * G);
        for (int dp = 0; dp < 2 * P + 1; ++dp)
            for (int iy = 0; iy < G; ++iy) {
                cd s = 0;
                for (int ix = 0; ix < G; ++ix) s += f[size_t(iy) * G + ix] * ex[size_t(dp) * G + ix];
                a[size_t(dp) * G + iy] = s;
            }
        std::vector<cd> c(size_t(2 * P + 1) * (2 * Q + 1));
        for (int dp = 0; dp < 2 * P + 1; ++dp)
            for (int dq = 0; dq < 2 * Q + 1; ++dq) {
                cd s = 0;
                for (int iy = 0; iy < G; ++iy) s += a[size_t(dp) * G + iy] * ey[size_t(dq) * G + iy];
                c[size_t(dp) * (2 * Q + 1) + dq] = s / (double(G) * G);
            }
        return toeplitz(h, [&](int dp, int dq) { return c[size_t(dp + P) * (2 * Q + 1) + dq + Q]; });
    };
    return {transform(fxx), transform(fxy), transform(fyy)};
}

// Symmetry (normal incidence on a symmetric cell) gives modes with equal eigenvalues. Any basis of
// their eigenspace will do, but the solver can return nearly parallel eigenvectors for them (PQ is
// not normal), and W is then nearly singular: the result changed by 4e-8 with the order in which
// the harmonics were listed. Each cluster of equal eigenvalues gets their mean eigenvalue and an
// orthonormal basis of its eigenspace: the eigenvectors' own span when they are independent, or
// else the span found by inverse iteration from them.
void degenerate_eigenspaces(const Mat& A, Vec& ev, Mat& W) {
    const Index n = ev.size();
    std::vector<bool> done(static_cast<size_t>(n), false);
    for (Index i = 0; i < n; ++i) {
        if (done[i]) continue;
        std::vector<Index> cluster{i};
        for (Index k = i + 1; k < n; ++k)
            if (!done[k] && std::abs(ev(k) - ev(i)) <= 1e-10 * std::max(1.0, std::abs(ev(i)))) cluster.push_back(k);
        for (Index k : cluster) done[k] = true;
        if (cluster.size() < 2) continue;
        const Index m = static_cast<Index>(cluster.size());
        Mat X(n, m);
        cd mu = 0;
        for (Index c = 0; c < m; ++c) {
            X.col(c) = W.col(cluster[c]).normalized();
            mu += ev(cluster[c]);
        }
        mu /= double(m);
        const Eigen::VectorXd sv = Eigen::JacobiSVD<Mat>(X).singularValues();
        const auto orthonormal = [&](const Mat& Y) -> Mat {
            return Eigen::HouseholderQR<Mat>(Y).householderQ() * Mat::Identity(n, m);
        };
        X = orthonormal(X);
        if (sv(m - 1) < 1e-6 * sv(0)) {
            // Shifted just off the eigenvalue, so that the solve is not exactly singular.
            const Eigen::PartialPivLU<Mat> lu(A - (mu + 1e-12 * std::max(1.0, std::abs(mu))) * Mat::Identity(n, n));
            for (int it = 0; it < 3; ++it) X = orthonormal(lu.solve(X));
        }
        for (Index c = 0; c < m; ++c) {
            W.col(cluster[c]) = X.col(c);
            ev(cluster[c]) = mu;
        }
    }
}

bool homogeneous(const Layer& L, const Options& opt) {
    return L.segments.empty() && L.shapes.empty() && !opt.force_eigen;
}

// A patterned layer's P and Q: d(Ex, Ey)/dz' = P (Hx, Hy) and d(Hx, Hy)/dz' = Q (Ex, Ey).
std::pair<Mat, Mat> layer_pq(const Layer& L, const Stack& st, const Harmonics& h, const Vec& kx, const Vec& ky,
                             const Options& opt) {
    const Index n = h.size();
    const cd e0 = std::conj(L.eps);
    const bool two_d = st.period_y > 0;
    const double aspect = two_d ? st.period / st.period_y : 1.0;
    const Mat E = Profile(e0, patches_of(L, st, false), two_d, aspect).convolution(h);  // Laurent
    const Mat Ezi = E.inverse();  // Ez: Laurent, then inverted

    // The in-plane permittivity, acting on (Ex, Ey). Laurent: E on both. 1D, Li: the inverse rule
    // for Ex. 2D, normal vectors: E - D [[n n^T]] with D = E - [[1/eps]]^-1, which is the inverse
    // rule for the field normal to the interfaces and Laurent's for the tangential one.
    Mat Exx = E, Exy = Mat::Zero(n, n), Eyx = Mat::Zero(n, n), Eyy = E;
    if (!opt.laurent_only) {
        const Mat inverse_rule = Profile(1.0 / e0, patches_of(L, st, true), two_d, aspect).convolution(h).inverse();
        if (!two_d) {
            Exx = inverse_rule;
        } else {
            const NormalField N = normal_field(L, st, h);
            const Mat D = E - inverse_rule;
            Exx = E - 0.5 * (D * N.xx + N.xx * D);
            Exy = -0.5 * (D * N.xy + N.xy * D);
            Eyx = Exy;
            Eyy = E - 0.5 * (D * N.yy + N.yy * D);
        }
    }

    const Mat Kx = kx.asDiagonal(), Ky = ky.asDiagonal();
    const Mat I = Mat::Identity(n, n);
    Mat P(2 * n, 2 * n), Q(2 * n, 2 * n);
    P << Kx * Ezi * Ky, I - Kx * Ezi * Kx, Ky * Ezi * Ky - I, -Ky * Ezi * Kx;
    Q << Kx * Ky + Eyx, Eyy - Kx * Kx, Ky * Ky - Exx, -Ky * Kx - Exy;
    return {P, Q};
}

Modes modes_from_pq(const Mat& P, const Mat& Q) {
    const Mat PQ = P * Q;
    Eigen::ComplexEigenSolver<Mat> es(PQ);
    if (es.info() != Eigen::Success) throw std::runtime_error("eigen solver failed");
    Vec ev = es.eigenvalues();
    Mat W = es.eigenvectors();
    degenerate_eigenspaces(PQ, ev, W);
    Vec lambda = ev.unaryExpr([](cd e) { return forward_root(e); });
    const Mat V = Q * W * lambda.cwiseInverse().asDiagonal();
    return {W, V, lambda};
}

Modes layer_modes(const Layer& L, const Stack& st, const Harmonics& h, const Vec& kx, const Vec& ky,
                  const Options& opt) {
    if (homogeneous(L, opt)) return homogeneous_modes(std::conj(L.eps), kx, ky);
    const auto [P, Q] = layer_pq(L, st, h, kx, ky, opt);
    return modes_from_pq(P, Q);
}

// S-matrix of a layer of thickness d (normalized k0 d) between two gap media (W0 = I, V0).
SMatrix layer_s(const Modes& m, const Mat& V0, double k0d) {
    const Mat Wi = m.W.inverse();
    const Mat Vi = m.V.inverse();
    const Mat A = Wi + Vi * V0;
    const Mat B = Wi - Vi * V0;
    const Vec x = (-m.lambda * k0d).array().exp();
    const Mat X = x.asDiagonal();
    const Mat Ai = A.inverse();
    const Mat XB = X * B;
    const Mat D = A - XB * Ai * XB;
    const Mat Di = D.inverse();
    const Mat S11 = Di * (XB * Ai * X * A - B);
    const Mat S12 = Di * X * (A - B * Ai * B);
    return {S11, S12, S12, S11};
}

Harmonics harmonics_of(const Stack& st, const Options& opt) {
    const bool two_d = st.period_y > 0;
    Harmonics h;
    if (!opt.orders.empty()) {
        for (const auto& [m, n] : opt.orders) {
            if (!two_d && n != 0) throw std::invalid_argument("a 1D stack keeps only orders (m, 0)");
            h.p.push_back(-m);
            h.q.push_back(-n);
        }
    } else {
        const int Mx = opt.max_order, My = two_d ? (opt.max_order_y < 0 ? opt.max_order : opt.max_order_y) : 0;
        for (int p = -Mx; p <= Mx; ++p)
            for (int q = -My; q <= My; ++q) {
                h.p.push_back(p);
                h.q.push_back(q);
            }
    }
    for (Index i = 0; i < h.size(); ++i)
        if (h.p[i] == 0 && h.q[i] == 0) {
            h.zero = i;
            return h;
        }
    throw std::invalid_argument("the orders kept must include (0, 0)");
}

// Mirror symmetry. When the incidence lies in a mirror plane of every layer (kx = 0 for x -> -x,
// ky = 0 for y -> -y), the fields split into parts even or odd under the mirror, which do not
// couple. Under x -> -x a part with Ex even has Ey and Hx odd and Hy even; under y -> -y, the same.
// So a part is set by the parity a of Ex (one sign per mirror used): Ex and Hy have parity a, Ey
// and Hx the opposite. The incident (0, 0) order excites at most two parts, Ex even and Ey even,
// and each is solved in a basis of its own, a quarter of the harmonics' size with both mirrors.
//
// A basis vector is a combination of a harmonic (p, q) with its mirror images, sign by parity,
// normalized: columns of a real orthonormal matrix, kept as their nonzero entries.
using Basis = std::vector<std::vector<std::pair<Index, double>>>;

struct Mirrors {
    bool x = false, y = false;
};

// The basis of functions over the harmonics with parity sx under x -> -x (if mirrors.x) and sy
// under y -> -y (if mirrors.y), its indices offset by `offset`.
void add_parity_basis(Basis& b, const Harmonics& h, Mirrors mirrors, int sx, int sy, Index offset) {
    std::vector<Index> at;  // index of (p, q) by position in a table over the extents
    const int Pm = std::abs(*std::max_element(h.p.begin(), h.p.end(), [](int a, int c) { return std::abs(a) < std::abs(c); }));
    const int Qm = std::abs(*std::max_element(h.q.begin(), h.q.end(), [](int a, int c) { return std::abs(a) < std::abs(c); }));
    at.assign(size_t(2 * Pm + 1) * (2 * Qm + 1), -1);
    const auto slot = [&](int p, int q) { return size_t(p + Pm) * (2 * Qm + 1) + q + Qm; };
    for (Index i = 0; i < h.size(); ++i) at[slot(h.p[i], h.q[i])] = i;
    for (Index i = 0; i < h.size(); ++i) {
        const int p = h.p[i], q = h.q[i];
        if ((mirrors.x && p < 0) || (mirrors.y && q < 0)) continue;   // one representative per image set
        if ((mirrors.x && sx < 0 && p == 0) || (mirrors.y && sy < 0 && q == 0)) continue;  // odd: none
        std::vector<std::pair<Index, double>> col;
        for (int fx : {1, -1})
            for (int fy : {1, -1}) {
                if ((fx < 0 && (!mirrors.x || p == 0)) || (fy < 0 && (!mirrors.y || q == 0))) continue;
                col.push_back({at[slot(fx * p, fy * q)] + offset, (fx < 0 ? sx : 1) * (fy < 0 ? sy : 1) * 1.0});
            }
        for (auto& [k, w] : col) w /= std::sqrt(double(col.size()));
        b.push_back(std::move(col));
    }
}

// The order set must be closed under the mirrors used.
bool closed_under(const Harmonics& h, Mirrors mirrors) {
    std::vector<std::pair<int, int>> set;
    for (Index i = 0; i < h.size(); ++i) set.push_back({h.p[i], h.q[i]});
    std::sort(set.begin(), set.end());
    for (Index i = 0; i < h.size(); ++i) {
        const int p = h.p[i], q = h.q[i];
        if (mirrors.x && !std::binary_search(set.begin(), set.end(), std::make_pair(-p, q))) return false;
        if (mirrors.y && !std::binary_search(set.begin(), set.end(), std::make_pair(p, -q))) return false;
    }
    return true;
}

// Rows' basis transposed, times A, times the columns' basis.
Mat project(const Mat& A, const Basis& rows, const Basis& cols) {
    Mat R(Index(rows.size()), Index(cols.size()));
    for (size_t r = 0; r < rows.size(); ++r)
        for (size_t c = 0; c < cols.size(); ++c) {
            cd s = 0;
            for (const auto& [i, wi] : rows[r])
                for (const auto& [k, wk] : cols[c]) s += wi * wk * A(i, k);
            R(Index(r), Index(c)) = s;
        }
    return R;
}

Vec project(const Vec& v, const Basis& b) {
    Vec r(Index(b.size()));
    for (size_t c = 0; c < b.size(); ++c) {
        cd s = 0;
        for (const auto& [i, w] : b[c]) s += w * v(i);
        r(Index(c)) = s;
    }
    return r;
}

void add_expanded(Vec& v, const Vec& r, const Basis& b) {
    for (size_t c = 0; c < b.size(); ++c)
        for (const auto& [i, w] : b[c]) v(i) += w * r(Index(c));
}

// A homogeneous medium's modes in a part's basis: W = I, and kz is the same over a set of images.
Modes project(const Modes& m, const Basis& ue, const Basis& uh) {
    Vec lambda(Index(ue.size()));
    for (size_t c = 0; c < ue.size(); ++c) lambda(Index(c)) = m.lambda(ue[c].front().first);
    const Index n = lambda.size();
    return {Mat::Identity(n, n), project(m.V, uh, ue), lambda};
}

}  // namespace

cd eps_from_nk(double n, double k) { return cd(n, k) * cd(n, k); }

Result solve(const Stack& st, const Incidence& in, const Options& opt) {
    if (std::abs(st.eps_incident.imag()) > 0) throw std::invalid_argument("the incident medium must be lossless");
    const Harmonics h = harmonics_of(st, opt);
    const Index N = h.size();
    const double k0 = 2 * pi / in.wavelength;
    const double n_inc = std::sqrt(st.eps_incident.real());
    const double th = in.theta_deg * pi / 180, ph = in.phi_deg * pi / 180;
    const double kix = n_inc * std::sin(th) * std::cos(ph);
    const double kiy = n_inc * std::sin(th) * std::sin(ph);
    const double kiz = n_inc * std::cos(th);

    const double Gx = in.wavelength / st.period;  // 2 pi / (k0 period)
    const double Gy = st.period_y > 0 ? in.wavelength / st.period_y : 0.0;
    Vec kx(N), ky(N);
    for (Index i = 0; i < N; ++i) {
        kx(i) = kix - h.p[i] * Gx;
        ky(i) = kiy - h.q[i] * Gy;
    }

    // Gap medium: lossy, so that no kz in it vanishes (it cancels from the result).
    const Modes gap = homogeneous_modes(cd(1.0, -1.0), kx, ky);
    const Mat& V0 = gap.V;

    // The half-spaces' S-matrices are built on their forward modes, like a layer's; the reflected
    // waves' kz (< 0) is needed only to find their z components and power.
    const cd er = std::conj(st.eps_incident), et = std::conj(st.eps_exit);
    const Vec kz_ref = -kz_of(er, kx, ky);
    const Vec kz_trn = kz_of(et, kx, ky);
    const Modes ref = homogeneous_modes(er, kx, ky);
    const Modes trn = homogeneous_modes(et, kx, ky);

    // Source: s along z x k, p along k x s.
    Eigen::Vector3d k(kix, kiy, kiz), s, p;
    if (std::abs(th) < 1e-12)
        s = Eigen::Vector3d(0, 1, 0);
    else
        s = Eigen::Vector3d(0, 0, 1).cross(k).normalized();
    p = k.cross(s).normalized();
    // exp(-i w t) amplitudes in, exp(+j w t) inside: conjugate the polarization amplitudes.
    const cd te = std::conj(in.te), tm = std::conj(in.tm);
    const double pin = std::norm(te) + std::norm(tm);
    Vec src = Vec::Zero(2 * N);
    src(h.zero) = te * s.x() + tm * p.x();
    src(N + h.zero) = te * s.y() + tm * p.y();

    // The mirrors that apply (see Mirrors), and the parts the source excites: Ex even, Ey even.
    Mirrors mirrors;
    if (opt.symmetry && st.period_y > 0) {
        const auto all = [&](bool in_x) {
            return std::all_of(st.layers.begin(), st.layers.end(), [&](const Layer& L) { return mirror_symmetric(L, st, in_x); });
        };
        mirrors.x = std::abs(kix) < 1e-12 && all(true);
        mirrors.y = std::abs(kiy) < 1e-12 && all(false);
        if (!closed_under(h, mirrors)) mirrors = {};
    }
    struct Part {
        Basis ue, uh;  // E (Ex, Ey) and H (Hx, Hy); empty: all the harmonics
        Vec src;
        Mat V0;        // the gap medium's V in the part's basis
        SMatrix S;
        Index nx = 0;  // the size of the Ex block (in a part, the Hy block's too)
        std::vector<SMatrix> chain;  // with Options::absorption: the reflection side, each layer, the transmission side
    };
    std::vector<Part> parts;
    if (mirrors.x || mirrors.y) {
        for (const int a : {1, -1}) {
            if (src(a > 0 ? h.zero : N + h.zero) == 0.0) continue;
            Part part;
            add_parity_basis(part.ue, h, mirrors, a, a, 0);
            part.nx = Index(part.ue.size());
            add_parity_basis(part.ue, h, mirrors, -a, -a, N);
            add_parity_basis(part.uh, h, mirrors, -a, -a, 0);
            add_parity_basis(part.uh, h, mirrors, a, a, N);
            part.src = project(src, part.ue);
            part.V0 = project(V0, part.uh, part.ue);
            parts.push_back(std::move(part));
        }
    }
    if (parts.empty()) parts.push_back({{}, {}, src, V0, {}, N, {}});
    const bool reduced = !parts.front().ue.empty();
    const auto in_part = [&](const Modes& m, const Part& part) { return reduced ? project(m, part.ue, part.uh) : m; };
    // A half-space's interface with the gap medium: B, A^-1 and A of Rumpf's formulas.
    const auto interface = [&](const Modes& half, const Part& part) {
        const Mat Ip = Mat::Identity(part.V0.rows(), part.V0.cols());
        const Mat V0iV = part.V0.inverse() * in_part(half, part).V;
        return std::array<Mat, 3>{Ip - V0iV, (Ip + V0iV).inverse(), Ip + V0iV};
    };
    const auto append = [&](Part& part, SMatrix next) {
        part.S = star(part.S, next);
        if (opt.absorption) part.chain.push_back(std::move(next));
    };

    for (Part& part : parts) {
        const auto [B, Ai, A] = interface(ref, part);
        part.S = {-Ai * B, 2 * Ai, 0.5 * (A - B * Ai * B), B * Ai};
        if (opt.absorption) part.chain.push_back(part.S);
    }
    for (const Layer& L : st.layers) {
        if (homogeneous(L, opt)) {
            const Modes m = homogeneous_modes(std::conj(L.eps), kx, ky);
            for (Part& part : parts) append(part, layer_s(in_part(m, part), part.V0, k0 * L.thickness));
            continue;
        }
        const auto [P, Q] = layer_pq(L, st, h, kx, ky, opt);
        for (Part& part : parts) {
            const Modes m = reduced ? modes_from_pq(project(P, part.ue, part.uh), project(Q, part.uh, part.ue))
                                    : modes_from_pq(P, Q);
            append(part, layer_s(m, part.V0, k0 * L.thickness));
        }
    }
    Vec r = Vec::Zero(2 * N), t = Vec::Zero(2 * N);
    for (Part& part : parts) {
        const auto [B, Ai, A] = interface(trn, part);
        append(part, SMatrix{B * Ai, 0.5 * (A - B * Ai * B), 2 * Ai, -Ai * B});
        if (reduced) {
            add_expanded(r, part.S.S11 * part.src, part.ue);
            add_expanded(t, part.S.S21 * part.src, part.ue);
        } else {
            r = part.S.S11 * part.src;
            t = part.S.S21 * part.src;
        }
    }

    // Power through each interface between layers (Options::absorption), from the fields in the
    // gap medium there: with the S-matrices left and right of it, the forward amplitudes are
    // c+ = (I - SL22 SR11)^-1 SL21 src and the backward c- = SR11 c+; E = c+ + c-, H = V0 (c- - c+).
    // In Rumpf's normalized H the flux is Im sum(Ex conj Hy - Ey conj Hx), and the incident wave
    // carries kz_incident times its power: the flux at the top is (1 - R) kiz pin and at the
    // bottom T kiz pin (checked in tests/absorption.cpp). The parts do not mix: each sums alone.
    std::vector<double> flux;
    if (opt.absorption) {
        const size_t interfaces = st.layers.size() + 1;
        flux.assign(interfaces, 0.0);
        for (const Part& part : parts) {
            const auto power = [&](const Vec& cp, const Vec& cm) {
                const Vec e = cp + cm, hh = part.V0 * (cm - cp);
                const Index nx = part.nx, ny = e.size() - nx;  // Ex pairs with Hy, Ey with Hx
                return ((e.head(nx).array() * hh.tail(nx).conjugate().array()).sum() -
                        (e.tail(ny).array() * hh.head(ny).conjugate().array()).sum()).imag();
            };
            std::vector<SMatrix> left{part.chain[0]}, right(interfaces);
            for (size_t f = 1; f < interfaces; ++f) left.push_back(star(left.back(), part.chain[f]));
            right[interfaces - 1] = part.chain[interfaces];
            for (size_t f = interfaces - 1; f-- > 0;) right[f] = star(part.chain[f + 1], right[f + 1]);
            for (size_t f = 0; f < interfaces; ++f) {
                const Index n = part.src.size();
                const Vec cp = (Mat::Identity(n, n) - left[f].S22 * right[f].S11).partialPivLu().solve(left[f].S21 * part.src);
                flux[f] += power(cp, right[f].S11 * cp);
            }
        }
    }

    // A wave's s and p amplitudes (see Order), back in exp(-i w t): E and kz are conjugated; kx, ky
    // are real. s = (sx, sy, 0) is real, and p = k x s / n has p . p = 1 without conjugation (for an
    // evanescent wave p is complex), so E = as s + ap p gives as = E . s, ap = E . p. Written out:
    // Eigen's cross() conjugates complex vectors.
    const auto s_and_p = [&](Index i, cd ex, cd ey, cd ez, cd kz_engine, cd eps_engine) {
        const cd Ex = std::conj(ex), Ey = std::conj(ey), Ez = std::conj(ez), kz = std::conj(kz_engine);
        const double kxi = kx(i).real(), kyi = ky(i).real(), kt = std::hypot(kxi, kyi);
        const double sx = kt < 1e-12 ? 0.0 : -kyi / kt, sy = kt < 1e-12 ? 1.0 : kxi / kt;
        const cd n = std::sqrt(std::conj(eps_engine));
        return std::pair<cd, cd>{sx * Ex + sy * Ey, (-kz * sy * Ex + kz * sx * Ey + (kxi * sy - kyi * sx) * Ez) / n};
    };

    Result res;
    for (Index i = 0; i < N; ++i) {
        const cd rx = r(i), ry = r(N + i), tx = t(i), ty = t(N + i);
        const cd rz = -(kx(i) * rx + ky(i) * ry) / kz_ref(i);
        const cd tz = -(kx(i) * tx + ky(i) * ty) / kz_trn(i);
        const double R = (-kz_ref(i)).real() / kiz * (std::norm(rx) + std::norm(ry) + std::norm(rz)) / pin;
        const double T = kz_trn(i).real() / kiz * (std::norm(tx) + std::norm(ty) + std::norm(tz)) / pin;
        const auto [rs, rp] = s_and_p(i, rx, ry, rz, kz_ref(i), er);
        const auto [ts, tp] = s_and_p(i, tx, ty, tz, kz_trn(i), et);
        res.orders.push_back({-h.p[i], R, T, -h.q[i], rs, rp, ts, tp});
        res.R += R;
        res.T += T;
    }
    if (opt.absorption)
        for (size_t f = 0; f + 1 < flux.size(); ++f) res.absorbed.push_back((flux[f] - flux[f + 1]) / (kiz * pin));
    return res;
}

}  // namespace rcwa
