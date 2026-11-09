/* rcwa_c.h: the RCWA engine's C interface, for the shared library (rcwa_c.dll on Windows,
 * librcwa_c.dylib on macOS, librcwa_c.so on Linux) and for any language that can call C
 * (Python's ctypes, C#'s P/Invoke, Julia's ccall, ...). It is a thin layer over rcwa.hpp: the same
 * stacks, incidence, options and results, with the same units and conventions, which rcwa.hpp and
 * docs/RCWA.md describe. Complex numbers are passed as their real and imaginary parts.
 *
 * Objects are opaque and created and freed here: a stack (rcwa_stack_new ... rcwa_stack_free) and a
 * result (from rcwa_solve or rcwa_solve_batch, freed by rcwa_result_free). Functions that can fail
 * return NULL or a negative number; rcwa_last_error() then says why (per thread). No function keeps
 * a pointer it is given.
 */
#ifndef RCWA_C_H
#define RCWA_C_H

#if defined(_WIN32)
#  if defined(RCWA_C_BUILD)
#    define RCWA_API __declspec(dllexport)
#  else
#    define RCWA_API __declspec(dllimport)
#  endif
#else
#  define RCWA_API __attribute__((visibility("default")))
#endif

#ifdef __cplusplus
extern "C" {
#endif

/* The interface's version: changes when a struct or a function changes. */
#define RCWA_C_VERSION 1
RCWA_API int rcwa_version(void);

/* Why the last call on this thread that failed did so ("" if none has). */
RCWA_API const char* rcwa_last_error(void);

/* ---- The stack ---------------------------------------------------------------------------- */

typedef struct rcwa_stack rcwa_stack;

/* Periodic in x with period_x; also in y with period_y > 0 (2D), else 1D. The incident medium
 * (above the first layer) must be lossless. Permittivities in exp(-i w t), losses positive:
 * eps = (n + ik)^2. */
RCWA_API rcwa_stack* rcwa_stack_new(double period_x, double period_y,
                                    double eps_incident_re, double eps_incident_im,
                                    double eps_exit_re, double eps_exit_im);
RCWA_API void rcwa_stack_free(rcwa_stack* stack);

/* Adds a layer below the last one, uniform with permittivity eps until patterned; returns its
 * index (0 for the first, on the incident side), or -1. */
RCWA_API int rcwa_stack_add_layer(rcwa_stack* stack, double thickness, double eps_re, double eps_im);

/* Patterns a layer. 1D: a segment from x0 to x1 as fractions of the period (in 2D, a stripe along
 * y). 2D: shapes in length units, in the cell that runs from 0 to the period in x and y:
 *   - a rectangle, full widths wx and wy, centered at (cx, cy), its wx side turned angle_deg
 *     counterclockwise from x;
 *   - a circle of radius r;
 *   - an ellipse of semi-axes rx and ry, its rx axis turned angle_deg from x;
 *   - a polygon of n corners, xy = x0, y0, x1, y1, ..., in order around it, either way.
 * A shape may cross the cell's edge but must fit in one cell. Shapes must not overlap, except that
 * a shape may lie wholly inside an earlier shape of the layer, whose material it then replaces: a
 * ring is a circle with a smaller circle of the layer's material inside. Overlaps are reported by
 * rcwa_solve. Each returns 0, or -1. */
RCWA_API int rcwa_layer_add_segment(rcwa_stack* stack, int layer, double x0, double x1,
                                    double eps_re, double eps_im);
RCWA_API int rcwa_layer_add_rectangle(rcwa_stack* stack, int layer, double cx, double cy,
                                      double wx, double wy, double eps_re, double eps_im);
RCWA_API int rcwa_layer_add_rotated_rectangle(rcwa_stack* stack, int layer, double cx, double cy,
                                              double wx, double wy, double angle_deg,
                                              double eps_re, double eps_im);
RCWA_API int rcwa_layer_add_circle(rcwa_stack* stack, int layer, double cx, double cy, double r,
                                   double eps_re, double eps_im);
RCWA_API int rcwa_layer_add_ellipse(rcwa_stack* stack, int layer, double cx, double cy, double rx,
                                    double ry, double angle_deg, double eps_re, double eps_im);
RCWA_API int rcwa_layer_add_polygon(rcwa_stack* stack, int layer, const double* xy, int n,
                                    double eps_re, double eps_im);

/* ---- The incidence and the options ---------------------------------------------------------- */

typedef struct {
    double wavelength;          /* in the stack's length unit */
    double theta_deg;           /* from the z axis, in the incident medium */
    double phi_deg;             /* the plane of incidence from the x axis */
    double te_re, te_im;        /* s amplitude */
    double tm_re, tm_im;        /* p amplitude */
} rcwa_incidence;

typedef struct {
    int max_order;              /* harmonics -max_order..max_order in x */
    int max_order_y;            /* 2D: in y; -1: as in x */
    int laurent_only;           /* 1: Laurent's rule throughout (as S4 by default) */
    int symmetry;               /* 1: use the cell's mirror symmetry when the incidence allows */
    int absorption;             /* 1: also the power absorbed in each layer */
    int force_eigen;            /* 1: solve uniform layers by eigenvectors too (a check) */
    const int* orders;          /* NULL, or n_orders pairs (m, n) to keep instead; must hold (0, 0) */
    int n_orders;
} rcwa_options;

/* The defaults: max_order 0, max_order_y -1, symmetry 1, the rest 0. */
RCWA_API void rcwa_options_default(rcwa_options* options);

/* ---- Solving ---------------------------------------------------------------------------------- */

typedef struct rcwa_result rcwa_result;

/* NULL on failure. */
RCWA_API rcwa_result* rcwa_solve(const rcwa_stack* stack, const rcwa_incidence* incidence,
                                 const rcwa_options* options);

/* count independent problems on several threads (0: one per hardware thread); stacks[i],
 * incidences[i] and options[i] are problem i. Fills results[i] and returns 0, or returns -1 and
 * fills nothing. The results are identical to solving one by one. */
RCWA_API int rcwa_solve_batch(const rcwa_stack* const* stacks, const rcwa_incidence* incidences,
                              const rcwa_options* options, int count, int threads,
                              rcwa_result** results);

RCWA_API void rcwa_result_free(rcwa_result* result);

/* Summed over orders: reflected and transmitted power, as fractions of the incident power. */
RCWA_API double rcwa_result_R(const rcwa_result* result);
RCWA_API double rcwa_result_T(const rcwa_result* result);

/* One diffraction order: kx = kx_incident + m 2 pi / period_x, ky = ky_incident + n 2 pi / period_y.
 * The complex amplitudes of the reflected and transmitted electric field, in each wave's own s and
 * p (rcwa.hpp gives the convention). */
typedef struct {
    int m, n;
    double R, T;
    double rs_re, rs_im, rp_re, rp_im;
    double ts_re, ts_im, tp_re, tp_im;
} rcwa_order;

RCWA_API int rcwa_result_order_count(const rcwa_result* result);
/* Copies order i (0 .. count - 1) into *order; returns 0, or -1. */
RCWA_API int rcwa_result_order(const rcwa_result* result, int i, rcwa_order* order);
/* Finds order (m, n); returns 0, or -1 if it was not kept. */
RCWA_API int rcwa_result_find_order(const rcwa_result* result, int m, int n, rcwa_order* order);

/* With options.absorption: the power absorbed in each layer, from the incident side, as a fraction
 * of the incident power. Returns the number of layers, or 0 if not computed. */
RCWA_API int rcwa_result_absorbed_count(const rcwa_result* result);
RCWA_API double rcwa_result_absorbed(const rcwa_result* result, int layer);

#ifdef __cplusplus
}
#endif

#endif /* RCWA_C_H */
