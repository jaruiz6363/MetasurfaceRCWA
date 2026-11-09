/* The C interface (rcwa_c.h), compiled as C and linked to the shared library only:
 *   - a bare interface gives the Fresnel coefficients, s and p, in rcwa.hpp's convention;
 *   - a lossless 2D post layer keeps R + T = 1, and its result matches the same problem in a batch
 *     exactly;
 *   - the absorbed power is reported per layer, and R + T + absorbed = 1 in a lossy layer;
 *   - errors come back as NULL or -1 with a message.
 */
#include "rcwa/rcwa_c.h"

#include <math.h>
#include <stdio.h>
#include <string.h>

static int failures = 0;

static void check(int ok, const char* what, double value) {
    printf("%-58s %.3e  %s\n", what, value, ok ? "ok" : "FAIL");
    failures += !ok;
}

int main(void) {
    const double pi = 3.14159265358979323846;
    rcwa_options opt;
    rcwa_options_default(&opt);
    check(rcwa_version() == RCWA_C_VERSION, "version", (double)rcwa_version());

    /* Air on glass (n 1.5), 30 degrees: t_s = 2 cos1 / (cos1 + n cos2), t_p = 2 cos1 / (n cos1 + cos2). */
    {
        rcwa_stack* s = rcwa_stack_new(500, 0, 1, 0, 2.25, 0);
        const double c1 = cos(30 * pi / 180), c2 = sqrt(1 - 0.25 / 2.25);
        rcwa_incidence te = {633, 30, 0, 1, 0, 0, 0}, tm = {633, 30, 0, 0, 0, 1, 0};
        rcwa_result* a = rcwa_solve(s, &te, &opt);
        rcwa_result* b = rcwa_solve(s, &tm, &opt);
        rcwa_order oa, ob;
        rcwa_result_find_order(a, 0, 0, &oa);
        rcwa_result_find_order(b, 0, 0, &ob);
        const double es = fabs(oa.ts_re - 2 * c1 / (c1 + 1.5 * c2)) + fabs(oa.ts_im);
        const double ep = fabs(ob.tp_re - 2 * c1 / (1.5 * c1 + c2)) + fabs(ob.tp_im);
        check(es < 1e-12, "bare interface, t_s against Fresnel", es);
        check(ep < 1e-12, "bare interface, t_p against Fresnel", ep);
        rcwa_result_free(a);
        rcwa_result_free(b);
        rcwa_stack_free(s);
    }

    /* TiO2 posts (n 2.4), 700 tall, radius 90, in a 300 square lattice on glass; light from the
     * glass at 20 degrees, azimuth 30 (no mirror symmetry to use). */
    {
        rcwa_stack* s = rcwa_stack_new(300, 300, 1.46 * 1.46, 0, 1, 0);
        const int l = rcwa_stack_add_layer(s, 700, 1, 0);
        rcwa_layer_add_circle(s, l, 150, 150, 90, 2.4 * 2.4, 0);
        rcwa_incidence in = {633, 20, 30, 0.6, 0, 0, 0.8};
        rcwa_options o = opt;
        o.max_order = 4;
        rcwa_result* r = rcwa_solve(s, &in, &o);
        check(r != NULL && fabs(rcwa_result_R(r) + rcwa_result_T(r) - 1) < 1e-10, "posts, R + T = 1",
              r ? fabs(rcwa_result_R(r) + rcwa_result_T(r) - 1) : 1.0);
        check(rcwa_result_order_count(r) == 81, "posts, 9 x 9 orders kept", (double)rcwa_result_order_count(r));

        const rcwa_stack* stacks[2] = {s, s};
        rcwa_incidence ins[2] = {in, in};
        rcwa_options os[2] = {o, o};
        rcwa_result* batch[2] = {NULL, NULL};
        const int done = rcwa_solve_batch(stacks, ins, os, 2, 2, batch);
        double diff = done == 0 ? 0 : 1;
        for (int k = 0; done == 0 && k < 2; ++k)
            for (int i = 0; i < rcwa_result_order_count(r); ++i) {
                rcwa_order x, y;
                rcwa_result_order(r, i, &x);
                rcwa_result_order(batch[k], i, &y);
                if (memcmp(&x, &y, sizeof x) != 0) diff = 1;
            }
        check(diff == 0, "posts, a batch on 2 threads gives identical results", diff);
        rcwa_result_free(batch[0]);
        rcwa_result_free(batch[1]);
        rcwa_result_free(r);
        rcwa_stack_free(s);
    }

    /* A lossy 1D grating (n 1.8 + 0.1i lines in air) on glass: R + T + absorbed = 1. */
    {
        rcwa_stack* s = rcwa_stack_new(800, 0, 1, 0, 2.25, 0);
        const int l = rcwa_stack_add_layer(s, 250, 1, 0);
        const double er = 1.8 * 1.8 - 0.1 * 0.1, ei = 2 * 1.8 * 0.1;
        rcwa_layer_add_segment(s, l, 0.2, 0.7, er, ei);
        rcwa_stack_add_layer(s, 100, 1.45 * 1.45, 0);
        rcwa_incidence in = {633, 15, 0, 1, 0, 0, 0};
        rcwa_options o = opt;
        o.max_order = 10;
        o.absorption = 1;
        rcwa_result* r = rcwa_solve(s, &in, &o);
        const int n = rcwa_result_absorbed_count(r);
        const double sum = rcwa_result_R(r) + rcwa_result_T(r) + rcwa_result_absorbed(r, 0) + rcwa_result_absorbed(r, 1);
        check(n == 2, "lossy grating, absorbed power for 2 layers", (double)n);
        check(fabs(sum - 1) < 1e-10 && rcwa_result_absorbed(r, 0) > 0 && rcwa_result_absorbed(r, 1) < 1e-14,
              "lossy grating, R + T + absorbed = 1", fabs(sum - 1));
        rcwa_result_free(r);
        rcwa_stack_free(s);
    }

    /* The other shapes: a fin at 30 degrees, an ellipse, a triangle and a ring, lossless: R + T = 1;
     * and a fin across the ring's edge is refused when solved. */
    {
        const double triangle[] = {40, 260, 150, 280, 90, 380};
        rcwa_stack* s = rcwa_stack_new(400, 400, 1, 0, 1.46 * 1.46, 0);
        const int l = rcwa_stack_add_layer(s, 500, 1, 0);
        rcwa_layer_add_rotated_rectangle(s, l, 100, 100, 150, 50, 30, 2.4 * 2.4, 0);
        rcwa_layer_add_ellipse(s, l, 300, 110, 70, 35, -20, 3.5 * 3.5, 0);
        rcwa_layer_add_polygon(s, l, triangle, 3, 3.5 * 3.5, 0);
        rcwa_layer_add_circle(s, l, 290, 290, 90, 2.4 * 2.4, 0);
        rcwa_layer_add_circle(s, l, 290, 290, 45, 1, 0);
        rcwa_incidence in = {633, 30, 40, 0.6, 0, 0, 0.8};
        rcwa_options o = opt;
        o.max_order = 3;
        rcwa_result* r = rcwa_solve(s, &in, &o);
        check(r != NULL && fabs(rcwa_result_R(r) + rcwa_result_T(r) - 1) < 1e-10, "fin, ellipse, triangle, ring: R + T = 1",
              r ? fabs(rcwa_result_R(r) + rcwa_result_T(r) - 1) : 1.0);
        rcwa_result_free(r);
        rcwa_layer_add_rotated_rectangle(s, l, 360, 290, 80, 20, 10, 2.4 * 2.4, 0);
        r = rcwa_solve(s, &in, &o);
        check(r == NULL && strstr(rcwa_last_error(), "overlap") != NULL, "a fin across the ring's edge is refused", 0);
        check(rcwa_layer_add_polygon(s, l, triangle, 2, 1, 0) == -1, "a polygon of two corners is refused", 0);
        rcwa_stack_free(s);
    }

    /* Errors. */
    {
        rcwa_stack* s = rcwa_stack_new(500, 0, 1, 0.1, 1, 0);
        rcwa_incidence in = {633, 0, 0, 1, 0, 0, 0};
        rcwa_result* r = rcwa_solve(s, &in, &opt);
        check(r == NULL && strstr(rcwa_last_error(), "lossless") != NULL, "a lossy incident medium is refused", 0);
        check(rcwa_layer_add_circle(s, 3, 0, 0, 1, 1, 0) == -1, "no such layer", 0);
        rcwa_stack_free(s);
    }

    printf("%d failure(s)\n", failures);
    return failures != 0;
}
