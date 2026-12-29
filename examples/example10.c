/*
 * Example 10: Mechanical Member Loads (Uniform, Linear, Inclined, Moment, Global & Self-Weight)
 *
 * Demonstrates:
 *  - Partial-span uniform ('U') and linear/trapezoidal ('L') loads
 *  - Inclined load via stress_model_add_member_load_inclined()
 *  - Concentrated member moment via stress_model_add_member_moment_load()
 *  - Global projected snow load via stress_model_add_member_global_load()
 *  - Gravity self-weight via stress_model_set_density() + stress_model_add_member_selfweight()
 */

#include "stress.h"
#include "example_viz.h"
#include <math.h>
#include <stdio.h>

static int approx(double a, double b, double tol) {
    return fabs(a - b) <= tol;
}

int main(int argc, char** argv) {
    const char* png_path = NULL;
    if (example_parse_png_arg(argc, argv, "example10.png", &png_path) < 0) return 1;

    StressModel* m = stress_create();
    if (!m) return 1;

    if (stress_model_set_title(m, "Example 10: Mechanical Member Loads") != 0 ||
        stress_model_set_type(m, "PLANE FRAME") != 0 ||
        stress_model_set_plane(m, "XY") != 0 ||
        stress_model_set_E(m, 2.0e7) != 0 ||
        stress_model_set_G(m, 8.0e6) != 0 ||
        stress_model_set_density(m, 25.0) != 0) {
        stress_free(m);
        return 1;
    }

    /* Sloped rafter from (0,0) to (3,4) -> L = 5.0, horizontal projection = 3.0 */
    if (stress_model_add_joint(m, 1, 0.0, 0.0, 1, NULL) != 0 ||
        stress_model_add_joint(m, 2, 3.0, 4.0, 1, NULL) != 0 ||
        stress_model_add_member_3d(m, 1, 1, 2, 0.1, 0.0, 0.0, 0.0, 0.0, 1.0e-3, 0.0) != 0) {
        stress_free(m);
        return 1;
    }

    /* Case 0: Global Y uniform snow load (-10 / unit horizontal projection -> total Ry = 30) */
    double gv[4] = {-10.0, 0.0, 0.0, 0.0};
    if (stress_model_set_load_case_title(m, 0, "GLOBAL SNOW") != 0 ||
        stress_model_add_member_global_load(m, 1, 'Y', 'U', gv) != 0) {
        stress_free(m);
        return 1;
    }

    /* Case 1: Self-weight factor 1.0 (q = -25 * 0.1 = -2.5/m over L=5 -> total Ry = 12.5) */
    if (stress_model_add_load_case(m, "SELF WEIGHT") != 0 ||
        stress_model_add_member_selfweight(m, 1, 'Y', 1.0) != 0) {
        stress_free(m);
        return 1;
    }

    /* Case 2: Combined partial-span uniform, linear, inclined point load, and concentrated moment */
    double uv[4] = {-4.0, 1.0, 3.0, 0.0};
    double lv[4] = {-2.0, -6.0, 0.0, 5.0};
    double iv[4] = {-8.0, 2.5, 0.0, 0.0};
    if (stress_model_add_load_case(m, "MIXED LOCAL") != 0 ||
        stress_model_add_member_load(m, 1, 'Y', 'U', uv) != 0 ||
        stress_model_add_member_load(m, 1, 'Y', 'L', lv) != 0 ||
        stress_model_add_member_load_inclined(m, 1, 'Y', 'C', iv, 45.0) != 0 ||
        stress_model_add_member_moment_load(m, 1, 'Z', 12.0, 2.5) != 0 ||
        stress_solve(m) != 0) {
        fprintf(stderr, "Solve error: %s\n", stress_model_get_last_error_msg(m));
        stress_free(m);
        return 1;
    }

    if (png_path) {
        int rc = example_render_apng(m, 2, png_path);
        stress_free(m);
        return (rc == 0) ? 0 : 1;
    }

    const double* r0 = stress_model_get_case_reactions_6(m, 0);
    const double* r1 = stress_model_get_case_reactions_6(m, 1);
    const double* r2 = stress_model_get_case_reactions_6(m, 2);

    printf("=== %s ===\n", stress_model_get_title(m));
    printf("Case 0 (Global Snow):  R1y + R2y = %.3f (expected 30.000)\n", r0[1] + r0[7]);
    printf("Case 1 (Self-Weight):  R1y + R2y = %.3f (expected 12.500)\n", r1[1] + r1[7]);
    printf("Case 2 (Mixed Local):  R1=(%.2f, %.2f), R2=(%.2f, %.2f)\n",
           r2[0], r2[1], r2[6], r2[7]);

    int ok = approx(r0[1] + r0[7], 30.0, 1e-6) &&
             approx(r1[1] + r1[7], 12.5, 1e-6);

    stress_free(m);
    return ok ? 0 : 1;
}
