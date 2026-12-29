/*
 * Example 01: Simple 2D PLANE TRUSS (3-4-5 Pin-Jointed Cantilever)
 *
 * Demonstrates:
 *  - Creating a model and setting type "PLANE TRUSS"
 *  - Defining pinned supports and free joints in XY
 *  - Adding axial-only truss bars (bending IZ is ignored by PLANE TRUSS)
 *  - Applying a vertical joint force and verifying displacements, reactions,
 *    and axial member forces against closed-form hand statics.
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
    if (example_parse_png_arg(argc, argv, "example01.png", &png_path) < 0) return 1;

    StressModel* m = stress_create();
    if (!m) return 1;

    if (stress_model_set_title(m, "Example 01: 2D Plane Truss") != 0 ||
        stress_model_set_type(m, "PLANE TRUSS") != 0 ||
        stress_model_set_plane(m, "XY") != 0 ||
        stress_model_set_E(m, 2.0e7) != 0) {
        fprintf(stderr, "Setup error: %s\n", stress_model_get_last_error_msg(m));
        stress_free(m);
        return 1;
    }

    /* Joint 1 (0,0) and Joint 3 (0,3) are pinned supports; Joint 2 (4,0) is free */
    if (stress_model_add_joint(m, 1, 0.0, 0.0, 1, NULL) != 0 ||
        stress_model_add_joint(m, 2, 4.0, 0.0, 0, NULL) != 0 ||
        stress_model_add_joint(m, 3, 0.0, 3.0, 1, NULL) != 0) {
        stress_free(m);
        return 1;
    }

    /* Bar 1: horizontal L=4; Bar 2: diagonal L=5 */
    if (stress_model_add_member_3d(m, 1, 1, 2, 0.01, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0) != 0 ||
        stress_model_add_member_3d(m, 2, 2, 3, 0.01, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0) != 0) {
        stress_free(m);
        return 1;
    }

    if (stress_model_add_joint_load_ex(m, 2, 'F', 'Y', -12.0) != 0 ||
        stress_solve(m) != 0) {
        fprintf(stderr, "Solve error: %s\n", stress_model_get_last_error_msg(m));
        stress_free(m);
        return 1;
    }

    if (png_path) {
        int rc = example_render_apng(m, 0, png_path);
        stress_free(m);
        return (rc == 0) ? 0 : 1;
    }

    const double* d6 = stress_model_get_displacements_6(m);
    const double* r6 = stress_model_get_reactions_6(m);
    const double* mf12 = stress_model_get_member_forces_12(m);
    if (!d6 || !r6 || !mf12) {
        stress_free(m);
        return 1;
    }

    printf("=== %s ===\n", stress_model_get_title(m));
    printf("Joint 2 disp: uX = %.6f, uY = %.6f\n",
           stress_snap_zero(d6[6 + 0], 6), stress_snap_zero(d6[6 + 1], 6));
    printf("Support 1 reactions: Rx = %8.3f, Ry = %8.3f\n",
           stress_snap_zero(r6[0], 3), stress_snap_zero(r6[1], 3));
    printf("Support 3 reactions: Rx = %8.3f, Ry = %8.3f\n",
           stress_snap_zero(r6[12 + 0], 3), stress_snap_zero(r6[12 + 1], 3));
    printf("Member 1 (compression): Fx1 = %8.3f, Fx2 = %8.3f\n", mf12[0], mf12[6]);
    printf("Member 2 (tension):     Fx1 = %8.3f, Fx2 = %8.3f\n", mf12[12 + 0], mf12[12 + 6]);

    /* Hand statics: F2 = +20 tension, F1 = -16 compression */
    double expected_ux = -16.0 * 4.0 / (2.0e7 * 0.01);
    int ok = approx(d6[6 + 0], expected_ux, 1e-10) &&
             approx(r6[0], 16.0, 1e-6) &&
             approx(r6[12 + 0], -16.0, 1e-6) &&
             approx(r6[12 + 1], 12.0, 1e-6) &&
             approx(mf12[0], 16.0, 1e-6) &&
             approx(mf12[12 + 0], -20.0, 1e-6);

    stress_free(m);
    return ok ? 0 : 1;
}
