/*
 * Example 02: Simple PLANE FRAME Beam (Pin-Roller Supports, Uniform + Point Load)
 *
 * Demonstrates:
 *  - Setting up a 2D PLANE FRAME in the XY plane
 *  - Pin ("MZ") and horizontal roller ("FX MZ") joint releases
 *  - Combining a uniform member load ('U') and a midspan concentrated joint load
 *  - Verifying midspan deflection and support reactions against Euler-Bernoulli theory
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
    if (example_parse_png_arg(argc, argv, "example02.png", &png_path) < 0) return 1;

    const double E = 2.0e7;
    const double Iz = 1.0e-3;
    const double L = 6.0;
    const double w = -4.0;
    const double P = -10.0;

    StressModel* m = stress_create();
    if (!m) return 1;

    if (stress_model_set_title(m, "Example 02: Simply-Supported Plane Frame Beam") != 0 ||
        stress_model_set_type(m, "PLANE FRAME") != 0 ||
        stress_model_set_plane(m, "XY") != 0 ||
        stress_model_set_E(m, E) != 0 ||
        stress_model_set_G(m, E / 2.5) != 0) {
        stress_free(m);
        return 1;
    }

    if (stress_model_add_joint(m, 1, 0.0, 0.0, 1, "MZ") != 0 ||
        stress_model_add_joint(m, 2, 0.5 * L, 0.0, 0, NULL) != 0 ||
        stress_model_add_joint(m, 3, L, 0.0, 1, "FX MZ") != 0) {
        stress_free(m);
        return 1;
    }

    /* Ay = 0 disables shear deformation for pure Euler-Bernoulli comparison */
    if (stress_model_add_member_3d(m, 1, 1, 2, 0.1, 0.0, 0.0, 0.0, 0.0, Iz, 0.0) != 0 ||
        stress_model_add_member_3d(m, 2, 2, 3, 0.1, 0.0, 0.0, 0.0, 0.0, Iz, 0.0) != 0) {
        stress_free(m);
        return 1;
    }

    double uvals[4] = {w, 0.0, 0.0, 0.0};
    if (stress_model_add_member_load(m, 1, 'Y', 'U', uvals) != 0 ||
        stress_model_add_member_load(m, 2, 'Y', 'U', uvals) != 0 ||
        stress_model_add_joint_load_ex(m, 2, 'F', 'Y', P) != 0 ||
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
    if (!d6 || !r6) {
        stress_free(m);
        return 1;
    }

    double expected_v = 5.0 * w * pow(L, 4) / (384.0 * E * Iz) +
                        P * pow(L, 3) / (48.0 * E * Iz);
    double expected_R = 0.5 * (-w * L - P);

    printf("=== %s ===\n", stress_model_get_title(m));
    printf("Midspan deflection uY = %.6f (expected %.6f)\n", d6[6 + 1], expected_v);
    printf("End rotations: rZ1 = %.6f, rZ3 = %.6f\n", d6[5], d6[12 + 5]);
    printf("Vertical reactions: R1y = %.3f, R3y = %.3f\n", r6[1], r6[12 + 1]);

    int ok = approx(d6[6 + 1], expected_v, 1e-8) &&
             approx(r6[1], expected_R, 1e-6) &&
             approx(r6[12 + 1], expected_R, 1e-6) &&
             approx(r6[5], 0.0, 1e-7) &&
             approx(r6[12 + 5], 0.0, 1e-7);

    stress_free(m);
    return ok ? 0 : 1;
}
