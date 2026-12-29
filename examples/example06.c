/*
 * Example 06: 3D SPACE FRAME & Member Roll Angle (BETA)
 *
 * Demonstrates:
 *  - Building a 3D L-shaped SPACE FRAME (6 DOFs per joint)
 *  - Asymmetric rectangular cross section (Iy = 4e-3, Iz = 1e-3)
 *  - Updating the roll angle beta with stress_model_set_member_beta()
 *  - Comparing strong-axis (beta = 0 deg) vs weak-axis (beta = 90 deg) deflection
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
    if (example_parse_png_arg(argc, argv, "example06.png", &png_path) < 0) return 1;

    const double E = 2.0e7;
    const double G = E / 2.5;

    StressModel* m = stress_create();
    if (!m) return 1;

    if (stress_model_set_title(m, "Example 06: 3D Space Frame with Beta Roll") != 0 ||
        stress_model_set_type(m, "SPACE FRAME") != 0 ||
        stress_model_set_E(m, E) != 0 ||
        stress_model_set_G(m, G) != 0) {
        stress_free(m);
        return 1;
    }

    if (stress_model_add_joint_3d(m, 1, 0.0, 0.0, 0.0, 1, NULL) != 0 ||
        stress_model_add_joint_3d(m, 2, 0.0, 3.0, 0.0, 0, NULL) != 0 ||
        stress_model_add_joint_3d(m, 3, 4.0, 3.0, 0.0, 0, NULL) != 0) {
        stress_free(m);
        return 1;
    }

    if (stress_model_add_member_3d(m, 1, 1, 2, 0.1, 0.0, 0.0, 1.0e-3, 4.0e-3, 1.0e-3, 0.0) != 0 ||
        stress_model_add_member_3d(m, 2, 2, 3, 0.1, 0.0, 0.0, 1.0e-3, 4.0e-3, 1.0e-3, 0.0) != 0 ||
        stress_model_add_joint_load_ex(m, 3, 'F', 'Z', -10.0) != 0) {
        stress_free(m);
        return 1;
    }

    if (stress_solve(m) != 0) {
        stress_free(m);
        return 1;
    }
    double uz_beta0 = stress_model_get_displacements_6(m)[12 + 2];
    const double* r0 = stress_model_get_reactions_6(m);
    double r1_fz = r0[2], r1_mx = r0[3], r1_my = r0[4];

    /* Rotate beam member (index 1) by 90 degrees about its local longitudinal axis */
    if (stress_model_set_member_beta(m, 1, 90.0) != 0 ||
        stress_solve(m) != 0) {
        stress_free(m);
        return 1;
    }
    if (png_path) {
        int rc = example_render_apng(m, 0, png_path);
        stress_free(m);
        return (rc == 0) ? 0 : 1;
    }
    double uz_beta90 = stress_model_get_displacements_6(m)[12 + 2];

    printf("=== %s ===\n", stress_model_get_title(m));
    printf("Support 1 reactions: Fz = %.2f, Mx = %.2f, My = %.2f\n", r1_fz, r1_mx, r1_my);
    printf("Tip Z-disp (beta= 0 deg): %.6f\n", uz_beta0);
    printf("Tip Z-disp (beta=90 deg): %.6f\n", uz_beta90);

    double diff = fabs(uz_beta90) - fabs(uz_beta0);
    double expected_diff = 10.0 * 64.0 / (3.0 * E) * (1.0 / 1.0e-3 - 1.0 / 4.0e-3);

    int ok = approx(r1_fz, 10.0, 1e-6) &&
             approx(r1_mx, 30.0, 1e-6) &&
             approx(r1_my, -40.0, 1e-6) &&
             approx(diff, expected_diff, 1e-9);

    stress_free(m);
    return ok ? 0 : 1;
}
