/*
 * Example 05: 3D SPACE TRUSS (Tripod + Elevated Apex Tower)
 *
 * Demonstrates:
 *  - Building a 3D spatial truss using stress_model_add_joint_3d()
 *  - Applying 3D joint loads (FX, FY, FZ)
 *  - Inspecting 3D nodal translations and axial member forces
 *  - Verifying 3D global force equilibrium across all three axes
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
    if (example_parse_png_arg(argc, argv, "example05.png", &png_path) < 0) return 1;

    const double E = 1.0e7;
    const double Ax = 0.01;

    StressModel* m = stress_create();
    if (!m) return 1;

    if (stress_model_set_title(m, "Example 05: 3D Space Truss") != 0 ||
        stress_model_set_type(m, "SPACE TRUSS") != 0 ||
        stress_model_set_E(m, E) != 0) {
        stress_free(m);
        return 1;
    }

    /* Orthogonal 3D tripod meeting at joint 4 (3, 4, 5) */
    if (stress_model_add_joint_3d(m, 1, 0.0, 4.0, 5.0, 1, NULL) != 0 ||
        stress_model_add_joint_3d(m, 2, 3.0, 0.0, 5.0, 1, NULL) != 0 ||
        stress_model_add_joint_3d(m, 3, 3.0, 4.0, 0.0, 1, NULL) != 0 ||
        stress_model_add_joint_3d(m, 4, 3.0, 4.0, 5.0, 0, NULL) != 0) {
        stress_free(m);
        return 1;
    }

    if (stress_model_add_member_3d(m, 1, 1, 4, Ax, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0) != 0 ||
        stress_model_add_member_3d(m, 2, 2, 4, Ax, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0) != 0 ||
        stress_model_add_member_3d(m, 3, 3, 4, Ax, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0) != 0) {
        stress_free(m);
        return 1;
    }

    if (stress_model_add_joint_load_ex(m, 4, 'F', 'X', 6.0) != 0 ||
        stress_model_add_joint_load_ex(m, 4, 'F', 'Y', -12.0) != 0 ||
        stress_model_add_joint_load_ex(m, 4, 'F', 'Z', 15.0) != 0 ||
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
    printf("Apex 4 disp: uX = %.6f, uY = %.6f, uZ = %.6f\n",
           d6[18 + 0], d6[18 + 1], d6[18 + 2]);
    printf("Member axial forces (Fx1): M1 = %.3f, M2 = %.3f, M3 = %.3f\n",
           mf12[0], mf12[12 + 0], mf12[24 + 0]);

    double sum_rx = r6[0] + r6[6] + r6[12];
    double sum_ry = r6[1] + r6[7] + r6[13];
    double sum_rz = r6[2] + r6[8] + r6[14];

    int ok = approx(d6[18 + 0], 6.0 * 3.0 / (E * Ax), 1e-10) &&
             approx(d6[18 + 1], -12.0 * 4.0 / (E * Ax), 1e-10) &&
             approx(d6[18 + 2], 15.0 * 5.0 / (E * Ax), 1e-10) &&
             approx(sum_rx + 6.0, 0.0, 1e-6) &&
             approx(sum_ry - 12.0, 0.0, 1e-6) &&
             approx(sum_rz + 15.0, 0.0, 1e-6);

    stress_free(m);
    return ok ? 0 : 1;
}
