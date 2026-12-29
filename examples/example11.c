/*
 * Example 11: Imposed Deformations (Thermal, Shrinkage, Member Distortion & Support Settlement)
 *
 * Demonstrates:
 *  - Uniform temperature change with stress_model_set_cte() + stress_model_add_member_temp_load()
 *  - Axial shrinkage strain with stress_model_add_member_shrinkage_load()
 *  - 12-DOF member end distortions with stress_model_add_member_distortion()
 *  - Prescribed support settlement with stress_model_add_joint_displacement()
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
    if (example_parse_png_arg(argc, argv, "example11.png", &png_path) < 0) return 1;

    const double E = 2.0e7;
    const double Ax = 0.1;
    const double Iz = 1.0e-3;
    const double L = 4.0;
    const double cte = 1.2e-5;

    StressModel* m = stress_create();
    if (!m) return 1;

    if (stress_model_set_title(m, "Example 11: Thermal, Shrinkage, Distortion & Settlement") != 0 ||
        stress_model_set_type(m, "PLANE FRAME") != 0 ||
        stress_model_set_plane(m, "XY") != 0 ||
        stress_model_set_E(m, E) != 0 ||
        stress_model_set_G(m, E / 2.5) != 0 ||
        stress_model_set_cte(m, cte) != 0) {
        stress_free(m);
        return 1;
    }

    if (stress_model_add_joint(m, 1, 0.0, 0.0, 1, NULL) != 0 ||
        stress_model_add_joint(m, 2, L, 0.0, 1, NULL) != 0 ||
        stress_model_add_member_3d(m, 1, 1, 2, Ax, 0.0, 0.0, 0.0, 0.0, Iz, 0.0) != 0) {
        stress_free(m);
        return 1;
    }

    /* Case 0: Restrained thermal rise dT = +50 -> axial compression P = E * Ax * cte * dT */
    if (stress_model_set_load_case_title(m, 0, "THERMAL +50") != 0 ||
        stress_model_add_member_temp_load(m, 1, 50.0) != 0) {
        stress_free(m);
        return 1;
    }

    /* Case 1: Restrained shrinkage strain = 0.001 -> axial tension P = E * Ax * 0.001 */
    if (stress_model_add_load_case(m, "SHRINKAGE") != 0 ||
        stress_model_add_member_shrinkage_load(m, 1, 0.001) != 0) {
        stress_free(m);
        return 1;
    }

    /* Case 2: End-2 member distortion dy = -0.01 */
    double dist[12] = {0};
    dist[7] = -0.01;
    if (stress_model_add_load_case(m, "DISTORTION") != 0 ||
        stress_model_add_member_distortion(m, 1, dist) != 0) {
        stress_free(m);
        return 1;
    }

    /* Case 3: Prescribed support settlement at joint 2: dy = -0.01 */
    if (stress_model_add_load_case(m, "SETTLEMENT") != 0 ||
        stress_model_add_joint_displacement(m, 2, 'F', 'Y', -0.01) != 0 ||
        stress_solve(m) != 0) {
        fprintf(stderr, "Solve error: %s\n", stress_model_get_last_error_msg(m));
        stress_free(m);
        return 1;
    }

    if (png_path) {
        int rc = example_render_apng(m, 3, png_path);
        stress_free(m);
        return (rc == 0) ? 0 : 1;
    }

    const double* r0 = stress_model_get_case_reactions_6(m, 0);
    const double* r1 = stress_model_get_case_reactions_6(m, 1);
    const double* r2 = stress_model_get_case_reactions_6(m, 2);
    const double* r3 = stress_model_get_case_reactions_6(m, 3);

    double expected_therm_rx = E * Ax * cte * 50.0;
    double expected_shrink_rx = -E * Ax * 0.001;
    double expected_settle_v1 = 12.0 * E * Iz * 0.01 / pow(L, 3);
    double expected_settle_m1 = 6.0 * E * Iz * 0.01 / (L * L);

    printf("=== %s ===\n", stress_model_get_title(m));
    printf("Thermal +50:  R1x = %.2f (expected %.2f)\n", r0[0], expected_therm_rx);
    printf("Shrinkage:    R1x = %.2f (expected %.2f)\n", r1[0], expected_shrink_rx);
    printf("Distortion:   R1y = %.2f, Mz1 = %.2f\n", r2[1], r2[5]);
    printf("Settlement:   R1y = %.2f, Mz1 = %.2f (expected %.2f, %.2f)\n",
           r3[1], r3[5], expected_settle_v1, expected_settle_m1);

    int ok = approx(r0[0], expected_therm_rx, 1e-6) &&
             approx(r1[0], expected_shrink_rx, 1e-6) &&
             approx(r2[1], expected_settle_v1, 1e-6) &&
             approx(r3[1], expected_settle_v1, 1e-6) &&
             approx(r3[5], expected_settle_m1, 1e-6);

    stress_free(m);
    return ok ? 0 : 1;
}
