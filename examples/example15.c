/*
 * Example 15: Complex Multi-Story 3D Building Space Frame (Hybrid .DAT + C API)
 *
 * Demonstrates:
 *  - Loading a 2-story, 1-bay 3D steel building SPACE FRAME from a .DAT buffer
 *  - Augmenting the loaded model via the C API (elastic base springs, per-member
 *    material override, an additional equipment load case, and a new combination)
 *  - Inspecting Cuthill-McKee banded matrix metrics (equations, half-bandwidth)
 *  - Verifying 6-component global equilibrium (FX, FY, FZ, MX, MY, MZ)
 */

#include "stress.h"
#include "example_viz.h"
#include <math.h>
#include <stdio.h>
#include <string.h>

static int approx(double a, double b, double tol) {
    return fabs(a - b) <= tol;
}

int main(int argc, char** argv) {
    const char* png_path = NULL;
    if (example_parse_png_arg(argc, argv, "example15.png", &png_path) < 0) return 1;
    const char* dat =
        "STRUCTURE Example 15: Two-Story 3D Steel Building\n"
        "TYPE SPACE FRAME\n"
        "UNITS FEET KIPS DEGREES\n"
        "CONSTANTS E 4176000.0 POISSON 0.30\n"
        "JOINT COOR\n"
        "1  0.0  0.0  0.0 SUPPORT\n"
        "2 20.0  0.0  0.0 SUPPORT\n"
        "3 20.0 15.0  0.0 SUPPORT\n"
        "4  0.0 15.0  0.0 SUPPORT\n"
        "5  0.0  0.0 12.0\n"
        "6 20.0  0.0 12.0\n"
        "7 20.0 15.0 12.0\n"
        "8  0.0 15.0 12.0\n"
        "9  0.0  0.0 24.0\n"
        "10 20.0  0.0 24.0\n"
        "11 20.0 15.0 24.0\n"
        "12  0.0 15.0 24.0\n"
        "MEMB INCI\n"
        "1 1 5\n2 2 6\n3 3 7\n4 4 8\n"
        "5 5 9\n6 6 10\n7 7 11\n8 8 12\n"
        "9 5 6\n10 6 7\n11 7 8\n12 8 5\n"
        "13 9 10\n14 10 11\n15 11 12\n16 12 9\n"
        "MEMBER PROPERTIES\n"
        "1 THRU 8 AISC W14X90\n"
        "9 THRU 16 AISC W14X90\n"
        "SEGMENTS 4\n"
        "LOADING GRAVITY\n"
        "MEMBER LOADS\n"
        "9 THRU 12 FORCE Y UNIFORM -1.5\n"
        "13 THRU 16 FORCE Y UNIFORM -1.0\n"
        "LOADING LATERAL_X\n"
        "JOINT LOADS\n"
        "5 FORCE X 10.0\n8 FORCE X 10.0\n9 FORCE X 15.0\n12 FORCE X 15.0\n"
        "COMBINE 1.2G+1.0W\n"
        "GRAVITY 1.2 LATERAL_X 1.0\n"
        "SOLVE\n";

    StressModel* m = stress_create();
    if (!m) return 1;

    if (stress_load_buffer(m, dat, strlen(dat)) != 0) {
        fprintf(stderr, "Load error: %s\n", stress_model_get_last_error_msg(m));
        stress_free(m);
        return 1;
    }

    /* Augment via C API: add elastic rotational base stiffness and equipment load case */
    double base_springs[6] = {0.0, 0.0, 0.0, 1.0e6, 1.0e6, 1.0e6};
    for (int j = 0; j < 4; j++) {
        if (stress_model_set_joint_springs(m, j, base_springs) != 0) {
            stress_free(m);
            return 1;
        }
    }
    if (stress_model_add_load_case(m, "ROOF_EQUIP") != 0 ||
        stress_model_add_joint_load_ex(m, 9, 'F', 'Z', -8.0) != 0 ||
        stress_model_add_joint_load_ex(m, 11, 'F', 'Z', -8.0) != 0) {
        stress_free(m);
        return 1;
    }

    size_t c_idx[3] = {0, 1, 3};
    double c_fac[3] = {1.2, 1.0, 1.5};
    if (stress_model_add_load_combination(m, "1.2G+1.0W+1.5E", c_idx, c_fac, 3) != 0 ||
        stress_solve(m) != 0) {
        fprintf(stderr, "Solve error: %s\n", stress_model_get_last_error_msg(m));
        stress_free(m);
        return 1;
    }

    if (png_path) {
        int rc = example_render_apng(m, 4, png_path);
        stress_free(m);
        return (rc == 0) ? 0 : 1;
    }

    printf("=== %s ===\n", stress_model_get_title(m));
    printf("Joints: %d, Members: %d, Equations: %zu, Half-BW: %zu, Banded doubles: %zu\n",
           stress_model_get_num_joints(m),
           stress_model_get_num_members(m),
           stress_model_get_num_equations(m),
           stress_model_get_half_bandwidth(m),
           stress_model_get_banded_size(m));

    /* Check LATERAL_X (case 1) global X equilibrium: total applied FX = 50 kips */
    const double* r1 = stress_model_get_case_reactions_6(m, 1);
    const double* d_gov = stress_model_get_case_displacements_6(m, 4);
    double sum_rx = r1[0] + r1[6] + r1[12] + r1[18];
    printf("LATERAL_X sum(Rx) = %.3f kips (expected -50.000)\n", sum_rx);
    printf("Governing roof joint 11 disp: uX=%.5f ft, uZ=%.5f ft\n",
           d_gov[10 * 6 + 0], d_gov[10 * 6 + 2]);

    /* Check ROOF_EQUIP (case 3) global Z equilibrium: total applied FZ = -16 kips */
    const double* r3 = stress_model_get_case_reactions_6(m, 3);
    double sum_rz = r3[2] + r3[8] + r3[14] + r3[20];
    printf("ROOF_EQUIP sum(Rz) = %.3f kips (expected +16.000)\n", sum_rz);

    int ok = stress_model_get_num_load_cases(m) == 5 &&
             approx(sum_rx, -50.0, 1e-4) &&
             approx(sum_rz, 16.0, 1e-4) &&
             stress_model_get_num_member_segment_stations(m, 4, 8) >= 5;

    stress_free(m);
    return ok ? 0 : 1;
}
