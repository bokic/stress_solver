/*
 * Example 12: Multiple Load Cases, Combinations & Governing Design Envelope
 *
 * Demonstrates:
 *  - Creating primary load cases (DEAD, LIVE, WIND) via stress_model_add_load_case()
 *  - Defining factored combinations via stress_model_add_load_combination()
 *  - Inspecting combination definitions and verifying linear superposition
 *  - Computing governing min/max member force envelopes across all combinations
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
    if (example_parse_png_arg(argc, argv, "example12.png", &png_path) < 0) return 1;

    StressModel* m = stress_create();
    if (!m) return 1;

    if (stress_model_set_title(m, "Example 12: Load Combinations & Design Envelope") != 0 ||
        stress_model_set_type(m, "PLANE FRAME") != 0 ||
        stress_model_set_plane(m, "XY") != 0 ||
        stress_model_set_E(m, 29000.0) != 0 ||
        stress_model_set_G(m, 11200.0) != 0) {
        stress_free(m);
        return 1;
    }

    /* Portal frame: 15 ft tall, 20 ft wide (in inches: 180, 240) */
    if (stress_model_add_joint(m, 1, 0.0, 0.0, 1, NULL) != 0 ||
        stress_model_add_joint(m, 2, 0.0, 180.0, 0, NULL) != 0 ||
        stress_model_add_joint(m, 3, 240.0, 180.0, 0, NULL) != 0 ||
        stress_model_add_joint(m, 4, 240.0, 0.0, 1, NULL) != 0) {
        stress_free(m);
        return 1;
    }

    for (int id = 1; id <= 3; id++) {
        if (stress_model_add_member(m, id, id, id + 1, 0.0, 0.0, 0.0) != 0 ||
            stress_model_set_member_section_aisc(m, id - 1, "W14X90", 0, 0, 0, 0) != 0) {
            stress_free(m);
            return 1;
        }
    }

    /* Case 0: DEAD */
    double dead_u[4] = {-0.15, 0.0, 0.0, 0.0};
    if (stress_model_set_load_case_title(m, 0, "DEAD") != 0 ||
        stress_model_add_member_load(m, 2, 'Y', 'U', dead_u) != 0) {
        stress_free(m);
        return 1;
    }

    /* Case 1: LIVE */
    double live_u[4] = {-0.25, 0.0, 0.0, 0.0};
    if (stress_model_add_load_case(m, "LIVE") != 0 ||
        stress_model_add_member_load(m, 2, 'Y', 'U', live_u) != 0) {
        stress_free(m);
        return 1;
    }

    /* Case 2: WIND */
    if (stress_model_add_load_case(m, "WIND") != 0 ||
        stress_model_add_joint_load_ex(m, 2, 'F', 'X', 18.0) != 0) {
        stress_free(m);
        return 1;
    }

    /* LRFD Combinations */
    size_t idx_dl[2] = {0, 1};
    double fac_dl[2] = {1.2, 1.6};
    size_t idx_dlw[3] = {0, 1, 2};
    double fac_dlw[3] = {1.2, 1.0, 1.0};
    size_t idx_dw[2] = {0, 2};
    double fac_dw[2] = {0.9, -1.0};

    if (stress_model_add_load_combination(m, "1.2D+1.6L", idx_dl, fac_dl, 2) != 0 ||
        stress_model_add_load_combination(m, "1.2D+1.0L+1.0W", idx_dlw, fac_dlw, 3) != 0 ||
        stress_model_add_load_combination(m, "0.9D-1.0W", idx_dw, fac_dw, 2) != 0 ||
        stress_solve(m) != 0) {
        stress_free(m);
        return 1;
    }

    if (png_path) {
        int rc = example_render_apng(m, 4, png_path);
        stress_free(m);
        return (rc == 0) ? 0 : 1;
    }

    printf("=== %s ===\n", stress_model_get_title(m));
    double max_abs_m = 0.0;
    const char* gov_title = "";

    size_t n_cases = stress_model_get_num_load_cases(m);
    for (size_t c = 0; c < n_cases; c++) {
        const double* mf = stress_model_get_case_member_forces_12(m, c);
        const char* title = stress_model_get_load_case_title(m, c);
        double m_col1 = fabs(mf[5]);
        if (stress_model_is_load_case_combination(m, c) && m_col1 > max_abs_m) {
            max_abs_m = m_col1;
            gov_title = title;
        }
        printf("Case %zu (%-14s, %s): Col1 Base Mz = %9.2f kip-in\n",
               c, title,
               stress_model_is_load_case_combination(m, c) ? "COMB" : "PRIM",
               mf[5]);
    }
    printf("Governing combination for Col1 base moment: %s (%.2f kip-in)\n",
           gov_title, max_abs_m);

    /* Verify exact superposition on combination 3 (1.2D + 1.6L) */
    const double* mf0 = stress_model_get_case_member_forces_12(m, 0);
    const double* mf1 = stress_model_get_case_member_forces_12(m, 1);
    const double* mf3 = stress_model_get_case_member_forces_12(m, 3);
    int ok = approx(mf3[5], 1.2 * mf0[5] + 1.6 * mf1[5], 1e-6);

    stress_free(m);
    return ok ? 0 : 1;
}
