/*
 * Example 04: Alternate 2D Coordinate Planes (XZ and YZ)
 *
 * Demonstrates:
 *  - Solving PLANE FRAME and PLANE GRID in XZ and YZ planes using stress_model_set_plane()
 *  - How 2D coordinates (x, y) map onto (X, Z) in XZ and (Y, Z) in YZ
 *  - Verifying identical cantilever tip deflections across XY, XZ, and YZ
 */

#include "stress.h"
#include "example_viz.h"
#include <math.h>
#include <stdio.h>

static int approx(double a, double b, double tol) {
    return fabs(a - b) <= tol;
}

static int solve_cantilever_in_plane(const char* type, const char* plane,
                                     double x2, double y2, double z2,
                                     char load_axis, int disp_dof,
                                     double* out_tip_disp, double* out_react) {
    StressModel* m = stress_create();
    if (!m) return -1;

    if (stress_model_set_type(m, type) != 0 ||
        stress_model_set_plane(m, plane) != 0 ||
        stress_model_set_E(m, 2.0e7) != 0 ||
        stress_model_set_G(m, 8.0e6) != 0 ||
        stress_model_add_joint_3d(m, 1, 0.0, 0.0, 0.0, 1, NULL) != 0 ||
        stress_model_add_joint_3d(m, 2, x2, y2, z2, 0, NULL) != 0 ||
        stress_model_add_member_3d(m, 1, 1, 2, 0.1, 0.0, 0.0,
                                   1.0e-3, 1.0e-3, 1.0e-3, 0.0) != 0 ||
        stress_model_add_joint_load_ex(m, 2, 'F', load_axis, -10.0) != 0 ||
        stress_solve(m) != 0) {
        stress_free(m);
        return -1;
    }

    const double* d6 = stress_model_get_displacements_6(m);
    const double* r6 = stress_model_get_reactions_6(m);
    *out_tip_disp = d6[6 + disp_dof];
    *out_react = r6[disp_dof];
    stress_free(m);
    return 0;
}

int main(int argc, char** argv) {
    const char* png_path = NULL;
    if (example_parse_png_arg(argc, argv, "example04.png", &png_path) < 0) return 1;

    if (png_path) {
        StressModel* m = stress_create();
        if (!m) return 1;
        if (stress_model_set_title(m, "Example 04: Plane Frame in XZ Plane") != 0 ||
            stress_model_set_type(m, "PLANE FRAME") != 0 ||
            stress_model_set_plane(m, "XZ") != 0 ||
            stress_model_set_E(m, 2.0e7) != 0 ||
            stress_model_set_G(m, 8.0e6) != 0 ||
            stress_model_add_joint_3d(m, 1, 0.0, 0.0, 0.0, 1, NULL) != 0 ||
            stress_model_add_joint_3d(m, 2, 0.0, 0.0, 3.0, 0, NULL) != 0 ||
            stress_model_add_joint_3d(m, 3, 4.0, 0.0, 3.0, 0, NULL) != 0 ||
            stress_model_add_member_3d(m, 1, 1, 2, 0.1, 0.0, 0.0,
                                       1.0e-3, 1.0e-3, 1.0e-3, 0.0) != 0 ||
            stress_model_add_member_3d(m, 2, 2, 3, 0.1, 0.0, 0.0,
                                       1.0e-3, 1.0e-3, 1.0e-3, 0.0) != 0 ||
            stress_model_add_joint_load_ex(m, 3, 'F', 'Z', -10.0) != 0 ||
            stress_solve(m) != 0) {
            stress_free(m);
            return 1;
        }
        int rc = example_render_apng(m, 0, png_path);
        stress_free(m);
        return (rc == 0) ? 0 : 1;
    }

    double expected = -10.0 * 64.0 / (3.0 * 2.0e7 * 1.0e-3);
    double d_f_xz = 0, r_f_xz = 0, d_f_yz = 0, r_f_yz = 0;
    double d_g_xz = 0, r_g_xz = 0, d_g_yz = 0, r_g_yz = 0;

    if (solve_cantilever_in_plane("PLANE FRAME", "XZ", 4.0, 0.0, 0.0, 'Z', 2, &d_f_xz, &r_f_xz) != 0 ||
        solve_cantilever_in_plane("PLANE FRAME", "YZ", 0.0, 4.0, 0.0, 'Z', 2, &d_f_yz, &r_f_yz) != 0 ||
        solve_cantilever_in_plane("PLANE GRID", "XZ", 4.0, 0.0, 0.0, 'Y', 1, &d_g_xz, &r_g_xz) != 0 ||
        solve_cantilever_in_plane("PLANE GRID", "YZ", 0.0, 4.0, 0.0, 'X', 0, &d_g_yz, &r_g_yz) != 0) {
        return 1;
    }

    printf("=== Example 04: Alternate 2D Coordinate Planes ===\n");
    printf("PLANE FRAME XZ (uZ): disp = %.6f, Rz = %.3f\n", d_f_xz, r_f_xz);
    printf("PLANE FRAME YZ (uZ): disp = %.6f, Rz = %.3f\n", d_f_yz, r_f_yz);
    printf("PLANE GRID  XZ (uY): disp = %.6f, Ry = %.3f\n", d_g_xz, r_g_xz);
    printf("PLANE GRID  YZ (uX): disp = %.6f, Rx = %.3f\n", d_g_yz, r_g_yz);

    int ok = approx(d_f_xz, expected, 1e-9) && approx(r_f_xz, 10.0, 1e-6) &&
             approx(d_f_yz, expected, 1e-9) && approx(r_f_yz, 10.0, 1e-6) &&
             approx(d_g_xz, expected, 1e-9) && approx(r_g_xz, 10.0, 1e-6) &&
             approx(d_g_yz, expected, 1e-9) && approx(r_g_yz, 10.0, 1e-6);
    return ok ? 0 : 1;
}
