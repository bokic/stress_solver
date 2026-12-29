/*
 * Example 08: Parametric & AISC Steel Sections with Cover Plates
 *
 * Demonstrates:
 *  - Standalone calculators: stress_section_girder(), stress_section_channel(),
 *    stress_section_angle(), and stress_section_aisc()
 *  - Assigning parametric/AISC sections to members with stress_model_set_member_section_*()
 *  - Inspecting stored section metadata (kind, name, dimensions)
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
    if (example_parse_png_arg(argc, argv, "example08.png", &png_path) < 0) return 1;

    StressSectionProps gp, cp, ap, wp;
    if (stress_section_girder(10.0, 1.0, 20.0, 0.5, 10.0, 1.0, &gp) != 0 ||
        stress_section_channel(3.0, 0.5, 11.0, 0.5, 3.0, 0.5, &cp) != 0 ||
        stress_section_angle(6.0, 4.0, 0.5, &ap) != 0 ||
        stress_section_aisc("W14X90", 12.0, 1.0, 12.0, 1.0, STRESS_LEN_INCHES, &wp) != 0) {
        return 1;
    }

    if (!png_path) {
        printf("=== Example 08: Parametric & AISC Steel Sections ===\n");
        printf("Girder 10x1 / 20x0.5 / 10x1: Ax = %6.2f in^2, Iz = %8.2f in^4\n", gp.ax, gp.iz);
        printf("Channel 3x0.5 / 11x0.5:      Ax = %6.2f in^2, Iz = %8.2f in^4\n", cp.ax, cp.iz);
        printf("Angle L6x4x1/2:              Ax = %6.2f in^2, Iz = %8.2f in^4\n", ap.ax, ap.iz);
        printf("AISC W14X90 + 12x1 plates:   Ax = %6.2f in^2, Iz = %8.2f in^4\n", wp.ax, wp.iz);
    }

    StressModel* m = stress_create();
    if (!m) return 1;

    if (stress_model_set_title(m, "Example 08: Parametric & AISC Steel Sections") != 0 ||
        stress_model_set_type(m, "PLANE FRAME") != 0 ||
        stress_model_set_plane(m, "XY") != 0 ||
        stress_model_set_units(m, STRESS_LEN_INCHES, STRESS_FORCE_KIPS, STRESS_ANGLE_DEGREES) != 0 ||
        stress_model_set_E(m, 29000.0) != 0 ||
        stress_model_set_G(m, 11200.0) != 0 ||
        stress_model_add_joint(m, 1, 0.0, 0.0, 1, NULL) != 0 ||
        stress_model_add_joint(m, 2, 120.0, 0.0, 0, NULL) != 0 ||
        stress_model_add_joint(m, 3, 240.0, 0.0, 0, NULL) != 0 ||
        stress_model_add_joint(m, 4, 360.0, 0.0, 1, NULL) != 0 ||
        stress_model_add_member(m, 1, 1, 2, 0.0, 0.0, 0.0) != 0 ||
        stress_model_add_member(m, 2, 2, 3, 0.0, 0.0, 0.0) != 0 ||
        stress_model_add_member(m, 3, 3, 4, 0.0, 0.0, 0.0) != 0) {
        stress_free(m);
        return 1;
    }

    if (stress_model_set_member_section_aisc(m, 0, "W14X90", 12.0, 1.0, 12.0, 1.0) != 0 ||
        stress_model_set_member_section_girder(m, 1, 10.0, 1.0, 20.0, 0.5, 10.0, 1.0) != 0 ||
        stress_model_set_member_section_channel(m, 2, 3.0, 0.5, 11.0, 0.5, 3.0, 0.5) != 0 ||
        stress_model_add_joint_load_ex(m, 2, 'F', 'Y', -15.0) != 0 ||
        stress_solve(m) != 0) {
        stress_free(m);
        return 1;
    }

    if (png_path) {
        int rc = example_render_apng(m, 0, png_path);
        stress_free(m);
        return (rc == 0) ? 0 : 1;
    }

    const Member* m0 = stress_model_get_member(m, 0);
    const Member* m1 = stress_model_get_member(m, 1);
    const double* d6 = stress_model_get_displacements_6(m);
    printf("Member 1 section: kind=%d, name=%s, uY(joint 2)=%.6f in\n",
           (int)stress_member_get_section_kind(m0),
           stress_member_get_section_name(m0),
           d6[6 + 1]);

    int ok = stress_member_get_section_kind(m0) == STRESS_SEC_AISC &&
             strcmp(stress_member_get_section_name(m0), "W14X90") == 0 &&
             stress_member_get_section_kind(m1) == STRESS_SEC_GIRDER &&
             approx(stress_member_get_ax(m0), 50.5, 1e-9) &&
             approx(stress_member_get_ax(m1), 30.0, 1e-9) &&
             d6[6 + 1] < 0.0;

    stress_free(m);
    return ok ? 0 : 1;
}
