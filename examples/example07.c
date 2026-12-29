/*
 * Example 07: Dimensional Unit Conversions & Mixed Input/Output Units
 *
 * Demonstrates:
 *  - Standalone unit conversion via stress_convert_value()
 *  - Setting initial model units with stress_model_set_units()
 *  - Switching input units mid-construction with stress_model_set_input_units()
 *  - Switching output units with stress_model_set_output_units() and verifying
 *    physical parity across INCHES/KIPS, FEET/KIPS, and INCHES/LBS.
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
    if (example_parse_png_arg(argc, argv, "example07.png", &png_path) < 0) return 1;

    double ft_to_m = stress_convert_value(
        10.0, 1, 0, STRESS_DIM_L_OVER_F,
        STRESS_LEN_FEET, STRESS_FORCE_KIPS, STRESS_ANGLE_DEGREES,
        STRESS_LEN_METERS, STRESS_FORCE_KIPS, STRESS_ANGLE_DEGREES);
    double grad_to_deg = stress_convert_value(
        100.0, 0, 0, STRESS_DIM_ANGLE,
        STRESS_LEN_INCHES, STRESS_FORCE_KIPS, STRESS_ANGLE_GRADS,
        STRESS_LEN_INCHES, STRESS_FORCE_KIPS, STRESS_ANGLE_DEGREES);

    if (!png_path) {
        printf("=== Example 07: Dimensional Unit Conversions ===\n");
        printf("10.0 ft = %.4f m, 100.0 grads = %.1f deg\n", ft_to_m, grad_to_deg);
    }

    StressModel* m = stress_create();
    if (!m) return 1;

    /* 1. Enter geometry in FEET */
    if (stress_model_set_title(m, "Example 07: Dimensional Unit Conversions") != 0 ||
        stress_model_set_type(m, "PLANE FRAME") != 0 ||
        stress_model_set_plane(m, "XY") != 0 ||
        stress_model_set_units(m, STRESS_LEN_FEET, STRESS_FORCE_KIPS, STRESS_ANGLE_DEGREES) != 0 ||
        stress_model_add_joint(m, 1, 0.0, 0.0, 1, NULL) != 0 ||
        stress_model_add_joint(m, 2, 10.0, 0.0, 0, NULL) != 0) {
        stress_free(m);
        return 1;
    }

    /* 2. Switch input units to INCHES / KIPS for steel E, G, and section properties */
    if (stress_model_set_input_units(m, STRESS_LEN_INCHES, STRESS_FORCE_KIPS, STRESS_ANGLE_DEGREES) != 0 ||
        stress_model_set_E(m, 29000.0) != 0 ||
        stress_model_set_G(m, 11200.0) != 0 ||
        stress_model_add_member_3d(m, 1, 1, 2, 20.0, 0.0, 0.0, 0.0, 0.0, 1000.0, 0.0) != 0) {
        stress_free(m);
        return 1;
    }

    /* 3. Apply load in KIPS and request output in INCHES / LBS */
    if (stress_model_add_joint_load_ex(m, 2, 'F', 'Y', -10.0) != 0 ||
        stress_model_set_output_units(m, STRESS_LEN_INCHES, STRESS_FORCE_LBS, STRESS_ANGLE_DEGREES) != 0 ||
        stress_solve(m) != 0) {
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
    double expected_v_in = -10.0 * pow(120.0, 3) / (3.0 * 29000.0 * 1000.0);

    printf("Cantilever tip uY = %.6f in (expected %.6f in)\n", d6[6 + 1], expected_v_in);
    printf("Support reaction Fy = %.1f lbs, Mz = %.1f lb-in\n", r6[1], r6[5]);

    int ok = approx(ft_to_m, 3.048, 1e-12) &&
             approx(grad_to_deg, 90.0, 1e-12) &&
             approx(d6[6 + 1], expected_v_in, 1e-9) &&
             approx(r6[1], 10000.0, 1e-6) &&
             approx(r6[5], 1200000.0, 1e-3);

    stress_free(m);
    return ok ? 0 : 1;
}
