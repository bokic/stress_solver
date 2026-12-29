/*
 * Example 13: Intermediate Member Forces (SEGMENTS) & Shear/Moment Diagrams
 *
 * Demonstrates:
 *  - Configuring default segment count with stress_model_set_segments()
 *  - Inspecting precomputed segment forces via stress_model_get_member_segment_forces()
 *  - Automatic capture of load discontinuities (off-center point load at x = 3.7)
 *  - On-demand higher-resolution evaluation via stress_model_eval_member_segments()
 */

#include "stress.h"
#include "example_viz.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

static int approx(double a, double b, double tol) {
    return fabs(a - b) <= tol;
}

int main(int argc, char** argv) {
    const char* png_path = NULL;
    if (example_parse_png_arg(argc, argv, "example13.png", &png_path) < 0) return 1;

    StressModel* m = stress_create();
    if (!m) return 1;

    if (stress_model_set_title(m, "Example 13: Intermediate Member Segment Forces") != 0 ||
        stress_model_set_type(m, "PLANE FRAME") != 0 ||
        stress_model_set_plane(m, "XY") != 0 ||
        stress_model_set_units(m, STRESS_LEN_FEET, STRESS_FORCE_KIPS, STRESS_ANGLE_DEGREES) != 0 ||
        stress_model_set_E(m, 4176000.0) != 0 ||
        stress_model_set_G(m, 1670400.0) != 0 ||
        stress_model_set_segments(m, 4) != 0) {
        stress_free(m);
        return 1;
    }

    if (stress_model_add_joint(m, 1, 0.0, 0.0, 1, "MZ") != 0 ||
        stress_model_add_joint(m, 2, 10.0, 0.0, 1, "FX MZ") != 0 ||
        stress_model_add_member_3d(m, 1, 1, 2, 0.2, 0.0, 0.0, 0.0, 0.0, 0.005, 0.0) != 0) {
        stress_free(m);
        return 1;
    }

    double uvals[4] = {-12.0, 0.0, 0.0, 0.0};
    double cvals[4] = {-20.0, 3.7, 0.0, 0.0};
    if (stress_model_add_member_load(m, 1, 'Y', 'U', uvals) != 0 ||
        stress_model_add_member_load(m, 1, 'Y', 'C', cvals) != 0 ||
        stress_solve(m) != 0) {
        stress_free(m);
        return 1;
    }

    if (png_path) {
        int rc = example_render_apng(m, 0, png_path);
        stress_free(m);
        return (rc == 0) ? 0 : 1;
    }

    size_t n_pre = stress_model_get_num_member_segment_stations(m, 0, 0);
    const StressSegmentForce* st = stress_model_get_member_segment_forces(m, 0, 0);
    if (!st || n_pre == 0) {
        stress_free(m);
        return 1;
    }

    printf("=== %s ===\n", stress_model_get_title(m));
    printf("Precomputed stations (SEGMENTS=4 + discontinuity at x=3.7): %zu\n", n_pre);
    printf("%-8s %10s %12s\n", "x (ft)", "Fy (kips)", "Mz (kip-ft)");
    int found_37 = 0;
    for (size_t i = 0; i < n_pre; i++) {
        printf("%8.3f %10.3f %12.3f\n",
               st[i].x,
               stress_snap_zero(st[i].forces[1], 3),
               stress_snap_zero(st[i].forces[5], 3));
        if (approx(st[i].x, 3.7, 1e-6)) found_37 = 1;
    }

    /* On-demand 10-segment evaluation */
    size_t needed = stress_model_eval_member_segments(m, 0, 0, 10, NULL, 0);
    StressSegmentForce* fine = malloc(needed * sizeof(StressSegmentForce));
    if (!fine) {
        stress_free(m);
        return 1;
    }
    size_t got = stress_model_eval_member_segments(m, 0, 0, 10, fine, needed);
    printf("On-demand SEGMENTS=10 evaluated %zu stations (peak Mz at x=%.2f: %.2f kip-ft)\n",
           got, fine[got / 2].x, fine[got / 2].forces[5]);

    /* Verify Mz(3.7) = (60*3.7 - 6*3.7^2) + (12.6*3.7) = 186.48 kip-ft */
    double expected_m37 = (60.0 * 3.7 - 6.0 * 3.7 * 3.7) + 12.6 * 3.7;
    int ok = found_37 && n_pre == 6 && got == 12 &&
             approx(st[2].forces[5], expected_m37, 1e-6);

    free(fine);
    stress_free(m);
    return ok ? 0 : 1;
}
