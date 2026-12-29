/*
 * Example 14: 3D Deformed Geometry, 2D Plotting Projections & Axis Scaling
 *
 * Demonstrates:
 *  - Automatic displacement magnification via stress_model_auto_disp_scale()
 *  - Computing deformed 3D coordinates via stress_model_compute_deformed_coords()
 *  - Projecting joints onto OBLIQUE_3D, XY, XZ, and YZ views via stress_model_project_joints()
 *  - Computing member label placement and nice plot axis bounds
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
    if (example_parse_png_arg(argc, argv, "example14.png", &png_path) < 0) return 1;

    StressModel* m = stress_create();
    if (!m) return 1;

    if (stress_model_set_title(m, "Example 14: 3D Plotting Projections & Axis Scale") != 0 ||
        stress_model_set_type(m, "SPACE FRAME") != 0 ||
        stress_model_set_E(m, 2.0e7) != 0 ||
        stress_model_set_G(m, 8.0e6) != 0) {
        stress_free(m);
        return 1;
    }

    if (stress_model_add_joint_3d(m, 1, 0.0, 0.0, 0.0, 1, NULL) != 0 ||
        stress_model_add_joint_3d(m, 2, 0.0, 4.0, 0.0, 0, NULL) != 0 ||
        stress_model_add_joint_3d(m, 3, 6.0, 4.0, 3.0, 0, NULL) != 0 ||
        stress_model_add_member_3d(m, 1, 1, 2, 0.1, 0.0, 0.0, 1e-3, 1e-3, 1e-3, 0.0) != 0 ||
        stress_model_add_member_3d(m, 2, 2, 3, 0.1, 0.0, 0.0, 1e-3, 1e-3, 1e-3, 0.0) != 0 ||
        stress_model_add_joint_load_ex(m, 3, 'F', 'Y', -10.0) != 0 ||
        stress_solve(m) != 0) {
        stress_free(m);
        return 1;
    }

    if (png_path) {
        int rc = example_render_apng(m, 0, png_path);
        stress_free(m);
        return (rc == 0) ? 0 : 1;
    }

    double scale = stress_model_auto_disp_scale(m, 0, 0.10);
    double def_xyz[9] = {0};
    double uv_undef[6] = {0};
    double uv_def[6] = {0};
    if (stress_model_compute_deformed_coords(m, 0, scale, def_xyz) != 0 ||
        stress_model_project_joints(m, 0, 0.0, STRESS_VIEW_OBLIQUE_3D, uv_undef) != 0 ||
        stress_model_project_joints(m, 0, scale, STRESS_VIEW_OBLIQUE_3D, uv_def) != 0) {
        stress_free(m);
        return 1;
    }

    StressMemberLabelPlacement lbl;
    if (stress_compute_member_label(uv_undef[2], uv_undef[3], uv_undef[4], uv_undef[5], &lbl) != 0) {
        stress_free(m);
        return 1;
    }

    double vmin = uv_def[0], vmax = uv_def[0];
    for (int i = 0; i < 3; i++) {
        if (uv_def[i * 2] < vmin) vmin = uv_def[i * 2];
        if (uv_def[i * 2] > vmax) vmax = uv_def[i * 2];
    }
    StressAxisScale ax;
    if (stress_nice_axis_scale(vmin, vmax, 5, &ax) != 0) {
        stress_free(m);
        return 1;
    }

    printf("=== %s ===\n", stress_model_get_title(m));
    printf("Auto displacement scale (10%% diag): %.2f\n", scale);
    printf("Joint 3 deformed XYZ: (%.4f, %.4f, %.4f)\n", def_xyz[6], def_xyz[7], def_xyz[8]);
    printf("Joint 3 oblique 2D:   undef=(%.3f, %.3f) -> def=(%.3f, %.3f)\n",
           uv_undef[4], uv_undef[5], uv_def[4], uv_def[5]);
    printf("Member 2 label:       mid=(%.3f, %.3f), angle=%.2f deg\n",
           lbl.mid_u, lbl.mid_v, lbl.angle_deg);
    printf("Nice U-axis scale:    [%.2f, %.2f], step=%.2f (%d ticks)\n",
           ax.axis_min, ax.axis_max, ax.step, ax.num_ticks);

    double check_u = 0.0, check_v = 0.0;
    int ok = stress_project_point(STRESS_VIEW_OBLIQUE_3D, 6.0, 4.0, 3.0, &check_u, &check_v) == 0 &&
             approx(uv_undef[4], check_u, 1e-12) &&
             approx(uv_undef[5], check_v, 1e-12) &&
             ax.axis_min <= vmin && ax.axis_max >= vmax;

    stress_free(m);
    return ok ? 0 : 1;
}
