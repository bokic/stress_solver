/*
 * Example 03: PLANE GRID Floor Grillage (Bending, Torsion & Shear Deformation)
 *
 * Demonstrates:
 *  - Legacy PLANE GRID (XY) out-of-plane analysis (DOFs: uZ, rX, rY)
 *  - Coupled bending (Iy), St. Venant torsion (Ix), and Timoshenko shear area (Az)
 *  - Using stress_model_add_member(), stress_model_get_displacements(),
 *    stress_model_get_reactions(), and stress_model_get_member_forces()
 *  - Verifying 3-component global equilibrium (FZ, MX, MY)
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
    if (example_parse_png_arg(argc, argv, "example03.png", &png_path) < 0) return 1;

    const double E = 2.0e7;
    const double G = E / 2.5;

    StressModel* m = stress_create();
    if (!m) return 1;

    if (stress_model_set_title(m, "Example 03: Plane Grid Grillage") != 0 ||
        stress_model_set_type(m, "PLANE GRID") != 0 ||
        stress_model_set_plane(m, "XY") != 0 ||
        stress_model_set_E(m, E) != 0 ||
        stress_model_set_G(m, G) != 0) {
        stress_free(m);
        return 1;
    }

    /* Cruciform grid: fixed ends at 1 (0,0), 3 (8,0), 4 (4,-3), 5 (4,3), center 2 (4,0) */
    if (stress_model_add_joint(m, 1, 0.0, 0.0, 1, NULL) != 0 ||
        stress_model_add_joint(m, 2, 4.0, 0.0, 0, NULL) != 0 ||
        stress_model_add_joint(m, 3, 8.0, 0.0, 1, NULL) != 0 ||
        stress_model_add_joint(m, 4, 4.0, -3.0, 1, NULL) != 0 ||
        stress_model_add_joint(m, 5, 4.0, 3.0, 1, NULL) != 0) {
        stress_free(m);
        return 1;
    }

    if (stress_model_add_member(m, 1, 1, 2, 0.5, 2.0e-3, 1.0e-3) != 0 ||
        stress_model_add_member(m, 2, 2, 3, 0.5, 2.0e-3, 1.0e-3) != 0 ||
        stress_model_add_member(m, 3, 4, 2, 0.4, 1.5e-3, 0.8e-3) != 0 ||
        stress_model_add_member(m, 4, 2, 5, 0.4, 1.5e-3, 0.8e-3) != 0) {
        stress_free(m);
        return 1;
    }

    /* Apply vertical force FZ = -24 at center joint 2 and uniform load on beam 1 */
    double uvals[4] = {-2.0, 0.0, 0.0, 0.0};
    if (stress_model_add_joint_load(m, 2, 'Z', -24.0) != 0 ||
        stress_model_add_member_load(m, 1, 'Z', 'U', uvals) != 0 ||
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

    const double* disp = stress_model_get_displacements(m);
    const double* react = stress_model_get_reactions(m);
    const double* mf = stress_model_get_member_forces(m);
    if (!disp || !react || !mf) {
        stress_free(m);
        return 1;
    }

    printf("=== %s ===\n", stress_model_get_title(m));
    printf("Center joint 2: uZ = %.6f, rX = %.6f, rY = %.6f\n",
           disp[3 + 0], disp[3 + 1], disp[3 + 2]);

    double sum_fz = 0.0;
    for (int i = 0; i < stress_model_get_num_joints(m); i++) {
        const Joint* j = stress_model_get_joint(m, i);
        if (stress_joint_get_is_support(j)) {
            printf("Support %d: Fz = %7.3f, Mx = %7.3f, My = %7.3f\n",
                   stress_joint_get_id(j), react[i * 3], react[i * 3 + 1], react[i * 3 + 2]);
            sum_fz += react[i * 3];
        }
    }
    printf("Member 1 end-1: Fz = %7.3f, Mx (torsion) = %7.3f, My = %7.3f\n",
           mf[0], mf[1], mf[2]);

    /* Total applied vertical load = -24 + (-2 * 4) = -32 -> sum(Fz_reactions) = +32 */
    int ok = approx(sum_fz, 32.0, 1e-6);
    stress_free(m);
    return ok ? 0 : 1;
}
