/*
 * Example 09: Member End Releases, Symmetry Mirroring & Elastic Support Springs
 *
 * Demonstrates:
 *  - Mirroring joints across a symmetry plane with stress_model_mirror_joint()
 *  - Introducing an internal hinge via stress_model_set_member_releases() ("MZ")
 *  - Modeling elastic foundation stiffness with stress_model_set_joint_springs()
 *  - Verifying zero moment at the internal hinge and spring reaction F = k * u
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
    if (example_parse_png_arg(argc, argv, "example09.png", &png_path) < 0) return 1;

    StressModel* m = stress_create();
    if (!m) return 1;

    if (stress_model_set_title(m, "Example 09: Three-Hinged Frame + Elastic Springs") != 0 ||
        stress_model_set_type(m, "PLANE FRAME") != 0 ||
        stress_model_set_plane(m, "XY") != 0 ||
        stress_model_set_E(m, 2.0e7) != 0 ||
        stress_model_set_G(m, 8.0e6) != 0) {
        stress_free(m);
        return 1;
    }

    /* Left half: base 1 (0,0) pinned, eaves 2 (0,4), crown 3 (3,4); mirror across X = 3.0 */
    if (stress_model_add_joint(m, 1, 0.0, 0.0, 1, "MZ") != 0 ||
        stress_model_add_joint(m, 2, 0.0, 4.0, 0, NULL) != 0 ||
        stress_model_add_joint(m, 3, 3.0, 4.0, 0, NULL) != 0 ||
        stress_model_mirror_joint(m, 4, 2, 'X', 3.0) != 0 ||
        stress_model_mirror_joint(m, 5, 1, 'X', 3.0) != 0) {
        stress_free(m);
        return 1;
    }

    /* Elastic horizontal & vertical springs at right base (joint index 4, ID 5) */
    double base_springs[6] = {5.0e4, 1.0e5, 0.0, 0.0, 0.0, 0.0};
    if (stress_model_set_joint_springs(m, 4, base_springs) != 0) {
        stress_free(m);
        return 1;
    }

    if (stress_model_add_member_3d(m, 1, 1, 2, 0.1, 0.0, 0.0, 0.0, 0.0, 1.0e-3, 0.0) != 0 ||
        stress_model_add_member_3d(m, 2, 2, 3, 0.1, 0.0, 0.0, 0.0, 0.0, 1.0e-3, 0.0) != 0 ||
        stress_model_add_member_3d(m, 3, 3, 4, 0.1, 0.0, 0.0, 0.0, 0.0, 1.0e-3, 0.0) != 0 ||
        stress_model_add_member_3d(m, 4, 4, 5, 0.1, 0.0, 0.0, 0.0, 0.0, 1.0e-3, 0.0) != 0) {
        stress_free(m);
        return 1;
    }

    /* Crown hinge at end of member 2 (index 1) */
    if (stress_model_set_member_releases(m, 1, NULL, "MZ") != 0 ||
        stress_model_add_joint_load_ex(m, 3, 'F', 'Y', -20.0) != 0 ||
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
    const double* mf12 = stress_model_get_member_forces_12(m);

    double crown_mz = mf12[1 * 12 + 11];
    double r1x = r6[0], r1y = r6[1];
    double r5x = r6[4 * 6 + 0], r5y = r6[4 * 6 + 1];

    printf("=== %s ===\n", stress_model_get_title(m));
    printf("Crown Mz = %.6f (hinge)\n", stress_snap_zero(crown_mz, 6));
    printf("Base 1 reactions: Rx = %7.3f, Ry = %7.3f\n", r1x, r1y);
    printf("Base 5 reactions: Rx = %7.3f, Ry = %7.3f\n", r5x, r5y);

    int ok = approx(crown_mz, 0.0, 1e-8) &&
             approx(r1x + r5x, 0.0, 1e-5) &&
             approx(r1y + r5y, 20.0, 1e-5) &&
             approx(r5x, -base_springs[0] * d6[4 * 6 + 0], 1e-5);

    stress_free(m);
    return ok ? 0 : 1;
}
