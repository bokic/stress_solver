#if !defined(_WIN32)
#define _POSIX_C_SOURCE 200809L
#endif

#include "stress.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#if defined(_WIN32)
#include <process.h>
#define STRESS_DEV_NULL "NUL"
#else
#include <unistd.h>
#define STRESS_DEV_NULL "/dev/null"
#endif

#define CHECK(cond)                                                             \
    do {                                                                        \
        if (!(cond)) {                                                          \
            fprintf(stderr, "CHECK failed at %s:%d: %s\n", __FILE__, __LINE__,  \
                    #cond);                                                     \
            exit(1);                                                            \
        }                                                                       \
    } while (0)

static int approx(double a, double b, double tol) {
    return fabs(a - b) <= tol;
}

static void create_unique_temp_dat(char* out_path, size_t cap, const char* content) {
#if defined(_WIN32)
    static unsigned int seq = 0;
    const char* dir = getenv("TEMP");
    if (!dir || !dir[0]) dir = getenv("TMP");
    if (!dir || !dir[0]) dir = ".";
    snprintf(out_path, cap, "%s\\stress_test_%d_%u.dat", dir, _getpid(), seq++);
    FILE* f = fopen(out_path, "wb");
    CHECK(f != NULL);
    fputs(content, f);
    fclose(f);
#else
    const char* dir = getenv("TMPDIR");
    if (!dir || !dir[0]) dir = "/tmp";
    snprintf(out_path, cap, "%s/stress_test_XXXXXX", dir);
    int fd = mkstemp(out_path);
    if (fd < 0) {
        snprintf(out_path, cap, "./stress_test_XXXXXX");
        fd = mkstemp(out_path);
    }
    CHECK(fd >= 0);
    FILE* f = fdopen(fd, "w");
    CHECK(f != NULL);
    fputs(content, f);
    fclose(f);
#endif
}

static StressModel* load_from_string(const char* content) {
    StressModel* m = stress_create();
    CHECK(m != NULL);
    CHECK(stress_load_buffer(m, content, strlen(content)) == 0);
    return m;
}

static void test_cantilever_point_load(void) {
    StressModel* m = load_from_string(
        "TYPE PLANE GRID\n"
        "CONSTANTS E 2.0e7\n"
        "JOINT COOR\n"
        "1 0.0 0.0 SUPPORT\n"
        "2 4.0 0.0\n"
        "MEMB INCI\n"
        "1 1 2\n"
        "MEMBER PROPERTIES\n"
        "1 AZ 1.0 IY 1.0e-3 IX 1.0e-3\n"
        "JOINT LOADS\n"
        "2 FORCE Z -10.0\n"
        "SOLVE\n");

    CHECK(stress_solve(m) == 0);

    double E = stress_model_get_E(m);
    double G = stress_model_get_G(m);
    const double* disp = stress_model_get_displacements(m);
    const double* react = stress_model_get_reactions(m);

    // w = P*L^3 / (3*E*I) + P*L / (G*Az), theta_y = -dw/dx = +P*L^2 / (2*E*I)
    double expected_w = -10.0 * 64.0 / (3.0 * E * 1.0e-3) - 10.0 * 4.0 / (G * 1.0);
    double expected_rot_y = 10.0 * 16.0 / (2.0 * E * 1.0e-3);
    CHECK(approx(disp[3], expected_w, 1e-9));
    CHECK(approx(disp[5], expected_rot_y, 1e-9));
    // Vertical reaction at support 1 = +10.0, M-Y = -40.0
    CHECK(approx(react[0], 10.0, 1e-6));
    CHECK(approx(react[2], -40.0, 1e-6));

    // Re-solve should succeed cleanly without leaks
    CHECK(stress_solve(m) == 0);
    disp = stress_model_get_displacements(m);
    CHECK(approx(disp[3], expected_w, 1e-9));

    stress_free(m);
}

static void test_simply_supported_uniform_load(void) {
    StressModel* m = load_from_string(
        "TYPE PLANE GRID\n"
        "CONSTANTS E 1.0e7\n"
        "JOINT COOR\n"
        "1 0.0 0.0 SUPPORT\n"
        "2 3.0 0.0\n"
        "3 6.0 0.0 SUPPORT\n"
        "MEMB INCI\n"
        "1 1 2\n"
        "2 2 3\n"
        "MEMBER PROPERTIES\n"
        "1 THRU 2 AZ 1.0 IY 1.0e-3 IX 1.0e-3\n"
        "JOINT RELEASES\n"
        "1 MOMENT Y\n"
        "3 MOMENT Y\n"
        "MEMBER LOADS\n"
        "1 THRU 2 FORCE Z UNIFORM   -2.0\n"
        "SOLVE\n");

    CHECK(strcmp(stress_model_get_type(m), "PLANE GRID") == 0);
    CHECK(strcmp(stress_joint_get_releases(stress_model_get_joint(m, 0)), "MY") == 0);
    CHECK(stress_solve(m) == 0);

    const double* disp = stress_model_get_displacements(m);
    const double* react = stress_model_get_reactions(m);

    // Total load = -2.0 * 6.0 = -12.0 -> reactions at 1 and 3 are +6.0 each
    CHECK(approx(react[0], 6.0, 1e-5));
    CHECK(approx(react[6], 6.0, 1e-5));

    // Midspan deflection: 5 * w * L^4 / (384 * E * I) + w * L^2 / (8 * G * Az)
    double L = 6.0;
    double expected_mid = 5.0 * (-2.0) * pow(L, 4) / (384.0 * stress_model_get_E(m) * 1.0e-3) +
                          (-2.0) * L * L / (8.0 * stress_model_get_G(m) * 1.0);
    CHECK(approx(disp[3], expected_mid, 1e-8));

    stress_free(m);
}

static void test_getters_and_dynamic_growth(void) {
    char buf[16384];
    size_t off = 0;
    off += (size_t)snprintf(buf + off, sizeof(buf) - off,
                            "TYPE PLANE GRID\nCONSTANTS E 2.0e7 POISSON 0.25\nJOINT COOR\n");
    for (int i = 1; i <= 120; i++) {
        off += (size_t)snprintf(buf + off, sizeof(buf) - off,
                                "%d %.2f 0.0%s\n", i, (double)(i - 1), (i == 1) ? " SUPPORT" : "");
    }
    off += (size_t)snprintf(buf + off, sizeof(buf) - off, "MEMB INCI\n");
    for (int i = 1; i <= 119; i++) {
        off += (size_t)snprintf(buf + off, sizeof(buf) - off, "%d %d %d\n", i, i, i + 1);
    }
    off += (size_t)snprintf(buf + off, sizeof(buf) - off,
                            "MEMBER PROPERTIES\n1 THRU 119 AZ 1.0 IY 1.0e-3 IX 2.0e-3\n"
                            "JOINT LOADS\n120 FORCE Z -1.0\n"
                            "MEMBER LOADS\n1 FORCE Z CONCENTRATED -2.0 0.5\nSOLVE\n");
    CHECK(off < sizeof(buf));

    char path[256];
    create_unique_temp_dat(path, sizeof(path), buf);

    StressModel* m = stress_create();
    CHECK(stress_load_dat(m, path) == 0);
    remove(path);

    CHECK(stress_model_get_num_joints(m) == 120);
    CHECK(stress_model_get_max_joints(m) >= 120);
    CHECK(stress_model_get_num_members(m) == 119);
    CHECK(stress_model_get_max_members(m) >= 119);
    CHECK(stress_model_get_num_joint_loads(m) == 1);
    CHECK(stress_model_get_max_joint_loads(m) >= 1);
    CHECK(stress_model_get_num_member_loads(m) == 1);
    CHECK(stress_model_get_max_member_loads(m) >= 1);
    CHECK(approx(stress_model_get_E(m), 2.0e7, 1e-6));
    CHECK(approx(stress_model_get_G(m), 2.0e7 / 2.5, 1e-3));

    const Joint* j1 = stress_model_get_joint(m, 0);
    CHECK(stress_joint_get_id(j1) == 1);
    CHECK(approx(stress_joint_get_x(j1), 0.0, 1e-9));
    CHECK(approx(stress_joint_get_y(j1), 0.0, 1e-9));
    CHECK(stress_joint_get_is_support(j1) == 1);
    CHECK(strcmp(stress_joint_get_releases(j1), "") == 0);

    const Member* m1 = stress_model_get_member(m, 0);
    CHECK(stress_member_get_id(m1) == 1);
    CHECK(stress_member_get_j1_id(m1) == 1);
    CHECK(stress_member_get_j2_id(m1) == 2);
    CHECK(approx(stress_member_get_az(m1), 1.0, 1e-9));
    CHECK(approx(stress_member_get_iy(m1), 1.0e-3, 1e-9));
    CHECK(approx(stress_member_get_ix(m1), 2.0e-3, 1e-9));

    const JointLoad* jl = stress_model_get_joint_load(m, 0);
    CHECK(stress_joint_load_get_jid(jl) == 120);
    CHECK(stress_joint_load_get_type(jl) == 'F');
    CHECK(stress_joint_load_get_axis(jl) == 'Z');
    CHECK(approx(stress_joint_load_get_magnitude(jl), -1.0, 1e-9));

    const MemberLoad* ml = stress_model_get_member_load(m, 0);
    CHECK(stress_member_load_get_mid(ml) == 1);
    CHECK(stress_member_load_get_axis(ml) == 'Z');
    CHECK(stress_member_load_get_type(ml) == 'C');
    const double* vals = stress_member_load_get_vals(ml);
    CHECK(approx(vals[0], -2.0, 1e-9));
    CHECK(approx(vals[1], 0.5, 1e-9));

    CHECK(stress_solve(m) == 0);
    CHECK(approx(stress_model_get_reactions(m)[0], 3.0, 1e-3));
    stress_free(m);
}

static void test_error_cases(void) {
    // Singular matrix (no supports)
    StressModel* sing = load_from_string(
        "TYPE PLANE GRID\nCONSTANTS E 2.0e7\n"
        "JOINT COOR\n1 0.0 0.0\n2 1.0 0.0\n"
        "MEMB INCI\n1 1 2\n"
        "MEMBER PROPERTIES\n1 AZ 1.0 IY 1.0 IX 1.0\nSOLVE\n");
    CHECK(stress_solve(sing) == -1);
    stress_free(sing);

    // Zero-length member
    StressModel* zl = load_from_string(
        "TYPE PLANE GRID\nCONSTANTS E 2.0e7\n"
        "JOINT COOR\n1 0.0 0.0 SUPPORT\n2 0.0 0.0\n"
        "MEMB INCI\n1 1 2\n"
        "MEMBER PROPERTIES\n1 AZ 1.0 IY 1.0 IX 1.0\nSOLVE\n");
    CHECK(stress_solve(zl) == -1);
    stress_free(zl);

    // Missing joint ID
    StressModel* mj = load_from_string(
        "TYPE PLANE GRID\nCONSTANTS E 2.0e7\n"
        "JOINT COOR\n1 0.0 0.0 SUPPORT\n"
        "MEMB INCI\n1 1 99\n"
        "MEMBER PROPERTIES\n1 AZ 1.0 IY 1.0 IX 1.0\nSOLVE\n");
    CHECK(stress_solve(mj) == -1);
    stress_free(mj);

    // Invalid plane-grid joint load combinations (FORCE X/Y, MOMENT Z)
    const char* bad_jloads[] = {
        "2 FORCE X 10.0\n",
        "2 FORCE Y 10.0\n",
        "2 MOMENT Z 10.0\n"
    };
    for (size_t i = 0; i < sizeof(bad_jloads) / sizeof(bad_jloads[0]); i++) {
        char buf[256];
        snprintf(buf, sizeof(buf),
                 "TYPE PLANE GRID\nCONSTANTS E 2.0e7\n"
                 "JOINT COOR\n1 0.0 0.0 SUPPORT\n2 4.0 0.0\n"
                 "MEMB INCI\n1 1 2\n"
                 "MEMBER PROPERTIES\n1 AZ 1.0 IY 1.0e-3 IX 1.0e-3\n"
                 "JOINT LOADS\n%sSOLVE\n",
                 bad_jloads[i]);
        StressModel* bj = load_from_string(buf);
        CHECK(stress_solve(bj) == -1);
        stress_free(bj);
    }

    // Invalid axis in mutator
    StressModel* inv_ax = stress_create();
    CHECK(inv_ax != NULL);
    CHECK(stress_model_add_joint_load(inv_ax, 1, 'W', 1.0) == -1);
    stress_free(inv_ax);
}

static void test_mutators_from_scratch(void) {
    StressModel* m = stress_create();
    CHECK(m != NULL);

    CHECK(stress_model_set_type(m, "PLANE GRID") == 0);
    CHECK(strcmp(stress_model_get_type(m), "PLANE GRID") == 0);
    CHECK(stress_model_set_E(m, 2.0e7) == 0);
    CHECK(stress_model_set_G(m, 2.0e7 / 2.4) == 0);

    // Add, insert, update, delete joints
    CHECK(stress_model_add_joint(m, 1, 0.0, 0.0, 1, NULL) == 0);
    CHECK(stress_model_add_joint(m, 3, 99.0, 0.0, 0, NULL) == 0);
    CHECK(stress_model_insert_joint(m, 1, 999, 1.0, 0.0, 0, "MX") == 0);
    CHECK(stress_model_get_num_joints(m) == 3);
    CHECK(stress_joint_get_id(stress_model_get_joint(m, 1)) == 999);
    CHECK(stress_model_delete_joint(m, 1) == 0);
    CHECK(stress_model_get_num_joints(m) == 2);
    CHECK(stress_model_update_joint(m, 1, 2, 4.0, 0.0, 0, NULL) == 0);
    CHECK(stress_joint_get_id(stress_model_get_joint(m, 1)) == 2);

    // Out-of-bounds checks
    CHECK(stress_model_insert_joint(m, -1, 0, 0, 0, 0, NULL) == -1);
    CHECK(stress_model_insert_joint(m, 3, 0, 0, 0, 0, NULL) == -1);
    CHECK(stress_model_update_joint(m, 2, 0, 0, 0, 0, NULL) == -1);
    CHECK(stress_model_delete_joint(m, 2) == -1);

    // Members
    CHECK(stress_model_add_member(m, 1, 1, 2, 1.0, 1.0e-3, 1.0e-3) == 0);
    CHECK(stress_model_insert_member(m, 0, 2, 1, 2, 1.0, 1.0, 1.0) == 0);
    CHECK(stress_model_delete_member(m, 0) == 0);
    CHECK(stress_model_update_member(m, 0, 1, 1, 2, 1.0, 1.0e-3, 1.0e-3) == 0);
    CHECK(stress_model_get_num_members(m) == 1);

    // Joint loads
    CHECK(stress_model_add_joint_load(m, 2, 'z', -5.0) == 0);
    CHECK(stress_model_insert_joint_load(m, 0, 2, 'Z', -1.0) == 0);
    CHECK(stress_model_delete_joint_load(m, 0) == 0);
    CHECK(stress_model_update_joint_load(m, 0, 2, 'Z', -10.0) == 0);
    CHECK(stress_model_get_num_joint_loads(m) == 1);

    // Member loads (add then delete so only joint load remains)
    double vals[4] = {-2.0, 0.0, 0.0, 0.0};
    CHECK(stress_model_add_member_load(m, 1, 'Z', 'U', vals) == 0);
    CHECK(stress_model_insert_member_load(m, 0, 1, 'Z', 'U', vals) == 0);
    CHECK(stress_model_update_member_load(m, 0, 1, 'Z', 'C', vals) == 0);
    CHECK(stress_model_delete_member_load(m, 1) == 0);
    CHECK(stress_model_delete_member_load(m, 0) == 0);
    CHECK(stress_model_get_num_member_loads(m) == 0);

    CHECK(stress_solve(m) == 0);
    double expected_w = -10.0 * 64.0 / (3.0 * stress_model_get_E(m) * 1.0e-3) -
                        10.0 * 4.0 / (stress_model_get_G(m) * 1.0);
    CHECK(approx(stress_model_get_displacements(m)[3], expected_w, 1e-9));
    CHECK(approx(stress_model_get_reactions(m)[0], 10.0, 1e-6));

    // Failed out-of-bounds mutation must preserve cached results
    CHECK(stress_model_delete_joint(m, 99) == -1);
    CHECK(stress_model_get_displacements(m) != NULL);
    CHECK(stress_model_get_reactions(m) != NULL);

    // Successful mutations must invalidate cached results until re-solved
    CHECK(stress_model_get_member_forces(m) != NULL);
    CHECK(stress_model_set_E(m, 4.0e7) == 0);
    CHECK(stress_model_get_displacements(m) == NULL);
    CHECK(stress_model_get_reactions(m) == NULL);
    CHECK(stress_model_get_member_forces(m) == NULL);
    CHECK(stress_solve(m) == 0);
    CHECK(stress_model_get_displacements(m) != NULL);

    CHECK(stress_model_update_member(m, 0, 1, 1, 2, 1.0, 1.0e-3, 1.0e-3) == 0);
    CHECK(stress_model_get_displacements(m) == NULL);
    CHECK(stress_solve(m) == 0);

    CHECK(stress_model_add_joint(m, 3, 8.0, 0.0, 0, NULL) == 0);
    CHECK(stress_model_get_displacements(m) == NULL);
    CHECK(stress_model_get_reactions(m) == NULL);
    CHECK(stress_model_delete_joint(m, 2) == 0);
    CHECK(stress_solve(m) == 0);

    CHECK(stress_model_add_joint_load(m, 2, 'Z', -10.0) == 0);
    CHECK(stress_model_get_displacements(m) == NULL);
    CHECK(stress_solve(m) == 0);
    CHECK(approx(stress_model_get_reactions(m)[0], 20.0, 1e-6));

    stress_free(m);
}

static void test_l_grid_bending_torsion_and_moments(void) {
    StressModel* m = load_from_string(
        "TYPE PLANE GRID\n"
        "CONSTANTS E 2.0e7 POISSON 0.25\n"
        "JOINT COOR\n"
        "1 0.0 0.0 SUPPORT\n"
        "2 3.0 0.0\n"
        "3 3.0 3.0\n"
        "MEMB INCI\n"
        "1 1 2\n"
        "2 2 3\n"
        "MEMBER PROPERTIES\n"
        "1 THRU 2 AZ 1.0 IY 1.0e-3 IX 2.0e-3\n"
        "JOINT LOADS\n"
        "3 FORCE Z -10.0\n"
        "SOLVE\n");

    CHECK(stress_solve(m) == 0);
    double E = stress_model_get_E(m);
    double G = stress_model_get_G(m);
    const double* disp = stress_model_get_displacements(m);
    const double* react = stress_model_get_reactions(m);

    double expected_w3 = -(2.0 * 10.0 * 27.0 / (3.0 * E * 1.0e-3) +
                           10.0 * 27.0 / (G * 2.0e-3) +
                           2.0 * 10.0 * 3.0 / (G * 1.0));
    CHECK(approx(disp[6], expected_w3, 1e-9));
    CHECK(approx(react[0], 10.0, 1e-6));
    CHECK(approx(react[1], 30.0, 1e-6));
    CHECK(approx(react[2], -30.0, 1e-6));
    stress_free(m);

    StressModel* mc = load_from_string(
        "TYPE PLANE GRID\n"
        "CONSTANTS E 2.0e7\n"
        "JOINT COOR\n"
        "1 0.0 0.0 SUPPORT\n"
        "2 4.0 0.0\n"
        "MEMB INCI\n"
        "1 1 2\n"
        "MEMBER PROPERTIES\n"
        "1 AZ 1.0 IY 1.0e-3 IX 1.0e-3\n"
        "JOINT LOADS\n"
        "2 FORCE Z -10.0\n"
        "2 MOMENT Y 20.0\n"
        "SOLVE\n");

    CHECK(stress_solve(mc) == 0);
    CHECK(stress_joint_load_get_type(stress_model_get_joint_load(mc, 0)) == 'F');
    CHECK(stress_joint_load_get_type(stress_model_get_joint_load(mc, 1)) == 'M');
    E = stress_model_get_E(mc);
    disp = stress_model_get_displacements(mc);
    react = stress_model_get_reactions(mc);

    double expected_wc = -10.0 * 64.0 / (3.0 * E * 1.0e-3) -
                         10.0 * 4.0 / (stress_model_get_G(mc) * 1.0) -
                         20.0 * 16.0 / (2.0 * E * 1.0e-3);
    CHECK(approx(disp[3], expected_wc, 1e-9));
    CHECK(approx(react[2], -60.0, 1e-6));
    stress_free(mc);
}

static void test_member_loads_thru_bounded(void) {
    StressModel* m = load_from_string(
        "TYPE PLANE GRID\n"
        "CONSTANTS E 1.0e7\n"
        "JOINT COOR\n"
        "1 0.0 0.0 SUPPORT\n"
        "2 3.0 0.0\n"
        "3 6.0 0.0 SUPPORT\n"
        "MEMB INCI\n"
        "1 1 2\n"
        "2 2 3\n"
        "MEMBER PROPERTIES\n"
        "1 THRU 2 AZ 1.0 IY 1.0e-3 IX 1.0e-3\n"
        "JOINT RELEASES\n"
        "1 MOMENT Y\n"
        "3 MOMENT Y\n"
        "MEMBER LOADS\n"
        "1 THRU 2147483647 FORCE Z UNIFORM -2.0\n"
        "SOLVE\n");

    CHECK(stress_model_get_num_member_loads(m) == 2);
    CHECK(stress_solve(m) == 0);
    const double* react = stress_model_get_reactions(m);
    CHECK(approx(react[0], 6.0, 1e-5));
    CHECK(approx(react[6], 6.0, 1e-5));
    stress_free(m);
}

#ifdef STRESS_CLI_PATH
static void test_cli_exit_codes(void) {
    char cmd[768];

    // No arguments -> non-zero exit
    snprintf(cmd, sizeof(cmd), "\"%s\" >%s 2>&1", STRESS_CLI_PATH, STRESS_DEV_NULL);
    CHECK(system(cmd) != 0);

    // Nonexistent file -> non-zero exit
    snprintf(cmd, sizeof(cmd), "\"%s\" nonexistent_stress_file_12345.dat >%s 2>&1",
             STRESS_CLI_PATH, STRESS_DEV_NULL);
    CHECK(system(cmd) != 0);

    // Singular model -> non-zero exit
    char bad_path[256];
    create_unique_temp_dat(bad_path, sizeof(bad_path),
                           "TYPE PLANE GRID\nCONSTANTS E 2.0e7\n"
                           "JOINT COOR\n1 0.0 0.0\n2 1.0 0.0\n"
                           "MEMB INCI\n1 1 2\n"
                           "MEMBER PROPERTIES\n1 AZ 1.0 IY 1.0 IX 1.0\nSOLVE\n");
    snprintf(cmd, sizeof(cmd), "\"%s\" \"%s\" >%s 2>&1",
             STRESS_CLI_PATH, bad_path, STRESS_DEV_NULL);
    CHECK(system(cmd) != 0);
    remove(bad_path);

    // Valid solvable model -> zero exit
    char ok_path[256];
    create_unique_temp_dat(ok_path, sizeof(ok_path),
                           "TYPE PLANE GRID\nCONSTANTS E 2.0e7\n"
                           "JOINT COOR\n1 0.0 0.0 SUPPORT\n2 4.0 0.0\n"
                           "MEMB INCI\n1 1 2\n"
                           "MEMBER PROPERTIES\n1 AZ 1.0 IY 1.0e-3 IX 1.0e-3\n"
                           "JOINT LOADS\n2 FORCE Z -10.0\nSOLVE\n");
    snprintf(cmd, sizeof(cmd), "\"%s\" \"%s\" >%s 2>&1",
             STRESS_CLI_PATH, ok_path, STRESS_DEV_NULL);
    CHECK(system(cmd) == 0);
    remove(ok_path);
}
#endif

static void test_numerical_scaling_and_nonfinite(void) {
    // 1. Compliant/tiny-scale valid cantilever (12*E*I/L^3 = 1.2e-18 << 1e-12)
    StressModel* tiny = load_from_string(
        "TYPE PLANE GRID\n"
        "CONSTANTS E 1.0e-8\n"
        "JOINT COOR\n"
        "1 0.0 0.0 SUPPORT\n"
        "2 10.0 0.0\n"
        "MEMB INCI\n"
        "1 1 2\n"
        "MEMBER PROPERTIES\n"
        "1 AZ 1.0 IY 1.0e-8 IX 1.0e-8\n"
        "JOINT LOADS\n"
        "2 FORCE Z -1.0e-15\n"
        "SOLVE\n");
    CHECK(stress_solve(tiny) == 0);
    double expected_tiny = -1.0e-15 * 1000.0 / (3.0 * 1.0e-8 * 1.0e-8);
    CHECK(fabs(stress_model_get_displacements(tiny)[3] - expected_tiny) <=
          1e-6 * fabs(expected_tiny));
    stress_free(tiny);

    // 2. High-stiffness singular torsional mechanism on inclined collinear bars
    StressModel* mech = load_from_string(
        "TYPE PLANE GRID\n"
        "CONSTANTS E 2.1e14 POISSON 0.3\n"
        "JOINT COOR\n"
        "1 0.0 0.0 SUPPORT\n"
        "2 0.8 0.6\n"
        "3 1.6 1.2 SUPPORT\n"
        "MEMB INCI\n"
        "1 1 2\n"
        "2 2 3\n"
        "MEMBER PROPERTIES\n"
        "1 THRU 2 AZ 1.0 IY 1.0e-2 IX 1.0e-2\n"
        "JOINT RELEASES\n"
        "1 MOMENT X\n"
        "1 MOMENT Y\n"
        "3 MOMENT X\n"
        "3 MOMENT Y\n"
        "JOINT LOADS\n"
        "2 FORCE Z -10.0\n"
        "SOLVE\n");
    CHECK(stress_solve(mech) == -1);
    stress_free(mech);

    // 3. Non-finite G (POISSON -1.0 rejected at load) and non-positive E
    const char* inf_g_dat =
        "TYPE PLANE GRID\nCONSTANTS E 2.0e7 POISSON -1.0\n"
        "JOINT COOR\n1 0.0 0.0 SUPPORT\n2 4.0 0.0\n"
        "MEMB INCI\n1 1 2\n"
        "MEMBER PROPERTIES\n1 AZ 1.0 IY 1.0e-3 IX 1.0e-3\nSOLVE\n";
    StressModel* inf_g = stress_create();
    CHECK(stress_load_buffer(inf_g, inf_g_dat, strlen(inf_g_dat)) == -1);
    stress_free(inf_g);

    StressModel* bad_e = stress_create();
    CHECK(bad_e != NULL);
    CHECK(stress_model_add_joint(bad_e, 1, 0.0, 0.0, 1, NULL) == 0);
    CHECK(stress_model_add_joint(bad_e, 2, 4.0, 0.0, 0, NULL) == 0);
    CHECK(stress_model_add_member(bad_e, 1, 1, 2, 1.0, 1.0e-3, 1.0e-3) == 0);
    CHECK(stress_model_set_E(bad_e, 0.0) == -1);
    CHECK(stress_model_get_last_error(bad_e) == STRESS_ERR_MATERIAL);
    CHECK(stress_solve(bad_e) == -1);
    CHECK(stress_model_get_last_error(bad_e) == STRESS_ERR_MATERIAL);
    stress_free(bad_e);
}

static void test_member_loads_edge_cases(void) {
    // 1. Leading '+' values on concentrated load
    StressModel* plus = load_from_string(
        "TYPE PLANE GRID\nCONSTANTS E 2.0e7\n"
        "JOINT COOR\n1 0.0 0.0 SUPPORT\n2 4.0 0.0\n"
        "MEMB INCI\n1 1 2\n"
        "MEMBER PROPERTIES\n1 AZ 1.0 IY 1.0e-3 IX 1.0e-3\n"
        "MEMBER LOADS\n1 FORCE Z CONCENTRATED +10.0 +2.0\n"
        "SOLVE\n");
    CHECK(stress_solve(plus) == 0);
    CHECK(approx(stress_model_get_reactions(plus)[0], -10.0, 1e-6));
    CHECK(approx(stress_model_get_reactions(plus)[2], 20.0, 1e-6));
    stress_free(plus);

    // 2. Concentrated load explicitly at a = 0.0 (must NOT be moved to L/2)
    StressModel* at_zero = load_from_string(
        "TYPE PLANE GRID\nCONSTANTS E 2.0e7\n"
        "JOINT COOR\n1 0.0 0.0 SUPPORT\n2 4.0 0.0\n"
        "MEMB INCI\n1 1 2\n"
        "MEMBER PROPERTIES\n1 AZ 1.0 IY 1.0e-3 IX 1.0e-3\n"
        "MEMBER LOADS\n1 FORCE Z CONCENTRATED -10.0 0.0\n"
        "SOLVE\n");
    CHECK(stress_solve(at_zero) == 0);
    CHECK(approx(stress_model_get_displacements(at_zero)[3], 0.0, 1e-12));
    CHECK(approx(stress_model_get_reactions(at_zero)[0], 10.0, 1e-6));
    CHECK(approx(stress_model_get_reactions(at_zero)[2], 0.0, 1e-6));
    stress_free(at_zero);

    // 3. Partial-span UNIFORM load (1.0 to 3.0 on L=4 cantilever)
    StressModel* part_u = load_from_string(
        "TYPE PLANE GRID\nCONSTANTS E 2.0e7\n"
        "JOINT COOR\n1 0.0 0.0 SUPPORT\n2 4.0 0.0\n"
        "MEMB INCI\n1 1 2\n"
        "MEMBER PROPERTIES\n1 AZ 1.0 IY 1.0e-3 IX 1.0e-3\n"
        "MEMBER LOADS\n1 FORCE Z UNIFORM -4.0 1.0 3.0\n"
        "SOLVE\n");
    CHECK(stress_solve(part_u) == 0);
    CHECK(approx(stress_model_get_reactions(part_u)[0], 8.0, 1e-6));
    CHECK(approx(stress_model_get_reactions(part_u)[2], -16.0, 1e-6));
    stress_free(part_u);

    // 4. LINEAR triangular load (0 to -6.0 over L=3 cantilever)
    // DOS §5 Timoshenko K_local + §9.1-9.2 Euler-Bernoulli cantilever FEFs:
    // w_tip = 11*w*L^4/(120*E*I) + 7*w*L^2/(20*G*Az)
    StressModel* lin = load_from_string(
        "TYPE PLANE GRID\nCONSTANTS E 2.0e7\n"
        "JOINT COOR\n1 0.0 0.0 SUPPORT\n2 3.0 0.0\n"
        "MEMB INCI\n1 1 2\n"
        "MEMBER PROPERTIES\n1 AZ 1.0 IY 1.0e-3 IX 1.0e-3\n"
        "MEMBER LOADS\n1 FORCE Z LINEAR 0.0 -6.0\n"
        "SOLVE\n");
    CHECK(stress_solve(lin) == 0);
    double expected_lin_w = 11.0 * (-6.0) * pow(3.0, 4) / (120.0 * 2.0e7 * 1.0e-3) +
                            7.0 * (-6.0) * 9.0 / (20.0 * stress_model_get_G(lin) * 1.0);
    CHECK(approx(stress_model_get_displacements(lin)[3], expected_lin_w, 1e-9));
    CHECK(approx(stress_model_get_reactions(lin)[0], 9.0, 1e-6));
    CHECK(approx(stress_model_get_reactions(lin)[2], -18.0, 1e-6));
    stress_free(lin);

    // 5. Error cases: unknown type, invalid axis, nonexistent member ID
    const char* bad_mload_dat =
        "TYPE PLANE GRID\nCONSTANTS E 2.0e7\nJOINT COOR\n1 0 0 SUPPORT\n2 4 0\n"
        "MEMB INCI\n1 1 2\nMEMBER PROPERTIES\n1 AZ 1 IY 1e-3 IX 1e-3\n"
        "MEMBER LOADS\n1 FORCE Z BOGUS -1.0\nSOLVE\n";
    StressModel* bad_type = stress_create();
    CHECK(stress_load_buffer(bad_type, bad_mload_dat, strlen(bad_mload_dat)) == -1);
    stress_free(bad_type);

    StressModel* bad_axis = load_from_string(
        "TYPE PLANE GRID\nCONSTANTS E 2.0e7\n"
        "JOINT COOR\n1 0.0 0.0 SUPPORT\n2 4.0 0.0\n"
        "MEMB INCI\n1 1 2\n"
        "MEMBER PROPERTIES\n1 AZ 1.0 IY 1.0e-3 IX 1.0e-3\n"
        "MEMBER LOADS\n1 FORCE X UNIFORM -1.0\nSOLVE\n");
    CHECK(stress_solve(bad_axis) == -1);
    stress_free(bad_axis);

    StressModel* bad_mid = load_from_string(
        "TYPE PLANE GRID\nCONSTANTS E 2.0e7\n"
        "JOINT COOR\n1 0.0 0.0 SUPPORT\n2 4.0 0.0\n"
        "MEMB INCI\n1 1 2\n"
        "MEMBER PROPERTIES\n1 AZ 1.0 IY 1.0e-3 IX 1.0e-3\n"
        "MEMBER LOADS\n99 FORCE Z UNIFORM -1.0\nSOLVE\n");
    CHECK(stress_solve(bad_mid) == -1);
    stress_free(bad_mid);
}

static void test_dat_parser_robustness(void) {
    // Long >400 char comment containing SOLVE and digits, STRUCTURE SOLVE TEST title,
    // multi-line CONSTANTS with tabs, PROP before INCI with partial updates,
    // RELE before COOR with THRU and MOMENT X Y shorthand, and repeated load reset.
    char dat[4096];
    size_t off = 0;
    off += (size_t)snprintf(dat + off, sizeof(dat) - off, "STRUCTURE SOLVE TEST\n* ");
    for (int i = 0; i < 40; i++) {
        off += (size_t)snprintf(dat + off, sizeof(dat) - off, "123 SOLVE ");
    }
    off += (size_t)snprintf(dat + off, sizeof(dat) - off,
                            "\ntype plane grid\nCONSTANTS\nE\t2.0e7 ALL\nG\t8.0e6 ALL\n"
                            "JOINT RELEASES\n1 MOMENT Y\n2 THRU 3 MOMENT X Y\n"
                            "MEMBER PROPERTIES\n1 AZ 1.0 IY 1.0e-3\n1 IX 2.0e-3\n"
                            "2 AZ 1.0 IY 1.0e-3 IX 2.0e-3\n"
                            "Member Incidences\n1 1 2\n2 2 3\n"
                            "JOINT COOR\n1 0.0 0.0 SUPPORT\n2 3.0 0.0\n3 6.0 0.0 SUPPORT\n"
                            "MEMBER LOADS\n1 THRU 2 FORCE Z UNIFORM -2.0\nSOLVE\n");
    CHECK(off < sizeof(dat));

    char path[256];
    create_unique_temp_dat(path, sizeof(path), dat);

    StressModel* m = stress_create();
    // Pre-populate to verify repeated stress_load_dat resets state
    CHECK(stress_model_add_joint(m, 99, 1.0, 1.0, 1, NULL) == 0);
    CHECK(stress_load_dat(m, path) == 0);
    remove(path);

    CHECK(stress_model_get_num_joints(m) == 3);
    CHECK(stress_model_get_num_members(m) == 2);
    CHECK(approx(stress_model_get_E(m), 2.0e7, 1e-6));
    CHECK(approx(stress_model_get_G(m), 8.0e6, 1e-6));
    CHECK(approx(stress_member_get_iy(stress_model_get_member(m, 0)), 1.0e-3, 1e-9));
    CHECK(approx(stress_member_get_ix(stress_model_get_member(m, 0)), 2.0e-3, 1e-9));
    CHECK(strcmp(stress_joint_get_releases(stress_model_get_joint(m, 0)), "MY") == 0);
    CHECK(strcmp(stress_joint_get_releases(stress_model_get_joint(m, 2)), "MXMY") == 0);
    CHECK(stress_solve(m) == 0);
    CHECK(approx(stress_model_get_reactions(m)[0], 6.0, 1e-5));
    CHECK(approx(stress_model_get_reactions(m)[6], 6.0, 1e-5));
    stress_free(m);

    // Unsupported TYPE rejected by stress_solve
    StressModel* bad_type = load_from_string(
        "TYPE BOGUS STRUCTURE\nCONSTANTS E 2.0e7\n"
        "JOINT COOR\n1 0.0 0.0 SUPPORT\n2 4.0 0.0\n"
        "MEMB INCI\n1 1 2\n"
        "MEMBER PROPERTIES\n1 AZ 1.0 IY 1.0e-3 IX 1.0e-3\nSOLVE\n");
    CHECK(stress_solve(bad_type) == -1);
    stress_free(bad_type);
}

static void test_timoshenko_shear_area_az(void) {
    // 1. Compare AZ = 0 (Euler-Bernoulli) vs AZ = 0.05 (deep Timoshenko beam)
    StressModel* eb = load_from_string(
        "TYPE PLANE GRID\nCONSTANTS E 2.0e7 POISSON 0.25\n"
        "JOINT COOR\n1 0.0 0.0 SUPPORT\n2 2.0 0.0\n"
        "MEMB INCI\n1 1 2\n"
        "MEMBER PROPERTIES\n1 IY 1.0e-2 IX 1.0e-2\n"
        "JOINT LOADS\n2 FORCE Z -100.0\nSOLVE\n");
    CHECK(stress_solve(eb) == 0);
    double E = stress_model_get_E(eb);
    double G = stress_model_get_G(eb);
    double w_eb = -100.0 * 8.0 / (3.0 * E * 1.0e-2);
    CHECK(approx(stress_model_get_displacements(eb)[3], w_eb, 1e-10));
    stress_free(eb);

    StressModel* tim = load_from_string(
        "TYPE PLANE GRID\nCONSTANTS E 2.0e7 POISSON 0.25\n"
        "JOINT COOR\n1 0.0 0.0 SUPPORT\n2 2.0 0.0\n"
        "MEMB INCI\n1 1 2\n"
        "MEMBER PROPERTIES\n1 AZ 0.05 IY 1.0e-2 IX 1.0e-2\n"
        "JOINT LOADS\n2 FORCE Z -100.0\nSOLVE\n");
    CHECK(stress_solve(tim) == 0);
    double w_tim = w_eb - 100.0 * 2.0 / (G * 0.05);
    CHECK(approx(stress_model_get_displacements(tim)[3], w_tim, 1e-10));
    stress_free(tim);

    // 2. Fixed-fixed Timoshenko beam with off-center concentrated load
    // DOS §9.1-9.2 cantilever compatibility FEFs are independent of phi
    StressModel* ff = load_from_string(
        "TYPE PLANE GRID\nCONSTANTS E 2.0e7 POISSON 0.25\n"
        "JOINT COOR\n1 0.0 0.0 SUPPORT\n2 4.0 0.0 SUPPORT\n"
        "MEMB INCI\n1 1 2\n"
        "MEMBER PROPERTIES\n1 AZ 0.05 IY 1.0e-2 IX 1.0e-2\n"
        "JOINT RELEASES\n2 MOMENT X\n"
        "MEMBER LOADS\n1 FORCE Z CONCENTRATED -100.0 1.0\nSOLVE\n");
    CHECK(stress_solve(ff) == 0);
    double L = 4.0, a = 1.0, xi = a / L;
    double expected_r1 = 100.0 * (1.0 - 3.0 * xi * xi + 2.0 * xi * xi * xi);
    double expected_m1 = -100.0 * L * (xi - 2.0 * xi * xi + xi * xi * xi);
    CHECK(approx(stress_model_get_reactions(ff)[0], expected_r1, 1e-6));
    CHECK(approx(stress_model_get_reactions(ff)[2], expected_m1, 1e-6));
    stress_free(ff);

    // 3. Negative AZ or AZ > 0 with G == 0 must fail
    StressModel* neg_az = load_from_string(
        "TYPE PLANE GRID\nCONSTANTS E 2.0e7\n"
        "JOINT COOR\n1 0.0 0.0 SUPPORT\n2 4.0 0.0\n"
        "MEMB INCI\n1 1 2\n"
        "MEMBER PROPERTIES\n1 AZ -1.0 IY 1.0e-3 IX 1.0e-3\nSOLVE\n");
    CHECK(stress_solve(neg_az) == -1);
    stress_free(neg_az);

    StressModel* zero_g = load_from_string(
        "TYPE PLANE GRID\nCONSTANTS E 2.0e7 G 0.0\n"
        "JOINT COOR\n1 0.0 0.0 SUPPORT\n2 4.0 0.0\n"
        "MEMB INCI\n1 1 2\n"
        "MEMBER PROPERTIES\n1 AZ 1.0 IY 1.0e-3 IX 1.0e-3\nSOLVE\n");
    CHECK(stress_solve(zero_g) == -1);
    stress_free(zero_g);
}

static void test_member_end_forces(void) {
    // 1. Simply-supported 2-member beam under uniform load w = -2.0 over L = 6
    StressModel* ss = load_from_string(
        "TYPE PLANE GRID\nCONSTANTS E 1.0e7\n"
        "JOINT COOR\n1 0.0 0.0 SUPPORT\n2 3.0 0.0\n3 6.0 0.0 SUPPORT\n"
        "MEMB INCI\n1 1 2\n2 2 3\n"
        "MEMBER PROPERTIES\n1 THRU 2 AZ 1.0 IY 1.0e-3 IX 1.0e-3\n"
        "JOINT RELEASES\n1 MOMENT Y\n3 MOMENT Y\n"
        "MEMBER LOADS\n1 THRU 2 FORCE Z UNIFORM -2.0\nSOLVE\n");
    CHECK(stress_model_get_member_forces(ss) == NULL);
    CHECK(stress_solve(ss) == 0);
    const double* mf = stress_model_get_member_forces(ss);
    CHECK(mf != NULL);
    // Member 1: Fz1 = +6, My1 = 0, Fz2 = 0, My2 = -9.0
    CHECK(approx(mf[0], 6.0, 1e-5));
    CHECK(approx(mf[2], 0.0, 1e-5));
    CHECK(approx(mf[3], 0.0, 1e-5));
    CHECK(approx(mf[5], -9.0, 1e-5));
    // Member 2: Fz1 = 0, My1 = +9.0, Fz2 = +6, My2 = 0
    CHECK(approx(mf[6], 0.0, 1e-5));
    CHECK(approx(mf[8], 9.0, 1e-5));
    CHECK(approx(mf[9], 6.0, 1e-5));
    CHECK(approx(mf[11], 0.0, 1e-5));
    stress_free(ss);

    // 2. 2D L-shaped cantilever grid: member 1 carries torque +-30 and bending -30;
    // member 2 carries zero torque and bending -30.
    StressModel* lg = load_from_string(
        "TYPE PLANE GRID\nCONSTANTS E 2.0e7 POISSON 0.25\n"
        "JOINT COOR\n1 0.0 0.0 SUPPORT\n2 3.0 0.0\n3 3.0 3.0\n"
        "MEMB INCI\n1 1 2\n2 2 3\n"
        "MEMBER PROPERTIES\n1 THRU 2 AZ 1.0 IY 1.0e-3 IX 2.0e-3\n"
        "JOINT LOADS\n3 FORCE Z -10.0\nSOLVE\n");
    CHECK(stress_solve(lg) == 0);
    mf = stress_model_get_member_forces(lg);
    CHECK(mf != NULL);
    // Member 1
    CHECK(approx(mf[0], 10.0, 1e-6));
    CHECK(approx(mf[1], 30.0, 1e-6));
    CHECK(approx(mf[2], -30.0, 1e-6));
    CHECK(approx(mf[3], -10.0, 1e-6));
    CHECK(approx(mf[4], -30.0, 1e-6));
    CHECK(approx(mf[5], 0.0, 1e-6));
    // Member 2
    CHECK(approx(mf[6], 10.0, 1e-6));
    CHECK(approx(mf[7], 0.0, 1e-6));
    CHECK(approx(mf[8], -30.0, 1e-6));
    CHECK(approx(mf[9], -10.0, 1e-6));
    CHECK(approx(mf[10], 0.0, 1e-6));
    CHECK(approx(mf[11], 0.0, 1e-6));
    stress_free(lg);
}

static void test_api_diagnostics_and_buffer_loading(void) {
    // 0. Version macros and runtime getters
    CHECK(strcmp(stress_version(), STRESS_VERSION) == 0);
    CHECK(stress_version_major() == STRESS_VERSION_MAJOR);
    CHECK(stress_version_minor() == STRESS_VERSION_MINOR);
    CHECK(stress_version_patch() == STRESS_VERSION_PATCH);
    CHECK(stress_version_int() == STRESS_VERSION_INT);

    // 1. Stream loading via tmpfile()
    FILE* tf = tmpfile();
    CHECK(tf != NULL);
    fputs("TYPE PLANE GRID\nCONSTANTS E 2.0e7\n"
          "JOINT COOR\n1 0.0 0.0 SUPPORT\n2 4.0 0.0\n"
          "MEMB INCI\n1 1 2\n"
          "MEMBER PROPERTIES\n1 IY 1.0e-3 IX 1.0e-3\n"
          "JOINT LOADS\n2 FORCE Z -10.0\nSOLVE\n", tf);
    rewind(tf);
    StressModel* sm = stress_create();
    CHECK(stress_load_stream(sm, tf) == 0);
    fclose(tf);
    CHECK(stress_solve(sm) == 0);
    CHECK(stress_model_get_last_error(sm) == STRESS_OK);
    stress_free(sm);

    // 2. IO error
    StressModel* m = stress_create();
    CHECK(stress_load_dat(m, "/tmp/nonexistent_stress_xyz_999.dat") == -1);
    CHECK(stress_model_get_last_error(m) == STRESS_ERR_IO);
    CHECK(strlen(stress_model_get_last_error_msg(m)) > 0);
    CHECK(strcmp(stress_strerror(STRESS_ERR_SINGULAR), "Singular stiffness matrix") == 0);

    // 3. Syntax error with line number in buffer
    const char* bad_syn = "TYPE PLANE GRID\nJOINT COOR\n1 0 0 SUPPORT\nMEMB INCI\n1 1 2\n"
                          "MEMBER LOADS\n1 THRU\nSOLVE\n";
    CHECK(stress_load_buffer(m, bad_syn, strlen(bad_syn)) == -1);
    CHECK(stress_model_get_last_error(m) == STRESS_ERR_SYNTAX);
    CHECK(strstr(stress_model_get_last_error_msg(m), "7") != NULL);

    // 4. Duplicate IDs in buffer and mutators
    const char* dup_j = "JOINT COOR\n1 0 0 SUPPORT\n1 1 0\nSOLVE\n";
    CHECK(stress_load_buffer(m, dup_j, strlen(dup_j)) == -1);
    CHECK(stress_model_get_last_error(m) == STRESS_ERR_DUPLICATE_ID);

    const char* dup_m = "JOINT COOR\n1 0 0 SUPPORT\n2 1 0\nMEMB INCI\n1 1 2\n1 1 2\nSOLVE\n";
    CHECK(stress_load_buffer(m, dup_m, strlen(dup_m)) == -1);
    CHECK(stress_model_get_last_error(m) == STRESS_ERR_DUPLICATE_ID);

    CHECK(stress_model_add_joint(m, 1, 0.0, 0.0, 1, "MX MY") == 0);
    CHECK(strcmp(stress_joint_get_releases(stress_model_get_joint(m, 0)), "MXMY") == 0);
    CHECK(stress_model_add_joint(m, 1, 1.0, 0.0, 0, NULL) == -1);
    CHECK(stress_model_get_last_error(m) == STRESS_ERR_DUPLICATE_ID);
    CHECK(stress_model_add_joint(m, 2, 1.0, 0.0, 0, "BOGUS") == -1);
    CHECK(stress_model_get_last_error(m) == STRESS_ERR_INVALID_ARG);
    CHECK(stress_model_add_joint(m, 2, 1.0, 0.0, 0, NULL) == 0);
    CHECK(stress_model_add_member(m, 1, 1, 2, 0.0, 1.0e-3, 1.0e-3) == 0);
    CHECK(stress_model_add_member(m, 1, 1, 2, 0.0, 1.0e-3, 1.0e-3) == -1);
    CHECK(stress_model_get_last_error(m) == STRESS_ERR_DUPLICATE_ID);

    // 5. Solver error codes
    CHECK(stress_model_set_E(m, 2.0e7) == 0);
    CHECK(stress_model_set_type(m, "SPACE WOBBLE") == 0);
    CHECK(stress_solve(m) == -1);
    CHECK(stress_model_get_last_error(m) == STRESS_ERR_UNSUPPORTED_TYPE);

    CHECK(stress_model_set_type(m, "PLANE GRID") == 0);
    CHECK(stress_model_add_joint(m, 3, 2.0, 0.0, 0, NULL) == 0);
    CHECK(stress_model_add_member(m, 2, 2, 99, 0.0, 1.0e-3, 1.0e-3) == 0);
    CHECK(stress_solve(m) == -1);
    CHECK(stress_model_get_last_error(m) == STRESS_ERR_MISSING_REF);

    CHECK(stress_model_update_member(m, 1, 2, 2, 3, 0.0, 1.0e-3, 1.0e-3) == 0);
    CHECK(stress_model_update_joint(m, 2, 3, 1.0, 0.0, 0, NULL) == 0); // zero length
    CHECK(stress_solve(m) == -1);
    CHECK(stress_model_get_last_error(m) == STRESS_ERR_GEOMETRY);

    CHECK(stress_model_update_joint(m, 2, 3, 2.0, 0.0, 0, NULL) == 0);
    CHECK(stress_model_add_joint_load(m, 3, 'Z', -10.0) == 0);
    CHECK(stress_solve(m) == -1); // G == 0 -> singular torsion
    CHECK(stress_model_get_last_error(m) == STRESS_ERR_SINGULAR);

    stress_free(m);
}

static void test_2d_grillage_and_inclined_cantilever(void) {
    // 1. Orthogonal 2D intersecting grillage: 4 fixed supports at (0,3),(6,3),(3,0),(3,6)
    //    meeting at free center joint 1 at (3,3) loaded by FORCE Z -40.0
    StressModel* gr = load_from_string(
        "TYPE PLANE GRID\nCONSTANTS E 2.0e7 POISSON 0.25\n"
        "JOINT COOR\n"
        "1 3.0 3.0\n"
        "2 0.0 3.0 SUPPORT\n"
        "3 6.0 3.0 SUPPORT\n"
        "4 3.0 0.0 SUPPORT\n"
        "5 3.0 6.0 SUPPORT\n"
        "MEMB INCI\n"
        "1 2 1\n"
        "2 1 3\n"
        "3 4 1\n"
        "4 1 5\n"
        "MEMBER PROPERTIES\n"
        "1 THRU 4 IY 1.0e-3 IX 1.0e-3\n"
        "JOINT LOADS\n"
        "1 FORCE Z -40.0\n"
        "SOLVE\n");
    CHECK(stress_solve(gr) == 0);
    double E = stress_model_get_E(gr);
    const double* disp = stress_model_get_displacements(gr);
    const double* react = stress_model_get_reactions(gr);
    double expected_w1 = -20.0 * 216.0 / (192.0 * E * 1.0e-3);
    CHECK(approx(disp[0], expected_w1, 1e-9));
    CHECK(approx(disp[1], 0.0, 1e-12));
    CHECK(approx(disp[2], 0.0, 1e-12));

    double sum_rz = 0.0, sum_mx_eq = 0.0, sum_my_eq = 0.0;
    for (int i = 1; i <= 4; i++) {
        const Joint* j = stress_model_get_joint(gr, i);
        double x = stress_joint_get_x(j);
        double y = stress_joint_get_y(j);
        double rz = react[i * 3];
        CHECK(approx(rz, 10.0, 1e-6));
        sum_rz += rz;
        sum_mx_eq += react[i * 3 + 1] + y * rz;
        sum_my_eq += react[i * 3 + 2] - x * rz;
    }
    CHECK(approx(sum_rz, 40.0, 1e-6));
    CHECK(approx(sum_mx_eq, 120.0, 1e-6));
    CHECK(approx(sum_my_eq, -120.0, 1e-6));
    stress_free(gr);

    // 2. Inclined cantilever at arbitrary angle (c=0.6, s=0.8, L=5.0)
    StressModel* inc = load_from_string(
        "TYPE PLANE GRID\nCONSTANTS E 2.0e7 POISSON 0.25\n"
        "JOINT COOR\n"
        "1 1.0 2.0 SUPPORT\n"
        "2 4.0 6.0\n"
        "MEMB INCI\n"
        "1 1 2\n"
        "MEMBER PROPERTIES\n"
        "1 IY 1.0e-3 IX 2.0e-3\n"
        "JOINT LOADS\n"
        "2 FORCE Z -15.0\n"
        "2 MOMENT X 12.0\n"
        "2 MOMENT Y 16.0\n"
        "SOLVE\n");
    CHECK(stress_solve(inc) == 0);
    E = stress_model_get_E(inc);
    double G = stress_model_get_G(inc);
    disp = stress_model_get_displacements(inc);
    react = stress_model_get_reactions(inc);
    const double* mf = stress_model_get_member_forces(inc);

    double c = 0.6, s = 0.8, L = 5.0;
    double expected_w2 = -15.0 * 125.0 / (3.0 * E * 1.0e-3);
    double theta_xp = 20.0 * L / (G * 2.0e-3);
    double theta_yp = 15.0 * 25.0 / (2.0 * E * 1.0e-3);
    double expected_rx = c * theta_xp - s * theta_yp;
    double expected_ry = s * theta_xp + c * theta_yp;
    CHECK(approx(disp[3], expected_w2, 1e-9));
    CHECK(approx(disp[4], expected_rx, 1e-9));
    CHECK(approx(disp[5], expected_ry, 1e-9));

    CHECK(approx(react[0], 15.0, 1e-6));
    CHECK(approx(react[1], 48.0, 1e-6));
    CHECK(approx(react[2], -61.0, 1e-6));

    CHECK(approx(mf[0], 15.0, 1e-6));
    CHECK(approx(mf[1], -20.0, 1e-6));
    CHECK(approx(mf[2], -75.0, 1e-6));
    CHECK(approx(mf[3], -15.0, 1e-6));
    CHECK(approx(mf[4], 20.0, 1e-6));
    CHECK(approx(mf[5], 0.0, 1e-6));
    stress_free(inc);
}

static void test_large_2d_grillage_equilibrium(void) {
    const int N = 15; // 15x15 = 225 joints, 675 DOFs
    StressModel* m = stress_create();
    CHECK(m != NULL);
    CHECK(stress_model_set_type(m, "PLANE GRID") == 0);
    CHECK(stress_model_set_E(m, 2.0e7) == 0);
    CHECK(stress_model_set_G(m, 2.0e7 / 2.5) == 0);

    for (int iy = 0; iy < N; iy++) {
        for (int ix = 0; ix < N; ix++) {
            int id = iy * N + ix + 1;
            int is_edge = (ix == 0 || ix == N - 1 || iy == 0 || iy == N - 1);
            const char* rel = (is_edge && id > 1) ? "MXMY" : NULL;
            CHECK(stress_model_add_joint(m, id, (double)ix * 2.0, (double)iy * 2.0,
                                         is_edge, rel) == 0);
        }
    }
    int mid = 1;
    for (int iy = 0; iy < N; iy++) {
        for (int ix = 0; ix < N; ix++) {
            int id = iy * N + ix + 1;
            if (ix + 1 < N) {
                CHECK(stress_model_add_member(m, mid++, id, id + 1, 0.0, 1.0e-3, 1.0e-3) == 0);
            }
            if (iy + 1 < N) {
                CHECK(stress_model_add_member(m, mid++, id, id + N, 0.0, 1.0e-3, 1.0e-3) == 0);
            }
        }
    }

    double sum_fz_load = 0.0, sum_xfz = 0.0, sum_yfz = 0.0;
    for (int iy = 1; iy < N - 1; iy++) {
        for (int ix = 1; ix < N - 1; ix++) {
            int id = iy * N + ix + 1;
            double fz = -5.0;
            CHECK(stress_model_add_joint_load(m, id, 'Z', fz) == 0);
            sum_fz_load += fz;
            sum_xfz += ((double)ix * 2.0) * fz;
            sum_yfz += ((double)iy * 2.0) * fz;
        }
    }

    CHECK(stress_solve(m) == 0);
    const double* react = stress_model_get_reactions(m);
    double sum_rz = 0.0, sum_mx_eq = 0.0, sum_my_eq = 0.0;
    for (int i = 0; i < N * N; i++) {
        const Joint* j = stress_model_get_joint(m, i);
        double x = stress_joint_get_x(j);
        double y = stress_joint_get_y(j);
        double rz = react[i * 3];
        double mx = react[i * 3 + 1];
        double my = react[i * 3 + 2];
        if (!stress_joint_get_is_support(j)) {
            CHECK(rz == 0.0 && mx == 0.0 && my == 0.0);
        } else if (strcmp(stress_joint_get_releases(j), "MXMY") == 0) {
            CHECK(mx == 0.0 && my == 0.0);
        }
        sum_rz += rz;
        sum_mx_eq += mx + y * rz;
        sum_my_eq += my - x * rz;
    }
    CHECK(approx(sum_rz, -sum_fz_load, 1e-4));
    CHECK(approx(sum_mx_eq, -sum_yfz, 1e-3));
    CHECK(approx(sum_my_eq, sum_xfz, 1e-3));
    stress_free(m);
}

static void test_dos_y_up_negative_dx_orientation(void) {
    // 1. Horizontal cantilever pointing in -X direction: (4,0) -> (0,0)
    // Under global joint load FORCE Z -10 at free joint 2, global displacements
    // and reactions are unchanged, while DOS §3.4 local z points in -Z_global
    // (R[2][2] = -1) and local y flips (R[1][1] = +1), flipping Fz and My signs.
    StressModel* m = load_from_string(
        "TYPE PLANE GRID\nCONSTANTS E 2.0e7\n"
        "JOINT COOR\n1 4.0 0.0 SUPPORT\n2 0.0 0.0\n"
        "MEMB INCI\n1 1 2\n"
        "MEMBER PROPERTIES\n1 AZ 1.0 IY 1.0e-3 IX 1.0e-3\n"
        "JOINT LOADS\n2 FORCE Z -10.0\n"
        "SOLVE\n");
    CHECK(stress_solve(m) == 0);
    double E = stress_model_get_E(m);
    double G = stress_model_get_G(m);
    const double* disp = stress_model_get_displacements(m);
    const double* react = stress_model_get_reactions(m);
    const double* mf = stress_model_get_member_forces(m);

    double expected_w = -10.0 * 64.0 / (3.0 * E * 1.0e-3) - 10.0 * 4.0 / (G * 1.0);
    double expected_rot_y = -10.0 * 16.0 / (2.0 * E * 1.0e-3);
    CHECK(approx(disp[3], expected_w, 1e-9));
    CHECK(approx(disp[5], expected_rot_y, 1e-9));
    CHECK(approx(react[0], 10.0, 1e-6));
    CHECK(approx(react[2], 40.0, 1e-6));
    CHECK(approx(mf[0], -10.0, 1e-6));
    CHECK(approx(mf[1], 0.0, 1e-6));
    CHECK(approx(mf[2], 40.0, 1e-6));
    CHECK(approx(mf[3], 10.0, 1e-6));
    CHECK(approx(mf[5], 0.0, 1e-6));
    stress_free(m);

    // 2. Member load FORCE Z on dx < 0 member acts along local +z (= -Z_global)
    StressModel* ml = load_from_string(
        "TYPE PLANE GRID\nCONSTANTS E 2.0e7\n"
        "JOINT COOR\n1 4.0 0.0 SUPPORT\n2 0.0 0.0\n"
        "MEMB INCI\n1 1 2\n"
        "MEMBER PROPERTIES\n1 AZ 1.0 IY 1.0e-3 IX 1.0e-3\n"
        "MEMBER LOADS\n1 FORCE Z CONCENTRATED 10.0 4.0\n"
        "SOLVE\n");
    CHECK(stress_solve(ml) == 0);
    CHECK(approx(stress_model_get_displacements(ml)[3], expected_w, 1e-9));
    CHECK(approx(stress_model_get_reactions(ml)[0], 10.0, 1e-6));
    CHECK(approx(stress_model_get_reactions(ml)[2], 40.0, 1e-6));
    stress_free(ml);

    // 3. Inclined member with dx < 0: (4,6) -> (1,2), cx=-0.6, cy=-0.8, L=5
    StressModel* inc = load_from_string(
        "TYPE PLANE GRID\nCONSTANTS E 2.0e7 POISSON 0.25\n"
        "JOINT COOR\n1 4.0 6.0 SUPPORT\n2 1.0 2.0\n"
        "MEMB INCI\n1 1 2\n"
        "MEMBER PROPERTIES\n1 IY 1.0e-3 IX 2.0e-3\n"
        "JOINT LOADS\n2 FORCE Z -15.0\n"
        "SOLVE\n");
    CHECK(stress_solve(inc) == 0);
    CHECK(approx(stress_model_get_reactions(inc)[0], 15.0, 1e-6));
    CHECK(approx(stress_model_get_reactions(inc)[1], -60.0, 1e-6));
    CHECK(approx(stress_model_get_reactions(inc)[2], 45.0, 1e-6));
    // Local Fz1 = -15 (since R[2][2] = -1), Mx1 = 0, My1 = +75 (since R[1][0..1] = (-0.8, 0.6))
    mf = stress_model_get_member_forces(inc);
    CHECK(approx(mf[0], -15.0, 1e-6));
    CHECK(approx(mf[1], 0.0, 1e-6));
    CHECK(approx(mf[2], 75.0, 1e-6));
    stress_free(inc);
}

static void test_per_member_constants_and_ranges(void) {
    // 1. CONSTANTS before MEMB INCI with THRU, single ID, ALL BUT, and POISSON/G overrides
    StressModel* m = load_from_string(
        "TYPE PLANE GRID\n"
        "CONSTANTS\n"
        "E 1.0e7 1 THRU 2\n"
        "E 2.0e7 3\n"
        "POISSON 0.25 ALL BUT 3\n"
        "G 9.0e6 3\n"
        "JOINT COOR\n"
        "1 0.0 0.0 SUPPORT\n"
        "2 2.0 0.0\n"
        "3 4.0 0.0\n"
        "4 6.0 0.0\n"
        "MEMB INCI\n"
        "1 1 2\n"
        "2 2 3\n"
        "3 3 4\n"
        "MEMBER PROPERTIES\n"
        "1 THRU 3 IY 1.0e-3 IX 1.0e-3\n"
        "JOINT LOADS\n"
        "4 FORCE Z -10.0\n"
        "SOLVE\n");
    const Member* m0 = stress_model_get_member(m, 0);
    const Member* m1 = stress_model_get_member(m, 1);
    const Member* m2 = stress_model_get_member(m, 2);
    CHECK(approx(stress_member_get_E(m0), 1.0e7, 1e-3));
    CHECK(approx(stress_member_get_G(m0), 1.0e7 / 2.5, 1e-3));
    CHECK(approx(stress_member_get_E(m1), 1.0e7, 1e-3));
    CHECK(approx(stress_member_get_G(m1), 1.0e7 / 2.5, 1e-3));
    CHECK(approx(stress_member_get_E(m2), 2.0e7, 1e-3));
    CHECK(approx(stress_member_get_G(m2), 9.0e6, 1e-3));
    CHECK(stress_solve(m) == 0);

    // Exact tip deflection of 3-segment cantilever:
    // Segment 1 (x=0..2, E1=1e7), Segment 2 (x=2..4, E1=1e7), Segment 3 (x=4..6, E3=2e7)
    // w_tip = P/(3*I) * ( (6^3 - 4^3)/E1 + (4^3 - 2^3)... wait: int_0^6 (6-x)^2 / (E(x)*I) dx )
    // int_0^4 (6-x)^2 dx = (6^3 - 2^3)/3 = 208/3; int_4^6 (6-x)^2 dx = 2^3/3 = 8/3.
    double expected_w4 = -10.0 * ((208.0 / 3.0) / (1.0e7 * 1.0e-3) + (8.0 / 3.0) / (2.0e7 * 1.0e-3));
    CHECK(approx(stress_model_get_displacements(m)[9], expected_w4, 1e-9));

    // Programmatic per-member override invalidates results and updates stiffness
    CHECK(stress_model_set_member_E(m, 2, 1.0e7) == 0);
    CHECK(stress_model_get_displacements(m) == NULL);
    CHECK(stress_model_set_member_G(m, 2, 4.0e6) == 0);
    CHECK(approx(stress_member_get_E(stress_model_get_member(m, 2)), 1.0e7, 1e-3));
    CHECK(approx(stress_member_get_G(stress_model_get_member(m, 2)), 4.0e6, 1e-3));
    CHECK(stress_solve(m) == 0);
    double expected_uniform_w4 = -10.0 * 216.0 / (3.0 * 1.0e7 * 1.0e-3);
    CHECK(approx(stress_model_get_displacements(m)[9], expected_uniform_w4, 1e-9));

    // Invalid per-member mutator arguments
    CHECK(stress_model_set_member_E(m, -1, 1.0e7) == -1);
    CHECK(stress_model_get_last_error(m) == STRESS_ERR_INVALID_ARG);
    CHECK(stress_model_set_member_E(m, 0, -5.0) == -1);
    CHECK(stress_model_get_last_error(m) == STRESS_ERR_MATERIAL);
    CHECK(stress_model_set_member_G(m, 0, -1.0) == -1);
    CHECK(stress_model_get_last_error(m) == STRESS_ERR_MATERIAL);
    stress_free(m);

    // 2. Uncovered member in range CONSTANTS must fail with STRESS_ERR_MATERIAL
    StressModel* uncov = load_from_string(
        "TYPE PLANE GRID\n"
        "CONSTANTS E 2.0e7 1\n"
        "JOINT COOR\n1 0.0 0.0 SUPPORT\n2 2.0 0.0\n3 4.0 0.0\n"
        "MEMB INCI\n1 1 2\n2 2 3\n"
        "MEMBER PROPERTIES\n1 THRU 2 IY 1.0e-3 IX 1.0e-3\n"
        "SOLVE\n");
    CHECK(stress_solve(uncov) == -1);
    CHECK(stress_model_get_last_error(uncov) == STRESS_ERR_MATERIAL);
    stress_free(uncov);

    // 3. Invalid range syntax in CONSTANTS
    const char* bad_const[] = {
        "CONSTANTS E 2.0e7 3 THRU 1\n",
        "CONSTANTS E 2.0e7 1 THRU\n",
        "CONSTANTS E 2.0e7 ALL BUT\n"
    };
    for (size_t i = 0; i < sizeof(bad_const) / sizeof(bad_const[0]); i++) {
        StressModel* bc = stress_create();
        CHECK(stress_load_buffer(bc, bad_const[i], strlen(bad_const[i])) == -1);
        CHECK(stress_model_get_last_error(bc) == STRESS_ERR_SYNTAX);
        stress_free(bc);
    }
}

static void test_report_zero_noise_thresholding(void) {
    CHECK(stress_snap_zero(0.005, 2) == 0.0);
    CHECK(stress_snap_zero(-0.005, 2) == 0.0);
    CHECK(!signbit(stress_snap_zero(-0.005, 2)));
    CHECK(!signbit(stress_snap_zero(-0.0, 2)));
    CHECK(!signbit(stress_snap_zero(-0.0, -1)));
    CHECK(stress_snap_zero(0.0051, 2) == 0.0051);
    CHECK(stress_snap_zero(-0.0051, 2) == -0.0051);
    CHECK(stress_snap_zero(-5e-7, 6) == 0.0);
    CHECK(!signbit(stress_snap_zero(-5e-7, 6)));
    CHECK(isnan(stress_snap_zero(NAN, 2)));
    CHECK(isinf(stress_snap_zero(INFINITY, 2)));

#ifdef STRESS_CLI_PATH
    char dat_path[256], out_path[256], cmd[768];
    create_unique_temp_dat(dat_path, sizeof(dat_path),
                           "TYPE PLANE GRID\nCONSTANTS E 2.0e7\n"
                           "JOINT COOR\n1 0.0 0.0 SUPPORT\n2 4.0 0.0\n"
                           "MEMB INCI\n1 1 2\n"
                           "MEMBER PROPERTIES\n1 AZ 1.0 IY 1.0e-3 IX 1.0e-3\n"
                           "JOINT LOADS\n2 FORCE Z -10.0\nSOLVE\n");
    create_unique_temp_dat(out_path, sizeof(out_path), "");
    snprintf(cmd, sizeof(cmd), "\"%s\" \"%s\" >\"%s\"",
             STRESS_CLI_PATH, dat_path, out_path);
    CHECK(system(cmd) == 0);
    FILE* f = fopen(out_path, "r");
    CHECK(f != NULL);
    char out_buf[4096];
    size_t nread = fread(out_buf, 1, sizeof(out_buf) - 1, f);
    out_buf[nread] = '\0';
    fclose(f);
    remove(dat_path);
    remove(out_path);
    CHECK(strstr(out_buf, "-0.00") == NULL);
    CHECK(strstr(out_buf, "-0.000000") == NULL);
#endif
}

static void test_plane_truss_xy_xz_yz(void) {
    // 2-bar pin-jointed truss in XY: joint 1 (0,0) & 3 (0,3) pinned; joint 2 (4,0) loaded FY -12
    // Bar 1: L=4, horizontal; Bar 2: L=5, (4,0)->(0,3). F2 = 12 * 5 / 3 = +20 (tension -> Fx1=-20, Fx2=+20),
    // F1 = -16 (compression -> Fx1=+16, Fx2=-16). Even with non-zero IZ, truss ignores bending.
    StressModel* xy = load_from_string(
        "TYPE PLANE TRUSS XY\nCONSTANTS E 2.0e7\n"
        "JOINT COOR\n1 0.0 0.0 SUPPORT\n2 4.0 0.0\n3 0.0 3.0 SUPPORT\n"
        "MEMB INCI\n1 1 2\n2 2 3\n"
        "MEMBER PROPERTIES\n1 THRU 2 AX 0.01 IZ 1.0\n"
        "JOINT LOADS\n2 FORCE Y -12.0\n"
        "SOLVE\n");
    CHECK(stress_solve(xy) == 0);
    const double* d6 = stress_model_get_displacements_6(xy);
    const double* r6 = stress_model_get_reactions_6(xy);
    const double* mf12 = stress_model_get_member_forces_12(xy);
    CHECK(approx(d6[6 + 0], -16.0 * 4.0 / (2.0e7 * 0.01), 1e-10));
    CHECK(approx(r6[0], 16.0, 1e-6));
    CHECK(approx(r6[1], 0.0, 1e-6));
    CHECK(approx(r6[12 + 0], -16.0, 1e-6));
    CHECK(approx(r6[12 + 1], 12.0, 1e-6));
    CHECK(approx(mf12[0], 16.0, 1e-6));
    CHECK(approx(mf12[6], -16.0, 1e-6));
    CHECK(approx(mf12[12 + 0], -20.0, 1e-6));
    CHECK(approx(mf12[12 + 6], 20.0, 1e-6));
    CHECK(approx(mf12[12 + 1], 0.0, 1e-8));
    CHECK(approx(mf12[12 + 5], 0.0, 1e-8));
    stress_free(xy);

    // Same 2-bar truss in XZ plane with 2D coordinates auto-mapped to (X, Z)
    StressModel* xz = load_from_string(
        "TYPE PLANE TRUSS XZ\nCONSTANTS E 2.0e7\n"
        "JOINT COOR\n1 0.0 0.0 SUPPORT\n2 4.0 0.0\n3 0.0 3.0 SUPPORT\n"
        "MEMB INCI\n1 1 2\n2 2 3\n"
        "MEMBER PROPERTIES\n1 THRU 2 AX 0.01\n"
        "JOINT LOADS\n2 FORCE Z -12.0\n"
        "SOLVE\n");
    CHECK(stress_solve(xz) == 0);
    r6 = stress_model_get_reactions_6(xz);
    CHECK(approx(r6[0], 16.0, 1e-6));
    CHECK(approx(r6[12 + 0], -16.0, 1e-6));
    CHECK(approx(r6[12 + 2], 12.0, 1e-6));
    stress_free(xz);

    // Same 2-bar truss in YZ plane with 2D coordinates auto-mapped to (Y, Z)
    StressModel* yz = load_from_string(
        "TYPE PLANE TRUSS\nPLANE YZ\nCONSTANTS E 2.0e7\n"
        "JOINT COOR\n1 0.0 0.0 SUPPORT\n2 4.0 0.0\n3 0.0 3.0 SUPPORT\n"
        "MEMB INCI\n1 1 2\n2 2 3\n"
        "MEMBER PROPERTIES\n1 THRU 2 AX 0.01\n"
        "JOINT LOADS\n2 FORCE Z -12.0\n"
        "SOLVE\n");
    CHECK(stress_solve(yz) == 0);
    r6 = stress_model_get_reactions_6(yz);
    CHECK(approx(r6[1], 16.0, 1e-6));
    CHECK(approx(r6[12 + 1], -16.0, 1e-6));
    CHECK(approx(r6[12 + 2], 12.0, 1e-6));
    stress_free(yz);
}

static void test_plane_frame_xy_xz_yz(void) {
    // 1. PLANE FRAME XY cantilever with axial + uniform transverse load
    StressModel* xy = load_from_string(
        "TYPE PLANE FRAME\nCONSTANTS E 2.0e7 POISSON 0.25\n"
        "JOINT COOR\n1 0.0 0.0 SUPPORT\n2 4.0 0.0\n"
        "MEMB INCI\n1 1 2\n"
        "MEMBER PROPERTIES\n1 AX 0.1 AY 0.0 IZ 1.0e-3\n"
        "JOINT LOADS\n2 FORCE X 20.0\n"
        "MEMBER LOADS\n1 FORCE Y UNIFORM -3.0\n"
        "SOLVE\n");
    CHECK(stress_solve(xy) == 0);
    const double* d6 = stress_model_get_displacements_6(xy);
    const double* r6 = stress_model_get_reactions_6(xy);
    double expected_u = 20.0 * 4.0 / (2.0e7 * 0.1);
    double expected_v = -3.0 * pow(4.0, 4) / (8.0 * 2.0e7 * 1.0e-3);
    double expected_rz = -3.0 * pow(4.0, 3) / (6.0 * 2.0e7 * 1.0e-3);
    CHECK(approx(d6[6 + 0], expected_u, 1e-10));
    CHECK(approx(d6[6 + 1], expected_v, 1e-9));
    CHECK(approx(d6[6 + 5], expected_rz, 1e-9));
    CHECK(approx(r6[0], -20.0, 1e-6));
    CHECK(approx(r6[1], 12.0, 1e-6));
    CHECK(approx(r6[5], 24.0, 1e-6));
    stress_free(xy);

    // 2. PLANE FRAME XZ (DOFs uX, uZ, rY) with cantilever along X loaded in -Z
    StressModel* xz = load_from_string(
        "TYPE PLANE FRAME XZ\nCONSTANTS E 2.0e7 POISSON 0.25\n"
        "JOINT COOR\n1 0.0 0.0 SUPPORT\n2 4.0 0.0\n"
        "MEMB INCI\n1 1 2\n"
        "MEMBER PROPERTIES\n1 AX 0.1 IY 1.0e-3\n"
        "JOINT LOADS\n2 FORCE Z -10.0\n"
        "SOLVE\n");
    CHECK(stress_solve(xz) == 0);
    d6 = stress_model_get_displacements_6(xz);
    r6 = stress_model_get_reactions_6(xz);
    CHECK(approx(d6[6 + 2], -10.0 * 64.0 / (3.0 * 2.0e7 * 1.0e-3), 1e-9));
    CHECK(approx(r6[2], 10.0, 1e-6));
    CHECK(approx(r6[4], -40.0, 1e-6));
    stress_free(xz);

    // 3. PLANE FRAME YZ (DOFs uY, uZ, rX) with cantilever along Y loaded in -Z
    //    For vertical member along +Y (beta=0), local y aligns with -X, so bending in YZ uses IY
    StressModel* yz = load_from_string(
        "TYPE PLANE FRAME YZ\nCONSTANTS E 2.0e7 POISSON 0.25\n"
        "JOINT COOR\n1 0.0 0.0 SUPPORT\n2 4.0 0.0\n"
        "MEMB INCI\n1 1 2\n"
        "MEMBER PROPERTIES\n1 AX 0.1 IY 1.0e-3\n"
        "JOINT LOADS\n2 FORCE Z -10.0\n"
        "SOLVE\n");
    CHECK(stress_solve(yz) == 0);
    d6 = stress_model_get_displacements_6(yz);
    r6 = stress_model_get_reactions_6(yz);
    CHECK(approx(d6[6 + 2], -10.0 * 64.0 / (3.0 * 2.0e7 * 1.0e-3), 1e-9));
    CHECK(approx(r6[2], 10.0, 1e-6));
    CHECK(approx(r6[3], 40.0, 1e-6));
    stress_free(yz);
}

static void test_plane_grid_xz_and_yz(void) {
    // PLANE GRID XZ (DOFs uY, rX, rZ): cantilever along X loaded by FORCE Y -10
    StressModel* xz = load_from_string(
        "TYPE PLANE GRID XZ\nCONSTANTS E 2.0e7 POISSON 0.25\n"
        "JOINT COOR\n1 0.0 0.0 SUPPORT\n2 4.0 0.0\n"
        "MEMB INCI\n1 1 2\n"
        "MEMBER PROPERTIES\n1 IZ 1.0e-3 IX 1.0e-3\n"
        "JOINT LOADS\n2 FORCE Y -10.0\n"
        "SOLVE\n");
    CHECK(stress_solve(xz) == 0);
    const double* d6 = stress_model_get_displacements_6(xz);
    const double* r6 = stress_model_get_reactions_6(xz);
    CHECK(approx(d6[6 + 1], -10.0 * 64.0 / (3.0 * 2.0e7 * 1.0e-3), 1e-9));
    CHECK(approx(r6[1], 10.0, 1e-6));
    CHECK(approx(r6[5], 40.0, 1e-6));
    stress_free(xz);

    // PLANE GRID YZ (DOFs uX, rY, rZ): cantilever along Y loaded by FORCE X -10
    // For vertical member along +Y (beta=0), local z aligns with +Z, so bending in X uses IZ
    StressModel* yz = load_from_string(
        "TYPE PLANE GRID YZ\nCONSTANTS E 2.0e7 POISSON 0.25\n"
        "JOINT COOR\n1 0.0 0.0 SUPPORT\n2 4.0 0.0\n"
        "MEMB INCI\n1 1 2\n"
        "MEMBER PROPERTIES\n1 IZ 1.0e-3 IX 1.0e-3\n"
        "JOINT LOADS\n2 FORCE X -10.0\n"
        "SOLVE\n");
    CHECK(stress_solve(yz) == 0);
    d6 = stress_model_get_displacements_6(yz);
    r6 = stress_model_get_reactions_6(yz);
    CHECK(approx(d6[6 + 0], -10.0 * 64.0 / (3.0 * 2.0e7 * 1.0e-3), 1e-9));
    CHECK(approx(r6[0], 10.0, 1e-6));
    CHECK(approx(r6[5], -40.0, 1e-6));
    stress_free(yz);
}

static void test_space_truss_3d_tripod(void) {
    // 3D orthogonal tripod meeting at apex joint 4 (3, 4, 5):
    // Member 1: (0,4,5)->(3,4,5) along +X (L=3)
    // Member 2: (3,0,5)->(3,4,5) along +Y (L=4)
    // Member 3: (3,4,0)->(3,4,5) along +Z (L=5)
    // Load at apex 4: FX=6, FY=-12, FZ=15 -> displacements uX = 6*3/(E*A), uY = -12*4/(E*A), uZ = 15*5/(E*A)
    StressModel* m = load_from_string(
        "TYPE SPACE TRUSS\nCONSTANTS E 1.0e7\n"
        "JOINT COOR\n"
        "1 0.0 4.0 5.0 SUPPORT\n"
        "2 3.0 0.0 5.0 SUPPORT\n"
        "3 3.0 4.0 0.0 SUPPORT\n"
        "4 3.0 4.0 5.0\n"
        "MEMB INCI\n"
        "1 1 4\n2 2 4\n3 3 4\n"
        "MEMBER PROPERTIES\n1 THRU 3 AX 0.01\n"
        "JOINT LOADS\n4 FORCE X 6.0\n4 FORCE Y -12.0\n4 FORCE Z 15.0\n"
        "SOLVE\n");
    CHECK(stress_solve(m) == 0);
    const double* d6 = stress_model_get_displacements_6(m);
    const double* r6 = stress_model_get_reactions_6(m);
    const double* mf12 = stress_model_get_member_forces_12(m);
    CHECK(approx(d6[18 + 0], 6.0 * 3.0 / (1.0e7 * 0.01), 1e-10));
    CHECK(approx(d6[18 + 1], -12.0 * 4.0 / (1.0e7 * 0.01), 1e-10));
    CHECK(approx(d6[18 + 2], 15.0 * 5.0 / (1.0e7 * 0.01), 1e-10));
    CHECK(approx(r6[0], -6.0, 1e-6));
    CHECK(approx(r6[6 + 1], 12.0, 1e-6));
    CHECK(approx(r6[12 + 2], -15.0, 1e-6));
    CHECK(approx(mf12[0], -6.0, 1e-6));
    CHECK(approx(mf12[12 + 0], 12.0, 1e-6));
    CHECK(approx(mf12[24 + 0], -15.0, 1e-6));
    stress_free(m);
}

static void test_space_frame_3d_and_beta_roll(void) {
    // 1. Vertical column (0,0,0)->(0,3,0) + horizontal beam (0,3,0)->(4,3,0)
    //    with rectangular section IZ = 1e-3, IY = 4e-3. Compare BETA 0 vs BETA 90 on beam.
    const char* tmpl =
        "TYPE SPACE FRAME\nCONSTANTS E 2.0e7 POISSON 0.25\n"
        "JOINT COOR\n1 0.0 0.0 0.0 SUPPORT\n2 0.0 3.0 0.0\n3 4.0 3.0 0.0\n"
        "MEMB INCI\n1 1 2\n2 2 3 BETA %.1f\n"
        "MEMBER PROPERTIES\n1 THRU 2 AX 0.1 IX 1.0e-3 IY 4.0e-3 IZ 1.0e-3\n"
        "JOINT LOADS\n3 FORCE Z -10.0\n"
        "SOLVE\n";
    char buf0[512], buf90[512];
    snprintf(buf0, sizeof(buf0), tmpl, 0.0);
    snprintf(buf90, sizeof(buf90), tmpl, 90.0);

    StressModel* m0 = load_from_string(buf0);
    StressModel* m90 = load_from_string(buf90);
    CHECK(stress_solve(m0) == 0);
    CHECK(stress_solve(m90) == 0);

    const double* d0 = stress_model_get_displacements_6(m0);
    const double* d90 = stress_model_get_displacements_6(m90);
    const double* r0 = stress_model_get_reactions_6(m0);
    // Support 1 equilibrium: FZ = +10, MX = +30, MY = -40
    CHECK(approx(r0[2], 10.0, 1e-6));
    CHECK(approx(r0[3], 30.0, 1e-6));
    CHECK(approx(r0[4], -40.0, 1e-6));

    // At BETA 0, Z-bending of beam uses IY=4e-3; at BETA 90, Z-bending uses IZ=1e-3 (4x more flexible)
    double w_diff = fabs(d90[12 + 2]) - fabs(d0[12 + 2]);
    double expected_diff = 10.0 * 64.0 / (3.0 * 2.0e7) * (1.0 / 1.0e-3 - 1.0 / 4.0e-3);
    CHECK(approx(w_diff, expected_diff, 1e-9));

    stress_free(m0);
    stress_free(m90);
}

static void test_symmetry_and_elastic_support_springs(void) {
    // 1. SYMMETRY reflection in .DAT + C API stress_model_mirror_joint
    StressModel* m = load_from_string(
        "TYPE PLANE FRAME XY\nCONSTANTS E 2.0e7 POISSON 0.25\n"
        "SYMMETRY X 5.0\n"
        "JOINT COOR\n"
        "1 0.0 0.0 SUPPORT\n"
        "2 0.0 4.0\n"
        "3 SYMMETRY 2\n"
        "4 SYMMETRY X 5.0 1 SUPPORT\n"
        "MEMB INCI\n1 1 2\n2 2 3\n3 3 4\n"
        "MEMBER PROPERTIES\n1 THRU 3 AX 0.1 IZ 1.0e-3\n"
        "JOINT LOADS\n2 FORCE Y -10.0\n3 FORCE Y -10.0\n"
        "SOLVE\n");
    CHECK(stress_model_get_num_joints(m) == 4);
    CHECK(approx(stress_joint_get_x(stress_model_get_joint(m, 2)), 10.0, 1e-9));
    CHECK(approx(stress_joint_get_x(stress_model_get_joint(m, 3)), 10.0, 1e-9));
    CHECK(stress_solve(m) == 0);
    const double* r6 = stress_model_get_reactions_6(m);
    CHECK(approx(r6[1], 10.0, 1e-6));
    CHECK(approx(r6[18 + 1], 10.0, 1e-6));
    CHECK(stress_model_mirror_joint(m, 5, 2, 'Y', 0.0) == 0);
    CHECK(approx(stress_joint_get_y(stress_model_get_joint(m, 4)), -4.0, 1e-9));
    stress_free(m);

    // 2. Elastic support springs via JOINT SPRINGS and C API
    StressModel* sp = load_from_string(
        "TYPE PLANE GRID XY\nCONSTANTS E 2.0e7 POISSON 0.25\n"
        "JOINT COOR\n1 0.0 0.0 SUPPORT\n2 4.0 0.0 SUPPORT\n"
        "MEMB INCI\n1 1 2\n"
        "MEMBER PROPERTIES\n1 IY 1.0e-3 IX 1.0e-3\n"
        "JOINT RELEASES\n2 MOMENT X\n2 MOMENT Y\n"
        "JOINT SPRINGS\n2 FORCE Z 1.0e4\n"
        "JOINT LOADS\n2 FORCE Z -10.0\n"
        "SOLVE\n");
    CHECK(stress_solve(sp) == 0);
    const double* sd6 = stress_model_get_displacements_6(sp);
    const double* sr6 = stress_model_get_reactions_6(sp);
    double k_beam = 3.0 * 2.0e7 * 1.0e-3 / 64.0;
    double k_spring = 1.0e4;
    double expected_w2 = -10.0 / (k_beam + k_spring);
    CHECK(approx(sd6[6 + 2], expected_w2, 1e-10));
    CHECK(approx(sr6[6 + 2], -k_spring * expected_w2, 1e-6));
    CHECK(approx(sr6[2] + sr6[6 + 2], 10.0, 1e-6));
    stress_free(sp);
}

static void test_member_end_releases_condensation(void) {
    // 1. Propped cantilever (both ends fixed, member end 2 released MOMENT Z)
    //    under uniform load w = -8.0 over L = 4.0:
    //    V1 = 5*w*L/8 = 20.0, Mz1 = w*L^2/8 = 16.0, V2 = 3*w*L/8 = 12.0, Mz2 = 0.0
    StressModel* pc = load_from_string(
        "TYPE PLANE FRAME XY\nCONSTANTS E 2.0e7 POISSON 0.25\n"
        "JOINT COOR\n1 0.0 0.0 SUPPORT\n2 4.0 0.0 SUPPORT\n"
        "MEMB INCI\n1 1 2\n"
        "MEMBER PROPERTIES\n1 AX 0.1 IZ 1.0e-3\n"
        "JOINT RELEASES\n2 FORCE X\n"
        "MEMBER RELEASES\n1 END MOMENT Z\n"
        "MEMBER LOADS\n1 FORCE Y UNIFORM -8.0\n"
        "SOLVE\n");
    CHECK(strcmp(stress_member_get_start_releases(stress_model_get_member(pc, 0)), "") == 0);
    CHECK(strcmp(stress_member_get_end_releases(stress_model_get_member(pc, 0)), "MZ") == 0);
    CHECK(stress_solve(pc) == 0);
    const double* mf12 = stress_model_get_member_forces_12(pc);
    const double* r6 = stress_model_get_reactions_6(pc);
    CHECK(approx(mf12[1], 20.0, 1e-6));
    CHECK(approx(mf12[5], 16.0, 1e-6));
    CHECK(approx(mf12[7], 12.0, 1e-6));
    CHECK(approx(mf12[11], 0.0, 1e-9));
    CHECK(approx(r6[1], 20.0, 1e-6));
    CHECK(approx(r6[5], 16.0, 1e-6));
    CHECK(approx(r6[6 + 1], 12.0, 1e-6));
    CHECK(approx(r6[6 + 5], 0.0, 1e-6));
    stress_free(pc);

    // 2. Statically determinate 3-hinged portal frame via MEMBER RELEASES at crown
    //    Supports 1 (0,0) and 4 (6,0) pinned (MOMENT Z); column top 2 (0,4), 3 (6,4).
    //    Beam 2 (2->3) has START MOMENT Z? No, put crown joint 5 at (3,4), release end of 2->5.
    StressModel* pf = load_from_string(
        "TYPE PLANE FRAME XY\nCONSTANTS E 2.0e7 POISSON 0.25\n"
        "JOINT COOR\n"
        "1 0.0 0.0 SUPPORT\n2 0.0 4.0\n3 3.0 4.0\n4 6.0 4.0\n5 6.0 0.0 SUPPORT\n"
        "MEMB INCI\n1 1 2\n2 2 3\n3 3 4\n4 4 5\n"
        "MEMBER PROPERTIES\n1 THRU 4 AX 0.1 IZ 1.0e-3\n"
        "JOINT RELEASES\n1 MOMENT Z\n5 MOMENT Z\n"
        "MEMBER RELEASES\n2 END MOMENT Z\n"
        "JOINT LOADS\n3 FORCE Y -20.0\n"
        "SOLVE\n");
    CHECK(stress_solve(pf) == 0);
    mf12 = stress_model_get_member_forces_12(pf);
    r6 = stress_model_get_reactions_6(pf);
    // Crown moment at end of member 2 must be zero; V_1 = V_5 = 10.0; H_1 = -H_5 = 30/4 = 7.5
    CHECK(approx(mf12[1 * 12 + 11], 0.0, 1e-9));
    CHECK(approx(r6[0], 7.5, 1e-5));
    CHECK(approx(r6[1], 10.0, 1e-5));
    CHECK(approx(r6[4 * 6 + 0], -7.5, 1e-5));
    CHECK(approx(r6[4 * 6 + 1], 10.0, 1e-5));

    // Programmatic C API update
    CHECK(stress_model_set_member_releases(pf, 1, "FZ", "MZ") == 0);
    CHECK(strcmp(stress_member_get_start_releases(stress_model_get_member(pf, 1)), "FZ") == 0);
    CHECK(stress_model_set_member_releases(pf, 1, "BOGUS", NULL) == -1);
    CHECK(stress_model_get_last_error(pf) == STRESS_ERR_INVALID_ARG);
    stress_free(pf);

    // 3. Space frame member with BOTH ends released in bending (behaves as pin-ended strut)
    StressModel* sf = load_from_string(
        "TYPE SPACE FRAME\nCONSTANTS E 2.0e7 POISSON 0.25\n"
        "JOINT COOR\n1 0 0 0 SUPPORT\n2 4 0 0 SUPPORT\n3 4 3 0\n"
        "MEMB INCI\n1 1 3\n2 2 3\n"
        "MEMBER PROPERTIES\n1 THRU 2 AX 0.05 IX 1.0e-3 IY 1.0e-3 IZ 1.0e-3\n"
        "MEMBER RELEASES\n1 BOTH MOMENT Y Z\n"
        "JOINT LOADS\n3 FORCE Y -15.0\n"
        "SOLVE\n");
    CHECK(stress_solve(sf) == 0);
    mf12 = stress_model_get_member_forces_12(sf);
    CHECK(approx(mf12[4], 0.0, 1e-9));
    CHECK(approx(mf12[5], 0.0, 1e-9));
    CHECK(approx(mf12[10], 0.0, 1e-9));
    CHECK(approx(mf12[11], 0.0, 1e-9));
    stress_free(sf);

    // 4. Unstable member release (both ends FORCE X released -> zero pivot in condensation)
    StressModel* bad_rel = load_from_string(
        "TYPE PLANE FRAME XY\nCONSTANTS E 2.0e7\n"
        "JOINT COOR\n1 0 0 SUPPORT\n2 4 0\n"
        "MEMB INCI\n1 1 2\n"
        "MEMBER PROPERTIES\n1 AX 0.1 IZ 1.0e-3\n"
        "MEMBER RELEASES\n1 BOTH FORCE X\n"
        "SOLVE\n");
    CHECK(stress_solve(bad_rel) == -1);
    CHECK(stress_model_get_last_error(bad_rel) == STRESS_ERR_SINGULAR);
    stress_free(bad_rel);

    // 5. Global instability at joint due to released mechanism: error message names joint ID
    StressModel* mech = load_from_string(
        "TYPE PLANE FRAME XY\nCONSTANTS E 2.0e7\n"
        "JOINT COOR\n1 0 0 SUPPORT\n2 2 0\n3 4 0 SUPPORT\n"
        "MEMB INCI\n1 1 2\n2 2 3\n"
        "MEMBER PROPERTIES\n1 THRU 2 AX 0.1 IZ 1.0e-3\n"
        "MEMBER RELEASES\n1 END MOMENT Z\n2 START MOMENT Z\n"
        "JOINT LOADS\n2 FORCE Y -5.0\n"
        "SOLVE\n");
    CHECK(stress_solve(mech) == -1);
    CHECK(stress_model_get_last_error(mech) == STRESS_ERR_SINGULAR);
    CHECK(strstr(stress_model_get_last_error_msg(mech), "joint 2") != NULL);
    stress_free(mech);
}

static void test_cuthill_mckee_bandwidth_and_packed_cholesky(void) {
    // Compare 20-joint chain cantilever in natural order (1..20) vs scrambled order (1,20,2,19,...)
    const int N = 20;
    StressModel* nat = stress_create();
    StressModel* scr = stress_create();
    CHECK(nat != NULL && scr != NULL);
    CHECK(stress_model_set_type(nat, "PLANE FRAME") == 0);
    CHECK(stress_model_set_type(scr, "PLANE FRAME") == 0);
    CHECK(stress_model_set_E(nat, 2.0e7) == 0);
    CHECK(stress_model_set_E(scr, 2.0e7) == 0);

    for (int i = 0; i < N; i++) {
        CHECK(stress_model_add_joint(nat, i + 1, (double)i * 1.0, 0.0, i == 0, NULL) == 0);
        int idx_map = (i % 2 == 0) ? (i / 2) : (N - 1 - i / 2);
        CHECK(stress_model_add_joint(scr, idx_map + 1, (double)idx_map * 1.0, 0.0,
                                     idx_map == 0, NULL) == 0);
    }
    for (int i = 1; i < N; i++) {
        CHECK(stress_model_add_member_3d(nat, i, i, i + 1, 0.1, 0.0, 0.0,
                                         1.0e-3, 1.0e-3, 1.0e-3, 0.0) == 0);
        CHECK(stress_model_add_member_3d(scr, i, i, i + 1, 0.1, 0.0, 0.0,
                                         1.0e-3, 1.0e-3, 1.0e-3, 0.0) == 0);
    }
    CHECK(stress_model_add_joint_load_ex(nat, N, 'F', 'Y', -10.0) == 0);
    CHECK(stress_model_add_joint_load_ex(scr, N, 'F', 'Y', -10.0) == 0);

    CHECK(stress_solve(nat) == 0);
    CHECK(stress_solve(scr) == 0);

    size_t neq_nat = stress_model_get_num_equations(nat);
    size_t bw_nat = stress_model_get_half_bandwidth(nat);
    size_t sz_nat = stress_model_get_banded_size(nat);
    size_t neq_scr = stress_model_get_num_equations(scr);
    size_t bw_scr = stress_model_get_half_bandwidth(scr);
    size_t sz_scr = stress_model_get_banded_size(scr);

    CHECK(neq_nat == (size_t)((N - 1) * 3));
    CHECK(neq_scr == neq_nat);
    CHECK(bw_nat == 6);
    CHECK(bw_scr == bw_nat);
    CHECK(sz_nat == neq_nat * bw_nat - (bw_nat * (bw_nat - 1)) / 2);
    CHECK(sz_scr == sz_nat);

    const double* d_nat = stress_model_get_displacements_6(nat);
    const double* d_scr = stress_model_get_displacements_6(scr);
    for (int i = 0; i < N; i++) {
        int jid = stress_joint_get_id(stress_model_get_joint(scr, i));
        int nat_idx = jid - 1;
        for (int c = 0; c < 6; c++) {
            CHECK(approx(d_scr[i * 6 + c], d_nat[nat_idx * 6 + c], 1e-11));
        }
    }
    stress_free(nat);
    stress_free(scr);
}

static void test_multiple_load_cases_and_combine(void) {
    const char* dat =
        "TYPE PLANE FRAME XY\n"
        "CONSTANTS E 2.0e7\n"
        "JOINT COOR\n"
        "1 0 0 SUPPORT\n"
        "2 4 0\n"
        "MEMB INCI\n"
        "1 1 2\n"
        "MEMBER PROPERTIES\n"
        "1 AX 0.1 IZ 1.0e-3\n"
        "LOADING DEAD\n"
        "JOINT LOADS\n"
        "2 FORCE Y -10.0\n"
        "LOADING LIVE\n"
        "JOINT LOADS\n"
        "2 FORCE X 20.0 FORCE Y -5.0\n"
        "LOADING COMBINATION 1.2D+1.6L\n"
        "1 1.2 2 1.6\n"
        "SOLVE\n";
    StressModel* m = load_from_string(dat);
    CHECK(m != NULL);
    CHECK(stress_solve(m) == 0);
    CHECK(stress_model_get_num_load_cases(m) == 3);
    CHECK(strcmp(stress_model_get_load_case_title(m, 0), "DEAD") == 0);
    CHECK(strcmp(stress_model_get_load_case_title(m, 1), "LIVE") == 0);
    CHECK(strcmp(stress_model_get_load_case_title(m, 2), "1.2D+1.6L") == 0);
    CHECK(stress_model_is_load_case_combination(m, 0) == 0);
    CHECK(stress_model_is_load_case_combination(m, 2) == 1);

    const double* d0 = stress_model_get_case_displacements_6(m, 0);
    const double* d1 = stress_model_get_case_displacements_6(m, 1);
    const double* d2 = stress_model_get_case_displacements_6(m, 2);
    const double* r0 = stress_model_get_case_reactions_6(m, 0);
    const double* r1 = stress_model_get_case_reactions_6(m, 1);
    const double* r2 = stress_model_get_case_reactions_6(m, 2);
    const double* mf2 = stress_model_get_case_member_forces_12(m, 2);
    CHECK(d0 && d1 && d2 && r0 && r1 && r2 && mf2);

    /* Cantilever L=4, E=2e7, IZ=1e-3: EI = 2e4 */
    double uy0 = -10.0 * 64.0 / (3.0 * 2.0e4);
    CHECK(approx(d0[6 + 1], uy0, 1e-10));
    for (int k = 0; k < 12; k++) {
        CHECK(approx(d2[k], 1.2 * d0[k] + 1.6 * d1[k], 1e-10));
        CHECK(approx(r2[k], 1.2 * r0[k] + 1.6 * r1[k], 1e-10));
    }
    CHECK(approx(r2[0], -32.0, 1e-9));
    CHECK(approx(r2[1], 20.0, 1e-9));
    CHECK(approx(mf2[5], 80.0, 1e-9));

    /* C API load case + combination check */
    CHECK(stress_model_add_load_case(m, "WIND") == 0);
    CHECK(stress_model_add_joint_load_ex(m, 2, 'F', 'Y', -2.0) == 0);
    size_t idxs[2] = {0, 3};
    double facs[2] = {1.0, 0.5};
    CHECK(stress_model_add_load_combination(m, "D+0.5W", idxs, facs, 2) == 0);
    CHECK(stress_solve(m) == 0);
    const double* d4 = stress_model_get_case_displacements_6(m, 4);
    CHECK(approx(d4[6 + 1], 1.1 * uy0, 1e-10));
    stress_free(m);
}

static void test_prescribed_support_displacements(void) {
    const char* dat =
        "TYPE PLANE FRAME XY\n"
        "CONSTANTS E 2.0e7\n"
        "JOINT COOR\n"
        "1 0 0 SUPPORT\n"
        "2 4 0 SUPPORT\n"
        "MEMB INCI\n"
        "1 1 2\n"
        "MEMBER PROPERTIES\n"
        "1 AX 0.1 IZ 1.0e-3\n"
        "JOINT DISPLACEMENTS\n"
        "2 FORCE Y -0.01\n"
        "SOLVE\n";
    StressModel* m = load_from_string(dat);
    CHECK(m != NULL);
    CHECK(stress_solve(m) == 0);

    const double* d6 = stress_model_get_displacements_6(m);
    const double* r6 = stress_model_get_reactions_6(m);
    const double* mf = stress_model_get_member_forces_12(m);
    CHECK(approx(d6[6 + 1], -0.01, 1e-12));

    /* Fixed-fixed beam L=4, EI=2e4, delta=-0.01 at end 2:
       V1 = 12*EI*(-delta)/L^3 = 12*2e4*0.01/64 = +37.5, V2 = -37.5
       M1 = M2 = 6*EI*(-delta)/L^2 = 6*2e4*0.01/16 = +75.0 */
    CHECK(approx(r6[1], 37.5, 1e-9));
    CHECK(approx(r6[5], 75.0, 1e-9));
    CHECK(approx(r6[6 + 1], -37.5, 1e-9));
    CHECK(approx(r6[6 + 5], 75.0, 1e-9));
    CHECK(approx(mf[1], 37.5, 1e-9));
    CHECK(approx(mf[5], 75.0, 1e-9));
    stress_free(m);
}

static void test_all_seven_member_load_types(void) {
    /* 1. Thermal + Shrinkage on fixed-free axial bar (L=5, E=2e7, AX=0.01, CTE=1.2e-5) */
    {
        const char* dat =
            "TYPE PLANE TRUSS XY\n"
            "CONSTANTS E 2.0e7 CTE 1.2e-5\n"
            "JOINT COOR\n"
            "1 0 0 SUPPORT\n"
            "2 5 0 SUPPORT\n"
            "JOINT RELEASES\n"
            "2 FORCE X\n"
            "MEMB INCI\n"
            "1 1 2\n"
            "MEMBER PROPERTIES\n"
            "1 AX 0.01\n"
            "LOADING TEMP\n"
            "MEMBER LOADS\n"
            "1 TEMPERATURE 50.0\n"
            "LOADING SHRINK\n"
            "MEMBER LOADS\n"
            "1 SHRINKAGE 0.001\n"
            "SOLVE\n";
        StressModel* m = load_from_string(dat);
        CHECK(m && stress_solve(m) == 0);
        const double* dt = stress_model_get_case_displacements_6(m, 0);
        const double* ds = stress_model_get_case_displacements_6(m, 1);
        CHECK(approx(dt[6 + 0], 1.2e-5 * 50.0 * 5.0, 1e-12));
        CHECK(approx(ds[6 + 0], -0.001 * 5.0, 1e-12));
        stress_free(m);
    }

    /* 2. Concentrated moment, inclined force, distortions, selfweight, global projected */
    {
        StressModel* m = stress_create();
        CHECK(m != NULL);
        CHECK(stress_model_set_type(m, "PLANE FRAME") == 0);
        CHECK(stress_model_set_plane(m, "XY") == 0);
        CHECK(stress_model_set_E(m, 2.0e7) == 0);
        CHECK(stress_model_set_density(m, 25.0) == 0);
        CHECK(stress_model_add_joint(m, 1, 0.0, 0.0, 1, NULL) == 0);
        CHECK(stress_model_add_joint(m, 2, 4.0, 0.0, 1, NULL) == 0);
        CHECK(stress_model_add_member_3d(m, 1, 1, 2, 0.1, 0.0, 0.0, 0.0, 0.0, 1.0e-3, 0.0) == 0);

        /* Case 0: Concentrated moment Mz=12 at midspan */
        CHECK(stress_model_add_member_moment_load(m, 1, 'Z', 12.0, 2.0) == 0);

        /* Case 1: Inclined concentrated load P=10 at angle 30 deg at midspan */
        CHECK(stress_model_add_load_case(m, "INCLINED") == 0);
        double iv[4] = {10.0, 2.0, 0.0, 0.0};
        CHECK(stress_model_add_member_load_inclined(m, 1, 'Y', 'C', iv, 30.0) == 0);

        /* Case 2: Selfweight Y factor 1.0 -> q = -25 * 0.1 = -2.5/m -> R1y = R2y = +5.0 */
        CHECK(stress_model_add_load_case(m, "SELFWT") == 0);
        CHECK(stress_model_add_member_selfweight(m, 1, 'Y', 1.0) == 0);

        /* Case 3: Member distortion (end 2 dy = -0.01) */
        CHECK(stress_model_add_load_case(m, "DISTORT") == 0);
        double dist[12] = {0};
        dist[7] = -0.01;
        CHECK(stress_model_add_member_distortion(m, 1, dist) == 0);

        /* Case 4: Global Y uniform -10 on horizontal member -> total R1y+R2y = 40 */
        CHECK(stress_model_add_load_case(m, "GLOBAL") == 0);
        double gv[4] = {-10.0, 0.0, 0.0, 0.0};
        CHECK(stress_model_add_member_global_load(m, 1, 'Y', 'U', gv) == 0);

        CHECK(stress_solve(m) == 0);

        const double* r0 = stress_model_get_case_reactions_6(m, 0);
        CHECK(approx(r0[1], 4.5, 1e-9));
        CHECK(approx(r0[5], 3.0, 1e-9));
        CHECK(approx(r0[6 + 1], -4.5, 1e-9));
        CHECK(approx(r0[6 + 5], 3.0, 1e-9));

        const double* r1 = stress_model_get_case_reactions_6(m, 1);
        CHECK(approx(r1[0], -10.0 * cos(acos(-1.0) / 6.0) * 0.5, 1e-9));
        CHECK(approx(r1[1], -10.0 * sin(acos(-1.0) / 6.0) * 0.5, 1e-9));

        const double* r2 = stress_model_get_case_reactions_6(m, 2);
        CHECK(approx(r2[1], 5.0, 1e-9));
        CHECK(approx(r2[6 + 1], 5.0, 1e-9));

        const double* r3 = stress_model_get_case_reactions_6(m, 3);
        CHECK(approx(r3[1], 37.5, 1e-9));
        CHECK(approx(r3[5], 75.0, 1e-9));

        const double* r4 = stress_model_get_case_reactions_6(m, 4);
        CHECK(approx(r4[1] + r4[6 + 1], 40.0, 1e-9));

        stress_free(m);
    }

    /* 3. Inclined member with GLOBAL Y UNIFORM -10.0 -> projected length L_x = 3.0 -> Ry_total = 30.0 */
    {
        const char* dat =
            "TYPE PLANE FRAME XY\n"
            "CONSTANTS E 2.0e7\n"
            "JOINT COOR\n"
            "1 0 0 SUPPORT\n"
            "2 3 4 SUPPORT\n"
            "MEMB INCI\n"
            "1 1 2\n"
            "MEMBER PROPERTIES\n"
            "1 AX 0.1 IZ 1.0e-3\n"
            "MEMBER LOADS\n"
            "1 GLOBAL Y UNIFORM -10.0\n"
            "SOLVE\n";
        StressModel* m = load_from_string(dat);
        CHECK(m && stress_solve(m) == 0);
        const double* r = stress_model_get_reactions_6(m);
        CHECK(approx(r[1] + r[6 + 1], 30.0, 1e-9));
        stress_free(m);
    }
}

static void test_dimensional_unit_conversions(void) {
    /* 1. Exact DOS conversion factors */
    CHECK(approx(stress_convert_value(1.0, 1, 0, STRESS_DIM_L_OVER_F,
                 STRESS_LEN_FEET, STRESS_FORCE_KIPS, STRESS_ANGLE_DEGREES,
                 STRESS_LEN_INCHES, STRESS_FORCE_KIPS, STRESS_ANGLE_DEGREES), 12.0, 1e-12));
    CHECK(approx(stress_convert_value(1.0, 1, 0, STRESS_DIM_L_OVER_F,
                 STRESS_LEN_FEET, STRESS_FORCE_KIPS, STRESS_ANGLE_DEGREES,
                 STRESS_LEN_CM, STRESS_FORCE_KIPS, STRESS_ANGLE_DEGREES), 30.48, 1e-12));
    CHECK(approx(stress_convert_value(1.0, 1, 0, STRESS_DIM_L_OVER_F,
                 STRESS_LEN_FEET, STRESS_FORCE_KIPS, STRESS_ANGLE_DEGREES,
                 STRESS_LEN_METERS, STRESS_FORCE_KIPS, STRESS_ANGLE_DEGREES), 0.3048, 1e-12));
    CHECK(approx(stress_convert_value(1.0, 0, 1, STRESS_DIM_F_OVER_L,
                 STRESS_LEN_INCHES, STRESS_FORCE_KG, STRESS_ANGLE_DEGREES,
                 STRESS_LEN_INCHES, STRESS_FORCE_LBS, STRESS_ANGLE_DEGREES), 2.205, 1e-12));
    CHECK(approx(stress_convert_value(1.0, 0, 1, STRESS_DIM_F_OVER_L,
                 STRESS_LEN_INCHES, STRESS_FORCE_MTONS, STRESS_ANGLE_DEGREES,
                 STRESS_LEN_INCHES, STRESS_FORCE_LBS, STRESS_ANGLE_DEGREES), 2205.0, 1e-12));
    CHECK(approx(stress_convert_value(1.0, 0, 1, STRESS_DIM_F_OVER_L,
                 STRESS_LEN_INCHES, STRESS_FORCE_MTONS, STRESS_ANGLE_DEGREES,
                 STRESS_LEN_INCHES, STRESS_FORCE_TONS, STRESS_ANGLE_DEGREES), 1.1025, 1e-12));
    CHECK(approx(stress_convert_value(1.0, 0, 1, STRESS_DIM_F_OVER_L,
                 STRESS_LEN_INCHES, STRESS_FORCE_KIPS, STRESS_ANGLE_DEGREES,
                 STRESS_LEN_INCHES, STRESS_FORCE_TONS, STRESS_ANGLE_DEGREES), 0.5, 1e-12));
    CHECK(approx(stress_convert_value(100.0, 0, 0, STRESS_DIM_ANGLE,
                 STRESS_LEN_INCHES, STRESS_FORCE_KIPS, STRESS_ANGLE_GRADS,
                 STRESS_LEN_INCHES, STRESS_FORCE_KIPS, STRESS_ANGLE_DEGREES), 90.0, 1e-12));

    /* 2. Physical parity across unit systems + mid-deck UNITS + OUTPUT UNITS */
    /* Cantilever L=10 ft (120 in, 3.048 m), E=29000 ksi, IZ=1000 in^4, P=10 kips */
    const char* dat_in =
        "TYPE PLANE FRAME XY\n"
        "UNITS INCHES KIPS DEGREES\n"
        "CONSTANTS E 29000.0\n"
        "JOINT COOR\n"
        "1 0 0 SUPPORT\n"
        "2 120 0\n"
        "MEMB INCI\n"
        "1 1 2\n"
        "MEMBER PROPERTIES\n"
        "1 AX 20.0 IZ 1000.0\n"
        "JOINT LOADS\n"
        "2 FORCE Y -10.0\n"
        "SOLVE\n";
    const char* dat_mixed =
        "TYPE PLANE FRAME XY\n"
        "UNITS FEET KIPS GRADS\n"
        "JOINT COOR\n"
        "1 0 0 SUPPORT\n"
        "2 10 0\n"
        "MEMB INCI\n"
        "1 1 2 BETA 400\n"
        "INPUT UNITS INCHES KIPS GRADS\n"
        "CONSTANTS E 29000.0\n"
        "MEMBER PROPERTIES\n"
        "1 AX 20.0 IZ 1000.0\n"
        "INPUT UNITS FEET KIPS DEGREES\n"
        "JOINT LOADS\n"
        "2 FORCE Y -10.0\n"
        "OUTPUT UNITS INCHES LBS\n"
        "SOLVE\n";
    StressModel* m1 = load_from_string(dat_in);
    StressModel* m2 = load_from_string(dat_mixed);
    CHECK(m1 && stress_solve(m1) == 0);
    CHECK(m2 && stress_solve(m2) == 0);
    CHECK(stress_model_get_output_length_unit(m2) == STRESS_LEN_INCHES);
    CHECK(stress_model_get_output_force_unit(m2) == STRESS_FORCE_LBS);
    const double* d1 = stress_model_get_displacements_6(m1);
    const double* d2 = stress_model_get_displacements_6(m2);
    const double* r1 = stress_model_get_reactions_6(m1);
    const double* r2 = stress_model_get_reactions_6(m2);
    CHECK(approx(d1[6 + 1], d2[6 + 1], 1e-10));
    CHECK(approx(r1[1] * 1000.0, r2[1], 1e-7));
    CHECK(approx(r1[5] * 1000.0, r2[5], 1e-6));
    stress_free(m1);
    stress_free(m2);
}

static void test_parametric_sections_girder_channel_angle(void) {
    /* Symmetric I-girder: 10x1 top, 20x0.5 web, 10x1 bottom */
    StressSectionProps gp;
    CHECK(stress_section_girder(10.0, 1.0, 20.0, 0.5, 10.0, 1.0, &gp) == 0);
    CHECK(approx(gp.ax, 30.0, 1e-12));
    CHECK(approx(gp.y_bar, 11.0, 1e-12));
    double expected_iz = 2.0 * (10.0 / 12.0 + 10.0 * 10.5 * 10.5) + (0.5 * 8000.0 / 12.0);
    double expected_iy = 2.0 * (1000.0 / 12.0) + (20.0 * 0.125 / 12.0);
    CHECK(approx(gp.iz, expected_iz, 1e-9));
    CHECK(approx(gp.iy, expected_iy, 1e-9));
    CHECK(approx(gp.ix, expected_iz + expected_iy, 1e-9));

    /* Channel: 3x0.5 flanges, 11x0.5 web */
    StressSectionProps cp;
    CHECK(stress_section_channel(3.0, 0.5, 11.0, 0.5, 3.0, 0.5, &cp) == 0);
    CHECK(approx(cp.ax, 8.5, 1e-12));
    CHECK(approx(cp.y_bar, 6.0, 1e-12));
    CHECK(approx(cp.x_bar, (3.0 * 1.5 + 5.5 * 0.25) / 8.5, 1e-12));

    /* Angle L 6 x 4 x 1/2 */
    StressSectionProps ap;
    CHECK(stress_section_angle(6.0, 4.0, 0.5, &ap) == 0);
    CHECK(approx(ap.ax, 4.75, 1e-12));
    CHECK(approx(ap.x_bar, 4.6875 / 4.75, 1e-12));
    CHECK(approx(ap.y_bar, 9.4375 / 4.75, 1e-12));
    double ang_iz_ref = (0.5 * 216.0 / 12.0 + 3.0 * (3.0 - ap.y_bar) * (3.0 - ap.y_bar)) +
                        (3.5 * 0.125 / 12.0 + 1.75 * (0.25 - ap.y_bar) * (0.25 - ap.y_bar));
    double ang_iy_ref = (6.0 * 0.125 / 12.0 + 3.0 * (0.25 - ap.x_bar) * (0.25 - ap.x_bar)) +
                        (0.5 * 42.875 / 12.0 + 1.75 * (2.25 - ap.x_bar) * (2.25 - ap.x_bar));
    CHECK(approx(ap.iz, ang_iz_ref, 1e-12) && approx(ap.iz, 17.396, 1e-2));
    CHECK(approx(ap.iy, ang_iy_ref, 1e-12) && approx(ap.iy, 6.270, 1e-2));
    CHECK(approx(ap.ix, ap.iy + ap.iz, 1e-12));

    /* .DAT GIRDER, CHANNEL (4-param), ANGLE (fraction) */
    const char* dat =
        "TYPE PLANE FRAME XY\n"
        "UNITS INCHES KIPS\n"
        "CONSTANTS E 29000.0\n"
        "JOINT COOR\n"
        "1 0 0 SUPPORT\n"
        "2 120 0\n"
        "3 240 0\n"
        "4 360 0\n"
        "MEMB INCI\n"
        "1 1 2\n2 2 3\n3 3 4\n"
        "MEMBER PROPERTIES\n"
        "1 GIRDER 10 1 20 0.5 10 1\n"
        "2 CHANNEL 12 3 0.5 0.5\n"
        "3 ANGLE 6 4 1/2\n"
        "JOINT LOADS\n"
        "4 FORCE Y -1.0\n"
        "SOLVE\n";
    StressModel* m = load_from_string(dat);
    CHECK(m && stress_solve(m) == 0);
    CHECK(approx(stress_member_get_ax(stress_model_get_member(m, 0)), 30.0, 1e-10));
    CHECK(approx(stress_member_get_ax(stress_model_get_member(m, 1)), 8.5, 1e-10));
    CHECK(approx(stress_member_get_ax(stress_model_get_member(m, 2)), 4.75, 1e-10));
    stress_free(m);
}

static void test_aisc_shapes_and_cover_plates(void) {
    StressSectionProps sp;
    /* All 7 AISC series lookup */
    CHECK(stress_section_aisc("W14X90", 0, 0, 0, 0, STRESS_LEN_INCHES, &sp) == 0);
    CHECK(approx(sp.ax, 26.5, 1e-9) && approx(sp.iz, 999.0, 1e-9));
    CHECK(stress_section_aisc("M 10 9", 0, 0, 0, 0, STRESS_LEN_INCHES, &sp) == 0);
    CHECK(approx(sp.ax, 2.65, 1e-9));
    CHECK(stress_section_aisc("S12X35", 0, 0, 0, 0, STRESS_LEN_INCHES, &sp) == 0);
    CHECK(approx(sp.iz, 229.0, 1e-9));
    CHECK(stress_section_aisc("HP12X53", 0, 0, 0, 0, STRESS_LEN_INCHES, &sp) == 0);
    CHECK(approx(sp.ax, 15.5, 1e-9));
    CHECK(stress_section_aisc("C12X20.7", 0, 0, 0, 0, STRESS_LEN_INCHES, &sp) == 0);
    CHECK(approx(sp.ax, 6.09, 1e-9));
    CHECK(stress_section_aisc("MC12X31", 0, 0, 0, 0, STRESS_LEN_INCHES, &sp) == 0);
    CHECK(approx(sp.ax, 9.12, 1e-9));
    CHECK(stress_section_aisc("L6X4X1/2", 0, 0, 0, 0, STRESS_LEN_INCHES, &sp) == 0);
    CHECK(approx(sp.ax, 4.75, 1e-9));
    CHECK(stress_section_aisc("L 6 16.2", 0, 0, 0, 0, STRESS_LEN_INCHES, &sp) == 0);
    CHECK(approx(sp.ax, 4.75, 1e-9));

    /* Unit conversion to FEET */
    CHECK(stress_section_aisc("W14X90", 0, 0, 0, 0, STRESS_LEN_FEET, &sp) == 0);
    CHECK(approx(sp.ax, 26.5 / 144.0, 1e-10));
    CHECK(approx(sp.iz, 999.0 / (144.0 * 144.0), 1e-10));

    /* Symmetric cover plates on W14X90: top & bottom 12 x 1 */
    CHECK(stress_section_aisc("W14X90", 12.0, 1.0, 12.0, 1.0, STRESS_LEN_INCHES, &sp) == 0);
    double d_c = 0.5 * 14.02 + 0.5;
    double exp_iz = 999.0 + 2.0 * (12.0 / 12.0 + 12.0 * d_c * d_c);
    CHECK(approx(sp.ax, 26.5 + 24.0, 1e-9));
    CHECK(approx(sp.iz, exp_iz, 1e-9));
    CHECK(approx(sp.iy, 362.0 + 2.0 * (144.0), 1e-9));

    /* .DAT AISC with COVER plates */
    const char* dat =
        "TYPE PLANE FRAME XY\n"
        "UNITS INCHES KIPS\n"
        "CONSTANTS E 29000.0\n"
        "JOINT COOR\n"
        "1 0 0 SUPPORT\n"
        "2 120 0\n"
        "MEMB INCI\n"
        "1 1 2\n"
        "MEMBER PROPERTIES\n"
        "1 AISC W14X90 COVER 12 1\n"
        "JOINT LOADS\n"
        "2 FORCE Y -10.0\n"
        "SOLVE\n";
    StressModel* m = load_from_string(dat);
    CHECK(m && stress_solve(m) == 0);
    CHECK(approx(stress_member_get_ax(stress_model_get_member(m, 0)), 50.5, 1e-9));
    CHECK(approx(stress_member_get_iz(stress_model_get_member(m, 0)), exp_iz, 1e-9));
    stress_free(m);
}

static void test_intermediate_member_segments(void) {
    /* Simply-supported beam L=10 ft, Case 0: uniform wy=-12, Case 1: point Py=-20 at x1=3.7,
       Case 2: COMBINE 1.0*Case0 + 1.0*Case1, OUTPUT UNITS INCHES KIPS, SEGMENTS 4 */
    const char* dat =
        "TYPE PLANE FRAME XY\n"
        "UNITS FEET KIPS\n"
        "CONSTANTS E 4176000.0\n"
        "JOINT COOR\n"
        "1 0 0 SUPPORT\n"
        "2 10 0 SUPPORT\n"
        "JOINT RELEASES\n"
        "1 MOMENT Z\n"
        "2 FORCE X MOMENT Z\n"
        "MEMB INCI\n"
        "1 1 2\n"
        "MEMBER PROPERTIES\n"
        "1 AX 0.2 IZ 0.005\n"
        "SEGMENTS 4\n"
        "LOADING UNIF\n"
        "MEMBER LOADS\n"
        "1 FORCE Y UNIFORM -12.0\n"
        "LOADING POINT\n"
        "MEMBER LOADS\n"
        "1 FORCE Y CONCENTRATED -20.0 3.7\n"
        "LOADING COMBINATION BOTH\n"
        "1 1.0 2 1.0\n"
        "SOLVE\n";
    StressModel* m = load_from_string(dat);
    CHECK(m && stress_solve(m) == 0);
    CHECK(stress_model_get_segments(m) == 4);

    /* Case 0: 5 uniform stations {0, 2.5, 5.0, 7.5, 10.0} */
    CHECK(stress_model_get_num_member_segment_stations(m, 0, 0) == 5);
    const StressSegmentForce* s0 = stress_model_get_member_segment_forces(m, 0, 0);
    CHECK(s0 != NULL);
    /* R1y = 60 -> V(x) = -60 + 12*x? Wait: f_start[1]=+60, cut out_f[1] = -60 - (-12)*x = -60 + 12x;
       Mz(x) = -0 + 60*x - 12*x^2/2 = 60*x - 6*x^2 -> max at x=5: 150 */
    CHECK(approx(s0[0].x, 0.0, 1e-12) && approx(s0[0].forces[1], -60.0, 1e-9) && approx(s0[0].forces[5], 0.0, 1e-9));
    CHECK(approx(s0[2].x, 5.0, 1e-12) && approx(s0[2].forces[1], 0.0, 1e-9) && approx(s0[2].forces[5], 150.0, 1e-9));
    CHECK(approx(s0[4].x, 10.0, 1e-12) && approx(s0[4].forces[1], 60.0, 1e-9) && approx(s0[4].forces[5], 0.0, 1e-9));

    /* Case 1: {0, 2.5, 3.7, 5.0, 7.5, 10.0} -> 6 stations */
    CHECK(stress_model_get_num_member_segment_stations(m, 1, 0) == 6);
    const StressSegmentForce* s1 = stress_model_get_member_segment_forces(m, 1, 0);
    CHECK(approx(s1[2].x, 3.7, 1e-9));
    /* R1y = 20 * 6.3 / 10 = 12.6; Mz(3.7) = 12.6 * 3.7 = 46.62 */
    CHECK(approx(s1[2].forces[1], -12.6, 1e-9));
    CHECK(approx(s1[2].forces[5], 46.62, 1e-9));
    CHECK(approx(s1[3].x, 5.0, 1e-9) && approx(s1[3].forces[1], 7.4, 1e-9));
    CHECK(approx(s1[3].forces[5], 12.6 * 5.0 - 20.0 * 1.3, 1e-9));

    /* Case 2 (COMBINE): 6 stations, exact linear superposition */
    CHECK(stress_model_get_num_member_segment_stations(m, 2, 0) == 6);
    const StressSegmentForce* s2 = stress_model_get_member_segment_forces(m, 2, 0);
    CHECK(approx(s2[2].x, 3.7, 1e-9));
    CHECK(approx(s2[2].forces[5], (60.0 * 3.7 - 6.0 * 3.7 * 3.7) + 46.62, 1e-9));

    /* Output unit scaling check: switch OUTPUT UNITS to INCHES KIPS */
    CHECK(stress_model_set_output_units(m, STRESS_LEN_INCHES, STRESS_FORCE_KIPS, STRESS_ANGLE_DEGREES) == 0);
    CHECK(stress_solve(m) == 0);
    const StressSegmentForce* s2_in = stress_model_get_member_segment_forces(m, 2, 0);
    CHECK(approx(s2_in[2].x, 3.7 * 12.0, 1e-9));
    CHECK(approx(s2_in[2].forces[5], ((60.0 * 3.7 - 6.0 * 3.7 * 3.7) + 46.62) * 12.0, 1e-7));
    stress_free(m);
}

static void test_plotting_projections_and_nice_axis(void) {
    /* Deformed coords & auto scale on cantilever */
    const char* dat =
        "TYPE SPACE FRAME\n"
        "CONSTANTS E 2.0e7\n"
        "JOINT COOR\n"
        "1 0 0 0 SUPPORT\n"
        "2 10 0 0\n"
        "MEMB INCI\n"
        "1 1 2\n"
        "MEMBER PROPERTIES\n"
        "1 AX 0.1 IX 1e-3 IY 1e-3 IZ 1e-3\n"
        "JOINT LOADS\n"
        "2 FORCE Y -10.0\n"
        "SOLVE\n";
    StressModel* m = load_from_string(dat);
    CHECK(m && stress_solve(m) == 0);
    double auto_s = stress_model_auto_disp_scale(m, 0, 0.10);
    const double* d6 = stress_model_get_displacements_6(m);
    CHECK(approx(auto_s * fabs(d6[6 + 1]), 0.10 * 10.0, 1e-9));
    double xyz[6];
    CHECK(stress_model_compute_deformed_coords(m, 0, 2.0, xyz) == 0);
    CHECK(approx(xyz[3], 10.0 + 2.0 * d6[6], 1e-12));
    CHECK(approx(xyz[4], 2.0 * d6[7], 1e-12));
    stress_free(m);

    /* 3D-to-2D projections (§12.2) */
    double u = 0.0, v = 0.0;
    CHECK(stress_project_point(STRESS_VIEW_OBLIQUE_3D, 3.0, 4.0, 2.0, &u, &v) == 0);
    CHECK(approx(u, 3.0 - 0.8660254 * 2.0, 1e-12) && approx(v, 4.0 - 0.5 * 2.0, 1e-12));
    CHECK(stress_project_point(STRESS_VIEW_XY, 3.0, 4.0, 2.0, &u, &v) == 0);
    CHECK(approx(u, 3.0, 1e-12) && approx(v, 4.0, 1e-12));
    CHECK(stress_project_point(STRESS_VIEW_XZ, 3.0, 4.0, 2.0, &u, &v) == 0);
    CHECK(approx(u, 3.0, 1e-12) && approx(v, -2.0, 1e-12));
    CHECK(stress_project_point(STRESS_VIEW_YZ, 3.0, 4.0, 2.0, &u, &v) == 0);
    CHECK(approx(u, -2.0, 1e-12) && approx(v, 4.0, 1e-12));

    StressMemberLabelPlacement lbl;
    CHECK(stress_compute_member_label(0.0, 0.0, 3.0, 4.0, &lbl) == 0);
    CHECK(approx(lbl.mid_u, 1.5, 1e-12) && approx(lbl.mid_v, 2.0, 1e-12));
    CHECK(approx(lbl.angle_deg, atan(4.0 / 3.0) * (180.0 / 3.141592653589793), 1e-12));
    CHECK(approx(lbl.offset_u, 0.8, 1e-12) && approx(lbl.offset_v, 0.6, 1e-12));

    /* Nice axis tick-step rounding (§12.3) */
    StressAxisScale ax;
    CHECK(stress_nice_axis_scale(-3.2, 11.4, 5, &ax) == 0);
    CHECK(approx(ax.step, 4.0, 1e-12));
    CHECK(ax.axis_min <= -3.2 && ax.axis_max >= 11.4);
    CHECK(stress_nice_axis_scale(5.0, 5.0, 4, &ax) == 0);
    CHECK(ax.step > 0.0 && ax.axis_min < 5.0 && ax.axis_max > 5.0);
}

static void test_phase7_public_api_and_dat_grammar(void) {
    /* Full DOS .DAT grammar: $, *, commas, STRUCTURE, NUMBER OF, METHOD STIFFNESS,
       4-letter abbreviations, INCI THRU, ALL/ALL BUT, compact MRELE, title COMBINE,
       TABULATE subset, SOLV / FINI */
    const char* dat =
        "STRUCTURE PORTAL FRAME GOLDEN TEST\n"
        "$ Dollar comment line\n"
        "* Star comment line\n"
        "TYPE PLAN FRAM XY\n"
        "METH STIF\n"
        "NUMB OF JOINTS 4\n"
        "NUMBER MEMBERS 3\n"
        "UNITS INCHES KIPS DEGREES\n"
        "CONSTANTS E 29000.0, ALL\n"
        "JOINT COOR\n"
        "1, 0, 0, SUPPORT\n"
        "2, 0, 120\n"
        "3, 180, 120\n"
        "4, 180, 0, SUPPORT\n"
        "MEMB INCI\n"
        "1 THRU 3 1 2 STEP 1\n"
        "MEMBER PROPERTIES\n"
        "ALL BUT 2 AISC W14X90\n"
        "2 GIRDER 10 1 20 0.5 10 1\n"
        "MEMBER RELEASES\n"
        "2 END MZ\n"
        "LOADING DEAD\n"
        "MEMBER LOADS\n"
        "2 FORCE Y UNIFORM -0.2\n"
        "LOADING WIND\n"
        "JOINT LOADS\n"
        "2 FORCE X 15.0\n"
        "COMBINE D+W\n"
        "DEAD 1.2 WIND 1.6\n"
        "TABULATE DISPLACEMENTS REACTIONS\n"
        "SOLV\n"
        "FINISH\n";
    StressModel* m = load_from_string(dat);
    CHECK(m && stress_solve(m) == 0);
    CHECK(strcmp(stress_model_get_title(m), "PORTAL FRAME GOLDEN TEST") == 0);
    CHECK(stress_model_get_tabulate_mask(m) == (STRESS_TAB_DISPLACEMENTS | STRESS_TAB_REACTIONS));
    CHECK(stress_model_get_num_members(m) == 3);

    CHECK(stress_member_get_section_kind(stress_model_get_member(m, 0)) == STRESS_SEC_AISC);
    CHECK(strcmp(stress_member_get_section_name(stress_model_get_member(m, 0)), "W14X90") == 0);
    CHECK(stress_member_get_section_kind(stress_model_get_member(m, 1)) == STRESS_SEC_GIRDER);
    CHECK(approx(stress_member_get_section_dims(stress_model_get_member(m, 1))[2], 20.0, 1e-12));

    /* Per-case introspection & combination term inspection */
    CHECK(stress_model_get_case_num_member_loads(m, 0) == 1);
    CHECK(stress_model_get_case_num_joint_loads(m, 1) == 1);
    CHECK(stress_model_get_case_num_combination_terms(m, 2) == 2);
    size_t src_idx = 99;
    double fac = 0.0;
    CHECK(stress_model_get_case_combination_term(m, 2, 0, &src_idx, &fac) == 0);
    CHECK(src_idx == 0 && approx(fac, 1.2, 1e-12));
    CHECK(stress_model_get_case_combination_term(m, 2, 1, &src_idx, &fac) == 0);
    CHECK(src_idx == 1 && approx(fac, 1.6, 1e-12));

    /* Mutators: title, tabulate mask, case title, delete case shifting combination indices */
    CHECK(stress_model_set_title(m, "UPDATED") == 0);
    CHECK(strcmp(stress_model_get_title(m), "UPDATED") == 0);
    CHECK(stress_model_set_tabulate_mask(m, STRESS_TAB_ALL) == 0);
    CHECK(stress_model_get_tabulate_mask(m) == STRESS_TAB_ALL);
    CHECK(stress_model_set_load_case_title(m, 1, "LATERAL") == 0);
    CHECK(strcmp(stress_model_get_load_case_title(m, 1), "LATERAL") == 0);
    CHECK(stress_model_delete_load_case(m, 0) == 0);
    CHECK(stress_model_get_num_load_cases(m) == 2);
    CHECK(stress_model_get_case_num_combination_terms(m, 1) == 1);
    CHECK(stress_model_get_case_combination_term(m, 1, 0, &src_idx, &fac) == 0);
    CHECK(src_idx == 0 && approx(fac, 1.6, 1e-12));
    CHECK(stress_solve(m) == 0);
    stress_free(m);
}

static void check_equilibrium_3d(const StressModel* m, size_t case_idx, double tol) {
    int nj = stress_model_get_num_joints(m);
    const double* r6 = stress_model_get_case_reactions_6(m, case_idx);
    CHECK(r6 != NULL);
    double sum_f[3] = {0}, sum_m[3] = {0};
    for (int i = 0; i < nj; i++) {
        const Joint* j = stress_model_get_joint(m, i);
        double x = stress_joint_get_x(j), y = stress_joint_get_y(j), z = stress_joint_get_z(j);
        const double* r = &r6[i * 6];
        sum_f[0] += r[0]; sum_f[1] += r[1]; sum_f[2] += r[2];
        sum_m[0] += r[3] + (y * r[2] - z * r[1]);
        sum_m[1] += r[4] + (z * r[0] - x * r[2]);
        sum_m[2] += r[5] + (x * r[1] - y * r[0]);
    }
    int njl = stress_model_get_case_num_joint_loads(m, case_idx);
    for (int l = 0; l < njl; l++) {
        const JointLoad* jl = stress_model_get_case_joint_load(m, case_idx, l);
        int jid = stress_joint_load_get_jid(jl);
        for (int i = 0; i < nj; i++) {
            const Joint* j = stress_model_get_joint(m, i);
            if (stress_joint_get_id(j) != jid) continue;
            double x = stress_joint_get_x(j), y = stress_joint_get_y(j), z = stress_joint_get_z(j);
            char tp = stress_joint_load_get_type(jl), ax = stress_joint_load_get_axis(jl);
            double mag = stress_joint_load_get_magnitude(jl);
            if (tp == 'F') {
                if (ax == 'X') { sum_f[0] += mag; sum_m[1] += z * mag; sum_m[2] -= y * mag; }
                if (ax == 'Y') { sum_f[1] += mag; sum_m[0] -= z * mag; sum_m[2] += x * mag; }
                if (ax == 'Z') { sum_f[2] += mag; sum_m[0] += y * mag; sum_m[1] -= x * mag; }
            } else {
                if (ax == 'X') sum_m[0] += mag;
                if (ax == 'Y') sum_m[1] += mag;
                if (ax == 'Z') sum_m[2] += mag;
            }
        }
    }
    CHECK(fabs(sum_f[0]) <= tol && fabs(sum_f[1]) <= tol && fabs(sum_f[2]) <= tol);
    CHECK(fabs(sum_m[0]) <= tol && fabs(sum_m[1]) <= tol && fabs(sum_m[2]) <= tol);
}

static void test_dos_golden_reference_suite(void) {
    /* Golden 1: PLANE TRUSS in XZ plane (2-bar symmetric truss, thermal + load + COMBINE) */
    {
        const char* dat =
            "TYPE PLANE TRUSS XZ\n"
            "CONSTANTS E 29000.0 CTE 6.5e-6\n"
            "JOINT COOR\n"
            "1 0 0 SUPPORT\n"
            "2 60 80\n"
            "3 120 0 SUPPORT\n"
            "MEMB INCI\n"
            "1 1 2\n"
            "2 2 3\n"
            "MEMBER PROPERTIES\n"
            "1 THRU 2 AX 4.0\n"
            "LOADING P_VERT\n"
            "JOINT LOADS\n"
            "2 FORCE Z -100.0\n"
            "LOADING THERMAL\n"
            "MEMBER LOADS\n"
            "1 THRU 2 TEMPERATURE 50.0\n"
            "COMBINE COMBO\n"
            "1 1.0 2 1.0\n"
            "SOLVE\n";
        StressModel* m = load_from_string(dat);
        CHECK(m && stress_solve(m) == 0);
        const double* mf0 = stress_model_get_case_member_forces_12(m, 0);
        const double* r0 = stress_model_get_case_reactions_6(m, 0);
        const double* d1 = stress_model_get_case_displacements_6(m, 1);
        /* Bar slope = (60, 80), L = 100 -> sin(theta) = 0.8 -> F_bar = -100 / (2 * 0.8) = -62.5 (comp) */
        CHECK(approx(mf0[0], 62.5, 1e-8) && approx(mf0[6], -62.5, 1e-8));
        CHECK(approx(r0[2], 50.0, 1e-8) && approx(r0[12 + 2], 50.0, 1e-8));
        /* Uniform free thermal expansion of symmetric truss: uZ = alpha * dT * L / sin(theta) */
        CHECK(approx(d1[6 + 2], 6.5e-6 * 50.0 * 100.0 / 0.8, 1e-10));
        check_equilibrium_3d(m, 0, 1e-8);
        stress_free(m);
    }

    /* Golden 2: PLANE FRAME XY with hinge release, AISC + GIRDER, settlement, SEGMENTS, GLOBAL load */
    {
        const char* dat =
            "TYPE PLANE FRAME XY\n"
            "UNITS INCHES KIPS\n"
            "CONSTANTS E 29000.0 DENSITY 0.000284\n"
            "JOINT COOR\n"
            "1 0 0 SUPPORT\n"
            "2 0 120\n"
            "3 180 120 SUPPORT\n"
            "MEMB INCI\n"
            "1 1 2\n"
            "2 2 3\n"
            "MEMBER PROPERTIES\n"
            "1 AISC W14X90\n"
            "2 GIRDER 10 1 18 0.5 10 1\n"
            "MEMBER RELEASES\n"
            "2 START MOMENT Z\n"
            "SEGMENTS 4\n"
            "LOADING GRAV\n"
            "MEMBER LOADS\n"
            "1 THRU 2 SELFWEIGHT Y 1.0\n"
            "2 GLOBAL Y UNIFORM -0.2\n"
            "LOADING SETTLE\n"
            "JOINT DISPLACEMENTS\n"
            "3 FORCE Y -0.5\n"
            "SOLVE\n";
        StressModel* m = load_from_string(dat);
        CHECK(m && stress_solve(m) == 0);
        const double* mf0 = stress_model_get_case_member_forces_12(m, 0);
        CHECK(approx(mf0[12 + 5], 0.0, 1e-9)); /* Hinge Mz at start of member 2 == 0 */
        CHECK(stress_model_get_num_member_segment_stations(m, 0, 1) == 5);
        stress_free(m);
    }

    /* Golden 3: PLANE GRID YZ with CHANNEL section, elastic spring, SEGMENTS */
    {
        const char* dat =
            "TYPE PLANE GRID YZ\n"
            "CONSTANTS E 2e7 POISSON 0.25\n"
            "JOINT COOR\n"
            "1 0 -3 0 SUPPORT\n"
            "2 0 0 0 SUPPORT\n"
            "3 0 3 0 SUPPORT\n"
            "MEMB INCI\n"
            "1 1 2\n"
            "2 2 3\n"
            "MEMBER PROPERTIES\n"
            "1 THRU 2 CHANNEL 0.2 0.02 0.3 0.015 0.2 0.02\n"
            "JOINT RELEASES\n"
            "2 FORCE X 1000.0 MOMENT Y MOMENT Z\n"
            "SEGMENTS 2\n"
            "JOINT LOADS\n"
            "2 FORCE X -50.0\n"
            "SOLVE\n";
        StressModel* m = load_from_string(dat);
        CHECK(m && stress_solve(m) == 0);
        const double* d6 = stress_model_get_displacements_6(m);
        const double* r6 = stress_model_get_reactions_6(m);
        CHECK(approx(r6[6 + 0], -1000.0 * d6[6 + 0], 1e-9));
        check_equilibrium_3d(m, 0, 1e-8);
        stress_free(m);
    }

    /* Golden 4: SPACE TRUSS 3D with SYMMETRY, ANGLE section, METERS MTONS, shrinkage + load */
    {
        const char* dat =
            "TYPE SPACE TRUSS\n"
            "UNITS METERS MTONS\n"
            "CONSTANTS E 2.1e7\n"
            "SYMMETRY X 0\n"
            "JOINT COOR\n"
            "1 -2 0 -2 SUPPORT\n"
            "2 SYMMETRY 1 SUPPORT\n"
            "3 -2 0 2 SUPPORT\n"
            "4 SYMMETRY 3 SUPPORT\n"
            "5 0 4 0\n"
            "MEMB INCI\n"
            "1 1 5\n2 2 5\n3 3 5\n4 4 5\n"
            "MEMBER PROPERTIES\n"
            "1 THRU 4 ANGLE 0.15 0.15 0.015\n"
            "LOADING LOAD3D\n"
            "JOINT LOADS\n"
            "5 FORCE Y -40.0\n"
            "SOLVE\n";
        StressModel* m = load_from_string(dat);
        CHECK(m && stress_solve(m) == 0);
        const double* r0 = stress_model_get_reactions_6(m);
        /* Symmetry: each of 4 legs carries Ry = +10.0 mtons */
        CHECK(approx(r0[1], 10.0, 1e-9) && approx(r0[6 + 1], 10.0, 1e-9));
        CHECK(approx(r0[12 + 1], 10.0, 1e-9) && approx(r0[18 + 1], 10.0, 1e-9));
        check_equilibrium_3d(m, 0, 1e-8);
        stress_free(m);
    }

    /* Golden 5: SPACE FRAME 3D with BETA in GRADS, release, SEGMENTS, 3D projection */
    {
        const char* dat =
            "TYPE SPACE FRAME\n"
            "UNITS METERS KIPS GRADS\n"
            "CONSTANTS E 2.0e7 POISSON 0.25\n"
            "JOINT COOR\n"
            "1 0 0 0 SUPPORT\n"
            "2 0 4 0\n"
            "3 5 4 0\n"
            "4 5 0 3 SUPPORT\n"
            "MEMB INCI\n"
            "1 1 2 BETA 50\n"
            "2 2 3\n"
            "3 3 4\n"
            "MEMBER PROPERTIES\n"
            "1 THRU 3 AX 0.1 IX 1e-3 IY 2e-3 IZ 1.5e-3\n"
            "MEMBER RELEASES\n"
            "2 END MZ\n"
            "SEGMENTS 3\n"
            "JOINT LOADS\n"
            "2 FORCE X 12.0 FORCE Z -8.0 MOMENT Y 6.0\n"
            "SOLVE\n";
        StressModel* m = load_from_string(dat);
        CHECK(m && stress_solve(m) == 0);
        check_equilibrium_3d(m, 0, 1e-8);
        double uv[8];
        CHECK(stress_model_project_joints(m, 0, 1.0, STRESS_VIEW_OBLIQUE_3D, uv) == 0);
        for (int k = 0; k < 8; k++) CHECK(isfinite(uv[k]));
        stress_free(m);
    }
}

int main(void) {
    test_cantilever_point_load();
    test_l_grid_bending_torsion_and_moments();
    test_2d_grillage_and_inclined_cantilever();
    test_large_2d_grillage_equilibrium();
    test_simply_supported_uniform_load();
    test_member_loads_thru_bounded();
    test_member_loads_edge_cases();
    test_timoshenko_shear_area_az();
    test_member_end_forces();
    test_dos_y_up_negative_dx_orientation();
    test_per_member_constants_and_ranges();
    test_report_zero_noise_thresholding();
    test_plane_truss_xy_xz_yz();
    test_plane_frame_xy_xz_yz();
    test_plane_grid_xz_and_yz();
    test_space_truss_3d_tripod();
    test_space_frame_3d_and_beta_roll();
    test_symmetry_and_elastic_support_springs();
    test_member_end_releases_condensation();
    test_cuthill_mckee_bandwidth_and_packed_cholesky();
    test_multiple_load_cases_and_combine();
    test_prescribed_support_displacements();
    test_all_seven_member_load_types();
    test_dimensional_unit_conversions();
    test_parametric_sections_girder_channel_angle();
    test_aisc_shapes_and_cover_plates();
    test_intermediate_member_segments();
    test_plotting_projections_and_nice_axis();
    test_phase7_public_api_and_dat_grammar();
    test_dos_golden_reference_suite();
    test_api_diagnostics_and_buffer_loading();
    test_dat_parser_robustness();
    test_getters_and_dynamic_growth();
    test_error_cases();
    test_numerical_scaling_and_nonfinite();
    test_mutators_from_scratch();
#ifdef STRESS_CLI_PATH
    test_cli_exit_codes();
#endif
    printf("All stress_solver tests passed.\n");
    return 0;
}
