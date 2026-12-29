#if !defined(_WIN32)
#define _POSIX_C_SOURCE 200809L
#endif

#include "stress.h"
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define FUZZ_ASSERT(cond)                                                      \
    do {                                                                       \
        if (!(cond)) {                                                         \
            fprintf(stderr, "FUZZ_ASSERT failed at %s:%d: %s\n", __FILE__,     \
                    __LINE__, #cond);                                          \
            abort();                                                           \
        }                                                                      \
    } while (0)

static void verify_solved_invariants(const StressModel* m) {
    FUZZ_ASSERT(stress_model_get_last_error(m) == STRESS_OK);

    int nj = stress_model_get_num_joints(m);
    int nm = stress_model_get_num_members(m);
    const double* disp = stress_model_get_displacements(m);
    const double* react = stress_model_get_reactions(m);
    const double* mf = stress_model_get_member_forces(m);
    const double* d6 = stress_model_get_displacements_6(m);
    const double* r6 = stress_model_get_reactions_6(m);
    const double* mf12 = stress_model_get_member_forces_12(m);

    FUZZ_ASSERT(disp != NULL && d6 != NULL);
    FUZZ_ASSERT(react != NULL && r6 != NULL);
    if (nm > 0) FUZZ_ASSERT(mf != NULL && mf12 != NULL);

    size_t neq = stress_model_get_num_equations(m);
    size_t bw = stress_model_get_half_bandwidth(m);
    size_t bsz = stress_model_get_banded_size(m);
    FUZZ_ASSERT((neq == 0 && bw == 0 && bsz == 0) || (neq >= 1 && bw >= 1 && bw <= neq));
    FUZZ_ASSERT(bsz == neq * bw - (bw > 0 ? (bw * (bw - 1)) / 2 : 0));

    for (int i = 0; i < nj * 3; i++) {
        FUZZ_ASSERT(isfinite(disp[i]));
        FUZZ_ASSERT(isfinite(react[i]));
    }
    for (int i = 0; i < nj * 6; i++) {
        FUZZ_ASSERT(isfinite(d6[i]));
        FUZZ_ASSERT(isfinite(r6[i]));
    }
    for (int i = 0; i < nm * 6; i++) {
        FUZZ_ASSERT(isfinite(mf[i]));
    }
    for (int i = 0; i < nm * 12; i++) {
        FUZZ_ASSERT(isfinite(mf12[i]));
    }

    for (int i = 0; i < nj; i++) {
        FUZZ_ASSERT(disp[i * 3 + 0] == d6[i * 6 + 2]);
        FUZZ_ASSERT(disp[i * 3 + 1] == d6[i * 6 + 3]);
        FUZZ_ASSERT(disp[i * 3 + 2] == d6[i * 6 + 4]);
        FUZZ_ASSERT(react[i * 3 + 0] == r6[i * 6 + 2]);
        FUZZ_ASSERT(react[i * 3 + 1] == r6[i * 6 + 3]);
        FUZZ_ASSERT(react[i * 3 + 2] == r6[i * 6 + 4]);

        const Joint* j = stress_model_get_joint(m, i);
        FUZZ_ASSERT(j != NULL);
        const char* rel = stress_joint_get_releases(j);
        const double* sp = stress_joint_get_springs(j);
        FUZZ_ASSERT(rel != NULL && sp != NULL);
        static const char* const tags[6] = {"FX", "FY", "FZ", "MX", "MY", "MZ"};
        for (int c = 0; c < 6; c++) {
            if (!stress_joint_get_is_support(j) || strstr(rel, tags[c]) != NULL) {
                if (sp[c] == 0.0) FUZZ_ASSERT(r6[i * 6 + c] == 0.0);
            }
        }
    }
    size_t nc = stress_model_get_num_load_cases(m);
    FUZZ_ASSERT(nc >= 1);
    for (size_t lc_idx = 0; lc_idx < nc; lc_idx++) {
        const double* d6_c = stress_model_get_case_displacements_6(m, lc_idx);
        const double* r6_c = stress_model_get_case_reactions_6(m, lc_idx);
        const double* mf12_c = stress_model_get_case_member_forces_12(m, lc_idx);
        FUZZ_ASSERT(d6_c != NULL && r6_c != NULL);
        if (nm > 0) FUZZ_ASSERT(mf12_c != NULL);
        for (int i = 0; i < nj * 6; i++) {
            FUZZ_ASSERT(isfinite(d6_c[i]));
            FUZZ_ASSERT(isfinite(r6_c[i]));
        }
        for (int i = 0; i < nm * 12; i++) {
            FUZZ_ASSERT(isfinite(mf12_c[i]));
        }
        for (int i = 0; i < nj; i++) {
            const Joint* j = stress_model_get_joint(m, i);
            const char* rel = stress_joint_get_releases(j);
            const double* sp = stress_joint_get_springs(j);
            static const char* const tags[6] = {"FX", "FY", "FZ", "MX", "MY", "MZ"};
            for (int comp = 0; comp < 6; comp++) {
                if (!stress_joint_get_is_support(j) || strstr(rel, tags[comp]) != NULL) {
                    if (sp[comp] == 0.0) FUZZ_ASSERT(r6_c[i * 6 + comp] == 0.0);
                }
            }
        }
        for (int i = 0; i < nm; i++) {
            size_t n_st = stress_model_get_num_member_segment_stations(m, lc_idx, i);
            const StressSegmentForce* st = stress_model_get_member_segment_forces(m, lc_idx, i);
            if (n_st > 0) {
                FUZZ_ASSERT(st != NULL);
                FUZZ_ASSERT(st[0].x == 0.0);
                for (size_t s = 0; s < n_st; s++) {
                    FUZZ_ASSERT(isfinite(st[s].x));
                    if (s > 0) FUZZ_ASSERT(st[s].x > st[s - 1].x);
                    for (int k = 0; k < 6; k++) FUZZ_ASSERT(isfinite(st[s].forces[k]));
                }
            }
        }
    }
    for (int i = 0; i < nm; i++) {
        const Member* mem = stress_model_get_member(m, i);
        const char* sr = stress_member_get_start_releases(mem);
        const char* er = stress_member_get_end_releases(mem);
        static const char* const tags[6] = {"FX", "FY", "FZ", "MX", "MY", "MZ"};
        for (int c = 0; c < 6; c++) {
            if (sr && strstr(sr, tags[c]) != NULL) FUZZ_ASSERT(mf12[i * 12 + c] == 0.0);
            if (er && strstr(er, tags[c]) != NULL) FUZZ_ASSERT(mf12[i * 12 + 6 + c] == 0.0);
        }
    }
}

static void touch_all_getters(const StressModel* m) {
    (void)stress_model_get_E(m);
    (void)stress_model_get_G(m);
    (void)stress_model_get_type(m);
    (void)stress_model_get_plane(m);
    (void)stress_model_get_title(m);
    (void)stress_model_get_tabulate_mask(m);
    (void)stress_model_get_input_length_unit(m);
    (void)stress_model_get_input_force_unit(m);
    (void)stress_model_get_input_angle_unit(m);
    (void)stress_model_get_output_length_unit(m);
    (void)stress_model_get_output_force_unit(m);
    (void)stress_model_get_output_angle_unit(m);
    (void)stress_model_get_segments(m);
    for (int i = 0; i < stress_model_get_num_members(m); i++) {
        const Member* mem = stress_model_get_member(m, i);
        (void)stress_member_get_segments(mem);
        (void)stress_member_get_section_kind(mem);
        (void)stress_member_get_section_name(mem);
        (void)stress_member_get_section_dims(mem);
    }
    for (size_t c = 0; c < stress_model_get_num_load_cases(m); c++) {
        int njl_c = stress_model_get_case_num_joint_loads(m, c);
        for (int i = 0; i < njl_c; i++) (void)stress_model_get_case_joint_load(m, c, i);
        int nml_c = stress_model_get_case_num_member_loads(m, c);
        for (int i = 0; i < nml_c; i++) (void)stress_model_get_case_member_load(m, c, i);
        int njd_c = stress_model_get_case_num_joint_displacements(m, c);
        for (int i = 0; i < njd_c; i++) {
            int jid; char tp, ax; double mag;
            (void)stress_model_get_case_joint_displacement(m, c, i, &jid, &tp, &ax, &mag);
        }
        int nct_c = stress_model_get_case_num_combination_terms(m, c);
        for (int i = 0; i < nct_c; i++) {
            size_t sc; double fc;
            (void)stress_model_get_case_combination_term(m, c, i, &sc, &fc);
        }
    }
    StressAxisScale ax_dbg;
    (void)stress_nice_axis_scale(-1.0, 1.0, 4, &ax_dbg);
    StressMemberLabelPlacement lbl_dbg;
    (void)stress_compute_member_label(0.0, 0.0, 1.0, 1.0, &lbl_dbg);
    (void)stress_model_get_max_joints(m);
    (void)stress_model_get_max_members(m);
    (void)stress_model_get_max_joint_loads(m);
    (void)stress_model_get_max_member_loads(m);

    int nj = stress_model_get_num_joints(m);
    for (int i = 0; i < nj; i++) {
        const Joint* j = stress_model_get_joint(m, i);
        FUZZ_ASSERT(j != NULL);
        (void)stress_joint_get_id(j);
        (void)stress_joint_get_x(j);
        (void)stress_joint_get_y(j);
        (void)stress_joint_get_z(j);
        (void)stress_joint_get_is_support(j);
        (void)stress_joint_get_releases(j);
        (void)stress_joint_get_springs(j);
    }
    int nm = stress_model_get_num_members(m);
    for (int i = 0; i < nm; i++) {
        const Member* mem = stress_model_get_member(m, i);
        FUZZ_ASSERT(mem != NULL);
        (void)stress_member_get_id(mem);
        (void)stress_member_get_j1_id(mem);
        (void)stress_member_get_j2_id(mem);
        (void)stress_member_get_ax(mem);
        (void)stress_member_get_ay(mem);
        (void)stress_member_get_az(mem);
        (void)stress_member_get_ix(mem);
        (void)stress_member_get_iy(mem);
        (void)stress_member_get_iz(mem);
        (void)stress_member_get_beta(mem);
        (void)stress_member_get_E(mem);
        (void)stress_member_get_G(mem);
        (void)stress_member_get_start_releases(mem);
        (void)stress_member_get_end_releases(mem);
    }
    (void)stress_model_get_num_equations(m);
    (void)stress_model_get_half_bandwidth(m);
    (void)stress_model_get_banded_size(m);
    (void)stress_snap_zero(-1e-9, 6);
    int njl = stress_model_get_num_joint_loads(m);
    for (int i = 0; i < njl; i++) {
        const JointLoad* jl = stress_model_get_joint_load(m, i);
        FUZZ_ASSERT(jl != NULL);
        (void)stress_joint_load_get_jid(jl);
        (void)stress_joint_load_get_type(jl);
        (void)stress_joint_load_get_axis(jl);
        (void)stress_joint_load_get_magnitude(jl);
    }
    int nml = stress_model_get_num_member_loads(m);
    for (int i = 0; i < nml; i++) {
        const MemberLoad* ml = stress_model_get_member_load(m, i);
        FUZZ_ASSERT(ml != NULL);
        (void)stress_member_load_get_mid(ml);
        (void)stress_member_load_get_axis(ml);
        (void)stress_member_load_get_type(ml);
        (void)stress_member_load_get_vals(ml);
    }
}

typedef struct {
    const uint8_t* data;
    size_t size;
    size_t pos;
} ByteReader;

static uint8_t next_u8(ByteReader* br) {
    if (br->pos >= br->size) return 0;
    return br->data[br->pos++];
}

static int next_i8_range(ByteReader* br, int mod) {
    return (int)(next_u8(br) % (unsigned int)mod);
}

static double next_scaled_double(ByteReader* br, double scale) {
    int8_t v = (int8_t)next_u8(br);
    return (double)v * scale;
}

static void check_mutator_post(StressModel* m, int rc) {
    if (rc == 0) {
        FUZZ_ASSERT(stress_model_get_last_error(m) == STRESS_OK);
        FUZZ_ASSERT(stress_model_get_displacements(m) == NULL);
        FUZZ_ASSERT(stress_model_get_reactions(m) == NULL);
        FUZZ_ASSERT(stress_model_get_member_forces(m) == NULL);
    } else {
        FUZZ_ASSERT(rc == -1);
        FUZZ_ASSERT(stress_model_get_last_error(m) != STRESS_OK);
    }
}

static void fuzz_mutator_state_machine(const uint8_t* data, size_t size) {
    static const char* const rel_table[] = {
        NULL, "", "FZ", "MX", "MY", "MXMY", "FZMX", "FZ MY", "BOGUS"
    };
    static const char axis_table[] = {'X', 'Y', 'Z', 'x', 'y', 'z', 'W', '\0'};
    static const char mtype_table[] = {'U', 'C', 'L', 'u', 'c', 'l', 'Q'};
    static const char* const type_table[] = {
        "PLANE GRID", "plane grid", "PLANE FRAME", ""
    };

    StressModel* m = stress_create();
    FUZZ_ASSERT(m != NULL);

    ByteReader br = {.data = data, .size = size, .pos = 1};
    int ops = 0;
    while (br.pos < br.size && ops < 64) {
        ops++;
        uint8_t op = next_u8(&br) % 34;
        int rc = 0;
        switch (op) {
            case 0:
                rc = stress_model_set_E(m, next_scaled_double(&br, 1.0e5));
                check_mutator_post(m, rc);
                break;
            case 1:
                rc = stress_model_set_G(m, next_scaled_double(&br, 1.0e5));
                check_mutator_post(m, rc);
                break;
            case 2:
                rc = stress_model_set_type(m, type_table[next_i8_range(&br, 4)]);
                check_mutator_post(m, rc);
                break;
            case 3:
            case 4: {
                int id = next_i8_range(&br, 12);
                double x = next_scaled_double(&br, 0.5);
                double y = next_scaled_double(&br, 0.5);
                int sup = (int)(next_u8(&br) & 1U);
                const char* rel = rel_table[next_i8_range(&br, 9)];
                if (op == 3) {
                    rc = stress_model_add_joint(m, id, x, y, sup, rel);
                } else {
                    int idx = (int)next_u8(&br) % 16 - 1;
                    rc = stress_model_insert_joint(m, idx, id, x, y, sup, rel);
                }
                check_mutator_post(m, rc);
                break;
            }
            case 5: {
                int idx = (int)next_u8(&br) % 16 - 1;
                int id = next_i8_range(&br, 12);
                double x = next_scaled_double(&br, 0.5);
                double y = next_scaled_double(&br, 0.5);
                int sup = (int)(next_u8(&br) & 1U);
                const char* rel = rel_table[next_i8_range(&br, 9)];
                rc = stress_model_update_joint(m, idx, id, x, y, sup, rel);
                check_mutator_post(m, rc);
                break;
            }
            case 6: {
                int idx = (int)next_u8(&br) % 16 - 1;
                rc = stress_model_delete_joint(m, idx);
                check_mutator_post(m, rc);
                break;
            }
            case 7:
            case 8: {
                int id = next_i8_range(&br, 12);
                int j1 = next_i8_range(&br, 12);
                int j2 = next_i8_range(&br, 12);
                double az = next_scaled_double(&br, 0.05);
                double iy = next_scaled_double(&br, 1.0e-3);
                double ix = next_scaled_double(&br, 1.0e-3);
                if (op == 7) {
                    rc = stress_model_add_member(m, id, j1, j2, az, iy, ix);
                } else {
                    int idx = (int)next_u8(&br) % 16 - 1;
                    rc = stress_model_insert_member(m, idx, id, j1, j2, az, iy, ix);
                }
                check_mutator_post(m, rc);
                break;
            }
            case 9: {
                int idx = (int)next_u8(&br) % 16 - 1;
                int id = next_i8_range(&br, 12);
                int j1 = next_i8_range(&br, 12);
                int j2 = next_i8_range(&br, 12);
                rc = stress_model_update_member(m, idx, id, j1, j2, 0.0, 1.0e-3, 1.0e-3);
                check_mutator_post(m, rc);
                break;
            }
            case 10: {
                int idx = (int)next_u8(&br) % 16 - 1;
                rc = stress_model_delete_member(m, idx);
                check_mutator_post(m, rc);
                break;
            }
            case 11: {
                int jid = next_i8_range(&br, 12);
                char ax = axis_table[next_i8_range(&br, 8)];
                double mag = next_scaled_double(&br, 1.0);
                rc = stress_model_add_joint_load(m, jid, ax, mag);
                check_mutator_post(m, rc);
                break;
            }
            case 12: {
                int idx = (int)next_u8(&br) % 16 - 1;
                rc = stress_model_delete_joint_load(m, idx);
                check_mutator_post(m, rc);
                break;
            }
            case 13: {
                int mid = next_i8_range(&br, 12);
                char ax = axis_table[next_i8_range(&br, 8)];
                char mt = mtype_table[next_i8_range(&br, 7)];
                double vals[4] = {
                    next_scaled_double(&br, 0.5),
                    next_scaled_double(&br, 0.25),
                    next_scaled_double(&br, 0.25),
                    next_scaled_double(&br, 0.25)
                };
                rc = stress_model_add_member_load(m, mid, ax, mt, vals);
                check_mutator_post(m, rc);
                break;
            }
            case 14: {
                int idx = (int)next_u8(&br) % 16 - 1;
                rc = stress_model_delete_member_load(m, idx);
                check_mutator_post(m, rc);
                break;
            }
            case 15: {
                int idx = (int)next_u8(&br) % 16 - 1;
                rc = stress_model_set_member_E(m, idx, next_scaled_double(&br, 1.0e5));
                check_mutator_post(m, rc);
                break;
            }
            case 16: {
                int idx = (int)next_u8(&br) % 16 - 1;
                rc = stress_model_set_member_G(m, idx, next_scaled_double(&br, 1.0e5));
                check_mutator_post(m, rc);
                break;
            }
            case 17: {
                static const char* const planes[] = {"XY", "XZ", "YZ", "BAD"};
                rc = stress_model_set_plane(m, planes[next_i8_range(&br, 4)]);
                check_mutator_post(m, rc);
                break;
            }
            case 18: {
                int id = next_i8_range(&br, 12);
                rc = stress_model_add_joint_3d(m, id,
                                               next_scaled_double(&br, 0.5),
                                               next_scaled_double(&br, 0.5),
                                               next_scaled_double(&br, 0.5),
                                               (int)(next_u8(&br) & 1U),
                                               rel_table[next_i8_range(&br, 9)]);
                check_mutator_post(m, rc);
                break;
            }
            case 19: {
                int idx = (int)next_u8(&br) % 16 - 1;
                double sp[6] = {100.0, 0.0, 100.0, 0.0, 0.0, 0.0};
                rc = stress_model_set_joint_springs(m, idx, sp);
                check_mutator_post(m, rc);
                break;
            }
            case 20: {
                int id = next_i8_range(&br, 12);
                int j1 = next_i8_range(&br, 12);
                int j2 = next_i8_range(&br, 12);
                rc = stress_model_add_member_3d(m, id, j1, j2,
                                                0.1, 0.0, 0.0, 1.0e-3, 1.0e-3, 1.0e-3,
                                                next_scaled_double(&br, 1.0));
                check_mutator_post(m, rc);
                break;
            }
            case 21: {
                rc = stress_model_add_joint_load_ex(m, next_i8_range(&br, 12), 'F',
                                                  axis_table[next_i8_range(&br, 8)],
                                                  next_scaled_double(&br, 1.0));
                check_mutator_post(m, rc);
                break;
            }
            case 22: {
                int idx = (int)next_u8(&br) % 16 - 1;
                const char* sr = rel_table[next_i8_range(&br, 9)];
                const char* er = rel_table[next_i8_range(&br, 9)];
                rc = stress_model_set_member_releases(m, idx, sr, er);
                check_mutator_post(m, rc);
                break;
            }
            case 23: {
                rc = stress_model_add_load_case(m, "LC");
                check_mutator_post(m, rc);
                break;
            }
            case 24: {
                size_t ci = (size_t)next_i8_range(&br, 4);
                rc = stress_model_delete_load_case(m, ci);
                check_mutator_post(m, rc);
                break;
            }
            case 25: {
                rc = stress_model_add_joint_displacement(m, next_i8_range(&br, 12), 'F',
                                                         axis_table[next_i8_range(&br, 8)],
                                                         next_scaled_double(&br, 0.01));
                check_mutator_post(m, rc);
                break;
            }
            case 26: {
                rc = stress_model_set_segments(m, next_i8_range(&br, 6));
                check_mutator_post(m, rc);
                break;
            }
            case 27: {
                rc = stress_model_set_units(m, (StressLengthUnit)next_i8_range(&br, 4),
                                            (StressForceUnit)next_i8_range(&br, 5),
                                            (StressAngleUnit)next_i8_range(&br, 2));
                check_mutator_post(m, rc);
                break;
            }
            case 28: {
                int idx = (int)next_u8(&br) % 16 - 1;
                rc = stress_model_set_member_section_aisc(m, idx, "W14X90", 0.0, 0.0, 0.0, 0.0);
                check_mutator_post(m, rc);
                break;
            }
            case 29: {
                rc = stress_model_set_title(m, "FUZZ");
                FUZZ_ASSERT(rc == 0 && stress_model_get_last_error(m) == STRESS_OK);
                break;
            }
            case 30: {
                rc = stress_model_set_tabulate_mask(m, (unsigned int)next_i8_range(&br, 10));
                FUZZ_ASSERT(rc == 0 ? stress_model_get_last_error(m) == STRESS_OK
                                    : stress_model_get_last_error(m) != STRESS_OK);
                break;
            }
            default: {
                if (stress_model_get_num_joints(m) <= 64 &&
                    stress_model_get_num_members(m) <= 128) {
                    int src = stress_solve(m);
                    if (src == 0) {
                        verify_solved_invariants(m);
                    } else {
                        FUZZ_ASSERT(src == -1);
                        FUZZ_ASSERT(stress_model_get_last_error(m) != STRESS_OK);
                        FUZZ_ASSERT(stress_model_get_displacements(m) == NULL);
                    }
                }
                break;
            }
        }
    }

    touch_all_getters(m);
    stress_free(m);
}

int LLVMFuzzerTestOneInput(const uint8_t* data, size_t size);

int LLVMFuzzerTestOneInput(const uint8_t* data, size_t size) {
    if (!data || size > 16384) return 0;

    /* Path A: stress_load_buffer + getters + solve */
    StressModel* m = stress_create();
    FUZZ_ASSERT(m != NULL);
    int lrc = stress_load_buffer(m, (const char*)data, size);
    if (lrc != 0) {
        FUZZ_ASSERT(stress_model_get_last_error(m) != STRESS_OK);
        FUZZ_ASSERT(stress_model_get_num_joints(m) == 0);
        FUZZ_ASSERT(stress_model_get_num_members(m) == 0);
    } else {
        FUZZ_ASSERT(stress_model_get_last_error(m) == STRESS_OK);
        touch_all_getters(m);
        if (stress_model_get_num_joints(m) <= 64 &&
            stress_model_get_num_members(m) <= 128) {
            int src = stress_solve(m);
            if (src == 0) {
                verify_solved_invariants(m);
            } else {
                FUZZ_ASSERT(src == -1);
                FUZZ_ASSERT(stress_model_get_last_error(m) != STRESS_OK);
                FUZZ_ASSERT(stress_model_get_displacements(m) == NULL);
            }
        }
    }

#if !defined(_WIN32)
    /* Path B: differential stress_load_stream vs stress_load_buffer */
    if (size > 0 && size <= 2048 && (data[0] & 3U) == 0) {
        char* copy = malloc(size);
        FUZZ_ASSERT(copy != NULL);
        memcpy(copy, data, size);
        FILE* f = fmemopen(copy, size, "rb");
        if (f) {
            StressModel* ms = stress_create();
            FUZZ_ASSERT(ms != NULL);
            int s_rc = stress_load_stream(ms, f);
            fclose(f);
            if (memchr(data, '\0', size) == NULL) {
                FUZZ_ASSERT(s_rc == lrc);
                FUZZ_ASSERT(stress_model_get_num_joints(ms) ==
                            stress_model_get_num_joints(m));
                FUZZ_ASSERT(stress_model_get_num_members(ms) ==
                            stress_model_get_num_members(m));
                FUZZ_ASSERT(stress_model_get_num_joint_loads(ms) ==
                            stress_model_get_num_joint_loads(m));
                FUZZ_ASSERT(stress_model_get_num_member_loads(ms) ==
                            stress_model_get_num_member_loads(m));
            }
            stress_free(ms);
        }
        free(copy);
    }
#endif

    stress_free(m);

    /* Path C: structured mutator/getter state-machine fuzzing */
    if (size >= 4 && (data[0] & 3U) == 1) {
        fuzz_mutator_state_machine(data, size);
    }

    return 0;
}

#ifndef STRESS_LIBFUZZER
static void run_file_input(const char* path) {
    FILE* f = fopen(path, "rb");
    FUZZ_ASSERT(f != NULL);
    FUZZ_ASSERT(fseek(f, 0, SEEK_END) == 0);
    long sz = ftell(f);
    FUZZ_ASSERT(sz >= 0);
    FUZZ_ASSERT(fseek(f, 0, SEEK_SET) == 0);
    size_t usz = (size_t)sz;
    uint8_t* buf = malloc(usz > 0 ? usz : 1);
    FUZZ_ASSERT(buf != NULL);
    if (usz > 0) {
        size_t nread = fread(buf, 1, usz, f);
        FUZZ_ASSERT(nread == usz);
    }
    fclose(f);
    LLVMFuzzerTestOneInput(buf, usz);
    free(buf);
}

int main(int argc, char** argv) {
    if (argc > 1) {
        for (int i = 1; i < argc; i++) {
            run_file_input(argv[i]);
        }
        return 0;
    }

    static const char* const text_seeds[] = {
        "",
        "TYPE PLANE GRID\nCONSTANTS E 2.0e7\nJOINT COOR\n1 0 0 SUPPORT\n2 4 0\n"
        "MEMB INCI\n1 1 2\nMEMBER PROPERTIES\n1 AZ 1.0 IY 1e-3 IX 1e-3\n"
        "JOINT LOADS\n2 FORCE Z -10\nSOLVE\n",
        "TYPE PLANE GRID\nCONSTANTS E 2.0e7 POISSON 0.25\nJOINT COOR\n"
        "1 0 0 SUPPORT\n2 3 0\n3 3 3\nMEMB INCI\n1 1 2\n2 2 3\n"
        "MEMBER PROPERTIES\n1 THRU 2 IY 1e-3 IX 2e-3\n"
        "MEMBER LOADS\n1 FORCE Z LINEAR 0 -5\n2 FORCE Z UNIFORM -2 0.5 2.5\nSOLVE\n",
        "TYPE PLANE FRAME\nSOLVE\n",
        "TYPE SPACE FRAME\nCONSTANTS E 2e7 POISSON 0.25\nSYMMETRY X 5\n"
        "JOINT COOR\n1 0 0 0 SUPPORT\n2 0 3 0\n3 SYMMETRY 2\n4 SYMMETRY 1 SUPPORT\n"
        "MEMB INCI\n1 1 2\n2 2 3 BETA 90\n3 3 4\n"
        "MEMBER PROPERTIES\n1 THRU 3 AX 0.1 IX 1e-3 IY 2e-3 IZ 1e-3\n"
        "JOINT SPRINGS\n1 FORCE Y 1000\nJOINT LOADS\n2 FORCE Z -5\nSOLVE\n",
        "TYPE PLANE FRAME XY\nCONSTANTS E 2e7\nJOINT COOR\n"
        "1 0 0 SUPPORT\n4 6 0 SUPPORT\n2 0 4\n3 6 4\n"
        "MEMB INCI\n1 1 2\n2 2 3\n3 3 4\n"
        "MEMBER PROPERTIES\n1 THRU 3 AX 0.1 IZ 1e-3\n"
        "MEMBER RELEASES\n2 END MOMENT Z\n"
        "JOINT LOADS\n2 FORCE X 10\nSOLVE\n",
        "TYPE PLANE FRAME XY\nCONSTANTS E 2e7 CTE 1.2e-5 DENSITY 25.0\nJOINT COOR\n"
        "1 0 0 SUPPORT\n2 4 0 SUPPORT\nMEMB INCI\n1 1 2\n"
        "MEMBER PROPERTIES\n1 AX 0.1 IZ 1e-3\n"
        "LOADING DEAD\nMEMBER LOADS\n1 SELFWEIGHT Y 1.0\n"
        "LOADING TEMP\nMEMBER LOADS\n1 TEMPERATURE 30.0\n"
        "JOINT DISPLACEMENTS\n2 FORCE Y -0.01\n"
        "LOADING COMBINATION COMB1\n1 1.2 2 1.0\nSOLVE\n",
        "TYPE PLANE FRAME XY\nUNITS FEET KIPS GRADS\nCONSTANTS E 4176000\n"
        "JOINT COOR\n1 0 0 SUPPORT\n2 10 0\nMEMB INCI\n1 1 2 BETA 200\n"
        "INPUT UNITS INCHES KIPS DEGREES\nMEMBER PROPERTIES\n"
        "1 AISC W14X90 TOP 12 1 BOTTOM 10 0.5\n"
        "OUTPUT UNITS METERS MTONS\nJOINT LOADS\n2 FORCE Y -10\nSOLVE\n",
        "TYPE PLANE FRAME XY\nUNITS INCHES KIPS\nCONSTANTS E 29000\n"
        "JOINT COOR\n1 0 0 SUPPORT\n2 100 0\n3 200 0\nMEMB INCI\n1 1 2\n2 2 3\n"
        "MEMBER PROPERTIES\n1 GIRDER 10 1 20 0.5 10 1\n2 ANGLE 6 4 1/2\n"
        "JOINT LOADS\n3 FORCE Y -5\nSOLVE\n",
        "TYPE PLANE FRAME XY\nCONSTANTS E 2e7\nJOINT COOR\n"
        "1 0 0 SUPPORT\n2 10 0 SUPPORT\nMEMB INCI\n1 1 2\n"
        "MEMBER PROPERTIES\n1 AX 0.1 IZ 1e-3\nSEGMENTS 4\n"
        "LOADING L1\nMEMBER LOADS\n1 FORCE Y UNIFORM -10\n1 FORCE Y CONCENTRATED -5 3.5\n"
        "LOADING COMBINATION C1\n1 1.5\nSOLVE\n",
        "STRUCTURE FUZZ DOS\n$ comment\nTYPE PLAN FRAM XY\nMETH STIF\nNUMB OF JOINTS 2\n"
        "UNITS INCHES KIPS\nCONSTANTS E 29000 ALL\nJOINT COOR\n1 0 0 SUPPORT\n2 100 0\n"
        "MEMB INCI\n1 1 2\nMEMBER PROPERTIES\nALL AISC W14X90\nMEMBER RELEASES\nALL END MZ\n"
        "TABULATE DISPLACEMENTS REACTIONS FORCES\nJOINT LOADS\nALL BUT 1 FORCE Y -5\nSOLV\n",
        "TYPE PLANE GRID\nCONSTANTS\nE 2.0e7 1 THRU 1\nE 1.0e7 ALL BUT 1\n"
        "JOINT COOR\n1 4 0 SUPPORT\n2 0 0\n3 -4 0\nMEMB INCI\n1 1 2\n2 2 3\n"
        "MEMBER PROPERTIES\n1 THRU 2 AZ 1.0 IY 1e-3 IX 1e-3\n"
        "JOINT LOADS\n3 FORCE Z -5\nSOLVE\n",
        "JOINT COOR\n1 0 0 SUPPORT\n1 1 0\n",
        "MEMBER LOADS\n1 THRU\n",
        "CONSTANTS E 1e308 POISSON -1.0\n",
        ("JOINT COOR\n1 0 0 SUPPORT\n2 4 0\nMEMB INCI\n1 1 2\n"
         "MEMBER PROPERTIES\n1 IY 1e308 IX 1e308\nJOINT LOADS\n2 FORCE Z -1e308\nSOLVE\n")
    };
    for (size_t i = 0; i < sizeof(text_seeds) / sizeof(text_seeds[0]); i++) {
        LLVMFuzzerTestOneInput((const uint8_t*)text_seeds[i], strlen(text_seeds[i]));
    }

    static const uint8_t bin_seed1[] = {
        0x01, 0x00, 0x10, 0x01, 0x01, 0x00, 0x10, 0x03, 0x01, 0x00, 0x00, 0x01,
        0x00, 0x03, 0x02, 0x05, 0x00, 0x00, 0x00, 0x07, 0x01, 0x01, 0x02, 0x01,
        0x01, 0x01, 0x0b, 0x02, 0x02, 0x9c, 0x0f
    };
    static const uint8_t bin_seed2[] = {
        0x05, 0x02, 0x00, 0x03, 0x01, 0x00, 0x00, 0x01, 0x02, 0x0d, 0x01, 0x02,
        0x00, 0x05, 0x01, 0x01, 0x01, 0x0f, 0x06, 0x00, 0x0f, 0x0c, 0x00, 0x0f
    };
    LLVMFuzzerTestOneInput(bin_seed1, sizeof(bin_seed1));
    LLVMFuzzerTestOneInput(bin_seed2, sizeof(bin_seed2));

    printf("fuzz_stress_smoke passed.\n");
    return 0;
}
#endif
