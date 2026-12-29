#include "stress.h"
#include <stdio.h>
#include <string.h>

static int is_legacy_plane_grid_xy(const StressModel* model) {
    const char* t = stress_model_get_type(model);
    const char* p = stress_model_get_plane(model);
    if (p && p[0] != '\0' && strcmp(p, "XY") != 0) return 0;
    if (!t || t[0] == '\0') return 1;
    return strcmp(t, "PLANE GRID") == 0 || strcmp(t, "plane grid") == 0;
}

static int joint_has_reaction_row(const Joint* j) {
    if (stress_joint_get_is_support(j)) return 1;
    const double* sp = stress_joint_get_springs(j);
    if (!sp) return 0;
    for (int c = 0; c < 6; c++) {
        if (sp[c] > 0.0) return 1;
    }
    return 0;
}

static void print_case_segment_forces(const StressModel* model, size_t case_idx, int num_members) {
    int any_seg = 0;
    for (int i = 0; i < num_members; i++) {
        if (stress_model_get_num_member_segment_stations(model, case_idx, i) > 0) {
            any_seg = 1;
            break;
        }
    }
    if (!any_seg) return;
    printf("\nINTERMEDIATE MEMBER FORCES (Local: X, F-X, F-Y, F-Z, M-X, M-Y, M-Z):\n");
    printf("%-8s %10s %12s %12s %12s %12s %12s %12s\n",
           "Member", "X", "F-X", "F-Y", "F-Z", "M-X", "M-Y", "M-Z");
    for (int i = 0; i < num_members; i++) {
        size_t n_st = stress_model_get_num_member_segment_stations(model, case_idx, i);
        const StressSegmentForce* st = stress_model_get_member_segment_forces(model, case_idx, i);
        if (!st || n_st == 0) continue;
        int mid = stress_member_get_id(stress_model_get_member(model, i));
        for (size_t s = 0; s < n_st; s++) {
            printf("%-8d %10.4f %12.2f %12.2f %12.2f %12.2f %12.2f %12.2f\n",
                   (s == 0) ? mid : 0,
                   stress_snap_zero(st[s].x, 4),
                   stress_snap_zero(st[s].forces[0], 2),
                   stress_snap_zero(st[s].forces[1], 2),
                   stress_snap_zero(st[s].forces[2], 2),
                   stress_snap_zero(st[s].forces[3], 2),
                   stress_snap_zero(st[s].forces[4], 2),
                   stress_snap_zero(st[s].forces[5], 2));
        }
    }
}

static void stress_print_results(const StressModel* model) {
    int num_joints = stress_model_get_num_joints(model);
    int num_members = stress_model_get_num_members(model);
    unsigned int tab = stress_model_get_tabulate_mask(model);

    size_t num_cases = stress_model_get_num_load_cases(model);
    if (num_cases == 1 && is_legacy_plane_grid_xy(model)) {
        const double* displacements = stress_model_get_displacements(model);
        const double* reactions = stress_model_get_reactions(model);
        const double* member_forces = stress_model_get_member_forces(model);

        if (tab & STRESS_TAB_DISPLACEMENTS) {
            printf("\nJOINT DISPLACEMENTS (Z, RotX, RotY):\n");
            printf("%-8s %12s %12s %12s\n", "Joint", "Z-Disp", "Rot-X", "Rot-Y");
            for (int i = 0; i < num_joints; i++) {
                const Joint* j = stress_model_get_joint(model, i);
                printf("%-8d %12.6f %12.6f %12.6f\n", stress_joint_get_id(j),
                       stress_snap_zero(displacements[i*3], 6),
                       stress_snap_zero(displacements[i*3+1], 6),
                       stress_snap_zero(displacements[i*3+2], 6));
            }
        }
        if (tab & STRESS_TAB_REACTIONS) {
            printf("\nSUPPORT REACTIONS:\n");
            printf("%-8s %12s %12s %12s\n", "Joint", "F-Z", "M-X", "M-Y");
            for (int i = 0; i < num_joints; i++) {
                const Joint* j = stress_model_get_joint(model, i);
                if (joint_has_reaction_row(j)) {
                    printf("%-8d %12.2f %12.2f %12.2f\n", stress_joint_get_id(j),
                           stress_snap_zero(reactions[i*3], 2),
                           stress_snap_zero(reactions[i*3+1], 2),
                           stress_snap_zero(reactions[i*3+2], 2));
                }
            }
        }
        if ((tab & STRESS_TAB_FORCES) && member_forces && num_members > 0) {
            printf("\nMEMBER END FORCES (Local: F-Z, M-X, M-Y):\n");
            printf("%-8s %-8s %12s %12s %12s\n", "Member", "Joint", "F-Z", "M-X", "M-Y");
            for (int i = 0; i < num_members; i++) {
                const Member* m = stress_model_get_member(model, i);
                const double* mf = &member_forces[i * 6];
                printf("%-8d %-8d %12.2f %12.2f %12.2f\n", stress_member_get_id(m),
                       stress_member_get_j1_id(m),
                       stress_snap_zero(mf[0], 2),
                       stress_snap_zero(mf[1], 2),
                       stress_snap_zero(mf[2], 2));
                printf("%-8s %-8d %12.2f %12.2f %12.2f\n", "",
                       stress_member_get_j2_id(m),
                       stress_snap_zero(mf[3], 2),
                       stress_snap_zero(mf[4], 2),
                       stress_snap_zero(mf[5], 2));
            }
        }
        if (tab & STRESS_TAB_FORCES) print_case_segment_forces(model, 0, num_members);
        return;
    }

    for (size_t c = 0; c < num_cases; c++) {
        if (num_cases > 1) {
            const char* title = stress_model_get_load_case_title(model, c);
            int is_comb = stress_model_is_load_case_combination(model, c);
            printf("\n=== LOAD %s %zu%s%s ===\n",
                   is_comb ? "COMBINATION" : "CASE", c + 1,
                   (title && title[0]) ? ": " : "", (title && title[0]) ? title : "");
        }
        const double* d6 = stress_model_get_case_displacements_6(model, c);
        const double* r6 = stress_model_get_case_reactions_6(model, c);
        const double* mf12 = stress_model_get_case_member_forces_12(model, c);

        if (tab & STRESS_TAB_DISPLACEMENTS) {
            printf("\nJOINT DISPLACEMENTS (X, Y, Z, RotX, RotY, RotZ):\n");
            printf("%-8s %12s %12s %12s %12s %12s %12s\n",
                   "Joint", "X-Disp", "Y-Disp", "Z-Disp", "Rot-X", "Rot-Y", "Rot-Z");
            for (int i = 0; i < num_joints; i++) {
                const Joint* j = stress_model_get_joint(model, i);
                const double* d = &d6[i * 6];
                printf("%-8d %12.6f %12.6f %12.6f %12.6f %12.6f %12.6f\n", stress_joint_get_id(j),
                       stress_snap_zero(d[0], 6), stress_snap_zero(d[1], 6), stress_snap_zero(d[2], 6),
                       stress_snap_zero(d[3], 6), stress_snap_zero(d[4], 6), stress_snap_zero(d[5], 6));
            }
        }
        if (tab & STRESS_TAB_REACTIONS) {
            printf("\nSUPPORT REACTIONS:\n");
            printf("%-8s %12s %12s %12s %12s %12s %12s\n",
                   "Joint", "F-X", "F-Y", "F-Z", "M-X", "M-Y", "M-Z");
            for (int i = 0; i < num_joints; i++) {
                const Joint* j = stress_model_get_joint(model, i);
                if (joint_has_reaction_row(j)) {
                    const double* r = &r6[i * 6];
                    printf("%-8d %12.2f %12.2f %12.2f %12.2f %12.2f %12.2f\n", stress_joint_get_id(j),
                           stress_snap_zero(r[0], 2), stress_snap_zero(r[1], 2), stress_snap_zero(r[2], 2),
                           stress_snap_zero(r[3], 2), stress_snap_zero(r[4], 2), stress_snap_zero(r[5], 2));
                }
            }
        }
        if ((tab & STRESS_TAB_FORCES) && mf12 && num_members > 0) {
            printf("\nMEMBER END FORCES (Local: F-X, F-Y, F-Z, M-X, M-Y, M-Z):\n");
            printf("%-8s %-8s %12s %12s %12s %12s %12s %12s\n",
                   "Member", "Joint", "F-X", "F-Y", "F-Z", "M-X", "M-Y", "M-Z");
            for (int i = 0; i < num_members; i++) {
                const Member* m = stress_model_get_member(model, i);
                const double* mf = &mf12[i * 12];
                printf("%-8d %-8d %12.2f %12.2f %12.2f %12.2f %12.2f %12.2f\n",
                       stress_member_get_id(m), stress_member_get_j1_id(m),
                       stress_snap_zero(mf[0], 2), stress_snap_zero(mf[1], 2), stress_snap_zero(mf[2], 2),
                       stress_snap_zero(mf[3], 2), stress_snap_zero(mf[4], 2), stress_snap_zero(mf[5], 2));
                printf("%-8s %-8d %12.2f %12.2f %12.2f %12.2f %12.2f %12.2f\n",
                       "", stress_member_get_j2_id(m),
                       stress_snap_zero(mf[6], 2), stress_snap_zero(mf[7], 2), stress_snap_zero(mf[8], 2),
                       stress_snap_zero(mf[9], 2), stress_snap_zero(mf[10], 2), stress_snap_zero(mf[11], 2));
            }
        }
        if (tab & STRESS_TAB_FORCES) print_case_segment_forces(model, c, num_members);
    }
}

int main(int argc, char** argv) {
    if (argc >= 2 && (strcmp(argv[1], "--version") == 0 || strcmp(argv[1], "-v") == 0)) {
        printf("stress version: " STRESS_VERSION "\n");
        return 0;
    }
    if (argc < 2) {
        fprintf(stderr, "Usage: %s <filename.dat>\n", argv[0]);
        return 1;
    }

    StressModel* model = stress_create();
    if (!model) {
        fprintf(stderr, "Error allocating model.\n");
        return 1;
    }
    if (stress_load_dat(model, argv[1]) != 0) {
        fprintf(stderr, "Error loading file '%s': %s\n", argv[1],
                stress_model_get_last_error_msg(model));
        stress_free(model);
        return 1;
    }

    printf("Solving %s model with %d joints and %d members.\n",
           stress_model_get_type(model),
           stress_model_get_num_joints(model),
           stress_model_get_num_members(model));

    if (stress_solve(model) != 0) {
        fprintf(stderr, "Error solving model: %s\n",
                stress_model_get_last_error_msg(model));
        stress_free(model);
        return 1;
    }

    stress_print_results(model);
    stress_free(model);
    return 0;
}
