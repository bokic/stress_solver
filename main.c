#include "stress.h"
#include <stdio.h>
#include <string.h>

static void stress_print_results(const StressModel* model) {
    int num_joints = stress_model_get_num_joints(model);
    int num_members = stress_model_get_num_members(model);
    const double* displacements = stress_model_get_displacements(model);
    const double* reactions = stress_model_get_reactions(model);
    const double* member_forces = stress_model_get_member_forces(model);

    printf("\nJOINT DISPLACEMENTS (Z, RotX, RotY):\n");
    printf("%-8s %12s %12s %12s\n", "Joint", "Z-Disp", "Rot-X", "Rot-Y");
    for (int i = 0; i < num_joints; i++) {
        const Joint* j = stress_model_get_joint(model, i);
        printf("%-8d %12.6f %12.6f %12.6f\n", stress_joint_get_id(j),
               stress_snap_zero(displacements[i*3], 6),
               stress_snap_zero(displacements[i*3+1], 6),
               stress_snap_zero(displacements[i*3+2], 6));
    }
    printf("\nSUPPORT REACTIONS:\n");
    printf("%-8s %12s %12s %12s\n", "Joint", "F-Z", "M-X", "M-Y");
    for (int i = 0; i < num_joints; i++) {
        const Joint* j = stress_model_get_joint(model, i);
        if (stress_joint_get_is_support(j)) {
            printf("%-8d %12.2f %12.2f %12.2f\n", stress_joint_get_id(j),
                   stress_snap_zero(reactions[i*3], 2),
                   stress_snap_zero(reactions[i*3+1], 2),
                   stress_snap_zero(reactions[i*3+2], 2));
        }
    }
    if (member_forces && num_members > 0) {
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
