#pragma once

#include <stddef.h>
#include <stdio.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef enum StressError {
    STRESS_OK = 0,
    STRESS_ERR_INVALID_ARG,
    STRESS_ERR_NOMEM,
    STRESS_ERR_IO,
    STRESS_ERR_SYNTAX,
    STRESS_ERR_UNSUPPORTED_TYPE,
    STRESS_ERR_DUPLICATE_ID,
    STRESS_ERR_MISSING_REF,
    STRESS_ERR_GEOMETRY,
    STRESS_ERR_MATERIAL,
    STRESS_ERR_LOAD,
    STRESS_ERR_SINGULAR
} StressError;

typedef struct Joint Joint;
typedef struct Member Member;
typedef struct JointLoad JointLoad;
typedef struct MemberLoad MemberLoad;
typedef struct StressModel StressModel;

StressModel* stress_create(void);
int stress_load_dat(StressModel* model, const char* filename);
int stress_load_stream(StressModel* model, FILE* stream);
int stress_load_buffer(StressModel* model, const char* buffer, size_t length);
int stress_solve(StressModel* model);
void stress_free(StressModel* model);

/* Error diagnostics */
StressError stress_model_get_last_error(const StressModel* model);
const char* stress_model_get_last_error_msg(const StressModel* model);
const char* stress_strerror(StressError err);

/* Joint getters */
int stress_joint_get_id(const Joint* joint);
double stress_joint_get_x(const Joint* joint);
double stress_joint_get_y(const Joint* joint);
int stress_joint_get_is_support(const Joint* joint);
const char* stress_joint_get_releases(const Joint* joint);

/* Member getters */
int stress_member_get_id(const Member* member);
int stress_member_get_j1_id(const Member* member);
int stress_member_get_j2_id(const Member* member);
double stress_member_get_az(const Member* member);
double stress_member_get_iy(const Member* member);
double stress_member_get_ix(const Member* member);

/* JointLoad getters */
int stress_joint_load_get_jid(const JointLoad* load);
char stress_joint_load_get_type(const JointLoad* load);
char stress_joint_load_get_axis(const JointLoad* load);
double stress_joint_load_get_magnitude(const JointLoad* load);

/* MemberLoad getters */
int stress_member_load_get_mid(const MemberLoad* load);
char stress_member_load_get_axis(const MemberLoad* load);
char stress_member_load_get_type(const MemberLoad* load);
const double* stress_member_load_get_vals(const MemberLoad* load);

/* StressModel getters
 * Note: Pointers returned by stress_model_get_joint/member/joint_load/member_load
 * are invalidated by subsequent add/insert/delete/load calls or stress_free().
 * Result pointers (displacements/reactions/member_forces) are invalidated by any
 * model mutation, reload, re-solve, or stress_free(). */
const Joint* stress_model_get_joint(const StressModel* model, int index);
int stress_model_get_num_joints(const StressModel* model);
int stress_model_get_max_joints(const StressModel* model);

const Member* stress_model_get_member(const StressModel* model, int index);
int stress_model_get_num_members(const StressModel* model);
int stress_model_get_max_members(const StressModel* model);

const JointLoad* stress_model_get_joint_load(const StressModel* model, int index);
int stress_model_get_num_joint_loads(const StressModel* model);
int stress_model_get_max_joint_loads(const StressModel* model);

const MemberLoad* stress_model_get_member_load(const StressModel* model, int index);
int stress_model_get_num_member_loads(const StressModel* model);
int stress_model_get_max_member_loads(const StressModel* model);

double stress_model_get_E(const StressModel* model);
double stress_model_get_G(const StressModel* model);
const char* stress_model_get_type(const StressModel* model);

const double* stress_model_get_displacements(const StressModel* model);
const double* stress_model_get_reactions(const StressModel* model);
const double* stress_model_get_member_forces(const StressModel* model);

/* StressModel setters & item mutators (return 0 on success, -1 on error) */
int stress_model_set_E(StressModel* model, double E);
int stress_model_set_G(StressModel* model, double G);
int stress_model_set_type(StressModel* model, const char* type);

int stress_model_add_joint(StressModel* model, int id, double x, double y,
                           int is_support, const char* releases);
int stress_model_insert_joint(StressModel* model, int index, int id, double x, double y,
                              int is_support, const char* releases);
int stress_model_update_joint(StressModel* model, int index, int id, double x, double y,
                              int is_support, const char* releases);
int stress_model_delete_joint(StressModel* model, int index);

int stress_model_add_member(StressModel* model, int id, int j1_id, int j2_id,
                            double az, double iy, double ix);
int stress_model_insert_member(StressModel* model, int index, int id, int j1_id, int j2_id,
                               double az, double iy, double ix);
int stress_model_update_member(StressModel* model, int index, int id, int j1_id, int j2_id,
                               double az, double iy, double ix);
int stress_model_delete_member(StressModel* model, int index);

int stress_model_add_joint_load(StressModel* model, int jid, char axis, double magnitude);
int stress_model_insert_joint_load(StressModel* model, int index, int jid, char axis,
                                   double magnitude);
int stress_model_update_joint_load(StressModel* model, int index, int jid, char axis,
                                   double magnitude);
int stress_model_delete_joint_load(StressModel* model, int index);

int stress_model_add_member_load(StressModel* model, int mid, char axis, char type,
                                 const double vals[4]);
int stress_model_insert_member_load(StressModel* model, int index, int mid, char axis,
                                    char type, const double vals[4]);
int stress_model_update_member_load(StressModel* model, int index, int mid, char axis,
                                    char type, const double vals[4]);
int stress_model_delete_member_load(StressModel* model, int index);

#ifdef __cplusplus
}
#endif
