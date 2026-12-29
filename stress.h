#pragma once

#include <stddef.h>
#include <stdio.h>

#ifdef __cplusplus
extern "C" {
#endif

/* =========================================================================
 * Macros & Version Constants
 * ========================================================================= */

#if defined(STRESS_STATIC)
  #define STRESS_API
#elif defined(_WIN32) || defined(__CYGWIN__)
  #if defined(STRESS_BUILDING_DLL)
    #define STRESS_API __declspec(dllexport)
  #else
    #define STRESS_API __declspec(dllimport)
  #endif
#elif defined(__GNUC__) || defined(__clang__)
  #define STRESS_API __attribute__((visibility("default")))
#else
  #define STRESS_API
#endif

#define STRESS_VERSION_MAJOR 1
#define STRESS_VERSION_MINOR 2
#define STRESS_VERSION_PATCH 0
#define STRESS_VERSION_INT 10200
#define STRESS_VERSION "1.2.0"

/* =========================================================================
 * Enumerations
 * ========================================================================= */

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

typedef enum StressLengthUnit {
    STRESS_LEN_INCHES = 0,
    STRESS_LEN_FEET   = 1,
    STRESS_LEN_CM     = 2,
    STRESS_LEN_METERS = 3
} StressLengthUnit;

typedef enum StressForceUnit {
    STRESS_FORCE_LBS   = 0,
    STRESS_FORCE_KIPS  = 1,
    STRESS_FORCE_TONS  = 2,
    STRESS_FORCE_KG    = 3,
    STRESS_FORCE_MTONS = 4
} StressForceUnit;

typedef enum StressAngleUnit {
    STRESS_ANGLE_DEGREES = 0,
    STRESS_ANGLE_GRADS   = 1
} StressAngleUnit;

typedef enum StressDimMode {
    STRESS_DIM_L_OVER_F  = 1, /* Mode 1: L^a / F^b */
    STRESS_DIM_F_OVER_L  = 2, /* Mode 2: F^b / L^a */
    STRESS_DIM_L_TIMES_F = 3, /* Mode 3: L^a * F^b */
    STRESS_DIM_ANGLE     = 4  /* Mode 4/5: angle f_A */
} StressDimMode;

typedef enum StressSectionKind {
    STRESS_SEC_PRISMATIC = 0,
    STRESS_SEC_GIRDER    = 1,
    STRESS_SEC_CHANNEL   = 2,
    STRESS_SEC_ANGLE     = 3,
    STRESS_SEC_AISC      = 4
} StressSectionKind;

typedef enum StressPlotView {
    STRESS_VIEW_OBLIQUE_3D = 0, /* u = x - 0.8660254*z, v = y - 0.5*z */
    STRESS_VIEW_XY         = 1, /* u = x,  v = y  */
    STRESS_VIEW_XZ         = 2, /* u = x,  v = -z */
    STRESS_VIEW_YZ         = 3  /* u = -z, v = y  */
} StressPlotView;

enum {
    STRESS_TAB_DISPLACEMENTS = 1u << 0,
    STRESS_TAB_REACTIONS     = 1u << 1,
    STRESS_TAB_FORCES        = 1u << 2,
    STRESS_TAB_ALL           = (1u << 0) | (1u << 1) | (1u << 2)
};

/* =========================================================================
 * Opaque Handle Typedefs
 * ========================================================================= */

typedef struct Joint Joint;
typedef struct Member Member;
typedef struct JointLoad JointLoad;
typedef struct MemberLoad MemberLoad;
typedef struct StressModel StressModel;

/* =========================================================================
 * Value Struct Typedefs
 * ========================================================================= */

typedef struct StressSectionProps {
    double ax;
    double ay;
    double az;
    double ix;
    double iy;
    double iz;
    double y_bar;
    double x_bar;
} StressSectionProps;

typedef struct StressSegmentForce {
    double x;         /* Station distance from member start joint [0, L] in output length units */
    double forces[6]; /* Internal [Fx, Fy, Fz, Mx, My, Mz] at cut x in output force/moment units */
} StressSegmentForce;

typedef struct StressMemberLabelPlacement {
    double mid_u;
    double mid_v;
    double angle_deg;
    double offset_u;
    double offset_v;
} StressMemberLabelPlacement;

typedef struct StressAxisScale {
    double axis_min;
    double axis_max;
    double step;
    int num_ticks;
} StressAxisScale;

/* =========================================================================
 * Function Declarations
 * ========================================================================= */

/* Version & error diagnostics */
STRESS_API const char* stress_version(void);
STRESS_API int stress_version_major(void);
STRESS_API int stress_version_minor(void);
STRESS_API int stress_version_patch(void);
STRESS_API int stress_version_int(void);

STRESS_API StressError stress_model_get_last_error(const StressModel* model);
STRESS_API const char* stress_model_get_last_error_msg(const StressModel* model);
STRESS_API const char* stress_strerror(StressError err);

/* Model lifecycle, I/O & solver */
STRESS_API StressModel* stress_create(void);
STRESS_API int stress_load_dat(StressModel* model, const char* filename);
STRESS_API int stress_load_stream(StressModel* model, FILE* stream);
STRESS_API int stress_load_buffer(StressModel* model, const char* buffer, size_t length);
STRESS_API int stress_solve(StressModel* model);
STRESS_API void stress_free(StressModel* model);

/* Joint getters */
STRESS_API int stress_joint_get_id(const Joint* joint);
STRESS_API double stress_joint_get_x(const Joint* joint);
STRESS_API double stress_joint_get_y(const Joint* joint);
STRESS_API double stress_joint_get_z(const Joint* joint);
STRESS_API int stress_joint_get_is_support(const Joint* joint);
STRESS_API const char* stress_joint_get_releases(const Joint* joint);
STRESS_API const double* stress_joint_get_springs(const Joint* joint);

/* Member getters */
STRESS_API int stress_member_get_id(const Member* member);
STRESS_API int stress_member_get_j1_id(const Member* member);
STRESS_API int stress_member_get_j2_id(const Member* member);
STRESS_API double stress_member_get_ax(const Member* member);
STRESS_API double stress_member_get_ay(const Member* member);
STRESS_API double stress_member_get_az(const Member* member);
STRESS_API double stress_member_get_ix(const Member* member);
STRESS_API double stress_member_get_iy(const Member* member);
STRESS_API double stress_member_get_iz(const Member* member);
STRESS_API double stress_member_get_beta(const Member* member);
STRESS_API double stress_member_get_E(const Member* member);
STRESS_API double stress_member_get_G(const Member* member);
STRESS_API double stress_member_get_cte(const Member* member);
STRESS_API double stress_member_get_density(const Member* member);
STRESS_API const char* stress_member_get_start_releases(const Member* member);
STRESS_API const char* stress_member_get_end_releases(const Member* member);
STRESS_API int stress_member_get_segments(const Member* member);
STRESS_API StressSectionKind stress_member_get_section_kind(const Member* member);
STRESS_API const char* stress_member_get_section_name(const Member* member);
STRESS_API const double* stress_member_get_section_dims(const Member* member);

/* JointLoad getters */
STRESS_API int stress_joint_load_get_jid(const JointLoad* load);
STRESS_API char stress_joint_load_get_type(const JointLoad* load);
STRESS_API char stress_joint_load_get_axis(const JointLoad* load);
STRESS_API double stress_joint_load_get_magnitude(const JointLoad* load);

/* MemberLoad getters */
STRESS_API int stress_member_load_get_mid(const MemberLoad* load);
STRESS_API char stress_member_load_get_axis(const MemberLoad* load);
STRESS_API char stress_member_load_get_type(const MemberLoad* load);
STRESS_API const double* stress_member_load_get_vals(const MemberLoad* load);
STRESS_API double stress_member_load_get_angle(const MemberLoad* load);
STRESS_API const double* stress_member_load_get_distortions(const MemberLoad* load);

/* Model properties, metadata & units (getters & setters; setters return 0 on success, -1 on error) */
STRESS_API const char* stress_model_get_title(const StressModel* model);
STRESS_API int stress_model_set_title(StressModel* model, const char* title);
STRESS_API unsigned int stress_model_get_tabulate_mask(const StressModel* model);
STRESS_API int stress_model_set_tabulate_mask(StressModel* model, unsigned int mask);

STRESS_API const char* stress_model_get_type(const StressModel* model);
STRESS_API int stress_model_set_type(StressModel* model, const char* type);
STRESS_API const char* stress_model_get_plane(const StressModel* model);
STRESS_API int stress_model_set_plane(StressModel* model, const char* plane);
STRESS_API double stress_model_get_E(const StressModel* model);
STRESS_API int stress_model_set_E(StressModel* model, double E);
STRESS_API double stress_model_get_G(const StressModel* model);
STRESS_API int stress_model_set_G(StressModel* model, double G);
STRESS_API double stress_model_get_cte(const StressModel* model);
STRESS_API int stress_model_set_cte(StressModel* model, double cte);
STRESS_API double stress_model_get_density(const StressModel* model);
STRESS_API int stress_model_set_density(StressModel* model, double density);

STRESS_API StressLengthUnit stress_model_get_input_length_unit(const StressModel* model);
STRESS_API StressForceUnit stress_model_get_input_force_unit(const StressModel* model);
STRESS_API StressAngleUnit stress_model_get_input_angle_unit(const StressModel* model);
STRESS_API StressLengthUnit stress_model_get_output_length_unit(const StressModel* model);
STRESS_API StressForceUnit stress_model_get_output_force_unit(const StressModel* model);
STRESS_API StressAngleUnit stress_model_get_output_angle_unit(const StressModel* model);
STRESS_API int stress_model_set_units(
    StressModel* model, StressLengthUnit len_u, StressForceUnit force_u, StressAngleUnit ang_u);
STRESS_API int stress_model_set_input_units(
    StressModel* model, StressLengthUnit len_u, StressForceUnit force_u, StressAngleUnit ang_u);
STRESS_API int stress_model_set_output_units(
    StressModel* model, StressLengthUnit len_u, StressForceUnit force_u, StressAngleUnit ang_u);

STRESS_API int stress_model_get_segments(const StressModel* model);
STRESS_API int stress_model_set_segments(StressModel* model, int num_segments);

/* Model topology: joints & members
 * Note: Pointers returned by stress_model_get_joint/member/joint_load/member_load
 * are invalidated by subsequent add/insert/delete/load calls or stress_free().
 * Result pointers (displacements/reactions/member_forces) are invalidated by any
 * model mutation, reload, re-solve, or stress_free(). */
STRESS_API const Joint* stress_model_get_joint(const StressModel* model, int index);
STRESS_API int stress_model_get_num_joints(const StressModel* model);
STRESS_API int stress_model_get_max_joints(const StressModel* model);
STRESS_API int stress_model_add_joint(StressModel* model, int id, double x, double y,
                                      int is_support, const char* releases);
STRESS_API int stress_model_insert_joint(StressModel* model, int index, int id, double x, double y,
                                         int is_support, const char* releases);
STRESS_API int stress_model_update_joint(StressModel* model, int index, int id, double x, double y,
                                         int is_support, const char* releases);
STRESS_API int stress_model_add_joint_3d(StressModel* model, int id, double x, double y, double z,
                                         int is_support, const char* releases);
STRESS_API int stress_model_insert_joint_3d(StressModel* model, int index, int id, double x, double y,
                                            double z, int is_support, const char* releases);
STRESS_API int stress_model_update_joint_3d(StressModel* model, int index, int id, double x, double y,
                                            double z, int is_support, const char* releases);
STRESS_API int stress_model_set_joint_springs(StressModel* model, int index, const double springs[6]);
STRESS_API int stress_model_mirror_joint(StressModel* model, int new_id, int src_id,
                                         char axis, double plane_coord);
STRESS_API int stress_model_delete_joint(StressModel* model, int index);

STRESS_API const Member* stress_model_get_member(const StressModel* model, int index);
STRESS_API int stress_model_get_num_members(const StressModel* model);
STRESS_API int stress_model_get_max_members(const StressModel* model);
STRESS_API int stress_model_add_member(StressModel* model, int id, int j1_id, int j2_id,
                                       double az, double iy, double ix);
STRESS_API int stress_model_insert_member(StressModel* model, int index, int id, int j1_id, int j2_id,
                                          double az, double iy, double ix);
STRESS_API int stress_model_update_member(StressModel* model, int index, int id, int j1_id, int j2_id,
                                          double az, double iy, double ix);
STRESS_API int stress_model_add_member_3d(StressModel* model, int id, int j1_id, int j2_id,
                                          double ax, double ay, double az,
                                          double ix, double iy, double iz, double beta_deg);
STRESS_API int stress_model_insert_member_3d(StressModel* model, int index, int id, int j1_id, int j2_id,
                                             double ax, double ay, double az,
                                             double ix, double iy, double iz, double beta_deg);
STRESS_API int stress_model_update_member_3d(StressModel* model, int index, int id, int j1_id, int j2_id,
                                             double ax, double ay, double az,
                                             double ix, double iy, double iz, double beta_deg);
STRESS_API int stress_model_delete_member(StressModel* model, int index);
STRESS_API int stress_model_set_member_beta(StressModel* model, int index, double beta_deg);
STRESS_API int stress_model_set_member_E(StressModel* model, int index, double E);
STRESS_API int stress_model_set_member_G(StressModel* model, int index, double G);
STRESS_API int stress_model_set_member_cte(StressModel* model, int index, double cte);
STRESS_API int stress_model_set_member_density(StressModel* model, int index, double density);
STRESS_API int stress_model_set_member_releases(StressModel* model, int index,
                                                const char* start_releases,
                                                const char* end_releases);
STRESS_API int stress_model_set_member_segments(StressModel* model, int index, int num_segments);
STRESS_API int stress_model_set_member_section_girder(
    StressModel* model, int index,
    double bt, double tt, double hw, double tw, double bb, double tb);
STRESS_API int stress_model_set_member_section_channel(
    StressModel* model, int index,
    double bt, double tt, double hw, double tw, double bb, double tb);
STRESS_API int stress_model_set_member_section_angle(
    StressModel* model, int index, double la, double lb, double t);
STRESS_API int stress_model_set_member_section_aisc(
    StressModel* model, int index, const char* designation,
    double bt, double tt, double bb, double tb);

/* Load cases, combinations & loads */
STRESS_API size_t stress_model_get_num_load_cases(const StressModel* model);
STRESS_API size_t stress_model_get_active_load_case(const StressModel* model);
STRESS_API int stress_model_set_active_load_case(StressModel* model, size_t case_idx);
STRESS_API const char* stress_model_get_load_case_title(const StressModel* model, size_t case_idx);
STRESS_API int stress_model_set_load_case_title(
    StressModel* model, size_t case_idx, const char* title);
STRESS_API int stress_model_add_load_case(StressModel* model, const char* title);
STRESS_API int stress_model_delete_load_case(StressModel* model, size_t case_idx);
STRESS_API int stress_model_add_load_combination(
    StressModel* model, const char* title, const size_t* case_indices, const double* factors, size_t num_terms);
STRESS_API int stress_model_is_load_case_combination(const StressModel* model, size_t case_idx);
STRESS_API int stress_model_get_case_num_combination_terms(
    const StressModel* model, size_t case_idx);
STRESS_API int stress_model_get_case_combination_term(
    const StressModel* model, size_t case_idx, int index,
    size_t* out_src_case_idx, double* out_factor);

STRESS_API const JointLoad* stress_model_get_joint_load(const StressModel* model, int index);
STRESS_API int stress_model_get_num_joint_loads(const StressModel* model);
STRESS_API int stress_model_get_max_joint_loads(const StressModel* model);
STRESS_API int stress_model_get_case_num_joint_loads(
    const StressModel* model, size_t case_idx);
STRESS_API const JointLoad* stress_model_get_case_joint_load(
    const StressModel* model, size_t case_idx, int index);
STRESS_API int stress_model_get_case_num_joint_displacements(
    const StressModel* model, size_t case_idx);
STRESS_API int stress_model_get_case_joint_displacement(
    const StressModel* model, size_t case_idx, int index,
    int* out_jid, char* out_type, char* out_axis, double* out_magnitude);
STRESS_API int stress_model_add_joint_load(StressModel* model, int jid, char axis, double magnitude);
STRESS_API int stress_model_add_joint_load_ex(StressModel* model, int jid, char type, char axis,
                                              double magnitude);
STRESS_API int stress_model_add_joint_displacement(StressModel* model, int jid, char type, char axis,
                                                   double magnitude);
STRESS_API int stress_model_insert_joint_load(StressModel* model, int index, int jid, char axis,
                                              double magnitude);
STRESS_API int stress_model_update_joint_load(StressModel* model, int index, int jid, char axis,
                                              double magnitude);
STRESS_API int stress_model_delete_joint_load(StressModel* model, int index);

STRESS_API const MemberLoad* stress_model_get_member_load(const StressModel* model, int index);
STRESS_API int stress_model_get_num_member_loads(const StressModel* model);
STRESS_API int stress_model_get_max_member_loads(const StressModel* model);
STRESS_API int stress_model_get_case_num_member_loads(
    const StressModel* model, size_t case_idx);
STRESS_API const MemberLoad* stress_model_get_case_member_load(
    const StressModel* model, size_t case_idx, int index);
STRESS_API int stress_model_add_member_load(StressModel* model, int mid, char axis, char type,
                                            const double vals[4]);
STRESS_API int stress_model_add_member_load_inclined(StressModel* model, int mid, char axis,
                                                     char type, const double vals[4],
                                                     double angle_deg);
STRESS_API int stress_model_add_member_moment_load(StressModel* model, int mid, char axis,
                                                   double magnitude, double x1);
STRESS_API int stress_model_add_member_distortion(StressModel* model, int mid,
                                                  const double distortions[12]);
STRESS_API int stress_model_add_member_temp_load(StressModel* model, int mid, double delta_t);
STRESS_API int stress_model_add_member_shrinkage_load(StressModel* model, int mid, double strain);
STRESS_API int stress_model_add_member_selfweight(StressModel* model, int mid, char axis,
                                                  double factor);
STRESS_API int stress_model_add_member_global_load(StressModel* model, int mid, char axis,
                                                   char type, const double vals[4]);
STRESS_API int stress_model_insert_member_load(StressModel* model, int index, int mid, char axis,
                                               char type, const double vals[4]);
STRESS_API int stress_model_update_member_load(StressModel* model, int index, int mid, char axis,
                                               char type, const double vals[4]);
STRESS_API int stress_model_delete_member_load(StressModel* model, int index);

/* Analysis results & segment forces */
STRESS_API size_t stress_model_get_num_equations(const StressModel* model);
STRESS_API size_t stress_model_get_half_bandwidth(const StressModel* model);
STRESS_API size_t stress_model_get_banded_size(const StressModel* model);

STRESS_API const double* stress_model_get_displacements(const StressModel* model);
STRESS_API const double* stress_model_get_reactions(const StressModel* model);
STRESS_API const double* stress_model_get_member_forces(const StressModel* model);
STRESS_API const double* stress_model_get_displacements_6(const StressModel* model);
STRESS_API const double* stress_model_get_reactions_6(const StressModel* model);
STRESS_API const double* stress_model_get_member_forces_12(const StressModel* model);

STRESS_API const double* stress_model_get_case_displacements_6(const StressModel* model, size_t case_idx);
STRESS_API const double* stress_model_get_case_reactions_6(const StressModel* model, size_t case_idx);
STRESS_API const double* stress_model_get_case_member_forces_12(const StressModel* model, size_t case_idx);

STRESS_API size_t stress_model_get_num_member_segment_stations(
    const StressModel* model, size_t case_idx, int member_index);
STRESS_API const StressSegmentForce* stress_model_get_member_segment_forces(
    const StressModel* model, size_t case_idx, int member_index);
STRESS_API size_t stress_model_eval_member_segments(
    const StressModel* model, size_t case_idx, int member_index, int num_segments,
    StressSegmentForce* out_stations, size_t max_stations);

/* Standalone utilities: formatting, unit conversion, section calculators & plotting */
STRESS_API double stress_snap_zero(double value, int n_dec);
STRESS_API double stress_convert_value(
    double val, int len_exp, int force_exp, StressDimMode mode,
    StressLengthUnit from_len, StressForceUnit from_force, StressAngleUnit from_ang,
    StressLengthUnit to_len, StressForceUnit to_force, StressAngleUnit to_ang);

STRESS_API int stress_section_girder(
    double bt, double tt, double hw, double tw, double bb, double tb,
    StressSectionProps* out);
STRESS_API int stress_section_channel(
    double bt, double tt, double hw, double tw, double bb, double tb,
    StressSectionProps* out);
STRESS_API int stress_section_angle(
    double la, double lb, double t, StressSectionProps* out);
STRESS_API int stress_section_aisc(
    const char* designation, double bt, double tt, double bb, double tb,
    StressLengthUnit len_unit, StressSectionProps* out);

STRESS_API double stress_model_auto_disp_scale(
    const StressModel* model, size_t case_idx, double target_fraction);
STRESS_API int stress_model_compute_deformed_coords(
    const StressModel* model, size_t case_idx, double disp_scale, double* out_xyz);
STRESS_API int stress_project_point(
    StressPlotView view, double x, double y, double z, double* out_u, double* out_v);
STRESS_API int stress_model_project_joints(
    const StressModel* model, size_t case_idx, double disp_scale,
    StressPlotView view, double* out_uv);
STRESS_API int stress_compute_member_label(
    double u1, double v1, double u2, double v2, StressMemberLabelPlacement* out);
STRESS_API int stress_nice_axis_scale(
    double v_min, double v_max, int num_ticks, StressAxisScale* out);

#ifdef __cplusplus
}
#endif
