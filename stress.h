#pragma once

/**
 * @file stress.h
 * @brief Public C API for the CIVILSOFT STRESS Plus structural analysis solver.
 *
 * Supported structural systems are `"PLANE TRUSS"`, `"PLANE FRAME"`, `"PLANE GRID"`,
 * `"SPACE TRUSS"`, and `"SPACE FRAME"`, on coordinate planes `"XY"`, `"XZ"`, or `"YZ"`.
 *
 * Typical workflow:
 * 1. Create a model with stress_create().
 * 2. Populate it via stress_load_dat() / stress_load_stream() / stress_load_buffer(),
 *    or programmatically using the topology, section, material, and load mutators.
 * 3. Solve with stress_solve().
 * 4. Inspect displacements, reactions, member forces, or segment cuts.
 * 5. Release all resources with stress_free().
 *
 * Unit system:
 * - New models default to ::STRESS_LEN_INCHES, ::STRESS_FORCE_KIPS, and
 *   ::STRESS_ANGLE_DEGREES.
 * - Mutators convert input values from the current input units into the model's
 *   locked internal base units.
 * - Entity getters (`stress_joint_get_*`, `stress_member_get_*`, etc.) return
 *   values in the model's internal base units.
 * - Analysis results, segment forces, and plotting helpers return values in the
 *   model's output units (rotations in radians).
 *
 * Memory & pointer lifetime:
 * - All `const` pointers returned by getters are owned by ::StressModel and must
 *   not be freed by the caller.
 * - Entity pointers (`Joint*`, `Member*`, `JointLoad*`, `MemberLoad*`) are
 *   invalidated by subsequent add/insert/update/delete/load calls or stress_free().
 * - Result pointers (displacements, reactions, member forces, segment stations)
 *   are invalidated by any model mutation, reload, re-solve, or stress_free().
 *
 * Error handling:
 * - Fallible functions return `0` on success and `-1` (or `NULL` for pointer
 *   returns) on failure, recording details retrievable via
 *   stress_model_get_last_error() and stress_model_get_last_error_msg().
 */

#include <stddef.h>
#include <stdio.h>

#ifdef __cplusplus
extern "C" {
#endif

/* =========================================================================
 * Macros & Version Constants
 * ========================================================================= */

#if defined(STRESS_STATIC)
/** Public API symbol visibility/export attribute (static library build). */
  #define STRESS_API
#elif defined(_WIN32) || defined(__CYGWIN__)
  #if defined(STRESS_BUILDING_DLL)
/** Public API symbol visibility/export attribute (Windows DLL export). */
    #define STRESS_API __declspec(dllexport)
  #else
/** Public API symbol visibility/export attribute (Windows DLL import). */
    #define STRESS_API __declspec(dllimport)
  #endif
#elif defined(__GNUC__) || defined(__clang__)
/** Public API symbol visibility/export attribute (ELF/Mach-O default visibility). */
  #define STRESS_API __attribute__((visibility("default")))
#else
/** Public API symbol visibility/export attribute. */
  #define STRESS_API
#endif

/** Compile-time major version number of the STRESS library. */
#define STRESS_VERSION_MAJOR 1

/** Compile-time minor version number of the STRESS library. */
#define STRESS_VERSION_MINOR 2

/** Compile-time patch version number of the STRESS library. */
#define STRESS_VERSION_PATCH 0

/** Compile-time packed integer version (`MAJOR * 10000 + MINOR * 100 + PATCH`). */
#define STRESS_VERSION_INT 10200

/** Compile-time semantic version string (`"MAJOR.MINOR.PATCH"`). */
#define STRESS_VERSION "1.2.0"

/* =========================================================================
 * Enumerations
 * ========================================================================= */

/**
 * @brief Status and error codes reported by ::StressModel diagnostics.
 */
typedef enum StressError {
    STRESS_OK = 0,               /**< Operation succeeded with no error. */
    STRESS_ERR_INVALID_ARG,      /**< Null pointer, out-of-range index, or invalid argument. */
    STRESS_ERR_NOMEM,            /**< Memory allocation failed. */
    STRESS_ERR_IO,               /**< File open or stream read error. */
    STRESS_ERR_SYNTAX,           /**< Malformed `.DAT` input syntax. */
    STRESS_ERR_UNSUPPORTED_TYPE, /**< Unsupported structural system type or plane. */
    STRESS_ERR_DUPLICATE_ID,     /**< Duplicate joint or member ID. */
    STRESS_ERR_MISSING_REF,      /**< Reference to a nonexistent joint, member, or load case. */
    STRESS_ERR_GEOMETRY,         /**< Invalid coordinates, zero-length member, or bad section/spring. */
    STRESS_ERR_MATERIAL,         /**< Invalid material constant (`E <= 0`, `G < 0`, `cte <= 0`, etc.). */
    STRESS_ERR_LOAD,             /**< Invalid load definition or load combination reference. */
    STRESS_ERR_SINGULAR          /**< Unstable/singular stiffness matrix or numerical overflow. */
} StressError;

/**
 * @brief Supported length units for model input, output, and unit conversion.
 */
typedef enum StressLengthUnit {
    STRESS_LEN_INCHES = 0, /**< Inches (in). */
    STRESS_LEN_FEET   = 1, /**< Feet (ft). */
    STRESS_LEN_CM     = 2, /**< Centimeters (cm). */
    STRESS_LEN_METERS = 3  /**< Meters (m). */
} StressLengthUnit;

/**
 * @brief Supported force units for model input, output, and unit conversion.
 */
typedef enum StressForceUnit {
    STRESS_FORCE_LBS   = 0, /**< Pounds-force (lbf). */
    STRESS_FORCE_KIPS  = 1, /**< Kilopounds-force (kips, 1000 lbf). */
    STRESS_FORCE_TONS  = 2, /**< Short tons-force (2000 lbf). */
    STRESS_FORCE_KG    = 3, /**< Kilograms-force (kgf). */
    STRESS_FORCE_MTONS = 4  /**< Metric tons-force (1000 kgf). */
} StressForceUnit;

/**
 * @brief Supported angle units for member beta and inclined load angles.
 */
typedef enum StressAngleUnit {
    STRESS_ANGLE_DEGREES = 0, /**< Degrees (360 per full turn). */
    STRESS_ANGLE_GRADS   = 1  /**< Gradians (400 per full turn). */
} StressAngleUnit;

/**
 * @brief Dimensional scaling mode used by stress_convert_value().
 */
typedef enum StressDimMode {
    STRESS_DIM_L_OVER_F  = 1, /**< Scale by `L^len_exp / F^force_exp`. */
    STRESS_DIM_F_OVER_L  = 2, /**< Scale by `F^force_exp / L^len_exp`. */
    STRESS_DIM_L_TIMES_F = 3, /**< Scale by `L^len_exp * F^force_exp`. */
    STRESS_DIM_ANGLE     = 4  /**< Scale angle between ::StressAngleUnit values. */
} StressDimMode;

/**
 * @brief Cross-section definition kind stored on a ::Member.
 */
typedef enum StressSectionKind {
    STRESS_SEC_PRISMATIC = 0, /**< Direct prismatic properties (`ax, ay, az, ix, iy, iz`). */
    STRESS_SEC_GIRDER    = 1, /**< Built-up I/girder section (`bt, tt, hw, tw, bb, tb`). */
    STRESS_SEC_CHANNEL   = 2, /**< Built-up C/channel section (`bt, tt, hw, tw, bb, tb`). */
    STRESS_SEC_ANGLE     = 3, /**< L-angle section (`la, lb, t`). */
    STRESS_SEC_AISC      = 4  /**< AISC standard shape with optional cover plates (`bt, tt, bb, tb`). */
} StressSectionKind;

/**
 * @brief 3D-to-2D projection view used by plotting helpers.
 */
typedef enum StressPlotView {
    STRESS_VIEW_OBLIQUE_3D = 0, /**< Oblique 3D projection: `u = x - 0.8660254*z`, `v = y - 0.5*z`. */
    STRESS_VIEW_XY         = 1, /**< XY plane projection: `u = x`, `v = y`. */
    STRESS_VIEW_XZ         = 2, /**< XZ plane projection: `u = x`, `v = -z`. */
    STRESS_VIEW_YZ         = 3  /**< YZ plane projection: `u = -z`, `v = y`. */
} StressPlotView;

/**
 * @brief Bitmask flags controlling which result tables are marked for output/tabulation.
 */
enum {
    STRESS_TAB_DISPLACEMENTS = 1u << 0, /**< Include joint displacements table. */
    STRESS_TAB_REACTIONS     = 1u << 1, /**< Include support reactions table. */
    STRESS_TAB_FORCES        = 1u << 2, /**< Include member end forces table. */
    STRESS_TAB_ALL           = (1u << 0) | (1u << 1) | (1u << 2) /**< Include all result tables. */
};

/* =========================================================================
 * Opaque Handle Typedefs
 * ========================================================================= */

/**
 * @brief Opaque handle to a structural joint (node) owned by a ::StressModel.
 *
 * Obtained via stress_model_get_joint(). Invalidated by topology mutations,
 * model reloads, or stress_free().
 */
typedef struct Joint Joint;

/**
 * @brief Opaque handle to a structural member (frame/truss/grid element) owned by a ::StressModel.
 *
 * Obtained via stress_model_get_member(). Invalidated by topology mutations,
 * model reloads, or stress_free().
 */
typedef struct Member Member;

/**
 * @brief Opaque handle to a concentrated joint load owned by a ::StressModel load case.
 *
 * Obtained via stress_model_get_joint_load() or stress_model_get_case_joint_load().
 * Invalidated by load mutations, model reloads, or stress_free().
 */
typedef struct JointLoad JointLoad;

/**
 * @brief Opaque handle to a member load owned by a ::StressModel load case.
 *
 * Obtained via stress_model_get_member_load() or stress_model_get_case_member_load().
 * Invalidated by load mutations, model reloads, or stress_free().
 */
typedef struct MemberLoad MemberLoad;

/**
 * @brief Opaque handle to a complete structural analysis model, load cases, and solved results.
 *
 * Created with stress_create() and destroyed with stress_free().
 */
typedef struct StressModel StressModel;

/* =========================================================================
 * Value Struct Typedefs
 * ========================================================================= */

/**
 * @brief Computed cross-sectional geometric properties returned by section calculators.
 */
typedef struct StressSectionProps {
    double ax;    /**< Cross-sectional axial area. */
    double ay;    /**< Effective shear area along local Y axis (0 if unused). */
    double az;    /**< Effective shear area along local Z axis (0 if unused). */
    double ix;    /**< Torsional constant J about local X axis. */
    double iy;    /**< Second moment of area about local Y axis. */
    double iz;    /**< Second moment of area about local Z axis. */
    double y_bar; /**< Centroid Y offset from reference fiber. */
    double x_bar; /**< Centroid X offset from reference fiber. */
} StressSectionProps;

/**
 * @brief Internal member section forces evaluated at a single station along a member.
 */
typedef struct StressSegmentForce {
    double x;         /**< Station distance from member start joint in `[0, L]` (output length units). */
    double forces[6]; /**< Internal forces `[Fx, Fy, Fz, Mx, My, Mz]` at cut `x` (output force and force*length units). */
} StressSegmentForce;

/**
 * @brief 2D label midpoint, inclination angle, and unit normal offset for member annotations.
 */
typedef struct StressMemberLabelPlacement {
    double mid_u;     /**< Midpoint horizontal coordinate `(u1 + u2) / 2`. */
    double mid_v;     /**< Midpoint vertical coordinate `(v1 + v2) / 2`. */
    double angle_deg; /**< Acute inclination angle in `[0, 90]` degrees. */
    double offset_u;  /**< Unit normal horizontal component `sin(theta)`. */
    double offset_v;  /**< Unit normal vertical component `cos(theta)`. */
} StressMemberLabelPlacement;

/**
 * @brief Rounded plotting axis bounds and tick spacing computed by stress_nice_axis_scale().
 */
typedef struct StressAxisScale {
    double axis_min; /**< Rounded lower axis bound (`<= v_min`). */
    double axis_max; /**< Rounded upper axis bound (`>= v_max`). */
    double step;     /**< Nice tick interval `(axis_max - axis_min) / num_ticks`. */
    int num_ticks;   /**< Number of tick intervals between `axis_min` and `axis_max`. */
} StressAxisScale;

/* =========================================================================
 * Function Declarations
 * ========================================================================= */

/* Version & error diagnostics */

/**
 * @brief Return the runtime library version string (e.g. `"1.2.0"`).
 * @return Null-terminated static version string.
 */
STRESS_API const char* stress_version(void);

/**
 * @brief Return the runtime library major version number.
 * @return Major version integer.
 */
STRESS_API int stress_version_major(void);

/**
 * @brief Return the runtime library minor version number.
 * @return Minor version integer.
 */
STRESS_API int stress_version_minor(void);

/**
 * @brief Return the runtime library patch version number.
 * @return Patch version integer.
 */
STRESS_API int stress_version_patch(void);

/**
 * @brief Return the runtime packed integer version (`MAJOR * 10000 + MINOR * 100 + PATCH`).
 * @return Packed integer version.
 */
STRESS_API int stress_version_int(void);

/**
 * @brief Return the last error code recorded on @p model.
 * @param model Model handle (may be `NULL`, which returns ::STRESS_ERR_INVALID_ARG).
 * @return Last ::StressError code.
 */
STRESS_API StressError stress_model_get_last_error(const StressModel* model);

/**
 * @brief Return a human-readable message describing the last error on @p model.
 * @param model Model handle (if `NULL`, returns `"Invalid argument"`).
 * @return Null-terminated error message string (never `NULL`, owned by @p model or static).
 */
STRESS_API const char* stress_model_get_last_error_msg(const StressModel* model);

/**
 * @brief Convert a ::StressError code into a static human-readable string.
 * @param err Error code to format.
 * @return Null-terminated static description string.
 */
STRESS_API const char* stress_strerror(StressError err);

/* Model lifecycle, I/O & solver */

/**
 * @brief Allocate and initialize an empty ::StressModel.
 *
 * Initialized with 1 empty active load case (index `0`), `"XY"` plane,
 * `INCHES`/`KIPS`/`DEGREES` units, and ::STRESS_TAB_ALL.
 *
 * @return Newly allocated ::StressModel, or `NULL` on out-of-memory. Free with stress_free().
 */
STRESS_API StressModel* stress_create(void);

/**
 * @brief Reset @p model and parse a CIVILSOFT STRESS Plus `.DAT` file from disk.
 * @param model Target model handle.
 * @param filename Path to the `.DAT` file.
 * @return `0` on success, `-1` on I/O, syntax, or validation error.
 */
STRESS_API int stress_load_dat(StressModel* model, const char* filename);

/**
 * @brief Reset @p model and parse CIVILSOFT STRESS Plus `.DAT` input from a `FILE*` stream.
 * @param model Target model handle.
 * @param stream Readable `FILE*` stream positioned at the start of the `.DAT` input.
 * @return `0` on success, `-1` on I/O, syntax, or validation error.
 */
STRESS_API int stress_load_stream(StressModel* model, FILE* stream);

/**
 * @brief Reset @p model and parse CIVILSOFT STRESS Plus `.DAT` input from a memory buffer.
 * @param model Target model handle.
 * @param buffer Pointer to UTF-8/ASCII `.DAT` text (need not be null-terminated).
 * @param length Byte length of @p buffer.
 * @return `0` on success, `-1` on syntax or validation error.
 */
STRESS_API int stress_load_buffer(StressModel* model, const char* buffer, size_t length);

/**
 * @brief Assemble and solve all primary load cases, evaluate combinations, and compute segments.
 *
 * Solved displacements, reactions, member end forces, and segment stations are
 * converted into the model's current output units.
 *
 * @param model Model to solve.
 * @return `0` on success, `-1` on invalid model, singular matrix, or memory/overflow error.
 */
STRESS_API int stress_solve(StressModel* model);

/**
 * @brief Destroy @p model and free all associated memory.
 * @param model Model handle to free (no-op if `NULL`).
 */
STRESS_API void stress_free(StressModel* model);

/* Joint getters */

/**
 * @brief Return the user-assigned integer ID of @p joint.
 * @param joint Joint handle (returns `0` if `NULL`).
 * @return Joint ID.
 */
STRESS_API int stress_joint_get_id(const Joint* joint);

/**
 * @brief Return the X coordinate of @p joint in model base length units.
 * @param joint Joint handle (returns `0.0` if `NULL`).
 * @return X coordinate.
 */
STRESS_API double stress_joint_get_x(const Joint* joint);

/**
 * @brief Return the Y coordinate of @p joint in model base length units.
 * @param joint Joint handle (returns `0.0` if `NULL`).
 * @return Y coordinate.
 */
STRESS_API double stress_joint_get_y(const Joint* joint);

/**
 * @brief Return the Z coordinate of @p joint in model base length units.
 * @param joint Joint handle (returns `0.0` if `NULL`).
 * @return Z coordinate.
 */
STRESS_API double stress_joint_get_z(const Joint* joint);

/**
 * @brief Return whether @p joint is marked as a support (`1`) or free joint (`0`).
 * @param joint Joint handle (returns `0` if `NULL`).
 * @return Non-zero if support, `0` otherwise.
 */
STRESS_API int stress_joint_get_is_support(const Joint* joint);

/**
 * @brief Return the normalized support release string of @p joint (subset of `"FXFYFZMXMYMZ"`).
 * @param joint Joint handle (returns `NULL` if `NULL`).
 * @return Null-terminated release string owned by @p joint.
 */
STRESS_API const char* stress_joint_get_releases(const Joint* joint);

/**
 * @brief Return the 6-element support spring stiffness array `[k_uX, k_uY, k_uZ, k_rX, k_rY, k_rZ]`.
 * @param joint Joint handle (returns `NULL` if `NULL`).
 * @return Pointer to 6 `double`s in model base stiffness units, owned by @p joint.
 */
STRESS_API const double* stress_joint_get_springs(const Joint* joint);

/* Member getters */

/**
 * @brief Return the user-assigned integer ID of @p member.
 * @param member Member handle (returns `0` if `NULL`).
 * @return Member ID.
 */
STRESS_API int stress_member_get_id(const Member* member);

/**
 * @brief Return the start joint ID (`j1_id`) of @p member.
 * @param member Member handle (returns `0` if `NULL`).
 * @return Start joint ID.
 */
STRESS_API int stress_member_get_j1_id(const Member* member);

/**
 * @brief Return the end joint ID (`j2_id`) of @p member.
 * @param member Member handle (returns `0` if `NULL`).
 * @return End joint ID.
 */
STRESS_API int stress_member_get_j2_id(const Member* member);

/**
 * @brief Return the cross-sectional axial area `Ax` of @p member in base length^2 units.
 * @param member Member handle (returns `0.0` if `NULL`).
 * @return Axial area `Ax`.
 */
STRESS_API double stress_member_get_ax(const Member* member);

/**
 * @brief Return the shear area `Ay` along local Y of @p member in base length^2 units.
 * @param member Member handle (returns `0.0` if `NULL`).
 * @return Shear area `Ay`.
 */
STRESS_API double stress_member_get_ay(const Member* member);

/**
 * @brief Return the shear area `Az` along local Z of @p member in base length^2 units.
 * @param member Member handle (returns `0.0` if `NULL`).
 * @return Shear area `Az`.
 */
STRESS_API double stress_member_get_az(const Member* member);

/**
 * @brief Return the torsional constant `Ix` (`J`) of @p member in base length^4 units.
 * @param member Member handle (returns `0.0` if `NULL`).
 * @return Torsional constant `Ix`.
 */
STRESS_API double stress_member_get_ix(const Member* member);

/**
 * @brief Return the moment of inertia `Iy` about local Y of @p member in base length^4 units.
 * @param member Member handle (returns `0.0` if `NULL`).
 * @return Moment of inertia `Iy`.
 */
STRESS_API double stress_member_get_iy(const Member* member);

/**
 * @brief Return the moment of inertia `Iz` about local Z of @p member in base length^4 units.
 * @param member Member handle (returns `0.0` if `NULL`).
 * @return Moment of inertia `Iz`.
 */
STRESS_API double stress_member_get_iz(const Member* member);

/**
 * @brief Return the member roll angle `beta` in degrees.
 * @param member Member handle (returns `0.0` if `NULL`).
 * @return Roll angle `beta` in degrees.
 */
STRESS_API double stress_member_get_beta(const Member* member);

/**
 * @brief Return Young's modulus `E` of @p member in base stress units (`F / L^2`).
 * @param member Member handle (returns `0.0` if `NULL`).
 * @return Young's modulus `E`.
 */
STRESS_API double stress_member_get_E(const Member* member);

/**
 * @brief Return shear modulus `G` of @p member in base stress units (`F / L^2`).
 * @param member Member handle (returns `0.0` if `NULL`).
 * @return Shear modulus `G`.
 */
STRESS_API double stress_member_get_G(const Member* member);

/**
 * @brief Return the coefficient of thermal expansion `cte` of @p member.
 * @param member Member handle (returns `0.0` if `NULL`).
 * @return Thermal expansion coefficient `cte`.
 */
STRESS_API double stress_member_get_cte(const Member* member);

/**
 * @brief Return the weight density of @p member in base units (`F / L^3`).
 * @param member Member handle (returns `0.0` if `NULL`).
 * @return Weight density.
 */
STRESS_API double stress_member_get_density(const Member* member);

/**
 * @brief Return the normalized start-end release string of @p member (subset of `"FXFYFZMXMYMZ"`).
 * @param member Member handle (returns `NULL` if `NULL`).
 * @return Null-terminated release string owned by @p member.
 */
STRESS_API const char* stress_member_get_start_releases(const Member* member);

/**
 * @brief Return the normalized end-end release string of @p member (subset of `"FXFYFZMXMYMZ"`).
 * @param member Member handle (returns `NULL` if `NULL`).
 * @return Null-terminated release string owned by @p member.
 */
STRESS_API const char* stress_member_get_end_releases(const Member* member);

/**
 * @brief Return the per-member segment subdivision override (`0` if unset or disabled).
 * @param member Member handle (returns `0` if `NULL`).
 * @return Number of segments configured for @p member.
 */
STRESS_API int stress_member_get_segments(const Member* member);

/**
 * @brief Return the ::StressSectionKind used to define @p member's cross section.
 * @param member Member handle (returns ::STRESS_SEC_PRISMATIC if `NULL`).
 * @return Section kind enum value.
 */
STRESS_API StressSectionKind stress_member_get_section_kind(const Member* member);

/**
 * @brief Return the AISC shape designation of @p member (empty string for non-AISC sections).
 * @param member Member handle (returns `NULL` if `NULL`).
 * @return Null-terminated section name owned by @p member.
 */
STRESS_API const char* stress_member_get_section_name(const Member* member);

/**
 * @brief Return the 6-element section dimensions array in base length units.
 *
 * Layout by ::StressSectionKind: `[bt, tt, hw, tw, bb, tb]` for Girder/Channel,
 * `[la, lb, t, 0, 0, 0]` for Angle, `[bt, tt, bb, tb, 0, 0]` for AISC cover plates,
 * and all zeros for Prismatic.
 *
 * @param member Member handle (returns `NULL` if `NULL`).
 * @return Pointer to 6 `double`s owned by @p member.
 */
STRESS_API const double* stress_member_get_section_dims(const Member* member);

/* JointLoad getters */

/**
 * @brief Return the target joint ID of @p load.
 * @param load JointLoad handle (returns `0` if `NULL`).
 * @return Target joint ID.
 */
STRESS_API int stress_joint_load_get_jid(const JointLoad* load);

/**
 * @brief Return the load kind of @p load: `'F'` (force) or `'M'` (moment).
 * @param load JointLoad handle (returns `'\0'` if `NULL`).
 * @return Load kind character (`'F'` or `'M'`).
 */
STRESS_API char stress_joint_load_get_type(const JointLoad* load);

/**
 * @brief Return the global axis of @p load (`'X'`, `'Y'`, or `'Z'`).
 * @param load JointLoad handle (returns `'\0'` if `NULL`).
 * @return Axis character.
 */
STRESS_API char stress_joint_load_get_axis(const JointLoad* load);

/**
 * @brief Return the signed magnitude of @p load in model base force or moment units.
 * @param load JointLoad handle (returns `0.0` if `NULL`).
 * @return Load magnitude.
 */
STRESS_API double stress_joint_load_get_magnitude(const JointLoad* load);

/* MemberLoad getters */

/**
 * @brief Return the target member ID of @p load.
 * @param load MemberLoad handle (returns `0` if `NULL`).
 * @return Target member ID.
 */
STRESS_API int stress_member_load_get_mid(const MemberLoad* load);

/**
 * @brief Return the axis of @p load (`'X'`, `'Y'`, or `'Z'`).
 * @param load MemberLoad handle (returns `'\0'` if `NULL`).
 * @return Axis character.
 */
STRESS_API char stress_member_load_get_axis(const MemberLoad* load);

/**
 * @brief Return the member load type code.
 *
 * Codes: `'U'` uniform, `'C'` concentrated force, `'L'` linear/trapezoidal,
 * `'M'` concentrated moment, `'D'` end distortions, `'T'` temperature change,
 * `'S'` shrinkage strain, `'W'` self-weight factor, `'G'` global projected load.
 *
 * @param load MemberLoad handle (returns `'\0'` if `NULL`).
 * @return Load type character.
 */
STRESS_API char stress_member_load_get_type(const MemberLoad* load);

/**
 * @brief Return the 4-element parameter array `vals[4]` of @p load in model base units.
 *
 * Layout: `[w, la, lb, 0]` (`'U'`), `[P, x1, 0, 0]` (`'C'`), `[wa, wb, la, lb]` (`'L'`),
 * `[M, x1, 0, 0]` (`'M'`), `[delta_t, 0, 0, 0]` (`'T'`), `[strain, 0, 0, 0]` (`'S'`),
 * `[factor, 0, 0, 0]` (`'W'`).
 *
 * @param load MemberLoad handle (returns `NULL` if `NULL`).
 * @return Pointer to 4 `double`s owned by @p load.
 */
STRESS_API const double* stress_member_load_get_vals(const MemberLoad* load);

/**
 * @brief Return the inclination angle of @p load in degrees (`90.0` if perpendicular/unset).
 * @param load MemberLoad handle (returns `0.0` if `NULL`).
 * @return Inclination angle in degrees.
 */
STRESS_API double stress_member_load_get_angle(const MemberLoad* load);

/**
 * @brief Return the 12-element end distortion array of @p load in model base units.
 *
 * Layout: `[uX1, uY1, uZ1, rX1, rY1, rZ1, uX2, uY2, uZ2, rX2, rY2, rZ2]`.
 *
 * @param load MemberLoad handle (returns `NULL` if `NULL`).
 * @return Pointer to 12 `double`s owned by @p load.
 */
STRESS_API const double* stress_member_load_get_distortions(const MemberLoad* load);

/* Model properties, metadata & units (getters & setters; setters return 0 on success, -1 on error) */

/**
 * @brief Return the model title string.
 * @param model Model handle (returns `NULL` if `NULL`).
 * @return Null-terminated title string owned by @p model.
 */
STRESS_API const char* stress_model_get_title(const StressModel* model);

/**
 * @brief Set the model title string (truncated to 127 characters; `NULL` clears).
 * @param model Target model handle.
 * @param title New title string, or `NULL` to clear.
 * @return `0` on success, `-1` if @p model is `NULL`.
 */
STRESS_API int stress_model_set_title(StressModel* model, const char* title);

/**
 * @brief Return the bitmask of `STRESS_TAB_*` flags controlling output tabulation.
 * @param model Model handle (returns ::STRESS_TAB_ALL if `NULL`).
 * @return Tabulate bitmask.
 */
STRESS_API unsigned int stress_model_get_tabulate_mask(const StressModel* model);

/**
 * @brief Set the bitmask of `STRESS_TAB_*` flags controlling output tabulation.
 * @param model Target model handle.
 * @param mask Combination of ::STRESS_TAB_DISPLACEMENTS, ::STRESS_TAB_REACTIONS, ::STRESS_TAB_FORCES.
 * @return `0` on success, `-1` if @p model is `NULL` or @p mask contains unknown bits.
 */
STRESS_API int stress_model_set_tabulate_mask(StressModel* model, unsigned int mask);

/**
 * @brief Return the structural system type string (e.g. `"PLANE GRID"`, `"SPACE FRAME"`).
 * @param model Model handle (returns `NULL` if `NULL`).
 * @return Null-terminated type string owned by @p model.
 */
STRESS_API const char* stress_model_get_type(const StressModel* model);

/**
 * @brief Set the structural system type (`"PLANE TRUSS"`, `"PLANE FRAME"`, `"PLANE GRID"`, `"SPACE TRUSS"`, `"SPACE FRAME"`).
 * @param model Target model handle.
 * @param type Structural system type string.
 * @return `0` on success, `-1` if @p model or @p type is `NULL`.
 */
STRESS_API int stress_model_set_type(StressModel* model, const char* type);

/**
 * @brief Return the active coordinate plane string (`"XY"`, `"XZ"`, or `"YZ"`).
 * @param model Model handle (returns `NULL` if `NULL`).
 * @return Null-terminated plane string owned by @p model.
 */
STRESS_API const char* stress_model_get_plane(const StressModel* model);

/**
 * @brief Set the coordinate plane for 2D/grid systems (`"XY"`, `"XZ"`, or `"YZ"`, case-insensitive).
 * @param model Target model handle.
 * @param plane Coordinate plane string.
 * @return `0` on success, `-1` on invalid plane or `NULL` argument.
 */
STRESS_API int stress_model_set_plane(StressModel* model, const char* plane);

/**
 * @brief Return the model default Young's modulus `E` in base stress units (`F / L^2`).
 * @param model Model handle (returns `0.0` if `NULL`).
 * @return Default Young's modulus `E`.
 */
STRESS_API double stress_model_get_E(const StressModel* model);

/**
 * @brief Set the global Young's modulus `E` (`> 0`) in current input stress units.
 *
 * Converts @p E to base units, applies it to all existing members (clearing per-member
 * `E` overrides), and invalidates solved results.
 *
 * @param model Target model handle.
 * @param E Young's modulus (`> 0`).
 * @return `0` on success, `-1` on invalid value or `NULL` model.
 */
STRESS_API int stress_model_set_E(StressModel* model, double E);

/**
 * @brief Return the model default shear modulus `G` in base stress units (`F / L^2`).
 * @param model Model handle (returns `0.0` if `NULL`).
 * @return Default shear modulus `G`.
 */
STRESS_API double stress_model_get_G(const StressModel* model);

/**
 * @brief Set the global shear modulus `G` (`>= 0`) in current input stress units.
 *
 * Converts @p G to base units, applies it to all existing members (clearing per-member
 * `G` overrides), and invalidates solved results.
 *
 * @param model Target model handle.
 * @param G Shear modulus (`>= 0`).
 * @return `0` on success, `-1` on invalid value or `NULL` model.
 */
STRESS_API int stress_model_set_G(StressModel* model, double G);

/**
 * @brief Return the model default coefficient of thermal expansion `cte`.
 * @param model Model handle (returns `0.0` if `NULL`).
 * @return Default thermal expansion coefficient.
 */
STRESS_API double stress_model_get_cte(const StressModel* model);

/**
 * @brief Set the global coefficient of thermal expansion `cte` (`> 0`).
 *
 * Applies @p cte to all existing members (clearing per-member `cte` overrides)
 * and invalidates solved results.
 *
 * @param model Target model handle.
 * @param cte Thermal expansion coefficient (`> 0`).
 * @return `0` on success, `-1` on invalid value or `NULL` model.
 */
STRESS_API int stress_model_set_cte(StressModel* model, double cte);

/**
 * @brief Return the model default weight density in base units (`F / L^3`).
 * @param model Model handle (returns `0.0` if `NULL`).
 * @return Default weight density.
 */
STRESS_API double stress_model_get_density(const StressModel* model);

/**
 * @brief Set the global weight density (`>= 0`) in current input units (`F / L^3`).
 *
 * Converts @p density to base units, applies it to all existing members (clearing
 * per-member density overrides), and invalidates solved results.
 *
 * @param model Target model handle.
 * @param density Weight density (`>= 0`).
 * @return `0` on success, `-1` on invalid value or `NULL` model.
 */
STRESS_API int stress_model_set_density(StressModel* model, double density);

/**
 * @brief Return the current input length unit of @p model.
 * @param model Model handle (returns ::STRESS_LEN_INCHES if `NULL`).
 * @return Input ::StressLengthUnit.
 */
STRESS_API StressLengthUnit stress_model_get_input_length_unit(const StressModel* model);

/**
 * @brief Return the current input force unit of @p model.
 * @param model Model handle (returns ::STRESS_FORCE_KIPS if `NULL`).
 * @return Input ::StressForceUnit.
 */
STRESS_API StressForceUnit stress_model_get_input_force_unit(const StressModel* model);

/**
 * @brief Return the current input angle unit of @p model.
 * @param model Model handle (returns ::STRESS_ANGLE_DEGREES if `NULL`).
 * @return Input ::StressAngleUnit.
 */
STRESS_API StressAngleUnit stress_model_get_input_angle_unit(const StressModel* model);

/**
 * @brief Return the current output length unit of @p model.
 * @param model Model handle (returns ::STRESS_LEN_INCHES if `NULL`).
 * @return Output ::StressLengthUnit.
 */
STRESS_API StressLengthUnit stress_model_get_output_length_unit(const StressModel* model);

/**
 * @brief Return the current output force unit of @p model.
 * @param model Model handle (returns ::STRESS_FORCE_KIPS if `NULL`).
 * @return Output ::StressForceUnit.
 */
STRESS_API StressForceUnit stress_model_get_output_force_unit(const StressModel* model);

/**
 * @brief Return the current output angle unit of @p model.
 * @param model Model handle (returns ::STRESS_ANGLE_DEGREES if `NULL`).
 * @return Output ::StressAngleUnit.
 */
STRESS_API StressAngleUnit stress_model_get_output_angle_unit(const StressModel* model);

/**
 * @brief Set input units (and output units unless explicitly set via stress_model_set_output_units()).
 *
 * Also locks the model's internal base units if not yet locked by prior data entry.
 *
 * @param model Target model handle.
 * @param len_u Length unit.
 * @param force_u Force unit.
 * @param ang_u Angle unit.
 * @return `0` on success, `-1` on invalid unit enum or `NULL` model.
 */
STRESS_API int stress_model_set_units(StressModel* model, StressLengthUnit len_u, StressForceUnit force_u, StressAngleUnit ang_u);

/**
 * @brief Set the input units used to convert subsequent mutator arguments into base units.
 * @param model Target model handle.
 * @param len_u Input length unit.
 * @param force_u Input force unit.
 * @param ang_u Input angle unit.
 * @return `0` on success, `-1` on invalid unit enum or `NULL` model.
 */
STRESS_API int stress_model_set_input_units(StressModel* model, StressLengthUnit len_u, StressForceUnit force_u, StressAngleUnit ang_u);

/**
 * @brief Set the output units used for solved results, segment cuts, and plotting helpers.
 * @param model Target model handle.
 * @param len_u Output length unit.
 * @param force_u Output force unit.
 * @param ang_u Output angle unit.
 * @return `0` on success, `-1` on invalid unit enum or `NULL` model.
 */
STRESS_API int stress_model_set_output_units(StressModel* model, StressLengthUnit len_u, StressForceUnit force_u, StressAngleUnit ang_u);

/**
 * @brief Return the default member segment subdivision count (`0` if disabled).
 * @param model Model handle (returns `0` if `NULL`).
 * @return Default segment count.
 */
STRESS_API int stress_model_get_segments(const StressModel* model);

/**
 * @brief Set the default member segment subdivision count (`>= 0`; `0` disables).
 * @param model Target model handle.
 * @param num_segments Segment count (`>= 0`).
 * @return `0` on success, `-1` if @p model is `NULL` or @p num_segments `< 0`.
 */
STRESS_API int stress_model_set_segments(StressModel* model, int num_segments);

/* Model topology: joints & members */

/**
 * @brief Return a read-only pointer to the joint at 0-based array @p index.
 * @param model Model handle.
 * @param index 0-based joint index in `[0, stress_model_get_num_joints(model))`.
 * @return ::Joint pointer owned by @p model, or `NULL` if out of range.
 */
STRESS_API const Joint* stress_model_get_joint(const StressModel* model, int index);

/**
 * @brief Return the number of joints currently in @p model.
 * @param model Model handle (returns `0` if `NULL`).
 * @return Joint count.
 */
STRESS_API int stress_model_get_num_joints(const StressModel* model);

/**
 * @brief Return the current allocated capacity of the joint array in @p model.
 * @param model Model handle (returns `0` if `NULL`).
 * @return Allocated joint capacity.
 */
STRESS_API int stress_model_get_max_joints(const StressModel* model);

/**
 * @brief Append a 2D joint (`z = 0`) in current input length units.
 * @param model Target model handle.
 * @param id Unique integer joint ID.
 * @param x X coordinate in input length units.
 * @param y Y coordinate in input length units.
 * @param is_support Non-zero if joint is a support, `0` if free.
 * @param releases Optional released DOF string (tokens from `FX,FY,FZ,MX,MY,MZ`, or `NULL`/`""`).
 * @return `0` on success, `-1` on duplicate ID, invalid releases, or allocation failure.
 */
STRESS_API int stress_model_add_joint(StressModel* model, int id, double x, double y, int is_support, const char* releases);

/**
 * @brief Insert a 2D joint (`z = 0`) at 0-based @p index in current input length units.
 * @param model Target model handle.
 * @param index Insertion index in `[0, num_joints]`.
 * @param id Unique integer joint ID.
 * @param x X coordinate in input length units.
 * @param y Y coordinate in input length units.
 * @param is_support Non-zero if support, `0` if free.
 * @param releases Optional released DOF string (tokens from `FX,FY,FZ,MX,MY,MZ`, or `NULL`/`""`).
 * @return `0` on success, `-1` on invalid index, duplicate ID, or invalid releases.
 */
STRESS_API int stress_model_insert_joint(StressModel* model, int index, int id, double x, double y, int is_support, const char* releases);

/**
 * @brief Update the 2D coordinates and support attributes of the joint at @p index (preserving `z`).
 * @param model Target model handle.
 * @param index 0-based joint index in `[0, num_joints)`.
 * @param id Integer joint ID (must not collide with another joint).
 * @param x X coordinate in input length units.
 * @param y Y coordinate in input length units.
 * @param is_support Non-zero if support, `0` if free.
 * @param releases Optional released DOF string (tokens from `FX,FY,FZ,MX,MY,MZ`, or `NULL`/`""`).
 * @return `0` on success, `-1` on invalid index, duplicate ID, or invalid releases.
 */
STRESS_API int stress_model_update_joint(StressModel* model, int index, int id, double x, double y, int is_support, const char* releases);

/**
 * @brief Append a 3D joint in current input length units.
 * @param model Target model handle.
 * @param id Unique integer joint ID.
 * @param x X coordinate in input length units.
 * @param y Y coordinate in input length units.
 * @param z Z coordinate in input length units.
 * @param is_support Non-zero if support, `0` if free.
 * @param releases Optional released DOF string (tokens from `FX,FY,FZ,MX,MY,MZ`, or `NULL`/`""`).
 * @return `0` on success, `-1` on duplicate ID, invalid releases, or allocation failure.
 */
STRESS_API int stress_model_add_joint_3d(StressModel* model, int id, double x, double y, double z, int is_support, const char* releases);

/**
 * @brief Insert a 3D joint at 0-based @p index in current input length units.
 * @param model Target model handle.
 * @param index Insertion index in `[0, num_joints]`.
 * @param id Unique integer joint ID.
 * @param x X coordinate in input length units.
 * @param y Y coordinate in input length units.
 * @param z Z coordinate in input length units.
 * @param is_support Non-zero if support, `0` if free.
 * @param releases Optional released DOF string (tokens from `FX,FY,FZ,MX,MY,MZ`, or `NULL`/`""`).
 * @return `0` on success, `-1` on invalid index, duplicate ID, or invalid releases.
 */
STRESS_API int stress_model_insert_joint_3d(StressModel* model, int index, int id, double x, double y, double z, int is_support, const char* releases);

/**
 * @brief Update all 3D coordinates and support attributes of the joint at @p index (preserving springs).
 * @param model Target model handle.
 * @param index 0-based joint index in `[0, num_joints)`.
 * @param id Integer joint ID (must not collide with another joint).
 * @param x X coordinate in input length units.
 * @param y Y coordinate in input length units.
 * @param z Z coordinate in input length units.
 * @param is_support Non-zero if support, `0` if free.
 * @param releases Optional released DOF string (tokens from `FX,FY,FZ,MX,MY,MZ`, or `NULL`/`""`).
 * @return `0` on success, `-1` on invalid index, duplicate ID, or invalid releases.
 */
STRESS_API int stress_model_update_joint_3d(StressModel* model, int index, int id, double x, double y, double z, int is_support, const char* releases);

/**
 * @brief Set the 6 elastic spring stiffnesses `[k_uX, k_uY, k_uZ, k_rX, k_rY, k_rZ]` on joint @p index.
 *
 * Translational springs (`0..2`) are in input `F / L` units; rotational springs (`3..5`)
 * are in input `F * L` units (all values must be finite and `>= 0`).
 *
 * @param model Target model handle.
 * @param index 0-based joint index.
 * @param springs Array of 6 non-negative spring stiffnesses.
 * @return `0` on success, `-1` on invalid index or negative/non-finite stiffness.
 */
STRESS_API int stress_model_set_joint_springs(StressModel* model, int index, const double springs[6]);

/**
 * @brief Create a mirrored joint @p new_id by reflecting @p src_id across `axis = plane_coord`.
 *
 * Copies support, release, and spring attributes from @p src_id.
 *
 * @param model Target model handle.
 * @param new_id Unique ID for the newly created mirrored joint.
 * @param src_id Existing source joint ID to mirror.
 * @param axis Reflection plane normal axis (`'X'`, `'Y'`, or `'Z'`, case-insensitive).
 * @param plane_coord Coordinate of the mirror plane in model base units.
 * @return `0` on success, `-1` on missing source, duplicate @p new_id, or invalid axis.
 */
STRESS_API int stress_model_mirror_joint(StressModel* model, int new_id, int src_id, char axis, double plane_coord);

/**
 * @brief Delete the joint at 0-based @p index from @p model.
 * @param model Target model handle.
 * @param index 0-based joint index in `[0, num_joints)`.
 * @return `0` on success, `-1` on invalid index or `NULL` model.
 */
STRESS_API int stress_model_delete_joint(StressModel* model, int index);

/**
 * @brief Return a read-only pointer to the member at 0-based array @p index.
 * @param model Model handle.
 * @param index 0-based member index in `[0, stress_model_get_num_members(model))`.
 * @return ::Member pointer owned by @p model, or `NULL` if out of range.
 */
STRESS_API const Member* stress_model_get_member(const StressModel* model, int index);

/**
 * @brief Return the number of members currently in @p model.
 * @param model Model handle (returns `0` if `NULL`).
 * @return Member count.
 */
STRESS_API int stress_model_get_num_members(const StressModel* model);

/**
 * @brief Return the current allocated capacity of the member array in @p model.
 * @param model Model handle (returns `0` if `NULL`).
 * @return Allocated member capacity.
 */
STRESS_API int stress_model_get_max_members(const StressModel* model);

/**
 * @brief Append a `PLANE GRID` member with prismatic properties `(az, iy, ix)` in input length units.
 * @param model Target model handle.
 * @param id Unique integer member ID.
 * @param j1_id Start joint ID.
 * @param j2_id End joint ID.
 * @param az Shear area `Az` in input length^2 units.
 * @param iy Bending moment of inertia `Iy` in input length^4 units.
 * @param ix Torsional constant `Ix` (`J`) in input length^4 units.
 * @return `0` on success, `-1` on duplicate ID, invalid property, or allocation failure.
 */
STRESS_API int stress_model_add_member(StressModel* model, int id, int j1_id, int j2_id, double az, double iy, double ix);

/**
 * @brief Insert a `PLANE GRID` member at 0-based @p index in input length units.
 * @param model Target model handle.
 * @param index Insertion index in `[0, num_members]`.
 * @param id Unique integer member ID.
 * @param j1_id Start joint ID.
 * @param j2_id End joint ID.
 * @param az Shear area `Az` in input length^2 units.
 * @param iy Bending moment of inertia `Iy` in input length^4 units.
 * @param ix Torsional constant `Ix` (`J`) in input length^4 units.
 * @return `0` on success, `-1` on invalid index, duplicate ID, or invalid property.
 */
STRESS_API int stress_model_insert_member(StressModel* model, int index, int id, int j1_id, int j2_id, double az, double iy, double ix);

/**
 * @brief Update `PLANE GRID` properties `(id, j1_id, j2_id, az, iy, ix)` of member @p index.
 * @param model Target model handle.
 * @param index 0-based member index in `[0, num_members)`.
 * @param id Integer member ID (must not collide with another member).
 * @param j1_id Start joint ID.
 * @param j2_id End joint ID.
 * @param az Shear area `Az` in input length^2 units.
 * @param iy Bending moment of inertia `Iy` in input length^4 units.
 * @param ix Torsional constant `Ix` (`J`) in input length^4 units.
 * @return `0` on success, `-1` on invalid index, duplicate ID, or invalid property.
 */
STRESS_API int stress_model_update_member(StressModel* model, int index, int id, int j1_id, int j2_id, double az, double iy, double ix);

/**
 * @brief Append a 3D member with full section properties and roll angle `beta_deg`.
 * @param model Target model handle.
 * @param id Unique integer member ID.
 * @param j1_id Start joint ID.
 * @param j2_id End joint ID.
 * @param ax Axial area `Ax` in input length^2 units.
 * @param ay Shear area `Ay` in input length^2 units.
 * @param az Shear area `Az` in input length^2 units.
 * @param ix Torsional constant `Ix` (`J`) in input length^4 units.
 * @param iy Moment of inertia `Iy` in input length^4 units.
 * @param iz Moment of inertia `Iz` in input length^4 units.
 * @param beta_deg Member roll angle in current input angle units.
 * @return `0` on success, `-1` on duplicate ID, invalid property, or allocation failure.
 */
STRESS_API int stress_model_add_member_3d(StressModel* model, int id, int j1_id, int j2_id, double ax, double ay, double az, double ix, double iy, double iz, double beta_deg);

/**
 * @brief Insert a 3D member at 0-based @p index with full section properties and roll angle.
 * @param model Target model handle.
 * @param index Insertion index in `[0, num_members]`.
 * @param id Unique integer member ID.
 * @param j1_id Start joint ID.
 * @param j2_id End joint ID.
 * @param ax Axial area `Ax` in input length^2 units.
 * @param ay Shear area `Ay` in input length^2 units.
 * @param az Shear area `Az` in input length^2 units.
 * @param ix Torsional constant `Ix` (`J`) in input length^4 units.
 * @param iy Moment of inertia `Iy` in input length^4 units.
 * @param iz Moment of inertia `Iz` in input length^4 units.
 * @param beta_deg Member roll angle in current input angle units.
 * @return `0` on success, `-1` on invalid index, duplicate ID, or invalid property.
 */
STRESS_API int stress_model_insert_member_3d(StressModel* model, int index, int id, int j1_id, int j2_id, double ax, double ay, double az, double ix, double iy, double iz, double beta_deg);

/**
 * @brief Update all 3D properties of member @p index (preserving per-member material and releases).
 * @param model Target model handle.
 * @param index 0-based member index in `[0, num_members)`.
 * @param id Integer member ID (must not collide with another member).
 * @param j1_id Start joint ID.
 * @param j2_id End joint ID.
 * @param ax Axial area `Ax` in input length^2 units.
 * @param ay Shear area `Ay` in input length^2 units.
 * @param az Shear area `Az` in input length^2 units.
 * @param ix Torsional constant `Ix` (`J`) in input length^4 units.
 * @param iy Moment of inertia `Iy` in input length^4 units.
 * @param iz Moment of inertia `Iz` in input length^4 units.
 * @param beta_deg Member roll angle in current input angle units.
 * @return `0` on success, `-1` on invalid index, duplicate ID, or invalid property.
 */
STRESS_API int stress_model_update_member_3d(StressModel* model, int index, int id, int j1_id, int j2_id, double ax, double ay, double az, double ix, double iy, double iz, double beta_deg);

/**
 * @brief Delete the member at 0-based @p index from @p model.
 * @param model Target model handle.
 * @param index 0-based member index in `[0, num_members)`.
 * @return `0` on success, `-1` on invalid index or `NULL` model.
 */
STRESS_API int stress_model_delete_member(StressModel* model, int index);

/**
 * @brief Set the roll angle `beta` on member @p index in current input angle units.
 * @param model Target model handle.
 * @param index 0-based member index.
 * @param beta_deg Roll angle in current input angle units.
 * @return `0` on success, `-1` on invalid index or non-finite angle.
 */
STRESS_API int stress_model_set_member_beta(StressModel* model, int index, double beta_deg);

/**
 * @brief Override Young's modulus `E` (`> 0`) on member @p index in current input stress units.
 * @param model Target model handle.
 * @param index 0-based member index.
 * @param E Young's modulus (`> 0`).
 * @return `0` on success, `-1` on invalid index or material value.
 */
STRESS_API int stress_model_set_member_E(StressModel* model, int index, double E);

/**
 * @brief Override shear modulus `G` (`>= 0`) on member @p index in current input stress units.
 * @param model Target model handle.
 * @param index 0-based member index.
 * @param G Shear modulus (`>= 0`).
 * @return `0` on success, `-1` on invalid index or material value.
 */
STRESS_API int stress_model_set_member_G(StressModel* model, int index, double G);

/**
 * @brief Override thermal expansion coefficient `cte` (`> 0`) on member @p index.
 * @param model Target model handle.
 * @param index 0-based member index.
 * @param cte Thermal expansion coefficient (`> 0`).
 * @return `0` on success, `-1` on invalid index or material value.
 */
STRESS_API int stress_model_set_member_cte(StressModel* model, int index, double cte);

/**
 * @brief Override weight density (`>= 0`) on member @p index in current input units (`F / L^3`).
 * @param model Target model handle.
 * @param index 0-based member index.
 * @param density Weight density (`>= 0`).
 * @return `0` on success, `-1` on invalid index or material value.
 */
STRESS_API int stress_model_set_member_density(StressModel* model, int index, double density);

/**
 * @brief Set start and end member internal releases on member @p index.
 * @param model Target model handle.
 * @param index 0-based member index.
 * @param start_releases Start-end release string (tokens from `FX,FY,FZ,MX,MY,MZ`, or `NULL`/`""`).
 * @param end_releases End-end release string (tokens from `FX,FY,FZ,MX,MY,MZ`, or `NULL`/`""`).
 * @return `0` on success, `-1` on invalid index or unrecognized release token.
 */
STRESS_API int stress_model_set_member_releases(StressModel* model, int index, const char* start_releases, const char* end_releases);

/**
 * @brief Set per-member segment subdivision override on member @p index (`>= 0`).
 * @param model Target model handle.
 * @param index 0-based member index.
 * @param num_segments Segment count (`>= 0`).
 * @return `0` on success, `-1` on invalid index or negative count.
 */
STRESS_API int stress_model_set_member_segments(StressModel* model, int index, int num_segments);

/**
 * @brief Assign a built-up I/girder section to member @p index in current input length units.
 * @param model Target model handle.
 * @param index 0-based member index.
 * @param bt Top flange width (`>= 0`).
 * @param tt Top flange thickness (`>= 0`).
 * @param hw Web height (`> 0`).
 * @param tw Web thickness (`> 0`).
 * @param bb Bottom flange width (`>= 0`).
 * @param tb Bottom flange thickness (`>= 0`).
 * @return `0` on success, `-1` on invalid index or geometry.
 */
STRESS_API int stress_model_set_member_section_girder(StressModel* model, int index, double bt, double tt, double hw, double tw, double bb, double tb);

/**
 * @brief Assign a built-up C/channel section to member @p index in current input length units.
 * @param model Target model handle.
 * @param index 0-based member index.
 * @param bt Top flange width (`>= 0`).
 * @param tt Top flange thickness (`>= 0`).
 * @param hw Web height (`> 0`).
 * @param tw Web thickness (`> 0`).
 * @param bb Bottom flange width (`>= 0`).
 * @param tb Bottom flange thickness (`>= 0`).
 * @return `0` on success, `-1` on invalid index or geometry.
 */
STRESS_API int stress_model_set_member_section_channel(StressModel* model, int index, double bt, double tt, double hw, double tw, double bb, double tb);

/**
 * @brief Assign an L-angle section to member @p index in current input length units.
 * @param model Target model handle.
 * @param index 0-based member index.
 * @param la Vertical leg length (`> t`).
 * @param lb Horizontal leg length (`> t`).
 * @param t Leg thickness (`> 0`).
 * @return `0` on success, `-1` on invalid index or geometry.
 */
STRESS_API int stress_model_set_member_section_angle(StressModel* model, int index, double la, double lb, double t);

/**
 * @brief Assign an AISC standard shape with optional cover plates to member @p index.
 * @param model Target model handle.
 * @param index 0-based member index.
 * @param designation AISC designation (case-insensitive, e.g. `"W14X30"`).
 * @param bt Top cover plate width in input length units (`0` if none).
 * @param tt Top cover plate thickness in input length units (`0` if none).
 * @param bb Bottom cover plate width in input length units (`0` if none).
 * @param tb Bottom cover plate thickness in input length units (`0` if none).
 * @return `0` on success, `-1` on invalid index, unknown designation, or bad dimensions.
 */
STRESS_API int stress_model_set_member_section_aisc(StressModel* model, int index, const char* designation, double bt, double tt, double bb, double tb);

/* Load cases, combinations & loads */

/**
 * @brief Return the total number of load cases (primary + combinations) in @p model.
 * @param model Model handle (returns `0` if `NULL`).
 * @return Load case count.
 */
STRESS_API size_t stress_model_get_num_load_cases(const StressModel* model);

/**
 * @brief Return the 0-based index of the currently active load case in @p model.
 * @param model Model handle (returns `0` if `NULL`).
 * @return Active load case index.
 */
STRESS_API size_t stress_model_get_active_load_case(const StressModel* model);

/**
 * @brief Switch the active load case targeted by active-case load mutators and getters.
 * @param model Target model handle.
 * @param case_idx 0-based load case index in `[0, num_load_cases)`.
 * @return `0` on success, `-1` on out-of-range index or `NULL` model.
 */
STRESS_API int stress_model_set_active_load_case(StressModel* model, size_t case_idx);

/**
 * @brief Return the title of load case @p case_idx.
 * @param model Model handle.
 * @param case_idx 0-based load case index.
 * @return Null-terminated title string owned by @p model, or `NULL` if out of range.
 */
STRESS_API const char* stress_model_get_load_case_title(const StressModel* model, size_t case_idx);

/**
 * @brief Set the title of load case @p case_idx (truncated to 63 characters; `NULL` clears).
 * @param model Target model handle.
 * @param case_idx 0-based load case index.
 * @param title New title string, or `NULL` to clear.
 * @return `0` on success, `-1` on out-of-range index or `NULL` model.
 */
STRESS_API int stress_model_set_load_case_title(StressModel* model, size_t case_idx, const char* title);

/**
 * @brief Append a new primary load case and make it the active load case.
 * @param model Target model handle.
 * @param title Optional load case title (may be `NULL`).
 * @return `0` on success, `-1` on allocation failure or `NULL` model.
 */
STRESS_API int stress_model_add_load_case(StressModel* model, const char* title);

/**
 * @brief Delete load case @p case_idx, updating combination references and active case index.
 *
 * Models always retain at least one load case; fails if `num_load_cases <= 1`.
 *
 * @param model Target model handle.
 * @param case_idx 0-based load case index to delete.
 * @return `0` on success, `-1` if `num_load_cases <= 1` or @p case_idx is out of range.
 */
STRESS_API int stress_model_delete_load_case(StressModel* model, size_t case_idx);

/**
 * @brief Append a linear load combination case and make it the active load case.
 * @param model Target model handle.
 * @param title Optional combination title (may be `NULL`).
 * @param case_indices Array of @p num_terms existing load case indices (`< prev_num_load_cases`).
 * @param factors Array of @p num_terms scalar multipliers.
 * @param num_terms Number of terms in the combination.
 * @return `0` on success, `-1` on invalid index/factor or allocation failure.
 */
STRESS_API int stress_model_add_load_combination(StressModel* model, const char* title, const size_t* case_indices, const double* factors, size_t num_terms);

/**
 * @brief Return whether load case @p case_idx is a load combination (`1`) or primary case (`0`).
 * @param model Model handle.
 * @param case_idx 0-based load case index.
 * @return `1` if combination, `0` otherwise.
 */
STRESS_API int stress_model_is_load_case_combination(const StressModel* model, size_t case_idx);

/**
 * @brief Return the number of terms in load combination @p case_idx (`0` for primary cases).
 * @param model Model handle.
 * @param case_idx 0-based load case index.
 * @return Number of combination terms.
 */
STRESS_API int stress_model_get_case_num_combination_terms(const StressModel* model, size_t case_idx);

/**
 * @brief Retrieve combination term @p index of load combination @p case_idx.
 * @param model Model handle.
 * @param case_idx 0-based load case index.
 * @param index 0-based term index.
 * @param out_src_case_idx Optional output for referenced source load case index.
 * @param out_factor Optional output for term scalar factor.
 * @return `0` on success, `-1` if @p case_idx or @p index is out of range.
 */
STRESS_API int stress_model_get_case_combination_term(const StressModel* model, size_t case_idx, int index, size_t* out_src_case_idx, double* out_factor);

/**
 * @brief Return a read-only pointer to joint load @p index in the active load case.
 * @param model Model handle.
 * @param index 0-based joint load index in `[0, stress_model_get_num_joint_loads(model))`.
 * @return ::JointLoad pointer owned by @p model, or `NULL` if out of range.
 */
STRESS_API const JointLoad* stress_model_get_joint_load(const StressModel* model, int index);

/**
 * @brief Return the number of joint loads in the active load case.
 * @param model Model handle (returns `0` if `NULL`).
 * @return Joint load count in active load case.
 */
STRESS_API int stress_model_get_num_joint_loads(const StressModel* model);

/**
 * @brief Return the allocated joint load capacity of the active load case.
 * @param model Model handle (returns `0` if `NULL`).
 * @return Allocated joint load capacity.
 */
STRESS_API int stress_model_get_max_joint_loads(const StressModel* model);

/**
 * @brief Return the number of joint loads in load case @p case_idx.
 * @param model Model handle.
 * @param case_idx 0-based load case index.
 * @return Joint load count (`0` if out of range).
 */
STRESS_API int stress_model_get_case_num_joint_loads(const StressModel* model, size_t case_idx);

/**
 * @brief Return a read-only pointer to joint load @p index in load case @p case_idx.
 * @param model Model handle.
 * @param case_idx 0-based load case index.
 * @param index 0-based joint load index.
 * @return ::JointLoad pointer owned by @p model, or `NULL` if out of range.
 */
STRESS_API const JointLoad* stress_model_get_case_joint_load(const StressModel* model, size_t case_idx, int index);

/**
 * @brief Return the number of prescribed joint displacements in load case @p case_idx.
 * @param model Model handle.
 * @param case_idx 0-based load case index.
 * @return Prescribed joint displacement count (`0` if out of range).
 */
STRESS_API int stress_model_get_case_num_joint_displacements(const StressModel* model, size_t case_idx);

/**
 * @brief Retrieve prescribed joint displacement @p index in load case @p case_idx.
 * @param model Model handle.
 * @param case_idx 0-based load case index.
 * @param index 0-based joint displacement index.
 * @param out_jid Optional output for target joint ID.
 * @param out_type Optional output for `'F'` (translation) or `'M'` (rotation).
 * @param out_axis Optional output for `'X'`, `'Y'`, or `'Z'`.
 * @param out_magnitude Optional output for magnitude in model base units (radians for rotation).
 * @return `0` on success, `-1` if @p case_idx or @p index is out of range.
 */
STRESS_API int stress_model_get_case_joint_displacement(const StressModel* model, size_t case_idx, int index, int* out_jid, char* out_type, char* out_axis, double* out_magnitude);

/**
 * @brief Append a joint load to the active load case using `PLANE GRID` axis mapping.
 *
 * Axis `'Z'` creates a force (`'F'`); `'X'` or `'Y'` creates a moment (`'M'`).
 * Use stress_model_add_joint_load_ex() for general 2D/3D force/moment selection.
 *
 * @param model Target model handle.
 * @param jid Target joint ID.
 * @param axis Global axis (`'X'`, `'Y'`, or `'Z'`, case-insensitive).
 * @param magnitude Load magnitude in current input force or moment units.
 * @return `0` on success, `-1` on invalid axis/magnitude or allocation failure.
 */
STRESS_API int stress_model_add_joint_load(StressModel* model, int jid, char axis, double magnitude);

/**
 * @brief Append a joint force (`'F'`) or moment (`'M'`) along @p axis to the active load case.
 * @param model Target model handle.
 * @param jid Target joint ID.
 * @param type Load kind (`'F'` force or `'M'` moment, case-insensitive).
 * @param axis Global axis (`'X'`, `'Y'`, or `'Z'`, case-insensitive).
 * @param magnitude Load magnitude in current input force or moment units.
 * @return `0` on success, `-1` on invalid type/axis/magnitude or allocation failure.
 */
STRESS_API int stress_model_add_joint_load_ex(StressModel* model, int jid, char type, char axis, double magnitude);

/**
 * @brief Append a prescribed support displacement (`'F'`) or rotation (`'M'`) to the active load case.
 * @param model Target model handle.
 * @param jid Target support joint ID.
 * @param type Displacement kind (`'F'` translation in input length units, `'M'` rotation in radians).
 * @param axis Global axis (`'X'`, `'Y'`, or `'Z'`, case-insensitive).
 * @param magnitude Prescribed displacement or rotation value.
 * @return `0` on success, `-1` on invalid argument or allocation failure.
 */
STRESS_API int stress_model_add_joint_displacement(StressModel* model, int jid, char type, char axis, double magnitude);

/**
 * @brief Insert a joint load at 0-based @p index in the active load case (`PLANE GRID` mapping).
 * @param model Target model handle.
 * @param index Insertion index in `[0, num_joint_loads]`.
 * @param jid Target joint ID.
 * @param axis Global axis (`'X'`, `'Y'`, or `'Z'`).
 * @param magnitude Load magnitude in current input force or moment units.
 * @return `0` on success, `-1` on invalid index, axis, or magnitude.
 */
STRESS_API int stress_model_insert_joint_load(StressModel* model, int index, int jid, char axis, double magnitude);

/**
 * @brief Update joint load @p index in the active load case (`PLANE GRID` mapping).
 * @param model Target model handle.
 * @param index 0-based joint load index in `[0, num_joint_loads)`.
 * @param jid Target joint ID.
 * @param axis Global axis (`'X'`, `'Y'`, or `'Z'`).
 * @param magnitude Load magnitude in current input force or moment units.
 * @return `0` on success, `-1` on invalid index, axis, or magnitude.
 */
STRESS_API int stress_model_update_joint_load(StressModel* model, int index, int jid, char axis, double magnitude);

/**
 * @brief Delete joint load @p index from the active load case.
 * @param model Target model handle.
 * @param index 0-based joint load index in `[0, num_joint_loads)`.
 * @return `0` on success, `-1` on invalid index or `NULL` model.
 */
STRESS_API int stress_model_delete_joint_load(StressModel* model, int index);

/**
 * @brief Return a read-only pointer to member load @p index in the active load case.
 * @param model Model handle.
 * @param index 0-based member load index in `[0, stress_model_get_num_member_loads(model))`.
 * @return ::MemberLoad pointer owned by @p model, or `NULL` if out of range.
 */
STRESS_API const MemberLoad* stress_model_get_member_load(const StressModel* model, int index);

/**
 * @brief Return the number of member loads in the active load case.
 * @param model Model handle (returns `0` if `NULL`).
 * @return Member load count in active load case.
 */
STRESS_API int stress_model_get_num_member_loads(const StressModel* model);

/**
 * @brief Return the allocated member load capacity of the active load case.
 * @param model Model handle (returns `0` if `NULL`).
 * @return Allocated member load capacity.
 */
STRESS_API int stress_model_get_max_member_loads(const StressModel* model);

/**
 * @brief Return the number of member loads in load case @p case_idx.
 * @param model Model handle.
 * @param case_idx 0-based load case index.
 * @return Member load count (`0` if out of range).
 */
STRESS_API int stress_model_get_case_num_member_loads(const StressModel* model, size_t case_idx);

/**
 * @brief Return a read-only pointer to member load @p index in load case @p case_idx.
 * @param model Model handle.
 * @param case_idx 0-based load case index.
 * @param index 0-based member load index.
 * @return ::MemberLoad pointer owned by @p model, or `NULL` if out of range.
 */
STRESS_API const MemberLoad* stress_model_get_case_member_load(const StressModel* model, size_t case_idx, int index);

/**
 * @brief Append a local-axis member force load (`'U'`, `'C'`, or `'L'`) to the active load case.
 *
 * Parameter layout in @p vals (input units):
 * - `'U'` (uniform): `[w, la, lb, 0]` (`la == 0 && lb == 0` applies over full span).
 * - `'C'` (concentrated): `[P, x1, 0, 0]`.
 * - `'L'` (linear): `[wa, wb, la, lb]` (`la == 0 && lb == 0` applies over full span).
 *
 * @param model Target model handle.
 * @param mid Target member ID.
 * @param axis Local member axis (`'X'`, `'Y'`, or `'Z'`).
 * @param type Load type (`'U'`, `'C'`, or `'L'`).
 * @param vals 4-element parameter array.
 * @return `0` on success, `-1` on invalid argument or allocation failure.
 */
STRESS_API int stress_model_add_member_load(StressModel* model, int mid, char axis, char type, const double vals[4]);

/**
 * @brief Append an inclined local-axis member load (`'U'`, `'C'`, or `'L'`) to the active load case.
 * @param model Target model handle.
 * @param mid Target member ID.
 * @param axis Local transverse axis (`'X'`, `'Y'`, or `'Z'`).
 * @param type Load type (`'U'`, `'C'`, or `'L'`).
 * @param vals 4-element parameter array in input units.
 * @param angle_deg Inclination angle relative to member X axis in current input angle units.
 * @return `0` on success, `-1` on invalid argument or allocation failure.
 */
STRESS_API int stress_model_add_member_load_inclined(StressModel* model, int mid, char axis, char type, const double vals[4], double angle_deg);

/**
 * @brief Append a concentrated member moment load at distance @p x1 in the active load case.
 * @param model Target model handle.
 * @param mid Target member ID.
 * @param axis Local moment axis (`'X'`, `'Y'`, or `'Z'`).
 * @param magnitude Moment magnitude in current input moment units (`F * L`).
 * @param x1 Distance from member start joint in current input length units.
 * @return `0` on success, `-1` on invalid argument or allocation failure.
 */
STRESS_API int stress_model_add_member_moment_load(StressModel* model, int mid, char axis, double magnitude, double x1);

/**
 * @brief Append a 12-DOF member end distortion load to the active load case.
 * @param model Target model handle.
 * @param mid Target member ID.
 * @param distortions 12-element array `[uX1..rZ1, uX2..rZ2]` (translations in input length units, rotations in radians).
 * @return `0` on success, `-1` on invalid argument or allocation failure.
 */
STRESS_API int stress_model_add_member_distortion(StressModel* model, int mid, const double distortions[12]);

/**
 * @brief Append a uniform member temperature change load (`delta_t`) to the active load case.
 * @param model Target model handle.
 * @param mid Target member ID.
 * @param delta_t Uniform temperature change (uses member/model `cte`).
 * @return `0` on success, `-1` on non-finite value or allocation failure.
 */
STRESS_API int stress_model_add_member_temp_load(StressModel* model, int mid, double delta_t);

/**
 * @brief Append a member axial shrinkage/expansion strain load to the active load case.
 * @param model Target model handle.
 * @param mid Target member ID.
 * @param strain Dimensionless axial strain.
 * @return `0` on success, `-1` on non-finite value or allocation failure.
 */
STRESS_API int stress_model_add_member_shrinkage_load(StressModel* model, int mid, double strain);

/**
 * @brief Append a member self-weight load along global @p axis scaled by @p factor to the active load case.
 * @param model Target model handle.
 * @param mid Target member ID.
 * @param axis Global gravity axis (`'X'`, `'Y'`, or `'Z'`).
 * @param factor Dimensionless multiplier (e.g. `1.0` applies `-factor * density * Ax`).
 * @return `0` on success, `-1` on invalid axis, non-finite factor, or allocation failure.
 */
STRESS_API int stress_model_add_member_selfweight(StressModel* model, int mid, char axis, double factor);

/**
 * @brief Append a global-axis projected member load (`'U'`, `'C'`, or `'L'`) to the active load case.
 * @param model Target model handle.
 * @param mid Target member ID.
 * @param axis Global axis (`'X'`, `'Y'`, or `'Z'`).
 * @param type Projected load distribution (`'U'`, `'C'`, or `'L'`).
 * @param vals 4-element parameter array in input units.
 * @return `0` on success, `-1` on invalid argument or allocation failure.
 */
STRESS_API int stress_model_add_member_global_load(StressModel* model, int mid, char axis, char type, const double vals[4]);

/**
 * @brief Insert a local-axis member load at 0-based @p index in the active load case.
 * @param model Target model handle.
 * @param index Insertion index in `[0, num_member_loads]`.
 * @param mid Target member ID.
 * @param axis Local axis (`'X'`, `'Y'`, or `'Z'`).
 * @param type Load type (`'U'`, `'C'`, or `'L'`).
 * @param vals 4-element parameter array in input units.
 * @return `0` on success, `-1` on invalid index or argument.
 */
STRESS_API int stress_model_insert_member_load(StressModel* model, int index, int mid, char axis, char type, const double vals[4]);

/**
 * @brief Update local-axis member load @p index in the active load case.
 * @param model Target model handle.
 * @param index 0-based member load index in `[0, num_member_loads)`.
 * @param mid Target member ID.
 * @param axis Local axis (`'X'`, `'Y'`, or `'Z'`).
 * @param type Load type (`'U'`, `'C'`, or `'L'`).
 * @param vals 4-element parameter array in input units.
 * @return `0` on success, `-1` on invalid index or argument.
 */
STRESS_API int stress_model_update_member_load(StressModel* model, int index, int mid, char axis, char type, const double vals[4]);

/**
 * @brief Delete member load @p index from the active load case.
 * @param model Target model handle.
 * @param index 0-based member load index in `[0, num_member_loads)`.
 * @return `0` on success, `-1` on invalid index or `NULL` model.
 */
STRESS_API int stress_model_delete_member_load(StressModel* model, int index);

/* Analysis results & segment forces */

/**
 * @brief Return the number of active global stiffness equations from the last solve.
 * @param model Model handle (returns `0` if `NULL` or unsolved).
 * @return Number of equations.
 */
STRESS_API size_t stress_model_get_num_equations(const StressModel* model);

/**
 * @brief Return the stiffness matrix half-bandwidth from the last solve.
 * @param model Model handle (returns `0` if `NULL` or unsolved).
 * @return Half-bandwidth in equations.
 */
STRESS_API size_t stress_model_get_half_bandwidth(const StressModel* model);

/**
 * @brief Return the packed banded stiffness storage size (in `double` elements) from the last solve.
 * @param model Model handle (returns `0` if `NULL` or unsolved).
 * @return Banded storage element count.
 */
STRESS_API size_t stress_model_get_banded_size(const StressModel* model);

/**
 * @brief Return legacy 3-DOF-per-joint displacements `[uZ, rX, rY]` for load case `0` in output units.
 * @param model Model handle.
 * @return Pointer to `3 * num_joints` `double`s, or `NULL` if unsolved.
 */
STRESS_API const double* stress_model_get_displacements(const StressModel* model);

/**
 * @brief Return legacy 3-DOF-per-joint reactions `[FZ, MX, MY]` for load case `0` in output units.
 * @param model Model handle.
 * @return Pointer to `3 * num_joints` `double`s, or `NULL` if unsolved.
 */
STRESS_API const double* stress_model_get_reactions(const StressModel* model);

/**
 * @brief Return legacy 6-DOF-per-member end forces `[Fz1, Mx1, My1, Fz2, Mx2, My2]` for load case `0` in output units.
 * @param model Model handle.
 * @return Pointer to `6 * num_members` `double`s, or `NULL` if unsolved.
 */
STRESS_API const double* stress_model_get_member_forces(const StressModel* model);

/**
 * @brief Return 6-DOF-per-joint displacements `[uX, uY, uZ, rX, rY, rZ]` for load case `0` in output units.
 * @param model Model handle.
 * @return Pointer to `6 * num_joints` `double`s, or `NULL` if unsolved.
 */
STRESS_API const double* stress_model_get_displacements_6(const StressModel* model);

/**
 * @brief Return 6-DOF-per-joint reactions `[FX, FY, FZ, MX, MY, MZ]` for load case `0` in output units.
 * @param model Model handle.
 * @return Pointer to `6 * num_joints` `double`s, or `NULL` if unsolved.
 */
STRESS_API const double* stress_model_get_reactions_6(const StressModel* model);

/**
 * @brief Return 12-DOF-per-member end forces `[Fx1..Mz1, Fx2..Mz2]` for load case `0` in output units.
 * @param model Model handle.
 * @return Pointer to `12 * num_members` `double`s, or `NULL` if unsolved.
 */
STRESS_API const double* stress_model_get_member_forces_12(const StressModel* model);

/**
 * @brief Return 6-DOF-per-joint displacements `[uX, uY, uZ, rX, rY, rZ]` for @p case_idx in output units.
 * @param model Model handle.
 * @param case_idx 0-based load case index.
 * @return Pointer to `6 * num_joints` `double`s, or `NULL` if unsolved or out of range.
 */
STRESS_API const double* stress_model_get_case_displacements_6(const StressModel* model, size_t case_idx);

/**
 * @brief Return 6-DOF-per-joint reactions `[FX, FY, FZ, MX, MY, MZ]` for @p case_idx in output units.
 * @param model Model handle.
 * @param case_idx 0-based load case index.
 * @return Pointer to `6 * num_joints` `double`s, or `NULL` if unsolved or out of range.
 */
STRESS_API const double* stress_model_get_case_reactions_6(const StressModel* model, size_t case_idx);

/**
 * @brief Return 12-DOF-per-member end forces `[Fx1..Mz1, Fx2..Mz2]` for @p case_idx in output units.
 * @param model Model handle.
 * @param case_idx 0-based load case index.
 * @return Pointer to `12 * num_members` `double`s, or `NULL` if unsolved or out of range.
 */
STRESS_API const double* stress_model_get_case_member_forces_12(const StressModel* model, size_t case_idx);

/**
 * @brief Return the number of precomputed segment stations for @p member_index in @p case_idx.
 * @param model Model handle.
 * @param case_idx 0-based load case index.
 * @param member_index 0-based member index.
 * @return Station count (`0` if segments were disabled or model is unsolved).
 */
STRESS_API size_t stress_model_get_num_member_segment_stations(const StressModel* model, size_t case_idx, int member_index);

/**
 * @brief Return the precomputed ::StressSegmentForce array for @p member_index in @p case_idx.
 * @param model Model handle.
 * @param case_idx 0-based load case index.
 * @param member_index 0-based member index.
 * @return Pointer to station array in output units, or `NULL` if unavailable.
 */
STRESS_API const StressSegmentForce* stress_model_get_member_segment_forces(const StressModel* model, size_t case_idx, int member_index);

/**
 * @brief Evaluate internal forces at @p num_segments subdivisions plus load discontinuities on demand.
 *
 * Pass `out_stations = NULL` and `max_stations = 0` to query the total number of
 * stations needed before allocating the output buffer.
 *
 * @param model Solved model handle.
 * @param case_idx 0-based load case index.
 * @param member_index 0-based member index.
 * @param num_segments Number of equal subdivisions (`> 0`).
 * @param out_stations Caller-allocated output buffer (may be `NULL`).
 * @param max_stations Maximum elements writable to @p out_stations.
 * @return Total number of unique stations (including discontinuities), or `0` on error/unsolved.
 */
STRESS_API size_t stress_model_eval_member_segments(const StressModel* model, size_t case_idx, int member_index, int num_segments, StressSegmentForce* out_stations, size_t max_stations);

/* Standalone utilities: formatting, unit conversion, section calculators & plotting */

/**
 * @brief Snap near-zero floating-point values (`|value| <= 0.5 * 10^(-n_dec)`) to `0.0`.
 * @param value Input value.
 * @param n_dec Decimal precision threshold (`< 0` only normalizes `-0.0` to `0.0`).
 * @return Snapped value (or original if non-finite).
 */
STRESS_API double stress_snap_zero(double value, int n_dec);

/**
 * @brief Convert a scalar physical quantity between unit systems using ::StressDimMode.
 * @param val Input value to convert.
 * @param len_exp Exponent on length (`a`).
 * @param force_exp Exponent on force (`b`).
 * @param mode Dimensional combination mode (::StressDimMode).
 * @param from_len Source length unit.
 * @param from_force Source force unit.
 * @param from_ang Source angle unit.
 * @param to_len Target length unit.
 * @param to_force Target force unit.
 * @param to_ang Target angle unit.
 * @return Converted value, or `NAN` on invalid unit/mode enum.
 */
STRESS_API double stress_convert_value(double val, int len_exp, int force_exp, StressDimMode mode, StressLengthUnit from_len, StressForceUnit from_force, StressAngleUnit from_ang, StressLengthUnit to_len, StressForceUnit to_force, StressAngleUnit to_ang);

/**
 * @brief Compute geometric properties of a built-up I/girder section in consistent length units.
 * @param bt Top flange width (`>= 0`).
 * @param tt Top flange thickness (`>= 0`).
 * @param hw Web height (`> 0`).
 * @param tw Web thickness (`> 0`).
 * @param bb Bottom flange width (`>= 0`).
 * @param tb Bottom flange thickness (`>= 0`).
 * @param out Output ::StressSectionProps struct.
 * @return `0` on success, `-1` on `NULL` output or invalid dimensions.
 */
STRESS_API int stress_section_girder(double bt, double tt, double hw, double tw, double bb, double tb, StressSectionProps* out);

/**
 * @brief Compute geometric properties of a built-up C/channel section in consistent length units.
 * @param bt Top flange width (`>= 0`).
 * @param tt Top flange thickness (`>= 0`).
 * @param hw Web height (`> 0`).
 * @param tw Web thickness (`> 0`).
 * @param bb Bottom flange width (`>= 0`).
 * @param tb Bottom flange thickness (`>= 0`).
 * @param out Output ::StressSectionProps struct.
 * @return `0` on success, `-1` on `NULL` output or invalid dimensions.
 */
STRESS_API int stress_section_channel(double bt, double tt, double hw, double tw, double bb, double tb, StressSectionProps* out);

/**
 * @brief Compute geometric properties of an L-angle section in consistent length units.
 * @param la Vertical leg length (`> t`).
 * @param lb Horizontal leg length (`> t`).
 * @param t Leg thickness (`> 0`).
 * @param out Output ::StressSectionProps struct.
 * @return `0` on success, `-1` on `NULL` output or invalid dimensions.
 */
STRESS_API int stress_section_angle(double la, double lb, double t, StressSectionProps* out);

/**
 * @brief Look up an AISC standard shape (with optional cover plates) and compute properties in @p len_unit.
 * @param designation Case-insensitive AISC designation (e.g. `"W14X30"`).
 * @param bt Top cover plate width in @p len_unit (`0` if none).
 * @param tt Top cover plate thickness in @p len_unit (`0` if none).
 * @param bb Bottom cover plate width in @p len_unit (`0` if none).
 * @param tb Bottom cover plate thickness in @p len_unit (`0` if none).
 * @param len_unit Length unit of cover plate dimensions and output properties.
 * @param out Output ::StressSectionProps struct.
 * @return `0` on success, `-1` on unknown designation, `NULL` pointer, or bad dimensions.
 */
STRESS_API int stress_section_aisc(const char* designation, double bt, double tt, double bb, double tb, StressLengthUnit len_unit, StressSectionProps* out);

/**
 * @brief Compute an automatic displacement magnification factor for plotting deformed geometry.
 * @param model Solved model handle.
 * @param case_idx 0-based load case index.
 * @param target_fraction Desired max displacement as fraction of model bounding-box diagonal (defaults to `0.10` if `<= 0`).
 * @return Recommended scale factor (`1.0` if unsolved or zero displacement/diagonal).
 */
STRESS_API double stress_model_auto_disp_scale(const StressModel* model, size_t case_idx, double target_fraction);

/**
 * @brief Compute deformed 3D joint coordinates `(x + scale*uX, y + scale*uY, z + scale*uZ)` in output units.
 * @param model Solved model handle.
 * @param case_idx 0-based load case index.
 * @param disp_scale Displacement magnification factor.
 * @param out_xyz Caller buffer of at least `3 * num_joints` `double`s.
 * @return `0` on success, `-1` if unsolved, invalid argument, or `NULL` buffer.
 */
STRESS_API int stress_model_compute_deformed_coords(const StressModel* model, size_t case_idx, double disp_scale, double* out_xyz);

/**
 * @brief Project a 3D point `(x, y, z)` onto 2D `(u, v)` coordinates using @p view.
 * @param view Projection mode (::StressPlotView).
 * @param x 3D X coordinate.
 * @param y 3D Y coordinate.
 * @param z 3D Z coordinate.
 * @param out_u Output horizontal 2D coordinate.
 * @param out_v Output vertical 2D coordinate.
 * @return `0` on success, `-1` on invalid view, `NULL` pointer, or non-finite coordinate.
 */
STRESS_API int stress_project_point(StressPlotView view, double x, double y, double z, double* out_u, double* out_v);

/**
 * @brief Project all joints (undeformed if `disp_scale == 0.0`, deformed otherwise) onto 2D `(u, v)`.
 * @param model Model handle (must be solved if `disp_scale != 0.0`).
 * @param case_idx 0-based load case index.
 * @param disp_scale Displacement magnification factor (`0.0` projects undeformed geometry).
 * @param view Projection mode (::StressPlotView).
 * @param out_uv Caller buffer of at least `2 * num_joints` `double`s.
 * @return `0` on success, `-1` on invalid argument or unsolved model when `disp_scale != 0.0`.
 */
STRESS_API int stress_model_project_joints(const StressModel* model, size_t case_idx, double disp_scale, StressPlotView view, double* out_uv);

/**
 * @brief Compute midpoint, acute inclination angle, and unit normal offset for a 2D member label.
 * @param u1 Start joint 2D U coordinate.
 * @param v1 Start joint 2D V coordinate.
 * @param u2 End joint 2D U coordinate.
 * @param v2 End joint 2D V coordinate.
 * @param out Output ::StressMemberLabelPlacement struct.
 * @return `0` on success, `-1` on `NULL` output or non-finite coordinates.
 */
STRESS_API int stress_compute_member_label(double u1, double v1, double u2, double v2, StressMemberLabelPlacement* out);

/**
 * @brief Compute a human-readable axis scale with @p num_ticks intervals covering `[v_min, v_max]`.
 *
 * Selects step sizes from `{1, 2, 3, 4, 5, 6, 8} * 10^k`.
 *
 * @param v_min Minimum data value (`<= v_max`).
 * @param v_max Maximum data value (`>= v_min`).
 * @param num_ticks Desired number of tick intervals (`> 0`).
 * @param out Output ::StressAxisScale struct.
 * @return `0` on success, `-1` on invalid bounds, `num_ticks <= 0`, or `NULL` output.
 */
STRESS_API int stress_nice_axis_scale(double v_min, double v_max, int num_ticks, StressAxisScale* out);

#ifdef __cplusplus
}
#endif
