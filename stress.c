#include "stress.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <ctype.h>
#include <limits.h>
#include <stdint.h>
#include <stdarg.h>

#define MAX_LINE 256
#define STRESS_DOS_PI 3.141592653589793

struct Joint {
    int id;
    double x, y, z;
    int is_support;
    char releases[16]; // subset of "FXFYFZMXMYMZ"
    double springs[6]; // [k_uX, k_uY, k_uZ, k_rX, k_rY, k_rZ]
    int coord_2d;      // internal parser flag: 1 if parsed as 2 positional numbers
};

struct Member {
    int id;
    int j1_id, j2_id;
    double ax, ay, az;
    double ix, iy, iz;
    double beta;
    int has_E, has_G, has_cte, has_density;
    double E, G, cte, density;
    char start_releases[16];   // subset of "FXFYFZMXMYMZ"
    char end_releases[16];     // subset of "FXFYFZMXMYMZ"
    unsigned int release_mask; // bits 0..5 start FX..MZ, bits 6..11 end FX..MZ
    int has_segments;
    int segments;
    StressSectionKind section_kind;
    char section_name[32];
    double section_dims[6];
};

struct JointLoad {
    int jid;
    char type; // 'F' for FORCE, 'M' for MOMENT
    char axis; // 'Z', 'X', 'Y'
    double magnitude;
};

typedef struct {
    int jid;
    char type; // 'F' (displacement) or 'M' (rotation)
    char axis; // 'X', 'Y', 'Z'
    double magnitude;
} JointDisp;

struct MemberLoad {
    int mid;
    char axis;
    char type; // 'U' Uniform, 'C' Concentrated, 'L' Linear, 'M' Moment, 'D' Distortion, 'T' Temp, 'S' Shrinkage, 'W' Selfweight, 'G' Global
    int num_vals;
    double vals[4];
    int has_angle;
    double angle_deg;
    double dist[12];
};

typedef struct {
    size_t case_idx;
    double factor;
} CombTerm;

typedef struct {
    char title[64];
    int is_combination;

    JointLoad* joint_loads;
    int num_joint_loads;
    int max_joint_loads;

    JointDisp* joint_disps;
    int num_joint_disps;
    int max_joint_disps;

    MemberLoad* member_loads;
    int num_member_loads;
    int max_member_loads;

    CombTerm* comb_terms;
    int num_comb_terms;
    int max_comb_terms;

    double* displacements; // Legacy 3*num_joints (Z, RotX, RotY)
    double* reactions;     // Legacy 3*num_joints (Fz, Mx, My)
    double* member_forces; // Legacy 6*num_members: [Fz1, Mx1, My1, Fz2, Mx2, My2]

    double* displacements_6;  // 6*num_joints: [uX, uY, uZ, rX, rY, rZ]
    double* reactions_6;      // 6*num_joints: [FX, FY, FZ, MX, MY, MZ]
    double* member_forces_12; // 12*num_members: [Fx1,Fy1,Fz1,Mx1,My1,Mz1, Fx2,Fy2,Fz2,Mx2,My2,Mz2]

    struct {
        size_t count;
        StressSegmentForce* stations;
    } *member_segments;
    size_t num_member_segments;
} LoadCase;

struct StressModel {
    Joint* joints;
    int num_joints;
    int max_joints;

    Member* members;
    int num_members;
    int max_members;

    LoadCase* load_cases;
    size_t num_load_cases;
    size_t max_load_cases;
    size_t active_case;

    double E, G, cte, density;
    int has_E, has_G, has_cte, has_density;
    char type[32];
    char plane[8];

    StressLengthUnit base_len, in_len, out_len;
    StressForceUnit base_force, in_force, out_force;
    StressAngleUnit base_ang, in_ang, out_ang;
    int base_units_locked;
    int out_units_explicit;
    int segments;
    char title[128];
    unsigned int tabulate_mask;

    size_t num_equations;
    size_t half_bandwidth;
    size_t banded_size;

    StressError last_error;
    char last_error_msg[160];
};

const char* stress_version(void) { return STRESS_VERSION; }
int stress_version_major(void) { return STRESS_VERSION_MAJOR; }
int stress_version_minor(void) { return STRESS_VERSION_MINOR; }
int stress_version_patch(void) { return STRESS_VERSION_PATCH; }
int stress_version_int(void) { return STRESS_VERSION_INT; }

static int init_load_case(LoadCase* lc, const char* title) {
    memset(lc, 0, sizeof(*lc));
    if (title) snprintf(lc->title, sizeof(lc->title), "%.63s", title);
    lc->max_joint_loads = 16;
    lc->joint_loads = calloc((size_t)lc->max_joint_loads, sizeof(JointLoad));
    lc->max_member_loads = 16;
    lc->member_loads = calloc((size_t)lc->max_member_loads, sizeof(MemberLoad));
    if (!lc->joint_loads || !lc->member_loads) {
        free(lc->joint_loads);
        free(lc->member_loads);
        memset(lc, 0, sizeof(*lc));
        return -1;
    }
    return 0;
}

static void free_load_case_results(LoadCase* lc) {
    if (!lc) return;
    free(lc->displacements); lc->displacements = NULL;
    free(lc->reactions); lc->reactions = NULL;
    free(lc->member_forces); lc->member_forces = NULL;
    free(lc->displacements_6); lc->displacements_6 = NULL;
    free(lc->reactions_6); lc->reactions_6 = NULL;
    free(lc->member_forces_12); lc->member_forces_12 = NULL;
    if (lc->member_segments) {
        for (size_t i = 0; i < lc->num_member_segments; i++) {
            free(lc->member_segments[i].stations);
        }
        free(lc->member_segments);
        lc->member_segments = NULL;
    }
    lc->num_member_segments = 0;
}

static void free_load_case(LoadCase* lc) {
    if (!lc) return;
    free_load_case_results(lc);
    free(lc->joint_loads); lc->joint_loads = NULL;
    free(lc->joint_disps); lc->joint_disps = NULL;
    free(lc->member_loads); lc->member_loads = NULL;
    free(lc->comb_terms); lc->comb_terms = NULL;
    lc->num_joint_loads = lc->max_joint_loads = 0;
    lc->num_joint_disps = lc->max_joint_disps = 0;
    lc->num_member_loads = lc->max_member_loads = 0;
    lc->num_comb_terms = lc->max_comb_terms = 0;
}

static LoadCase* active_load_case_mut(StressModel* model) {
    if (!model || model->num_load_cases == 0 || model->active_case >= model->num_load_cases) {
        return NULL;
    }
    return &model->load_cases[model->active_case];
}

static const LoadCase* active_load_case_const(const StressModel* model) {
    if (!model || model->num_load_cases == 0 || model->active_case >= model->num_load_cases) {
        return NULL;
    }
    return &model->load_cases[model->active_case];
}

StressModel* stress_create(void) {
    StressModel* model = calloc(1, sizeof(StressModel));
    if (!model) return NULL;
    snprintf(model->plane, sizeof(model->plane), "XY");
    model->max_joints = 100;
    model->joints = calloc((size_t)model->max_joints, sizeof(Joint));
    model->max_members = 200;
    model->members = calloc((size_t)model->max_members, sizeof(Member));
    model->max_load_cases = 4;
    model->load_cases = calloc(model->max_load_cases, sizeof(LoadCase));
    if (!model->joints || !model->members || !model->load_cases ||
        init_load_case(&model->load_cases[0], "") != 0) {
        stress_free(model);
        return NULL;
    }
    model->num_load_cases = 1;
    model->active_case = 0;
    model->base_len = model->in_len = model->out_len = STRESS_LEN_INCHES;
    model->base_force = model->in_force = model->out_force = STRESS_FORCE_KIPS;
    model->base_ang = model->in_ang = model->out_ang = STRESS_ANGLE_DEGREES;
    model->tabulate_mask = STRESS_TAB_ALL;
    return model;
}

static int ensure_capacity(void** arr, int* cap, int count, size_t elem_size) {
    if (count < 0 || *cap < 0 || elem_size == 0 || count == INT_MAX) return -1;
    if (count < *cap) return 0;
    int new_cap;
    if (*cap > 0) {
        new_cap = (*cap > INT_MAX / 2) ? INT_MAX : (*cap * 2);
    } else {
        new_cap = 16;
    }
    if (new_cap <= count) new_cap = count + 1;
    if ((size_t)new_cap > SIZE_MAX / elem_size) return -1;
    void* tmp = realloc(*arr, (size_t)new_cap * elem_size);
    if (!tmp) return -1;
    *arr = tmp;
    *cap = new_cap;
    return 0;
}

static void trim(char* s) {
    char* p = s;
    size_t l = strlen(p);
    while (l > 0 && isspace((unsigned char)p[l - 1])) p[--l] = 0;
    while (*p && isspace((unsigned char)*p)) {
        p++;
        l--;
    }
    memmove(s, p, l + 1);
}

static int ci_eq(const char* a, const char* b) {
    while (*a && *b) {
        if (toupper((unsigned char)*a) != toupper((unsigned char)*b)) return 0;
        a++;
        b++;
    }
    return *a == '\0' && *b == '\0';
}

static int ci_prefix4(const char* tok, const char* prefix4) {
    for (int i = 0; i < 4; i++) {
        if (tok[i] == '\0' || prefix4[i] == '\0') return 0;
        if (toupper((unsigned char)tok[i]) != toupper((unsigned char)prefix4[i])) return 0;
    }
    return 1;
}

static int next_token(const char** p, char* out, size_t cap) {
    const char* s = *p;
    while (*s && (isspace((unsigned char)*s) || *s == ',')) s++;
    if (*s == '\0') {
        *p = s;
        return 0;
    }
    size_t len = 0;
    while (*s && !isspace((unsigned char)*s) && *s != ',') {
        if (len + 1 < cap) out[len++] = *s;
        s++;
    }
    out[len] = '\0';
    *p = s;
    return 1;
}

static int parse_mload_type(const char* s, char* out_type) {
    if (ci_eq(s, "UNIFORM") || ci_eq(s, "UNIF")) { *out_type = 'U'; return 0; }
    if (ci_eq(s, "CONCENTRATED") || ci_eq(s, "CONC")) { *out_type = 'C'; return 0; }
    if (ci_eq(s, "LINEAR") || ci_eq(s, "LINE")) { *out_type = 'L'; return 0; }
    return -1;
}

static int valid_len_unit(StressLengthUnit u) {
    return u >= STRESS_LEN_INCHES && u <= STRESS_LEN_METERS;
}

static int valid_force_unit(StressForceUnit u) {
    return u >= STRESS_FORCE_LBS && u <= STRESS_FORCE_MTONS;
}

static int valid_ang_unit(StressAngleUnit u) {
    return u >= STRESS_ANGLE_DEGREES && u <= STRESS_ANGLE_GRADS;
}

static double length_unit_factor(StressLengthUnit from, StressLengthUnit to) {
    if (from == to) return 1.0;
    if (from == STRESS_LEN_FEET && to == STRESS_LEN_INCHES) return 12.0;
    if (from == STRESS_LEN_INCHES && to == STRESS_LEN_FEET) return 1.0 / 12.0;
    if (from == STRESS_LEN_METERS && to == STRESS_LEN_CM) return 100.0;
    if (from == STRESS_LEN_CM && to == STRESS_LEN_METERS) return 0.01;
    if (from == STRESS_LEN_FEET && to == STRESS_LEN_METERS) return 0.3048;
    if (from == STRESS_LEN_METERS && to == STRESS_LEN_FEET) return 1.0 / 0.3048;
    if (from == STRESS_LEN_INCHES && to == STRESS_LEN_METERS) return 0.0254;
    if (from == STRESS_LEN_METERS && to == STRESS_LEN_INCHES) return 1.0 / 0.0254;
    static const double len_cm[4] = {2.54, 30.48, 1.0, 100.0};
    return len_cm[from] / len_cm[to];
}

static double force_unit_factor(StressForceUnit from, StressForceUnit to) {
    if (from == to) return 1.0;
    if (from == STRESS_FORCE_MTONS && to == STRESS_FORCE_KG) return 1000.0;
    if (from == STRESS_FORCE_KG && to == STRESS_FORCE_MTONS) return 0.001;
    if (from == STRESS_FORCE_TONS && to == STRESS_FORCE_KIPS) return 2.0;
    if (from == STRESS_FORCE_KIPS && to == STRESS_FORCE_TONS) return 0.5;
    if (from == STRESS_FORCE_MTONS && to == STRESS_FORCE_TONS) return 1.1025;
    if (from == STRESS_FORCE_TONS && to == STRESS_FORCE_MTONS) return 1.0 / 1.1025;
    static const double force_lbs[5] = {1.0, 1000.0, 2000.0, 2.205, 2205.0};
    return force_lbs[from] / force_lbs[to];
}

static double angle_unit_factor(StressAngleUnit from, StressAngleUnit to) {
    if (from == to) return 1.0;
    return (from == STRESS_ANGLE_GRADS) ? 0.9 : (10.0 / 9.0);
}

static double pow_int(double base, int exp) {
    if (exp == 0) return 1.0;
    int neg = (exp < 0);
    int n = neg ? -exp : exp;
    double res = 1.0;
    for (int i = 0; i < n; i++) res *= base;
    return neg ? (1.0 / res) : res;
}

double stress_convert_value(
    double val, int len_exp, int force_exp, StressDimMode mode,
    StressLengthUnit from_len, StressForceUnit from_force, StressAngleUnit from_ang,
    StressLengthUnit to_len, StressForceUnit to_force, StressAngleUnit to_ang) {
    if (!isfinite(val)) return val;
    if (!valid_len_unit(from_len) || !valid_len_unit(to_len) ||
        !valid_force_unit(from_force) || !valid_force_unit(to_force) ||
        !valid_ang_unit(from_ang) || !valid_ang_unit(to_ang)) {
        return NAN;
    }
    if (mode == STRESS_DIM_ANGLE) {
        return val * angle_unit_factor(from_ang, to_ang);
    }
    double l_fac = pow_int(length_unit_factor(from_len, to_len), len_exp);
    double f_fac = pow_int(force_unit_factor(from_force, to_force), force_exp);
    if (mode == STRESS_DIM_L_OVER_F) return val * (l_fac / f_fac);
    if (mode == STRESS_DIM_F_OVER_L) return val * (f_fac / l_fac);
    if (mode == STRESS_DIM_L_TIMES_F) return val * l_fac * f_fac;
    return NAN;
}

static void lock_base_units(StressModel* model) {
    if (model) model->base_units_locked = 1;
}

static double in_to_base(const StressModel* model, double val, int a, int b, StressDimMode mode) {
    if (!model || !isfinite(val)) return val;
    if (mode == STRESS_DIM_ANGLE) {
        return (model->in_ang == STRESS_ANGLE_DEGREES)
                   ? val
                   : val * angle_unit_factor(model->in_ang, STRESS_ANGLE_DEGREES);
    }
    if (model->in_len == model->base_len && model->in_force == model->base_force) return val;
    return stress_convert_value(val, a, b, mode,
                                model->in_len, model->in_force, model->in_ang,
                                model->base_len, model->base_force, STRESS_ANGLE_DEGREES);
}

static void clear_error(StressModel* model) {
    if (!model) return;
    model->last_error = STRESS_OK;
    model->last_error_msg[0] = '\0';
}

#if defined(__GNUC__) || defined(__clang__)
__attribute__((format(printf, 3, 4)))
#endif
static void set_error(StressModel* model, StressError err, const char* fmt, ...) {
    if (!model) return;
    model->last_error = err;
    if (fmt) {
        va_list ap;
        va_start(ap, fmt);
        vsnprintf(model->last_error_msg, sizeof(model->last_error_msg), fmt, ap);
        va_end(ap);
    } else {
        snprintf(model->last_error_msg, sizeof(model->last_error_msg), "%s", stress_strerror(err));
    }
}

const char* stress_strerror(StressError err) {
    switch (err) {
        case STRESS_OK: return "OK";
        case STRESS_ERR_INVALID_ARG: return "Invalid argument";
        case STRESS_ERR_NOMEM: return "Out of memory";
        case STRESS_ERR_IO: return "I/O error";
        case STRESS_ERR_SYNTAX: return "Syntax error";
        case STRESS_ERR_UNSUPPORTED_TYPE: return "Unsupported model type";
        case STRESS_ERR_DUPLICATE_ID: return "Duplicate entity ID";
        case STRESS_ERR_MISSING_REF: return "Missing referenced joint or member";
        case STRESS_ERR_GEOMETRY: return "Invalid geometry";
        case STRESS_ERR_MATERIAL: return "Invalid material constants";
        case STRESS_ERR_LOAD: return "Invalid load definition";
        case STRESS_ERR_SINGULAR: return "Singular stiffness matrix";
    }
    return "Unknown error";
}

StressError stress_model_get_last_error(const StressModel* model) {
    return model ? model->last_error : STRESS_ERR_INVALID_ARG;
}

const char* stress_model_get_last_error_msg(const StressModel* model) {
    if (!model) return "Invalid argument";
    if (model->last_error_msg[0] != '\0') return model->last_error_msg;
    return stress_strerror(model->last_error);
}

static void invalidate_results(StressModel* model) {
    if (!model) return;
    for (size_t i = 0; i < model->num_load_cases; i++) {
        free_load_case_results(&model->load_cases[i]);
    }
    model->num_equations = 0;
    model->half_bandwidth = 0;
    model->banded_size = 0;
}

static void reset_model(StressModel* model) {
    if (!model) return;
    invalidate_results(model);
    model->num_joints = 0;
    model->num_members = 0;
    for (size_t i = 1; i < model->num_load_cases; i++) {
        free_load_case(&model->load_cases[i]);
    }
    if (model->num_load_cases > 0) {
        LoadCase* lc = &model->load_cases[0];
        lc->title[0] = '\0';
        lc->is_combination = 0;
        lc->num_joint_loads = 0;
        lc->num_joint_disps = 0;
        lc->num_member_loads = 0;
        lc->num_comb_terms = 0;
        model->num_load_cases = 1;
    }
    model->active_case = 0;
    model->E = 0.0;
    model->G = 0.0;
    model->cte = 0.0;
    model->density = 0.0;
    model->has_E = 0;
    model->has_G = 0;
    model->has_cte = 0;
    model->has_density = 0;
    model->type[0] = '\0';
    snprintf(model->plane, sizeof(model->plane), "XY");
    model->base_len = model->in_len = model->out_len = STRESS_LEN_INCHES;
    model->base_force = model->in_force = model->out_force = STRESS_FORCE_KIPS;
    model->base_ang = model->in_ang = model->out_ang = STRESS_ANGLE_DEGREES;
    model->base_units_locked = 0;
    model->out_units_explicit = 0;
    model->segments = 0;
    model->title[0] = '\0';
    model->tabulate_mask = STRESS_TAB_ALL;
}

typedef struct {
    FILE* stream;
    const char* buffer;
    size_t length;
    size_t pos;
} LineSource;

static int read_line_dyn(LineSource* src, char** buf, size_t* cap) {
    if (!*buf) {
        *cap = MAX_LINE;
        *buf = malloc(*cap);
        if (!*buf) return -1;
    }
    if (src->stream) {
        size_t len = 0;
        (*buf)[0] = '\0';
        while (fgets(*buf + len, (int)(*cap - len), src->stream)) {
            len += strlen(*buf + len);
            if (len > 0 && (*buf)[len - 1] == '\n') return 1;
            if (feof(src->stream)) return 1;
            if (*cap >= (size_t)1048576) return -1;
            size_t new_cap = (*cap) * 2;
            if (new_cap > (size_t)1048576) new_cap = (size_t)1048576;
            char* tmp = realloc(*buf, new_cap);
            if (!tmp) return -1;
            *buf = tmp;
            *cap = new_cap;
        }
        return (len > 0) ? 1 : 0;
    }
    if (src->pos >= src->length) return 0;
    size_t start = src->pos;
    while (src->pos < src->length && src->buffer[src->pos] != '\n') {
        src->pos++;
    }
    size_t line_len = src->pos - start;
    if (src->pos < src->length && src->buffer[src->pos] == '\n') {
        src->pos++;
    }
    if (line_len >= (size_t)1048576) return -1;
    if (line_len + 1 > *cap) {
        size_t new_cap = *cap;
        while (new_cap < line_len + 1) new_cap *= 2;
        if (new_cap > (size_t)1048576) new_cap = (size_t)1048576;
        char* tmp = realloc(*buf, new_cap);
        if (!tmp) return -1;
        *buf = tmp;
        *cap = new_cap;
    }
    memcpy(*buf, src->buffer + start, line_len);
    (*buf)[line_len] = '\0';
    return 1;
}

typedef struct {
    int start, end;
    int has_thru;
    int is_all;
    int ex_start, ex_end;
} EntityRange;

static int parse_entity_range(StressModel* model, const char** p, int line_no, EntityRange* out) {
    memset(out, 0, sizeof(*out));
    out->ex_start = 1;
    out->ex_end = 0;
    char tok[64];
    const char* save = *p;
    if (!next_token(p, tok, sizeof(tok))) return 0;
    if (ci_eq(tok, "ALL")) {
        out->is_all = 1;
        out->start = 0;
        out->end = INT_MAX;
        out->has_thru = 1;
        char nxt[64];
        const char* p_chk = *p;
        if (next_token(&p_chk, nxt, sizeof(nxt)) &&
            (ci_eq(nxt, "BUT") || ci_prefix4(nxt, "EXCE"))) {
            next_token(p, nxt, sizeof(nxt));
            if (!next_token(p, nxt, sizeof(nxt))) {
                set_error(model, STRESS_ERR_SYNTAX, "Missing ID after ALL BUT on line %d", line_no);
                return -1;
            }
            char* ep = NULL;
            long e1 = strtol(nxt, &ep, 10);
            if (ep == nxt || *ep != '\0' || e1 < 0 || e1 > INT_MAX) {
                set_error(model, STRESS_ERR_SYNTAX, "Invalid ID '%s' after ALL BUT on line %d", nxt, line_no);
                return -1;
            }
            long e2 = e1;
            const char* p_chk2 = *p;
            if (next_token(&p_chk2, nxt, sizeof(nxt)) && ci_eq(nxt, "THRU")) {
                next_token(p, nxt, sizeof(nxt));
                if (!next_token(p, nxt, sizeof(nxt))) {
                    set_error(model, STRESS_ERR_SYNTAX, "Missing end ID after THRU on line %d", line_no);
                    return -1;
                }
                e2 = strtol(nxt, &ep, 10);
                if (ep == nxt || *ep != '\0' || e1 > e2 || e2 > INT_MAX) {
                    set_error(model, STRESS_ERR_SYNTAX, "Invalid THRU range on line %d", line_no);
                    return -1;
                }
            }
            out->ex_start = (int)e1;
            out->ex_end = (int)e2;
        }
        return 1;
    }
    char* ep = NULL;
    long s_id = strtol(tok, &ep, 10);
    if (ep == tok || *ep != '\0' || s_id < 0 || s_id > INT_MAX) {
        *p = save;
        return 0;
    }
    out->start = (int)s_id;
    out->end = (int)s_id;
    char nxt[64];
    const char* p_chk3 = *p;
    if (next_token(&p_chk3, nxt, sizeof(nxt)) && ci_eq(nxt, "THRU")) {
        next_token(p, nxt, sizeof(nxt));
        out->has_thru = 1;
        if (!next_token(p, nxt, sizeof(nxt))) {
            set_error(model, STRESS_ERR_SYNTAX, "Missing end ID after THRU on line %d", line_no);
            return -1;
        }
        long e_id = strtol(nxt, &ep, 10);
        if (ep == nxt || *ep != '\0' || s_id > e_id || e_id > INT_MAX) {
            set_error(model, STRESS_ERR_SYNTAX, "Invalid THRU range on line %d", line_no);
            return -1;
        }
        out->end = (int)e_id;
    }
    return 1;
}

static int entity_in_range(int id, const EntityRange* r) {
    if (id < r->start || id > r->end) return 0;
    if (id >= r->ex_start && id <= r->ex_end) return 0;
    return 1;
}

typedef struct {
    EntityRange range;
    int has_ax, has_ay, has_az;
    int has_ix, has_iy, has_iz;
    int has_beta;
    int has_segments;
    int has_sec_meta;
    double ax, ay, az;
    double ix, iy, iz;
    double beta;
    int segments;
    StressSectionKind section_kind;
    char section_name[32];
    double section_dims[6];
} PropRule;

typedef struct {
    EntityRange range;
    int rel[6];
    int has_spring[6];
    double spring[6];
} ReleaseRule;

typedef struct {
    EntityRange range;
    size_t case_idx;
    MemberLoad ml;
} MloadRule;

typedef struct {
    EntityRange range;
    int start_rel[6];
    int end_rel[6];
} MembReleaseRule;

static unsigned int release_str_to_mask6(const char* rel) {
    if (!rel) return 0U;
    static const char* const tags[6] = {"FX", "FY", "FZ", "MX", "MY", "MZ"};
    unsigned int mask = 0U;
    for (int c = 0; c < 6; c++) {
        if (strstr(rel, tags[c]) != NULL) mask |= (1U << c);
    }
    return mask;
}

static void sync_member_release_mask(Member* m) {
    if (!m) return;
    m->release_mask = release_str_to_mask6(m->start_releases) |
                      (release_str_to_mask6(m->end_releases) << 6);
}

typedef enum {
    STYPE_PLANE_TRUSS = 0,
    STYPE_PLANE_FRAME,
    STYPE_PLANE_GRID,
    STYPE_SPACE_TRUSS,
    STYPE_SPACE_FRAME
} StructType;

typedef enum {
    CPLANE_XY = 0,
    CPLANE_XZ,
    CPLANE_YZ
} CoordPlane;

static int parse_plane_str(const char* s, CoordPlane* out_plane, char norm[4]) {
    if (!s) return -1;
    if (ci_eq(s, "XY")) {
        if (out_plane) *out_plane = CPLANE_XY;
        if (norm) snprintf(norm, 4, "XY");
        return 0;
    }
    if (ci_eq(s, "XZ")) {
        if (out_plane) *out_plane = CPLANE_XZ;
        if (norm) snprintf(norm, 4, "XZ");
        return 0;
    }
    if (ci_eq(s, "YZ")) {
        if (out_plane) *out_plane = CPLANE_YZ;
        if (norm) snprintf(norm, 4, "YZ");
        return 0;
    }
    return -1;
}

static int resolve_structure_type(const StressModel* model, StructType* out_type,
                                  CoordPlane* out_plane, int active_dof[6]) {
    CoordPlane pl = CPLANE_XY;
    if (model->plane[0] != '\0') {
        if (parse_plane_str(model->plane, &pl, NULL) != 0) return -1;
    }

    StructType st = STYPE_PLANE_GRID;
    if (model->type[0] != '\0') {
        const char* p = model->type;
        char t1[32] = "", t2[32] = "", t3[32] = "", t4[32] = "";
        if (!next_token(&p, t1, sizeof(t1)) || !next_token(&p, t2, sizeof(t2))) return -1;
        int has_t3 = next_token(&p, t3, sizeof(t3));
        if (next_token(&p, t4, sizeof(t4))) return -1;

        if (ci_prefix4(t1, "PLAN")) {
            if (ci_prefix4(t2, "TRUS")) st = STYPE_PLANE_TRUSS;
            else if (ci_prefix4(t2, "FRAM")) st = STYPE_PLANE_FRAME;
            else if (ci_prefix4(t2, "GRID")) st = STYPE_PLANE_GRID;
            else return -1;
            if (has_t3 && parse_plane_str(t3, &pl, NULL) != 0) return -1;
        } else if (ci_prefix4(t1, "SPAC")) {
            if (has_t3) return -1;
            if (ci_prefix4(t2, "TRUS")) st = STYPE_SPACE_TRUSS;
            else if (ci_prefix4(t2, "FRAM")) st = STYPE_SPACE_FRAME;
            else return -1;
        } else {
            return -1;
        }
    }

    static const int plane_truss_dofs[3][6] = {
        {1, 1, 0, 0, 0, 0}, /* XY */
        {1, 0, 1, 0, 0, 0}, /* XZ */
        {0, 1, 1, 0, 0, 0}  /* YZ */
    };
    static const int plane_frame_dofs[3][6] = {
        {1, 1, 0, 0, 0, 1}, /* XY */
        {1, 0, 1, 0, 1, 0}, /* XZ */
        {0, 1, 1, 1, 0, 0}  /* YZ */
    };
    static const int plane_grid_dofs[3][6] = {
        {0, 0, 1, 1, 1, 0}, /* XY */
        {0, 1, 0, 1, 0, 1}, /* XZ */
        {1, 0, 0, 0, 1, 1}  /* YZ */
    };
    static const int space_truss_dofs[6] = {1, 1, 1, 0, 0, 0};
    static const int space_frame_dofs[6] = {1, 1, 1, 1, 1, 1};

    const int* src = NULL;
    switch (st) {
        case STYPE_PLANE_TRUSS: src = plane_truss_dofs[pl]; break;
        case STYPE_PLANE_FRAME: src = plane_frame_dofs[pl]; break;
        case STYPE_PLANE_GRID:  src = plane_grid_dofs[pl]; break;
        case STYPE_SPACE_TRUSS: src = space_truss_dofs; break;
        case STYPE_SPACE_FRAME: src = space_frame_dofs; break;
    }
    for (int i = 0; i < 6; i++) active_dof[i] = src[i];
    if (out_type) *out_type = st;
    if (out_plane) *out_plane = pl;
    return 0;
}

static int dof_index_from_kind_axis(char kind, char axis) {
    char k = (char)toupper((unsigned char)kind);
    char a = (char)toupper((unsigned char)axis);
    if (k == 'F') {
        if (a == 'X') return 0;
        if (a == 'Y') return 1;
        if (a == 'Z') return 2;
    } else if (k == 'M') {
        if (a == 'X') return 3;
        if (a == 'Y') return 4;
        if (a == 'Z') return 5;
    }
    return -1;
}

typedef struct {
    int start, end;
} ConstSpan;

typedef struct {
    char kind;      /* 'E', 'G', or 'P' (POISSON) */
    double val;
    int is_all;     /* 1 for ALL (span_count==0) or ALL BUT (span_count>0) */
    int span_offset;
    int span_count;
} ConstRule;

typedef struct {
    int has_E;
    int has_G_exp;
    int has_cte;
    int has_density;
    double E;
    double G;
    double nu;
    double cte;
    double density;
} MemMatAcc;

static int next_const_token(const char** p, char* out, size_t cap) {
    const char* s = *p;
    while (*s && (isspace((unsigned char)*s) || *s == ',')) s++;
    if (*s == '\0') {
        *p = s;
        return 0;
    }
    size_t len = 0;
    while (*s && !isspace((unsigned char)*s) && *s != ',') {
        if (len + 1 < cap) out[len++] = *s;
        s++;
    }
    out[len] = '\0';
    *p = s;
    return 1;
}

static int peek_const_token(const char* p, char* out, size_t cap) {
    return next_const_token(&p, out, cap);
}

static int is_const_kind(const char* tok, char* out_kind) {
    if (ci_eq(tok, "E")) { *out_kind = 'E'; return 1; }
    if (ci_eq(tok, "G")) { *out_kind = 'G'; return 1; }
    if (ci_prefix4(tok, "POIS")) { *out_kind = 'P'; return 1; }
    if (ci_eq(tok, "CTE") || ci_prefix4(tok, "ALPH") || ci_prefix4(tok, "TEMP")) {
        *out_kind = 'A'; return 1;
    }
    if (ci_prefix4(tok, "DENS") || ci_prefix4(tok, "WEIG") || ci_prefix4(tok, "GAMM")) {
        *out_kind = 'D'; return 1;
    }
    return 0;
}

static int parse_id_token(const char* tok, int* out_id) {
    char* ep = NULL;
    long v = strtol(tok, &ep, 10);
    if (ep == tok || *ep != '\0' || v < 0 || v > INT_MAX) return -1;
    *out_id = (int)v;
    return 0;
}

static int parse_const_spans(StressModel* model, const char** p, int line_no,
                             ConstSpan** spans, int* num_spans, int* max_spans,
                             int* out_count) {
    *out_count = 0;
    char tok[64];
    while (peek_const_token(*p, tok, sizeof(tok))) {
        char dummy = '\0';
        if (is_const_kind(tok, &dummy)) break;
        next_const_token(p, tok, sizeof(tok));
        int s_id = 0, e_id = 0;
        if (parse_id_token(tok, &s_id) != 0) {
            set_error(model, STRESS_ERR_SYNTAX,
                      "Invalid member ID '%s' in CONSTANTS on line %d", tok, line_no);
            return -1;
        }
        e_id = s_id;
        if (peek_const_token(*p, tok, sizeof(tok)) && ci_eq(tok, "THRU")) {
            next_const_token(p, tok, sizeof(tok));
            if (!next_const_token(p, tok, sizeof(tok))) {
                set_error(model, STRESS_ERR_SYNTAX,
                          "Missing end ID after THRU in CONSTANTS on line %d", line_no);
                return -1;
            }
            if (parse_id_token(tok, &e_id) != 0 || s_id > e_id) {
                set_error(model, STRESS_ERR_SYNTAX,
                          "Invalid THRU range in CONSTANTS on line %d", line_no);
                return -1;
            }
        }
        if (ensure_capacity((void**)spans, max_spans, *num_spans, sizeof(ConstSpan)) != 0) {
            set_error(model, STRESS_ERR_NOMEM, "Out of memory allocating constant spans");
            return -1;
        }
        (*spans)[(*num_spans)++] = (ConstSpan){.start = s_id, .end = e_id};
        (*out_count)++;
    }
    return 0;
}

static int parse_constants_line(StressModel* model, const char* p, int line_no,
                                ConstRule** rules, int* num_rules, int* max_rules,
                                ConstSpan** spans, int* num_spans, int* max_spans) {
    char tok[64];
    while (next_const_token(&p, tok, sizeof(tok))) {
        char kind = '\0';
        if (!is_const_kind(tok, &kind)) {
            set_error(model, STRESS_ERR_SYNTAX,
                      "Unexpected token '%s' in CONSTANTS on line %d", tok, line_no);
            return -1;
        }
        char val_tok[64];
        if (!next_const_token(&p, val_tok, sizeof(val_tok))) {
            set_error(model, STRESS_ERR_SYNTAX,
                      "Missing value for constant '%s' on line %d", tok, line_no);
            return -1;
        }
        char* ep = NULL;
        double val = strtod(val_tok, &ep);
        if (ep == val_tok || *ep != '\0' || !isfinite(val)) {
            set_error(model, STRESS_ERR_SYNTAX,
                      "Invalid numeric value '%s' in CONSTANTS on line %d", val_tok, line_no);
            return -1;
        }
        if (kind == 'P' && (1.0 + val <= 1e-12)) {
            set_error(model, STRESS_ERR_MATERIAL, "Invalid Poisson ratio %g", val);
            return -1;
        }
        lock_base_units(model);
        if (kind == 'E' || kind == 'G') {
            val = in_to_base(model, val, 2, 1, STRESS_DIM_F_OVER_L);
        } else if (kind == 'D') {
            val = in_to_base(model, val, 3, 1, STRESS_DIM_F_OVER_L);
        }
        if (!isfinite(val)) {
            set_error(model, STRESS_ERR_MATERIAL, "Overflow converting constant on line %d", line_no);
            return -1;
        }

        ConstRule cr = {.kind = kind, .val = val, .is_all = 0,
                        .span_offset = *num_spans, .span_count = 0};
        char next[64];
        char dummy = '\0';
        if (!peek_const_token(p, next, sizeof(next)) || is_const_kind(next, &dummy)) {
            cr.is_all = 1;
        } else if (ci_eq(next, "ALL")) {
            next_const_token(&p, next, sizeof(next));
            cr.is_all = 1;
            if (peek_const_token(p, next, sizeof(next)) &&
                (ci_eq(next, "BUT") || ci_prefix4(next, "EXCE"))) {
                next_const_token(&p, next, sizeof(next));
                if (parse_const_spans(model, &p, line_no, spans, num_spans, max_spans,
                                      &cr.span_count) != 0) {
                    return -1;
                }
                if (cr.span_count == 0) {
                    set_error(model, STRESS_ERR_SYNTAX,
                              "Missing member IDs after ALL BUT in CONSTANTS on line %d", line_no);
                    return -1;
                }
            }
        } else {
            if (parse_const_spans(model, &p, line_no, spans, num_spans, max_spans,
                                  &cr.span_count) != 0) {
                return -1;
            }
            if (cr.span_count == 0) {
                set_error(model, STRESS_ERR_SYNTAX,
                          "Missing member IDs in CONSTANTS on line %d", line_no);
                return -1;
            }
        }

        if (ensure_capacity((void**)rules, max_rules, *num_rules, sizeof(ConstRule)) != 0) {
            set_error(model, STRESS_ERR_NOMEM, "Out of memory allocating constant rules");
            return -1;
        }
        (*rules)[(*num_rules)++] = cr;
    }
    return 0;
}

static void apply_mat_rule(MemMatAcc* acc, char kind, double val) {
    if (kind == 'E') {
        acc->E = val;
        acc->has_E = 1;
    } else if (kind == 'G') {
        acc->G = val;
        acc->has_G_exp = 1;
    } else if (kind == 'P') {
        acc->nu = val;
        acc->has_G_exp = 0;
    } else if (kind == 'A') {
        acc->cte = val;
        acc->has_cte = 1;
    } else if (kind == 'D') {
        acc->density = val;
        acc->has_density = 1;
    }
}

static void append_release_tag(char* rel, size_t cap, const char* tag) {
    if (!strstr(rel, tag) && strlen(rel) + strlen(tag) < cap) {
        strcat(rel, tag);
    }
}

static int find_joint_index(const StressModel* model, int jid);
static int find_member_index(const StressModel* model, int mid);

static void remap_2d_joints_to_plane(StressModel* model) {
    CoordPlane pl = CPLANE_XY;
    if (model->plane[0] != '\0') parse_plane_str(model->plane, &pl, NULL);
    for (int i = 0; i < model->num_joints; i++) {
        Joint* j = &model->joints[i];
        if (!j->coord_2d) continue;
        if (pl == CPLANE_XZ) {
            j->z = j->y;
            j->y = 0.0;
        } else if (pl == CPLANE_YZ) {
            j->z = j->y;
            j->y = j->x;
            j->x = 0.0;
        }
        j->coord_2d = 0;
    }
}

static int mirror_joint_internal(StressModel* model, int new_id, int src_id,
                                 char axis, double plane_coord,
                                 int override_support, int support_val) {
    char ax = (char)toupper((unsigned char)axis);
    if ((ax != 'X' && ax != 'Y' && ax != 'Z') || !isfinite(plane_coord)) {
        set_error(model, STRESS_ERR_INVALID_ARG, "Invalid symmetry plane '%c' or coordinate", axis);
        return -1;
    }
    remap_2d_joints_to_plane(model);
    int src_idx = find_joint_index(model, src_id);
    if (src_idx < 0) {
        set_error(model, STRESS_ERR_MISSING_REF,
                  "Symmetry references missing source joint %d", src_id);
        return -1;
    }
    if (find_joint_index(model, new_id) >= 0) {
        set_error(model, STRESS_ERR_DUPLICATE_ID, "Duplicate joint ID %d", new_id);
        return -1;
    }
    Joint dst = model->joints[src_idx];
    dst.id = new_id;
    dst.coord_2d = 0;
    if (override_support) dst.is_support = support_val ? 1 : 0;
    if (ax == 'X') dst.x = 2.0 * plane_coord - dst.x;
    else if (ax == 'Y') dst.y = 2.0 * plane_coord - dst.y;
    else dst.z = 2.0 * plane_coord - dst.z;

    if (ensure_capacity((void**)&model->joints, &model->max_joints,
                        model->num_joints, sizeof(Joint)) != 0) {
        set_error(model, STRESS_ERR_NOMEM, "Out of memory allocating joints");
        return -1;
    }
    model->joints[model->num_joints++] = dst;
    return 0;
}

static int parse_spring_key(const char* tok, int* out_comp) {
    if (ci_eq(tok, "KX") || ci_eq(tok, "KFX")) { *out_comp = 0; return 1; }
    if (ci_eq(tok, "KY") || ci_eq(tok, "KFY")) { *out_comp = 1; return 1; }
    if (ci_eq(tok, "KZ") || ci_eq(tok, "KFZ")) { *out_comp = 2; return 1; }
    if (ci_eq(tok, "KMX") || ci_eq(tok, "KRX")) { *out_comp = 3; return 1; }
    if (ci_eq(tok, "KMY") || ci_eq(tok, "KRY")) { *out_comp = 4; return 1; }
    if (ci_eq(tok, "KMZ") || ci_eq(tok, "KRZ")) { *out_comp = 5; return 1; }
    return 0;
}

static int add_load_case_internal(StressModel* model, const char* title) {
    if (!model) return -1;
    if (model->num_load_cases >= model->max_load_cases) {
        size_t new_cap = model->max_load_cases ? model->max_load_cases * 2 : 4;
        LoadCase* tmp = realloc(model->load_cases, new_cap * sizeof(LoadCase));
        if (!tmp) {
            set_error(model, STRESS_ERR_NOMEM, "Out of memory allocating load cases");
            return -1;
        }
        model->load_cases = tmp;
        model->max_load_cases = new_cap;
    }
    LoadCase* lc = &model->load_cases[model->num_load_cases];
    if (init_load_case(lc, title) != 0) {
        set_error(model, STRESS_ERR_NOMEM, "Out of memory initializing load case");
        return -1;
    }
    model->active_case = model->num_load_cases;
    model->num_load_cases++;
    return 0;
}

int stress_section_girder(double bt, double tt, double hw, double tw,
                          double bb, double tb, StressSectionProps* out) {
    if (!out || !isfinite(bt) || !isfinite(tt) || !isfinite(hw) ||
        !isfinite(tw) || !isfinite(bb) || !isfinite(tb) ||
        bt < 0.0 || tt < 0.0 || hw <= 0.0 || tw <= 0.0 || bb < 0.0 || tb < 0.0) {
        return -1;
    }
    double at = bt * tt;
    double aw = tw * hw;
    double ab = bb * tb;
    double ax = at + aw + ab;
    if (ax <= 0.0) return -1;
    double y_bar = (at * (0.5 * tt) + aw * (tt + 0.5 * hw) + ab * (tt + hw + 0.5 * tb)) / ax;
    double dt = y_bar - 0.5 * tt;
    double dw = y_bar - tt - 0.5 * hw;
    double db = y_bar - tt - hw - 0.5 * tb;
    double iz = (bt * tt * tt * tt / 12.0 + at * dt * dt) +
                (tw * hw * hw * hw / 12.0 + aw * dw * dw) +
                (bb * tb * tb * tb / 12.0 + ab * db * db);
    double iy = (tt * bt * bt * bt + hw * tw * tw * tw + tb * bb * bb * bb) / 12.0;
    memset(out, 0, sizeof(*out));
    out->ax = ax;
    out->iz = iz;
    out->iy = iy;
    out->ix = iy + iz;
    out->y_bar = y_bar;
    out->x_bar = 0.0;
    return 0;
}

int stress_section_channel(double bt, double tt, double hw, double tw,
                           double bb, double tb, StressSectionProps* out) {
    if (!out || !isfinite(bt) || !isfinite(tt) || !isfinite(hw) ||
        !isfinite(tw) || !isfinite(bb) || !isfinite(tb) ||
        bt < 0.0 || tt < 0.0 || hw <= 0.0 || tw <= 0.0 || bb < 0.0 || tb < 0.0) {
        return -1;
    }
    double a[3] = {bt * tt, tw * hw, bb * tb};
    double ax = a[0] + a[1] + a[2];
    if (ax <= 0.0) return -1;
    double x[3] = {0.5 * bt, 0.5 * tw, 0.5 * bb};
    double y[3] = {0.5 * tt, tt + 0.5 * hw, tt + hw + 0.5 * tb};
    double iz_loc[3] = {bt * tt * tt * tt / 12.0, tw * hw * hw * hw / 12.0, bb * tb * tb * tb / 12.0};
    double iy_loc[3] = {tt * bt * bt * bt / 12.0, hw * tw * tw * tw / 12.0, tb * bb * bb * bb / 12.0};
    double x_bar = (a[0] * x[0] + a[1] * x[1] + a[2] * x[2]) / ax;
    double y_bar = (a[0] * y[0] + a[1] * y[1] + a[2] * y[2]) / ax;
    double iz = 0.0, iy = 0.0;
    for (int i = 0; i < 3; i++) {
        double dx = x[i] - x_bar;
        double dy = y[i] - y_bar;
        iz += iz_loc[i] + a[i] * dy * dy;
        iy += iy_loc[i] + a[i] * dx * dx;
    }
    memset(out, 0, sizeof(*out));
    out->ax = ax;
    out->iz = iz;
    out->iy = iy;
    out->ix = iy + iz;
    out->x_bar = x_bar;
    out->y_bar = y_bar;
    return 0;
}

int stress_section_angle(double la, double lb, double t, StressSectionProps* out) {
    if (!out || !isfinite(la) || !isfinite(lb) || !isfinite(t) ||
        t <= 0.0 || la <= t || lb <= t) {
        return -1;
    }
    double a1 = la * t;
    double x1 = 0.5 * t;
    double y1 = 0.5 * la;
    double iz1 = t * la * la * la / 12.0;
    double iy1 = la * t * t * t / 12.0;

    double w2 = lb - t;
    double a2 = w2 * t;
    double x2 = t + 0.5 * w2;
    double y2 = 0.5 * t;
    double iz2 = w2 * t * t * t / 12.0;
    double iy2 = t * w2 * w2 * w2 / 12.0;

    double ax = a1 + a2;
    double x_bar = (a1 * x1 + a2 * x2) / ax;
    double y_bar = (a1 * y1 + a2 * y2) / ax;
    double iz = (iz1 + a1 * (y1 - y_bar) * (y1 - y_bar)) +
                (iz2 + a2 * (y2 - y_bar) * (y2 - y_bar));
    double iy = (iy1 + a1 * (x1 - x_bar) * (x1 - x_bar)) +
                (iy2 + a2 * (x2 - x_bar) * (x2 - x_bar));
    memset(out, 0, sizeof(*out));
    out->ax = ax;
    out->iz = iz;
    out->iy = iy;
    out->ix = iy + iz;
    out->x_bar = x_bar;
    out->y_bar = y_bar;
    return 0;
}

typedef struct {
    const char* name;
    const char* series;
    double nom_depth;
    double weight_plf;
    double d;
    double y_top;
    double ax;
    double ix;
    double iy;
    double iz;
} AiscShape;

static const AiscShape k_aisc_shapes[] = {
    /* W shapes */
    {"W8X18",   "W",  8,  18,   8.14, 4.070,  5.26,  0.172,  7.97,   61.9},
    {"W8X24",   "W",  8,  24,   7.93, 3.965,  7.08,  0.346, 18.3,    82.7},
    {"W8X31",   "W",  8,  31,   8.00, 4.000,  9.13,  0.536, 37.1,   110.0},
    {"W8X48",   "W",  8,  48,   8.50, 4.250, 14.1,   1.96,  60.9,   184.0},
    {"W8X67",   "W",  8,  67,   9.00, 4.500, 19.7,   5.06,  88.6,   272.0},
    {"W10X22",  "W", 10,  22,  10.17, 5.085,  6.49,  0.239, 11.4,   118.0},
    {"W10X33",  "W", 10,  33,   9.73, 4.865,  9.71,  0.583, 36.6,   171.0},
    {"W10X45",  "W", 10,  45,  10.10, 5.050, 13.3,   1.51,  53.4,   248.0},
    {"W10X49",  "W", 10,  49,   9.98, 4.990, 14.4,   1.39,  93.4,   272.0},
    {"W10X68",  "W", 10,  68,  10.40, 5.200, 20.0,   3.56, 134.0,   394.0},
    {"W10X88",  "W", 10,  88,  10.84, 5.420, 25.9,   7.53, 179.0,   534.0},
    {"W12X26",  "W", 12,  26,  12.22, 6.110,  7.65,  0.300, 17.3,   204.0},
    {"W12X40",  "W", 12,  40,  11.94, 5.970, 11.7,   0.906, 44.1,   307.0},
    {"W12X50",  "W", 12,  50,  12.19, 6.095, 14.6,   1.71,  56.3,   391.0},
    {"W12X53",  "W", 12,  53,  12.06, 6.030, 15.6,   1.58,  95.8,   425.0},
    {"W12X65",  "W", 12,  65,  12.12, 6.060, 19.1,   2.18, 174.0,   533.0},
    {"W12X79",  "W", 12,  79,  12.38, 6.190, 23.2,   3.84, 216.0,   662.0},
    {"W12X96",  "W", 12,  96,  12.71, 6.355, 28.2,   6.85, 270.0,   833.0},
    {"W12X120", "W", 12, 120,  13.12, 6.560, 35.3,  12.9,  345.0,  1070.0},
    {"W14X22",  "W", 14,  22,  13.74, 6.870,  6.49,  0.208,  7.00,  199.0},
    {"W14X30",  "W", 14,  30,  13.84, 6.920,  8.85,  0.380, 19.6,   291.0},
    {"W14X48",  "W", 14,  48,  13.79, 6.895, 14.1,   1.45,  51.4,   484.0},
    {"W14X61",  "W", 14,  61,  13.89, 6.945, 17.9,   2.19, 107.0,   640.0},
    {"W14X82",  "W", 14,  82,  14.31, 7.155, 24.0,   5.07, 148.0,   881.0},
    {"W14X90",  "W", 14,  90,  14.02, 7.010, 26.5,   4.06, 362.0,   999.0},
    {"W14X120", "W", 14, 120,  14.48, 7.240, 35.3,   9.37, 495.0,  1380.0},
    {"W14X145", "W", 14, 145,  14.78, 7.390, 42.7,  15.2,  677.0,  1710.0},
    {"W14X211", "W", 14, 211,  15.72, 7.860, 62.0,  44.6, 1030.0,  2660.0},
    {"W16X26",  "W", 16,  26,  15.69, 7.845,  7.68,  0.262,  9.59,  301.0},
    {"W16X36",  "W", 16,  36,  15.86, 7.930, 10.6,   0.545, 24.5,   448.0},
    {"W16X50",  "W", 16,  50,  16.26, 8.130, 14.7,   1.52,  37.2,   659.0},
    {"W16X67",  "W", 16,  67,  16.33, 8.165, 19.7,   2.39, 119.0,   954.0},
    {"W18X35",  "W", 18,  35,  17.70, 8.850, 10.3,   0.506, 15.3,   510.0},
    {"W18X50",  "W", 18,  50,  17.99, 8.995, 14.7,   1.24,  40.1,   800.0},
    {"W18X76",  "W", 18,  76,  18.21, 9.105, 22.3,   2.83, 152.0,  1330.0},
    {"W18X106", "W", 18, 106,  18.73, 9.365, 31.1,   7.48, 220.0,  1910.0},
    {"W21X44",  "W", 21,  44,  20.66,10.330, 13.0,   0.770, 20.7,   843.0},
    {"W21X62",  "W", 21,  62,  20.99,10.495, 18.3,   1.83,  57.5,  1330.0},
    {"W21X93",  "W", 21,  93,  21.62,10.810, 27.3,   6.03,  92.9,  2070.0},
    {"W24X55",  "W", 24,  55,  23.57,11.785, 16.2,   1.18,  29.1,  1350.0},
    {"W24X68",  "W", 24,  68,  23.73,11.865, 20.1,   1.87,  70.4,  1830.0},
    {"W24X76",  "W", 24,  76,  23.92,11.960, 22.4,   2.68,  82.5,  2100.0},
    {"W24X104", "W", 24, 104,  24.06,12.030, 30.6,   4.72, 259.0,  3100.0},
    {"W27X84",  "W", 27,  84,  26.71,13.355, 24.8,   2.81, 106.0,  2850.0},
    {"W27X94",  "W", 27,  94,  26.92,13.460, 27.7,   4.03, 124.0,  3270.0},
    {"W27X114", "W", 27, 114,  27.29,13.645, 33.5,   7.33, 159.0,  4080.0},
    {"W30X99",  "W", 30,  99,  29.65,14.825, 29.1,   3.77, 128.0,  3990.0},
    {"W30X108", "W", 30, 108,  29.83,14.915, 31.7,   4.99, 146.0,  4470.0},
    {"W30X132", "W", 30, 132,  30.31,15.155, 38.9,   9.72, 196.0,  5770.0},
    {"W33X118", "W", 33, 118,  32.86,16.430, 34.7,   5.30, 187.0,  5900.0},
    {"W33X130", "W", 33, 130,  33.09,16.545, 38.3,   7.37, 218.0,  6710.0},
    {"W33X152", "W", 33, 152,  33.49,16.745, 44.7,  12.4,  273.0,  8160.0},
    {"W36X135", "W", 36, 135,  35.55,17.775, 39.7,   7.00, 225.0,  7800.0},
    {"W36X150", "W", 36, 150,  35.85,17.925, 44.2,  10.1,  270.0,  9040.0},
    {"W36X230", "W", 36, 230,  35.90,17.950, 67.6,  28.6,  940.0, 15000.0},
    {"W36X300", "W", 36, 300,  36.74,18.370, 88.3,  64.2, 1300.0, 20300.0},
    /* M shapes */
    {"M5X18.9", "M",  5,  18.9,  5.00, 2.500,  5.55,  0.351,  7.86,   24.1},
    {"M6X4.4",  "M",  6,   4.4,  6.00, 3.000,  1.29,  0.017,  0.390,   7.20},
    {"M6X20",   "M",  6,  20.0,  6.00, 3.000,  5.89,  0.371, 12.9,    39.0},
    {"M8X6.5",  "M",  8,   6.5,  8.00, 4.000,  1.92,  0.041,  0.943,  18.5},
    {"M10X9",   "M", 10,   9.0, 10.00, 5.000,  2.65,  0.064,  1.45,   38.8},
    {"M12X11.8", "M", 12, 11.8, 12.00, 6.000,  3.47,  0.097,  2.36,   71.9},
    /* S shapes */
    {"S6X12.5", "S",  6,  12.5,  6.00, 3.000,  3.67,  0.168,  1.82,   22.1},
    {"S8X18.4", "S",  8,  18.4,  8.00, 4.000,  5.41,  0.336,  3.73,   57.6},
    {"S10X25.4","S", 10,  25.4, 10.00, 5.000,  7.46,  0.604,  6.79,  124.0},
    {"S10X35",  "S", 10,  35.0, 10.00, 5.000, 10.3,   1.29,   8.36,  147.0},
    {"S12X31.8","S", 12,  31.8, 12.00, 6.000,  9.35,  0.901,  9.36,  218.0},
    {"S12X35",  "S", 12,  35.0, 12.00, 6.000, 10.3,   1.08,   9.87,  229.0},
    {"S12X50",  "S", 12,  50.0, 12.00, 6.000, 14.7,   2.82,  15.7,   305.0},
    {"S15X42.9","S", 15,  42.9, 15.00, 7.500, 12.6,   1.54,  14.4,   447.0},
    {"S15X50",  "S", 15,  50.0, 15.00, 7.500, 14.7,   2.12,  15.7,   486.0},
    {"S18X54.7","S", 18,  54.7, 18.00, 9.000, 16.1,   2.37,  20.8,   804.0},
    {"S18X70",  "S", 18,  70.0, 18.00, 9.000, 20.6,   4.15,  24.1,   926.0},
    {"S20X66",  "S", 20,  66.0, 20.00,10.000, 19.4,   3.58,  27.7,  1190.0},
    {"S20X96",  "S", 20,  96.0, 20.00,10.000, 28.2,   8.35,  50.2,  1670.0},
    {"S24X80",  "S", 24,  80.0, 24.00,12.000, 23.5,   4.91,  42.2,  2100.0},
    {"S24X100", "S", 24, 100.0, 24.00,12.000, 29.4,   7.58,  47.7,  2390.0},
    /* HP shapes */
    {"HP8X36",  "HP", 8,  36,   8.02, 4.010, 10.6,   0.774, 37.2,   119.0},
    {"HP10X42", "HP",10,  42,   9.70, 4.850, 12.4,   0.811, 71.7,   210.0},
    {"HP10X57", "HP",10,  57,   9.99, 4.995, 16.8,   1.97, 101.0,   294.0},
    {"HP12X53", "HP",12,  53,  11.78, 5.890, 15.5,   1.12, 127.0,   393.0},
    {"HP12X74", "HP",12,  74,  12.13, 6.065, 21.8,   2.98, 186.0,   569.0},
    {"HP14X73", "HP",14,  73,  13.61, 6.805, 21.4,   2.01, 261.0,   729.0},
    {"HP14X89", "HP",14,  89,  13.83, 6.915, 26.1,   3.52, 326.0,   904.0},
    {"HP14X117","HP",14, 117,  14.21, 7.105, 34.4,   8.02, 443.0,  1220.0},
    /* C shapes */
    {"C6X8.2",  "C",  6,   8.2,  6.00, 3.000,  2.40,  0.074,  0.693,  13.1},
    {"C6X13",   "C",  6,  13.0,  6.00, 3.000,  3.83,  0.237,  1.05,   17.4},
    {"C8X11.5", "C",  8,  11.5,  8.00, 4.000,  3.38,  0.130,  1.32,   32.6},
    {"C8X18.75","C",  8,  18.75, 8.00, 4.000,  5.51,  0.436,  1.98,   44.0},
    {"C10X15.3","C", 10,  15.3, 10.00, 5.000,  4.49,  0.209,  2.28,   67.4},
    {"C10X25",  "C", 10,  25.0, 10.00, 5.000,  7.35,  0.690,  3.36,   91.2},
    {"C10X30",  "C", 10,  30.0, 10.00, 5.000,  8.82,  1.22,   3.94,  103.0},
    {"C12X20.7","C", 12,  20.7, 12.00, 6.000,  6.09,  0.371,  3.88,  129.0},
    {"C12X25",  "C", 12,  25.0, 12.00, 6.000,  7.35,  0.541,  4.47,  144.0},
    {"C12X30",  "C", 12,  30.0, 12.00, 6.000,  8.82,  0.865,  5.14,  162.0},
    {"C15X33.9","C", 15,  33.9, 15.00, 7.500,  9.96,  1.01,   8.13,  315.0},
    {"C15X40",  "C", 15,  40.0, 15.00, 7.500, 11.8,   1.46,   9.23,  349.0},
    {"C15X50",  "C", 15,  50.0, 15.00, 7.500, 14.7,   2.66,  11.0,   404.0},
    /* MC shapes */
    {"MC6X15.3","MC", 6,  15.3,  6.00, 3.000,  4.50,  0.220,  4.97,   25.4},
    {"MC8X20",  "MC", 8,  20.0,  8.00, 4.000,  5.88,  0.415,  4.47,   54.5},
    {"MC10X22", "MC",10,  22.0, 10.00, 5.000,  6.45,  0.354,  6.10,  103.0},
    {"MC10X28.5","MC",10, 28.5, 10.00, 5.000,  8.37,  0.659, 11.4,   127.0},
    {"MC12X31", "MC",12,  31.0, 12.00, 6.000,  9.12,  0.692, 11.3,   203.0},
    {"MC12X45", "MC",12,  45.0, 12.00, 6.000, 13.2,   1.79,  15.8,   252.0},
    {"MC18X42.7","MC",18, 42.7, 18.00, 9.000, 12.6,   1.23,  14.4,   554.0},
    {"MC18X58", "MC",18,  58.0, 18.00, 9.000, 17.1,   2.83,  17.8,   676.0},
    /* L shapes (d = long leg, y_top = d - y_bar) */
    {"L3X3X1/4",    "L", 3,  4.9,  3.0, 2.158, 1.44, 0.031,  1.24,  1.24},
    {"L3X3X3/8",    "L", 3,  7.2,  3.0, 2.112, 2.11, 0.101,  1.76,  1.76},
    {"L3X3X1/2",    "L", 3,  9.4,  3.0, 2.068, 2.75, 0.233,  2.22,  2.22},
    {"L4X4X1/4",    "L", 4,  6.6,  4.0, 2.910, 1.94, 0.042,  3.04,  3.04},
    {"L4X4X3/8",    "L", 4,  9.8,  4.0, 2.860, 2.86, 0.136,  4.36,  4.36},
    {"L4X4X1/2",    "L", 4, 12.8,  4.0, 2.820, 3.75, 0.317,  5.56,  5.56},
    {"L4X3X1/4",    "L", 4,  5.8,  4.0, 2.760, 1.69, 0.036,  1.36,  2.77},
    {"L4X3X3/8",    "L", 4,  8.5,  4.0, 2.720, 2.48, 0.119,  1.92,  3.96},
    {"L4X3X1/2",    "L", 4, 11.1,  4.0, 2.670, 3.25, 0.275,  2.42,  5.05},
    {"L5X5X1/2",    "L", 5, 16.2,  5.0, 3.570, 4.75, 0.400, 11.3,  11.3},
    {"L5X3.5X3/8",  "L", 5, 10.4,  5.0, 3.390, 3.05, 0.145,  3.18,  7.78},
    {"L5X3.5X1/2",  "L", 5, 13.6,  5.0, 3.340, 4.00, 0.338,  4.05,  9.99},
    {"L6X6X1/2",    "L", 6, 19.6,  6.0, 4.320, 5.75, 0.483, 19.9,  19.9},
    {"L6X6X3/4",    "L", 6, 28.7,  6.0, 4.220, 8.44, 1.61,  28.2,  28.2},
    {"L6X4X3/8",    "L", 6, 12.3,  6.0, 4.060, 3.61, 0.171,  4.90, 13.5},
    {"L6X4X1/2",    "L", 6, 16.2,  6.0, 4.010, 4.75, 0.400,  6.27, 17.4},
    {"L6X4X3/4",    "L", 6, 23.6,  6.0, 3.920, 6.94, 1.33,   8.68, 24.5},
    {"L8X8X3/4",    "L", 8, 38.9,  8.0, 5.720, 11.4, 2.17,  69.7,  69.7},
    {"L8X6X1/2",    "L", 8, 23.0,  8.0, 5.530,  6.75, 0.567, 21.7,  44.3},
    {"L8X6X3/4",    "L", 8, 33.8,  8.0, 5.440,  9.94, 1.89,  30.8,  63.4},
    {"L8X6X1",      "L", 8, 44.2,  8.0, 5.350, 13.0,  4.40,  38.8,  80.8}
};

static int parse_frac_double(const char* s, double* out) {
    if (!s || !*s) return -1;
    const char* dash = strchr(s, '-');
    const char* slash = strchr(s, '/');
    char* ep = NULL;
    if (dash && slash && dash < slash && dash > s) {
        double whole = strtod(s, &ep);
        if (ep != dash) return -1;
        double num = strtod(dash + 1, &ep);
        if (ep != slash) return -1;
        double den = strtod(slash + 1, &ep);
        if (ep == slash + 1 || *ep != '\0' || den == 0.0) return -1;
        double v = whole + (whole < 0.0 ? -num / den : num / den);
        if (!isfinite(v)) return -1;
        *out = v;
        return 0;
    }
    if (slash && slash > s) {
        double num = strtod(s, &ep);
        if (ep != slash) return -1;
        double den = strtod(slash + 1, &ep);
        if (ep == slash + 1 || *ep != '\0' || den == 0.0) return -1;
        double v = num / den;
        if (!isfinite(v)) return -1;
        *out = v;
        return 0;
    }
    double v = strtod(s, &ep);
    if (ep == s || *ep != '\0' || !isfinite(v)) return -1;
    *out = v;
    return 0;
}

static void normalize_aisc_name(const char* src, char* dst, size_t cap) {
    size_t j = 0;
    for (size_t i = 0; src[i] != '\0' && j + 1 < cap; i++) {
        unsigned char ch = (unsigned char)src[i];
        if (isspace(ch)) {
            if (j > 0 && dst[j - 1] != 'X') dst[j++] = 'X';
        } else {
            dst[j++] = (char)toupper(ch);
        }
    }
    while (j > 0 && dst[j - 1] == 'X') j--;
    dst[j] = '\0';
}

static int parse_aisc_designation(const char* raw, char* out_series, size_t ser_cap,
                                  double vals[3], int* out_nvals) {
    char norm[64];
    normalize_aisc_name(raw, norm, sizeof(norm));
    size_t i = 0;
    size_t slen = 0;
    while (norm[i] && isalpha((unsigned char)norm[i]) && norm[i] != 'X') {
        if (slen + 1 < ser_cap) out_series[slen++] = norm[i];
        i++;
    }
    out_series[slen] = '\0';
    if (slen == 0) return -1;
    if (norm[i] == 'X') i++;
    int nvals = 0;
    while (norm[i] && nvals < 3) {
        char part[32];
        size_t plen = 0;
        while (norm[i] && norm[i] != 'X') {
            if (plen + 1 < sizeof(part)) part[plen++] = norm[i];
            i++;
        }
        part[plen] = '\0';
        if (parse_frac_double(part, &vals[nvals]) != 0) return -1;
        nvals++;
        if (norm[i] == 'X') i++;
    }
    if (norm[i] != '\0' || nvals == 0) return -1;
    *out_nvals = nvals;
    return 0;
}

static const AiscShape* find_aisc_shape(const char* designation) {
    if (!designation) return NULL;
    char norm_in[64];
    normalize_aisc_name(designation, norm_in, sizeof(norm_in));
    size_t n_shapes = sizeof(k_aisc_shapes) / sizeof(k_aisc_shapes[0]);
    for (size_t i = 0; i < n_shapes; i++) {
        if (strcmp(norm_in, k_aisc_shapes[i].name) == 0) return &k_aisc_shapes[i];
    }
    char ser[16];
    double v[3] = {0};
    int nv = 0;
    if (parse_aisc_designation(designation, ser, sizeof(ser), v, &nv) != 0) return NULL;
    for (size_t i = 0; i < n_shapes; i++) {
        const AiscShape* sh = &k_aisc_shapes[i];
        if (strcmp(ser, sh->series) != 0) continue;
        if (nv == 2 && fabs(v[0] - sh->nom_depth) < 1e-6 &&
            fabs(v[1] - sh->weight_plf) < 0.05) {
            return sh;
        }
        if (nv == 3) {
            char tser[16];
            double tv[3] = {0};
            int tnv = 0;
            if (parse_aisc_designation(sh->name, tser, sizeof(tser), tv, &tnv) == 0 &&
                tnv == 3 && fabs(v[0] - tv[0]) < 1e-6 &&
                fabs(v[1] - tv[1]) < 1e-6 && fabs(v[2] - tv[2]) < 1e-6) {
                return sh;
            }
        }
    }
    return NULL;
}

int stress_section_aisc(const char* designation, double bt, double tt, double bb, double tb,
                        StressLengthUnit len_unit, StressSectionProps* out) {
    if (!designation || !out || !valid_len_unit(len_unit) ||
        !isfinite(bt) || !isfinite(tt) || !isfinite(bb) || !isfinite(tb) ||
        bt < 0.0 || tt < 0.0 || bb < 0.0 || tb < 0.0) {
        return -1;
    }
    const AiscShape* sh = find_aisc_shape(designation);
    if (!sh) return -1;

    double f_in = length_unit_factor(len_unit, STRESS_LEN_INCHES);
    double bt_in = bt * f_in, tt_in = tt * f_in;
    double bb_in = bb * f_in, tb_in = tb * f_in;

    double at = bt_in * tt_in;
    double a0 = sh->ax;
    double ab = bb_in * tb_in;
    double ax_in = at + a0 + ab;

    double yt = 0.5 * tt_in;
    double y0 = tt_in + sh->y_top;
    double yb = tt_in + sh->d + 0.5 * tb_in;
    double y_bar_in = (at * yt + a0 * y0 + ab * yb) / ax_in;

    double izt = bt_in * tt_in * tt_in * tt_in / 12.0;
    double izb = bb_in * tb_in * tb_in * tb_in / 12.0;
    double iz_in = (izt + at * (y_bar_in - yt) * (y_bar_in - yt)) +
                   (sh->iz + a0 * (y_bar_in - y0) * (y_bar_in - y0)) +
                   (izb + ab * (y_bar_in - yb) * (y_bar_in - yb));
    double iy_in = sh->iy + (tt_in * bt_in * bt_in * bt_in + tb_in * bb_in * bb_in * bb_in) / 12.0;
    double ix_in = sh->ix + (bt_in * tt_in * tt_in * tt_in + bb_in * tb_in * tb_in * tb_in) / 3.0;

    double f_u = length_unit_factor(STRESS_LEN_INCHES, len_unit);
    double f_u2 = f_u * f_u;
    double f_u4 = f_u2 * f_u2;
    memset(out, 0, sizeof(*out));
    out->ax = ax_in * f_u2;
    out->ix = ix_in * f_u4;
    out->iy = iy_in * f_u4;
    out->iz = iz_in * f_u4;
    out->y_bar = y_bar_in * f_u;
    out->x_bar = 0.0;
    return 0;
}

static int parse_units_line(StressModel* model, const char* p, int line_no, int default_kind) {
    /* default_kind: 0 = UNITS (both in & out unless specified), 1 = INPUT, 2 = OUTPUT */
    int target = default_kind;
    int has_len = 0, has_force = 0, has_ang = 0;
    StressLengthUnit len_u = model->in_len;
    StressForceUnit force_u = model->in_force;
    StressAngleUnit ang_u = model->in_ang;
    char tok[64];
    int count = 0;
    while (next_token(&p, tok, sizeof(tok))) {
        count++;
        if (ci_prefix4(tok, "INPU")) { target = 1; continue; }
        if (ci_prefix4(tok, "OUTP")) { target = 2; continue; }
        if (ci_prefix4(tok, "INCH") || ci_eq(tok, "IN")) {
            len_u = STRESS_LEN_INCHES; has_len = 1;
        } else if (ci_eq(tok, "FEET") || ci_eq(tok, "FOOT") || ci_eq(tok, "FT")) {
            len_u = STRESS_LEN_FEET; has_len = 1;
        } else if (ci_eq(tok, "CM") || ci_prefix4(tok, "CENT")) {
            len_u = STRESS_LEN_CM; has_len = 1;
        } else if (ci_prefix4(tok, "METE") || ci_eq(tok, "M")) {
            len_u = STRESS_LEN_METERS; has_len = 1;
        } else if (ci_eq(tok, "LBS") || ci_eq(tok, "LB") || ci_prefix4(tok, "POUN")) {
            force_u = STRESS_FORCE_LBS; has_force = 1;
        } else if (ci_eq(tok, "KIPS") || ci_eq(tok, "KIP") || ci_eq(tok, "K")) {
            force_u = STRESS_FORCE_KIPS; has_force = 1;
        } else if (ci_eq(tok, "TONS") || ci_eq(tok, "TON")) {
            force_u = STRESS_FORCE_TONS; has_force = 1;
        } else if (ci_eq(tok, "KG") || ci_eq(tok, "KGF") || ci_prefix4(tok, "KILO")) {
            force_u = STRESS_FORCE_KG; has_force = 1;
        } else if (ci_prefix4(tok, "MTON") || ci_prefix4(tok, "METR")) {
            if (ci_prefix4(tok, "METR")) {
                char nxt[64];
                if (peek_const_token(p, nxt, sizeof(nxt)) &&
                    (ci_eq(nxt, "TONS") || ci_eq(nxt, "TON"))) {
                    next_token(&p, nxt, sizeof(nxt));
                }
            }
            force_u = STRESS_FORCE_MTONS; has_force = 1;
        } else if (ci_prefix4(tok, "DEGR") || ci_eq(tok, "DEG")) {
            ang_u = STRESS_ANGLE_DEGREES; has_ang = 1;
        } else if (ci_prefix4(tok, "GRAD")) {
            ang_u = STRESS_ANGLE_GRADS; has_ang = 1;
        } else {
            set_error(model, STRESS_ERR_SYNTAX,
                      "Unrecognized unit '%s' on line %d", tok, line_no);
            return -1;
        }
    }
    if (count == 0) return 0;
    if (target == 2) {
        if (has_len) model->out_len = len_u;
        if (has_force) model->out_force = force_u;
        if (has_ang) model->out_ang = ang_u;
        model->out_units_explicit = 1;
    } else {
        if (has_len) model->in_len = len_u;
        if (has_force) model->in_force = force_u;
        if (has_ang) model->in_ang = ang_u;
        if (!model->base_units_locked) {
            if (has_len) model->base_len = len_u;
            if (has_force) model->base_force = force_u;
            if (has_ang) model->base_ang = ang_u;
            model->base_units_locked = 1;
        }
        if (target == 0 && !model->out_units_explicit) {
            if (has_len) model->out_len = len_u;
            if (has_force) model->out_force = force_u;
            if (has_ang) model->out_ang = ang_u;
        }
    }
    return 0;
}

static int convert_member_load_to_base(const StressModel* model, MemberLoad* ml) {
    if (!model || !ml) return -1;
    if (ml->has_angle) {
        ml->angle_deg = in_to_base(model, ml->angle_deg, 0, 0, STRESS_DIM_ANGLE);
        if (!isfinite(ml->angle_deg)) return -1;
    }
    char eff_t = ml->type;
    if (ml->type == 'G') {
        eff_t = (ml->dist[0] > 1.5) ? 'C' : ((ml->dist[0] > 0.5) ? 'L' : 'U');
    }
    if (eff_t == 'U') {
        ml->vals[0] = in_to_base(model, ml->vals[0], 1, 1, STRESS_DIM_F_OVER_L);
        if (ml->num_vals >= 3) {
            ml->vals[1] = in_to_base(model, ml->vals[1], 1, 0, STRESS_DIM_L_OVER_F);
            ml->vals[2] = in_to_base(model, ml->vals[2], 1, 0, STRESS_DIM_L_OVER_F);
        }
    } else if (eff_t == 'L') {
        ml->vals[0] = in_to_base(model, ml->vals[0], 1, 1, STRESS_DIM_F_OVER_L);
        ml->vals[1] = in_to_base(model, ml->vals[1], 1, 1, STRESS_DIM_F_OVER_L);
        if (ml->num_vals >= 4) {
            ml->vals[2] = in_to_base(model, ml->vals[2], 1, 0, STRESS_DIM_L_OVER_F);
            ml->vals[3] = in_to_base(model, ml->vals[3], 1, 0, STRESS_DIM_L_OVER_F);
        }
    } else if (eff_t == 'C') {
        ml->vals[0] = in_to_base(model, ml->vals[0], 0, 1, STRESS_DIM_F_OVER_L);
        if (ml->num_vals >= 2) {
            ml->vals[1] = in_to_base(model, ml->vals[1], 1, 0, STRESS_DIM_L_OVER_F);
        }
    } else if (eff_t == 'M') {
        ml->vals[0] = in_to_base(model, ml->vals[0], 1, 1, STRESS_DIM_L_TIMES_F);
        if (ml->num_vals >= 2) {
            ml->vals[1] = in_to_base(model, ml->vals[1], 1, 0, STRESS_DIM_L_OVER_F);
        }
    } else if (eff_t == 'D') {
        for (int k = 0; k < 3; k++) {
            ml->dist[k]     = in_to_base(model, ml->dist[k], 1, 0, STRESS_DIM_L_OVER_F);
            ml->dist[6 + k] = in_to_base(model, ml->dist[6 + k], 1, 0, STRESS_DIM_L_OVER_F);
        }
    }
    for (int k = 0; k < 4; k++) {
        if (!isfinite(ml->vals[k])) return -1;
    }
    for (int k = 0; k < 12; k++) {
        if (!isfinite(ml->dist[k])) return -1;
    }
    return 0;
}

static int stress_load_internal(StressModel* model, LineSource* src) {
    reset_model(model);
    clear_error(model);

    char* line = NULL;
    size_t line_cap = 0;
    char section[64] = "";
    int line_no = 0;
    int has_sym = 0;
    char sym_axis = 'X';
    double sym_coord = 0.0;

    ConstRule* const_rules = NULL;
    int num_const_rules = 0, max_const_rules = 0;
    ConstSpan* const_spans = NULL;
    int num_const_spans = 0, max_const_spans = 0;
    PropRule* prop_rules = NULL;
    int num_prop_rules = 0, max_prop_rules = 0;
    ReleaseRule* rele_rules = NULL;
    int num_rele_rules = 0, max_rele_rules = 0;
    MembReleaseRule* mrele_rules = NULL;
    int num_mrele_rules = 0, max_mrele_rules = 0;
    MloadRule* mload_rules = NULL;
    int num_mload_rules = 0, max_mload_rules = 0;
    int seen_explicit_load_header = 0;
    int seen_tabulate_subset = 0;

    int rc = 0;
    int rstat;
    while ((rstat = read_line_dyn(src, &line, &line_cap)) > 0) {
        line_no++;
        trim(line);
        if (line[0] == 0 || line[0] == '*' || line[0] == '$' ||
            line[0] == ';' || line[0] == '#') continue;

        const char* scan = line;
        char t1[64] = "", t2[64] = "";
        next_token(&scan, t1, sizeof(t1));
        const char* after_t1 = scan;
        next_token(&scan, t2, sizeof(t2));

        if (ci_prefix4(t1, "SOLV") || ci_prefix4(t1, "FINI")) break;

        if (ci_eq(t1, "TYPE")) {
            const char* tp = after_t1;
            char t3[32] = "", t4[32] = "", t5[32] = "";
            int n_tok = 0;
            if (next_token(&tp, t3, sizeof(t3))) n_tok++;
            if (n_tok == 1 && next_token(&tp, t4, sizeof(t4))) n_tok++;
            if (n_tok == 2 && next_token(&tp, t5, sizeof(t5))) {
                if (ci_prefix4(t5, "PLAN")) {
                    char t6[32] = "";
                    if (next_token(&tp, t6, sizeof(t6))) {
                        snprintf(t5, sizeof(t5), "%s", t6);
                    }
                }
                n_tok++;
            }
            if (n_tok == 3) {
                char pl_norm[4];
                if (parse_plane_str(t5, NULL, pl_norm) == 0) {
                    snprintf(model->plane, sizeof(model->plane), "%s", pl_norm);
                    snprintf(model->type, sizeof(model->type), "%.15s %.15s", t3, t4);
                } else {
                    snprintf(model->type, sizeof(model->type), "%.10s %.10s %.9s", t3, t4, t5);
                }
            } else if (n_tok == 2) {
                snprintf(model->type, sizeof(model->type), "%.15s %.15s", t3, t4);
            } else if (n_tok == 1) {
                snprintf(model->type, sizeof(model->type), "%.31s", t3);
            }
            continue;
        }
        if (ci_prefix4(t1, "PLAN") || (ci_prefix4(t1, "COOR") && ci_prefix4(t2, "PLAN"))) {
            const char* pp = ci_prefix4(t1, "PLAN") ? after_t1 : scan;
            char pl_tok[32] = "", pl_norm[4] = "";
            if (!next_token(&pp, pl_tok, sizeof(pl_tok)) ||
                parse_plane_str(pl_tok, NULL, pl_norm) != 0) {
                set_error(model, STRESS_ERR_SYNTAX, "Invalid coordinate plane on line %d", line_no);
                rc = -1; break;
            }
            snprintf(model->plane, sizeof(model->plane), "%s", pl_norm);
            continue;
        }
        if (ci_prefix4(t1, "CONS")) {
            snprintf(section, sizeof(section), "CONST");
            char chk[64];
            if (peek_const_token(after_t1, chk, sizeof(chk))) {
                if (parse_constants_line(model, after_t1, line_no,
                                         &const_rules, &num_const_rules, &max_const_rules,
                                         &const_spans, &num_const_spans, &max_const_spans) != 0) {
                    rc = -1; break;
                }
            }
            continue;
        }
        if (ci_prefix4(t1, "UNIT")) {
            if (parse_units_line(model, after_t1, line_no, 0) != 0) { rc = -1; break; }
            continue;
        }
        if (ci_prefix4(t1, "INPU") && ci_prefix4(t2, "UNIT")) {
            if (parse_units_line(model, scan, line_no, 1) != 0) { rc = -1; break; }
            continue;
        }
        if ((ci_prefix4(t1, "OUTP") || ci_prefix4(t1, "PRIN") || ci_prefix4(t1, "TABU")) &&
            ci_prefix4(t2, "UNIT")) {
            if (parse_units_line(model, scan, line_no, 2) != 0) { rc = -1; break; }
            continue;
        }
        if (ci_prefix4(t1, "JOIN") && ci_prefix4(t2, "COOR")) { snprintf(section, sizeof(section), "COOR"); continue; }
        if (ci_prefix4(t1, "MEMB") && ci_prefix4(t2, "INCI")) { snprintf(section, sizeof(section), "INCI"); continue; }
        if (ci_prefix4(t1, "MEMB") && ci_prefix4(t2, "PROP")) { snprintf(section, sizeof(section), "PROP"); continue; }
        if (ci_prefix4(t1, "MEMB") && ci_prefix4(t2, "SEGM")) { snprintf(section, sizeof(section), "MSEG"); continue; }
        if (ci_prefix4(t1, "METH") || ci_prefix4(t1, "EJEC") ||
            ci_eq(t1, "PLOT") || ci_prefix4(t1, "SELE")) {
            section[0] = '\0';
            continue;
        }
        if (ci_prefix4(t1, "SEGM") || ci_prefix4(t1, "NUMB")) {
            const char* sp = after_t1;
            if (ci_prefix4(t1, "NUMB")) {
                char kind[64] = "";
                if (!next_token(&sp, kind, sizeof(kind))) continue;
                if (ci_eq(kind, "OF")) {
                    if (!next_token(&sp, kind, sizeof(kind))) continue;
                }
                if (!ci_prefix4(kind, "SEGM")) {
                    char cnt_tok[64] = "";
                    if (next_token(&sp, cnt_tok, sizeof(cnt_tok))) {
                        char* ep = NULL;
                        long cnt = strtol(cnt_tok, &ep, 10);
                        if (ep == cnt_tok || *ep != '\0' || cnt < 0 || cnt > INT_MAX) {
                            set_error(model, STRESS_ERR_SYNTAX,
                                      "Invalid NUMBER count '%s' on line %d", cnt_tok, line_no);
                            rc = -1; break;
                        }
                    }
                    section[0] = '\0';
                    continue;
                }
            }
            char ntok[64];
            if (!next_token(&sp, ntok, sizeof(ntok))) {
                snprintf(section, sizeof(section), "MSEG");
                continue;
            }
            char* ep = NULL;
            long nval = strtol(ntok, &ep, 10);
            if (ep == ntok || *ep != '\0' || nval < 0 || nval > INT_MAX) {
                set_error(model, STRESS_ERR_SYNTAX, "Invalid SEGMENTS count '%s' on line %d", ntok, line_no);
                rc = -1; break;
            }
            EntityRange er = {0};
            int er_rc = parse_entity_range(model, &sp, line_no, &er);
            if (er_rc < 0) { rc = -1; break; }
            if (er_rc == 0 || (er.is_all && er.ex_end < er.ex_start)) {
                model->segments = (int)nval;
            } else {
                PropRule pr = {0};
                pr.range = er;
                pr.has_segments = 1; pr.segments = (int)nval;
                if (ensure_capacity((void**)&prop_rules, &max_prop_rules, num_prop_rules, sizeof(PropRule)) != 0) {
                    set_error(model, STRESS_ERR_NOMEM, "Out of memory allocating segment rules");
                    rc = -1; break;
                }
                prop_rules[num_prop_rules++] = pr;
            }
            continue;
        }
        if (ci_prefix4(t1, "MEMB") && ci_prefix4(t2, "RELE")) { snprintf(section, sizeof(section), "MRELE"); continue; }
        if (ci_prefix4(t1, "JOIN") && ci_prefix4(t2, "RELE")) { snprintf(section, sizeof(section), "RELE"); continue; }
        if ((ci_prefix4(t1, "JOIN") || ci_prefix4(t1, "SUPP")) && ci_prefix4(t2, "SPRI")) {
            snprintf(section, sizeof(section), "SPRI"); continue;
        }
        if (ci_prefix4(t1, "JOIN") && ci_prefix4(t2, "LOAD")) { snprintf(section, sizeof(section), "JLOAD"); continue; }
        if ((ci_prefix4(t1, "JOIN") || ci_prefix4(t1, "SUPP")) && ci_prefix4(t2, "DISP")) {
            snprintf(section, sizeof(section), "JDISP"); continue;
        }
        if (ci_prefix4(t1, "MEMB") && ci_prefix4(t2, "LOAD")) { snprintf(section, sizeof(section), "MLOAD"); continue; }
        if (ci_prefix4(t1, "MEMB") && ci_prefix4(t2, "DIST")) { snprintf(section, sizeof(section), "MDIST"); continue; }
        if (ci_prefix4(t1, "SELF") || (ci_prefix4(t1, "DEAD") && ci_prefix4(t2, "LOAD"))) {
            snprintf(section, sizeof(section), "SELFW");
            const char* sp = ci_prefix4(t1, "SELF") ? after_t1 : scan;
            char chk[64];
            if (peek_const_token(sp, chk, sizeof(chk))) {
                char ax = (char)toupper((unsigned char)chk[0]);
                double fac = 1.0;
                const char* sp2 = sp;
                if (chk[1] == '\0' && (ax == 'X' || ax == 'Y' || ax == 'Z')) {
                    next_token(&sp2, chk, sizeof(chk));
                } else {
                    ax = 'Y';
                }
                if (next_token(&sp2, chk, sizeof(chk))) {
                    char* ep = NULL;
                    double v = strtod(chk, &ep);
                    if (ep != chk && *ep == '\0' && isfinite(v)) fac = v;
                }
                MloadRule mr = {0};
                mr.range.start = 0; mr.range.end = INT_MAX; mr.range.has_thru = 1;
                mr.range.is_all = 1; mr.range.ex_start = 1; mr.range.ex_end = 0;
                mr.case_idx = model->active_case;
                mr.ml.axis = ax; mr.ml.type = 'W'; mr.ml.num_vals = 1; mr.ml.vals[0] = fac;
                if (ensure_capacity((void**)&mload_rules, &max_mload_rules,
                                    num_mload_rules, sizeof(MloadRule)) != 0) {
                    set_error(model, STRESS_ERR_NOMEM, "Out of memory allocating selfweight rule");
                    rc = -1; break;
                }
                mload_rules[num_mload_rules++] = mr;
            }
            continue;
        }
        if (ci_prefix4(t1, "COMB") || (ci_prefix4(t1, "LOAD") && ci_prefix4(t2, "COMB"))) {
            const char* tp = ci_prefix4(t1, "COMB") ? after_t1 : scan;
            while (*tp && isspace((unsigned char)*tp)) tp++;
            char title[64] = "";
            snprintf(title, sizeof(title), "%.63s", tp);
            trim(title);
            if (!seen_explicit_load_header && model->num_load_cases == 1 &&
                model->load_cases[0].num_joint_loads == 0 &&
                model->load_cases[0].num_joint_disps == 0 &&
                model->load_cases[0].num_member_loads == 0 &&
                num_mload_rules == 0) {
                snprintf(model->load_cases[0].title, sizeof(model->load_cases[0].title), "%.63s", title);
                model->load_cases[0].is_combination = 1;
                model->active_case = 0;
            } else {
                if (add_load_case_internal(model, title) != 0) { rc = -1; break; }
                model->load_cases[model->active_case].is_combination = 1;
            }
            seen_explicit_load_header = 1;
            snprintf(section, sizeof(section), "COMB");
            continue;
        }
        if (ci_prefix4(t1, "LOAD")) {
            const char* tp = after_t1;
            while (*tp && isspace((unsigned char)*tp)) tp++;
            char title[64] = "";
            snprintf(title, sizeof(title), "%.63s", tp);
            trim(title);
            if (!seen_explicit_load_header && model->num_load_cases == 1 &&
                model->load_cases[0].num_joint_loads == 0 &&
                model->load_cases[0].num_joint_disps == 0 &&
                model->load_cases[0].num_member_loads == 0 &&
                num_mload_rules == 0) {
                snprintf(model->load_cases[0].title, sizeof(model->load_cases[0].title), "%.63s", title);
                model->load_cases[0].is_combination = 0;
                model->active_case = 0;
            } else {
                if (add_load_case_internal(model, title) != 0) { rc = -1; break; }
            }
            seen_explicit_load_header = 1;
            section[0] = '\0';
            continue;
        }
        if (ci_prefix4(t1, "STRU")) {
            const char* tp = after_t1;
            while (*tp && isspace((unsigned char)*tp)) tp++;
            snprintf(model->title, sizeof(model->title), "%.127s", tp);
            trim(model->title);
            section[0] = '\0';
            continue;
        }
        if (ci_prefix4(t1, "TABU") || ci_prefix4(t1, "PRIN")) {
            const char* tp = after_t1;
            char tok[64];
            unsigned int line_mask = 0;
            int saw_all = 0;
            while (next_token(&tp, tok, sizeof(tok))) {
                if (ci_eq(tok, "ALL")) {
                    saw_all = 1;
                    line_mask = STRESS_TAB_ALL;
                } else if (ci_prefix4(tok, "DISP")) {
                    line_mask |= STRESS_TAB_DISPLACEMENTS;
                } else if (ci_prefix4(tok, "REAC")) {
                    line_mask |= STRESS_TAB_REACTIONS;
                } else if (ci_prefix4(tok, "FORC") || ci_prefix4(tok, "DIST")) {
                    line_mask |= STRESS_TAB_FORCES;
                }
            }
            if (saw_all) {
                model->tabulate_mask = STRESS_TAB_ALL;
                seen_tabulate_subset = 0;
            } else if (line_mask != 0) {
                if (!seen_tabulate_subset) {
                    model->tabulate_mask = line_mask;
                    seen_tabulate_subset = 1;
                } else {
                    model->tabulate_mask |= line_mask;
                }
            }
            section[0] = '\0';
            continue;
        }
        if (ci_prefix4(t1, "SYMM")) {
            const char* sp = after_t1;
            char ax_tok[32] = "", coord_tok[64] = "";
            if (!next_token(&sp, ax_tok, sizeof(ax_tok)) || ax_tok[1] != '\0') {
                set_error(model, STRESS_ERR_SYNTAX, "Invalid SYMMETRY axis on line %d", line_no);
                rc = -1; break;
            }
            char ax = (char)toupper((unsigned char)ax_tok[0]);
            if (ax != 'X' && ax != 'Y' && ax != 'Z') {
                set_error(model, STRESS_ERR_SYNTAX, "Invalid SYMMETRY axis '%c' on line %d", ax, line_no);
                rc = -1; break;
            }
            if (!next_token(&sp, coord_tok, sizeof(coord_tok))) {
                set_error(model, STRESS_ERR_SYNTAX, "Missing SYMMETRY coordinate on line %d", line_no);
                rc = -1; break;
            }
            char* ep = NULL;
            double cval = strtod(coord_tok, &ep);
            if (ep == coord_tok || *ep != '\0' || !isfinite(cval)) {
                set_error(model, STRESS_ERR_SYNTAX, "Invalid SYMMETRY coordinate on line %d", line_no);
                rc = -1; break;
            }
            lock_base_units(model);
            cval = in_to_base(model, cval, 1, 0, STRESS_DIM_L_OVER_F);
            if (!isfinite(cval)) {
                set_error(model, STRESS_ERR_GEOMETRY, "Overflow converting SYMMETRY coordinate on line %d", line_no);
                rc = -1; break;
            }
            has_sym = 1;
            sym_axis = ax;
            sym_coord = cval;

            char tok[64];
            if (next_token(&sp, tok, sizeof(tok))) {
                int src1 = 0, src2 = 0, dst1 = 0;
                if (parse_id_token(tok, &src1) != 0) {
                    set_error(model, STRESS_ERR_SYNTAX, "Invalid SYMMETRY source ID on line %d", line_no);
                    rc = -1; break;
                }
                src2 = src1;
                if (!next_token(&sp, tok, sizeof(tok))) {
                    set_error(model, STRESS_ERR_SYNTAX, "Missing SYMMETRY target ID on line %d", line_no);
                    rc = -1; break;
                }
                if (ci_eq(tok, "THRU")) {
                    if (!next_token(&sp, tok, sizeof(tok)) || parse_id_token(tok, &src2) != 0 || src1 > src2) {
                        set_error(model, STRESS_ERR_SYNTAX, "Invalid SYMMETRY THRU range on line %d", line_no);
                        rc = -1; break;
                    }
                    if (!next_token(&sp, tok, sizeof(tok))) {
                        set_error(model, STRESS_ERR_SYNTAX, "Missing SYMMETRY target ID on line %d", line_no);
                        rc = -1; break;
                    }
                }
                if (ci_eq(tok, "TO")) {
                    if (!next_token(&sp, tok, sizeof(tok))) {
                        set_error(model, STRESS_ERR_SYNTAX, "Missing SYMMETRY target ID after TO on line %d", line_no);
                        rc = -1; break;
                    }
                }
                if (parse_id_token(tok, &dst1) != 0) {
                    set_error(model, STRESS_ERR_SYNTAX, "Invalid SYMMETRY target ID on line %d", line_no);
                    rc = -1; break;
                }
                for (int k = 0; k <= (src2 - src1); k++) {
                    if (mirror_joint_internal(model, dst1 + k, src1 + k, sym_axis, sym_coord, 0, 0) != 0) {
                        rc = -1; break;
                    }
                }
                if (rc != 0) break;
            }
            continue;
        }

        if (strcmp(section, "CONST") == 0) {
            char dummy_kind = '\0';
            if (is_const_kind(t1, &dummy_kind)) {
                if (parse_constants_line(model, line, line_no,
                                         &const_rules, &num_const_rules, &max_const_rules,
                                         &const_spans, &num_const_spans, &max_const_spans) != 0) {
                    rc = -1; break;
                }
                continue;
            }
            section[0] = '\0';
            continue;
        }

        if (strcmp(section, "COOR") == 0) {
            const char* p = line;
            char id_tok[64];
            if (!next_token(&p, id_tok, sizeof(id_tok))) continue;
            char* ep = NULL;
            long jid_l = strtol(id_tok, &ep, 10);
            if (ep == id_tok || *ep != '\0' || jid_l < 0 || jid_l > INT_MAX) continue;
            int jid = (int)jid_l;

            char tok[64];
            if (!next_token(&p, tok, sizeof(tok))) continue;
            if (ci_prefix4(tok, "SYMM")) {
                char ax = sym_axis;
                double cval = sym_coord;
                int src_id = 0;
                char t_next[64];
                if (!next_token(&p, t_next, sizeof(t_next))) {
                    set_error(model, STRESS_ERR_SYNTAX, "Incomplete SYMMETRY joint on line %d", line_no);
                    rc = -1; break;
                }
                if (t_next[1] == '\0' && (toupper((unsigned char)t_next[0]) == 'X' ||
                                          toupper((unsigned char)t_next[0]) == 'Y' ||
                                          toupper((unsigned char)t_next[0]) == 'Z')) {
                    ax = (char)toupper((unsigned char)t_next[0]);
                    char c_tok[64], s_tok[64];
                    if (!next_token(&p, c_tok, sizeof(c_tok)) || !next_token(&p, s_tok, sizeof(s_tok))) {
                        set_error(model, STRESS_ERR_SYNTAX, "Incomplete SYMMETRY joint on line %d", line_no);
                        rc = -1; break;
                    }
                    cval = strtod(c_tok, &ep);
                    if (ep == c_tok || *ep != '\0' || !isfinite(cval) || parse_id_token(s_tok, &src_id) != 0) {
                        set_error(model, STRESS_ERR_SYNTAX, "Invalid SYMMETRY joint on line %d", line_no);
                        rc = -1; break;
                    }
                    lock_base_units(model);
                    cval = in_to_base(model, cval, 1, 0, STRESS_DIM_L_OVER_F);
                } else {
                    if (!has_sym || parse_id_token(t_next, &src_id) != 0) {
                        set_error(model, STRESS_ERR_SYNTAX, "Invalid SYMMETRY joint on line %d", line_no);
                        rc = -1; break;
                    }
                }
                int override_sup = 0, sup_val = 0;
                while (next_token(&p, t_next, sizeof(t_next))) {
                    if (ci_eq(t_next, "S") || ci_prefix4(t_next, "SUPP")) { override_sup = 1; sup_val = 1; }
                    else if (ci_prefix4(t_next, "FREE")) { override_sup = 1; sup_val = 0; }
                }
                if (mirror_joint_internal(model, jid, src_id, ax, cval, override_sup, sup_val) != 0) {
                    rc = -1; break;
                }
                continue;
            }

            Joint j = {0};
            j.id = jid;
            int valid_joint = 0;
            if (ci_eq(tok, "X") || ci_eq(tok, "Y") || ci_eq(tok, "Z")) {
                valid_joint = 1;
                const char* kp = line;
                next_token(&kp, tok, sizeof(tok)); /* skip id */
                while (next_token(&kp, tok, sizeof(tok))) {
                    if (ci_eq(tok, "X") || ci_eq(tok, "Y") || ci_eq(tok, "Z")) {
                        char vtok[64];
                        if (!next_token(&kp, vtok, sizeof(vtok))) {
                            set_error(model, STRESS_ERR_SYNTAX, "Missing coordinate on line %d", line_no);
                            rc = -1; break;
                        }
                        double v = strtod(vtok, &ep);
                        if (ep == vtok || *ep != '\0' || !isfinite(v)) {
                            set_error(model, STRESS_ERR_SYNTAX, "Invalid coordinate on line %d", line_no);
                            rc = -1; break;
                        }
                        if (ci_eq(tok, "X")) j.x = v;
                        else if (ci_eq(tok, "Y")) j.y = v;
                        else j.z = v;
                    } else if (ci_eq(tok, "S") || ci_prefix4(tok, "SUPP")) {
                        j.is_support = 1;
                    } else if (ci_prefix4(tok, "FREE")) {
                        j.is_support = 0;
                    }
                }
                if (rc != 0) break;
            } else {
                double coords[3] = {0.0, 0.0, 0.0};
                int n_coords = 0;
                double v0 = strtod(tok, &ep);
                if (ep != tok && *ep == '\0' && isfinite(v0)) {
                    coords[n_coords++] = v0;
                    while (next_token(&p, tok, sizeof(tok))) {
                        double vn = strtod(tok, &ep);
                        if (ep != tok && *ep == '\0' && isfinite(vn) && n_coords < 3) {
                            coords[n_coords++] = vn;
                        } else {
                            if (ci_eq(tok, "S") || ci_prefix4(tok, "SUPP")) j.is_support = 1;
                            else if (ci_prefix4(tok, "FREE")) j.is_support = 0;
                            while (next_token(&p, tok, sizeof(tok))) {
                                if (ci_eq(tok, "S") || ci_prefix4(tok, "SUPP")) j.is_support = 1;
                                else if (ci_prefix4(tok, "FREE")) j.is_support = 0;
                            }
                            break;
                        }
                    }
                    if (n_coords >= 2) {
                        j.x = coords[0];
                        j.y = coords[1];
                        j.z = (n_coords == 3) ? coords[2] : 0.0;
                        j.coord_2d = (n_coords == 2) ? 1 : 0;
                        valid_joint = 1;
                    }
                }
            }
            if (valid_joint) {
                lock_base_units(model);
                j.x = in_to_base(model, j.x, 1, 0, STRESS_DIM_L_OVER_F);
                j.y = in_to_base(model, j.y, 1, 0, STRESS_DIM_L_OVER_F);
                j.z = in_to_base(model, j.z, 1, 0, STRESS_DIM_L_OVER_F);
                if (!isfinite(j.x) || !isfinite(j.y) || !isfinite(j.z)) {
                    set_error(model, STRESS_ERR_GEOMETRY,
                              "Overflow converting joint coordinates on line %d", line_no);
                    rc = -1; break;
                }
                if (find_joint_index(model, j.id) >= 0) {
                    set_error(model, STRESS_ERR_DUPLICATE_ID,
                              "Duplicate joint ID %d on line %d", j.id, line_no);
                    rc = -1; break;
                }
                if (ensure_capacity((void**)&model->joints, &model->max_joints,
                                    model->num_joints, sizeof(Joint)) != 0) {
                    set_error(model, STRESS_ERR_NOMEM, "Out of memory allocating joints");
                    rc = -1; break;
                }
                model->joints[model->num_joints++] = j;
            }
        } else if (strcmp(section, "INCI") == 0) {
            const char* p = line;
            char t_id[64], t_j1[64], t_j2[64], tok[64];
            if (!next_token(&p, t_id, sizeof(t_id))) continue;
            char* ep = NULL;
            long mid_s = strtol(t_id, &ep, 10);
            if (ep == t_id || *ep != '\0') continue;
            long mid_e = mid_s;
            int has_thru = 0;
            if (!next_token(&p, t_j1, sizeof(t_j1))) continue;
            if (ci_eq(t_j1, "THRU")) {
                has_thru = 1;
                char t_end[64];
                if (!next_token(&p, t_end, sizeof(t_end))) {
                    set_error(model, STRESS_ERR_SYNTAX, "Missing end ID after THRU on line %d", line_no);
                    rc = -1; break;
                }
                mid_e = strtol(t_end, &ep, 10);
                if (ep == t_end || *ep != '\0' || mid_s > mid_e) {
                    set_error(model, STRESS_ERR_SYNTAX, "Invalid THRU range in INCI on line %d", line_no);
                    rc = -1; break;
                }
                if (!next_token(&p, t_j1, sizeof(t_j1))) continue;
            }
            if (next_token(&p, t_j2, sizeof(t_j2))) {
                long j1_l = strtol(t_j1, &ep, 10);
                if (ep == t_j1 || *ep != '\0') continue;
                long j2_l = strtol(t_j2, &ep, 10);
                if (ep == t_j2 || *ep != '\0') continue;
                long j_inc = 1;
                double beta_val = 0.0;
                while (next_token(&p, tok, sizeof(tok))) {
                    if (ci_eq(tok, "BETA")) {
                        char b_tok[64];
                        if (!next_token(&p, b_tok, sizeof(b_tok))) {
                            set_error(model, STRESS_ERR_SYNTAX,
                                      "Missing BETA angle on line %d", line_no);
                            rc = -1; break;
                        }
                        double bv = strtod(b_tok, &ep);
                        if (ep == b_tok || *ep != '\0' || !isfinite(bv)) {
                            set_error(model, STRESS_ERR_SYNTAX,
                                      "Invalid BETA angle on line %d", line_no);
                            rc = -1; break;
                        }
                        lock_base_units(model);
                        beta_val = in_to_base(model, bv, 0, 0, STRESS_DIM_ANGLE);
                    } else if (has_thru && ci_eq(tok, "STEP")) {
                        char s_tok[64];
                        if (!next_token(&p, s_tok, sizeof(s_tok)) ||
                            (j_inc = strtol(s_tok, &ep, 10), ep == s_tok || *ep != '\0')) {
                            set_error(model, STRESS_ERR_SYNTAX, "Invalid STEP in INCI on line %d", line_no);
                            rc = -1; break;
                        }
                    } else if (has_thru) {
                        long v = strtol(tok, &ep, 10);
                        if (ep != tok && *ep == '\0') j_inc = v;
                    }
                }
                if (rc != 0) break;
                for (long k = 0; k <= (mid_e - mid_s); k++) {
                    Member m = {0};
                    m.id = (int)(mid_s + k);
                    m.j1_id = (int)(j1_l + k * j_inc);
                    m.j2_id = (int)(j2_l + k * j_inc);
                    m.beta = beta_val;
                    if (find_member_index(model, m.id) >= 0) {
                        set_error(model, STRESS_ERR_DUPLICATE_ID,
                                  "Duplicate member ID %d on line %d", m.id, line_no);
                        rc = -1; break;
                    }
                    if (ensure_capacity((void**)&model->members, &model->max_members,
                                        model->num_members, sizeof(Member)) != 0) {
                        set_error(model, STRESS_ERR_NOMEM, "Out of memory allocating members");
                        rc = -1; break;
                    }
                    model->members[model->num_members++] = m;
                }
                if (rc != 0) break;
            }
        } else if (strcmp(section, "PROP") == 0) {
            const char* p = line;
            PropRule pr = {0};
            int er_rc = parse_entity_range(model, &p, line_no, &pr.range);
            if (er_rc < 0) { rc = -1; break; }
            if (er_rc == 0) continue;
            char tok[64];
            char* ep = NULL;
            lock_base_units(model);
            while (next_token(&p, tok, sizeof(tok))) {
                if (ci_prefix4(tok, "PRIS")) {
                    pr.has_sec_meta = 1;
                    pr.section_kind = STRESS_SEC_PRISMATIC;
                    continue;
                } else if (ci_prefix4(tok, "GIRD")) {
                    double vals[6] = {0};
                    int cnt = 0;
                    int has_kw = 0;
                    char sub[64];
                    while (peek_const_token(p, sub, sizeof(sub))) {
                        if (ci_eq(sub, "BETA")) break;
                        next_token(&p, sub, sizeof(sub));
                        if (ci_eq(sub, "BT") || ci_eq(sub, "TT") || ci_eq(sub, "HW") ||
                            ci_eq(sub, "TW") || ci_eq(sub, "BB") || ci_eq(sub, "TB")) {
                            has_kw = 1;
                            char vtok[64];
                            double vv = 0.0;
                            if (!next_token(&p, vtok, sizeof(vtok)) || parse_frac_double(vtok, &vv) != 0) {
                                set_error(model, STRESS_ERR_GEOMETRY, "Invalid GIRDER dimension on line %d", line_no);
                                rc = -1; break;
                            }
                            if (ci_eq(sub, "BT")) vals[0] = vv;
                            else if (ci_eq(sub, "TT")) vals[1] = vv;
                            else if (ci_eq(sub, "HW")) vals[2] = vv;
                            else if (ci_eq(sub, "TW")) vals[3] = vv;
                            else if (ci_eq(sub, "BB")) vals[4] = vv;
                            else vals[5] = vv;
                        } else {
                            double vv = 0.0;
                            if (parse_frac_double(sub, &vv) != 0 || cnt >= 6) {
                                set_error(model, STRESS_ERR_GEOMETRY, "Invalid GIRDER token '%s' on line %d", sub, line_no);
                                rc = -1; break;
                            }
                            vals[cnt++] = vv;
                        }
                    }
                    if (rc != 0) break;
                    if (!has_kw && cnt != 6) {
                        set_error(model, STRESS_ERR_GEOMETRY, "GIRDER requires 6 dimensions on line %d", line_no);
                        rc = -1; break;
                    }
                    for (int k = 0; k < 6; k++) vals[k] = in_to_base(model, vals[k], 1, 0, STRESS_DIM_L_OVER_F);
                    StressSectionProps sp;
                    if (stress_section_girder(vals[0], vals[1], vals[2], vals[3], vals[4], vals[5], &sp) != 0) {
                        set_error(model, STRESS_ERR_GEOMETRY, "Invalid GIRDER dimensions on line %d", line_no);
                        rc = -1; break;
                    }
                    pr.ax = sp.ax; pr.has_ax = 1;
                    pr.ix = sp.ix; pr.has_ix = 1;
                    pr.iy = sp.iy; pr.has_iy = 1;
                    pr.iz = sp.iz; pr.has_iz = 1;
                    pr.has_sec_meta = 1;
                    pr.section_kind = STRESS_SEC_GIRDER;
                    pr.section_name[0] = '\0';
                    memcpy(pr.section_dims, vals, sizeof(vals));
                } else if (ci_prefix4(tok, "CHAN")) {
                    double vals[6] = {0};
                    int cnt = 0;
                    int has_kw = 0;
                    double d_val = 0.0, bf_val = 0.0, tf_val = 0.0;
                    int has_4kw = 0;
                    char sub[64];
                    while (peek_const_token(p, sub, sizeof(sub))) {
                        if (ci_eq(sub, "BETA")) break;
                        next_token(&p, sub, sizeof(sub));
                        if (ci_eq(sub, "BT") || ci_eq(sub, "TT") || ci_eq(sub, "HW") ||
                            ci_eq(sub, "TW") || ci_eq(sub, "BB") || ci_eq(sub, "TB") ||
                            ci_eq(sub, "D") || ci_eq(sub, "BF") || ci_eq(sub, "TF")) {
                            has_kw = 1;
                            char vtok[64];
                            double vv = 0.0;
                            if (!next_token(&p, vtok, sizeof(vtok)) || parse_frac_double(vtok, &vv) != 0) {
                                set_error(model, STRESS_ERR_GEOMETRY, "Invalid CHANNEL dimension on line %d", line_no);
                                rc = -1; break;
                            }
                            if (ci_eq(sub, "BT")) vals[0] = vv;
                            else if (ci_eq(sub, "TT")) vals[1] = vv;
                            else if (ci_eq(sub, "HW")) vals[2] = vv;
                            else if (ci_eq(sub, "TW")) vals[3] = vv;
                            else if (ci_eq(sub, "BB")) vals[4] = vv;
                            else if (ci_eq(sub, "TB")) vals[5] = vv;
                            else if (ci_eq(sub, "D")) { d_val = vv; has_4kw = 1; }
                            else if (ci_eq(sub, "BF")) { bf_val = vv; has_4kw = 1; }
                            else { tf_val = vv; has_4kw = 1; }
                        } else {
                            double vv = 0.0;
                            if (parse_frac_double(sub, &vv) != 0 || cnt >= 6) {
                                set_error(model, STRESS_ERR_GEOMETRY, "Invalid CHANNEL token '%s' on line %d", sub, line_no);
                                rc = -1; break;
                            }
                            vals[cnt++] = vv;
                        }
                    }
                    if (rc != 0) break;
                    if (!has_kw) {
                        if (cnt == 4) {
                            double d = vals[0], bf = vals[1], tf = vals[2], tw = vals[3];
                            vals[0] = bf; vals[1] = tf; vals[2] = d - 2.0 * tf;
                            vals[3] = tw; vals[4] = bf; vals[5] = tf;
                        } else if (cnt != 6) {
                            set_error(model, STRESS_ERR_GEOMETRY, "CHANNEL requires 4 or 6 dimensions on line %d", line_no);
                            rc = -1; break;
                        }
                    } else if (has_4kw) {
                        vals[0] = bf_val; vals[1] = tf_val; vals[2] = d_val - 2.0 * tf_val;
                        vals[4] = bf_val; vals[5] = tf_val;
                    }
                    for (int k = 0; k < 6; k++) vals[k] = in_to_base(model, vals[k], 1, 0, STRESS_DIM_L_OVER_F);
                    StressSectionProps sp;
                    if (stress_section_channel(vals[0], vals[1], vals[2], vals[3], vals[4], vals[5], &sp) != 0) {
                        set_error(model, STRESS_ERR_GEOMETRY, "Invalid CHANNEL dimensions on line %d", line_no);
                        rc = -1; break;
                    }
                    pr.ax = sp.ax; pr.has_ax = 1;
                    pr.ix = sp.ix; pr.has_ix = 1;
                    pr.iy = sp.iy; pr.has_iy = 1;
                    pr.iz = sp.iz; pr.has_iz = 1;
                    pr.has_sec_meta = 1;
                    pr.section_kind = STRESS_SEC_CHANNEL;
                    pr.section_name[0] = '\0';
                    memcpy(pr.section_dims, vals, sizeof(vals));
                } else if (ci_prefix4(tok, "ANGL")) {
                    double vals[3] = {0};
                    int cnt = 0, has_kw = 0;
                    char sub[64];
                    while (peek_const_token(p, sub, sizeof(sub))) {
                        if (ci_eq(sub, "BETA")) break;
                        next_token(&p, sub, sizeof(sub));
                        if (ci_eq(sub, "LA") || ci_eq(sub, "LB") || ci_eq(sub, "T")) {
                            has_kw = 1;
                            char vtok[64];
                            double vv = 0.0;
                            if (!next_token(&p, vtok, sizeof(vtok)) || parse_frac_double(vtok, &vv) != 0) {
                                set_error(model, STRESS_ERR_GEOMETRY, "Invalid ANGLE dimension on line %d", line_no);
                                rc = -1; break;
                            }
                            if (ci_eq(sub, "LA")) vals[0] = vv;
                            else if (ci_eq(sub, "LB")) vals[1] = vv;
                            else vals[2] = vv;
                        } else {
                            double vv = 0.0;
                            if (parse_frac_double(sub, &vv) != 0 || cnt >= 3) {
                                set_error(model, STRESS_ERR_GEOMETRY, "Invalid ANGLE token '%s' on line %d", sub, line_no);
                                rc = -1; break;
                            }
                            vals[cnt++] = vv;
                        }
                    }
                    if (rc != 0) break;
                    if (!has_kw && cnt != 3) {
                        set_error(model, STRESS_ERR_GEOMETRY, "ANGLE requires 3 dimensions on line %d", line_no);
                        rc = -1; break;
                    }
                    for (int k = 0; k < 3; k++) vals[k] = in_to_base(model, vals[k], 1, 0, STRESS_DIM_L_OVER_F);
                    StressSectionProps sp;
                    if (stress_section_angle(vals[0], vals[1], vals[2], &sp) != 0) {
                        set_error(model, STRESS_ERR_GEOMETRY, "Invalid ANGLE dimensions on line %d", line_no);
                        rc = -1; break;
                    }
                    pr.ax = sp.ax; pr.has_ax = 1;
                    pr.ix = sp.ix; pr.has_ix = 1;
                    pr.iy = sp.iy; pr.has_iy = 1;
                    pr.iz = sp.iz; pr.has_iz = 1;
                    pr.has_sec_meta = 1;
                    pr.section_kind = STRESS_SEC_ANGLE;
                    pr.section_name[0] = '\0';
                    memset(pr.section_dims, 0, sizeof(pr.section_dims));
                    pr.section_dims[0] = vals[0];
                    pr.section_dims[1] = vals[1];
                    pr.section_dims[2] = vals[2];
                } else if (ci_eq(tok, "AISC") || find_aisc_shape(tok) != NULL) {
                    char desig[64] = "";
                    if (ci_eq(tok, "AISC")) {
                        char tser[32] = "";
                        if (!next_token(&p, tser, sizeof(tser))) {
                            set_error(model, STRESS_ERR_SYNTAX, "Missing AISC designation on line %d", line_no);
                            rc = -1; break;
                        }
                        if (find_aisc_shape(tser) != NULL) {
                            snprintf(desig, sizeof(desig), "%.63s", tser);
                        } else {
                            char td[32] = "", tw[32] = "";
                            if (!next_token(&p, td, sizeof(td)) || !next_token(&p, tw, sizeof(tw))) {
                                set_error(model, STRESS_ERR_GEOMETRY, "Unknown AISC shape '%s' on line %d", tser, line_no);
                                rc = -1; break;
                            }
                            if (ci_eq(tser, "L")) {
                                char nxt[32] = "";
                                double d_tmp = 0.0;
                                if (peek_const_token(p, nxt, sizeof(nxt)) && parse_frac_double(nxt, &d_tmp) == 0 &&
                                    !ci_eq(nxt, "BETA")) {
                                    next_token(&p, nxt, sizeof(nxt));
                                    snprintf(desig, sizeof(desig), "L%.15sX%.15sX%.15s", td, tw, nxt);
                                } else {
                                    snprintf(desig, sizeof(desig), "L %.15s %.15s", td, tw);
                                }
                            } else {
                                snprintf(desig, sizeof(desig), "%.15sX%.15sX%.15s", tser, td, tw);
                                /* If series + depth + weight (2 numbers), join as SERIES<D>X<W> */
                                snprintf(desig, sizeof(desig), "%.15s%.15sX%.15s", tser, td, tw);
                            }
                        }
                    } else {
                        snprintf(desig, sizeof(desig), "%.63s", tok);
                    }
                    double bt = 0.0, tt = 0.0, bb = 0.0, tb = 0.0;
                    double cov[4] = {0};
                    int ccnt = 0;
                    char sub[64];
                    while (peek_const_token(p, sub, sizeof(sub))) {
                        if (ci_eq(sub, "BETA")) break;
                        next_token(&p, sub, sizeof(sub));
                        if (ci_eq(sub, "TOP")) {
                            char t1v[32], t2v[32];
                            if (!next_token(&p, t1v, sizeof(t1v)) || !next_token(&p, t2v, sizeof(t2v)) ||
                                parse_frac_double(t1v, &bt) != 0 || parse_frac_double(t2v, &tt) != 0) {
                                set_error(model, STRESS_ERR_GEOMETRY, "Invalid AISC TOP cover plate on line %d", line_no);
                                rc = -1; break;
                            }
                        } else if (ci_prefix4(sub, "BOTT") || ci_eq(sub, "BOT")) {
                            char t1v[32], t2v[32];
                            if (!next_token(&p, t1v, sizeof(t1v)) || !next_token(&p, t2v, sizeof(t2v)) ||
                                parse_frac_double(t1v, &bb) != 0 || parse_frac_double(t2v, &tb) != 0) {
                                set_error(model, STRESS_ERR_GEOMETRY, "Invalid AISC BOTTOM cover plate on line %d", line_no);
                                rc = -1; break;
                            }
                        } else if (ci_prefix4(sub, "COVE")) {
                            char t1v[32], t2v[32];
                            if (!next_token(&p, t1v, sizeof(t1v)) || !next_token(&p, t2v, sizeof(t2v)) ||
                                parse_frac_double(t1v, &bt) != 0 || parse_frac_double(t2v, &tt) != 0) {
                                set_error(model, STRESS_ERR_GEOMETRY, "Invalid AISC COVER plate on line %d", line_no);
                                rc = -1; break;
                            }
                            char n1[32];
                            double tmpv = 0.0;
                            if (peek_const_token(p, n1, sizeof(n1)) && !ci_eq(n1, "BETA") &&
                                parse_frac_double(n1, &tmpv) == 0) {
                                next_token(&p, n1, sizeof(n1));
                                char n2[32];
                                if (!next_token(&p, n2, sizeof(n2)) || parse_frac_double(n2, &tb) != 0) {
                                    set_error(model, STRESS_ERR_GEOMETRY, "Invalid AISC COVER plate on line %d", line_no);
                                    rc = -1; break;
                                }
                                bb = tmpv;
                            } else {
                                bb = bt; tb = tt;
                            }
                        } else {
                            double vv = 0.0;
                            if (parse_frac_double(sub, &vv) != 0 || ccnt >= 4) {
                                set_error(model, STRESS_ERR_GEOMETRY, "Invalid AISC token '%s' on line %d", sub, line_no);
                                rc = -1; break;
                            }
                            cov[ccnt++] = vv;
                        }
                    }
                    if (rc != 0) break;
                    if (ccnt == 4) { bt = cov[0]; tt = cov[1]; bb = cov[2]; tb = cov[3]; }
                    else if (ccnt == 2) { bt = cov[0]; tt = cov[1]; bb = cov[0]; tb = cov[1]; }
                    else if (ccnt != 0) {
                        set_error(model, STRESS_ERR_GEOMETRY, "Invalid AISC cover plate values on line %d", line_no);
                        rc = -1; break;
                    }
                    bt = in_to_base(model, bt, 1, 0, STRESS_DIM_L_OVER_F);
                    tt = in_to_base(model, tt, 1, 0, STRESS_DIM_L_OVER_F);
                    bb = in_to_base(model, bb, 1, 0, STRESS_DIM_L_OVER_F);
                    tb = in_to_base(model, tb, 1, 0, STRESS_DIM_L_OVER_F);
                    StressSectionProps sp;
                    if (stress_section_aisc(desig, bt, tt, bb, tb, model->base_len, &sp) != 0) {
                        set_error(model, STRESS_ERR_GEOMETRY, "Unknown AISC shape '%s' on line %d", desig, line_no);
                        rc = -1; break;
                    }
                    pr.ax = sp.ax; pr.has_ax = 1;
                    pr.ix = sp.ix; pr.has_ix = 1;
                    pr.iy = sp.iy; pr.has_iy = 1;
                    pr.iz = sp.iz; pr.has_iz = 1;
                    pr.has_sec_meta = 1;
                    pr.section_kind = STRESS_SEC_AISC;
                    snprintf(pr.section_name, sizeof(pr.section_name), "%.31s", desig);
                    memset(pr.section_dims, 0, sizeof(pr.section_dims));
                    pr.section_dims[0] = bt; pr.section_dims[1] = tt;
                    pr.section_dims[2] = bb; pr.section_dims[3] = tb;
                } else if (ci_eq(tok, "AX")) {
                    char v_tok[64];
                    if (next_token(&p, v_tok, sizeof(v_tok))) {
                        pr.ax = strtod(v_tok, &ep);
                        if (ep != v_tok && *ep == '\0') {
                            pr.ax = in_to_base(model, pr.ax, 2, 0, STRESS_DIM_L_OVER_F);
                            pr.has_ax = 1;
                        }
                    }
                } else if (ci_eq(tok, "AY")) {
                    char v_tok[64];
                    if (next_token(&p, v_tok, sizeof(v_tok))) {
                        pr.ay = strtod(v_tok, &ep);
                        if (ep != v_tok && *ep == '\0') {
                            pr.ay = in_to_base(model, pr.ay, 2, 0, STRESS_DIM_L_OVER_F);
                            pr.has_ay = 1;
                        }
                    }
                } else if (ci_eq(tok, "AZ")) {
                    char v_tok[64];
                    if (next_token(&p, v_tok, sizeof(v_tok))) {
                        pr.az = strtod(v_tok, &ep);
                        if (ep != v_tok && *ep == '\0') {
                            pr.az = in_to_base(model, pr.az, 2, 0, STRESS_DIM_L_OVER_F);
                            pr.has_az = 1;
                        }
                    }
                } else if (ci_eq(tok, "IX")) {
                    char v_tok[64];
                    if (next_token(&p, v_tok, sizeof(v_tok))) {
                        pr.ix = strtod(v_tok, &ep);
                        if (ep != v_tok && *ep == '\0') {
                            pr.ix = in_to_base(model, pr.ix, 4, 0, STRESS_DIM_L_OVER_F);
                            pr.has_ix = 1;
                        }
                    }
                } else if (ci_eq(tok, "IY")) {
                    char v_tok[64];
                    if (next_token(&p, v_tok, sizeof(v_tok))) {
                        pr.iy = strtod(v_tok, &ep);
                        if (ep != v_tok && *ep == '\0') {
                            pr.iy = in_to_base(model, pr.iy, 4, 0, STRESS_DIM_L_OVER_F);
                            pr.has_iy = 1;
                        }
                    }
                } else if (ci_eq(tok, "IZ")) {
                    char v_tok[64];
                    if (next_token(&p, v_tok, sizeof(v_tok))) {
                        pr.iz = strtod(v_tok, &ep);
                        if (ep != v_tok && *ep == '\0') {
                            pr.iz = in_to_base(model, pr.iz, 4, 0, STRESS_DIM_L_OVER_F);
                            pr.has_iz = 1;
                        }
                    }
                } else if (ci_eq(tok, "BETA")) {
                    char v_tok[64];
                    if (next_token(&p, v_tok, sizeof(v_tok))) {
                        pr.beta = strtod(v_tok, &ep);
                        if (ep != v_tok && *ep == '\0') {
                            pr.beta = in_to_base(model, pr.beta, 0, 0, STRESS_DIM_ANGLE);
                            pr.has_beta = 1;
                        }
                    }
                } else if (ci_prefix4(tok, "SEGM")) {
                    char v_tok[64];
                    if (!next_token(&p, v_tok, sizeof(v_tok))) {
                        set_error(model, STRESS_ERR_SYNTAX, "Missing SEGMENTS count on line %d", line_no);
                        rc = -1; break;
                    }
                    long nval = strtol(v_tok, &ep, 10);
                    if (ep == v_tok || *ep != '\0' || nval < 0 || nval > INT_MAX) {
                        set_error(model, STRESS_ERR_SYNTAX, "Invalid SEGMENTS count '%s' on line %d", v_tok, line_no);
                        rc = -1; break;
                    }
                    pr.has_segments = 1;
                    pr.segments = (int)nval;
                }
            }
            if (rc != 0) break;
            if (ensure_capacity((void**)&prop_rules, &max_prop_rules,
                                num_prop_rules, sizeof(PropRule)) != 0) {
                set_error(model, STRESS_ERR_NOMEM, "Out of memory allocating property rules");
                rc = -1; break;
            }
            prop_rules[num_prop_rules++] = pr;
        } else if (strcmp(section, "MSEG") == 0) {
            const char* p = line;
            PropRule pr = {0};
            int er_rc = parse_entity_range(model, &p, line_no, &pr.range);
            if (er_rc < 0) { rc = -1; break; }
            if (er_rc == 0) continue;
            char tok2[64];
            char* ep = NULL;
            if (!next_token(&p, tok2, sizeof(tok2))) {
                if (!pr.range.has_thru && !pr.range.is_all) {
                    model->segments = pr.range.start;
                }
                continue;
            }
            long nval = strtol(tok2, &ep, 10);
            if (ep == tok2 || *ep != '\0' || nval < 0 || nval > INT_MAX) {
                set_error(model, STRESS_ERR_SYNTAX, "Invalid SEGMENTS count '%s' on line %d", tok2, line_no);
                rc = -1; break;
            }
            pr.has_segments = 1; pr.segments = (int)nval;
            if (ensure_capacity((void**)&prop_rules, &max_prop_rules,
                                num_prop_rules, sizeof(PropRule)) != 0) {
                set_error(model, STRESS_ERR_NOMEM, "Out of memory allocating segment rules");
                rc = -1; break;
            }
            prop_rules[num_prop_rules++] = pr;
        } else if (strcmp(section, "RELE") == 0 || strcmp(section, "SPRI") == 0) {
            int is_spring_sec = (strcmp(section, "SPRI") == 0);
            const char* p = line;
            ReleaseRule rr = {0};
            int er_rc = parse_entity_range(model, &p, line_no, &rr.range);
            if (er_rc < 0) { rc = -1; break; }
            if (er_rc == 0) continue;
            char tok[64];
            char* ep = NULL;
            char mode = '\0'; // 'F' or 'M'
            while (next_token(&p, tok, sizeof(tok))) {
                int sp_comp = -1;
                if (ci_prefix4(tok, "FORC")) {
                    mode = 'F';
                } else if (ci_prefix4(tok, "MOME")) {
                    mode = 'M';
                } else if (parse_spring_key(tok, &sp_comp)) {
                    char vtok[64];
                    if (!next_token(&p, vtok, sizeof(vtok))) {
                        set_error(model, STRESS_ERR_SYNTAX,
                                  "Missing spring stiffness after '%s' on line %d", tok, line_no);
                        rc = -1; break;
                    }
                    double kv = strtod(vtok, &ep);
                    if (ep == vtok || *ep != '\0' || !isfinite(kv) || kv < 0.0) {
                        set_error(model, STRESS_ERR_GEOMETRY,
                                  "Invalid spring stiffness '%s' on line %d", vtok, line_no);
                        rc = -1; break;
                    }
                    lock_base_units(model);
                    kv = in_to_base(model, kv, 1, 1,
                                    (sp_comp < 3) ? STRESS_DIM_F_OVER_L : STRESS_DIM_L_TIMES_F);
                    if (!isfinite(kv)) {
                        set_error(model, STRESS_ERR_GEOMETRY,
                                  "Overflow converting spring stiffness on line %d", line_no);
                        rc = -1; break;
                    }
                    rr.has_spring[sp_comp] = 1;
                    rr.spring[sp_comp] = kv;
                    if (!is_spring_sec) rr.rel[sp_comp] = 1;
                } else if (mode != '\0' && tok[1] == '\0') {
                    int comp = dof_index_from_kind_axis(mode, tok[0]);
                    if (comp < 0) continue;
                    char vtok[64];
                    const char* save_p = p;
                    int has_val = 0;
                    double kv = 0.0;
                    if (next_token(&p, vtok, sizeof(vtok))) {
                        kv = strtod(vtok, &ep);
                        if (ep != vtok && *ep == '\0') {
                            has_val = 1;
                        } else {
                            p = save_p;
                        }
                    }
                    if (has_val) {
                        if (!isfinite(kv) || kv < 0.0) {
                            set_error(model, STRESS_ERR_GEOMETRY,
                                      "Invalid spring stiffness '%s' on line %d", vtok, line_no);
                            rc = -1; break;
                        }
                        lock_base_units(model);
                        kv = in_to_base(model, kv, 1, 1,
                                        (comp < 3) ? STRESS_DIM_F_OVER_L : STRESS_DIM_L_TIMES_F);
                        if (!isfinite(kv)) {
                            set_error(model, STRESS_ERR_GEOMETRY,
                                      "Overflow converting spring stiffness on line %d", line_no);
                            rc = -1; break;
                        }
                        rr.has_spring[comp] = 1;
                        rr.spring[comp] = kv;
                        if (!is_spring_sec) rr.rel[comp] = 1;
                    } else if (is_spring_sec) {
                        set_error(model, STRESS_ERR_SYNTAX,
                                  "Missing spring stiffness on line %d", line_no);
                        rc = -1; break;
                    } else {
                        rr.rel[comp] = 1;
                    }
                }
            }
            if (rc != 0) break;
            if (ensure_capacity((void**)&rele_rules, &max_rele_rules,
                                num_rele_rules, sizeof(ReleaseRule)) != 0) {
                set_error(model, STRESS_ERR_NOMEM, "Out of memory allocating release rules");
                rc = -1; break;
            }
            rele_rules[num_rele_rules++] = rr;
        } else if (strcmp(section, "JLOAD") == 0) {
            const char* p = line;
            EntityRange er = {0};
            int er_rc = parse_entity_range(model, &p, line_no, &er);
            if (er_rc < 0) { rc = -1; break; }
            if (er_rc == 0) continue;
            char tok[64];
            char* ep = NULL;
            LoadCase* lc = active_load_case_mut(model);
            while (next_token(&p, tok, sizeof(tok))) {
                char kind = '\0', axis = '\0';
                if (ci_prefix4(tok, "FORC")) kind = 'F';
                else if (ci_prefix4(tok, "MOME")) kind = 'M';
                else if (strlen(tok) == 2 &&
                         (toupper((unsigned char)tok[0]) == 'F' || toupper((unsigned char)tok[0]) == 'M')) {
                    kind = (char)toupper((unsigned char)tok[0]);
                    axis = (char)toupper((unsigned char)tok[1]);
                } else {
                    set_error(model, STRESS_ERR_SYNTAX, "Unexpected token '%s' in JOINT LOADS on line %d", tok, line_no);
                    rc = -1; break;
                }
                if (axis == '\0') {
                    char axis_tok[64];
                    if (!next_token(&p, axis_tok, sizeof(axis_tok)) || axis_tok[1] != '\0') {
                        set_error(model, STRESS_ERR_SYNTAX, "Invalid axis in JOINT LOADS on line %d", line_no);
                        rc = -1; break;
                    }
                    axis = (char)toupper((unsigned char)axis_tok[0]);
                }
                if (axis != 'X' && axis != 'Y' && axis != 'Z') {
                    set_error(model, STRESS_ERR_LOAD, "Invalid axis '%c' in JOINT LOADS on line %d", axis, line_no);
                    rc = -1; break;
                }
                char mag_tok[64];
                if (!next_token(&p, mag_tok, sizeof(mag_tok))) {
                    set_error(model, STRESS_ERR_SYNTAX, "Missing magnitude in JOINT LOADS on line %d", line_no);
                    rc = -1; break;
                }
                double mag = strtod(mag_tok, &ep);
                if (ep == mag_tok || *ep != '\0' || !isfinite(mag)) {
                    set_error(model, STRESS_ERR_SYNTAX, "Invalid magnitude '%s' in JOINT LOADS on line %d", mag_tok, line_no);
                    rc = -1; break;
                }
                lock_base_units(model);
                mag = (kind == 'F') ? in_to_base(model, mag, 0, 1, STRESS_DIM_F_OVER_L)
                                    : in_to_base(model, mag, 1, 1, STRESS_DIM_L_TIMES_F);
                if (!isfinite(mag)) {
                    set_error(model, STRESS_ERR_LOAD, "Overflow converting joint load on line %d", line_no);
                    rc = -1; break;
                }
                if (!er.has_thru && !er.is_all) {
                    if (ensure_capacity((void**)&lc->joint_loads, &lc->max_joint_loads,
                                        lc->num_joint_loads, sizeof(JointLoad)) != 0) {
                        set_error(model, STRESS_ERR_NOMEM, "Out of memory allocating joint loads");
                        rc = -1; break;
                    }
                    lc->joint_loads[lc->num_joint_loads++] = (JointLoad){
                        .jid = er.start, .type = kind, .axis = axis, .magnitude = mag};
                } else {
                    for (int j = 0; j < model->num_joints; j++) {
                        int jid = model->joints[j].id;
                        if (entity_in_range(jid, &er)) {
                            if (ensure_capacity((void**)&lc->joint_loads, &lc->max_joint_loads,
                                                lc->num_joint_loads, sizeof(JointLoad)) != 0) {
                                set_error(model, STRESS_ERR_NOMEM, "Out of memory allocating joint loads");
                                rc = -1; break;
                            }
                            lc->joint_loads[lc->num_joint_loads++] = (JointLoad){
                                .jid = jid, .type = kind, .axis = axis, .magnitude = mag};
                        }
                    }
                    if (rc != 0) break;
                }
            }
            if (rc != 0) break;
        } else if (strcmp(section, "JDISP") == 0) {
            const char* p = line;
            EntityRange er = {0};
            int er_rc = parse_entity_range(model, &p, line_no, &er);
            if (er_rc < 0) { rc = -1; break; }
            if (er_rc == 0) continue;
            char tok[64];
            char* ep = NULL;
            LoadCase* lc = active_load_case_mut(model);
            while (next_token(&p, tok, sizeof(tok))) {
                char kind = '\0', axis = '\0';
                if (ci_prefix4(tok, "FORC") || ci_prefix4(tok, "DISP")) kind = 'F';
                else if (ci_prefix4(tok, "MOME") || ci_prefix4(tok, "ROTA")) kind = 'M';
                else if (strlen(tok) == 2 &&
                         (toupper((unsigned char)tok[0]) == 'F' || toupper((unsigned char)tok[0]) == 'U' ||
                          toupper((unsigned char)tok[0]) == 'M' || toupper((unsigned char)tok[0]) == 'R')) {
                    char c0 = (char)toupper((unsigned char)tok[0]);
                    kind = (c0 == 'F' || c0 == 'U') ? 'F' : 'M';
                    axis = (char)toupper((unsigned char)tok[1]);
                } else if (tok[1] == '\0') {
                    kind = 'F';
                    axis = (char)toupper((unsigned char)tok[0]);
                } else {
                    set_error(model, STRESS_ERR_SYNTAX, "Unexpected token '%s' in JOINT DISPLACEMENTS on line %d", tok, line_no);
                    rc = -1; break;
                }
                if (axis == '\0') {
                    char axis_tok[64];
                    if (!next_token(&p, axis_tok, sizeof(axis_tok)) || axis_tok[1] != '\0') {
                        set_error(model, STRESS_ERR_SYNTAX, "Invalid axis in JOINT DISPLACEMENTS on line %d", line_no);
                        rc = -1; break;
                    }
                    axis = (char)toupper((unsigned char)axis_tok[0]);
                }
                if (axis != 'X' && axis != 'Y' && axis != 'Z') {
                    set_error(model, STRESS_ERR_LOAD, "Invalid axis '%c' in JOINT DISPLACEMENTS on line %d", axis, line_no);
                    rc = -1; break;
                }
                char mag_tok[64];
                if (!next_token(&p, mag_tok, sizeof(mag_tok))) {
                    set_error(model, STRESS_ERR_SYNTAX, "Missing value in JOINT DISPLACEMENTS on line %d", line_no);
                    rc = -1; break;
                }
                double mag = strtod(mag_tok, &ep);
                if (ep == mag_tok || *ep != '\0' || !isfinite(mag)) {
                    set_error(model, STRESS_ERR_SYNTAX, "Invalid value '%s' in JOINT DISPLACEMENTS on line %d", mag_tok, line_no);
                    rc = -1; break;
                }
                lock_base_units(model);
                if (kind == 'F') mag = in_to_base(model, mag, 1, 0, STRESS_DIM_L_OVER_F);
                if (!isfinite(mag)) {
                    set_error(model, STRESS_ERR_LOAD, "Overflow converting joint displacement on line %d", line_no);
                    rc = -1; break;
                }
                if (!er.has_thru && !er.is_all) {
                    if (ensure_capacity((void**)&lc->joint_disps, &lc->max_joint_disps,
                                        lc->num_joint_disps, sizeof(JointDisp)) != 0) {
                        set_error(model, STRESS_ERR_NOMEM, "Out of memory allocating joint displacements");
                        rc = -1; break;
                    }
                    lc->joint_disps[lc->num_joint_disps++] = (JointDisp){
                        .jid = er.start, .type = kind, .axis = axis, .magnitude = mag};
                } else {
                    for (int j = 0; j < model->num_joints; j++) {
                        int jid = model->joints[j].id;
                        if (entity_in_range(jid, &er)) {
                            if (ensure_capacity((void**)&lc->joint_disps, &lc->max_joint_disps,
                                                lc->num_joint_disps, sizeof(JointDisp)) != 0) {
                                set_error(model, STRESS_ERR_NOMEM, "Out of memory allocating joint displacements");
                                rc = -1; break;
                            }
                            lc->joint_disps[lc->num_joint_disps++] = (JointDisp){
                                .jid = jid, .type = kind, .axis = axis, .magnitude = mag};
                        }
                    }
                    if (rc != 0) break;
                }
            }
            if (rc != 0) break;
        } else if (strcmp(section, "COMB") == 0) {
            const char* p = line;
            char tok[64];
            LoadCase* lc = active_load_case_mut(model);
            while (next_token(&p, tok, sizeof(tok))) {
                if (ci_eq(tok, "CASE") || ci_eq(tok, "LOAD")) {
                    if (!next_token(&p, tok, sizeof(tok))) {
                        set_error(model, STRESS_ERR_SYNTAX, "Missing case ID in COMBINE on line %d", line_no);
                        rc = -1; break;
                    }
                }
                char* ep = NULL;
                long cnum = strtol(tok, &ep, 10);
                size_t cidx = SIZE_MAX;
                if (ep != tok && *ep == '\0' && cnum >= 1 && (size_t)cnum <= model->num_load_cases) {
                    cidx = (size_t)(cnum - 1);
                } else {
                    for (size_t k = 0; k < model->active_case; k++) {
                        if (ci_eq(model->load_cases[k].title, tok)) {
                            cidx = k;
                            break;
                        }
                    }
                }
                if (cidx == SIZE_MAX || cidx >= model->active_case) {
                    set_error(model, STRESS_ERR_LOAD, "Invalid case reference '%s' in COMBINE on line %d", tok, line_no);
                    rc = -1; break;
                }
                char ftok[64];
                if (!next_token(&p, ftok, sizeof(ftok))) {
                    set_error(model, STRESS_ERR_SYNTAX, "Missing factor in COMBINE on line %d", line_no);
                    rc = -1; break;
                }
                double fac = strtod(ftok, &ep);
                if (ep == ftok || *ep != '\0' || !isfinite(fac)) {
                    set_error(model, STRESS_ERR_SYNTAX, "Invalid factor '%s' in COMBINE on line %d", ftok, line_no);
                    rc = -1; break;
                }
                if (ensure_capacity((void**)&lc->comb_terms, &lc->max_comb_terms,
                                    lc->num_comb_terms, sizeof(CombTerm)) != 0) {
                    set_error(model, STRESS_ERR_NOMEM, "Out of memory allocating combination terms");
                    rc = -1; break;
                }
                lc->comb_terms[lc->num_comb_terms++] = (CombTerm){.case_idx = cidx, .factor = fac};
            }
            if (rc != 0) break;
        } else if (strcmp(section, "MDIST") == 0) {
            const char* p = line;
            MloadRule mr = {0};
            int er_rc = parse_entity_range(model, &p, line_no, &mr.range);
            if (er_rc < 0) { rc = -1; break; }
            if (er_rc == 0) continue;
            mr.case_idx = model->active_case;
            mr.ml.axis = 'X'; mr.ml.type = 'D';
            char tok[64];
            char* ep = NULL;
            int cnt = 0;
            while (cnt < 12 && next_token(&p, tok, sizeof(tok))) {
                double v = strtod(tok, &ep);
                if (ep == tok || *ep != '\0' || !isfinite(v)) {
                    set_error(model, STRESS_ERR_SYNTAX, "Invalid distortion value '%s' on line %d", tok, line_no);
                    rc = -1; break;
                }
                mr.ml.dist[cnt++] = v;
            }
            if (rc != 0) break;
            if (cnt == 0) {
                set_error(model, STRESS_ERR_LOAD, "Empty MEMBER DISTORTIONS on line %d", line_no);
                rc = -1; break;
            }
            lock_base_units(model);
            if (convert_member_load_to_base(model, &mr.ml) != 0) {
                set_error(model, STRESS_ERR_LOAD, "Overflow converting MEMBER DISTORTIONS on line %d", line_no);
                rc = -1; break;
            }
            if (ensure_capacity((void**)&mload_rules, &max_mload_rules,
                                num_mload_rules, sizeof(MloadRule)) != 0) {
                set_error(model, STRESS_ERR_NOMEM, "Out of memory allocating member load rules");
                rc = -1; break;
            }
            mload_rules[num_mload_rules++] = mr;
        } else if (strcmp(section, "SELFW") == 0) {
            const char* p = line;
            MloadRule mr = {0};
            mr.case_idx = model->active_case;
            mr.ml.axis = 'Y'; mr.ml.type = 'W'; mr.ml.num_vals = 1; mr.ml.vals[0] = 1.0;
            char tok[64];
            char* ep = NULL;
            int er_rc = parse_entity_range(model, &p, line_no, &mr.range);
            if (er_rc < 0) { rc = -1; break; }
            if (er_rc > 0) {
                if (next_token(&p, tok, sizeof(tok))) {
                    char ax = (char)toupper((unsigned char)tok[0]);
                    if (tok[1] == '\0' && (ax == 'X' || ax == 'Y' || ax == 'Z')) {
                        mr.ml.axis = ax;
                        if (next_token(&p, tok, sizeof(tok))) {
                            mr.ml.vals[0] = strtod(tok, &ep);
                        }
                    } else {
                        mr.ml.vals[0] = strtod(tok, &ep);
                    }
                }
            } else {
                if (!next_token(&p, tok, sizeof(tok))) continue;
                mr.range.start = 0; mr.range.end = INT_MAX; mr.range.has_thru = 1; mr.range.is_all = 1;
                mr.range.ex_start = 1; mr.range.ex_end = 0;
                char ax = (char)toupper((unsigned char)tok[0]);
                if (tok[1] == '\0' && (ax == 'X' || ax == 'Y' || ax == 'Z')) {
                    mr.ml.axis = ax;
                    if (next_token(&p, tok, sizeof(tok))) {
                        mr.ml.vals[0] = strtod(tok, &ep);
                    }
                } else {
                    mr.ml.vals[0] = strtod(tok, &ep);
                }
            }
            if (ensure_capacity((void**)&mload_rules, &max_mload_rules,
                                num_mload_rules, sizeof(MloadRule)) != 0) {
                set_error(model, STRESS_ERR_NOMEM, "Out of memory allocating selfweight rules");
                rc = -1; break;
            }
            mload_rules[num_mload_rules++] = mr;
        } else if (strcmp(section, "MLOAD") == 0) {
            const char* p = line;
            MloadRule mr = {0};
            int er_rc = parse_entity_range(model, &p, line_no, &mr.range);
            if (er_rc < 0) { rc = -1; break; }
            if (er_rc == 0) continue;
            mr.case_idx = model->active_case;
            char tok[64];
            char* ep = NULL;
            if (!next_token(&p, tok, sizeof(tok))) continue;

            if (ci_prefix4(tok, "FORC")) {
                char axis_str[16] = "", type_str[32] = "";
                if (!next_token(&p, axis_str, sizeof(axis_str)) ||
                    !next_token(&p, type_str, sizeof(type_str))) {
                    set_error(model, STRESS_ERR_SYNTAX,
                              "Incomplete member load on line %d", line_no);
                    rc = -1; break;
                }
                if (axis_str[1] != '\0') {
                    set_error(model, STRESS_ERR_LOAD,
                              "Invalid member load axis '%s' on line %d", axis_str, line_no);
                    rc = -1; break;
                }
                mr.ml.axis = (char)toupper((unsigned char)axis_str[0]);
                if (mr.ml.axis != 'X' && mr.ml.axis != 'Y' && mr.ml.axis != 'Z') {
                    set_error(model, STRESS_ERR_LOAD,
                              "Invalid member load axis '%c' on line %d", mr.ml.axis, line_no);
                    rc = -1; break;
                }
                if (parse_mload_type(type_str, &mr.ml.type) != 0) {
                    set_error(model, STRESS_ERR_LOAD,
                              "Unsupported member load type '%s' on line %d", type_str, line_no);
                    rc = -1; break;
                }
                while (next_token(&p, tok, sizeof(tok))) {
                    if (ci_prefix4(tok, "ANGL")) {
                        char atok[64];
                        if (!next_token(&p, atok, sizeof(atok))) {
                            set_error(model, STRESS_ERR_SYNTAX, "Missing ANGLE value on line %d", line_no);
                            rc = -1; break;
                        }
                        double ang = strtod(atok, &ep);
                        if (ep == atok || *ep != '\0' || !isfinite(ang)) {
                            set_error(model, STRESS_ERR_SYNTAX, "Invalid ANGLE '%s' on line %d", atok, line_no);
                            rc = -1; break;
                        }
                        mr.ml.has_angle = 1;
                        mr.ml.angle_deg = ang;
                    } else {
                        if (mr.ml.num_vals >= 4) {
                            set_error(model, STRESS_ERR_SYNTAX,
                                      "Too many member load values on line %d", line_no);
                            rc = -1; break;
                        }
                        double val = strtod(tok, &ep);
                        if (ep == tok || *ep != '\0' || !isfinite(val)) {
                            set_error(model, STRESS_ERR_SYNTAX,
                                      "Invalid numeric value in member load on line %d", line_no);
                            rc = -1; break;
                        }
                        mr.ml.vals[mr.ml.num_vals++] = val;
                    }
                }
                if (rc != 0) break;
                int valid_count = 0;
                if (mr.ml.type == 'U') valid_count = (mr.ml.num_vals == 1 || mr.ml.num_vals == 3);
                else if (mr.ml.type == 'C') valid_count = (mr.ml.num_vals == 1 || mr.ml.num_vals == 2);
                else if (mr.ml.type == 'L') valid_count = (mr.ml.num_vals == 2 || mr.ml.num_vals == 4);
                if (!valid_count) {
                    set_error(model, STRESS_ERR_LOAD,
                              "Wrong number of values (%d) for member load on line %d",
                              mr.ml.num_vals, line_no);
                    rc = -1; break;
                }
            } else if (ci_prefix4(tok, "MOME")) {
                char axis_str[16] = "";
                if (!next_token(&p, axis_str, sizeof(axis_str)) || axis_str[1] != '\0') {
                    set_error(model, STRESS_ERR_SYNTAX, "Invalid MOMENT axis on line %d", line_no);
                    rc = -1; break;
                }
                mr.ml.axis = (char)toupper((unsigned char)axis_str[0]);
                if (mr.ml.axis != 'X' && mr.ml.axis != 'Y' && mr.ml.axis != 'Z') {
                    set_error(model, STRESS_ERR_LOAD, "Invalid MOMENT axis '%c' on line %d", mr.ml.axis, line_no);
                    rc = -1; break;
                }
                mr.ml.type = 'M';
                if (peek_const_token(p, tok, sizeof(tok)) && ci_prefix4(tok, "CONC")) {
                    next_token(&p, tok, sizeof(tok));
                }
                while (next_token(&p, tok, sizeof(tok))) {
                    if (mr.ml.num_vals >= 2) {
                        set_error(model, STRESS_ERR_SYNTAX, "Too many MOMENT values on line %d", line_no);
                        rc = -1; break;
                    }
                    double val = strtod(tok, &ep);
                    if (ep == tok || *ep != '\0' || !isfinite(val)) {
                        set_error(model, STRESS_ERR_SYNTAX, "Invalid MOMENT value on line %d", line_no);
                        rc = -1; break;
                    }
                    mr.ml.vals[mr.ml.num_vals++] = val;
                }
                if (rc != 0) break;
                if (mr.ml.num_vals != 1 && mr.ml.num_vals != 2) {
                    set_error(model, STRESS_ERR_LOAD, "MOMENT load requires 1 or 2 values on line %d", line_no);
                    rc = -1; break;
                }
            } else if (ci_prefix4(tok, "DIST")) {
                mr.ml.axis = 'X';
                mr.ml.type = 'D';
                int cnt = 0;
                while (cnt < 12 && next_token(&p, tok, sizeof(tok))) {
                    double v = strtod(tok, &ep);
                    if (ep == tok || *ep != '\0' || !isfinite(v)) {
                        set_error(model, STRESS_ERR_SYNTAX, "Invalid DISTORTION value on line %d", line_no);
                        rc = -1; break;
                    }
                    mr.ml.dist[cnt++] = v;
                }
                if (rc != 0) break;
            } else if (ci_prefix4(tok, "TEMP")) {
                mr.ml.axis = 'X';
                mr.ml.type = 'T';
                if (!next_token(&p, tok, sizeof(tok))) {
                    set_error(model, STRESS_ERR_SYNTAX, "Missing TEMPERATURE value on line %d", line_no);
                    rc = -1; break;
                }
                double v = strtod(tok, &ep);
                if (ep == tok || *ep != '\0' || !isfinite(v)) {
                    set_error(model, STRESS_ERR_SYNTAX, "Invalid TEMPERATURE value on line %d", line_no);
                    rc = -1; break;
                }
                mr.ml.vals[0] = v; mr.ml.num_vals = 1;
            } else if (ci_prefix4(tok, "SHRI")) {
                mr.ml.axis = 'X';
                mr.ml.type = 'S';
                if (!next_token(&p, tok, sizeof(tok))) {
                    set_error(model, STRESS_ERR_SYNTAX, "Missing SHRINKAGE value on line %d", line_no);
                    rc = -1; break;
                }
                double v = strtod(tok, &ep);
                if (ep == tok || *ep != '\0' || !isfinite(v)) {
                    set_error(model, STRESS_ERR_SYNTAX, "Invalid SHRINKAGE value on line %d", line_no);
                    rc = -1; break;
                }
                mr.ml.vals[0] = v; mr.ml.num_vals = 1;
            } else if (ci_prefix4(tok, "SELF")) {
                mr.ml.axis = 'Y';
                mr.ml.type = 'W';
                mr.ml.vals[0] = 1.0; mr.ml.num_vals = 1;
                if (next_token(&p, tok, sizeof(tok))) {
                    char ax = (char)toupper((unsigned char)tok[0]);
                    if (tok[1] == '\0' && (ax == 'X' || ax == 'Y' || ax == 'Z')) {
                        mr.ml.axis = ax;
                        if (next_token(&p, tok, sizeof(tok))) {
                            mr.ml.vals[0] = strtod(tok, &ep);
                        }
                    } else {
                        mr.ml.vals[0] = strtod(tok, &ep);
                    }
                }
            } else if (ci_prefix4(tok, "GLOB")) {
                char axis_str[16] = "", type_str[32] = "";
                if (!next_token(&p, axis_str, sizeof(axis_str)) ||
                    !next_token(&p, type_str, sizeof(type_str)) || axis_str[1] != '\0') {
                    set_error(model, STRESS_ERR_SYNTAX, "Incomplete GLOBAL member load on line %d", line_no);
                    rc = -1; break;
                }
                mr.ml.axis = (char)toupper((unsigned char)axis_str[0]);
                if (mr.ml.axis != 'X' && mr.ml.axis != 'Y' && mr.ml.axis != 'Z') {
                    set_error(model, STRESS_ERR_LOAD, "Invalid GLOBAL axis '%c' on line %d", mr.ml.axis, line_no);
                    rc = -1; break;
                }
                char sub_t = '\0';
                if (parse_mload_type(type_str, &sub_t) != 0) {
                    set_error(model, STRESS_ERR_LOAD, "Unsupported GLOBAL load type '%s' on line %d", type_str, line_no);
                    rc = -1; break;
                }
                mr.ml.type = 'G';
                mr.ml.dist[0] = (sub_t == 'U') ? 0.0 : ((sub_t == 'L') ? 1.0 : 2.0);
                while (next_token(&p, tok, sizeof(tok))) {
                    if (mr.ml.num_vals >= 4) {
                        set_error(model, STRESS_ERR_SYNTAX, "Too many GLOBAL load values on line %d", line_no);
                        rc = -1; break;
                    }
                    double val = strtod(tok, &ep);
                    if (ep == tok || *ep != '\0' || !isfinite(val)) {
                        set_error(model, STRESS_ERR_SYNTAX, "Invalid GLOBAL load value on line %d", line_no);
                        rc = -1; break;
                    }
                    mr.ml.vals[mr.ml.num_vals++] = val;
                }
                if (rc != 0) break;
                int valid_count = 0;
                if (sub_t == 'U') valid_count = (mr.ml.num_vals == 1 || mr.ml.num_vals == 3);
                else if (sub_t == 'C') valid_count = (mr.ml.num_vals == 1 || mr.ml.num_vals == 2);
                else if (sub_t == 'L') valid_count = (mr.ml.num_vals == 2 || mr.ml.num_vals == 4);
                if (!valid_count) {
                    set_error(model, STRESS_ERR_LOAD, "Wrong number of values (%d) for GLOBAL load on line %d",
                              mr.ml.num_vals, line_no);
                    rc = -1; break;
                }
            } else {
                continue;
            }

            lock_base_units(model);
            if (convert_member_load_to_base(model, &mr.ml) != 0) {
                set_error(model, STRESS_ERR_LOAD, "Overflow converting member load on line %d", line_no);
                rc = -1; break;
            }
            if (ensure_capacity((void**)&mload_rules, &max_mload_rules,
                                num_mload_rules, sizeof(MloadRule)) != 0) {
                set_error(model, STRESS_ERR_NOMEM, "Out of memory allocating member load rules");
                rc = -1; break;
            }
            mload_rules[num_mload_rules++] = mr;
        } else if (strcmp(section, "MRELE") == 0) {
            const char* p = line;
            MembReleaseRule mrr = {0};
            int er_rc = parse_entity_range(model, &p, line_no, &mrr.range);
            if (er_rc < 0) { rc = -1; break; }
            if (er_rc == 0) continue;
            char tok[64];
            int end_target = 0; /* 1 = START, 2 = END, 3 = BOTH */
            char mode = '\0';   /* 'F' or 'M' */
            while (next_token(&p, tok, sizeof(tok))) {
                if (ci_prefix4(tok, "STAR")) {
                    end_target = 1;
                    mode = '\0';
                } else if (ci_eq(tok, "END")) {
                    end_target = 2;
                    mode = '\0';
                } else if (ci_prefix4(tok, "BOTH")) {
                    end_target = 3;
                    mode = '\0';
                } else if (ci_prefix4(tok, "FORC")) {
                    if (end_target == 0) {
                        set_error(model, STRESS_ERR_SYNTAX,
                                  "Missing START/END before FORCE in MEMBER RELEASES on line %d", line_no);
                        rc = -1; break;
                    }
                    mode = 'F';
                } else if (ci_prefix4(tok, "MOME")) {
                    if (end_target == 0) {
                        set_error(model, STRESS_ERR_SYNTAX,
                                  "Missing START/END before MOMENT in MEMBER RELEASES on line %d", line_no);
                        rc = -1; break;
                    }
                    mode = 'M';
                } else if (end_target != 0 && strlen(tok) == 2 &&
                           (toupper((unsigned char)tok[0]) == 'F' ||
                            toupper((unsigned char)tok[0]) == 'M')) {
                    int comp = dof_index_from_kind_axis(tok[0], tok[1]);
                    if (comp < 0) {
                        set_error(model, STRESS_ERR_SYNTAX,
                                  "Invalid release '%s' in MEMBER RELEASES on line %d", tok, line_no);
                        rc = -1; break;
                    }
                    if (end_target & 1) mrr.start_rel[comp] = 1;
                    if (end_target & 2) mrr.end_rel[comp] = 1;
                } else if (mode != '\0' && end_target != 0 && tok[1] == '\0') {
                    int comp = dof_index_from_kind_axis(mode, tok[0]);
                    if (comp < 0) {
                        set_error(model, STRESS_ERR_SYNTAX,
                                  "Invalid release axis '%s' in MEMBER RELEASES on line %d", tok, line_no);
                        rc = -1; break;
                    }
                    if (end_target & 1) mrr.start_rel[comp] = 1;
                    if (end_target & 2) mrr.end_rel[comp] = 1;
                } else {
                    set_error(model, STRESS_ERR_SYNTAX,
                              "Unexpected token '%s' in MEMBER RELEASES on line %d", tok, line_no);
                    rc = -1; break;
                }
            }
            if (rc != 0) break;
            if (ensure_capacity((void**)&mrele_rules, &max_mrele_rules,
                                num_mrele_rules, sizeof(MembReleaseRule)) != 0) {
                set_error(model, STRESS_ERR_NOMEM, "Out of memory allocating member release rules");
                rc = -1; break;
            }
            mrele_rules[num_mrele_rules++] = mrr;
        }
    }
    if (rstat < 0) {
        set_error(model, STRESS_ERR_IO, "Failed reading input around line %d", line_no + 1);
        rc = -1;
    }

    if (rc == 0) {
        MemMatAcc def_acc = {.has_E = 0, .has_G_exp = 0, .E = 0.0, .G = 0.0, .nu = 0.2};
        MemMatAcc* mem_acc = NULL;
        if (model->num_members > 0) {
            mem_acc = calloc((size_t)model->num_members, sizeof(MemMatAcc));
            if (!mem_acc) {
                set_error(model, STRESS_ERR_NOMEM, "Out of memory allocating material properties");
                rc = -1;
            } else {
                for (int i = 0; i < model->num_members; i++) {
                    mem_acc[i].nu = 0.2;
                }
            }
        }
        if (rc == 0) {
            for (int r = 0; r < num_const_rules; r++) {
                ConstRule cr = const_rules[r];
                if (cr.is_all && cr.span_count == 0) {
                    apply_mat_rule(&def_acc, cr.kind, cr.val);
                    for (int i = 0; i < model->num_members; i++) {
                        apply_mat_rule(&mem_acc[i], cr.kind, cr.val);
                    }
                } else {
                    for (int i = 0; i < model->num_members; i++) {
                        int m_id = model->members[i].id;
                        int in_span = 0;
                        for (int s = 0; s < cr.span_count; s++) {
                            ConstSpan sp = const_spans[cr.span_offset + s];
                            if (m_id >= sp.start && m_id <= sp.end) {
                                in_span = 1;
                                break;
                            }
                        }
                        if (cr.is_all ? !in_span : in_span) {
                            apply_mat_rule(&mem_acc[i], cr.kind, cr.val);
                        }
                    }
                }
            }
            if (def_acc.has_E) {
                model->E = def_acc.E;
                model->has_E = 1;
            }
            if (def_acc.has_G_exp) {
                model->G = def_acc.G;
                model->has_G = 1;
            } else if (def_acc.has_E) {
                model->G = def_acc.E / (2.0 * (1.0 + def_acc.nu));
                model->has_G = 1;
            }
            if (def_acc.has_cte) {
                model->cte = def_acc.cte;
                model->has_cte = 1;
            }
            if (def_acc.has_density) {
                model->density = def_acc.density;
                model->has_density = 1;
            }
            for (int i = 0; i < model->num_members; i++) {
                Member* m = &model->members[i];
                if (mem_acc[i].has_E) {
                    m->E = mem_acc[i].E;
                    m->has_E = 1;
                }
                if (mem_acc[i].has_G_exp) {
                    m->G = mem_acc[i].G;
                    m->has_G = 1;
                } else if (mem_acc[i].has_E) {
                    m->G = mem_acc[i].E / (2.0 * (1.0 + mem_acc[i].nu));
                    m->has_G = 1;
                }
                if (mem_acc[i].has_cte) {
                    m->cte = mem_acc[i].cte;
                    m->has_cte = 1;
                }
                if (mem_acc[i].has_density) {
                    m->density = mem_acc[i].density;
                    m->has_density = 1;
                }
            }
            if (!model->has_E && model->num_members > 0 && model->members[0].has_E) {
                model->E = model->members[0].E;
                if (!model->has_G && model->members[0].has_G) {
                    model->G = model->members[0].G;
                }
            }
        }
        free(mem_acc);
    }

    if (rc == 0) {
        static const char* const rel_tags[6] = {"FX", "FY", "FZ", "MX", "MY", "MZ"};
        remap_2d_joints_to_plane(model);
        for (int r = 0; r < num_prop_rules; r++) {
            PropRule pr = prop_rules[r];
            for (int i = 0; i < model->num_members; i++) {
                if (entity_in_range(model->members[i].id, &pr.range)) {
                    if (pr.has_ax) model->members[i].ax = pr.ax;
                    if (pr.has_ay) model->members[i].ay = pr.ay;
                    if (pr.has_az) model->members[i].az = pr.az;
                    if (pr.has_ix) model->members[i].ix = pr.ix;
                    if (pr.has_iy) model->members[i].iy = pr.iy;
                    if (pr.has_iz) model->members[i].iz = pr.iz;
                    if (pr.has_beta) model->members[i].beta = pr.beta;
                    if (pr.has_segments) {
                        model->members[i].segments = pr.segments;
                        model->members[i].has_segments = 1;
                    }
                    if (pr.has_sec_meta) {
                        model->members[i].section_kind = pr.section_kind;
                        snprintf(model->members[i].section_name,
                                 sizeof(model->members[i].section_name),
                                 "%.31s", pr.section_name);
                        memcpy(model->members[i].section_dims, pr.section_dims,
                               sizeof(pr.section_dims));
                    }
                }
            }
        }
        for (int r = 0; r < num_rele_rules; r++) {
            ReleaseRule rr = rele_rules[r];
            for (int i = 0; i < model->num_joints; i++) {
                if (entity_in_range(model->joints[i].id, &rr.range)) {
                    char* rel = model->joints[i].releases;
                    size_t cap = sizeof(model->joints[i].releases);
                    for (int c = 0; c < 6; c++) {
                        if (rr.rel[c]) append_release_tag(rel, cap, rel_tags[c]);
                        if (rr.has_spring[c]) model->joints[i].springs[c] = rr.spring[c];
                    }
                }
            }
        }
        for (int r = 0; r < num_mrele_rules; r++) {
            MembReleaseRule mrr = mrele_rules[r];
            for (int i = 0; i < model->num_members; i++) {
                if (entity_in_range(model->members[i].id, &mrr.range)) {
                    Member* m = &model->members[i];
                    for (int c = 0; c < 6; c++) {
                        if (mrr.start_rel[c]) {
                            append_release_tag(m->start_releases, sizeof(m->start_releases), rel_tags[c]);
                        }
                        if (mrr.end_rel[c]) {
                            append_release_tag(m->end_releases, sizeof(m->end_releases), rel_tags[c]);
                        }
                    }
                    sync_member_release_mask(m);
                }
            }
        }
        for (int r = 0; r < num_mload_rules; r++) {
            MloadRule mr = mload_rules[r];
            LoadCase* lc = &model->load_cases[mr.case_idx];
            if (!mr.range.has_thru && !mr.range.is_all) {
                mr.ml.mid = mr.range.start;
                if (ensure_capacity((void**)&lc->member_loads, &lc->max_member_loads,
                                    lc->num_member_loads, sizeof(MemberLoad)) != 0) {
                    set_error(model, STRESS_ERR_NOMEM, "Out of memory allocating member loads");
                    rc = -1; break;
                }
                lc->member_loads[lc->num_member_loads++] = mr.ml;
            } else {
                int matched = 0;
                for (int i = 0; i < model->num_members; i++) {
                    int m_id = model->members[i].id;
                    if (entity_in_range(m_id, &mr.range)) {
                        mr.ml.mid = m_id;
                        if (ensure_capacity((void**)&lc->member_loads, &lc->max_member_loads,
                                            lc->num_member_loads, sizeof(MemberLoad)) != 0) {
                            set_error(model, STRESS_ERR_NOMEM,
                                      "Out of memory allocating member loads");
                            rc = -1; break;
                        }
                        lc->member_loads[lc->num_member_loads++] = mr.ml;
                        matched = 1;
                    }
                }
                if (rc != 0) break;
                if (!matched && !mr.range.is_all) {
                    mr.ml.mid = mr.range.start;
                    if (ensure_capacity((void**)&lc->member_loads, &lc->max_member_loads,
                                        lc->num_member_loads, sizeof(MemberLoad)) != 0) {
                        set_error(model, STRESS_ERR_NOMEM, "Out of memory allocating member loads");
                        rc = -1; break;
                    }
                    lc->member_loads[lc->num_member_loads++] = mr.ml;
                }
            }
        }
    }

    free(const_rules);
    free(const_spans);
    free(prop_rules);
    free(rele_rules);
    free(mrele_rules);
    free(mload_rules);
    free(line);
    if (rc != 0) {
        reset_model(model);
        return -1;
    }
    return 0;
}

int stress_load_stream(StressModel* model, FILE* stream) {
    if (!model || !stream) {
        set_error(model, STRESS_ERR_INVALID_ARG, "Null model or stream");
        return -1;
    }
    LineSource src = {.stream = stream};
    return stress_load_internal(model, &src);
}

int stress_load_buffer(StressModel* model, const char* buffer, size_t length) {
    if (!model || !buffer) {
        set_error(model, STRESS_ERR_INVALID_ARG, "Null model or buffer");
        return -1;
    }
    LineSource src = {.buffer = buffer, .length = length};
    return stress_load_internal(model, &src);
}

int stress_load_dat(StressModel* model, const char* filename) {
    if (!model || !filename) {
        set_error(model, STRESS_ERR_INVALID_ARG, "Null model or filename");
        return -1;
    }
    FILE* f = fopen(filename, "r");
    if (!f) {
        set_error(model, STRESS_ERR_IO, "Cannot open file '%s'", filename);
        return -1;
    }
    LineSource src = {.stream = f};
    int rc = stress_load_internal(model, &src);
    fclose(f);
    return rc;
}

static inline size_t banded_upper_idx(size_t n, size_t half_bw, size_t r, size_t c) {
    size_t base = r * half_bw + (c - r);
    if (r > n - half_bw) {
        size_t d = r - (n - half_bw);
        base -= (d * (d - 1)) / 2;
    }
    return base;
}

static int factor_banded_cholesky_upper(double* U_packed, double* scale,
                                        size_t n, size_t half_bw, size_t* out_fail_eq) {
    if (n == 0 || half_bw == 0 || half_bw > n) return -1;

    for (size_t i = 0; i < n; i++) {
        size_t c_max = (i + half_bw < n) ? (i + half_bw - 1) : (n - 1);
        for (size_t c = i; c <= c_max; c++) {
            if (!isfinite(U_packed[banded_upper_idx(n, half_bw, i, c)])) {
                if (out_fail_eq) *out_fail_eq = i;
                return -1;
            }
        }
        double diag = U_packed[banded_upper_idx(n, half_bw, i, i)];
        if (!isfinite(diag) || diag <= 0.0) {
            if (out_fail_eq) *out_fail_eq = i;
            return -1;
        }
        scale[i] = sqrt(diag);
    }

    for (size_t r = 0; r < n; r++) {
        size_t c_max = (r + half_bw < n) ? (r + half_bw - 1) : (n - 1);
        for (size_t c = r; c <= c_max; c++) {
            U_packed[banded_upper_idx(n, half_bw, r, c)] /= (scale[r] * scale[c]);
        }
    }

    /* In-place upper-triangular Cholesky: K_scaled = U^T * U */
    for (size_t i = 0; i < n; i++) {
        size_t j_min = (i + 1 > half_bw) ? (i + 1 - half_bw) : 0;
        for (size_t j = j_min; j < i; j++) {
            double sum = U_packed[banded_upper_idx(n, half_bw, j, i)];
            for (size_t m = j_min; m < j; m++) {
                sum -= U_packed[banded_upper_idx(n, half_bw, m, j)] *
                       U_packed[banded_upper_idx(n, half_bw, m, i)];
            }
            U_packed[banded_upper_idx(n, half_bw, j, i)] =
                sum / U_packed[banded_upper_idx(n, half_bw, j, j)];
        }
        double d_i = U_packed[banded_upper_idx(n, half_bw, i, i)];
        for (size_t m = j_min; m < i; m++) {
            double umi = U_packed[banded_upper_idx(n, half_bw, m, i)];
            d_i -= umi * umi;
        }
        if (!isfinite(d_i) || d_i <= 1e-12) {
            if (out_fail_eq) *out_fail_eq = i;
            return -1;
        }
        U_packed[banded_upper_idx(n, half_bw, i, i)] = sqrt(d_i);
    }
    return 0;
}

static int solve_banded_cholesky_upper(const double* U_packed, const double* scale,
                                       size_t n, size_t half_bw,
                                       const double* F_rhs, double* u_out) {
    if (n == 0 || half_bw == 0 || half_bw > n) return -1;
    for (size_t i = 0; i < n; i++) {
        if (!isfinite(F_rhs[i])) return -1;
    }

    /* Forward substitution: U^T * y = D^{-1/2} * F */
    for (size_t i = 0; i < n; i++) {
        double sum = F_rhs[i] / scale[i];
        size_t m_min = (i + 1 > half_bw) ? (i + 1 - half_bw) : 0;
        for (size_t m = m_min; m < i; m++) {
            sum -= U_packed[banded_upper_idx(n, half_bw, m, i)] * u_out[m];
        }
        u_out[i] = sum / U_packed[banded_upper_idx(n, half_bw, i, i)];
    }

    /* Backward substitution: U * u_scaled = y, then u = D^{-1/2} * u_scaled */
    for (size_t ii = n; ii > 0; ii--) {
        size_t i = ii - 1;
        double sum = u_out[i];
        size_t j_max = (i + half_bw < n) ? (i + half_bw - 1) : (n - 1);
        for (size_t j = i + 1; j <= j_max; j++) {
            sum -= U_packed[banded_upper_idx(n, half_bw, i, j)] * u_out[j];
        }
        u_out[i] = sum / U_packed[banded_upper_idx(n, half_bw, i, i)];
    }
    for (size_t i = 0; i < n; i++) {
        u_out[i] /= scale[i];
        if (!isfinite(u_out[i])) return -1;
    }
    return 0;
}

static void build_member_rotation_3d(double dx, double dy, double dz, double L,
                                     double beta_rad, double R[3][3]) {
    double cx = dx / L;
    double cy = dy / L;
    double cz = dz / L;
    double cxz = hypot(cx, cz);
    double cb = cos(beta_rad);
    double sb = sin(beta_rad);

    if (cxz <= 1e-12) {
        double sy = (cy >= 0.0) ? 1.0 : -1.0;
        R[0][0] = 0.0;      R[0][1] = sy;  R[0][2] = 0.0;
        R[1][0] = -sy * cb; R[1][1] = 0.0; R[1][2] = sb;
        R[2][0] = sy * sb;  R[2][1] = 0.0; R[2][2] = cb;
    } else {
        R[0][0] = cx;
        R[0][1] = cy;
        R[0][2] = cz;

        R[1][0] = (-cx * cy * cb - cz * sb) / cxz;
        R[1][1] = cxz * cb;
        R[1][2] = (-cy * cz * cb + cx * sb) / cxz;

        R[2][0] = (cx * cy * sb - cz * cb) / cxz;
        R[2][1] = -cxz * sb;
        R[2][2] = (cy * cz * sb + cx * cb) / cxz;
    }
}

static void build_member_local_stiffness_12(double E, double G, double ax, double ay,
                                            double az, double ix, double iy, double iz,
                                            double L, int is_truss, double kl[12][12]) {
    for (int r = 0; r < 12; r++) {
        for (int col = 0; col < 12; col++) kl[r][col] = 0.0;
    }
    double ka = E * ax / L;
    kl[0][0] = ka;  kl[0][6] = -ka;
    kl[6][0] = -ka; kl[6][6] = ka;
    if (is_truss) return;

    double kt = G * ix / L;
    kl[3][3] = kt;  kl[3][9] = -kt;
    kl[9][3] = -kt; kl[9][9] = kt;

    double L2 = L * L;
    double L3 = L2 * L;

    /* Flexure in x-y plane (bending about local z): DOFs 1, 5, 7, 11 */
    double phi_y = (ay > 0.0) ? (12.0 * E * iz / (G * ay * L2)) : 0.0;
    double dy = 1.0 + phi_y;
    double c1y = 12.0 * E * iz / (L3 * dy);
    double c2y = 6.0 * E * iz / (L2 * dy);
    double c3y = (4.0 + phi_y) * E * iz / (L * dy);
    double c4y = (2.0 - phi_y) * E * iz / (L * dy);
    double k_xy[4][4] = {
        {  c1y,  c2y, -c1y,  c2y },
        {  c2y,  c3y, -c2y,  c4y },
        { -c1y, -c2y,  c1y, -c2y },
        {  c2y,  c4y, -c2y,  c3y }
    };
    int idx_xy[4] = {1, 5, 7, 11};
    for (int r = 0; r < 4; r++) {
        for (int col = 0; col < 4; col++) {
            kl[idx_xy[r]][idx_xy[col]] = k_xy[r][col];
        }
    }

    /* Flexure in x-z plane (bending about local y): DOFs 2, 4, 8, 10 */
    double phi_z = (az > 0.0) ? (12.0 * E * iy / (G * az * L2)) : 0.0;
    double dz = 1.0 + phi_z;
    double c1z = 12.0 * E * iy / (L3 * dz);
    double c2z = 6.0 * E * iy / (L2 * dz);
    double c3z = (4.0 + phi_z) * E * iy / (L * dz);
    double c4z = (2.0 - phi_z) * E * iy / (L * dz);
    double k_xz[4][4] = {
        {  c1z, -c2z, -c1z, -c2z },
        { -c2z,  c3z,  c2z,  c4z },
        { -c1z,  c2z,  c1z,  c2z },
        { -c2z,  c4z,  c2z,  c3z }
    };
    int idx_xz[4] = {2, 4, 8, 10};
    for (int r = 0; r < 4; r++) {
        for (int col = 0; col < 4; col++) {
            kl[idx_xz[r]][idx_xz[col]] = k_xz[r][col];
        }
    }
}

static void cantilever_v1_m1(double a, double b, double L, double* V1, double* M1) {
    double L2 = L * L;
    double L3 = L2 * L;
    *V1 = -12.0 * (0.5 * a * L - b) / L3;
    *M1 = (2.0 * a * L - 6.0 * b) / L2;
}

static int compute_member_load_fef_12_basic(char axis, char type, int num_vals,
                                          const double vals[4], double L, double fef_l[12]) {
    for (int i = 0; i < 12; i++) fef_l[i] = 0.0;
    if (axis != 'X' && axis != 'Y' && axis != 'Z') return -1;

    if (type == 'U' || type == 'L') {
        double wa = 0.0, wb = 0.0, la = 0.0, lb = L;
        if (type == 'U') {
            wa = vals[0];
            wb = wa;
            if (num_vals >= 3 && !(vals[1] == 0.0 && vals[2] == 0.0)) {
                la = vals[1];
                lb = vals[2];
            }
        } else {
            wa = vals[0];
            wb = vals[1];
            if (num_vals >= 4 && !(vals[2] == 0.0 && vals[3] == 0.0)) {
                la = vals[2];
                lb = vals[3];
            }
        }
        if (!isfinite(wa) || !isfinite(wb) || !isfinite(la) || !isfinite(lb) ||
            la < 0.0 || lb > L || la >= lb) {
            return -1;
        }
        double c = lb - la;
        double d2 = L - lb;
        double s0 = 0.5 * (wa + wb);
        double s1 = (2.0 * wa + wb) / 6.0;
        double s2 = (3.0 * wa + wb) / 12.0;
        double s3 = (4.0 * wa + wb) / 20.0;
        double F_tot = c * s0;
        double M_load_2 = c * (d2 * s0 + c * s1);
        if (axis == 'X') {
            double fx1 = -M_load_2 / L;
            double fx2 = -(F_tot + fx1);
            fef_l[0] = fx1;
            fef_l[6] = fx2;
        } else {
            double a = 0.5 * c * (d2 * d2 * s0 + 2.0 * d2 * c * s1 + c * c * s2);
            double b = (c / 6.0) * (d2 * d2 * d2 * s0 + 3.0 * d2 * d2 * c * s1 +
                                    3.0 * d2 * c * c * s2 + c * c * c * s3);
            double V1 = 0.0, M1 = 0.0;
            cantilever_v1_m1(a, b, L, &V1, &M1);
            double V2 = -F_tot - V1;
            double M2 = -M_load_2 - V1 * L - M1;
            if (axis == 'Z') {
                fef_l[2] = V1; fef_l[4] = M1;
                fef_l[8] = V2; fef_l[10] = M2;
            } else {
                fef_l[1] = V1; fef_l[5] = -M1;
                fef_l[7] = V2; fef_l[11] = -M2;
            }
        }
    } else if (type == 'C') {
        double P = vals[0];
        double x1 = (num_vals == 1) ? (0.5 * L) : vals[1];
        if (!isfinite(P) || !isfinite(x1) || x1 < 0.0 || x1 > L) {
            return -1;
        }
        double d = L - x1;
        if (axis == 'X') {
            fef_l[0] = -P * d / L;
            fef_l[6] = -P * x1 / L;
        } else {
            double a = 0.5 * P * d * d;
            double b = (P * d * d * d) / 6.0;
            double V1 = 0.0, M1 = 0.0;
            cantilever_v1_m1(a, b, L, &V1, &M1);
            double V2 = -P - V1;
            double M2 = -P * d - V1 * L - M1;
            if (axis == 'Z') {
                fef_l[2] = V1; fef_l[4] = M1;
                fef_l[8] = V2; fef_l[10] = M2;
            } else {
                fef_l[1] = V1; fef_l[5] = -M1;
                fef_l[7] = V2; fef_l[11] = -M2;
            }
        }
    } else {
        return -1;
    }
    return 0;
}

static int compute_member_load_fef_12(const MemberLoad* ml, double L, double fef_l[12]) {
    if (!ml->has_angle || ml->axis == 'X') {
        return compute_member_load_fef_12_basic(ml->axis, ml->type, ml->num_vals, ml->vals, L, fef_l);
    }
    double ang = ml->angle_deg * (STRESS_DOS_PI / 180.0);
    double s = sin(ang), c = cos(ang);
    double v_perp[4] = {ml->vals[0] * s, ml->vals[1], ml->vals[2], ml->vals[3]};
    double v_ax[4] = {ml->vals[0] * c, ml->vals[1], ml->vals[2], ml->vals[3]};
    if (ml->type == 'L') {
        v_perp[1] = ml->vals[1] * s;
        v_ax[1] = ml->vals[1] * c;
    }
    double f_perp[12], f_ax[12];
    if (compute_member_load_fef_12_basic(ml->axis, ml->type, ml->num_vals, v_perp, L, f_perp) != 0 ||
        compute_member_load_fef_12_basic('X', ml->type, ml->num_vals, v_ax, L, f_ax) != 0) {
        return -1;
    }
    for (int i = 0; i < 12; i++) fef_l[i] = f_perp[i] + f_ax[i];
    return 0;
}

static int compute_member_load_fef_full(const StressModel* model, const Member* m, double L,
                                        double R[3][3], double dx, double dy, double dz,
                                        double kl_raw[12][12], const MemberLoad* ml,
                                        double fef_l[12]) {
    for (int i = 0; i < 12; i++) fef_l[i] = 0.0;
    if (ml->type == 'U' || ml->type == 'L' || ml->type == 'C') {
        return compute_member_load_fef_12(ml, L, fef_l);
    }
    if (ml->type == 'M') {
        double M0 = ml->vals[0];
        double x1 = (ml->num_vals <= 1) ? (0.5 * L) : ml->vals[1];
        if (!isfinite(M0) || !isfinite(x1) || x1 < 0.0 || x1 > L) return -1;
        double d = L - x1;
        if (ml->axis == 'X') {
            fef_l[3] = -M0 * d / L;
            fef_l[9] = -M0 * x1 / L;
        } else if (ml->axis == 'Y' || ml->axis == 'Z') {
            double a = M0 * d;
            double b = 0.5 * M0 * d * d;
            double V1 = 0.0, M1 = 0.0;
            cantilever_v1_m1(a, b, L, &V1, &M1);
            double V2 = -V1;
            double M2 = -M0 - V1 * L - M1;
            if (ml->axis == 'Y') {
                fef_l[2] = V1; fef_l[4] = M1;
                fef_l[8] = V2; fef_l[10] = M2;
            } else {
                fef_l[1] = -V1; fef_l[5] = M1;
                fef_l[7] = -V2; fef_l[11] = M2;
            }
        } else {
            return -1;
        }
        return 0;
    }
    if (ml->type == 'D') {
        for (int r = 0; r < 12; r++) {
            double sum = 0.0;
            for (int col = 0; col < 12; col++) sum += kl_raw[r][col] * ml->dist[col];
            fef_l[r] = sum;
        }
        return 0;
    }
    if (ml->type == 'T') {
        double cte = m->has_cte ? m->cte : (model->has_cte ? model->cte : 0.0);
        if (!isfinite(cte) || cte <= 0.0 || !isfinite(ml->vals[0])) return -1;
        double f = m->E * m->ax * cte * ml->vals[0];
        fef_l[0] = f;
        fef_l[6] = -f;
        return 0;
    }
    if (ml->type == 'S') {
        if (!isfinite(ml->vals[0])) return -1;
        double f = m->E * m->ax * ml->vals[0];
        fef_l[0] = -f;
        fef_l[6] = f;
        return 0;
    }
    if (ml->type == 'W') {
        double dens = m->has_density ? m->density : (model->has_density ? model->density : 0.0);
        if (!isfinite(dens) || dens < 0.0 || !isfinite(ml->vals[0])) return -1;
        int ax_idx = (ml->axis == 'X') ? 0 : ((ml->axis == 'Y') ? 1 : ((ml->axis == 'Z') ? 2 : -1));
        if (ax_idx < 0) return -1;
        double qg[3] = {0.0, 0.0, 0.0};
        qg[ax_idx] = -ml->vals[0] * dens * m->ax;
        static const char axes[3] = {'X', 'Y', 'Z'};
        for (int k = 0; k < 3; k++) {
            double ql = R[k][ax_idx] * qg[ax_idx];
            if (fabs(ql) > 0.0) {
                double f_sub[12];
                double v[4] = {ql, 0.0, 0.0, 0.0};
                if (compute_member_load_fef_12_basic(axes[k], 'U', 1, v, L, f_sub) != 0) return -1;
                for (int r = 0; r < 12; r++) fef_l[r] += f_sub[r];
            }
        }
        return 0;
    }
    if (ml->type == 'G') {
        int ax_idx = (ml->axis == 'X') ? 0 : ((ml->axis == 'Y') ? 1 : ((ml->axis == 'Z') ? 2 : -1));
        if (ax_idx < 0) return -1;
        double c_ax = (ax_idx == 0 ? dx : (ax_idx == 1 ? dy : dz)) / L;
        double proj = sqrt(fmax(0.0, 1.0 - c_ax * c_ax));
        char sub_t = (ml->dist[0] > 1.5) ? 'C' : ((ml->dist[0] > 0.5) ? 'L' : 'U');
        static const char axes[3] = {'X', 'Y', 'Z'};
        for (int k = 0; k < 3; k++) {
            double dir = R[k][ax_idx] * proj;
            if (fabs(dir) > 0.0) {
                double v[4] = {ml->vals[0] * dir, ml->vals[1], ml->vals[2], ml->vals[3]};
                if (sub_t == 'L') v[1] = ml->vals[1] * dir;
                double f_sub[12];
                if (compute_member_load_fef_12_basic(axes[k], sub_t, ml->num_vals, v, L, f_sub) != 0) {
                    return -1;
                }
                for (int r = 0; r < 12; r++) fef_l[r] += f_sub[r];
            }
        }
        return 0;
    }
    return -1;
}

static int condense_member_stiffness_12(double kl[12][12], unsigned int release_mask) {
    if (release_mask == 0U) return 0;
    double diag0[12];
    for (int k = 0; k < 12; k++) diag0[k] = kl[k][k];

    for (int k = 0; k < 12; k++) {
        if (!(release_mask & (1U << k))) continue;
        double piv = kl[k][k];
        if (!isfinite(piv) || diag0[k] <= 0.0 || piv <= 1e-12 * diag0[k]) return -1;
        for (int i = 0; i < 12; i++) {
            if (i == k) continue;
            double factor = kl[i][k] / piv;
            if (factor == 0.0) continue;
            for (int j = 0; j < 12; j++) {
                if (j == k) continue;
                kl[i][j] -= factor * kl[k][j];
            }
        }
        for (int i = 0; i < 12; i++) {
            kl[i][k] = 0.0;
            kl[k][i] = 0.0;
        }
    }
    for (int i = 0; i < 12; i++) {
        for (int j = i + 1; j < 12; j++) {
            double avg = 0.5 * (kl[i][j] + kl[j][i]);
            kl[i][j] = avg;
            kl[j][i] = avg;
        }
    }
    return 0;
}

static int condense_member_fef_12(double kl_raw[12][12], unsigned int release_mask,
                                  double fef[12]) {
    if (release_mask == 0U) return 0;
    int rel_idx[12];
    size_t m = 0;
    int any_nz = 0;
    for (int k = 0; k < 12; k++) {
        if (release_mask & (1U << k)) {
            rel_idx[m++] = k;
            if (fef[k] != 0.0) any_nz = 1;
        }
    }
    if (m == 0 || !any_nz) return 0;

    double U_rel[78];
    double scale_rel[12];
    double f_rel[12];
    double u_rel[12];
    for (size_t r = 0; r < m; r++) {
        f_rel[r] = fef[rel_idx[r]];
        for (size_t c = r; c < m; c++) {
            U_rel[banded_upper_idx(m, m, r, c)] = kl_raw[rel_idx[r]][rel_idx[c]];
        }
    }
    if (factor_banded_cholesky_upper(U_rel, scale_rel, m, m, NULL) != 0) return -1;
    if (solve_banded_cholesky_upper(U_rel, scale_rel, m, m, f_rel, u_rel) != 0) return -1;

    double u_hat[12] = {0};
    for (size_t r = 0; r < m; r++) u_hat[rel_idx[r]] = u_rel[r];

    for (int i = 0; i < 12; i++) {
        double sum = 0.0;
        for (int j = 0; j < 12; j++) sum += kl_raw[i][j] * u_hat[j];
        fef[i] -= sum;
    }
    for (size_t r = 0; r < m; r++) fef[rel_idx[r]] = 0.0;
    return 0;
}

static void shell_sort_ints(int* arr, int count) {
    int h = 1;
    while (h < count / 3) h = 3 * h + 1;
    while (h >= 1) {
        for (int i = h; i < count; i++) {
            int v = arr[i];
            int j = i;
            while (j >= h && arr[j - h] > v) {
                arr[j] = arr[j - h];
                j -= h;
            }
            arr[j] = v;
        }
        h /= 3;
    }
}

static void shell_sort_by_deg(int* arr, int count, const int* deg) {
    int h = 1;
    while (h < count / 3) h = 3 * h + 1;
    while (h >= 1) {
        for (int i = h; i < count; i++) {
            int v = arr[i];
            int dv = deg[v];
            int j = i;
            while (j >= h && (deg[arr[j - h]] > dv || (deg[arr[j - h]] == dv && arr[j - h] > v))) {
                arr[j] = arr[j - h];
                j -= h;
            }
            arr[j] = v;
        }
        h /= 3;
    }
}

static int compute_perm_span(int n, int nm, const int* m_idx1, const int* m_idx2, const int* order) {
    int* inv = malloc((size_t)n * sizeof(int));
    if (!inv) return INT_MAX;
    for (int i = 0; i < n; i++) inv[order[i]] = i;
    int max_span = 0;
    for (int e = 0; e < nm; e++) {
        int d = inv[m_idx1[e]] - inv[m_idx2[e]];
        if (d < 0) d = -d;
        if (d > max_span) max_span = d;
    }
    free(inv);
    return max_span;
}

static int compute_cuthill_mckee_order(int n, int nm, const int* m_idx1, const int* m_idx2,
                                       int* out_order) {
    for (int i = 0; i < n; i++) out_order[i] = i;
    if (n <= 2 || nm <= 0) return 0;

    int orig_span = compute_perm_span(n, nm, m_idx1, m_idx2, out_order);
    if (orig_span <= 1) return 0;

    int* deg = calloc((size_t)n, sizeof(int));
    int* row_ptr = malloc(((size_t)n + 1) * sizeof(int));
    int* adj = malloc((size_t)nm * 2 * sizeof(int));
    int* cursor = malloc((size_t)n * sizeof(int));
    int* comp_nodes = malloc((size_t)n * sizeof(int));
    int* cand_order = malloc((size_t)n * sizeof(int));
    int* best_comp_order = malloc((size_t)n * sizeof(int));
    int* trial_order = malloc((size_t)n * sizeof(int));
    int* queue = malloc((size_t)n * sizeof(int));
    int* level = malloc((size_t)n * sizeof(int));
    int* inv_pos = malloc((size_t)n * sizeof(int));
    unsigned char* visited = calloc((size_t)n, 1);
    unsigned char* bfs_vis = malloc((size_t)n);

    if (!deg || !row_ptr || !adj || !cursor || !comp_nodes || !cand_order ||
        !best_comp_order || !trial_order || !queue || !level || !inv_pos ||
        !visited || !bfs_vis) {
        free(deg); free(row_ptr); free(adj); free(cursor); free(comp_nodes);
        free(cand_order); free(best_comp_order); free(trial_order); free(queue);
        free(level); free(inv_pos); free(visited); free(bfs_vis);
        return -1;
    }

    for (int e = 0; e < nm; e++) {
        int u = m_idx1[e];
        int v = m_idx2[e];
        if (u != v) {
            deg[u]++;
            deg[v]++;
        }
    }
    row_ptr[0] = 0;
    for (int i = 0; i < n; i++) {
        row_ptr[i + 1] = row_ptr[i] + deg[i];
        cursor[i] = row_ptr[i];
    }
    for (int e = 0; e < nm; e++) {
        int u = m_idx1[e];
        int v = m_idx2[e];
        if (u != v) {
            adj[cursor[u]++] = v;
            adj[cursor[v]++] = u;
        }
    }
    /* Deduplicate adjacency lists and sort each vertex's neighbors by ascending degree */
    for (int i = 0; i < n; i++) {
        int s = row_ptr[i];
        int cnt = row_ptr[i + 1] - s;
        if (cnt > 1) {
            shell_sort_ints(adj + s, cnt);
            int w = 0;
            for (int r = 0; r < cnt; r++) {
                if (r == 0 || adj[s + r] != adj[s + w - 1]) {
                    adj[s + w++] = adj[s + r];
                }
            }
            deg[i] = w;
        } else {
            deg[i] = cnt;
        }
    }
    for (int i = 0; i < n; i++) {
        if (deg[i] > 1) shell_sort_by_deg(adj + row_ptr[i], deg[i], deg);
    }

    int out_pos = 0;
    for (int start = 0; start < n; start++) {
        if (visited[start]) continue;
        if (deg[start] == 0) {
            visited[start] = 1;
            cand_order[out_pos++] = start;
            continue;
        }

        /* Collect connected component */
        int comp_cnt = 0;
        visited[start] = 1;
        comp_nodes[comp_cnt++] = start;
        for (int qh = 0; qh < comp_cnt; qh++) {
            int u = comp_nodes[qh];
            for (int k = 0; k < deg[u]; k++) {
                int v = adj[row_ptr[u] + k];
                if (!visited[v]) {
                    visited[v] = 1;
                    comp_nodes[comp_cnt++] = v;
                }
            }
        }

        /* Sort component nodes by ascending degree to pick candidate roots */
        shell_sort_by_deg(comp_nodes, comp_cnt, deg);
        int roots[16];
        int num_roots = 0;
        int min_take = (comp_cnt < 8) ? comp_cnt : 8;
        for (int k = 0; k < min_take; k++) roots[num_roots++] = comp_nodes[k];

        /* Add up to 4 pseudo-peripheral endpoints via George-Liu level-structure walks */
        int walk_root = comp_nodes[0];
        for (int step = 0; step < 4; step++) {
            for (int k = 0; k < comp_cnt; k++) bfs_vis[comp_nodes[k]] = 0;
            int q_tail = 0;
            bfs_vis[walk_root] = 1;
            level[walk_root] = 0;
            queue[q_tail++] = walk_root;
            int max_lvl = 0;
            for (int qh = 0; qh < q_tail; qh++) {
                int u = queue[qh];
                for (int k = 0; k < deg[u]; k++) {
                    int v = adj[row_ptr[u] + k];
                    if (!bfs_vis[v]) {
                        bfs_vis[v] = 1;
                        level[v] = level[u] + 1;
                        if (level[v] > max_lvl) max_lvl = level[v];
                        queue[q_tail++] = v;
                    }
                }
            }
            int next_root = -1;
            for (int qh = 0; qh < q_tail; qh++) {
                int u = queue[qh];
                if (level[u] == max_lvl && (next_root < 0 || deg[u] < deg[next_root])) {
                    next_root = u;
                }
            }
            if (next_root < 0) break;
            int dup = 0;
            for (int r = 0; r < num_roots; r++) {
                if (roots[r] == next_root) { dup = 1; break; }
            }
            if (!dup && num_roots < 16) roots[num_roots++] = next_root;
            if (next_root == walk_root) break;
            walk_root = next_root;
        }

        int best_span = INT_MAX;
        for (int r = 0; r < num_roots; r++) {
            int root = roots[r];
            for (int k = 0; k < comp_cnt; k++) bfs_vis[comp_nodes[k]] = 0;
            int q_tail = 0;
            bfs_vis[root] = 1;
            queue[q_tail++] = root;
            for (int qh = 0; qh < q_tail; qh++) {
                int u = queue[qh];
                for (int k = 0; k < deg[u]; k++) {
                    int v = adj[row_ptr[u] + k];
                    if (!bfs_vis[v]) {
                        bfs_vis[v] = 1;
                        queue[q_tail++] = v;
                    }
                }
            }
            /* Reverse Cuthill-McKee */
            for (int k = 0; k < comp_cnt; k++) {
                trial_order[k] = queue[comp_cnt - 1 - k];
                inv_pos[trial_order[k]] = k;
            }
            int cspan = 0;
            for (int k = 0; k < comp_cnt; k++) {
                int u = trial_order[k];
                for (int j = 0; j < deg[u]; j++) {
                    int v = adj[row_ptr[u] + j];
                    int d = inv_pos[u] - inv_pos[v];
                    if (d < 0) d = -d;
                    if (d > cspan) cspan = d;
                }
            }
            if (cspan < best_span) {
                best_span = cspan;
                memcpy(best_comp_order, trial_order, (size_t)comp_cnt * sizeof(int));
            }
        }
        memcpy(cand_order + out_pos, best_comp_order, (size_t)comp_cnt * sizeof(int));
        out_pos += comp_cnt;
    }

    int new_span = compute_perm_span(n, nm, m_idx1, m_idx2, cand_order);
    if (new_span < orig_span) {
        memcpy(out_order, cand_order, (size_t)n * sizeof(int));
    }

    free(deg); free(row_ptr); free(adj); free(cursor); free(comp_nodes);
    free(cand_order); free(best_comp_order); free(trial_order); free(queue);
    free(level); free(inv_pos); free(visited); free(bfs_vis);
    return 0;
}

static int find_joint_index(const StressModel* model, int jid) {
    for (int j = 0; j < model->num_joints; j++) {
        if (model->joints[j].id == jid) return j;
    }
    return -1;
}

static int find_member_index(const StressModel* model, int mid) {
    for (int m = 0; m < model->num_members; m++) {
        if (model->members[m].id == mid) return m;
    }
    return -1;
}

int stress_solve(StressModel* model) {
    if (!model) return -1;
    invalidate_results(model);
    clear_error(model);
    if (model->num_joints <= 0) {
        set_error(model, STRESS_ERR_GEOMETRY, "Model has no joints");
        return -1;
    }
    StructType stype = STYPE_PLANE_GRID;
    CoordPlane cplane = CPLANE_XY;
    int active_dof[6] = {0};
    if (resolve_structure_type(model, &stype, &cplane, active_dof) != 0) {
        set_error(model, STRESS_ERR_UNSUPPORTED_TYPE, "Unsupported model type '%s'", model->type);
        return -1;
    }
    int is_truss = (stype == STYPE_PLANE_TRUSS || stype == STYPE_SPACE_TRUSS);

    if (model->num_members == 0) {
        if (!model->has_E || !isfinite(model->E) || model->E <= 0.0 ||
            !isfinite(model->G) || model->G < 0.0) {
            set_error(model, STRESS_ERR_MATERIAL, "Invalid material constants E=%g, G=%g",
                      model->E, model->G);
            return -1;
        }
    } else {
        for (int i = 0; i < model->num_members; i++) {
            const Member* m = &model->members[i];
            int ok_E = m->has_E || model->has_E;
            double mE = m->E;
            double mG = m->G;
            if (!ok_E || !isfinite(mE) || mE <= 0.0 || !isfinite(mG) || mG < 0.0) {
                set_error(model, STRESS_ERR_MATERIAL,
                          "Invalid material constants E=%g, G=%g for member %d",
                          mE, mG, m->id);
                return -1;
            }
        }
    }

    int n = model->num_joints;
    int nm = model->num_members;
    if ((size_t)n > SIZE_MAX / 6) {
        set_error(model, STRESS_ERR_NOMEM, "Model too large");
        return -1;
    }
    size_t dofs = (size_t)n * 6;

    // Validate springs and check that at least one active free/spring DOF exists
    static const char* const rel_tags[6] = {"FX", "FY", "FZ", "MX", "MY", "MZ"};
    static const char* const dof_names[6] = {"UX", "UY", "UZ", "RX", "RY", "RZ"};
    size_t num_free = 0;
    for (int i = 0; i < n; i++) {
        const Joint* j = &model->joints[i];
        for (int c = 0; c < 6; c++) {
            if (!isfinite(j->springs[c]) || j->springs[c] < 0.0) {
                set_error(model, STRESS_ERR_GEOMETRY,
                          "Invalid spring stiffness on joint %d", j->id);
                return -1;
            }
            if (active_dof[c] && (!j->is_support || j->springs[c] > 0.0 ||
                                    strstr(j->releases, rel_tags[c]) != NULL)) {
                num_free++;
            }
        }
    }
    if (num_free == 0 && nm == 0) {
        set_error(model, STRESS_ERR_SINGULAR, "No free degrees of freedom");
        return -1;
    }

    int* m_idx1 = NULL;
    int* m_idx2 = NULL;
    if (nm > 0) {
        m_idx1 = malloc((size_t)nm * sizeof(int));
        m_idx2 = malloc((size_t)nm * sizeof(int));
        if (!m_idx1 || !m_idx2) {
            set_error(model, STRESS_ERR_NOMEM, "Out of memory allocating member indices");
            free(m_idx1); free(m_idx2);
            return -1;
        }
    }

    // Validate members & member end releases
    for (int i = 0; i < nm; i++) {
        Member m = model->members[i];
        int idx1 = find_joint_index(model, m.j1_id);
        int idx2 = find_joint_index(model, m.j2_id);
        if (idx1 < 0 || idx2 < 0) {
            set_error(model, STRESS_ERR_MISSING_REF,
                      "Member %d references missing joint (%d or %d)", m.id, m.j1_id, m.j2_id);
            free(m_idx1); free(m_idx2);
            return -1;
        }
        m_idx1[i] = idx1;
        m_idx2[i] = idx2;
        const Joint* j1 = &model->joints[idx1];
        const Joint* j2 = &model->joints[idx2];
        double dx = j2->x - j1->x;
        double dy = j2->y - j1->y;
        double dz = j2->z - j1->z;
        double L = sqrt(dx * dx + dy * dy + dz * dz);
        if (!isfinite(j1->x) || !isfinite(j1->y) || !isfinite(j1->z) ||
            !isfinite(j2->x) || !isfinite(j2->y) || !isfinite(j2->z) ||
            !isfinite(L) || L <= 1e-12 ||
            !isfinite(m.ax) || m.ax < 0.0 ||
            !isfinite(m.ay) || m.ay < 0.0 ||
            !isfinite(m.az) || m.az < 0.0 ||
            (!is_truss && (m.ay > 0.0 || m.az > 0.0) && m.G <= 0.0) ||
            !isfinite(m.ix) || m.ix < 0.0 ||
            !isfinite(m.iy) || m.iy < 0.0 ||
            !isfinite(m.iz) || m.iz < 0.0 ||
            !isfinite(m.beta)) {
            set_error(model, STRESS_ERR_GEOMETRY,
                      "Invalid geometry or properties for member %d", m.id);
            free(m_idx1); free(m_idx2);
            return -1;
        }
        if (m.release_mask != 0U) {
            double kl_chk[12][12];
            build_member_local_stiffness_12(m.E, m.G, m.ax, m.ay, m.az,
                                            m.ix, m.iy, m.iz, L, is_truss, kl_chk);
            if (condense_member_stiffness_12(kl_chk, m.release_mask) != 0) {
                set_error(model, STRESS_ERR_SINGULAR,
                          "Unstable member release on member %d", m.id);
                free(m_idx1); free(m_idx2);
                return -1;
            }
        }
    }

    int* joint_order = malloc((size_t)n * sizeof(int));
    size_t* dof_map = malloc(dofs * sizeof(size_t));
    size_t* eq_to_dof = num_free > 0 ? malloc(num_free * sizeof(size_t)) : NULL;
    if (!joint_order || !dof_map || (num_free > 0 && !eq_to_dof)) {
        set_error(model, STRESS_ERR_NOMEM, "Out of memory allocating equation maps");
        free(m_idx1); free(m_idx2); free(joint_order); free(dof_map); free(eq_to_dof);
        return -1;
    }
    if (compute_cuthill_mckee_order(n, nm, m_idx1, m_idx2, joint_order) != 0) {
        set_error(model, STRESS_ERR_NOMEM, "Out of memory optimizing joint bandwidth");
        free(m_idx1); free(m_idx2); free(joint_order); free(dof_map); free(eq_to_dof);
        return -1;
    }

    size_t eq_idx = 0;
    for (int ord = 0; ord < n; ord++) {
        int i = joint_order[ord];
        size_t base_dof = (size_t)i * 6;
        const Joint* j = &model->joints[i];
        for (int c = 0; c < 6; c++) {
            if (active_dof[c] && (!j->is_support || j->springs[c] > 0.0 ||
                                    strstr(j->releases, rel_tags[c]) != NULL)) {
                dof_map[base_dof + (size_t)c] = eq_idx;
                eq_to_dof[eq_idx] = base_dof + (size_t)c;
                eq_idx++;
            } else {
                dof_map[base_dof + (size_t)c] = SIZE_MAX;
            }
        }
    }

    size_t max_diff = 0;
    for (int i = 0; i < nm; i++) {
        size_t s_idx1 = (size_t)m_idx1[i];
        size_t s_idx2 = (size_t)m_idx2[i];
        size_t dof_idx[12];
        for (int c = 0; c < 6; c++) {
            dof_idx[c] = s_idx1 * 6 + (size_t)c;
            dof_idx[6 + c] = s_idx2 * 6 + (size_t)c;
        }
        for (int r = 0; r < 12; r++) {
            size_t fr = dof_map[dof_idx[r]];
            if (fr == SIZE_MAX) continue;
            for (int col = 0; col < 12; col++) {
                size_t fc = dof_map[dof_idx[col]];
                if (fc != SIZE_MAX && fr >= fc && (fr - fc) > max_diff) {
                    max_diff = fr - fc;
                }
            }
        }
    }

    size_t half_bw = num_free > 0 ? (max_diff + 1) : 0;
    if (half_bw > num_free) half_bw = num_free;
    if (half_bw > 0 && num_free > SIZE_MAX / half_bw) {
        set_error(model, STRESS_ERR_NOMEM, "Banded system too large");
        free(m_idx1); free(m_idx2); free(joint_order); free(dof_map); free(eq_to_dof);
        return -1;
    }
    size_t packed_size = num_free * half_bw - (half_bw > 0 ? (half_bw * (half_bw - 1)) / 2 : 0);

    double* U_packed = packed_size > 0 ? calloc(packed_size, sizeof(double)) : NULL;
    double* scale = num_free > 0 ? malloc(num_free * sizeof(double)) : NULL;
    double* F = calloc(dofs, sizeof(double));
    double* F_sub = num_free > 0 ? calloc(num_free, sizeof(double)) : NULL;
    double* U_sub = num_free > 0 ? calloc(num_free, sizeof(double)) : NULL;
    if ((packed_size > 0 && !U_packed) || (num_free > 0 && (!scale || !F_sub || !U_sub)) || !F) {
        set_error(model, STRESS_ERR_NOMEM, "Out of memory allocating banded system");
        free(m_idx1); free(m_idx2); free(joint_order); free(dof_map); free(eq_to_dof);
        free(U_packed); free(scale); free(F); free(F_sub); free(U_sub);
        return -1;
    }

    const double deg_to_rad = STRESS_DOS_PI / 180.0;

    // Direct packed upper-triangular banded assembly
    for (int i = 0; i < nm; i++) {
        Member m = model->members[i];
        int idx1 = m_idx1[i];
        int idx2 = m_idx2[i];
        const Joint* j1 = &model->joints[idx1];
        const Joint* j2 = &model->joints[idx2];
        double dx = j2->x - j1->x;
        double dy = j2->y - j1->y;
        double dz = j2->z - j1->z;
        double L = sqrt(dx * dx + dy * dy + dz * dz);

        double kl[12][12];
        build_member_local_stiffness_12(m.E, m.G, m.ax, m.ay, m.az,
                                        m.ix, m.iy, m.iz, L, is_truss, kl);
        if (m.release_mask != 0U) {
            condense_member_stiffness_12(kl, m.release_mask);
        }

        double R[3][3];
        build_member_rotation_3d(dx, dy, dz, L, m.beta * deg_to_rad, R);
        double T[12][12] = {0};
        for (int blk = 0; blk < 4; blk++) {
            int off = blk * 3;
            for (int r = 0; r < 3; r++) {
                for (int col = 0; col < 3; col++) {
                    T[off + r][off + col] = R[r][col];
                }
            }
        }
        double temp[12][12] = {0};
        for (int r = 0; r < 12; r++) {
            for (int col = 0; col < 12; col++) {
                double sum = 0.0;
                for (int k = 0; k < 12; k++) sum += kl[r][k] * T[k][col];
                temp[r][col] = sum;
            }
        }
        double kg[12][12] = {0};
        for (int r = 0; r < 12; r++) {
            for (int col = 0; col < 12; col++) {
                double sum = 0.0;
                for (int k = 0; k < 12; k++) sum += T[k][r] * temp[k][col];
                kg[r][col] = sum;
            }
        }

        size_t s_idx1 = (size_t)idx1;
        size_t s_idx2 = (size_t)idx2;
        size_t dof_idx[12];
        for (int c = 0; c < 6; c++) {
            dof_idx[c] = s_idx1 * 6 + (size_t)c;
            dof_idx[6 + c] = s_idx2 * 6 + (size_t)c;
        }
        for (int r = 0; r < 12; r++) {
            size_t fr = dof_map[dof_idx[r]];
            if (fr == SIZE_MAX) continue;
            for (int col = 0; col < 12; col++) {
                size_t fc = dof_map[dof_idx[col]];
                if (fc != SIZE_MAX && fr <= fc) {
                    U_packed[banded_upper_idx(num_free, half_bw, fr, fc)] += kg[r][col];
                }
            }
        }
    }

    // Add elastic support spring stiffnesses k_s on diagonal
    for (int i = 0; i < n; i++) {
        size_t base_dof = (size_t)i * 6;
        const Joint* j = &model->joints[i];
        for (int c = 0; c < 6; c++) {
            if (j->springs[c] > 0.0) {
                size_t fr = dof_map[base_dof + (size_t)c];
                if (fr != SIZE_MAX) {
                    U_packed[banded_upper_idx(num_free, half_bw, fr, fr)] += j->springs[c];
                }
            }
        }
    }

    size_t fail_eq = 0;
    if (num_free > 0 && factor_banded_cholesky_upper(U_packed, scale, num_free, half_bw, &fail_eq) != 0) {
        size_t bad_dof = eq_to_dof[fail_eq];
        int bad_jid = model->joints[bad_dof / 6].id;
        set_error(model, STRESS_ERR_SINGULAR,
                  "Stiffness matrix is singular or unstable at joint %d (%s)",
                  bad_jid, dof_names[bad_dof % 6]);
        free(m_idx1); free(m_idx2); free(joint_order); free(dof_map); free(eq_to_dof);
        free(U_packed); free(scale); free(F); free(F_sub); free(U_sub);
        return -1;
    }

    double* u_s = calloc(dofs, sizeof(double));
    if (!u_s) {
        set_error(model, STRESS_ERR_NOMEM, "Out of memory allocating prescribed displacements");
        free(m_idx1); free(m_idx2); free(joint_order); free(dof_map); free(eq_to_dof);
        free(U_packed); free(scale); free(F); free(F_sub); free(U_sub);
        return -1;
    }

    model->num_equations = num_free;
    model->half_bandwidth = half_bw;
    model->banded_size = packed_size;

    for (size_t c = 0; c < model->num_load_cases; c++) {
        LoadCase* lc = &model->load_cases[c];
        if (lc->is_combination) continue;

        memset(F, 0, dofs * sizeof(double));
        memset(F_sub, 0, num_free * sizeof(double));
        memset(u_s, 0, dofs * sizeof(double));

        for (int i = 0; i < lc->num_joint_disps; i++) {
            int idx = find_joint_index(model, lc->joint_disps[i].jid);
            if (idx < 0) {
                set_error(model, STRESS_ERR_MISSING_REF,
                          "Joint displacement references missing joint %d", lc->joint_disps[i].jid);
                invalidate_results(model);
                            free(u_s); free(m_idx1); free(m_idx2); free(joint_order); free(dof_map); free(eq_to_dof);
                free(U_packed); free(scale); free(F); free(F_sub); free(U_sub);
                return -1;
            }
            int comp = dof_index_from_kind_axis(lc->joint_disps[i].type, lc->joint_disps[i].axis);
            if (comp < 0 || !active_dof[comp]) {
                set_error(model, STRESS_ERR_LOAD, "Unsupported joint displacement component");
                invalidate_results(model);
                            free(u_s); free(m_idx1); free(m_idx2); free(joint_order); free(dof_map); free(eq_to_dof);
                free(U_packed); free(scale); free(F); free(F_sub); free(U_sub);
                return -1;
            }
            u_s[(size_t)idx * 6 + (size_t)comp] = lc->joint_disps[i].magnitude;
        }

        for (int i = 0; i < lc->num_joint_loads; i++) {
            int idx = find_joint_index(model, lc->joint_loads[i].jid);
            if (idx < 0) {
                set_error(model, STRESS_ERR_MISSING_REF,
                          "Joint load references missing joint %d", lc->joint_loads[i].jid);
                invalidate_results(model);
                            free(u_s); free(m_idx1); free(m_idx2); free(joint_order); free(dof_map); free(eq_to_dof);
                free(U_packed); free(scale); free(F); free(F_sub); free(U_sub);
                return -1;
            }
            int comp = dof_index_from_kind_axis(lc->joint_loads[i].type, lc->joint_loads[i].axis);
            if (comp < 0 || !active_dof[comp]) {
                set_error(model, STRESS_ERR_LOAD,
                          "Unsupported joint load (%c, %c) for structure type",
                          lc->joint_loads[i].type, lc->joint_loads[i].axis);
                invalidate_results(model);
                            free(u_s); free(m_idx1); free(m_idx2); free(joint_order); free(dof_map); free(eq_to_dof);
                free(U_packed); free(scale); free(F); free(F_sub); free(U_sub);
                return -1;
            }
            F[(size_t)idx * 6 + (size_t)comp] += lc->joint_loads[i].magnitude;
        }

        for (int i = 0; i < lc->num_member_loads; i++) {
            MemberLoad ml = lc->member_loads[i];
            int midx = find_member_index(model, ml.mid);
            if (midx < 0) {
                set_error(model, STRESS_ERR_MISSING_REF,
                          "Member load references missing member %d", ml.mid);
                invalidate_results(model);
                            free(u_s); free(m_idx1); free(m_idx2); free(joint_order); free(dof_map); free(eq_to_dof);
                free(U_packed); free(scale); free(F); free(F_sub); free(U_sub);
                return -1;
            }
            if (stype == STYPE_PLANE_GRID && cplane == CPLANE_XY &&
                (ml.type == 'U' || ml.type == 'L' || ml.type == 'C') && ml.axis != 'Z') {
                set_error(model, STRESS_ERR_LOAD,
                          "Unsupported member load axis '%c' on member %d", ml.axis, ml.mid);
                invalidate_results(model);
                            free(u_s); free(m_idx1); free(m_idx2); free(joint_order); free(dof_map); free(eq_to_dof);
                free(U_packed); free(scale); free(F); free(F_sub); free(U_sub);
                return -1;
            }
            Member* m = &model->members[midx];
            int idx1 = m_idx1[midx];
            int idx2 = m_idx2[midx];
            const Joint* j1 = &model->joints[idx1];
            const Joint* j2 = &model->joints[idx2];
            double dx = j2->x - j1->x;
            double dy = j2->y - j1->y;
            double dz = j2->z - j1->z;
            double L = sqrt(dx * dx + dy * dy + dz * dz);
            double R[3][3];
            build_member_rotation_3d(dx, dy, dz, L, m->beta * deg_to_rad, R);
            double kl_raw[12][12];
            build_member_local_stiffness_12(m->E, m->G, m->ax, m->ay, m->az,
                                            m->ix, m->iy, m->iz, L, is_truss, kl_raw);
            double fef_l[12];
            if (compute_member_load_fef_full(model, m, L, R, dx, dy, dz, kl_raw, &ml, fef_l) != 0) {
                set_error(model, STRESS_ERR_LOAD,
                          "Invalid member load parameters on member %d", ml.mid);
                invalidate_results(model);
                            free(u_s); free(m_idx1); free(m_idx2); free(joint_order); free(dof_map); free(eq_to_dof);
                free(U_packed); free(scale); free(F); free(F_sub); free(U_sub);
                return -1;
            }
            if (m->release_mask != 0U) {
                if (condense_member_fef_12(kl_raw, m->release_mask, fef_l) != 0) {
                    set_error(model, STRESS_ERR_SINGULAR,
                              "Unstable member release on member %d", m->id);
                    invalidate_results(model);
                                    free(u_s); free(m_idx1); free(m_idx2); free(joint_order); free(dof_map); free(eq_to_dof);
                    free(U_packed); free(scale); free(F); free(F_sub); free(U_sub);
                    return -1;
                }
            }
            for (int k = 0; k < 3; k++) {
                for (int d = 0; d < 3; d++) {
                    F[(size_t)idx1 * 6 + (size_t)d]     -= R[k][d] * fef_l[k];
                    F[(size_t)idx1 * 6 + 3 + (size_t)d] -= R[k][d] * fef_l[3 + k];
                    F[(size_t)idx2 * 6 + (size_t)d]     -= R[k][d] * fef_l[6 + k];
                    F[(size_t)idx2 * 6 + 3 + (size_t)d] -= R[k][d] * fef_l[9 + k];
                }
            }
        }

        if (lc->num_joint_disps > 0 && nm > 0) {
            for (int i = 0; i < nm; i++) {
                Member m = model->members[i];
                int idx1 = m_idx1[i];
                int idx2 = m_idx2[i];
                const double* us1 = &u_s[(size_t)idx1 * 6];
                const double* us2 = &u_s[(size_t)idx2 * 6];
                int any_nz = 0;
                for (int k = 0; k < 6; k++) {
                    if (us1[k] != 0.0 || us2[k] != 0.0) { any_nz = 1; break; }
                }
                if (!any_nz) continue;
                const Joint* j1 = &model->joints[idx1];
                const Joint* j2 = &model->joints[idx2];
                double dx = j2->x - j1->x, dy = j2->y - j1->y, dz = j2->z - j1->z;
                double L = sqrt(dx * dx + dy * dy + dz * dz);
                double R[3][3];
                build_member_rotation_3d(dx, dy, dz, L, m.beta * deg_to_rad, R);
                double us_l[12] = {0};
                for (int r = 0; r < 3; r++) {
                    for (int col = 0; col < 3; col++) {
                        us_l[r]     += R[r][col] * us1[col];
                        us_l[3 + r] += R[r][col] * us1[3 + col];
                        us_l[6 + r] += R[r][col] * us2[col];
                        us_l[9 + r] += R[r][col] * us2[3 + col];
                    }
                }
                double kl[12][12];
                build_member_local_stiffness_12(m.E, m.G, m.ax, m.ay, m.az,
                                                m.ix, m.iy, m.iz, L, is_truss, kl);
                if (m.release_mask != 0U) condense_member_stiffness_12(kl, m.release_mask);
                double fs_l[12] = {0};
                for (int r = 0; r < 12; r++) {
                    for (int col = 0; col < 12; col++) fs_l[r] += kl[r][col] * us_l[col];
                }
                for (int k = 0; k < 3; k++) {
                    for (int d = 0; d < 3; d++) {
                        F[(size_t)idx1 * 6 + (size_t)d]     -= R[k][d] * fs_l[k];
                        F[(size_t)idx1 * 6 + 3 + (size_t)d] -= R[k][d] * fs_l[3 + k];
                        F[(size_t)idx2 * 6 + (size_t)d]     -= R[k][d] * fs_l[6 + k];
                        F[(size_t)idx2 * 6 + 3 + (size_t)d] -= R[k][d] * fs_l[9 + k];
                    }
                }
            }
        }

        for (size_t d = 0; d < dofs; d++) {
            if (dof_map[d] != SIZE_MAX) F_sub[dof_map[d]] = F[d];
        }

        if (num_free > 0 &&
            solve_banded_cholesky_upper(U_packed, scale, num_free, half_bw, F_sub, U_sub) != 0) {
            set_error(model, STRESS_ERR_SINGULAR, "Stiffness matrix is singular or ill-conditioned");
            invalidate_results(model);
                    free(u_s); free(m_idx1); free(m_idx2); free(joint_order); free(dof_map); free(eq_to_dof);
            free(U_packed); free(scale); free(F); free(F_sub); free(U_sub);
            return -1;
        }

        lc->displacements_6 = calloc(dofs, sizeof(double));
        lc->reactions_6 = calloc(dofs, sizeof(double));
        lc->displacements = calloc((size_t)n * 3, sizeof(double));
        lc->reactions = calloc((size_t)n * 3, sizeof(double));
        if (!lc->displacements_6 || !lc->reactions_6 || !lc->displacements || !lc->reactions) {
            invalidate_results(model);
            set_error(model, STRESS_ERR_NOMEM, "Out of memory allocating results");
                    free(u_s); free(m_idx1); free(m_idx2); free(joint_order); free(dof_map); free(eq_to_dof);
            free(U_packed); free(scale); free(F); free(F_sub); free(U_sub);
            return -1;
        }
        for (size_t d = 0; d < dofs; d++) {
            lc->displacements_6[d] = (dof_map[d] != SIZE_MAX) ? U_sub[dof_map[d]] : u_s[d];
        }

        for (int i = 0; i < lc->num_joint_loads; i++) {
            int idx = find_joint_index(model, lc->joint_loads[i].jid);
            int comp = dof_index_from_kind_axis(lc->joint_loads[i].type, lc->joint_loads[i].axis);
            lc->reactions_6[(size_t)idx * 6 + (size_t)comp] -= lc->joint_loads[i].magnitude;
        }

        if (nm > 0) {
            if ((size_t)nm > SIZE_MAX / 12) {
                invalidate_results(model);
                set_error(model, STRESS_ERR_NOMEM, "Too many members");
                            free(u_s); free(m_idx1); free(m_idx2); free(joint_order); free(dof_map); free(eq_to_dof);
                free(U_packed); free(scale); free(F); free(F_sub); free(U_sub);
                return -1;
            }
            lc->member_forces_12 = calloc((size_t)nm * 12, sizeof(double));
            lc->member_forces = calloc((size_t)nm * 6, sizeof(double));
            if (!lc->member_forces_12 || !lc->member_forces) {
                invalidate_results(model);
                set_error(model, STRESS_ERR_NOMEM, "Out of memory allocating member forces");
                            free(u_s); free(m_idx1); free(m_idx2); free(joint_order); free(dof_map); free(eq_to_dof);
                free(U_packed); free(scale); free(F); free(F_sub); free(U_sub);
                return -1;
            }
            for (int i = 0; i < nm; i++) {
                Member m = model->members[i];
                int idx1 = m_idx1[i];
                int idx2 = m_idx2[i];
                const Joint* j1 = &model->joints[idx1];
                const Joint* j2 = &model->joints[idx2];
                double dx = j2->x - j1->x, dy = j2->y - j1->y, dz = j2->z - j1->z;
                double L = sqrt(dx * dx + dy * dy + dz * dz);

                double kl_raw[12][12], kl[12][12];
                build_member_local_stiffness_12(m.E, m.G, m.ax, m.ay, m.az,
                                                m.ix, m.iy, m.iz, L, is_truss, kl_raw);
                memcpy(kl, kl_raw, sizeof(kl));
                if (m.release_mask != 0U) condense_member_stiffness_12(kl, m.release_mask);

                double R[3][3];
                build_member_rotation_3d(dx, dy, dz, L, m.beta * deg_to_rad, R);
                const double* u1 = &lc->displacements_6[(size_t)idx1 * 6];
                const double* u2 = &lc->displacements_6[(size_t)idx2 * 6];
                double u_l[12] = {0};
                for (int r = 0; r < 3; r++) {
                    for (int col = 0; col < 3; col++) {
                        u_l[r]     += R[r][col] * u1[col];
                        u_l[3 + r] += R[r][col] * u1[3 + col];
                        u_l[6 + r] += R[r][col] * u2[col];
                        u_l[9 + r] += R[r][col] * u2[3 + col];
                    }
                }
                double f_l[12] = {0};
                for (int r = 0; r < 12; r++) {
                    for (int col = 0; col < 12; col++) f_l[r] += kl[r][col] * u_l[col];
                }
                for (int j = 0; j < lc->num_member_loads; j++) {
                    if (lc->member_loads[j].mid == m.id) {
                        double fef_l[12];
                        if (compute_member_load_fef_full(model, &m, L, R, dx, dy, dz,
                                                         kl_raw, &lc->member_loads[j], fef_l) == 0) {
                            if (m.release_mask != 0U) {
                                condense_member_fef_12(kl_raw, m.release_mask, fef_l);
                            }
                            for (int k = 0; k < 12; k++) f_l[k] += fef_l[k];
                        }
                    }
                }
                if (m.release_mask != 0U) {
                    for (int k = 0; k < 12; k++) {
                        if (m.release_mask & (1U << k)) f_l[k] = 0.0;
                    }
                }
                for (int k = 0; k < 12; k++) lc->member_forces_12[(size_t)i * 12 + (size_t)k] = f_l[k];
                lc->member_forces[(size_t)i * 6 + 0] = f_l[2];
                lc->member_forces[(size_t)i * 6 + 1] = f_l[3];
                lc->member_forces[(size_t)i * 6 + 2] = f_l[4];
                lc->member_forces[(size_t)i * 6 + 3] = f_l[8];
                lc->member_forces[(size_t)i * 6 + 4] = f_l[9];
                lc->member_forces[(size_t)i * 6 + 5] = f_l[10];

                for (int d = 0; d < 3; d++) {
                    for (int k = 0; k < 3; k++) {
                        lc->reactions_6[(size_t)idx1 * 6 + (size_t)d]     += R[k][d] * f_l[k];
                        lc->reactions_6[(size_t)idx1 * 6 + 3 + (size_t)d] += R[k][d] * f_l[3 + k];
                        lc->reactions_6[(size_t)idx2 * 6 + (size_t)d]     += R[k][d] * f_l[6 + k];
                        lc->reactions_6[(size_t)idx2 * 6 + 3 + (size_t)d] += R[k][d] * f_l[9 + k];
                    }
                }
            }
        }

        for (int i = 0; i < n; i++) {
            const Joint* j = &model->joints[i];
            for (int comp = 0; comp < 6; comp++) {
                size_t d = (size_t)i * 6 + (size_t)comp;
                if ((!j->is_support || dof_map[d] != SIZE_MAX) && j->springs[comp] == 0.0) {
                    lc->reactions_6[d] = 0.0;
                }
            }
            lc->displacements[(size_t)i * 3 + 0] = lc->displacements_6[(size_t)i * 6 + 2];
            lc->displacements[(size_t)i * 3 + 1] = lc->displacements_6[(size_t)i * 6 + 3];
            lc->displacements[(size_t)i * 3 + 2] = lc->displacements_6[(size_t)i * 6 + 4];
            lc->reactions[(size_t)i * 3 + 0] = lc->reactions_6[(size_t)i * 6 + 2];
            lc->reactions[(size_t)i * 3 + 1] = lc->reactions_6[(size_t)i * 6 + 3];
            lc->reactions[(size_t)i * 3 + 2] = lc->reactions_6[(size_t)i * 6 + 4];
        }
    }

    for (size_t c = 0; c < model->num_load_cases; c++) {
        LoadCase* lc = &model->load_cases[c];
        if (!lc->is_combination) continue;
        lc->displacements_6 = calloc(dofs, sizeof(double));
        lc->reactions_6 = calloc(dofs, sizeof(double));
        lc->displacements = calloc((size_t)n * 3, sizeof(double));
        lc->reactions = calloc((size_t)n * 3, sizeof(double));
        if (nm > 0) {
            lc->member_forces_12 = calloc((size_t)nm * 12, sizeof(double));
            lc->member_forces = calloc((size_t)nm * 6, sizeof(double));
        }
        if (!lc->displacements_6 || !lc->reactions_6 || !lc->displacements || !lc->reactions ||
            (nm > 0 && (!lc->member_forces_12 || !lc->member_forces))) {
            invalidate_results(model);
            set_error(model, STRESS_ERR_NOMEM, "Out of memory allocating combination results");
                    free(u_s); free(m_idx1); free(m_idx2); free(joint_order); free(dof_map); free(eq_to_dof);
            free(U_packed); free(scale); free(F); free(F_sub); free(U_sub);
            return -1;
        }
        for (int t = 0; t < lc->num_comb_terms; t++) {
            size_t src_idx = lc->comb_terms[t].case_idx;
            double fac = lc->comb_terms[t].factor;
            if (src_idx >= model->num_load_cases || src_idx == c ||
                !model->load_cases[src_idx].displacements_6) {
                invalidate_results(model);
                set_error(model, STRESS_ERR_LOAD, "Invalid load combination reference %zu", src_idx);
                            free(u_s); free(m_idx1); free(m_idx2); free(joint_order); free(dof_map); free(eq_to_dof);
                free(U_packed); free(scale); free(F); free(F_sub); free(U_sub);
                return -1;
            }
            const LoadCase* src_lc = &model->load_cases[src_idx];
            for (size_t d = 0; d < dofs; d++) {
                lc->displacements_6[d] += fac * src_lc->displacements_6[d];
                lc->reactions_6[d] += fac * src_lc->reactions_6[d];
            }
            for (size_t d = 0; d < (size_t)n * 3; d++) {
                lc->displacements[d] += fac * src_lc->displacements[d];
                lc->reactions[d] += fac * src_lc->reactions[d];
            }
            for (size_t d = 0; d < (size_t)nm * 12; d++) {
                lc->member_forces_12[d] += fac * src_lc->member_forces_12[d];
            }
            for (size_t d = 0; d < (size_t)nm * 6; d++) {
                lc->member_forces[d] += fac * src_lc->member_forces[d];
            }
        }
    }

    if (model->out_len != model->base_len || model->out_force != model->base_force) {
        double f_disp = length_unit_factor(model->base_len, model->out_len);
        double f_force = force_unit_factor(model->base_force, model->out_force);
        double f_mom = f_disp * f_force;
        for (size_t c = 0; c < model->num_load_cases; c++) {
            LoadCase* lc = &model->load_cases[c];
            for (int i = 0; i < n; i++) {
                size_t b = (size_t)i * 6;
                lc->displacements_6[b + 0] *= f_disp;
                lc->displacements_6[b + 1] *= f_disp;
                lc->displacements_6[b + 2] *= f_disp;
                lc->reactions_6[b + 0] *= f_force;
                lc->reactions_6[b + 1] *= f_force;
                lc->reactions_6[b + 2] *= f_force;
                lc->reactions_6[b + 3] *= f_mom;
                lc->reactions_6[b + 4] *= f_mom;
                lc->reactions_6[b + 5] *= f_mom;
                for (int comp = 0; comp < 6; comp++) {
                    if (!isfinite(lc->displacements_6[b + (size_t)comp]) ||
                        !isfinite(lc->reactions_6[b + (size_t)comp])) {
                        invalidate_results(model);
                        set_error(model, STRESS_ERR_SINGULAR, "Result overflow during unit conversion");
                                            free(u_s); free(m_idx1); free(m_idx2); free(joint_order); free(dof_map); free(eq_to_dof);
                        free(U_packed); free(scale); free(F); free(F_sub); free(U_sub);
                        return -1;
                    }
                }
                lc->displacements[(size_t)i * 3 + 0] = lc->displacements_6[b + 2];
                lc->displacements[(size_t)i * 3 + 1] = lc->displacements_6[b + 3];
                lc->displacements[(size_t)i * 3 + 2] = lc->displacements_6[b + 4];
                lc->reactions[(size_t)i * 3 + 0] = lc->reactions_6[b + 2];
                lc->reactions[(size_t)i * 3 + 1] = lc->reactions_6[b + 3];
                lc->reactions[(size_t)i * 3 + 2] = lc->reactions_6[b + 4];
            }
            for (int i = 0; i < nm; i++) {
                size_t b = (size_t)i * 12;
                for (int end = 0; end < 2; end++) {
                    size_t off = b + (size_t)end * 6;
                    for (int k = 0; k < 3; k++) {
                        lc->member_forces_12[off + (size_t)k]     *= f_force;
                        lc->member_forces_12[off + 3 + (size_t)k] *= f_mom;
                        if (!isfinite(lc->member_forces_12[off + (size_t)k]) ||
                            !isfinite(lc->member_forces_12[off + 3 + (size_t)k])) {
                            invalidate_results(model);
                            set_error(model, STRESS_ERR_SINGULAR, "Result overflow during unit conversion");
                                                    free(u_s); free(m_idx1); free(m_idx2); free(joint_order); free(dof_map); free(eq_to_dof);
                            free(U_packed); free(scale); free(F); free(F_sub); free(U_sub);
                            return -1;
                        }
                    }
                }
                lc->member_forces[(size_t)i * 6 + 0] = lc->member_forces_12[b + 2];
                lc->member_forces[(size_t)i * 6 + 1] = lc->member_forces_12[b + 3];
                lc->member_forces[(size_t)i * 6 + 2] = lc->member_forces_12[b + 4];
                lc->member_forces[(size_t)i * 6 + 3] = lc->member_forces_12[b + 8];
                lc->member_forces[(size_t)i * 6 + 4] = lc->member_forces_12[b + 9];
                lc->member_forces[(size_t)i * 6 + 5] = lc->member_forces_12[b + 10];
            }
        }
    }

    if (nm > 0) {
        int any_seg = (model->segments > 0);
        for (int i = 0; i < nm && !any_seg; i++) {
            if (model->members[i].has_segments && model->members[i].segments > 0) any_seg = 1;
        }
        if (any_seg) {
            for (size_t c = 0; c < model->num_load_cases; c++) {
                LoadCase* lc = &model->load_cases[c];
                lc->member_segments = calloc((size_t)nm, sizeof(*lc->member_segments));
                if (!lc->member_segments) {
                    invalidate_results(model);
                    set_error(model, STRESS_ERR_NOMEM, "Out of memory allocating segment tables");
                    free(u_s); free(m_idx1); free(m_idx2); free(joint_order); free(dof_map); free(eq_to_dof);
                    free(U_packed); free(scale); free(F); free(F_sub); free(U_sub);
                    return -1;
                }
                lc->num_member_segments = (size_t)nm;
                for (int i = 0; i < nm; i++) {
                    int n_seg = model->members[i].has_segments ? model->members[i].segments : model->segments;
                    if (n_seg <= 0) continue;
                    size_t needed = stress_model_eval_member_segments(model, c, i, n_seg, NULL, 0);
                    if (needed > 0) {
                        lc->member_segments[i].stations = malloc(needed * sizeof(StressSegmentForce));
                        if (!lc->member_segments[i].stations) {
                            invalidate_results(model);
                            set_error(model, STRESS_ERR_NOMEM, "Out of memory allocating segment stations");
                            free(u_s); free(m_idx1); free(m_idx2); free(joint_order); free(dof_map); free(eq_to_dof);
                            free(U_packed); free(scale); free(F); free(F_sub); free(U_sub);
                            return -1;
                        }
                        lc->member_segments[i].count = stress_model_eval_member_segments(
                            model, c, i, n_seg, lc->member_segments[i].stations, needed);
                    }
                }
            }
        }
    }

    free(u_s); free(m_idx1); free(m_idx2); free(joint_order); free(dof_map); free(eq_to_dof);
    free(U_packed); free(scale); free(F); free(F_sub); free(U_sub);
    return 0;
}

void stress_free(StressModel* model) {
    if (!model) return;
    invalidate_results(model);
    for (size_t i = 0; i < model->num_load_cases; i++) {
        free_load_case(&model->load_cases[i]);
    }
    free(model->load_cases);
    free(model->joints);
    free(model->members);
    free(model);
}

/* Joint getters */
int stress_joint_get_id(const Joint* joint) { return joint ? joint->id : 0; }
double stress_joint_get_x(const Joint* joint) { return joint ? joint->x : 0.0; }
double stress_joint_get_y(const Joint* joint) { return joint ? joint->y : 0.0; }
double stress_joint_get_z(const Joint* joint) { return joint ? joint->z : 0.0; }
int stress_joint_get_is_support(const Joint* joint) { return joint ? joint->is_support : 0; }
const char* stress_joint_get_releases(const Joint* joint) { return joint ? joint->releases : NULL; }
const double* stress_joint_get_springs(const Joint* joint) { return joint ? joint->springs : NULL; }

/* Member getters */
int stress_member_get_id(const Member* member) { return member ? member->id : 0; }
int stress_member_get_j1_id(const Member* member) { return member ? member->j1_id : 0; }
int stress_member_get_j2_id(const Member* member) { return member ? member->j2_id : 0; }
double stress_member_get_ax(const Member* member) { return member ? member->ax : 0.0; }
double stress_member_get_ay(const Member* member) { return member ? member->ay : 0.0; }
double stress_member_get_az(const Member* member) { return member ? member->az : 0.0; }
double stress_member_get_ix(const Member* member) { return member ? member->ix : 0.0; }
double stress_member_get_iy(const Member* member) { return member ? member->iy : 0.0; }
double stress_member_get_iz(const Member* member) { return member ? member->iz : 0.0; }
double stress_member_get_beta(const Member* member) { return member ? member->beta : 0.0; }
double stress_member_get_E(const Member* member) { return member ? member->E : 0.0; }
double stress_member_get_G(const Member* member) { return member ? member->G : 0.0; }
double stress_member_get_cte(const Member* member) { return member ? member->cte : 0.0; }
double stress_member_get_density(const Member* member) { return member ? member->density : 0.0; }
const char* stress_member_get_start_releases(const Member* member) {
    return member ? member->start_releases : NULL;
}
const char* stress_member_get_end_releases(const Member* member) {
    return member ? member->end_releases : NULL;
}

/* JointLoad getters */
int stress_joint_load_get_jid(const JointLoad* load) { return load ? load->jid : 0; }
char stress_joint_load_get_type(const JointLoad* load) { return load ? load->type : '\0'; }
char stress_joint_load_get_axis(const JointLoad* load) { return load ? load->axis : '\0'; }
double stress_joint_load_get_magnitude(const JointLoad* load) { return load ? load->magnitude : 0.0; }

/* MemberLoad getters */
int stress_member_load_get_mid(const MemberLoad* load) { return load ? load->mid : 0; }
char stress_member_load_get_axis(const MemberLoad* load) { return load ? load->axis : '\0'; }
char stress_member_load_get_type(const MemberLoad* load) { return load ? load->type : '\0'; }
const double* stress_member_load_get_vals(const MemberLoad* load) { return load ? load->vals : NULL; }
double stress_member_load_get_angle(const MemberLoad* load) {
    return load ? (load->has_angle ? load->angle_deg : 90.0) : 0.0;
}
const double* stress_member_load_get_distortions(const MemberLoad* load) {
    return load ? load->dist : NULL;
}

/* StressModel getters */
const Joint* stress_model_get_joint(const StressModel* model, int index) {
    if (!model || index < 0 || index >= model->num_joints) return NULL;
    return &model->joints[index];
}
int stress_model_get_num_joints(const StressModel* model) { return model ? model->num_joints : 0; }
int stress_model_get_max_joints(const StressModel* model) { return model ? model->max_joints : 0; }

const Member* stress_model_get_member(const StressModel* model, int index) {
    if (!model || index < 0 || index >= model->num_members) return NULL;
    return &model->members[index];
}
int stress_model_get_num_members(const StressModel* model) { return model ? model->num_members : 0; }
int stress_model_get_max_members(const StressModel* model) { return model ? model->max_members : 0; }

const JointLoad* stress_model_get_joint_load(const StressModel* model, int index) {
    const LoadCase* lc = active_load_case_const(model);
    if (!lc || index < 0 || index >= lc->num_joint_loads) return NULL;
    return &lc->joint_loads[index];
}
int stress_model_get_num_joint_loads(const StressModel* model) {
    const LoadCase* lc = active_load_case_const(model);
    return lc ? lc->num_joint_loads : 0;
}
int stress_model_get_max_joint_loads(const StressModel* model) {
    const LoadCase* lc = active_load_case_const(model);
    return lc ? lc->max_joint_loads : 0;
}

const MemberLoad* stress_model_get_member_load(const StressModel* model, int index) {
    const LoadCase* lc = active_load_case_const(model);
    if (!lc || index < 0 || index >= lc->num_member_loads) return NULL;
    return &lc->member_loads[index];
}
int stress_model_get_num_member_loads(const StressModel* model) {
    const LoadCase* lc = active_load_case_const(model);
    return lc ? lc->num_member_loads : 0;
}
int stress_model_get_max_member_loads(const StressModel* model) {
    const LoadCase* lc = active_load_case_const(model);
    return lc ? lc->max_member_loads : 0;
}

double stress_model_get_E(const StressModel* model) { return model ? model->E : 0.0; }
double stress_model_get_G(const StressModel* model) { return model ? model->G : 0.0; }
double stress_model_get_cte(const StressModel* model) { return model ? model->cte : 0.0; }
double stress_model_get_density(const StressModel* model) { return model ? model->density : 0.0; }
const char* stress_model_get_type(const StressModel* model) { return model ? model->type : NULL; }
const char* stress_model_get_plane(const StressModel* model) { return model ? model->plane : NULL; }

size_t stress_model_get_num_load_cases(const StressModel* model) {
    return model ? model->num_load_cases : 0;
}
size_t stress_model_get_active_load_case(const StressModel* model) {
    return model ? model->active_case : 0;
}
const char* stress_model_get_load_case_title(const StressModel* model, size_t case_idx) {
    if (!model || case_idx >= model->num_load_cases) return NULL;
    return model->load_cases[case_idx].title;
}
int stress_model_is_load_case_combination(const StressModel* model, size_t case_idx) {
    if (!model || case_idx >= model->num_load_cases) return 0;
    return model->load_cases[case_idx].is_combination;
}
const double* stress_model_get_case_displacements_6(const StressModel* model, size_t case_idx) {
    if (!model || case_idx >= model->num_load_cases) return NULL;
    return model->load_cases[case_idx].displacements_6;
}
const double* stress_model_get_case_reactions_6(const StressModel* model, size_t case_idx) {
    if (!model || case_idx >= model->num_load_cases) return NULL;
    return model->load_cases[case_idx].reactions_6;
}
const double* stress_model_get_case_member_forces_12(const StressModel* model, size_t case_idx) {
    if (!model || case_idx >= model->num_load_cases) return NULL;
    return model->load_cases[case_idx].member_forces_12;
}

const double* stress_model_get_displacements(const StressModel* model) {
    return (model && model->num_load_cases > 0) ? model->load_cases[0].displacements : NULL;
}
const double* stress_model_get_reactions(const StressModel* model) {
    return (model && model->num_load_cases > 0) ? model->load_cases[0].reactions : NULL;
}
const double* stress_model_get_member_forces(const StressModel* model) {
    return (model && model->num_load_cases > 0) ? model->load_cases[0].member_forces : NULL;
}
const double* stress_model_get_displacements_6(const StressModel* model) {
    return (model && model->num_load_cases > 0) ? model->load_cases[0].displacements_6 : NULL;
}
const double* stress_model_get_reactions_6(const StressModel* model) {
    return (model && model->num_load_cases > 0) ? model->load_cases[0].reactions_6 : NULL;
}
const double* stress_model_get_member_forces_12(const StressModel* model) {
    return (model && model->num_load_cases > 0) ? model->load_cases[0].member_forces_12 : NULL;
}
size_t stress_model_get_num_equations(const StressModel* model) {
    return model ? model->num_equations : 0;
}
size_t stress_model_get_half_bandwidth(const StressModel* model) {
    return model ? model->half_bandwidth : 0;
}
size_t stress_model_get_banded_size(const StressModel* model) {
    return model ? model->banded_size : 0;
}

/* Generic array mutator helpers */
static int insert_item(void** arr, int* count, int* cap, int index,
                       const void* elem, size_t elem_size) {
    if (index < 0 || index > *count) return -1;
    if (ensure_capacity(arr, cap, *count, elem_size) != 0) return -1;
    char* base = (char*)(*arr);
    if (index < *count) {
        memmove(base + (size_t)(index + 1) * elem_size,
                base + (size_t)index * elem_size,
                (size_t)(*count - index) * elem_size);
    }
    memcpy(base + (size_t)index * elem_size, elem, elem_size);
    (*count)++;
    return 0;
}

static int delete_item(void* arr, int* count, int index, size_t elem_size) {
    if (!arr || index < 0 || index >= *count) return -1;
    char* base = (char*)arr;
    if (index < *count - 1) {
        memmove(base + (size_t)index * elem_size,
                base + (size_t)(index + 1) * elem_size,
                (size_t)(*count - index - 1) * elem_size);
    }
    (*count)--;
    return 0;
}

static int normalize_releases(const char* releases, char out[16]) {
    out[0] = '\0';
    if (!releases) return 0;
    const char* p = releases;
    while (*p) {
        while (*p && (isspace((unsigned char)*p) || *p == ',')) p++;
        if (!*p) break;
        char c0 = (char)toupper((unsigned char)p[0]);
        char c1 = (char)toupper((unsigned char)p[1]);
        if (c0 == 'F' && c1 == 'X') {
            append_release_tag(out, 16, "FX"); p += 2;
        } else if (c0 == 'F' && c1 == 'Y') {
            append_release_tag(out, 16, "FY"); p += 2;
        } else if (c0 == 'F' && c1 == 'Z') {
            append_release_tag(out, 16, "FZ"); p += 2;
        } else if (c0 == 'M' && c1 == 'X') {
            append_release_tag(out, 16, "MX"); p += 2;
        } else if (c0 == 'M' && c1 == 'Y') {
            append_release_tag(out, 16, "MY"); p += 2;
        } else if (c0 == 'M' && c1 == 'Z') {
            append_release_tag(out, 16, "MZ"); p += 2;
        } else {
            return -1;
        }
    }
    return 0;
}

static Joint make_joint_3d(int id, double x, double y, double z,
                           int is_support, const char* releases_norm) {
    Joint j = {0};
    j.id = id;
    j.x = x;
    j.y = y;
    j.z = z;
    j.is_support = is_support ? 1 : 0;
    if (releases_norm) {
        snprintf(j.releases, sizeof(j.releases), "%s", releases_norm);
    }
    return j;
}

static Member make_member_3d(int id, int j1_id, int j2_id,
                             double ax, double ay, double az,
                             double ix, double iy, double iz,
                             double beta_deg, double E, double G) {
    return (Member){.id = id, .j1_id = j1_id, .j2_id = j2_id,
                    .ax = ax, .ay = ay, .az = az,
                    .ix = ix, .iy = iy, .iz = iz, .beta = beta_deg,
                    .has_E = 0, .has_G = 0, .E = E, .G = G};
}

static JointLoad make_joint_load(int jid, char axis, double magnitude) {
    char upper_axis = (char)toupper((unsigned char)axis);
    char type = (upper_axis == 'Z') ? 'F' : 'M';
    return (JointLoad){.jid = jid, .type = type, .axis = upper_axis, .magnitude = magnitude};
}

static MemberLoad make_member_load(int mid, char axis, char type, const double vals[4]) {
    MemberLoad ml = {0};
    ml.mid = mid;
    ml.axis = (char)toupper((unsigned char)axis);
    ml.type = (char)toupper((unsigned char)type);
    if (vals) {
        ml.num_vals = 4;
        memcpy(ml.vals, vals, sizeof(ml.vals));
    }
    return ml;
}

/* StressModel setters & item mutators */
int stress_model_set_E(StressModel* model, double E) {
    if (!model) return -1;
    if (!isfinite(E) || E <= 0.0) {
        set_error(model, STRESS_ERR_MATERIAL, "Invalid Young's modulus E=%g", E);
        return -1;
    }
    lock_base_units(model);
    double E_b = in_to_base(model, E, 2, 1, STRESS_DIM_F_OVER_L);
    if (!isfinite(E_b) || E_b <= 0.0) {
        set_error(model, STRESS_ERR_MATERIAL, "Invalid converted Young's modulus E=%g", E);
        return -1;
    }
    model->E = E_b;
    model->has_E = 1;
    for (int i = 0; i < model->num_members; i++) {
        model->members[i].has_E = 0;
        model->members[i].E = E_b;
    }
    clear_error(model);
    invalidate_results(model);
    return 0;
}

int stress_model_set_G(StressModel* model, double G) {
    if (!model) return -1;
    if (!isfinite(G) || G < 0.0) {
        set_error(model, STRESS_ERR_MATERIAL, "Invalid shear modulus G=%g", G);
        return -1;
    }
    lock_base_units(model);
    double G_b = in_to_base(model, G, 2, 1, STRESS_DIM_F_OVER_L);
    if (!isfinite(G_b) || G_b < 0.0) {
        set_error(model, STRESS_ERR_MATERIAL, "Invalid converted shear modulus G=%g", G);
        return -1;
    }
    model->G = G_b;
    model->has_G = 1;
    for (int i = 0; i < model->num_members; i++) {
        model->members[i].has_G = 0;
        model->members[i].G = G_b;
    }
    clear_error(model);
    invalidate_results(model);
    return 0;
}

int stress_model_set_cte(StressModel* model, double cte) {
    if (!model) return -1;
    if (!isfinite(cte) || cte <= 0.0) {
        set_error(model, STRESS_ERR_MATERIAL, "Invalid CTE=%g", cte);
        return -1;
    }
    model->cte = cte;
    model->has_cte = 1;
    for (int i = 0; i < model->num_members; i++) {
        model->members[i].has_cte = 0;
        model->members[i].cte = cte;
    }
    clear_error(model);
    invalidate_results(model);
    return 0;
}

int stress_model_set_density(StressModel* model, double density) {
    if (!model) return -1;
    if (!isfinite(density) || density < 0.0) {
        set_error(model, STRESS_ERR_MATERIAL, "Invalid density=%g", density);
        return -1;
    }
    lock_base_units(model);
    double d_b = in_to_base(model, density, 3, 1, STRESS_DIM_F_OVER_L);
    if (!isfinite(d_b) || d_b < 0.0) {
        set_error(model, STRESS_ERR_MATERIAL, "Invalid converted density=%g", density);
        return -1;
    }
    model->density = d_b;
    model->has_density = 1;
    for (int i = 0; i < model->num_members; i++) {
        model->members[i].has_density = 0;
        model->members[i].density = d_b;
    }
    clear_error(model);
    invalidate_results(model);
    return 0;
}

StressLengthUnit stress_model_get_input_length_unit(const StressModel* model) {
    return model ? model->in_len : STRESS_LEN_INCHES;
}
StressForceUnit stress_model_get_input_force_unit(const StressModel* model) {
    return model ? model->in_force : STRESS_FORCE_KIPS;
}
StressAngleUnit stress_model_get_input_angle_unit(const StressModel* model) {
    return model ? model->in_ang : STRESS_ANGLE_DEGREES;
}
StressLengthUnit stress_model_get_output_length_unit(const StressModel* model) {
    return model ? model->out_len : STRESS_LEN_INCHES;
}
StressForceUnit stress_model_get_output_force_unit(const StressModel* model) {
    return model ? model->out_force : STRESS_FORCE_KIPS;
}
StressAngleUnit stress_model_get_output_angle_unit(const StressModel* model) {
    return model ? model->out_ang : STRESS_ANGLE_DEGREES;
}

int stress_model_set_units(StressModel* model, StressLengthUnit len_u,
                           StressForceUnit force_u, StressAngleUnit ang_u) {
    if (!model || !valid_len_unit(len_u) || !valid_force_unit(force_u) || !valid_ang_unit(ang_u)) {
        set_error(model, STRESS_ERR_INVALID_ARG, "Invalid unit selection");
        return -1;
    }
    model->in_len = len_u;
    model->in_force = force_u;
    model->in_ang = ang_u;
    if (!model->base_units_locked) {
        model->base_len = len_u;
        model->base_force = force_u;
        model->base_ang = ang_u;
        model->base_units_locked = 1;
    }
    if (!model->out_units_explicit) {
        model->out_len = len_u;
        model->out_force = force_u;
        model->out_ang = ang_u;
    }
    clear_error(model);
    invalidate_results(model);
    return 0;
}

int stress_model_set_input_units(StressModel* model, StressLengthUnit len_u,
                                 StressForceUnit force_u, StressAngleUnit ang_u) {
    if (!model || !valid_len_unit(len_u) || !valid_force_unit(force_u) || !valid_ang_unit(ang_u)) {
        set_error(model, STRESS_ERR_INVALID_ARG, "Invalid input unit selection");
        return -1;
    }
    model->in_len = len_u;
    model->in_force = force_u;
    model->in_ang = ang_u;
    if (!model->base_units_locked) {
        model->base_len = len_u;
        model->base_force = force_u;
        model->base_ang = ang_u;
        if (!model->out_units_explicit) {
            model->out_len = len_u;
            model->out_force = force_u;
            model->out_ang = ang_u;
        }
        model->base_units_locked = 1;
    }
    clear_error(model);
    invalidate_results(model);
    return 0;
}

int stress_model_set_output_units(StressModel* model, StressLengthUnit len_u,
                                  StressForceUnit force_u, StressAngleUnit ang_u) {
    if (!model || !valid_len_unit(len_u) || !valid_force_unit(force_u) || !valid_ang_unit(ang_u)) {
        set_error(model, STRESS_ERR_INVALID_ARG, "Invalid output unit selection");
        return -1;
    }
    model->out_len = len_u;
    model->out_force = force_u;
    model->out_ang = ang_u;
    model->out_units_explicit = 1;
    clear_error(model);
    invalidate_results(model);
    return 0;
}

int stress_model_add_load_case(StressModel* model, const char* title) {
    if (!model) return -1;
    if (add_load_case_internal(model, title) != 0) return -1;
    clear_error(model);
    invalidate_results(model);
    return 0;
}

int stress_model_set_active_load_case(StressModel* model, size_t case_idx) {
    if (!model || case_idx >= model->num_load_cases) {
        set_error(model, STRESS_ERR_INVALID_ARG, "Invalid load case index %zu", case_idx);
        return -1;
    }
    model->active_case = case_idx;
    clear_error(model);
    return 0;
}

int stress_model_add_load_combination(StressModel* model, const char* title,
                                      const size_t* case_indices, const double* factors,
                                      size_t num_terms) {
    if (!model || (!case_indices && num_terms > 0) || (!factors && num_terms > 0)) {
        set_error(model, STRESS_ERR_INVALID_ARG, "Invalid combination arguments");
        return -1;
    }
    size_t prev_num = model->num_load_cases;
    for (size_t i = 0; i < num_terms; i++) {
        if (case_indices[i] >= prev_num || !isfinite(factors[i])) {
            set_error(model, STRESS_ERR_LOAD, "Invalid combination term %zu", i);
            return -1;
        }
    }
    if (add_load_case_internal(model, title) != 0) return -1;
    LoadCase* lc = &model->load_cases[model->active_case];
    lc->is_combination = 1;
    for (size_t i = 0; i < num_terms; i++) {
        if (ensure_capacity((void**)&lc->comb_terms, &lc->max_comb_terms,
                            lc->num_comb_terms, sizeof(CombTerm)) != 0) {
            set_error(model, STRESS_ERR_NOMEM, "Out of memory allocating combination terms");
            return -1;
        }
        lc->comb_terms[lc->num_comb_terms++] = (CombTerm){
            .case_idx = case_indices[i], .factor = factors[i]};
    }
    clear_error(model);
    invalidate_results(model);
    return 0;
}

int stress_model_set_type(StressModel* model, const char* type) {
    if (!model || !type) {
        set_error(model, STRESS_ERR_INVALID_ARG, "Null model or type");
        return -1;
    }
    snprintf(model->type, sizeof(model->type), "%s", type);
    clear_error(model);
    invalidate_results(model);
    return 0;
}

int stress_model_set_plane(StressModel* model, const char* plane) {
    if (!model || !plane) {
        set_error(model, STRESS_ERR_INVALID_ARG, "Null model or plane");
        return -1;
    }
    char norm[4];
    if (parse_plane_str(plane, NULL, norm) != 0) {
        set_error(model, STRESS_ERR_INVALID_ARG, "Invalid plane '%s'", plane);
        return -1;
    }
    snprintf(model->plane, sizeof(model->plane), "%s", norm);
    clear_error(model);
    invalidate_results(model);
    return 0;
}

int stress_model_add_joint(StressModel* model, int id, double x, double y,
                           int is_support, const char* releases) {
    if (!model) return -1;
    return stress_model_insert_joint_3d(model, model->num_joints, id, x, y, 0.0,
                                        is_support, releases);
}

int stress_model_insert_joint(StressModel* model, int index, int id, double x, double y,
                              int is_support, const char* releases) {
    return stress_model_insert_joint_3d(model, index, id, x, y, 0.0, is_support, releases);
}

int stress_model_update_joint(StressModel* model, int index, int id, double x, double y,
                              int is_support, const char* releases) {
    if (!model || index < 0 || index >= model->num_joints) {
        set_error(model, STRESS_ERR_INVALID_ARG, "Invalid joint index %d", index);
        return -1;
    }
    return stress_model_update_joint_3d(model, index, id, x, y, model->joints[index].z,
                                        is_support, releases);
}

int stress_model_add_joint_3d(StressModel* model, int id, double x, double y, double z,
                              int is_support, const char* releases) {
    if (!model) return -1;
    return stress_model_insert_joint_3d(model, model->num_joints, id, x, y, z,
                                        is_support, releases);
}

int stress_model_insert_joint_3d(StressModel* model, int index, int id, double x, double y,
                                 double z, int is_support, const char* releases) {
    if (!model) return -1;
    if (!isfinite(x) || !isfinite(y) || !isfinite(z)) {
        set_error(model, STRESS_ERR_INVALID_ARG, "Non-finite joint coordinates");
        return -1;
    }
    char rel_norm[16];
    if (normalize_releases(releases, rel_norm) != 0) {
        set_error(model, STRESS_ERR_INVALID_ARG, "Invalid joint releases '%s'", releases);
        return -1;
    }
    if (find_joint_index(model, id) >= 0) {
        set_error(model, STRESS_ERR_DUPLICATE_ID, "Duplicate joint ID %d", id);
        return -1;
    }
    lock_base_units(model);
    double xb = in_to_base(model, x, 1, 0, STRESS_DIM_L_OVER_F);
    double yb = in_to_base(model, y, 1, 0, STRESS_DIM_L_OVER_F);
    double zb = in_to_base(model, z, 1, 0, STRESS_DIM_L_OVER_F);
    if (!isfinite(xb) || !isfinite(yb) || !isfinite(zb)) {
        set_error(model, STRESS_ERR_INVALID_ARG, "Overflow converting joint coordinates");
        return -1;
    }
    Joint j = make_joint_3d(id, xb, yb, zb, is_support, rel_norm);
    if (insert_item((void**)&model->joints, &model->num_joints, &model->max_joints,
                    index, &j, sizeof(Joint)) != 0) {
        set_error(model, STRESS_ERR_INVALID_ARG, "Failed inserting joint at index %d", index);
        return -1;
    }
    clear_error(model);
    invalidate_results(model);
    return 0;
}

int stress_model_update_joint_3d(StressModel* model, int index, int id, double x, double y,
                                 double z, int is_support, const char* releases) {
    if (!model || index < 0 || index >= model->num_joints) {
        set_error(model, STRESS_ERR_INVALID_ARG, "Invalid joint index %d", index);
        return -1;
    }
    if (!isfinite(x) || !isfinite(y) || !isfinite(z)) {
        set_error(model, STRESS_ERR_INVALID_ARG, "Non-finite joint coordinates");
        return -1;
    }
    char rel_norm[16];
    if (normalize_releases(releases, rel_norm) != 0) {
        set_error(model, STRESS_ERR_INVALID_ARG, "Invalid joint releases '%s'", releases);
        return -1;
    }
    int existing = find_joint_index(model, id);
    if (existing >= 0 && existing != index) {
        set_error(model, STRESS_ERR_DUPLICATE_ID, "Duplicate joint ID %d", id);
        return -1;
    }
    lock_base_units(model);
    double xb = in_to_base(model, x, 1, 0, STRESS_DIM_L_OVER_F);
    double yb = in_to_base(model, y, 1, 0, STRESS_DIM_L_OVER_F);
    double zb = in_to_base(model, z, 1, 0, STRESS_DIM_L_OVER_F);
    if (!isfinite(xb) || !isfinite(yb) || !isfinite(zb)) {
        set_error(model, STRESS_ERR_INVALID_ARG, "Overflow converting joint coordinates");
        return -1;
    }
    Joint j = make_joint_3d(id, xb, yb, zb, is_support, rel_norm);
    memcpy(j.springs, model->joints[index].springs, sizeof(j.springs));
    model->joints[index] = j;
    clear_error(model);
    invalidate_results(model);
    return 0;
}

int stress_model_set_joint_springs(StressModel* model, int index, const double springs[6]) {
    if (!model || index < 0 || index >= model->num_joints || !springs) {
        set_error(model, STRESS_ERR_INVALID_ARG, "Invalid joint index or null springs");
        return -1;
    }
    for (int c = 0; c < 6; c++) {
        if (!isfinite(springs[c]) || springs[c] < 0.0) {
            set_error(model, STRESS_ERR_GEOMETRY, "Invalid spring stiffness %g", springs[c]);
            return -1;
        }
    }
    lock_base_units(model);
    double conv[6];
    for (int c = 0; c < 6; c++) {
        conv[c] = in_to_base(model, springs[c], 1, 1,
                             (c < 3) ? STRESS_DIM_F_OVER_L : STRESS_DIM_L_TIMES_F);
        if (!isfinite(conv[c])) {
            set_error(model, STRESS_ERR_GEOMETRY, "Overflow converting spring stiffness");
            return -1;
        }
    }
    memcpy(model->joints[index].springs, conv, sizeof(model->joints[index].springs));
    clear_error(model);
    invalidate_results(model);
    return 0;
}

int stress_model_mirror_joint(StressModel* model, int new_id, int src_id,
                              char axis, double plane_coord) {
    if (!model) return -1;
    if (mirror_joint_internal(model, new_id, src_id, axis, plane_coord, 0, 0) != 0) {
        return -1;
    }
    clear_error(model);
    invalidate_results(model);
    return 0;
}

int stress_model_delete_joint(StressModel* model, int index) {
    if (!model) return -1;
    if (delete_item(model->joints, &model->num_joints, index, sizeof(Joint)) != 0) {
        set_error(model, STRESS_ERR_INVALID_ARG, "Invalid joint index %d", index);
        return -1;
    }
    clear_error(model);
    invalidate_results(model);
    return 0;
}

int stress_model_add_member(StressModel* model, int id, int j1_id, int j2_id,
                            double az, double iy, double ix) {
    if (!model) return -1;
    return stress_model_insert_member_3d(model, model->num_members, id, j1_id, j2_id,
                                         0.0, 0.0, az, ix, iy, 0.0, 0.0);
}

int stress_model_insert_member(StressModel* model, int index, int id, int j1_id, int j2_id,
                               double az, double iy, double ix) {
    return stress_model_insert_member_3d(model, index, id, j1_id, j2_id,
                                         0.0, 0.0, az, ix, iy, 0.0, 0.0);
}

int stress_model_update_member(StressModel* model, int index, int id, int j1_id, int j2_id,
                               double az, double iy, double ix) {
    if (!model || index < 0 || index >= model->num_members) {
        set_error(model, STRESS_ERR_INVALID_ARG, "Invalid member index %d", index);
        return -1;
    }
    const Member* prev = &model->members[index];
    return stress_model_update_member_3d(model, index, id, j1_id, j2_id,
                                         prev->ax, prev->ay, az,
                                         ix, iy, prev->iz, prev->beta);
}

int stress_model_add_member_3d(StressModel* model, int id, int j1_id, int j2_id,
                               double ax, double ay, double az,
                               double ix, double iy, double iz, double beta_deg) {
    if (!model) return -1;
    return stress_model_insert_member_3d(model, model->num_members, id, j1_id, j2_id,
                                         ax, ay, az, ix, iy, iz, beta_deg);
}

int stress_model_insert_member_3d(StressModel* model, int index, int id, int j1_id, int j2_id,
                                  double ax, double ay, double az,
                                  double ix, double iy, double iz, double beta_deg) {
    if (!model) return -1;
    if (!isfinite(ax) || ax < 0.0 || !isfinite(ay) || ay < 0.0 || !isfinite(az) || az < 0.0 ||
        !isfinite(ix) || ix < 0.0 || !isfinite(iy) || iy < 0.0 || !isfinite(iz) || iz < 0.0 ||
        !isfinite(beta_deg)) {
        set_error(model, STRESS_ERR_INVALID_ARG, "Invalid member section properties");
        return -1;
    }
    if (find_member_index(model, id) >= 0) {
        set_error(model, STRESS_ERR_DUPLICATE_ID, "Duplicate member ID %d", id);
        return -1;
    }
    lock_base_units(model);
    double axb = in_to_base(model, ax, 2, 0, STRESS_DIM_L_OVER_F);
    double ayb = in_to_base(model, ay, 2, 0, STRESS_DIM_L_OVER_F);
    double azb = in_to_base(model, az, 2, 0, STRESS_DIM_L_OVER_F);
    double ixb = in_to_base(model, ix, 4, 0, STRESS_DIM_L_OVER_F);
    double iyb = in_to_base(model, iy, 4, 0, STRESS_DIM_L_OVER_F);
    double izb = in_to_base(model, iz, 4, 0, STRESS_DIM_L_OVER_F);
    double bb  = in_to_base(model, beta_deg, 0, 0, STRESS_DIM_ANGLE);
    if (!isfinite(axb) || !isfinite(ayb) || !isfinite(azb) ||
        !isfinite(ixb) || !isfinite(iyb) || !isfinite(izb) || !isfinite(bb)) {
        set_error(model, STRESS_ERR_INVALID_ARG, "Overflow converting member section properties");
        return -1;
    }
    Member m = make_member_3d(id, j1_id, j2_id, axb, ayb, azb, ixb, iyb, izb,
                              bb, model->E, model->G);
    if (insert_item((void**)&model->members, &model->num_members, &model->max_members,
                    index, &m, sizeof(Member)) != 0) {
        set_error(model, STRESS_ERR_INVALID_ARG, "Failed inserting member at index %d", index);
        return -1;
    }
    clear_error(model);
    invalidate_results(model);
    return 0;
}

int stress_model_update_member_3d(StressModel* model, int index, int id, int j1_id, int j2_id,
                                  double ax, double ay, double az,
                                  double ix, double iy, double iz, double beta_deg) {
    if (!model || index < 0 || index >= model->num_members) {
        set_error(model, STRESS_ERR_INVALID_ARG, "Invalid member index %d", index);
        return -1;
    }
    if (!isfinite(ax) || ax < 0.0 || !isfinite(ay) || ay < 0.0 || !isfinite(az) || az < 0.0 ||
        !isfinite(ix) || ix < 0.0 || !isfinite(iy) || iy < 0.0 || !isfinite(iz) || iz < 0.0 ||
        !isfinite(beta_deg)) {
        set_error(model, STRESS_ERR_INVALID_ARG, "Invalid member section properties");
        return -1;
    }
    int existing = find_member_index(model, id);
    if (existing >= 0 && existing != index) {
        set_error(model, STRESS_ERR_DUPLICATE_ID, "Duplicate member ID %d", id);
        return -1;
    }
    Member prev = model->members[index];
    lock_base_units(model);
    double axb = in_to_base(model, ax, 2, 0, STRESS_DIM_L_OVER_F);
    double ayb = in_to_base(model, ay, 2, 0, STRESS_DIM_L_OVER_F);
    double azb = in_to_base(model, az, 2, 0, STRESS_DIM_L_OVER_F);
    double ixb = in_to_base(model, ix, 4, 0, STRESS_DIM_L_OVER_F);
    double iyb = in_to_base(model, iy, 4, 0, STRESS_DIM_L_OVER_F);
    double izb = in_to_base(model, iz, 4, 0, STRESS_DIM_L_OVER_F);
    double bb  = in_to_base(model, beta_deg, 0, 0, STRESS_DIM_ANGLE);
    if (!isfinite(axb) || !isfinite(ayb) || !isfinite(azb) ||
        !isfinite(ixb) || !isfinite(iyb) || !isfinite(izb) || !isfinite(bb)) {
        set_error(model, STRESS_ERR_INVALID_ARG, "Overflow converting member section properties");
        return -1;
    }
    Member m = make_member_3d(id, j1_id, j2_id, axb, ayb, azb, ixb, iyb, izb,
                              bb, prev.E, prev.G);
    m.has_E = prev.has_E;
    m.has_G = prev.has_G;
    memcpy(m.start_releases, prev.start_releases, sizeof(m.start_releases));
    memcpy(m.end_releases, prev.end_releases, sizeof(m.end_releases));
    m.release_mask = prev.release_mask;
    model->members[index] = m;
    clear_error(model);
    invalidate_results(model);
    return 0;
}

int stress_model_set_member_beta(StressModel* model, int index, double beta_deg) {
    if (!model || index < 0 || index >= model->num_members) {
        set_error(model, STRESS_ERR_INVALID_ARG, "Invalid member index %d", index);
        return -1;
    }
    if (!isfinite(beta_deg)) {
        set_error(model, STRESS_ERR_INVALID_ARG, "Non-finite member BETA angle");
        return -1;
    }
    lock_base_units(model);
    double bb = in_to_base(model, beta_deg, 0, 0, STRESS_DIM_ANGLE);
    if (!isfinite(bb)) {
        set_error(model, STRESS_ERR_INVALID_ARG, "Overflow converting member BETA angle");
        return -1;
    }
    model->members[index].beta = bb;
    clear_error(model);
    invalidate_results(model);
    return 0;
}

int stress_model_delete_member(StressModel* model, int index) {
    if (!model) return -1;
    if (delete_item(model->members, &model->num_members, index, sizeof(Member)) != 0) {
        set_error(model, STRESS_ERR_INVALID_ARG, "Invalid member index %d", index);
        return -1;
    }
    clear_error(model);
    invalidate_results(model);
    return 0;
}

int stress_model_set_member_E(StressModel* model, int index, double E) {
    if (!model || index < 0 || index >= model->num_members) {
        set_error(model, STRESS_ERR_INVALID_ARG, "Invalid member index %d", index);
        return -1;
    }
    if (!isfinite(E) || E <= 0.0) {
        set_error(model, STRESS_ERR_MATERIAL, "Invalid Young's modulus E=%g", E);
        return -1;
    }
    lock_base_units(model);
    double Eb = in_to_base(model, E, 2, 1, STRESS_DIM_F_OVER_L);
    if (!isfinite(Eb) || Eb <= 0.0) {
        set_error(model, STRESS_ERR_MATERIAL, "Invalid converted Young's modulus E=%g", E);
        return -1;
    }
    model->members[index].E = Eb;
    model->members[index].has_E = 1;
    clear_error(model);
    invalidate_results(model);
    return 0;
}

int stress_model_set_member_G(StressModel* model, int index, double G) {
    if (!model || index < 0 || index >= model->num_members) {
        set_error(model, STRESS_ERR_INVALID_ARG, "Invalid member index %d", index);
        return -1;
    }
    if (!isfinite(G) || G < 0.0) {
        set_error(model, STRESS_ERR_MATERIAL, "Invalid shear modulus G=%g", G);
        return -1;
    }
    lock_base_units(model);
    double Gb = in_to_base(model, G, 2, 1, STRESS_DIM_F_OVER_L);
    if (!isfinite(Gb) || Gb < 0.0) {
        set_error(model, STRESS_ERR_MATERIAL, "Invalid converted shear modulus G=%g", G);
        return -1;
    }
    model->members[index].G = Gb;
    model->members[index].has_G = 1;
    clear_error(model);
    invalidate_results(model);
    return 0;
}

int stress_model_set_member_cte(StressModel* model, int index, double cte) {
    if (!model || index < 0 || index >= model->num_members) {
        set_error(model, STRESS_ERR_INVALID_ARG, "Invalid member index %d", index);
        return -1;
    }
    if (!isfinite(cte) || cte <= 0.0) {
        set_error(model, STRESS_ERR_MATERIAL, "Invalid CTE=%g", cte);
        return -1;
    }
    model->members[index].cte = cte;
    model->members[index].has_cte = 1;
    clear_error(model);
    invalidate_results(model);
    return 0;
}

int stress_model_set_member_density(StressModel* model, int index, double density) {
    if (!model || index < 0 || index >= model->num_members) {
        set_error(model, STRESS_ERR_INVALID_ARG, "Invalid member index %d", index);
        return -1;
    }
    if (!isfinite(density) || density < 0.0) {
        set_error(model, STRESS_ERR_MATERIAL, "Invalid density=%g", density);
        return -1;
    }
    lock_base_units(model);
    double db = in_to_base(model, density, 3, 1, STRESS_DIM_F_OVER_L);
    if (!isfinite(db) || db < 0.0) {
        set_error(model, STRESS_ERR_MATERIAL, "Invalid converted density=%g", density);
        return -1;
    }
    model->members[index].density = db;
    model->members[index].has_density = 1;
    clear_error(model);
    invalidate_results(model);
    return 0;
}

int stress_model_set_member_releases(StressModel* model, int index,
                                     const char* start_releases,
                                     const char* end_releases) {
    if (!model || index < 0 || index >= model->num_members) {
        set_error(model, STRESS_ERR_INVALID_ARG, "Invalid member index %d", index);
        return -1;
    }
    char s_norm[16], e_norm[16];
    if (normalize_releases(start_releases, s_norm) != 0) {
        set_error(model, STRESS_ERR_INVALID_ARG,
                  "Invalid start releases '%s'", start_releases);
        return -1;
    }
    if (normalize_releases(end_releases, e_norm) != 0) {
        set_error(model, STRESS_ERR_INVALID_ARG,
                  "Invalid end releases '%s'", end_releases);
        return -1;
    }
    snprintf(model->members[index].start_releases,
             sizeof(model->members[index].start_releases), "%s", s_norm);
    snprintf(model->members[index].end_releases,
             sizeof(model->members[index].end_releases), "%s", e_norm);
    sync_member_release_mask(&model->members[index]);
    clear_error(model);
    invalidate_results(model);
    return 0;
}

static int apply_section_to_member(StressModel* model, int index, const StressSectionProps* sp) {
    Member* m = &model->members[index];
    m->ax = sp->ax;
    m->ay = sp->ay;
    m->az = sp->az;
    m->ix = sp->ix;
    m->iy = sp->iy;
    m->iz = sp->iz;
    clear_error(model);
    invalidate_results(model);
    return 0;
}

int stress_model_set_member_section_girder(StressModel* model, int index,
                                           double bt, double tt, double hw,
                                           double tw, double bb, double tb) {
    if (!model || index < 0 || index >= model->num_members) {
        set_error(model, STRESS_ERR_INVALID_ARG, "Invalid member index %d", index);
        return -1;
    }
    lock_base_units(model);
    double btb = in_to_base(model, bt, 1, 0, STRESS_DIM_L_OVER_F);
    double ttb = in_to_base(model, tt, 1, 0, STRESS_DIM_L_OVER_F);
    double hwb = in_to_base(model, hw, 1, 0, STRESS_DIM_L_OVER_F);
    double twb = in_to_base(model, tw, 1, 0, STRESS_DIM_L_OVER_F);
    double bbb = in_to_base(model, bb, 1, 0, STRESS_DIM_L_OVER_F);
    double tbb = in_to_base(model, tb, 1, 0, STRESS_DIM_L_OVER_F);
    StressSectionProps sp;
    if (stress_section_girder(btb, ttb, hwb, twb, bbb, tbb, &sp) != 0) {
        set_error(model, STRESS_ERR_GEOMETRY, "Invalid GIRDER section dimensions");
        return -1;
    }
    Member* m = &model->members[index];
    m->section_kind = STRESS_SEC_GIRDER;
    m->section_name[0] = '\0';
    m->section_dims[0] = btb; m->section_dims[1] = ttb; m->section_dims[2] = hwb;
    m->section_dims[3] = twb; m->section_dims[4] = bbb; m->section_dims[5] = tbb;
    return apply_section_to_member(model, index, &sp);
}

int stress_model_set_member_section_channel(StressModel* model, int index,
                                            double bt, double tt, double hw,
                                            double tw, double bb, double tb) {
    if (!model || index < 0 || index >= model->num_members) {
        set_error(model, STRESS_ERR_INVALID_ARG, "Invalid member index %d", index);
        return -1;
    }
    lock_base_units(model);
    double btb = in_to_base(model, bt, 1, 0, STRESS_DIM_L_OVER_F);
    double ttb = in_to_base(model, tt, 1, 0, STRESS_DIM_L_OVER_F);
    double hwb = in_to_base(model, hw, 1, 0, STRESS_DIM_L_OVER_F);
    double twb = in_to_base(model, tw, 1, 0, STRESS_DIM_L_OVER_F);
    double bbb = in_to_base(model, bb, 1, 0, STRESS_DIM_L_OVER_F);
    double tbb = in_to_base(model, tb, 1, 0, STRESS_DIM_L_OVER_F);
    StressSectionProps sp;
    if (stress_section_channel(btb, ttb, hwb, twb, bbb, tbb, &sp) != 0) {
        set_error(model, STRESS_ERR_GEOMETRY, "Invalid CHANNEL section dimensions");
        return -1;
    }
    Member* m = &model->members[index];
    m->section_kind = STRESS_SEC_CHANNEL;
    m->section_name[0] = '\0';
    m->section_dims[0] = btb; m->section_dims[1] = ttb; m->section_dims[2] = hwb;
    m->section_dims[3] = twb; m->section_dims[4] = bbb; m->section_dims[5] = tbb;
    return apply_section_to_member(model, index, &sp);
}

int stress_model_set_member_section_angle(StressModel* model, int index,
                                          double la, double lb, double t) {
    if (!model || index < 0 || index >= model->num_members) {
        set_error(model, STRESS_ERR_INVALID_ARG, "Invalid member index %d", index);
        return -1;
    }
    lock_base_units(model);
    double lab = in_to_base(model, la, 1, 0, STRESS_DIM_L_OVER_F);
    double lbb = in_to_base(model, lb, 1, 0, STRESS_DIM_L_OVER_F);
    double tb  = in_to_base(model, t,  1, 0, STRESS_DIM_L_OVER_F);
    StressSectionProps sp;
    if (stress_section_angle(lab, lbb, tb, &sp) != 0) {
        set_error(model, STRESS_ERR_GEOMETRY, "Invalid ANGLE section dimensions");
        return -1;
    }
    Member* m = &model->members[index];
    m->section_kind = STRESS_SEC_ANGLE;
    m->section_name[0] = '\0';
    memset(m->section_dims, 0, sizeof(m->section_dims));
    m->section_dims[0] = lab; m->section_dims[1] = lbb; m->section_dims[2] = tb;
    return apply_section_to_member(model, index, &sp);
}

int stress_model_set_member_section_aisc(StressModel* model, int index,
                                         const char* designation,
                                         double bt, double tt, double bb, double tb) {
    if (!model || index < 0 || index >= model->num_members) {
        set_error(model, STRESS_ERR_INVALID_ARG, "Invalid member index %d", index);
        return -1;
    }
    lock_base_units(model);
    double btb = in_to_base(model, bt, 1, 0, STRESS_DIM_L_OVER_F);
    double ttb = in_to_base(model, tt, 1, 0, STRESS_DIM_L_OVER_F);
    double bbb = in_to_base(model, bb, 1, 0, STRESS_DIM_L_OVER_F);
    double tbb = in_to_base(model, tb, 1, 0, STRESS_DIM_L_OVER_F);
    StressSectionProps sp;
    if (stress_section_aisc(designation, btb, ttb, bbb, tbb, model->base_len, &sp) != 0) {
        set_error(model, STRESS_ERR_GEOMETRY, "Invalid AISC section '%s'",
                  designation ? designation : "");
        return -1;
    }
    Member* m = &model->members[index];
    m->section_kind = STRESS_SEC_AISC;
    snprintf(m->section_name, sizeof(m->section_name), "%.31s", designation ? designation : "");
    memset(m->section_dims, 0, sizeof(m->section_dims));
    m->section_dims[0] = btb; m->section_dims[1] = ttb;
    m->section_dims[2] = bbb; m->section_dims[3] = tbb;
    return apply_section_to_member(model, index, &sp);
}

int stress_model_add_joint_load(StressModel* model, int jid, char axis, double magnitude) {
    LoadCase* lc = active_load_case_mut(model);
    if (!lc) return -1;
    return stress_model_insert_joint_load(model, lc->num_joint_loads, jid, axis, magnitude);
}

int stress_model_add_joint_load_ex(StressModel* model, int jid, char type, char axis,
                                   double magnitude) {
    LoadCase* lc = active_load_case_mut(model);
    if (!lc) return -1;
    char upper_type = (char)toupper((unsigned char)type);
    char upper_axis = (char)toupper((unsigned char)axis);
    if ((upper_type != 'F' && upper_type != 'M') ||
        (upper_axis != 'X' && upper_axis != 'Y' && upper_axis != 'Z') ||
        !isfinite(magnitude)) {
        set_error(model, STRESS_ERR_INVALID_ARG, "Invalid joint load type, axis, or magnitude");
        return -1;
    }
    lock_base_units(model);
    double mag_b = (upper_type == 'F')
                       ? in_to_base(model, magnitude, 0, 1, STRESS_DIM_F_OVER_L)
                       : in_to_base(model, magnitude, 1, 1, STRESS_DIM_L_TIMES_F);
    if (!isfinite(mag_b)) {
        set_error(model, STRESS_ERR_INVALID_ARG, "Overflow converting joint load");
        return -1;
    }
    JointLoad jl = {.jid = jid, .type = upper_type, .axis = upper_axis, .magnitude = mag_b};
    if (insert_item((void**)&lc->joint_loads, &lc->num_joint_loads,
                    &lc->max_joint_loads, lc->num_joint_loads, &jl, sizeof(JointLoad)) != 0) {
        set_error(model, STRESS_ERR_INVALID_ARG, "Failed inserting joint load");
        return -1;
    }
    clear_error(model);
    invalidate_results(model);
    return 0;
}

int stress_model_add_joint_displacement(StressModel* model, int jid, char type, char axis,
                                        double magnitude) {
    LoadCase* lc = active_load_case_mut(model);
    if (!lc) return -1;
    char upper_type = (char)toupper((unsigned char)type);
    char upper_axis = (char)toupper((unsigned char)axis);
    if ((upper_type != 'F' && upper_type != 'M') ||
        (upper_axis != 'X' && upper_axis != 'Y' && upper_axis != 'Z') ||
        !isfinite(magnitude)) {
        set_error(model, STRESS_ERR_INVALID_ARG, "Invalid joint displacement argument");
        return -1;
    }
    lock_base_units(model);
    double mag_b = (upper_type == 'F')
                       ? in_to_base(model, magnitude, 1, 0, STRESS_DIM_L_OVER_F)
                       : magnitude;
    if (!isfinite(mag_b)) {
        set_error(model, STRESS_ERR_INVALID_ARG, "Overflow converting joint displacement");
        return -1;
    }
    if (ensure_capacity((void**)&lc->joint_disps, &lc->max_joint_disps,
                        lc->num_joint_disps, sizeof(JointDisp)) != 0) {
        set_error(model, STRESS_ERR_NOMEM, "Out of memory allocating joint displacement");
        return -1;
    }
    lc->joint_disps[lc->num_joint_disps++] = (JointDisp){
        .jid = jid, .type = upper_type, .axis = upper_axis, .magnitude = mag_b};
    clear_error(model);
    invalidate_results(model);
    return 0;
}

int stress_model_insert_joint_load(StressModel* model, int index, int jid, char axis,
                                   double magnitude) {
    LoadCase* lc = active_load_case_mut(model);
    if (!lc) return -1;
    char upper_axis = (char)toupper((unsigned char)axis);
    if ((upper_axis != 'X' && upper_axis != 'Y' && upper_axis != 'Z') || !isfinite(magnitude)) {
        set_error(model, STRESS_ERR_INVALID_ARG, "Invalid joint load axis or magnitude");
        return -1;
    }
    JointLoad jl = make_joint_load(jid, upper_axis, magnitude);
    lock_base_units(model);
    jl.magnitude = (jl.type == 'F')
                       ? in_to_base(model, jl.magnitude, 0, 1, STRESS_DIM_F_OVER_L)
                       : in_to_base(model, jl.magnitude, 1, 1, STRESS_DIM_L_TIMES_F);
    if (!isfinite(jl.magnitude)) {
        set_error(model, STRESS_ERR_INVALID_ARG, "Overflow converting joint load");
        return -1;
    }
    if (insert_item((void**)&lc->joint_loads, &lc->num_joint_loads,
                    &lc->max_joint_loads, index, &jl, sizeof(JointLoad)) != 0) {
        set_error(model, STRESS_ERR_INVALID_ARG, "Failed inserting joint load at index %d", index);
        return -1;
    }
    clear_error(model);
    invalidate_results(model);
    return 0;
}

int stress_model_update_joint_load(StressModel* model, int index, int jid, char axis,
                                   double magnitude) {
    LoadCase* lc = active_load_case_mut(model);
    if (!lc || index < 0 || index >= lc->num_joint_loads) {
        set_error(model, STRESS_ERR_INVALID_ARG, "Invalid joint load index %d", index);
        return -1;
    }
    char upper_axis = (char)toupper((unsigned char)axis);
    if ((upper_axis != 'X' && upper_axis != 'Y' && upper_axis != 'Z') || !isfinite(magnitude)) {
        set_error(model, STRESS_ERR_INVALID_ARG, "Invalid joint load axis or magnitude");
        return -1;
    }
    JointLoad jl = make_joint_load(jid, upper_axis, magnitude);
    lock_base_units(model);
    jl.magnitude = (jl.type == 'F')
                       ? in_to_base(model, jl.magnitude, 0, 1, STRESS_DIM_F_OVER_L)
                       : in_to_base(model, jl.magnitude, 1, 1, STRESS_DIM_L_TIMES_F);
    if (!isfinite(jl.magnitude)) {
        set_error(model, STRESS_ERR_INVALID_ARG, "Overflow converting joint load");
        return -1;
    }
    lc->joint_loads[index] = jl;
    clear_error(model);
    invalidate_results(model);
    return 0;
}

int stress_model_delete_joint_load(StressModel* model, int index) {
    LoadCase* lc = active_load_case_mut(model);
    if (!lc) return -1;
    if (delete_item(lc->joint_loads, &lc->num_joint_loads, index, sizeof(JointLoad)) != 0) {
        set_error(model, STRESS_ERR_INVALID_ARG, "Invalid joint load index %d", index);
        return -1;
    }
    clear_error(model);
    invalidate_results(model);
    return 0;
}

int stress_model_add_member_load(StressModel* model, int mid, char axis, char type,
                                 const double vals[4]) {
    LoadCase* lc = active_load_case_mut(model);
    if (!lc) return -1;
    return stress_model_insert_member_load(model, lc->num_member_loads, mid, axis, type, vals);
}

static int append_member_load_struct(StressModel* model, const MemberLoad* ml) {
    LoadCase* lc = active_load_case_mut(model);
    if (!lc) return -1;
    MemberLoad conv = *ml;
    lock_base_units(model);
    if (convert_member_load_to_base(model, &conv) != 0) {
        set_error(model, STRESS_ERR_INVALID_ARG, "Overflow converting member load");
        return -1;
    }
    if (insert_item((void**)&lc->member_loads, &lc->num_member_loads,
                    &lc->max_member_loads, lc->num_member_loads, &conv, sizeof(MemberLoad)) != 0) {
        set_error(model, STRESS_ERR_NOMEM, "Failed appending member load");
        return -1;
    }
    clear_error(model);
    invalidate_results(model);
    return 0;
}

int stress_model_add_member_load_inclined(StressModel* model, int mid, char axis,
                                          char type, const double vals[4],
                                          double angle_deg) {
    if (!model || !isfinite(angle_deg)) return -1;
    char upper_axis = (char)toupper((unsigned char)axis);
    char upper_type = (char)toupper((unsigned char)type);
    if ((upper_axis != 'X' && upper_axis != 'Y' && upper_axis != 'Z') ||
        (upper_type != 'U' && upper_type != 'C' && upper_type != 'L')) {
        set_error(model, STRESS_ERR_INVALID_ARG, "Invalid inclined member load");
        return -1;
    }
    MemberLoad ml = make_member_load(mid, upper_axis, upper_type, vals);
    ml.has_angle = 1;
    ml.angle_deg = angle_deg;
    return append_member_load_struct(model, &ml);
}

int stress_model_add_member_moment_load(StressModel* model, int mid, char axis,
                                        double magnitude, double x1) {
    if (!model || !isfinite(magnitude) || !isfinite(x1)) return -1;
    char upper_axis = (char)toupper((unsigned char)axis);
    if (upper_axis != 'X' && upper_axis != 'Y' && upper_axis != 'Z') return -1;
    MemberLoad ml = {.mid = mid, .axis = upper_axis, .type = 'M', .num_vals = 2,
                     .vals = {magnitude, x1, 0.0, 0.0}};
    return append_member_load_struct(model, &ml);
}

int stress_model_add_member_distortion(StressModel* model, int mid,
                                       const double distortions[12]) {
    if (!model || !distortions) return -1;
    MemberLoad ml = {.mid = mid, .axis = 'X', .type = 'D'};
    for (int i = 0; i < 12; i++) {
        if (!isfinite(distortions[i])) return -1;
        ml.dist[i] = distortions[i];
    }
    return append_member_load_struct(model, &ml);
}

int stress_model_add_member_temp_load(StressModel* model, int mid, double delta_t) {
    if (!model || !isfinite(delta_t)) return -1;
    MemberLoad ml = {.mid = mid, .axis = 'X', .type = 'T', .num_vals = 1,
                     .vals = {delta_t, 0.0, 0.0, 0.0}};
    return append_member_load_struct(model, &ml);
}

int stress_model_add_member_shrinkage_load(StressModel* model, int mid, double strain) {
    if (!model || !isfinite(strain)) return -1;
    MemberLoad ml = {.mid = mid, .axis = 'X', .type = 'S', .num_vals = 1,
                     .vals = {strain, 0.0, 0.0, 0.0}};
    return append_member_load_struct(model, &ml);
}

int stress_model_add_member_selfweight(StressModel* model, int mid, char axis,
                                       double factor) {
    if (!model || !isfinite(factor)) return -1;
    char upper_axis = (char)toupper((unsigned char)axis);
    if (upper_axis != 'X' && upper_axis != 'Y' && upper_axis != 'Z') return -1;
    MemberLoad ml = {.mid = mid, .axis = upper_axis, .type = 'W', .num_vals = 1,
                     .vals = {factor, 0.0, 0.0, 0.0}};
    return append_member_load_struct(model, &ml);
}

int stress_model_add_member_global_load(StressModel* model, int mid, char axis,
                                        char type, const double vals[4]) {
    if (!model) return -1;
    char upper_axis = (char)toupper((unsigned char)axis);
    char upper_type = (char)toupper((unsigned char)type);
    if ((upper_axis != 'X' && upper_axis != 'Y' && upper_axis != 'Z') ||
        (upper_type != 'U' && upper_type != 'C' && upper_type != 'L')) {
        return -1;
    }
    MemberLoad ml = make_member_load(mid, upper_axis, 'G', vals);
    ml.dist[0] = (upper_type == 'U') ? 0.0 : ((upper_type == 'L') ? 1.0 : 2.0);
    return append_member_load_struct(model, &ml);
}

int stress_model_insert_member_load(StressModel* model, int index, int mid, char axis,
                                    char type, const double vals[4]) {
    LoadCase* lc = active_load_case_mut(model);
    if (!lc) return -1;
    char upper_axis = (char)toupper((unsigned char)axis);
    char upper_type = (char)toupper((unsigned char)type);
    if (upper_axis != 'X' && upper_axis != 'Y' && upper_axis != 'Z') {
        set_error(model, STRESS_ERR_INVALID_ARG, "Invalid member load axis");
        return -1;
    }
    if (upper_type != 'U' && upper_type != 'C' && upper_type != 'L') {
        set_error(model, STRESS_ERR_INVALID_ARG, "Invalid member load type");
        return -1;
    }
    if (vals) {
        for (int k = 0; k < 4; k++) {
            if (!isfinite(vals[k])) {
                set_error(model, STRESS_ERR_INVALID_ARG, "Non-finite member load value");
                return -1;
            }
        }
    }
    MemberLoad ml = make_member_load(mid, upper_axis, upper_type, vals);
    lock_base_units(model);
    if (convert_member_load_to_base(model, &ml) != 0) {
        set_error(model, STRESS_ERR_INVALID_ARG, "Overflow converting member load");
        return -1;
    }
    if (insert_item((void**)&lc->member_loads, &lc->num_member_loads,
                    &lc->max_member_loads, index, &ml, sizeof(MemberLoad)) != 0) {
        set_error(model, STRESS_ERR_INVALID_ARG, "Failed inserting member load at index %d", index);
        return -1;
    }
    clear_error(model);
    invalidate_results(model);
    return 0;
}

int stress_model_update_member_load(StressModel* model, int index, int mid, char axis,
                                    char type, const double vals[4]) {
    LoadCase* lc = active_load_case_mut(model);
    if (!lc || index < 0 || index >= lc->num_member_loads) {
        set_error(model, STRESS_ERR_INVALID_ARG, "Invalid member load index %d", index);
        return -1;
    }
    char upper_axis = (char)toupper((unsigned char)axis);
    char upper_type = (char)toupper((unsigned char)type);
    if (upper_axis != 'X' && upper_axis != 'Y' && upper_axis != 'Z') {
        set_error(model, STRESS_ERR_INVALID_ARG, "Invalid member load axis");
        return -1;
    }
    if (upper_type != 'U' && upper_type != 'C' && upper_type != 'L') {
        set_error(model, STRESS_ERR_INVALID_ARG, "Invalid member load type");
        return -1;
    }
    if (vals) {
        for (int k = 0; k < 4; k++) {
            if (!isfinite(vals[k])) {
                set_error(model, STRESS_ERR_INVALID_ARG, "Non-finite member load value");
                return -1;
            }
        }
    }
    MemberLoad ml = make_member_load(mid, upper_axis, upper_type, vals);
    lock_base_units(model);
    if (convert_member_load_to_base(model, &ml) != 0) {
        set_error(model, STRESS_ERR_INVALID_ARG, "Overflow converting member load");
        return -1;
    }
    lc->member_loads[index] = ml;
    clear_error(model);
    invalidate_results(model);
    return 0;
}

int stress_model_delete_member_load(StressModel* model, int index) {
    LoadCase* lc = active_load_case_mut(model);
    if (!lc) return -1;
    if (delete_item(lc->member_loads, &lc->num_member_loads, index, sizeof(MemberLoad)) != 0) {
        set_error(model, STRESS_ERR_INVALID_ARG, "Invalid member load index %d", index);
        return -1;
    }
    clear_error(model);
    invalidate_results(model);
    return 0;
}

double stress_snap_zero(double value, int n_dec) {
    if (!isfinite(value)) return value;
    if (n_dec < 0) return (value == 0.0) ? 0.0 : value;
    double thresh = 0.5 * pow(10.0, -(double)n_dec);
    if (fabs(value) <= thresh) return 0.0;
    return value;
}

/* =========================================================================
 * Phase 6: Intermediate Member Forces (SEGMENTS) & Plotting Projections
 * ========================================================================= */

int stress_model_get_segments(const StressModel* model) {
    return model ? model->segments : 0;
}

int stress_model_set_segments(StressModel* model, int num_segments) {
    if (!model || num_segments < 0) {
        set_error(model, STRESS_ERR_INVALID_ARG, "Invalid SEGMENTS count %d", num_segments);
        return -1;
    }
    model->segments = num_segments;
    clear_error(model);
    invalidate_results(model);
    return 0;
}

int stress_member_get_segments(const Member* member) {
    return (member && member->has_segments) ? member->segments : 0;
}

int stress_model_set_member_segments(StressModel* model, int index, int num_segments) {
    if (!model || index < 0 || index >= model->num_members || num_segments < 0) {
        set_error(model, STRESS_ERR_INVALID_ARG, "Invalid member index or SEGMENTS count");
        return -1;
    }
    model->members[index].segments = num_segments;
    model->members[index].has_segments = 1;
    clear_error(model);
    invalidate_results(model);
    return 0;
}

size_t stress_model_get_num_member_segment_stations(const StressModel* model,
                                                    size_t case_idx, int member_index) {
    if (!model || case_idx >= model->num_load_cases ||
        member_index < 0 || member_index >= model->num_members) {
        return 0;
    }
    const LoadCase* lc = &model->load_cases[case_idx];
    if (!lc->member_segments || (size_t)member_index >= lc->num_member_segments) return 0;
    return lc->member_segments[member_index].count;
}

const StressSegmentForce* stress_model_get_member_segment_forces(const StressModel* model,
                                                                 size_t case_idx, int member_index) {
    if (!model || case_idx >= model->num_load_cases ||
        member_index < 0 || member_index >= model->num_members) {
        return NULL;
    }
    const LoadCase* lc = &model->load_cases[case_idx];
    if (!lc->member_segments || (size_t)member_index >= lc->num_member_segments) return NULL;
    return lc->member_segments[member_index].stations;
}

static void hibbard_shell_sort_doubles(double* arr, size_t n) {
    if (!arr || n < 2) return;
    size_t h = 1;
    while (2 * h + 1 <= n) h = 2 * h + 1;
    while (h >= 1) {
        for (size_t i = h; i < n; i++) {
            double v = arr[i];
            size_t j = i;
            while (j >= h && arr[j - h] > v) {
                arr[j] = arr[j - h];
                j -= h;
            }
            arr[j] = v;
        }
        h = (h - 1) / 2;
    }
}

static int push_station(double** arr, size_t* count, size_t* cap, double x) {
    if (*count >= *cap) {
        size_t new_cap = (*cap == 0) ? 16 : (*cap * 2);
        double* tmp = realloc(*arr, new_cap * sizeof(double));
        if (!tmp) return -1;
        *arr = tmp;
        *cap = new_cap;
    }
    (*arr)[(*count)++] = x;
    return 0;
}

static int collect_case_discontinuities(const StressModel* model, size_t case_idx,
                                        int mid, double L,
                                        double** arr, size_t* count, size_t* cap) {
    const LoadCase* lc = &model->load_cases[case_idx];
    if (lc->is_combination) {
        for (int t = 0; t < lc->num_comb_terms; t++) {
            if (lc->comb_terms[t].factor != 0.0 && lc->comb_terms[t].case_idx < model->num_load_cases &&
                lc->comb_terms[t].case_idx != case_idx) {
                if (collect_case_discontinuities(model, lc->comb_terms[t].case_idx,
                                                 mid, L, arr, count, cap) != 0) {
                    return -1;
                }
            }
        }
        return 0;
    }
    for (int j = 0; j < lc->num_member_loads; j++) {
        const MemberLoad* ml = &lc->member_loads[j];
        if (ml->mid != mid) continue;
        char eff_t = ml->type;
        if (ml->type == 'G') {
            eff_t = (ml->dist[0] > 1.5) ? 'C' : ((ml->dist[0] > 0.5) ? 'L' : 'U');
        }
        if (eff_t == 'C' || ml->type == 'M') {
            double x1 = (ml->num_vals <= 1) ? (0.5 * L) : ml->vals[1];
            if (x1 > 0.0 && x1 < L && push_station(arr, count, cap, x1) != 0) return -1;
        } else if (eff_t == 'U') {
            if (ml->num_vals >= 3 && !(ml->vals[1] == 0.0 && ml->vals[2] == 0.0)) {
                double la = ml->vals[1], lb = ml->vals[2];
                if (la > 0.0 && la < L && push_station(arr, count, cap, la) != 0) return -1;
                if (lb > 0.0 && lb < L && push_station(arr, count, cap, lb) != 0) return -1;
            }
        } else if (eff_t == 'L') {
            if (ml->num_vals >= 4 && !(ml->vals[2] == 0.0 && ml->vals[3] == 0.0)) {
                double la = ml->vals[2], lb = ml->vals[3];
                if (la > 0.0 && la < L && push_station(arr, count, cap, la) != 0) return -1;
                if (lb > 0.0 && lb < L && push_station(arr, count, cap, lb) != 0) return -1;
            }
        }
    }
    return 0;
}

static int build_member_stations(const StressModel* model, size_t case_idx, int mid,
                                 double L, int n_seg, double** out_xs, size_t* out_n) {
    double* xs = NULL;
    size_t count = 0, cap = 0;
    for (int k = 0; k <= n_seg; k++) {
        double x = (k == n_seg) ? L : (((double)k / (double)n_seg) * L);
        if (push_station(&xs, &count, &cap, x) != 0) { free(xs); return -1; }
    }
    if (collect_case_discontinuities(model, case_idx, mid, L, &xs, &count, &cap) != 0) {
        free(xs);
        return -1;
    }
    hibbard_shell_sort_doubles(xs, count);
    double tol = 1e-6 * L;
    size_t unique_n = 0;
    for (size_t i = 0; i < count; i++) {
        if (unique_n == 0) {
            xs[unique_n++] = xs[i];
        } else if (xs[i] - xs[unique_n - 1] > tol) {
            xs[unique_n++] = xs[i];
        } else if (i == count - 1) {
            xs[unique_n - 1] = L;
        }
    }
    if (unique_n > 0) {
        xs[0] = 0.0;
        if (unique_n > 1) xs[unique_n - 1] = L;
    }
    *out_xs = xs;
    *out_n = unique_n;
    return 0;
}

static void accum_dist_cut(char axis, double wa, double wb, double la, double lb,
                           double x, double out_f[6]) {
    if (x <= la || lb <= la) return;
    double xt = (x < lb) ? x : lb;
    double dx_s = xt - la;
    double c = lb - la;
    double w_xt = wa + (wb - wa) * (dx_s / c);
    double R_f = 0.5 * (wa + w_xt) * dx_s;
    double m_arm = R_f * (x - la) -
                   (wa * 0.5 * dx_s * dx_s + (w_xt - wa) * dx_s * dx_s / 3.0);
    if (axis == 'X') {
        out_f[0] -= R_f;
    } else if (axis == 'Y') {
        out_f[1] -= R_f;
        out_f[5] += m_arm;
    } else if (axis == 'Z') {
        out_f[2] -= R_f;
        out_f[4] -= m_arm;
    }
}

static void accum_point_force_cut(char axis, double P, double x1, double L,
                                  double x, double out_f[6]) {
    if (x <= x1 + 1e-9 * L) return;
    double arm = x - x1;
    if (axis == 'X') {
        out_f[0] -= P;
    } else if (axis == 'Y') {
        out_f[1] -= P;
        out_f[5] += P * arm;
    } else if (axis == 'Z') {
        out_f[2] -= P;
        out_f[4] -= P * arm;
    }
}

static void eval_primary_case_cut_base(const StressModel* model, size_t case_idx,
                                       int member_index, double L, double R[3][3],
                                       double dx, double dy, double dz,
                                       double f_disp_inv, double f_force_inv,
                                       double x, double out_f[6]) {
    const LoadCase* lc = &model->load_cases[case_idx];
    const Member* m = &model->members[member_index];
    const double* mf = &lc->member_forces_12[(size_t)member_index * 12];
    double f_mom_inv = f_disp_inv * f_force_inv;

    double fx1 = mf[0] * f_force_inv;
    double fy1 = mf[1] * f_force_inv;
    double fz1 = mf[2] * f_force_inv;
    double mx1 = mf[3] * f_mom_inv;
    double my1 = mf[4] * f_mom_inv;
    double mz1 = mf[5] * f_mom_inv;

    out_f[0] = -fx1;
    out_f[1] = -fy1;
    out_f[2] = -fz1;
    out_f[3] = -mx1;
    out_f[4] = -my1 - fz1 * x;
    out_f[5] = -mz1 + fy1 * x;

    for (int j = 0; j < lc->num_member_loads; j++) {
        const MemberLoad* ml = &lc->member_loads[j];
        if (ml->mid != m->id) continue;
        if (ml->type == 'U' || ml->type == 'L') {
            double wa = ml->vals[0];
            double wb = (ml->type == 'U') ? wa : ml->vals[1];
            double la = 0.0, lb = L;
            if (ml->type == 'U' && ml->num_vals >= 3 && !(ml->vals[1] == 0.0 && ml->vals[2] == 0.0)) {
                la = ml->vals[1]; lb = ml->vals[2];
            } else if (ml->type == 'L' && ml->num_vals >= 4 && !(ml->vals[2] == 0.0 && ml->vals[3] == 0.0)) {
                la = ml->vals[2]; lb = ml->vals[3];
            }
            if (!ml->has_angle || ml->axis == 'X') {
                accum_dist_cut(ml->axis, wa, wb, la, lb, x, out_f);
            } else {
                double ang = ml->angle_deg * (STRESS_DOS_PI / 180.0);
                double s = sin(ang), c = cos(ang);
                accum_dist_cut(ml->axis, wa * s, wb * s, la, lb, x, out_f);
                accum_dist_cut('X', wa * c, wb * c, la, lb, x, out_f);
            }
        } else if (ml->type == 'C') {
            double P = ml->vals[0];
            double x1 = (ml->num_vals <= 1) ? (0.5 * L) : ml->vals[1];
            if (!ml->has_angle || ml->axis == 'X') {
                accum_point_force_cut(ml->axis, P, x1, L, x, out_f);
            } else {
                double ang = ml->angle_deg * (STRESS_DOS_PI / 180.0);
                accum_point_force_cut(ml->axis, P * sin(ang), x1, L, x, out_f);
                accum_point_force_cut('X', P * cos(ang), x1, L, x, out_f);
            }
        } else if (ml->type == 'M') {
            double M0 = ml->vals[0];
            double x1 = (ml->num_vals <= 1) ? (0.5 * L) : ml->vals[1];
            if (x > x1 + 1e-9 * L) {
                if (ml->axis == 'X') out_f[3] -= M0;
                else if (ml->axis == 'Y') out_f[4] -= M0;
                else if (ml->axis == 'Z') out_f[5] -= M0;
            }
        } else if (ml->type == 'W') {
            double dens = m->has_density ? m->density : (model->has_density ? model->density : 0.0);
            int ax_idx = (ml->axis == 'X') ? 0 : ((ml->axis == 'Y') ? 1 : 2);
            double qg = -ml->vals[0] * dens * m->ax;
            static const char axes[3] = {'X', 'Y', 'Z'};
            for (int k = 0; k < 3; k++) {
                double ql = R[k][ax_idx] * qg;
                if (fabs(ql) > 0.0) accum_dist_cut(axes[k], ql, ql, 0.0, L, x, out_f);
            }
        } else if (ml->type == 'G') {
            int ax_idx = (ml->axis == 'X') ? 0 : ((ml->axis == 'Y') ? 1 : 2);
            double c_ax = (ax_idx == 0 ? dx : (ax_idx == 1 ? dy : dz)) / L;
            double proj = sqrt(fmax(0.0, 1.0 - c_ax * c_ax));
            char sub_t = (ml->dist[0] > 1.5) ? 'C' : ((ml->dist[0] > 0.5) ? 'L' : 'U');
            static const char axes[3] = {'X', 'Y', 'Z'};
            for (int k = 0; k < 3; k++) {
                double dir = R[k][ax_idx] * proj;
                if (fabs(dir) == 0.0) continue;
                if (sub_t == 'C') {
                    double x1 = (ml->num_vals <= 1) ? (0.5 * L) : ml->vals[1];
                    accum_point_force_cut(axes[k], ml->vals[0] * dir, x1, L, x, out_f);
                } else {
                    double wa = ml->vals[0] * dir;
                    double wb = (sub_t == 'U') ? wa : (ml->vals[1] * dir);
                    double la = 0.0, lb = L;
                    if (sub_t == 'U' && ml->num_vals >= 3 && !(ml->vals[1] == 0.0 && ml->vals[2] == 0.0)) {
                        la = ml->vals[1]; lb = ml->vals[2];
                    } else if (sub_t == 'L' && ml->num_vals >= 4 && !(ml->vals[2] == 0.0 && ml->vals[3] == 0.0)) {
                        la = ml->vals[2]; lb = ml->vals[3];
                    }
                    accum_dist_cut(axes[k], wa, wb, la, lb, x, out_f);
                }
            }
        }
    }
}

static void eval_case_cut_base(const StressModel* model, size_t case_idx,
                               int member_index, double L, double R[3][3],
                               double dx, double dy, double dz,
                               double f_disp_inv, double f_force_inv,
                               double x, double out_f[6]) {
    const LoadCase* lc = &model->load_cases[case_idx];
    if (!lc->is_combination) {
        eval_primary_case_cut_base(model, case_idx, member_index, L, R, dx, dy, dz,
                                   f_disp_inv, f_force_inv, x, out_f);
        return;
    }
    for (int k = 0; k < 6; k++) out_f[k] = 0.0;
    for (int t = 0; t < lc->num_comb_terms; t++) {
        double fac = lc->comb_terms[t].factor;
        size_t src_c = lc->comb_terms[t].case_idx;
        if (src_c >= model->num_load_cases || src_c == case_idx) continue;
        double f_sub[6];
        eval_case_cut_base(model, src_c, member_index, L, R, dx, dy, dz,
                           f_disp_inv, f_force_inv, x, f_sub);
        for (int k = 0; k < 6; k++) out_f[k] += fac * f_sub[k];
    }
}

size_t stress_model_eval_member_segments(const StressModel* model, size_t case_idx,
                                         int member_index, int num_segments,
                                         StressSegmentForce* out_stations,
                                         size_t max_stations) {
    if (!model || case_idx >= model->num_load_cases ||
        member_index < 0 || member_index >= model->num_members || num_segments <= 0) {
        return 0;
    }
    const LoadCase* lc = &model->load_cases[case_idx];
    if (!lc->member_forces_12) return 0;

    const Member* m = &model->members[member_index];
    int idx1 = find_joint_index(model, m->j1_id);
    int idx2 = find_joint_index(model, m->j2_id);
    if (idx1 < 0 || idx2 < 0) return 0;

    double dx = model->joints[idx2].x - model->joints[idx1].x;
    double dy = model->joints[idx2].y - model->joints[idx1].y;
    double dz = model->joints[idx2].z - model->joints[idx1].z;
    double L = sqrt(dx * dx + dy * dy + dz * dz);
    if (L <= 1e-12) return 0;

    double* xs = NULL;
    size_t n_st = 0;
    if (build_member_stations(model, case_idx, m->id, L, num_segments, &xs, &n_st) != 0) {
        return 0;
    }

    if (out_stations && max_stations > 0) {
        double R[3][3];
        build_member_rotation_3d(dx, dy, dz, L, m->beta * (STRESS_DOS_PI / 180.0), R);
        double f_disp = length_unit_factor(model->base_len, model->out_len);
        double f_force = force_unit_factor(model->base_force, model->out_force);
        double f_mom = f_disp * f_force;
        double f_disp_inv = 1.0 / f_disp;
        double f_force_inv = 1.0 / f_force;

        size_t copy_n = (n_st < max_stations) ? n_st : max_stations;
        for (size_t s = 0; s < copy_n; s++) {
            double f_base[6];
            eval_case_cut_base(model, case_idx, member_index, L, R, dx, dy, dz,
                               f_disp_inv, f_force_inv, xs[s], f_base);
            out_stations[s].x = xs[s] * f_disp;
            out_stations[s].forces[0] = f_base[0] * f_force;
            out_stations[s].forces[1] = f_base[1] * f_force;
            out_stations[s].forces[2] = f_base[2] * f_force;
            out_stations[s].forces[3] = f_base[3] * f_mom;
            out_stations[s].forces[4] = f_base[4] * f_mom;
            out_stations[s].forces[5] = f_base[5] * f_mom;
        }
    }
    free(xs);
    return n_st;
}

double stress_model_auto_disp_scale(const StressModel* model, size_t case_idx,
                                    double target_fraction) {
    if (!model || model->num_joints <= 0) return 1.0;
    const double* d6 = stress_model_get_case_displacements_6(model, case_idx);
    if (!d6) return 1.0;
    if (target_fraction <= 0.0 || !isfinite(target_fraction)) target_fraction = 0.10;

    double f_disp = length_unit_factor(model->base_len, model->out_len);
    double min_x = model->joints[0].x * f_disp, max_x = min_x;
    double min_y = model->joints[0].y * f_disp, max_y = min_y;
    double min_z = model->joints[0].z * f_disp, max_z = min_z;
    double max_u = 0.0;
    for (int i = 0; i < model->num_joints; i++) {
        double x = model->joints[i].x * f_disp;
        double y = model->joints[i].y * f_disp;
        double z = model->joints[i].z * f_disp;
        if (x < min_x) min_x = x;
        if (x > max_x) max_x = x;
        if (y < min_y) min_y = y;
        if (y > max_y) max_y = y;
        if (z < min_z) min_z = z;
        if (z > max_z) max_z = z;
        double ux = d6[(size_t)i * 6 + 0];
        double uy = d6[(size_t)i * 6 + 1];
        double uz = d6[(size_t)i * 6 + 2];
        double um = sqrt(ux * ux + uy * uy + uz * uz);
        if (um > max_u) max_u = um;
    }
    double dx = max_x - min_x, dy = max_y - min_y, dz = max_z - min_z;
    double diag = sqrt(dx * dx + dy * dy + dz * dz);
    if (max_u <= 1e-15 || diag <= 1e-15) return 1.0;
    return (target_fraction * diag) / max_u;
}

int stress_model_compute_deformed_coords(const StressModel* model, size_t case_idx,
                                         double disp_scale, double* out_xyz) {
    if (!model || !out_xyz || !isfinite(disp_scale) || model->num_joints <= 0) return -1;
    const double* d6 = stress_model_get_case_displacements_6(model, case_idx);
    if (!d6) return -1;
    double f_disp = length_unit_factor(model->base_len, model->out_len);
    for (int i = 0; i < model->num_joints; i++) {
        out_xyz[(size_t)i * 3 + 0] = model->joints[i].x * f_disp + disp_scale * d6[(size_t)i * 6 + 0];
        out_xyz[(size_t)i * 3 + 1] = model->joints[i].y * f_disp + disp_scale * d6[(size_t)i * 6 + 1];
        out_xyz[(size_t)i * 3 + 2] = model->joints[i].z * f_disp + disp_scale * d6[(size_t)i * 6 + 2];
    }
    return 0;
}

int stress_project_point(StressPlotView view, double x, double y, double z,
                       double* out_u, double* out_v) {
    if (!out_u || !out_v || !isfinite(x) || !isfinite(y) || !isfinite(z)) return -1;
    switch (view) {
        case STRESS_VIEW_OBLIQUE_3D:
            *out_u = x - 0.8660254 * z;
            *out_v = y - 0.5 * z;
            return 0;
        case STRESS_VIEW_XY:
            *out_u = x;
            *out_v = y;
            return 0;
        case STRESS_VIEW_XZ:
            *out_u = x;
            *out_v = -z;
            return 0;
        case STRESS_VIEW_YZ:
            *out_u = -z;
            *out_v = y;
            return 0;
        default:
            return -1;
    }
}

int stress_model_project_joints(const StressModel* model, size_t case_idx,
                                double disp_scale, StressPlotView view, double* out_uv) {
    if (!model || !out_uv || !isfinite(disp_scale) || model->num_joints < 0) return -1;
    double f_disp = length_unit_factor(model->base_len, model->out_len);
    const double* d6 = NULL;
    if (disp_scale != 0.0) {
        d6 = stress_model_get_case_displacements_6(model, case_idx);
        if (!d6) return -1;
    }
    for (int i = 0; i < model->num_joints; i++) {
        double x = model->joints[i].x * f_disp + (d6 ? disp_scale * d6[(size_t)i * 6 + 0] : 0.0);
        double y = model->joints[i].y * f_disp + (d6 ? disp_scale * d6[(size_t)i * 6 + 1] : 0.0);
        double z = model->joints[i].z * f_disp + (d6 ? disp_scale * d6[(size_t)i * 6 + 2] : 0.0);
        if (stress_project_point(view, x, y, z, &out_uv[(size_t)i * 2 + 0],
                                 &out_uv[(size_t)i * 2 + 1]) != 0) {
            return -1;
        }
    }
    return 0;
}

int stress_compute_member_label(double u1, double v1, double u2, double v2,
                                StressMemberLabelPlacement* out) {
    if (!out || !isfinite(u1) || !isfinite(v1) || !isfinite(u2) || !isfinite(v2)) return -1;
    out->mid_u = 0.5 * (u1 + u2);
    out->mid_v = 0.5 * (v1 + v2);
    double du = fabs(u2 - u1);
    double dv = fabs(v2 - v1);
    double theta = (du == 0.0 && dv == 0.0)
                       ? 0.0
                       : ((du == 0.0) ? (0.5 * STRESS_DOS_PI) : atan(dv / du));
    out->angle_deg = theta * (180.0 / STRESS_DOS_PI);
    out->offset_u = sin(theta);
    out->offset_v = cos(theta);
    return 0;
}

int stress_nice_axis_scale(double v_min, double v_max, int num_ticks, StressAxisScale* out) {
    if (!out || !isfinite(v_min) || !isfinite(v_max) || num_ticks <= 0 || v_min > v_max) {
        return -1;
    }
    if (v_max == v_min) {
        double pad = (v_min == 0.0) ? 0.5 : 0.05 * fabs(v_min);
        v_min -= pad;
        v_max += pad;
    }
    static const double mant[7] = {1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 8.0};
    double raw = (v_max - v_min) / (double)num_ticks;
    int k0 = (int)floor(log10(raw));
    for (int k = k0 - 1; k <= k0 + 3; k++) {
        double pow10k = pow(10.0, (double)k);
        for (int m = 0; m < 7; m++) {
            double step = mant[m] * pow10k;
            double q = floor(v_min / step + 1e-12);
            double a_min = step * q;
            if (a_min > v_min) a_min = step * (q - 1.0);
            double a_max = a_min + (double)num_ticks * step;
            if (a_max >= v_max - 1e-12 * step) {
                out->axis_min = a_min;
                out->axis_max = a_max;
                out->step = step;
                out->num_ticks = num_ticks;
                return 0;
            }
        }
    }
    return -1;
}

/* =========================================================================
 * Phase 7: Extended Public C API (Title, Tabulate, Section & Case Inspection)
 * ========================================================================= */

const char* stress_model_get_title(const StressModel* model) {
    return model ? model->title : NULL;
}

int stress_model_set_title(StressModel* model, const char* title) {
    if (!model) return -1;
    if (title) snprintf(model->title, sizeof(model->title), "%.127s", title);
    else model->title[0] = '\0';
    clear_error(model);
    return 0;
}

unsigned int stress_model_get_tabulate_mask(const StressModel* model) {
    return model ? model->tabulate_mask : STRESS_TAB_ALL;
}

int stress_model_set_tabulate_mask(StressModel* model, unsigned int mask) {
    if (!model || (mask & ~STRESS_TAB_ALL) != 0) {
        set_error(model, STRESS_ERR_INVALID_ARG, "Invalid tabulate mask");
        return -1;
    }
    model->tabulate_mask = mask;
    clear_error(model);
    return 0;
}

StressSectionKind stress_member_get_section_kind(const Member* member) {
    return member ? member->section_kind : STRESS_SEC_PRISMATIC;
}

const char* stress_member_get_section_name(const Member* member) {
    return member ? member->section_name : NULL;
}

const double* stress_member_get_section_dims(const Member* member) {
    return member ? member->section_dims : NULL;
}

int stress_model_set_load_case_title(StressModel* model, size_t case_idx, const char* title) {
    if (!model || case_idx >= model->num_load_cases) {
        set_error(model, STRESS_ERR_INVALID_ARG, "Invalid load case index %zu", case_idx);
        return -1;
    }
    if (title) {
        snprintf(model->load_cases[case_idx].title, sizeof(model->load_cases[case_idx].title),
                 "%.63s", title);
    } else {
        model->load_cases[case_idx].title[0] = '\0';
    }
    clear_error(model);
    return 0;
}

int stress_model_delete_load_case(StressModel* model, size_t case_idx) {
    if (!model || model->num_load_cases <= 1 || case_idx >= model->num_load_cases) {
        set_error(model, STRESS_ERR_INVALID_ARG, "Cannot delete load case %zu", case_idx);
        return -1;
    }
    free_load_case(&model->load_cases[case_idx]);
    for (size_t i = case_idx; i + 1 < model->num_load_cases; i++) {
        model->load_cases[i] = model->load_cases[i + 1];
    }
    model->num_load_cases--;
    for (size_t i = 0; i < model->num_load_cases; i++) {
        LoadCase* lc = &model->load_cases[i];
        int keep = 0;
        for (int t = 0; t < lc->num_comb_terms; t++) {
            size_t ref = lc->comb_terms[t].case_idx;
            if (ref == case_idx) continue;
            if (ref > case_idx) lc->comb_terms[t].case_idx = ref - 1;
            lc->comb_terms[keep++] = lc->comb_terms[t];
        }
        lc->num_comb_terms = keep;
    }
    if (model->active_case >= model->num_load_cases) {
        model->active_case = model->num_load_cases - 1;
    } else if (model->active_case > case_idx) {
        model->active_case--;
    }
    clear_error(model);
    invalidate_results(model);
    return 0;
}

int stress_model_get_case_num_joint_loads(const StressModel* model, size_t case_idx) {
    if (!model || case_idx >= model->num_load_cases) return 0;
    return model->load_cases[case_idx].num_joint_loads;
}

const JointLoad* stress_model_get_case_joint_load(const StressModel* model,
                                                   size_t case_idx, int index) {
    if (!model || case_idx >= model->num_load_cases) return NULL;
    const LoadCase* lc = &model->load_cases[case_idx];
    if (index < 0 || index >= lc->num_joint_loads) return NULL;
    return &lc->joint_loads[index];
}

int stress_model_get_case_num_member_loads(const StressModel* model, size_t case_idx) {
    if (!model || case_idx >= model->num_load_cases) return 0;
    return model->load_cases[case_idx].num_member_loads;
}

const MemberLoad* stress_model_get_case_member_load(const StressModel* model,
                                                     size_t case_idx, int index) {
    if (!model || case_idx >= model->num_load_cases) return NULL;
    const LoadCase* lc = &model->load_cases[case_idx];
    if (index < 0 || index >= lc->num_member_loads) return NULL;
    return &lc->member_loads[index];
}

int stress_model_get_case_num_joint_displacements(const StressModel* model, size_t case_idx) {
    if (!model || case_idx >= model->num_load_cases) return 0;
    return model->load_cases[case_idx].num_joint_disps;
}

int stress_model_get_case_joint_displacement(const StressModel* model, size_t case_idx, int index,
                                             int* out_jid, char* out_type, char* out_axis,
                                             double* out_magnitude) {
    if (!model || case_idx >= model->num_load_cases) return -1;
    const LoadCase* lc = &model->load_cases[case_idx];
    if (index < 0 || index >= lc->num_joint_disps) return -1;
    const JointDisp* jd = &lc->joint_disps[index];
    if (out_jid) *out_jid = jd->jid;
    if (out_type) *out_type = jd->type;
    if (out_axis) *out_axis = jd->axis;
    if (out_magnitude) *out_magnitude = jd->magnitude;
    return 0;
}

int stress_model_get_case_num_combination_terms(const StressModel* model, size_t case_idx) {
    if (!model || case_idx >= model->num_load_cases) return 0;
    return model->load_cases[case_idx].num_comb_terms;
}

int stress_model_get_case_combination_term(const StressModel* model, size_t case_idx, int index,
                                           size_t* out_src_case_idx, double* out_factor) {
    if (!model || case_idx >= model->num_load_cases) return -1;
    const LoadCase* lc = &model->load_cases[case_idx];
    if (index < 0 || index >= lc->num_comb_terms) return -1;
    const CombTerm* ct = &lc->comb_terms[index];
    if (out_src_case_idx) *out_src_case_idx = ct->case_idx;
    if (out_factor) *out_factor = ct->factor;
    return 0;
}
