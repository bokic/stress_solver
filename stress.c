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
    int has_E, has_G;
    double E, G;
    char start_releases[16];   // subset of "FXFYFZMXMYMZ"
    char end_releases[16];     // subset of "FXFYFZMXMYMZ"
    unsigned int release_mask; // bits 0..5 start FX..MZ, bits 6..11 end FX..MZ
};

struct JointLoad {
    int jid;
    char type; // 'F' for FORCE, 'M' for MOMENT
    char axis; // 'Z', 'X', 'Y'
    double magnitude;
};

struct MemberLoad {
    int mid;
    char axis;
    char type; // 'U' Uniform, 'C' Concentrated, 'L' Linear
    int num_vals;
    double vals[4];
};

struct StressModel {
    Joint* joints;
    int num_joints;
    int max_joints;

    Member* members;
    int num_members;
    int max_members;

    JointLoad* joint_loads;
    int num_joint_loads;
    int max_joint_loads;

    MemberLoad* member_loads;
    int num_member_loads;
    int max_member_loads;

    double E, G;
    int has_E, has_G;
    char type[32];
    char plane[8];

    double* displacements; // Legacy 3*num_joints (Z, RotX, RotY)
    double* reactions;     // Legacy 3*num_joints (Fz, Mx, My)
    double* member_forces; // Legacy 6*num_members: [Fz1, Mx1, My1, Fz2, Mx2, My2]

    double* displacements_6;  // 6*num_joints: [uX, uY, uZ, rX, rY, rZ]
    double* reactions_6;      // 6*num_joints: [FX, FY, FZ, MX, MY, MZ]
    double* member_forces_12; // 12*num_members: [Fx1,Fy1,Fz1,Mx1,My1,Mz1, Fx2,Fy2,Fz2,Mx2,My2,Mz2]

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

StressModel* stress_create(void) {
    StressModel* model = calloc(1, sizeof(StressModel));
    if (!model) return NULL;
    snprintf(model->plane, sizeof(model->plane), "XY");
    model->max_joints = 100;
    model->joints = calloc((size_t)model->max_joints, sizeof(Joint));
    model->max_members = 200;
    model->members = calloc((size_t)model->max_members, sizeof(Member));
    model->max_joint_loads = 100;
    model->joint_loads = calloc((size_t)model->max_joint_loads, sizeof(JointLoad));
    model->max_member_loads = 200;
    model->member_loads = calloc((size_t)model->max_member_loads, sizeof(MemberLoad));
    if (!model->joints || !model->members || !model->joint_loads || !model->member_loads) {
        stress_free(model);
        return NULL;
    }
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
    while (*s && isspace((unsigned char)*s)) s++;
    if (*s == '\0') {
        *p = s;
        return 0;
    }
    size_t len = 0;
    while (*s && !isspace((unsigned char)*s)) {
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
    free(model->displacements);
    model->displacements = NULL;
    free(model->reactions);
    model->reactions = NULL;
    free(model->member_forces);
    model->member_forces = NULL;
    free(model->displacements_6);
    model->displacements_6 = NULL;
    free(model->reactions_6);
    model->reactions_6 = NULL;
    free(model->member_forces_12);
    model->member_forces_12 = NULL;
    model->num_equations = 0;
    model->half_bandwidth = 0;
    model->banded_size = 0;
}

static void reset_model(StressModel* model) {
    if (!model) return;
    invalidate_results(model);
    model->num_joints = 0;
    model->num_members = 0;
    model->num_joint_loads = 0;
    model->num_member_loads = 0;
    model->E = 0.0;
    model->G = 0.0;
    model->has_E = 0;
    model->has_G = 0;
    model->type[0] = '\0';
    snprintf(model->plane, sizeof(model->plane), "XY");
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
    int has_ax, has_ay, has_az;
    int has_ix, has_iy, has_iz;
    int has_beta;
    double ax, ay, az;
    double ix, iy, iz;
    double beta;
} PropRule;

typedef struct {
    int start, end;
    int rel[6];
    int has_spring[6];
    double spring[6];
} ReleaseRule;

typedef struct {
    int start, end;
    int has_thru;
    MemberLoad ml;
} MloadRule;

typedef struct {
    int start, end;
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
    double E;
    double G;
    double nu;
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

    int rc = 0;
    int rstat;
    while ((rstat = read_line_dyn(src, &line, &line_cap)) > 0) {
        line_no++;
        trim(line);
        if (line[0] == 0 || line[0] == '*') continue;

        const char* scan = line;
        char t1[64] = "", t2[64] = "";
        next_token(&scan, t1, sizeof(t1));
        const char* after_t1 = scan;
        next_token(&scan, t2, sizeof(t2));

        if (ci_eq(t1, "SOLVE") || ci_prefix4(t1, "FINI")) break;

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
        if (ci_prefix4(t1, "JOIN") && ci_prefix4(t2, "COOR")) { snprintf(section, sizeof(section), "COOR"); continue; }
        if (ci_prefix4(t1, "MEMB") && ci_prefix4(t2, "INCI")) { snprintf(section, sizeof(section), "INCI"); continue; }
        if (ci_prefix4(t1, "MEMB") && ci_prefix4(t2, "PROP")) { snprintf(section, sizeof(section), "PROP"); continue; }
        if (ci_prefix4(t1, "MEMB") && ci_prefix4(t2, "RELE")) { snprintf(section, sizeof(section), "MRELE"); continue; }
        if (ci_prefix4(t1, "JOIN") && ci_prefix4(t2, "RELE")) { snprintf(section, sizeof(section), "RELE"); continue; }
        if ((ci_prefix4(t1, "JOIN") || ci_prefix4(t1, "SUPP")) && ci_prefix4(t2, "SPRI")) {
            snprintf(section, sizeof(section), "SPRI"); continue;
        }
        if (ci_prefix4(t1, "JOIN") && ci_prefix4(t2, "LOAD")) { snprintf(section, sizeof(section), "JLOAD"); continue; }
        if (ci_prefix4(t1, "MEMB") && ci_prefix4(t2, "LOAD")) { snprintf(section, sizeof(section), "MLOAD"); continue; }
        if (ci_prefix4(t1, "STRU") || ci_prefix4(t1, "LOAD") ||
            ci_prefix4(t1, "TABU") || ci_prefix4(t1, "PRIN")) {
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

        // Skip non-numeric lines in sections (like header commands)
        if (!isdigit((unsigned char)line[0])) continue;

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
            if (next_token(&p, t_id, sizeof(t_id)) &&
                next_token(&p, t_j1, sizeof(t_j1)) &&
                next_token(&p, t_j2, sizeof(t_j2))) {
                char* ep = NULL;
                long mid_l = strtol(t_id, &ep, 10);
                if (ep == t_id || *ep != '\0') continue;
                long j1_l = strtol(t_j1, &ep, 10);
                if (ep == t_j1 || *ep != '\0') continue;
                long j2_l = strtol(t_j2, &ep, 10);
                if (ep == t_j2 || *ep != '\0') continue;
                Member m = {0};
                m.id = (int)mid_l;
                m.j1_id = (int)j1_l;
                m.j2_id = (int)j2_l;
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
                        m.beta = bv;
                    }
                }
                if (rc != 0) break;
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
        } else if (strcmp(section, "PROP") == 0) {
            const char* p = line;
            char tok[64];
            if (!next_token(&p, tok, sizeof(tok))) continue;
            char* ep = NULL;
            long s_id = strtol(tok, &ep, 10);
            if (ep == tok || *ep != '\0') continue;
            PropRule pr = {0};
            pr.start = (int)s_id;
            pr.end = pr.start;
            while (next_token(&p, tok, sizeof(tok))) {
                if (ci_eq(tok, "THRU")) {
                    char end_tok[64];
                    if (!next_token(&p, end_tok, sizeof(end_tok))) {
                        set_error(model, STRESS_ERR_SYNTAX,
                                  "Missing end ID after THRU on line %d", line_no);
                        rc = -1; break;
                    }
                    long e_id = strtol(end_tok, &ep, 10);
                    if (ep == end_tok || *ep != '\0') {
                        set_error(model, STRESS_ERR_SYNTAX,
                                  "Invalid THRU end ID on line %d", line_no);
                        rc = -1; break;
                    }
                    pr.end = (int)e_id;
                } else if (ci_eq(tok, "AX")) {
                    char v_tok[64];
                    if (next_token(&p, v_tok, sizeof(v_tok))) {
                        pr.ax = strtod(v_tok, &ep);
                        if (ep != v_tok && *ep == '\0') pr.has_ax = 1;
                    }
                } else if (ci_eq(tok, "AY")) {
                    char v_tok[64];
                    if (next_token(&p, v_tok, sizeof(v_tok))) {
                        pr.ay = strtod(v_tok, &ep);
                        if (ep != v_tok && *ep == '\0') pr.has_ay = 1;
                    }
                } else if (ci_eq(tok, "AZ")) {
                    char v_tok[64];
                    if (next_token(&p, v_tok, sizeof(v_tok))) {
                        pr.az = strtod(v_tok, &ep);
                        if (ep != v_tok && *ep == '\0') pr.has_az = 1;
                    }
                } else if (ci_eq(tok, "IX")) {
                    char v_tok[64];
                    if (next_token(&p, v_tok, sizeof(v_tok))) {
                        pr.ix = strtod(v_tok, &ep);
                        if (ep != v_tok && *ep == '\0') pr.has_ix = 1;
                    }
                } else if (ci_eq(tok, "IY")) {
                    char v_tok[64];
                    if (next_token(&p, v_tok, sizeof(v_tok))) {
                        pr.iy = strtod(v_tok, &ep);
                        if (ep != v_tok && *ep == '\0') pr.has_iy = 1;
                    }
                } else if (ci_eq(tok, "IZ")) {
                    char v_tok[64];
                    if (next_token(&p, v_tok, sizeof(v_tok))) {
                        pr.iz = strtod(v_tok, &ep);
                        if (ep != v_tok && *ep == '\0') pr.has_iz = 1;
                    }
                } else if (ci_eq(tok, "BETA")) {
                    char v_tok[64];
                    if (next_token(&p, v_tok, sizeof(v_tok))) {
                        pr.beta = strtod(v_tok, &ep);
                        if (ep != v_tok && *ep == '\0') pr.has_beta = 1;
                    }
                }
            }
            if (rc != 0) break;
            if (ensure_capacity((void**)&prop_rules, &max_prop_rules,
                                num_prop_rules, sizeof(PropRule)) != 0) {
                set_error(model, STRESS_ERR_NOMEM, "Out of memory allocating property rules");
                rc = -1; break;
            }
            prop_rules[num_prop_rules++] = pr;
        } else if (strcmp(section, "RELE") == 0 || strcmp(section, "SPRI") == 0) {
            int is_spring_sec = (strcmp(section, "SPRI") == 0);
            const char* p = line;
            char tok[64];
            if (!next_token(&p, tok, sizeof(tok))) continue;
            char* ep = NULL;
            long s_id = strtol(tok, &ep, 10);
            if (ep == tok || *ep != '\0') continue;
            ReleaseRule rr = {0};
            rr.start = (int)s_id;
            rr.end = rr.start;
            char mode = '\0'; // 'F' or 'M'
            while (next_token(&p, tok, sizeof(tok))) {
                int sp_comp = -1;
                if (ci_eq(tok, "THRU")) {
                    char end_tok[64];
                    if (!next_token(&p, end_tok, sizeof(end_tok))) {
                        set_error(model, STRESS_ERR_SYNTAX,
                                  "Missing end ID after THRU on line %d", line_no);
                        rc = -1; break;
                    }
                    long e_id = strtol(end_tok, &ep, 10);
                    if (ep == end_tok || *ep != '\0') {
                        set_error(model, STRESS_ERR_SYNTAX,
                                  "Invalid THRU end ID on line %d", line_no);
                        rc = -1; break;
                    }
                    rr.end = (int)e_id;
                } else if (ci_prefix4(tok, "FORC")) {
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
            char id_tok[64], kind_tok[64], axis_tok[64], mag_tok[64];
            if (!next_token(&p, id_tok, sizeof(id_tok)) ||
                !next_token(&p, kind_tok, sizeof(kind_tok)) ||
                !next_token(&p, axis_tok, sizeof(axis_tok)) ||
                !next_token(&p, mag_tok, sizeof(mag_tok))) {
                continue;
            }
            char* ep = NULL;
            long jid = strtol(id_tok, &ep, 10);
            if (ep == id_tok || *ep != '\0') continue;
            JointLoad jl = {0};
            jl.jid = (int)jid;
            if (ci_prefix4(kind_tok, "FORC")) jl.type = 'F';
            else if (ci_prefix4(kind_tok, "MOME")) jl.type = 'M';
            else continue;
            if (axis_tok[1] != '\0') continue;
            jl.axis = (char)toupper((unsigned char)axis_tok[0]);
            jl.magnitude = strtod(mag_tok, &ep);
            if (ep == mag_tok || *ep != '\0') continue;
            if (ensure_capacity((void**)&model->joint_loads, &model->max_joint_loads,
                                model->num_joint_loads, sizeof(JointLoad)) != 0) {
                set_error(model, STRESS_ERR_NOMEM, "Out of memory allocating joint loads");
                rc = -1; break;
            }
            model->joint_loads[model->num_joint_loads++] = jl;
        } else if (strcmp(section, "MLOAD") == 0) {
            const char* p = line;
            char tok[64];
            if (!next_token(&p, tok, sizeof(tok))) continue;
            char* ep = NULL;
            long s_id = strtol(tok, &ep, 10);
            if (ep == tok || *ep != '\0') continue;
            MloadRule mr = {0};
            mr.start = (int)s_id;
            mr.end = mr.start;

            if (!next_token(&p, tok, sizeof(tok))) continue;
            if (ci_eq(tok, "THRU")) {
                mr.has_thru = 1;
                if (!next_token(&p, tok, sizeof(tok))) {
                    set_error(model, STRESS_ERR_SYNTAX,
                              "Missing end ID after THRU on line %d", line_no);
                    rc = -1; break;
                }
                long e_id = strtol(tok, &ep, 10);
                if (ep == tok || *ep != '\0') {
                    set_error(model, STRESS_ERR_SYNTAX,
                              "Invalid THRU end ID on line %d", line_no);
                    rc = -1; break;
                }
                mr.end = (int)e_id;
                if (!next_token(&p, tok, sizeof(tok))) continue;
            }
            if (mr.start > mr.end) {
                set_error(model, STRESS_ERR_SYNTAX,
                          "Invalid THRU range %d..%d on line %d", mr.start, mr.end, line_no);
                rc = -1; break;
            }

            if (!ci_prefix4(tok, "FORC")) continue;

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

            while (*p) {
                while (*p && isspace((unsigned char)*p)) p++;
                if (!*p) break;
                if (mr.ml.num_vals >= 4) {
                    set_error(model, STRESS_ERR_SYNTAX,
                              "Too many member load values on line %d", line_no);
                    rc = -1; break;
                }
                char* endptr = NULL;
                double val = strtod(p, &endptr);
                if (endptr == p || (*endptr != '\0' && !isspace((unsigned char)*endptr))) {
                    set_error(model, STRESS_ERR_SYNTAX,
                              "Invalid numeric value in member load on line %d", line_no);
                    rc = -1; break;
                }
                mr.ml.vals[mr.ml.num_vals++] = val;
                p = endptr;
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

            if (ensure_capacity((void**)&mload_rules, &max_mload_rules,
                                num_mload_rules, sizeof(MloadRule)) != 0) {
                set_error(model, STRESS_ERR_NOMEM, "Out of memory allocating member load rules");
                rc = -1; break;
            }
            mload_rules[num_mload_rules++] = mr;
        } else if (strcmp(section, "MRELE") == 0) {
            const char* p = line;
            char tok[64];
            if (!next_token(&p, tok, sizeof(tok))) continue;
            int s_id = 0;
            if (parse_id_token(tok, &s_id) != 0) continue;
            MembReleaseRule mrr = {0};
            mrr.start = s_id;
            mrr.end = s_id;
            int end_target = 0; /* 1 = START, 2 = END, 3 = BOTH */
            char mode = '\0';   /* 'F' or 'M' */
            while (next_token(&p, tok, sizeof(tok))) {
                if (ci_eq(tok, "THRU")) {
                    char end_tok[64];
                    if (!next_token(&p, end_tok, sizeof(end_tok))) {
                        set_error(model, STRESS_ERR_SYNTAX,
                                  "Missing end ID after THRU on line %d", line_no);
                        rc = -1; break;
                    }
                    int e_id = 0;
                    if (parse_id_token(end_tok, &e_id) != 0 || mrr.start > e_id) {
                        set_error(model, STRESS_ERR_SYNTAX,
                                  "Invalid THRU end ID on line %d", line_no);
                        rc = -1; break;
                    }
                    mrr.end = e_id;
                } else if (ci_prefix4(tok, "STAR")) {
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
                if (model->members[i].id >= pr.start && model->members[i].id <= pr.end) {
                    if (pr.has_ax) model->members[i].ax = pr.ax;
                    if (pr.has_ay) model->members[i].ay = pr.ay;
                    if (pr.has_az) model->members[i].az = pr.az;
                    if (pr.has_ix) model->members[i].ix = pr.ix;
                    if (pr.has_iy) model->members[i].iy = pr.iy;
                    if (pr.has_iz) model->members[i].iz = pr.iz;
                    if (pr.has_beta) model->members[i].beta = pr.beta;
                }
            }
        }
        for (int r = 0; r < num_rele_rules; r++) {
            ReleaseRule rr = rele_rules[r];
            for (int i = 0; i < model->num_joints; i++) {
                if (model->joints[i].id >= rr.start && model->joints[i].id <= rr.end) {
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
                if (model->members[i].id >= mrr.start && model->members[i].id <= mrr.end) {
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
            if (!mr.has_thru) {
                mr.ml.mid = mr.start;
                if (ensure_capacity((void**)&model->member_loads, &model->max_member_loads,
                                    model->num_member_loads, sizeof(MemberLoad)) != 0) {
                    set_error(model, STRESS_ERR_NOMEM, "Out of memory allocating member loads");
                    rc = -1; break;
                }
                model->member_loads[model->num_member_loads++] = mr.ml;
            } else {
                int matched = 0;
                for (int i = 0; i < model->num_members; i++) {
                    int m_id = model->members[i].id;
                    if (m_id >= mr.start && m_id <= mr.end) {
                        mr.ml.mid = m_id;
                        if (ensure_capacity((void**)&model->member_loads, &model->max_member_loads,
                                            model->num_member_loads, sizeof(MemberLoad)) != 0) {
                            set_error(model, STRESS_ERR_NOMEM,
                                      "Out of memory allocating member loads");
                            rc = -1; break;
                        }
                        model->member_loads[model->num_member_loads++] = mr.ml;
                        matched = 1;
                    }
                }
                if (rc != 0) break;
                if (!matched) {
                    mr.ml.mid = mr.start;
                    if (ensure_capacity((void**)&model->member_loads, &model->max_member_loads,
                                        model->num_member_loads, sizeof(MemberLoad)) != 0) {
                        set_error(model, STRESS_ERR_NOMEM, "Out of memory allocating member loads");
                        rc = -1; break;
                    }
                    model->member_loads[model->num_member_loads++] = mr.ml;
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

static int compute_member_load_fef_12(const MemberLoad* ml, double L, double fef_l[12]) {
    for (int i = 0; i < 12; i++) fef_l[i] = 0.0;
    if (ml->axis != 'X' && ml->axis != 'Y' && ml->axis != 'Z') return -1;

    if (ml->type == 'U' || ml->type == 'L') {
        double wa = 0.0, wb = 0.0, la = 0.0, lb = L;
        if (ml->type == 'U') {
            wa = ml->vals[0];
            wb = wa;
            if (ml->num_vals >= 3 && !(ml->vals[1] == 0.0 && ml->vals[2] == 0.0)) {
                la = ml->vals[1];
                lb = ml->vals[2];
            }
        } else {
            wa = ml->vals[0];
            wb = ml->vals[1];
            if (ml->num_vals >= 4 && !(ml->vals[2] == 0.0 && ml->vals[3] == 0.0)) {
                la = ml->vals[2];
                lb = ml->vals[3];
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
        if (ml->axis == 'X') {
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
            if (ml->axis == 'Z') {
                fef_l[2] = V1; fef_l[4] = M1;
                fef_l[8] = V2; fef_l[10] = M2;
            } else {
                fef_l[1] = V1; fef_l[5] = -M1;
                fef_l[7] = V2; fef_l[11] = -M2;
            }
        }
    } else if (ml->type == 'C') {
        double P = ml->vals[0];
        double x1 = (ml->num_vals == 1) ? (0.5 * L) : ml->vals[1];
        if (!isfinite(P) || !isfinite(x1) || x1 < 0.0 || x1 > L) {
            return -1;
        }
        double d = L - x1;
        if (ml->axis == 'X') {
            fef_l[0] = -P * d / L;
            fef_l[6] = -P * x1 / L;
        } else {
            double a = 0.5 * P * d * d;
            double b = (P * d * d * d) / 6.0;
            double V1 = 0.0, M1 = 0.0;
            cantilever_v1_m1(a, b, L, &V1, &M1);
            double V2 = -P - V1;
            double M2 = -P * d - V1 * L - M1;
            if (ml->axis == 'Z') {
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
    if (num_free == 0) {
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
    size_t* eq_to_dof = malloc(num_free * sizeof(size_t));
    if (!joint_order || !dof_map || !eq_to_dof) {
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

    size_t half_bw = max_diff + 1;
    if (half_bw > num_free) half_bw = num_free;
    if (num_free > SIZE_MAX / half_bw) {
        set_error(model, STRESS_ERR_NOMEM, "Banded system too large");
        free(m_idx1); free(m_idx2); free(joint_order); free(dof_map); free(eq_to_dof);
        return -1;
    }
    size_t packed_size = num_free * half_bw - (half_bw * (half_bw - 1)) / 2;

    double* U_packed = calloc(packed_size, sizeof(double));
    double* scale = malloc(num_free * sizeof(double));
    double* F = calloc(dofs, sizeof(double));
    double* F_sub = calloc(num_free, sizeof(double));
    double* U_sub = calloc(num_free, sizeof(double));
    if (!U_packed || !scale || !F || !F_sub || !U_sub) {
        set_error(model, STRESS_ERR_NOMEM, "Out of memory allocating banded system");
        free(m_idx1); free(m_idx2); free(joint_order); free(dof_map); free(eq_to_dof);
        free(U_packed); free(scale); free(F); free(F_sub); free(U_sub);
        return -1;
    }

    const double deg_to_rad = 3.14159265358979323846 / 180.0;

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

    // Joint loads
    for (int i = 0; i < model->num_joint_loads; i++) {
        int idx = find_joint_index(model, model->joint_loads[i].jid);
        if (idx < 0) {
            set_error(model, STRESS_ERR_MISSING_REF,
                      "Joint load references missing joint %d", model->joint_loads[i].jid);
            free(m_idx1); free(m_idx2); free(joint_order); free(dof_map); free(eq_to_dof);
            free(U_packed); free(scale); free(F); free(F_sub); free(U_sub);
            return -1;
        }
        char type = model->joint_loads[i].type;
        char axis = model->joint_loads[i].axis;
        int comp = dof_index_from_kind_axis(type, axis);
        if (comp < 0 || !active_dof[comp]) {
            set_error(model, STRESS_ERR_LOAD,
                      "Unsupported joint load (%c, %c) for structure type", type, axis);
            free(m_idx1); free(m_idx2); free(joint_order); free(dof_map); free(eq_to_dof);
            free(U_packed); free(scale); free(F); free(F_sub); free(U_sub);
            return -1;
        }
        F[(size_t)idx * 6 + (size_t)comp] += model->joint_loads[i].magnitude;
    }

    // Member loads (with static condensation for member end releases)
    for (int i = 0; i < model->num_member_loads; i++) {
        MemberLoad ml = model->member_loads[i];
        int midx = find_member_index(model, ml.mid);
        if (midx < 0) {
            set_error(model, STRESS_ERR_MISSING_REF,
                      "Member load references missing member %d", ml.mid);
            free(m_idx1); free(m_idx2); free(joint_order); free(dof_map); free(eq_to_dof);
            free(U_packed); free(scale); free(F); free(F_sub); free(U_sub);
            return -1;
        }
        if (stype == STYPE_PLANE_GRID && cplane == CPLANE_XY && ml.axis != 'Z') {
            set_error(model, STRESS_ERR_LOAD,
                      "Unsupported member load axis '%c' on member %d", ml.axis, ml.mid);
            free(m_idx1); free(m_idx2); free(joint_order); free(dof_map); free(eq_to_dof);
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
        double fef_l[12];
        if (compute_member_load_fef_12(&ml, L, fef_l) != 0) {
            set_error(model, STRESS_ERR_LOAD,
                      "Invalid member load parameters on member %d", ml.mid);
            free(m_idx1); free(m_idx2); free(joint_order); free(dof_map); free(eq_to_dof);
            free(U_packed); free(scale); free(F); free(F_sub); free(U_sub);
            return -1;
        }
        if (m->release_mask != 0U) {
            double kl_raw[12][12];
            build_member_local_stiffness_12(m->E, m->G, m->ax, m->ay, m->az,
                                            m->ix, m->iy, m->iz, L, is_truss, kl_raw);
            if (condense_member_fef_12(kl_raw, m->release_mask, fef_l) != 0) {
                set_error(model, STRESS_ERR_SINGULAR,
                          "Unstable member release on member %d", m->id);
                free(m_idx1); free(m_idx2); free(joint_order); free(dof_map); free(eq_to_dof);
                free(U_packed); free(scale); free(F); free(F_sub); free(U_sub);
                return -1;
            }
        }
        double R[3][3];
        build_member_rotation_3d(dx, dy, dz, L, m->beta * deg_to_rad, R);
        for (int k = 0; k < 3; k++) {
            for (int d = 0; d < 3; d++) {
                F[(size_t)idx1 * 6 + (size_t)d]     -= R[k][d] * fef_l[k];
                F[(size_t)idx1 * 6 + 3 + (size_t)d] -= R[k][d] * fef_l[3 + k];
                F[(size_t)idx2 * 6 + (size_t)d]     -= R[k][d] * fef_l[6 + k];
                F[(size_t)idx2 * 6 + 3 + (size_t)d] -= R[k][d] * fef_l[9 + k];
            }
        }
    }

    for (size_t d = 0; d < dofs; d++) {
        if (dof_map[d] != SIZE_MAX) F_sub[dof_map[d]] = F[d];
    }

    size_t fail_eq = 0;
    if (factor_banded_cholesky_upper(U_packed, scale, num_free, half_bw, &fail_eq) != 0) {
        size_t bad_dof = eq_to_dof[fail_eq];
        int bad_jid = model->joints[bad_dof / 6].id;
        set_error(model, STRESS_ERR_SINGULAR,
                  "Stiffness matrix is singular or unstable at joint %d (%s)",
                  bad_jid, dof_names[bad_dof % 6]);
        free(m_idx1); free(m_idx2); free(joint_order); free(dof_map); free(eq_to_dof);
        free(U_packed); free(scale); free(F); free(F_sub); free(U_sub);
        return -1;
    }
    if (solve_banded_cholesky_upper(U_packed, scale, num_free, half_bw, F_sub, U_sub) != 0) {
        set_error(model, STRESS_ERR_SINGULAR, "Stiffness matrix is singular or ill-conditioned");
        free(m_idx1); free(m_idx2); free(joint_order); free(dof_map); free(eq_to_dof);
        free(U_packed); free(scale); free(F); free(F_sub); free(U_sub);
        return -1;
    }

    model->num_equations = num_free;
    model->half_bandwidth = half_bw;
    model->banded_size = packed_size;

    model->displacements_6 = calloc(dofs, sizeof(double));
    model->reactions_6 = calloc(dofs, sizeof(double));
    model->displacements = calloc((size_t)n * 3, sizeof(double));
    model->reactions = calloc((size_t)n * 3, sizeof(double));
    if (!model->displacements_6 || !model->reactions_6 ||
        !model->displacements || !model->reactions) {
        invalidate_results(model);
        set_error(model, STRESS_ERR_NOMEM, "Out of memory allocating results");
        free(m_idx1); free(m_idx2); free(joint_order); free(dof_map); free(eq_to_dof);
        free(U_packed); free(scale); free(F); free(F_sub); free(U_sub);
        return -1;
    }
    for (size_t d = 0; d < dofs; d++) {
        if (dof_map[d] != SIZE_MAX) model->displacements_6[d] = U_sub[dof_map[d]];
    }

    // Subtract joint loads first so element-by-element sum of T^T * f_l gives exact reactions
    for (int i = 0; i < model->num_joint_loads; i++) {
        int idx = find_joint_index(model, model->joint_loads[i].jid);
        int comp = dof_index_from_kind_axis(model->joint_loads[i].type,
                                            model->joint_loads[i].axis);
        model->reactions_6[(size_t)idx * 6 + (size_t)comp] -= model->joint_loads[i].magnitude;
    }

    if (nm > 0) {
        if ((size_t)nm > SIZE_MAX / 12) {
            invalidate_results(model);
            set_error(model, STRESS_ERR_NOMEM, "Too many members");
            free(m_idx1); free(m_idx2); free(joint_order); free(dof_map); free(eq_to_dof);
            free(U_packed); free(scale); free(F); free(F_sub); free(U_sub);
            return -1;
        }
        model->member_forces_12 = calloc((size_t)nm * 12, sizeof(double));
        model->member_forces = calloc((size_t)nm * 6, sizeof(double));
        if (!model->member_forces_12 || !model->member_forces) {
            invalidate_results(model);
            set_error(model, STRESS_ERR_NOMEM, "Out of memory allocating member forces");
            free(m_idx1); free(m_idx2); free(joint_order); free(dof_map); free(eq_to_dof);
            free(U_packed); free(scale); free(F); free(F_sub); free(U_sub);
            return -1;
        }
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

            double kl_raw[12][12];
            double kl[12][12];
            build_member_local_stiffness_12(m.E, m.G, m.ax, m.ay, m.az,
                                            m.ix, m.iy, m.iz, L, is_truss, kl_raw);
            memcpy(kl, kl_raw, sizeof(kl));
            if (m.release_mask != 0U) {
                condense_member_stiffness_12(kl, m.release_mask);
            }

            double R[3][3];
            build_member_rotation_3d(dx, dy, dz, L, m.beta * deg_to_rad, R);
            const double* u1 = &model->displacements_6[(size_t)idx1 * 6];
            const double* u2 = &model->displacements_6[(size_t)idx2 * 6];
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
                double sum = 0.0;
                for (int col = 0; col < 12; col++) sum += kl[r][col] * u_l[col];
                f_l[r] = sum;
            }
            for (int j = 0; j < model->num_member_loads; j++) {
                if (model->member_loads[j].mid == m.id) {
                    double fef_l[12];
                    if (compute_member_load_fef_12(&model->member_loads[j], L, fef_l) == 0) {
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
            for (int k = 0; k < 12; k++) {
                model->member_forces_12[(size_t)i * 12 + (size_t)k] = f_l[k];
            }
            /* Legacy 6-element slice: [Fz1, Mx1, My1, Fz2, Mx2, My2] */
            model->member_forces[(size_t)i * 6 + 0] = f_l[2];
            model->member_forces[(size_t)i * 6 + 1] = f_l[3];
            model->member_forces[(size_t)i * 6 + 2] = f_l[4];
            model->member_forces[(size_t)i * 6 + 3] = f_l[8];
            model->member_forces[(size_t)i * 6 + 4] = f_l[9];
            model->member_forces[(size_t)i * 6 + 5] = f_l[10];

            for (int d = 0; d < 3; d++) {
                for (int k = 0; k < 3; k++) {
                    model->reactions_6[(size_t)idx1 * 6 + (size_t)d]     += R[k][d] * f_l[k];
                    model->reactions_6[(size_t)idx1 * 6 + 3 + (size_t)d] += R[k][d] * f_l[3 + k];
                    model->reactions_6[(size_t)idx2 * 6 + (size_t)d]     += R[k][d] * f_l[6 + k];
                    model->reactions_6[(size_t)idx2 * 6 + 3 + (size_t)d] += R[k][d] * f_l[9 + k];
                }
            }
        }
    }

    for (int i = 0; i < n; i++) {
        const Joint* j = &model->joints[i];
        for (int c = 0; c < 6; c++) {
            size_t d = (size_t)i * 6 + (size_t)c;
            if (dof_map[d] != SIZE_MAX && j->springs[c] == 0.0) {
                model->reactions_6[d] = 0.0;
            }
        }
        /* Legacy 3-DOF slices: [Z, RotX, RotY] and [FZ, MX, MY] */
        model->displacements[(size_t)i * 3 + 0] = model->displacements_6[(size_t)i * 6 + 2];
        model->displacements[(size_t)i * 3 + 1] = model->displacements_6[(size_t)i * 6 + 3];
        model->displacements[(size_t)i * 3 + 2] = model->displacements_6[(size_t)i * 6 + 4];
        model->reactions[(size_t)i * 3 + 0] = model->reactions_6[(size_t)i * 6 + 2];
        model->reactions[(size_t)i * 3 + 1] = model->reactions_6[(size_t)i * 6 + 3];
        model->reactions[(size_t)i * 3 + 2] = model->reactions_6[(size_t)i * 6 + 4];
    }

    free(m_idx1); free(m_idx2); free(joint_order); free(dof_map); free(eq_to_dof);
    free(U_packed); free(scale); free(F); free(F_sub); free(U_sub);
    return 0;
}

void stress_free(StressModel* model) {
    if (!model) return;
    invalidate_results(model);
    free(model->joints);
    free(model->members);
    free(model->joint_loads);
    free(model->member_loads);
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
    if (!model || index < 0 || index >= model->num_joint_loads) return NULL;
    return &model->joint_loads[index];
}
int stress_model_get_num_joint_loads(const StressModel* model) { return model ? model->num_joint_loads : 0; }
int stress_model_get_max_joint_loads(const StressModel* model) { return model ? model->max_joint_loads : 0; }

const MemberLoad* stress_model_get_member_load(const StressModel* model, int index) {
    if (!model || index < 0 || index >= model->num_member_loads) return NULL;
    return &model->member_loads[index];
}
int stress_model_get_num_member_loads(const StressModel* model) { return model ? model->num_member_loads : 0; }
int stress_model_get_max_member_loads(const StressModel* model) { return model ? model->max_member_loads : 0; }

double stress_model_get_E(const StressModel* model) { return model ? model->E : 0.0; }
double stress_model_get_G(const StressModel* model) { return model ? model->G : 0.0; }
const char* stress_model_get_type(const StressModel* model) { return model ? model->type : NULL; }
const char* stress_model_get_plane(const StressModel* model) { return model ? model->plane : NULL; }

const double* stress_model_get_displacements(const StressModel* model) {
    return model ? model->displacements : NULL;
}
const double* stress_model_get_reactions(const StressModel* model) {
    return model ? model->reactions : NULL;
}
const double* stress_model_get_member_forces(const StressModel* model) {
    return model ? model->member_forces : NULL;
}
const double* stress_model_get_displacements_6(const StressModel* model) {
    return model ? model->displacements_6 : NULL;
}
const double* stress_model_get_reactions_6(const StressModel* model) {
    return model ? model->reactions_6 : NULL;
}
const double* stress_model_get_member_forces_12(const StressModel* model) {
    return model ? model->member_forces_12 : NULL;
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
    model->E = E;
    model->has_E = 1;
    for (int i = 0; i < model->num_members; i++) {
        model->members[i].has_E = 0;
        model->members[i].E = E;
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
    model->G = G;
    model->has_G = 1;
    for (int i = 0; i < model->num_members; i++) {
        model->members[i].has_G = 0;
        model->members[i].G = G;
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
    Joint j = make_joint_3d(id, x, y, z, is_support, rel_norm);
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
    Joint j = make_joint_3d(id, x, y, z, is_support, rel_norm);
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
    memcpy(model->joints[index].springs, springs, sizeof(model->joints[index].springs));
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
    Member m = make_member_3d(id, j1_id, j2_id, ax, ay, az, ix, iy, iz,
                              beta_deg, model->E, model->G);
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
    Member m = make_member_3d(id, j1_id, j2_id, ax, ay, az, ix, iy, iz,
                              beta_deg, prev.E, prev.G);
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
    model->members[index].beta = beta_deg;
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
    model->members[index].E = E;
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
    model->members[index].G = G;
    model->members[index].has_G = 1;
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

int stress_model_add_joint_load(StressModel* model, int jid, char axis, double magnitude) {
    if (!model) return -1;
    return stress_model_insert_joint_load(model, model->num_joint_loads, jid, axis, magnitude);
}

int stress_model_add_joint_load_ex(StressModel* model, int jid, char type, char axis,
                                   double magnitude) {
    if (!model) return -1;
    char upper_type = (char)toupper((unsigned char)type);
    char upper_axis = (char)toupper((unsigned char)axis);
    if ((upper_type != 'F' && upper_type != 'M') ||
        (upper_axis != 'X' && upper_axis != 'Y' && upper_axis != 'Z') ||
        !isfinite(magnitude)) {
        set_error(model, STRESS_ERR_INVALID_ARG, "Invalid joint load type, axis, or magnitude");
        return -1;
    }
    JointLoad jl = {.jid = jid, .type = upper_type, .axis = upper_axis, .magnitude = magnitude};
    if (insert_item((void**)&model->joint_loads, &model->num_joint_loads,
                    &model->max_joint_loads, model->num_joint_loads, &jl, sizeof(JointLoad)) != 0) {
        set_error(model, STRESS_ERR_INVALID_ARG, "Failed inserting joint load");
        return -1;
    }
    clear_error(model);
    invalidate_results(model);
    return 0;
}

int stress_model_insert_joint_load(StressModel* model, int index, int jid, char axis,
                                   double magnitude) {
    if (!model) return -1;
    char upper_axis = (char)toupper((unsigned char)axis);
    if ((upper_axis != 'X' && upper_axis != 'Y' && upper_axis != 'Z') || !isfinite(magnitude)) {
        set_error(model, STRESS_ERR_INVALID_ARG, "Invalid joint load axis or magnitude");
        return -1;
    }
    JointLoad jl = make_joint_load(jid, upper_axis, magnitude);
    if (insert_item((void**)&model->joint_loads, &model->num_joint_loads,
                    &model->max_joint_loads, index, &jl, sizeof(JointLoad)) != 0) {
        set_error(model, STRESS_ERR_INVALID_ARG, "Failed inserting joint load at index %d", index);
        return -1;
    }
    clear_error(model);
    invalidate_results(model);
    return 0;
}

int stress_model_update_joint_load(StressModel* model, int index, int jid, char axis,
                                   double magnitude) {
    if (!model || index < 0 || index >= model->num_joint_loads) {
        set_error(model, STRESS_ERR_INVALID_ARG, "Invalid joint load index %d", index);
        return -1;
    }
    char upper_axis = (char)toupper((unsigned char)axis);
    if ((upper_axis != 'X' && upper_axis != 'Y' && upper_axis != 'Z') || !isfinite(magnitude)) {
        set_error(model, STRESS_ERR_INVALID_ARG, "Invalid joint load axis or magnitude");
        return -1;
    }
    model->joint_loads[index] = make_joint_load(jid, upper_axis, magnitude);
    clear_error(model);
    invalidate_results(model);
    return 0;
}

int stress_model_delete_joint_load(StressModel* model, int index) {
    if (!model) return -1;
    if (delete_item(model->joint_loads, &model->num_joint_loads, index, sizeof(JointLoad)) != 0) {
        set_error(model, STRESS_ERR_INVALID_ARG, "Invalid joint load index %d", index);
        return -1;
    }
    clear_error(model);
    invalidate_results(model);
    return 0;
}

int stress_model_add_member_load(StressModel* model, int mid, char axis, char type,
                                 const double vals[4]) {
    if (!model) return -1;
    return stress_model_insert_member_load(model, model->num_member_loads, mid, axis, type, vals);
}

int stress_model_insert_member_load(StressModel* model, int index, int mid, char axis,
                                    char type, const double vals[4]) {
    if (!model) return -1;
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
    if (insert_item((void**)&model->member_loads, &model->num_member_loads,
                    &model->max_member_loads, index, &ml, sizeof(MemberLoad)) != 0) {
        set_error(model, STRESS_ERR_INVALID_ARG, "Failed inserting member load at index %d", index);
        return -1;
    }
    clear_error(model);
    invalidate_results(model);
    return 0;
}

int stress_model_update_member_load(StressModel* model, int index, int mid, char axis,
                                    char type, const double vals[4]) {
    if (!model || index < 0 || index >= model->num_member_loads) {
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
    model->member_loads[index] = make_member_load(mid, upper_axis, upper_type, vals);
    clear_error(model);
    invalidate_results(model);
    return 0;
}

int stress_model_delete_member_load(StressModel* model, int index) {
    if (!model) return -1;
    if (delete_item(model->member_loads, &model->num_member_loads, index, sizeof(MemberLoad)) != 0) {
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
