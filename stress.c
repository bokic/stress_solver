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
    double x, y;
    int is_support;
    char releases[8]; // e.g. "MX", "MY"
};

struct Member {
    int id;
    int j1_id, j2_id;
    double az, iy, ix;
    int has_E, has_G;
    double E, G;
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

    double* displacements; // Array of 3*num_joints
    double* reactions;     // Array of 3*num_joints
    double* member_forces; // Array of 6*num_members: [Fz1, Mx1, My1, Fz2, Mx2, My2]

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
    int has_az, has_iy, has_ix;
    double az, iy, ix;
} PropRule;

typedef struct {
    int start, end;
    int fz, mx, my;
} ReleaseRule;

typedef struct {
    int start, end;
    int has_thru;
    MemberLoad ml;
} MloadRule;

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

static int stress_load_internal(StressModel* model, LineSource* src) {
    reset_model(model);
    clear_error(model);

    char* line = NULL;
    size_t line_cap = 0;
    char section[64] = "";
    int line_no = 0;

    ConstRule* const_rules = NULL;
    int num_const_rules = 0, max_const_rules = 0;
    ConstSpan* const_spans = NULL;
    int num_const_spans = 0, max_const_spans = 0;
    PropRule* prop_rules = NULL;
    int num_prop_rules = 0, max_prop_rules = 0;
    ReleaseRule* rele_rules = NULL;
    int num_rele_rules = 0, max_rele_rules = 0;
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
            char t3[16] = "", t4[16] = "";
            int n_tok = sscanf(after_t1, "%15s %15s", t3, t4);
            if (n_tok == 2) {
                snprintf(model->type, sizeof(model->type), "%s %s", t3, t4);
            } else if (n_tok == 1) {
                snprintf(model->type, sizeof(model->type), "%s", t3);
            }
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
        if (ci_prefix4(t1, "JOIN") && ci_prefix4(t2, "RELE")) { snprintf(section, sizeof(section), "RELE"); continue; }
        if (ci_prefix4(t1, "JOIN") && ci_prefix4(t2, "LOAD")) { snprintf(section, sizeof(section), "JLOAD"); continue; }
        if (ci_prefix4(t1, "MEMB") && ci_prefix4(t2, "LOAD")) { snprintf(section, sizeof(section), "MLOAD"); continue; }
        if (ci_prefix4(t1, "STRU") || ci_prefix4(t1, "LOAD") ||
            ci_prefix4(t1, "TABU") || ci_prefix4(t1, "PRIN")) {
            section[0] = '\0';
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
            Joint j = {0};
            if (sscanf(line, "%d %lf %lf", &j.id, &j.x, &j.y) >= 3) {
                if (find_joint_index(model, j.id) >= 0) {
                    set_error(model, STRESS_ERR_DUPLICATE_ID,
                              "Duplicate joint ID %d on line %d", j.id, line_no);
                    rc = -1; break;
                }
                const char* p = line;
                char tok[64];
                while (next_token(&p, tok, sizeof(tok))) {
                    if (ci_prefix4(tok, "SUPP")) { j.is_support = 1; break; }
                }
                if (ensure_capacity((void**)&model->joints, &model->max_joints,
                                    model->num_joints, sizeof(Joint)) != 0) {
                    set_error(model, STRESS_ERR_NOMEM, "Out of memory allocating joints");
                    rc = -1; break;
                }
                model->joints[model->num_joints++] = j;
            }
        } else if (strcmp(section, "INCI") == 0) {
            Member m = {0};
            if (sscanf(line, "%d %d %d", &m.id, &m.j1_id, &m.j2_id) == 3) {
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
                } else if (ci_eq(tok, "AZ")) {
                    char v_tok[64];
                    if (next_token(&p, v_tok, sizeof(v_tok))) {
                        pr.az = strtod(v_tok, &ep);
                        if (ep != v_tok && *ep == '\0') pr.has_az = 1;
                    }
                } else if (ci_eq(tok, "IY")) {
                    char v_tok[64];
                    if (next_token(&p, v_tok, sizeof(v_tok))) {
                        pr.iy = strtod(v_tok, &ep);
                        if (ep != v_tok && *ep == '\0') pr.has_iy = 1;
                    }
                } else if (ci_eq(tok, "IX")) {
                    char v_tok[64];
                    if (next_token(&p, v_tok, sizeof(v_tok))) {
                        pr.ix = strtod(v_tok, &ep);
                        if (ep != v_tok && *ep == '\0') pr.has_ix = 1;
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
        } else if (strcmp(section, "RELE") == 0) {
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
                } else if (ci_eq(tok, "Z") && mode == 'F') {
                    rr.fz = 1;
                } else if (ci_eq(tok, "X") && mode == 'M') {
                    rr.mx = 1;
                } else if (ci_eq(tok, "Y") && mode == 'M') {
                    rr.my = 1;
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
        for (int r = 0; r < num_prop_rules; r++) {
            PropRule pr = prop_rules[r];
            for (int i = 0; i < model->num_members; i++) {
                if (model->members[i].id >= pr.start && model->members[i].id <= pr.end) {
                    if (pr.has_az) model->members[i].az = pr.az;
                    if (pr.has_iy) model->members[i].iy = pr.iy;
                    if (pr.has_ix) model->members[i].ix = pr.ix;
                }
            }
        }
        for (int r = 0; r < num_rele_rules; r++) {
            ReleaseRule rr = rele_rules[r];
            for (int i = 0; i < model->num_joints; i++) {
                if (model->joints[i].id >= rr.start && model->joints[i].id <= rr.end) {
                    char* rel = model->joints[i].releases;
                    size_t cap = sizeof(model->joints[i].releases);
                    if (rr.fz) append_release_tag(rel, cap, "FZ");
                    if (rr.mx) append_release_tag(rel, cap, "MX");
                    if (rr.my) append_release_tag(rel, cap, "MY");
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

static int solve_banded_spd(double* B, double* F, size_t n, size_t bw, double* U) {
    if (n == 0) return -1;
    size_t stride = bw + 1;
    for (size_t i = 0; i < n; i++) {
        if (!isfinite(F[i])) return -1;
        size_t d_max = (i < bw) ? i : bw;
        for (size_t d = 0; d <= d_max; d++) {
            if (!isfinite(B[i * stride + d])) return -1;
        }
    }

    double* scale = malloc(n * sizeof(double));
    if (!scale) return -1;

    for (size_t i = 0; i < n; i++) {
        double diag = B[i * stride];
        if (!isfinite(diag) || diag <= 0.0) {
            free(scale);
            return -1;
        }
        scale[i] = sqrt(diag);
    }

    for (size_t i = 0; i < n; i++) {
        F[i] /= scale[i];
        size_t d_max = (i < bw) ? i : bw;
        for (size_t d = 0; d <= d_max; d++) {
            B[i * stride + d] /= (scale[i] * scale[i - d]);
        }
    }

    // In-place Cholesky factorization: A_scaled = L * L^T
    for (size_t i = 0; i < n; i++) {
        size_t j_min = (i > bw) ? (i - bw) : 0;
        for (size_t j = j_min; j < i; j++) {
            double sum = B[i * stride + (i - j)];
            for (size_t k = j_min; k < j; k++) {
                sum -= B[i * stride + (i - k)] * B[j * stride + (j - k)];
            }
            B[i * stride + (i - j)] = sum / B[j * stride];
        }
        double diag_sum = B[i * stride];
        for (size_t k = j_min; k < i; k++) {
            double lik = B[i * stride + (i - k)];
            diag_sum -= lik * lik;
        }
        if (!isfinite(diag_sum) || diag_sum <= 1e-12) {
            free(scale);
            return -1;
        }
        B[i * stride] = sqrt(diag_sum);
    }

    // Forward substitution: L * y = F_scaled
    for (size_t i = 0; i < n; i++) {
        double sum = F[i];
        size_t j_min = (i > bw) ? (i - bw) : 0;
        for (size_t j = j_min; j < i; j++) {
            sum -= B[i * stride + (i - j)] * U[j];
        }
        U[i] = sum / B[i * stride];
    }

    // Backward substitution: L^T * U_scaled = y
    for (size_t ii = n; ii > 0; ii--) {
        size_t i = ii - 1;
        double sum = U[i];
        size_t j_max = (i + bw < n) ? (i + bw) : (n - 1);
        for (size_t j = i + 1; j <= j_max; j++) {
            sum -= B[j * stride + (j - i)] * U[j];
        }
        U[i] = sum / B[i * stride];
    }

    for (size_t i = 0; i < n; i++) {
        U[i] /= scale[i];
        if (!isfinite(U[i])) {
            free(scale);
            return -1;
        }
    }
    free(scale);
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

static void build_grid_xy_transform(double dx, double dy, double L, double Tn[3][3]) {
    double R[3][3];
    build_member_rotation_3d(dx, dy, 0.0, L, 0.0, R);
    Tn[0][0] = R[2][2]; Tn[0][1] = 0.0;     Tn[0][2] = 0.0;
    Tn[1][0] = 0.0;     Tn[1][1] = R[0][0]; Tn[1][2] = R[0][1];
    Tn[2][0] = 0.0;     Tn[2][1] = R[1][0]; Tn[2][2] = R[1][1];
}

static void build_member_local_stiffness(double E, double G, double az, double iy,
                                         double ix, double L, double kl[6][6]) {
    for (int r = 0; r < 6; r++) {
        for (int col = 0; col < 6; col++) kl[r][col] = 0.0;
    }
    double phi = (az > 0.0) ? (12.0 * E * iy / (G * az * L * L)) : 0.0;
    double denom = 1.0 + phi;
    double L2 = L * L;
    double L3 = L2 * L;
    double c1 = 12.0 * E * iy / (L3 * denom);
    double c2 = 6.0 * E * iy / (L2 * denom);
    double c3 = (4.0 + phi) * E * iy / (L * denom);
    double c4 = (2.0 - phi) * E * iy / (L * denom);
    double k_bend[4][4] = {
        {  c1, -c2, -c1, -c2 },
        { -c2,  c3,  c2,  c4 },
        { -c1,  c2,  c1,  c2 },
        { -c2,  c4,  c2,  c3 }
    };
    int b_idx[4] = {0, 2, 3, 5};
    for (int r = 0; r < 4; r++) {
        for (int col = 0; col < 4; col++) {
            kl[b_idx[r]][b_idx[col]] = k_bend[r][col];
        }
    }
    double kt = G * ix / L;
    kl[1][1] = kt; kl[1][4] = -kt;
    kl[4][1] = -kt; kl[4][4] = kt;
}

static void cantilever_v1_m1(double a, double b, double L, double* V1, double* M1) {
    double L2 = L * L;
    double L3 = L2 * L;
    *V1 = -12.0 * (0.5 * a * L - b) / L3;
    *M1 = (2.0 * a * L - 6.0 * b) / L2;
}

static int compute_member_load_fef(const MemberLoad* ml, double L, double fef_l[6]) {
    for (int i = 0; i < 6; i++) fef_l[i] = 0.0;
    if (ml->axis != 'Z') return -1;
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
        double a = 0.5 * c * (d2 * d2 * s0 + 2.0 * d2 * c * s1 + c * c * s2);
        double b = (c / 6.0) * (d2 * d2 * d2 * s0 + 3.0 * d2 * d2 * c * s1 +
                                3.0 * d2 * c * c * s2 + c * c * c * s3);
        double V1 = 0.0, M1 = 0.0;
        cantilever_v1_m1(a, b, L, &V1, &M1);
        double V2 = -F_tot - V1;
        double M2 = -M_load_2 - V1 * L - M1;
        fef_l[0] = V1;
        fef_l[2] = M1;
        fef_l[3] = V2;
        fef_l[5] = M2;
    } else if (ml->type == 'C') {
        double P = ml->vals[0];
        double x1 = (ml->num_vals == 1) ? (0.5 * L) : ml->vals[1];
        if (!isfinite(P) || !isfinite(x1) || x1 < 0.0 || x1 > L) {
            return -1;
        }
        double d = L - x1;
        double a = 0.5 * P * d * d;
        double b = (P * d * d * d) / 6.0;
        double V1 = 0.0, M1 = 0.0;
        cantilever_v1_m1(a, b, L, &V1, &M1);
        double V2 = -P - V1;
        double M2 = -P * d - V1 * L - M1;
        fef_l[0] = V1;
        fef_l[2] = M1;
        fef_l[3] = V2;
        fef_l[5] = M2;
    } else {
        return -1;
    }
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
    if (model->type[0] != '\0' && !ci_eq(model->type, "PLANE GRID")) {
        set_error(model, STRESS_ERR_UNSUPPORTED_TYPE, "Unsupported model type '%s'", model->type);
        return -1;
    }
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
    if ((size_t)n > SIZE_MAX / 3) {
        set_error(model, STRESS_ERR_NOMEM, "Model too large");
        return -1;
    }
    size_t dofs = (size_t)n * 3;

    // Map global DOFs to reduced free DOFs
    size_t* dof_map = malloc(dofs * sizeof(size_t));
    if (!dof_map) {
        set_error(model, STRESS_ERR_NOMEM, "Out of memory allocating DOF map");
        return -1;
    }
    size_t num_free = 0;
    for (int i = 0; i < n; i++) {
        size_t base_dof = (size_t)i * 3;
        if (!model->joints[i].is_support) {
            dof_map[base_dof]     = num_free++;
            dof_map[base_dof + 1] = num_free++;
            dof_map[base_dof + 2] = num_free++;
        } else {
            dof_map[base_dof]     = strstr(model->joints[i].releases, "FZ") ? num_free++ : SIZE_MAX;
            dof_map[base_dof + 1] = strstr(model->joints[i].releases, "MX") ? num_free++ : SIZE_MAX;
            dof_map[base_dof + 2] = strstr(model->joints[i].releases, "MY") ? num_free++ : SIZE_MAX;
        }
    }
    if (num_free == 0) {
        set_error(model, STRESS_ERR_SINGULAR, "No free degrees of freedom");
        free(dof_map);
        return -1;
    }

    // Validate members and compute reduced half-bandwidth
    size_t bw = 0;
    for (int i = 0; i < model->num_members; i++) {
        Member m = model->members[i];
        int idx1 = find_joint_index(model, m.j1_id);
        int idx2 = find_joint_index(model, m.j2_id);
        if (idx1 < 0 || idx2 < 0) {
            set_error(model, STRESS_ERR_MISSING_REF,
                      "Member %d references missing joint (%d or %d)", m.id, m.j1_id, m.j2_id);
            free(dof_map);
            return -1;
        }
        const Joint* j1 = &model->joints[idx1];
        const Joint* j2 = &model->joints[idx2];
        double dx = j2->x - j1->x;
        double dy = j2->y - j1->y;
        double L = sqrt(dx * dx + dy * dy);
        if (!isfinite(j1->x) || !isfinite(j1->y) || !isfinite(j2->x) || !isfinite(j2->y) ||
            !isfinite(L) || L <= 1e-12 || !isfinite(m.az) || m.az < 0.0 ||
            (m.az > 0.0 && m.G <= 0.0) || !isfinite(m.iy) || m.iy < 0.0 ||
            !isfinite(m.ix) || m.ix < 0.0) {
            set_error(model, STRESS_ERR_GEOMETRY,
                      "Invalid geometry or properties for member %d", m.id);
            free(dof_map);
            return -1;
        }
        size_t s_idx1 = (size_t)idx1;
        size_t s_idx2 = (size_t)idx2;
        size_t dof_idx[6] = {s_idx1*3, s_idx1*3+1, s_idx1*3+2, s_idx2*3, s_idx2*3+1, s_idx2*3+2};
        for (int r = 0; r < 6; r++) {
            size_t fr = dof_map[dof_idx[r]];
            if (fr == SIZE_MAX) continue;
            for (int col = 0; col < 6; col++) {
                size_t fc = dof_map[dof_idx[col]];
                if (fc != SIZE_MAX && fr >= fc && (fr - fc) > bw) {
                    bw = fr - fc;
                }
            }
        }
    }

    size_t stride = bw + 1;
    if (num_free > SIZE_MAX / stride) {
        set_error(model, STRESS_ERR_NOMEM, "Banded system too large");
        free(dof_map);
        return -1;
    }

    double* B = calloc(num_free * stride, sizeof(double));
    double* F = calloc(dofs, sizeof(double));
    double* F_sub = calloc(num_free, sizeof(double));
    double* U_sub = calloc(num_free, sizeof(double));
    if (!B || !F || !F_sub || !U_sub) {
        set_error(model, STRESS_ERR_NOMEM, "Out of memory allocating banded system");
        free(dof_map); free(B); free(F); free(F_sub); free(U_sub);
        return -1;
    }

    // Direct banded assembly into reduced lower-band B
    for (int i = 0; i < model->num_members; i++) {
        Member m = model->members[i];
        int idx1 = find_joint_index(model, m.j1_id);
        int idx2 = find_joint_index(model, m.j2_id);
        const Joint* j1 = &model->joints[idx1];
        const Joint* j2 = &model->joints[idx2];
        double dx = j2->x - j1->x;
        double dy = j2->y - j1->y;
        double L = sqrt(dx * dx + dy * dy);

        double kl[6][6];
        build_member_local_stiffness(m.E, m.G, m.az, m.iy, m.ix, L, kl);

        double T[6][6] = {0};
        double Tn[3][3];
        build_grid_xy_transform(dx, dy, L, Tn);
        for (int r = 0; r < 3; r++) {
            for (int col = 0; col < 3; col++) {
                T[r][col] = Tn[r][col];
                T[r + 3][col + 3] = Tn[r][col];
            }
        }
        double temp[6][6] = {0};
        for (int r = 0; r < 6; r++) {
            for (int col = 0; col < 6; col++) {
                for (int k = 0; k < 6; k++) temp[r][col] += kl[r][k] * T[k][col];
            }
        }
        double kg[6][6] = {0};
        for (int r = 0; r < 6; r++) {
            for (int col = 0; col < 6; col++) {
                for (int k = 0; k < 6; k++) kg[r][col] += T[k][r] * temp[k][col];
            }
        }

        size_t s_idx1 = (size_t)idx1;
        size_t s_idx2 = (size_t)idx2;
        size_t dof_idx[6] = {s_idx1*3, s_idx1*3+1, s_idx1*3+2, s_idx2*3, s_idx2*3+1, s_idx2*3+2};
        for (int r = 0; r < 6; r++) {
            size_t fr = dof_map[dof_idx[r]];
            if (fr == SIZE_MAX) continue;
            for (int col = 0; col < 6; col++) {
                size_t fc = dof_map[dof_idx[col]];
                if (fc != SIZE_MAX && fc <= fr) {
                    B[fr * stride + (fr - fc)] += kg[r][col];
                }
            }
        }
    }

    // Loads
    for (int i = 0; i < model->num_joint_loads; i++) {
        int idx = find_joint_index(model, model->joint_loads[i].jid);
        if (idx < 0) {
            set_error(model, STRESS_ERR_MISSING_REF,
                      "Joint load references missing joint %d", model->joint_loads[i].jid);
            free(dof_map); free(B); free(F); free(F_sub); free(U_sub);
            return -1;
        }
        char type = model->joint_loads[i].type;
        char axis = model->joint_loads[i].axis;
        if (type == 'F' && axis == 'Z') F[(size_t)idx * 3] += model->joint_loads[i].magnitude;
        else if (type == 'M' && axis == 'X') F[(size_t)idx * 3 + 1] += model->joint_loads[i].magnitude;
        else if (type == 'M' && axis == 'Y') F[(size_t)idx * 3 + 2] += model->joint_loads[i].magnitude;
        else {
            set_error(model, STRESS_ERR_LOAD,
                      "Unsupported plane-grid joint load (%c, %c)", type, axis);
            free(dof_map); free(B); free(F); free(F_sub); free(U_sub);
            return -1;
        }
    }
    for (int i = 0; i < model->num_member_loads; i++) {
        MemberLoad ml = model->member_loads[i];
        int midx = find_member_index(model, ml.mid);
        if (midx < 0) {
            set_error(model, STRESS_ERR_MISSING_REF,
                      "Member load references missing member %d", ml.mid);
            free(dof_map); free(B); free(F); free(F_sub); free(U_sub);
            return -1;
        }
        Member* m = &model->members[midx];
        if (ml.axis != 'Z') {
            set_error(model, STRESS_ERR_LOAD,
                      "Unsupported member load axis '%c' on member %d", ml.axis, ml.mid);
            free(dof_map); free(B); free(F); free(F_sub); free(U_sub);
            return -1;
        }
        int idx1 = find_joint_index(model, m->j1_id);
        int idx2 = find_joint_index(model, m->j2_id);
        const Joint* j1 = &model->joints[idx1];
        const Joint* j2 = &model->joints[idx2];
        double dx = j2->x - j1->x;
        double dy = j2->y - j1->y;
        double L = sqrt(dx * dx + dy * dy);
        double fef_l[6];
        if (compute_member_load_fef(&ml, L, fef_l) != 0) {
            set_error(model, STRESS_ERR_LOAD,
                      "Invalid member load parameters on member %d", ml.mid);
            free(dof_map); free(B); free(F); free(F_sub); free(U_sub);
            return -1;
        }
        double Tn[3][3];
        build_grid_xy_transform(dx, dy, L, Tn);
        for (int k = 0; k < 3; k++) {
            for (int d = 0; d < 3; d++) {
                F[(size_t)idx1 * 3 + (size_t)d] -= Tn[k][d] * fef_l[k];
                F[(size_t)idx2 * 3 + (size_t)d] -= Tn[k][d] * fef_l[k + 3];
            }
        }
    }

    for (size_t d = 0; d < dofs; d++) {
        if (dof_map[d] != SIZE_MAX) F_sub[dof_map[d]] = F[d];
    }

    if (solve_banded_spd(B, F_sub, num_free, bw, U_sub) != 0) {
        set_error(model, STRESS_ERR_SINGULAR, "Stiffness matrix is singular or ill-conditioned");
        free(dof_map); free(B); free(F); free(F_sub); free(U_sub);
        return -1;
    }

    model->displacements = calloc(dofs, sizeof(double));
    model->reactions = calloc(dofs, sizeof(double));
    if (!model->displacements || !model->reactions) {
        invalidate_results(model);
        set_error(model, STRESS_ERR_NOMEM, "Out of memory allocating results");
        free(dof_map); free(B); free(F); free(F_sub); free(U_sub);
        return -1;
    }
    for (size_t d = 0; d < dofs; d++) {
        if (dof_map[d] != SIZE_MAX) model->displacements[d] = U_sub[dof_map[d]];
    }

    // Subtract joint loads first so element-by-element sum of T^T * f_l gives exact reactions
    for (int i = 0; i < model->num_joint_loads; i++) {
        int idx = find_joint_index(model, model->joint_loads[i].jid);
        char type = model->joint_loads[i].type;
        char axis = model->joint_loads[i].axis;
        if (type == 'F' && axis == 'Z') model->reactions[(size_t)idx * 3] -= model->joint_loads[i].magnitude;
        else if (type == 'M' && axis == 'X') model->reactions[(size_t)idx * 3 + 1] -= model->joint_loads[i].magnitude;
        else if (type == 'M' && axis == 'Y') model->reactions[(size_t)idx * 3 + 2] -= model->joint_loads[i].magnitude;
    }

    if (model->num_members > 0) {
        if ((size_t)model->num_members > SIZE_MAX / 6) {
            invalidate_results(model);
            set_error(model, STRESS_ERR_NOMEM, "Too many members");
            free(dof_map); free(B); free(F); free(F_sub); free(U_sub);
            return -1;
        }
        model->member_forces = calloc((size_t)model->num_members * 6, sizeof(double));
        if (!model->member_forces) {
            invalidate_results(model);
            set_error(model, STRESS_ERR_NOMEM, "Out of memory allocating member forces");
            free(dof_map); free(B); free(F); free(F_sub); free(U_sub);
            return -1;
        }
        for (int i = 0; i < model->num_members; i++) {
            Member m = model->members[i];
            int idx1 = find_joint_index(model, m.j1_id);
            int idx2 = find_joint_index(model, m.j2_id);
            const Joint* j1 = &model->joints[idx1];
            const Joint* j2 = &model->joints[idx2];
            double dx = j2->x - j1->x;
            double dy = j2->y - j1->y;
            double L = sqrt(dx * dx + dy * dy);

            double kl[6][6];
            build_member_local_stiffness(m.E, m.G, m.az, m.iy, m.ix, L, kl);

            double Tn[3][3];
            build_grid_xy_transform(dx, dy, L, Tn);
            double u_g[6] = {
                model->displacements[(size_t)idx1 * 3],
                model->displacements[(size_t)idx1 * 3 + 1],
                model->displacements[(size_t)idx1 * 3 + 2],
                model->displacements[(size_t)idx2 * 3],
                model->displacements[(size_t)idx2 * 3 + 1],
                model->displacements[(size_t)idx2 * 3 + 2]
            };
            double u_l[6] = {0};
            for (int r = 0; r < 3; r++) {
                for (int col = 0; col < 3; col++) {
                    u_l[r] += Tn[r][col] * u_g[col];
                    u_l[r + 3] += Tn[r][col] * u_g[col + 3];
                }
            }
            double f_l[6] = {0};
            for (int r = 0; r < 6; r++) {
                for (int col = 0; col < 6; col++) {
                    f_l[r] += kl[r][col] * u_l[col];
                }
            }
            for (int j = 0; j < model->num_member_loads; j++) {
                if (model->member_loads[j].mid == m.id) {
                    double fef_l[6];
                    if (compute_member_load_fef(&model->member_loads[j], L, fef_l) == 0) {
                        for (int k = 0; k < 6; k++) f_l[k] += fef_l[k];
                    }
                }
            }
            for (int k = 0; k < 6; k++) {
                model->member_forces[(size_t)i * 6 + (size_t)k] = f_l[k];
            }
            for (int d = 0; d < 3; d++) {
                for (int k = 0; k < 3; k++) {
                    model->reactions[(size_t)idx1 * 3 + (size_t)d] += Tn[k][d] * f_l[k];
                    model->reactions[(size_t)idx2 * 3 + (size_t)d] += Tn[k][d] * f_l[k + 3];
                }
            }
        }
    }

    for (size_t d = 0; d < dofs; d++) {
        if (dof_map[d] != SIZE_MAX) model->reactions[d] = 0.0;
    }

    free(dof_map); free(B); free(F); free(F_sub); free(U_sub);
    return 0;
}

void stress_free(StressModel* model) {
    if (!model) return;
    free(model->joints);
    free(model->members);
    free(model->joint_loads);
    free(model->member_loads);
    free(model->displacements);
    free(model->reactions);
    free(model->member_forces);
    free(model);
}

/* Joint getters */
int stress_joint_get_id(const Joint* joint) { return joint ? joint->id : 0; }
double stress_joint_get_x(const Joint* joint) { return joint ? joint->x : 0.0; }
double stress_joint_get_y(const Joint* joint) { return joint ? joint->y : 0.0; }
int stress_joint_get_is_support(const Joint* joint) { return joint ? joint->is_support : 0; }
const char* stress_joint_get_releases(const Joint* joint) { return joint ? joint->releases : NULL; }

/* Member getters */
int stress_member_get_id(const Member* member) { return member ? member->id : 0; }
int stress_member_get_j1_id(const Member* member) { return member ? member->j1_id : 0; }
int stress_member_get_j2_id(const Member* member) { return member ? member->j2_id : 0; }
double stress_member_get_az(const Member* member) { return member ? member->az : 0.0; }
double stress_member_get_iy(const Member* member) { return member ? member->iy : 0.0; }
double stress_member_get_ix(const Member* member) { return member ? member->ix : 0.0; }
double stress_member_get_E(const Member* member) { return member ? member->E : 0.0; }
double stress_member_get_G(const Member* member) { return member ? member->G : 0.0; }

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

const double* stress_model_get_displacements(const StressModel* model) {
    return model ? model->displacements : NULL;
}
const double* stress_model_get_reactions(const StressModel* model) {
    return model ? model->reactions : NULL;
}
const double* stress_model_get_member_forces(const StressModel* model) {
    return model ? model->member_forces : NULL;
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

static int normalize_releases(const char* releases, char out[8]) {
    out[0] = '\0';
    if (!releases) return 0;
    const char* p = releases;
    while (*p) {
        while (*p && (isspace((unsigned char)*p) || *p == ',')) p++;
        if (!*p) break;
        char c0 = (char)toupper((unsigned char)p[0]);
        char c1 = (char)toupper((unsigned char)p[1]);
        if (c0 == 'F' && c1 == 'Z') {
            append_release_tag(out, 8, "FZ");
            p += 2;
        } else if (c0 == 'M' && c1 == 'X') {
            append_release_tag(out, 8, "MX");
            p += 2;
        } else if (c0 == 'M' && c1 == 'Y') {
            append_release_tag(out, 8, "MY");
            p += 2;
        } else {
            return -1;
        }
    }
    return 0;
}

static Joint make_joint(int id, double x, double y, int is_support, const char* releases_norm) {
    Joint j = {0};
    j.id = id;
    j.x = x;
    j.y = y;
    j.is_support = is_support ? 1 : 0;
    if (releases_norm) {
        snprintf(j.releases, sizeof(j.releases), "%s", releases_norm);
    }
    return j;
}

static Member make_member(int id, int j1_id, int j2_id, double az, double iy, double ix,
                          double E, double G) {
    return (Member){.id = id, .j1_id = j1_id, .j2_id = j2_id,
                    .az = az, .iy = iy, .ix = ix,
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

int stress_model_add_joint(StressModel* model, int id, double x, double y,
                           int is_support, const char* releases) {
    if (!model) return -1;
    return stress_model_insert_joint(model, model->num_joints, id, x, y, is_support, releases);
}

int stress_model_insert_joint(StressModel* model, int index, int id, double x, double y,
                              int is_support, const char* releases) {
    if (!model) return -1;
    if (!isfinite(x) || !isfinite(y)) {
        set_error(model, STRESS_ERR_INVALID_ARG, "Non-finite joint coordinates");
        return -1;
    }
    char rel_norm[8];
    if (normalize_releases(releases, rel_norm) != 0) {
        set_error(model, STRESS_ERR_INVALID_ARG, "Invalid joint releases '%s'", releases);
        return -1;
    }
    if (find_joint_index(model, id) >= 0) {
        set_error(model, STRESS_ERR_DUPLICATE_ID, "Duplicate joint ID %d", id);
        return -1;
    }
    Joint j = make_joint(id, x, y, is_support, rel_norm);
    if (insert_item((void**)&model->joints, &model->num_joints, &model->max_joints,
                    index, &j, sizeof(Joint)) != 0) {
        set_error(model, STRESS_ERR_INVALID_ARG, "Failed inserting joint at index %d", index);
        return -1;
    }
    clear_error(model);
    invalidate_results(model);
    return 0;
}

int stress_model_update_joint(StressModel* model, int index, int id, double x, double y,
                              int is_support, const char* releases) {
    if (!model || index < 0 || index >= model->num_joints) {
        set_error(model, STRESS_ERR_INVALID_ARG, "Invalid joint index %d", index);
        return -1;
    }
    if (!isfinite(x) || !isfinite(y)) {
        set_error(model, STRESS_ERR_INVALID_ARG, "Non-finite joint coordinates");
        return -1;
    }
    char rel_norm[8];
    if (normalize_releases(releases, rel_norm) != 0) {
        set_error(model, STRESS_ERR_INVALID_ARG, "Invalid joint releases '%s'", releases);
        return -1;
    }
    int existing = find_joint_index(model, id);
    if (existing >= 0 && existing != index) {
        set_error(model, STRESS_ERR_DUPLICATE_ID, "Duplicate joint ID %d", id);
        return -1;
    }
    model->joints[index] = make_joint(id, x, y, is_support, rel_norm);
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
    return stress_model_insert_member(model, model->num_members, id, j1_id, j2_id, az, iy, ix);
}

int stress_model_insert_member(StressModel* model, int index, int id, int j1_id, int j2_id,
                               double az, double iy, double ix) {
    if (!model) return -1;
    if (!isfinite(az) || az < 0.0 || !isfinite(iy) || iy < 0.0 || !isfinite(ix) || ix < 0.0) {
        set_error(model, STRESS_ERR_INVALID_ARG, "Invalid member section properties");
        return -1;
    }
    if (find_member_index(model, id) >= 0) {
        set_error(model, STRESS_ERR_DUPLICATE_ID, "Duplicate member ID %d", id);
        return -1;
    }
    Member m = make_member(id, j1_id, j2_id, az, iy, ix, model->E, model->G);
    if (insert_item((void**)&model->members, &model->num_members, &model->max_members,
                    index, &m, sizeof(Member)) != 0) {
        set_error(model, STRESS_ERR_INVALID_ARG, "Failed inserting member at index %d", index);
        return -1;
    }
    clear_error(model);
    invalidate_results(model);
    return 0;
}

int stress_model_update_member(StressModel* model, int index, int id, int j1_id, int j2_id,
                               double az, double iy, double ix) {
    if (!model || index < 0 || index >= model->num_members) {
        set_error(model, STRESS_ERR_INVALID_ARG, "Invalid member index %d", index);
        return -1;
    }
    if (!isfinite(az) || az < 0.0 || !isfinite(iy) || iy < 0.0 || !isfinite(ix) || ix < 0.0) {
        set_error(model, STRESS_ERR_INVALID_ARG, "Invalid member section properties");
        return -1;
    }
    int existing = find_member_index(model, id);
    if (existing >= 0 && existing != index) {
        set_error(model, STRESS_ERR_DUPLICATE_ID, "Duplicate member ID %d", id);
        return -1;
    }
    Member prev = model->members[index];
    Member m = make_member(id, j1_id, j2_id, az, iy, ix, prev.E, prev.G);
    m.has_E = prev.has_E;
    m.has_G = prev.has_G;
    model->members[index] = m;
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

int stress_model_add_joint_load(StressModel* model, int jid, char axis, double magnitude) {
    if (!model) return -1;
    return stress_model_insert_joint_load(model, model->num_joint_loads, jid, axis, magnitude);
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
