#include "stress.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <ctype.h>
#include <limits.h>
#include <stdint.h>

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
    char type[32];

    double* displacements; // Array of 3*num_joints
    double* reactions;     // Array of 3*num_joints
    double* member_forces; // Array of 6*num_members: [Fz1, Mx1, My1, Fz2, Mx2, My2]
};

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
    model->type[0] = '\0';
}

static int read_line_dyn(FILE* f, char** buf, size_t* cap) {
    if (!*buf) {
        *cap = MAX_LINE;
        *buf = malloc(*cap);
        if (!*buf) return -1;
    }
    size_t len = 0;
    (*buf)[0] = '\0';
    while (fgets(*buf + len, (int)(*cap - len), f)) {
        len += strlen(*buf + len);
        if (len > 0 && (*buf)[len - 1] == '\n') return 1;
        if (feof(f)) return 1;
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

static void parse_constants_tokens(const char* p, double* E, double* G, double* nu,
                                   int* has_E, int* has_G, int* has_nu) {
    char tok[64];
    while (next_token(&p, tok, sizeof(tok))) {
        if (ci_eq(tok, "E")) {
            char val_tok[64];
            if (next_token(&p, val_tok, sizeof(val_tok))) {
                char* ep = NULL;
                double v = strtod(val_tok, &ep);
                if (ep != val_tok && *ep == '\0') { *E = v; *has_E = 1; }
            }
        } else if (ci_eq(tok, "G")) {
            char val_tok[64];
            if (next_token(&p, val_tok, sizeof(val_tok))) {
                char* ep = NULL;
                double v = strtod(val_tok, &ep);
                if (ep != val_tok && *ep == '\0') { *G = v; *has_G = 1; }
            }
        } else if (ci_prefix4(tok, "POIS")) {
            char val_tok[64];
            if (next_token(&p, val_tok, sizeof(val_tok))) {
                char* ep = NULL;
                double v = strtod(val_tok, &ep);
                if (ep != val_tok && *ep == '\0') { *nu = v; *has_nu = 1; }
            }
        }
    }
}

static void append_release_tag(char* rel, size_t cap, const char* tag) {
    if (!strstr(rel, tag) && strlen(rel) + strlen(tag) < cap) {
        strcat(rel, tag);
    }
}

int stress_load_dat(StressModel* model, const char* filename) {
    if (!model || !filename) return -1;
    FILE* f = fopen(filename, "r");
    if (!f) return -1;
    reset_model(model);

    char* line = NULL;
    size_t line_cap = 0;
    char section[64] = "";
    int has_E = 0, has_G = 0, has_nu = 0;
    double nu = 0.2;

    PropRule* prop_rules = NULL;
    int num_prop_rules = 0, max_prop_rules = 0;
    ReleaseRule* rele_rules = NULL;
    int num_rele_rules = 0, max_rele_rules = 0;
    MloadRule* mload_rules = NULL;
    int num_mload_rules = 0, max_mload_rules = 0;

    int rc = 0;
    int rstat;
    while ((rstat = read_line_dyn(f, &line, &line_cap)) > 0) {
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
            parse_constants_tokens(after_t1, &model->E, &model->G, &nu,
                                   &has_E, &has_G, &has_nu);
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
            parse_constants_tokens(line, &model->E, &model->G, &nu,
                                   &has_E, &has_G, &has_nu);
            continue;
        }

        // Skip non-numeric lines in sections (like header commands)
        if (!isdigit((unsigned char)line[0])) continue;

        if (strcmp(section, "COOR") == 0) {
            Joint j = {0};
            if (sscanf(line, "%d %lf %lf", &j.id, &j.x, &j.y) >= 3) {
                const char* p = line;
                char tok[64];
                while (next_token(&p, tok, sizeof(tok))) {
                    if (ci_prefix4(tok, "SUPP")) { j.is_support = 1; break; }
                }
                if (ensure_capacity((void**)&model->joints, &model->max_joints,
                                    model->num_joints, sizeof(Joint)) != 0) {
                    rc = -1; break;
                }
                model->joints[model->num_joints++] = j;
            }
        } else if (strcmp(section, "INCI") == 0) {
            Member m = {0};
            if (sscanf(line, "%d %d %d", &m.id, &m.j1_id, &m.j2_id) == 3) {
                if (ensure_capacity((void**)&model->members, &model->max_members,
                                    model->num_members, sizeof(Member)) != 0) {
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
                    if (!next_token(&p, end_tok, sizeof(end_tok))) { rc = -1; break; }
                    long e_id = strtol(end_tok, &ep, 10);
                    if (ep == end_tok || *ep != '\0') { rc = -1; break; }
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
                    if (!next_token(&p, end_tok, sizeof(end_tok))) { rc = -1; break; }
                    long e_id = strtol(end_tok, &ep, 10);
                    if (ep == end_tok || *ep != '\0') { rc = -1; break; }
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
                if (!next_token(&p, tok, sizeof(tok))) { rc = -1; break; }
                long e_id = strtol(tok, &ep, 10);
                if (ep == tok || *ep != '\0') { rc = -1; break; }
                mr.end = (int)e_id;
                if (!next_token(&p, tok, sizeof(tok))) continue;
            }
            if (mr.start > mr.end) { rc = -1; break; }

            if (!ci_prefix4(tok, "FORC")) continue;

            char axis_str[16] = "", type_str[32] = "";
            if (!next_token(&p, axis_str, sizeof(axis_str)) ||
                !next_token(&p, type_str, sizeof(type_str))) {
                rc = -1; break;
            }
            if (axis_str[1] != '\0') { rc = -1; break; }
            mr.ml.axis = (char)toupper((unsigned char)axis_str[0]);
            if (mr.ml.axis != 'X' && mr.ml.axis != 'Y' && mr.ml.axis != 'Z') {
                rc = -1; break;
            }
            if (parse_mload_type(type_str, &mr.ml.type) != 0) {
                rc = -1; break;
            }

            while (*p) {
                while (*p && isspace((unsigned char)*p)) p++;
                if (!*p) break;
                if (mr.ml.num_vals >= 4) { rc = -1; break; }
                char* endptr = NULL;
                double val = strtod(p, &endptr);
                if (endptr == p || (*endptr != '\0' && !isspace((unsigned char)*endptr))) {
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
            if (!valid_count) { rc = -1; break; }

            if (ensure_capacity((void**)&mload_rules, &max_mload_rules,
                                num_mload_rules, sizeof(MloadRule)) != 0) {
                rc = -1; break;
            }
            mload_rules[num_mload_rules++] = mr;
        }
    }
    if (rstat < 0) rc = -1;

    if (rc == 0) {
        if (has_nu && (!isfinite(nu) || 1.0 + nu <= 1e-12)) {
            rc = -1;
        } else if (!has_G && has_E) {
            if (1.0 + nu <= 1e-12) rc = -1;
            else model->G = model->E / (2.0 * (1.0 + nu));
        }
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
                        rc = -1; break;
                    }
                    model->member_loads[model->num_member_loads++] = mr.ml;
                }
            }
        }
    }

    free(prop_rules);
    free(rele_rules);
    free(mload_rules);
    free(line);
    fclose(f);
    if (rc != 0) {
        reset_model(model);
        return -1;
    }
    return 0;
}

static int solve_system(double* K, double* F, size_t n, double* U) {
    if (n == 0) return -1;
    for (size_t i = 0; i < n; i++) {
        if (!isfinite(F[i])) return -1;
        for (size_t j = 0; j < n; j++) {
            if (!isfinite(K[i * n + j])) return -1;
        }
    }

    double* scale = malloc(n * sizeof(double));
    if (!scale) return -1;

    for (size_t i = 0; i < n; i++) {
        double d = K[i * n + i];
        if (d > 0.0) {
            scale[i] = sqrt(d);
        } else {
            double row_max = 0.0;
            for (size_t j = 0; j < n; j++) {
                double v = fabs(K[i * n + j]);
                if (v > row_max) row_max = v;
            }
            if (row_max == 0.0) {
                free(scale);
                return -1;
            }
            scale[i] = sqrt(row_max);
        }
    }

    double max_scaled = 0.0;
    for (size_t i = 0; i < n; i++) {
        F[i] /= scale[i];
        for (size_t j = 0; j < n; j++) {
            double v = K[i * n + j] / (scale[i] * scale[j]);
            K[i * n + j] = v;
            double av = fabs(v);
            if (av > max_scaled) max_scaled = av;
        }
    }
    if (!isfinite(max_scaled) || max_scaled == 0.0) {
        free(scale);
        return -1;
    }
    double tol = 1e-12 * max_scaled;

    // Gaussian Elimination with Partial Pivoting
    for (size_t i = 0; i < n; i++) {
        // Pivot
        size_t pivot = i;
        for (size_t j = i + 1; j < n; j++) {
            if (fabs(K[j * n + i]) > fabs(K[pivot * n + i])) pivot = j;
        }
        double piv = K[pivot * n + i];
        if (!isfinite(piv) || fabs(piv) <= tol) {
            free(scale);
            return -1;
        }
        // Swap rows
        if (pivot != i) {
            for (size_t k = i; k < n; k++) {
                double temp = K[i * n + k];
                K[i * n + k] = K[pivot * n + k];
                K[pivot * n + k] = temp;
            }
            double temp_f = F[i];
            F[i] = F[pivot];
            F[pivot] = temp_f;
        }

        // Eliminate
        for (size_t j = i + 1; j < n; j++) {
            double factor = K[j * n + i] / K[i * n + i];
            F[j] -= factor * F[i];
            for (size_t k = i; k < n; k++) {
                K[j * n + k] -= factor * K[i * n + k];
            }
        }
    }
    // Back substitution
    for (size_t i = n; i > 0; i--) {
        size_t idx = i - 1;
        double sum = 0;
        for (size_t j = idx + 1; j < n; j++) {
            sum += K[idx * n + j] * U[j];
        }
        double diag = K[idx * n + idx];
        if (!isfinite(diag) || fabs(diag) <= tol) {
            free(scale);
            return -1;
        }
        U[idx] = (F[idx] - sum) / diag;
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

static void timoshenko_shape_funcs(double L, double phi, double xi, double n[4]) {
    double xi2 = xi * xi;
    double xi3 = xi2 * xi;
    double denom = 1.0 + phi;
    n[0] = ((1.0 - 3.0 * xi2 + 2.0 * xi3) + phi * (1.0 - xi)) / denom;
    n[1] = -L * ((xi - 2.0 * xi2 + xi3) + 0.5 * phi * (xi - xi2)) / denom;
    n[2] = ((3.0 * xi2 - 2.0 * xi3) + phi * xi) / denom;
    n[3] = -L * ((-xi2 + xi3) - 0.5 * phi * (xi - xi2)) / denom;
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

static void compute_distributed_fef(double L, double phi, double wa, double wb,
                                    double a, double b, double fef_l[6]) {
    static const double gp[3] = {-0.77459666924148337704, 0.0, 0.77459666924148337704};
    static const double gw[3] = {5.0 / 9.0, 8.0 / 9.0, 5.0 / 9.0};
    for (int i = 0; i < 6; i++) fef_l[i] = 0.0;

    double mid = 0.5 * (a + b);
    double half = 0.5 * (b - a);
    double span = b - a;
    for (int k = 0; k < 3; k++) {
        double x = mid + half * gp[k];
        double xi = x / L;
        double q = wa + (wb - wa) * ((x - a) / span);
        double w_int = half * gw[k] * q;
        double n[4];
        timoshenko_shape_funcs(L, phi, xi, n);

        fef_l[0] += w_int * n[0];
        fef_l[2] += w_int * n[1];
        fef_l[3] += w_int * n[2];
        fef_l[5] += w_int * n[3];
    }
}

static int compute_member_load_fef(const MemberLoad* ml, double L, double phi,
                                   double fef_l[6]) {
    for (int i = 0; i < 6; i++) fef_l[i] = 0.0;
    if (ml->axis != 'Z') return -1;
    if (ml->type == 'U') {
        double w = ml->vals[0];
        double a = 0.0, b = L;
        if (ml->num_vals >= 3 && !(ml->vals[1] == 0.0 && ml->vals[2] == 0.0)) {
            a = ml->vals[1];
            b = ml->vals[2];
        }
        if (!isfinite(w) || !isfinite(a) || !isfinite(b) || a < 0.0 || b > L || a >= b) {
            return -1;
        }
        compute_distributed_fef(L, phi, w, w, a, b, fef_l);
    } else if (ml->type == 'L') {
        double wa = ml->vals[0], wb = ml->vals[1];
        double a = 0.0, b = L;
        if (ml->num_vals >= 4 && !(ml->vals[2] == 0.0 && ml->vals[3] == 0.0)) {
            a = ml->vals[2];
            b = ml->vals[3];
        }
        if (!isfinite(wa) || !isfinite(wb) || !isfinite(a) || !isfinite(b) ||
            a < 0.0 || b > L || a >= b) {
            return -1;
        }
        compute_distributed_fef(L, phi, wa, wb, a, b, fef_l);
    } else if (ml->type == 'C') {
        double p = ml->vals[0];
        double a = (ml->num_vals == 1) ? (L / 2.0) : ml->vals[1];
        if (!isfinite(p) || !isfinite(a) || a < 0.0 || a > L) {
            return -1;
        }
        double n_shape[4];
        timoshenko_shape_funcs(L, phi, a / L, n_shape);
        fef_l[0] = p * n_shape[0];
        fef_l[2] = p * n_shape[1];
        fef_l[3] = p * n_shape[2];
        fef_l[5] = p * n_shape[3];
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

int stress_solve(StressModel* model) {
    if (!model) return -1;
    invalidate_results(model);
    if (model->num_joints <= 0) return -1;
    if (model->type[0] != '\0' && !ci_eq(model->type, "PLANE GRID")) return -1;
    if (!isfinite(model->E) || model->E <= 0.0 || !isfinite(model->G) || model->G < 0.0) {
        return -1;
    }

    int n = model->num_joints;
    if ((size_t)n > SIZE_MAX / 3) return -1;
    size_t dofs = (size_t)n * 3;
    if (dofs > SIZE_MAX / dofs) return -1;
    double* K = calloc(dofs * dofs, sizeof(double));
    double* F = calloc(dofs, sizeof(double));
    if (!K || !F) {
        free(K);
        free(F);
        return -1;
    }

    // Assembly
    for (int i = 0; i < model->num_members; i++) {
        Member m = model->members[i];
        int idx1 = find_joint_index(model, m.j1_id);
        int idx2 = find_joint_index(model, m.j2_id);
        if (idx1 < 0 || idx2 < 0) {
            free(K); free(F);
            return -1;
        }
        const Joint* j1 = &model->joints[idx1];
        const Joint* j2 = &model->joints[idx2];
        double dx = j2->x - j1->x;
        double dy = j2->y - j1->y;
        double L = sqrt(dx*dx + dy*dy);
        if (!isfinite(j1->x) || !isfinite(j1->y) || !isfinite(j2->x) || !isfinite(j2->y) ||
            !isfinite(L) || L <= 1e-12 || !isfinite(m.az) || m.az < 0.0 ||
            (m.az > 0.0 && model->G <= 0.0) || !isfinite(m.iy) || m.iy < 0.0 ||
            !isfinite(m.ix) || m.ix < 0.0) {
            free(K); free(F);
            return -1;
        }
        double c = dx / L;
        double s = dy / L;

        double kl[6][6];
        build_member_local_stiffness(model->E, model->G, m.az, m.iy, m.ix, L, kl);

        double T[6][6] = {0};
        double Tn[3][3] = {{1,0,0},{0,c,s},{0,-s,c}};
        for(int r=0; r<3; r++) for(int col=0; col<3; col++) { T[r][col] = Tn[r][col]; T[r+3][col+3] = Tn[r][col]; }

        // kg = T' * kl * T
        double temp[6][6] = {0};
        for(int r=0; r<6; r++) for(int col=0; col<6; col++) for(int k=0; k<6; k++) temp[r][col] += kl[r][k] * T[k][col];
        double kg[6][6] = {0};
        for(int r=0; r<6; r++) for(int col=0; col<6; col++) for(int k=0; k<6; k++) kg[r][col] += T[k][r] * temp[k][col];

        size_t s_idx1 = (size_t)idx1;
        size_t s_idx2 = (size_t)idx2;
        size_t dof_idx[] = {s_idx1*3, s_idx1*3+1, s_idx1*3+2, s_idx2*3, s_idx2*3+1, s_idx2*3+2};
        for(int r=0; r<6; r++) for(int col=0; col<6; col++) K[dof_idx[r]*dofs + dof_idx[col]] += kg[r][col];
    }

    // Loads
    for (int i = 0; i < model->num_joint_loads; i++) {
        int idx = find_joint_index(model, model->joint_loads[i].jid);
        if (idx < 0) {
            free(K); free(F);
            return -1;
        }
        char type = model->joint_loads[i].type;
        char axis = model->joint_loads[i].axis;
        if (type == 'F' && axis == 'Z') F[idx*3] += model->joint_loads[i].magnitude;
        else if (type == 'M' && axis == 'X') F[idx*3+1] += model->joint_loads[i].magnitude;
        else if (type == 'M' && axis == 'Y') F[idx*3+2] += model->joint_loads[i].magnitude;
        else {
            free(K); free(F);
            return -1;
        }
    }
    for (int i = 0; i < model->num_member_loads; i++) {
        MemberLoad ml = model->member_loads[i];
        Member* m = NULL;
        for (int j = 0; j < model->num_members; j++) {
            if (model->members[j].id == ml.mid) {
                m = &model->members[j];
                break;
            }
        }
        if (!m || ml.axis != 'Z') {
            free(K); free(F);
            return -1;
        }
        int idx1 = find_joint_index(model, m->j1_id);
        int idx2 = find_joint_index(model, m->j2_id);
        if (idx1 < 0 || idx2 < 0) {
            free(K); free(F);
            return -1;
        }
        const Joint* j1 = &model->joints[idx1];
        const Joint* j2 = &model->joints[idx2];
        double dx = j2->x - j1->x;
        double dy = j2->y - j1->y;
        double L = sqrt(dx*dx + dy*dy);
        if (!isfinite(L) || L <= 1e-12) {
            free(K); free(F);
            return -1;
        }
        double c = dx / L;
        double s = dy / L;
        double phi = (m->az > 0.0) ? (12.0 * model->E * m->iy / (model->G * m->az * L * L)) : 0.0;
        double fef_l[6];
        if (compute_member_load_fef(&ml, L, phi, fef_l) != 0) {
            free(K); free(F);
            return -1;
        }
        double Tn[3][3] = {{1,0,0},{0,c,s},{0,-s,c}};
        for (int k = 0; k < 3; k++) {
            for (int d = 0; d < 3; d++) {
                F[idx1*3+d] += Tn[k][d] * fef_l[k];
                F[idx2*3+d] += Tn[k][d] * fef_l[k+3];
            }
        }
    }

    // Boundary Conditions & Solution
    size_t* free_dofs = malloc(dofs * sizeof(size_t));
    if (!free_dofs) {
        free(K); free(F);
        return -1;
    }
    size_t num_free = 0;
    for (int i = 0; i < n; i++) {
        size_t base_dof = (size_t)i * 3;
        if (!model->joints[i].is_support) {
            free_dofs[num_free++] = base_dof;
            free_dofs[num_free++] = base_dof + 1;
            free_dofs[num_free++] = base_dof + 2;
        } else {
            if (strstr(model->joints[i].releases, "FZ")) free_dofs[num_free++] = base_dof;
            if (strstr(model->joints[i].releases, "MX")) free_dofs[num_free++] = base_dof + 1;
            if (strstr(model->joints[i].releases, "MY")) free_dofs[num_free++] = base_dof + 2;
        }
    }

    if (num_free == 0 || num_free > SIZE_MAX / num_free) {
        free(K); free(F); free(free_dofs);
        return -1;
    }

    double* K_sub = calloc(num_free * num_free, sizeof(double));
    double* F_sub = calloc(num_free, sizeof(double));
    double* U_sub = calloc(num_free, sizeof(double));
    if (!K_sub || !F_sub || !U_sub) {
        free(K); free(F); free(free_dofs); free(K_sub); free(F_sub); free(U_sub);
        return -1;
    }
    for(size_t r=0; r<num_free; r++) {
        F_sub[r] = F[free_dofs[r]];
        for(size_t col=0; col<num_free; col++) K_sub[r*num_free + col] = K[free_dofs[r]*dofs + free_dofs[col]];
    }

    if (solve_system(K_sub, F_sub, num_free, U_sub) != 0) {
        free(K); free(F); free(free_dofs); free(K_sub); free(F_sub); free(U_sub);
        return -1;
    }

    model->displacements = calloc(dofs, sizeof(double));
    model->reactions = calloc(dofs, sizeof(double));
    if (!model->displacements || !model->reactions) {
        free(model->displacements); model->displacements = NULL;
        free(model->reactions); model->reactions = NULL;
        free(K); free(F); free(free_dofs); free(K_sub); free(F_sub); free(U_sub);
        return -1;
    }
    for(size_t i=0; i<num_free; i++) model->displacements[free_dofs[i]] = U_sub[i];

    for(size_t r=0; r<dofs; r++) {
        double r_sum = 0;
        for(size_t col=0; col<dofs; col++) r_sum += K[r*dofs+col] * model->displacements[col];
        model->reactions[r] = r_sum - F[r];
    }

    if (model->num_members > 0) {
        if ((size_t)model->num_members > SIZE_MAX / 6) {
            invalidate_results(model);
            free(K); free(F); free(free_dofs); free(K_sub); free(F_sub); free(U_sub);
            return -1;
        }
        model->member_forces = calloc((size_t)model->num_members * 6, sizeof(double));
        if (!model->member_forces) {
            invalidate_results(model);
            free(K); free(F); free(free_dofs); free(K_sub); free(F_sub); free(U_sub);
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
            double c = dx / L;
            double s = dy / L;
            double phi = (m.az > 0.0) ? (12.0 * model->E * m.iy / (model->G * m.az * L * L)) : 0.0;

            double kl[6][6];
            build_member_local_stiffness(model->E, model->G, m.az, m.iy, m.ix, L, kl);

            double Tn[3][3] = {{1,0,0},{0,c,s},{0,-s,c}};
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
                    if (compute_member_load_fef(&model->member_loads[j], L, phi, fef_l) == 0) {
                        for (int k = 0; k < 6; k++) f_l[k] -= fef_l[k];
                    }
                }
            }
            for (int k = 0; k < 6; k++) {
                model->member_forces[(size_t)i * 6 + (size_t)k] = f_l[k];
            }
        }
    }

    free(K); free(F); free(free_dofs); free(K_sub); free(F_sub); free(U_sub);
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

static Joint make_joint(int id, double x, double y, int is_support, const char* releases) {
    Joint j = {0};
    j.id = id;
    j.x = x;
    j.y = y;
    j.is_support = is_support ? 1 : 0;
    if (releases) {
        snprintf(j.releases, sizeof(j.releases), "%s", releases);
    }
    return j;
}

static Member make_member(int id, int j1_id, int j2_id, double az, double iy, double ix) {
    return (Member){.id = id, .j1_id = j1_id, .j2_id = j2_id, .az = az, .iy = iy, .ix = ix};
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
    model->E = E;
    invalidate_results(model);
    return 0;
}

int stress_model_set_G(StressModel* model, double G) {
    if (!model) return -1;
    model->G = G;
    invalidate_results(model);
    return 0;
}

int stress_model_set_type(StressModel* model, const char* type) {
    if (!model || !type) return -1;
    snprintf(model->type, sizeof(model->type), "%s", type);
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
    Joint j = make_joint(id, x, y, is_support, releases);
    if (insert_item((void**)&model->joints, &model->num_joints, &model->max_joints,
                    index, &j, sizeof(Joint)) != 0) {
        return -1;
    }
    invalidate_results(model);
    return 0;
}

int stress_model_update_joint(StressModel* model, int index, int id, double x, double y,
                              int is_support, const char* releases) {
    if (!model || index < 0 || index >= model->num_joints) return -1;
    model->joints[index] = make_joint(id, x, y, is_support, releases);
    invalidate_results(model);
    return 0;
}

int stress_model_delete_joint(StressModel* model, int index) {
    if (!model) return -1;
    if (delete_item(model->joints, &model->num_joints, index, sizeof(Joint)) != 0) {
        return -1;
    }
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
    Member m = make_member(id, j1_id, j2_id, az, iy, ix);
    if (insert_item((void**)&model->members, &model->num_members, &model->max_members,
                    index, &m, sizeof(Member)) != 0) {
        return -1;
    }
    invalidate_results(model);
    return 0;
}

int stress_model_update_member(StressModel* model, int index, int id, int j1_id, int j2_id,
                               double az, double iy, double ix) {
    if (!model || index < 0 || index >= model->num_members) return -1;
    model->members[index] = make_member(id, j1_id, j2_id, az, iy, ix);
    invalidate_results(model);
    return 0;
}

int stress_model_delete_member(StressModel* model, int index) {
    if (!model) return -1;
    if (delete_item(model->members, &model->num_members, index, sizeof(Member)) != 0) {
        return -1;
    }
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
    if (upper_axis != 'X' && upper_axis != 'Y' && upper_axis != 'Z') return -1;
    JointLoad jl = make_joint_load(jid, upper_axis, magnitude);
    if (insert_item((void**)&model->joint_loads, &model->num_joint_loads,
                    &model->max_joint_loads, index, &jl, sizeof(JointLoad)) != 0) {
        return -1;
    }
    invalidate_results(model);
    return 0;
}

int stress_model_update_joint_load(StressModel* model, int index, int jid, char axis,
                                   double magnitude) {
    if (!model || index < 0 || index >= model->num_joint_loads) return -1;
    char upper_axis = (char)toupper((unsigned char)axis);
    if (upper_axis != 'X' && upper_axis != 'Y' && upper_axis != 'Z') return -1;
    model->joint_loads[index] = make_joint_load(jid, upper_axis, magnitude);
    invalidate_results(model);
    return 0;
}

int stress_model_delete_joint_load(StressModel* model, int index) {
    if (!model) return -1;
    if (delete_item(model->joint_loads, &model->num_joint_loads, index, sizeof(JointLoad)) != 0) {
        return -1;
    }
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
    if (upper_axis != 'X' && upper_axis != 'Y' && upper_axis != 'Z') return -1;
    if (upper_type != 'U' && upper_type != 'C' && upper_type != 'L') return -1;
    MemberLoad ml = make_member_load(mid, upper_axis, upper_type, vals);
    if (insert_item((void**)&model->member_loads, &model->num_member_loads,
                    &model->max_member_loads, index, &ml, sizeof(MemberLoad)) != 0) {
        return -1;
    }
    invalidate_results(model);
    return 0;
}

int stress_model_update_member_load(StressModel* model, int index, int mid, char axis,
                                    char type, const double vals[4]) {
    if (!model || index < 0 || index >= model->num_member_loads) return -1;
    char upper_axis = (char)toupper((unsigned char)axis);
    char upper_type = (char)toupper((unsigned char)type);
    if (upper_axis != 'X' && upper_axis != 'Y' && upper_axis != 'Z') return -1;
    if (upper_type != 'U' && upper_type != 'C' && upper_type != 'L') return -1;
    model->member_loads[index] = make_member_load(mid, upper_axis, upper_type, vals);
    invalidate_results(model);
    return 0;
}

int stress_model_delete_member_load(StressModel* model, int index) {
    if (!model) return -1;
    if (delete_item(model->member_loads, &model->num_member_loads, index, sizeof(MemberLoad)) != 0) {
        return -1;
    }
    invalidate_results(model);
    return 0;
}
