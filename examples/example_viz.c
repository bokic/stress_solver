/*
 * Shared pure-C11 structural visualization & Animated PNG (APNG) encoder
 * for the STRESS Solver examples.
 */

#include "example_viz.h"
#include <ctype.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define VIZ_W 800
#define VIZ_H 520
#define VIZ_FRAMES 24
#define VIZ_STATIONS 16
#define VIZ_MAX_STATIONS 64
#define VIZ_PI 3.14159265358979323846

int example_parse_png_arg(int argc, char** argv, const char* default_filename,
                          const char** out_path) {
    if (!out_path) return -1;
    *out_path = NULL;
    for (int i = 1; i < argc; i++) {
        const char* a = argv[i];
        if (strcmp(a, "--png") == 0) {
            if (i + 1 < argc && argv[i + 1][0] != '-') {
                *out_path = argv[i + 1];
            } else {
                *out_path = default_filename;
            }
            return 1;
        }
        if (strncmp(a, "--png=", 6) == 0) {
            if (a[6] == '\0') {
                fprintf(stderr, "Error: --png= requires a non-empty file path.\n");
                return -1;
            }
            *out_path = a + 6;
            return 1;
        }
    }
    return 0;
}

/* =========================================================================
 * Minimal 5x7 ASCII Bitmap Font (ASCII 32..126)
 * ========================================================================= */

static void glyph_5x7(char ch, uint8_t rows[7]) {
    static const struct {
        char c;
        uint8_t r[7];
    } table[] = {
        {' ', {0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00}},
        {'!', {0x04, 0x04, 0x04, 0x04, 0x04, 0x00, 0x04}},
        {'%', {0x19, 0x19, 0x02, 0x04, 0x08, 0x13, 0x13}},
        {'(', {0x02, 0x04, 0x08, 0x08, 0x08, 0x04, 0x02}},
        {')', {0x08, 0x04, 0x02, 0x02, 0x02, 0x04, 0x08}},
        {'*', {0x00, 0x15, 0x0E, 0x1F, 0x0E, 0x15, 0x00}},
        {'+', {0x00, 0x04, 0x04, 0x1F, 0x04, 0x04, 0x00}},
        {',', {0x00, 0x00, 0x00, 0x00, 0x04, 0x04, 0x08}},
        {'-', {0x00, 0x00, 0x00, 0x1F, 0x00, 0x00, 0x00}},
        {'.', {0x00, 0x00, 0x00, 0x00, 0x00, 0x06, 0x06}},
        {'/', {0x01, 0x01, 0x02, 0x04, 0x08, 0x10, 0x10}},
        {'0', {0x0E, 0x11, 0x13, 0x15, 0x19, 0x11, 0x0E}},
        {'1', {0x04, 0x0C, 0x04, 0x04, 0x04, 0x04, 0x0E}},
        {'2', {0x0E, 0x11, 0x01, 0x02, 0x04, 0x08, 0x1F}},
        {'3', {0x1F, 0x02, 0x04, 0x02, 0x01, 0x11, 0x0E}},
        {'4', {0x02, 0x06, 0x0A, 0x12, 0x1F, 0x02, 0x02}},
        {'5', {0x1F, 0x10, 0x1E, 0x01, 0x01, 0x11, 0x0E}},
        {'6', {0x06, 0x08, 0x10, 0x1E, 0x11, 0x11, 0x0E}},
        {'7', {0x1F, 0x01, 0x02, 0x04, 0x08, 0x08, 0x08}},
        {'8', {0x0E, 0x11, 0x11, 0x0E, 0x11, 0x11, 0x0E}},
        {'9', {0x0E, 0x11, 0x11, 0x0F, 0x01, 0x02, 0x0C}},
        {':', {0x00, 0x06, 0x06, 0x00, 0x06, 0x06, 0x00}},
        {'=', {0x00, 0x00, 0x1F, 0x00, 0x1F, 0x00, 0x00}},
        {'A', {0x0E, 0x11, 0x11, 0x1F, 0x11, 0x11, 0x11}},
        {'B', {0x1E, 0x11, 0x11, 0x1E, 0x11, 0x11, 0x1E}},
        {'C', {0x0E, 0x11, 0x10, 0x10, 0x10, 0x11, 0x0E}},
        {'D', {0x1C, 0x12, 0x11, 0x11, 0x11, 0x12, 0x1C}},
        {'E', {0x1F, 0x10, 0x10, 0x1E, 0x10, 0x10, 0x1F}},
        {'F', {0x1F, 0x10, 0x10, 0x1E, 0x10, 0x10, 0x10}},
        {'G', {0x0E, 0x11, 0x10, 0x17, 0x11, 0x11, 0x0F}},
        {'H', {0x11, 0x11, 0x11, 0x1F, 0x11, 0x11, 0x11}},
        {'I', {0x0E, 0x04, 0x04, 0x04, 0x04, 0x04, 0x0E}},
        {'J', {0x07, 0x02, 0x02, 0x02, 0x02, 0x12, 0x0C}},
        {'K', {0x11, 0x12, 0x14, 0x18, 0x14, 0x12, 0x11}},
        {'L', {0x10, 0x10, 0x10, 0x10, 0x10, 0x10, 0x1F}},
        {'M', {0x11, 0x1B, 0x15, 0x15, 0x11, 0x11, 0x11}},
        {'N', {0x11, 0x19, 0x15, 0x13, 0x11, 0x11, 0x11}},
        {'O', {0x0E, 0x11, 0x11, 0x11, 0x11, 0x11, 0x0E}},
        {'P', {0x1E, 0x11, 0x11, 0x1E, 0x10, 0x10, 0x10}},
        {'Q', {0x0E, 0x11, 0x11, 0x11, 0x15, 0x12, 0x0D}},
        {'R', {0x1E, 0x11, 0x11, 0x1E, 0x14, 0x12, 0x11}},
        {'S', {0x0F, 0x10, 0x10, 0x0E, 0x01, 0x01, 0x1E}},
        {'T', {0x1F, 0x04, 0x04, 0x04, 0x04, 0x04, 0x04}},
        {'U', {0x11, 0x11, 0x11, 0x11, 0x11, 0x11, 0x0E}},
        {'V', {0x11, 0x11, 0x11, 0x11, 0x11, 0x0A, 0x04}},
        {'W', {0x11, 0x11, 0x11, 0x15, 0x15, 0x1B, 0x11}},
        {'X', {0x11, 0x11, 0x0A, 0x04, 0x0A, 0x11, 0x11}},
        {'Y', {0x11, 0x11, 0x0A, 0x04, 0x04, 0x04, 0x04}},
        {'Z', {0x1F, 0x01, 0x02, 0x04, 0x08, 0x10, 0x1F}},
        {'_', {0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x1F}},
        {'a', {0x00, 0x00, 0x0E, 0x01, 0x0F, 0x11, 0x0F}},
        {'b', {0x10, 0x10, 0x1E, 0x11, 0x11, 0x11, 0x1E}},
        {'c', {0x00, 0x00, 0x0E, 0x10, 0x10, 0x11, 0x0E}},
        {'d', {0x01, 0x01, 0x0F, 0x11, 0x11, 0x11, 0x0F}},
        {'e', {0x00, 0x00, 0x0E, 0x11, 0x1F, 0x10, 0x0E}},
        {'f', {0x06, 0x08, 0x1E, 0x08, 0x08, 0x08, 0x08}},
        {'g', {0x00, 0x00, 0x0F, 0x11, 0x0F, 0x01, 0x0E}},
        {'h', {0x10, 0x10, 0x1E, 0x11, 0x11, 0x11, 0x11}},
        {'i', {0x04, 0x00, 0x0C, 0x04, 0x04, 0x04, 0x0E}},
        {'k', {0x10, 0x10, 0x12, 0x14, 0x18, 0x14, 0x12}},
        {'l', {0x0C, 0x04, 0x04, 0x04, 0x04, 0x04, 0x0E}},
        {'m', {0x00, 0x00, 0x1A, 0x15, 0x15, 0x11, 0x11}},
        {'n', {0x00, 0x00, 0x1E, 0x11, 0x11, 0x11, 0x11}},
        {'o', {0x00, 0x00, 0x0E, 0x11, 0x11, 0x11, 0x0E}},
        {'p', {0x00, 0x00, 0x1E, 0x11, 0x1E, 0x10, 0x10}},
        {'r', {0x00, 0x00, 0x16, 0x19, 0x10, 0x10, 0x10}},
        {'s', {0x00, 0x00, 0x0F, 0x10, 0x0E, 0x01, 0x1E}},
        {'t', {0x08, 0x08, 0x1E, 0x08, 0x08, 0x09, 0x06}},
        {'u', {0x00, 0x00, 0x11, 0x11, 0x11, 0x13, 0x0D}},
        {'v', {0x00, 0x00, 0x11, 0x11, 0x11, 0x0A, 0x04}},
        {'w', {0x00, 0x00, 0x11, 0x11, 0x15, 0x15, 0x0A}},
        {'x', {0x00, 0x00, 0x11, 0x0A, 0x04, 0x0A, 0x11}},
        {'y', {0x00, 0x00, 0x11, 0x11, 0x0F, 0x01, 0x0E}},
        {'z', {0x00, 0x00, 0x1F, 0x02, 0x04, 0x08, 0x1F}},
    };
    for (size_t i = 0; i < sizeof(table) / sizeof(table[0]); i++) {
        if (table[i].c == ch) {
            memcpy(rows, table[i].r, 7);
            return;
        }
    }
    char up = (char)toupper((unsigned char)ch);
    if (up != ch) {
        glyph_5x7(up, rows);
        return;
    }
    memset(rows, 0, 7);
}

/* =========================================================================
 * Software 2D Rasterizer
 * ========================================================================= */

typedef struct {
    uint8_t r, g, b;
} Color;

static Color lerp_color(Color a, Color b, double t) {
    if (t <= 0.0) return a;
    if (t >= 1.0) return b;
    Color out;
    out.r = (uint8_t)(a.r + t * ((double)b.r - (double)a.r) + 0.5);
    out.g = (uint8_t)(a.g + t * ((double)b.g - (double)a.g) + 0.5);
    out.b = (uint8_t)(a.b + t * ((double)b.b - (double)a.b) + 0.5);
    return out;
}

static Color force_heatmap(double t) {
    static const Color stops[5] = {
        {56, 189, 248},  /* 0.00: sky blue */
        {34, 211, 238},  /* 0.25: cyan */
        {74, 222, 128},  /* 0.50: green */
        {250, 204, 21},  /* 0.75: amber */
        {239, 68, 68}    /* 1.00: red */
    };
    if (t <= 0.0) return stops[0];
    if (t >= 1.0) return stops[4];
    double s = t * 4.0;
    int idx = (int)s;
    if (idx >= 4) idx = 3;
    return lerp_color(stops[idx], stops[idx + 1], s - (double)idx);
}

static void blend_px(uint8_t* fb, int x, int y, Color c, double alpha) {
    if (x < 0 || x >= VIZ_W || y < 0 || y >= VIZ_H || alpha <= 0.0) return;
    if (alpha > 1.0) alpha = 1.0;
    size_t idx = ((size_t)y * VIZ_W + (size_t)x) * 3;
    double inv = 1.0 - alpha;
    fb[idx + 0] = (uint8_t)(fb[idx + 0] * inv + c.r * alpha + 0.5);
    fb[idx + 1] = (uint8_t)(fb[idx + 1] * inv + c.g * alpha + 0.5);
    fb[idx + 2] = (uint8_t)(fb[idx + 2] * inv + c.b * alpha + 0.5);
}

static void fill_rect(uint8_t* fb, int x0, int y0, int w, int h, Color c) {
    int x1 = x0 + w, y1 = y0 + h;
    if (x0 < 0) x0 = 0;
    if (y0 < 0) y0 = 0;
    if (x1 > VIZ_W) x1 = VIZ_W;
    if (y1 > VIZ_H) y1 = VIZ_H;
    for (int y = y0; y < y1; y++) {
        uint8_t* row = fb + ((size_t)y * VIZ_W + (size_t)x0) * 3;
        for (int x = x0; x < x1; x++) {
            row[0] = c.r;
            row[1] = c.g;
            row[2] = c.b;
            row += 3;
        }
    }
}

static void draw_text(uint8_t* fb, int x, int y, int scale, Color c, const char* s) {
    if (!s || scale < 1) return;
    int cx = x;
    for (; *s; s++) {
        uint8_t rows[7];
        glyph_5x7(*s, rows);
        for (int r = 0; r < 7; r++) {
            for (int col = 0; col < 5; col++) {
                if (rows[r] & (1u << (4 - col))) {
                    fill_rect(fb, cx + col * scale, y + r * scale, scale, scale, c);
                }
            }
        }
        cx += 6 * scale;
    }
}

static void draw_capsule(uint8_t* fb, double x0, double y0, double x1, double y1,
                         double radius, Color c, double alpha) {
    double dx = x1 - x0, dy = y1 - y0;
    double len2 = dx * dx + dy * dy;
    int minx = (int)floor((x0 < x1 ? x0 : x1) - radius - 1.5);
    int maxx = (int)ceil((x0 > x1 ? x0 : x1) + radius + 1.5);
    int miny = (int)floor((y0 < y1 ? y0 : y1) - radius - 1.5);
    int maxy = (int)ceil((y0 > y1 ? y0 : y1) + radius + 1.5);
    if (minx < 0) minx = 0;
    if (miny < 0) miny = 0;
    if (maxx >= VIZ_W) maxx = VIZ_W - 1;
    if (maxy >= VIZ_H) maxy = VIZ_H - 1;

    for (int py = miny; py <= maxy; py++) {
        for (int px = minx; px <= maxx; px++) {
            double wx = (double)px - x0;
            double wy = (double)py - y0;
            double t = (len2 > 1e-9) ? ((wx * dx + wy * dy) / len2) : 0.0;
            if (t < 0.0) t = 0.0;
            if (t > 1.0) t = 1.0;
            double d = hypot(wx - t * dx, wy - t * dy);
            double cov = radius + 0.6 - d;
            if (cov > 0.0) {
                if (cov > 1.0) cov = 1.0;
                blend_px(fb, px, py, c, alpha * cov);
            }
        }
    }
}

static void draw_dashed_line(uint8_t* fb, double x0, double y0, double x1, double y1,
                             Color c, double alpha) {
    double len = hypot(x1 - x0, y1 - y0);
    if (len < 1.0) return;
    double step = 8.0;
    int n = (int)(len / step);
    for (int i = 0; i <= n; i += 2) {
        double t0 = (double)i * step / len;
        double t1 = (double)(i + 1) * step / len;
        if (t0 >= 1.0) break;
        if (t1 > 1.0) t1 = 1.0;
        draw_capsule(fb,
                     x0 + t0 * (x1 - x0), y0 + t0 * (y1 - y0),
                     x0 + t1 * (x1 - x0), y0 + t1 * (y1 - y0),
                     0.75, c, alpha);
    }
}

static void draw_circle(uint8_t* fb, double cx, double cy, double r, Color fill, Color border) {
    int minx = (int)floor(cx - r - 2.0), maxx = (int)ceil(cx + r + 2.0);
    int miny = (int)floor(cy - r - 2.0), maxy = (int)ceil(cy + r + 2.0);
    for (int py = miny; py <= maxy; py++) {
        for (int px = minx; px <= maxx; px++) {
            double d = hypot((double)px - cx, (double)py - cy);
            if (d <= r - 0.5) {
                blend_px(fb, px, py, fill, 1.0);
            } else if (d <= r + 1.0) {
                double a = (r + 1.0 - d) / 1.5;
                blend_px(fb, px, py, border, a);
            }
        }
    }
}

static void draw_arrow(uint8_t* fb, double x0, double y0, double x1, double y1,
                       Color c, double alpha) {
    double dx = x1 - x0, dy = y1 - y0;
    double len = hypot(dx, dy);
    if (len < 3.0) return;
    draw_capsule(fb, x0, y0, x1, y1, 1.25, c, alpha);
    double ux = dx / len, uy = dy / len;
    double head = (len < 16.0) ? (0.45 * len) : 8.0;
    double wing = 0.52 * head;
    double bx = x1 - head * ux, by = y1 - head * uy;
    draw_capsule(fb, x1, y1, bx - wing * uy, by + wing * ux, 1.15, c, alpha);
    draw_capsule(fb, x1, y1, bx + wing * uy, by - wing * ux, 1.15, c, alpha);
}

/* =========================================================================
 * Projection & Structural Geometry Helpers
 * ========================================================================= */

typedef enum {
    CAM_XY = 0,
    CAM_XZ,
    CAM_YZ,
    CAM_ZUP_AXON,
    CAM_OBLIQUE_3D
} CamMode;

static CamMode pick_camera(const StressModel* model, const double* xyz, int nj) {
    const char* type = stress_model_get_type(model);
    const char* plane = stress_model_get_plane(model);
    if (type && (strncmp(type, "PLANE TRUSS", 11) == 0 || strncmp(type, "PLANE FRAME", 11) == 0)) {
        if (plane && strcmp(plane, "XZ") == 0) return CAM_XZ;
        if (plane && strcmp(plane, "YZ") == 0) return CAM_YZ;
        return CAM_XY;
    }
    if (type && strncmp(type, "PLANE GRID", 10) == 0) {
        if (!plane || plane[0] == '\0' || strcmp(plane, "XY") == 0) return CAM_ZUP_AXON;
    }
    double miny = 0, maxy = 0, minz = 0, maxz = 0;
    for (int i = 0; i < nj; i++) {
        double y = xyz[i * 3 + 1], z = xyz[i * 3 + 2];
        if (i == 0 || y < miny) miny = y;
        if (i == 0 || y > maxy) maxy = y;
        if (i == 0 || z < minz) minz = z;
        if (i == 0 || z > maxz) maxz = z;
    }
    if ((maxz - minz) > (maxy - miny) + 1e-6) return CAM_ZUP_AXON;
    return CAM_OBLIQUE_3D;
}

static void project_vec(CamMode cam, double x, double y, double z, double* u, double* v) {
    switch (cam) {
        case CAM_XY: *u = x; *v = y; break;
        case CAM_XZ: *u = x; *v = z; break;
        case CAM_YZ: *u = y; *v = z; break;
        case CAM_ZUP_AXON:
            *u = x - 0.65 * y;
            *v = z + 0.35 * y;
            break;
        case CAM_OBLIQUE_3D:
        default:
            *u = x - 0.8660254 * z;
            *v = y - 0.5 * z;
            break;
    }
}

static void build_rot_3d(double dx, double dy, double dz, double L,
                         double beta_deg, double R[3][3]) {
    double cx = dx / L, cy = dy / L, cz = dz / L;
    double cxz = hypot(cx, cz);
    double br = beta_deg * (VIZ_PI / 180.0);
    double cb = cos(br), sb = sin(br);
    if (cxz <= 1e-12) {
        double sy = (cy >= 0.0) ? 1.0 : -1.0;
        R[0][0] = 0.0;      R[0][1] = sy;  R[0][2] = 0.0;
        R[1][0] = -sy * cb; R[1][1] = 0.0; R[1][2] = sb;
        R[2][0] = sy * sb;  R[2][1] = 0.0; R[2][2] = cb;
    } else {
        R[0][0] = cx; R[0][1] = cy; R[0][2] = cz;
        R[1][0] = (-cx * cy * cb - cz * sb) / cxz;
        R[1][1] = cxz * cb;
        R[1][2] = (-cy * cz * cb + cx * sb) / cxz;
        R[2][0] = (cx * cy * sb - cz * cb) / cxz;
        R[2][1] = -cxz * sb;
        R[2][2] = (cy * cz * sb + cx * cb) / cxz;
    }
}

static int find_j_idx(const StressModel* model, int jid) {
    int nj = stress_model_get_num_joints(model);
    for (int i = 0; i < nj; i++) {
        if (stress_joint_get_id(stress_model_get_joint(model, i)) == jid) return i;
    }
    return -1;
}

static const char* len_unit_str(StressLengthUnit u) {
    switch (u) {
        case STRESS_LEN_INCHES: return "in";
        case STRESS_LEN_FEET:   return "ft";
        case STRESS_LEN_CM:     return "cm";
        case STRESS_LEN_METERS: return "m";
    }
    return "";
}

static const char* force_unit_str(StressForceUnit u) {
    switch (u) {
        case STRESS_FORCE_LBS:   return "lb";
        case STRESS_FORCE_KIPS:  return "kip";
        case STRESS_FORCE_TONS:  return "ton";
        case STRESS_FORCE_KG:    return "kg";
        case STRESS_FORCE_MTONS: return "t";
    }
    return "";
}

/* =========================================================================
 * Pure-C11 Fixed-Huffman LZ77 DEFLATE + APNG Encoder
 * ========================================================================= */

typedef struct {
    uint8_t* data;
    size_t len;
    size_t cap;
} ByteBuf;

static int buf_reserve(ByteBuf* b, size_t add) {
    if (b->len + add <= b->cap) return 0;
    size_t ncap = b->cap ? b->cap : 4096;
    while (ncap < b->len + add) ncap *= 2;
    uint8_t* tmp = realloc(b->data, ncap);
    if (!tmp) return -1;
    b->data = tmp;
    b->cap = ncap;
    return 0;
}

static int buf_push_u8(ByteBuf* b, uint8_t v) {
    if (buf_reserve(b, 1) != 0) return -1;
    b->data[b->len++] = v;
    return 0;
}

static int buf_push_be32(ByteBuf* b, uint32_t v) {
    if (buf_reserve(b, 4) != 0) return -1;
    b->data[b->len++] = (uint8_t)(v >> 24);
    b->data[b->len++] = (uint8_t)(v >> 16);
    b->data[b->len++] = (uint8_t)(v >> 8);
    b->data[b->len++] = (uint8_t)v;
    return 0;
}

static int buf_push_bytes(ByteBuf* b, const void* p, size_t n) {
    if (n == 0) return 0;
    if (buf_reserve(b, n) != 0) return -1;
    memcpy(b->data + b->len, p, n);
    b->len += n;
    return 0;
}

typedef struct {
    ByteBuf* out;
    uint32_t bitbuf;
    int bitcnt;
} BitWriter;

static int bw_put_lsb(BitWriter* bw, uint32_t val, int nbits) {
    bw->bitbuf |= (val & ((1u << nbits) - 1u)) << bw->bitcnt;
    bw->bitcnt += nbits;
    while (bw->bitcnt >= 8) {
        if (buf_push_u8(bw->out, (uint8_t)(bw->bitbuf & 0xFFu)) != 0) return -1;
        bw->bitbuf >>= 8;
        bw->bitcnt -= 8;
    }
    return 0;
}

static int bw_put_huff(BitWriter* bw, uint32_t code_msb, int nbits) {
    for (int i = nbits - 1; i >= 0; i--) {
        if (bw_put_lsb(bw, (code_msb >> i) & 1u, 1) != 0) return -1;
    }
    return 0;
}

static int bw_flush(BitWriter* bw) {
    if (bw->bitcnt > 0) {
        if (buf_push_u8(bw->out, (uint8_t)(bw->bitbuf & 0xFFu)) != 0) return -1;
        bw->bitbuf = 0;
        bw->bitcnt = 0;
    }
    return 0;
}

static int deflate_lit_len(BitWriter* bw, int sym) {
    if (sym <= 143) return bw_put_huff(bw, (uint32_t)(0x30 + sym), 8);
    if (sym <= 255) return bw_put_huff(bw, (uint32_t)(0x190 + (sym - 144)), 9);
    if (sym <= 279) return bw_put_huff(bw, (uint32_t)(sym - 256), 7);
    return bw_put_huff(bw, (uint32_t)(0xC0 + (sym - 280)), 8);
}

static int deflate_match(BitWriter* bw, int length, int dist) {
    static const int len_base[29] = {
        3, 4, 5, 6, 7, 8, 9, 10, 11, 13, 15, 17, 19, 23, 27, 31,
        35, 43, 51, 59, 67, 83, 99, 115, 131, 163, 195, 227, 258
    };
    static const int len_ext[29] = {
        0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 2, 2, 2, 2,
        3, 3, 3, 3, 4, 4, 4, 4, 5, 5, 5, 5, 0
    };
    static const int dist_base[30] = {
        1, 2, 3, 4, 5, 7, 9, 13, 17, 25, 33, 49, 65, 97, 129, 193,
        257, 385, 513, 769, 1025, 1537, 2049, 3073, 4097, 6145, 8193, 12289, 16385, 24577
    };
    static const int dist_ext[30] = {
        0, 0, 0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 5, 5, 6, 6,
        7, 7, 8, 8, 9, 9, 10, 10, 11, 11, 12, 12, 13, 13
    };

    int li = 28;
    for (int i = 0; i < 28; i++) {
        if (length < len_base[i + 1]) { li = i; break; }
    }
    if (deflate_lit_len(bw, 257 + li) != 0) return -1;
    if (len_ext[li] > 0 && bw_put_lsb(bw, (uint32_t)(length - len_base[li]), len_ext[li]) != 0) {
        return -1;
    }

    int di = 29;
    for (int i = 0; i < 29; i++) {
        if (dist < dist_base[i + 1]) { di = i; break; }
    }
    if (bw_put_huff(bw, (uint32_t)di, 5) != 0) return -1;
    if (dist_ext[di] > 0 && bw_put_lsb(bw, (uint32_t)(dist - dist_base[di]), dist_ext[di]) != 0) {
        return -1;
    }
    return 0;
}

static uint32_t adler32_calc(const uint8_t* data, size_t len) {
    uint32_t s1 = 1, s2 = 0;
    for (size_t i = 0; i < len; i++) {
        s1 = (s1 + data[i]) % 65521u;
        s2 = (s2 + s1) % 65521u;
    }
    return (s2 << 16) | s1;
}

static int zlib_compress_fixed(const uint8_t* in, size_t len, ByteBuf* out) {
    out->len = 0;
    if (buf_push_u8(out, 0x78) != 0 || buf_push_u8(out, 0x01) != 0) return -1;

    BitWriter bw = {out, 0, 0};
    if (bw_put_lsb(&bw, 1, 1) != 0 || bw_put_lsb(&bw, 1, 2) != 0) return -1;

    enum { HASH_SZ = 32768 };
    int32_t* head = malloc(HASH_SZ * sizeof(int32_t));
    if (!head) return -1;
    for (int i = 0; i < HASH_SZ; i++) head[i] = -1;

    size_t pos = 0;
    while (pos < len) {
        int best_len = 0;
        int best_dist = 0;
        if (pos + 3 <= len) {
            uint32_t h = (((uint32_t)in[pos] << 10) ^
                          ((uint32_t)in[pos + 1] << 5) ^
                          (uint32_t)in[pos + 2]) & (HASH_SZ - 1);
            int32_t cand = head[h];
            head[h] = (int32_t)pos;
            if (cand >= 0 && pos - (size_t)cand <= 32768u) {
                size_t dist = pos - (size_t)cand;
                int mlen = 0;
                size_t max_m = len - pos;
                if (max_m > 258) max_m = 258;
                while ((size_t)mlen < max_m && in[(size_t)cand + (size_t)mlen] == in[pos + (size_t)mlen]) {
                    mlen++;
                }
                if (mlen >= 3) {
                    best_len = mlen;
                    best_dist = (int)dist;
                }
            }
        }
        if (best_len >= 3) {
            if (deflate_match(&bw, best_len, best_dist) != 0) { free(head); return -1; }
            for (int k = 1; k < best_len && pos + (size_t)k + 3 <= len; k++) {
                size_t p2 = pos + (size_t)k;
                uint32_t h2 = (((uint32_t)in[p2] << 10) ^
                               ((uint32_t)in[p2 + 1] << 5) ^
                               (uint32_t)in[p2 + 2]) & (HASH_SZ - 1);
                head[h2] = (int32_t)p2;
            }
            pos += (size_t)best_len;
        } else {
            if (deflate_lit_len(&bw, in[pos]) != 0) { free(head); return -1; }
            pos++;
        }
    }
    free(head);

    if (deflate_lit_len(&bw, 256) != 0 || bw_flush(&bw) != 0) return -1;
    if (buf_push_be32(out, adler32_calc(in, len)) != 0) return -1;
    return 0;
}

static int write_chunk(FILE* f, const char type[4], const uint8_t* data, uint32_t len) {
    uint8_t hdr[8];
    hdr[0] = (uint8_t)(len >> 24); hdr[1] = (uint8_t)(len >> 16);
    hdr[2] = (uint8_t)(len >> 8);  hdr[3] = (uint8_t)len;
    memcpy(hdr + 4, type, 4);

    uint32_t crc = 0xFFFFFFFFu;
    for (int i = 0; i < 4; i++) {
        crc ^= (uint8_t)type[i];
        for (int b = 0; b < 8; b++) crc = (crc & 1u) ? ((crc >> 1) ^ 0xEDB88320u) : (crc >> 1);
    }
    for (uint32_t i = 0; i < len; i++) {
        crc ^= data[i];
        for (int b = 0; b < 8; b++) crc = (crc & 1u) ? ((crc >> 1) ^ 0xEDB88320u) : (crc >> 1);
    }
    crc ^= 0xFFFFFFFFu;

    uint8_t crc_be[4] = {
        (uint8_t)(crc >> 24), (uint8_t)(crc >> 16), (uint8_t)(crc >> 8), (uint8_t)crc
    };
    if (fwrite(hdr, 1, 8, f) != 8) return -1;
    if (len > 0 && fwrite(data, 1, len, f) != len) return -1;
    if (fwrite(crc_be, 1, 4, f) != 4) return -1;
    return 0;
}

static int write_fctl(FILE* f, uint32_t seq) {
    uint8_t d[26] = {0};
    d[0] = (uint8_t)(seq >> 24); d[1] = (uint8_t)(seq >> 16);
    d[2] = (uint8_t)(seq >> 8);  d[3] = (uint8_t)seq;
    d[4] = (uint8_t)(VIZ_W >> 24); d[5] = (uint8_t)(VIZ_W >> 16);
    d[6] = (uint8_t)(VIZ_W >> 8);  d[7] = (uint8_t)VIZ_W;
    d[8] = (uint8_t)(VIZ_H >> 24); d[9] = (uint8_t)(VIZ_H >> 16);
    d[10] = (uint8_t)(VIZ_H >> 8); d[11] = (uint8_t)VIZ_H;
    /* delay = 5 / 100 s (50 ms/frame -> 1.2 s full 0->max->0 loop) */
    d[20] = 0; d[21] = 5;
    d[22] = 0; d[23] = 100;
    d[24] = 0; /* APNG_DISPOSE_OP_NONE */
    d[25] = 0; /* APNG_BLEND_OP_SOURCE */
    return write_chunk(f, "fcTL", d, 26);
}

static void filter_up_scanlines(const uint8_t* fb, uint8_t* out) {
    const size_t stride = (size_t)VIZ_W * 3;
    for (int y = 0; y < VIZ_H; y++) {
        const uint8_t* cur = fb + (size_t)y * stride;
        const uint8_t* prev = (y > 0) ? (cur - stride) : NULL;
        uint8_t* dst = out + (size_t)y * (stride + 1);
        dst[0] = 2; /* PNG Up filter */
        for (size_t x = 0; x < stride; x++) {
            dst[1 + x] = (uint8_t)(cur[x] - (prev ? prev[x] : 0));
        }
    }
}

/* =========================================================================
 * Main Structural APNG Render Entrypoint
 * ========================================================================= */

typedef struct {
    size_t n_pts;
    double x[VIZ_MAX_STATIONS];
    double px[VIZ_MAX_STATIONS], py[VIZ_MAX_STATIONS], pz[VIZ_MAX_STATIONS];
    double ux[VIZ_MAX_STATIONS], uy[VIZ_MAX_STATIONS], uz[VIZ_MAX_STATIONS];
    double force_norm[VIZ_MAX_STATIONS];
} VizMemberCurve;

int example_render_apng(const StressModel* model, size_t case_idx, const char* out_path) {
    if (!model || !out_path || case_idx >= stress_model_get_num_load_cases(model)) {
        fprintf(stderr, "Error: invalid model, load case, or output path for APNG.\n");
        return -1;
    }
    int nj = stress_model_get_num_joints(model);
    int nm = stress_model_get_num_members(model);
    if (nj <= 0) {
        fprintf(stderr, "Error: model has no joints to render.\n");
        return -1;
    }
    const double* d6 = stress_model_get_case_displacements_6(model, case_idx);
    const double* r6 = stress_model_get_case_reactions_6(model, case_idx);
    const double* mf12 = stress_model_get_case_member_forces_12(model, case_idx);
    if (!d6 || !r6 || (nm > 0 && !mf12)) {
        fprintf(stderr, "Error: model must be solved before rendering APNG.\n");
        return -1;
    }

    double* xy_uv = calloc((size_t)nj * 2, sizeof(double));
    double* xz_uv = calloc((size_t)nj * 2, sizeof(double));
    double* j_xyz = calloc((size_t)nj * 3, sizeof(double));
    VizMemberCurve* curves = nm > 0 ? calloc((size_t)nm, sizeof(VizMemberCurve)) : NULL;
    uint8_t* fb = malloc((size_t)VIZ_W * VIZ_H * 3);
    uint8_t* filt = malloc((size_t)VIZ_H * ((size_t)VIZ_W * 3 + 1));
    if (!xy_uv || !xz_uv || !j_xyz || (nm > 0 && !curves) || !fb || !filt) {
        free(xy_uv); free(xz_uv); free(j_xyz); free(curves); free(fb); free(filt);
        fprintf(stderr, "Error: out of memory allocating APNG buffers.\n");
        return -1;
    }

    if (stress_model_project_joints(model, case_idx, 0.0, STRESS_VIEW_XY, xy_uv) != 0 ||
        stress_model_project_joints(model, case_idx, 0.0, STRESS_VIEW_XZ, xz_uv) != 0) {
        free(xy_uv); free(xz_uv); free(j_xyz); free(curves); free(fb); free(filt);
        return -1;
    }

    double f_disp = 1.0;
    int found_ratio = 0;
    for (int i = 0; i < nj; i++) {
        const Joint* j = stress_model_get_joint(model, i);
        j_xyz[i * 3 + 0] = xy_uv[i * 2 + 0];
        j_xyz[i * 3 + 1] = xy_uv[i * 2 + 1];
        j_xyz[i * 3 + 2] = -xz_uv[i * 2 + 1];
        if (!found_ratio) {
            if (fabs(stress_joint_get_x(j)) > 1e-12) {
                f_disp = j_xyz[i * 3 + 0] / stress_joint_get_x(j);
                found_ratio = 1;
            } else if (fabs(stress_joint_get_y(j)) > 1e-12) {
                f_disp = j_xyz[i * 3 + 1] / stress_joint_get_y(j);
                found_ratio = 1;
            } else if (fabs(stress_joint_get_z(j)) > 1e-12) {
                f_disp = j_xyz[i * 3 + 2] / stress_joint_get_z(j);
                found_ratio = 1;
            }
        }
    }
    if (!found_ratio) {
        f_disp = stress_convert_value(
            1.0, 1, 0, STRESS_DIM_L_OVER_F,
            stress_model_get_input_length_unit(model),
            stress_model_get_input_force_unit(model),
            stress_model_get_input_angle_unit(model),
            stress_model_get_output_length_unit(model),
            stress_model_get_output_force_unit(model),
            stress_model_get_output_angle_unit(model));
    }
    double f_force = stress_convert_value(
        1.0, 0, 1, STRESS_DIM_F_OVER_L,
        stress_model_get_input_length_unit(model),
        stress_model_get_input_force_unit(model),
        stress_model_get_input_angle_unit(model),
        stress_model_get_output_length_unit(model),
        stress_model_get_output_force_unit(model),
        stress_model_get_output_angle_unit(model));
    double f_stress = f_force / (f_disp * f_disp);

    CamMode cam = pick_camera(model, j_xyz, nj);

    const char* mtype = stress_model_get_type(model);
    int is_truss = (mtype && (strncmp(mtype, "PLANE TRUSS", 11) == 0 ||
                              strncmp(mtype, "SPACE TRUSS", 11) == 0));

    double max_force_mag = 0.0;
    double max_moment_mag = 0.0;
    for (int mi = 0; mi < nm; mi++) {
        const Member* mem = stress_model_get_member(model, mi);
        int j1 = find_j_idx(model, stress_member_get_j1_id(mem));
        int j2 = find_j_idx(model, stress_member_get_j2_id(mem));
        if (j1 < 0 || j2 < 0) continue;

        double dx = j_xyz[j2 * 3 + 0] - j_xyz[j1 * 3 + 0];
        double dy = j_xyz[j2 * 3 + 1] - j_xyz[j1 * 3 + 1];
        double dz = j_xyz[j2 * 3 + 2] - j_xyz[j1 * 3 + 2];
        double L = sqrt(dx * dx + dy * dy + dz * dz);
        if (L <= 1e-12) continue;

        StressSegmentForce st[VIZ_MAX_STATIONS];
        size_t n_st = stress_model_eval_member_segments(model, case_idx, mi, VIZ_STATIONS,
                                                        st, VIZ_MAX_STATIONS);
        if (n_st < 2) {
            n_st = 2;
            st[0].x = 0.0; st[1].x = L;
            for (int k = 0; k < 6; k++) {
                st[0].forces[k] = mf12[mi * 12 + k] * (k < 3 ? 1.0 : 1.0);
                st[1].forces[k] = mf12[mi * 12 + 6 + k];
            }
        }
        curves[mi].n_pts = n_st;

        double R[3][3];
        build_rot_3d(dx, dy, dz, L, stress_member_get_beta(mem), R);

        double u1_loc[3] = {0}, u2_loc[3] = {0};
        for (int r = 0; r < 3; r++) {
            for (int c = 0; c < 3; c++) {
                u1_loc[r] += R[r][c] * d6[j1 * 6 + c];
                u2_loc[r] += R[r][c] * d6[j2 * 6 + c];
            }
        }

        double E_out = stress_member_get_E(mem) * f_stress;
        double iy_out = stress_member_get_iy(mem) * pow(f_disp, 4);
        double iz_out = stress_member_get_iz(mem) * pow(f_disp, 4);

        double wy[VIZ_MAX_STATIONS] = {0}, wz[VIZ_MAX_STATIONS] = {0};
        if (!is_truss && E_out > 0.0 && iz_out > 0.0) {
            double slope = 0.0;
            for (size_t s = 1; s < n_st; s++) {
                double h = st[s].x - st[s - 1].x;
                double k0 = st[s - 1].forces[5] / (E_out * iz_out);
                double k1 = st[s].forces[5] / (E_out * iz_out);
                double slope_next = slope + 0.5 * (k0 + k1) * h;
                wy[s] = wy[s - 1] + 0.5 * (slope + slope_next) * h;
                slope = slope_next;
            }
            double wy0 = wy[0], wy1 = wy[n_st - 1];
            for (size_t s = 0; s < n_st; s++) {
                double xi = st[s].x / L;
                double lin = u1_loc[1] * (1.0 - xi) + u2_loc[1] * xi;
                wy[s] = wy[s] - (wy0 * (1.0 - xi) + wy1 * xi) + lin;
            }
        } else {
            for (size_t s = 0; s < n_st; s++) {
                double xi = st[s].x / L;
                wy[s] = u1_loc[1] * (1.0 - xi) + u2_loc[1] * xi;
            }
        }

        if (!is_truss && E_out > 0.0 && iy_out > 0.0) {
            double slope = 0.0;
            for (size_t s = 1; s < n_st; s++) {
                double h = st[s].x - st[s - 1].x;
                double k0 = -st[s - 1].forces[4] / (E_out * iy_out);
                double k1 = -st[s].forces[4] / (E_out * iy_out);
                double slope_next = slope + 0.5 * (k0 + k1) * h;
                wz[s] = wz[s - 1] + 0.5 * (slope + slope_next) * h;
                slope = slope_next;
            }
            double wz0 = wz[0], wz1 = wz[n_st - 1];
            for (size_t s = 0; s < n_st; s++) {
                double xi = st[s].x / L;
                double lin = u1_loc[2] * (1.0 - xi) + u2_loc[2] * xi;
                wz[s] = wz[s] - (wz0 * (1.0 - xi) + wz1 * xi) + lin;
            }
        } else {
            for (size_t s = 0; s < n_st; s++) {
                double xi = st[s].x / L;
                wz[s] = u1_loc[2] * (1.0 - xi) + u2_loc[2] * xi;
            }
        }

        for (size_t s = 0; s < n_st; s++) {
            double xi = st[s].x / L;
            double wx = u1_loc[0] * (1.0 - xi) + u2_loc[0] * xi;
            curves[mi].x[s] = st[s].x;
            curves[mi].px[s] = j_xyz[j1 * 3 + 0] + xi * dx;
            curves[mi].py[s] = j_xyz[j1 * 3 + 1] + xi * dy;
            curves[mi].pz[s] = j_xyz[j1 * 3 + 2] + xi * dz;
            curves[mi].ux[s] = R[0][0] * wx + R[1][0] * wy[s] + R[2][0] * wz[s];
            curves[mi].uy[s] = R[0][1] * wx + R[1][1] * wy[s] + R[2][1] * wz[s];
            curves[mi].uz[s] = R[0][2] * wx + R[1][2] * wy[s] + R[2][2] * wz[s];

            double fmag = sqrt(st[s].forces[0] * st[s].forces[0] +
                               st[s].forces[1] * st[s].forces[1] +
                               st[s].forces[2] * st[s].forces[2]);
            double mmag = sqrt(st[s].forces[3] * st[s].forces[3] +
                               st[s].forces[4] * st[s].forces[4] +
                               st[s].forces[5] * st[s].forces[5]);
            if (fmag > max_force_mag) max_force_mag = fmag;
            if (mmag > max_moment_mag) max_moment_mag = mmag;
        }
    }

    /* Normalize member force intensity */
    double norm_denom = (max_moment_mag > 1e-12 || max_force_mag > 1e-12) ? 1.0 : 1.0;
    (void)norm_denom;
    for (int mi = 0; mi < nm; mi++) {
        const Member* mem = stress_model_get_member(model, mi);
        int j1 = find_j_idx(model, stress_member_get_j1_id(mem));
        int j2 = find_j_idx(model, stress_member_get_j2_id(mem));
        if (j1 < 0 || j2 < 0 || curves[mi].n_pts == 0) continue;
        double dx = j_xyz[j2 * 3 + 0] - j_xyz[j1 * 3 + 0];
        double dy = j_xyz[j2 * 3 + 1] - j_xyz[j1 * 3 + 1];
        double dz = j_xyz[j2 * 3 + 2] - j_xyz[j1 * 3 + 2];
        double L = sqrt(dx * dx + dy * dy + dz * dz);
        StressSegmentForce st[VIZ_MAX_STATIONS];
        size_t n_st = stress_model_eval_member_segments(model, case_idx, mi, VIZ_STATIONS,
                                                        st, VIZ_MAX_STATIONS);
        for (size_t s = 0; s < curves[mi].n_pts; s++) {
            double fmag = 0.0, mmag = 0.0;
            if (n_st == curves[mi].n_pts) {
                fmag = sqrt(st[s].forces[0] * st[s].forces[0] +
                            st[s].forces[1] * st[s].forces[1] +
                            st[s].forces[2] * st[s].forces[2]);
                mmag = sqrt(st[s].forces[3] * st[s].forces[3] +
                            st[s].forces[4] * st[s].forces[4] +
                            st[s].forces[5] * st[s].forces[5]);
            }
            double rf = (max_force_mag > 1e-12) ? (fmag / max_force_mag) : 0.0;
            double rm = (max_moment_mag > 1e-12) ? (mmag / max_moment_mag) : 0.0;
            double val = (rf > rm) ? rf : rm;
            (void)L;
            curves[mi].force_norm[s] = val;
        }
    }

    /* Compute 2D world bounds and displacement magnification */
    double min_u = 0, max_u = 0, min_v = 0, max_v = 0;
    double max_joint_disp_3d = 0.0;
    double max_proj_disp = 0.0;
    for (int i = 0; i < nj; i++) {
        double u, v, du, dv;
        project_vec(cam, j_xyz[i * 3 + 0], j_xyz[i * 3 + 1], j_xyz[i * 3 + 2], &u, &v);
        project_vec(cam, d6[i * 6 + 0], d6[i * 6 + 1], d6[i * 6 + 2], &du, &dv);
        if (i == 0 || u < min_u) min_u = u;
        if (i == 0 || u > max_u) max_u = u;
        if (i == 0 || v < min_v) min_v = v;
        if (i == 0 || v > max_v) max_v = v;
        double dm = sqrt(d6[i * 6 + 0] * d6[i * 6 + 0] +
                         d6[i * 6 + 1] * d6[i * 6 + 1] +
                         d6[i * 6 + 2] * d6[i * 6 + 2]);
        if (dm > max_joint_disp_3d) max_joint_disp_3d = dm;
        double pd = hypot(du, dv);
        if (pd > max_proj_disp) max_proj_disp = pd;
    }
    for (int mi = 0; mi < nm; mi++) {
        for (size_t s = 0; s < curves[mi].n_pts; s++) {
            double du, dv;
            project_vec(cam, curves[mi].ux[s], curves[mi].uy[s], curves[mi].uz[s], &du, &dv);
            double pd = hypot(du, dv);
            if (pd > max_proj_disp) max_proj_disp = pd;
        }
    }

    double span_u = max_u - min_u;
    double span_v = max_v - min_v;
    double span = (span_u > span_v) ? span_u : span_v;
    if (span < 1e-6) span = 1.0;

    double disp_scale = (max_proj_disp > 1e-12) ? ((0.14 * span) / max_proj_disp) : 0.0;
    double pad_u = 0.16 * span, pad_v = 0.18 * span;
    double view_u0 = min_u - pad_u, view_u1 = max_u + pad_u;
    double view_v0 = min_v - pad_v, view_v1 = max_v + pad_v;

    const int plot_x0 = 36, plot_y0 = 56, plot_w = VIZ_W - 72, plot_h = VIZ_H - 122;
    double sx = (double)plot_w / (view_u1 - view_u0);
    double sy = (double)plot_h / (view_v1 - view_v0);
    double px_scale = (sx < sy) ? sx : sy;
    double mid_u = 0.5 * (view_u0 + view_u1);
    double mid_v = 0.5 * (view_v0 + view_v1);
    double scr_cx = plot_x0 + 0.5 * plot_w;
    double scr_cy = plot_y0 + 0.5 * plot_h;

    /* Max reaction & applied force for arrow scaling */
    double max_react = 0.0;
    for (int i = 0; i < nj; i++) {
        double rm = sqrt(r6[i * 6 + 0] * r6[i * 6 + 0] +
                         r6[i * 6 + 1] * r6[i * 6 + 1] +
                         r6[i * 6 + 2] * r6[i * 6 + 2]);
        if (rm > max_react) max_react = rm;
    }
    int njl = stress_model_get_case_num_joint_loads(model, case_idx);
    double max_jload = 0.0;
    for (int i = 0; i < njl; i++) {
        const JointLoad* jl = stress_model_get_case_joint_load(model, case_idx, i);
        if (jl && stress_joint_load_get_type(jl) == 'F') {
            double fm = fabs(stress_joint_load_get_magnitude(jl)) * f_force;
            if (fm > max_jload) max_jload = fm;
        }
    }
    double arrow_ref = (max_react > max_jload) ? max_react : max_jload;

    /* Open output file and write APNG */
    FILE* fp = fopen(out_path, "wb");
    if (!fp) {
        free(xy_uv); free(xz_uv); free(j_xyz); free(curves); free(fb); free(filt);
        fprintf(stderr, "Error: cannot open '%s' for writing.\n", out_path);
        return -1;
    }

    static const uint8_t png_sig[8] = {137, 80, 78, 71, 13, 10, 26, 10};
    if (fwrite(png_sig, 1, 8, fp) != 8) {
        fclose(fp);
        free(xy_uv); free(xz_uv); free(j_xyz); free(curves); free(fb); free(filt);
        return -1;
    }

    uint8_t ihdr[13] = {
        (uint8_t)(VIZ_W >> 24), (uint8_t)(VIZ_W >> 16), (uint8_t)(VIZ_W >> 8), (uint8_t)VIZ_W,
        (uint8_t)(VIZ_H >> 24), (uint8_t)(VIZ_H >> 16), (uint8_t)(VIZ_H >> 8), (uint8_t)VIZ_H,
        8, 2, 0, 0, 0 /* 8-bit RGB */
    };
    uint8_t actl[8] = {
        0, 0, 0, VIZ_FRAMES,
        0, 0, 0, 0 /* loop infinitely */
    };

    int io_err = (write_chunk(fp, "IHDR", ihdr, 13) != 0) ||
                 (write_chunk(fp, "acTL", actl, 8) != 0);

    ByteBuf zbuf = {0};
    ByteBuf fdat_buf = {0};
    uint32_t seq = 0;

    const Color bg = {15, 23, 42};
    const Color bar_bg = {30, 41, 59};
    const Color grid_c = {30, 41, 59};
    const Color ref_c = {100, 116, 139};
    const Color txt_hi = {241, 245, 249};
    const Color txt_lo = {148, 163, 184};
    const Color c_load = {251, 146, 60};
    const Color c_react = {52, 211, 153};
    const Color c_sup = {148, 163, 184};
    const Color c_node = {248, 250, 252};
    const Color c_node_b = {15, 23, 42};

    const char* title = stress_model_get_title(model);
    const char* ctitle = stress_model_get_load_case_title(model, case_idx);
    const char* lu = len_unit_str(stress_model_get_output_length_unit(model));
    const char* fu = force_unit_str(stress_model_get_output_force_unit(model));

    for (int f = 0; f < VIZ_FRAMES && !io_err; f++) {
        double alpha = 0.5 * (1.0 - cos((2.0 * VIZ_PI * (double)f) / (double)VIZ_FRAMES));

        /* 1. Clear background & subtle engineering grid */
        fill_rect(fb, 0, 0, VIZ_W, VIZ_H, bg);
        for (int gx = plot_x0; gx <= plot_x0 + plot_w; gx += 40) {
            fill_rect(fb, gx, plot_y0, 1, plot_h, grid_c);
        }
        for (int gy = plot_y0; gy <= plot_y0 + plot_h; gy += 40) {
            fill_rect(fb, plot_x0, gy, plot_w, 1, grid_c);
        }

        /* 2. Header & HUD bars */
        fill_rect(fb, 0, 0, VIZ_W, 46, bar_bg);
        fill_rect(fb, 0, VIZ_H - 54, VIZ_W, 54, bar_bg);

        char hdr_line[128];
        snprintf(hdr_line, sizeof(hdr_line), "%s",
                 (title && title[0]) ? title : "STRESS Solver");
        draw_text(fb, 18, 10, 2, txt_hi, hdr_line);

        char sub_line[128];
        snprintf(sub_line, sizeof(sub_line), "%s | CASE %zu%s%s",
                 (mtype && mtype[0]) ? mtype : "PLANE GRID",
                 case_idx + 1,
                 (ctitle && ctitle[0]) ? ": " : "",
                 (ctitle && ctitle[0]) ? ctitle : "");
        draw_text(fb, 18, 30, 1, txt_lo, sub_line);

        /* 3. Undeformed dashed reference members */
        for (int mi = 0; mi < nm; mi++) {
            const Member* mem = stress_model_get_member(model, mi);
            int j1 = find_j_idx(model, stress_member_get_j1_id(mem));
            int j2 = find_j_idx(model, stress_member_get_j2_id(mem));
            if (j1 < 0 || j2 < 0) continue;
            double u1, v1, u2, v2;
            project_vec(cam, j_xyz[j1 * 3 + 0], j_xyz[j1 * 3 + 1], j_xyz[j1 * 3 + 2], &u1, &v1);
            project_vec(cam, j_xyz[j2 * 3 + 0], j_xyz[j2 * 3 + 1], j_xyz[j2 * 3 + 2], &u2, &v2);
            double x1 = scr_cx + (u1 - mid_u) * px_scale;
            double y1 = scr_cy - (v1 - mid_v) * px_scale;
            double x2 = scr_cx + (u2 - mid_u) * px_scale;
            double y2 = scr_cy - (v2 - mid_v) * px_scale;
            draw_dashed_line(fb, x1, y1, x2, y2, ref_c, 0.45);
        }

        /* 4. Deformed elastic member curves colored by alpha * normalized force */
        for (int mi = 0; mi < nm; mi++) {
            const VizMemberCurve* cv = &curves[mi];
            if (cv->n_pts < 2) continue;
            for (size_t s = 0; s + 1 < cv->n_pts; s++) {
                double u0, v0, u1, v1;
                project_vec(cam,
                            cv->px[s] + alpha * disp_scale * cv->ux[s],
                            cv->py[s] + alpha * disp_scale * cv->uy[s],
                            cv->pz[s] + alpha * disp_scale * cv->uz[s],
                            &u0, &v0);
                project_vec(cam,
                            cv->px[s + 1] + alpha * disp_scale * cv->ux[s + 1],
                            cv->py[s + 1] + alpha * disp_scale * cv->uy[s + 1],
                            cv->pz[s + 1] + alpha * disp_scale * cv->uz[s + 1],
                            &u1, &v1);
                double sx0 = scr_cx + (u0 - mid_u) * px_scale;
                double sy0 = scr_cy - (v0 - mid_v) * px_scale;
                double sx1 = scr_cx + (u1 - mid_u) * px_scale;
                double sy1 = scr_cy - (v1 - mid_v) * px_scale;
                double fnorm = alpha * 0.5 * (cv->force_norm[s] + cv->force_norm[s + 1]);
                draw_capsule(fb, sx0, sy0, sx1, sy1, 2.4, force_heatmap(fnorm), 1.0);
            }
        }

        /* 5. Applied joint load arrows (amber) & support reactions (emerald) */
        if (arrow_ref > 1e-12 && alpha > 0.02) {
            for (int i = 0; i < njl; i++) {
                const JointLoad* jl = stress_model_get_case_joint_load(model, case_idx, i);
                if (!jl || stress_joint_load_get_type(jl) != 'F') continue;
                int ji = find_j_idx(model, stress_joint_load_get_jid(jl));
                if (ji < 0) continue;
                char ax = stress_joint_load_get_axis(jl);
                double mag = stress_joint_load_get_magnitude(jl) * f_force;
                double fx = (ax == 'X') ? mag : 0.0;
                double fy = (ax == 'Y') ? mag : 0.0;
                double fz = (ax == 'Z') ? mag : 0.0;

                double u, v, du, dv;
                project_vec(cam,
                            j_xyz[ji * 3 + 0] + alpha * disp_scale * d6[ji * 6 + 0],
                            j_xyz[ji * 3 + 1] + alpha * disp_scale * d6[ji * 6 + 1],
                            j_xyz[ji * 3 + 2] + alpha * disp_scale * d6[ji * 6 + 2],
                            &u, &v);
                project_vec(cam, fx, fy, fz, &du, &dv);
                double dlen = hypot(du, dv);
                if (dlen > 1e-9) {
                    double alen = 48.0 * alpha * (fabs(mag) / arrow_ref);
                    if (alen < 12.0 * alpha) alen = 12.0 * alpha;
                    double tx = scr_cx + (u - mid_u) * px_scale;
                    double ty = scr_cy - (v - mid_v) * px_scale;
                    double ax_x = (du / dlen) * alen;
                    double ax_y = -(dv / dlen) * alen;
                    draw_arrow(fb, tx - ax_x, ty - ax_y, tx, ty, c_load, 0.95);
                }
            }

            for (int i = 0; i < nj; i++) {
                double rx = r6[i * 6 + 0], ry = r6[i * 6 + 1], rz = r6[i * 6 + 2];
                double rmag = sqrt(rx * rx + ry * ry + rz * rz);
                if (rmag < 1e-6 * arrow_ref) continue;
                double u, v, du, dv;
                project_vec(cam,
                            j_xyz[i * 3 + 0] + alpha * disp_scale * d6[i * 6 + 0],
                            j_xyz[i * 3 + 1] + alpha * disp_scale * d6[i * 6 + 1],
                            j_xyz[i * 3 + 2] + alpha * disp_scale * d6[i * 6 + 2],
                            &u, &v);
                project_vec(cam, rx, ry, rz, &du, &dv);
                double dlen = hypot(du, dv);
                if (dlen > 1e-9) {
                    double alen = 44.0 * alpha * (rmag / arrow_ref);
                    if (alen < 10.0 * alpha) alen = 10.0 * alpha;
                    double sx = scr_cx + (u - mid_u) * px_scale;
                    double sy = scr_cy - (v - mid_v) * px_scale;
                    double ax_x = (du / dlen) * alen;
                    double ax_y = -(dv / dlen) * alen;
                    draw_arrow(fb, sx - ax_x, sy - ax_y, sx, sy, c_react, 0.9);
                }
            }
        }

        /* 6. Joints & support markers */
        for (int i = 0; i < nj; i++) {
            const Joint* j = stress_model_get_joint(model, i);
            double u, v;
            project_vec(cam,
                        j_xyz[i * 3 + 0] + alpha * disp_scale * d6[i * 6 + 0],
                        j_xyz[i * 3 + 1] + alpha * disp_scale * d6[i * 6 + 1],
                        j_xyz[i * 3 + 2] + alpha * disp_scale * d6[i * 6 + 2],
                        &u, &v);
            double sx = scr_cx + (u - mid_u) * px_scale;
            double sy = scr_cy - (v - mid_v) * px_scale;

            if (stress_joint_get_is_support(j)) {
                const char* rel = stress_joint_get_releases(j);
                if (rel && rel[0] != '\0') {
                    draw_capsule(fb, sx, sy + 4, sx - 6, sy + 13, 1.1, c_sup, 0.9);
                    draw_capsule(fb, sx, sy + 4, sx + 6, sy + 13, 1.1, c_sup, 0.9);
                    draw_capsule(fb, sx - 7, sy + 13, sx + 7, sy + 13, 1.1, c_sup, 0.9);
                } else {
                    fill_rect(fb, (int)(sx - 5), (int)(sy - 5), 11, 11, c_sup);
                }
            }
            draw_circle(fb, sx, sy, 3.8, c_node, c_node_b);
        }

        /* 7. Bottom HUD: Force colorbar + live phase & peak metrics */
        draw_text(fb, 18, VIZ_H - 44, 1, txt_lo, "FORCE");
        for (int bx = 0; bx < 140; bx++) {
            fill_rect(fb, 60 + bx, VIZ_H - 44, 1, 9, force_heatmap((double)bx / 139.0));
        }
        draw_text(fb, 60, VIZ_H - 30, 1, txt_lo, "0");
        draw_text(fb, 180, VIZ_H - 30, 1, txt_lo, "MAX");

        char hud_r[128];
        snprintf(hud_r, sizeof(hud_r), "PHASE: %3d%%  |  DISP: %.4f %s  |  MAX F: %.2f %s  |  MAX M: %.2f %s*%s",
                 (int)(alpha * 100.0 + 0.5),
                 alpha * max_joint_disp_3d, lu,
                 alpha * max_force_mag, fu,
                 alpha * max_moment_mag, fu, lu);
        draw_text(fb, 224, VIZ_H - 36, 1, txt_hi, hud_r);

        /* Legend swatches on top right */
        fill_rect(fb, VIZ_W - 185, 11, 8, 8, c_load);
        draw_text(fb, VIZ_W - 172, 11, 1, txt_lo, "LOAD");
        fill_rect(fb, VIZ_W - 125, 11, 8, 8, c_react);
        draw_text(fb, VIZ_W - 112, 11, 1, txt_lo, "REACTION");
        fill_rect(fb, VIZ_W - 185, 26, 8, 8, ref_c);
        draw_text(fb, VIZ_W - 172, 26, 1, txt_lo, "UNDEFORMED");

        /* 8. Filter and compress frame into APNG */
        filter_up_scanlines(fb, filt);
        if (zlib_compress_fixed(filt, (size_t)VIZ_H * ((size_t)VIZ_W * 3 + 1), &zbuf) != 0) {
            io_err = 1;
            break;
        }
        if (write_fctl(fp, seq++) != 0) { io_err = 1; break; }
        if (f == 0) {
            if (write_chunk(fp, "IDAT", zbuf.data, (uint32_t)zbuf.len) != 0) {
                io_err = 1;
                break;
            }
        } else {
            fdat_buf.len = 0;
            if (buf_push_be32(&fdat_buf, seq++) != 0 ||
                buf_push_bytes(&fdat_buf, zbuf.data, zbuf.len) != 0 ||
                write_chunk(fp, "fdAT", fdat_buf.data, (uint32_t)fdat_buf.len) != 0) {
                io_err = 1;
                break;
            }
        }
    }

    if (!io_err && write_chunk(fp, "IEND", NULL, 0) != 0) io_err = 1;

    fclose(fp);
    free(zbuf.data);
    free(fdat_buf.data);
    free(xy_uv);
    free(xz_uv);
    free(j_xyz);
    free(curves);
    free(fb);
    free(filt);
    return io_err ? -1 : 0;
}
