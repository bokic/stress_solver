/*
 * Shared pure-C11 3-panel structural visualization & Animated PNG (APNG) encoder
 * for the STRESS Solver examples:
 *   - Top Panel:         Dislocations, force heatmap, load & reaction arrows
 *   - Bottom-Left Panel: T (Transverse Shear Force) diagram (or N Axial on trusses)
 *   - Bottom-Right Panel: M (Bending Moment) diagram
 */

#include "example_viz.h"
#include <ctype.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define VIZ_W 1100
#define VIZ_H 760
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
        {'&', {0x0C, 0x12, 0x14, 0x08, 0x15, 0x12, 0x0D}},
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
        {'|', {0x04, 0x04, 0x04, 0x04, 0x04, 0x04, 0x04}},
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
 * Software 2D Rasterizer with Panel Clipping
 * ========================================================================= */

typedef struct {
    uint8_t r, g, b;
} Color;

typedef struct {
    int x0, y0, x1, y1;
    double mid_u, mid_v, scr_cx, scr_cy, px_scale;
} VizViewport;

static VizViewport make_viewport(int x0, int y0, int w, int h,
                                 double min_u, double max_u,
                                 double min_v, double max_v,
                                 double pad_frac, int top_header_px) {
    VizViewport vp;
    vp.x0 = x0;
    vp.y0 = y0;
    vp.x1 = x0 + w;
    vp.y1 = y0 + h;

    double span_u = max_u - min_u;
    double span_v = max_v - min_v;
    double span = (span_u > span_v) ? span_u : span_v;
    if (span < 1e-6) span = 1.0;

    double pad_u = pad_frac * span;
    double pad_v = pad_frac * span;
    double wu = (max_u - min_u) + 2.0 * pad_u;
    double wv = (max_v - min_v) + 2.0 * pad_v;
    int inner_h = h - top_header_px;
    if (inner_h < 20) inner_h = h;

    double sx = (double)w / wu;
    double sy = (double)inner_h / wv;
    vp.px_scale = (sx < sy) ? sx : sy;
    vp.mid_u = 0.5 * (min_u + max_u);
    vp.mid_v = 0.5 * (min_v + max_v);
    vp.scr_cx = x0 + 0.5 * w;
    vp.scr_cy = y0 + top_header_px + 0.5 * inner_h;
    return vp;
}

static void world_to_screen(const VizViewport* vp, double u, double v,
                            double* sx, double* sy) {
    *sx = vp->scr_cx + (u - vp->mid_u) * vp->px_scale;
    *sy = vp->scr_cy - (v - vp->mid_v) * vp->px_scale;
}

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

static void blend_px_clip(uint8_t* fb, int x, int y,
                          int cx0, int cy0, int cx1, int cy1,
                          Color c, double alpha) {
    if (x < cx0 || x >= cx1 || y < cy0 || y >= cy1 || alpha <= 0.0) return;
    if (x < 0 || x >= VIZ_W || y < 0 || y >= VIZ_H) return;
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

static void stroke_rect(uint8_t* fb, int x0, int y0, int w, int h, Color c) {
    fill_rect(fb, x0, y0, w, 1, c);
    fill_rect(fb, x0, y0 + h - 1, w, 1, c);
    fill_rect(fb, x0, y0, 1, h, c);
    fill_rect(fb, x0 + w - 1, y0, 1, h, c);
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

static void draw_capsule_clip(uint8_t* fb, const VizViewport* vp,
                              double x0, double y0, double x1, double y1,
                              double radius, Color c, double alpha) {
    int cx0 = vp ? vp->x0 : 0, cy0 = vp ? vp->y0 : 0;
    int cx1 = vp ? vp->x1 : VIZ_W, cy1 = vp ? vp->y1 : VIZ_H;
    double dx = x1 - x0, dy = y1 - y0;
    double len2 = dx * dx + dy * dy;
    int minx = (int)floor((x0 < x1 ? x0 : x1) - radius - 1.5);
    int maxx = (int)ceil((x0 > x1 ? x0 : x1) + radius + 1.5);
    int miny = (int)floor((y0 < y1 ? y0 : y1) - radius - 1.5);
    int maxy = (int)ceil((y0 > y1 ? y0 : y1) + radius + 1.5);
    if (minx < cx0) minx = cx0;
    if (miny < cy0) miny = cy0;
    if (maxx >= cx1) maxx = cx1 - 1;
    if (maxy >= cy1) maxy = cy1 - 1;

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
                blend_px_clip(fb, px, py, cx0, cy0, cx1, cy1, c, alpha * cov);
            }
        }
    }
}

static void fill_tri_clip(uint8_t* fb, const VizViewport* vp,
                          double x0, double y0, double x1, double y1,
                          double x2, double y2, Color c, double alpha) {
    double area = (x1 - x0) * (y2 - y0) - (y1 - y0) * (x2 - x0);
    if (fabs(area) < 1e-6) return;
    if (area < 0.0) {
        double tx = x1, ty = y1;
        x1 = x2; y1 = y2;
        x2 = tx; y2 = ty;
        area = -area;
    }
    int minx = (int)floor(fmin(x0, fmin(x1, x2)));
    int maxx = (int)ceil(fmax(x0, fmax(x1, x2)));
    int miny = (int)floor(fmin(y0, fmin(y1, y2)));
    int maxy = (int)ceil(fmax(y0, fmax(y1, y2)));
    if (minx < vp->x0) minx = vp->x0;
    if (miny < vp->y0) miny = vp->y0;
    if (maxx >= vp->x1) maxx = vp->x1 - 1;
    if (maxy >= vp->y1) maxy = vp->y1 - 1;

    for (int py = miny; py <= maxy; py++) {
        double cy = (double)py + 0.5;
        for (int px = minx; px <= maxx; px++) {
            double cx = (double)px + 0.5;
            double w0 = (x1 - x0) * (cy - y0) - (y1 - y0) * (cx - x0);
            double w1 = (x2 - x1) * (cy - y1) - (y2 - y1) * (cx - x1);
            double w2 = (x0 - x2) * (cy - y2) - (y0 - y2) * (cx - x2);
            if (w0 >= 0.0 && w1 >= 0.0 && w2 >= 0.0) {
                blend_px_clip(fb, px, py, vp->x0, vp->y0, vp->x1, vp->y1, c, alpha);
            }
        }
    }
}

static void fill_quad_clip(uint8_t* fb, const VizViewport* vp,
                           double x0, double y0, double x1, double y1,
                           double x2, double y2, double x3, double y3,
                           Color c, double alpha) {
    fill_tri_clip(fb, vp, x0, y0, x1, y1, x2, y2, c, alpha);
    fill_tri_clip(fb, vp, x0, y0, x2, y2, x3, y3, c, alpha);
}

static void draw_dashed_line_clip(uint8_t* fb, const VizViewport* vp,
                                  double x0, double y0, double x1, double y1,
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
        draw_capsule_clip(fb, vp,
                          x0 + t0 * (x1 - x0), y0 + t0 * (y1 - y0),
                          x0 + t1 * (x1 - x0), y0 + t1 * (y1 - y0),
                          0.75, c, alpha);
    }
}

static void draw_circle_clip(uint8_t* fb, const VizViewport* vp,
                             double cx, double cy, double r,
                             Color fill, Color border) {
    int cx0 = vp ? vp->x0 : 0, cy0 = vp ? vp->y0 : 0;
    int cx1 = vp ? vp->x1 : VIZ_W, cy1 = vp ? vp->y1 : VIZ_H;
    int minx = (int)floor(cx - r - 2.0), maxx = (int)ceil(cx + r + 2.0);
    int miny = (int)floor(cy - r - 2.0), maxy = (int)ceil(cy + r + 2.0);
    for (int py = miny; py <= maxy; py++) {
        for (int px = minx; px <= maxx; px++) {
            double d = hypot((double)px - cx, (double)py - cy);
            if (d <= r - 0.5) {
                blend_px_clip(fb, px, py, cx0, cy0, cx1, cy1, fill, 1.0);
            } else if (d <= r + 1.0) {
                double a = (r + 1.0 - d) / 1.5;
                blend_px_clip(fb, px, py, cx0, cy0, cx1, cy1, border, a);
            }
        }
    }
}

static void draw_arrow_clip(uint8_t* fb, const VizViewport* vp,
                            double x0, double y0, double x1, double y1,
                            Color c, double alpha) {
    double dx = x1 - x0, dy = y1 - y0;
    double len = hypot(dx, dy);
    if (len < 3.0) return;
    draw_capsule_clip(fb, vp, x0, y0, x1, y1, 1.25, c, alpha);
    double ux = dx / len, uy = dy / len;
    double head = (len < 16.0) ? (0.45 * len) : 8.0;
    double wing = 0.52 * head;
    double bx = x1 - head * ux, by = y1 - head * uy;
    draw_capsule_clip(fb, vp, x1, y1, bx - wing * uy, by + wing * ux, 1.15, c, alpha);
    draw_capsule_clip(fb, vp, x1, y1, bx + wing * uy, by - wing * ux, 1.15, c, alpha);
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

    enum { HASH_SZ = 32768, WIN_SZ = 32768, MAX_CHAIN = 32 };
    int32_t* head = malloc(HASH_SZ * sizeof(int32_t));
    int32_t* prev = malloc(WIN_SZ * sizeof(int32_t));
    if (!head || !prev) { free(head); free(prev); return -1; }
    for (int i = 0; i < HASH_SZ; i++) head[i] = -1;
    for (int i = 0; i < WIN_SZ; i++) prev[i] = -1;

    size_t pos = 0;
    while (pos < len) {
        int best_len = 0;
        int best_dist = 0;
        if (pos + 3 <= len) {
            uint32_t h = (((uint32_t)in[pos] << 10) ^
                          ((uint32_t)in[pos + 1] << 5) ^
                          (uint32_t)in[pos + 2]) & (HASH_SZ - 1);
            int32_t cand = head[h];
            prev[pos & (WIN_SZ - 1)] = cand;
            head[h] = (int32_t)pos;

            int chain = 0;
            size_t max_m = len - pos;
            if (max_m > 258) max_m = 258;
            while (cand >= 0 && chain < MAX_CHAIN) {
                size_t dist = pos - (size_t)cand;
                if (dist == 0 || dist > WIN_SZ) break;
                if ((size_t)best_len >= max_m ||
                    in[(size_t)cand + (size_t)best_len] == in[pos + (size_t)best_len]) {
                    int mlen = 0;
                    while ((size_t)mlen < max_m &&
                           in[(size_t)cand + (size_t)mlen] == in[pos + (size_t)mlen]) {
                        mlen++;
                    }
                    if (mlen >= 3 && mlen > best_len) {
                        best_len = mlen;
                        best_dist = (int)dist;
                        if ((size_t)best_len == max_m) break;
                    }
                }
                cand = prev[(size_t)cand & (WIN_SZ - 1)];
                chain++;
            }
        }
        if (best_len >= 3) {
            if (deflate_match(&bw, best_len, best_dist) != 0) {
                free(head); free(prev); return -1;
            }
            for (int k = 1; k < best_len && pos + (size_t)k + 3 <= len; k++) {
                size_t p2 = pos + (size_t)k;
                uint32_t h2 = (((uint32_t)in[p2] << 10) ^
                               ((uint32_t)in[p2 + 1] << 5) ^
                               (uint32_t)in[p2 + 2]) & (HASH_SZ - 1);
                prev[p2 & (WIN_SZ - 1)] = head[h2];
                head[h2] = (int32_t)p2;
            }
            pos += (size_t)best_len;
        } else {
            if (deflate_lit_len(&bw, in[pos]) != 0) {
                free(head); free(prev); return -1;
            }
            pos++;
        }
    }
    free(head);
    free(prev);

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

static int write_fctl_rect(FILE* f, uint32_t seq, int w, int h,
                           int x_off, int y_off, uint8_t blend_op) {
    uint8_t d[26] = {0};
    d[0] = (uint8_t)(seq >> 24); d[1] = (uint8_t)(seq >> 16);
    d[2] = (uint8_t)(seq >> 8);  d[3] = (uint8_t)seq;
    d[4] = (uint8_t)(w >> 24);   d[5] = (uint8_t)(w >> 16);
    d[6] = (uint8_t)(w >> 8);    d[7] = (uint8_t)w;
    d[8] = (uint8_t)(h >> 24);   d[9] = (uint8_t)(h >> 16);
    d[10] = (uint8_t)(h >> 8);   d[11] = (uint8_t)h;
    d[12] = (uint8_t)(x_off >> 24); d[13] = (uint8_t)(x_off >> 16);
    d[14] = (uint8_t)(x_off >> 8);  d[15] = (uint8_t)x_off;
    d[16] = (uint8_t)(y_off >> 24); d[17] = (uint8_t)(y_off >> 16);
    d[18] = (uint8_t)(y_off >> 8);  d[19] = (uint8_t)y_off;
    /* delay = 5 / 100 s (50 ms/frame -> 1.2 s full 0->max->0 loop) */
    d[20] = 0; d[21] = 5;
    d[22] = 0; d[23] = 100;
    d[24] = 0;        /* APNG_DISPOSE_OP_NONE */
    d[25] = blend_op; /* 0=SOURCE, 1=OVER */
    return write_chunk(f, "fcTL", d, 26);
}

static void filter_indexed_subframe(const uint8_t* sub, int w, int h,
                                    int is_delta, uint8_t* out) {
    for (int y = 0; y < h; y++) {
        const uint8_t* cur = sub + (size_t)y * (size_t)w;
        const uint8_t* prev = (y > 0) ? (cur - w) : NULL;
        uint8_t* dst = out + (size_t)y * ((size_t)w + 1);

        int z_none = 0, z_sub = 0, z_up = 0;
        for (int x = 0; x < w; x++) {
            uint8_t c = cur[x];
            if (c == 0) z_none++;
            if (!is_delta && (uint8_t)(c - (x > 0 ? cur[x - 1] : 0)) == 0) z_sub++;
            if ((uint8_t)(c - (prev ? prev[x] : 0)) == 0) z_up++;
        }

        uint8_t ftype = 0;
        int best_z = z_none;
        if (z_up > best_z) { best_z = z_up; ftype = 2; }
        if (!is_delta && z_sub > best_z) { ftype = 1; }

        dst[0] = ftype;
        if (ftype == 0) {
            memcpy(dst + 1, cur, (size_t)w);
        } else if (ftype == 1) {
            for (int x = 0; x < w; x++) {
                dst[1 + x] = (uint8_t)(cur[x] - (x > 0 ? cur[x - 1] : 0));
            }
        } else {
            for (int x = 0; x < w; x++) {
                dst[1 + x] = (uint8_t)(cur[x] - (prev ? prev[x] : 0));
            }
        }
    }
}

/* =========================================================================
 * 256-Color Engineered Palette & Fast 5-5-5 LUT Quantizer
 * ========================================================================= */

typedef struct {
    uint8_t pal[256][3];
    uint8_t lut[32 * 32 * 32];
} VizPalette;

static void init_viz_palette(VizPalette* vp) {
    int n = 0;
    /* Index 0 reserved for transparent delta pixel */
    vp->pal[n][0] = 0; vp->pal[n][1] = 0; vp->pal[n][2] = 0; n++;

    static const Color exact[18] = {
        {15, 23, 42},    /* bg */
        {30, 41, 59},    /* bar_bg */
        {18, 27, 48},    /* panel_bg */
        {24, 35, 58},    /* panel_hdr */
        {51, 65, 85},    /* border_c */
        {26, 36, 58},    /* grid_c */
        {100, 116, 139}, /* ref_c */
        {241, 245, 249}, /* txt_hi */
        {148, 163, 184}, /* txt_lo */
        {251, 146, 60},  /* c_load */
        {52, 211, 153},  /* c_react */
        {248, 250, 252}, /* c_node */
        {254, 240, 138}, /* peak_c */
        {34, 211, 238},  /* pos_T */
        {244, 114, 182}, /* neg_T */
        {245, 158, 11},  /* pos_M */
        {239, 68, 68},   /* neg_M */
        {120, 135, 156}  /* spare light gray */
    };
    for (int i = 0; i < 18; i++) {
        vp->pal[n][0] = exact[i].r;
        vp->pal[n][1] = exact[i].g;
        vp->pal[n][2] = exact[i].b;
        n++;
    }

    /* 64-step heatmap ramp */
    for (int i = 0; i < 64; i++) {
        Color c = force_heatmap((double)i / 63.0);
        vp->pal[n][0] = c.r; vp->pal[n][1] = c.g; vp->pal[n][2] = c.b; n++;
    }

    /* Anti-aliased & shaded blends over panel_bg (18,27,48) and grid_c (26,36,58) */
    const Color pbg = {18, 27, 48};
    const Color pgrid = {26, 36, 58};
    const Color bbg = {30, 41, 59};
    const Color diag_cols[4] = {
        {34, 211, 238}, {244, 114, 182}, {245, 158, 11}, {239, 68, 68}
    };
    for (int d = 0; d < 4; d++) {
        Color c1 = lerp_color(pbg, diag_cols[d], 0.26);
        Color c2 = lerp_color(pgrid, diag_cols[d], 0.26);
        Color c3 = lerp_color(pbg, diag_cols[d], 0.55);
        Color c4 = lerp_color(pbg, diag_cols[d], 0.80);
        vp->pal[n][0] = c1.r; vp->pal[n][1] = c1.g; vp->pal[n][2] = c1.b; n++;
        vp->pal[n][0] = c2.r; vp->pal[n][1] = c2.g; vp->pal[n][2] = c2.b; n++;
        vp->pal[n][0] = c3.r; vp->pal[n][1] = c3.g; vp->pal[n][2] = c3.b; n++;
        vp->pal[n][0] = c4.r; vp->pal[n][1] = c4.g; vp->pal[n][2] = c4.b; n++;
    }

    /* Anti-aliased blends for 16 heatmap samples over panel_bg */
    for (int i = 0; i < 16; i++) {
        Color hc = force_heatmap((double)i / 15.0);
        Color b1 = lerp_color(pbg, hc, 0.33);
        Color b2 = lerp_color(pbg, hc, 0.67);
        vp->pal[n][0] = b1.r; vp->pal[n][1] = b1.g; vp->pal[n][2] = b1.b; n++;
        vp->pal[n][0] = b2.r; vp->pal[n][1] = b2.g; vp->pal[n][2] = b2.b; n++;
    }

    /* Blends for reference, arrows, nodes, and HUD text */
    const Color aa_cols[5] = {
        {100, 116, 139}, {251, 146, 60}, {52, 211, 153}, {248, 250, 252}, {148, 163, 184}
    };
    for (int i = 0; i < 5; i++) {
        Color b1 = lerp_color(pbg, aa_cols[i], 0.25);
        Color b2 = lerp_color(pbg, aa_cols[i], 0.50);
        Color b3 = lerp_color(pbg, aa_cols[i], 0.75);
        Color b4 = lerp_color(bbg, aa_cols[i], 0.50);
        vp->pal[n][0] = b1.r; vp->pal[n][1] = b1.g; vp->pal[n][2] = b1.b; n++;
        vp->pal[n][0] = b2.r; vp->pal[n][1] = b2.g; vp->pal[n][2] = b2.b; n++;
        vp->pal[n][0] = b3.r; vp->pal[n][1] = b3.g; vp->pal[n][2] = b3.b; n++;
        vp->pal[n][0] = b4.r; vp->pal[n][1] = b4.g; vp->pal[n][2] = b4.b; n++;
    }

    /* Fill remaining slots (up to 256) with a compact RGB cube sample */
    for (int r = 0; r < 5 && n < 256; r++) {
        for (int g = 0; g < 5 && n < 256; g++) {
            for (int b = 0; b < 4 && n < 256; b++) {
                vp->pal[n][0] = (uint8_t)(r * 63);
                vp->pal[n][1] = (uint8_t)(g * 63);
                vp->pal[n][2] = (uint8_t)(b * 85);
                n++;
            }
        }
    }

    /* Build 5-5-5 nearest-color LUT into indices 1..255 */
    for (int r5 = 0; r5 < 32; r5++) {
        int rv = (r5 << 3) | (r5 >> 2);
        for (int g5 = 0; g5 < 32; g5++) {
            int gv = (g5 << 3) | (g5 >> 2);
            for (int b5 = 0; b5 < 32; b5++) {
                int bv = (b5 << 3) | (b5 >> 2);
                int best_idx = 1;
                int best_d = 0x7FFFFFFF;
                for (int k = 1; k < 256; k++) {
                    int dr = rv - (int)vp->pal[k][0];
                    int dg = gv - (int)vp->pal[k][1];
                    int db = bv - (int)vp->pal[k][2];
                    int d = dr * dr + dg * dg + db * db;
                    if (d < best_d) {
                        best_d = d;
                        best_idx = k;
                    }
                }
                vp->lut[(r5 << 10) | (g5 << 5) | b5] = (uint8_t)best_idx;
            }
        }
    }
}

static void quantize_frame(const VizPalette* vp, const uint8_t* rgb_fb, uint8_t* out_idx) {
    const size_t npx = (size_t)VIZ_W * (size_t)VIZ_H;
    for (size_t p = 0; p < npx; p++) {
        uint8_t r = rgb_fb[p * 3 + 0];
        uint8_t g = rgb_fb[p * 3 + 1];
        uint8_t b = rgb_fb[p * 3 + 2];
        /* Fast exact match for common solid UI/background/grid indices 1..6 */
        if (r == 18 && g == 27 && b == 48) { out_idx[p] = 3; continue; }
        if (r == 26 && g == 36 && b == 58) { out_idx[p] = 6; continue; }
        if (r == 15 && g == 23 && b == 42) { out_idx[p] = 1; continue; }
        if (r == 30 && g == 41 && b == 59) { out_idx[p] = 2; continue; }
        if (r == 24 && g == 35 && b == 58) { out_idx[p] = 4; continue; }
        if (r == 51 && g == 65 && b == 85) { out_idx[p] = 5; continue; }
        out_idx[p] = vp->lut[((r >> 3) << 10) | ((g >> 3) << 5) | (b >> 3)];
    }
}

/* =========================================================================
 * Diagram Panel Rendering (T / N and M)
 * ========================================================================= */

typedef struct {
    size_t n_pts;
    double px[VIZ_MAX_STATIONS], py[VIZ_MAX_STATIONS], pz[VIZ_MAX_STATIONS];
    double ux[VIZ_MAX_STATIONS], uy[VIZ_MAX_STATIONS], uz[VIZ_MAX_STATIONS];
    double fx[VIZ_MAX_STATIONS], fy[VIZ_MAX_STATIONS], fz[VIZ_MAX_STATIONS];
    double mx[VIZ_MAX_STATIONS], my[VIZ_MAX_STATIONS], mz[VIZ_MAX_STATIONS];
    double force_norm[VIZ_MAX_STATIONS];
    double ey[3], ez[3];
} VizMemberCurve;

typedef enum {
    DIAG_SHEAR_T = 0,
    DIAG_AXIAL_N,
    DIAG_MOMENT_M
} DiagKind;

static void compute_diag_offset(const VizMemberCurve* cv, size_t s, CamMode cam,
                                DiagKind kind, double max_val, double lobe_px,
                                double alpha, double nx_scr, double ny_scr,
                                double* out_ox, double* out_oy, double* out_signed) {
    *out_ox = 0.0;
    *out_oy = 0.0;
    *out_signed = 0.0;
    if (max_val <= 1e-12) return;

    if (kind == DIAG_AXIAL_N) {
        double v = cv->fx[s];
        double mag = alpha * (v / max_val) * lobe_px;
        *out_ox = nx_scr * mag;
        *out_oy = ny_scr * mag;
        *out_signed = v;
        return;
    }

    double vx, vy, vz, sgn_val;
    if (kind == DIAG_SHEAR_T) {
        vx = cv->fy[s] * cv->ey[0] + cv->fz[s] * cv->ez[0];
        vy = cv->fy[s] * cv->ey[1] + cv->fz[s] * cv->ez[1];
        vz = cv->fy[s] * cv->ey[2] + cv->fz[s] * cv->ez[2];
        sgn_val = (fabs(cv->fy[s]) >= fabs(cv->fz[s])) ? cv->fy[s] : cv->fz[s];
    } else {
        /* Tension-side bending moment extrusion */
        vx = -cv->mz[s] * cv->ey[0] + cv->my[s] * cv->ez[0];
        vy = -cv->mz[s] * cv->ey[1] + cv->my[s] * cv->ez[1];
        vz = -cv->mz[s] * cv->ey[2] + cv->my[s] * cv->ez[2];
        sgn_val = (fabs(cv->mz[s]) >= fabs(cv->my[s])) ? -cv->mz[s] : cv->my[s];
    }

    double du, dv;
    project_vec(cam, vx, vy, vz, &du, &dv);
    double v3_mag = sqrt(vx * vx + vy * vy + vz * vz);
    double p_mag = hypot(du, dv);
    *out_signed = sgn_val;

    if (v3_mag <= 1e-12) return;
    if (p_mag / v3_mag < 0.35) {
        /* Transverse vector is foreshortened into screen depth: use 2D member normal */
        double mag = alpha * (sgn_val / max_val) * lobe_px;
        *out_ox = nx_scr * mag;
        *out_oy = ny_scr * mag;
    } else {
        double scale = alpha * (v3_mag / max_val) * lobe_px / p_mag;
        *out_ox = du * scale;
        *out_oy = -dv * scale;
    }
}

static void render_diagram_panel(uint8_t* fb, const VizViewport* vp,
                                   const VizMemberCurve* curves, int nm,
                                   CamMode cam, DiagKind kind, double max_val,
                                   double lobe_px, double alpha) {
    const Color base_c = {148, 163, 184};
    const Color pos_c = (kind == DIAG_MOMENT_M) ? (Color){245, 158, 11} : (Color){34, 211, 238};
    const Color neg_c = (kind == DIAG_MOMENT_M) ? (Color){239, 68, 68}  : (Color){244, 114, 182};
    const Color peak_c = {254, 240, 138};
    const Color peak_b = {15, 23, 42};

    double peak_x = 0.0, peak_y = 0.0, peak_mag = -1.0;

    for (int mi = 0; mi < nm; mi++) {
        const VizMemberCurve* cv = &curves[mi];
        if (cv->n_pts < 2) continue;

        double bx[VIZ_MAX_STATIONS], by[VIZ_MAX_STATIONS];
        double dx_p[VIZ_MAX_STATIONS], dy_p[VIZ_MAX_STATIONS];
        double sgn[VIZ_MAX_STATIONS];

        for (size_t s = 0; s < cv->n_pts; s++) {
            double u, v;
            project_vec(cam, cv->px[s], cv->py[s], cv->pz[s], &u, &v);
            world_to_screen(vp, u, v, &bx[s], &by[s]);
        }

        double m_dx = bx[cv->n_pts - 1] - bx[0];
        double m_dy = by[cv->n_pts - 1] - by[0];
        double m_len = hypot(m_dx, m_dy);
        double nx_scr = (m_len > 1e-6) ? (-m_dy / m_len) : 0.0;
        double ny_scr = (m_len > 1e-6) ? (m_dx / m_len) : -1.0;

        for (size_t s = 0; s < cv->n_pts; s++) {
            double ox, oy;
            compute_diag_offset(cv, s, cam, kind, max_val, lobe_px, alpha,
                                nx_scr, ny_scr, &ox, &oy, &sgn[s]);
            dx_p[s] = bx[s] + ox;
            dy_p[s] = by[s] + oy;

            double mag = fabs(sgn[s]);
            if (max_val > 1e-12 && mag > peak_mag) {
                peak_mag = mag;
                peak_x = dx_p[s];
                peak_y = dy_p[s];
            }
        }

        if (max_val > 1e-12 && alpha > 0.01) {
            for (size_t s = 0; s + 1 < cv->n_pts; s++) {
                double mid_s = 0.5 * (sgn[s] + sgn[s + 1]);
                Color col = (mid_s >= 0.0) ? pos_c : neg_c;
                fill_quad_clip(fb, vp,
                               bx[s], by[s], bx[s + 1], by[s + 1],
                               dx_p[s + 1], dy_p[s + 1], dx_p[s], dy_p[s],
                               col, 0.26);
                if ((s % 2) == 0) {
                    draw_capsule_clip(fb, vp, bx[s], by[s], dx_p[s], dy_p[s],
                                      0.65, col, 0.45);
                }
            }
            /* End caps & outer curve */
            Color c0 = (sgn[0] >= 0.0) ? pos_c : neg_c;
            Color c1 = (sgn[cv->n_pts - 1] >= 0.0) ? pos_c : neg_c;
            draw_capsule_clip(fb, vp, bx[0], by[0], dx_p[0], dy_p[0], 0.9, c0, 0.75);
            draw_capsule_clip(fb, vp,
                              bx[cv->n_pts - 1], by[cv->n_pts - 1],
                              dx_p[cv->n_pts - 1], dy_p[cv->n_pts - 1],
                              0.9, c1, 0.75);
            for (size_t s = 0; s + 1 < cv->n_pts; s++) {
                double mid_s = 0.5 * (sgn[s] + sgn[s + 1]);
                Color col = (mid_s >= 0.0) ? pos_c : neg_c;
                draw_capsule_clip(fb, vp,
                                  dx_p[s], dy_p[s], dx_p[s + 1], dy_p[s + 1],
                                  1.35, col, 0.95);
            }
        }

        /* Baseline undeformed member line */
        draw_capsule_clip(fb, vp,
                          bx[0], by[0], bx[cv->n_pts - 1], by[cv->n_pts - 1],
                          1.05, base_c, 0.75);
    }

    if (max_val > 1e-12 && peak_mag > 1e-12 && alpha > 0.05) {
        draw_circle_clip(fb, vp, peak_x, peak_y, 3.6, peak_c, peak_b);
    }
}

/* =========================================================================
 * Main Structural APNG Render Entrypoint
 * ========================================================================= */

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
    uint8_t* cur_idx = malloc((size_t)VIZ_W * VIZ_H);
    uint8_t* prev_idx = malloc((size_t)VIZ_W * VIZ_H);
    uint8_t* sub_idx = malloc((size_t)VIZ_W * VIZ_H);
    uint8_t* filt = malloc((size_t)VIZ_H * ((size_t)VIZ_W + 1));
    VizPalette* vpal = malloc(sizeof(VizPalette));
    if (!xy_uv || !xz_uv || !j_xyz || (nm > 0 && !curves) ||
        !fb || !cur_idx || !prev_idx || !sub_idx || !filt || !vpal) {
        free(xy_uv); free(xz_uv); free(j_xyz); free(curves);
        free(fb); free(cur_idx); free(prev_idx); free(sub_idx); free(filt); free(vpal);
        fprintf(stderr, "Error: out of memory allocating APNG buffers.\n");
        return -1;
    }
    init_viz_palette(vpal);

    if (stress_model_project_joints(model, case_idx, 0.0, STRESS_VIEW_XY, xy_uv) != 0 ||
        stress_model_project_joints(model, case_idx, 0.0, STRESS_VIEW_XZ, xz_uv) != 0) {
        free(xy_uv); free(xz_uv); free(j_xyz); free(curves);
        free(fb); free(cur_idx); free(prev_idx); free(sub_idx); free(filt); free(vpal);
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
    double max_axial_mag = 0.0;
    double max_shear_mag = 0.0;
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
                st[0].forces[k] = mf12[mi * 12 + k];
                st[1].forces[k] = mf12[mi * 12 + 6 + k];
            }
        }
        curves[mi].n_pts = n_st;

        double R[3][3];
        build_rot_3d(dx, dy, dz, L, stress_member_get_beta(mem), R);
        for (int k = 0; k < 3; k++) {
            curves[mi].ey[k] = R[1][k];
            curves[mi].ez[k] = R[2][k];
        }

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
            curves[mi].px[s] = j_xyz[j1 * 3 + 0] + xi * dx;
            curves[mi].py[s] = j_xyz[j1 * 3 + 1] + xi * dy;
            curves[mi].pz[s] = j_xyz[j1 * 3 + 2] + xi * dz;
            curves[mi].ux[s] = R[0][0] * wx + R[1][0] * wy[s] + R[2][0] * wz[s];
            curves[mi].uy[s] = R[0][1] * wx + R[1][1] * wy[s] + R[2][1] * wz[s];
            curves[mi].uz[s] = R[0][2] * wx + R[1][2] * wy[s] + R[2][2] * wz[s];

            curves[mi].fx[s] = st[s].forces[0];
            curves[mi].fy[s] = st[s].forces[1];
            curves[mi].fz[s] = st[s].forces[2];
            curves[mi].mx[s] = st[s].forces[3];
            curves[mi].my[s] = st[s].forces[4];
            curves[mi].mz[s] = st[s].forces[5];

            double fmag = sqrt(st[s].forces[0] * st[s].forces[0] +
                               st[s].forces[1] * st[s].forces[1] +
                               st[s].forces[2] * st[s].forces[2]);
            double amag = fabs(st[s].forces[0]);
            double smag = hypot(st[s].forces[1], st[s].forces[2]);
            double bmag = hypot(st[s].forces[4], st[s].forces[5]);
            if (fmag > max_force_mag) max_force_mag = fmag;
            if (amag > max_axial_mag) max_axial_mag = amag;
            if (smag > max_shear_mag) max_shear_mag = smag;
            if (bmag > max_moment_mag) max_moment_mag = bmag;
        }
    }

    for (int mi = 0; mi < nm; mi++) {
        for (size_t s = 0; s < curves[mi].n_pts; s++) {
            double fmag = sqrt(curves[mi].fx[s] * curves[mi].fx[s] +
                               curves[mi].fy[s] * curves[mi].fy[s] +
                               curves[mi].fz[s] * curves[mi].fz[s]);
            double bmag = hypot(curves[mi].my[s], curves[mi].mz[s]);
            double rf = (max_force_mag > 1e-12) ? (fmag / max_force_mag) : 0.0;
            double rm = (max_moment_mag > 1e-12) ? (bmag / max_moment_mag) : 0.0;
            curves[mi].force_norm[s] = (rf > rm) ? rf : rm;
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

    VizViewport vp_top = make_viewport(16, 54, 1068, 370, min_u, max_u, min_v, max_v, 0.18, 24);
    VizViewport vp_bl  = make_viewport(16, 436, 526, 264, min_u, max_u, min_v, max_v, 0.30, 24);
    VizViewport vp_br  = make_viewport(558, 436, 526, 264, min_u, max_u, min_v, max_v, 0.30, 24);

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

    /* Open output file and write 8-bit Indexed Palette Delta APNG */
    FILE* fp = fopen(out_path, "wb");
    if (!fp) {
        free(xy_uv); free(xz_uv); free(j_xyz); free(curves);
        free(fb); free(cur_idx); free(prev_idx); free(sub_idx); free(filt); free(vpal);
        fprintf(stderr, "Error: cannot open '%s' for writing.\n", out_path);
        return -1;
    }

    static const uint8_t png_sig[8] = {137, 80, 78, 71, 13, 10, 26, 10};
    if (fwrite(png_sig, 1, 8, fp) != 8) {
        fclose(fp);
        free(xy_uv); free(xz_uv); free(j_xyz); free(curves);
        free(fb); free(cur_idx); free(prev_idx); free(sub_idx); free(filt); free(vpal);
        return -1;
    }

    uint8_t ihdr[13] = {
        (uint8_t)(VIZ_W >> 24), (uint8_t)(VIZ_W >> 16), (uint8_t)(VIZ_W >> 8), (uint8_t)VIZ_W,
        (uint8_t)(VIZ_H >> 24), (uint8_t)(VIZ_H >> 16), (uint8_t)(VIZ_H >> 8), (uint8_t)VIZ_H,
        8, 3, 0, 0, 0 /* 8-bit indexed palette */
    };
    uint8_t trns[1] = {0}; /* Index 0 is transparent; 1..255 are opaque */
    uint8_t actl[8] = {
        0, 0, 0, VIZ_FRAMES,
        0, 0, 0, 0 /* loop infinitely */
    };

    int io_err = (write_chunk(fp, "IHDR", ihdr, 13) != 0) ||
                 (write_chunk(fp, "PLTE", &vpal->pal[0][0], 256 * 3) != 0) ||
                 (write_chunk(fp, "tRNS", trns, 1) != 0) ||
                 (write_chunk(fp, "acTL", actl, 8) != 0);

    ByteBuf zbuf = {0};
    ByteBuf fdat_buf = {0};
    uint32_t seq = 0;

    const Color bg = {15, 23, 42};
    const Color bar_bg = {30, 41, 59};
    const Color panel_bg = {18, 27, 48};
    const Color panel_hdr = {24, 35, 58};
    const Color border_c = {51, 65, 85};
    const Color grid_c = {26, 36, 58};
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

        /* 1. Clear background & draw 3 panel frames */
        fill_rect(fb, 0, 0, VIZ_W, VIZ_H, bg);
        fill_rect(fb, 0, 0, VIZ_W, 44, bar_bg);
        fill_rect(fb, 0, VIZ_H - 48, VIZ_W, 48, bar_bg);

        const VizViewport* panels[3] = {&vp_top, &vp_bl, &vp_br};
        for (int p = 0; p < 3; p++) {
            const VizViewport* vp = panels[p];
            int pw = vp->x1 - vp->x0;
            int ph = vp->y1 - vp->y0;
            fill_rect(fb, vp->x0, vp->y0, pw, ph, panel_bg);
            for (int gx = vp->x0 + 40; gx < vp->x1; gx += 40) {
                fill_rect(fb, gx, vp->y0 + 22, 1, ph - 22, grid_c);
            }
            for (int gy = vp->y0 + 22 + 40; gy < vp->y1; gy += 40) {
                fill_rect(fb, vp->x0, gy, pw, 1, grid_c);
            }
            fill_rect(fb, vp->x0, vp->y0, pw, 22, panel_hdr);
            stroke_rect(fb, vp->x0, vp->y0, pw, ph, border_c);
        }

        /* 2. Top Header */
        char hdr_line[128];
        snprintf(hdr_line, sizeof(hdr_line), "%s",
                 (title && title[0]) ? title : "STRESS Solver");
        draw_text(fb, 18, 9, 2, txt_hi, hdr_line);

        char sub_line[128];
        snprintf(sub_line, sizeof(sub_line), "%s | CASE %zu%s%s",
                 (mtype && mtype[0]) ? mtype : "PLANE GRID",
                 case_idx + 1,
                 (ctitle && ctitle[0]) ? ": " : "",
                 (ctitle && ctitle[0]) ? ctitle : "");
        draw_text(fb, 18, 29, 1, txt_lo, sub_line);

        fill_rect(fb, VIZ_W - 210, 10, 8, 8, c_load);
        draw_text(fb, VIZ_W - 197, 10, 1, txt_lo, "LOAD");
        fill_rect(fb, VIZ_W - 140, 10, 8, 8, c_react);
        draw_text(fb, VIZ_W - 127, 10, 1, txt_lo, "REACTION");
        fill_rect(fb, VIZ_W - 210, 24, 8, 8, ref_c);
        draw_text(fb, VIZ_W - 197, 24, 1, txt_lo, "UNDEFORMED");

        /* Panel Titles */
        draw_text(fb, vp_top.x0 + 10, vp_top.y0 + 7, 1, txt_hi,
                  "DISLOCATIONS & FORCE INTENSITY");
        char disp_lbl[64];
        snprintf(disp_lbl, sizeof(disp_lbl), "MAX DISP: %.4f %s",
                 alpha * max_joint_disp_3d, lu);
        draw_text(fb, vp_top.x1 - 165, vp_top.y0 + 7, 1, txt_lo, disp_lbl);

        /* 3. Top Panel: Undeformed dashed reference */
        for (int mi = 0; mi < nm; mi++) {
            const Member* mem = stress_model_get_member(model, mi);
            int j1 = find_j_idx(model, stress_member_get_j1_id(mem));
            int j2 = find_j_idx(model, stress_member_get_j2_id(mem));
            if (j1 < 0 || j2 < 0) continue;
            double u1, v1, u2, v2, x1, y1, x2, y2;
            project_vec(cam, j_xyz[j1 * 3 + 0], j_xyz[j1 * 3 + 1], j_xyz[j1 * 3 + 2], &u1, &v1);
            project_vec(cam, j_xyz[j2 * 3 + 0], j_xyz[j2 * 3 + 1], j_xyz[j2 * 3 + 2], &u2, &v2);
            world_to_screen(&vp_top, u1, v1, &x1, &y1);
            world_to_screen(&vp_top, u2, v2, &x2, &y2);
            draw_dashed_line_clip(fb, &vp_top, x1, y1, x2, y2, ref_c, 0.45);
        }

        /* 4. Top Panel: Deformed elastic member curves */
        for (int mi = 0; mi < nm; mi++) {
            const VizMemberCurve* cv = &curves[mi];
            if (cv->n_pts < 2) continue;
            for (size_t s = 0; s + 1 < cv->n_pts; s++) {
                double u0, v0, u1, v1, sx0, sy0, sx1, sy1;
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
                world_to_screen(&vp_top, u0, v0, &sx0, &sy0);
                world_to_screen(&vp_top, u1, v1, &sx1, &sy1);
                double fnorm = alpha * 0.5 * (cv->force_norm[s] + cv->force_norm[s + 1]);
                draw_capsule_clip(fb, &vp_top, sx0, sy0, sx1, sy1, 2.4,
                                  force_heatmap(fnorm), 1.0);
            }
        }

        /* 5. Top Panel: Load & reaction arrows */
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

                double u, v, du, dv, tx, ty;
                project_vec(cam,
                            j_xyz[ji * 3 + 0] + alpha * disp_scale * d6[ji * 6 + 0],
                            j_xyz[ji * 3 + 1] + alpha * disp_scale * d6[ji * 6 + 1],
                            j_xyz[ji * 3 + 2] + alpha * disp_scale * d6[ji * 6 + 2],
                            &u, &v);
                project_vec(cam, fx, fy, fz, &du, &dv);
                double dlen = hypot(du, dv);
                if (dlen > 1e-9) {
                    double alen = 46.0 * alpha * (fabs(mag) / arrow_ref);
                    if (alen < 12.0 * alpha) alen = 12.0 * alpha;
                    world_to_screen(&vp_top, u, v, &tx, &ty);
                    double ax_x = (du / dlen) * alen;
                    double ax_y = -(dv / dlen) * alen;
                    draw_arrow_clip(fb, &vp_top, tx - ax_x, ty - ax_y, tx, ty, c_load, 0.95);
                }
            }

            for (int i = 0; i < nj; i++) {
                double rx = r6[i * 6 + 0], ry = r6[i * 6 + 1], rz = r6[i * 6 + 2];
                double rmag = sqrt(rx * rx + ry * ry + rz * rz);
                if (rmag < 1e-6 * arrow_ref) continue;
                double u, v, du, dv, sx, sy;
                project_vec(cam,
                            j_xyz[i * 3 + 0] + alpha * disp_scale * d6[i * 6 + 0],
                            j_xyz[i * 3 + 1] + alpha * disp_scale * d6[i * 6 + 1],
                            j_xyz[i * 3 + 2] + alpha * disp_scale * d6[i * 6 + 2],
                            &u, &v);
                project_vec(cam, rx, ry, rz, &du, &dv);
                double dlen = hypot(du, dv);
                if (dlen > 1e-9) {
                    double alen = 42.0 * alpha * (rmag / arrow_ref);
                    if (alen < 10.0 * alpha) alen = 10.0 * alpha;
                    world_to_screen(&vp_top, u, v, &sx, &sy);
                    double ax_x = (du / dlen) * alen;
                    double ax_y = -(dv / dlen) * alen;
                    draw_arrow_clip(fb, &vp_top, sx - ax_x, sy - ax_y, sx, sy, c_react, 0.9);
                }
            }
        }

        /* 6. Top Panel: Joints & supports */
        for (int i = 0; i < nj; i++) {
            const Joint* j = stress_model_get_joint(model, i);
            double u, v, sx, sy;
            project_vec(cam,
                        j_xyz[i * 3 + 0] + alpha * disp_scale * d6[i * 6 + 0],
                        j_xyz[i * 3 + 1] + alpha * disp_scale * d6[i * 6 + 1],
                        j_xyz[i * 3 + 2] + alpha * disp_scale * d6[i * 6 + 2],
                        &u, &v);
            world_to_screen(&vp_top, u, v, &sx, &sy);

            if (stress_joint_get_is_support(j)) {
                const char* rel = stress_joint_get_releases(j);
                if (rel && rel[0] != '\0') {
                    draw_capsule_clip(fb, &vp_top, sx, sy + 4, sx - 6, sy + 13, 1.1, c_sup, 0.9);
                    draw_capsule_clip(fb, &vp_top, sx, sy + 4, sx + 6, sy + 13, 1.1, c_sup, 0.9);
                    draw_capsule_clip(fb, &vp_top, sx - 7, sy + 13, sx + 7, sy + 13, 1.1, c_sup, 0.9);
                } else {
                    fill_rect(fb, (int)(sx - 5), (int)(sy - 5), 11, 11, c_sup);
                }
            }
            draw_circle_clip(fb, &vp_top, sx, sy, 3.8, c_node, c_node_b);
        }

        /* 7. Bottom-Left Panel: T (Shear) or N (Axial on pure trusses) */
        if (is_truss) {
            draw_text(fb, vp_bl.x0 + 10, vp_bl.y0 + 7, 1, txt_hi,
                      "N DIAGRAM (AXIAL FORCE)");
            char t_lbl[64];
            snprintf(t_lbl, sizeof(t_lbl), "MAX |N|: %.2f %s", alpha * max_axial_mag, fu);
            draw_text(fb, vp_bl.x1 - 140, vp_bl.y0 + 7, 1, txt_lo, t_lbl);
            render_diagram_panel(fb, &vp_bl, curves, nm, cam, DIAG_AXIAL_N,
                                 max_axial_mag, 34.0, alpha);
        } else {
            draw_text(fb, vp_bl.x0 + 10, vp_bl.y0 + 7, 1, txt_hi,
                      "T DIAGRAM (SHEAR FORCE)");
            char t_lbl[64];
            snprintf(t_lbl, sizeof(t_lbl), "MAX |T|: %.2f %s", alpha * max_shear_mag, fu);
            draw_text(fb, vp_bl.x1 - 140, vp_bl.y0 + 7, 1, txt_lo, t_lbl);
            render_diagram_panel(fb, &vp_bl, curves, nm, cam, DIAG_SHEAR_T,
                                 max_shear_mag, 34.0, alpha);
        }

        /* 8. Bottom-Right Panel: M (Bending Moment) */
        draw_text(fb, vp_br.x0 + 10, vp_br.y0 + 7, 1, txt_hi,
                  "M DIAGRAM (BENDING MOMENT)");
        char m_lbl[64];
        snprintf(m_lbl, sizeof(m_lbl), "MAX |M|: %.2f %s*%s", alpha * max_moment_mag, fu, lu);
        draw_text(fb, vp_br.x1 - 158, vp_br.y0 + 7, 1, txt_lo, m_lbl);
        render_diagram_panel(fb, &vp_br, curves, nm, cam, DIAG_MOMENT_M,
                             max_moment_mag, 36.0, alpha);
        if (is_truss) {
            draw_text(fb, vp_br.x0 + 14, vp_br.y1 - 20, 1, txt_lo,
                      "T AND M ARE ZERO (PIN-JOINTED TRUSS)");
        }

        /* 9. Bottom HUD */
        draw_text(fb, 18, VIZ_H - 36, 1, txt_lo, "FORCE");
        for (int bx = 0; bx < 140; bx++) {
            fill_rect(fb, 60 + bx, VIZ_H - 36, 1, 9, force_heatmap((double)bx / 139.0));
        }
        draw_text(fb, 60, VIZ_H - 22, 1, txt_lo, "0");
        draw_text(fb, 180, VIZ_H - 22, 1, txt_lo, "MAX");

        char hud_r[160];
        snprintf(hud_r, sizeof(hud_r),
                 "PHASE: %3d%%  |  DISP: %.4f %s  |  MAX |T|: %.2f %s  |  MAX |M|: %.2f %s*%s",
                 (int)(alpha * 100.0 + 0.5),
                 alpha * max_joint_disp_3d, lu,
                 alpha * (is_truss ? max_axial_mag : max_shear_mag), fu,
                 alpha * max_moment_mag, fu, lu);
        draw_text(fb, 232, VIZ_H - 29, 1, txt_hi, hud_r);

        /* 10. Quantize to 8-bit palette, extract delta sub-rect, filter & compress */
        quantize_frame(vpal, fb, cur_idx);
        if (f == 0) {
            filter_indexed_subframe(cur_idx, VIZ_W, VIZ_H, 0, filt);
            if (zlib_compress_fixed(filt, (size_t)VIZ_H * ((size_t)VIZ_W + 1), &zbuf) != 0 ||
                write_fctl_rect(fp, seq++, VIZ_W, VIZ_H, 0, 0, 0) != 0 ||
                write_chunk(fp, "IDAT", zbuf.data, (uint32_t)zbuf.len) != 0) {
                io_err = 1;
                break;
            }
        } else {
            int min_x = VIZ_W, max_x = -1, min_y = VIZ_H, max_y = -1;
            for (int y = 0; y < VIZ_H; y++) {
                size_t row = (size_t)y * (size_t)VIZ_W;
                for (int x = 0; x < VIZ_W; x++) {
                    if (cur_idx[row + (size_t)x] != prev_idx[row + (size_t)x]) {
                        if (x < min_x) min_x = x;
                        if (x > max_x) max_x = x;
                        if (y < min_y) min_y = y;
                        if (y > max_y) max_y = y;
                    }
                }
            }
            if (max_x < min_x) {
                min_x = 0; max_x = 0; min_y = 0; max_y = 0;
            }
            int sub_w = max_x - min_x + 1;
            int sub_h = max_y - min_y + 1;
            for (int y = 0; y < sub_h; y++) {
                size_t src_row = (size_t)(min_y + y) * (size_t)VIZ_W + (size_t)min_x;
                size_t dst_row = (size_t)y * (size_t)sub_w;
                for (int x = 0; x < sub_w; x++) {
                    uint8_t cv = cur_idx[src_row + (size_t)x];
                    uint8_t pv = prev_idx[src_row + (size_t)x];
                    sub_idx[dst_row + (size_t)x] = (cv == pv) ? 0 : cv;
                }
            }
            filter_indexed_subframe(sub_idx, sub_w, sub_h, 1, filt);
            fdat_buf.len = 0;
            if (zlib_compress_fixed(filt, (size_t)sub_h * ((size_t)sub_w + 1), &zbuf) != 0 ||
                write_fctl_rect(fp, seq++, sub_w, sub_h, min_x, min_y, 1) != 0 ||
                buf_push_be32(&fdat_buf, seq++) != 0 ||
                buf_push_bytes(&fdat_buf, zbuf.data, zbuf.len) != 0 ||
                write_chunk(fp, "fdAT", fdat_buf.data, (uint32_t)fdat_buf.len) != 0) {
                io_err = 1;
                break;
            }
        }
        memcpy(prev_idx, cur_idx, (size_t)VIZ_W * (size_t)VIZ_H);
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
    free(cur_idx);
    free(prev_idx);
    free(sub_idx);
    free(filt);
    free(vpal);
    return io_err ? -1 : 0;
}
