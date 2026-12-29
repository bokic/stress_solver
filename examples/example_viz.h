#ifndef STRESS_EXAMPLE_VIZ_H
#define STRESS_EXAMPLE_VIZ_H

#include "stress.h"
#include <stddef.h>

/**
 * @brief Parse `--png` / `--png <path>` / `--png=<path>` from CLI arguments.
 *
 * @param argc Argument count from main().
 * @param argv Argument vector from main().
 * @param default_filename Default output filename if `--png` is given without a path.
 * @param out_path Set to NULL if `--png` is absent, or the target PNG path if present.
 * @return 1 if `--png` is present, 0 if absent, -1 on invalid `--png=` syntax.
 */
int example_parse_png_arg(int argc, char** argv, const char* default_filename, const char** out_path);

/**
 * @brief Render a 24-frame looping Animated PNG (APNG) of forces and dislocations.
 *
 * Animates internal member forces, applied load / support reaction vectors, and
 * structural displacements smoothly from 0 to peak and back (0 -> 1 -> 0) in an
 * infinite loop (`num_plays = 0`). Writes nothing to stdout.
 *
 * @param model Solved StressModel handle.
 * @param case_idx 0-based load case index to visualize.
 * @param out_path Destination `.png` file path.
 * @return 0 on success, -1 on error (diagnostics written to stderr).
 */
int example_render_apng(const StressModel* model, size_t case_idx, const char* out_path);

#endif /* STRESS_EXAMPLE_VIZ_H */
