/*
 * TES Web Port - WASM Simulation Engine
 * Ported from THE TERRAIN EVOLUTION SIMULATOR v 1.21B by Michael Werneburg
 *
 * This module contains the simulation logic with all DOS/graphics
 * dependencies removed. Compiled to WebAssembly via Emscripten.
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <stdint.h>

#ifdef __EMSCRIPTEN__
#include <emscripten.h>
#else
#define EMSCRIPTEN_KEEPALIVE
#endif

typedef struct {
    int grid_size;
    int total_cells;
    int center;
    int max_index; /* grid_size - 1 */

    int32_t *terrain;
    int32_t *delta_z;
    int32_t *entrain;
    int32_t *lakes;
    unsigned char *f_model;
    uint16_t *river_a;

    int highcount;
    int lowcount;
    long avecount;

    int tilt;
    int tiltz;
    int sea_level; /* subtracted from terrain after generation */
    double roughness; /* fractal variance decay factor, originally 0.75 */

    unsigned int erosion_count;
} TES_State;

/* ----- helpers ----- */

static int idx(TES_State *s, int x, int y) {
    return x * s->grid_size + y;
}

/* vari8: generate random elevation offset for fractal terrain.
   The original formula 10000/(1+pow(0.75,scale-1)) started at 5000
   and accidentally INCREASED to 8082 at finer scales.  Corrected
   to 5000*pow(roughness,scale-1) which DECREASES variance, matching
   the intended fractal behavior.  Base of 5000 matches the original's
   first-iteration scale. */
static int vari8(TES_State *s, unsigned char scale, int midX, int midY) {
    int new_value, old_value, var_factor;
    unsigned int rnd_value;

    var_factor = (int)(5000 * pow(s->roughness, (scale - 1)));
    if (var_factor < 1) var_factor = 1;

    old_value = s->terrain[idx(s, midX, midY)];
    rnd_value = rand() % var_factor;
    new_value = old_value + ((var_factor / 2) - (int)rnd_value);
    return new_value;
}

/* ----- terrain generation ----- */

static void terrain_gen(TES_State *s) {
    int D_xy, iter8, iterations;
    int X, Y, dx, dy;
    int tg_row, tg_XY;
    unsigned int aplace;

    D_xy = (s->grid_size + 1) / 2; /* 64 for 127 */

    /* Calculate number of iterations: log2(D_xy) */
    iterations = 0;
    { int tmp = D_xy; while (tmp > 1) { tmp /= 2; iterations++; } }

    for (iter8 = 1; iter8 <= iterations; iter8++) {
        D_xy /= 2;

        for (X = 0; X < s->grid_size; X++) {
            tg_row = X * s->grid_size;
            for (Y = 0; Y < s->grid_size; Y++) {
                tg_XY = tg_row + Y;
                if (s->f_model[tg_XY] == (iter8 - 1)) {
                    for (dx = -1; dx < 2; dx++) {
                        for (dy = -1; dy < 2; dy++) {
                            if ((dx || dy) &&
                                (Y + (D_xy * dy)) < s->grid_size &&
                                (X + (D_xy * dx)) < s->grid_size &&
                                (X + (D_xy * dx)) >= 0 &&
                                (Y + (D_xy * dy)) >= 0) {
                                aplace = ((X + (D_xy * dx)) * s->grid_size) + (Y + (D_xy * dy));
                                s->f_model[aplace] = iter8;
                                if (s->terrain[aplace])
                                    s->terrain[aplace] = (vari8(s, iter8, X, Y) + s->terrain[aplace]) / 2;
                                else
                                    s->terrain[aplace] = vari8(s, iter8, X, Y);
                            }
                        }
                    }
                }
            }
        }
    }

    /* Apply tilt as a linear ramp across the Y axis.
       The original applied tilt inside the fractal loop to only one
       (stale) neighbour per source cell.  Applying it uniformly to
       all cells after generation gives the intended systematic slope. */
    if (s->tiltz) {
        int tx, ty;
        for (tx = 0; tx < s->grid_size; tx++)
            for (ty = 0; ty < s->grid_size; ty++)
                s->terrain[tx * s->grid_size + ty] +=
                    (int)((ty - s->center) * (s->tiltz / (double)s->center));
    }
}

/* ----- smoothing ----- */

static void smooth(TES_State *s) {
    long sum;
    int divisor; /* must be signed — unsigned causes wrong promotion on WASM32 */
    int across, along;
    int pass, X, Y;
    int A, B, C, D;
    int s4_row, s4_XY;
    int gs = s->grid_size;
    int max_idx = s->max_index;

    int32_t *tsmooth = (int32_t *)calloc(s->total_cells, sizeof(int32_t));
    if (!tsmooth) return;

    for (pass = 0; pass < 2; pass++) {
        for (X = 0; X < gs; X++) {
            s4_row = X * gs;
            for (Y = 0; Y < gs; Y++) {
                s4_XY = s4_row + Y;
                sum = 0;

                if (X == 0)             { A = 0;  B = 1; divisor = 2; }
                else if (X == max_idx)  { A = -1; B = 0; divisor = 2; }
                else                    { A = -1; B = 1; divisor = 3; }

                if (Y == 0)             { C = 0;  D = 1; divisor *= 2; }
                else if (Y == max_idx)  { C = -1; D = 0; divisor *= 2; }
                else                    { C = -1; D = 1; divisor *= 3; }

                for (across = A; across <= B; across++)
                    for (along = C; along <= D; along++)
                        sum += s->terrain[((X + across) * gs) + (Y + along)];
                tsmooth[s4_XY] = (int32_t)(sum / divisor);
            }
        }

        for (X = 0; X < gs; X++) {
            s4_row = X * gs;
            for (Y = 0; Y < gs; Y++) {
                s4_XY = s4_row + Y;
                s->terrain[s4_XY] = tsmooth[s4_XY];
                if (pass == 1) {
                    if (tsmooth[s4_XY] < s->lowcount)
                        s->lowcount = tsmooth[s4_XY];
                    else if (tsmooth[s4_XY] > s->highcount)
                        s->highcount = tsmooth[s4_XY];
                    s->avecount += tsmooth[s4_XY];
                }
            }
        }
    }

    free(tsmooth);
}

/* ----- slope/aspect/watershed/wash-rill (values_gen) ----- */

static void values_gen(TES_State *s, int isit_first) {
    int new_value;
    int X, Y, X1, Y1, DX, DY;
    double base;
    double exponent = 1.4;
    int A, B, C, D;
    int vg_row, vg_XY;
    unsigned int aplace;
    int gs = s->grid_size;
    int max_idx = s->max_index;
    int lakec, toggle;
    int tdx, tdy;
    (void)isit_first; /* used only for first-call allocation above */

    /* Allocate river_a, delta_z, entrain on first call */
    if (isit_first) {
        s->river_a = (uint16_t *)calloc(s->total_cells, sizeof(uint16_t));
        s->delta_z = (int32_t *)calloc(s->total_cells, sizeof(int32_t));
        s->entrain = (int32_t *)calloc(s->total_cells, sizeof(int32_t));
        if (!s->river_a || !s->delta_z || !s->entrain) return;
    }

    /* Clear lakes for this step */
    for (X = 0; X < s->total_cells; X++)
        s->lakes[X] = 0;

    /* Initialize per-step arrays */
    for (X = 0; X < gs; X++) {
        vg_row = X * gs;
        for (Y = 0; Y < gs; Y++) {
            vg_XY = vg_row + Y;
            s->river_a[vg_XY] = 1;
            s->delta_z[vg_XY] = 0;
            s->entrain[vg_XY] = 0;

            /* D8 steepest-descent slope and aspect */
            if (X == 0)             { A = 0;  B = 1; }
            else if (X == max_idx)  { A = -1; B = 0; }
            else                    { A = -1; B = 1; }

            if (Y == 0)             { C = 0;  D = 1; }
            else if (Y == max_idx)  { C = -1; D = 0; }
            else                    { C = -1; D = 1; }

            s->f_model[vg_XY] = 0;
            for (DX = A; DX <= B; DX++) {
                for (DY = C; DY <= D; DY++) {
                    if (DX || DY) {
                        aplace = ((X + DX) * gs) + Y + DY;
                        switch (DX * DY) {
                            case -1:
                            case 1:
                                new_value = (int)(((s->terrain[vg_XY] - s->terrain[aplace]) / 1.414213562) + 0.5);
                                break;
                            case 0:
                            default:
                                new_value = s->terrain[vg_XY] - s->terrain[aplace];
                                break;
                        }
                        if (new_value > s->delta_z[vg_XY]) {
                            s->delta_z[vg_XY] = new_value;
                            if      (DX == -1 && DY == -1) s->f_model[vg_XY] = 1;
                            else if (DX ==  0 && DY == -1) s->f_model[vg_XY] = 2;
                            else if (DX ==  1 && DY == -1) s->f_model[vg_XY] = 3;
                            else if (DX ==  1 && DY ==  0) s->f_model[vg_XY] = 4;
                            else if (DX ==  1 && DY ==  1) s->f_model[vg_XY] = 5;
                            else if (DX ==  0 && DY ==  1) s->f_model[vg_XY] = 6;
                            else if (DX == -1 && DY ==  1) s->f_model[vg_XY] = 7;
                            else if (DX == -1 && DY ==  0) s->f_model[vg_XY] = 8;
                        }
                    }
                }
            }

            /* Open boundary: flat edge cells get a flow direction pointing
               off-grid so water exits the map rather than pooling along
               edges.  This also prevents false lake detection at borders. */
            if (s->f_model[vg_XY] == 0 &&
                (X == 0 || X == max_idx || Y == 0 || Y == max_idx)) {
                if      (X == 0)       { s->f_model[vg_XY] = 8; s->delta_z[vg_XY] = 1; }
                else if (X == max_idx) { s->f_model[vg_XY] = 4; s->delta_z[vg_XY] = 1; }
                else if (Y == 0)       { s->f_model[vg_XY] = 2; s->delta_z[vg_XY] = 1; }
                else                   { s->f_model[vg_XY] = 6; s->delta_z[vg_XY] = 1; }
            }

            /* Lake/ponding detection for true local minima only.
               f_model == 0 means no neighbor is lower, but this triggers
               for both depressions (where neighbors are higher) and flat
               plateaus (where neighbors are at the same elevation).
               Only detect lakes when at least one neighbor is strictly
               higher, indicating a genuine depression. */
            if (s->f_model[vg_XY] == 0) {
                int is_depression = 0;
                for (DX = A; DX <= B && !is_depression; DX++)
                    for (DY = C; DY <= D && !is_depression; DY++)
                        if ((DX || DY) &&
                            (Y + DY) < gs && (X + DX) < gs &&
                            (X + DX) >= 0 && (Y + DY) >= 0)
                            if (s->terrain[((X + DX) * gs) + Y + DY] > s->terrain[vg_XY])
                                is_depression = 1;

                if (is_depression) {
                    for (DX = A; DX <= B; DX++) {
                        for (DY = C; DY <= D; DY++) {
                            if ((DX || DY) &&
                                (Y + DY) < gs && (X + DX) < gs &&
                                (X + DX) >= 0 && (Y + DY) >= 0) {
                                aplace = ((X + DX) * gs) + Y + DY;
                                if ((s->terrain[vg_XY] + s->river_a[vg_XY]) > s->terrain[aplace]
                                    && (s->terrain[vg_XY] <= s->terrain[aplace])) {
                                    s->lakes[aplace] = s->terrain[vg_XY] + s->river_a[vg_XY];
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    /* Ponding expansion */
    for (X = 0; X < gs; X++) {
        for (Y = 0; Y < gs; Y++) {
            vg_XY = (X * gs) + Y;
            if (s->lakes[vg_XY]) {
                A = 0; B = 0; C = 0; D = 0;
                lakec = 1;
                while (lakec) {
                    toggle = 0;
                    if ((X + A) > 0)         { A--; toggle++; }
                    if ((X + B) < max_idx)   { B++; toggle++; }
                    if ((Y + C) > 0)         { C--; toggle++; }
                    if ((Y + D) < max_idx)   { D++; toggle++; }
                    lakec = 0;
                    if (!toggle) break;

                    for (DX = A; DX <= B; DX++) {
                        for (DY = C; DY <= D; DY++) {
                            if ((DX == A || DX == B) || (DY == C || DY == D)) {
                                aplace = (X + DX) * gs + (Y + DY);
                                if (s->terrain[aplace] < s->lakes[vg_XY]
                                    && s->terrain[aplace] >= s->terrain[vg_XY]
                                    && s->lakes[aplace] != s->lakes[vg_XY]) {
                                    for (tdx = -1; tdx <= 1; tdx++) {
                                        for (tdy = -1; tdy <= 1; tdy++) {
                                            int ni = (X + DX + tdx) * gs + (Y + DY + tdy);
                                            if (ni >= 0 && ni < s->total_cells) {
                                                if (s->lakes[ni] == s->lakes[vg_XY]) {
                                                    lakec++;
                                                    s->lakes[aplace] = s->lakes[vg_XY];
                                                }
                                            }
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    /* Watershed accumulation via flow tracing + wash/rill erosion */
    for (X = 0; X < gs; X++) {
        for (Y = 0; Y < gs; Y++) {
            X1 = X;
            Y1 = Y;
            if (s->terrain[X1 * gs + Y1] > 0) {
                do {
                    vg_row = X1 * gs;
                    switch (s->f_model[vg_row + Y1] % 10) {
                        case 1: DX = -1; DY = -1; break;
                        case 2: DX =  0; DY = -1; break;
                        case 3: DX =  1; DY = -1; break;
                        case 4: DX =  1; DY =  0; break;
                        case 5: DX =  1; DY =  1; break;
                        case 6: DX =  0; DY =  1; break;
                        case 7: DX = -1; DY =  1; break;
                        case 8: DX = -1; DY =  0; break;
                        case 0: DX =  0; DY =  0; break;
                        default: DX = 0; DY = 0; break;
                    }

                    if ((X1 + DX) >= 0 && (X1 + DX) < gs &&
                        (Y1 + DY) >= 0 && (Y1 + DY) < gs &&
                        s->terrain[((X1 + DX) * gs) + (Y1 + DY)] > 0) {
                        s->river_a[((X1 + DX) * gs) + (Y1 + DY)]++;
                    }

                    /* Wash/rill erosion - flag with +10 to avoid recalculation */
                    if (s->f_model[(X1 * gs) + Y1] < 10) {
                        base = (double)(s->delta_z[vg_row + Y1] / 10000.0);
                        new_value = (int)(0.5 + (25.11886431 * pow(base, exponent)));
                        s->entrain[vg_row + Y1] += new_value;
                        /* Deposit to actual downhill neighbor (X1+DX, Y1+DY).
                           Original had entrain[vg_row + Y1 + DY] which only
                           offset in Y, missing the DX row offset — so for
                           diagonal/horizontal flow the deposition went to
                           the wrong cell or cancelled out (DY==0). */
                        {
                            int dep_x = X1 + DX, dep_y = Y1 + DY;
                            if (dep_x >= 0 && dep_x < gs &&
                                dep_y >= 0 && dep_y < gs)
                                s->entrain[dep_x * gs + dep_y] -= new_value;
                        }
                        s->f_model[vg_row + Y1] += 10;
                    }

                    X1 += DX;
                    Y1 += DY;
                } while ((X1 >= 0) && (Y1 >= 0) &&
                         (X1 <= max_idx) && (Y1 <= max_idx) &&
                         (s->f_model[X1 * gs + Y1]) &&
                         (s->delta_z[X1 * gs + Y1]));
            }
        }
    }
}

/* Clamp terrain to original 16-bit range and recompute stats */
static void clamp_and_stats(TES_State *s) {
    int i;
    s->highcount = -32000;
    s->lowcount = 32000;
    s->avecount = 0;
    for (i = 0; i < s->total_cells; i++) {
        if (s->terrain[i] > 32000) s->terrain[i] = 32000;
        else if (s->terrain[i] < -32000) s->terrain[i] = -32000;
        if (s->terrain[i] < s->lowcount)
            s->lowcount = s->terrain[i];
        if (s->terrain[i] > s->highcount)
            s->highcount = s->terrain[i];
        s->avecount += s->terrain[i];
    }
}

/* Compute stats from raw terrain values without rescaling.
   The fractal naturally produces varied peak heights — normalizing
   to a fixed range was what caused the plateau effect (all highs
   mapped to the same ceiling). */
static void compute_stats(TES_State *s) {
    int i;
    s->highcount = -32000;
    s->lowcount = 32000;
    s->avecount = 0;
    for (i = 0; i < s->total_cells; i++) {
        if (s->terrain[i] < s->lowcount)
            s->lowcount = s->terrain[i];
        if (s->terrain[i] > s->highcount)
            s->highcount = s->terrain[i];
        s->avecount += s->terrain[i];
    }
}

/* ----- one erosion step (one "year") ----- */

static void erode_step(TES_State *s) {
    int X, Y;
    int e_row, e_XY;
    int local_delta, local_DX, local_DY, local_wouldbe;
    int local_set[3][3];
    int lset_sum;
    int gs = s->grid_size;

    for (X = 0; X < gs; X++) {
        e_row = X * gs;
        for (Y = 0; Y < gs; Y++) {
            e_XY = e_row + Y;

            /* Cast river_a to unsigned char for erosion math, matching
               the original's unsigned char overflow behavior which
               accidentally capped erosion rates and kept the sim stable. */
            {
            unsigned char eff_ra = (unsigned char)s->river_a[e_XY];

            /* Channel erosion */
            if ((eff_ra >= 10) && s->delta_z[e_XY] && (s->terrain[e_XY] > 0)) {
                s->entrain[e_XY] += (int)(0.5 + (eff_ra * (s->delta_z[e_XY]) / 10000.0));
            }
            /* Deposition at river mouths */
            else if (((s->lakes[e_XY] || eff_ra > 10) && (!s->delta_z[e_XY])) || s->terrain[e_XY] < 0) {
                s->entrain[e_XY] -= (int)(0.5 + (eff_ra * 0.069926812));
            }
            }

            /* Apply erosion/deposition to terrain */
            local_delta = s->entrain[e_XY];
            if (local_delta < 0 && (s->delta_z[e_XY] > 0)) {
                /* Deposition: spread to neighbours */
                lset_sum = 0;
                local_wouldbe = s->terrain[e_XY] - local_delta;
                for (local_DX = -1; local_DX <= 1; local_DX++) {
                    for (local_DY = -1; local_DY <= 1; local_DY++) {
                        if ((X + local_DX) >= 0 && (X + local_DX) < gs &&
                            (Y + local_DY) >= 0 && (Y + local_DY) < gs &&
                            (s->terrain[((X + local_DX) * gs) + (Y + local_DY)] < local_wouldbe) &&
                            (local_DX != 0 || local_DY != 0)) {
                            local_set[local_DX + 1][local_DY + 1] = 1;
                            lset_sum++;
                        } else {
                            local_set[local_DX + 1][local_DY + 1] = 0;
                        }
                    }
                }
                if (lset_sum) {
                    lset_sum++;
                    local_delta /= lset_sum;
                    for (local_DX = -1; local_DX <= 1; local_DX++) {
                        for (local_DY = -1; local_DY <= 1; local_DY++) {
                            if ((X + local_DX) >= 0 && (X + local_DX) < gs &&
                                (Y + local_DY) >= 0 && (Y + local_DY) < gs &&
                                (local_set[local_DX + 1][local_DY + 1] || (!local_DX && !local_DY))) {
                                s->terrain[((X + local_DX) * gs) + (Y + local_DY)] -= local_delta;
                            }
                        }
                    }
                } else {
                    s->terrain[e_XY] -= local_delta;
                }
            } else if (local_delta) {
                s->terrain[e_XY] -= local_delta;
            }

        }
    }

    clamp_and_stats(s);
    values_gen(s, 0);
    s->erosion_count++;
}

/* ===== Exported API ===== */

EMSCRIPTEN_KEEPALIVE
TES_State *tes_create(int grid_size, int tilt, int tiltz, unsigned int seed, int roughness_pct, int sea_level) {
    double roughness = roughness_pct / 100.0;
    if (roughness < 0.1 || roughness > 0.99) roughness = 0.75;
    int array_place;
    TES_State *s = (TES_State *)calloc(1, sizeof(TES_State));
    if (!s) return NULL;

    s->grid_size = grid_size;
    s->total_cells = grid_size * grid_size;
    s->center = grid_size / 2;
    s->max_index = grid_size - 1;
    s->tilt = tilt;
    s->tiltz = tiltz;
    s->sea_level = sea_level;
    s->roughness = roughness;
    s->highcount = -32000;
    s->lowcount = 32000;
    s->avecount = 0;
    s->erosion_count = 0;

    srand(seed);

    s->f_model = (unsigned char *)calloc(s->total_cells, 1);
    s->terrain = (int32_t *)calloc(s->total_cells, sizeof(int32_t));
    s->lakes = (int32_t *)calloc(s->total_cells, sizeof(int32_t));

    if (!s->f_model || !s->terrain || !s->lakes) {
        free(s->f_model); free(s->terrain); free(s->lakes); free(s);
        return NULL;
    }

    for (array_place = 0; array_place < s->total_cells; array_place++) {
        s->f_model[array_place] = 15;
        s->terrain[array_place] = 0;
        s->lakes[array_place] = 0;
    }

    /* Seed center point.  The original used 75 plus a +500 bias per
       vari8 call, which accumulated ~2500-3000 of upward shift through
       the generation chain.  A center seed of 2500 replaces that bias
       cleanly, ensuring most terrain generates above sea level (0). */
    s->f_model[idx(s, s->center, s->center)] = 0;
    s->terrain[idx(s, s->center, s->center)] = 2500;

    /* river_a, delta_z, entrain allocated lazily in values_gen(first=1) */
    s->river_a = NULL;
    s->delta_z = NULL;
    s->entrain = NULL;

    return s;
}

EMSCRIPTEN_KEEPALIVE
void tes_destroy(TES_State *s) {
    if (!s) return;
    free(s->f_model);
    free(s->terrain);
    free(s->delta_z);
    free(s->entrain);
    free(s->lakes);
    free(s->river_a);
    free(s);
}

EMSCRIPTEN_KEEPALIVE
void tes_generate(TES_State *s) {
    int i, gs, mi;
    if (!s) return;
    terrain_gen(s);
    smooth(s);

    /* Smooth edges: set border cells to match their nearest interior
       neighbor so there are no artificial divots at the grid boundary. */
    gs = s->grid_size;
    mi = s->max_index;
    for (i = 0; i < gs; i++) {
        s->terrain[0 * gs + i]  = s->terrain[1 * gs + i];       /* top row */
        s->terrain[mi * gs + i] = s->terrain[(mi-1) * gs + i];  /* bottom row */
        s->terrain[i * gs + 0]  = s->terrain[i * gs + 1];       /* left col */
        s->terrain[i * gs + mi] = s->terrain[i * gs + (mi-1)];  /* right col */
    }

    /* Shift terrain relative to sea level.  Higher sea_level = more ocean. */
    if (s->sea_level) {
        for (i = 0; i < s->total_cells; i++)
            s->terrain[i] -= s->sea_level;
    }

    compute_stats(s);
    values_gen(s, 1);
}

EMSCRIPTEN_KEEPALIVE
void tes_erode_step(TES_State *s) {
    if (!s) return;
    erode_step(s);
}

EMSCRIPTEN_KEEPALIVE
int32_t *tes_get_terrain(TES_State *s) {
    return s ? s->terrain : NULL;
}

EMSCRIPTEN_KEEPALIVE
uint16_t *tes_get_river_a(TES_State *s) {
    return s ? s->river_a : NULL;
}

EMSCRIPTEN_KEEPALIVE
int32_t *tes_get_lakes(TES_State *s) {
    return s ? s->lakes : NULL;
}

EMSCRIPTEN_KEEPALIVE
int tes_get_grid_size(TES_State *s) {
    return s ? s->grid_size : 0;
}

EMSCRIPTEN_KEEPALIVE
int tes_get_high(TES_State *s) {
    return s ? s->highcount : 0;
}

EMSCRIPTEN_KEEPALIVE
int tes_get_low(TES_State *s) {
    return s ? s->lowcount : 0;
}

EMSCRIPTEN_KEEPALIVE
long tes_get_ave(TES_State *s) {
    return s ? s->avecount : 0;
}

EMSCRIPTEN_KEEPALIVE
unsigned int tes_get_erosion_count(TES_State *s) {
    return s ? s->erosion_count : 0;
}
