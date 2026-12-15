#include <R.h>
#include <Rinternals.h>
#include <R_ext/Rdynload.h>

extern SEXP boodd_native_version(void);
extern SEXP boodd_fill_tiles_3d(SEXP narr, SEXP arr,
                                SEXP tile_start1, SEXP tile_start2,
                                SEXP tile_start3, SEXP block_start1,
                                SEXP block_start2, SEXP block_start3,
                                SEXP blens);
extern SEXP boodd_fill_tiles_3d_random(SEXP narr, SEXP arr,
                                       SEXP tile_start1, SEXP tile_start2,
                                       SEXP tile_start3, SEXP origin_start1,
                                       SEXP origin_start2, SEXP origin_start3,
                                       SEXP blens);
extern SEXP boodd_regen_atom_fill(SEXP nx, SEXP x, SEXP starts, SEXP lens,
                                  SEXP draws);
extern SEXP boodd_regen_atom_draw_fill(SEXP nx, SEXP x, SEXP starts,
                                       SEXP lens, SEXP n_sexp);
extern SEXP boodd_genmm1_path(SEXP U, SEXP DT, SEXP out, SEXP n2);
extern SEXP boodd_genetarch_path(SEXP Z, SEXP alpha1, SEXP alpha2, SEXP beta);
extern SEXP boodd_theta_rb_submax(SEXP X, SEXP atom);
extern SEXP boodd_naradamar_direct(SEXP Sx, SEXP Sy, SEXP x, SEXP bandwidth);
extern SEXP boodd_epsilon_stats(SEXP S, SEXP f, SEXP x, SEXP s, SEXP eps,
                                SEXP p_XiXip1);
extern SEXP boodd_theta_submax(SEXP x, SEXP regen, SEXP lower, SEXP upper);
extern SEXP boodd_sieve_reconstruct(SEXP xstar, SEXP x, SEXP phi,
                                    SEXP eps_star, SEXP order);
extern SEXP boodd_seasonal_acf_default(SEXP x, SEXP tau, SEXP period,
                                       SEXP muhat, SEXP w);
extern SEXP boodd_mark_boot_path(SEXP xstar, SEXP x, SEXP h_sexp);
extern SEXP boodd_blockboot_fixed_draw_fill(SEXP nx, SEXP x, SEXP count_sexp,
                                            SEXP block_len_sexp,
                                            SEXP n_blocks_sexp,
                                            SEXP nonoverlap_sexp);
extern SEXP boodd_fieldbootP_random_fill(SEXP narr, SEXP arr, SEXP dlens,
                                         SEXP blens, SEXP method_sexp);
extern SEXP boodd_seasonal_block_draw_fill(SEXP nx, SEXP x, SEXP seasons,
                                           SEXP base_counts, SEXP period_sexp,
                                           SEXP block_len_sexp,
                                           SEXP circular_sexp);
extern SEXP boodd_blockboot_stationary_draw_fill(SEXP nx, SEXP x,
                                                 SEXP n_starts_sexp,
                                                 SEXP target_len_sexp,
                                                 SEXP p_sexp);

static const R_CallMethodDef CallEntries[] = {
    {"boodd_native_version", (DL_FUNC) &boodd_native_version, 0},
    {"boodd_fill_tiles_3d", (DL_FUNC) &boodd_fill_tiles_3d, 9},
    {"boodd_fill_tiles_3d_random", (DL_FUNC) &boodd_fill_tiles_3d_random, 9},
    {"boodd_regen_atom_fill", (DL_FUNC) &boodd_regen_atom_fill, 5},
    {"boodd_regen_atom_draw_fill", (DL_FUNC) &boodd_regen_atom_draw_fill, 5},
    {"boodd_genmm1_path", (DL_FUNC) &boodd_genmm1_path, 4},
    {"boodd_genetarch_path", (DL_FUNC) &boodd_genetarch_path, 4},
    {"boodd_theta_rb_submax", (DL_FUNC) &boodd_theta_rb_submax, 2},
    {"boodd_naradamar_direct", (DL_FUNC) &boodd_naradamar_direct, 4},
    {"boodd_epsilon_stats", (DL_FUNC) &boodd_epsilon_stats, 6},
    {"boodd_theta_submax", (DL_FUNC) &boodd_theta_submax, 4},
    {"boodd_sieve_reconstruct", (DL_FUNC) &boodd_sieve_reconstruct, 5},
    {"boodd_seasonal_acf_default", (DL_FUNC) &boodd_seasonal_acf_default, 5},
    {"boodd_mark_boot_path", (DL_FUNC) &boodd_mark_boot_path, 3},
    {"boodd_blockboot_fixed_draw_fill", (DL_FUNC) &boodd_blockboot_fixed_draw_fill, 6},
    {"boodd_fieldbootP_random_fill", (DL_FUNC) &boodd_fieldbootP_random_fill, 5},
    {"boodd_seasonal_block_draw_fill", (DL_FUNC) &boodd_seasonal_block_draw_fill, 7},
    {"boodd_blockboot_stationary_draw_fill", (DL_FUNC) &boodd_blockboot_stationary_draw_fill, 5},
    {NULL, NULL, 0}
};

void R_init_boodd(DllInfo *dll) {
    R_registerRoutines(dll, NULL, CallEntries, NULL, NULL);
    R_useDynamicSymbols(dll, FALSE);
}
