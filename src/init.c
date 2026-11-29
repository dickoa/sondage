#include <R.h>
#include <Rinternals.h>
#include <R_ext/Rdynload.h>
#include <stdlib.h>

extern SEXP C_balance_cells(SEXP spread, SEXP pik, SEXP sample, SEXP X);
extern SEXP C_spread_neighbors(SEXP spread, SEXP sample, SEXP k);
extern SEXP C_up_brewer(SEXP pik);
extern SEXP C_up_sampford(SEXP pik);
extern SEXP C_inclusion_prob(SEXP a, SEXP n);
extern SEXP C_sum_compensated(SEXP x);
extern SEXP C_stratum_sums(SEXP x, SEXP codes, SEXP n_strata);
extern SEXP C_cps_single(SEXP pik);
extern SEXP C_cps_design(SEXP pik);
extern SEXP C_cps_draw_batch(SEXP design, SEXP n_samples);
extern SEXP C_up_chromy(SEXP x, SEXP n);
extern SEXP C_up_chromy_batch(SEXP x, SEXP n, SEXP nrep);
extern SEXP C_chromy_joint_exact(SEXP x, SEXP n, SEXP idx);
extern SEXP C_cps_jip(SEXP pik);
extern SEXP C_cps_jip_sub(SEXP pik, SEXP idx);
extern SEXP C_sampford_jip(SEXP pik);
extern SEXP C_sampford_jip_sub(SEXP pik, SEXP idx);
extern SEXP C_up_systematic_jip(SEXP pik);
extern SEXP C_up_systematic_jip_sub(SEXP pik, SEXP idx);
extern SEXP C_high_entropy_jip(SEXP pik, SEXP eps);
extern SEXP C_brewer_jip(SEXP pik, SEXP n_draws);
extern SEXP C_up_systematic(SEXP pik);
extern SEXP C_up_wr_systematic(SEXP e, SEXP n);
extern SEXP C_up_wr_systematic_batch(SEXP e, SEXP n, SEXP nrep);
extern SEXP C_wr_systematic_jeh(SEXP e, SEXP n);
extern SEXP C_wr_systematic_jeh_sub(SEXP e, SEXP n, SEXP idx);
extern SEXP C_up_poisson(SEXP pik, SEXP prn);
extern SEXP C_up_sps(SEXP pik, SEXP prn);
extern SEXP C_up_pareto(SEXP pik, SEXP prn);
extern SEXP C_cube(SEXP prob, SEXP X, SEXP B, SEXP r, SEXP eps);
extern SEXP C_cube_batch(SEXP prob, SEXP X, SEXP B, SEXP r, SEXP eps, SEXP nrep, SEXP n);
extern SEXP C_cube_wr(SEXP prob, SEXP X, SEXP eps);
extern SEXP C_cube_wr_batch(SEXP prob, SEXP X, SEXP eps, SEXP nrep);
extern SEXP C_cube_wr_flight(SEXP prob, SEXP X, SEXP eps);
extern SEXP C_cube_wr_stratified(SEXP prob, SEXP X, SEXP strata, SEXP eps);
extern SEXP C_cube_wr_stratified_batch(SEXP prob, SEXP X, SEXP strata, SEXP eps, SEXP nrep);
extern SEXP C_cube_stratified(SEXP prob, SEXP X, SEXP strata, SEXP eps);
extern SEXP C_cube_stratified_batch(SEXP prob, SEXP X, SEXP strata, SEXP eps, SEXP nrep, SEXP n);
extern SEXP C_lpm2(SEXP pik, SEXP z, SEXP eps);
extern SEXP C_lpm2_batch(SEXP pik, SEXP z, SEXP eps, SEXP nrep, SEXP n);
extern SEXP C_scps(SEXP pik, SEXP z, SEXP eps, SEXP prn);
extern SEXP C_scps_batch(SEXP pik, SEXP z, SEXP eps, SEXP nrep, SEXP n);

static const R_CallMethodDef CallEntries[] = {
    {"C_up_brewer",               (DL_FUNC) &C_up_brewer,               1},
    {"C_up_sampford",             (DL_FUNC) &C_up_sampford,             1},
    {"C_inclusion_prob",          (DL_FUNC) &C_inclusion_prob,          2},
    {"C_sum_compensated",         (DL_FUNC) &C_sum_compensated,         1},
    {"C_stratum_sums",            (DL_FUNC) &C_stratum_sums,            3},
    {"C_cps_single",              (DL_FUNC) &C_cps_single,              1},
    {"C_cps_design",              (DL_FUNC) &C_cps_design,              1},
    {"C_cps_draw_batch",          (DL_FUNC) &C_cps_draw_batch,          2},
    {"C_up_chromy",               (DL_FUNC) &C_up_chromy,               2},
    {"C_up_chromy_batch",         (DL_FUNC) &C_up_chromy_batch,         3},
    {"C_chromy_joint_exact",      (DL_FUNC) &C_chromy_joint_exact,      3},
    {"C_cps_jip",                 (DL_FUNC) &C_cps_jip,                 1},
    {"C_cps_jip_sub",             (DL_FUNC) &C_cps_jip_sub,             2},
    {"C_sampford_jip",            (DL_FUNC) &C_sampford_jip,            1},
    {"C_sampford_jip_sub",        (DL_FUNC) &C_sampford_jip_sub,        2},
    {"C_up_systematic_jip",     (DL_FUNC) &C_up_systematic_jip,     1},
    {"C_up_systematic_jip_sub", (DL_FUNC) &C_up_systematic_jip_sub, 2},
    {"C_high_entropy_jip",      (DL_FUNC) &C_high_entropy_jip,      2},
    {"C_brewer_jip",            (DL_FUNC) &C_brewer_jip,            2},
    {"C_up_systematic",         (DL_FUNC) &C_up_systematic,         1},
    {"C_up_wr_systematic",      (DL_FUNC) &C_up_wr_systematic,      2},
    {"C_up_wr_systematic_batch", (DL_FUNC) &C_up_wr_systematic_batch, 3},
    {"C_wr_systematic_jeh",     (DL_FUNC) &C_wr_systematic_jeh,     2},
    {"C_wr_systematic_jeh_sub", (DL_FUNC) &C_wr_systematic_jeh_sub, 3},
    {"C_up_poisson",            (DL_FUNC) &C_up_poisson,            2},
    {"C_up_sps",                (DL_FUNC) &C_up_sps,                2},
    {"C_up_pareto",             (DL_FUNC) &C_up_pareto,             2},
    {"C_cube",                  (DL_FUNC) &C_cube,                  5},
    {"C_cube_batch",            (DL_FUNC) &C_cube_batch,            7},
    {"C_cube_wr",               (DL_FUNC) &C_cube_wr,               3},
    {"C_cube_wr_batch",         (DL_FUNC) &C_cube_wr_batch,         4},
    {"C_cube_wr_flight",        (DL_FUNC) &C_cube_wr_flight,        3},
    {"C_cube_wr_stratified",    (DL_FUNC) &C_cube_wr_stratified,    4},
    {"C_cube_wr_stratified_batch", (DL_FUNC) &C_cube_wr_stratified_batch, 5},
    {"C_cube_stratified",       (DL_FUNC) &C_cube_stratified,       4},
    {"C_cube_stratified_batch", (DL_FUNC) &C_cube_stratified_batch, 6},
    {"C_lpm2",                  (DL_FUNC) &C_lpm2,                  3},
    {"C_lpm2_batch",            (DL_FUNC) &C_lpm2_batch,            5},
    {"C_scps",                  (DL_FUNC) &C_scps,                  4},
    {"C_scps_batch",            (DL_FUNC) &C_scps_batch,            5},
    {"C_balance_cells",         (DL_FUNC) &C_balance_cells,         4},
    {"C_spread_neighbors",      (DL_FUNC) &C_spread_neighbors,      3},
    {NULL, NULL, 0}
};

void R_init_sondage(DllInfo *dll) {
    R_registerRoutines(dll, NULL, CallEntries, NULL, NULL);
    R_useDynamicSymbols(dll, FALSE);
    R_forceSymbols(dll, TRUE);
}
