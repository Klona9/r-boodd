##
# ------------------------------------------------------------------------
#
# Deprecated function names --
#
# Up to version 0.1 the exported functions mixed several naming conventions
# (dots, camel case, snake case). They now all use snake case. The former
# names are kept here: each of them calls the new function with the same
# arguments and signals a deprecation warning.
#
# ------------------------------------------------------------------------
##
#' @name boodd-deprecated
#' @title Deprecated Function Names
#' @description All exported functions of the package now follow a single
#' naming convention (lower case, words separated by underscores). The former
#' names still work: they call the new functions with the same arguments and
#' give a deprecation warning. They will be removed in a future version.
#' @param ... Arguments passed to the new function.
#' @return The value of the new function.
#' @details
#' \tabular{ll}{
#' \strong{Former name} \tab \strong{New name} \cr
#' \code{b.star} \tab \code{\link{b_star}} \cr
#' \code{blockboot.seasonal} \tab \code{\link{blockboot_seasonal}} \cr
#' \code{block.sub} \tab \code{\link{block_sub}} \cr
#' \code{field.sub} \tab \code{\link{field_sub}} \cr
#' \code{rate.sub} \tab \code{\link{rate_sub}} \cr
#' \code{rate.block.sub} \tab \code{\link{rate_block_sub}} \cr
#' \code{best.sub.size.iid} \tab \code{\link{best_sub_size_iid}} \cr
#' \code{best.block.sub.size} \tab \code{\link{best_block_sub_size}} \cr
#' \code{para.boot} \tab \code{\link{para_boot}} \cr
#' \code{embb.sample} \tab \code{\link{embb_sample}} \cr
#' \code{findBestEpsilon} \tab \code{\link{find_best_epsilon}} \cr
#' \code{smallEnsemble} \tab \code{\link{small_ensemble}} \cr
#' \code{fastNadaraya} \tab \code{\link{fast_nadaraya}} \cr
#' \code{seasonalMean} \tab \code{\link{seasonal_mean}} \cr
#' \code{seasonalVar} \tab \code{\link{seasonal_var}} \cr
#' \code{seasonalACF} \tab \code{\link{seasonal_acf}} \cr
#' \code{meanCoeff} \tab \code{\link{mean_coeff}} \cr
#' \code{acfCoeff} \tab \code{\link{acf_coeff}} \cr
#' \code{qVar} \tab \code{\link{q_var}} \cr
#' \code{jackVar} \tab \code{\link{jack_var}} \cr
#' \code{jackVarBlock} \tab \code{\link{jack_var_block}} \cr
#' \code{jackVarRegen} \tab \code{\link{jack_var_regen}} \cr
#' \code{jackVarRegen.atom} \tab \code{\link{jack_var_regen_atom}} \cr
#' \code{jackVarRegen.smallEnsemble} \tab \code{\link{jack_var_regen_small_ensemble}} \cr
#' \code{jackVarField} \tab \code{\link{jack_var_field}} \cr
#' \code{jackFunc} \tab \code{\link{jack_func}} \cr
#' \code{jackFuncBlock} \tab \code{\link{jack_func_block}} \cr
#' \code{jackFuncRegen} \tab \code{\link{jack_func_regen}} \cr
#' \code{genMM1} \tab \code{\link{gen_mm1}} \cr
#' \code{genETARCH} \tab \code{\link{gen_etarch}} \cr
#' \code{fieldbootP} \tab \code{\link{fieldboot_p}} \cr
#' \code{GetPseudoBlocks} \tab \code{\link{get_pseudo_blocks}} \cr
#' \code{GetBlocks} \tab \code{\link{get_blocks}} \cr
#' \code{f_PseudoBlocks} \tab \code{\link{f_pseudo_blocks}} \cr
#' \code{thetaRB} \tab \code{\link{theta_rb}} \cr
#' \code{thetaARBB} \tab \code{\link{theta_arbb}} \cr
#' }
#' @seealso \code{\link{Deprecated}}
#' @keywords internal
NULL

#' @rdname boodd-deprecated
#' @export
b.star <- function(...) {
  .Deprecated("b_star",package="boodd",old="b.star")
  b_star(...)
}

#' @rdname boodd-deprecated
#' @export
blockboot.seasonal <- function(...) {
  .Deprecated("blockboot_seasonal",package="boodd",old="blockboot.seasonal")
  blockboot_seasonal(...)
}

#' @rdname boodd-deprecated
#' @export
block.sub <- function(...) {
  .Deprecated("block_sub",package="boodd",old="block.sub")
  block_sub(...)
}

#' @rdname boodd-deprecated
#' @export
field.sub <- function(...) {
  .Deprecated("field_sub",package="boodd",old="field.sub")
  field_sub(...)
}

#' @rdname boodd-deprecated
#' @export
rate.sub <- function(...) {
  .Deprecated("rate_sub",package="boodd",old="rate.sub")
  rate_sub(...)
}

#' @rdname boodd-deprecated
#' @export
rate.block.sub <- function(...) {
  .Deprecated("rate_block_sub",package="boodd",old="rate.block.sub")
  rate_block_sub(...)
}

#' @rdname boodd-deprecated
#' @export
best.sub.size.iid <- function(...) {
  .Deprecated("best_sub_size_iid",package="boodd",old="best.sub.size.iid")
  best_sub_size_iid(...)
}

#' @rdname boodd-deprecated
#' @export
best.block.sub.size <- function(...) {
  .Deprecated("best_block_sub_size",package="boodd",old="best.block.sub.size")
  best_block_sub_size(...)
}

#' @rdname boodd-deprecated
#' @export
para.boot <- function(...) {
  .Deprecated("para_boot",package="boodd",old="para.boot")
  para_boot(...)
}

#' @rdname boodd-deprecated
#' @export
embb.sample <- function(...) {
  .Deprecated("embb_sample",package="boodd",old="embb.sample")
  embb_sample(...)
}

#' @rdname boodd-deprecated
#' @export
findBestEpsilon <- function(...) {
  .Deprecated("find_best_epsilon",package="boodd",old="findBestEpsilon")
  find_best_epsilon(...)
}

#' @rdname boodd-deprecated
#' @export
smallEnsemble <- function(...) {
  .Deprecated("small_ensemble",package="boodd",old="smallEnsemble")
  small_ensemble(...)
}

#' @rdname boodd-deprecated
#' @export
fastNadaraya <- function(...) {
  .Deprecated("fast_nadaraya",package="boodd",old="fastNadaraya")
  fast_nadaraya(...)
}

#' @rdname boodd-deprecated
#' @export
seasonalMean <- function(...) {
  .Deprecated("seasonal_mean",package="boodd",old="seasonalMean")
  seasonal_mean(...)
}

#' @rdname boodd-deprecated
#' @export
seasonalVar <- function(...) {
  .Deprecated("seasonal_var",package="boodd",old="seasonalVar")
  seasonal_var(...)
}

#' @rdname boodd-deprecated
#' @export
seasonalACF <- function(...) {
  .Deprecated("seasonal_acf",package="boodd",old="seasonalACF")
  seasonal_acf(...)
}

#' @rdname boodd-deprecated
#' @export
meanCoeff <- function(...) {
  .Deprecated("mean_coeff",package="boodd",old="meanCoeff")
  mean_coeff(...)
}

#' @rdname boodd-deprecated
#' @export
acfCoeff <- function(...) {
  .Deprecated("acf_coeff",package="boodd",old="acfCoeff")
  acf_coeff(...)
}

#' @rdname boodd-deprecated
#' @export
qVar <- function(...) {
  .Deprecated("q_var",package="boodd",old="qVar")
  q_var(...)
}

#' @rdname boodd-deprecated
#' @export
jackVar <- function(...) {
  .Deprecated("jack_var",package="boodd",old="jackVar")
  jack_var(...)
}

#' @rdname boodd-deprecated
#' @export
jackVarBlock <- function(...) {
  .Deprecated("jack_var_block",package="boodd",old="jackVarBlock")
  jack_var_block(...)
}

#' @rdname boodd-deprecated
#' @export
jackVarRegen <- function(...) {
  .Deprecated("jack_var_regen",package="boodd",old="jackVarRegen")
  jack_var_regen(...)
}

#' @rdname boodd-deprecated
#' @export
jackVarRegen.atom <- function(...) {
  .Deprecated("jack_var_regen_atom",package="boodd",old="jackVarRegen.atom")
  jack_var_regen_atom(...)
}

#' @rdname boodd-deprecated
#' @export
jackVarRegen.smallEnsemble <- function(...) {
  .Deprecated("jack_var_regen_small_ensemble",package="boodd",old="jackVarRegen.smallEnsemble")
  jack_var_regen_small_ensemble(...)
}

#' @rdname boodd-deprecated
#' @export
jackVarField <- function(...) {
  .Deprecated("jack_var_field",package="boodd",old="jackVarField")
  jack_var_field(...)
}

#' @rdname boodd-deprecated
#' @export
jackFunc <- function(...) {
  .Deprecated("jack_func",package="boodd",old="jackFunc")
  jack_func(...)
}

#' @rdname boodd-deprecated
#' @export
jackFuncBlock <- function(...) {
  .Deprecated("jack_func_block",package="boodd",old="jackFuncBlock")
  jack_func_block(...)
}

#' @rdname boodd-deprecated
#' @export
jackFuncRegen <- function(...) {
  .Deprecated("jack_func_regen",package="boodd",old="jackFuncRegen")
  jack_func_regen(...)
}

#' @rdname boodd-deprecated
#' @export
genMM1 <- function(...) {
  .Deprecated("gen_mm1",package="boodd",old="genMM1")
  gen_mm1(...)
}

#' @rdname boodd-deprecated
#' @export
genETARCH <- function(...) {
  .Deprecated("gen_etarch",package="boodd",old="genETARCH")
  gen_etarch(...)
}

#' @rdname boodd-deprecated
#' @export
fieldbootP <- function(...) {
  .Deprecated("fieldboot_p",package="boodd",old="fieldbootP")
  fieldboot_p(...)
}

#' @rdname boodd-deprecated
#' @export
GetPseudoBlocks <- function(...) {
  .Deprecated("get_pseudo_blocks",package="boodd",old="GetPseudoBlocks")
  get_pseudo_blocks(...)
}

#' @rdname boodd-deprecated
#' @export
GetBlocks <- function(...) {
  .Deprecated("get_blocks",package="boodd",old="GetBlocks")
  get_blocks(...)
}

#' @rdname boodd-deprecated
#' @export
f_PseudoBlocks <- function(...) {
  .Deprecated("f_pseudo_blocks",package="boodd",old="f_PseudoBlocks")
  f_pseudo_blocks(...)
}

#' @rdname boodd-deprecated
#' @export
thetaRB <- function(...) {
  .Deprecated("theta_rb",package="boodd",old="thetaRB")
  theta_rb(...)
}

#' @rdname boodd-deprecated
#' @export
thetaARBB <- function(...) {
  .Deprecated("theta_arbb",package="boodd",old="thetaARBB")
  theta_arbb(...)
}

# Warning for a former (deprecated) argument name; the value is still used
.boodd_deprecated_arg <- function(old, new) {
  warning(sprintf("argument '%s' is deprecated; please use '%s' instead.", old, new),
          call. = FALSE)
}
