# The @author section below is written by hand and must follow Authors@R in
# DESCRIPTION. The generated one sets roles in square brackets, which the
# markdown (llms.txt) copy of the page escapes into a display-math pair.

#' @section Unequal Probability Sampling:
#' \itemize{
#'   \item [unequal_prob_wor()] - Without replacement: CPS (maximum entropy),
#'     Sampford, Brewer, systematic PPS, Poisson, SPS (sequential Poisson),
#'     Pareto
#'   \item [unequal_prob_wr()] - With replacement: Chromy and systematic
#'     PPS (both with minimum replacement), multinomial PPS
#' }
#'
#' @section Equal Probability Sampling:
#' \itemize{
#'   \item [equal_prob_wor()] - Without replacement: SRS, systematic,
#'     Bernoulli (random size)
#'   \item [equal_prob_wr()] - With replacement: SRS
#' }
#'
#' @section Balanced Sampling:
#' \itemize{
#'   \item [balanced_wor()] - Cube method (Deville & \enc{Tillé}{Tille}, 2004) for
#'     balanced sampling with unequal probabilities, with optional
#'     stratification (Chauvet, 2009), the local pivotal method 2
#'     (\enc{Grafström}{Grafstrom}, \enc{Lundström}{Lundstrom} &
#'     Schelin, 2012), and spatially correlated Poisson sampling
#'     (\enc{Grafström}{Grafstrom}, 2012) for spatially balanced,
#'     well-spread sampling
#'   \item [balanced_wr()] - Cube method with replacement (Rubin &
#'     Chauvet, 2026), with hit counts balanced on auxiliary totals
#' }
#'
#' @section Sample Diagnostics:
#' \itemize{
#'   \item [sample_balance()] - Balance of a realized sample on auxiliary
#'     totals, and spatial balance by the local balance measure (Prentius &
#'     \enc{Grafström}{Grafstrom}, 2024) or the Voronoi measure (Stevens &
#'     Olsen, 2004)
#'   \item [spread_neighbors()] - Nearest sampled neighbors on the
#'     spreading variables, with the samplers' metric and ties, for
#'     local-neighborhood variance estimators
#' }
#'
#' @section Custom Methods:
#' \itemize{
#'   \item [register_method()] - Add a sampling method to a dispatcher,
#'     with its capabilities and what it declares for variance estimation
#'   \item [method_spec()] - The declarations of a built-in or registered
#'     method
#'   \item [registered_methods()], [is_registered_method()],
#'     [unregister_method()] - List, test and remove registered methods
#' }
#'
#' @section Conditions:
#' Errors and warnings carry classes, listed in [sondage_conditions], so
#' calling code can test the class instead of the message.
#'
#' @section Design Queries:
#' All sampling functions return objects of class `"sondage_sample"`.
#' Use these generics to query the design:
#'
#' \itemize{
#'   \item [inclusion_prob()] - First-order inclusion probabilities
#'   \item [expected_hits()] - Expected number of selections (WR)
#'   \item [joint_inclusion_prob()] - Joint inclusion probabilities (WOR)
#'   \item [joint_expected_hits()] - Pairwise expectations (WR)
#'   \item [sampling_cov()] - Sampling covariance matrix
#' }
#'
#' @section Joint Probability Approximations:
#' Standalone approximation functions for joint inclusion
#' probabilities, useful as `joint_fn` arguments to
#' [register_method()]:
#'
#' \itemize{
#'   \item [he_jip()] - High-entropy approximation (Brewer &
#'     Donadio, 2003). Recommended default for high-entropy designs,
#'     within the limits stated in [joint_inclusion_prob()].
#'   \item [hajek_jip()] - Hajek (1964) approximation based on
#'     conditional Poisson (rejective) sampling theory. Simpler
#'     formula, slightly less accurate.
#' }
#'
#' For without-replacement designs, the stored `pik` vector is the
#' design-defining target. For most methods this equals the true
#' first-order inclusion probabilities. For order-sampling methods
#' (`"sps"`, `"pareto"`), the true probabilities are only approximately
#' equal to the target.
#'
#' @section Size-to-probability conversion:
#' \itemize{
#'   \item [inclusion_prob()] - Compute inclusion probabilities from size
#'     measures (with capping for certainty selections)
#'   \item [expected_hits()] - Compute expected hits from size measures
#'     (simple proportional allocation, no capping)
#' }
#'
#' @references
#' \enc{Tillé}{Tille}, Y. (2006). \emph{Sampling Algorithms}. Springer Series in
#'   Statistics.
#'
#' Chromy, J.R. (2009). Some generalizations of the Horvitz-Thompson
#'   estimator. \emph{Proceedings of the Survey Research Methods Section,
#'   American Statistical Association}.
#'
#' @author
#' \strong{Maintainer}: Ahmadou Dicko \email{mail@ahmadoudicko.com}
#' (\href{https://orcid.org/0000-0002-9654-7582}{ORCID})
#'
#' Other contributors:
#' \itemize{
#'   \item Thomas Lumley \email{t.lumley@auckland.ac.nz} (contributor)
#'   \item Wilmer Prentius (contributor and copyright holder), author of the
#'     BalancedSampling 2.0.6 (GPL >= 2) cube implementation from which
#'     src/cube.c was ported
#' }
#'
#' @importFrom stats runif rbinom
#'
#' @useDynLib sondage, .registration = TRUE
"_PACKAGE"
