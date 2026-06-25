#' CML molecular-monitoring data (real cohort) for U-DDBART-IC
#'
#' Anonymised BCR-ABL monitoring data for 84 imatinib-treated chronic myeloid
#' leukaemia (CML) patients, formatted for [uddbart()]. The event of interest is
#' time to deep molecular response (MR4.5). Provided as two linked tables.
#'
#' @format
#' \describe{
#'   \item{`cml_long`}{Long-format biomarker monitoring data (469 rows): one row
#'     per patient-visit, with `patient_id`, `t_months` (months since imatinib
#'     start) and `log_mrd` (observed log molecular residual disease).}
#'   \item{`cml_event`}{Patient-level interval-censoring data (84 rows): one row
#'     per patient, with `patient_id`, `L` and `R` (the visit times bracketing
#'     the first observed MR4.5; the event time lies in \eqn{(L, R]}), `C` (the
#'     right-censoring time) and `delta` (1 = MR4.5 observed, 0 = censored).
#'     67 patients reach MR4.5; 17 are censored.}
#' }
#' @source Anonymised CML molecular-monitoring cohort (2026).
#' @name cml_data
#' @keywords datasets
NULL

#' @rdname cml_data
#' @format NULL
"cml_long"

#' @rdname cml_data
#' @format NULL
"cml_event"
