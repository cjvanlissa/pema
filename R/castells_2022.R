#' Placebo Response in ADHD Trials
#'
#' Study-level data used by Castells et al. (2022) to examine predictors of
#' placebo response in attention-deficit/hyperactivity disorder (ADHD) trials.
#' The dataset contains 94 trial records from the Minerva database. The source
#' workbook includes imputed values for selected variables; these values are
#' retained in this processed dataset.
#'
#' Placebo response is represented by the change in ADHD symptom severity:
#' lower (more negative) values indicate greater symptom improvement. The
#' sampling variance is calculated as the squared imputed standard deviation
#' divided by the number of participants in the placebo group.
#'
#' @format A data frame with 94 rows and 23 columns:
#' \describe{
#'   \item{id}{Integer study identifier, shared by records with the same author.}
#'   \item{author}{First author and publication year label from the source data.}
#'   \item{yi}{Mean change in ADHD symptom severity in the placebo group.}
#'   \item{vi}{Sampling variance of the mean change, calculated as SD squared divided by sample size.}
#'   \item{mean_age}{Mean participant age.}
#'   \item{prop_male}{Proportion of participants who were male.}
#'   \item{adhd_severity}{Mean baseline ADHD severity score.}
#'   \item{treatment_naive}{Whether treatment-naive status was an inclusion criterion.}
#'   \item{prop_white}{Proportion of participants identified as White.}
#'   \item{stimulant}{Whether a stimulant was investigated.}
#'   \item{therapy}{Whether psychotherapy was provided concomitantly.}
#'   \item{approved_drug}{Whether the drug was approved for ADHD.}
#'   \item{parallel_design}{Whether the study used a parallel-group design.}
#'   \item{study_sites}{Number of study centers.}
#'   \item{fixed_dosage}{Whether drug dosage was fixed.}
#'   \item{duration}{Treatment duration.}
#'   \item{prop_placebo}{Probability of assignment to placebo.}
#'   \item{comorbidity}{Whether comorbidity was an inclusion criterion.}
#'   \item{itt}{Whether the analysis used an intention-to-treat approach.}
#'   \item{year}{Publication year.}
#'   \item{usa}{Whether the study was conducted in the United States.}
#'   \item{sponsorship}{Whether the study had pharmaceutical-industry sponsorship.}
#'   \item{high_rob}{Whether the study was classified as having high risk of bias.}
#' }
#' Binary study characteristics are coded numerically as in the source workbook.
#'
#' @references Castells, X., Saez, M., Barcheni, M., Cunill, R., Serrano, D.,
#' López, B., & Van Lissa, C. J. (2022). Placebo response and its predictors
#' in attention deficit hyperactivity disorder: A meta-analysis and comparison
#' of meta-regression and MetaForest. *International Journal of
#' Neuropsychopharmacology, 25*(1), 26-35.
#' \doi{10.1093/ijnp/pyab054}
#'
#' Data were obtained from the Minerva database on June 15, 2020. See the
#' accompanying Castells 2022 description file for further information about
#' the data source and study variables.
#'
#' @source Minerva database, https://minervadatabase.org/en
#' @usage data(castells_2022)
"castells_2022"
