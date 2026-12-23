# Run from the repository root. Generate all three files without reading any data.
args <- commandArgs(trailingOnly = TRUE)
check_only <- identical(args, "--check")
if (length(args) && !check_only) stop("Expected no arguments or --check.")

# Match the balanced cohort and proteomics simulation in Track 1.1.1.
set.seed(20261216, kind = "Mersenne-Twister", normal.kind = "Inversion",
         sample.kind = "Rejection")
n <- 48L
subject <- rep(seq_len(n), each = 3L)
visit <- rep(0:2, times = n)
female <- rep(0:1, each = n / 2)
treated <- rep(0:1, n / 2)
age <- runif(n, 30, 65)
bmi <- runif(n, 21, 33)
pheno <- data.frame(
  SAMPLE_ID = sprintf("SAMPLE_%03d_%s", subject, c("BL", "FU1", "FU2")[visit + 1L]),
  FU = factor(visit),
  SUBJECT_ID = sprintf("SUBJ_%03d", subject),
  FEMALE = factor(female[subject]),
  TREATMENT_GROUP = factor(treated[subject]),
  agebl = age[subject],
  agevis = age[subject] + visit + (visit > 0) * runif(length(visit), -0.15, 0.15),
  ethnic = sample(1:2, n, replace = TRUE)[subject],
  race3 = sample(1:3, n, replace = TRUE)[subject],
  mbmi = bmi[subject] - 0.4 * visit * treated[subject] + rnorm(length(visit), sd = 0.5)
)

m <- 60L
baseline <- matrix(rnorm(m * n, mean = 8, sd = 0.8), nrow = m)
shift <- matrix(rnorm(m * n, sd = 0.35), nrow = m)
effects <- c(0.9, -0.8, 0.65, -0.55, 0.4, -0.3, rep(0, m - 6L))
values <- baseline[, subject]
followup <- visit > 0L
values[, followup] <- values[, followup] + shift[, subject[followup]] +
  outer(effects, treated[subject[followup]] * c(1, 1.25)[visit[followup]]) +
  matrix(rnorm(m * sum(followup), sd = 0.25), nrow = m)
colnames(values) <- pheno$SAMPLE_ID
omics <- data.frame(ANALYTE_NAME = sprintf("PROT_%05d", seq_len(m)), values,
                    check.names = FALSE)

# Give PROT_00001 a reproducible indirect effect at the first follow-up.
set.seed(20260518)
change <- values[1L, visit == 1L] - values[1L, visit == 0L]
outcome <- 0.9 * as.numeric(scale(change)) + 0.4 * treated +
  0.25 * as.numeric(scale(pheno$mbmi[visit == 1L])) + rnorm(n, sd = 0.7)
inputs <- list(
  pheno_base = pheno,
  proteomics_log2 = omics,
  pheno_example = transform(pheno, OUTCOME = outcome[subject])
)

data_dir <- file.path("mediation", "Examples", "ExampleData")
if (!check_only) dir.create(data_dir, showWarnings = FALSE)
for (name in names(inputs)) {
  path <- file.path(data_dir, paste0(name, ".rds"))
  if (check_only) {
    if (!identical(inputs[[name]], readRDS(path))) stop("Synthetic input mismatch in ", path)
  } else {
    saveRDS(inputs[[name]], path)
  }
}
cat(if (check_only) "Verified" else "Generated", "three simulated mediation inputs.\n")
