# Run from the repository root. Generation uses only public DNAm probe names.
args <- commandArgs(trailingOnly = TRUE)
check_only <- identical(args, "--check")
if (length(args) && !check_only) stop("Expected no arguments or --check.")

set.seed(33031, kind = "Mersenne-Twister", normal.kind = "Inversion",
         sample.kind = "Rejection")
n_subjects <- 197L
n_analytes <- 30L

# Each participant has a baseline and at least one follow-up. Omit one visit
# for 18 different participants so both follow-ups have incomplete coverage.
subject <- rep(seq_len(n_subjects), each = 3L)
visit <- rep(0:2, times = n_subjects)
missing_subjects <- sample.int(n_subjects, 18L)
missing_rows <- 3L * (missing_subjects - 1L) + rep(2:3, c(6L, 12L))
subject <- subject[-missing_rows]
visit <- visit[-missing_rows]

female <- rbinom(n_subjects, 1, 0.5)
treatment <- sample(rep(0:1, length.out = n_subjects))
age <- runif(n_subjects, 25, 65)
bmi <- rnorm(n_subjects, 26, 3)
ethnicity <- sample(1:3, n_subjects, replace = TRUE)
race <- sample(1:3, n_subjects, replace = TRUE)
signal <- rnorm(n_subjects)
outcome <- 0.7 * signal + 0.4 * treatment + 0.1 * (bmi - 26) + rnorm(n_subjects)

pheno <- data.frame(
  SAMPLE_ID = sprintf("SAMPLE_%03d_%s", subject, c("BL", "FU1", "FU2")[visit + 1L]),
  FU = factor(visit),
  SUBJECT_ID = sprintf("SUBJ_%03d", subject),
  FEMALE = factor(female[subject]),
  TREATMENT_GROUP = factor(treatment[subject]),
  OUTCOME = outcome[subject],
  CONTROL_STATUS = 1L - treatment[subject],
  agebl = age[subject],
  agevis = age[subject] + visit * runif(length(visit), 0.95, 1.05),
  ethnic = ethnicity[subject],
  race3 = race[subject],
  mbmi = bmi[subject] - 0.5 * visit * treatment[subject] + rnorm(length(visit), sd = 0.4),
  stringsAsFactors = FALSE
)
stopifnot(!anyNA(pheno), !anyDuplicated(pheno$SAMPLE_ID),
          identical(as.integer(table(pheno$FU)), c(197L, 191L, 185L)),
          all(table(pheno$SUBJECT_ID) %in% 2:3))

# Repeated measurements share a participant-specific baseline. Only the first
# marker in each panel shares the simulated signal with the outcome.
simulate_panel <- function(analytes, center) {
  stopifnot(length(analytes) == n_analytes, !anyNA(analytes), !anyDuplicated(analytes))
  baseline <- matrix(rnorm(n_analytes * n_subjects, mean = center), nrow = n_analytes)
  noise <- matrix(rnorm(n_analytes * nrow(pheno), sd = 0.5), nrow = n_analytes)
  values <- baseline[, subject] + noise
  values[1L, ] <- values[1L, ] + (visit > 0L) * (signal[subject] + 0.5 * treatment[subject])
  colnames(values) <- pheno$SAMPLE_ID
  data.frame(ANALYTE_NAME = analytes, values, check.names = FALSE, stringsAsFactors = FALSE)
}

full <- readRDS("outcomewas/Data/FAST_epicv1_epicv2_probe_list.rds")
filtered <- readRDS("outcomewas/Data/FAST_epicv1_epicv2_sugden_TruD_probe_list.rds")
probes <- c(head(filtered, 10L), head(setdiff(full, filtered), n_analytes - 10L))
proteins <- sprintf("PROT_%05d", seq_len(n_analytes))
metabolites <- sprintf("MET_%05d", seq_len(n_analytes))

inputs <- list(
  pheno_example = pheno,
  dnam_mvalues = simulate_panel(probes, 0),
  proteomics_log2 = simulate_panel(proteins, 8),
  metabolomics_log2 = simulate_panel(metabolites, 5)
)
data_dir <- file.path("outcomewas", "Examples", "ExampleData")
if (!check_only) dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)
for (name in names(inputs)) {
  path <- file.path(data_dir, paste0(name, ".rds"))
  if (check_only) {
    if (!identical(inputs[[name]], readRDS(path))) stop("Synthetic input mismatch in ", path)
  } else {
    saveRDS(inputs[[name]], path)
  }
}
cat(if (check_only) "Verified" else "Generated", "four synthetic OutcomeWAS inputs.\n")
