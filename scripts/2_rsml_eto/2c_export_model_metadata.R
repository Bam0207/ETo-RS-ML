# =============================================================================
# 2c  Export RS-ML model metadata
# Paper: Methods 2.3 (RS-ML ETo surface generation)
# Writes descriptive settings of the Liu et al. (2024) trained random forest
# (object train.forest): formula, number of trees, mtry, training-set size and
# out-of-bag fit. The model itself, its training data and the authors' datasets
# are not distributed; this script writes summary settings only.
# Inputs:  LIU_MODEL_DIR/predicted_ET0.RData (available from Liu et al.; see data/README.md)
# Outputs: outputs/2_rsml_eto/2c_model_metadata/liu_train_forest_metadata.csv
# Run from the repository root (open ETo-RS-ML.Rproj).
# =============================================================================

if (!requireNamespace("randomForest", quietly = TRUE)) stop("Install randomForest first: install.packages('randomForest')")
library(randomForest)

if (!file.exists("CITATION.cff")) stop("Run this script from the repository root.", call. = FALSE)

# R reads .Renviron only from the folder it starts in; read the project copy if needed.
if (!nzchar(Sys.getenv("LIU_MODEL_DIR")) && file.exists(".Renviron")) readRenviron(".Renviron")
liu_dir <- Sys.getenv("LIU_MODEL_DIR")
model_path <- file.path(liu_dir, "predicted_ET0.RData")
if (!nzchar(liu_dir) || !file.exists(model_path)) stop("LIU_MODEL_DIR/predicted_ET0.RData not found. Check .Renviron and restart R.")

output_dir <- file.path("outputs", "2_rsml_eto", "2c_model_metadata")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

model_env <- new.env()
load(model_path, envir = model_env)
if (!exists("train.forest", envir = model_env)) stop("Saved model object train.forest was not found.")
rf <- get("train.forest", envir = model_env)

field <- function(name, value, note = "") {
  data.frame(field = name, value = paste(value, collapse = "; "), note = note, stringsAsFactors = FALSE)
}
or_na <- function(x) if (is.null(x) || length(x) == 0) NA else x

metadata <- rbind(
  field("object_class", class(rf)),
  field("rf_type", or_na(rf$type), "regression or classification"),
  field("call", paste(deparse(rf$call, width.cutoff = 500L), collapse = " "), "call recorded in the object"),
  field("predictors", or_na(rownames(rf$importance)), "in the order stored in the model"),
  field("n_predictors", length(rownames(rf$importance))),
  field("ntree", or_na(rf$ntree), "number of trees"),
  field("mtry", or_na(rf$mtry), "variables tried at each split"),
  field("max_nodes_per_tree", or_na(rf$forest$nrnodes)),
  field("n_training_rows", or_na(length(rf$y)), "count only; training values are not exported"),
  field("oob_mse_final", or_na(utils::tail(rf$mse, 1)), "out-of-bag mean squared error after the last tree"),
  field("oob_pct_var_explained", or_na(100 * utils::tail(rf$rsq, 1)), "out-of-bag % variance explained"),
  field("importance_measured", !is.null(rf$importanceSD), "TRUE if permutation importance was computed"),
  field("randomForest_version_used_to_read", as.character(utils::packageVersion("randomForest")),
        "version installed when this metadata was exported, not necessarily the training version")
)

out_file <- file.path(output_dir, "liu_train_forest_metadata.csv")
write.csv(metadata, out_file, row.names = FALSE)
print(metadata, right = FALSE)
cat("\nWrote", out_file, "\n")
