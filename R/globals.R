# Avoid R CMD check notes from dplyr/ggplot2 non-standard evaluation.
utils::globalVariables(c(
  "feature", "group", "padj", "logFC", "genescore", "desc",
  "cluster", "prediction", "score", "ude", "celltype"
))
