# Combined multi-species heatmaps (see omg_heatmap() in heatmap.R):
# overview + top-3 zoom, and the full labelled heatmap of significant matches.
write_combined_heatmap <- function(frame_multi, outdir) {
  omg_heatmap(frame_multi, top_n = 3,
              file = file.path(outdir, "compare_15species_heatmap.pdf"))
  omg_heatmap(frame_multi, top_n = NULL,
              file = file.path(outdir, "compare_15species_heatmap_significant.pdf"))
}

# Print the per-cluster prediction summary to the console.
print_predictions <- function(predictions_summary, Sample_OMG) {
  cat("\n=== Cell Type Predictions (one row per query cluster) ===\n")
  for (r in seq_len(nrow(predictions_summary))) {
    cat(sprintf("\n--- %s ---\n", predictions_summary$query_cluster[r]))
    cat("  Consolidated cell type:         ", predictions_summary$consolidated_cell_type[r], "\n")
    cat("  Prediction confidence:          ", predictions_summary$prediction_confidence[r], "\n")
    cat("  Cell type prediction frequency: ", predictions_summary$cell_type_prediction_frequency[r], "\n")
  }
  all_clusters <- sort(unique(as.character(Sample_OMG$cluster)))
  no_match <- setdiff(all_clusters, sort(unique(predictions_summary$query_cluster)))
  if (length(no_match) > 0) {
    cat("\n--- No significant match ---\n")
    for (cl in no_match) cat("  ", cl, "\n")
  }
}
