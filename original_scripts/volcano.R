
volcano_df <- function(result){ 
  volcano_df <- as.data.frame(result)
  volcano_df <- volcano_df %>% filter(!is.na(padj))
  
  # protect against log10(0)
  volcano_df$padj_safe <- pmax(volcano_df$padj, .Machine$double.xmin)

  volcano_df <- volcano_df %>%
    mutate(Regulated = case_when(
      padj < padj_cutoff & log2FoldChange >  log2FC_cutoff ~ "Up",
      padj < padj_cutoff & log2FoldChange < -log2FC_cutoff ~ "Down",
      TRUE                                                 ~ "None"
    ))
  return(volcano_df)
}

log2FC_cutoff <- log2(2)   # |LFC| > 1
padj_cutoff   <- 0.05

volcano_plot <- function(volcano_df) {
  # Auto-centered axes (symmetric x-range using 99th percentile of |LFC|)

  x_lim <- max(quantile(abs({{ volcano_df }}$log2FoldChange), 0.99, na.rm = TRUE),
               log2FC_cutoff * 1.2)
  y_lim <- quantile(-log10({{ volcano_df }}$padj_safe), 0.99, na.rm = TRUE)
  
  ggplot(volcano_df,
         aes(x = log2FoldChange, y = -log10(padj_safe), color = Regulated)) +
    geom_point(alpha = 0.7, size = 1.8) +
    scale_color_manual(values = c("Up" = "red", "Down" = "green", "None" = "grey70")) +
    geom_hline(yintercept = -log10(padj_cutoff), linetype = "dashed", color = "blue") +
    geom_vline(xintercept = c(-log2FC_cutoff, log2FC_cutoff), linetype = "dashed", color = "blue") +
    geom_text_repel(
      data = subset(volcano_df, padj < padj_cutoff & abs(log2FoldChange) > log2FC_cutoff &
                      !is.na(hgnc_symbol) & hgnc_symbol != ""),
      aes(label = hgnc_symbol),
      size = 3, max.overlaps = 25, box.padding = 0.3, point.padding = 0.2,
      segment.color = "grey50"
    ) +
    coord_cartesian(xlim = c(-x_lim, x_lim), ylim = c(0, y_lim)) +
    theme_minimal(base_size = 14) +
    theme(plot.title = element_text(hjust = 0.5, face = "bold"),
          legend.position = "right") +
    labs(
      x = "Log2 Fold Change",
      y = "-Log10 Adjusted P-value"
    )
}