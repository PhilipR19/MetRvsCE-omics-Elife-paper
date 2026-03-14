#' Extract all genes that are differentially expressed using output of DESeq2 pipeline
#'
#' @param comparison vector defining the comparisons to contrast
#'
#' @return outputs a dataframe/tibble with up and down DEGs
#' @export dataframe of degs per comparison which are also saved as a csv file.
#'
#' @examples
extract_degs <- function(comparison, log2x = 0.585) {
    deg <- dge_df %>%
        # dplyr::filter(gene_biotype %in% RNAs) %>%
        dplyr::select("ensembl",
                      "entrez",
                      "gene_name",
                      "baseMean",
                      tidyselect::contains(comparison)) %>%
        dplyr::rename(
            log2FC = tidyselect::contains("log2FC_"),
            pval = tidyselect::contains("pval_"),
            padj = tidyselect::contains("padj_"),
            lfc = tidyselect::contains("lfcSE_")
        ) %>%
        dplyr::select(-pval, -lfc) %>%
        dplyr::mutate(
            regulation = dplyr::case_when(
                log2FC > 0 ~ "up-regulated",
                log2FC < 0 ~ "down-regulated",
                TRUE ~ "not changed"
            ),
            significance = dplyr::case_when(
                padj <= 0.05 & padj > 0.01 ~ "0.05",
                padj <= 0.01 & padj > 0.001 ~ "0.01",
                padj <= 0.001 ~ "0.001",
                TRUE ~ "not significant"
            ),
            relevant = dplyr::case_when(
                significance != "not significant" & abs(log2FC) >= log2x ~ "yes",
                TRUE ~ "no"
            )
        ) %>%
        dplyr::filter(relevant == "yes") %>%
        dplyr::arrange(abs(padj))

    return(deg)
}

#' Count Regulation Types with Mode Option for GSEA and DGE
#'
#' This function counts the occurrences of different regulation types and ensures that missing
#' regulation types are included with a count of 0. The function allows the user to choose
#' between two modes: `"gsea"` for "pos-enriched" and "neg-enriched", or `"dge"`
#' for "up-regulated" and "down-regulated". The missing regulation types are added with `n = 0`,
#' and a label for plotting is also calculated.
#'
#' @param df A `data.frame` or `tibble` containing the data. It should have a column named `regulation`
#'           that contains the regulation type and a column named `relevant` that indicates whether a row
#'           should be included.
#' @param mode A character string specifying which regulation categories to use. Options are:
#'   - `"gsea"`: for "pos-enriched" and "neg-enriched".
#'   - `"dge"`: for "up-regulated" and "down-regulated".
#'
#' @return A `data.frame` or `tibble` with the following columns:
#'   \item{regulation}{A factor variable with the regulation types, ordered according to the selected mode.}
#'   \item{n}{The count of each regulation type, including those with a count of 0.}
#'   \item{label_y}{A numeric column for placing labels on plots, calculated as the cumulative sum of `n`
#'                  minus half of `n`.}
#'
#' @examples
#' # Example usage
#' df <- tibble::tibble(
#'   regulation = c("up-regulated", "down-regulated", "up-regulated", "pos-enriched"),
#'   relevant = c("yes", "yes", "yes", "yes")
#' )
#' result <- count_n2(df, mode = "dge")
#' print(result)
#'
#' @export
count_n <- function(df, mode = c("gsea", "dge")) {
    # Match the mode input (default to "dge" if unspecified)
    mode <- match.arg(mode)

    # Filter the dataframe first
    x <- df %>%
        dplyr::filter(relevant == "yes") %>%
        dplyr::count(regulation) %>%
        dplyr::mutate(
            # Check for missing categories based on selected mode
            missing_pos_enriched = !"pos-enriched" %in% regulation,
            missing_neg_enriched = !"neg-enriched" %in% regulation,
            missing_up_regulated = !"up-regulated" %in% regulation,
            missing_down_regulated = !"down-regulated" %in% regulation
        )

    # Add missing categories based on selected mode
    if (mode == "gsea") {
        if (x$missing_neg_enriched[1]) {
            x <- x %>%
                dplyr::bind_rows(tibble(regulation = "neg-enriched", n = 0))
        }
        if (x$missing_pos_enriched[1]) {
            x <- x %>%
                dplyr::bind_rows(tibble(regulation = "pos-enriched", n = 0))
        }
    } else if (mode == "dge") {
        if (x$missing_up_regulated[1]) {
            x <- x %>%
                dplyr::bind_rows(tibble(regulation = "up-regulated", n = 0))
        }
        if (x$missing_down_regulated[1]) {
            x <- x %>%
                dplyr::bind_rows(tibble(regulation = "down-regulated", n = 0))
        }
    }

    # Adjust the factor levels based on the selected mode
    x <- x %>%
        dplyr::mutate(
            regulation = factor(
                regulation,
                levels = if (mode == "gsea") {
                    c("pos-enriched", "neg-enriched")
                } else {
                    c("up-regulated", "down-regulated")
                }
            )
        ) %>%
        dplyr::mutate(label_y = cumsum(n) - 0.5 * n) %>%
        dplyr::select(regulation, n, label_y)

    return(x)
}

#' Generate Volcano Plot
#'
#' This function generates a volcano plot from a data frame of differential expression results.
#'
#' @param df A data frame containing differential expression results. It should have columns `log_fc` and `padj`.
#' @param df_name A character string representing the name of the data frame, used for the plot title and file name.
#'
#' @return A ggplot object representing the volcano plot.
#'
#' @details This function uses the `ggplot2` package to create a volcano plot, where the x-axis represents the log fold change (`log_fc`) and the y-axis represents the negative log10 of the adjusted p-value (`padj`). The plot is saved as a PDF file in the specified directory.
#'
#' @examples
#' \dontrun{
#' # Example usage:
#' pl <- generate_volcano_plot2(df, "example_data_frame")
#' }
#'
#' @import ggplot2
#' @import here
#' @importFrom grid unit
#'
#' @export
#' Generate Volcano Plot with Top Genes
#'
#' This function generates a volcano plot from a data frame of differential expression results for a specified comparison and highlights the top regulated genes.
#'
#' @param comparison A character string representing the name of the comparison to be plotted.
#'
#' @return A ggplot object representing the volcano plot.
#'
#' @details This function filters and processes the differential expression results to create a new data frame with selected columns. It then identifies the top upregulated and downregulated genes based on adjusted p-values and log fold changes. The volcano plot is generated using the `ggplot2` package and saved as a PDF file. Additionally, the top genes are saved to a CSV file.
#'
#' @examples
#' \dontrun{
#' # Example usage:
#' pl <- generate_volcano_plot3("comparison_name")
#' }
#'
#' @import ggplot2
#' @import dplyr
#' @import here
#' @importFrom grid unit
#' @importFrom ggrepel geom_text_repel
#' @importFrom utils head write.csv
#' @importFrom tibble as_tibble
#'
#' @export
generate_VOLC_plot_v2 <- function(comparison, log2x = 0.585) {

    # Create a new dataframe with selected columns
    new_df <- dge_df %>%
        dplyr::select(ensembl, gene_name, contains(comparison)) %>%
        rename_with(~ "log2FC", matches(paste0("log2FC_", comparison))) %>%
        rename_with(~ "padj", matches(paste0("padj_", comparison))) %>%
        mutate(
            regulation = case_when(
                log2FC > log2x & padj <= 0.05 ~ "up-regulated",
                log2FC < -log2x & padj <= 0.05 ~ "down-regulated",
                TRUE ~ "non-regulated")) %>%
        dplyr::select(-contains(comparison))

    # Top genes
    top_genes <- bind_rows(
        new_df %>%
            dplyr::filter(regulation == 'up-regulated') %>%
            dplyr::arrange(padj, desc(abs(log2FC))) %>%
            utils::head(5),
        new_df %>%
            dplyr::filter(regulation == 'down-regulated') %>%
            dplyr::arrange(padj, desc(abs(log2FC))) %>%
            utils::head(5)
    )

    pl <- ggplot(data = new_df, mapping = aes(log2FC, -log10(padj))) +
        geom_point(mapping = aes(color = regulation), size = 2) +
        xlab(expression("log"[2] * "FC")) +
        ylab(expression("-log"[10] * "padj")) +
        ggtitle(comparison) +
        theme_classic(base_size = 20) +
        coord_cartesian(clip = "off") +
        coord_axes_inside(labels_inside = TRUE) +
        scale_color_manual(
            values = c(
                "down-regulated" = "steelblue3",
                "non-significant" = "gray40",
                "up-regulated" = "indianred3")
        ) +
        # geom_hline(yintercept = 1.3, linetype = "dashed") +
        # geom_vline(xintercept = c(-log2x, log2x), linetype = "dashed") +
        scale_x_continuous(
            limits = c(-x_max, x_max),
            expand = c(0, 0),
            guide = guide_axis(minor.ticks = TRUE)
        ) +
        scale_y_continuous(
            limits = c(0.0001, y_max),
            expand = c(0, 0),
            guide = guide_axis(minor.ticks = TRUE)
        ) +
        theme(
            legend.position = "none",
            plot.title = element_text(hjust = 0.5, vjust = 2.5),
            axis.text = element_text(size = 20, color = "black"), # Make axis text size equal
            axis.title = element_text(size = 20, color = "black"), # Make axis labels size equal
            axis.line.x = element_line(color = "black", linewidth = 1.8), # Set x-axis thickness
            axis.line.y = element_line(color = "black", linewidth = 1.2), # Set y-axis thickness
            axis.ticks.length = unit(8, "pt"), # Longer ticks
            axis.title.x = element_text(margin = margin(t = 30)),
            plot.margin = margin(
                t = 10,
                r = 20,
                b = 10,
                l = 20
            )  # Adjust the margins to make the plot narrower
        )
    # +
    #     ggrepel::geom_text_repel(
    #         data = subset(top_genes, regulation == "up-regulated"),
    #         aes(label = gene_name, size = 20),
    #         xlim = c(-Inf, Inf),
    #         ylim = c(-Inf, Inf),
    #         nudge_y = 1.5,
    #         segment.color = "grey50",
    #         direction = "both",
    #         nudge_x = 1.5,
    #         box.padding = 0.5,
    #         segment.curvature = -0.3
    #     ) +
    #     ggrepel::geom_text_repel(
    #         data = subset(top_genes, regulation == "down-regulated"),
    #         aes(label = gene_name, size = 20),
    #         xlim = c(-Inf, Inf),
    #         ylim = c(-Inf, Inf),
    #         nudge_y = 1.5,
    #         segment.color = "grey50",
    #         direction = "both",
    #         nudge_x = -1.5,
    #         box.padding = 0.5,
    #         segment.curvature = 0.3
    #
    #     )

    ggsave(
        plot = pl,
        here::here(
            paste0(
                "doc/",
                tissue_of_interest,
                "/",
                "Volcano_",
                comparison,
                "_degs.pdf"
            )
        ),
        width = 4,
        height = 6,
        dpi = 600
    )

    # Save top_genes dataframe to a CSV file
    write.csv(
        top_genes,
        here::here(
            paste0(
                "doc/",
                tissue_of_interest,
                "/",
                "Volcano_",
                comparison,
                "_topdeg_names.csv"
            )
        ),
        row.names = FALSE
    )

    return(pl)
}

#' Run Clusterprofiler::gseKEGG
#'
#' @param comparison vector defining the groups to contrast to each other
#'
#' @return a df/tibble with all gene sets in KEGG and how they're regulated
#' @export i.e. saves a .csv file that shows all sign. enriched gene sets.
#'
#' @examples
gsea_analysis_kegg <- function(comparison) {
    # GSEA
    df <- dge_df %>%
        dplyr::filter(!is.na(entrez) &
                          !duplicated(entrez)) %>% # filter unique/non-NA Entrez
        dplyr::select(entrez, paste0('log2FC_', comparison)) %>% # select which group to do GSEA on
        dplyr::rename(log2FC = starts_with("log2FC_")) %>% # rename log2fc for ease
        dplyr::arrange(desc(log2FC)) %>% # arrange log2Fc from high to low
        tibble::deframe() %>% # create named vector for gseKEGG
        clusterProfiler::gseKEGG(
            organism = "mmu",
            pvalueCutoff = 1,
            pAdjustMethod = "BH",
            minGSSize = 0,
            seed = TRUE,
            eps = 0
        ) %>%
        as.data.frame() %>%
        tibble::remove_rownames() %>% # gseKEGG function adds rownames that are unnecessary
        dplyr::mutate(
            Description = stringr::str_remove(Description, " - Mus musculus \\(house mouse\\)"),
            relevant = ifelse(p.adjust < 0.05, "yes", "no"), # add relevant column
            regulation = ifelse(NES > 0, "pos-enriched", "neg-enriched"), # add regulation column
            Group = comparison,
            Tissue = tissue_of_interest
            ) %>%
        dplyr::arrange(p.adjust) # arrange by p.adjust

    return(df)
}

#' Generate SLR plots based on factor1, factor2 and ref_group
#'
#' @param factor1 which "comparison" should be plotted against
#' @param factor2 which other "comparison"
#' @param ref_group ref group only to define for the label on the plot.
#'
#' @return plot, saved automatically.
#' @export
#'
#' @examples
generate_SLR_plot <- function(factor1, factor2, custom_col = custom_colors2) {
    padj_factor1 <- paste0("padj_", factor1)
    padj_factor2 <- paste0("padj_", factor2)
    log2FC_factor1 <- paste0("log2FC_", factor1)
    log2FC_factor2 <- paste0("log2FC_", factor2)

    padj_cutoff <- 0.05
    log2fc_cutoff <- 0

    # Filter and annotate
    filtered_data <- dge_df %>%
        filter((.data[[padj_factor1]] <= padj_cutoff & abs(.data[[log2FC_factor1]]) >= log2fc_cutoff) |
                   (.data[[padj_factor2]] <= padj_cutoff & abs(.data[[log2FC_factor2]]) >= log2fc_cutoff)) %>%
        mutate(
            sig_factor1 = if_else(ensembl %in% all_degs[[!!factor1]]$ensembl, "sig", NA_character_),
            sig_factor2 = if_else(ensembl %in% all_degs[[!!factor2]]$ensembl, "sig", NA_character_),
            sig_interaction = if_else(ensembl %in% all_degs[["interaction"]]$ensembl, "sig", NA_character_),
            sig_sum = if_else(ensembl %in% all_degs[["MetR_CEvsCtrl_RT"]]$ensembl, "sig", NA_character_)
        ) %>%
        mutate(
            Significance = case_when(
                sig_interaction == "sig" ~ "Interaction",
                sig_factor1 == "sig" & is.na(sig_factor2) & is.na(sig_sum) ~ paste0(factor1),
                sig_factor2 == "sig" & is.na(sig_factor1) & is.na(sig_sum) ~ paste0(factor2),
                sig_sum == "sig" & (sig_factor1 == "sig" | sig_factor2 == "sig") ~ "Additive",
                TRUE ~ "non-significant")) %>%
        dplyr::select(ensembl,
                      gene_name,
                      !!log2FC_factor1,
                      !!log2FC_factor2,
                      Significance) %>%
        mutate(Significance = factor(Significance, levels = c("non-significant", factor1, factor2, "Interaction", "Additive"))) %>%
        filter(Significance != "non-significant")

    gene_count <- nrow(filtered_data)
    r_squared <- cor(filtered_data[[log2FC_factor1]], filtered_data[[log2FC_factor2]], use = "complete.obs")^2
    max_log2FC <- ceiling(max(abs(c(filtered_data[[log2FC_factor1]], filtered_data[[log2FC_factor2]])), na.rm = TRUE))

    # Color map
    filtered_vector <- enframe(custom_colors2, name = "factor", value = "color") %>%
        filter(factor %in% c(factor1, factor2)) %>%
        bind_rows(tibble(factor = c("Interaction", "Additive", "non-significant"), color = c("orange", "black", "snow2"))) %>%
        deframe()

    # Annotation text and position
    annot_text <- paste0("R² = ", round(r_squared, 2), "\nn = ", gene_count)
    ann_x <- -max_log2FC + 0.5
    ann_y <- max_log2FC

    # Axis limits
    x_vals <- filtered_data[[log2FC_factor1]]
    y_vals <- filtered_data[[log2FC_factor2]]

    x_min <- floor(min(x_vals, na.rm = TRUE))
    x_max <- ceiling(max(x_vals, na.rm = TRUE))
    y_min <- floor(min(y_vals, na.rm = TRUE))
    y_max <- ceiling(max(y_vals, na.rm = TRUE))

    lim_pos <- max(x_max, y_max)
    lim_neg <- min(x_min, y_min)
    x_lim <- c(lim_neg, lim_pos)
    y_lim <- c(lim_neg, lim_pos)

    axis_breaks_x <- seq(x_lim[1], x_lim[2], 1)
    axis_breaks_y <- seq(y_lim[1], y_lim[2], 1)

    # 6. R² and n
    r2 <- cor(x_vals, y_vals, use = "complete.obs")^2
    annot_text <- paste0("R² = ", round(r2, 2), "\nn = ", nrow(filtered_data))

    ann_x <- x_lim[1] + 0.5
    ann_y <- y_lim[2]

    # Plot
    pl <- ggplot(filtered_data,
                 aes(x = .data[[log2FC_factor1]],
                     y = .data[[log2FC_factor2]],
                     color = Significance)) +
        geom_point(size = 3, alpha = 2) +
        geom_smooth(method = "lm", se = FALSE, color = "darkgrey", size = 1.5, fullrange = TRUE) +
        scale_color_manual(values = filtered_vector) +
        scale_x_continuous(limits = x_lim, breaks = axis_breaks_x) +
        scale_y_continuous(limits = y_lim, breaks = axis_breaks_y) +
        coord_fixed() +
        ggh4x::coord_axes_inside(labels_inside = TRUE) +
        labs(
            x = bquote("log"[2]*"FC " * .(factor1)),
            y = bquote("log"[2]*"FC " * .(factor2)),
            colour = "Significance"
        ) +
        annotate("text", x = ann_x, y = ann_y, label = annot_text,
                 hjust = 0, vjust = 1, size = 6) +
        theme_classic(base_size = 18) +
        theme(
            legend.title = element_text(face = "bold", size = 20),
            legend.text = element_text(size = 18),
            legend.key.size = unit(2, "lines"),
            axis.title = element_text(size = 20),
            axis.text = element_text(size = 18, color = "black"),
            axis.ticks.length = unit(0.25, "cm"),
            axis.ticks = element_line(color = "black"),
            axis.line = element_line(color = "black")
        )

    # Save and return
    output_path <- file.path("doc/", tissue_of_interest, paste0("SLR_", factor2, "_VS_", factor1, ".pdf"))
    ggsave(plot = pl, filename = output_path, width = 8, height = 6, dpi = 600)
    print(pl)
    return(pl)
}

#' Generate and save PCA plots from expression data
#'
#' This function performs PCA on a gene expression dataset and generates three PCA plots
#' (PC1 vs PC2, PC1 vs PC3, PC2 vs PC3), saving them as PDF files.
#'
#' @param df A data frame or matrix with genes as rows and samples as columns.
#' @param meta A metadata data frame containing sample annotations. Default is `metadata`.
#' @param number_of_genes The number of genes used in PCA, included in the output file names.
#' @param w Numeric, width of the saved plots in inches. Default is 8.
#' @param h Numeric, height of the saved plots in inches. Default is 6.
#' @param r Numeric, resolution (DPI) of the saved plots. Default is 600.
#'
#' @return The function returns the first PCA plot (`PC1 vs PC2`) as a ggplot object.
#' @export
#'
#' @examples
#' generate_PCA_plots(df = my_data, meta = metadata, number_of_genes = 500)
generate_PCA_plots <- function(df, meta = metadata, number_of_genes, w = 8, h = 6, r = 600) {

    # Prepare metadata
    meta_df <- meta %>%
        dplyr::select(replicates, everything()) %>%
        tibble::column_to_rownames(var = "replicates") %>%
        dplyr::mutate(group = factor(group, plot_levels))

    # Perform PCA
    pcaData <- df %>%
        t() %>%
        PCAtools::pca(metadata = meta_df)

    # Define PC pairs for plotting
    pc_pairs <- list(
        c("PC1", "PC2"),
        c("PC1", "PC3"),
        c("PC2", "PC3")
    )

    # Generate and save PCA plots using purrr::walk
    plots <- pc_pairs %>%
        purrr::map(~ {
            pca_plot <- PCAtools::biplot(
                pcaData,
                x = .x[1], y = .x[2],
                colby = "group",
                colkey = custom_colors,
                legendPosition = 'right',
                lab = NULL,
                gridlines.minor = FALSE,
                gridlines.major = FALSE,
                pointSize = 4,
                encircle = TRUE,
                hline = 0,
                vline = 0,
                encircleFill = TRUE,
                shape = NULL,
                borderWidth = 1,
                borderColour = "black"
            )

            # Save plot
            ggsave(
                here::here(glue::glue("doc/{tissue_of_interest}/PCA_{.x[1]}v{.x[2]}_{number_of_genes}_dge.pdf")),
                plot = pca_plot,
                width = w,
                height = h,
                dpi = r
            )

            return(pca_plot)
        })

    return(plots[[1]])  # Return the first plot for consistency
}

#' Generate Heatmap for Gene Expression Data
#'
#' Generates a heatmap for the given gene expression data.
#'
#' @param data Dataframe containing the gene expression data.
#' @param clusters Number of clusters to use for row k-means clustering.
#'
#' @return The heatmap object.
#' @export
#'
#' @examples
#' \dontrun{
#' generate_HM_genes(
#'   data = dge4hm_df,
#'   clusters = 3
#' )
#' }
generate_HM_v1 <- function(data, clusters = 0, show_row_names = FALSE, column_title = NULL) {
    # max_val <- ceiling(max(abs(data)))
    # Ensure group_info is a factor with the correct level order
    group_info <- factor(metadata$group, levels = plot_levels)
    col_fun <- circlize::colorRamp2(c(-4, 0, 4), c("darkblue", "white", "red"))

    # Create the top annotation
    top_annotation <- ComplexHeatmap::HeatmapAnnotation(
        Group = group_info,
        col = list(Group = custom_colors),
        annotation_name_side = "right",
        border = TRUE,
        show_legend = FALSE,
        show_annotation_name = FALSE
    )

    # Create the heatmap
    heatmap <- ComplexHeatmap::Heatmap(
        data,
        name = "SLR",
        col = col_fun,
        show_row_dend = FALSE,
        show_column_dend = FALSE,
        row_dend_width = unit(1, "cm"),
        cluster_columns = FALSE,
        cluster_rows = FALSE,
        clustering_distance_rows = "spearman",
        clustering_method_rows = "complete",
        row_km = clusters,
        column_km = 1,
        border = TRUE,
        show_column_names = FALSE,
        show_row_names = show_row_names,
        column_names_rot = 45,
        column_names_centered = FALSE,
        top_annotation = top_annotation,
        show_heatmap_legend = FALSE,
        cluster_row_slices = FALSE,
        row_title_rot = 0,
        use_raster = FALSE,
        column_title = NULL,
        row_names_gp = gpar(fontsize = 15, fontface = "italic"),
        row_names_rot = 0
    )

    # Create a custom legend for the Group annotation
    group_legend <- Legend(
        title = "Group",
        at = plot_levels,
        legend_gp = gpar(fill = custom_colors)
    )

    # Create a custom legend for Z-Scores
    zscore_legend <- Legend(
        title = "SLR",
        col_fun = col_fun,
        labels_gp = gpar(fontsize = 15),  # Increase font size for legend labels
        title_gp = gpar(fontsize = 15, fontface = "bold")
    )

    # Combine the Z-Scores legend and the Group legend
    combined_legend <- packLegend(
        group_legend,  # Group legend
        zscore_legend,  # Z-Scores legend
        direction = "vertical"  # Stack legends vertically
    )

    # Draw heatmap
    # heatmap1 <- draw(heatmap, annotation_legend_list = combined_legend)
    heatmap1 <- draw(heatmap)

    return(heatmap1)
}

#' Generate a Heatmap of the Top 30 Genes
#'
#' This function scales the input data, generates a heatmap, and saves it as a PDF.
#'
#' @param data A numeric matrix or data frame containing gene expression values.
#' @param dfname A character string specifying the name of the dataset (used for labeling and file naming).
#' @param clusters An integer specifying the number of clusters for hierarchical clustering (default: 0).
#'
#' @return A ComplexHeatmap object representing the generated heatmap.
#' @export
#'
#' @examples
#' \dontrun{
#' generate_HM_top30(my_data, "ExampleDataset", clusters = 3)
#' }
generate_HM_top30 <- function(data, dfname, clusters = 0) {
    # Apply scaling and transposition inside the function
    data_scaled <- t(data)  # Transpose and scale the data

    # Create the heatmap using the generate_HM_genes function
    hm <- generate_HM_v1(
        data = data_scaled,
        clusters = clusters,
        show_row_names = TRUE,
        column_title = paste(dfname))

    # Define the output path
    output_path <- here::here(
        paste0(
            "doc/",
            tissue_of_interest,
            "/Top30_HMs/",
            dfname,
            "_SLR.pdf"
        )
    )

    # Draw the heatmap with the combined legends
    pdf(file = output_path)
    draw(hm)
    dev.off()

    return(hm)
}

#' Extract Top or Significant Genes
#'
#' This function extracts either the top genes based on standard deviation or significant genes based on a given threshold.
#'
#' @param df A data frame containing gene expression data.
#' @param mode A string specifying the extraction mode. Use `"top"` to extract genes with the highest standard deviation or `"significant"` to extract genes based on statistical significance.
#' @param column_prefix A string specifying the prefix of the columns to consider for standard deviation calculation (for `"top"` mode) or filtering (for `"significant"` mode).
#' @param top_genes An integer specifying the number of top genes to extract (only used in `"top"` mode). Default is NULL.
#' @param padj_threshold A numeric value specifying the adjusted p-value threshold (only used in `"significant"` mode). Default is 0.05.
#' @param log2fc_cutoff A numeric value specifying the absolute log2 fold-change threshold (only used in `"significant"` mode). Default is 0.585.
#' @param comp A character vector containing the comparison names used for filtering (only used in `"significant"` mode). Default is the global `comparisons` vector.
#'
#' @return A vector of unique Ensembl gene IDs.
#'
#' @examples
#' \dontrun{
#' # Extract top 10 genes based on standard deviation
#' top_genes <- get_gene_vector(df = gene_data, mode = "top", top_genes = 10, column_prefix = "JWK")
#'
#' # Extract significant genes based on padj <= 0.05 & |log2FC| > 0.585
#' significant_genes <- get_gene_vector(
#'   df = dge_data, mode = "significant",
#'   padj_threshold = 0.05, log2fc_cutoff = 0.585,
#'   column_prefix = "JWK",
#'   comp = c("Ctrl_CEvsCtrl_RT", "MetR_RTvsCtrl_RT", "MetR_CEvsMetR_RT", "MetR_CEvsCtrl_CE", "interaction")
#' )
#' }
#'
#' @export
get_gene_vector <- function(df, mode, column_prefix, top_genes = NULL, padj_threshold = 0.05, log2fc_cutoff = 0.585, comp = comparisons) {
    if (mode == "top") {
        if (is.null(top_genes)) stop("Parameter 'top_genes' must be provided for mode = 'top'.")

        result <- df %>%
            dplyr::rowwise() %>%
            dplyr::mutate(sd = sd(c_across(starts_with(column_prefix)), na.rm = TRUE)) %>%
            dplyr::ungroup() %>%
            dplyr::arrange(desc(sd)) %>%
            dplyr::slice_head(n = top_genes) %>%
            dplyr::distinct(ensembl) %>%
            dplyr::pull(ensembl)

    } else if (mode == "significant") {
        if (is.null(padj_threshold) || is.null(log2fc_cutoff)) stop("Parameters 'threshold' and 'comparisons' must be provided for mode = 'significant'.")

        # Exclude "interaction" from comparisons
        comparisons_filtered <- comparisons[comparisons != c("interaction", "MetR_CEvsCtrl_RT")]

        # Construct column names dynamically
        padj_cols <- paste0("padj_", comparisons_filtered)
        log2fc_cols <- paste0("log2FC_", comparisons_filtered)

        # Filter: at least one comparison must have padj <= threshold AND |log2FC| > log2fc_cutoff
        result <- df %>%
            dplyr::filter(if_any(all_of(padj_cols), ~ .x <= padj_threshold) &
                              if_any(all_of(log2fc_cols), ~ abs(.x) > log2fc_cutoff)) %>%
            dplyr::select(ensembl, starts_with(column_prefix)) %>%
            dplyr::distinct(ensembl) %>%
            dplyr::pull(ensembl)

    } else {
        stop("Invalid mode. Use 'top' or 'significant'.")
    }

    return(result)
}

#' Prepare Differential Gene Expression Data for PCA
#'
#' This function prepares the differential gene expression data for PCA by selecting specific columns, filtering based on a vector of top genes, and transforming the data frame.
#'
#' @param dge_df A data frame containing differential gene expression data.
#' @param top_dge_vector A vector of top differentially expressed genes (Ensembl IDs).
#' @param ordered_columns A vector of column names in the desired order.
#' @param metadata A data frame containing metadata with a column 'replicates'.
#' @param column_prefix A string specifying the prefix of the columns to be selected.
#' @return A matrix prepared for PCA with row names as sample names from metadata.
#' @examples
#' \dontrun{
#' dge_for_pca <- prepare_dge_for_pca(dge_df = dge_data, top_dge_vector = top_genes, ordered_columns = ordered_cols, metadata = meta_data, column_prefix = "JWK")
#' }
prepare_df4pca <- function(df, vector, column_prefix) {
    data <- df %>%
        dplyr::select(ensembl, tidyselect::starts_with(column_prefix)) %>%
        dplyr::filter(ensembl %in% vector) %>%
        tibble::column_to_rownames(var = "ensembl") %>%
        dplyr::select(all_of(ordered_columns)) %>%
        t() %>%
        as.data.frame() %>%
        tibble::rownames_to_column(var = "name") %>%
        dplyr::mutate(name = metadata$replicates) %>%
        tibble::column_to_rownames(var = "name") %>%
        as.matrix()

    return(data)
}

#' Find Maximum Absolute Log Fold Change
#'
#' This function calculates the maximum absolute log fold change (log_fc) value in a data frame.
#'
#' @param df A data frame containing a column named `log_fc` with log fold change values.
#'
#' @return A numeric value representing the maximum absolute log fold change in the data frame.
#'
#' @details This function uses the `summarise` and `max` functions from the `dplyr` package to calculate the maximum of the absolute values in the `log_fc` column, ignoring any missing values.
#'
#' @examples
#' \dontrun{
#' # Example usage:
#' max_abs_log_fc <- find_max_abs_log_fc(df)
#' }
#'
#' @importFrom dplyr summarise pull
#'
#' @export
find_max_log_fc <- function(df) {
    df %>%
        dplyr::summarise(max_abs_log_fc = max(abs(log2FC), na.rm = TRUE)) %>%
        dplyr::pull(max_abs_log_fc)
}

#' Find Minimum Adjusted P-Value
#'
#' This function calculates the minimum adjusted p-value (padj) in a data frame.
#'
#' @param df A data frame containing a column named `padj` with adjusted p-values.
#'
#' @return A numeric value representing the minimum adjusted p-value in the data frame.
#'
#' @details This function uses the `summarise` and `min` functions from the `dplyr` package to calculate the minimum value in the `padj` column, ignoring any missing values.
#'
#' @examples
#' \dontrun{
#' # Example usage:
#' min_padj <- find_min_padj(df)
#' }
#'
#' @importFrom dplyr summarise pull
#'
#' @export
find_min_padj <- function(df) {
    df %>%
        dplyr::summarise(min_padj = min(padj, na.rm = TRUE)) %>%
        dplyr::pull(min_padj)
}

#' Extract Clusters from Heatmap
#'
#' This function extracts the cluster assignments from a heatmap object and associates them with the corresponding rows or columns of a matrix.
#'
#' @param heatmap_obj A ComplexHeatmap object from which to extract the cluster assignments.
#' @param matrix_obj A matrix object with the same dimensions as the heatmap object.
#' @param which A character string specifying whether to extract cluster assignments for "column" or "row". Default is "column".
#'
#' @return A tibble with two columns: `ID` (the row or column names of `matrix_obj`) and `Cluster` (the cluster assignment).
#'
#' @details This function uses the `ComplexHeatmap` package to extract the cluster assignments from the specified heatmap object. It then creates a tibble associating the cluster assignments with the corresponding rows or columns of the matrix object.
#'
#' @examples
#' \dontrun{
#' # Example usage:
#' heatmap_obj <- ComplexHeatmap::Heatmap(matrix_obj)
#' clusters <- heatmap_extract_cluster(heatmap_obj, matrix_obj, "column")
#' }
#'
#' @importFrom ComplexHeatmap column_order row_order
#' @importFrom purrr map2
#' @importFrom dplyr bind_rows arrange mutate
#' @importFrom tibble tibble
#'
#' @export
heatmap_extract_cluster <- function(heatmap_obj, matrix_obj, which = "column"){
    if(which == "column") c <- ComplexHeatmap::column_order(heatmap_obj)
    if(which == "row") c <- ComplexHeatmap::row_order(heatmap_obj)
    n <- names(c)
    l <- seq(1, length(n), 1)
    clu <- purrr::map2(c, l, function(x, y){
        data.frame(x, y)
    })
    clu <- dplyr::bind_rows(clu)
    clu <- dplyr::arrange(clu, x)
    clu <- dplyr::mutate(clu, y = as.character(y))
    if(which == "column") r <- tibble::tibble(ID = colnames(matrix_obj), Cluster = clu$y)
    if(which == "row") r <- tibble::tibble(ID = rownames(matrix_obj), Cluster = clu$y)
    return(r)
}

#' Plot Expression by Cluster
#'
#' This function generates and saves violin plots of gene expression by cluster.
#'
#' @param data A data frame containing gene expression data with columns `Cluster`, `group`, and `expression`.
#' @param number_of_genes An integer specifying the number of genes to include in the plot file name.
#' @param w A numeric value specifying the width of the plot. Default is 8.
#' @param h A numeric value specifying the height of the plot. Default is 6.
#' @param r A numeric value specifying the resolution (dpi) of the saved plot. Default is 600.
#'
#' @return A list of ggplot objects representing the expression plots for each cluster.
#'
#' @details This function splits the data by cluster and generates a violin plot for each cluster. The plots are saved as PDF files in the specified directory. The y-axis range is set to be consistent across all plots based on the global minimum and maximum expression values.
#'
#' @examples
#' \dontrun{
#' # Example usage:
#' plots <- plot_expression_by_cluster(gene_expression_data, 100)
#' }
#'
#' @import ggplot2
#' @import dplyr
#' @import purrr
#' @import here
#' @importFrom grid unit
#'
#' @export
plot_expression_by_cluster <- function(data, number_of_genes, w = 8, h = 6, r = 600) {
    # Reorder groups and split by cluster
    data <- data %>%
        split(.$Cluster)

    # Get global min and max for y-axis
    y_min <- min(purrr::map_dbl(data, ~ min(.x$expression, na.rm = TRUE)))
    y_max <- max(purrr::map_dbl(data, ~ max(.x$expression, na.rm = TRUE)))

    # Create plots using purrr::map
    plots <- purrr::map(
        data,
        ~ ggplot(.x, aes(
            x = group, y = expression, fill = group
        )) +
            geom_hline(
                yintercept = 0,
                linetype = "dashed",
                color = "black",
                linewidth = 1
            ) +  # Dashed line at y=0
            geom_violin(
                alpha = 1,
                scale = "count",
                trim = TRUE
            ) +  # Boxplot (behind dots)
            geom_boxplot(
                width = 0.1,
                fill = "white",
                alpha = 1
            ) +
            scale_fill_manual(values = custom_colors) +  # Use custom colors
            theme_classic(base_size = 24) +  # Increase text size
            ylim(y_min, y_max) +  # Set consistent y-axis range
            labs(
                title = paste("Cluster", unique(.x$Cluster)),
                x = "",
                y = "Z-scores"
            ) +
            theme(
                plot.title = element_text(hjust = 0.5, color = "black"),
                # Center title, black text
                axis.title = element_text(color = "black"),
                # Black axis titles
                axis.text = element_text(color = "black"),
                # Black axis text
                axis.text.x = element_text(angle = 0, hjust = 0.5),
                # Horizontal x-axis labels
                axis.ticks = element_line(color = "black"),
                # Black axis ticks
                axis.ticks.length = grid::unit(5, "pt"),
                # Longer ticks
                legend.position = "none"  # Remove legend
            )
    )

    # Save plots using walk2()
    purrr::walk2(
        plots,
        names(plots),
        ~ ggsave(
            filename = here::here(
                paste0(
                    "doc/",
                    tissue_of_interest,
                    "/Z-score_Cluster_",
                    .y,
                    "_",
                    number_of_genes,
                    ".pdf"
                )
            ),
            plot = .x,
            width = w,
            height = h,
            dpi = r
        )
    )

    return(plots)  # Return list of plots
}

#' Perform ORA for a Single Gene Cluster Using Ensembl IDs
#'
#' This function performs Over-Representation Analysis (ORA) for a single gene cluster using Ensembl IDs.
#'
#' @param gene_cluster A character vector of Ensembl gene IDs representing the gene cluster.
#' @param ont A character string specifying the ontology to use for the analysis. Can be one of "BP" (Biological Process), "MF" (Molecular Function), or "CC" (Cellular Component). Default is "BP".
#' @param pvalue_cutoff A numeric value specifying the p-value cutoff for significant enrichment. Default is 0.05.
#' @param qvalue_cutoff A numeric value specifying the q-value cutoff for significant enrichment. Default is 0.2.
#'
#' @return An `enrichResult` object containing the results of the ORA.
#'
#' @details This function uses the `enrichGO` function from the `clusterProfiler` package to perform ORA. The analysis is conducted using the specified ontology, and the results are adjusted for multiple testing using the Benjamini-Hochberg (BH) method.
#'
#' @examples
#' \dontrun{
#' # Example usage:
#' gene_cluster <- c("ENSMUSG00000000001", "ENSMUSG00000000028", "ENSMUSG00000000031")
#' ora_results <- ora_analysis_GO(gene_cluster)
#' }
#'
#' @importFrom clusterProfiler enrichGO
#' @importFrom org.Mm.eg.db org.Mm.eg.db
#'
#' @export
ora_analysis_GO <- function(gene_cluster, ont = "BP", pvalue_cutoff = 0.05, qvalue_cutoff = 0.2) {
    clusterProfiler::enrichGO(
        gene = gene_cluster,
        OrgDb = org.Mm.eg.db::org.Mm.eg.db,
        keyType = "ENSEMBL",
        ont = ont,
        pAdjustMethod = "BH",
        pvalueCutoff = pvalue_cutoff,
        qvalueCutoff = qvalue_cutoff
    )
}

#' Perform ORA for a Single Gene Cluster Using KEGG
#'
#' This function performs Over-Representation Analysis (ORA) for a single gene cluster using KEGG pathways.
#'
#' @param gene_cluster A character vector of Ensembl gene IDs representing the gene cluster.
#' @param pvalue_cutoff A numeric value specifying the p-value cutoff for significant enrichment. Default is 0.05.
#' @param qvalue_cutoff A numeric value specifying the q-value cutoff for significant enrichment. Default is 0.2.
#'
#' @return An `enrichResult` object containing the results of the ORA.
#'
#' @details This function uses the `enrichKEGG` function from the `clusterProfiler` package to perform ORA. The analysis is conducted using KEGG pathways, and the results are adjusted for multiple testing using the Benjamini-Hochberg (BH) method.
#'
#' @examples
#' \dontrun{
#' # Example usage:
#' gene_cluster <- c("ENSMUSG00000000001", "ENSMUSG00000000028", "ENSMUSG00000000031")
#' ora_results <- ora_analysis_kegg(gene_cluster)
#' }
#'
#' @importFrom clusterProfiler enrichKEGG
#'
#' @export
ora_analysis_kegg <- function(gene_cluster,
                              pvalue_cutoff = 0.05,
                              qvalue_cutoff = 0.2) {
    clusterProfiler::enrichKEGG(
        gene = gene_cluster,
        # universe = as.character(dge_df$entrez),
        organism = 'mmu',
        pAdjustMethod = "BH",
        pvalueCutoff = pvalue_cutoff,
        qvalueCutoff = qvalue_cutoff
    )
}
collect_gsea_data <- function(gsea_df, gsea_ids) {
    gsea_df %>%
        filter(Description %in% gsea_ids) %>%
        dplyr::select(ID, Description, NES, setSize, Group, core_enrichment, relevant)
}

#' Generates and saves a Normalized Enrichment Score (NES) plot
#'
#' This function processes a list of GSEA result data frames, extracts relevant data,
#' computes ordering, and creates a ggplot visualization of NES scores, saving it as a PDF.
#'
#' @param gsea_list A list of GSEA result data frames.
#' @param gsea_ids A character vector of GSEA pathway descriptions to include in the plot.
#' @param comparisons A character vector specifying the levels of `Group` for ordering.
#' @param tissue_of_interest A character string specifying the tissue type for naming the output file.
#' @param output_dir A character string specifying the directory to save the output plot. Defaults to `"doc"`.
#'
#' @return Saves the NES plot as a PDF in the specified directory and prints the output path.
#' @export
#'
#' @examples
#' generate_nes_plot(
#'   gsea_list = Gsea_sum_list,
#'   gsea_ids = v_gsea_nes,
#'   comparisons = c("Group1", "Group2", "Group3", "Group4"),
#'   tissue_of_interest = "Liver"
#' )
generate_NES_plot <- function(gsea_list, gsea_ids_vector) {

    # Process GSEA list and prepare data
    Gsea_top_data <- map_df(gsea_list, collect_gsea_data, gsea_ids = gsea_ids_vector) %>%
        mutate(Group = factor(Group, levels = comparisons)) %>%
        arrange(Description) %>%
        filter(!(Group == "interaction")) %>%
        mutate(core_enrichment_count = str_count(core_enrichment, "/") + 1) %>%
        mutate(GeneRatio = core_enrichment_count / setSize)

    # Determine ordering for the y-axis
    Gsea_order <- Gsea_top_data %>%
        dplyr::select(Description, NES, Group) %>%
        pivot_wider(names_from = Group, values_from = NES) %>%
        column_to_rownames(var = "Description") %>%
        mutate(sd = apply(., 1, sd, na.rm = TRUE)) %>%
        mutate(sum = rowSums(.[1:4], na.rm = TRUE)) %>%
        arrange(desc(sum)) %>%
        rownames_to_column(var = "Description") %>%
        pull(Description)

    Gsea_top_data$Description <- factor(Gsea_top_data$Description, levels = Gsea_order)

    # Generate NES plot
    NES_plot <- ggplot(Gsea_top_data, aes(x = NES, y = Description)) +
        geom_point(
            aes(size = GeneRatio, color = Group, shape = relevant),
            stroke = 0.8, alpha = 1
        ) +
        scale_shape_manual(
            name = "Significant",
            values = c("yes" = 16, "no" = 21),
            labels = c("yes" = "Yes", "no" = "No")
        ) +
        scale_size_continuous(name = "Gene Ratio") +
        scale_color_manual(values = custom_colors2) +
        geom_vline(xintercept = 0, linetype = "dashed", color = "black") +
        geom_hline(yintercept = 0, linetype = "solid", color = "black") +
        theme_minimal() +
        labs(x = "Normalized Enrichment Score (NES)", y = "") +
        theme(
            axis.text.x = element_text(angle = 0, hjust = 0.5, size = 12, color = "black"),
            axis.title.x = element_text(size = 12, color = "black"),
            axis.title.y = element_text(size = 12, color = "black"),
            axis.text.y = element_text(size = 11, color = "black"),
            axis.ticks.x = element_line(color = "black"),
            axis.ticks.y = element_line(color = "black"),
            legend.text = element_text(size = 11, color = "black"),
            legend.title = element_text(size = 12, color = "black", face = "bold"),  # Make legend titles bold
            panel.border = element_rect(color = "black", fill = NA, size = 1)
        ) +
        scale_y_discrete(limits = rev(levels(factor(Gsea_top_data$Description)))) +
        guides(colour = guide_legend(override.aes = list(size = 5)),
               shape = guide_legend(override.aes = list(size = 5))  # Bigger "Yes/No" symbols in legend
        )

    ggsave(
        plot = NES_plot,
        here::here(
            paste0(
                "doc/",
                tissue_of_interest,
                "/",
                "GSEA_NES_plot.pdf"
            )
        ),
        width = 8,
        height = 4.5,
        dpi = 600
    )

}

#' Extract and Transform Core Enrichment for a Given Description
#'
#' This function extracts the `core_enrichment` values for a specified description
#' from the given dataset, splits the values by "/", and returns a unique vector of the results.
#'
#' @param description A character string representing the description to filter by.
#' @param data A dataframe containing the dataset with `core_enrichment` and `Description` columns.
#'
#' @return A unique vector of core enrichment values.
#' @export
#'
#' @examples
#' \dontrun{
#' # Assuming 'data' is the dataframe containing the relevant columns
#' extract_core_entrez("ABC transporters", data)
#' }
extract_core_entrez <- function(description, data) {
    data %>%
        filter(Description == description) %>%   # Select the given Description
        pull(core_enrichment) %>%                # Extract core_enrichment column
        str_split(pattern = "/", simplify = FALSE) %>%  # Split by "/"
        unlist() %>%                                   # Convert list to a vector
        unique()
}

#' Process Entrez Vector, Convert to Tibble, and Join with DGE Dataframe
#'
#' This function processes an Entrez vector, converts it to a tibble, joins it with a differential gene expression (DGE) dataframe,
#' and performs several transformations to prepare the data for further analysis.
#'
#' @param entrez_vector A vector of Entrez IDs to be processed.
#' @param df A dataframe containing the DGE data with columns for Entrez IDs, gene names, and expression values.
#'
#' @return A matrix with the top 25 genes with the highest standard deviation of expression values.
#' @export
#'
#' @examples
#' \dontrun{
#' # Assuming 'entrez_vector' is a vector of Entrez IDs and 'dge_df' is the DGE dataframe
#' process_entrez(entrez_vector, dge_df)
#' }
process_entrez <- function(entrez_vector, df) {
    tibble(entrez = as.double(entrez_vector)) %>%
        left_join(df %>% dplyr::select(entrez, gene_name, starts_with("JWK")), by = "entrez") %>%  # Join with dge_df
        dplyr::select(-entrez) %>%                # Remove entrez column
        tibble::column_to_rownames(var = "gene_name") %>%
        dplyr::select(all_of(ordered_columns)) %>%
        t() %>%
        as.data.frame() %>%
        tibble::rownames_to_column(var = "name") %>%
        dplyr::mutate(name = metadata$replicates) %>%
        tibble::column_to_rownames(var = "name") %>%
        t() %>%
        as.data.frame() %>%
        # mutate(sd = apply(., 1, sd)) %>%
        # arrange(desc(sd), by_group = FALSE) %>%
        slice(1:30) %>%
        # dplyr::select(-sd) %>%
        t() %>%
        as.matrix()
}

#' Process Entrez Vector, Convert to Tibble, and Join with DGE Dataframe
#'
#' This function processes an Entrez vector, converts it to a tibble, joins it with a differential gene expression (DGE) dataframe,
#' and performs several transformations to prepare the data for further analysis.
#'
#' @param entrez_vector A vector of Entrez IDs to be processed.
#' @param df A dataframe containing the DGE data with columns for Entrez IDs, gene names, and expression values.
#'
#' @return A matrix with the top 25 genes with the highest standard deviation of expression values.
#' @export
#'
#' @examples
#' Extract Top Upregulated and Downregulated Genes
#'
#' This function extracts the top upregulated and downregulated genes from a given dataframe.
#'
#' @param df A dataframe containing gene expression data. The dataframe must include columns named `regulation`, `log2FC`, and `ensembl`.
#' @param df_name A character string representing the name of the dataframe. This is used to label the results.
#' @param genes_to_extract An integer specifying the number of top genes to extract for both upregulated and downregulated categories. Default is 30.
#'
#' @return A named list containing two elements: the top upregulated genes and the top downregulated genes. Each element is named according to the format `Top X upregulated/downregulated genes in df_name`.
#'
#' @details
#' The function filters the dataframe to identify upregulated and downregulated genes, sorts them by the absolute value of the log2 fold change (`log2FC`), and extracts the top `genes_to_extract` genes. If no matches are found, "No genes found" is returned.
#'
#' @examples
#' \dontrun{
#' df <- data.frame(
#'   regulation = c("up-regulated", "down-regulated", "up-regulated"),
#'   log2FC = c(2.5, -1.3, 3.0),
#'   ensembl = c("gene1", "gene2", "gene3")
#' )
#' extract_top30degs(df, "Example_Dataset")
#' }
#'
#' @export
extract_top30degs <- function(df, df_name, genes_to_extract = 30) {
    # Extract top upregulated genes, handling cases where no matches exist
    up_genes <- df %>%
        dplyr::filter(regulation == "up-regulated") %>%
        dplyr::arrange(desc(abs(log2FC))) %>%
        dplyr::slice_head(n = genes_to_extract) %>%
        dplyr::pull(ensembl) %>%
        tidyr::replace_na("No genes found")  # Handle missing values

    # Extract top downregulated genes, handling cases where no matches exist
    down_genes <- df %>%
        dplyr::filter(regulation == "down-regulated") %>%
        dplyr::arrange(desc(abs(log2FC))) %>%
        dplyr::slice_head(n = genes_to_extract) %>%
        dplyr::pull(ensembl) %>%
        tidyr::replace_na("No genes found")

    # Return as a named list
    results <- setNames(
        list(up_genes, down_genes),
        c(
            paste0(df_name, "_up"),
            paste0(df_name, "_down")
        )
    )

    return(results)
}

#' Perform left join on a single character vector with dge_df
#'
#' This function takes a character vector of gene identifiers and a data frame.
#' It converts the vector to a tibble, performs a left join with the data frame
#' on the "ensembl" column, selects the relevant columns, and converts the result
#' to a matrix.
#'
#' @param gene_vector A character vector of gene identifiers.
#' @param df A data frame containing gene information, including "ensembl" and "gene_name" columns,
#' and columns starting with "JWK_".
#'
#' @return A matrix where the row names are gene names and the columns are those starting with "JWK_".
#'
#' @examples
#' \dontrun{
#' gene_vector <- c("ENSG000001", "ENSG000002", "ENSG000003")
#' df <- data.frame(
#'   ensembl = c("ENSG000001", "ENSG000002", "ENSG000003", "ENSG000004"),
#'   gene_name = c("Gene1", "Gene2", "Gene3", "Gene4"),
#'   JWK_1 = c(1, 2, 3, 4),
#'   JWK_2 = c(5, 6, 7, 8)
#' )
#' result <- left_joining_raw(gene_vector, df)
#' print(result)
#' }
#'
#' @importFrom dplyr left_join select starts_with
#' @importFrom tibble tibble
#' @importFrom tibble column_to_rownames
#' @export
ljoin_raw_values <- function(gene_vector, df) {

    # Convert gene_vector to dataframe
    gene_df <- tibble(ensembl = gene_vector)

    # Perform left join
    joined_df <- gene_df %>%
        left_join(df, by = "ensembl") %>%
        dplyr::select(gene_name, starts_with("JWK_")) %>%
        tibble::column_to_rownames(var = "gene_name") %>%
        dplyr::select(all_of(ordered_columns)) %>%
        t() %>%
        as.data.frame() %>%
        tibble::rownames_to_column(var = "name") %>%
        dplyr::mutate(name = metadata$replicates) %>%
        tibble::column_to_rownames(var = "name") %>%
        as.matrix()

    return(joined_df)
}
