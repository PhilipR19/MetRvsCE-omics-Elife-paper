#' Import and Filter Differentially Expressed Genes (DEGs) from Excel File
#'
#' This function reads all sheets from an Excel file (`allDEGs.xlsx`) located in the specified
#' target tissue directory. It filters the data to retain only significant results (`significance == 0.05`)
#' and returns a named list of data frames.
#'
#' @param target_tissue A character string specifying the tissue name.
#' The function searches for the file in `doc/{target_tissue}/allDEGs.xlsx`.
#'
#' @return A named list of data frames, where each element corresponds to a sheet from the Excel file.
#' The names of the list elements are formatted as `{target_tissue}_{sheet_name}`.
#'
#' @examples
#' \dontrun{
#' degs <- import_degs("liver")
#' }
#'
#' @import readxl
#' @import purrr
#' @import dplyr
#' @import here
#' @export
import_degs <- function(target_tissue) {

    # Define file path
    file_path <- here::here(paste0("doc/", target_tissue, "/allDEGs.xlsx"))

    # Check if file exists
    if (!file.exists(file_path)) {
        stop(paste("File not found:", file_path))
    }

    # Get sheet names
    sheet_names <- excel_sheets(file_path)

    # Function to read and filter each sheet
    read_and_clean <- function(sheet) {
        read_excel(file_path, sheet = sheet) %>%
            filter(relevant == "yes")  # Keep only significant results
    }

    # Read all sheets into a named list of data frames
    deg_list <- set_names(
        map(sheet_names, read_and_clean),
        paste0(sheet_names, "_", target_tissue)  # Prefix sheet names
    )

    return(deg_list)
}



#' Read Matching Metadata
#'
#' This function reads in a metadata file matching a specific tissue from a specified directory.
#' It searches for files in the directory that contain the tissue of interest in their name.
#'
#' @param tissue A string representing the name of the tissue of interest. The function will use this to filter the files in the directory.
#' @param dir A string representing the directory path where the metadata files are located. Default is `here("data-raw")`.
#' @param skip An integer specifying the number of lines to skip before reading the data. Default is 17.
#' @return A data frame containing the metadata for the specified tissue.
#' @import here
#' @import readr
#' @import dplyr
#' @import snakecase
#' @examples
#' \dontrun{
#' metadata <- read_matching_metadata("Liver")
#' }
read_matching_metadata <- function(tissue, dir = here("data-raw"), skip = 17) {
    # List files in the directory that contain the tissue of interest
    files <- list.files(path = dir, pattern = paste0("SampleSheet_.*", tissue, ".*\\.csv"), full.names = TRUE)

    # Check if we found exactly one match
    if (length(files) == 0) {
        stop("No matching metadata files found!")
    } else if (length(files) > 1) {
        stop("Multiple matching metadata files found! Be more specific.")
    }

    # Read the found file
    metadata <- readr::read_csv(files, skip = skip) %>%
        rename_with(snakecase::to_snake_case) %>%
        dplyr::filter(lane == 1 & sample_project == "PR_JWK") %>%
        dplyr::select(sample_id, description)

    return(metadata)
}


#' Read Matching Counts Table
#'
#' This function reads in a count table file matching a specific tissue from a specified directory.
#' It searches for files in the directory that contain the tissue of interest in their name.
#'
#' @param tissue A string representing the name of the tissue of interest. The function will use this to filter the files in the directory.
#' @param dir A string representing the directory path where the count table files are located. Default is `here("data-raw")`.
#' @return A data frame containing the count table for the specified tissue.
#' @import here
#' @examples
#' \dontrun{
#' counts <- read_matching_counts("Liver")
#' }
read_matching_counts <- function(tissue, dir = here("data-raw")) {
    # List files in the directory that contain the tissue of interest
    files <- list.files(
        path = dir,
        pattern = paste0(
            "Matrix_Raw_counts_wSalmon_.*",
            tissue,
            ".*\\.txt"
        ),
        full.names = TRUE
    )

    # Check if we found exactly one match
    if (length(files) == 0) {
        stop("No matching files found!")
    } else if (length(files) > 1) {
        stop("Multiple matching files found! Be more specific.")
    }

    # Read the found file
    data <- read.table(files,
                       header = TRUE,
                       row.names = 1,
                       check.names = FALSE) # Adjust sep if needed

    return(data)
}


#' Generate Upset Plot for Gene Comparisons
#'
#' This function generates an Upset plot to visualize the significant genes for each tissue in a given comparison.
#' It saves the plot and an inset plot to the `doc/all_tissues` directory.
#'
#' @param comparison A string representing the comparison identifier. The function will use this identifier to select the appropriate data frames from `DGE_list`.
#' @return None. The function saves the generated plots as PDF files.
#' @import dplyr
#' @import ggplot2
#' @import ComplexHeatmap
#' @import here
#'
#' @examples
#' generate_upset_plot("Ctrl_CEvsCtrl_RT")
generate_UPSET_plot <- function(comparison) {

    # Get the list of significant genes for each tissue
    gene_lists <- list(
        Liver = DGE_list[[paste0(comparison, "_liver")]] %>%
            pull(ensembl),
        iBAT = DGE_list[[paste0(comparison, "_ibat")]] %>%
            pull(ensembl),
        iWAT = DGE_list[[paste0(comparison, "_iwat")]] %>%
            pull(ensembl),
        eWAT = DGE_list[[paste0(comparison, "_ewat")]] %>%
            pull(ensembl)
    )

    m = make_comb_mat(gene_lists)

    ss = set_size(m)
    cs = comb_size(m)

    ht = UpSet(m,
               set_order = order(ss),
               comb_order = order(comb_degree(m), -cs),
               pt_size = unit(8, "mm"),
               lwd = 6,
               column_title = comparison,
               column_title_gp = gpar(fontsize = 20),
               row_names_gp = gpar(fontsize = 20),
               top_annotation = HeatmapAnnotation(
                   "Intersection size" = anno_barplot(cs,
                                                      ylim = c(0, max(cs)*1),
                                                      numbers_gp = gpar(fontsize = 20),
                                                      border = FALSE,
                                                      gp = gpar(fill = "black"),
                                                      height = unit(10, "cm"),
                                                      add_numbers = TRUE,
                                                      numbers_rot = 90,
                                                      axis_param = list(
                                                          gp = gpar(fontsize = 20)
                                                      )
                   ),
                   annotation_name_side = "left",
                   annotation_name_rot = 90, # Adjust font size for annotation names
                   annotation_name_gp = gpar(fontsize = 20)  # Increase this value to make text larger
               ),
               right_annotation = NULL,
               show_row_names = TRUE,
               comb_col = ifelse(comb_degree(m) > 1, "black", "orange"))

    pdf(file = here::here(
        paste0(
            "doc/all_tissues",
            "/Upset_",
            comparison,
            ".pdf"
        )
    ), width = 8, height = 6)

    ht = draw(ht)
    dev.off()

    cs_tibble <- cs %>%
        as.data.frame() %>%
        rename_with(~str_replace(., "\\.", "unique_genes")) %>%
        rownames_to_column(var = "code") %>%
        as_tibble()

    comb_tibble <- names(gene_lists) %>%
        as_tibble() %>%
        rename(tissue = value) %>%
        mutate(code = c("1000", "0100", "0010", "0001")) %>%
        mutate(total_genes = ss) %>%
        left_join(cs_tibble, by = c("code" = "code")) %>%
        mutate(joined_genes = total_genes - unique_genes,
               joined_genes_per = unique_genes / total_genes * 100)

    inset <- comb_tibble %>%
        mutate(tissue = fct_rev(fct_reorder(tissue, total_genes))) %>%  # Reorder factor based on total_genes and reverse it
        ggplot() +
        geom_col(
            aes(y = tissue, x = total_genes, fill = "All regulated genes"),
            alpha = 1,
            width = 0.8
        ) +
        geom_col(
            aes(y = tissue, x = unique_genes, fill = "Tissue-specific genes"),
            alpha = 1,
            width = 0.8
        ) +
        scale_fill_manual(values = c(
            "All regulated genes" = "black",
            "Tissue-specific genes" = "orange"
        )) +
        xlab("Set Size") +
        theme_minimal() +
        theme(
            axis.text = element_text(size = 20, color = "black"),
            # Change axis text color to black
            axis.title.x = element_text(size = 20, color = "black"),
            # Change axis title color to black
            axis.title.y = element_blank(),
            # Remove y-axis label as it's now the tissue names
            panel.grid = element_blank(),
            # Remove grid
            plot.title = element_blank(),
            # Remove title
            legend.position = "none",
            # Remove legend
            axis.line.x = element_line(color = "black"),
            # Add x-axis line
            axis.line.y = element_blank(),
            # Remove y-axis line
            axis.ticks.x = element_line(color = "black"),
            # Add x-axis ticks
            axis.ticks.length = unit(5, "pt")  # Increase the length of the ticks
        ) +
        scale_x_reverse(
            breaks = seq(
                0,
                max(comb_tibble$total_genes),
                by = ifelse(max(comb_tibble$total_genes) >= 1000, 1000, 250)
            ),
            limits = c(max(comb_tibble$total_genes), 0),
            expand = c(0, 0)
        ) +  # Reverse the x-axis, add ticks for every thousand, and set limits
        scale_y_discrete(position = "right")  # Move y-axis labels to the right side

    ggsave(here::here(
        paste0(
            "doc/all_tissues",
            "/Upset_",
            comparison,
            "_inset.pdf"
        )
    ), plot = inset, width = 4, height = 3, dpi = 600)
}

