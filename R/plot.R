#' Single-cell quality control violin plots
#'
#' Generate violin plots to visualize the distribution of quality control
#' metrics and other selected features across cell populations in a Seurat
#' object.
#'
#' By default, the function displays the number of detected features,
#' total counts, mitochondrial, ribosomal and hemoglobin percentages
#' for the specified assay.
#'
#' Each feature is plotted separately using [Seurat::VlnPlot()], with
#' customized themes, axis formatting and automatic removal of legends.
#' Features can optionally be displayed using a logarithmic or otherwise
#' customized axis transformation through `axis_log()`.
#'
#' When multiple features are selected, the plots are arranged in a grid.
#' Otherwise, the single plot is returned directly.
#'
#' @param x Seurat object containing the features and metadata to plot.
#' @param assay Character string specifying the assay used to define the
#' default quality control features. Default is `"RNA"`.
#' @param features Character vector specifying the features or metadata
#' variables to visualize. By default, includes the number of detected
#' features, total counts, mitochondrial, ribosomal and hemoglobin
#' percentages for the selected assay.
#' @param normalize Logical or numeric vector specifying whether and how
#' to transform the y-axis for each feature. If `NULL`, all features
#' are normalized using the default transformation of [axis_log()].
#' Values greater than zero activate the transformation, while values
#' less than or equal to zero disable it. The vector must contain one
#' value per feature.
#' @param nrow Integer specifying the number of rows in the plot grid.
#' Default is `3`.
#' @param ncol Integer specifying the number of columns in the plot grid.
#' Default is `3`.
#' @param cols Vector of colors used to represent the different cell
#' populations. Default is [GimmeMyPlot::palette_discrete()].
#' @param width Integer specifying the maximum character width of plot
#' titles before wrapping. Default is `15`.
#' @param breaks Optional list specifying the y-axis breaks for each
#' feature. Each list element corresponds to the respective feature.
#' If `NULL`, breaks are determined automatically.
#' @param metadata Logical indicating whether features should be extracted
#' from the Seurat metadata (`TRUE`) or from the normalized expression
#' data of the active assay (`FALSE`). Default is `TRUE`.
#' @param ... Additional arguments passed to [Seurat::VlnPlot()].
#'
#' @return A grid of violin plots when multiple features are selected,
#' or a ggplot object when a single feature is selected.
#'
#' @examples
#' \dontrun{
#' # Default quality control plots
#' plot_sc_violin(seurat)
#'
#' # Select specific quality control metrics
#' plot_sc_violin(
#'     seurat,
#'     features = c(
#'         "nFeature_RNA",
#'         "nCount_RNA",
#'         "percent_mitochondrial"
#'     )
#' )
#'
#' # Customize plot arrangement
#' plot_sc_violin(
#'     seurat,
#'     nrow = 3, # TODO: fix for nrow = 2
#'     ncol = 2,
#'     width = 20
#' )
#'
#' # Disable axis normalization
#' plot_sc_violin(
#'     seurat,
#'     normalize = rep(FALSE, 5)
#' )
#'
#' # Plot normalized expression values instead of metadata
#' # TODO: fix
#' plot_sc_violin(
#'     seurat,
#'     features = c("CD3D", "CD3E", "CD8A"),
#'     metadata = FALSE
#' )
#' }
#'
#' @export
plot_sc_violin <- function(
        x,
        assay = "RNA",
        features = c(paste0("nFeature", "_", assay), paste0("nCount", "_", assay), "percent_mitochondrial", "percent_ribosomal", "percent_hemoglobin"),
        normalize = NULL,
        nrow = 3,
        ncol = 3,
        cols = palette_discrete(),
        width = 15,
        breaks = NULL,
        metadata = TRUE,
        ...
) {
    if (is.null(normalize)) {
        normalize <- rep(TRUE, length(features))
    }
    plot_list <- list.map(
        features,
        f(i, j) ~{
            p <- VlnPlot(
                x,
                features = i,
                pt.size = 0,
                cols = cols,
                # cols = cols[j],
                ncol = ncol,
                ...
            ) +
                theme_custom() +
                theme(
                    axis.title.x = element_blank(),
                    axis.line = element_line(linewidth = 1),
                    panel.grid.major.y = element_line(colour = "grey", linetype = 2)
                )

            if (normalize[j] > 0) {
                if (!metadata) {x
                    df <- t(x[[x@active.assay]]@layers$data[i, ])
                } else {
                    df <- x@meta.data[, i]
                }
                p <- p + axis_log(df, "y", normalize[j], breaks[[j]])
            } else {
                if (!is.null(breaks[[j]]))
                    p <- p + scale_y_continuous(labels = label_number_auto(), breaks = breaks[[j]])
                else
                    p <- p + scale_y_continuous(labels = label_number_auto())
            }
            p +
                NoLegend()  +
                ggtitle(
                    str_clean(i, assay = assay) %>%
                        str_wrap(width = width)
                )  +
                ylab(NULL) +
                # theme(axis.text.x = element_blank()) +
                theme(axis.text.x = element_text(angle = 45, hjust = 1))
        }
    )

    if (ncol * nrow < length(plot_list)) {
        ncol <- round(length(plot_list) / nrow)
    }
    grid.arrange(
        grobs = plot_list,
        nrow = nrow,
        ncol = ncol,
        padding = unit(0, "cm")
    )
}

#' @export
plot_sc_cor <- function(
        x,
        assay = "RNA",
        col = palette_discrete()[seq_along(Idents(x))],
        features = c("percent_mitochondrial", paste0("nFeature", "_", assay))
) {
    lapply(
        features,
        function(i) {
            FeatureScatter(
                x,
                feature1 = paste0("nCount", "_", assay),
                feature2 = i,
                cols = col
            ) +
                geom_smooth(method  = "lm", se= TRUE, colour = "gray30") +
                NoLegend() +
                theme_custom(cex = 1.5) +
                theme(
                    axis.line = element_line(linewidth = 1),
                    panel.grid.major = element_line(colour = "grey", linetype = 2),
                    axis.text = element_text(size = 13, color = "gray50")
                ) +
                labs(x = "# Count", y = str_clean(i))
        }
    ) %>%
        plot_grid(plotlist = ., ncol = 2)
}

#' Eigenvalue plot
#'
#' Generate a plot displaying the values of a numeric vector across
#' dimensions.
#'
#' Values are represented as a red line with cross-shaped points.
#' The x-axis represents the dimension index, while the y-axis represents
#' the corresponding value.
#'
#' @param x Numeric vector containing the values to display.
#'
#' @return ggplot object.
#'
#' @examples
#' \dontrun{
#' eig <- seurat[["pca"]]@stdev
#' eig <- eig / sum(eig) * 100
#'
#' # Plot individual variance explained
#' plot_eig(eig)
#'
#' # Plot cumulative variance explained
#' plot_eig(cumsum(eig))
#' }
#'
#' @export
plot_eig <- function(x) {
    x %>%
        data.frame(
            dim = seq_along(.),
            var = .
        ) %>%
        ggplot(aes(x = dim)) +
        geom_line(aes(y = var), color = "red", lwd = 1) +
        geom_point(aes(y = var), color = "red", size = 2, pch = 3) +
        labs(
            title = NULL,
            x = "Dimension",
            y = "Standard deviation"
        ) +
        xlim(1, NA) +
        theme_custom() +
        theme(
            panel.background = element_rect(fill = "white"),
            panel.grid.major = element_line(color = "grey80", linewidth = 0.3),
            panel.grid.minor = element_line(color = "grey80", linewidth = 0.15)
        )
}

#' @export
density_scatter <- function(object, x, y, assay = "RNA", ...) {
    DensityScatter(
        object,
        x,
        y,
        quantiles = TRUE,
        ...
    ) +
        theme_custom() +
        xlab(str_clean(x, assay = assay)) +
        ylab(str_clean(y, assay = assay))
}

#' Highly variable feature plot
#'
#' Generate a plot displaying the relationship between the mean expression
#' and variance of features identified as highly variable in a Seurat object.
#'
#' The function uses [Seurat::VariableFeaturePlot()] to visualize feature
#' variability and highlights the ten most variable features using
#' [Seurat::LabelPoints()].
#'
#' The x-axis (mean expression) is displayed on a log10 scale, while
#' the y-axis (variance) is displayed on a log2 scale. The plot is
#' customized using the package plotting theme and does not display
#' a legend.
#'
#' @param x Seurat object containing previously identified variable
#' features.
#'
#' @return ggplot object displaying the mean expression and variance
#' of features, with the ten most variable features labeled.
#'
#' @examples
#' \dontrun{
#' # Identify variable features
#' seurat <- FindVariableFeatures(seurat)
#'
#' # Default plot
#' variable_plot(seurat)
#' }
#'
#' @export
variable_plot <- function(x) {
    VariableFeaturePlot(x) %>%
        LabelPoints(
            points = head(VariableFeatures(x), 10),
            repel = TRUE
        ) +
        scale_x_continuous(
            trans = log10_trans(),
            breaks = trans_breaks("log10", function(x) 10^x),
            labels = trans_format("log10", math_format(10^.x))
        ) +
        scale_y_continuous(
            trans = log2_trans(),
            breaks = trans_breaks("log2", function(x) 2^x),
            labels = label_number_auto()
        ) +
        theme_custom() +
        ylab("Variance") +
        NoLegend()
}

#' @export
density_plot <- function(x, feature = nFeature_RNA) {
    as.data.frame(x[[]]) %>%
        ggplot(aes(color=orig.ident, x=feature, fill= orig.ident)) +
        geom_density(alpha = 0.2) +
        scale_x_log10() +
        theme_custom() +
        # geom_vline(xintercept = 300) +
        ylab(str_clean(i))
}

#' @export
plot_feature <- function(
     object = object,
     features =  features,
     cols = pal_sc,
     pt.size = 1,
     alpha = .5,
     limits = NULL,
     normalize = FALSE,
     split.by = NULL,
     cluster = FALSE,
     label = FALSE,
     prob = 0.95,
     labels = NULL,
     ...
    ) {
    features <- features %>% .[features %in% Features(object) | features %in% colnames(object[[]])]
    if (isTRUE(normalize)) {
        cts <- GetAssayData(object = object, assay = DefaultAssay(object), layer = "data")
        limits <- map(features, ~cts[., ] %>% quantile(c(0, 1)))
    } else {
        limits <- replicate(length(features), NULL, simplify = FALSE)
    }

    if (!is.null(split.by)) {
        n_groups <- length(unique(object[[]][, split.by]))
    } else {
        n_groups <- 1
    }

    limits <- set_names(limits, features)

    p <- FeaturePlot(
        object = object,
        features =  features,
        pt.size = pt.size,
        alpha = alpha,
        combine = FALSE,
        split.by = split.by,
        ...
    )

    if (!is.null(labels)) {
        p <- list.map(
            p,
          f(x, y) ~ x +
              labs(
                title = c(as.list(labels), rep(list(NULL), length(labels) * (n_groups - 1)))[[y]],
                subtitle = c(as.list(features), rep(list(NULL), length(features) * (n_groups - 1)))[[y]]
          ) +
              theme(
                  plot.subtitle = element_text(
                      face = "bold.italic",
                      size = 12,
                      color = "gray",
                      hjust = 0.5
                  )
              )
        )
    }

    if (cluster || label) {
    umap_coords <- Embeddings(object, reduction = "umap") %>%
        set_colnames(str_to_lower(colnames(.))) %>%
        as.data.frame() %>%
        mutate(cluster = Idents(object))
    }

    if (cluster) {

        hulls <- umap_coords %>%
            group_by(cluster) %>%
            mutate(
                centroid_x = mean(umap_1),
                centroid_y = mean(umap_2),
                dist = sqrt((umap_1 - centroid_x)^2 + (umap_2 - centroid_y)^2)
            ) %>%
            filter(dist <= quantile(dist, prob)) %>%
            dplyr::slice(chull(umap_1, umap_2)) %>%
            ungroup()

        p <- p %>%
            list.map(
            f(i) ~ i +
            geom_polygon(
                data = hulls,
                aes(x = umap_1, y = umap_2, group = cluster),
                fill = NA,
                color = "black",
                linewidth = 0.8,
                inherit.aes = FALSE
            )
            )
    }

    if (label) {

        centroids <- umap_coords %>%
            group_by(cluster) %>%
            summarise(umap_1 = mean(umap_1), umap_2 = mean(umap_2))

        p <- p %>%
        list.map(
            f(i) ~ i +
                geom_text(
                    data = centroids,
                    aes(x = umap_1, y = umap_2, label = cluster),
                    size = 5,
                    color = "black",
                    fontface = "bold",
                    inherit.aes = FALSE
                )
        )
    }

    p %>%
        set_names(rep(features, n_groups)) %>%
        list.map(
            f(i, j, k) ~theme_sc_dim(i) +
                labs(x = NULL, y = NULL) +
                scale_color_gradientn(colors = cols, limits = limits[[k]])
        )
}

#' @export
plot_mfeature <- function(
        x = x,
        features = features,
        pt.size = .5,
        ncol = 4,
        nrow = NULL,
        func = function(i) func_format(i) %>% .[. %in% Features(x)] %>% head(12),
        cols = brewer.pal(9, "Reds"),
        labels = NULL,
        ...
    ) {
    list.map(
        features,
        f(i, j, k) ~ {
            i <- unique(func(i))
            names(i) <- NULL
            if (length(i) > 0) {
                plot_feature(
                    x,
                    features = i,
                    pt.size = pt.size,
                    cols = cols,
                    labels = labels[[k]],
                    ...
                ) %>%
                theme_multiple(ncol = ncol, nrow = nrow, title = k)
            }
        }
    )
}

#' @export
plot_dot <- function(
        object = object,
        features = features,
        cols = NULL,
        split.by = NULL,
        labels = NULL,
        ...
    ) {
    if (is.null(cols)) {
        if (!is.null(split.by)) {
            cols <- palette_discrete()
        } else {
            cols <- pal_sc
        }
    }
    p <- DotPlot(
        object = object,
        features = features,
        dot.scale = 8,
        # assay = assay,
        cols = cols,
        split.by = split.by,
        # scale = FALSE,
        ...
    ) +
        RotatedAxis() +
        theme_custom() +
        theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
        labs(x = NULL, y = NULL, size = "Percentage Expressed") +
        guides(size = guide_legend(order = 1))
    if (is.null(split.by)) {
        p <- p + scale_color_gradientn(colors = cols)
    }
    if (!is.null(labels)) {
        p + scale_x_discrete(labels = labels)
    } else {
        p
    }
}

#' @export
plot_dot2 <- function(x, markers, labels = NULL, ...) {
    last_row_numbers <- markers %>%
        filter(!duplicated(gene)) %>%
        mutate(row_num = row_number()) %>%
        group_by(cluster) %>%
        slice_tail(n = 1) %>%
        pull(row_num) %>%
        sort()

    plot_dot(
        x,
        features = unique(pull(markers, "gene")),
        labels = labels,
        ...
    ) +
        geom_vline(xintercept = last_row_numbers + 0.5)
}


#' @export
plot_violin_sc <- function(
        object = object,
        features =  features,
        pt.size = 0,
        cols = palette_discrete(),
        labels = NULL,
        ...
    ) {
    p <- VlnPlot(
        object = object,
        features =  features,
        pt.size = pt.size,
        cols = cols,
        combine = FALSE,
        ...
    ) %>%
        map(~. +theme_violin_sc() + labs(y = NULL) + NoLegend())

    if (!is.null(labels)) {
        p <- list.map(
            p,
            f(x, y) ~ x +
                labs(subtitle = features, title = labels[[y]])  +
                theme(
                    plot.subtitle = element_text(
                        face = "bold.italic",
                        size = 12,
                        color = "gray",
                        hjust = 0.5
                    )
                )
        )
    } else {
        p
    }
}

#' @export
plot_mviolin <- function(
        object = object,
        features =  features,
        func = function(x) func_format(x) %>% .[. %in% Features(object)] %>% head(12),
        ncol = 4,
        nrow = 3,
        labels = NULL,
        ...
) {
    list.map(
        features,
    f(x, y, z) ~ {
        plot_violin_sc(
            object = object,
            features = func(x),
            labels = labels[[z]],
            ...
        ) %>%
        theme_multiple(ncol = ncol, nrow = nrow, title = z)
    }
    )
}

#' Dimensional reduction plots
#'
#' Generate dimensional a reduction plot from a Seurat object using
#' [Seurat::DimPlot()], with customizable colors, labels and plot themes.
#'
#' Cell identities are represented using a discrete color palette.
#' Labels can optionally be displayed with repelled positioning.
#' Plot appearance can be customized through additional arguments
#' passed to [Seurat::DimPlot()].
#'
#' By default, axis labels and plot titles are removed, and a custom
#' dimensional reduction theme is applied.
#'
#' @param object Seurat object containing dimensional reduction
#' information.
#' @param cols Vector of colors used to represent cell identities.
#' Default is [GimmeMyPlot::palette_discrete()].
#' @param label Logical indicating whether cell identity labels should
#' be displayed on the plot. Default is `TRUE`.
#' @param title Logical indicating whether plot titles should be
#' displayed. Default is `FALSE`.
#' @param axis Logical indicating whether axis labels should be
#' displayed. Default is `FALSE`.
#' @param pt.size Numeric value specifying the size of the points
#' representing cells. Default is `0.5`.
#' @param alpha Numeric value specifying the transparency of the points,
#' ranging from 0 (transparent) to 1 (opaque). Default is `0.25`.
#' @param combine Logical indicating whether multiple dimensional
#' reduction plots should be combined into a single plot. If `FALSE`,
#' plots are returned as a list of individual ggplot objects. # TODO
#' Default is `TRUE`.
#' @param na.value Character string specifying the color used for cells
#' with missing identity assignments. Default is `"white"`.
#' @param ... Additional arguments passed to [Seurat::DimPlot()].
#'
#' @return A ggplot object.
#'
#' @examples
#' \dontrun{
#' # Default dimensional reduction plot
#' plot_dim(seurat)
#'
#' # Display cell identity labels
#' plot_dim(seurat, label = TRUE)
#'
#' # Customize point appearance
#' plot_dim(
#'     seurat,
#'     pt.size = 0.8,
#'     alpha = 0.5,
#'     cols = palette_discrete()
#' )
#'
#' # Display plot titles and axis labels
#' plot_dim(
#'     seurat,
#'     title = TRUE,
#'     axis = TRUE
#' )
#'
#' # Return individual plots instead of combining them
#' plot_dim(
#'     seurat,
#'     reduction = "pca",
#'     split.by = "Patient", # TODO: doesn't work
#'     combine = FALSE
#' )
#' }
#'
#' @export
plot_dim <- function(
        object = object,
        cols = palette_discrete(),
        label = TRUE,
        title = FALSE,
        axis = FALSE,
        pt.size = .5,
        alpha = .25,
        combine = TRUE,
        na.value = "white",
        ...
    ) {
        p <- DimPlot(
            object = object,
            cols = cols,
            pt.size = pt.size,
            alpha = alpha,
            repel = TRUE,
            label = label,
            na.value = na.value,
            combine = combine,
            ...
        )

        func <- function(p) {
            p <- theme_sc_dim(p)
            if (isFALSE(title)) {
                p <- p + labs(title = NULL)
            }
            if (isFALSE(axis)) {
                p <- p + labs(x = NULL, y = NULL)
            }
            return(p)
        }

        if (isTRUE(combine)) {
            func(p)
        } else {
            list.map(p, ~func(.))
        }
}

#' Single-cell cluster composition bar plot
#'
#' Generate a bar plot showing the distribution of cells across clusters
#' or cell identities.
#'
#' The function accepts either a Seurat object or a vector of cell
#' identities. Cluster sizes are calculated using [cluster_size()]
#' and passed to [plot_bar_sc0()] for visualization.
#'
#' When a Seurat object is provided, cell identities are extracted
#' using [SeuratObject::Idents()] and the total number of cells is
#' used to calculate the relative proportions.
#'
#' @param x A Seurat object or a vector containing cell identities.
#' @param title Optional character string specifying the plot title.
#' Default is `NULL`.
#' @param ratio Numeric value controlling the aspect ratio of the plot.
#' Default is `3`.
#' @param label_y Character string specifying the type of labels
#' displayed on the y-axis. Default is `"percent"`.
#' @param ... Additional arguments passed to [plot_bar_sc0()].
#'
#' @return A ggplot object displaying the distribution of cells
#' across clusters or cell identities.
#'
#' @seealso
#' [cluster_size()] for calculating cluster sizes and proportions.
#' [plot_bar_sc0()] for plotting precomputed cluster counts.
#'
#' @examples
#' \dontrun{
#' # Plot cell identity distribution from a Seurat object
#' plot_bar_sc(seurat)
#'
#' # Customize the plot
#' plot_bar_sc(
#'     seurat,
#'     title = "Cell type distribution",
#'     ratio = 2
#' )
#'
#' # Plot a vector of cell identities
#' plot_bar_sc(seurat$cell_type)
#' }
#'
#' @export
plot_bar_sc <- function(x, title = NULL, ratio = 3, label_y = "percent", ...) {
    if (is(x, "Seurat")) {
        res <- Idents(x)
        sample_size <- ncol(x)
    } else {
        res <- x
        sample_size <- length(x)
    }
    res %>%
        cluster_size() %>%
        select(n) %>%
        plot_bar_sc0(
            label_y = label_y,
            sample_size = sample_size,
            ratio = ratio,
            title = title,
            ...
        )
}

#' Single-cell cluster count bar plot
#'
#' Generate a bar plot displaying the number or percentage of cells
#' assigned to each category.
#'
#' The function visualizes precomputed cluster
#' counts or other numerical values. Labels and plot dimensions
#' can be customized through additional arguments.
#'
#' By default, the y-axis displays
#' percentages, and only the 15 largest categories are shown.
#'
#' @param x Data frame containing category names in rownames and their corresponding
#' counts in a single column.
#' @param title Optional character string specifying the plot title.
#' Default is `NULL`.
#' @param ratio Integer controlling the aspect ratio of the plot.
#' Default is `3`.
#' @param label_y Character string specifying the type of labels
#' displayed on the y-axis. Default is `"percent"`.
#' @param ... Additional arguments passed to [GimmeMyPlot::plot_bar()].
#'
#' @return A ggplot object.
#'
#' @seealso
#' [plot_bar_sc()] for generating a cluster composition plot directly
#' from a Seurat object or cell identity vector.
#'
#' @examples
#' \dontrun{
#' # Calculate cluster sizes
#' res <- cluster_size(seurat$cell_type) %>%
#'     select(n)
#'
#' # Plot cluster counts
#' plot_bar_sc0(res)
#'
#' # Customize the plot
#' plot_bar_sc0(
#'     res,
#'     title = "Cell type distribution",
#'     ratio = 2
#' )
#' }
#'
#' @export
plot_bar_sc0 <- function(x, title = NULL, ratio = 3, label_y = "percent", ...) {
    plot_bar(
        x,
        label_x = "none",
        label_y = label_y,
        digits = 1,
        n_max = 15,
        ratio = ratio,
        ...
    ) + labs(title = title)
}

#' @export
clustree_sc <- function(x, prefix, clusters) {
    clustree(x, prefix = prefix) +
    scale_color_discrete(type = palette_continuous(gray = FALSE)(length(clusters))) +
    theme(
        legend.title = element_text(face = "italic", size = 15),
        legend.text = element_text(size = 10)
    )
}


#' @export
calculate_ident_celltype <- function(x, cell_label = "cell_subtype_formatted") {

    res <- table(Idents(x), x[[]][, cell_label]) %>%
        as.data.frame.matrix() %>%
        filter(rowSums(.) > 0) %>%
        t() %>%
        as.data.frame() %>%
        mutate(across(everything(), ~ .x / sum(.x) * 100)) %>%
        mutate(across(everything(), ~replace_na(.x, 0))) %>%
        filter(rowSums(.) > 0)

    if ("0" %in% colnames(res)) {
        res <- res[reorder_celltype(rownames(res)), ]
    }
    return(res)
}

#' @export
plot_ident_celltype <- function(x, cols = palette_discrete(), cell_label = "cell_subtype_formatted") {

    res <- calculate_ident_celltype(x, cell_label)

    if ("0" %in% levels(Idents(x))) {
        legend <- reorder_celltype(rownames(res))
    } else if ("0" %in% levels(x[[]][, cell_label])) {
        legend <- rownames(res)
    } else {
        legend <- NULL
    }

    if (str_detect(levels(Idents(x)), "B\\.") %>% any()) {
        sort <- reorder_celltype(levels(Idents(x)))
    } else {
        sort <- FALSE
    }

        plot_bar_2cat(
            res,
            count = TRUE,
            stats = FALSE,
            colour =  cols,
            pct  = FALSE,
            threshold = 1,
            digits = 1,
            legend = legend,
            sort = sort
        ) +
        labs(y = "% Cells")
}

table_ident_group <- function(
        x,
        group.by = "Patient",
        idents = "RNA__snn_res.0.35"
    ) {
    list.map(
        unique(x[[]][, group.by]) %>% as.character(),
        f(i) ~ filter(x[[]], !!sym(group.by) == i) %>%
            pull(idents) %>%
            fct_drop() %>%
            table()
    ) %>%
        list.rbind() %>%
        as.data.frame()
}


bar_ident_group0 <- function(
        x,
        group.by = "Patient",
        idents = "RNA__snn_res.0.35",
        sort = TRUE,
        ...
    ) {
    x %>%
        mutate(across(everything(), ~ .x / sum(.x) * 100)) %>%
        plot_bar_2cat(
            count = TRUE,
            stats = FALSE,
            pct  = FALSE,
            digits = 1,
            sort = sort,
            ...
        ) +
        labs(y = "% Cells")
}

#' @export
bar_ident_group <- function(
        x,
        group.by = "Patient",
        idents = "RNA__snn_res.0.35",
        ...
    ) {
    if ("0" %in% levels(x[[]][, idents])) {
        # sort <- levels(x[[]][, idents])
        sort <- FALSE
    } else {
        sort <- TRUE
    }
    table_ident_group(x, group.by, idents) %>%
        bar_ident_group0(sort = sort, ...) +
        geom_hline(yintercept = 50, color = "gray")
}

#' @export
bar_group_ident <- function(x, group.by = "Patient", idents = "RNA__snn_res.0.35", colour = palette_discrete(), ...) {

    if ("0" %in% levels(x[[]][, idents])) {
        legend <- levels(x[[]][, idents])
    } else {
        legend <- reorder_celltype(x[[]][, idents])
    }
    table_ident_group(x, group.by, idents) %>%
        t() %>%
        as.data.frame() %>%
        bar_ident_group0(
            colour = colour,
            legend = legend,
            ...
        )
}

#' @export
confusing_table <- function(
        x,
        new_ident = "predicted.labels",
        old_ident = "RNA_snn_res.0.35",
        as_percent = TRUE,
        margin = 1,
        cluster_rows = FALSE,
        cluster_cols = FALSE,
        ...
) {
    tab_raw <- table(
        x[[]][, old_ident],
        x[[]][, new_ident]
    )

    if (str_detect(rownames(tab_raw), "B\\.") %>% any()) {
        tab_raw <- tab_raw[reorder_celltype(rownames(tab_raw)), ]
    }
    if (str_detect(colnames(tab_raw), "B\\.") %>% any()) {
        tab_raw <- tab_raw[, reorder_celltype(colnames(tab_raw))]
    }

    # tab_raw <- tab_raw[
    #     as.character(0:(nrow(tab_raw) - 1)),
    #     as.character(0:(ncol(tab_raw) - 1))
    # ]

    if (as_percent) {
        breaks <- seq(0, 100, by = 10)
        display_matrix <- prop.table(tab_raw, margin = margin) * 100
        tab <- round(display_matrix, 1)
        legend_labels <- breaks
    } else {
        tab <- tab_raw
        tab_log <- log10(tab_raw + 1)
        breaks <- seq(min(tab_log), max(tab_log), length.out = 12)
        display_matrix <- tab_log
        legend_labels <- 10^breaks - 1
        legend_labels <- round(legend_labels)
        legend_labels[legend_labels < 0] <- 0
    }


    legend_breaks <- breaks
    palette_custom <- colorRampPalette(c("white", brewer.pal(9, "Reds")))(length(breaks) - 1)

    pheatmap(
        display_matrix,
        color = palette_custom,
        breaks = breaks,
        legend_breaks = legend_breaks,
        legend_labels = legend_labels,
        display_numbers = tab,
        na_col = "white",
        number_color = "white",
        fontsize_number = 10,
        cluster_rows = cluster_rows,
        cluster_cols = cluster_cols,
        ...
    )
}

#' @export
heatmap_celltype <- function(
        x,
        new_ident = "predicted.labels",
        old_ident = "cell_subtype_formatted",
        is_cluster = FALSE,
        ...
    ) {
    confusing_table(
        x,
        new_ident = new_ident,
        old_ident = old_ident,
        cluster_rows = is_cluster,
        cluster_cols = is_cluster,
        ...
    )
}

#' @export
plot_dim_cell <- function(x,  group.by = "cell_subtype_formatted", ...) {
    Idents(x) <- x[[]][, group.by] %>% factor(., levels =  reorder_celltype(.)) -> x[[]][, group.by]
    plot_dim(x, ...) #+
        # scale_color_manual(na.translate = FALSE, values = cols)
}

#' @export
plot_heatmap2 <- function(x, markers, lines.width = NULL, ...) {
    DoHeatmap(
        x,
        features = markers,
        group.colors = palette_discrete(),
        slot = "data",
        angle = -45,
        hjust = 1,
        lines.width = lines.width,
        ...
    ) +
        scale_fill_gradientn(
            colors = brewer.pal(11, "Spectral"),
            na.value = "black"
        ) +
        theme(
            plot.margin = margin(t = 40),
            axis.text.y = element_text(size = 15))
}

#' @export
plot_dim_selected <- function(x, selected, ...) {
    plot_dim(
        x,
        cells.highlight =  selected,
        sizes.highlight = .5,
        cols = NULL,
        label = FALSE,
        ...
    )  +
        scale_color_manual(
            labels = c("Other", "Selected"),
            values = c("grey80", "red")
        )
}

#' @export
plot_cor_depth <- function(x, ...) {
    p <- DepthCor(x, n = n_dim, ...) +
        theme_custom() +
        ggtitle("Correlation between sequencing depth and components") +
        labs(subtitle = NULL)
    plot(p)
}

#' @export
plot_peak <- function(x, features, colors = palette_discrete(), show_range = FALSE, no_arrows = FALSE, extend = 5, ...) {
    DefaultAssay(x) <- "ATAC"
    ranges.show <- NULL

    if (!str_detect(features, "^chr")) {
        ranges.show <- range_from_gene(x, features)
        if (is.null(ranges.show))
            return(NULL)
        if (isTRUE(show_range)) {
            ranges.show <- StringToGRanges(ranges.show)
            ranges.show$color <- "orange"
        }
        features <- LookupGeneCoords(object = x, gene = features)
    } else {
        features <- Signac::StringToGRanges(features, sep = c("-", "-"))
    }

    if (is.null(features))
        return(NULL)

    extend <- round(GenomicRanges::width(features) / extend)

    cov_plot <- CoveragePlot(
        object = x,
        region = features,
        annotation = FALSE,
        peaks = FALSE,
        extend.upstream = extend,
        extend.downstream = extend,
        region.highlight = ranges.show,
        ...
    ) +
        scale_fill_discrete(type = colors)

    annot_plot <- AnnotationPlot(
        object = x,
        region = features,
        extend.upstream = extend,
        extend.downstream = extend
    )

    if (isTRUE(no_arrows)) {
        for (i in seq_along(annot_plot$layers)) {
            if (inherits(annot_plot$layers[[i]]$geom, "GeomSegment")) {
                annot_plot$layers[[i]]$geom_params$arrow <- NULL
            }
        }
    }

    for (i in seq_along(annot_plot$layers)) {
        if (inherits(annot_plot$layers[[i]]$geom, "GeomText") ||
            inherits(annot_plot$layers[[i]]$geom, "GeomTextRepel")) {
            annot_plot$layers[[i]]$aes_params$size <- 3
            annot_plot$layers[[i]]$aes_params$fontface <- "bold"
            annot_plot$layers[[i]]$aes_params$colour <- "red"
        }
    }

    # PeakPlot(
    #     object = x,
    #     region = features,
        # extend.upstream = extend,
        # extend.downstream = extend
    # ) %>%
        list(cov_plot, annot_plot) %>%
        CombineTracks(
            plotlist = .,
            heights = c(10, 2),
        )
}

#' @export
plot_mpeak <- function(x, features, group.by = Idents(x), ...) {
    Idents(x) <- group.by
    list.map(
        features,
        f(i, j, k) ~head(i, 12) %>%
        unique() %>%
        split(ceiling(seq_along(.)/4)) %>%
        list.map(
            list.map(., plot_peak(x, ., ...)) %>%
                theme_multiple(
                    ncol = 2,
                    nrow = 2,
                    title = k
                )
    )
    )
}

#' @export
plot_peak_split <- function(x, features, group.by = "Type", func = plot_mpeak, ...) {
    func_title <- function(p, k) {
        title <- ggdraw() +
        draw_label(
            k,
            fontface = "bold",
            color = "blue",
            x = 0.5,
            hjust = 0.5,
            size = 25
        )  +
        theme(plot.margin = margin(0, 0, 0, 7))
        plot_grid(title, p, ncol = 1, rel_heights = c(0.1, 1))
    }

    list.map(
        split(colnames(x), Idents(x)),
        f(i, j, k) ~ {
        func(x, features, group.by = group.by, cells = i, ...) %>%
            list.map(
                if (is.list(features)) {
                list.map(., f(p) ~ func_title(p, k))
                } else {
                    func_title(., k)
                }
            )
        }
    )
}
