#' @title Plot Chemical Enrichment Results
#'
#' @description
#' Visualizes the output of \code{\link{enrichment_CTD}}. The function
#' auto-detects the enrichment method from the input class and column
#' structure:
#' \itemize{
#'   \item \strong{ORA} / \strong{GSEA} (data frame with \code{Count} or
#'     \code{NES}): bar or dot plot of fold enrichment.
#'   \item \strong{CAMERA} (data frame with \code{Direction} and \code{NGenes}):
#'     bar or dot plot of \eqn{-\log_{10}(\mathrm{padj})}, colored by
#'     direction of enrichment.
#'   \item \strong{GSVA} (numeric matrix \code{chemicals x samples}, or a
#'     \code{\link[SummarizedExperiment]{SummarizedExperiment}} wrapping
#'     one): heatmap of per-sample enrichment scores for the top-N chemicals
#'     selected by score variance across samples.
#' }
#'
#' @param results A data frame, a numeric matrix, or a
#'   \code{\link[SummarizedExperiment]{SummarizedExperiment}} returned by
#'   \code{\link{enrichment_CTD}}.
#' @param type Character. Plot type for tabular results:
#'   \code{"bar"} (default) or \code{"dot"}. Ignored for GSVA score input.
#' @param n Integer. Number of top chemicals to display (default 20).
#'   Selection criterion: ascending \code{padj} for tabular results, descending
#'   score variance across samples for GSVA matrices.
#' @param title Character. Plot title. If \code{NULL} (default), a title is
#'   generated automatically based on the detected method.
#' @param max_label_chars Integer or \code{NULL}. Longest chemical name
#'   shown on the axis, in characters. A longer name is cut and closed
#'   with three dots, which count towards the limit, so the smallest
#'   value accepted is 4. \code{NULL} (default) shows every name in full.
#'   Only the axis labels change: the chemicals plotted, their order and
#'   their values stay the same. Systematic CTD names run to seventy
#'   characters and can take most of the width of the plot.
#'
#' @return A \code{ggplot2} object.
#'
#' @examples
#' # Examples write to a temporary cache, so running them cannot
#' # disturb CTD data you have already imported. Set the same option
#' # yourself to keep an analysis isolated from your main cache.
#' options(ctdR.cache = tempfile())
#'
#' sample_file <- system.file(
#'     "extdata", "CTD_chem_gene_ixns_sample.csv",
#'     package = "ctdR"
#' )
#' import_CTD(sample_file)
#'
#' # ORA / GSEA
#' genes <- data.frame(
#'     EntrezID = c("7124", "3569", "7157", "672", "1956"),
#'     pvalue = c(0.001, 0.003, 0.01, 0.02, 0.05)
#' )
#' ora_results <- enrichment_CTD(genes, method = "ORA")
#' plot_CTD(ora_results, type = "bar")
#' plot_CTD(ora_results, type = "dot")
#'
#' # Long chemical names can be cut on the axis
#' plot_CTD(ora_results, type = "bar", max_label_chars = 12)
#'
#' # GSVA scores: the heatmap accepts either the score matrix or the
#' # SummarizedExperiment that enrichment_CTD() returns for an SE input.
#' se <- readRDS(system.file(
#'     "extdata", "GSE311566_subset.rds", package = "ctdR"
#' ))
#' gsva_scores <- enrichment_CTD(se, method = "GSVA")
#' plot_CTD(gsva_scores)
#'
#' @importFrom ggplot2 ggplot aes geom_bar geom_point geom_tile coord_flip
#' @importFrom ggplot2 scale_color_gradient scale_color_gradient2
#' @importFrom ggplot2 scale_fill_gradient scale_fill_gradient2
#' @importFrom ggplot2 scale_size_continuous scale_fill_manual
#' @importFrom ggplot2 labs theme_minimal theme element_text element_blank
#' @importFrom ggplot2 scale_x_discrete scale_y_discrete waiver
#' @importFrom stats reorder var
#' @export
plot_CTD <- function(results, type = "bar", n = 20, title = NULL,
                     max_label_chars = NULL) {
    .check_max_label_chars(max_label_chars)
    ## GSVA returns the container it was given, so the scores may arrive
    ## wrapped in a SummarizedExperiment; the heatmap only needs the assay.
    if (.is_se(results)) {
        results <- as.matrix(SummarizedExperiment::assay(results))
    }
    if (is.matrix(results) && is.numeric(results)) {
        return(.plot_gsva_heatmap(results, n = n, title = title,
            max_label_chars = max_label_chars))
    }

    if (!is.data.frame(results) || nrow(results) == 0) {
        stop("'results' must be a non-empty data frame, numeric matrix, ",
            "or SummarizedExperiment from enrichment_CTD().",
            call. = FALSE)
    }

    type <- match.arg(type, c("bar", "dot"))

    is_camera <- all(c("Direction", "GeneSetSize") %in% colnames(results)) &&
        !("Count" %in% colnames(results))
    is_ora <- "Count" %in% colnames(results)

    if (is_camera) {
        return(.plot_camera(results, type = type, n = n, title = title,
            max_label_chars = max_label_chars))
    }

    count_col <- if (is_ora) "Count" else "GeneSetSize"
    # Each method is plotted on its own measure of effect. ORA has a fold
    # enrichment, an observed-over-expected ratio. GSEA does not, and the
    # quantity it does have is the normalized enrichment score, which
    # fgsea computes and which is what the field compares between gene
    # sets. Plotting one on the other's axis would put two different
    # things under the same label.
    effect_col <- if (is_ora) "FoldEnrichment" else "NormalizedEnrichmentScore"
    effect_lab <- if (is_ora) "Fold Enrichment" else
        "Normalized Enrichment Score (NES)"
    if (!effect_col %in% colnames(results))
        stop("Column '", effect_col, "' is missing from 'results'. ",
            "plot_CTD() needs it to draw the effect size for this method.",
            call. = FALSE)

    results <- results[order(results$PValueAdjusted), ]
    results <- utils::head(results, n)

    plot_df <- data.frame(
        ChemicalName = results$ChemicalName,
        effect = results[[effect_col]],
        padj = results$PValueAdjusted,
        Count = results[[count_col]],
        stringsAsFactors = FALSE
    )

    axis_labels <- .chemical_axis_labels(plot_df$ChemicalName,
        max_label_chars)
    method_label <- if (is_ora) "ORA" else "GSEA"
    if (is.null(title)) {
        title <- paste("Top", nrow(plot_df),
            "Enriched Chemicals (", method_label, ")")
    }

    if (type == "bar") {
        p <- ggplot2::ggplot(
            plot_df,
            ggplot2::aes(
                x = reorder(ChemicalName, effect),
                y = effect,
                fill = padj
            )
        ) +
            ggplot2::geom_bar(stat = "identity") +
            ggplot2::coord_flip() +
            ggplot2::scale_x_discrete(labels = axis_labels) +
            ggplot2::scale_fill_gradient(low = "#D73027", high = "#4575B4",
                name = "Adjusted\np-value") +
            ggplot2::labs(
                x = NULL, y = effect_lab, title = title
            ) +
            ggplot2::theme_minimal() +
            ggplot2::theme(
                axis.text.y = ggplot2::element_text(size = 10),
                plot.title = ggplot2::element_text(hjust = 0.5)
            )
    } else {
        p <- ggplot2::ggplot(
            plot_df,
            ggplot2::aes(
                x = effect,
                y = reorder(ChemicalName, effect),
                color = padj,
                size = Count
            )
        ) +
            ggplot2::geom_point() +
            ggplot2::scale_y_discrete(labels = axis_labels) +
            ggplot2::scale_color_gradient(low = "#D73027", high = "#4575B4",
                name = "Adjusted\np-value") +
            ggplot2::scale_size_continuous(
                name = if (is_ora) "Gene Count" else "Gene Set Size"
            ) +
            ggplot2::labs(
                x = effect_lab, y = NULL, title = title
            ) +
            ggplot2::theme_minimal() +
            ggplot2::theme(
                axis.text.y = ggplot2::element_text(size = 10),
                plot.title = ggplot2::element_text(hjust = 0.5)
            )
    }
    p
}

#' Plot CAMERA enrichment results
#' @param results Data frame of CAMERA results, as returned by
#'   \code{\link{enrichment_CTD}} with \code{method = "CAMERA"}.
#' @param type Character. Plot shape: \code{"bar"}, \code{"dot"} or
#'   \code{"lollipop"}.
#' @param n Integer. Number of top chemicals to show, taken after
#'   sorting by \code{PValueAdjusted} ascending.
#' @param title Character. Plot title.
#' @param max_label_chars Integer or \code{NULL}. Longest chemical name
#'   shown on the axis, in characters, the closing three dots included;
#'   \code{NULL} shows every name in full.
#' @return A \code{ggplot} object.
#' @keywords internal
.plot_camera <- function(results, type, n, title, max_label_chars = NULL) {
    results <- results[order(results$PValueAdjusted), ]
    results <- utils::head(results, n)

    plot_df <- data.frame(
        ChemicalName = results$ChemicalName,
        negLog10padj = -log10(
            pmax(results$PValueAdjusted, .Machine$double.eps)
        ),
        NGenes = results$GeneSetSize,
        Direction = factor(results$Direction, levels = c("Up", "Down")),
        stringsAsFactors = FALSE
    )

    if (is.null(title)) {
        title <- paste("Top", nrow(plot_df),
            "Enriched Chemicals ( CAMERA )")
    }

    dir_colors <- c(Up = "#D73027", Down = "#4575B4")
    axis_labels <- .chemical_axis_labels(plot_df$ChemicalName,
        max_label_chars)

    if (type == "bar") {
        p <- ggplot2::ggplot(
            plot_df,
            ggplot2::aes(
                x = reorder(ChemicalName, negLog10padj),
                y = negLog10padj,
                fill = Direction
            )
        ) +
            ggplot2::geom_bar(stat = "identity") +
            ggplot2::coord_flip() +
            ggplot2::scale_x_discrete(labels = axis_labels) +
            ggplot2::scale_fill_manual(values = dir_colors,
                name = "Direction") +
            ggplot2::labs(
                x = NULL,
                y = expression(-log[10] * "(adjusted p-value)"),
                title = title
            ) +
            ggplot2::theme_minimal() +
            ggplot2::theme(
                axis.text.y = ggplot2::element_text(size = 10),
                plot.title = ggplot2::element_text(hjust = 0.5)
            )
    } else {
        p <- ggplot2::ggplot(
            plot_df,
            ggplot2::aes(
                x = negLog10padj,
                y = reorder(ChemicalName, negLog10padj),
                color = Direction,
                size = NGenes
            )
        ) +
            ggplot2::geom_point() +
            ggplot2::scale_y_discrete(labels = axis_labels) +
            ggplot2::scale_color_manual(values = dir_colors,
                name = "Direction") +
            ggplot2::scale_size_continuous(name = "Gene Set Size") +
            ggplot2::labs(
                x = expression(-log[10] * "(adjusted p-value)"),
                y = NULL,
                title = title
            ) +
            ggplot2::theme_minimal() +
            ggplot2::theme(
                axis.text.y = ggplot2::element_text(size = 10),
                plot.title = ggplot2::element_text(hjust = 0.5)
            )
    }
    p
}

#' Plot GSVA scores as a sample x chemical heatmap
#' @param scores Numeric matrix of GSVA scores with chemicals in rows
#'   and samples in columns.
#' @param n Integer. Number of chemicals to show, taken by decreasing
#'   score variance across samples.
#' @param title Character. Plot title.
#' @param max_label_chars Integer or \code{NULL}. Longest chemical name
#'   shown on the axis, in characters, the closing three dots included;
#'   \code{NULL} shows every name in full.
#' @return A \code{ggplot} object.
#' @keywords internal
.plot_gsva_heatmap <- function(scores, n, title, max_label_chars = NULL) {
    if (nrow(scores) == 0L || ncol(scores) == 0L) {
        stop("'results' is an empty matrix; nothing to plot.",
            call. = FALSE)
    }
    vars <- apply(scores, 1, stats::var)
    keep <- order(vars, decreasing = TRUE)[seq_len(min(n, nrow(scores)))]
    mat <- scores[keep, , drop = FALSE]

    long <- data.frame(
        Chemical = factor(rep(rownames(mat), ncol(mat)),
            levels = rev(rownames(mat))),
        Sample = factor(rep(colnames(mat), each = nrow(mat)),
            levels = colnames(mat)),
        Score = as.numeric(mat),
        stringsAsFactors = FALSE
    )

    if (is.null(title)) {
        title <- paste("GSVA Scores (top",
            nrow(mat), "chemicals by variance )")
    }

    p <- ggplot2::ggplot(
        long,
        ggplot2::aes(x = Sample, y = Chemical, fill = Score)
    ) +
        ggplot2::geom_tile() +
        ggplot2::scale_y_discrete(
            labels = .chemical_axis_labels(rownames(mat), max_label_chars)
        ) +
        ggplot2::scale_fill_gradient2(
            low = "#4575B4", mid = "white", high = "#D73027",
            midpoint = 0, name = "GSVA\nscore"
        ) +
        ggplot2::labs(x = NULL, y = NULL, title = title) +
        ggplot2::theme_minimal() +
        ggplot2::theme(
            axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),
            axis.text.y = ggplot2::element_text(size = 9),
            plot.title = ggplot2::element_text(hjust = 0.5),
            panel.grid = ggplot2::element_blank()
        )
    p
}

#' Check the label length limit of plot_CTD()
#'
#' The limit is checked once, before any plot is built, so that a wrong
#' value fails with a message about the argument rather than with an
#' error raised inside ggplot2 when the plot is drawn.
#'
#' @param max_label_chars Value passed by the user: \code{NULL} for no
#'   limit, or a single whole number of at least 4 (one character of the
#'   name plus the three closing dots).
#' @return \code{NULL}, invisibly. Stops if the value is not valid.
#' @keywords internal
.check_max_label_chars <- function(max_label_chars) {
    if (is.null(max_label_chars)) return(invisible(NULL))
    is_valid <- is.numeric(max_label_chars) && length(max_label_chars) == 1L &&
        !is.na(max_label_chars) && max_label_chars >= 4 &&
        max_label_chars == round(max_label_chars)
    if (!is_valid)
        stop("'max_label_chars' must be NULL or a single whole number ",
            "of at least 4.", call. = FALSE)
    invisible(NULL)
}

#' Cut chemical names that are longer than a limit
#'
#' Chemical names in CTD include systematic names of seventy characters.
#' On an axis they take the width the plot needs, so the plotting
#' functions can show a shortened form of them.
#'
#' @param chemical_names Character vector of chemical names.
#' @param max_label_chars Integer. Longest name returned, in characters,
#'   the closing three dots included.
#' @return The names, those longer than the limit cut and closed with
#'   three dots.
#' @keywords internal
.shorten_chemical_names <- function(chemical_names, max_label_chars) {
    chemical_names <- as.character(chemical_names)
    is_too_long <- !is.na(chemical_names) &
        nchar(chemical_names) > max_label_chars
    chemical_names[is_too_long] <- paste0(
        trimws(substr(chemical_names[is_too_long], 1L, max_label_chars - 3L)),
        "...")
    chemical_names
}

#' Labels for the chemical axis of a plot
#'
#' Every plot of plot_CTD() has one discrete axis that lists chemicals.
#' This gives the \code{labels} argument of that axis, so the choice
#' between full and shortened names is made in one place. Names are cut
#' on the axis only: the data behind the plot keep the full names, which
#' is why two chemicals whose names start alike stay on separate rows.
#'
#' @param chemical_names Character vector of the names the plot shows,
#'   used to warn when the limit makes two of them look the same.
#' @param max_label_chars Integer or \code{NULL}. Longest name shown, in
#'   characters, the closing three dots included; \code{NULL} keeps the
#'   names as they are.
#' @return \code{ggplot2::waiver()} when there is no limit, which is the
#'   default of a discrete scale; otherwise a function that shortens the
#'   axis labels it receives.
#' @keywords internal
.chemical_axis_labels <- function(chemical_names, max_label_chars) {
    if (is.null(max_label_chars)) return(ggplot2::waiver())
    full_names <- unique(as.character(chemical_names))
    shortened_names <- .shorten_chemical_names(full_names, max_label_chars)
    if (anyDuplicated(shortened_names))
        warning("With max_label_chars = ", max_label_chars, ", ",
            "some chemicals share the same axis label. They are still ",
            "plotted on separate rows; raise the limit to tell them apart.",
            call. = FALSE)
    function(axis_breaks) .shorten_chemical_names(axis_breaks, max_label_chars)
}
