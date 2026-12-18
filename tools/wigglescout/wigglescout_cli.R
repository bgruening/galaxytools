#!/usr/bin/env Rscript

suppressPackageStartupMessages({
    library(optparse)
    library(jsonlite)
    library(wigglescout)
    library(rtracklayer)
    library(GenomicRanges)
    library(ggplot2)
})

option_list <- list(
    make_option(c("-s", "--subcommand"), type = "character", help = "Subcommand to execute"),
    make_option(c("-c", "--config"), type = "character", help = "Path to JSON config file")
)
opt <- parse_args(OptionParser(option_list = option_list))

if (is.null(opt$subcommand) || is.null(opt$config)) {
    stop("Both --subcommand and --config are required.")
}

cfg <- jsonlite::fromJSON(opt$config, simplifyVector = FALSE)

`%||%` <- function(a, b) if (!is.null(a)) a else b

null_if_empty <- function(x) {
    if (is.null(x) || length(x) == 0) {
        return(NULL)
    }
    if (is.character(x) && length(x) == 1 && !nzchar(trimws(x))) {
        return(NULL)
    }
    x
}

parse_default_na <- function(x) {
    v <- null_if_empty(x)
    if (is.null(v)) {
        return(NA_real_)
    }
    as.numeric(v)
}

parse_num_or_null <- function(x) {
    v <- null_if_empty(x)
    if (is.null(v)) {
        return(NULL)
    }
    as.numeric(v)
}

parse_int_or_null <- function(x) {
    v <- null_if_empty(x)
    if (is.null(v)) {
        return(NULL)
    }
    as.integer(v)
}

parse_csv_or_null <- function(x) {
    v <- null_if_empty(x)
    if (is.null(v)) {
        return(NULL)
    }
    parts <- trimws(unlist(strsplit(as.character(v), ",")))
    parts <- parts[nzchar(parts)]
    if (length(parts) == 0) {
        return(NULL)
    }
    parts
}

import_loci_gr <- function(path) {
    lines <- readLines(path, n = 20, warn = FALSE)
    data_lines <- lines[!grepl("^(track|browser|#|$)", lines)]
    if (length(data_lines) > 0) {
        ncols <- length(strsplit(data_lines[1], "\t")[[1]])
        if (ncols == 10) {
            return(rtracklayer::import(
                path,
                format = "BED",
                extraCols = c(
                    signalValue = "numeric",
                    pValue = "numeric",
                    qValue = "numeric",
                    peak = "integer"
                )
            ))
        }
    }
    rtracklayer::import(path, format = "BED")
}

prepare_highlight_paths <- function(paths) {
    out <- character(length(paths))
    for (i in seq_along(paths)) {
        p <- paths[i]
        lines <- readLines(p, n = 20, warn = FALSE)
        data_lines <- lines[!grepl("^(track|browser|#|$)", lines)]
        if (length(data_lines) > 0) {
            ncols <- length(strsplit(data_lines[1], "\t")[[1]])
            if (ncols == 10) {
                # .convert_and_label_loci() in wigglescout calls rtracklayer::import(..., format = "BED")
                # which fails on 10-column narrowPeak files without extraCols; convert to BED6 tempfile.
                df <- read.table(p, sep = "\t", header = FALSE, comment.char = "#", stringsAsFactors = FALSE)
                tmp <- tempfile(fileext = ".bed")
                write.table(df[, 1:6], file = tmp, sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
                out[i] <- tmp
                next
            }
        }
        out[i] <- p
    }
    out
}

parse_selection <- function(sel_cfg) {
    if (is.null(sel_cfg) || is.null(sel_cfg$mode) || sel_cfg$mode == "none") {
        return(NULL)
    }
    if (sel_cfg$mode == "bed") {
        bed_path <- null_if_empty(sel_cfg$bed)
        if (is.null(bed_path)) {
            return(NULL)
        }
        return(import_loci_gr(bed_path))
    }
    if (sel_cfg$mode == "region") {
        reg_str <- null_if_empty(sel_cfg$region)
        if (is.null(reg_str)) {
            return(NULL)
        }
        regions <- trimws(unlist(strsplit(as.character(reg_str), "[,;\\s]+")))
        regions <- regions[nzchar(regions)]
        if (length(regions) == 0) {
            return(NULL)
        }
        return(GenomicRanges::GRanges(regions))
    }
    NULL
}

extract_bw_inputs <- function(bw_list) {
    if (length(bw_list) == 0) {
        stop("At least one bigWig input file is required.")
    }
    bwfiles <- vapply(bw_list, function(item) as.character(item$bw), character(1))
    bgs_raw <- lapply(bw_list, function(item) null_if_empty(item$bg))
    has_bg <- vapply(bgs_raw, function(x) !is.null(x), logical(1))
    if (any(has_bg) && !all(has_bg)) {
        stop("Either provide a background bigWig file for every input track, or for none.")
    }
    bg_bwfiles <- if (all(has_bg)) unlist(bgs_raw) else NULL

    labels_raw <- lapply(bw_list, function(item) null_if_empty(item$label))
    has_label <- vapply(labels_raw, function(x) !is.null(x), logical(1))
    labels <- vapply(seq_along(bw_list), function(i) {
        if (has_label[i]) {
            as.character(labels_raw[[i]])
        } else {
            as.character(null_if_empty(bw_list[[i]]$default_label) %||% basename(bwfiles[i]))
        }
    }, character(1))
    list(bwfiles = bwfiles, bg_bwfiles = bg_bwfiles, labels = labels)
}

extract_highlights <- function(hl_list) {
    if (is.null(hl_list) || length(hl_list) == 0) {
        return(list(highlight = NULL, highlight_label = NULL, highlight_colors = NULL))
    }
    paths <- prepare_highlight_paths(vapply(hl_list, function(h) as.character(h$bed), character(1)))
    labels_raw <- lapply(hl_list, function(h) null_if_empty(h$label))
    has_label <- vapply(labels_raw, function(x) !is.null(x), logical(1))
    hl_labels <- vapply(seq_along(hl_list), function(i) {
        if (has_label[i]) {
            as.character(labels_raw[[i]])
        } else {
            as.character(null_if_empty(hl_list[[i]]$default_label) %||% basename(paths[i]))
        }
    }, character(1))

    colors_raw <- lapply(hl_list, function(h) null_if_empty(h$color))
    has_color <- vapply(colors_raw, function(x) !is.null(x), logical(1))
    if (any(has_color) && !all(has_color)) {
        stop("Either specify a highlight color for every highlight BED file, or leave all blank for default colors.")
    }
    hl_colors <- if (all(has_color)) unlist(colors_raw) else NULL
    list(highlight = paths, highlight_label = hl_labels, highlight_colors = hl_colors)
}

write_tsv <- function(df, path) {
    write.table(df, file = path, sep = "\t", quote = FALSE, row.names = FALSE)
}

save_plot <- function(p, cfg) {
    ggplot2::ggsave(
        filename = cfg$output_plot,
        plot = p,
        device = cfg$output_format,
        width = as.numeric(cfg$width),
        height = as.numeric(cfg$height),
        dpi = as.integer(cfg$dpi),
        units = "in",
        limitsize = FALSE
    )
}

read_granges_tsv <- function(path) {
    df <- read.table(path, header = TRUE, sep = "\t", check.names = FALSE, stringsAsFactors = FALSE)
    req_cols <- c("seqnames", "start", "end")
    if (!all(req_cols %in% colnames(df))) {
        stop("Input tabular file must contain seqnames, start, and end columns (from wigglescout bw_bins or bw_loci).")
    }
    GenomicRanges::makeGRangesFromDataFrame(df, keep.extra.columns = TRUE)
}

# --- Subcommand Dispatch ---

if (opt$subcommand == "bw_coverage") {
    inp <- extract_bw_inputs(cfg$bw_inputs)
    default_na <- parse_default_na(cfg$default_na)
    if (cfg$coverage_mode == "global") {
        scores <- vapply(inp$bwfiles, function(bw) {
            bw_global_coverage(bw, default_na = default_na)
        }, numeric(1))
        df <- data.frame(sample = inp$labels, global_coverage = scores, stringsAsFactors = FALSE)
        write_tsv(df, cfg$output_table)
    } else if (cfg$coverage_mode == "chr") {
        dfs <- lapply(seq_along(inp$bwfiles), function(i) {
            d <- bw_chr_coverage(inp$bwfiles[i], default_na = default_na)
            d <- as.data.frame(d)
            d$sample <- inp$labels[i]
            d[, c("sample", setdiff(colnames(d), "sample")), drop = FALSE]
        })
        df <- do.call(rbind, dfs)
        write_tsv(df, cfg$output_table)
    } else {
        stop("Unknown coverage_mode: ", cfg$coverage_mode)
    }
} else if (opt$subcommand == "bw_bins") {
    inp <- extract_bw_inputs(cfg$bw_inputs)
    selection <- parse_selection(cfg$selection)
    default_na <- parse_default_na(cfg$default_na)
    gr <- bw_bins(
        bwfiles = inp$bwfiles,
        bg_bwfiles = inp$bg_bwfiles,
        labels = inp$labels,
        per_locus_stat = cfg$per_locus_stat,
        bin_size = as.integer(cfg$bin_size),
        genome = cfg$genome,
        selection = selection,
        norm_mode = cfg$norm_mode,
        remove_top = as.numeric(cfg$remove_top),
        default_na = default_na,
        scaling = cfg$scaling,
        canonical = isTRUE(cfg$canonical)
    )
    fraglen <- parse_int_or_null(cfg$fraglen)
    if (!is.null(fraglen)) {
        sample_cols <- colnames(GenomicRanges::mcols(gr))
        gr <- gr_coverage_to_read_counts(gr, mcol_names = sample_cols, fraglen = fraglen)
    }
    write_tsv(as.data.frame(gr), cfg$output_table)
} else if (opt$subcommand == "bw_loci") {
    inp <- extract_bw_inputs(cfg$bw_inputs)
    default_na <- parse_default_na(cfg$default_na)
    agg <- null_if_empty(cfg$aggregate_by)
    if (!is.null(agg) && agg == "none") {
        agg <- NULL
    }
    res <- bw_loci(
        bwfiles = inp$bwfiles,
        loci = cfg$loci,
        bg_bwfiles = inp$bg_bwfiles,
        labels = inp$labels,
        per_locus_stat = cfg$per_locus_stat,
        aggregate_by = agg,
        norm_mode = cfg$norm_mode,
        remove_top = as.numeric(cfg$remove_top),
        default_na = default_na,
        scaling = cfg$scaling
    )
    if (inherits(res, "GRanges")) {
        fraglen <- parse_int_or_null(cfg$fraglen)
        if (!is.null(fraglen)) {
            bed_cols <- c("name", "score", "thick", "itemRgb", "blocks", "signalValue", "pValue", "qValue", "peak")
            sample_cols <- setdiff(colnames(GenomicRanges::mcols(res)), bed_cols)
            res <- gr_coverage_to_read_counts(res, mcol_names = sample_cols, fraglen = fraglen)
        }
        write_tsv(as.data.frame(res), cfg$output_table)
    } else {
        df <- as.data.frame(res)
        if (!is.null(rownames(df)) && !identical(rownames(df), as.character(seq_len(nrow(df))))) {
            if (!("name" %in% colnames(df)) && !("category" %in% colnames(df))) {
                df <- cbind(name = rownames(df), df)
            }
        }
        write_tsv(df, cfg$output_table)
    }
} else if (opt$subcommand == "plot_scatter_density") {
    default_na <- parse_default_na(cfg$default_na)
    bg_x <- null_if_empty(cfg$bg_x)
    bg_y <- null_if_empty(cfg$bg_y)
    if (cfg$plot_type == "bins_scatter") {
        hl <- extract_highlights(cfg$highlights)
        selection <- parse_selection(cfg$selection)
        p <- plot_bw_bins_scatter(
            x = cfg$x,
            y = cfg$y,
            bg_x = bg_x,
            bg_y = bg_y,
            norm_mode_x = cfg$norm_mode_x,
            norm_mode_y = cfg$norm_mode_y,
            bin_size = as.integer(cfg$bin_size),
            genome = cfg$genome,
            highlight = hl$highlight,
            minoverlap = as.integer(cfg$minoverlap),
            highlight_label = hl$highlight_label,
            highlight_colors = hl$highlight_colors,
            remove_top = as.numeric(cfg$remove_top),
            verbose = isTRUE(cfg$verbose),
            selection = selection,
            default_na = default_na,
            scaling = cfg$scaling,
            canonical = isTRUE(cfg$canonical)
        )
    } else if (cfg$plot_type == "bins_density") {
        selection <- parse_selection(cfg$selection)
        hl_bed <- null_if_empty(cfg$highlight_bed)
        if (!is.null(hl_bed)) {
            hl_bed <- prepare_highlight_paths(hl_bed)
        }
        p <- plot_bw_bins_density(
            x = cfg$x,
            y = cfg$y,
            bg_x = bg_x,
            bg_y = bg_y,
            norm_mode_x = cfg$norm_mode_x,
            norm_mode_y = cfg$norm_mode_y,
            bin_size = as.integer(cfg$bin_size),
            genome = cfg$genome,
            plot_binwidth = as.numeric(cfg$plot_binwidth),
            highlight = hl_bed,
            remove_top = as.numeric(cfg$remove_top),
            verbose = isTRUE(cfg$verbose),
            selection = selection,
            default_na = default_na,
            scaling = cfg$scaling,
            canonical = isTRUE(cfg$canonical)
        )
    } else if (cfg$plot_type == "loci_scatter") {
        hl <- extract_highlights(cfg$highlights)
        p <- plot_bw_loci_scatter(
            x = cfg$x,
            y = cfg$y,
            loci = cfg$loci,
            bg_x = bg_x,
            bg_y = bg_y,
            norm_mode_x = cfg$norm_mode_x,
            norm_mode_y = cfg$norm_mode_y,
            highlight = hl$highlight,
            minoverlap = as.integer(cfg$minoverlap),
            highlight_label = hl$highlight_label,
            highlight_colors = hl$highlight_colors,
            remove_top = as.numeric(cfg$remove_top),
            verbose = isTRUE(cfg$verbose),
            default_na = default_na
        )
    } else {
        stop("Unknown plot_type: ", cfg$plot_type)
    }
    save_plot(p, cfg)
} else if (opt$subcommand == "plot_violin") {
    inp <- extract_bw_inputs(cfg$bw_inputs)
    selection <- parse_selection(cfg$selection)
    default_na <- parse_default_na(cfg$default_na)
    hl_bed <- null_if_empty(cfg$highlight_bed)
    hl_label <- null_if_empty(cfg$highlight_label)
    hl_colors <- parse_csv_or_null(cfg$highlight_colors)
    if (!is.null(hl_bed)) {
        hl_bed <- prepare_highlight_paths(hl_bed)
        if (!is.null(hl_colors) && length(hl_colors) == 1 && length(inp$bwfiles) > 1) {
            hl_colors <- rep(hl_colors, length(inp$bwfiles))
        }
    } else {
        hl_label <- NULL
        hl_colors <- NULL
    }
    p <- plot_bw_bins_violin(
        bwfiles = inp$bwfiles,
        bg_bwfiles = inp$bg_bwfiles,
        labels = inp$labels,
        bin_size = as.integer(cfg$bin_size),
        per_locus_stat = cfg$per_locus_stat,
        genome = cfg$genome,
        highlight = hl_bed,
        minoverlap = as.integer(cfg$minoverlap),
        norm_mode = cfg$norm_mode,
        highlight_label = hl_label,
        highlight_colors = hl_colors,
        remove_top = as.numeric(cfg$remove_top),
        verbose = isTRUE(cfg$verbose),
        selection = selection,
        default_na = default_na,
        scaling = cfg$scaling
    )
    save_plot(p, cfg)
} else if (opt$subcommand == "plot_summary_heatmap") {
    inp <- extract_bw_inputs(cfg$bw_inputs)
    default_na <- parse_default_na(cfg$default_na)
    p <- plot_bw_loci_summary_heatmap(
        bwfiles = inp$bwfiles,
        loci = cfg$loci,
        bg_bwfiles = inp$bg_bwfiles,
        labels = inp$labels,
        aggregate_by = cfg$aggregate_by,
        norm_mode = cfg$norm_mode,
        remove_top = as.numeric(cfg$remove_top),
        verbose = isTRUE(cfg$verbose),
        default_na = default_na,
        scaling = cfg$scaling
    )
    save_plot(p, cfg)
    if (isTRUE(cfg$export_data)) {
        res <- bw_loci(
            bwfiles = inp$bwfiles,
            loci = cfg$loci,
            bg_bwfiles = inp$bg_bwfiles,
            labels = inp$labels,
            aggregate_by = cfg$aggregate_by,
            norm_mode = cfg$norm_mode,
            remove_top = as.numeric(cfg$remove_top),
            default_na = default_na,
            scaling = cfg$scaling
        )
        df <- as.data.frame(res)
        if (!is.null(rownames(df)) && !identical(rownames(df), as.character(seq_len(nrow(df))))) {
            if (!("name" %in% colnames(df)) && !("category" %in% colnames(df))) {
                df <- cbind(name = rownames(df), df)
            }
        }
        write_tsv(df, cfg$output_data)
    }
} else if (opt$subcommand == "plot_profile") {
    default_na <- parse_default_na(cfg$default_na)
    middle <- parse_int_or_null(cfg$middle)
    colors <- parse_csv_or_null(cfg$colors)

    if (cfg$input_mode == "multi_bw") {
        inp <- extract_bw_inputs(cfg$bw_inputs)
        bwfiles <- inp$bwfiles
        bg_bwfiles <- inp$bg_bwfiles
        loci <- cfg$loci
        labels <- inp$labels
    } else if (cfg$input_mode == "multi_loci") {
        bwfiles <- cfg$bw_file
        bg_bwfiles <- null_if_empty(cfg$bg_bw_file)
        loci <- vapply(cfg$loci_inputs, function(x) as.character(x$bed), character(1))
        labels_raw <- lapply(cfg$loci_inputs, function(x) null_if_empty(x$label))
        has_label <- vapply(labels_raw, function(x) !is.null(x), logical(1))
        labels <- vapply(seq_along(cfg$loci_inputs), function(i) {
            if (has_label[i]) {
                as.character(labels_raw[[i]])
            } else {
                as.character(null_if_empty(cfg$loci_inputs[[i]]$default_label) %||% basename(loci[i]))
            }
        }, character(1))
    } else {
        stop("Unknown input_mode: ", cfg$input_mode)
    }

    p <- plot_bw_profile(
        bwfiles = bwfiles,
        loci = loci,
        bg_bwfiles = bg_bwfiles,
        mode = cfg$mode,
        bin_size = as.integer(cfg$bin_size),
        upstream = as.integer(cfg$upstream),
        downstream = as.integer(cfg$downstream),
        middle = middle,
        ignore_strand = isTRUE(cfg$ignore_strand),
        show_error = isTRUE(cfg$show_error),
        norm_mode = cfg$norm_mode,
        labels = labels,
        colors = colors,
        remove_top = as.numeric(cfg$remove_top),
        verbose = isTRUE(cfg$verbose),
        default_na = default_na,
        scaling = cfg$scaling
    )
    save_plot(p, cfg)

    if (isTRUE(cfg$export_data)) {
        if (length(loci) == 1) {
            prof <- bw_profile(
                bwfiles = bwfiles,
                bg_bwfiles = bg_bwfiles,
                loci = loci,
                labels = labels,
                mode = cfg$mode,
                bin_size = as.integer(cfg$bin_size),
                upstream = as.integer(cfg$upstream),
                downstream = as.integer(cfg$downstream),
                middle = middle,
                ignore_strand = isTRUE(cfg$ignore_strand),
                norm_mode = cfg$norm_mode,
                remove_top = as.numeric(cfg$remove_top),
                default_na = default_na,
                scaling = cfg$scaling
            )
        } else {
            profs <- lapply(seq_along(loci), function(i) {
                bw_profile(
                    bwfiles = bwfiles,
                    bg_bwfiles = bg_bwfiles,
                    loci = loci[i],
                    labels = labels[i],
                    mode = cfg$mode,
                    bin_size = as.integer(cfg$bin_size),
                    upstream = as.integer(cfg$upstream),
                    downstream = as.integer(cfg$downstream),
                    middle = middle,
                    ignore_strand = isTRUE(cfg$ignore_strand),
                    norm_mode = cfg$norm_mode,
                    remove_top = as.numeric(cfg$remove_top),
                    default_na = default_na,
                    scaling = cfg$scaling
                )
            })
            prof <- do.call(rbind, profs)
        }
        write_tsv(prof, cfg$output_data)
    }
} else if (opt$subcommand == "plot_heatmap") {
    default_na <- parse_default_na(cfg$default_na)
    middle <- parse_int_or_null(cfg$middle)
    zmin <- parse_num_or_null(cfg$zmin)
    zmax <- parse_num_or_null(cfg$zmax)
    bg_bw <- null_if_empty(cfg$bg_bw_file)
    max_rows <- as.integer(cfg$max_rows_allowed)

    if (is.null(bg_bw)) {
        p <- plot_bw_heatmap(
            bwfiles = cfg$bw_file,
            loci = cfg$loci,
            bg_bwfile = NULL,
            mode = cfg$mode,
            bin_size = as.integer(cfg$bin_size),
            upstream = as.integer(cfg$upstream),
            downstream = as.integer(cfg$downstream),
            middle = middle,
            ignore_strand = isTRUE(cfg$ignore_strand),
            norm_mode = cfg$norm_mode,
            cmap = cfg$cmap,
            zmin = zmin,
            zmax = zmax,
            max_rows_allowed = max_rows,
            verbose = isTRUE(cfg$verbose),
            default_na = default_na,
            scaling = cfg$scaling
        )
    } else {
        # Workaround for upstream wigglescout v0.21.2 bug where plot_bw_heatmap declares
        # `bg_bwfile` (singular) while bw_heatmap expects `bg_bwfiles` (plural), causing
        # background normalization to be silently dropped by plot_bw_heatmap().
        hm <- bw_heatmap(
            bwfiles = cfg$bw_file,
            bg_bwfiles = bg_bw,
            loci = cfg$loci,
            mode = cfg$mode,
            bin_size = as.integer(cfg$bin_size),
            upstream = as.integer(cfg$upstream),
            downstream = as.integer(cfg$downstream),
            middle = middle,
            ignore_strand = isTRUE(cfg$ignore_strand),
            norm_mode = cfg$norm_mode,
            default_na = default_na,
            scaling = cfg$scaling
        )
        mat <- hm[[1]]
        ord <- order(rowMeans(mat, na.rm = TRUE), decreasing = FALSE)
        mat <- mat[ord, , drop = FALSE]
        if (nrow(mat) > max_rows) {
            groups <- cut(seq_len(nrow(mat)), breaks = max_rows, labels = FALSE)
            mat <- apply(mat, 2, function(col) tapply(col, groups, mean, na.rm = TRUE))
        }
        vals <- as.numeric(mat)
        vals_fin <- vals[is.finite(vals)]
        if (is.null(zmin)) {
            zmin <- as.numeric(stats::quantile(vals_fin, 0.01, na.rm = TRUE))
        }
        if (is.null(zmax)) {
            zmax <- as.numeric(stats::quantile(vals_fin, 0.99, na.rm = TRUE))
        }
        if (is.finite(zmin) && is.finite(zmax) && zmin == zmax) {
            zmin <- min(vals_fin, na.rm = TRUE)
            zmax <- max(vals_fin, na.rm = TRUE)
        }
        mat_clamped <- pmin(pmax(mat, zmin), zmax)
        df_plot <- expand.grid(
            y = seq_len(nrow(mat_clamped)),
            x = seq_len(ncol(mat_clamped))
        )
        df_plot$value <- as.numeric(mat_clamped)
        p <- ggplot2::ggplot(df_plot, ggplot2::aes(x = .data$x, y = .data$y, fill = .data$value)) +
            ggplot2::geom_raster() +
            ggplot2::scale_fill_distiller(palette = cfg$cmap, direction = 1, limits = c(zmin, zmax)) +
            ggplot2::theme_minimal() +
            ggplot2::labs(x = "Bin", y = "Loci", fill = cfg$norm_mode)
        if (isTRUE(cfg$verbose)) {
            p <- p + ggplot2::labs(caption = paste0("mode=", cfg$mode, ", bin_size=", cfg$bin_size, ", norm=", cfg$norm_mode))
        }
    }
    save_plot(p, cfg)

    if (isTRUE(cfg$export_data)) {
        hm_out <- bw_heatmap(
            bwfiles = cfg$bw_file,
            bg_bwfiles = bg_bw,
            loci = cfg$loci,
            mode = cfg$mode,
            bin_size = as.integer(cfg$bin_size),
            upstream = as.integer(cfg$upstream),
            downstream = as.integer(cfg$downstream),
            middle = middle,
            ignore_strand = isTRUE(cfg$ignore_strand),
            norm_mode = cfg$norm_mode,
            default_na = default_na,
            scaling = cfg$scaling
        )
        df_mat <- as.data.frame(hm_out[[1]])
        colnames(df_mat) <- paste0("bin_", seq_len(ncol(df_mat)))
        write_tsv(df_mat, cfg$output_data)
    }
} else if (opt$subcommand == "plot_granges") {
    gr <- read_granges_tsv(cfg$input_table)
    avail_cols <- colnames(GenomicRanges::mcols(gr))
    selection <- parse_selection(cfg$selection)

    if (cfg$plot_type == "scatter") {
        if (!(cfg$x_col %in% avail_cols) || !(cfg$y_col %in% avail_cols)) {
            stop(
                "Requested columns not found. Available metadata columns: ",
                paste(avail_cols, collapse = ", ")
            )
        }
        hl <- extract_highlights(cfg$highlights)
        p <- plot_gr_scatter(
            gr = gr,
            x = cfg$x_col,
            y = cfg$y_col,
            highlight = hl$highlight,
            minoverlap = as.integer(cfg$minoverlap),
            highlight_label = hl$highlight_label,
            highlight_colors = hl$highlight_colors,
            remove_top = as.numeric(cfg$remove_top),
            verbose = isTRUE(cfg$verbose),
            selection = selection
        )
    } else if (cfg$plot_type == "density") {
        if (!(cfg$x_col %in% avail_cols) || !(cfg$y_col %in% avail_cols)) {
            stop(
                "Requested columns not found. Available metadata columns: ",
                paste(avail_cols, collapse = ", ")
            )
        }
        p <- plot_gr_density(
            gr = gr,
            x = cfg$x_col,
            y = cfg$y_col,
            plot_binwidth = as.numeric(cfg$plot_binwidth),
            remove_top = as.numeric(cfg$remove_top),
            verbose = isTRUE(cfg$verbose),
            selection = selection
        )
    } else if (cfg$plot_type == "violin") {
        cols <- parse_csv_or_null(cfg$columns)
        if (is.null(cols) || !all(cols %in% avail_cols)) {
            stop(
                "Requested columns not found. Available metadata columns: ",
                paste(avail_cols, collapse = ", ")
            )
        }
        hl_bed <- null_if_empty(cfg$highlight_bed)
        hl_label <- null_if_empty(cfg$highlight_label)
        hl_colors <- parse_csv_or_null(cfg$highlight_colors)
        if (!is.null(hl_bed)) {
            hl_bed <- prepare_highlight_paths(hl_bed)
            if (!is.null(hl_colors) && length(hl_colors) == 1 && length(cols) > 1) {
                hl_colors <- rep(hl_colors, length(cols))
            }
        } else {
            hl_label <- NULL
            hl_colors <- NULL
        }
        p <- plot_gr_violin(
            gr = gr,
            columns = cols,
            highlight = hl_bed,
            minoverlap = as.integer(cfg$minoverlap),
            highlight_label = hl_label,
            highlight_colors = hl_colors,
            remove_top = as.numeric(cfg$remove_top),
            verbose = isTRUE(cfg$verbose),
            selection = selection
        )
    } else {
        stop("Unknown plot_type: ", cfg$plot_type)
    }
    save_plot(p, cfg)
} else {
    stop("Unknown subcommand: ", opt$subcommand)
}
