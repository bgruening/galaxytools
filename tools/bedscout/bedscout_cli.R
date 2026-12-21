#!/usr/bin/env Rscript

suppressPackageStartupMessages({
    library(optparse)
    library(bedscout)
    library(rtracklayer)
    library(GenomicRanges)
    library(S4Vectors)
    library(purrr)
})

open_plot_device <- function(path, fmt, width = 8, height = 6) {
    if (fmt == "png") {
        png(filename = path, width = width, height = height, units = "in", res = 300)
    } else if (fmt == "pdf") {
        pdf(file = path, width = width, height = height)
    } else if (fmt == "svg") {
        svg(filename = path, width = width, height = height)
    } else {
        stop(paste("Unsupported plot format:", fmt))
    }
}

read_tsv_manifest <- function(path, expected_cols = NULL) {
    df <- read.delim(
        path,
        header = FALSE,
        sep = "\t",
        stringsAsFactors = FALSE,
        colClasses = "character",
        comment.char = "",
        quote = ""
    )
    if (!is.null(expected_cols) && ncol(df) < expected_cols) {
        stop(paste("Manifest", path, "must have at least", expected_cols, "columns"))
    }
    df
}

run_annotate <- function(args) {
    option_list <- list(
        make_option("--query", type = "character", default = NULL, help = "Query BED path"),
        make_option("--features", type = "character", default = NULL, help = "Feature BED path"),
        make_option("--mode", type = "character", default = "impute", help = "impute|overlapping|nearby|nearest"),
        make_option("--name-field", type = "character", default = "name", dest = "name_field", help = "Feature metadata column"),
        make_option("--minoverlap", type = "integer", default = 1L, help = "Minimum overlap in bp"),
        make_option("--distance-cutoff", type = "integer", default = 2500L, dest = "distance_cutoff", help = "Distance cutoff for nearby mode"),
        make_option("--ignore-strand", action = "store_true", default = TRUE, dest = "ignore_strand", help = "Ignore strand"),
        make_option("--no-ignore-strand", action = "store_false", dest = "ignore_strand", help = "Respect strand"),
        make_option("--with-ties", action = "store_true", default = TRUE, dest = "with_ties", help = "Keep ties in impute mode"),
        make_option("--no-with-ties", action = "store_false", dest = "with_ties", help = "Break ties in impute mode"),
        make_option("--out-tabular", type = "character", default = NULL, dest = "out_tabular", help = "Output tabular path"),
        make_option("--out-bed", type = "character", default = NULL, dest = "out_bed", help = "Optional output BED path")
    )
    opt <- parse_args(OptionParser(option_list = option_list), args = args)

    if (is.null(opt$query) || is.null(opt$features) || is.null(opt$out_tabular)) {
        stop("--query, --features, and --out-tabular are required")
    }

    query_gr <- rtracklayer::import(opt$query, format = "BED")
    feat_gr <- rtracklayer::import(opt$features, format = "BED")

    if (!(opt$name_field %in% names(S4Vectors::mcols(feat_gr)))) {
        stop(paste0(
            "Column '", opt$name_field, "' not found in feature BED metadata. Available columns: ",
            paste(names(S4Vectors::mcols(feat_gr)), collapse = ", ")
        ))
    }

    res <- switch(opt$mode,
        impute = bedscout::impute_feature(
            query_gr,
            feat_gr,
            name_field = opt$name_field,
            minoverlap = opt$minoverlap,
            ignore.strand = opt$ignore_strand,
            with_ties = opt$with_ties
        ),
        overlapping = bedscout::annotate_overlapping_features(
            query_gr,
            feat_gr,
            name_field = opt$name_field,
            minoverlap = opt$minoverlap,
            ignore.strand = opt$ignore_strand
        ),
        nearby = bedscout::annotate_nearby_features(
            query_gr,
            feat_gr,
            name_field = opt$name_field,
            distance_cutoff = opt$distance_cutoff,
            ignore.strand = opt$ignore_strand
        ),
        nearest = bedscout::annotate_nearest_features(
            query_gr,
            feat_gr,
            name_field = opt$name_field,
            ignore.strand = opt$ignore_strand
        ),
        stop(paste("Unknown annotate mode:", opt$mode))
    )

    res_df <- as.data.frame(res)
    write.table(res_df, file = opt$out_tabular, sep = "\t", quote = FALSE, row.names = FALSE)

    if (!is.null(opt$out_bed) && nzchar(opt$out_bed)) {
        bed_gr <- res
        if ("annotation" %in% names(S4Vectors::mcols(bed_gr))) {
            bed_gr$name <- ifelse(is.na(bed_gr$annotation), ".", as.character(bed_gr$annotation))
        }
        rtracklayer::export(bed_gr, con = opt$out_bed, format = "BED")
    }
}

build_grlist_from_manifest <- function(manifest_sub) {
    if (nrow(manifest_sub) == 0) {
        stop("Empty BED set in manifest")
    }
    if (nrow(manifest_sub) == 1 && manifest_sub$V2[1] == "split_bed") {
        return(bedscout::import_named_bed_into_list(manifest_sub$V3[1]))
    }
    grs <- lapply(manifest_sub$V3, function(p) rtracklayer::import(p, format = "BED"))
    lbls <- make.unique(manifest_sub$V4)
    names(grs) <- lbls
    grs
}

run_score <- function(args) {
    option_list <- list(
        make_option("--analysis", type = "character", default = "pairwise", help = "pairwise|combinations"),
        make_option("--manifest", type = "character", default = NULL, help = "TSV manifest (set_role, source_type, path, label)"),
        make_option("--metric", type = "character", default = "fc_enrichment", help = "fc_enrichment|jaccard_index|total_bp_overlap|loci_overlap"),
        make_option("--genome-size", type = "double", default = NULL, dest = "genome_size", help = "Genome size for fc_enrichment"),
        make_option("--minoverlap", type = "integer", default = 1L, help = "Minimum overlap for loci_overlap"),
        make_option("--ignore-strand", action = "store_true", default = TRUE, dest = "ignore_strand", help = "Ignore strand"),
        make_option("--no-ignore-strand", action = "store_false", dest = "ignore_strand", help = "Respect strand"),
        make_option("--out-table", type = "character", default = NULL, dest = "out_table", help = "Output tabular path"),
        make_option("--out-plot", type = "character", default = NULL, dest = "out_plot", help = "Optional output plot path"),
        make_option("--plot-format", type = "character", default = "none", dest = "plot_format", help = "png|pdf|svg|none")
    )
    opt <- parse_args(OptionParser(option_list = option_list), args = args)

    if (is.null(opt$manifest) || is.null(opt$out_table)) {
        stop("--manifest and --out-table are required")
    }

    manifest <- read_tsv_manifest(opt$manifest, expected_cols = 4)
    grlist1 <- build_grlist_from_manifest(manifest[manifest$V1 == "set1", , drop = FALSE])

    if (opt$analysis == "pairwise") {
        grlist2 <- build_grlist_from_manifest(manifest[manifest$V1 == "set2", , drop = FALSE])
    } else if (opt$analysis == "combinations") {
        if (length(grlist1) < 2) {
            stop("Combinations analysis requires at least 2 BED sets")
        }
    } else {
        stop(paste("Unknown analysis type:", opt$analysis))
    }

    if (opt$metric == "fc_enrichment") {
        if (is.null(opt$genome_size) || is.na(opt$genome_size) || opt$genome_size <= 0) {
            stop("--genome-size must be a positive number for fc_enrichment")
        }
        score_func <- purrr::partial(bedscout::fc_enrichment, genome_size = opt$genome_size, ignore.strand = opt$ignore_strand)
        scores_df <- if (opt$analysis == "pairwise") {
            bedscout::pairwise_enrichment(grlist1, grlist2, genome_size = opt$genome_size, ignore.strand = opt$ignore_strand)
        } else {
            bedscout::combinations_enrichment(grlist1, genome_size = opt$genome_size, ignore.strand = opt$ignore_strand)
        }
    } else {
        score_func <- switch(opt$metric,
            jaccard_index = purrr::partial(bedscout::jaccard_index, ignore.strand = opt$ignore_strand),
            total_bp_overlap = purrr::partial(bedscout::total_bp_overlap, ignore.strand = opt$ignore_strand),
            loci_overlap = purrr::partial(bedscout::loci_overlap, ignore.strand = opt$ignore_strand, minoverlap = opt$minoverlap),
            stop(paste("Unknown scoring metric:", opt$metric))
        )
        scores_df <- if (opt$analysis == "pairwise") {
            bedscout::pairwise_score(grlist1, grlist2, score_func = score_func)
        } else {
            bedscout::combinations_score(grlist1, score_func = score_func)
        }
    }

    write.table(scores_df, file = opt$out_table, sep = "\t", quote = FALSE, row.names = FALSE)

    if (!is.null(opt$out_plot) && nzchar(opt$out_plot) && opt$plot_format != "none") {
        p <- if (opt$analysis == "pairwise") {
            bedscout::plot_pairwise_score(grlist1, grlist2, score_func = score_func)
        } else {
            bedscout::plot_combinations_score(grlist1, score_func = score_func)
        }
        open_plot_device(opt$out_plot, opt$plot_format)
        print(p)
        dev.off()
    }
}

run_consensus <- function(args) {
    option_list <- list(
        make_option("--mode", type = "character", default = "consensus", help = "consensus|universe"),
        make_option("--manifest", type = "character", default = NULL, help = "TSV manifest"),
        make_option("--min-consensus", type = "integer", default = 1L, dest = "min_consensus", help = "Minimum consensus count"),
        make_option("--resize", type = "integer", default = NULL, help = "Resize width for consensus mode"),
        make_option("--resize-pre", type = "integer", default = NULL, dest = "resize_pre", help = "Resize pre width for universe mode"),
        make_option("--resize-post", type = "integer", default = NULL, dest = "resize_post", help = "Resize post width for universe mode"),
        make_option("--anchor", type = "character", default = "center", help = "center|start|end"),
        make_option("--out-bed", type = "character", default = NULL, dest = "out_bed", help = "Output BED path"),
        make_option("--out-tabular", type = "character", default = NULL, dest = "out_tabular", help = "Optional output tabular path")
    )
    opt <- parse_args(OptionParser(option_list = option_list), args = args)

    if (is.null(opt$manifest) || is.null(opt$out_bed)) {
        stop("--manifest and --out-bed are required")
    }

    if (opt$mode == "consensus") {
        manifest <- read_tsv_manifest(opt$manifest, expected_cols = 1)
        grlist <- lapply(manifest$V1, function(p) rtracklayer::import(p, format = "BED"))
        resize_val <- if (!is.null(opt$resize) && !is.na(opt$resize) && opt$resize > 0) opt$resize else NULL
        res <- bedscout::loci_consensus(
            grlist,
            min_consensus = opt$min_consensus,
            resize = resize_val,
            anchor = opt$anchor
        )
    } else if (opt$mode == "universe") {
        manifest <- read_tsv_manifest(opt$manifest, expected_cols = 2)
        cond_factor <- factor(manifest$V1, levels = unique(manifest$V1))
        grouped_paths <- split(manifest$V2, cond_factor)
        # Import explicitly with format = "BED" because Galaxy datasets use .dat extensions
        grouped_grs <- lapply(grouped_paths, function(paths) {
            lapply(paths, function(p) rtracklayer::import(p, format = "BED"))
        })
        resize_pre <- if (!is.null(opt$resize_pre) && !is.na(opt$resize_pre) && opt$resize_pre > 0) opt$resize_pre else NULL
        resize_post <- if (!is.null(opt$resize_post) && !is.na(opt$resize_post) && opt$resize_post > 0) opt$resize_post else NULL
        res <- bedscout::gr_universe(
            grouped_grs,
            min_consensus = opt$min_consensus,
            resize_pre = resize_pre,
            resize_post = resize_post,
            anchor = opt$anchor
        )
    } else {
        stop(paste("Unknown consensus mode:", opt$mode))
    }

    bed_gr <- res
    if ("source" %in% names(S4Vectors::mcols(bed_gr))) {
        bed_gr$name <- as.character(bed_gr$source)
    }
    rtracklayer::export(bed_gr, con = opt$out_bed, format = "BED")

    if (!is.null(opt$out_tabular) && nzchar(opt$out_tabular)) {
        write.table(as.data.frame(res), file = opt$out_tabular, sep = "\t", quote = FALSE, row.names = FALSE)
    }
}

run_euler <- function(args) {
    option_list <- list(
        make_option("--manifest", type = "character", default = NULL, help = "TSV manifest (path, set_name)"),
        make_option("--shape", type = "character", default = "circle", help = "circle|ellipse"),
        make_option("--ignore-strand", action = "store_true", default = TRUE, dest = "ignore_strand", help = "Ignore strand"),
        make_option("--no-ignore-strand", action = "store_false", dest = "ignore_strand", help = "Respect strand"),
        make_option("--out-table", type = "character", default = NULL, dest = "out_table", help = "Output tabular path"),
        make_option("--out-plot", type = "character", default = NULL, dest = "out_plot", help = "Optional output plot path"),
        make_option("--plot-format", type = "character", default = "none", dest = "plot_format", help = "png|pdf|svg|none"),
        make_option("--out-intersect-bed", type = "character", default = NULL, dest = "out_intersect_bed", help = "Optional shared intersection BED path")
    )
    opt <- parse_args(OptionParser(option_list = option_list), args = args)

    if (is.null(opt$manifest) || is.null(opt$out_table)) {
        stop("--manifest and --out-table are required")
    }

    manifest <- read_tsv_manifest(opt$manifest, expected_cols = 2)
    if (nrow(manifest) < 2 || nrow(manifest) > 5) {
        stop("Euler analysis supports between 2 and 5 BED sets")
    }

    grlist <- lapply(manifest$V1, function(p) rtracklayer::import(p, format = "BED"))
    set_names <- make.unique(manifest$V2)

    v_int <- bedscout::calculate_venn_intersections(
        grlist,
        names = set_names,
        ignore.strand = opt$ignore_strand
    )
    counts_df <- data.frame(
        set_combination = names(v_int),
        size = as.integer(v_int),
        stringsAsFactors = FALSE
    )
    write.table(counts_df, file = opt$out_table, sep = "\t", quote = FALSE, row.names = FALSE)

    if (!is.null(opt$out_plot) && nzchar(opt$out_plot) && opt$plot_format != "none") {
        p <- bedscout::plot_euler(
            grlist,
            names = set_names,
            ignore.strand = opt$ignore_strand,
            shape = opt$shape
        )
        open_plot_device(opt$out_plot, opt$plot_format)
        print(p)
        dev.off()
    }

    if (!is.null(opt$out_intersect_bed) && nzchar(opt$out_intersect_bed)) {
        inter_gr <- bedscout::grlist_intersect(grlist, ignore.strand = opt$ignore_strand)
        rtracklayer::export(inter_gr, con = opt$out_intersect_bed, format = "BED")
    }
}

all_args <- commandArgs(trailingOnly = TRUE)
if (length(all_args) < 1) {
    stop("Usage: bedscout_cli.R <annotate|score|consensus|euler> [options]")
}

subcmd <- all_args[1]
subargs <- all_args[-1]

switch(subcmd,
    annotate = run_annotate(subargs),
    score = run_score(subargs),
    consensus = run_consensus(subargs),
    euler = run_euler(subargs),
    stop(paste("Unknown subcommand:", subcmd))
)
