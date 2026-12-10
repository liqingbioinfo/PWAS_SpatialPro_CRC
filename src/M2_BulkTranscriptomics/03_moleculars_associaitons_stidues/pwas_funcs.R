# =============================================================================
# pwas_funcs.R
# Child module of 2_pwas_models.R and 3_pwas_db.R. Not run directly.
#
# Adapted from src/twas_example/TWAS_modelbuilding_scTWAS.R. Differences that
# matter, all of them forced by the phenotype being bulk colon PROTEIN rather
# than cell-type pseudobulk RNA:
#
#   * no cell types and no tissue groups -- one model set per cohort;
#   * the feature is a protein, so it must be mapped to a gene before a cis
#     window exists (protein IDs may be UniProt entry names or gene symbols)
#     -- see map_features_to_genes();
#   * the SNP annotation is derived from the PLINK .traw itself -- effect =
#     COUNTED and ref = ALT are already in the file, so the example's
#     external-annotation + allele-realignment path was dropped entirely;
#   * the scATAC peak rsID filter is optional (snp_filter_rsid_file), not
#     required;
#   * a protein residual may be NA (the gapped matrix), so cross-validation
#     folds are built per protein on its own observed samples instead of once
#     for the whole chromosome.
#
# Everything downstream -- the *_model_summaries.txt / *_weights.txt /
# *_covariances.txt layout, the SQLite "extra"/"weights" schema, the
# cov.txt.gz -- is byte-compatible with the TWAS example, so SPrediXcan and
# the existing summarisation scripts read PWAS output unchanged.
# =============================================================================

suppressPackageStartupMessages({
  library(glmnet)
  library(data.table)
  library(dplyr)
})

die <- function(...) stop(paste0(...), call. = FALSE)

# --------------------------------------------------------------------- utils --
fill_template <- function(template, values) {
  out <- template
  for (nm in names(values)) {
    out <- gsub(paste0("{", nm, "}"), as.character(values[[nm]]), out, fixed = TRUE)
  }
  out
}

#' Rewrite a config path through PATH_REMAP, longest matching prefix first.
#' Mirrors resolve_path() in 3_residualize_protein.py so one YAML serves both
#' the cluster and a local checkout.
resolve_path <- function(path, remap) {
  if (is.null(path) || !length(remap)) return(path)
  keys <- names(remap)
  keys <- keys[vapply(keys, function(k) startsWith(path, k), logical(1))]
  if (!length(keys)) return(path)
  keys <- keys[order(nchar(keys), decreasing = TRUE)]
  for (k in keys) {
    new <- paste0(remap[[k]], substring(path, nchar(k) + 1L))
    new <- gsub("\\\\", "/", new)
    new <- gsub("//", "/", new, fixed = TRUE)
    if (dir.exists(remap[[k]]) || dir.exists(dirname(new))) return(new)
  }
  path
}

`%||%` <- function(a, b) if (is.null(a)) b else a

cfg_get <- function(cfg, keys, default = NULL) {
  cur <- cfg
  for (k in keys) {
    if (!is.list(cur) || is.null(cur[[k]])) return(default)
    cur <- cur[[k]]
  }
  cur
}

# ------------------------------------------------------- gene annotation ----
#' GENCODE GTF -> one row per gene on `chrom`.
#' Returns geneid (versioned), genename, chr, start, end, strand, tss.
#' tss is the strand-aware transcription start: start on '+', end on '-'. It is
#' what the cis window is centred on, so a cache written before `strand`/`tss`
#' existed is ignored and rebuilt.
GENE_ANNOT_COLS <- c("geneid", "genename", "chr", "start", "end", "strand", "tss")

load_gene_annotation <- function(gtf_file, chrom, cache_dir = NULL,
                                 use_cache = TRUE) {
  cache_file <- NULL
  if (!is.null(cache_dir) && isTRUE(use_cache)) {
    dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
    cache_file <- file.path(
      cache_dir,
      paste0(sub("\\.gtf(\\.gz)?$", "", basename(gtf_file)), ".genes.chr", chrom, ".tsv")
    )
    if (file.exists(cache_file)) {
      ga <- as.data.frame(fread(cache_file, data.table = FALSE))
      if (all(GENE_ANNOT_COLS %in% names(ga))) {
        cat("Gene annotation (cache)   :", nrow(ga), "genes on chr", chrom, "\n")
        return(ga)
      }
      cat("Gene annotation cache stale (no strand/tss); rebuilding from GTF\n")
    }
  }

  # GENCODE GTFs start with a handful of '##' lines; count them instead of
  # assuming a fixed number.
  head_lines <- readLines(gtf_file, n = 50L, warn = FALSE)
  n_skip <- sum(cumsum(!startsWith(head_lines, "#")) == 0L)

  gtf <- fread(
    gtf_file,
    sep = "\t", header = FALSE, skip = n_skip,
    select = c(1L, 3L, 4L, 5L, 7L, 9L),
    col.names = c("chr", "feature", "start", "end", "strand", "attr"),
    quote = "", showProgress = FALSE, data.table = FALSE
  )

  if (any(gtf$feature == "gene")) {
    gtf <- gtf[gtf$feature == "gene", , drop = FALSE]
  } else {
    # Collapsed gene models may carry only transcript/exon lines: take each gene's span from them.
    cat("GTF has no 'gene' lines; using each gene's transcript/exon span\n")
    sp <- gtf[gtf$feature %in% c("transcript", "exon"), , drop = FALSE]
    sp$gid <- sub('.*gene_id "([^"]+)".*', "\\1", sp$attr)
    st <- tapply(sp$start, sp$gid, min); en <- tapply(sp$end, sp$gid, max)
    gtf <- sp[!duplicated(sp$gid), , drop = FALSE]
    gtf$start <- as.numeric(st[gtf$gid]); gtf$end <- as.numeric(en[gtf$gid])
  }

  want <- unique(c(paste0("chr", chrom), as.character(chrom)))
  gtf <- gtf[gtf$chr %in% want, , drop = FALSE]
  if (nrow(gtf) == 0L) {
    die("No 'gene' records for chromosome ", chrom, " in ", gtf_file)
  }

  geneid <- sub('.*gene_id "([^"]+)".*', "\\1", gtf$attr)
  genename <- sub('.*gene_name "([^"]+)".*', "\\1", gtf$attr)
  genename[!grepl("gene_name ", gtf$attr)] <- NA_character_

  strand <- trimws(as.character(gtf$strand))
  bad_strand <- !strand %in% c("+", "-")
  if (any(bad_strand)) {
    die(sum(bad_strand), " gene record(s) on chr", chrom,
        " have a strand that is neither '+' nor '-' (first: '",
        strand[which(bad_strand)[1]], "') in ", gtf_file)
  }

  ga <- data.frame(
    geneid = geneid,
    genename = genename,
    chr = gtf$chr,
    start = as.numeric(gtf$start),
    end = as.numeric(gtf$end),
    strand = strand,
    # Strand-aware TSS: the cis window is centred here, not on the gene body.
    tss = ifelse(strand == "+", as.numeric(gtf$start), as.numeric(gtf$end)),
    stringsAsFactors = FALSE
  )
  ga <- ga[!duplicated(ga$geneid), , drop = FALSE]
  ga <- ga[, GENE_ANNOT_COLS, drop = FALSE]

  cat("Gene annotation           :", nrow(ga), "genes on chr", chrom, "\n")

  if (!is.null(cache_file)) {
    tmp <- paste0(cache_file, ".tmp", Sys.getpid())
    fwrite(ga, tmp, sep = "\t")
    file.rename(tmp, cache_file)
  }
  ga
}

#' Strand-aware TSS of one gene, the point the cis window is centred on.
get_gene_tss <- function(gene_annot, gene) {
  row <- gene_annot[gene_annot$geneid == gene, , drop = FALSE]
  if (nrow(row) != 1L) die("Gene not uniquely present in annotation: ", gene)
  if (is.null(row$tss) || !is.finite(row$tss[1])) {
    die("No finite tss for ", gene,
        " -- the gene annotation predates the strand/tss columns; ",
        "delete the annotation_cache directory and rerun.")
  }
  row$tss[1]
}

# ------------------------------------------------------- protein matrix -----
#' Stage-3 residual matrix: rows = features, col 1 = feature ID, cols 2.. = samples.
#' NA cells are preserved; each protein is later fitted on its observed samples.
read_protein_matrix <- function(path) {
  x <- fread(path, data.table = FALSE, check.names = FALSE, na.strings = c("NA", ""))
  if (ncol(x) < 2L) die("Protein matrix needs a feature column plus >=1 sample column: ", path)

  features <- trimws(as.character(x[[1]]))
  samples <- names(x)[-1]
  if (anyDuplicated(samples)) {
    die("Duplicated sample columns in ", path, ": ",
        paste(head(unique(samples[duplicated(samples)]), 10), collapse = ", "))
  }

  mat <- as.matrix(x[, -1, drop = FALSE])
  storage.mode(mat) <- "numeric"
  rownames(mat) <- features
  colnames(mat) <- samples

  if (any(is.nan(mat) | is.infinite(mat))) {
    die("Protein matrix contains NaN/Inf (NA is allowed, NaN/Inf is not): ", path)
  }

  cat("Protein matrix            :", nrow(mat), "features x", ncol(mat), "samples\n")
  cat("Missing cells             :",
      sprintf("%.1f%%", 100 * mean(is.na(mat))), "\n")
  mat
}

# ------------------------------------------------- protein -> gene mapping --
#' Two modes, set by PWAS$feature_mapping$mode:
#'   gencode       - feature IDs are themselves GENCODE gene IDs or gene symbols
#'                   (e.g. gene_name). Matched exact ID -> ID without version
#'                   -> gene symbol, as in the TWAS example.
#'   mapping_file  - feature IDs are protein identifiers that only a lookup
#'                   table resolves (e.g. UniProt entry names such as KV37,
#'                   whose table key is KV37_HUMAN). The mapped gene ID/symbol
#'                   is then matched to GENCODE the same way.
map_features_to_genes <- function(feature_ids, gene_annot, map_cfg) {
  mode <- tolower(map_cfg$mode %||% "gencode")
  key <- as.character(feature_ids)

  gene_id_hint <- rep(NA_character_, length(key))
  gene_name_hint <- rep(NA_character_, length(key))

  if (mode == "mapping_file") {
    f <- map_cfg$file
    if (is.null(f) || !file.exists(f)) {
      die("PWAS$feature_mapping$file is required for mode 'mapping_file': ", f %||% "<unset>")
    }
    tbl <- fread(f, data.table = FALSE, check.names = FALSE)

    fcol <- map_cfg$feature_column %||% names(tbl)[1]
    gcol <- map_cfg$gene_id_column %||% "gene_id"
    ncol_ <- map_cfg$gene_name_column %||% "gene_name"
    missing_cols <- setdiff(c(fcol, gcol), names(tbl))
    if (length(missing_cols)) {
      die("Feature mapping file lacks column(s): ", paste(missing_cols, collapse = ", "),
          "\nFile: ", f, "\nObserved: ", paste(names(tbl), collapse = ", "))
    }

    suffix <- map_cfg$feature_suffix %||% ""
    lookup_key <- paste0(key, suffix)

    tbl_key <- trimws(as.character(tbl[[fcol]]))
    idx <- match(lookup_key, tbl_key)
    # Allow a table keyed without the suffix as well.
    need <- is.na(idx)
    if (any(need) && nzchar(suffix)) idx[need] <- match(key[need], tbl_key)

    gene_id_hint[!is.na(idx)] <- trimws(as.character(tbl[[gcol]][idx[!is.na(idx)]]))
    if (ncol_ %in% names(tbl)) {
      gene_name_hint[!is.na(idx)] <- trimws(as.character(tbl[[ncol_]][idx[!is.na(idx)]]))
    }
    cat("Features in mapping table :", sum(!is.na(idx)), "/", length(key), "\n")
  } else if (mode != "gencode") {
    die("Unsupported PWAS$feature_mapping$mode: ", mode,
        " (expected 'gencode' or 'mapping_file')")
  }

  # Candidate strings to resolve against GENCODE, in priority order.
  cand <- ifelse(!is.na(gene_id_hint) & nzchar(gene_id_hint), gene_id_hint, key)
  cand_name <- ifelse(!is.na(gene_name_hint) & nzchar(gene_name_hint), gene_name_hint, key)

  annot_id <- as.character(gene_annot$geneid)
  annot_id_base <- sub("\\.\\d+$", "", annot_id)
  annot_name <- as.character(gene_annot$genename)

  idx <- match(cand, annot_id)
  mtype <- ifelse(!is.na(idx), "geneid_exact", NA_character_)

  need <- is.na(idx) & grepl("^ENSG[0-9]+", cand)
  if (any(need)) {
    hit <- match(sub("\\.\\d+$", "", cand[need]), annot_id_base)
    idx[need] <- hit
    done <- need; done[need] <- !is.na(hit)
    mtype[done] <- "geneid_no_version"
  }

  need <- is.na(idx)
  if (any(need)) {
    hit <- match(cand_name[need], annot_name)
    idx[need] <- hit
    done <- need; done[need] <- !is.na(hit)
    mtype[done] <- "gene_symbol"
  }

  data.frame(
    input_feature = key,
    geneid = ifelse(is.na(idx), NA_character_, annot_id[idx]),
    genename = ifelse(is.na(idx), NA_character_, annot_name[idx]),
    mapping_type = mtype,
    stringsAsFactors = FALSE
  )
}

# ------------------------------------------------------- sample mapping -----
#' protein sample ID -> genotype ID. For a cohort where the two are identical
#' (a shared subject ID), point both columns at the same field.
read_sample_map <- function(map_cfg) {
  f <- map_cfg$file
  if (is.null(f) || !file.exists(f)) {
    die("PWAS$sample_map$file does not exist: ", f %||% "<unset>")
  }
  df <- fread(f, data.table = FALSE, check.names = FALSE)

  pcol <- map_cfg$protein_id_column %||% names(df)[1]
  gcol <- map_cfg$genotype_id_column %||% pcol
  missing_cols <- setdiff(unique(c(pcol, gcol)), names(df))
  if (length(missing_cols)) {
    die("Sample map lacks column(s): ", paste(missing_cols, collapse = ", "),
        "\nFile: ", f, "\nObserved: ", paste(names(df), collapse = ", "))
  }

  map <- data.frame(
    protein_id = trimws(as.character(df[[pcol]])),
    genotype_id = trimws(as.character(df[[gcol]])),
    stringsAsFactors = FALSE
  )
  bad <- is.na(map$protein_id) | is.na(map$genotype_id) |
    map$protein_id == "" | map$genotype_id == ""
  if (any(bad)) {
    cat("Sample map rows dropped   :", sum(bad), "(empty ID)\n")
    map <- map[!bad, , drop = FALSE]
  }
  for (col in c("protein_id", "genotype_id")) {
    if (anyDuplicated(map[[col]])) {
      die("Sample map has duplicated ", col, " values: ",
          paste(head(unique(map[[col]][duplicated(map[[col]])]), 10), collapse = ", "))
    }
  }
  cat("Sample map rows           :", nrow(map), "\n")
  map
}

#' Relabel protein-matrix columns to genotype IDs. A column already carrying a
#' genotype ID is accepted as-is; a column that would map two different ways is
#' an error rather than a silent subject swap.
rename_protein_samples <- function(mat, sample_map, drop_unmapped = TRUE) {
  old <- colnames(mat)
  i_pro <- match(old, sample_map$protein_id)
  i_gen <- match(old, sample_map$genotype_id)

  ambiguous <- !is.na(i_pro) & !is.na(i_gen) & sample_map$genotype_id[i_pro] != old
  if (any(ambiguous)) {
    die("Protein sample label(s) match both protein_id and genotype_id: ",
        paste(head(old[ambiguous], 10), collapse = ", "))
  }

  new <- rep(NA_character_, length(old))
  src <- rep("unmapped", length(old))
  from_pro <- !is.na(i_pro)
  new[from_pro] <- sample_map$genotype_id[i_pro[from_pro]]
  src[from_pro] <- "protein_id"
  already <- is.na(new) & !is.na(i_gen)
  new[already] <- old[already]
  src[already] <- "genotype_id"

  cat("Protein samples           :", length(old), "\n")
  cat("  relabelled protein_id   :", sum(src == "protein_id"), "\n")
  cat("  already genotype_id     :", sum(src == "genotype_id"), "\n")
  cat("  unmapped                :", sum(src == "unmapped"), "\n")

  audit <- data.frame(
    input_protein_label = old, genotype_id = new, mapping_type = src,
    stringsAsFactors = FALSE
  )

  unmapped <- is.na(new)
  if (any(unmapped)) {
    if (!isTRUE(drop_unmapped)) {
      die("Protein matrix has sample IDs absent from the sample map: ",
          paste(head(old[unmapped], 10), collapse = ", "))
    }
    mat <- mat[, !unmapped, drop = FALSE]
    new <- new[!unmapped]
  }
  if (!length(new)) die("No protein samples remain after protein_id -> genotype_id mapping.")
  if (anyDuplicated(new)) {
    die("Sample mapping produced duplicated genotype IDs: ",
        paste(head(unique(new[duplicated(new)]), 10), collapse = ", "))
  }
  colnames(mat) <- new
  list(matrix = mat, audit = audit)
}

# ------------------------------------------------------------ genotype ------
resolve_traw_sample_ids <- function(raw_ids, target_ids, mode = "auto") {
  target_ids <- unique(as.character(target_ids))
  out <- rep(NA_character_, length(raw_ids))
  for (i in seq_along(raw_ids)) {
    x <- as.character(raw_ids[i])
    if (x %in% target_ids) { out[i] <- x; next }
    if (mode == "auto") {
      # PLINK writes FID_IID. Handle FID == IID, then the general suffix form.
      rep_hit <- target_ids[paste0(target_ids, "_", target_ids) == x]
      if (length(rep_hit) == 1L) { out[i] <- rep_hit; next }
      suf_hit <- target_ids[endsWith(x, paste0("_", target_ids))]
      if (length(suf_hit) == 1L) { out[i] <- suf_hit; next }
    }
  }
  out
}

read_rsid_filter <- function(path, column = 1L) {
  if (!file.exists(path)) die("SNP filter file does not exist: ", path)
  gz <- grepl("\\.gz$", path, ignore.case = TRUE)
  rd <- function(...) {
    if (gz) fread(cmd = paste("gzip -dc", shQuote(path)), ...) else fread(path, ...)
  }

  by_name <- is.character(column) && !grepl("^[0-9]+$", trimws(column))
  if (by_name) {
    column <- trimws(as.character(column))
    hdr <- names(rd(nrows = 0L, header = TRUE, check.names = FALSE))
    if (!(column %in% hdr)) {
      die("PWAS$snp_filter_rsid_column '", column, "' is not a column of ", path,
          ". Columns found: ", paste(hdr, collapse = ", "))
    }
    x <- rd(header = TRUE, select = column, data.table = FALSE, showProgress = FALSE)
  } else {
    column <- as.integer(column)
    x <- rd(header = FALSE, select = column, data.table = FALSE,
            showProgress = FALSE)
  }

  raw <- unique(tolower(trimws(as.character(x[[1]]))))
  rsids <- raw[grepl("^rs[0-9]+$", raw)]   # also drops a header cell
  if (!length(rsids)) {
    die("No valid rsIDs in column ", if (by_name) paste0("'", column, "'") else column,
        " of SNP filter file: ", path,
        "\nFirst values read: ", paste(utils::head(raw, 3L), collapse = ", "),
        "\nSet PWAS$snp_filter_rsid_column to the column holding the rsID ",
        "(e.g. \"SNP\" for the CHR/POS38/POS/SNP/A1/A2 annotation TSVs).")
  }
  cat("SNP filter column         :",
      if (by_name) column else paste0("index ", column), "\n")
  cat("SNP filter rsIDs          :", length(rsids),
      if (length(raw) > length(rsids)) paste0("(", length(raw) - length(rsids),
                                              " non-rsID entries ignored)") else "", "\n")
  rsids
}

#' Read one chromosome of PLINK .traw.
#'
#' Default annotation source is the .traw itself: dosages count COUNTED, so
#' effect = COUNTED and ref = ALT, and no allele realignment is possible or
#' needed. varID is an internal key (chr_pos_ref_effect_b38) used for cis
#' selection and covariance pairing; SPrediXcan keys on rsid.
read_traw_genotype <- function(genotype_file, target_samples, geno_cfg) {
  fixed_cols <- geno_cfg$traw_fixed_columns %||%
    c("CHR", "SNP", "(C)M", "POS", "COUNTED", "ALT")

  hdr <- names(fread(genotype_file, nrows = 0, check.names = FALSE))
  missing_fixed <- setdiff(fixed_cols, hdr)
  if (length(missing_fixed)) {
    die(".traw is missing expected column(s): ", paste(missing_fixed, collapse = ", "),
        "\nFile: ", genotype_file)
  }

  raw_cols <- setdiff(hdr, fixed_cols)
  mapped <- resolve_traw_sample_ids(
    raw_cols, target_samples, mode = geno_cfg$sample_id_mode %||% "auto"
  )
  keep <- !is.na(mapped)
  if (!any(keep)) die("No .traw sample IDs match the genotype IDs from the sample map.")
  sel_raw <- raw_cols[keep]
  sel_id <- mapped[keep]
  if (anyDuplicated(sel_id)) {
    die("Multiple .traw columns map to the same genotype ID: ",
        paste(unique(sel_id[duplicated(sel_id)]), collapse = ", "))
  }
  cat(".traw samples             :", length(raw_cols), "\n")
  cat("  matched to phenotype    :", length(sel_raw), "\n")

  traw <- fread(genotype_file, select = c(fixed_cols, sel_raw),
                check.names = FALSE, data.table = FALSE, showProgress = FALSE)

  snp <- trimws(as.character(traw$SNP))
  # The .traw variant ID may be a composite, e.g. "rs1266430702;chr10_11404_G_C". SPrediXcan keys on the bare rsID, so split
  # the field and keep the rsID; the remaining part can serve as varID.
  varid_from_id <- NULL
  sep <- geno_cfg$snp_id_separator
  if (!is.null(sep) && nzchar(sep)) {
    parts <- data.table::tstrsplit(snp, sep, fixed = TRUE)
    rs_field <- as.integer(geno_cfg$snp_id_rsid_field %||% 1L)
    if (length(parts) < rs_field) {
      die("snp_id_separator '", sep, "' did not split the .traw SNP column into ",
          rs_field, " field(s). First value: ", snp[1])
    }
    snp <- trimws(as.character(parts[[rs_field]]))
    var_field <- geno_cfg$snp_id_varid_field
    if (!is.null(var_field)) {
      var_field <- as.integer(var_field)
      if (length(parts) < var_field) {
        die("snp_id_varid_field ", var_field, " exceeds the ", length(parts),
            " field(s) produced by snp_id_separator '", sep, "'")
      }
      varid_from_id <- trimws(as.character(parts[[var_field]]))
    }
    rm(parts)
    cat("Parsed composite SNP IDs  : field", rs_field, "->", snp[1],
        if (!is.null(varid_from_id)) paste("| varID", varid_from_id[1]) else "", "\n")
  }
  pos <- suppressWarnings(as.numeric(traw$POS))
  counted <- toupper(trimws(as.character(traw$COUNTED)))
  other <- toupper(trimws(as.character(traw$ALT)))
  chr_lab <- paste0("chr", sub("^chr", "", as.character(traw$CHR)))

  geno <- as.matrix(traw[, sel_raw, drop = FALSE])
  storage.mode(geno) <- "numeric"
  rm(traw)

  # ---- annotation from the .traw ----
  # varID is an internal key for cis selection and covariance pairing. Use the
  # ID the file already carries when snp_id_varid_field named one, otherwise
  # build chr_pos_ref_effect_b38 from the columns.
  varid <- if (!is.null(varid_from_id)) {
    ifelse(is.na(varid_from_id) | !nzchar(varid_from_id),
           paste(chr_lab, pos, other, counted, "b38", sep = "_"), varid_from_id)
  } else {
    paste(chr_lab, pos, other, counted, "b38", sep = "_")
  }
  annot <- data.frame(
    SNP = snp, varID = varid,
    ref = other, effect = counted, pos = pos, stringsAsFactors = FALSE
  )
  ok <- nzchar(annot$SNP) & nzchar(annot$ref) & nzchar(annot$effect) &
    annot$ref != annot$effect & is.finite(annot$pos)
  if (any(!ok)) {
    cat("Invalid .traw variants    :", sum(!ok), "dropped\n")
    geno <- geno[ok, , drop = FALSE]; annot <- annot[ok, , drop = FALSE]
  }

  if (isTRUE(geno_cfg$require_rsid %||% TRUE)) {
    is_rs <- grepl("^rs[0-9]+$", annot$SNP, ignore.case = TRUE)
    if (!any(is_rs)) {
      die("no .traw variant ID looks like an rsID (first: '", annot$SNP[1], "'). ",
          "If the ID is a composite such as 'rs123;chr1_1000_A_G', set ",
          "PWAS$genotype$snp_id_separator (and snp_id_rsid_field / ",
          "snp_id_varid_field). If this genotype set genuinely has no rsIDs, it ",
          "cannot feed an SPrediXcan model DB keyed on rsid.")
    }
    if (any(!is_rs)) {
      cat("Non-rsID variants dropped :", sum(!is_rs),
          "(require_rsid; SPrediXcan keys on rsid)\n")
      geno <- geno[is_rs, , drop = FALSE]; annot <- annot[is_rs, , drop = FALSE]
    }
  }

  dup <- duplicated(annot$varID) | duplicated(annot$SNP)
  if (any(dup)) {
    cat("Duplicate variants dropped:", sum(dup), "\n")
    geno <- geno[!dup, , drop = FALSE]; annot <- annot[!dup, , drop = FALSE]
  }
  if (!nrow(annot)) die("No genotype variants remain before sample subsetting.")

  gt <- as.data.frame(t(geno), check.names = FALSE)
  rownames(gt) <- sel_id
  colnames(gt) <- annot$varID
  rownames(annot) <- NULL

  list(gt = gt, annot = annot)
}

#' MAF filter and missing-dosage handling, computed on the analysis samples.
filter_genotype <- function(gt, annot, maf, geno_cfg) {
  mode <- tolower(geno_cfg$missing_genotype %||% "drop")
  n_miss <- colSums(is.na(gt))
  if (mode == "mean_impute") {
    if (any(n_miss > 0)) {
      cat("Mean-imputed dosages      :", sum(n_miss), "cells in",
          sum(n_miss > 0), "variants\n")
      for (j in which(n_miss > 0)) {
        v <- gt[[j]]; v[is.na(v)] <- mean(v, na.rm = TRUE); gt[[j]] <- v
      }
    }
  } else if (mode == "drop") {
    if (any(n_miss > 0)) cat("Variants with missing GT  :", sum(n_miss > 0), "dropped\n")
    keep <- n_miss == 0
    gt <- gt[, keep, drop = FALSE]; annot <- annot[keep, , drop = FALSE]
  } else {
    die("Unsupported PWAS$genotype$missing_genotype: ", mode)
  }
  if (!ncol(gt)) die("No genotype variants remain after missing-dosage handling.")

  eaf <- colMeans(gt, na.rm = TRUE) / 2
  keep <- is.finite(eaf) & eaf >= maf & eaf <= (1 - maf)
  gt <- gt[, keep, drop = FALSE]; annot <- annot[keep, , drop = FALSE]
  cat("MAF >=", maf, "              :", ncol(gt), "variants retained\n")
  if (!ncol(gt)) die("No genotype variants remain after MAF filtering.")
  list(gt = gt, annot = annot)
}

#' cis genotype = variants within +/- cis_window of the gene's TSS.
get_cis_genotype <- function(gt, annot, tss, cis_window) {
  in_win <- annot$pos >= (tss - cis_window) & annot$pos <= (tss + cis_window)
  in_win[is.na(in_win)] <- FALSE
  keep <- intersect(colnames(gt), annot$varID[in_win])
  gt[, keep, drop = FALSE]
}

# -------------------------------------------------------------- modelling ---
#' Balanced CV fold labels: every fold non-empty, sizes differ by <= 1.
make_cv_folds <- function(n_samples, n_k_folds, n_times) {
  k <- min(as.integer(n_k_folds), as.integer(n_samples))
  if (k < 3L) return(NULL)
  folds <- matrix(NA_integer_, nrow = n_samples, ncol = n_times)
  for (j in seq_len(n_times)) {
    folds[, j] <- sample(rep(seq_len(k), length.out = n_samples),
                         size = n_samples, replace = FALSE)
  }
  list(folds = folds, k = k)
}

do_elastic_net <- function(cis_gt, pheno, cv_fold_ids, n_times, alpha) {
  x <- as.matrix(cis_gt); storage.mode(x) <- "double"
  y <- as.numeric(pheno)

  if (nrow(x) != length(y)) {
    die("Elastic-net x/y mismatch: nrow(x)=", nrow(x), ", length(y)=", length(y))
  }
  if (nrow(cv_fold_ids) != length(y)) {
    die("Elastic-net fold/sample mismatch: nrow(folds)=", nrow(cv_fold_ids),
        ", length(y)=", length(y))
  }
  if (any(!is.finite(x))) die("Elastic-net genotype matrix contains NA/NaN/Inf.")
  if (any(!is.finite(y))) die("Elastic-net response contains NA/NaN/Inf.")
  if (ncol(x) < 2L) die("Elastic-net requires at least 2 cis SNPs; found ", ncol(x), ".")

  fold1 <- as.integer(cv_fold_ids[, 1])
  if (length(unique(fold1)) < 3L) die("Elastic-net CV requires at least 3 non-empty folds.")

  # With foldid supplied, let cv.glmnet take the fold count from foldid; also
  # passing nfolds can become inconsistent.
  fit <- cv.glmnet(x = x, y = y, alpha = alpha, keep = TRUE,
                   type.measure = "mse", foldid = fold1,
                   parallel = FALSE, family = "gaussian")

  lambda_seq <- fit$lambda
  cvms <- matrix(NA_real_, nrow = length(lambda_seq), ncol = n_times)
  cvms[seq_along(fit$cvm), 1] <- fit$cvm

  if (n_times >= 2) {
    for (i in 2:n_times) {
      fold_i <- as.integer(cv_fold_ids[, i])
      if (length(unique(fold_i)) < 3L) die("Repeat ", i, " has fewer than 3 non-empty folds.")
      fit_i <- cv.glmnet(x = x, y = y, lambda = lambda_seq, alpha = alpha,
                         keep = FALSE, type.measure = "mse", foldid = fold_i,
                         parallel = FALSE, family = "gaussian")
      cvms[seq_along(fit_i$cvm), i] <- fit_i$cvm
    }
  }

  avg_cvm <- rowMeans(cvms, na.rm = TRUE)
  if (!any(is.finite(avg_cvm))) die("All repeated-CV MSE values are non-finite.")
  best <- which.min(avg_cvm)

  list(cv_fit = fit, min_avg_cvm = min(avg_cvm, na.rm = TRUE),
       best_lam_ind = best, best_lambda = lambda_seq[best])
}

evaluate_performance <- function(cis_gt, pheno, fit, best_lam_ind, best_lambda,
                                 cv_fold_ids, n_folds) {
  n_nonzero <- fit$nzero[best_lam_ind]
  if (n_nonzero <= 0) {
    return(list(weights = NA, n_weights = n_nonzero, weighted_snps = NA,
                R2_mean = NA, R2_sd = NA, inR2 = NA, pred_perf_rsq = NA,
                pred_perf_pval = NA, R2_global = NA, r_squared_global = NA,
                cv_R2_centred_avg = NA, cv_R2_centred_sd = NA))
  }

  # Two fold-wise variants of the held-out R2:
  #   R2            - 1 - RSS/sum(y^2), the UNCENTRED denominator PredictDB uses
  #                   (kept so cv_R2_avg/cv_R2_sd stay comparable with the TWAS
  #                   models); not a coefficient of determination.
  #   R2_centred    - 1 - RSS/sum((y - mean(y))^2) within the fold, i.e. a true
  #                   coefficient of determination per fold. Folds hold ~n/10
  #                   subjects, so its spread is wide; R2_global below is the
  #                   same statistic pooled over all held-out predictions and is
  #                   the number to report.
  R2 <- rep(NA_real_, n_folds)
  R2_centred <- rep(NA_real_, n_folds)
  for (j in seq_len(n_folds)) {
    idx <- which(cv_fold_ids[, 1] == j)
    if (!length(idx)) next
    rss <- sum((pheno[idx] - fit$fit.preval[idx, best_lam_ind])^2)
    R2[j] <- 1 - (rss / sum(pheno[idx]^2))
    tss_c <- sum((pheno[idx] - mean(pheno[idx]))^2)
    if (is.finite(tss_c) && tss_c > 0) R2_centred[j] <- 1 - (rss / tss_c)
  }

  best_fit <- fit$glmnet.fit
  pred <- predict(best_fit, as.matrix(cis_gt), s = best_lambda)
  inR2 <- 1 - sum((pheno - pred)^2) / sum(pheno^2)

  weights <- best_fit$beta[which(best_fit$beta[, best_lam_ind] != 0), best_lam_ind]
  weighted_snps <- names(best_fit$beta[, best_lam_ind])[which(best_fit$beta[, best_lam_ind] != 0)]

  pp <- summary(lm(pheno ~ fit$fit.preval[, best_lam_ind]))

  # R2_global: the cross-validated COEFFICIENT OF DETERMINATION -- pooled over
  # every held-out prediction, centred denominator, prediction used as it stands
  # (no intercept/slope refit, unlike pred_perf_rsq). Negative values are
  # meaningful: the model predicts worse than the phenotype mean.
  y <- pheno; yhat <- fit$fit.preval[, best_lam_ind]
  R2_global <- 1 - sum((y - yhat)^2) / sum((y - mean(y))^2)

  list(weights = weights, n_weights = n_nonzero, weighted_snps = weighted_snps,
       R2_mean = mean(R2, na.rm = TRUE), R2_sd = sd(R2, na.rm = TRUE), inR2 = inR2,
       pred_perf_rsq = pp$r.squared, pred_perf_pval = pp$coef[2, 4],
       R2_global = R2_global, r_squared_global = cor(y, yhat),
       cv_R2_centred_avg = mean(R2_centred, na.rm = TRUE),
       cv_R2_centred_sd = sd(R2_centred, na.rm = TRUE))
}

#' SPrediXcan covariance: upper triangle incl. diagonal of cov(model dosages),
#' keyed by rsid. Same four space-separated columns as the TWAS example.
do_covariance <- function(gene, cis_gt, rsids, varIDs, out_file) {
  model_gt <- as.matrix(cis_gt[, varIDs, drop = FALSE])
  storage.mode(model_gt) <- "double"
  colnames(model_gt) <- rsids
  gcov <- cov(model_gt)

  n <- ncol(gcov)
  rows <- vector("list", n * (n + 1L) / 2L)
  m <- 0L
  for (i in seq_len(n)) {
    for (j in i:n) {
      m <- m + 1L
      rows[[m]] <- c(gene, colnames(gcov)[i], colnames(gcov)[j],
                     format(gcov[i, j], digits = 10, scientific = FALSE))
    }
  }
  out <- do.call(rbind, rows)
  write.table(out, file = out_file, append = TRUE, quote = FALSE,
              col.names = FALSE, row.names = FALSE, sep = " ")
  invisible(nrow(out))
}
