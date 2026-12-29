# Read one modality's raw counts from a MuData .h5mu file with rhdf5 (no Seurat object, no Python).
# Module 03 port. Usable by later R modules too.
#
# Why not Seurat / MuDataSeurat: Seurat turns "_" into "-" in feature names; Cleo peak names are
# chr_start_end. Reading the HDF5 file directly keeps every name byte for byte.
#
# AnnData on-disk layout read here (anndata >= 0.8 "encoding-type" attributes; mudata 0.3.10 writes it):
#   /mod/<modality>/layers/counts   sparse group (encoding-type csr_matrix | csc_matrix; attr shape; data, indices,
#                                   indptr) or a dense 2-D dataset (encoding-type array)
#   /mod/<modality>/obs, /var       data frames; attribute "_index" = name of the dataset holding the row names
# Returns list(counts = dgCMatrix features x metacells, features = var names, metacells = obs names).
# Fails with CLEO-E110 (modality missing), E111 (counts layer missing), E112 (not whole, non-negative numbers).
# E112 tests the VALUES (x == round(x)), not the storage type: RNA counts are whole numbers stored as float64
# (mc_aggregate_rna), ATAC counts are int64 (aggregate_atac.py).

cleo_h5mu_index <- function(file, group) {
  a <- rhdf5::h5readAttributes(file, group)
  idx <- if (!is.null(a[["_index"]])) a[["_index"]] else "_index"
  as.character(rhdf5::h5read(file, paste0(group, "/", idx)))
}

cleo_read_h5mu_counts <- function(file, modality, layer = "counts") {
  ls <- rhdf5::h5ls(file, recursive = TRUE)
  paths <- sub("^/", "", ifelse(ls$group == "/", paste0("/", ls$name), paste0(ls$group, "/", ls$name)))
  mod <- paste0("mod/", modality)
  if (!mod %in% paths)
    cleo_fail("E110", sprintf("%s: no modality '%s' (found: %s)", file, modality,
                              paste(sub("^mod/", "", grep("^mod/[^/]+$", paths, value = TRUE)), collapse = ", ")))
  lp <- paste0(mod, "/layers/", layer)
  if (!lp %in% paths) cleo_fail("E111", sprintf("%s: modality '%s' has no layers['%s']", file, modality, layer))
  features <- cleo_h5mu_index(file, paste0(mod, "/var"))
  metacells <- cleo_h5mu_index(file, paste0(mod, "/obs"))
  att <- rhdf5::h5readAttributes(file, lp)
  enc <- if (is.null(att[["encoding-type"]])) "array" else as.character(att[["encoding-type"]])
  if (enc %in% c("csr_matrix", "csc_matrix")) {
    shp <- as.numeric(att[["shape"]])                     # (n_obs, n_var)
    x <- as.numeric(rhdf5::h5read(file, paste0(lp, "/data")))
    i <- as.integer(rhdf5::h5read(file, paste0(lp, "/indices")))
    p <- as.integer(rhdf5::h5read(file, paste0(lp, "/indptr")))
    if (enc == "csr_matrix") {
      # CSR of obs x var = CSC of var x obs: rows = features, columns = metacells
      m <- Matrix::sparseMatrix(i = i + 1L, p = p, x = x, dims = c(shp[2], shp[1]))
    } else {
      m <- Matrix::t(Matrix::sparseMatrix(i = i + 1L, p = p, x = x, dims = c(shp[1], shp[2])))
    }
  } else if (enc == "array") {
    d <- rhdf5::h5read(file, lp)   # rhdf5 returns the C-order (obs x var) dataset transposed = var x obs
    m <- methods::as(Matrix::Matrix(as.matrix(d) * 1.0, sparse = TRUE), "CsparseMatrix")
  } else {
    cleo_fail("E111", sprintf("%s: layers['%s'] of '%s' has an unknown encoding '%s'", file, layer, modality, enc))
  }
  m <- methods::as(m, "dgCMatrix")
  if (nrow(m) != length(features) || ncol(m) != length(metacells))
    cleo_fail("E111", sprintf("%s: '%s' counts are %d x %d but there are %d features and %d metacells", file, modality,
                              nrow(m), ncol(m), length(features), length(metacells)))
  bad <- !is.finite(m@x) | m@x < 0 | m@x != round(m@x)
  if (any(bad))
    cleo_fail("E112", sprintf("%s: '%s' layers['%s'] holds %d values that are not whole non-negative numbers (e.g. %s)",
                              file, modality, layer, sum(bad), format(m@x[which(bad)[1]], digits = 17)))
  dimnames(m) <- list(features, metacells)
  if (anyDuplicated(features)) cleo_fail("E404", sprintf("%s: '%s' feature names are not unique", file, modality))
  list(counts = m, features = features, metacells = metacells)
}

# Read one modality's X (module 05 feature matrix): /mod/<modality>/X = log1p CP10k over ALL features
# (module 02; kept unchanged by module 03's subset). Same encodings as cleo_read_h5mu_counts (csr / csc / dense), values
# read as double (X is float32 on disk, aggregate_atac.py:122). NO whole-number check (X is normalised).
# Returns list(X = dgCMatrix features x metacells, features, metacells). E110 modality missing, E501 X missing / malformed.
cleo_read_h5mu_X <- function(file, modality) {
  ls <- rhdf5::h5ls(file, recursive = TRUE)
  paths <- sub("^/", "", ifelse(ls$group == "/", paste0("/", ls$name), paste0(ls$group, "/", ls$name)))
  mod <- paste0("mod/", modality)
  if (!mod %in% paths)
    cleo_fail("E110", sprintf("%s: no modality '%s' (found: %s)", file, modality,
                              paste(sub("^mod/", "", grep("^mod/[^/]+$", paths, value = TRUE)), collapse = ", ")))
  xp <- paste0(mod, "/X")
  if (!xp %in% paths) cleo_fail("E501", sprintf("%s: modality '%s' has no X", file, modality))
  features <- cleo_h5mu_index(file, paste0(mod, "/var"))
  metacells <- cleo_h5mu_index(file, paste0(mod, "/obs"))
  att <- rhdf5::h5readAttributes(file, xp)
  enc <- if (is.null(att[["encoding-type"]])) "array" else as.character(att[["encoding-type"]])
  if (enc %in% c("csr_matrix", "csc_matrix")) {
    shp <- as.numeric(att[["shape"]])
    x <- as.numeric(rhdf5::h5read(file, paste0(xp, "/data")))
    i <- as.integer(rhdf5::h5read(file, paste0(xp, "/indices")))
    p <- as.integer(rhdf5::h5read(file, paste0(xp, "/indptr")))
    m <- if (enc == "csr_matrix") Matrix::sparseMatrix(i = i + 1L, p = p, x = x, dims = c(shp[2], shp[1]))
         else Matrix::t(Matrix::sparseMatrix(i = i + 1L, p = p, x = x, dims = c(shp[1], shp[2])))
  } else if (enc == "array") {
    m <- methods::as(Matrix::Matrix(as.matrix(rhdf5::h5read(file, xp)) * 1.0, sparse = TRUE), "CsparseMatrix")
  } else {
    cleo_fail("E501", sprintf("%s: X of '%s' has an unknown encoding '%s'", file, modality, enc))
  }
  m <- methods::as(m, "dgCMatrix")
  if (nrow(m) != length(features) || ncol(m) != length(metacells))
    cleo_fail("E501", sprintf("%s: '%s' X is %d x %d but there are %d features and %d metacells", file, modality,
                              nrow(m), ncol(m), length(features), length(metacells)))
  dimnames(m) <- list(features, metacells)
  if (anyDuplicated(features)) cleo_fail("E404", sprintf("%s: '%s' feature names are not unique", file, modality))
  list(X = m, features = features, metacells = metacells)
}
