# Reading and checking the source files.

#' Locate a file by exact name anywhere under `dir`; stop if absent or ambiguous.
find_file <- function(dir, name) {
  hits <- list.files(dir, recursive = TRUE, full.names = TRUE)
  hits <- hits[basename(hits) == name]
  if (length(hits) == 0) stop("File not found under '", dir, "': ", name, call. = FALSE)
  if (length(hits) > 1) {
    stop("Several copies of ", name, "; keep one release only:\n  ",
      paste(hits, collapse = "\n  "),
      call. = FALSE
    )
  }
  hits
}

#' Read a CSV or tab-separated file without altering names or guessing factors.
read_table <- function(path) {
  na <- c("", "NA")
  if (grepl("\\.csv$", path)) {
    return(utils::read.csv(path, check.names = FALSE, na.strings = na))
  }
  utils::read.delim(path,
    check.names = FALSE, na.strings = na, comment.char = "#", quote = ""
  )
}

#' Compare expected and observed columns. Returns one row per missing file or column, with the
#' closest existing name, because data dictionaries and releases sometimes disagree.
check_schema <- function(dir, schema = SCHEMA) {
  problems <- list()
  for (key in names(schema)) {
    spec <- schema[[key]]
    path <- tryCatch(find_file(dir, spec$file), error = function(e) conditionMessage(e))
    if (!file.exists(path)) {
      problems[[length(problems) + 1]] <- data.frame(
        file = spec$file, column = NA_character_, closest = NA_character_, problem = path
      )
      next
    }
    header <- names(read_table_header(path))
    for (column in setdiff(spec$columns, header)) {
      distance <- utils::adist(column, header, ignore.case = TRUE)
      problems[[length(problems) + 1]] <- data.frame(
        file = spec$file, column = column, closest = header[which.min(distance)],
        problem = "column not found"
      )
    }
  }
  if (length(problems) == 0) {
    return(data.frame(
      file = character(), column = character(), closest = character(), problem = character()
    ))
  }
  do.call(rbind, problems)
}

read_table_header <- function(path) {
  if (grepl("\\.csv$", path)) {
    utils::read.csv(path, check.names = FALSE, nrows = 1)
  } else {
    utils::read.delim(path, check.names = FALSE, nrows = 1, comment.char = "#", quote = "")
  }
}

#' Load every source table, keeping only the columns the study uses.
load_sources <- function(dir, schema = SCHEMA) {
  problems <- check_schema(dir, schema)
  if (nrow(problems) > 0) {
    stop("Schema check failed. Run scripts/01_check_data.R for details:\n",
      paste(utils::capture.output(print(problems, row.names = FALSE)), collapse = "\n"),
      call. = FALSE
    )
  }
  out <- list()
  for (key in names(schema)) {
    path <- find_file(dir, schema[[key]]$file)
    table <- read_table(path)
    out[[key]] <- if (key == "cna") table else table[, schema[[key]]$columns, drop = FALSE]
  }
  # Restrict the large genomic tables to the study genes as early as possible.
  for (key in c("mutations", "cna", "panel_genes")) {
    out[[key]] <- out[[key]][out[[key]]$Hugo_Symbol %in% STUDY$genes, , drop = FALSE]
  }
  attr(out, "synthetic") <- all(grepl("^SIM-", out$patient$record_id))
  if (!attr(out, "synthetic") && any(grepl("^SIM-", out$patient$record_id))) {
    stop("Simulated and real patients are mixed in the same directory.", call. = FALSE)
  }
  out
}

#' MD5 checksum of every source file, so a result can be tied to the exact release analysed.
source_hashes <- function(dir, schema = SCHEMA) {
  files <- vapply(schema, function(s) find_file(dir, s$file), character(1))
  data.frame(
    file = basename(files), bytes = file.size(files), md5 = unname(tools::md5sum(files)),
    row.names = NULL
  )
}

is_yes <- function(x) tolower(trimws(as.character(x))) %in% c("yes", "1", "true")

#' Match Stage IV at diagnosis across AJCC editions (e.g. "Stage IV", "Stage IVA", "Stage IVB", "Stage IV NOS").
is_stage_iv <- function(x) {
  grepl("(^|\\s)IV([A-C])?($|\\s)", trimws(as.character(x)), ignore.case = FALSE)
}
