# Folders of the analysis scripts, taken from the environment (the same variables as common/paths.py).
#   data_path(...)   a file or folder of the data release, $LYNKEUS_DATA (default: downstream/data)
DOWNSTREAM <- local({
  for (i in rev(seq_len(sys.nframe()))) { f <- sys.frame(i)$ofile; if (!is.null(f)) return(normalizePath(file.path(dirname(f), ".."))) }
  stop("paths.R is read with source()")
})
data_path <- function(...) { v <- Sys.getenv("LYNKEUS_DATA"); file.path(if (nzchar(v)) v else file.path(DOWNSTREAM, "data"), ...) }
