# Source every file of the LUME code base.
#   source("LUME/load_all.R")
# Files are loaded folder by folder in dependency order; the working directory does not matter.
.LumeRoot <- local({
  frames <- sys.frames()
  ofile <- NULL
  for (f in rev(frames)) if (!is.null(f$ofile)) { ofile <- f$ofile; break }
  if (is.null(ofile)) {
    args <- commandArgs(FALSE)
    m <- sub("^--file=", "", args[grep("^--file=", args)])
    ofile <- if (length(m)) m[1] else NULL
  }
  if (!is.null(ofile)) dirname(normalizePath(ofile)) else normalizePath("LUME")
})

for (.dir in c("utils", "data", "stats", "moves", "missing", "models", "diagnostics", "summaries", "plots")) {
  for (.file in sort(list.files(file.path(.LumeRoot, "R", .dir), pattern = "\\.R$", full.names = TRUE))) {
    source(.file)
  }
}
rm(.dir, .file)
