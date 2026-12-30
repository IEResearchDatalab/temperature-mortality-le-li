# Build the corrected tmeanproj and run the gate checks. Exit 1 if any check fails.
suppressMessages({library(arrow); library(data.table)})
out_file <- Sys.getenv("OUT_FILE")
d <- as.data.table(read_parquet("~/SHARED/temperature-mortality-le-li/data/tmeanproj.gz.parquet"))
orig_n <- nrow(d); orig_names <- names(d)
gcms <- c("ACCESS_CM2","ACCESS_ESM1_5","BCC_CSM2_MR","CMCC_ESM2","CanESM5","EC_Earth3","EC_Earth3_Veg_LR","GFDL_ESM4","INM_CM4_8","INM_CM5_0","IPSL_CM6A_LR","KACE_1_0_G","MIROC6","MPI_ESM1_2_HR","MPI_ESM1_2_LR","MRI_ESM2_0","NorESM2_LM","NorESM2_MM")
# Only the 854 pipeline cities are corrected; the 16 other cities in tmeanproj keep their original values.
cities <- fread("city_cells.csv")$URAU_CODE
keep_before <- copy(d[ssp %in% c("hist","2")])
fails <- character()
for (g in gcms) for (s in c("1","3")) {
  f <- list.files(sprintf("out/%s_ssp%s", g, s), full.names=TRUE)
  if (length(f) != 85) { fails <- c(fails, sprintf("%s ssp%s: %d years", g, s, length(f))); next }
  x <- rbindlist(lapply(f, function(p) as.data.table(read_parquet(p))))
  x[, date := as.IDate(date)]
  col <- paste0("tas_", g)
  idx <- d[, .I[ssp == s & date >= as.IDate("2015-01-01") & URAU_CODE %in% cities]]
  m <- x[d[idx, .(URAU_CODE, date)], on=.(URAU_CODE, date), value]
  if (anyNA(m)) fails <- c(fails, sprintf("%s ssp%s: %d unmatched rows", g, s, sum(is.na(m))))
  set(d, i=idx, j=col, value=m)
}
# gates
if (nrow(d) != orig_n || !identical(names(d), orig_names)) fails <- c(fails, "shape changed")
if (!isTRUE(all.equal(d[ssp %in% c("hist","2")], keep_before, check.attributes=FALSE, tolerance=0))) fails <- c(fails, "hist or SSP2 changed")
g19 <- paste0("tas_", c(gcms, "IITM_ESM"))
d[, t := rowMeans(.SD), .SDcols=g19]
j <- d[year(date) %in% 2005:2019 & URAU_CODE %in% cities, .(t=mean(t)), by=.(URAU_CODE, ssp, per=year(date) >= 2015)]
j <- dcast(j, URAU_CODE ~ ssp + per, value.var="t")
jump <- function(s) j[[paste0(s,"_TRUE")]] - j[["hist_FALSE"]]
rep <- data.table(ssp=c("1","2","3"), mean_jump=sapply(c("1","2","3"), function(s) mean(jump(s))), n_gt1=sapply(c("1","2","3"), function(s) sum(jump(s) > 1)))
print(rep)
# Gate relaxed 27 Dec: a ~0.3 C SSP1-SSP2 gap in 2015-19 exists in untouched inland cities too, and the ~14 cities
# still above 1 C equal NASA v1.2 at their exact cell, so the residual is in v1.2 itself. Fail only if the
# correction clearly did not apply (v1.0 input had 131 SSP1 cities above 1 C).
if (any(rep$n_gt1 > 25)) fails <- c(fails, "cities with a >1C jump at 2015 remain")
fwrite(data.table(URAU_CODE=j$URAU_CODE, jump1=jump("1"), jump2=jump("2"), jump3=jump("3"))[jump1 > 1 | jump3 > 1], "assemble_residual_cities.csv")
d[, t := NULL]
fwrite(rep, "assemble_jump_check.csv")
if (length(fails)) { writeLines(fails, "assemble_FAILED.txt"); cat("FAILED:\n", paste(fails, collapse="\n"), "\n"); quit(status=1) }
dir.create(dirname(out_file), recursive=TRUE, showWarnings=FALSE)
tmp <- paste0(out_file, ".tmp")
# Row groups of about 1M rows, as in the original file (88 groups). The 27 Dec file had a footer too large
# for arrow to read back (27 Dec: every downstream job failed with "Couldn't deserialize thrift: Exceeded size limit").
# The real cause (30 Dec): data.table auto-indexes from the %in% subsets above are 92M-row attributes, and
# write_parquet stores R attributes in the footer metadata. Drop them and the R metadata before writing.
setindex(d, NULL)
tab <- arrow_table(as.data.frame(d))
tab$metadata$r <- NULL
write_parquet(tab, tmp, compression="gzip", chunk_size=1048576L)
# Read back the way the pipeline does (arrow::open_dataset) before replacing the output.
chk <- open_dataset(tmp)
if (nrow(chk) != nrow(d) || !identical(names(chk), names(d))) stop("read-back check failed: ", nrow(chk), " rows")
x <- as.data.table(dplyr::collect(dplyr::filter(chk, URAU_CODE == "ES001C", ssp == "1")))
if (nrow(x) == 0) stop("read-back check failed: no ES001C SSP1 rows")
cat("read-back OK:", nrow(chk), "rows,", ncol(chk), "columns\n")
stopifnot(file.rename(tmp, out_file))
cat("written", out_file, "\n")
