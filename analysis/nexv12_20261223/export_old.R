# Export the current tmeanproj values for SSP1 and SSP3, 2015-2099, one file per GCM and SSP.
suppressMessages({library(arrow); library(data.table)})
d <- as.data.table(read_parquet("~/SHARED/temperature-mortality-le-li/data/tmeanproj.gz.parquet"))
d <- d[ssp %in% c("1","3") & date >= as.IDate("2015-01-01")]
dir.create("old", showWarnings=FALSE)
for (g in grep("^tas_", names(d), value=TRUE)) for (s in c("1","3")) {
  x <- d[ssp==s, c("URAU_CODE","date",g), with=FALSE]; setnames(x, g, "value")
  write_parquet(x, sprintf("old/%s_ssp%s.parquet", sub("^tas_","",g), s))
}
cat("exported", length(list.files("old")), "files\n")
