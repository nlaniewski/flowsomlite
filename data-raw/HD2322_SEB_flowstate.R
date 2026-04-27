## source .fcs file copied from FITpheno_CD4Pheno_002_2026-03-26 to ./inst/extdata
## read as a flowstate
fs <- flowstate::read.flowstate(
  "inst/extdata/HD2322_SEB.fcs",
  colnames.type = "S"
)
## select saturating events
flowstate::select_nonsaturating(fs)
## subset to remove saturating events
fs <- subset(fs, select.nonsaturating)
fs$data[, select.nonsaturating := NULL]
## randomly sample 2E4 events to reduce file size
set.seed(1337)
fs$data <- fs$data[sample(.N, 2E4)]
## transform
flowstate::flowstate.transform(fs)
## save as an RDS
saveRDS(fs,"inst/extdata/HD2322_SEB_flowstate.rds")
