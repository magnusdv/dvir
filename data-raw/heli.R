library(dvir)

# Number untyped relatives across families
heli = readRDS("data-raw/heli.rds") |>
  relabelDVI(othersPrefix = "")

usethis::use_data(heli, overwrite = TRUE)
