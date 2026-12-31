# Data for Exercise 4.9.7 of Kling et al. (2021) 
# Mass Identifications: Statistical Methods in Forensic Genetics"

library(dvir)

x = familias2dvir("data-raw/KETPex497.fam", missingPrefix = "M")

# All three missing persons are female in the exercise
am = setSex(x$am, ids = x$missing, sex = 2)
KETPexer497 = dviData(x$pm, am, x$missing)
usethis::use_data(KETPexer497, overwrite = TRUE)

# Check
if(FALSE){
  plotDVI(KETPexer497)
  dviSolve(KETPexer497)
}