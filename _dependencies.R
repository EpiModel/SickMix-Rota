# Packages renv cannot detect from the code. ggsave() in R/04-report.R uses
# ragg for PNGs when it is installed, which avoids X11 on headless HPC nodes.
library(ragg)
