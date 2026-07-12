# Run the full pipeline from the project root.
# Stage G must follow Stage E in the same session (it reuses Stage E objects).

source("R/stage_0.R")
source("R/stage_a.R")
source("R/stage_b.R")
source("R/stage_c.R")
source("R/stage_d.R")
source("R/stage_e.R")
source("R/stage_f.R")
source("R/stage_g.R")
