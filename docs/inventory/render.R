# Renders the inventory of one location to docs/inventory/{loc}.md.
#
# Run from the repository root, with the package installed from the commit the
# document should describe:
#
#   Rscript docs/inventory/render.R SanDiego <inputs folder> 2025
#
# The inputs folder holds the location's own folder; leave it out for a
# location whose data is in the package. The last argument is the calibration
# end year of the fit; leave it out for model_load()'s default.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) stop("Usage: Rscript docs/inventory/render.R LOC [INPUTS_FOLDER] [END_YEAR]")
render_params <- list(
  loc = args[1],
  data_dir = if (length(args) >= 2) normalizePath(args[2], mustWork = TRUE) else "",
  last_weight_year = if (length(args) >= 3) as.integer(args[3]) else 0
)
rmarkdown::render(file.path("docs", "inventory", "inventory.Rmd"), params = render_params,
                  output_file = paste0(args[1], ".md"), quiet = TRUE)
