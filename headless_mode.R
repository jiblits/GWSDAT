devtools::load_all()
library(dplyr)

root_dir <- "/home/csaunders/Desktop/Well Influence Analysis Conoco/outputs/gwsdat"

sites <- list.dirs(root_dir, full.names = TRUE, recursive = FALSE)
results <- list()

base_gwsdat_options <- function() {
  GWSDAT_Options <- list()

  GWSDAT_Options[['Aggby']] <- 'Month'   # 'Day', 'Month', 'Quarter', 'Year'
  GWSDAT_Options[['AggMethod ']] <- 'Mean'
  GWSDAT_Options[['NDMethod']] <- 'Half of ND Value'

  GWSDAT_Options[['cross']] <- 10
  GWSDAT_Options[['Tune']]  <- TRUE
  GWSDAT_Options[['gamma']] <- c(0)
  GWSDAT_Options[['cost']]  <- 2^c(0,1,2,3,4,5)

  # fitPSplines()
  GWSDAT_Options[['ModelMethod']] <- 'pspline'  # not used, fitData() assumes 'pspline' as default because no other method works
  GWSDAT_Options[['PSplineVars']] <- list()
  GWSDAT_Options[['PSplineVars']][['NIG.a']] <- 0.0001
  GWSDAT_Options[['PSplineVars']][['NIG.b']] <- 0.0001
  GWSDAT_Options[['PSplineVars']][['pord']]  <- 1
  GWSDAT_Options[['PSplineVars']][['bdeg']]  <- 2
  GWSDAT_Options[['PSplineVars']][['Trial.Lambda']] <- 10^seq(-6, 0, length = 30)
  GWSDAT_Options[['PSplineVars']][['nseg']] <- 6

  GWSDAT_Options[['smThreshSe']] <- 1.1512  # calcTrafficLights()
  GWSDAT_Options[['smMethod']] <- 'aicc'    # calcTrafficLights()

  GWSDAT_Options[['DefContThresh']]  <- 500
  GWSDAT_Options[['DefPlumeThresh']] <- 10
  GWSDAT_Options[['DefPorosity']] <- 0.25

  GWSDAT_Options[['Version']] <- '2.11'
  GWSDAT_Options[['Version']] <- as.numeric(GWSDAT_Options[['Version']])
  GWSDAT_Options[['ShapeFileNames']] <- NULL

  return(GWSDAT_Options)
}

extractData <- function(gwsdat_options) {
  solute_data <- readConcData(gwsdat_options$WellDataFilename, conc_header, header = TRUE, sep = ",")
  well_data <- readWellCoords(gwsdat_options$WellCoordsFilename, well_header, header = TRUE, sep = ",")
  all_data <- formatData(solute_data, well_data)
  Aq_list <- unique(all_data$sample_loc$data$Aquifer)
  Aq_sel <- Aq_list[[1]]
  processed_data <- processData(all_data$solute_data, all_data$sample_loc, gwsdat_options, Aq_sel = Aq_sel, verbose = FALSE)
  fitted_data <- fitData(processed_data, gwsdat_options, showProgress = FALSE)
  list(
    All.Data = processed_data,
    Fitted.Data = fitted_data$Fitted.Data,
    GWSDAT_Options = gwsdat_options,
    Traffic.Lights = fitted_data$Traffic.Lights,
    ui_attr = NULL,
    Aquifer = "Blank",
    raw_contaminant_tbl = NULL,
    raw_well_tbl = NULL,
    data_id = NULL
  )
}

for (site in sites) {
  cat(paste0("\nProcessing site: ", site, "\n"))
  gwsdat_options <- base_gwsdat_options()

  site_name <- basename(site)
  well_location_file <- file.path(site, "wells.csv")
  well_readings_file <- file.path(site, "readings.csv")
  gwsdat_options[['SiteName']] <- site_name
  gwsdat_options[['WellDataFilename']] <- well_readings_file
  gwsdat_options[['WellCoordsFilename']] <- well_location_file
  
  tryCatch({
    results[[site_name]] <- extractData(gwsdat_options)  
  }, error = function(e) {
    cat(paste0("\nError encountered when trying to process:", site, "\n"))
    cat(paste0("\t", e, "\n"))
  })

  
}

for(site in sites) {
  site_name <- basename(site)
  tryCatch({
    wellSummaryConfidence <- results[[site_name]][["Fitted.Data"]][["benzene"]][["Model.tune"]][["best.model"]][["Imetrics"]][["ImetricsByWellSummary"]]$cd
    q25 = quantile(wellSummaryConfidence$cd, probs = c(0.25))
    
    wellSummaryConfidence %>% mutate(drop = cd < q25) %>% write.table(file=file.path(site, "scored.csv"), sep=",", row.names=FALSE)
  }, error = function(e) {
    cat(paste0("\n", site_name, " could not be processed. Skipping..."))
  })
}

