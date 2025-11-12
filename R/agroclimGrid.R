# ===============================================================
# DISCLAIMER
# ---------------------------------------------------------------
# Este desarrollo se encuentra en fase de elaboración y pruebas.
# Su contenido puede contener errores, código incompleto o
# comportamientos no validados. 
# Función indexGrid() adaptada a la casuística del paquete agroclim -> agroclimGrid()
# ===============================================================

#     agroclimGrid.R Climate indices originally from Climate4R, now adapted for agroclim functions
#
#     Copyright (C) XXX 
#
#     This program is free software: you can redistribute it and/or modify
#     it under the terms of the GNU General Public License as published by
#     the Free Software Foundation, either version 3 of the License, or
#     (at your option) any later version.
#
#     This program is distributed in the hope that it will be useful,
#     but WITHOUT ANY WARRANTY; without even the implied warranty of
#     MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
#     GNU General Public License for more details.
#
#     You should have received a copy of the GNU General Public License
#     along with this program. If not, see <http://www.gnu.org/licenses/>.

#' @title Agroclim Indices in Climate4R
#' @description Calculation of indices.
#' @param tn A climate4R dataset of daily minimum temperature (degrees C)
#' @param tx A climate4R dataset of daily maximum temperature (degrees C)
#' @param tm A climate4R dataset of daily maximum temperature (degrees C)
#' @param pr A climate4R dataset of daily precipitation (mm)
#' @param any A climate4R dataset of any variable.
#' @param any2 A climate4R dataset of any variable.
#' @param baseline Optional climate4R dataset. Only used if \code{index.code = "P"}, for calculating the relevant percentiles.
#' @param index.code Character string, indicating the specific code of the index (see Details).
# @param time.resolution Output time resolution. Choices are "month", "year" (default) and "climatology".
#' @param ... Optional. A list of arguments internally passed to the functions displayed by \code{\link{indexShow}}.
#' @template templateParallelParams
#' @import transformeR
#' @importFrom parallel stopCluster
#' @importFrom magrittr %>% %<>% extract2
#' @importFrom utils head
#' @details \code{\link{indexShow}} will display on screen the full list of available indices and their codes.
#' The names of the internal functions calculating each index is also displayed, whose help files can aid in
#' the definition of index-specific arguments.
#' 
#' @template templateParallel
#' @author S. Herrera
#' @export
#' @examples 
#' require(climate4R.datasets)
#' data("EOBS_Iberia_tas")
#' data("CFS_Iberia_tas")
#' fd <- indexGrid(tn = EOBS_Iberia_tas, 
#'                 time.resolution = "year",
#'                 index.code = "FD")
#' per1 <- indexGrid(tn = EOBS_Iberia_tas,
#'                  time.resolution = "year",
#'                  index.code = "P",
#'                  percent = 90)
#' per2 <- indexGrid(tn = CFS_Iberia_tas,
#'                 time.resolution = "year",
#'                 index.code = "P",
#'                 baseline = CFS_Iberia_tas,
#'                 percent = 90)
#' hdd <- indexGrid(tn = CFS_Iberia_tas,
#'                  tx = CFS_Iberia_tas,
#'                  tm = CFS_Iberia_tas,
#'                  time.resolution = "year",
#'                  index.code = "HDD")
#TODO: Modificar los ejemplos para adaptarlos a agroclimGrid()

library(zoo)
library(abind)
library(dplyr)
library(transformeR)
#library(agroclim)

agroclimGrid <- function(tn = NULL,
                      tx = NULL,
                      tm = NULL,
                      pr = NULL,
                      any = NULL,
                      any2 = NULL,
                      baseline = NULL,
                      index.code,
#                      time.resolution = "year",
                      ...,
                      parallel = FALSE,
                      max.ncores = 16,
                      ncores = NULL) {

  index.arg.list <- list(...)
  # Define a list of possible index codes
  choices <- c("FD", "TNth", "TXth", "GDD", "CDD", "HDD", "P", "dt_st_rnagsn", "nm_flst_rnagsn", 
               "dt_fnst_rnagsn", "dt_ed_rnagsn", "dl_agsn", "dc_agsn", "rn_agsn", 
               "avrn_agsn", "dc_rnlg_agsn", "tm_agsn", "dc_txh_agsn", "dc_tnh_agsn",
               "gsl", "avg", "nd_thre", "nhw", "dr", "prcptot", "nrd", "lds", "sdii", "prcptot_thre", "ns", "ns_general",
               "agg_block", "stats_var", "ndays_thre_1var", "ndays_thre_2var", "find_events",
               "event_prob_day", "event_prob_emp", "event_prob_teo", "thermal_amplitude", "extreme_temperature_range", "firstFrost")
  # Check if the index code is valid, otherwise throw an error message
  if (!index.code %in% choices) stop("Non valid index selected: Use indexShow() to select an index.")
  # If the index code is "FD", set the "th" argument to 0 and display a message
  if (index.code == "FD") {
    index.arg.list[["th"]] <- 0
    message("[", Sys.time(), "] th = 0 for index FD. Use index.code = 'TNth' to set a different threshold")
  }
#  time.resolution <- match.arg(time.resolution,
#                               choices = c("month", "year", "climatology"))
  # Check if the input temperature and precipitation data are daily data, otherwise throw an error message
  if (!is.null(tn)) {
    if (getTimeResolution(tn) != "DD") stop("Daily data is required as input", call. = FALSE)
  }
  if (!is.null(tx)) {
    if (getTimeResolution(tx) != "DD") stop("Daily data is required as input", call. = FALSE)
  }
  if (!is.null(tm)) {
    if (getTimeResolution(tm) != "DD") stop("Daily data is required as input", call. = FALSE)
  }
  if (!is.null(pr)) {
    if (getTimeResolution(pr) != "DD") stop("Daily data is required as input", call. = FALSE)
  }
  if (!is.null(any)) {
    if (getTimeResolution(any) != "DD") stop("Daily data is required as input", call. = FALSE)
  }
  if (!is.null(any2)) {
    if (getTimeResolution(any2) != "DD") stop("Daily data is required as input", call. = FALSE)
  }
  # Check if the baseline data is daily data and if the index code is "P", otherwise throw an error or warning message
  if (!is.null(baseline)) {
    if (!index.code %in% c("P")) {
      warning("Index.code is not 'P', baseline ignored")
      baseline <- NULL
    } else {
      #if (getTimeResolution(baseline) != "DD") stop("Daily data is required as input", call. = FALSE)
    }
  }
  # Read metadata from the master file
  aux <- read.master()
  # Check which input variables are present
  metadata <- aux[grep(paste0("^", index.code, "$"), aux$code, fixed = FALSE), ]
  a <- c(!is.null(tn), !is.null(tx), !is.null(tm), !is.null(pr), !is.null(any), !is.null(any2)) %>% as.numeric()
  if (!index.code %in% c("P")) {
    b <- metadata[ , 4:9] %>% as.numeric()
    if (any(b - a > 0)) {
      stop("The required input variable(s) for ", index.code,
           " index calculation are missing\nType \'?",
           metadata$indexfun, "\' for help", call. = FALSE)
    }
  } else {
    b <- a
    if (sum(b) > 1) stop(index.code, " is applied to single variable.")
  }
  # Create a list with only the variables that were provided as input
  grid.list <- list("tn" = tn, "tx" = tx, "tm" = tm, "pr" = pr, "any" = any, "any2" = any2)[which(as.logical(b))]
  namesgridlist <- names(grid.list)
  # Operations for the consistency of the grids
  locs <- lapply(grid.list, isRegular)
  if (!any(sum(unlist(locs)) != 0,  sum(unlist(locs)) != length(grid.list))) stop("Regular and Irregular grids can not be combined. See function interpGrid")
  # If there is more than one grid, intersect them and interpolate them to a common grid
  if (length(grid.list) > 1) {
    grid.list <- intersectGrid(grid.list, type = "temporal", which.return = 1:length(grid.list))
    names(grid.list) <- namesgridlist
    grid.list <- suppressMessages(lapply(grid.list, function(i) interpGrid(i, getGrid(grid.list[[1]]))))
  }
  # Remove any dimensions with a length of 1 from the grids
  grid.list <- lapply(grid.list, function(r) redim(r, drop = TRUE))
  grid.list <- lapply(grid.list, function(r) redim(r, loc = !unique(unlist(locs))))
  if (!unique(unlist(locs))) stop("The implementation of indexGrid for irregular grids is under development.")
  # Member loop preparation - Prepare the loop over the ensemble members
  ns.mem <- lapply(grid.list, function(r) getShape(r)[["member"]])
  if (sum(unlist(ns.mem) - rep(ns.mem[[1]], length(ns.mem))) != 0) stop("Number of members is different")
  n.mem <- unique(unlist(ns.mem))
  # If there is more than one member, check if parallel processing is possible and set up the function to apply to each member
  if (n.mem > 1) {
    parallel.pars <- parallelCheck(parallel, max.ncores, ncores)
    apply_fun <- selectPar.pplyFun(parallel.pars, .pplyFUN = "lapply")
    if (parallel.pars$hasparallel) on.exit(parallel::stopCluster(parallel.pars$cl))
  } else {
    if (isTRUE(parallel)) message("NOTE: Parallel processing was skipped (unable to parallelize one single member)")
    apply_fun <- lapply
  }
  # Member loop
  message("[", Sys.time(), "] Calculating ", index.code, " ...")
  out.m <- apply_fun(1:n.mem, function(m){
    # if (sum(b) == 1 & is.null(baseline) & metadata$indexfun != "agroindexFAO" & metadata$indexfun != "agroindexFAO_tier1") {
    # # Indices from a single variable
    # aggr.arg <- switch(time.resolution,
    #                    "month" = "aggr.m",
    #                    "year" = "aggr.y",
    #                    "climatology" = "clim.fun")
    # fun.call <- switch(time.resolution,
    #                    "month" = "aggregateGrid",
    #                    "year" = "aggregateGrid",
    #                    "climatology" = "climatology")
    # input.arg.list <- list()
    # input.arg.list[["grid"]] <- subsetGrid(grid.list[[1]], members = m)
    # input.arg.list[[aggr.arg]] <- c(list("FUN" = metadata$indexfun), index.arg.list)
    # suppressMessages(do.call(fun.call, input.arg.list))
    # 
    # 
    #  } else {
      # Indices from multiple variables or for baseline methods
      grid.list.aux <- lapply(grid.list, function(x) subsetGrid(x, members = m))
#      print(grid.list.aux)
      # months <- switch(time.resolution,
      #                  "month" = as.list(getSeason(grid.list.aux[[1]])),
      #                  "year" = list(getSeason(grid.list.aux[[1]])),
      #                  "climatology" = list(getSeason(grid.list.aux[[1]])))
      # years <- switch(time.resolution,
      #                 "month" = as.list(unique(getYearsAsINDEX(grid.list.aux[[1]]))),
      #                 "year" = as.list(unique(getYearsAsINDEX(grid.list.aux[[1]]))),
      #                 "climatology" = list(unique(getYearsAsINDEX(grid.list.aux[[1]]))))
      
      if (!is.null(baseline)) {
        baseline.sub <- suppressWarnings(subsetGrid(baseline, members = m))
        if (is.null(index.arg.list[["percent"]]) & is.null(index.arg.list[["value"]])) stop("Baseline provided but percent or value not specified.")
        if (!is.null(index.arg.list[["percent"]]) & !is.null(index.arg.list[["value"]])) {
          warning("Values were given to both percentile and value... value will be ignored (set to NULL)")
          index.arg.list[["value"]] <- NULL
        }
        if (!is.null(index.arg.list[["percent"]])) {
          index.arg.list[["value"]] <- suppressMessages(
            redim(climatology(baseline.sub, 
                              clim.fun = list(FUN = percentile, percent = index.arg.list[["percent"]])), drop = TRUE)[["Data"]])
          index.arg.list[["percent"]] <- NULL
        } else if (!is.null(index.arg.list[["value"]])) {
          index.arg.list[["percent"]] <- suppressMessages(
            redim(climatology(baseline.sub,
                              clim.fun = list(FUN = percentile, value = index.arg.list[["value"]])), drop = TRUE)[["Data"]])
          index.arg.list[["value"]] <- NULL
        }
      }
      # EXCEPTION for FAO INDICES (require lat, dates, and NO temporal subsetting)
      # if (metadata$indexfun %in% c("agroindexFAO", "agroindexFAO_tier1")) {
      #   if (time.resolution != "year") message(index.code, " is calculated yaear by year by definition. argument time.resolution ignored.")
      #   out.aux <- suppressMessages(aggregateGrid(grid.list.aux[[1]], aggr.y = list(FUN = "mean", na.rm = TRUE)))
      #   input.arg.list <- lapply(grid.list.aux, function(d) d[["Data"]])
      #   datess <- as.Date(grid.list.aux[[1]][["Dates"]][["start"]])
      #   datess <- cbind(as.numeric(format(datess, "%Y")), as.numeric(format(datess, "%m")), as.numeric(format(datess, "%d")))
      #   lats <- grid.list.aux[[1]][["xyCoords"]][["y"]]
      #   index.arg.list[["dates"]] <- datess
      #   index.arg.list[["index.code"]] = index.code
      #   latloop <- lapply(1:length(lats), function(l) {
      #     lonloop <- lapply(1:getShape(grid.list.aux[[1]])["lon"], function(lo) {
      #       index.arg.list[["lat"]] <- lats[l] 
      #       do.call(metadata$indexfun, c(lapply(input.arg.list, function(z) z[, l, lo]), index.arg.list))
      #     })
      #     do.call("abind", list(lonloop, along = 0))
      #   })
      
      out.aux <- grid.list.aux[[1]]
          
      # Get indices to construct start and end days after analysis
      idx_list <- get_indices(metadata$indexfun, grid.list.aux, index.arg.list)      
      out.aux$Dates$start <- grid.list.aux[[1]][["Dates"]][["start"]][idx_list$start_idx]
      out.aux$Dates$end <- grid.list.aux[[1]][["Dates"]][["end"]][idx_list$end_idx]
      
      # Extraemos coordenadas y fechas
      lats <- grid.list.aux[[1]]$xyCoords$y
      lons <- grid.list.aux[[1]]$xyCoords$x
      input.arg.list <- lapply(grid.list.aux, function(d) d[["Data"]])
      # Rename variable names according to 'agroclim'
      input.arg.list <- applyArgumentDictionary(input.arg.list)

      if (is.null(index.arg.list[["dates"]])) { #TODO: Comprobar que start y end tienen misma longitud?
        index.arg.list[["dates"]] <- as.Date(grid.list.aux[[1]][["Dates"]][["start"]])
      }
      # Iteramos sobre latitudes
      latloop <- lapply(1:length(lats), function(l) {
        # Iteramos sobre longitudes
        lonloop <- lapply(1:length(lons), function(lo) {
          # Extraemos la serie temporal del punto lat-lon
          point_series_list <- lapply(input.arg.list, function(mat) mat[, l, lo])
          # Aplicamos la función sobre el punto
          result <- tryCatch({
            args_list <- c(point_series_list, index.arg.list)
            do.call(metadata$indexfun, args_list)
#            do.call(get(metadata$indexfun, envir = asNamespace("agroclim")), args_list)
          }, error = function(e) NA)
        })
        do.call("abind", list(lonloop, along = 0))
      })
      
      out.aux[["Data"]] <- unname(aperm(do.call("abind", list(latloop, along = 0)), c(3, 1, 2)))
      attr(out.aux[["Data"]], "dimensions") <- c("time", "lat", "lon")
      

      
      # dates_start <- as.Date(grid.list.aux[[1]][["Dates"]][["start"]])
      # dates_end   <- as.Date(grid.list.aux[[1]][["Dates"]][["end"]])
      # 
      # if (is.null(index.arg.list$start_day) && is.null(index.arg.list$end_day)){
      #   if (index.arg.list$time_scale == "day") {
      #     start_idx <- seq_along(dates_start)
      #     end_idx   <- seq_along(dates_start)
      #   } else if (index.arg.list$time_scale == "month") {
      #     # Extraer el año-mes para cada fecha
      #     year_month <- format(dates_start, "%Y-%m")
      #     # Encontrar los índices del primer día de cada mes
      #     start_idx <- which(!duplicated(year_month))
      #     # Establecer indices del último día del mes restando 1 dia a cada indice. Añadir el último índice (final de los datos)
      #     end_of_month_idx <- start_idx[-1] - 1
      #     end_idx <- c(end_of_month_idx, length(year_month))
      #   } else if (index.arg.list$time_scale == "season") {
      #     start_idx <- 1  # Primer índice disponible
      #     end_idx   <- length(dates_end)  # Último índice disponible
      #   }
      #   
      # } else if (!is.null(index.arg.list$start_day) && !is.null(index.arg.list$end_day)) {
      # 
      #   # Find indices for start and end of seasons
      #   start_idx <- which(format(as.Date(grid.list.aux[[1]][["Dates"]][["start"]]), "%m-%d") == index.arg.list$start_day)
      #   end_idx <- which(format(as.Date(grid.list.aux[[1]][["Dates"]][["end"]]), "%m-%d") == index.arg.list$end_day)
      # 
      #   if(length(start_idx) == 0 || length(end_idx) == 0) {
      #     stop("No seasons found matching the specified start or end day.")
      #   }
      #   # Adjust end_idx if first end_day is before first start_day
      #   if(length(end_idx) > 0 && end_idx[1] < start_idx[1]) {
      #     end_idx <- end_idx[-1]
      #   }
      #   
      #   # Si la útima temporada no abarca todos los datos se pone como fin el último dato
      #   if(length(end_idx) < length(start_idx)){
      #     end_idx <- c(end_idx, length(grid.list.aux[[1]][["Dates"]][["end"]]))
      #   }
      #   
      #   if(!is.null(index.arg.list$time_scale)){
      #   
      #     if (index.arg.list$time_scale == "day") {
      #       # Creamos un vector vacío donde iremos guardando los resultados
      #       indices <- c()
      #       
      #       # Iteramos sobre cada par de índices
      #       for (i in seq_along(start_idx)) {
      #         indices <- c(indices, seq(start_idx[i], end_idx[i]))
      #       }
      #       start_idx <- indices
      #       end_idx <- indices
      #     } else if (index.arg.list$time_scale == "month") {
      #       # Creamos un vector vacío donde iremos guardando los resultados
      #       indices <- c()
      #       
      #       # Iteramos sobre cada par de índices
      #       for (i in seq_along(start_idx)) {
      #         indices <- c(indices, seq(start_idx[i], end_idx[i]))
      #       }
      #       start_indices <- indices
      # 
      #       # Extraer el año-mes para cada fecha
      #       year_month <- format(dates_start[start_indices], "%Y-%m")
      #       # Obtener posiciones dentro de year_month donde cambia el mes
      #       start_of_month_pos <- which(!duplicated(year_month))
      #       end_of_month_pos <- c(start_of_month_pos[-1] - 1, length(year_month))
      #       
      #       # Extraer los valores REALES de índice desde start_idx
      #       start_idx <- start_indices[start_of_month_pos] #TODO: corregir error rename
      #       end_idx <- start_indices[end_of_month_pos]
      #     } 
      #   }
      # }
      

      out.aux

#      } 
      # else {
      #   yg <- lapply(years, function(yi){
      #     mg <- lapply(months, function(mi) {
      #       out.aux <- suppressMessages(climatology(grid.list.aux[[1]]))
      #       grid.list.sub <- lapply(grid.list.aux, function(x) subsetGrid(x, years = yi, season = mi))
      #       input.arg.list <- lapply(grid.list.sub, function(d) d[["Data"]])
      #       if (index.code == "P") names(input.arg.list) <- "var"
      #       input.arg.list <- c(input.arg.list, index.arg.list)
      #       out.aux[["Data"]] <- unname(do.call(metadata$indexfun, input.arg.list))
      #       attr(out.aux[["Data"]], "dimensions") <- c("lat", "lon")
      #       out.aux
      #     })
      #     tryCatch({bindGrid(mg, dimension = "time")}, error = function(err){unlist(mg, recursive = FALSE)})
      #   })
      #   tryCatch({bindGrid(yg, dimension = "time")}, error = function(err){unlist(yg, recursive = FALSE)})
      # }
#     }
      
  })
  out <- suppressMessages(suppressWarnings(bindGrid(out.m, dimension = "member")))
  out[["Variable"]] <- list("varName" = index.code, 
                            "level" = out[["Variable"]][["level"]])
  attr(out[["Variable"]], "description") <- metadata$description
  attr(out[["Variable"]], "units") <- metadata$units
  attr(out[["Variable"]], "longname") <- metadata$longname
  message("[", Sys.time(), "] Done")
  return(out)
}


#' @title List all available Indices
#' @description Print a table with a summary of the available indices
#' @return Print a table on the screen with the following columns:
#' \itemize{
#' \item \strong{code}: Code of the index. This is the character string used as input value
#' for the argument \code{index.code} in \code{\link{indexGrid}}
#' \item \strong{longname}: Long description of the index
#' \item \strong{index.fun}: The name of the internal function used to calculate it
#' \item \strong{tn, tx, tm, pr}: A logical value (0/1) indicating the input variables required for index calculation
#' \item \strong{units}: The units of the index (when different from those of the input variable)
#' }
#' @author J. Bedia, M. Iturbide
#' @export
indexShow <- function() {
  read.master()
}



#' @keywords internal
#' @importFrom magrittr %>%
#' @importFrom utils read.table
read.master <- function() {
  read.table(file.path(getwd(), "inst", "master"),
             header = TRUE,
             sep = ";",
             stringsAsFactors = FALSE,
             na.strings = "")

  # TODO: Habilitar cuando termine el desarrollo y borrar el código anterior de trabajar en local 
  # system.file("master", package = "climate4R.indices") %>% read.table(header = TRUE,
  #                                                                     sep = ";",
  #                                                                     stringsAsFactors = FALSE,
  #                                                                     na.strings = "")
}


# TODO: Añadir funcion para editar units en fecha y añadir en agroclimGrid() aviso de WARNING: This function 
# works with dates in the format XXXX UTC. The input data does not match this format and will be processed as UTC.
# Please convert your dates beforehand if necessary. See XXX for details.


#' Apply Argument Dictionary for agroclim Functions
#'
#' This helper function processes argument lists for functions in the `agroclim` package
#' that do not follow the standard `agroclimGrid` naming convention. It maps certain
#' parameter names to the expected ones and preserves other arguments unchanged.
#'
#' @param args_list A named list of arguments intended for an `agroclim` function.
#' @return A named list where recognized argument names have been mapped according
#'   to the internal dictionary (`mn` -> `tn`, `mx` -> `tx`) and all other arguments
#'   are returned unchanged.
#' @details This function is primarily used internally to standardize input argument
#'   names before calling `agroclim` functions, ensuring compatibility with functions
#'   that expect `agroclimGrid` naming conventions.
#' @export
applyArgumentDictionary <- function(args_list) {
  name_map <- c(mn = "tn", mx = "tx")
  
  # Filtrar solo las que existen en args_list
  existing_keys <- name_map[name_map %in% names(args_list)]
  
  renamed <- list()
  if (length(existing_keys) > 0) {
    renamed <- setNames(args_list[existing_keys], names(existing_keys))
  }
  
  others <- args_list[setdiff(names(args_list), name_map)]
  
  c(renamed, others)
}


#' Get Indices for Time Periods in Grid Data
#'
#' This helper function calculates start and end indices corresponding to
#' a specified time range or season for a grid of climate data. It handles
#' different types of functions and time scales, including full calendar
#' years, seasonal ranges, days, and months.
#'
#' @param indexfun A character string indicating the index function to be applied
#'   (e.g., "event_prob_teo", "event_prob_emp", or others).
#' @param grid.list.aux A list of grid data objects containing date information
#'   under `Dates$start` and `Dates$end`.
#' @param index.arg.list A named list of arguments controlling the selection of
#'   indices. Expected elements may include:
#'   \describe{
#'     \item{start_day}{Start day for seasonal ranges (format "MM-DD").}
#'     \item{end_day}{End day for seasonal ranges (format "MM-DD").}
#'     \item{target_date}{Specific date for filtering (day, month, or year).}
#'     \item{time_scale}{Time scale of the index ("day", "month", "year", "season").}
#'   }
#' @return A list with two elements:
#'   \describe{
#'     \item{start_idx}{Start index (or indices) corresponding to the specified period.}
#'     \item{end_idx}{End index (or indices) corresponding to the specified period.}
#'   }
#' @details
#' The function adjusts indices based on the type of index function and time scale.
#' For event probability functions ("event_prob_teo", "event_prob_emp"), it can
#' filter by a target date or by complete seasons. For other functions, it
#' supports day, month, and seasonal aggregations. The function ensures that
#' indices are consistent, even if the first season end date precedes the first
#' start date or if there are missing seasonal boundaries.
#'
#' @export
get_indices <- function(indexfun, grid.list.aux, index.arg.list) {
  
  if(indexfun %in% c("event_prob_teo", "event_prob_emp")){
    
    target_date <- index.arg.list$target_date
    
    if (!is.null(target_date)) {
      # Filter based on timescale
      if (index.arg.list$time_scale == "day") {
        indices <- which(format(dates, "%m-%d") == target_date)
      } else if (index.arg.list$time_scale == "month") {
        indices <- which(format(dates, "%m") == target_date)
      } else if (index.arg.list$time_scale == "year") {
        indices <- which(format(dates, "%Y") == target_date)
      }

      if (length(indices) == 0) {
        warning("No data for specified target_date and time_scale.")
        return(NA)
      }
      
      start_idx <- indices[1]
      end_idx   <- indices[length(indices)]
      
    } else {
    
      # ONLY COMPLETE SEASONS
      dates_start <- as.Date(grid.list.aux[[1]][["Dates"]][["start"]])
      dates_end   <- as.Date(grid.list.aux[[1]][["Dates"]][["end"]])
      
      # Find indices for start and end of seasons
      start_idx <- which(format(as.Date(grid.list.aux[[1]][["Dates"]][["start"]]), "%m-%d") == index.arg.list$start_day)
      end_idx <- which(format(as.Date(grid.list.aux[[1]][["Dates"]][["end"]]), "%m-%d") == index.arg.list$end_day)
      
      if (length(start_idx) == 0 || length(end_idx) == 0) {
        stop("No matching dates found for the specified season start or end day.")
      }
      
      # Adjust end_idx if first end_day is before first start_day
      if (end_idx[1] < start_idx[1]) {
        end_idx <- end_idx[-1]
      }
      
      # Adjust start_idx if there is no endday for the last season
      if(length(start_idx) > 0 && length(start_idx) > length(end_idx)) {
        start_idx <- start_idx[1:length(end_idx)]
      }
      
      start_idx <- start_idx[1]
      end_idx   <- end_idx[length(end_idx)]
    }
    
  } else {
    
    dates_start <- as.Date(grid.list.aux[[1]][["Dates"]][["start"]])
    dates_end   <- as.Date(grid.list.aux[[1]][["Dates"]][["end"]])
    
    if (is.null(index.arg.list$start_day) && is.null(index.arg.list$end_day)) {
      
      if (index.arg.list$time_scale == "day") {
        start_idx <- seq_along(dates_start)
        end_idx   <- seq_along(dates_start)
        
      } else if (index.arg.list$time_scale == "month") {
        year_month <- format(dates_start, "%Y-%m")
        start_idx <- which(!duplicated(year_month))
        end_of_month_idx <- start_idx[-1] - 1
        end_idx <- c(end_of_month_idx, length(year_month))
        
      } else if (index.arg.list$time_scale == "season") {
        start_idx <- 1
        end_idx   <- length(dates_end)
      }
      
    } else if (!is.null(index.arg.list$start_day) && !is.null(index.arg.list$end_day)) {
      
      start_idx <- which(format(as.Date(grid.list.aux[[1]][["Dates"]][["start"]]), "%m-%d") == index.arg.list$start_day)
      end_idx <- which(format(as.Date(grid.list.aux[[1]][["Dates"]][["end"]]), "%m-%d") == index.arg.list$end_day)
      
      if(length(start_idx) == 0 || length(end_idx) == 0) {
        stop("No seasons found matching the specified start or end day.")
      }
      
      if(length(end_idx) > 0 && end_idx[1] < start_idx[1]) {
        end_idx <- end_idx[-1]
      }
      
      if(length(end_idx) < length(start_idx)) {
        end_idx <- c(end_idx, length(grid.list.aux[[1]][["Dates"]][["end"]]))
      }
      
      if(!is.null(index.arg.list$time_scale)) {
        
        if (index.arg.list$time_scale == "day") {
          indices <- unlist(mapply(seq, start_idx, end_idx))
          start_idx <- indices
          end_idx <- indices
          
        } else if (index.arg.list$time_scale == "month") {
          indices <- unlist(mapply(seq, start_idx, end_idx))
          start_indices <- indices
          
          year_month <- format(dates_start[start_indices], "%Y-%m")
          start_of_month_pos <- which(!duplicated(year_month))
          end_of_month_pos <- c(start_of_month_pos[-1] - 1, length(year_month))
          
          start_idx <- start_indices[start_of_month_pos]
          end_idx <- start_indices[end_of_month_pos]
        }
      }
    }
  }
  return(list(start_idx = start_idx, end_idx = end_idx))
}


