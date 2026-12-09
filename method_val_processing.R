## ---------------------------------------------------------
## method_val_processing.R 
##
## Purpose: Automate method validation input, 
##              calculations, formatting, and output
## Author: Alicia Melotik
## Date Created: 11/3/2025
## Date Modified: 11/23/2026
## ---------------------------------------------------------

# NOTE ON LINEARITY:
###   always forcing intercept through origin
###   always linear curve with no weight
###   range usually (always?) 0.05-100 ng/mL or 50-100,000 ng/L


#include functions and libraries from header file
#source("processing_header.R") #for testing changes locally
source("https://raw.githubusercontent.com/azachrit/LC-MS_Workflow/refs/heads/main/processing_header.R")

slope_calcs <- function(all_data, mapping) {
  analytes <- mapping[["Analyte"]]
  istds <- mapping[["ISTD"]]
  
  #blanks removed data
  caldata <- all_data %>% filter(Level > 0)
  
  #data frames for desired peak areas and relative response data
  native_summary <- caldata %>%
    group_by(Level) %>%
    summarise(
      across(all_of(analytes), ~ mean(as.numeric(.x), na.rm = TRUE))
    ) %>%
    ungroup()
  istd_summary <- caldata %>%
    group_by(Level) %>%
    summarise(
      across(all_of(istds), ~ mean(as.numeric(.x), na.rm = TRUE))
    ) %>%
    ungroup()

  RR_summary <- native_summary / istd_summary
  RR_summary[, 1] <- native_summary[, 1] #fix the first column to contain the levels, not level / level
  
  #need to use all points RR, not just avgs, for slope calculation:
  RR_all <- caldata[analytes] / caldata[istds]
  RR_all[is.infinite(as.matrix(RR_all))] <- NA
  
  # Add the Level column back
  RR_all <- cbind(Level = caldata$Level, RR_all)
  
  #set up empty matrix to hold slopes
  slopes <- matrix(nrow = 2, ncol = ncol(native_summary) - 1, dimnames = list(c("Slope", "R2"), mapping[["Analyte"]]))
  
  #loop through each analyte to calculate each slope and create plot
  for (analyte in mapping[["Analyte"]]) {
    #extract current data into a tibble
    df_summary <- tibble(
      Level = RR_all[["Level"]],
      RR = RR_all[[analyte]]
    )
    
    #linear model regression from Alison's draft r script
    cal_reg <- lm(RR ~ 0 + Level, data = df_summary, na.action = na.omit) ## added "0 +" forces line through origin 
    
    #Plot Cal Curve data & Regression Line
    ggplot(df_summary, aes(Level, RR))+
          geom_point()+
          geom_smooth(method = lm, formula = y ~ 0 + x)+
          labs(title = paste(analyte, "Regression"))+
          theme_classic()
    
    slope <- coef(cal_reg)[["Level"]]
    r2 <- summary(cal_reg)$r.squared
    
    # Save slope and r^2 results in list
    slopes[, analyte] <- c(slope, r2)
  }
  
  list(slopes_df = slopes, 
       native_avg_df = native_summary, 
       ISTD_avg_df = istd_summary, 
       RR_df = RR_summary)
}

variation_calcs <- function(all_data, mapping) {
  #avg already calculated above in slope func, move to somewhere where it can be accessed here?
  replicate_data <- all_data %>% filter(Level == 1)
  num_samples <- nrow(replicate_data)
  
  native_var_df <- tibble(
    Analyte = mapping[["Analyte"]]
  ) %>%
    rowwise() %>%
    mutate(
      Average = mean(replicate_data[[Analyte]], na.rm = TRUE), #(na.rm means remove NA values if any present)
      Std_Dev = sd(replicate_data[[Analyte]], na.rm = TRUE),
      RSD = (Std_Dev / Average) * 100
    ) %>%
    ungroup()
  
  #repeat with ISTDs
  ISTD_var_df <- tibble(
    Analyte = mapping[["Analyte"]],
    ISTD = mapping[["ISTD"]]
  ) %>%
    rowwise() %>%
    mutate(
      Average = mean(replicate_data[[ISTD]], na.rm = TRUE),
      Std_Dev = sd(replicate_data[[ISTD]], na.rm = TRUE),
      RSD = (Std_Dev / Average) * 100
    ) %>%
    select(-ISTD) %>%
    ungroup()
  
  #format tables to have analytes lengthwise
  native_var_df <- native_var_df %>% 
    pivot_longer(cols = c(Average, Std_Dev, RSD), names_to = "1 ng/ml Native", values_to = "value") %>%
    pivot_wider(names_from = Analyte, values_from = value)

  ISTD_var_df <- ISTD_var_df %>% 
    pivot_longer(cols = c(Average, Std_Dev, RSD), names_to = "1 ng/ml ISTD", values_to = "value") %>%
    pivot_wider(names_from = Analyte, values_from = value)
  
  list(native_var_df = native_var_df, ISTD_var_df = ISTD_var_df)
} 

conc_calcs <- function(all_data, slopes_df, LOD_conc, mapping) {
  #measured conc = RR/slope
  #### currently doing it exactly like 7/22 and 8/22 examples: 
  ####       not using avgs and only using blanks and samples of chosen level (sample_conc)###
  replicate_data <- all_data %>% filter(Level == 0 | Level == LOD_conc)
  
  analytes <- mapping[["Analyte"]]
  
  #get slope row & replicate RRs, then divide each by corresponding slope
  slope <- as.numeric(slopes_df["Slope", analytes])
  conc_df <- replicate_data[mapping[["Analyte"]]] / replicate_data[mapping[["ISTD"]]]
  conc_df <- sweep(conc_df, 2, slope, '/') #margin 2 means it goes by columns
  
  #insert the levels back into the dataframe as first column
  conc_df <- cbind(replicate_data[, 1], conc_df)
  colnames(conc_df)[1] <- colnames(replicate_data)[1]
  
  return (conc_df)
}

accuracy_calcs <- function(slopes, native_avg, ISTD_avg, mapping) {
  #measured conc and percent differences
  accuracy_table <- tibble(
    Analyte = mapping[["Analyte"]]
  ) %>%
    rowwise() %>%
    mutate(
      Relative_Response = (native_avg[[1, Analyte]] / ISTD_avg[[1, Analyte]]),
      Measured_Conc = (Relative_Response / slopes[[1, Analyte]]),
      Percent_Difference = (Measured_Conc - 1) / ((Measured_Conc + 1)/2) * 100
    ) %>%
    ungroup()
  
  accuracy_df <- accuracy_table %>% 
    pivot_longer(cols = c(Relative_Response, Measured_Conc, Percent_Difference), names_to = "Accuracy", values_to = "value") %>%
    pivot_wider(names_from = Analyte, values_from = value)
  
  return (accuracy_df)
}

LOB_calcs <- function(conc_df, mapping) {
  #LoB = avg conc. + (1.645 * std dev of blank replicates)
  replicate_data <- conc_df %>% filter(Level == 0)

  #if additional blanks, just take the ones named standardly
  if (nrow(replicate_data) > 7) {
    blank_indices <- grep("blank replicate [1-7]", rownames(replicate_data), ignore.case = TRUE)
    if (length(blank_indices) > 0) {
      replicate_data <- replicate_data[blank_indices, ]
    }
  }
  
  LOB_table <- tibble(
    Analyte = mapping[["Analyte"]]
  ) %>%
    rowwise() %>%
    mutate(
      avg  = mean(replicate_data[[Analyte]], na.rm = TRUE), #(na.rm means remove NA values if any present)
      sd   = sd(replicate_data[[Analyte]],   na.rm = TRUE),
      LOB = avg + (1.645 * sd)
    ) %>%
    ungroup()
  #transpose so analytes as column names
  LOB_df <- LOB_table %>% pivot_longer(cols = c(avg, sd, LOB), names_to = "blanks", values_to = "value") %>%
    pivot_wider(names_from = Analyte, values_from = value)

  return (LOB_df)
}

LOD_LOQ_calcs <- function(conc_df, LOB_df, LOD_conc, mapping) {
  #LoD = LoB + (1.645 * std dev of chosen replicates)
  replicate_data <- conc_df %>% filter(Level == LOD_conc)

  LOD_table <- tibble(
    Analyte = mapping[["Analyte"]]
  ) %>%
    rowwise() %>%
    mutate(
      avg  = mean(replicate_data[[Analyte]], na.rm = TRUE),
      sd   = sd(replicate_data[[Analyte]],   na.rm = TRUE),
      LOD = LOB_df[[3, Analyte]] + (1.645 * sd),
      LOQ = pmax(LOD * 3, 0.025)
    ) %>%
    ungroup()
  #transpose so analytes are column names and metrics are rows
  title <- paste(LOD_conc * 1000, "ng/L")
  LOD_df <- LOD_table %>% 
    pivot_longer(cols = c(avg, sd, LOD, LOQ), names_to = title, values_to = "value") %>%
    pivot_wider(names_from = Analyte, values_from = value)

  return (LOD_df)
}

main <- function() {
  ### ----Authenticate to Google Drive-------- ###
  googledrive::drive_auth()
  
  sd_meta <- shared_drive_get("SWEL Lab")
  file_md <- download_file(sd_meta, "Method Validations", "Raw Method Validations", "method validation")
  temp_file <- file_md[[1]]
  file_id <- file_md[[2]]
  file_name <- file_md[[3]]
  
  on.exit(unlink(temp_file), add = TRUE)
  
  raw_data <- readWorkbook(temp_file, sheet = 1) #raw data currently in sheet 1
  all_data <- read_into_dataframe(raw_data)
  
  mapping_vars <- get_shared_vars(all_data, FALSE) 
  mapping <- mapping_vars$mapping
  analytes <- mapping[["Analyte"]]
  istds <- mapping[["ISTD"]]
  
  #perform relevant operations on data using functions
  slope_res <- slope_calcs(all_data, mapping)
  var_res <- variation_calcs(all_data, mapping)
  
  accuracy_df <- accuracy_calcs(slope_res$slopes_df, var_res$native_var_df, var_res$ISTD_var_df, mapping)
  
  #ASK FOR CONC TO CALCULATE LOD WITH
  LOD_conc <- NA
  while (is.na(LOD_conc)) {
    LOD_conc <- readline(prompt = "Enter a replicate level (ng/L) to use for LOD/LOQ calculations: ")
    LOD_conc <- suppressWarnings(as.numeric(LOD_conc))
    if (is.na(LOD_conc)) next
    
    LOD_conc <- LOD_conc / 1000.0
    level_options <- unique(unlist(all_data[["Level"]]))
    if (!(LOD_conc %in% level_options)) {
      print("Error: Please enter a target/level present in the data")
      print("Choices (in ng/L): ")
      print(unique(unlist(lapply(level_options, function(x) x * 1000))))
      LOD_conc <- NA
    }
  }
  
  #using chosen replicates, calculate concentrations, LOB, LOD, and LOQ
  conc_df <- as.data.frame(conc_calcs(all_data, slope_res$slopes_df, LOD_conc, mapping))
  LOB_df <- LOB_calcs(conc_df, mapping)
  LOD_LOQ_df <- LOD_LOQ_calcs(conc_df, LOB_df, LOD_conc, mapping)
  
  #for formatting, store matrices shapes dimensions in variables
  num_analytes <- length(analytes)
  num_levels <- nrow(slope_res$native_avg_df)
  
  ##########################################################
  #### CALCULATIONS DONE, NOW WRITE DATA TO EXCEL SHEET ####
  ##########################################################
  
  #set up global style formatting for workbook
  wb <- loadWorkbook(temp_file, na.convert = FALSE)
  modifyBaseFont(wb, fontName = "Times New Roman")
  options("openxlsx.numFmt" = "0.00")

  hs1 <- createStyle(halign = "justify", textDecoration = "Bold", fontName = "Calibri", fontColour = "black", fgFill = "#e3e1e5")
  flag_style <- createStyle(fgFill = "#fa8f8f") 
  
  #add relevant data to temp file through openxlsx workbook
  addWorksheet(wb, "Condensed Data")
  writeData(wb, "Condensed Data", all_data[analytes], rowNames = TRUE, headerStyle = hs1)
  writeData(wb, "Condensed Data", all_data[istds], rowNames = FALSE, startCol = num_analytes + 3, headerStyle = hs1)

  sheet <- "Peak Areas"
  addWorksheet(wb, sheet)
  # Layout: order on the sheet, with number format per table
  tables <- list(
    list(key = "native", df = slope_res$native_avg_df, title = "Avg Native Peak Areas", fmt = "0.00",   flag = FALSE),
    list(key = "ISTD",   df = slope_res$ISTD_avg_df,   title = "Avg ISTD Peak Areas",   fmt = "0.00", flag = FALSE),
    list(key = "RR",     df = slope_res$RR_df,         title = "Relative Reponse",      fmt = "0.00",   flag = FALSE)
    )
  write_sheet(wb, sheet, tables, header_style = hs1)
  

  sheet <- "Variations"
  addWorksheet(wb, sheet)
  
  # Layout: order on the sheet, with number format per table
  tables <- list(
    list(key = "native",     df = var_res$native_var_df, title = "1 ng/ml Native", fmt = "0.00", rowNames = FALSE,
         flags = list(list(mask = var_res$native_var_df[3, -1] > 10, style = flag_style))),
    list(key = "ISTD",       df = var_res$ISTD_var_df,      title = "1 ng/ml ISTD", fmt = "0.00", rowNames = FALSE,
         flags = list(list(mask = var_res$ISTD_var_df[3, -1] > 10, style = flag_style))),
    list(key = "accuracy",   df = accuracy_df,   title = "Accuracy",         fmt = "0.00", rowNames = FALSE, flag = FALSE)
    )
  write_sheet(wb, sheet, tables, start_row = 1, flag_row = 2, header_style = hs1)
  
  addWorksheet(wb, "Conc Calcs")
  writeData(wb, "Conc Calcs", conc_df, rowNames = TRUE, headerStyle = hs1)
  
  addWorksheet(wb, "LOB LOD")
  writeData(wb, "LOB LOD", LOB_df, headerStyle = hs1)
  writeData(wb, "LOB LOD", LOD_LOQ_df, startRow = length(rownames(LOB_df)) + 4, headerStyle = hs1)
  
  addWorksheet(wb, "Slope and R")
  writeData(wb, "Slope and R", slope_res$slopes_df, rowNames = TRUE, headerStyle = hs1)
  
  rsq_coords <- which(slope_res$slopes_df[2, ] < 0.99, arr.ind = TRUE)
  if (length(rsq_coords) > 0) {
    addStyle(wb, "Slope and R", style = flag_style, 
             rows = 3, cols = rsq_coords + 1, gridExpand = FALSE, stack = TRUE)
  }
  
  #adjust all column widths so they're readable
  #first sheet is always raw data (for now)
  walk(names(wb), function(sheet_name) {
    if (sheet_name == names(wb)[1]) {
      names(wb)[[1]] <<- "Raw Data"
    } else {
      num_cols <- ncol(readWorkbook(wb, sheet = sheet_name, colNames = FALSE, rows = 1)) + 1
      setColWidths(wb, sheet = sheet_name, cols = 1:num_cols, widths = "auto")
    }
  })

  #using google drive library (already imported), update file that raw data was pulled from
  #save and upload excel file to shared SWEL drive
  saveWorkbook(wb, temp_file, overwrite = TRUE)
  LCMS_folder <- drive_find(pattern = "LC-MS/MS", shared_drive = "SWEL Lab", type = "folder")
  subfolder <- drive_find(
    q = sprintf("'%s' in parents and name = '%s' and mimeType = 'application/vnd.google-apps.folder'", LCMS_folder$id[1], "Method Validations"),
    shared_drive = "SWEL Lab"
  )
  subfolder2 <- drive_find(
    q = sprintf("'%s' in parents and name = '%s' and mimeType = 'application/vnd.google-apps.folder'", subfolder$id[1], "Processed Method Validations"),
    shared_drive = "SWEL Lab"
  )
  
  processed_name <- paste0("Processed ", file_name)
  drive_upload(media = temp_file, path = subfolder2$id[1], name = processed_name)
  
  #####################################
  ### upload data to tracking sheet ###
  #####################################
  tracking_file_name <- "Tracking Sheet Draft.xlsx"
  tracking_file <- drive_get(path = tracking_file_name, shared_drive = sd_meta)
  if (nrow(tracking_file) == 0) {
    message("Tracking Sheet not found in Drive. Please check the name and try again.")
    next
  }
  
  temp_tracking <- tempfile(fileext = ".xlsx")
  on.exit(unlink(temp_tracking), add = TRUE)
  drive_download(as_id(tracking_file$id[1]), path = temp_tracking, overwrite = TRUE)
  
  tracking_wb <- loadWorkbook(temp_tracking, na.convert = FALSE)
  tracking_df <- readWorkbook(temp_tracking, sheet = 1)
  
  user <- drive_user()
  new_data <- data.frame("File.Name" = processed_name, "Method.Val" = processed_name, "Analyst.Name" = user$displayName, "Analyst.Email" = user$emailAddress, "Date" = Sys.Date())
  tracking_df <- rbind(tracking_df, new_data)
  
  writeData(tracking_wb, 1, tracking_df)
  
  saveWorkbook(tracking_wb, temp_tracking, overwrite = TRUE)
  drive_update(file = as_id(tracking_file$id[1]), media = temp_tracking)
}

main()
