lasarsmodelClass <- if (requireNamespace('jmvcore', quietly=TRUE)) R6::R6Class(
  "lasarsmodelClass",
  inherit = lasarsmodelBase,
  private = list(
    
    .run = function() {
      
      #CAPTURE INPUT VARIABLES####
      data <- self$data
      response <- self$options$response
      subject <- self$options$subject
      latent_state <- self$options$latent_state
      direction <- self$options$direction
      estDirectPref <- self$options$estDirectPref
      rev_label <- self$options$rev_label
      resp_opts <- self$options$resp_opts
      subj_est_table <- self$options$subj_est_table
      
      #LOADING CHECKS/ERRORS####
      if (check_required_inputs(self$options))
        return()
      if (!check_response_options(self))
        return()
      if (!check_direction_requirements(self,
                                       direction_required = self$options$estDirectPref == TRUE,
                                       dir_var_name = 'direction',
                                       rev_label_name = 'rev_label'))
        return()
      if (!check_latent_states(self))
        return()
      

      if (is.factor(data[[response]])) {
        converted <- suppressWarnings(
          as.numeric(as.character(data[[response]]))
        )
        if (any(is.na(converted) & !is.na(data[[response]]))) {
          stop("Response values must have numeric labels.")
        }
        data[[response]] <- converted
      }
      
      #RUN OPTIM####
      #Check if there is anything in the results table yet
      if(is.null(self$results$resultsTable$state)){
        
        results_df <- lasars::run_lasars(
          data = data,
          resp_opts = resp_opts,
          est_directPref = estDirectPref,
          subject_colname = subject, 
          response_colname = response, 
          latentState_colname = latent_state,
          direction_colname = direction,
          rev_score_id = rev_label,
          sampling_method = "mle"
        )

        self$results$resultsTable$setState(results_df)
        
      } else{
        results_df <- self$results$resultsTable$state
      }
      
      #SUBJ-LEVEL ESTS####
      if(subj_est_table){
        fill_subject_results_table(self$results$resultsTable, results_df)
      }
      
      
      ##DESCRIPTIVES####
      #Remove non-converging subjects
      nc_ps <- results_df$subject[results_df$convergence != 'Success']
      og_results_df <- results_df
      results_df <- results_df[!results_df$subject %in% nc_ps, ]
      
      if(length(nc_ps) != 0){
        nonconverg_notice <- jmvcore::Notice$new(options=self$options, name='dynamicNotice')
        nonconverg_notice$setContent(paste0('Estimates from ', length(nc_ps), ' subject(s) removed from Descriptive and Correlation analyses due to convergence concerns.'))
        self$results$insert(1, nonconverg_notice)
      }
      
      #Latent State Descripts
      mu_rows <- colnames(results_df)[grepl("mu", colnames(results_df))]
      fill_descriptive_table(
        self$results$mu_desc,
        results_df,
        mu_rows,
        note_key = "mu_note",
        note_text = "Group-level estimates calculated from subject-level fits"
      )
       
      #Response Style Descripts
      rs_rows <- setdiff(
        colnames(results_df),
        c("subject", "convergence", grep("mu", colnames(results_df), value = TRUE))
      )
      fill_descriptive_table(
        self$results$rs_desc,
        results_df,
        rs_rows,
        note_key = "rs_note",
        note_text = "Group-level estimates calculated from subject-level fits"
      )
      
      #GG_PAIRS PLOT####
      #Make plot data
      plotData <- results_df[, c("subject", grep("mu.", colnames(results_df), value = TRUE))]
      
      #Do some jamovi stuff
      image <- self$results$pairs_plot
      image$setState(plotData)
      
      if(self$options$ls_plot){
        self$results$pairs_plot$setVisible(visible=TRUE)
      }
      
      #SUBJ-LEVEL JAMOVI FILE####
      if (self$options$get_subj_ests) {
        #Retrieve the option object
        option <- self$options$option('get_subj_ests')
        
        #Check for compatibility
        if (is.null(option$perform))
          return()
        
        #Call $perform() with a callback
        option$perform(function(action) {
          list(
            data = og_results_df,
            title = 'Subject-level Results'
          )
        })
      }
      
    }, #<- end of run brackets!
    
    #PLOTTING FUNCTION
    .pairsplot=function(image, ...) {
      plotData <- image$state
      if (is.null(plotData))
        return()
      build_pairs_plot(plotData)
    })
)
