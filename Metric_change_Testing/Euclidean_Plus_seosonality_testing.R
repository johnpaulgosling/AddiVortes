package_path <- 'C:\\Users\\jd191252\\Downloads\\AddiVortes'
pkgload::load_all(package_path, export_all=FALSE, debug=FALSE)

seed <- 123L
horizon <- 480L
period <- 12L
n_train <- 800L
n_test <- 300L
noise_sd <- 0.5
m <- 200L
total_iter <- 2000L
burn_in <- 1000L
thin <- 1L
n_chains <- 8L
max_workers <- 8L
n_reps <- 1L
scenarios <- c('Additive', 'Amplitude', 'Phase', 'No_season', 'Peaks', 'Complex')
protocols <- 'Interpolation'
out_dir <- 'AV_mixed_seasonality'
make_plots <- TRUE
stopifnot(horizon %% period == 0, horizon >= 6 * period, period >= 4,
          n_train > 10, n_test > 10, total_iter > burn_in,
          thin >= 1, (total_iter - burn_in) >= thin,
          n_chains >= 1, max_workers >= 1, n_reps >= 1)
if (make_plots) library(ggplot2)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

phase <- function(t) 2 * pi * (t %% period) / period
wrap_phase <- function(a) (a + pi) %% (2 * pi) - pi
seasonal_peak <- function(u, peak, width) {
  distance <- abs((u - peak + 0.5) %% 1 - 0.5)
  pmax(0, 1 - distance / width)^2
}
nonseasonal <- function(d) {
  2 * sin(pi * d$x1) + 1.5 * d$x2 * d$x3 + 0.8 * d$t / horizon
}
seasonal <- function(d, scenario) {
  a <- phase(d$t)
  z <- d$t / horizon
  switch(scenario,
    Additive = 1.5 * sin(a),
    Amplitude = (1.5 + 1.1 * d$x1) * sin(a) + 0.7 * d$x2 * cos(2*a),
    Phase = 1.5 * sin(a + 1.8*d$x1 + 1.4*z),
    No_season = rep(0, nrow(d)),
    Peaks = {
      u <- (d$t %% period) / period
      months <- (seq_len(period) %% period) / period
      peak1 <- seasonal_peak(u, 0.25, 0.25) -
        mean(seasonal_peak(months, 0.25, 0.25))
      peak2 <- seasonal_peak(u, 0.75, 0.20) -
        mean(seasonal_peak(months, 0.75, 0.20))
      (2 + 0.6*d$x1) * peak1 + (0.8 + 0.4*d$x2) * peak2
    },
    Complex = 0.8 * sin(a) + 0.5 * cos(2*a) + 0.3 * sin(3*a),
    stop('Unknown scenario'))
}
truth <- function(d, scenario) nonseasonal(d) + seasonal(d, scenario)

draw_data <- function(n, times) {
  data.frame(t = times[sample.int(length(times), n, replace = TRUE)],
             x1 = runif(n,-1,1), x2 = runif(n,-1,1),
             x3 = runif(n,-1,1), x4 = runif(n,-1,1),
             error = rnorm(n, 0, noise_sd))
}

features <- function(d) {
  x <- as.matrix(d[, c('x1','x2','x3','x4')])
  a <- phase(d$t)
  theta <- wrap_phase(a)
  list(
    'AV-Linear' = list(x = cbind(x, time=d$t), metric = 'E'),
    'AV-Raw-Phase' = list(x = cbind(x, time=d$t, theta=theta), metric = 'E'),
    'AV-Circular' = list(x = cbind(x, cos_phase=cos(a), sin_phase=sin(a)), metric = 'E'),
    'AV-Native-Circular' = list(x = cbind(x, theta=theta), metric = c(0,0,0,0,1)),
    'AV-Linear-Circular' = list(x = cbind(x, time=d$t, cos_phase=cos(a), sin_phase=sin(a)), metric = 'E'),
    'AV-Cylinder' = list(x = cbind(x, time=d$t, theta=theta), metric = c(0,0,0,0,0,1)),
    'AV-Helix' = list(x = cbind(x, axial=d$t/period, cos_phase=cos(a), sin_phase=sin(a)), metric = 'E')
  )
}

profile_grid <- function(times) {
  cycles <- sort(unique((times-1L) %/% period))
  complete <- cycles[vapply(cycles, function(k) {
    all((k*period + seq_len(period)) %in% times)
  }, logical(1))]
  if (!length(complete)) stop('No complete cycle in the test time range')
  selected <- complete[unique(round(seq(1,length(complete),length.out=min(3,length(complete)))))]
  d <- expand.grid(month=seq_len(period), cycle=selected,
                   x1=c(-0.8,0,0.8), x2=c(-0.5,0.5),
                   KEEP.OUT.ATTRS=FALSE)
  d$t <- d$cycle*period + d$month
  d$x3 <- 0.25; d$x4 <- 0
  d$profile <- interaction(d$cycle,d$x1,d$x2,drop=TRUE)
  d
}
centre_profile <- function(v, group) v - ave(v, group, FUN=mean)

fit_chain <- function(stream, train_x, y, xp, metric, m, total_iter, burn_in, thin) {
  assign('.Random.seed', stream, envir=.GlobalEnv)
  fit <- AddiVortes::AddiVortes(y=y, x=train_x, m=m,
    totalMCMCIter=total_iter, mcmcBurnIn=burn_in, thinning=thin,
    metric=metric, Omega=1, LambdaRate=3, InitialSigma='Naive', showProgress=FALSE)
  p <- as.numeric(stats::predict(fit, xp, showProgress=FALSE))
  stopifnot(length(p)==nrow(xp), all(is.finite(p)))
  p
}

make_streams <- function(s, n) {
  set.seed(s, kind="L'Ecuyer-CMRG", normal.kind="Inversion", sample.kind="Rejection")
  ans <- vector('list', n)
  ans[[1L]] <- .Random.seed
  if (n > 1L) for (i in 2:n) ans[[i]] <- parallel::nextRNGStream(ans[[i-1L]])
  ans
}

score <- function(actual,pred) {
  c(RMSE=sqrt(mean((actual-pred)^2)), MSE=mean((actual-pred)^2),
    MAE=mean(abs(actual-pred)))
}

make_comparison_figures <- function(pred_data, profiles, model_names,
                                    scenario, protocol, folder) {
  scatter <- do.call(rbind, lapply(model_names, function(nm) {
    data.frame(Truth=pred_data$Truth, Prediction=pred_data[[nm]], Model=nm)
  }))
  scatter$Model <- factor(scatter$Model, levels=model_names)
  p <- ggplot(scatter, aes(Truth, Prediction)) +
    geom_abline(intercept=0, slope=1, colour='black', linetype='dashed') +
    geom_point(colour='#0072B2', alpha=0.35, size=0.6) +
    facet_wrap(~Model, ncol=2) + coord_equal() + theme_bw(base_size=11) +
    labs(title=paste('Held-out predictions:', scenario, '/', protocol),
         subtitle='Each point is an independent test observation; dashed line is perfect prediction',
         x='True response', y='Predicted response')
  ggsave(file.path(folder,'04_test_truth_vs_prediction.pdf'),p,width=12,height=11)

  cycles <- sort(unique(profiles$cycle))
  mid <- cycles[ceiling(length(cycles)/2)]
  v <- subset(profiles, cycle==mid & x1==0 & x2==0.5)
  baseline <- subset(v, Model=='AV-Linear')
  baseline_index <- match(v$month, baseline$month)
  if (anyNA(baseline_index)) stop('AV-Linear predictions are missing from the profile grid.')
  v$Linear <- baseline$Predicted[baseline_index]
  v <- v[v$Model != 'AV-Linear', ]
  v$Model <- factor(v$Model, levels=model_names[model_names != 'AV-Linear'])
  p <- ggplot(v, aes(month)) +
    geom_line(aes(y=True_function, colour='True function'), linewidth=0.7) +
    geom_line(aes(y=Predicted, colour='AddiVortes'), linewidth=0.7) +
    geom_line(aes(y=Linear, colour='AV-Linear'), linewidth=0.7, linetype='dashed') +
    scale_colour_manual(values=c('True function'='black', 'AddiVortes'='#0072B2',
                                 'AV-Linear'='#D55E00'),
                        breaks=c('True function','AddiVortes','AV-Linear')) +
    scale_x_continuous(breaks=unique(round(seq(1,period,length.out=min(4,period))))) +
    facet_wrap(~Model, ncol=2) + theme_bw(base_size=11) +
    labs(title=paste('Conditional predictions:', scenario, '/', protocol),
         subtitle=paste('Cycle', mid+1, '; x1=0, x2=0.5, x3=0.25, x4=0'),
         x='Month within cycle', y='Response', colour=NULL)
  ggsave(file.path(folder,'05_conditional_truth_vs_linear.pdf'),p,width=12,height=9)
}

make_summary_figures <- function(avg, model_names, folder) {
  data <- avg
  data$Scenario <- factor(data$Scenario, levels=rev(scenarios))
  data$Protocol <- factor(data$Protocol, levels=protocols)
  data$Model <- factor(data$Model, levels=model_names)

  save_heatmap <- function(metric,title,subtitle,legend,filename,percent=FALSE) {
    data$Value <- data[[metric]]
    data$Value[!is.finite(data$Value)] <- NA_real_
    data$Label <- ifelse(is.na(data$Value), '',
      if (percent) sprintf('%+.1f%%',data$Value) else sprintf('%.3f',data$Value))
    p <- ggplot(data,aes(Model,Scenario,fill=Value)) +
      geom_tile(colour='white') + geom_text(aes(label=Label),size=3) +
      facet_wrap(~Protocol,ncol=1) + theme_minimal(base_size=11) +
      theme(axis.text.x=element_text(angle=35,hjust=1),panel.grid=element_blank()) +
      labs(title=title,subtitle=subtitle,x=NULL,y=NULL,fill=legend)
    if (percent) {
      p <- p + scale_fill_gradient2(low='#f4a582',mid='white',high='#92c5de',
                                    midpoint=0,na.value='grey90')
    } else {
      p <- p + scale_fill_gradient(low='#f7fbff',high='#6baed6',na.value='grey90')
    }
    height <- max(5,length(protocols)*(1.5+0.45*length(scenarios)))
    ggsave(file.path(folder,filename),p,width=12,height=height)
  }
  save_heatmap('RMSE','Held-out prediction error',
               'Mean RMSE against the noise-free truth; lower is better',
               'RMSE','summary_test_RMSE.pdf')
  save_heatmap('Seasonal_RMSE','Conditional seasonal recovery',
               'Mean centred-profile RMSE after removing the known nonseasonal function; lower is better',
               'RMSE','summary_seasonal_RMSE.pdf')
  save_heatmap('RMSE_reduction_vs_linear','Improvement over AV-Linear',
               'Mean percentage reduction in RMSE across replicates; positive is better',
               'Reduction (%)','summary_RMSE_reduction.pdf',percent=TRUE)
  save_heatmap('Wall_seconds','Model runtime',
               'Mean wall time for all chains, including fitting and prediction',
               'Seconds','summary_runtime.pdf')
}

run_benchmark <- function() {
  cores <- parallel::detectCores(logical=FALSE)
  if (is.na(cores)) cores <- 1L
  workers <- min(n_chains,max_workers,max(1L,cores-1L))
  cl <- if (workers > 1L) parallel::makePSOCKcluster(workers) else NULL
  if (!is.null(cl)) {
    on.exit(parallel::stopCluster(cl), add=TRUE)
    parallel::clusterCall(cl, function(path) {
      pkgload::load_all(path, export_all=FALSE, debug=FALSE, quiet=TRUE)
      NULL
    }, package_path)
  }
  cat('Chains:',n_chains,' simultaneous workers:',workers,'\n')
  cat('AV-Helix and AV-Linear-Circular have equivalent scaled inputs; differences reflect MCMC variation.\n')
  all_results <- list(); all_chain <- list(); all_profiles <- list()
  fit_index <- 0L
  for (rep_id in seq_len(n_reps)) {
    for (protocol in protocols) {
      if (protocol == 'Interpolation') {
        train_times <- test_times <- seq_len(horizon)
      } else if (protocol == 'Forecasting') {
        cut <- floor(0.7*horizon/period)*period
        train_times <- seq_len(cut); test_times <- seq.int(cut+1L,horizon)
      } else stop('Unknown protocol')
      set.seed(seed + rep_id*100L + match(protocol,c('Interpolation','Forecasting')),
               kind="L'Ecuyer-CMRG", normal.kind="Inversion", sample.kind="Rejection")
      train <- draw_data(n_train,train_times)
      test <- draw_data(n_test,test_times)
      grid <- profile_grid(test_times)
      ft <- features(train); fe <- features(test); fg <- features(grid)
      for (scenario in scenarios) {
        y <- truth(train,scenario) + train$error
        ytrue <- truth(test,scenario); yobs <- ytrue + test$error
        gtrue <- centre_profile(seasonal(grid,scenario),grid$profile)
        grid_truth <- truth(grid,scenario)
        key <- paste(rep_id,protocol,scenario,sep='_')
        folder <- file.path(out_dir,protocol,scenario,paste0('rep_',rep_id))
        dir.create(folder,recursive=TRUE,showWarnings=FALSE)
        pred_data <- transform(test, Truth=ytrue, Observed=yobs)
        prof_data <- list(); results <- list(); chain_rows <- list()
        for (nm in names(ft)) {
          fit_index <- fit_index + 1L
          cat('\n', key, nm, '\n')
          streams <- make_streams(seed + 100000L + fit_index,n_chains)
          xp <- rbind(fe[[nm]]$x,fg[[nm]]$x)
          start <- proc.time()[['elapsed']]
          args <- list(train_x=ft[[nm]]$x,y=y,xp=xp,metric=ft[[nm]]$metric,
                       m=m,total_iter=total_iter,burn_in=burn_in,thin=thin)
          if (is.null(cl)) {
            chains <- do.call(lapply,c(list(X=streams,FUN=fit_chain),args))
          } else {
            chains <- do.call(parallel::parLapply,c(list(cl=cl,X=streams,fun=fit_chain),args))
          }
          pooled <- Reduce('+',chains)/length(chains)
          elapsed <- proc.time()[['elapsed']] - start
          p <- pooled[seq_len(n_test)]
          pg <- pooled[n_test+seq_len(nrow(grid))]
          ghat <- centre_profile(pg-nonseasonal(grid),grid$profile)
          pr <- score(ytrue,p)
          results[[nm]] <- data.frame(Rep=rep_id,Protocol=protocol,Scenario=scenario,
            Model=nm,RMSE=unname(pr['RMSE']),MSE=unname(pr['MSE']),MAE=unname(pr['MAE']),
            Observed_RMSE=sqrt(mean((yobs-p)^2)),
            Seasonal_RMSE=sqrt(mean((gtrue-ghat)^2)),
            True_season_RMS=sqrt(mean(gtrue^2)),Pred_season_RMS=sqrt(mean(ghat^2)),
            Wall_seconds=elapsed)
          chain_rows[[nm]] <- do.call(rbind,lapply(seq_along(chains),function(k) {
            q <- chains[[k]][seq_len(n_test)]
            data.frame(Rep=rep_id,Protocol=protocol,Scenario=scenario,Model=nm,Chain=k,
                       RMSE=sqrt(mean((ytrue-q)^2)),MSE=mean((ytrue-q)^2))
          }))
          pred_data[[nm]] <- p
          prof_data[[nm]] <- transform(grid,Model=nm,True=gtrue,Estimated=ghat,
                                       True_function=grid_truth,Predicted=pg)
          write.csv(do.call(rbind,results),file.path(folder,'metrics.csv'),row.names=FALSE)
          write.csv(pred_data,file.path(folder,'test_predictions.csv'),row.names=FALSE)
          print(results[[nm]],row.names=FALSE)
        }
        rr <- do.call(rbind,results)
        baseline_rmse <- rr$RMSE[rr$Model=='AV-Linear']
        if (length(baseline_rmse) != 1L) stop('Expected exactly one AV-Linear baseline.')
        rr$RMSE_reduction_vs_linear <- if (is.finite(baseline_rmse) && baseline_rmse > 0) {
          100*(1-rr$RMSE/baseline_rmse)
        } else {
          NA_real_
        }
        write.csv(rr,file.path(folder,'metrics.csv'),row.names=FALSE)
        pp <- do.call(rbind,prof_data)
        write.csv(pp,file.path(folder,'seasonal_profiles.csv'),row.names=FALSE)
        all_results[[key]] <- rr; all_chain[[key]] <- do.call(rbind,chain_rows)
        write.csv(do.call(rbind,all_results),file.path(out_dir,'all_results.csv'),row.names=FALSE)
        write.csv(do.call(rbind,all_chain),file.path(out_dir,'chain_metrics.csv'),row.names=FALSE)
        if (make_plots && rep_id==1L) {
          cy <- sort(unique(pp$cycle)); mid <- cy[ceiling(length(cy)/2)]
          v <- subset(pp,cycle==mid & x2==0.5)
          v$Month <- v$month
          p1 <- ggplot(v,aes(Month,Estimated,colour=Model)) +
            geom_line(aes(y=True,group=Model),colour='black',linetype='dashed',linewidth=0.8) +
            geom_line(linewidth=0.8) + facet_grid(x1~Model) +
            scale_x_continuous(breaks=unique(round(seq(1,period,length.out=min(4,period))))) +
            labs(title=paste(scenario,protocol),subtitle='Black dashed = true seasonal profile; x2=0.5',
                 y='Centred seasonal effect',x='Month') + theme_bw() + theme(legend.position='none')
          p2 <- ggplot(rr,aes(reorder(Model,RMSE),RMSE)) + geom_col() + coord_flip() +
            labs(x=NULL,y='Noise-free test RMSE',title=paste(scenario,protocol)) + theme_bw()
          p3 <- ggplot(rr,aes(reorder(Model,Seasonal_RMSE),Seasonal_RMSE)) + geom_col() + coord_flip() +
            labs(x=NULL,y='Conditional seasonal profile RMSE',title=paste(scenario,protocol)) + theme_bw()
          ggsave(file.path(folder,'01_seasonal_profiles.pdf'),p1,width=15,height=7)
          ggsave(file.path(folder,'02_test_RMSE.pdf'),p2,width=8,height=5)
          ggsave(file.path(folder,'03_seasonal_RMSE.pdf'),p3,width=8,height=5)
          make_comparison_figures(pred_data,pp,names(ft),scenario,protocol,folder)
        }
      }
    }
  }
  ans <- do.call(rbind,all_results); rownames(ans) <- NULL
  metrics <- c('RMSE','MSE','MAE','Observed_RMSE','Seasonal_RMSE','True_season_RMS',
               'Pred_season_RMS','Wall_seconds','RMSE_reduction_vs_linear')
  avg <- aggregate(ans[metrics],ans[c('Protocol','Scenario','Model')],mean,na.rm=TRUE)
  write.csv(avg,file.path(out_dir,'mean_results.csv'),row.names=FALSE)
  if(n_reps>1L) {
    se <- aggregate(cbind(RMSE,MSE,MAE,Seasonal_RMSE) ~ Protocol+Scenario+Model,
                    data=ans,FUN=function(z) sd(z)/sqrt(length(z)))
    write.csv(se,file.path(out_dir,'replication_SE.csv'),row.names=FALSE)
  }
  if (make_plots) make_summary_figures(avg,names(ft),out_dir)
  print(avg,row.names=FALSE)
  writeLines(capture.output(sessionInfo()),file.path(out_dir,'session_info.txt'))
  invisible(ans)
}
results <- run_benchmark()
