# Takes same arguments as plotRiskProfile, but now includes a mandatory var_names object
# var_names specifies what to name the factor levels of each covariate
# var_names needs not be in the same order of the covariates included in the plot, but each element of the list needs to be a name of a covariate in the model
# Can opt into returning the heatmap dataframe instead by setting data_return to TRUE
# colorby argument is set to "prob" to color by median probability within cluster or "sig" to color by difference from overall mean prob
# See example
plot_risk_tile <- function(riskProfObj, outFile, showRelativeRisk = F, orderBy = NULL, 
                           whichClusters = NULL, whichCovariates = NULL, useProfileStar = F, 
                           riskLim = NULL,var_names = NULL,data_return = F,colorBy = NULL,rescale = F,
                           CI_alpha = .025) {
  riskProfClusObj = NULL
  clusObjRunInfoObj = NULL
  includeResponse = NULL
  yModel = NULL
  profileStar = NULL
  xModel = NULL
  whicCov = NULL
  nCategoriesY = NULL
  cluster = NULL
  prob = NULL
  meanProb = NULL
  fillColor = NULL
  lowerProb = NULL
  upperProb = NULL
  meanRisk = NULL
  lowerRisk = NULL
  upperRisk = NULL
  clusterSize = NULL
  mu = NULL
  meanMu = NULL
  lowerMu = NULL
  upperMu = NULL
  sigma = NULL
  meanSigma = NULL
  lowerSigma = NULL
  upperSigma = NULL
  weibullFixedShape = NULL
  nu = NULL
  meanNu = NULL
  lowerNu = NULL
  upperNu = NULL
  useIndependentNormal = NULL
  #### Make risk objects accessible ####
  for (i in 1:length(riskProfObj)) {assign(names(riskProfObj)[i],riskProfObj[[i]])}
  for (i in 1:length(riskProfClusObj)) {assign(names(riskProfClusObj)[i],riskProfClusObj[[i]])}
  for (i in 1:length(clusObjRunInfoObj)) {assign(names(clusObjRunInfoObj)[i],clusObjRunInfoObj[[i]])}
  #### Chooses variables to be included ####
  if (!is.null(whichCovariates)) {
    if (!is.numeric(whichCovariates)) {
      whichCovariatesTmp <- vector()
      for (k in 1:length(whichCovariates)) {
        whichCovariatesTmp[k] <- which(riskProfClusObj$clusObjRunInfoObj$covNames == 
                                         whichCovariates[k])
      }
      whichCovariates <- whichCovariatesTmp
    }
    ##### Discrete #####
    if (xModel == "Discrete") {
      profile <- profile[, , whichCovariates, ]
      nCategories <- nCategories[whichCovariates]
      covNames <- covNames[whichCovariates]
      nCovariates <- length(whichCovariates)
    }
  }
  #### Order of clusters ####
  orderProvided <- F
  ##### Provided order #####
  if (!is.null(orderBy)) {
    if (!includeResponse) {
      if (orderBy != "Empirical" && orderBy != "ClusterSize" && 
          !orderBy %in% covNames) {
        if (is.numeric(orderBy)) {
          if (length(orderBy) == nClusters) {
            orderProvided <- T
            meanSortIndex <- orderBy
          }
          else {
            cat("Order vector provided not of same length as number of clusters. Reverting to default ordering.\n")
            orderBy <- NULL
          }
          orderBy <- NULL
        }
      }
    }
    else {
      if (orderBy != "Risk" && orderBy != "Empirical" && 
          orderBy != "ClusterSize" && !orderBy %in% covNames) {
        if (is.numeric(orderBy)) {
          if (length(orderBy) == nClusters) {
            orderProvided <- T
            meanSortIndex <- orderBy
          }
          else {
            cat("Order vector provided not of same length as number of clusters. Reverting to default ordering.\n")
            orderBy <- NULL
          }
          orderBy <- NULL
        }
      }
    }
  }
  ##### Unprovided order #####
  if (!orderProvided) {
    if (!is.null(risk)) {
      # Should be sorting by median risk
      if (is.null(orderBy)) {
        orderStat <- apply(risk, 2, median)
      }
      else {
        if (orderBy == "Risk") {
          orderStat <- apply(risk, 2, median)
        }
        else if (orderBy == "Empirical") {
          orderStat <- empiricals
        }
        else if (orderBy == "ClusterSize") {
          orderStat <- clusterSizes
        }
        else {
          whichCov <- match(orderBy, covNames)
          if (xModel == "Normal") {
            orderStat <- apply(profile[, , whichCov], 
                               2, median)
          }
          else {
            tmpMat <- profile[, , whichCov, 1]
            if (nCategories[whichCov] > 1) {
              for (k in 2:nCategories[whichCov]) {
                tmpMat <- tmpMat + k * profile[, , whichCov, 
                                               k]
              }
            }
            orderStat <- apply(tmpMat, 2, median)
          }
        }
      }
    }
    else {
      if (is.null(orderBy)) {
        orderStat <- empiricals
      }
      else {
        if (orderBy == "Empirical") {
          orderStat <- empiricals
        }
        else if (orderBy == "ClusterSize") {
          orderStat <- clusterSizes
        }
        else {
          whichCov <- match(orderBy, covNames)
          if (xModel == "Normal") {
            orderStat <- apply(profile[, , whichCov], 
                               2, median)
          }
          else {
            tmpMat <- profile[, , whichCov, 1]
            if (nCategories[whichCov] > 1) {
              for (k in 2:(nCategories[whichCov])) {
                tmpMat <- tmpMat + k * profile[, , whichCov, 
                                               k]
              }
            }
            orderStat <- apply(tmpMat, 2, median)
          }
        }
      }
    }
    # Increasing with risk
    meanSortIndex <- order(orderStat, decreasing = F)
  }
  #### Prepare risk dataframe ####
  if (includeResponse) {
    riskDim <- dim(risk)
    risk <- array(risk[, meanSortIndex, ], dim = riskDim)
    if (showRelativeRisk) {
      for (c in nClusters:1) {
        risk[, c, ] <- risk[, c, ]/risk[, 1, ]
      }
    }
  }
  clusterSizes <- clusterSizes[meanSortIndex]
  empiricals <- empiricals[meanSortIndex]
  meanEmpirical <- sum(empiricals * clusterSizes)/sum(clusterSizes)
  if (is.null(whichClusters)) {
    whichClusters <- 1:nClusters
  }
  nClusters <- length(whichClusters)
  if (includeResponse) {
    riskMeans <- apply(risk, 2, mean, trim = 0.005)
    riskMean <- sum(riskMeans * clusterSizes)/sum(clusterSizes)
    riskLower <- apply(risk, 2, quantile, CI_alpha)
    riskUpper <- apply(risk, 2, quantile, 1-CI_alpha)
    plotMax <- max(riskUpper)
    riskColor <- ifelse(riskLower > rep(riskMean, nClusters), 
                        "high", ifelse(riskUpper < rep(riskMean, nClusters), 
                                       "low", "avg"))
    if (yModel == "Categorical") {
      my.list <- vector("list", length(whichClusters) * 
                          nCategoriesY)
    }else {
      my.list <- vector("list", length(whichClusters))
    }
  }else {
    riskColor <- ifelse(empiricals > rep(meanEmpirical, length(empiricals)), 
                        "high", ifelse(empiricals < rep(meanEmpirical, nClusters), 
                                       "low", "avg"))
  }
  my.list.nu <- vector("list", length(whichClusters))
  my.list.empirical <- vector("list", length(whichClusters))
  my.list.size <- vector("list", length(whichClusters))
  z = 1
  z.nu = 1
  z.other = 1
  
  for (c in whichClusters) {
    if (includeResponse) {
      if (yModel == "Categorical") {
        plotRisk <- risk[, c, ]
        nPoints <- dim(plotRisk)[1]
        for (k in 1:nCategoriesY) {
          my.list[[z]] <- data.frame(risk = plotRisk[, 
                                                     k], category = rep(k, nPoints), cluster = rep(c, 
                                                                                                   nPoints), meanRisk = rep(riskMean, nPoints), 
                                     lowerRisk = rep(riskLower[c], nPoints), upperRisk = rep(riskUpper[c], 
                                                                                             nPoints), fillColor = rep(riskColor[c], 
                                                                                                                       nPoints))
          z = z + 1
        }
      }
      else {
        plotRisk <- risk[, c, ]
        plotRisk <- plotRisk[plotRisk < plotMax]
        nPoints <- length(plotRisk)
        my.list[[z]] <- data.frame(risk = plotRisk, cluster = rep(c, 
                                                                  nPoints), meanRisk = rep(riskMean, nPoints), 
                                   lowerRisk = rep(riskLower[c], nPoints), upperRisk = rep(riskUpper[c], 
                                                                                           nPoints), fillColor = rep(riskColor[c], nPoints))
        z = z + 1
      }
    }
    my.list.empirical[[z.other]] <- data.frame(empiricals = empiricals[c], 
                                               meanEmpirical = meanEmpirical, cluster = c, fillColor = riskColor[c])
    my.list.size[[z.other]] <- data.frame(clusterSize = clusterSizes[c], 
                                          cluster = c, fillColor = riskColor[c])
    z.other = z.other + 1
  }
  if (includeResponse) {
    riskDF <- rbindlist(my.list)
    nuDF <- rbindlist(my.list.nu)
    empiricalDF <- rbindlist(my.list.empirical)
  }
  sizeDF <- rbindlist(my.list.size)
  #### Discrete Covariates ####
  heatmap_data <- data.frame()
  for (j in 1:nCovariates) {
    if (xModel == "Discrete") {
      my.list <- vector("list", length(whichClusters) * 
                          nCategories[j])
      z = 1
      for (k in 1:nCategories[j]) {
        probMat <- profile[, meanSortIndex, j, k]
        nPoints <- nrow(probMat)
        probMeans <- apply(probMat, 2, mean)
        probMean <- sum(probMeans * clusterSizes)/sum(clusterSizes)
        probLower <- apply(probMat, 2, quantile, CI_alpha)
        probUpper <- apply(probMat, 2, quantile, 1-CI_alpha)
        probColor <- ifelse(probLower > rep(probMean, 
                                            length(probLower)), "high", ifelse(probUpper < 
                                                                                 rep(probMean, length(probUpper)), "low", "avg"))
        for (c in whichClusters) {
          my.list[[z]] <- data.frame(prob = probMat[, 
                                                    c], cluster = rep(c, nPoints), category = rep(k - 
                                                                                                    1, nPoints), meanProb = rep(probMean, nPoints), 
                                     lowerProb = rep(probLower[c], nPoints), upperProb = rep(probUpper[c], 
                                                                                             nPoints), fillColor = rep(probColor[c], 
                                                                                                                       nPoints))
          z = z + 1
        }
      }
      profileDF <- rbindlist(my.list)
      # Cluster/cat/significance df
      #print(profileDF)
      temp <- profileDF %>%
        group_by(cluster,category) %>%
        summarise(med_prob = median(prob),
                  fillColor = unique(fillColor)) %>% ungroup %>%
        arrange(cluster,category)
      # Get covariate index
      ind <- which(covNames[j] == names(var_names))
      if(length(unique(temp$category))==2){
        temp <- filter(temp,category!=0)
      }
      temp$category <- as.character(factor(temp$category,levels=unique(temp$category),
                                           labels=var_names[[ind]]))
      heatmap_data <- rbind.data.frame(heatmap_data,temp)
    }
    #### Normal Covariates ####
    else if (xModel == "Normal") {
      my.list <- vector("list", length(whichClusters))
      z = 1
      muMat <- profile[, meanSortIndex, j]
      muMeans <- apply(muMat, 2, mean)
      muMean <- sum(muMeans * clusterSizes)/sum(clusterSizes)
      muLower <- apply(muMat, 2, quantile, CI_alpha)
      muUpper <- apply(muMat, 2, quantile, 1-CI_alpha)
      plotMax <- max(muUpper)
      plotMin <- min(muLower)
      muColor <- ifelse(muLower > rep(muMean, length(muLower)), 
                        "high", ifelse(muUpper < rep(muMean, length(muUpper)), 
                                       "low", "avg"))
      for (c in whichClusters) {
        plotMu <- muMat[, c]
        plotMu <- plotMu[plotMu <= plotMax & plotMu >= 
                           plotMin]
        nPoints <- length(plotMu)
        my.list[[z]] <- data.frame(mu = plotMu, cluster = rep(c, 
                                                              nPoints), meanMu = rep(muMean, nPoints), lowerMu = rep(muLower[c], 
                                                                                                                     nPoints), upperMu = rep(muUpper[c], nPoints), 
                                   fillColor = rep(muColor[c], nPoints))
        z = z + 1
      }
      profileDF <- rbindlist(my.list)
      rownames(profileDF) <- seq(1, nrow(profileDF), 1)
      plotObj <- ggplot(profileDF)
      plotObj <- plotObj + geom_hline(aes(yintercept = meanMu))
      plotObj <- plotObj + geom_boxplot(aes(x = as.factor(cluster), 
                                            y = mu, fill = as.factor(fillColor)), outlier.size = 0.5)
      plotObj <- plotObj + geom_point(aes(x = as.factor(cluster), 
                                          y = lowerMu, colour = as.factor(fillColor)), 
                                      size = 1.5)
      plotObj <- plotObj + geom_point(aes(x = as.factor(cluster), 
                                          y = upperMu, colour = as.factor(fillColor)), 
                                      size = 1.5)
      plotObj <- plotObj + scale_fill_manual(values = c(high = "#CC0033", 
                                                        low = "#0066CC", avg = "#33CC66")) + scale_colour_manual(values = c(high = "#CC0033", 
                                                                                                                            low = "#0066CC", avg = "#33CC66")) + theme(legend.position = "none") + 
        labs(x = "Cluster") + theme(axis.title.x = element_text(size = 10))
      if (j == 1) {
        plotObj <- plotObj + labs(y = "Mean") + theme(axis.title.y = element_text(size = 10, 
                                                                                  angle = 90))
      }
      else {
        plotObj <- plotObj + theme(axis.title.y = element_blank())
      }
      plotObj <- plotObj + labs(title = covNames[j], plot.title = element_text(size = 10))
      plotObj <- plotObj + theme(plot.margin = unit(c(0.5, 
                                                      ifelse(j == nCovariates, 1, 0), 0.5, ifelse(j == 
                                                                                                    1, 0.5, 0)), "lines")) + theme(plot.margin = unit(c(0, 
                                                                                                                                                        0, 0, 0), "lines"))
      # print(plotObj, vp = viewport(layout.pos.row = 1:3, 
      #                              layout.pos.col = j + 2))
      my.list <- vector("list", length(whichClusters))
      z = 1
      if (useIndependentNormal) {
        sigmaMat <- profileStdDev[, meanSortIndex, j]
      }
      else {
        sigmaMat <- profileStdDev[, meanSortIndex, j, 
                                  j]
      }
      sigmaMeans <- apply(sigmaMat, 2, mean)
      sigmaMean <- sum(sigmaMeans * clusterSizes)/sum(clusterSizes)
      sigmaLower <- apply(sigmaMat, 2, quantile, CI_alpha)
      sigmaUpper <- apply(sigmaMat, 2, quantile, 1-CI_alpha)
      plotMax <- max(sigmaUpper)
      sigmaColor <- ifelse(sigmaLower > rep(sigmaMean, 
                                            length(sigmaLower)), "high", ifelse(sigmaUpper < 
                                                                                  rep(sigmaMean, length(sigmaUpper)), "low", "avg"))
      for (c in whichClusters) {
        plotSigma <- sigmaMat[, c]
        plotSigma <- plotSigma[plotSigma < plotMax]
        nPoints <- length(plotSigma)
        my.list[[z]] <- data.frame(sigma = plotSigma, 
                                   cluster = rep(c, nPoints), meanSigma = rep(sigmaMean, 
                                                                              nPoints), lowerSigma = rep(sigmaLower[c], 
                                                                                                         nPoints), upperSigma = rep(sigmaUpper[c], 
                                                                                                                                    nPoints), fillColor = rep(sigmaColor[c], 
                                                                                                                                                              nPoints))
        z = z + 1
      }
      profileDF <- rbindlist(my.list)
      rownames(profileDF) <- seq(1, nrow(profileDF), 1)
      plotObj <- ggplot(profileDF)
      plotObj <- plotObj + geom_hline(aes(yintercept = meanSigma))
      plotObj <- plotObj + geom_boxplot(aes(x = as.factor(cluster), 
                                            y = sigma, fill = as.factor(fillColor)), outlier.size = 0.5)
      plotObj <- plotObj + geom_point(aes(x = as.factor(cluster), 
                                          y = lowerSigma, colour = as.factor(fillColor)), 
                                      size = 1.5)
      plotObj <- plotObj + geom_point(aes(x = as.factor(cluster), 
                                          y = upperSigma, colour = as.factor(fillColor)), 
                                      size = 1.5)
      plotObj <- plotObj + scale_fill_manual(values = c(high = "#CC0033", 
                                                        low = "#0066CC", avg = "#33CC66")) + scale_colour_manual(values = c(high = "#CC0033", 
                                                                                                                            low = "#0066CC", avg = "#33CC66")) + theme(legend.position = "none") + 
        labs(x = "Cluster") + theme(axis.title.x = element_text(size = 10))
      if (j == 1) {
        plotObj <- plotObj + labs(y = "Std Dev") + theme(axis.title.y = element_text(size = 10, 
                                                                                     angle = 90))
      }
      else {
        plotObj <- plotObj + theme(axis.title.y = element_blank())
      }
      plotObj <- plotObj + theme(plot.margin = unit(c(0.5, 
                                                      ifelse(j == nCovariates, 1, 0), 0.5, ifelse(j == 
                                                                                                    1, 0.5, 0)), "lines")) + theme(plot.margin = unit(c(0, 
                                                                                                                                                        0, 0, 0), "lines"))
      # print(plotObj, vp = viewport(layout.pos.row = 4:6, 
      #                              layout.pos.col = j + 2))
    }
    #### Mixed Covariates ####
    else if (xModel == "Mixed") {
      if (j <= nDiscreteCovs) {
        my.list <- vector("list", length(whichClusters) * 
                            nCategories[j])
        z = 1
        for (k in 1:nCategories[j]) {
          if (nDiscreteCovs == 1) {
            probMat <- profilePhi[, meanSortIndex, 1, 
                                  k]
          }
          else {
            probMat <- profilePhi[, meanSortIndex, j, 
                                  k]
          }
          nPoints <- nrow(probMat)
          probMeans <- apply(probMat, 2, mean)
          probMean <- sum(probMeans * clusterSizes)/sum(clusterSizes)
          probLower <- apply(probMat, 2, quantile, CI_alpha)
          probUpper <- apply(probMat, 2, quantile, 1-CI_alpha)
          probColor <- ifelse(probLower > rep(probMean, 
                                              length(probLower)), "high", ifelse(probUpper < 
                                                                                   rep(probMean, length(probUpper)), "low", 
                                                                                 "avg"))
          for (c in whichClusters) {
            my.list[[z]] <- data.frame(prob = probMat[, 
                                                      c], cluster = rep(c, nPoints), category = rep(k - 
                                                                                                      1, nPoints), meanProb = rep(probMean, nPoints), 
                                       lowerProb = rep(probLower[c], nPoints), 
                                       upperProb = rep(probUpper[c], nPoints), 
                                       fillColor = rep(probColor[c], nPoints))
            z = z + 1
          }
        }
        profileDF <- rbindlist(my.list)
        rownames(profileDF) <- seq(1, nrow(profileDF), 
                                   1)
        plotObj <- ggplot(profileDF)
        plotObj <- plotObj + facet_wrap(~category, ncol = 1, 
                                        as.table = F, scales = "free_y")
        plotObj <- plotObj + geom_hline(aes(yintercept = meanProb))
        plotObj <- plotObj + geom_boxplot(aes(x = as.factor(cluster), 
                                              y = prob, fill = as.factor(fillColor)), outlier.size = 0.5)
        plotObj <- plotObj + geom_point(aes(x = as.factor(cluster), 
                                            y = lowerProb, colour = as.factor(fillColor)), 
                                        size = 1.5)
        plotObj <- plotObj + geom_point(aes(x = as.factor(cluster), 
                                            y = upperProb, colour = as.factor(fillColor)), 
                                        size = 1.5)
        plotObj <- plotObj + scale_fill_manual(values = c(high = "#CC0033", 
                                                          low = "#0066CC", avg = "#33CC66")) + scale_colour_manual(values = c(high = "#CC0033", 
                                                                                                                              low = "#0066CC", avg = "#33CC66")) + theme(legend.position = "none") + 
          labs(x = "Cluster") + theme(axis.title.x = element_text(size = 10))
        if (j == 1) {
          plotObj <- plotObj + labs(y = "Probability") + 
            theme(axis.title.y = element_text(size = 10, 
                                              angle = 90))
        }
        else {
          plotObj <- plotObj + theme(axis.title.y = element_blank())
        }
        plotObj <- plotObj + labs(title = covNames[j], 
                                  plot.title = element_text(size = 10))
        plotObj <- plotObj + theme(plot.margin = unit(c(0.5, 
                                                        ifelse(j == nCovariates, 1, 0), 0.5, ifelse(j == 
                                                                                                      1, 0.5, 0)), "lines")) + theme(plot.margin = unit(c(0, 
                                                                                                                                                          0, 0, 0), "lines"))
        # print(plotObj, vp = viewport(layout.pos.row = 1:6, 
        #                              layout.pos.col = j + 2))
      }
      else {
        my.list <- vector("list", length(whichClusters))
        z = 1
        if (nContinuousCovs == 1) {
          muMat <- profileMu[, meanSortIndex, 1]
        }
        else {
          muMat <- profileMu[, meanSortIndex, (j - nDiscreteCovs)]
        }
        muMeans <- apply(muMat, 2, mean)
        muMean <- sum(muMeans * clusterSizes)/sum(clusterSizes)
        muLower <- apply(muMat, 2, quantile, CI_alpha)
        muUpper <- apply(muMat, 2, quantile, 1-CI_alpha)
        plotMax <- max(muUpper)
        plotMin <- min(muLower)
        muColor <- ifelse(muLower > rep(muMean, length(muLower)), 
                          "high", ifelse(muUpper < rep(muMean, length(muUpper)), 
                                         "low", "avg"))
        for (c in whichClusters) {
          plotMu <- muMat[, c]
          plotMu <- plotMu[plotMu <= plotMax & plotMu >= 
                             plotMin]
          nPoints <- length(plotMu)
          my.list[[z]] <- data.frame(mu = plotMu, cluster = rep(c, 
                                                                nPoints), meanMu = rep(muMean, nPoints), 
                                     lowerMu = rep(muLower[c], nPoints), upperMu = rep(muUpper[c], 
                                                                                       nPoints), fillColor = rep(muColor[c], nPoints))
          z = z + 1
        }
        profileDF <- rbindlist(my.list)
        rownames(profileDF) <- seq(1, nrow(profileDF), 
                                   1)
        plotObj <- ggplot(profileDF)
        plotObj <- plotObj + geom_hline(aes(yintercept = meanMu))
        plotObj <- plotObj + geom_boxplot(aes(x = as.factor(cluster), 
                                              y = mu, fill = as.factor(fillColor)), outlier.size = 0.5)
        plotObj <- plotObj + geom_point(aes(x = as.factor(cluster), 
                                            y = lowerMu, colour = as.factor(fillColor)), 
                                        size = 1.5)
        plotObj <- plotObj + geom_point(aes(x = as.factor(cluster), 
                                            y = upperMu, colour = as.factor(fillColor)), 
                                        size = 1.5)
        plotObj <- plotObj + scale_fill_manual(values = c(high = "#CC0033", 
                                                          low = "#0066CC", avg = "#33CC66")) + scale_colour_manual(values = c(high = "#CC0033", 
                                                                                                                              low = "#0066CC", avg = "#33CC66")) + theme(legend.position = "none") + 
          labs(x = "Cluster") + theme(axis.title.x = element_text(size = 10))
        if (j == 1) {
          plotObj <- plotObj + labs(y = "Mean") + theme(axis.title.y = element_text(size = 10, 
                                                                                    angle = 90))
        }
        else {
          plotObj <- plotObj + theme(axis.title.y = element_blank())
        }
        plotObj <- plotObj + labs(title = covNames[j], 
                                  plot.title = element_text(size = 10))
        plotObj <- plotObj + theme(plot.margin = unit(c(0.5, 
                                                        ifelse(j == nCovariates, 1, 0), 0.5, ifelse(j == 
                                                                                                      1, 0.5, 0)), "lines")) + theme(plot.margin = unit(c(0, 
                                                                                                                                                          0, 0, 0), "lines"))
        # print(plotObj, vp = viewport(layout.pos.row = 1:3, 
        #                              layout.pos.col = j + 2))
        my.list <- vector("list", length(whichClusters))
        z = 1
        if (nContinuousCovs == 1) {
          if (useIndependentNormal) {
            sigmaMat <- profileStdDev[, meanSortIndex, 
                                      1]
          }
          else {
            sigmaMat <- profileStdDev[, meanSortIndex, 
                                      1, 1]
          }
        }
        else {
          if (useIndependentNormal) {
            sigmaMat <- profileStdDev[, meanSortIndex, 
                                      (j - nDiscreteCovs)]
          }
          else {
            sigmaMat <- profileStdDev[, meanSortIndex, 
                                      (j - nDiscreteCovs), (j - nDiscreteCovs)]
          }
        }
        sigmaMeans <- apply(sigmaMat, 2, mean)
        sigmaMean <- sum(sigmaMeans * clusterSizes)/sum(clusterSizes)
        sigmaLower <- apply(sigmaMat, 2, quantile, CI_alpha)
        sigmaUpper <- apply(sigmaMat, 2, quantile, 1-CI_alpha)
        plotMax <- max(sigmaUpper)
        sigmaColor <- ifelse(sigmaLower > rep(sigmaMean, 
                                              length(sigmaLower)), "high", ifelse(sigmaUpper < 
                                                                                    rep(sigmaMean, length(sigmaUpper)), "low", 
                                                                                  "avg"))
        for (c in whichClusters) {
          plotSigma <- sigmaMat[, c]
          plotSigma <- plotSigma[plotSigma < plotMax]
          nPoints <- length(plotSigma)
          my.list[[z]] <- data.frame(sigma = plotSigma, 
                                     cluster = rep(c, nPoints), meanSigma = rep(sigmaMean, 
                                                                                nPoints), lowerSigma = rep(sigmaLower[c], 
                                                                                                           nPoints), upperSigma = rep(sigmaUpper[c], 
                                                                                                                                      nPoints), fillColor = rep(sigmaColor[c], 
                                                                                                                                                                nPoints))
          z = z + 1
        }
        profileDF <- rbindlist(my.list)
        rownames(profileDF) <- seq(1, nrow(profileDF), 
                                   1)
        plotObj <- ggplot(profileDF)
        plotObj <- plotObj + geom_hline(aes(yintercept = meanSigma))
        plotObj <- plotObj + geom_boxplot(aes(x = as.factor(cluster), 
                                              y = sigma, fill = as.factor(fillColor)), outlier.size = 0.5)
        plotObj <- plotObj + geom_point(aes(x = as.factor(cluster), 
                                            y = lowerSigma, colour = as.factor(fillColor)), 
                                        size = 1.5)
        plotObj <- plotObj + geom_point(aes(x = as.factor(cluster), 
                                            y = upperSigma, colour = as.factor(fillColor)), 
                                        size = 1.5)
        plotObj <- plotObj + scale_fill_manual(values = c(high = "#CC0033", 
                                                          low = "#0066CC", avg = "#33CC66")) + scale_colour_manual(values = c(high = "#CC0033", 
                                                                                                                              low = "#0066CC", avg = "#33CC66")) + theme(legend.position = "none") + 
          labs(x = "Cluster") + theme(axis.title.x = element_text(size = 10))
        if (j == 1) {
          plotObj <- plotObj + labs(y = "Std Dev") + 
            theme(axis.title.y = element_text(size = 10, 
                                              angle = 90))
        }
        else {
          plotObj <- plotObj + theme(axis.title.y = element_blank())
        }
        plotObj <- plotObj + theme(plot.margin = unit(c(0.5, 
                                                        ifelse(j == nCovariates, 1, 0), 0.5, ifelse(j == 
                                                                                                      1, 0.5, 0)), "lines")) + theme(plot.margin = unit(c(0, 
                                                                                                                                                          0, 0, 0), "lines"))
        # print(plotObj, vp = viewport(layout.pos.row = 4:6, 
        #                              layout.pos.col = j + 2))
      }
    }
  }
  #### Return ####
  heatmap_data$category <- factor(heatmap_data$category,levels=rev(unique(heatmap_data$category)))
  
  if(rescale){
    heatmap_data <- heatmap_data %>% group_by(category) %>%
      mutate(med_prob = (med_prob - min(med_prob))/(max(med_prob)-min(med_prob))) %>% ungroup()
  }

  if(colorBy=="prob"){
    heatmap_data$fillColor <- factor(heatmap_data$fillColor,levels=c("high","avg","low"),labels=c("High","Avg","Low"))
    plotObj <- ggplot(heatmap_data) +
      geom_tile(aes(y=category,x=cluster,fill=med_prob),col="black") +
      geom_point(data=heatmap_data%>%filter(fillColor!="Avg"),aes(y=category,x=cluster,shape=fillColor),fill="black") +
      scale_shape_manual(values=c(24,25)) +
      scale_fill_viridis(alpha=0.7,limits=c(0,1)) +
      #scale_fill_manual(values=c("#fde725","#21918c","#440154"),breaks=c("High","Avg","Low")) +
      scale_x_continuous(breaks=unique(heatmap_data$cluster)) +
      labs(x="Cluster",fill="Median Probability",shape="Significance") +
      theme_bw() +
      if(rescale) theme(legend.position = "none") +
      theme(axis.title.y=element_blank())
  }
  if(colorBy=="sig"){
    heatmap_data$fillColor <- factor(heatmap_data$fillColor,levels=c("low","avg","high"),labels=c("Low","Avg","High"))
    plotObj <- ggplot(heatmap_data) +
      geom_tile(aes(y=category,x=cluster,fill=fillColor),col="black") +
      scale_fill_manual(values=c("#fde725","#21918c","#440154"),breaks=c("High","Avg","Low")) +
      scale_x_continuous(breaks=unique(heatmap_data$cluster)) +
      labs(x="Cluster",fill="Median Probability") +
      theme_bw() +
      theme(axis.title.y=element_blank()) +
      if(rescale) theme(legend.position = "none")
  }

  if(data_return){
    return(heatmap_data)
  }
  else{
    return(plotObj)
  }
  return(profileDF)
}

#### Example ####
#Example commented out so function can be sourced
# var_names = list(age_at_enrollment=c("Age: [18,30)","Age: [30,40)","Age: [40,50)","Age: 50+"),
#                  sex=c("Female","Male","Other sex"),
#                  svi=c("SVI: Very Low","SVI: Low","SVI: Moderate","SVI: High","SVI: Very High"),
#                  education=c("Education: Less than high school graduate","Education: High school graduate/GED",
#                              "Education: Some college or technical school","Education: Technical or Associate Degree",
#                              "Education: College graduate"),
#                  employment_status=c("Employed"),
#                  pulm=c("Pulmonary conditions"),
#                  card=c("Cardiovascular conditions"),
#                  metab=c("Metabolic conditions"),
#                  psych=c("Psychiatric conditions"),
#                  cld=c("Chronic liver disease"),
#                  ckd=c("Chronic kidney disease"),
#                  cancer=c("Cancer/malignancy"),
#                  arthritis=c("Arthritis"),
#                  dvt_pe=c("Deep vein thrombosis/pulmonary embolism"),
#                  ssd_thal=c("Sickle cell disease/thalassemia"),
#                  immune=c("Weak immune system"),
#                  thyroid=c("Thyroid"),
#                  other=c("Other medical conditions"))
# 
# plot_risk_tile(riskProfileObj2,whichCovariates =c(1:18),var_names=var_names,colorBy="sig",rescale=F) +
#   labs(title="Demographics/Comorbidities")
# demo_tile <- plot_risk_tile(riskProfileObj2,whichCovariates =c(1:18),var_names=var_names,colorBy="prob",rescale=T) +
#   labs(title="Demographics/Comorbidities")
# ggsave(filename="C:/Users/mcgonitw/OneDrive - VUMC/Documents/Disease Transmission/VIEW/BPR Analyses/demo_tile.pdf",
#        plot=demo_tile,dpi="print",limitsize = F)
# 
# var_names = list(kap_pho_q=c("Trust in public health officials"),
#                  kap_doctor_q=c("Trust in doctor"),
#                  kap_pharmacist_q=c("Trust in pharmacist"),
#                  kap_friends_q=c("Trust in friends"),
#                  kap_sm_q=c("Trust in social media"),
#                  # Update vax info ordering after rerun
#                  vax_info=c("Informed on new vaccine: A lot",
#                             "Informed on new vaccine: Some",
#                             "Informed on new vaccine: A little",
#                             "Informed on new vaccine: Nothing"),
#                  doc_rec_vax=c("Get vaxx if doc recommended: Strongly agree",
#                                "Get vaxx if doc recommended: Somewhat agree",
#                                "Get vaxx if doc recommended: Neither agree or disagree",
#                                "Get vaxx if doc recommended: Somewhat disagree",
#                                "Get vaxx if doc recommended: Strongly disagree"),
#                  reasons_1_3_4 = c("Reason for vaxx: Protect me"),
#                  reasons_2 = c("Reason for vaxx: Protect others"),
#                  reasons_5 = c("Reason for vaxx: Doctor recommended"),
#                  reasons_6 = c("Reason for vaxx: Prevent life disruption"),
#                  reasons_7 = c("Reason for vaxx: Mandated"),
#                  reasons_99 = c("Reason for vaxx: Other"),
#                  reasons_no_1_2_6_7 = c("Reason for no vaxx: Prior protection"),
#                  reasons_no_9_10 = c("Reason for no vaxx: Safety concerns"),
#                  reasons_no_3 = c("Reason for no vaxx: Side effects"),
#                  reasons_no_4 = c("Reason for no vaxx: Not effective"),
#                  reasons_no_5 = c("Reason for no vaxx: Questioning eligibility"))
# 
# kap_tile <- plot_risk_tile(riskProfileObj2,whichCovariates =c(19:36),var_names=var_names,colorBy="prob",rescale=T) +
#   labs(title="KAP Survey")
# ggsave(filename="C:/Users/mcgonitw/OneDrive - VUMC/Documents/Disease Transmission/VIEW/BPR Analyses/kap_tile.pdf",
#        plot=kap_tile,dpi="print",limitsize = F)

# Same arguments as plot_risk_tile
# Adds var_titles which is a vector of titles for each of the variable risk plots (must be in order of model covariates for desired results)
plot_risk_all <- function (riskProfObj, outFile, showRelativeRisk = F, orderBy = NULL, 
                           whichClusters = NULL, whichCovariates = NULL, useProfileStar = F, 
                           riskLim = NULL, var_names = NULL, var_titles = NULL) 
{
  riskProfClusObj = NULL
  clusObjRunInfoObj = NULL
  includeResponse = NULL
  yModel = NULL
  profileStar = NULL
  xModel = NULL
  whicCov = NULL
  nCategoriesY = NULL
  cluster = NULL
  prob = NULL
  meanProb = NULL
  fillColor = NULL
  lowerProb = NULL
  upperProb = NULL
  meanRisk = NULL
  lowerRisk = NULL
  upperRisk = NULL
  clusterSize = NULL
  mu = NULL
  meanMu = NULL
  lowerMu = NULL
  upperMu = NULL
  sigma = NULL
  meanSigma = NULL
  lowerSigma = NULL
  upperSigma = NULL
  weibullFixedShape = NULL
  nu = NULL
  meanNu = NULL
  lowerNu = NULL
  upperNu = NULL
  useIndependentNormal = NULL
  #### Make risk objects accessible ####
  for (i in 1:length(riskProfObj)) {assign(names(riskProfObj)[i], riskProfObj[[i]])}
  for (i in 1:length(riskProfClusObj)) {assign(names(riskProfClusObj)[i], riskProfClusObj[[i]])}
  for (i in 1:length(clusObjRunInfoObj)) {assign(names(clusObjRunInfoObj)[i], clusObjRunInfoObj[[i]])}
  #### Chooses variables to be included ####
  if (!is.null(whichCovariates)) {
    if (!is.numeric(whichCovariates)) {
      whichCovariatesTmp <- vector()
      for (k in 1:length(whichCovariates)) {
        whichCovariatesTmp[k] <- which(riskProfClusObj$clusObjRunInfoObj$covNames == 
                                         whichCovariates[k])
      }
      whichCovariates <- whichCovariatesTmp
    }
    ##### Discrete #####
    if (xModel == "Discrete") {
      profile <- profile[, , whichCovariates, ]
      nCategories <- nCategories[whichCovariates]
      covNames <- covNames[whichCovariates]
      nCovariates <- length(whichCovariates)
    }
  }
  #### Order of clusters ####
  orderProvided <- F
  ##### Provided order #####
  if (!is.null(orderBy)) {
    if (!includeResponse) {
      if (orderBy != "Empirical" && orderBy != "ClusterSize" && 
          !orderBy %in% covNames) {
        if (is.numeric(orderBy)) {
          if (length(orderBy) == nClusters) {
            orderProvided <- T
            meanSortIndex <- orderBy
          }
          else {
            cat("Order vector provided not of same length as number of clusters. Reverting to default ordering.\n")
            orderBy <- NULL
          }
          orderBy <- NULL
        }
      }
    }
    else {
      if (orderBy != "Risk" && orderBy != "Empirical" && 
          orderBy != "ClusterSize" && !orderBy %in% covNames) {
        if (is.numeric(orderBy)) {
          if (length(orderBy) == nClusters) {
            orderProvided <- T
            meanSortIndex <- orderBy
          }
          else {
            cat("Order vector provided not of same length as number of clusters. Reverting to default ordering.\n")
            orderBy <- NULL
          }
          orderBy <- NULL
        }
      }
    }
  }
  ##### Unprovided order #####
  if (!orderProvided) {
    if (!is.null(risk)) {
      # Should be sorting by median risk
      if (is.null(orderBy)) {
        orderStat <- apply(risk, 2, median)
      }
      else {
        if (orderBy == "Risk") {
          orderStat <- apply(risk, 2, median)
        }
        else if (orderBy == "Empirical") {
          orderStat <- empiricals
        }
        else if (orderBy == "ClusterSize") {
          orderStat <- clusterSizes
        }
        else {
          whichCov <- match(orderBy, covNames)
          if (xModel == "Normal") {
            orderStat <- apply(profile[, , whichCov], 
                               2, median)
          }
          else {
            tmpMat <- profile[, , whichCov, 1]
            if (nCategories[whichCov] > 1) {
              for (k in 2:nCategories[whichCov]) {
                tmpMat <- tmpMat + k * profile[, , whichCov, 
                                               k]
              }
            }
            orderStat <- apply(tmpMat, 2, median)
          }
        }
      }
    }
    else {
      if (is.null(orderBy)) {
        orderStat <- empiricals
      }
      else {
        if (orderBy == "Empirical") {
          orderStat <- empiricals
        }
        else if (orderBy == "ClusterSize") {
          orderStat <- clusterSizes
        }
        else {
          whichCov <- match(orderBy, covNames)
          if (xModel == "Normal") {
            orderStat <- apply(profile[, , whichCov], 
                               2, median)
          }
          else {
            tmpMat <- profile[, , whichCov, 1]
            if (nCategories[whichCov] > 1) {
              for (k in 2:(nCategories[whichCov])) {
                tmpMat <- tmpMat + k * profile[, , whichCov, 
                                               k]
              }
            }
            orderStat <- apply(tmpMat, 2, median)
          }
        }
      }
    }
    # Increasing with risk
    meanSortIndex <- order(orderStat, decreasing = F)
  }
  #### Prepare risk dataframe ####
  if (includeResponse) {
    riskDim <- dim(risk)
    risk <- array(risk[, meanSortIndex, ], dim = riskDim)
    if (showRelativeRisk) {
      for (c in nClusters:1) {
        risk[, c, ] <- risk[, c, ]/risk[, 1, ]
      }
    }
  }
  clusterSizes <- clusterSizes[meanSortIndex]
  empiricals <- empiricals[meanSortIndex]
  meanEmpirical <- sum(empiricals * clusterSizes)/sum(clusterSizes)
  if (is.null(whichClusters)) {
    whichClusters <- 1:nClusters
  }
  nClusters <- length(whichClusters)
  if (includeResponse) {
    riskMeans <- apply(risk, 2, mean, trim = 0.005)
    riskMean <- sum(riskMeans * clusterSizes)/sum(clusterSizes)
    riskLower <- apply(risk, 2, quantile, CI_alpha)
    riskUpper <- apply(risk, 2, quantile, 1-CI_alpha)
    plotMax <- max(riskUpper)
    riskColor <- ifelse(riskLower > rep(riskMean, nClusters), 
                        "high", ifelse(riskUpper < rep(riskMean, nClusters), 
                                       "low", "avg"))
    if (yModel == "Categorical") {
      my.list <- vector("list", length(whichClusters) * 
                          nCategoriesY)
    }
    else {
      my.list <- vector("list", length(whichClusters))
    }
  }
  else {
    riskColor <- ifelse(empiricals > rep(meanEmpirical, length(empiricals)), 
                        "high", ifelse(empiricals < rep(meanEmpirical, nClusters), 
                                       "low", "avg"))
  }
  my.list.nu <- vector("list", length(whichClusters))
  my.list.empirical <- vector("list", length(whichClusters))
  my.list.size <- vector("list", length(whichClusters))
  z = 1
  z.nu = 1
  z.other = 1
  
  for (c in whichClusters) {
    if (includeResponse) {
      if (yModel == "Categorical") {
        plotRisk <- risk[, c, ]
        nPoints <- dim(plotRisk)[1]
        for (k in 1:nCategoriesY) {
          my.list[[z]] <- data.frame(risk = plotRisk[, 
                                                     k], category = rep(k, nPoints), cluster = rep(c, 
                                                                                                   nPoints), meanRisk = rep(riskMean, nPoints), 
                                     lowerRisk = rep(riskLower[c], nPoints), upperRisk = rep(riskUpper[c], 
                                                                                             nPoints), fillColor = rep(riskColor[c], 
                                                                                                                       nPoints))
          z = z + 1
        }
      }
      else {
        plotRisk <- risk[, c, ]
        plotRisk <- plotRisk[plotRisk < plotMax]
        nPoints <- length(plotRisk)
        my.list[[z]] <- data.frame(risk = plotRisk, cluster = rep(c, 
                                                                  nPoints), meanRisk = rep(riskMean, nPoints), 
                                   lowerRisk = rep(riskLower[c], nPoints), upperRisk = rep(riskUpper[c], 
                                                                                           nPoints), fillColor = rep(riskColor[c], nPoints))
        z = z + 1
      }
    }
    my.list.empirical[[z.other]] <- data.frame(empiricals = empiricals[c], 
                                               meanEmpirical = meanEmpirical, cluster = c, fillColor = riskColor[c])
    my.list.size[[z.other]] <- data.frame(clusterSize = clusterSizes[c], 
                                          cluster = c, fillColor = riskColor[c])
    z.other = z.other + 1
  }
  if (includeResponse) {
    riskDF <- rbindlist(my.list)
    nuDF <- rbindlist(my.list.nu)
    empiricalDF <- rbindlist(my.list.empirical)
  }
  sizeDF <- rbindlist(my.list.size)
  # Initialize list object for storing all plots
  risk_plots <- list()
  if (includeResponse) {
    if (yModel == "Categorical") {
      my.list <- vector("list", length(whichClusters) * 
                          nCategoriesY)
      z = 1
      for (k in 1:nCategoriesY) {
        probMat <- risk[, , k]
        nPoints <- nrow(probMat)
        probMeans <- apply(probMat, 2, mean)
        probMean <- sum(probMeans * clusterSizes)/sum(clusterSizes)
        probLower <- apply(probMat, 2, quantile, CI_alpha)
        probUpper <- apply(probMat, 2, quantile, 1-CI_alpha)
        probColor <- ifelse(probLower > rep(probMean, 
                                            length(probLower)), "high", ifelse(probUpper < 
                                                                                 rep(probMean, length(probUpper)), "low", "avg"))
        for (c in whichClusters) {
          my.list[[z]] <- data.frame(prob = probMat[, 
                                                    c], cluster = rep(c, nPoints), category = rep(k - 
                                                                                                    1, nPoints), meanProb = rep(probMean, nPoints), 
                                     lowerProb = rep(probLower[c], nPoints), upperProb = rep(probUpper[c], 
                                                                                             nPoints), fillColor = rep(probColor[c], 
                                                                                                                       nPoints))
          z = z + 1
        }
      }
      riskDF <- rbindlist(my.list)
      rownames(riskDF) <- seq(1, nrow(riskDF), 1)
      plotObj <- ggplot(riskDF)
      plotObj <- plotObj + facet_wrap(~category, ncol = 1, 
                                      as.table = F, scales = "free_y")
      plotObj <- plotObj + geom_hline(aes(yintercept = meanProb))
      plotObj <- plotObj + geom_boxplot(aes(x = as.factor(cluster), 
                                            y = prob, fill = as.factor(fillColor)), outlier.size = 0.5)
      plotObj <- plotObj + geom_point(aes(x = as.factor(cluster), 
                                          y = lowerProb, colour = as.factor(fillColor)), 
                                      size = 1.5)
      plotObj <- plotObj + geom_point(aes(x = as.factor(cluster), 
                                          y = upperProb, colour = as.factor(fillColor)), 
                                      size = 1.5)
      plotObj <- plotObj + scale_fill_manual(values = c(high = "#CC0033", 
                                                        low = "#0066CC", avg = "#33CC66")) + scale_colour_manual(values = c(high = "#CC0033", 
                                                                                                                            low = "#0066CC", avg = "#33CC66")) + theme(legend.position = "none") + 
        labs(x = "Cluster") + theme(axis.title.x = element_text(size = 10))
      plotObj <- plotObj + labs(y = "Probability") + theme(axis.title.y = element_text(size = 10, 
                                                                                       angle = 90))
      plotObj <- plotObj + labs(title = ifelse(showRelativeRisk, 
                                               "Relative Risk", "Risk"), plot.title = element_text(size = 10))
      plotObj <- plotObj + theme(plot.margin = unit(c(0.5, 
                                                      0.15, 0.5, 0.15), "lines")) + theme(plot.margin = unit(c(0, 
                                                                                                               0, 0, 0), "lines"))
    }
    #### Risk Plot ####
    else {
      rownames(riskDF) <- seq(1, nrow(riskDF), by = 1)
      plotObj <- ggplot(riskDF) + 
        geom_hline(aes(yintercept = meanRisk)) + 
        geom_boxplot(aes(x = as.factor(cluster), 
                         y = risk, fill = as.factor(fillColor)), 
                     outlier.size = 0.5)
      if (!is.null(riskLim)) {
        plotObj <- plotObj + coord_cartesian(ylim = riskLim)
      }
      plotObj <- plotObj + 
        geom_point(aes(x = as.factor(cluster), y = lowerRisk, 
                       colour = as.factor(fillColor)), size = 1.5) + 
        geom_point(aes(x = as.factor(cluster), y = upperRisk, 
                       colour = as.factor(fillColor)), size = 1.5) + 
        scale_fill_manual(values=c("#fde725","#21918c","#440154"),breaks=c("high","avg","low")) + 
        scale_color_manual(values=c("#fde725","#21918c","#440154"),breaks=c("high","avg","low")) + 
        theme(legend.position = "none") + 
        labs(x = "Cluster", y = case_when(showRelativeRisk ~ "RR", 
                                          yModel %in% c("Categorical","Bernoulli","Binomial") ~ "Probability",
                                          .default = "E[Y]")) + 
        theme(axis.title.y = element_text(size = 10, angle = 90), 
              axis.title.x = element_text(size = 10)) + 
        labs(title = ifelse(showRelativeRisk, "Relative Risk", "Risk"), 
             plot.title = element_text(size = 10)) + 
        theme(plot.margin = unit(c(0, 0, 0, 0), "lines")) + 
        theme(plot.margin = unit(c(0.5, 0.15, 0.5, 0.15), "lines"))
      risk_plots <- rlist::list.append(risk_plots,plotObj)
    }
  }
  #### Binomial Model Plotting ####
  if ((!is.null(yModel))) {
    if (yModel != "Categorical") {
      ##### Empirical Data (Prop. of cases) #####
      plotObj <- ggplot(empiricalDF) + 
        geom_point(aes(x = as.factor(cluster),
                       y = empiricals, colour = as.factor(fillColor)), size = 3) + 
        geom_hline(aes(yintercept = meanEmpirical)) + 
        scale_color_manual(values=c("#fde725","#21918c","#440154"),breaks=c("high","avg","low")) + 
        theme(legend.position = "none") + 
        labs(title = "Empirical Data",
             plot.title = element_text(size = 10)) +
        theme(axis.title.x = element_text(size = 10),
              axis.title.y = element_text(size = 10, angle = 90)) + 
        labs(y = case_when(yModel == "Bernoulli" ~ "Proportion of cases", 
                           yModel == "Binomial" ~ "Avg Proportion of occurrence", 
                           yModel == "Poisson" ~ "Avg Count", 
                           yModel =="Survival" ~ "Avg Survival Time",
                           yModel =="Categorical" ~ "Avg Proportion of occurrence",
                           .default = "Avg Y"), 
             x = "Cluster") + 
        theme(plot.margin = unit(c(0, 0, 0, 0), "lines")) + 
        theme(plot.margin = unit(c(0.15, 0.5, 0.5, 1), "lines"))
    }
    risk_plots <- rlist::list.append(risk_plots,plotObj)
  }
  ##### Cluster Size #####
  plotObj <- ggplot(sizeDF) + 
    geom_point(aes(x = as.factor(cluster),
                   y = clusterSize, colour = as.factor(fillColor)), size = 3) + 
    scale_color_manual(values=c("#fde725","#21918c","#440154"),breaks=c("high","avg","low")) + 
    theme(legend.position = "none") + 
    labs(title = "Size", plot.title = element_text(size = 10)) +
    theme(axis.title.x = element_text(size = 10),
          axis.title.y = element_text(size = 10, angle = 90)) + 
    labs(y = "No. of Subjects", x = "Cluster") + 
    theme(plot.margin = unit(c(0, 0, 0, 0), "lines")) + 
    theme(plot.margin = unit(c(0.15, 0.5, 0.5, 1), "lines"))
  
  risk_plots <- rlist::list.append(risk_plots,plotObj)
  #### Discrete Covariates ####
  for (j in 1:nCovariates) {
    if (xModel == "Discrete") {
      my.list <- vector("list", length(whichClusters) *
                          nCategories[j])
      z = 1
      for (k in 1:nCategories[j]) {
        probMat <- profile[, meanSortIndex, j, k]
        nPoints <- nrow(probMat)
        probMeans <- apply(probMat, 2, mean)
        probMean <- sum(probMeans * clusterSizes)/sum(clusterSizes)
        probLower <- apply(probMat, 2, quantile, CI_alpha)
        probUpper <- apply(probMat, 2, quantile, 1-CI_alpha)
        probColor <- ifelse(probLower > rep(probMean,
                                            length(probLower)), "high", ifelse(probUpper <
                                                                                 rep(probMean, length(probUpper)), "low", "avg"))
        for (c in whichClusters) {
          my.list[[z]] <- data.frame(prob = probMat[,
                                                    c], cluster = rep(c, nPoints), category = rep(k -
                                                                                                    1, nPoints), meanProb = rep(probMean, nPoints),
                                     lowerProb = rep(probLower[c], nPoints), upperProb = rep(probUpper[c],
                                                                                             nPoints), fillColor = rep(probColor[c],
                                                                                                                       nPoints))
          z = z + 1
        }
      }
      profileDF <- rbindlist(my.list)
      rownames(profileDF) <- seq(1, nrow(profileDF), 1)
      temp <- profileDF
      
      # Run if var_names is supplied
      if(!is.null(var_names)){
        # Get covariate index
        ind <- which(covNames[j] == names(var_names))
        # Drop ref class for binary vars
        if(length(unique(temp$category))==2){
          temp <- filter(temp,category!=0)
        }
        # Restructure labels
        temp$category <- factor(temp$category,levels=unique(temp$category),
                                labels=var_names[[ind]])
      }
      else{
        # Drop ref class for binary vars
        if(length(unique(temp$category))==2){
          temp <- filter(temp,category!=0)
        }
      }
      
      # Run if variable risk profile titles are supplied
      if(!is.null(var_titles)){
        var_title <- var_titles[j]
      }
      else{
        var_title <- covNames[j]
      }
      
      # Plotting
      plotObj <- ggplot(temp) + 
        facet_wrap(~category, ncol = 1,
                   as.table = F, scales = "free_y") + 
        geom_hline(aes(yintercept = meanProb)) + 
        geom_boxplot(aes(x = as.factor(cluster),
                         y = prob, fill = as.factor(fillColor)), outlier.size = 0.5) + 
        geom_point(aes(x = as.factor(cluster),
                       y = lowerProb, colour = as.factor(fillColor)), size = 1.5) +
        geom_point(aes(x = as.factor(cluster),
                       y = upperProb, colour = as.factor(fillColor)), size = 1.5) +
        scale_fill_manual(values=c("#fde725","#21918c","#440154"),breaks=c("high","avg","low")) + 
        scale_color_manual(values=c("#fde725","#21918c","#440154"),breaks=c("high","avg","low")) + 
        theme(legend.position = "none") +
        labs(x = "Cluster") + 
        theme(axis.title.x = element_text(size = 14)) + 
        theme(axis.title.y = element_blank()) + 
        labs(title = var_title, plot.title = element_text(size = 10)) + 
        theme(plot.margin = unit(c(0.5,ifelse(j == nCovariates, 1, 0), 0.5, 
                                   ifelse(j == 1, 0.5, 0)), "lines")) + 
        theme(plot.margin = unit(c(0, 0, 0, 0), "lines")) +
        theme(axis.text.x = element_text(size=12),
              axis.text.y = element_text(size=12),
              axis.ticks.y = element_line(linewidth=1))
      
      risk_plots <- rlist::list.append(risk_plots,plotObj)
    }
    #### Normal Covariates ####
    else if (xModel == "Normal") {
      my.list <- vector("list", length(whichClusters))
      z = 1
      muMat <- profile[, meanSortIndex, j]
      muMeans <- apply(muMat, 2, mean)
      muMean <- sum(muMeans * clusterSizes)/sum(clusterSizes)
      muLower <- apply(muMat, 2, quantile, CI_alpha)
      muUpper <- apply(muMat, 2, quantile, 1-CI_alpha)
      plotMax <- max(muUpper)
      plotMin <- min(muLower)
      muColor <- ifelse(muLower > rep(muMean, length(muLower)),
                        "high", ifelse(muUpper < rep(muMean, length(muUpper)),
                                       "low", "avg"))
      for (c in whichClusters) {
        plotMu <- muMat[, c]
        plotMu <- plotMu[plotMu <= plotMax & plotMu >=
                           plotMin]
        nPoints <- length(plotMu)
        my.list[[z]] <- data.frame(mu = plotMu, cluster = rep(c,
                                                              nPoints), meanMu = rep(muMean, nPoints), lowerMu = rep(muLower[c],
                                                                                                                     nPoints), upperMu = rep(muUpper[c], nPoints),
                                   fillColor = rep(muColor[c], nPoints))
        z = z + 1
      }
      profileDF <- rbindlist(my.list)
      rownames(profileDF) <- seq(1, nrow(profileDF), 1)
      plotObj <- ggplot(profileDF)
      plotObj <- plotObj + geom_hline(aes(yintercept = meanMu))
      plotObj <- plotObj + geom_boxplot(aes(x = as.factor(cluster),
                                            y = mu, fill = as.factor(fillColor)), outlier.size = 0.5)
      plotObj <- plotObj + geom_point(aes(x = as.factor(cluster),
                                          y = lowerMu, colour = as.factor(fillColor)),
                                      size = 1.5)
      plotObj <- plotObj + geom_point(aes(x = as.factor(cluster),
                                          y = upperMu, colour = as.factor(fillColor)),
                                      size = 1.5)
      plotObj <- plotObj + scale_fill_manual(values = c(high = "#CC0033",
                                                        low = "#0066CC", avg = "#33CC66")) + scale_colour_manual(values = c(high = "#CC0033",
                                                                                                                            low = "#0066CC", avg = "#33CC66")) + theme(legend.position = "none") +
        labs(x = "Cluster") + theme(axis.title.x = element_text(size = 10))
      if (j == 1) {
        plotObj <- plotObj + labs(y = "Mean") + theme(axis.title.y = element_text(size = 10,
                                                                                  angle = 90))
      }
      else {
        plotObj <- plotObj + theme(axis.title.y = element_blank())
      }
      plotObj <- plotObj + labs(title = covNames[j], plot.title = element_text(size = 10))
      plotObj <- plotObj + theme(plot.margin = unit(c(0.5,
                                                      ifelse(j == nCovariates, 1, 0), 0.5, ifelse(j ==
                                                                                                    1, 0.5, 0)), "lines")) + theme(plot.margin = unit(c(0,
                                                                                                                                                        0, 0, 0), "lines"))
      print(plotObj, vp = viewport(layout.pos.row = 1:3,
                                   layout.pos.col = j + 2))
      my.list <- vector("list", length(whichClusters))
      z = 1
      if (useIndependentNormal) {
        sigmaMat <- profileStdDev[, meanSortIndex, j]
      }
      else {
        sigmaMat <- profileStdDev[, meanSortIndex, j,
                                  j]
      }
      sigmaMeans <- apply(sigmaMat, 2, mean)
      sigmaMean <- sum(sigmaMeans * clusterSizes)/sum(clusterSizes)
      sigmaLower <- apply(sigmaMat, 2, quantile, CI_alpha)
      sigmaUpper <- apply(sigmaMat, 2, quantile, 1-CI_alpha)
      plotMax <- max(sigmaUpper)
      sigmaColor <- ifelse(sigmaLower > rep(sigmaMean,
                                            length(sigmaLower)), "high", ifelse(sigmaUpper <
                                                                                  rep(sigmaMean, length(sigmaUpper)), "low", "avg"))
      for (c in whichClusters) {
        plotSigma <- sigmaMat[, c]
        plotSigma <- plotSigma[plotSigma < plotMax]
        nPoints <- length(plotSigma)
        my.list[[z]] <- data.frame(sigma = plotSigma,
                                   cluster = rep(c, nPoints), meanSigma = rep(sigmaMean,
                                                                              nPoints), lowerSigma = rep(sigmaLower[c],
                                                                                                         nPoints), upperSigma = rep(sigmaUpper[c],
                                                                                                                                    nPoints), fillColor = rep(sigmaColor[c],
                                                                                                                                                              nPoints))
        z = z + 1
      }
      profileDF <- rbindlist(my.list)
      rownames(profileDF) <- seq(1, nrow(profileDF), 1)
      plotObj <- ggplot(profileDF)
      plotObj <- plotObj + geom_hline(aes(yintercept = meanSigma))
      plotObj <- plotObj + geom_boxplot(aes(x = as.factor(cluster),
                                            y = sigma, fill = as.factor(fillColor)), outlier.size = 0.5)
      plotObj <- plotObj + geom_point(aes(x = as.factor(cluster),
                                          y = lowerSigma, colour = as.factor(fillColor)),
                                      size = 1.5)
      plotObj <- plotObj + geom_point(aes(x = as.factor(cluster),
                                          y = upperSigma, colour = as.factor(fillColor)),
                                      size = 1.5)
      plotObj <- plotObj + scale_fill_manual(values = c(high = "#CC0033",
                                                        low = "#0066CC", avg = "#33CC66")) + scale_colour_manual(values = c(high = "#CC0033",
                                                                                                                            low = "#0066CC", avg = "#33CC66")) + theme(legend.position = "none") +
        labs(x = "Cluster") + theme(axis.title.x = element_text(size = 10))
      if (j == 1) {
        plotObj <- plotObj + labs(y = "Std Dev") + theme(axis.title.y = element_text(size = 10,
                                                                                     angle = 90))
      }
      else {
        plotObj <- plotObj + theme(axis.title.y = element_blank())
      }
      plotObj <- plotObj + theme(plot.margin = unit(c(0.5,
                                                      ifelse(j == nCovariates, 1, 0), 0.5, ifelse(j ==
                                                                                                    1, 0.5, 0)), "lines")) + theme(plot.margin = unit(c(0,
                                                                                                                                                        0, 0, 0), "lines"))
      print(plotObj, vp = viewport(layout.pos.row = 4:6,
                                   layout.pos.col = j + 2))
    }
    #### Mixed Covariates ####
    else if (xModel == "Mixed") {
      if (j <= nDiscreteCovs) {
        my.list <- vector("list", length(whichClusters) *
                            nCategories[j])
        z = 1
        for (k in 1:nCategories[j]) {
          if (nDiscreteCovs == 1) {
            probMat <- profilePhi[, meanSortIndex, 1,
                                  k]
          }
          else {
            probMat <- profilePhi[, meanSortIndex, j,
                                  k]
          }
          nPoints <- nrow(probMat)
          probMeans <- apply(probMat, 2, mean)
          probMean <- sum(probMeans * clusterSizes)/sum(clusterSizes)
          probLower <- apply(probMat, 2, quantile, CI_alpha)
          probUpper <- apply(probMat, 2, quantile, 1-CI_alpha)
          probColor <- ifelse(probLower > rep(probMean,
                                              length(probLower)), "high", ifelse(probUpper <
                                                                                   rep(probMean, length(probUpper)), "low",
                                                                                 "avg"))
          for (c in whichClusters) {
            my.list[[z]] <- data.frame(prob = probMat[,
                                                      c], cluster = rep(c, nPoints), category = rep(k -
                                                                                                      1, nPoints), meanProb = rep(probMean, nPoints),
                                       lowerProb = rep(probLower[c], nPoints),
                                       upperProb = rep(probUpper[c], nPoints),
                                       fillColor = rep(probColor[c], nPoints))
            z = z + 1
          }
        }
        profileDF <- rbindlist(my.list)
        rownames(profileDF) <- seq(1, nrow(profileDF),
                                   1)
        plotObj <- ggplot(profileDF)
        plotObj <- plotObj + facet_wrap(~category, ncol = 1,
                                        as.table = F, scales = "free_y")
        plotObj <- plotObj + geom_hline(aes(yintercept = meanProb))
        plotObj <- plotObj + geom_boxplot(aes(x = as.factor(cluster),
                                              y = prob, fill = as.factor(fillColor)), outlier.size = 0.5)
        plotObj <- plotObj + geom_point(aes(x = as.factor(cluster),
                                            y = lowerProb, colour = as.factor(fillColor)),
                                        size = 1.5)
        plotObj <- plotObj + geom_point(aes(x = as.factor(cluster),
                                            y = upperProb, colour = as.factor(fillColor)),
                                        size = 1.5)
        plotObj <- plotObj + scale_fill_manual(values = c(high = "#CC0033",
                                                          low = "#0066CC", avg = "#33CC66")) + scale_colour_manual(values = c(high = "#CC0033",
                                                                                                                              low = "#0066CC", avg = "#33CC66")) + theme(legend.position = "none") +
          labs(x = "Cluster") + theme(axis.title.x = element_text(size = 10))
        if (j == 1) {
          plotObj <- plotObj + labs(y = "Probability") +
            theme(axis.title.y = element_text(size = 10,
                                              angle = 90))
        }
        else {
          plotObj <- plotObj + theme(axis.title.y = element_blank())
        }
        plotObj <- plotObj + labs(title = covNames[j],
                                  plot.title = element_text(size = 10))
        plotObj <- plotObj + theme(plot.margin = unit(c(0.5,
                                                        ifelse(j == nCovariates, 1, 0), 0.5, ifelse(j ==
                                                                                                      1, 0.5, 0)), "lines")) + theme(plot.margin = unit(c(0,
                                                                                                                                                          0, 0, 0), "lines"))
        print(plotObj, vp = viewport(layout.pos.row = 1:6,
                                     layout.pos.col = j + 2))
      }
      else {
        my.list <- vector("list", length(whichClusters))
        z = 1
        if (nContinuousCovs == 1) {
          muMat <- profileMu[, meanSortIndex, 1]
        }
        else {
          muMat <- profileMu[, meanSortIndex, (j - nDiscreteCovs)]
        }
        muMeans <- apply(muMat, 2, mean)
        muMean <- sum(muMeans * clusterSizes)/sum(clusterSizes)
        muLower <- apply(muMat, 2, quantile, CI_alpha)
        muUpper <- apply(muMat, 2, quantile, 1-CI_alpha)
        plotMax <- max(muUpper)
        plotMin <- min(muLower)
        muColor <- ifelse(muLower > rep(muMean, length(muLower)),
                          "high", ifelse(muUpper < rep(muMean, length(muUpper)),
                                         "low", "avg"))
        for (c in whichClusters) {
          plotMu <- muMat[, c]
          plotMu <- plotMu[plotMu <= plotMax & plotMu >=
                             plotMin]
          nPoints <- length(plotMu)
          my.list[[z]] <- data.frame(mu = plotMu, cluster = rep(c,
                                                                nPoints), meanMu = rep(muMean, nPoints),
                                     lowerMu = rep(muLower[c], nPoints), upperMu = rep(muUpper[c],
                                                                                       nPoints), fillColor = rep(muColor[c], nPoints))
          z = z + 1
        }
        profileDF <- rbindlist(my.list)
        rownames(profileDF) <- seq(1, nrow(profileDF),
                                   1)
        plotObj <- ggplot(profileDF)
        plotObj <- plotObj + geom_hline(aes(yintercept = meanMu))
        plotObj <- plotObj + geom_boxplot(aes(x = as.factor(cluster),
                                              y = mu, fill = as.factor(fillColor)), outlier.size = 0.5)
        plotObj <- plotObj + geom_point(aes(x = as.factor(cluster),
                                            y = lowerMu, colour = as.factor(fillColor)),
                                        size = 1.5)
        plotObj <- plotObj + geom_point(aes(x = as.factor(cluster),
                                            y = upperMu, colour = as.factor(fillColor)),
                                        size = 1.5)
        plotObj <- plotObj + scale_fill_manual(values = c(high = "#CC0033",
                                                          low = "#0066CC", avg = "#33CC66")) + scale_colour_manual(values = c(high = "#CC0033",
                                                                                                                              low = "#0066CC", avg = "#33CC66")) + theme(legend.position = "none") +
          labs(x = "Cluster") + theme(axis.title.x = element_text(size = 10))
        if (j == 1) {
          plotObj <- plotObj + labs(y = "Mean") + theme(axis.title.y = element_text(size = 10,
                                                                                    angle = 90))
        }
        else {
          plotObj <- plotObj + theme(axis.title.y = element_blank())
        }
        plotObj <- plotObj + labs(title = covNames[j],
                                  plot.title = element_text(size = 10))
        plotObj <- plotObj + theme(plot.margin = unit(c(0.5,
                                                        ifelse(j == nCovariates, 1, 0), 0.5, ifelse(j ==
                                                                                                      1, 0.5, 0)), "lines")) + theme(plot.margin = unit(c(0,
                                                                                                                                                          0, 0, 0), "lines"))
        print(plotObj, vp = viewport(layout.pos.row = 1:3,
                                     layout.pos.col = j + 2))
        my.list <- vector("list", length(whichClusters))
        z = 1
        if (nContinuousCovs == 1) {
          if (useIndependentNormal) {
            sigmaMat <- profileStdDev[, meanSortIndex,
                                      1]
          }
          else {
            sigmaMat <- profileStdDev[, meanSortIndex,
                                      1, 1]
          }
        }
        else {
          if (useIndependentNormal) {
            sigmaMat <- profileStdDev[, meanSortIndex,
                                      (j - nDiscreteCovs)]
          }
          else {
            sigmaMat <- profileStdDev[, meanSortIndex,
                                      (j - nDiscreteCovs), (j - nDiscreteCovs)]
          }
        }
        sigmaMeans <- apply(sigmaMat, 2, mean)
        sigmaMean <- sum(sigmaMeans * clusterSizes)/sum(clusterSizes)
        sigmaLower <- apply(sigmaMat, 2, quantile, CI_alpha)
        sigmaUpper <- apply(sigmaMat, 2, quantile, 1-CI_alpha)
        plotMax <- max(sigmaUpper)
        sigmaColor <- ifelse(sigmaLower > rep(sigmaMean,
                                              length(sigmaLower)), "high", ifelse(sigmaUpper <
                                                                                    rep(sigmaMean, length(sigmaUpper)), "low",
                                                                                  "avg"))
        for (c in whichClusters) {
          plotSigma <- sigmaMat[, c]
          plotSigma <- plotSigma[plotSigma < plotMax]
          nPoints <- length(plotSigma)
          my.list[[z]] <- data.frame(sigma = plotSigma,
                                     cluster = rep(c, nPoints), meanSigma = rep(sigmaMean,
                                                                                nPoints), lowerSigma = rep(sigmaLower[c],
                                                                                                           nPoints), upperSigma = rep(sigmaUpper[c],
                                                                                                                                      nPoints), fillColor = rep(sigmaColor[c],
                                                                                                                                                                nPoints))
          z = z + 1
        }
        profileDF <- rbindlist(my.list)
        rownames(profileDF) <- seq(1, nrow(profileDF),
                                   1)
        plotObj <- ggplot(profileDF)
        plotObj <- plotObj + geom_hline(aes(yintercept = meanSigma))
        plotObj <- plotObj + geom_boxplot(aes(x = as.factor(cluster),
                                              y = sigma, fill = as.factor(fillColor)), outlier.size = 0.5)
        plotObj <- plotObj + geom_point(aes(x = as.factor(cluster),
                                            y = lowerSigma, colour = as.factor(fillColor)),
                                        size = 1.5)
        plotObj <- plotObj + geom_point(aes(x = as.factor(cluster),
                                            y = upperSigma, colour = as.factor(fillColor)),
                                        size = 1.5)
        plotObj <- plotObj + scale_fill_manual(values = c(high = "#CC0033",
                                                          low = "#0066CC", avg = "#33CC66")) + scale_colour_manual(values = c(high = "#CC0033",
                                                                                                                              low = "#0066CC", avg = "#33CC66")) + theme(legend.position = "none") +
          labs(x = "Cluster") + theme(axis.title.x = element_text(size = 10))
        if (j == 1) {
          plotObj <- plotObj + labs(y = "Std Dev") +
            theme(axis.title.y = element_text(size = 10,
                                              angle = 90))
        }
        else {
          plotObj <- plotObj + theme(axis.title.y = element_blank())
        }
        plotObj <- plotObj + theme(plot.margin = unit(c(0.5,
                                                        ifelse(j == nCovariates, 1, 0), 0.5, ifelse(j ==
                                                                                                      1, 0.5, 0)), "lines")) + theme(plot.margin = unit(c(0,
                                                                                                                                                          0, 0, 0), "lines"))
        print(plotObj, vp = viewport(layout.pos.row = 4:6,
                                     layout.pos.col = j + 2))
      }
    }
  }
  names(risk_plots) <- c("pred_risk","emp_risk","size",names(var_names))
  return(risk_plots)
}



#### Example ####

# var_names = list(age_at_enrollment=c("[18,30)","[30,40)","[40,50)","50+"),
#                  sex=c("Female","Male","Other sex"),
#                  svi=c("Very Low","Low","Moderate","High","Very High"),
#                  education=c("Less than high school graduate","High school graduate/GED",
#                              "Some college or technical school","Technical or Associate Degree",
#                              "College graduate"),
#                  employment_status=c("Employed"),
#                  pulm=c("Pulmonary conditions"),
#                  card=c("Cardiovascular conditions"),
#                  metab=c("Metabolic conditions"),
#                  psych=c("Psychiatric conditions"),
#                  cld=c("Chronic liver disease"),
#                  ckd=c("Chronic kidney disease"),
#                  cancer=c("Cancer/malignancy"),
#                  arthritis=c("Arthritis"),
#                  dvt_pe=c("Deep vein thrombosis/pulmonary embolism"),
#                  ssd_thal=c("Sickle cell disease/thalassemia"),
#                  immune=c("Weak immune system"),
#                  thyroid=c("Thyroid"),
#                  other=c("Other medical conditions"),
#                  kap_pho_q=c("Trust in public health officials"),
#                  kap_doctor_q=c("Trust in doctor"),
#                  kap_pharmacist_q=c("Trust in pharmacist"),
#                  kap_friends_q=c("Trust in friends"),
#                  kap_sm_q=c("Trust in social media"),
#                  # Update vax info ordering after rerun
#                  vax_info=c("Informed on new vaccine: A lot",
#                             "Informed on new vaccine: Some",
#                             "Informed on new vaccine: A little",
#                             "Informed on new vaccine: Nothing"),
#                  doc_rec_vax=c("Get vaxx if doc rec: Strongly agree",
#                                "Get vaxx if doc rec: Somewhat agree",
#                                "Get vaxx if doc rec: Neither agree or disagree",
#                                "Get vaxx if doc rec: Somewhat disagree",
#                                "Get vaxx if doc rec: Strongly disagree"),
#                  reasons_1_3_4 = c("Reason for vaxx: Protect me"),
#                  reasons_2 = c("Reason for vaxx: Protect others"),
#                  reasons_5 = c("Reason for vaxx: Doctor recommended"),
#                  reasons_6 = c("Reason for vaxx: Prevent life disruption"),
#                  reasons_7 = c("Reason for vaxx: Mandated"),
#                  reasons_99 = c("Reason for vaxx: Other"),
#                  reasons_no_1_2_6_7 = c("Reason for no vaxx: Prior protection"),
#                  reasons_no_9_10 = c("Reason for no vaxx: Safety concerns"),
#                  reasons_no_3 = c("Reason for no vaxx: Side effects"),
#                  reasons_no_4 = c("Reason for no vaxx: Not effective"),
#                  reasons_no_5 = c("Reason for no vaxx: Questioning eligibility"))
# 
# var_titles = c("Age","Sex","SVI","Education","Employment","Pulmonary",
#                "Cardiovascular","Metabolic","Psychiatric",
#                "Chronic liver disease","Chronic kidney disease","Cancer/malignancy",
#                "Arthritis","DVT/PE","SCD/Thal","Weak immune",
#                "Thyroid","Other medical conditions","Trust: PHO","Trust: Doctor","Trust: Pharmacist",
#                "Trust: Friends","Trust: Social media","Vaccine Information","Doctor Recommendation",
#                "Reason: Protect me","Reason: Protect others","Reason: Doctor recommended","Reason: Prevent life disruption",
#                "Reason: Mandated","Reason: Other","Reason no: Prior protection","Reason no: Safety concerns",
#                "Reason no: Side effects","Reason no: Not effective","Reason no: Questioning eligibility")
# 
# test <- plot_risk_all(riskProfileObj2,whichCovariates = 1:36,var_names = var_names,var_titles = var_titles)
# 
# test$age_at_enrollment +
#   labs(y="Predicted Probability of Vaccination") +
#   theme(axis.title.y = element_text(size = 14)) 
# plot_demo <- ggpubr::ggarrange(test$age_at_enrollment +
#                                  labs(y="Predicted Probability of Vaccination") +
#                                  theme(axis.title.y = element_text(size = 14)) ,
#                                test$sex,test$svi,test$employment_status,nrow=1)
# ggsave(filename="C:/Users/mcgonitw/OneDrive - VUMC/Documents/Disease Transmission/VIEW/BPR Analyses/demo_plots.pdf",
#        plot=plot_demo,width=4096,height=2160,units="px",limitsize = F)
# plot_comorb1 <- ggpubr::ggarrange(test$pulm +
#                                     labs(y="Predicted Probability of Vaccination") +
#                                     theme(axis.title.y = element_text(size = 14)) ,
#                                test$card,test$metab,test$psych,test$cld,test$ckd,test$arthritis,nrow=1)
# ggsave(filename="C:/Users/mcgonitw/OneDrive - VUMC/Documents/Disease Transmission/VIEW/BPR Analyses/comorb1_plots.pdf",
#        plot=plot_comorb1,width=4096,height=2160,units="px",limitsize = F)
# plot_comorb2 <- ggpubr::ggarrange(test$cancer +
#                                     labs(y="Predicted Probability of Vaccination") +
#                                     theme(axis.title.y = element_text(size = 14)) ,
#                                   test$dvt_pe,test$ssd_thal,test$immune,test$thyroid,test$other,nrow=1)
# ggsave(filename="C:/Users/mcgonitw/OneDrive - VUMC/Documents/Disease Transmission/VIEW/BPR Analyses/comorb2_plots.pdf",
#        plot=plot_comorb2,width=4096,height=2160,units="px",limitsize = F)
# plot_kap1 <- ggpubr::ggarrange(test$kap_pho_q +
#                                  labs(y="Predicted Probability of Vaccination") +
#                                  theme(axis.title.y = element_text(size = 14)) ,
#                                test$kap_doctor_q,test$kap_pharmacist_q,test$kap_friends_q,test$kap_sm_q,test$vax_info,test$doc_rec_vax,nrow=1)
# ggsave(filename="C:/Users/mcgonitw/OneDrive - VUMC/Documents/Disease Transmission/VIEW/BPR Analyses/kap1_plots.pdf",
#        plot=plot_kap1,width=4096,height=2160,units="px",limitsize = F)
# plot_kap2 <- ggpubr::ggarrange(test$reasons_1_3_4 +
#                                  labs(y="Predicted Probability of Vaccination") +
#                                  theme(axis.title.y = element_text(size = 14)) ,
#                                test$reasons_2,test$reasons_5,test$reasons_6,test$reasons_7,test$reasons_99,nrow=1)
# ggsave(filename="C:/Users/mcgonitw/OneDrive - VUMC/Documents/Disease Transmission/VIEW/BPR Analyses/kap2_plots.pdf",
#        plot=plot_kap2,width=4096,height=2160,units="px",limitsize = F)
# plot_kap3 <- ggpubr::ggarrange(test$reasons_no_1_2_6_7 +
#                                  labs(y="Predicted Probability of Vaccination") +
#                                  theme(axis.title.y = element_text(size = 14)) ,
#                                test$reasons_no_9_10,test$reasons_no_3,test$reasons_no_4,test$reasons_no_5,nrow=1)
# ggsave(filename="C:/Users/mcgonitw/OneDrive - VUMC/Documents/Disease Transmission/VIEW/BPR Analyses/kap3_plots.pdf",
#        plot=plot_kap3,width=4096,height=2160,units="px",limitsize = F)
# Function: plot_risk_only
# Takes risk object from PReMiuM::calcAvgRiskAndProfile()
# Outputs predicted risk boxplot with empirical/predicted means overlayed
plot_risk_only <- function(riskProfileObj){
  # Mean predicted risk
  mean_risk <- apply(riskProfileObj$risk[,,1],2,mean)
  # Order based on predicted mean risk
  risk_order <- order(mean_risk)
  # Order based on empirical risk
  emp_order <- order(riskProfileObj$empiricals)
  
  # Predicted posterior  risk
  risk_dt <- riskProfileObj$risk[,risk_order,1]
  colnames(risk_dt) <- paste0(1:length(risk_order))
  risk_dt1 <- tibble(Cluster = factor(rep(1:length(risk_order),each=2e4),
                                      levels=1:length(risk_order),
                                      labels=paste0("Cluster ",1:length(risk_order))), 
                     `Predicted Risk`=as.vector(risk_dt))
  # Empirical risk
  emp_risk_dt <- tibble(Cluster = factor(1:length(risk_order),
                                         levels=1:length(risk_order),
                                         labels=paste0("Cluster ",1:length(risk_order))),
                        `Empirical Risk` = riskProfileObj$empiricals[risk_order])
  # Risk size
  mean_risk_size_dt <- tibble(Cluster = factor(1:length(risk_order),
                                               levels=1:length(risk_order),
                                               labels=paste0("Cluster ",1:length(risk_order))),
                              `Mean Risk` = mean_risk[risk_order],
                              Size=riskProfileObj$riskProfClusObj$clusterSizes[risk_order])
  # Collapse predicted and empirical risks for plot
  tworisk <- bind_rows(mean_risk_size_dt %>%
                         mutate(Type="Mean Predicted Risk",
                                Risk=`Mean Risk`),
                       emp_risk_dt  %>%
                         mutate(Type="Empirical Risk",
                                Risk = `Empirical Risk`)) %>%
    select(Cluster,Risk,Size,Type) %>%
    mutate(Type= as.factor(Type))
  
  # Predicted risk with cluster size information
  box_dt <- left_join(risk_dt1,mean_risk_size_dt[,c("Cluster","Size")],by="Cluster")
  
  plotObj <- ggplot(data=NULL) +
    # Mean posterior risk line
    geom_hline(yintercept=mean(mean_risk), linetype="dashed", color = "black") +
    # Predicted risk boxplots
    geom_boxplot(data=box_dt,
                 aes(x=Cluster, y=`Predicted Risk`,fill=Cluster,weight=Size),
                 varwidth = TRUE, alpha=0.3,show.legend = F) +
    scale_fill_viridis(discrete=T,option="H",direction=-1) +
    # Mean predicted/empirical risk
    geom_point(data=tworisk,
               aes(x=Cluster,y=Risk,color=Type,shape=Type),size=3,stroke=1.1) +
    scale_color_manual(values=c("#3399FF","#00FFFF")) +
    scale_shape_manual(values=c(24,21)) + 
    # Formatting
    labs(x="Cluster",y="Predicted Risk",shape="Risk Type",color="Risk Type") +
    theme_bw() +
    theme(axis.text.x = element_text(size=12,angle = 45, vjust = 1, hjust=1),
          axis.text.y = element_text(size=12),
          axis.title.x = element_blank(),
          axis.title.y = element_text(size=14),
          axis.ticks.y = element_line(linewidth=1))  
  
  return(plotObj)
}

# risk_plot <- plot_risk_only(riskProfileObj2)
# ggsave(filename="C:/Users/mcgonitw/OneDrive - VUMC/Documents/Disease Transmission/VIEW/BPR Analyses/risk_plot.pdf",
#        plot=risk_plot,dpi="print",limitsize = F)
