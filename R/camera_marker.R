# Marker detection and raw-count CAMERA wrapper
# This file merges the original ude.R core functions and the raw-count path from camera.R.
# The old CAMERA object class and multimodal/object dispatch path were removed.


#' Permutation of two of all categories
#' @param vec A vector of elements where my permutation performs
#' 
#' @return Returns a list of permutations of two elements
#' 
#' 
perm2 = function(vec){
  out = list()
  flag = 1
  for(i in vec){
    for(j in setdiff(vec,i)){
      out[[flag]] = c(i,j)
      flag = flag+1
    }
  }
  out = do.call(cbind,out)
  return(out)
}

#' Cauchy combination rules
#' @param pvalues A n x m pvalue matrix; n genes, m permutations
#' @param weights A n x m weighs matrix for each genes in each permutation
#' 
#' @export 
#' 
#' @return Returns a n-length combined pvalues 
#' 
CombinePValues = function(pvalues, weights=NULL){
  if(!is.matrix(pvalues)){pvalues = as.matrix(pvalues)}
  ## to avoid extremely values
  pvalues[which(pvalues==0)] = 5.55e-17
  pvalues[which((1-pvalues)<1e-3)] = 0.99
  
  num_pval = ncol(pvalues)
  num_gene = nrow(pvalues)
  if(is.null(weights)){
    weights = matrix(rep(1.0/num_pval, num_pval*num_gene), ncol=num_pval )
  }# end fi
  if( (nrow(weights) != num_gene) || (ncol(weights) != num_pval)){
    stop("the dimensions of weights does not match that of combined pvalues")
  }# end fi
  
  Cstat = tan((0.5 - pvalues)*pi)
  
  wCstat = weights*Cstat
  Cbar = apply(wCstat, 1, sum)
  #combined_pval = 1.0/2.0 - atan(Cbar)/pi
  combined_pval = 1.0 - pcauchy(Cbar)	
  combined_pval[which(combined_pval <= 0)] = 5.55e-17
  return(combined_pval)
}# end func




#' Regress out the sample batch effects
#' @param data.expr An expression matrix to regress the effects of latent.data out
#' of should be the complete expression matrix in genes x cells
#' @param latent.data A matrix or data.frame of latent variables, should be cells
#' x latent variables, the colnames should be the variables to regress
#' @param features.regress An integer vector representing the indices of the
#' genes to run regression on
#' @param model.use Model to use, one of 'linear', 'poisson', or 'negbinom'; pass
#' NULL to simply return data.expr
#' @param use.umi Regress on UMI count data
#' @param verbose Display a progress bar
#' 
#' @importFrom stats as.formula glm lm p.adjust pcauchy predict residuals
#'  
#' 
RegressOutMatrix = function(data.expr,
                            latent.data = NULL,
                            features.regress = NULL,
                            model.use = NULL,
                            use.umi = FALSE,
                            verbose = FALSE) {
  
  ## Do we bypass regression and simply return data.expr?
  bypass = vapply(X = list(latent.data, model.use), FUN = is.null, FUN.VALUE = logical(length = 1L) )
  
  if (any(bypass)) {
    return(data.expr)
  }## end fi
  
  ## Check model.use
  possible.models = c("linear", "poisson", "negbinom")
  if (!model.use %in% possible.models) {
    stop(paste(
      model.use,
      "is not a valid model. Please use one the following:",
      paste0(possible.models, collapse = ", ")
    ))
  }## end fi
  
  ## Check features.regress
  if (is.null(x = features.regress)) {
    features.regress = 1:nrow(x = data.expr)
  }## end fi
  
  if (is.character(x = features.regress)) {
    features.regress = intersect(x = features.regress, y = rownames(x = data.expr))
    if (length(x = features.regress) == 0) {
      stop("Cannot use features that are beyond the scope of data.expr")
    }## end fi
  } else if (max(features.regress) > nrow(x = data.expr)) {
    stop("Cannot use features that are beyond the scope of data.expr")
  }## end fi
  
  ## Check data set dimensions
  if (nrow(x = latent.data) != ncol(x = data.expr)) {
    stop("Uneven number of cells between latent data and expression data")
  }## end fi
  
  use.umi = ifelse(test = model.use != 'linear', yes = TRUE, no = use.umi)
  
  ## Create formula for regression
  vars.to.regress = colnames(x = latent.data)
  fmla = paste('GENE ~', paste(vars.to.regress, collapse = '+'))
  fmla = as.formula(object = fmla)
  if (model.use == "linear") {
    # In this code, we'll repeatedly regress different Y against the same X
    # (latent.data) in order to calculate residuals.  Rather that repeatedly
    # call lm to do this, we'll avoid recalculating the QR decomposition for the
    # latent.data matrix each time by reusing it after calculating it once
    regression.mat = cbind(latent.data, data.expr[1,])
    colnames(regression.mat) = c(colnames(x = latent.data), "GENE")
    #qr = lm(fmla, data = regression.mat, qr = TRUE)$qr
    modelfit = lm(fmla, data = regression.mat, qr = T)
    qr = modelfit$qr
    rm(regression.mat)
  }## end fi
  
  ## Make results matrix
  data.resid = matrix(nrow = nrow(x = data.expr), ncol = ncol(x = data.expr) )
  
  
  for (i in 1:length(x = features.regress)) {
    x = features.regress[i]
    regression.mat = cbind(latent.data, data.expr[x, ])
    colnames(x = regression.mat) = c(vars.to.regress, 'GENE')
    regression.mat = switch(
      EXPR = model.use,
      'linear' = qr.resid(qr = qr, y = data.expr[x,]),
      'poisson' = residuals(object = glm(
        formula = fmla,
        family = 'poisson',
        data = regression.mat),
        type = 'pearson'))
    
    data.resid[i, ] = regression.mat
    

  }## end for
  
  ## start if
  if (use.umi) {
    data.resid = log1p(x = sweep(x = data.resid, MARGIN = 1, STATS = apply(X = data.resid, MARGIN = 1, FUN = min), FUN = '-' ))
  }##end fi
  
  dimnames(x = data.resid) = dimnames(x = data.expr)
  return(data.resid)
}## end func



#' Fitting the firth logistic regression model to perform unique marker gene analysis for clustered scRNA-seq data
#' 
#' @param data.use Log-normalized gene expression matrix; rows are genes and columns as cells
#' @param sample.id Character vector of sample information in metadata. 
#' @param cluster.id Character vector of cluster information in metadata. 
#' @param up.thr Numberic value in [0,1] as the proportion of the remaining clusters in which a gene is upregulated in the interested group compared with it. Highter, the more strict. Default 0.9.
#' @param num.core Number of cores in multi-threaded running. Default is 1.
#' @param verbose Bool variable to indicate if print the message.
#' 
#' @importFrom utils combn 
#' @importFrom Matrix rowMeans rowSums
#' @import logistf
#' @import foreach
#' @import doParallel
#' @export
#' 
#' 
FindAllUniqueMarkers = function(data.use,
                                sample.id,
                                cluster.id,
                                up.thr = 0.9,
                                verbose = T,
                                num.core = 1){
  
  
  ## ******************************************* ##
  ##       function for one comparison           ##
  ## ******************************************* ##
  clusters = unique(cluster.id)
  runOneCompare = function(ident.1, ident.2){
    cells.1 = which(cluster.id == ident.1)
    cells.2 = which(cluster.id == ident.2)
    sub_data.use = data.use[,c(cells.1, cells.2), drop = F]
    sub_group = cluster.id[c(cells.1, cells.2)]
    sub_sample = sample.id[c(cells.1, cells.2)]
    outcome = as.numeric(sub_group == ident.1)
    
    # Step1: decide to remove batch effects
    # 1. escape when there is no batch information
    # 2. escape when each ident contains only one batch
    # modified by ningjin; 2023-9-14 20:06
    if(length(unique(sub_sample))==1){
      resi = sub_data.use
      resi = resi[rowSums(resi)!=0, , drop = F] ## remove some genes
    }else{
      latent.data = data.frame(sample = sub_sample)

      ## ningjin 2025-4-19 we dont need rownames and it may bring errors
      #rownames(latent.data) = colnames(sub_data.use)
      resi = RegressOutMatrix(data.expr = sub_data.use, 
                                latent.data = latent.data,
                                model.use = 'linear',
                                features.regress = NULL,
                                verbose = F)
      resi = resi[rowSums(resi)!=0, ,drop = F]
    }## end batch regression

    ## ********************************** ##
    ##           firth's model            ##
    ## ********************************** ##
    ## modified by ningjin; we change the loop to foreach to catch error if happened

    res_firth = lapply(seq_len(nrow(resi)), function(k) {
      res_tmp = tryCatch({
        # filr = logistf(outcome ~ resi[k,])
        gene_expr <- as.numeric(resi[k, ])
        filr <- logistf::logistf(outcome ~ gene_expr)
        res_tmp = c(beta=filr$coefficients[2], pvalue=filr$prob[2])
      },
      warning = function(war) {return(paste0('logistf warining: escape the gene ',rownames(resi)[k]))},
      error = function(err) {return(paste0('logistf error: escape the gene ',rownames(resi)[k]))},
      finally = {
        # return('other things')
      })
      return(res_tmp)
    })

    ## collect results 
    output_idx = which(unlist(lapply(res_firth, length)) == 2)
    res_firth = res_firth[output_idx] %>% do.call(rbind,.)
    rownames(res_firth) = rownames(resi)[output_idx]
    colnames(res_firth) = c('beta','pvalue')

    return(res_firth)
  }## end function
  
  ## ******************************************************
  ##           run for all group comparison
  ## ******************************************************
  all_res_list = list() 
  ## combination of clusters
  ident.comb = combn(clusters,2)
  ## start loop for comparisons
  all_res_list = parallel::mclapply(1:ncol(ident.comb), mc.cores = num.core, function(i.comb)
  { 
    ident.1 = ident.comb[1,i.comb]
    ident.2 = ident.comb[2,i.comb]
    ## ningjin 20240701
    if(verbose){
      cat(paste0("### Logistf on ",ident.1, " versus ",ident.2,"...\n"))
    }
    output = runOneCompare(ident.1, ident.2) 
    return(output)
  })
  print("Pair-wise differential expression test done!")
  res_name = lapply(1:ncol(ident.comb), function(x) paste0(ident.comb[1,x],'_versus_',ident.comb[2,x])) %>% unlist
  names(all_res_list) = res_name
  rm(res_name)
  
  ## for the rest of comparisons
  ident.perm = perm2(clusters)
  for(i in 1:ncol(ident.perm)){
    res_name = paste0(ident.perm[1,i],'_versus_',ident.perm[2,i])
    if(!(res_name %in% names(all_res_list))){
      res_tmp = all_res_list[[paste0(ident.perm[2,i],'_versus_',ident.perm[1,i])]]
      ## inverse the effect
      ## the first column is beta from firth model
      res_tmp[,1] = -as.vector(res_tmp[,1])
      #res_new = data.frame(beta=-res_tmp[,1], pvalue = res_tmp[,2],row.names=rownames(res_tmp))
      all_res_list[[res_name]] = res_tmp
      rm(res_name)
    }
  }

  ## collect all firth model results
  output = list() # final output 
  for(ident.one in clusters){
    res_name = setdiff(clusters, ident.one)
    res_relative = all_res_list[paste0(ident.one,'_versus_',res_name)]
    ## cauchy combination rule ##
    pvs = lapply(res_relative, function(x) return(x[, 2]))
    shared_genes = lapply(pvs, names) %>% Reduce(intersect,.)
    pvs = lapply(pvs, function(x) x[shared_genes] ) %>% do.call(cbind,.)
    if(ncol(pvs) == 1){
      combined.pv = as.vector(pvs)
    }else{
      combined.pv = CombinePValues(pvs)}
    
    avg_beta = lapply(res_relative, function(x){x[shared_genes,1]}) %>% do.call(cbind,.) %>% rowMeans(.)
    
    de_res = lapply(res_relative, function(x){matrix(x[shared_genes,], nrow = length(shared_genes))}) %>% do.call(cbind,.) %>% as.data.frame()
    colnames(de_res) = lapply(res_name, function(j){paste0(c('beta.','pv.'),j)}) %>% unlist
    rownames(de_res) = shared_genes
    
    de_res[,'gene'] = shared_genes
    de_res[,'avg_beta'] = avg_beta
    de_res[,'combined.pv'] = combined.pv
    de_res[,'p.adjust'] = p.adjust(combined.pv, method = 'BH')
    
    ## check if upregulated ##
    #beta_mat = de_res[,grep('beta.',colnames(de_res))]
    #pv_mat = de_res[,grep('pv.',colnames(de_res))]
    beta_mat = de_res[,paste0("beta.",res_name), drop = F]
    pv_mat = de_res[,paste0("pv.",res_name), drop = F]
    ## modified by ningjin 2025-4-23 add upregulation prop
    up_ratio=apply(beta_mat, 1, function(x) length(which(x>0))/length(x))
    de_res$up_ratio=up_ratio
    ## modified by ningjin 2023-9-4
    ## we want it upregulated to some extent across groups
    changes = ifelse(up_ratio >= up.thr, 'upregulated','not upregulated')
    ## ningjin 2024-09-25 10:42
    changes[de_res[,"p.adjust"]> 0.05] = "not upregulated"
    de_res$change = changes
    output[[ident.one]] = de_res
  }
  
  ## finally output as list of model fits results
  return(output)
}



#'
#' Compute gene expression percent of single-cell RNA data.
#' 
#' @param counts Gene expression raw count matrix.
#' @param cluster.id Character vector of cluster information in metadata. 
#' @param sub.genes Subset of gene names. Default is NULL, then all genes will be used.
#' 
#' @importFrom Matrix sparseMatrix
#' @export
#' 
ComputePCT = function(counts, cluster.id = NULL, sub.genes = NULL){
    ## check counts
    if (is.null(rownames(counts))) {
      stop("ComputePCT(): counts must have gene names as rownames.")
    }

    ## subset genes
    if (!is.null(sub.genes)) {
      sub.genes <- unique(sub.genes)

      missing.genes <- setdiff(sub.genes, rownames(counts))
      if (length(missing.genes) > 0) {
        stop(
          "ComputePCT(): given genes exceed the range of genes in counts. Missing genes include: ",
          paste(head(missing.genes, 10), collapse = ", "),
          ifelse(length(missing.genes) > 10, " ...", "")
        )
      }

      counts <- counts[sub.genes, , drop = FALSE]
    }

    ## binary expression matrix: gene x cell
    expr.bin <- counts > 0

    ## case 1: compute pct across all cells
    if (is.null(cluster.id)) {
      out <- Matrix::rowMeans(expr.bin)
      names(out) <- rownames(counts)
      return(out)
    }

    ## check cluster.id
    if (length(cluster.id) != ncol(counts)) {
      stop("ComputePCT(): length(cluster.id) must be equal to ncol(counts).")
    }

    if (any(is.na(cluster.id))) {
      stop("ComputePCT(): cluster.id contains NA values.")
    }

    ## preserve the original order of cluster labels
    groups <- unique(as.character(cluster.id))
    cluster.factor <- factor(as.character(cluster.id), levels = groups)

    ## cell x cluster indicator matrix
    design <- Matrix::sparseMatrix(
      i = seq_along(cluster.factor),
      j = as.integer(cluster.factor),
      x = 1,
      dims = c(length(cluster.factor), length(groups)),
      dimnames = list(colnames(counts), groups)
    )

    ## number of cells in each cluster
    group.size <- as.numeric(table(cluster.factor)[groups])

    ## gene x cluster: number of cells with expression > 0
    pct <- expr.bin %*% design

    ## divide by cluster size
    pct <- sweep(as.matrix(pct), 2, group.size, "/")

    rownames(pct) <- rownames(counts)
    colnames(pct) <- groups

    return(pct)
}

#'
#' Compute gene score based on combined pvalue and gene expression percents.
#' 
#' @param de_model Results of FindAllUniqueMarkers().
#' @param PCT_mat Gene expression percent matrix. Rows are genes and columns are clusters.
#' 
#' @export
#' 
ComputeGeneScore = function(de_model,PCT_mat){
  PCT_mat[which(PCT_mat == 0,arr.ind = T)] = 1e-10
  alltypes = names(de_model)
  for(i.celltype in alltypes){
    degs = rownames(de_model[[i.celltype]])[de_model[[i.celltype]]$change == 'upregulated' & de_model[[i.celltype]]$p.adjust < 0.05]
    if(length(degs)==0){
      de_model[[i.celltype]]$genescore=-1
    }else{
      ## Cstats ##
      #pvalues = as.matrix(de_model[[i.celltype]][degs,grep('pv\\.',de_model[[i.celltype]] %>% colnames)])
      alter_types = setdiff(alltypes,i.celltype)
      pvalues = as.matrix(de_model[[i.celltype]][degs,paste0("pv.",alter_types)])
      pvalues[which(pvalues==0)] = 5.55e-17
      pvalues[which((1-pvalues)<1e-3)] = 0.99
      
      num_pval = ncol(pvalues)
      num_gene = nrow(pvalues)
      weights = matrix(rep(1.0/num_pval, num_pval*num_gene), ncol=num_pval )
      Cstat = tan((0.5 - pvalues)*pi)
      ## scale the statistic
      Cstat_scale = t(apply(Cstat, 1, function(x) (x-min(x))/(max(x)-min(x))))
      Cstat_scale[which(is.nan(Cstat_scale))] = 1
      ## gene by npval
      wCstat = weights*Cstat_scale
      
      ## pct
      Cbar = matrix(nrow = num_gene, ncol = num_pval, dimnames = list(degs,NULL))
      for (j in seq(num_pval)) {
        pct = PCT_mat[degs,i.celltype]/PCT_mat[degs, setdiff(alltypes, i.celltype)[j]]
        Cbar[,j] = wCstat[,j] * pct
      }
      Cbar = rowMeans(Cbar)
      output = sort(Cbar, decreasing = T)
      output = output[output > 0]
      new_df = de_model[[i.celltype]]
      new_df$genescore=-1
      new_df$genescore[match(names(output), rownames(new_df))] = output
      new_df = arrange(new_df, desc(genescore))
      de_model[[i.celltype]] = new_df
    }
  }
  
  return(de_model)
}



#'
#' Compute gene score and perform predictions.
#' 
#' @param de_model Results of FindAllUniqueMarkers().
#' @param marker_list List of makers, with list names being cell type names.
#' @param ntop Number of top highly expressed genes counted as potential markers; default we use all genes.
#' 
#' @importFrom stringr str_to_title
#' @importFrom utils head
#' @export
#' 
ComputePrediction = function(de_model, marker_list,ntop=NULL){
  alltypes = names(de_model)
  
  # check if the genes from real data is uppercase
  if(rownames(de_model[[1]])[1] == toupper(rownames(de_model[[1]])[1])){
    ## to upper
    marker_list = lapply(marker_list, toupper)
  }else{
    ## to captical first letter
    marker_list = lapply(marker_list, str_to_title)
  }
  
  # init
  score_list = list()
  de_list = list()
  modelmarker_df = data.frame()
  predict_df = data.frame()
  
  ## test if performed gene score computation ##
  flag = all(unlist(lapply(de_model, function(df)"genescore" %in% colnames(df))))
  if(!flag){
    stop("Compute gene score before prediction.")
  }
  
  for (i.celltype in alltypes) {
    Cbar = de_model[[i.celltype]]$genescore
    names(Cbar) = de_model[[i.celltype]]$gene
    Cbar = Cbar[Cbar >= 0] # while some statistic will be negative; ningjin 2023-9-5
    Cbar = sort(Cbar, decreasing = T)
    de = names(Cbar)
    score = lapply(marker_list, function(markers){
      markers = intersect(names(Cbar),markers)
      if(!is.null(ntop)){markers=head(markers,ntop)}
      if(length(markers) == 0){
        out = 0
      }else{
        out = sum(Cbar[markers])
      }
      return(out)
    }) %>% unlist 
    # order the score
    score = sort(score, decreasing = T)
    if(length(score)>1 & !all(score == 0) & length(unique(score))!=1){
      score = (score - min(score))/(max(score) - min(score))
    }
    ## else, keep the score
    score_list[[i.celltype]] = score
    ## we record the de genes
    if(is.null(de)){
      de_list[[i.celltype]] = "* No useful DE gene *"
    }else{
      de_list[[i.celltype]] = de
    }
    ## we record the overlapped marker
    if(!all(score == 0)){
      for(im in names(score)[score>0]){
        df = data.frame(
          cluster = i.celltype, 
          celltype = im, 
          ude = paste(intersect(de,marker_list[[im]]), collapse = ","),
          score = score[im])
        rownames(df) = NULL
        modelmarker_df = rbind(modelmarker_df, df)
      }
    }
    
    predict_df = rbind.data.frame(predict_df,
                                   data.frame(cluster = i.celltype,
                                              prediction = ifelse(all(score == 0),'* Loss of match *',names(score)[1])))
    rownames(predict_df) = NULL
  }
  return(list(degs = de_list,
              predict = predict_df,
              scores = score_list,
              markers = modelmarker_df))
}


#'
#' Plot gene score for clusters regarding each possible cell types.
#' 
#' @param res A cellLabeler results with prediction 
#' @return A ggplot displaying prediction scores 
#' @import ggplot2
#' @export
#' 
PlotModelScore = function(res){

  score_list = res$ModelScores
  if(is.null(score_list)){
    stop("## The input results has not been with prediction information.")
  }

  base_df = data.frame()
  selected_types = c()
  for (i in seq(length(score_list))) {
    tmp = data.frame(cluster = names(score_list)[i], prediction = names(score_list[[i]]), score = score_list[[i]])
    base_df = rbind.data.frame(base_df, tmp)
    # we only show important
    selected_types = c(selected_types, names(score_list[[i]])[score_list[[i]] > mean(score_list[[i]])])
  }
  base_df = base_df[base_df$prediction %in% unique(selected_types),]
  rownames(base_df) = NULL

  ## set factor levels
  tmp_df=base_df[base_df$score>0.5,]
  tmp_df=arrange(tmp_df,cluster,desc(score))
  levels_vec=unique(tmp_df$prediction)
  levels_vec = c(levels_vec, setdiff(sort(unique(base_df$prediction)),levels_vec))
  base_df$cluster = factor(base_df$cluster)
  base_df$prediction = factor(base_df$prediction, levels=levels_vec)

  ## selected score = 1 celltypes
  top1_df = subset(base_df, score==1)
  ## selected score >= 0.9 celltypes
  top2_df = subset(base_df, score>=0.9 & score<1)
  
  p = ggplot(base_df, aes(y = prediction, x = cluster,colour = score, size = score))+
    geom_point(data = top1_df, aes(x = cluster, y = prediction),size=8, shape = 21, colour = 'red',fill=NA)+
    geom_point(data = top2_df, aes(x = cluster, y = prediction),size=8, shape = 21, colour = 'black',fill=NA)+
    scale_size(range = c(1,5),guide = 'none')+
    xlab('Cluster')+ylab('CAMERA prediction')+
    labs(x = "Cluster", y = "CAMERA prediction", colour = 'Enrichment score',
      caption = "Dot size also represents the score\nRed circle highlights top 1 score\n Black circle notates score exceed 0.9")+
    geom_point()+
    scale_color_gradient(low = "#70D7DD", high = "#E85C90")+
    theme_bw()+
    theme(axis.text.x = element_text(angle = 30, hjust = 1, vjust = 1),
          axis.text = element_text(size = 10, colour = 'black'),
          axis.title = element_text(size = 15))
  return(p)
}


#' Plot potential top marker genes for each clusters
#' @param res Output of camera()
#' @param counts Raw count gene expression matrix
#' @param ntop Number of top marker genes for each cluster
#' @return A ggplot
#' 
#' @import ggplot2
#' @import dplyr
#' @import ComplexHeatmap
#' @import circlize
#' @import RColorBrewer
#' @importFrom utils head
#' @importFrom stats setNames
#' @importFrom grid gpar
#' 
#' 
PlotMarkerExpr <- function(res,counts,ntop=3){
  ude=res$ude
  metadata = res$metadata
  df1=metadata[,c("cluster","prediction")] %>% distinct(prediction,cluster) %>% arrange(prediction,cluster)
  clusters=df1$cluster
  genes = lapply(ude[clusters], function(x) head(x,ntop))
  genes = unique(unlist(genes))
  ## compute expression level ##
  data.use =Seurat::NormalizeData(counts)
  avg_list = list()
  for(id in clusters){
    value = data.use[genes, metadata$cell[metadata$cluster==id]] %>% rowMeans
    avg_list[[id]]=value
  }
  avg_mat = do.call(cbind,avg_list)
  df1$cluster = factor(df1$cluster,levels=unique(df1$cluster))
  df1$prediction = factor(df1$prediction, levels=unique(df1$prediction))

  ## heatmap plot ##
  #library(circlize)
  #library(RColorBrewer)
  col_fun = colorRamp2(c(min(avg_mat),mean(avg_mat), max(avg_mat)), c("white","#B2F5F5","#fdbb2d"))
  qual_col_pals = brewer.pal.info[brewer.pal.info$category == 'qual',]
  col_vector = unlist(mapply(brewer.pal, qual_col_pals$maxcolors, rownames(qual_col_pals)))
  n_col = length(unique(df1$prediction))
  celltype_col = setNames(col_vector[1:n_col],unique(df1$prediction))
  col_list = list('CAMERA Prediction'=celltype_col)

  col_annotation = HeatmapAnnotation('CAMERA Prediction' = df1$prediction, col = col_list)
  lgd = Legend(col_fun = col_fun, title = "Average expression", border = "black",
      title_position = "leftcenter-rot",legend_height = unit(3, "cm"))
  p = Heatmap(
      avg_mat,
      name="Average expression",
      show_heatmap_legend = T,
      col = col_fun,
      cluster_rows = F,                 
      cluster_columns = F,                  
      #row_title_side = "right",   
      #col_title_side = "left",                
      top_annotation = col_annotation,
      #right_annotation = row_anno,                
      border_gp = gpar(col = "black", lty = 2),
      use_raster=T)
  return(p)
}

#'
#' Collect all genes in the analysis,
#' 
#' @param de_model Results of FindAllUniqueMarkers().
#' 
allGenes = function(de_model){
  out = lapply(de_model, rownames) %>% unlist %>% unique()
  return(out)
}

#' Add markers to camera ude results and perform prediction
#' @param res A camera output list involoving at least ModelFits
#' @param markers Marker list with name being cell type names
#' 
#' @return A camera output list involoving predictions
#' 
#' @author Jin ning
#' 
#' @export 
#' 
#' 
AddMarkers = function(res,markers,ntop=NULL){
    modelfits = res$ModelFits
    flag = all(unlist(lapply(modelfits, function(df) "genescore"%in%colnames(df))))
    if(!flag){
      stop("Gene scores are required before cell-type annotation.")
    }
    pred = ComputePrediction(modelfits,markers,ntop)
    metadata0 = res$metadata[,setdiff(colnames(res$metadata), "prediction")]
    pred_df = ExpandPrediction(pred$predict)
    metadata = merge(metadata0,pred_df,by="cluster",all=T)
    metadata = metadata[,c("cell","cluster","prediction")]
    metadata = metadata[match(metadata0$cell, metadata$cell),]
    res$metadata = metadata    
    res$prediction = pred$predict
    res$ModelScores = pred$scores
    res$ModelMarkers = pred$markers
    return(res)
}




#' Split the prediction dataframe when there is combination before annotation 
#' @param prediction The dataframe of cell type annotation
#' 
#' @return The dataframe of cell type annotation
#' 
#' @export 
ExpandPrediction = function(prediction){
    comb_idx = which(grepl(" & ",prediction[,1]))
    if(length(comb_idx)>0){
        df1 = prediction[-comb_idx,,drop = F]
        for(idx in comb_idx){
        df = data.frame(
            cluster = strsplit(prediction[idx,1]," & ")[[1]],
            prediction = prediction[idx,2])
        df1 = rbind.data.frame(df1,df)
        }
        prediction = df1
    }
    rownames(prediction)=NULL
    return(prediction)
}




#' Update up-regulated DE genes given a new up.thr percent
#' 
#' @param modelfits A list of results from FindAllUniqueMarkers
#' @param up.thr Numeric value in [0,1] specifying the up-regulation threshold
#' @return A list of results in the format of FindAllUniqueMarkers() output
#' 
#' @export 
#' 
AdjustUpregulation = function(modelfits, up.thr){
    clusters = names(modelfits)
    new_modelfits = list()
    for(id in clusters){
      de_res = modelfits[[id]]
      res_name = setdiff(clusters, id)
      beta_mat = de_res[,paste0("beta.",res_name), drop = F]
      pv_mat = de_res[,paste0("pv.",res_name), drop = F]
      ## modified by ningjin 2023-9-4
      ## we want it upregulated to some extent across groups
      changes = ifelse(apply(beta_mat, 1, function(x) length(which(x>0))/length(x)) >= up.thr , 'upregulated','not upregulated')
      changes[de_res[,"p.adjust"] >0.05] = "not upregulated"
      de_res$change = changes
      new_modelfits[[id]] = de_res
    }
    
    return(new_modelfits)
}

#####################################################################
# Package: CAMERA
# Version: 1.0.0
# Modified: 2024-6-3 08:39; 2025-7-10 10:15
# Title :  
# Authors: Jin Ning and Shiquan Sun
# Contacts: ningjin@stu.xjtu.edu.cn; sqsunsph@xjtu.edu.cn
#          Xi'an Jiatong University, Center for Single-Cell Omics and Health
######################################################################

#'
#' Run CAMERA to detect uniquely expressed marker genes and perform automatic cell type annotation in scRNA-seq data analysis.
#' 
#' @param object A raw count gene expression matrix
#' @param markers A list of markers; names of the list should be cell type names; 
#' @param sample.id Character vectors of sample information for each cell. 
#' @param cluster.id Character vectors of cluster information for each cell. 
#' @param similar.gene Integer value as the number of top expressed genes in considering combining clusters before DE test
#' @param similar.pct Numeric value in [0,1] as the threshold to combine clusters before DE test when either two cluster have enough overlapped highly expressed genes. Default is 0.8.
#' @param lfc Limit testing to genes which show the maximum on average X-fold difference (log-scale) between the interested clusters and the rest others. Default is 0.5.
#' @param min.ccells Minimum number of cells in each cluster required. Default is 10.
#' @param max.cellsp Maximum downsamplng ratio (from 0 to 1); if NULL than all cells will be used in computation
#' @param max.genes Maximum number of highly expressed genes in each cluster required. Default is 100.
#' @param mod Character as "combine" or "all", specifying if combining similar clusters or not before DE test. Default is "combine"
#' @param up.thr Numberic value in [0,1] as the proportion of the remaining clusters in which a gene is upregulated in the interested group compared with it. Highter, the more strict. Default 0.9.
#' @param num.core Number of cores in multi-threaded running. Default is 1.
#' @param verbose Bool indicator to print the messages
#' 
#' @return A list of "ude", "prediction", "ModelScores" and "ModelFits"
#' 
#' @importFrom igraph graph_from_adjacency_matrix components
#' @importFrom Matrix rowMeans
#' @importFrom Seurat NormalizeData
#' @importFrom parallel mclapply
#' @importFrom utils head
#' @import dplyr
#' @import presto
#' 
#' @export
#' 
camera = function(object, 
                  cluster.id,
                  sample.id = NULL,
                  markers = NULL,
                  similar.gene = 20,
                  similar.pct = 0.9,
                  lfc = 0.1,
                  min.ccells = 10,
                  max.cellsp = NULL,
                  max.genes = 50,
                  mod = "combine",
                  up.thr = 0.9,
                  num.core = 10, 
                  ntop=NULL,
                  verbose = TRUE) {
    ## load in counts ##
    counts = object
    ## counts = as.matrix(counts) ## in case computation burden
    
    ###### filteration incase there is empty cell #####
    idx=which(colSums(counts)==0)
    if(length(idx)>0){
        print(paste0("Remove ",length(idx)," cell with empty gene expression."))
        counts = counts[,-idx,drop=F]
        sample.id=sample.id[-idx]
        cluster.id=cluster.id[-idx]
    }

    ## check gene names 
    if(is.null(rownames(counts))){
        stop("The input gene expression matrix must have gene names.")
    }
    
    if(is.null(colnames(counts))){
        stop("The input gene expression matrix must have cell names.")
    }

    if(any(is.na(cluster.id))){
        stop("The input cluster label cannot have NA values.")
    }

    if(any(is.na(sample.id))){
        stop("The input sample label cannot have NA values.")
    }

    if(length(cluster.id) != ncol(counts)){
        stop("The input gene expression and cluster labels are not in the same size.")
    }



    ## judge if the matrix has been normalized
    if(any(counts[,1] %% 1 != 0)){
        print("The input matrix has already been normalized.")
        data = counts
        
    }else{
        data = NormalizeData(counts, verbose = F)
    }
    
    
    ## record ##
    meta_record = data.frame(cell=colnames(counts),cluster=cluster.id)
    meta_record$sample = sample.id

    ## after records of original sample information, update sample information
    if(is.null(sample.id)){
        sample.id = rep("sample",length(cluster.id))
    }
    if(length(sample.id) != length(cluster.id)){
        stop("The input sample and cluster labels are not in the same size.")
    }
    ##***********************************************************##
    ##           down sample cells if required (optional)        ##
    ##***********************************************************##
    if(!is.null(max.cellsp)){
        if(!inherits(max.cellsp, "numeric")){
            stop("The input down-sampling proportion is not numeric value.")
        }
        if(max.cellsp > 1){
            warning("The input down-sampling proportion for each cluster exceed 1. It will be modified as 0.5 by default.")
            max.cellsp = 0.5
        }

        cat(paste0("Down-sampling for each cluster with the proportion ",max.cellsp,"...\n"))
        
        idx.sample = sample(1:ncol(object), ncol(object) * max.cellsp)
        counts = counts[,idx.sample]
        data = data[,idx.sample]
        sample.id = sample.id[idx.sample]
        cluster.id = cluster.id[idx.sample]
        rm(idx.sample)
    }

    if(mod == "combine"){	   
    ##*************************************************##
    ##   Combining similar clusters before DE test     ##
    ##*************************************************##
    cat("## Combining similar clusters before DE test.\n")
    ## compute log2FC for each clusters ##
    clusters = unique(cluster.id)

    # TopGenes_bylogFC = mclapply(clusters, mc.cores = num.core, function(ident.1)
    # {
    #     idx1 = which(cluster.id == ident.1)
    #     idx2 = which(cluster.id != ident.1)
    #     #avg.ident.1 = log(x = rowMeans(x = counts[,idx1, drop = F]) + 1, base = 2) 
    #     #avg.ident.2 = log(x = rowMeans(x = counts[,idx2, drop = F]) + 1, base = 2) 
    #     avg.ident.1 = log(x = rowMeans(x = exp(data[,idx1, drop = F])-1) + 1, base = 2) 
    #     avg.ident.2 = log(x = rowMeans(x = exp(data[,idx2, drop = F])-1) + 1, base = 2)
        
    #     log_foldchange = avg.ident.1 - avg.ident.2
    #     names(log_foldchange) = rownames(data)
    #     log_foldchange = log_foldchange[log_foldchange>0]
    #     output = sort(log_foldchange, decreasing = T)[seq(min(similar.gene, length(log_foldchange)))] %>% names
    #     return(output)
    # })

    ## we use presto wilcoxauc for calculation of top ranked genes
    presto_de = presto::wilcoxauc(data,cluster.id)
    presto_de = presto_de %>% filter(logFC>lfc) %>% arrange(group,desc(logFC))
    TopGenes_bylogFC = lapply(clusters,function(x) head(presto_de$feature[presto_de$group==x],similar.gene))
    names(TopGenes_bylogFC) = clusters

    ## combination idx of either two clusters ##
    comb_mat = combn(clusters,2)
    comb_overlap = lapply(seq(ncol(comb_mat)), function(id) TopGenes_bylogFC[comb_mat[,id]] %>% Reduce(intersect,.) %>% length) %>% unlist
    idx = which(comb_overlap > similar.gene*similar.pct)
    
    adj_matrix = matrix(0, nrow = length(TopGenes_bylogFC), ncol = length(TopGenes_bylogFC))
    colnames(adj_matrix) = rownames(adj_matrix) = names(TopGenes_bylogFC)
    for(i in idx){
        adj_matrix[comb_mat[1,i], comb_mat[2,i]] = 1
    }
    adj_matrix = adj_matrix+t(adj_matrix)-diag(diag(adj_matrix))
    
    # Convert adjacency matrix to graph #
    g = graph_from_adjacency_matrix(adj_matrix, mode = "undirected")
    components_g = components(g)
    # membership is a character vector while names being our cluster names and values being the splited group
    membership = components_g$membership
    ## for each loop, we judge if there still remain more to be combined ##
    cluster.id.ori = cluster.id
    if(max(table(membership)) > 1) {
        message(paste0("## Clusters have been combined before DE test."))
        tobeCombined = names(table(membership))[table(membership) > 1]
        for(id in tobeCombined)
        {
        grouplabel = names(membership)[membership == id]
        cluster.id[cluster.id %in% grouplabel]= paste(grouplabel,collapse = " & ")
        }
    } ## end combination in graph

    }else{
        cat("## Do not check and combine clusters before DE test.\n")
    } ## end mod fi

    

  ##********************************************************##
	##   Removing clusters with few cells after combination   ##
	##********************************************************##
    clusters = unique(cluster.id)
    clusters.size = table(cluster.id)
    clusters.filter = names(clusters.size)[clusters.size < min.ccells]
    if(length(clusters.filter) > 0){
          for(mm in clusters.filter){
          message(paste0("## Remove ",mm,": #cells =",clusters.size[mm]))
          }
          ## subset ##
          idx.remain = which(cluster.id %in% setdiff(clusters, clusters.filter))
          counts = counts[,idx.remain]
          data = data[,idx.remain]
          sample.id = sample.id[idx.remain]
          cluster.id = cluster.id[idx.remain]
          rm(idx.remain)
      } ## end filter
    
    
    ##***********************************************************##
    ##   Selecting top highly expressed genes for each cluster   ##
    ##***********************************************************##
    if(max.genes != Inf) ## that means do not down to highly expressed genes
    {
        clusters = unique(cluster.id) ## update clusters
        # TopGenes_bylogFC = mclapply(clusters, mc.cores = num.core, function(ident.1)
        # {
        #     idx1 = which(cluster.id == ident.1)
        #     idx2 = which(cluster.id != ident.1)
        #     #avg.ident.1 = log(x = rowMeans(x = counts[,idx1,drop = F]) + 1, base = 2) 
        #     #avg.ident.2 = log(x = rowMeans(x = counts[,idx2,drop = F]) + 1, base = 2)
        #     avg.ident.1 = log(x = rowMeans(x = exp(data[,idx1,drop = F])-1) + 1, base = 2) 
        #     avg.ident.2 = log(x = rowMeans(x = exp(data[,idx2,drop = F])-1) + 1, base = 2)
        #     log_foldchange = avg.ident.1 - avg.ident.2
        #     names(log_foldchange) = rownames(data)
        #     log_foldchange = log_foldchange[log_foldchange>lfc]
        #     if(length(log_foldchange)>0){
        #         output = sort(log_foldchange, decreasing = T)[seq(min(max.genes, length(log_foldchange)))] %>% names
        #     }else{
        #         output = NA # then no high expressed genes for this cluster 
        #     }
            
        #     return(output)
        # })
        #names(TopGenes_bylogFC) = clusters

        ## ningjin
        presto_de = presto::wilcoxauc(data,cluster.id)
        presto_de = presto_de %>% filter(logFC>lfc) %>% arrange(group,desc(logFC))
        TopGenes_bylogFC = lapply(clusters,function(x) head(presto_de$feature[presto_de$group==x],max.genes))
        
        gene.use = unique(unlist(TopGenes_bylogFC))
        gene.use = gene.use[!is.na(gene.use)]
        print(paste0("Extract ",length(gene.use)," for analysis..."))
        if(length(gene.use)==0){
            stop("The qualified gene is empty!")
        }
        counts = counts[gene.use,,drop = F]
        data = data[gene.use,,drop = F]
        rm(TopGenes_bylogFC)
        
    } ## end max gene fi

    ##########################################################
    cat(paste("## ===== CAMERA INPUT INFORMATION ====## \n"))
    cat(paste("## Number of total cells: ", ncol(data),"\n"))
    cat(paste("## Number of total features: ", nrow(data),"\n"))
    cat(paste("## Number of cell clusters: ", length(unique(cluster.id)),"\n"))
	  cat(paste("## Number of cores: ", num.core,"\n"))
	  cat(paste("## ========== END INFORMATION ============## \n"))
	  cat("\n")
	
    if(nrow(data) < 20){
        stop("Too few genes (<20) were adopted in DE testing.")
    }
    if(length(unique(cluster.id))<3){
        stop("Too few clusters (<3) were adopted in DE testing.")
    }
    
    ##***********************************************************##
    ##                      main function                        ##
    ##***********************************************************##
    
    modelfits = FindAllUniqueMarkers(data,sample.id,cluster.id,up.thr,verbose,num.core)
    pct = ComputePCT(counts,cluster.id,allGenes(modelfits))
    modelfits = ComputeGeneScore(modelfits,pct)
    
    if(is.null(markers)){
        ude=lapply(modelfits, function(df) df$gene[df$genescore>=0])
        out=list(ude=ude,metadata = meta_record, ModelFits=modelfits)
    }else{
        pred = ComputePrediction(modelfits,markers,ntop)
        pred_df = ExpandPrediction(pred$predict)
        metadata = merge(meta_record, pred_df, by="cluster",all=T)
        metadata = metadata[,c("cell","cluster","prediction")]
        metadata = metadata[match(meta_record$cell, metadata$cell),]
        out=list(ude=pred$degs,metadata=metadata,prediction=pred$predict, ModelFits=modelfits,ModelScores=pred$scores,ModelMarkers=pred$markers)
    }
    
    return(out)
}## end function 


