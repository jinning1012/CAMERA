
#'
#' Run pairwise-based linear or logistic regresiion to detect uniquely expressed marker genes in scRNA-seq data analysis.
#' 
#' @param data Gene expression matrix
#' @param test Specifying linear or logistic regression
#' @param sample.id Character vectors of sample information for each cell. 
#' @param cluster.id Character vectors of cluster information for each cell. 
#' @param up.thr Numberic value in [0,1] as the proportion of the remaining clusters in which a gene is upregulated in the interested group compared with it. Highter, the more strict. Default 0.9.
#' @param num.core Number of cores in multi-threaded running. Default is 1.
#' @param verbose Bool indicator to print the messages
#' 
#' @return A list of DE results for each cell cluster
#' 
#' @importFrom igraph graph_from_adjacency_matrix components
#' @importFrom Matrix rowMeans rowSums
#' @importFrom Seurat NormalizeData
#' @importFrom parallel mclapply
#' @importFrom utils combn 
#' @import dplyr
#' @import foreach
#' @import doParallel
#' @importFrom stats binomial
#' @export
#' 
pairwise_de <- function(data,
                        cluster.id,
                        test = c("linear","logistic"),
                        sample.id=NULL,
                        up.thr = 0.9,
                        num.core = 10, 
                        verbose = TRUE){
    ## preprocess the data, combination, gene selection
    clusters = unique(cluster.id)
    data.use = data
    test = test[1]
    print(paste0("### Perform DE analysis using ",test," ###"))
    
    if(is.null(sample.id)){sample.id = rep("single_sample",ncol(data))}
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
            rownames(latent.data) = colnames(sub_data.use)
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
        if(test=="logistic"){
            res_firth = lapply(seq_len(nrow(resi)), function(k) {
                res_tmp = tryCatch({
                #filr = logistf(outcome ~ resi[k,])
                filr=glm(outcome ~ resi[k,], family = binomial)
                model_summary = summary(filr)
                res_tmp = c(
                    beta=model_summary$coefficients[2,"Estimate"], 
                    pvalue=model_summary$coefficients[2,"Pr(>|z|)"])
                },
                warning = function(war) {return(paste0('logistf warining: escape the gene ',rownames(resi)[k]))},
                error = function(err) {return(paste0('logistf error: escape the gene ',rownames(resi)[k]))},
                finally = {
                # return('other things')
                })
                return(res_tmp)
            })
        }else if(test == "linear"){
            res_firth = lapply(seq_len(nrow(resi)), function(k) {
                res_tmp = tryCatch({
                #filr = logistf(outcome ~ resi[k,])
                filr=lm(resi[k,] ~ outcome)
                model_summary = summary(filr)
                res_tmp = c(
                    beta=model_summary$coefficients[2,"Estimate"], 
                    pvalue=model_summary$coefficients[2,"Pr(>|t|)"])
                },
                warning = function(war) {return(paste0('logistf warining: escape the gene ',rownames(resi)[k]))},
                error = function(err) {return(paste0('logistf error: escape the gene ',rownames(resi)[k]))},
                finally = {
                # return('other things')
                })
                return(res_tmp)
            })
        }

        ## collect results 
        output_idx = which(unlist(lapply(res_firth, length)) == 2)
        res_firth = res_firth[output_idx] %>% do.call(rbind,.)
        rownames(res_firth) = rownames(resi)[output_idx]
        colnames(res_firth) = c('beta','pvalue')

        return(res_firth)
    }
    
    ## ******************************************************
    ##           run for all group comparison
    ## ******************************************************
    all_res_list = list() 
    ## combination of clusters
    ident.comb = combn(clusters,2)
    ## start loop for comparisons
    all_res_list = parallel::mclapply(1:ncol(ident.comb), mc.cores = num.core, function(i.comb){ 
        ident.1 = ident.comb[1,i.comb]
        ident.2 = ident.comb[2,i.comb]
        if(verbose){print(paste0("*** DE Analysis betweeen ",ident.1," v.s. ",ident.2," ***"))}
        output = runOneCompare(ident.1, ident.2) 
        return(output)
    })
    print("Pair-wise differential expression test done!")
    res_name = lapply(1:ncol(ident.comb), function(x) paste0(ident.comb[1,x],'_versus_',ident.comb[2,x])) %>% unlist
    names(all_res_list) = res_name
    rm(res_name)

    ## for the rest of comparisons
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

        beta_mat = de_res[,paste0("beta.",res_name), drop = F]
        pv_mat = de_res[,paste0("pv.",res_name), drop = F]
        changes = ifelse(apply(beta_mat, 1, function(x) length(which(x>0))/length(x)) >= up.thr , 'upregulated','not upregulated')
        changes[de_res[,"p.adjust"] >0.05] = "not upregulated"
        de_res$change = changes
        output[[ident.one]] = de_res
    }

    modelfits = output
    pct = ComputePCT(data,cluster.id)
    modelfits = ComputeGeneScore(modelfits,pct)
    return(modelfits)
}

