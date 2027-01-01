brodyrmt2<-function(ass.matrix, id.const=NULL,cstart=0.200, cend=0.999,cpace=0.001,nthread=4,
                    eigfilter=c("filter1","filter2"))
{
  l_randmt=as.matrix(ass.matrix)
  l_cstart=cstart
  l_cend=cend
  l_cpace=cpace
  l_fpace=ceiling(sqrt(nrow(ass.matrix)*0.4))#fpace=ceiling(sqrt(nrow(ass.matrix)*0.4))
  n_thread=nthread
  eigfilter=eigfilter[1]
  #if(nthread>8){n_thread=8}else{n_thread=nthread}# to limit the cores in use. 
  # only usable if installed microsoft R open
  #if(requireNamespace(RevoUtilsMath))
  #{
  #  setMKLthreads(n_thread)
  #  n_thread=1
  #}
  require(doParallel)
  require(stats4)
  #requireNamespace("doParallel")
  
  doParallel::registerDoParallel(cores=n_thread)
  rmt_mle_single_inline <- function(randmt, cutoff, fpace, id.const=NULL,eigfilter)
  {
    #requireNamespace("stats4") # not work
    require(stats4)
    crmt = randmt
    crmt[abs(crmt) < cutoff] = 0
    if(!is.null(id.const)){crmt[id.const]=randmt[id.const]}
    
    res_entry = c(-1,-1,cutoff)
    tryCatch(
      {
        require("stats4")
        #message("cutoff=",cutoff,". ",date())
        eigs = eigen(crmt)
        eig_vals = eigs$values
        eig_vecs = eigs$vectors
        
        eig_vals = sort(eig_vals)
        part_eigs = eig_vals[2:length(eig_vals)]
        if(eigfilter=="filter1")
        {
          degen_eig_vals = c(eig_vals[1], part_eigs[abs(part_eigs - eig_vals[1:length(eig_vals)-1]) > 0.0000001])
        }else if(eigfilter=="filter2"){
          eigabmax=10
          eigabmin=10^(-7)
          degen_eig_vals = eig_vals[which(abs(eig_vals)>eigabmin & abs(eig_vals)<eigabmax)]
        }
        ecdf_x = degen_eig_vals[seq(1, length(degen_eig_vals), fpace)]
        eig_ecdf = stats::ecdf(ecdf_x)
        ecdf_y = eig_ecdf(ecdf_x)
        
        uf_eigs = stats::predict(stats::smooth.spline(ecdf_x, ecdf_y), degen_eig_vals)$y
        
        nns = (uf_eigs[2:length(uf_eigs)] - uf_eigs[1:length(uf_eigs)-1])*length(uf_eigs)
        nns = nns[nns<=3]
        nns = nns[nns>0]
        
        dbrody2 <- function(x, b) (1+b)*(gamma((b+2)/(b+1))^(b+1))*(x^b)*exp(-1*(gamma((b+2)/(b+1))^(b+1))*x^(b+1))
        
        bvec = as.numeric(nns)
        ll_brody2 = function(b) -sum(log(dbrody2(bvec, b)))
        
        est_mle = stats4::mle(ll_brody2, start=list(b=0.001), method="L-BFGS-B", lower = 0, upper=1)
        #print(confint(est_mle))
        res_entry = c(coef(stats4::summary(est_mle))[1], coef(stats4::summary(est_mle))[2], cutoff)
        return(res_entry)
      },
      warning = function(w) {
        require("stats4")
        res_entry = c(coef(stats4::summary(est_mle))[1], coef(stats4::summary(est_mle))[2], cutoff)
        return(res_entry)
      },
      error = function(e) {
        if (fpace > ceiling(sqrt(nrow(randmt)))) {
          res_entry = c(-1, -1, cutoff)
        } else {
          res_entry = rmt_mle_single_inline(randmt, cutoff, fpace+1, id.const, eigfilter) 
        }
        return(res_entry)
      }
    )
  }
  message("Begin parallel computation. ",date())
  beta_mle = foreach::foreach(l_cutoff = seq(l_cstart, l_cend, by=l_cpace), .combine=rbind) %dopar% {rmt_mle_single_inline(l_randmt, l_cutoff, l_fpace, id.const = id.const, eigfilter=eigfilter)}
  stopImplicitCluster()
  message("Finished parallel computation. ",date())
  colnames(beta_mle) = c("chain_mle", "chain_mle_err", "cutoff")
  valid_betas = beta_mle[beta_mle[,1] >= 0, ]
  return(valid_betas)
}
