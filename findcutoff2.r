findcutoff2<-function(brodymle,cstart=0.20, cend=0.999, cpace=0.001,
                     band_size = 0.05*((cend-cstart)/cpace+1),
                     detrend_wsize = nrow(brodymle)/2,
                     criteria=c(0.2,0.5,0.8),
                     outputxy=FALSE)
{
  ###################
  # 1 # function to smooth the trend
  ###################
  dynamic_trend_raw <- function(chain_mle, cutoffs, band_size)
  {
    cpace = cutoffs[2]-cutoffs[1]
    bandw = cpace*band_size
    ks = stats::ksmooth(cutoffs, chain_mle, kernel ="normal", bandwidth = bandw)
    ks = predict(smooth.spline(ks$x, ks$y), cutoffs)
    return(list(smth_x=ks$x,smth_y=ks$y))
  }
  
  dynamic_trend_norm <- function(chain_mle, cutoffs, band_size,criteria)
  {
    raw_metric = dynamic_trend_raw(chain_mle, cutoffs, band_size)
    
    sx=raw_metric$smth_x
    sy=raw_metric$smth_y
    
    ps=criteria*(max(sy,na.rm = TRUE)-min(sy,na.rm = TRUE))+min(sy,na.rm = TRUE)
    id.start=max(which(sy>=ps[3]))+1
    if(id.start>length(sy)){id.start=length(sy)}
    id.mid=(id.start:length(sy))[min(which(sy[id.start:length(sy)]<=ps[2]))]
    id.end=(id.mid:length(sy))[max(c(1,which(sy[id.mid:length(sy)]>=ps[1])))]
    
    
    return(list(tran_start=sx[[id.start]],tran_end=sx[[id.end]],
                tran_mid=sx[[id.mid]],smth_x=sx,smth_y=sy))
  }
  
  ###################
  # 2 # input
  ###################
  beta_mle = brodymle
  chain_mle = beta_mle[,1]
  ctfs = beta_mle[,3]
  
  norm_metric = dynamic_trend_norm(chain_mle=chain_mle, cutoffs=ctfs, band_size=band_size,criteria=criteria)
    #chain_mle, cutoffs=ctfs, band_size, detrend_wsize, slope_wsize)
  
  out=data.frame(value=c(recommend_cutoff=norm_metric$tran_mid, transition_start=norm_metric$tran_start,
                         transition_end=norm_metric$tran_end),stringsAsFactors = FALSE)
  if(outputxy)
  {
    out=list(cutoff=out,smth_xy=data.frame(smth_x=norm_metric$smth_x,smth_y=norm_metric$smth_y))
  }
  out
}