```r
DIR_RPLOT="/Users/aur1111/projects/rplots/"
DIR_TABLE="/Users/aur1111/projects/kmer-operations/build/"
k=73


exit <- function() { invokeRestart("abort") }  


drawDensityBreaks <- function(ag, down_ub_us_cs, with_ub_us_cs, density=30){
  # density histogram
  filename_prefix="hist_density"
  filename=paste(DIR_RPLOT, filename_prefix, "_", k, "_", cov, "_", down_ub_us_cs, "_", with_ub_us_cs, sep = "")
  breaks <- floor(min(ag$x)*density):ceiling(max(ag$x)*density)/density
  
  a=ag$x
  #a[a == 0] <- NA
  h<-hist(a, breaks, freq=T) #a[ !a==0 ]
  h$density = h$counts/sum(h$counts)
  png(file=filename, width=600, height=350)
  plot(h,freq=FALSE, xlim=c(0.001,1.1), ylim=c(0,1.1), xlab=paste("% of shared k-mer /", down_ub_us_cs, "with", with_ub_us_cs), ylab=paste("Density (in %) : /", down_ub_us_cs), main=paste("k=", k, "coverage=", cov, "x", sep=""))
  dev.off()
}

drawHistogram <- function(ag, down_ub_us_cs, with_ub_us_cs){
  filename_prefix="hist_no_break"
  filename=paste(DIR_RPLOT, filename_prefix, "_", k, "_", cov, "_", down_ub_us_cs, "_", with_ub_us_cs, sep = "")
  h<-hist(ag$x)
  png(file=filename, width=600, height=350)
  plot(h, xlab=paste("% of shared k-mer /", down_ub_us_cs, "with", with_ub_us_cs), ylab=paste("#", down_ub_us_cs), main=paste("k=73, ","coverage=", cov, "x", sep=""))
  dev.off()
}

drawDensity <- function(ag, down_ub_us_cs, with_ub_us_cs){
  filename_prefix="hist_density_no_break"
  filename=paste(DIR_RPLOT, filename_prefix, "_", k, "_", cov, "_", down_ub_us_cs, "_", with_ub_us_cs, sep = "")
  
  a=ag$x
  #a[a == 0] <- NA
  h<-hist(a)
  h$density = h$counts/sum(h$counts)
  png(file=filename, width=600, height=350)
  plot(h, freq=F,xlab=paste("% of shared k-mer /", down_ub_us_cs, "with", with_ub_us_cs), ylab=paste("#", down_ub_us_cs), main=paste("k=73, ","coverage=", cov, "x", sep=""))
  dev.off()
}


drawHistogramBreaks <- function(ag, down_ub_us_cs, with_ub_us_cs, density=30){
  filename_prefix="hist_act"
  filename=paste(DIR_RPLOT, filename_prefix, "_", k, "_", cov, "_", down_ub_us_cs, "_", with_ub_us_cs, sep = "")
  breaks <- floor(min(ag$x)*density):ceiling(max(ag$x)*density)/density
  h<-hist(ag$x, breaks, freq=T)
  png(file=filename, width=600, height=350)
  plot(h,freq=FALSE, xlim=c(0.001,1.1), xlab=paste("% of shared k-mer /", down_ub_us_cs, "with", with_ub_us_cs), ylab=paste("#", down_ub_us_cs), main=paste("k=73, ","coverage=", cov, "x", sep=""))
  dev.off()
}



## experiment parameters

##### uncomment for smaller param set
#### --------------------------------
covs<-c(4)
cutoffs<-c(0)
#### --------------------------------
# cutoffs<- c(0.1, 0.5, 0.9, 1.0)
# covs<-c(1,2,3,4,5,6)

ub <- c(240,156,51,14,6,5) #n. of invalid bcalm unitigs
us <- c(233,
        128,
        44,
        13,
        5,
        1)  #n. of invalid spades unitigs
cs <- c(
        3366,
        4423,
        8329,
        7365,
        6526,
        5795) #n. of invalid spades contigs


### this block generates the table in spreadsheet
for(cov in covs) {
  for(cutoff in cutoffs) {
    shared_file_con<-paste("/Users/aur1111/projects/kmer-operations/build/share_con_noround_", cov, sep = "")
    shared_file_uni<-paste("/Users/aur1111/projects/kmer-operations/build/share_uni_noround_", cov, sep = "")
    
    ### columns
    ## V1   V2    V3      V4            V5            V6    V7
    ## sid  bid   shared  spades-kmers  bcalm-kmers   v3/?  v3/?
    ## sid : id assigned to spade contig/unitig
    ## bid : id assigned to bcalm unitig
    
    sp_con<- read.table(shared_file_con, header=F,sep=" " )
    sp_uni <- read.table(shared_file_uni, header=F,sep=" " )
    
    sp_con$V11<-sp_con$V3/sp_con$V4   # shared/ub
    sp_con$V12<-sp_con$V3/sp_con$V5   # shared/con
    
    sp_uni$V11<-sp_uni$V3/sp_uni$V4  # shared/ub
    sp_uni$V12<-sp_uni$V3/sp_uni$V5  # shared/us
    
    ag_cont_spades<-aggregate((sp_con$V12), by = list(sp_con$V2), max)
    ag_cont_spades<-ag_cont_spades[ag_cont_spades$x >= cutoff,]
    
    ag_cont_bcalm<-aggregate((sp_con$V11), by = list(sp_con$V1), max)
    ag_cont_bcalm<-ag_cont_bcalm[ag_cont_bcalm$x >= cutoff,]
    #print(nrow(ag_cont_bcalm)): assert it is equal to array value if cutoff=0
    
    ag_uni_spades<-aggregate((sp_uni$V12), by = list(sp_uni$V2), max)
    ag_uni_spades<-ag_uni_spades[ag_uni_spades$x >= cutoff,]

    ag_uni_bcalm<-aggregate((sp_uni$V11), by = list(sp_uni$V1), max)
    ag_uni_bcalm<-ag_uni_bcalm[ag_uni_bcalm$x >= cutoff,]

    print(paste(cov, cutoff, nrow(ag_uni_spades)/ub[cov], nrow(ag_cont_spades)/ub[cov], nrow(ag_uni_bcalm)/us[cov], nrow(ag_uni_bcalm)/cs[cov]))

   
        drawDensity(ag_cont_bcalm, "cs", "ub") # col M: %C_S that have max match to U_B above cutoff 
        drawHistogram(ag_cont_bcalm, "cs", "ub") # col M: %C_S that have max match to U_B above cutoff 
        
        drawDensity(ag_cont_spades, "ub", "cs") # col K: %U_B that have max match to C_S above cutoff
        drawHistogram(ag_cont_spades, "ub", "cs") # col K: %U_B that have max match to C_S above cutoff

        drawDensity(ag_uni_bcalm, "us", "ub") # %U_S that have max match to U_B above cutoff
        drawHistogram(ag_uni_bcalm, "us", "ub") #  %U_S that have max match to U_B above cutoff

        drawDensity(ag_uni_spades, "ub", "us") # %U_B that have max match to U_S above cutoff
        drawHistogram(ag_uni_spades, "ub", "us") #  %U_B that have max match to U_S above cutoff
        
        
  }
}
```





