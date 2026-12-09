source('code/divergent_tss_enhancer/compare_random_pairs.R')
# Two 150-bp nucleosomes: 200-bp dyad distance and 50-bp central gap.
reads <- data.table(region_id='toy', RID='toy1', sample_name='sample')
fp <- data.table(region_id='toy', RID='toy1', fp_class='nucleosome',
                 rel_start=c(-175L,25L), rel_end=c(-26L,174L), rel_mid=c(-100.5,99.5))
position <- read_position_summary(fp,reads)
stopifnot(position$nfr_width==50, !position$anchor_occupied,
          position$plus1_mid-position$minus1_mid==200)
x <- rep(0L,1000);x[326:475] <- 1L;x[526:675] <- 1L
a <- autocorrelations(matrix(x,nrow=1),n_features=301)$profiles[1,]
u <- x-mean(x)
direct <- vapply(0:300,function(k) sum(u[1:(1000-k)]*u[(1+k):1000])/sum(u^2),numeric(1))
stopifnot(max(abs(a-direct))<1e-12)
stopifnot(!autocorrelations(matrix(0L,1,1000),n_features=301)$valid)
# A zero call at a sentinel endpoint must not become a nucleosome block.
raw <- data.frame(V1='chr1',V2=100L,V3=500L,V4='r',V5=0L,V6='+',
                  V7=100L,V8=500L,V9='0',V10=4L,V11='0,150,120,1',V12='0,20,200,399')
decoded <- convert_ft_bed12_to_bed6(raw,format='bed12_fibertools')
stopifnot(identical(as.integer(decoded$start),c(120L,300L)),
          identical(as.integer(decoded$end),c(270L,420L)))
cat('Shared-function synthetic checks passed\n')
if (file.exists(file.path(RUN,'validation_raw_bed12.tsv'))) {
  raw <- fread(file.path(RUN,'validation_raw_bed12.tsv'),header=FALSE)
  x <- as.data.table(convert_ft_bed12_to_bed6(as.data.frame(raw),format='bed12_fibertools'))[,.(RID,start,end)]
  y <- fread(file.path(RUN,'validation_expected_blocks.tsv'))
  setorderv(x,c('RID','start','end'));setorderv(y,c('RID','start','end'))
  stopifnot(isTRUE(all.equal(x,y,check.attributes=FALSE)))
  cat('Real-data parsers agree on',nrow(x),'blocks\n')
}
