# Replot existing clusters at major TSSs; no reclustering.
# Source safely; run with Rscript plot_tss_anchor_profiles.R.
ROOT <- '/project/spott/cshan/fiber-seq'
source(file.path(ROOT, 'code/parsing_functions/plotting_functions.r'))
source(file.path(ROOT, 'code/clustering_methods/Leiden_Manhattan/leiden_manhattan_plots.r'))
suppressPackageStartupMessages({library(data.table); library(ggplot2); library(Matrix)})

tss_anchor_config <- function() list(
  clustering=file.path(ROOT,'LCL_project/divergent_tss_enhancer/clustering_results/tables/clustering.rds'),
  footprints=file.path(ROOT,'LCL_project/divergent_tss_enhancer/nucleosome_positioning/tables/nucleosome_footprints.tsv.gz'),
  output=file.path(ROOT,'LCL_project/divergent_tss_enhancer/nucleosome_positioning'), flank=250L)

# Positions in saved divergent matrices are genome-oriented relative to midpoint.
# Unidirectional matrices are already oriented to transcription.
anchor_extract <- function(mat, offset, direction, ix, positions) {
  out <- matrix(NA_real_,length(ix),length(positions),
    dimnames=list(rownames(mat)[ix],as.character(positions)))
  for (j in seq_along(ix)) {
    cols <- match(as.character(offset[ix[j]]+direction*positions),colnames(mat))
    stopifnot(!anyNA(cols))
    out[j,] <- as.numeric(mat[ix[j],cols])
  }
  out
}

anchor_checks <- function() {
  m<-matrix(-500:499,1,dimnames=list('r',as.character(-500:499)))
  pos<- -250:249
  stopifnot(identical(as.numeric(anchor_extract(m,70,1,1,pos)),as.numeric(70+pos)),
    identical(as.numeric(anchor_extract(m,-70,-1,1,pos)),as.numeric(-70-pos)))
}

# Reuse the existing Leiden mean-profile function for both m6A and occupancy.
anchor_means <- function(mat, assignments, positions, track) {
  x<-cluster_site_profiles(list(assignments=assignments,
    region=data.frame(analysis_start=min(positions),analysis_end=max(positions))),mat)
  data.table(cluster=x$cluster,pos=x$pos,fraction=x$met,n_reads=x$n_reads,track=track)
}

anchor_line <- function(d, colors, group='track', y='fraction') {
  plot_group_profile(d,group_col=group,style='line',colors=colors,y_col=y,
    layers=list(list(geom='line',linewidth=.65)))+
    geom_vline(xintercept=0,linetype='dashed',color='grey45',linewidth=.35)+
    theme_bw(base_size=10)+theme(legend.position='bottom',panel.grid.minor=element_blank())
}

anchor_main <- function(cfg=tss_anchor_config()) {
  setDTthreads(1L);anchor_checks()
  r<-readRDS(cfg$clustering);a<-r$assignments
  stopifnot(isTRUE(r$params$orient_strand),!anyDuplicated(a$RID))
  g<-r$regions[match(a$region_id,r$regions$region_id),]
  stopifnot(!anyNA(g$region_id),identical(g$region_id,a$region_id))
  m<-as.matrix(r$site_met_mat[a$RID,,drop=FALSE]);n<-r$annotations$nucleosomes[a$RID,,drop=FALSE]
  stopifnot(identical(rownames(m),a$RID),identical(rownames(n),a$RID),
    identical(colnames(m),as.character(-500:499)),identical(colnames(n),colnames(m)))
  plots<-file.path(cfg$output,'plots');tables<-file.path(cfg$output,'tables')
  dir.create(plots,recursive=TRUE,showWarnings=FALSE);dir.create(tables,recursive=TRUE,showWarnings=FALSE)
  clusters<-levels(a$cluster)

  positions<-seq.int(-cfg$flank,cfg$flank-1L)
  plus<-g$plus-g$center;minus<-g$minus-g$center
  # Keep the same divergent fibers in both TSS views, with constant coverage.
  keep<-a$class=='divergent' & !is.na(plus) & !is.na(minus) &
    plus+min(positions)>= -500 & plus+max(positions)<=499 &
    minus-max(positions)>= -500 & minus-min(positions)<=499
  specs<-list('Divergent plus TSS'=list(ix=which(keep),offset=plus,direction=1),
    'Divergent minus TSS'=list(ix=which(keep),offset=minus,direction=-1),
    'Unidirectional TSS'=list(ix=which(a$class=='unidirectional'),offset=rep(0,nrow(a)),direction=1))
  fp<-fread(cfg$footprints)
  stopifnot(all(fp$RID %in% a$RID))
  profiles<-counts<-dyads<-list()
  for (label in names(specs)) {
    s<-specs[[label]];ii<-s$ix;aa<-a[ii,,drop=FALSE]
    mm<-anchor_extract(m,s$offset,s$direction,ii,positions)
    nn<-anchor_extract(n,s$offset,s$direction,ii,positions)
    z<-rbind(anchor_means(mm,aa,positions,'m6A call fraction'),
      anchor_means(nn,aa,positions,'Nucleosome occupancy'))
    z[,anchor:=label];profiles[[label]]<-z
    ct<-as.data.table(aa)[,.(n_reads=.N,n_loci=uniqueN(region_id),n_donors=uniqueN(sample_name)),by=cluster]
    ct[,anchor:=label];counts[[label]]<-ct
    f<-copy(fp[RID %in% aa$RID]);j<-match(f$RID,a$RID)
    f[,pos:=s$direction*(rel_mid-s$offset[j])]
    # Footprint centers are transformed before binning; normalization includes
    # every eligible read, including reads with no midpoint in a given bin.
    f<-f[pos>=min(positions) & pos<max(positions)+1]
    f[,bin:=floor((pos+cfg$flank)/25)*25-cfg$flank+12.5]
    dd<-f[,.(n_midpoints=.N),by=.(cluster,bin)]
    grd<-CJ(cluster=clusters,bin=seq(-cfg$flank+12.5,cfg$flank-12.5,25))
    dd<-merge(grd,dd,by=c('cluster','bin'),all.x=TRUE)
    dd[is.na(n_midpoints),n_midpoints:=0L]
    dd[,n_reads:=ct$n_reads[match(cluster,ct$cluster)]]
    dd[,`:=`(fraction=n_midpoints/n_reads,pos=bin,anchor=label)]
    dyads[[label]]<-dd
  }
  prof<-rbindlist(profiles);count<-rbindlist(counts);dyad<-rbindlist(dyads)
  for (z in list(prof,count,dyad)) {
    z[,cluster:=factor(cluster,levels=clusters)]
    z[,anchor:=factor(anchor,levels=names(specs))]
  }
  anchor_colors<-c('Divergent plus TSS'='#0072B2','Divergent minus TSS'='#D55E00','Unidirectional TSS'='#009E73')
  # Directly comparable actual-TSS profiles, preserving the original clusters.
  p<-plot_group_profile(prof,group_col='anchor',series_col='anchor',style='line',colors=anchor_colors,
    smooth_k=25L,facet_col=c('cluster','track'),mapping=aes(pos,fraction,color=anchor,group=anchor))+
    facet_grid(track~cluster,scales='free_y')+geom_vline(xintercept=0,linetype='dashed',color='grey45')+
    labs(x='Position relative to major TSS (bp); transcription points right',y='Mean read fraction',colour=NULL,
      title='TSS-centered profiles using existing cluster assignments',
      subtitle='Same divergent fibers in both strand views; 25-bp moving averages')+
    theme_bw(base_size=10)+theme(legend.position='bottom')
  ggsave(file.path(plots,'tss_metaprofiles_by_cluster.pdf'),p,width=15,height=7)
  for (cl in clusters) {
    cc<-count[cluster==cl]
    labels<-setNames(paste0(cc$anchor,'\nn=',cc$n_reads,' fibers; ',cc$n_loci,' loci'),cc$anchor)
    occ<-prof[cluster==cl & track=='Nucleosome occupancy']
    p1<-anchor_line(occ,anchor_colors,group='anchor')+
      facet_wrap(~anchor,nrow=1,labeller=as_labeller(labels))+
      scale_y_continuous(limits=c(0,1))+
      labs(title=paste0(cl,': nucleosome occupancy'),x=NULL,y='Fraction of fibers occupied',colour=NULL)
    p2<-plot_group_profile(dyad[cluster==cl],group_col='anchor',style='column',
      colors=anchor_colors,fill_colors=anchor_colors)+
      facet_wrap(~anchor,nrow=1,labeller=as_labeller(labels))+
      geom_vline(xintercept=0,linetype='dashed',color='grey45')+
      labs(title='Nucleosome footprint midpoint distribution',
        x='Position relative to major TSS (bp); transcription points right',
        y='Midpoints / fiber / 25 bp',colour=NULL,fill=NULL)+theme_bw(base_size=10)
    p1<-p1+theme(legend.position='none');p2<-p2+theme(legend.position='none')
    ggsave(file.path(plots,paste0('tss_nucleosomes_',cl,'.pdf')),
      cowplot::plot_grid(p1,p2,ncol=1,align='v',axis='lr'),width=13,height=7)
    overlay<-plot_group_profile(dyad[cluster==cl],group_col='anchor',style='column',
      colors=anchor_colors,fill_colors=anchor_colors,
      layers=list(list(geom='col',position='identity',alpha=.35,width=25,linewidth=.3)))+
      geom_vline(xintercept=0,linetype='dashed',color='grey45')+
      scale_x_continuous(limits=c(-cfg$flank,cfg$flank),expand=expansion(mult=0))+
      labs(title=paste0(cl,': nucleosome footprint midpoints'),
        subtitle=paste0(cc$anchor,': n=',cc$n_reads,' fibers',collapse='; '),
        x='Position relative to major TSS (bp); transcription points right',
        y='Midpoints / fiber / 25 bp',colour=NULL,fill=NULL)+
      theme_bw(base_size=10)+theme(legend.position='bottom',panel.grid.minor=element_blank())
    ggsave(file.path(plots,paste0('tss_nucleosomes_overlay_',cl,'.pdf')),
      overlay,width=10,height=5)
  }
  fwrite(prof,file.path(tables,'actual_tss_metaprofiles.tsv'),sep='\t')
  fwrite(dyad,file.path(tables,'actual_tss_nucleosome_midpoints.tsv'),sep='\t')
  fwrite(count,file.path(tables,'actual_tss_profile_counts.tsv'),sep='\t')
  cat('Divergent fibers retained:',sum(keep),'of',sum(a$class=='divergent'),'\n')
  print(count)
  message('COMPLETE: ',plots)
  invisible(list(profiles=prof,counts=count,dyads=dyad))
}
if(sys.nframe()==0L)anchor_main()
