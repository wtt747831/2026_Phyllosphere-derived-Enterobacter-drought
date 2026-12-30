# Run: Rscript S25.R [S25_data.csv]. Base R with Cairo support.
# If sourcing interactively, use the directory containing the CSV as working directory.
args <- commandArgs(TRUE)
filearg <- grep("^--file=",commandArgs(),value=TRUE)
folder <- if(length(filearg)) dirname(normalizePath(sub("^--file=","",filearg[1]))) else getwd()
input <- if(length(args)) args[1] else file.path(folder,"S25_data.csv")
if(!file.exists(input) && interactive()) input <- file.choose()
out <- dirname(normalizePath(input))
dat <- read.csv(input,stringsAsFactors=FALSE,check.names=FALSE)
groups <- c("CK","SynCom C")
ids <- letters[1:6]
stopifnot(all(c("Panel","Metric","Group","Block","Sample","Value") %in% names(dat)),
          !anyNA(dat),all(is.finite(dat$Value)),setequal(dat$Panel,ids),
          setequal(dat$Group,groups),setequal(dat$Block,1:3),
          !anyDuplicated(dat[c("Panel","Group","Sample")]))
# Block identifies a matched pair of distinct plots, one per treatment.
# a-e: one row per plant and trait. f: one row per subsample.
analyze <- function(k) {
  d <- dat[dat$Panel==k,]
  n <- table(factor(d$Block,levels=1:3),factor(d$Group,levels=groups))
  stopifnot(all(n>0),length(unique(d$Metric))==1)
  if(k=="f") stopifnot(all(n==3))
  m <- tapply(d$Value,list(d$Block,d$Group),mean)[,groups,drop=FALSE]
  tt <- t.test(m[,2],m[,1],paired=TRUE,alternative="two.sided")
  mu <- colMeans(m)
  se <- apply(m,2,sd)/sqrt(nrow(m))
  # Separate two-sided test per trait, no multiplicity correction.
  lab <- if(tt$p.value<0.05) ifelse(mu==max(mu),"a","b") else c("a","a")
  stats <- data.frame(Panel=k,Metric=d$Metric[1],Pairs=nrow(m),
    CK=mu[1],CK_SEM=se[1],SynCom_C=mu[2],SynCom_C_SEM=se[2],
    Syn_minus_CK=diff(mu),Lower95=tt$conf.int[1],Upper95=tt$conf.int[2],
    t=unname(tt$statistic),df=unname(tt$parameter),P=tt$p.value,
    CK_letter=lab[1],SynCom_C_letter=lab[2],row.names=NULL)
  plots <- data.frame(Panel=k,Group=rep(groups,each=nrow(m)),Block=rep(rownames(m),2),
                      Observations=as.vector(n),PlotMean=as.vector(m))
  list(m=m,mu=mu,se=se,lab=lab,stats=stats,plots=plots)
}
res <- lapply(ids,analyze)
for(field in c("stats","plots")){
  tab <- do.call(rbind,lapply(res,"[[",field))
  write.csv(tab,file.path(out,paste0("S25_",field,".csv")),row.names=FALSE)
}
# Editable vector bars, axes, points and live text. Coordinates in design units.
titles <- list("Flag leaf length (cm)","Flag leaf width (cm)",
 c("Relative chlorophyll content","(SPAD value)"),
 expression("Net photosynthetic rate","("*mu*"mol CO"[2]~"m"^{-2}~"s"^{-1}*")"),
 expression("Intercellular CO"[2]*" concentration","("*mu*"mol mol"^{-1}*")"),
 "Thousand-grain weight (g)")
ticks <- list(seq(0,30,10),seq(0,2.5,.5),seq(0,80,20),seq(0,20,5),seq(0,300,50),seq(0,60,10))
tops <- c(35.4,2.92,91.6,22.9,322,68.7)
fill <- c("#EE8A42","#F2BF78")
draw <- function(i){
  r <- res[[i]]
  x <- 116+534*((i-1)%%2)
  y <- 365+425*((i-1)%/%2)
  Y <- function(v) y-328*v/tops[i]
  segments(x,y+13,x+415,y+13,lwd=.8)
  segments(x,y+13,x,y-328,lwd=.8)
  at <- ticks[[i]]
  segments(x-9,Y(at),x,Y(at),lwd=.75)
  text(x-11,Y(at),if(i==2) sprintf("%.1f",at) else as.character(at),adj=c(1,.5),cex=.88)
  title <- titles[[i]]
  for(j in seq_along(title))
    text(x-(if(i==5) 75 else 62)+(j-(length(title)+1)/2)*33,y-157,title[j],srt=90,cex=if(i==5) 1.21 else 1.30)
  text(x-22,y-345,ids[i],font=2,cex=1.94)
  for(g in 1:2){
    cx <- x+122+171*(g-1)
    rect(cx-58,y,cx+58,Y(r$mu[g]),col=fill[g],border="#333333",lwd=.72)
    err <- Y(r$mu[g]+c(-1,1)*r$se[g])
    segments(cx,err[1],cx,err[2],col="#FF3333",lwd=.7)
    segments(cx-5.5,err,cx+5.5,err,col="#FF3333",lwd=.7)
    points(cx+c(-20,-10,14),Y(r$m[,g]),pch=21,bg="white",col="#222222",lwd=.55,cex=.55)
    text(cx,min(err,Y(r$m[,g]))-18,r$lab[g],font=2,cex=1.03)
    text(cx,y+26,groups[g],cex=1.04)
  }
}
render <- function(){
  cairo_pdf(file.path(out,"S25.pdf"),width=1076/144,height=1268/144,
            family="Arial",pointsize=10,bg="white")
  on.exit(dev.off())
  par(mar=rep(0,4),xaxs="i",yaxs="i",lend="butt")
  plot.new()
  plot.window(c(0,1076),c(1268,0))
  for(i in seq_along(ids)) draw(i)
}
render()



