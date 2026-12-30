# One-way ANOVA followed by Fisher's LSD, with BH-FDR across all six pairs.

# The figure retains the supplied violin / median / Q1-Q3 presentation.

argv <- commandArgs(trailingOnly = FALSE)
file_arg <- grep('^--file=', argv, value = TRUE)
script_dir <- if (length(file_arg)) dirname(normalizePath(sub('^--file=', '', file_arg[1]), mustWork=TRUE)) else getwd()
args <- commandArgs(trailingOnly=TRUE)
out <- if (length(args)) args[1] else file.path(script_dir, 'SPI_results')
dir.create(out, recursive=TRUE, showWarnings=FALSE)
source_data_script_dir <- local({
  paths <- unlist(lapply(rev(sys.frames()), function(frame) frame$ofile),
                  use.names = FALSE)
  paths <- c(paths, sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))
  paths <- paths[file.exists(paths)]
  directory <- if (length(paths)) dirname(paths[1L]) else getwd()
  normalizePath(directory, winslash = "/", mustWork = TRUE)
})

source_data_read <- function(book, sheet, range) {
  directory <- Sys.getenv("SOURCE_DATA_DIR", unset = dirname(source_data_script_dir))
  workbook <- file.path(directory, book)
  if (!file.exists(workbook)) stop("Original workbook not found: ", workbook)
  if (!requireNamespace("readxl", quietly = TRUE)) {
    # Use the existing local R library when it is outside the default search path.
    local_library <- file.path(Sys.getenv("USERPROFILE"), "Documents", "Codex",
                               "2026-10-09", "new-chat", "library")
    if (dir.exists(local_library)) {
      original_paths <- .libPaths()
      on.exit(.libPaths(original_paths), add = TRUE)
      .libPaths(c(local_library, original_paths))
    }
    if (!requireNamespace("readxl", quietly = TRUE)) {
      stop("The readxl R package is required. Install it with install.packages('readxl').")
    }
  }
  # A temporary copy allows the ZIP reader to handle Windows paths containing non-ASCII characters.
  local_copy <- tempfile(fileext = ".xlsx")
  on.exit(unlink(local_copy), add = TRUE)
  if (!file.copy(workbook, local_copy)) stop("Cannot read workbook: ", workbook)
  cells <- readxl::read_excel(local_copy, sheet = sheet, range = range,
                               col_names = FALSE, col_types = "text", .name_repair = "minimal")
  as.data.frame(cells, check.names = FALSE)
}

source_data_num <- function(cells, column) {
  value <- suppressWarnings(as.numeric(cells[[column]]))
  if (any(!is.finite(value))) stop("Expected a numeric observation in source column ", column)
  value
}

source_data_columns <- function(book, sheet, range, columns, numeric) {
  cells <- source_data_read(book, sheet, range)
  stopifnot(ncol(cells) == length(columns))
  for (i in numeric) cells[[i]] <- source_data_num(cells, i)
  names(cells) <- columns
  cells
}

d <- source_data_columns("Source_Data_Supply_Fig.xlsx", "Suppl.Fig.24", "A3:D62",
  c("Sample", "Halo_zone_diameter", "Colony_diameter", "SPI"), 2:4)
d$Group <- sub("-[0-9]+$", "", d$Sample)
d$Group[d$Group == "Positve control"] <- "Positive control"
d <- d[c("Sample", "Group", "Halo_zone_diameter", "Colony_diameter", "SPI")]

groups <- c('E. ludwigii D8', 'E. ludwigii JUQ409', 'E. bugandensis', 'Positive control')
d$Group <- factor(d$Group, levels=groups)
stopifnot(nrow(d)==60, !anyDuplicated(d$Sample), all(table(d$Group)==15),
          all(is.finite(d$SPI)), all(d$Colony_diameter>0), !anyNA(d))
d$SPI_recalculated <- d$Halo_zone_diameter / d$Colony_diameter
d$SPI_rounding_difference <- d$SPI - d$SPI_recalculated
stopifnot(max(abs(d$SPI_rounding_difference)) <= 0.500001e-6)
values <- split(d$SPI, d$Group)
summ <- do.call(rbind,lapply(groups,function(g){
  x <- values[[g]]; q <- quantile(x,c(.25,.5,.75),type=7,names=FALSE)
  data.frame(Group=g,n=length(x),mean=mean(x),SD=sd(x),SE=sd(x)/sqrt(length(x)),
             Q1=q[1],median=q[2],Q3=q[3],min=min(x),max=max(x))
}))


fit <- aov(SPI~Group,data=d)
anova_table <- summary(fit)[[1]]
df_error <- df.residual(fit)
MSE <- deviance(fit)/df_error
anova_p <- anova_table[1,'Pr(>F)']
stopifnot(anova_p<.05) # Protected Fisher's LSD: proceed after significant omnibus F.
pairs <- combn(groups,2,simplify=FALSE)
lsd <- do.call(rbind,lapply(pairs,function(p){
  x <- values[[p[1]]]; y <- values[[p[2]]]
  difference <- mean(x)-mean(y)
  se <- sqrt(MSE*(1/length(x)+1/length(y)))
  t <- difference/se
  data.frame(group1=p[1],group2=p[2],mean_difference=difference,
             SE_difference=se,t=t,df=df_error,p_raw=2*pt(-abs(t),df_error))
}))
lsd$p_adjusted <- p.adjust(lsd$p_raw,method='BH')
lsd$significant <- lsd$p_adjusted < .05
# Independent base-R implementation uses the pooled residual SD across all groups.
ref <- pairwise.t.test(d$SPI,d$Group,p.adjust.method='BH',pool.sd=TRUE,paired=FALSE)
for(i in seq_len(nrow(lsd))) stopifnot(abs(lsd$p_adjusted[i]-ref$p.value[lsd$group2[i],lsd$group1[i]])<1e-12)
cld <- function(tests) {
  nonsig <- matrix(TRUE,4,4,dimnames=list(groups,groups))
  for(i in seq_len(nrow(tests))) {
    a <- tests$group1[i]; b <- tests$group2[i]
    nonsig[a,b] <- nonsig[b,a] <- tests$p_adjusted[i]>=.05
  }
  subsets <- unlist(lapply(1:4,function(n)combn(1:4,n,simplify=FALSE)),recursive=FALSE)
  cliques <- Filter(function(a)all(nonsig[a,a]),subsets)
  maximal <- Filter(function(a)!any(vapply(cliques,function(b)length(b)>length(a)&&all(a%in%b),logical(1))),cliques)
  ranking <- order(-sapply(values,mean))
  best <- vapply(maximal,function(a)min(match(a,ranking)),numeric(1))
  maximal <- maximal[order(best)]
  lab <- vapply(1:4,function(i)paste0(letters[which(vapply(maximal,function(a)i%in%a,logical(1)))],collapse=''),character(1))
  # Validate both implications: significant pairs share no letter;
  # non-significant pairs share at least one letter.
  for(i in 1:3) for(j in (i+1):4) {
    share <- any(strsplit(lab[i],'')[[1]] %in% strsplit(lab[j],'')[[1]])
    stopifnot(share==nonsig[i,j])
  }
  lab
}

summ$letter <- cld(lsd)
# Recomputing ratios at full precision must preserve the significance decisions.
fit_ratio <- aov(SPI_recalculated~Group,d)
mse_ratio <- deviance(fit_ratio)/df.residual(fit_ratio)
p_ratio <- sapply(pairs,function(p){
 x <- d$SPI_recalculated[d$Group==p[1]]; y <- d$SPI_recalculated[d$Group==p[2]]
 2*pt(-abs((mean(x)-mean(y))/sqrt(mse_ratio*(1/length(x)+1/length(y)))),df.residual(fit_ratio))
})
stopifnot(identical(p.adjust(p_ratio,'BH')<.05,lsd$significant))
write.csv(d,file.path(out,'SPI_raw_data_validated.csv'),row.names=FALSE)
write.csv(summ,file.path(out,'SPI_summary.csv'),row.names=FALSE)
write.csv(lsd,file.path(out,'SPI_Fisher_LSD_BH_FDR.csv'),row.names=FALSE)
write.csv(data.frame(term=rownames(anova_table),anova_table,check.names=FALSE),file.path(out,'SPI_ANOVA.csv'),row.names=FALSE)
write.csv(data.frame(residual_df=df_error,MSE=MSE,ANOVA_F=anova_table[1,'F value'],ANOVA_P=anova_p),file.path(out,'SPI_model_parameters.csv'),row.names=FALSE)
write.csv(data.frame(test=c('Fligner-Killeen variance homogeneity','Shapiro-Wilk ANOVA residuals'),
 p=c(fligner.test(SPI~Group,d)$p.value,shapiro.test(residuals(fit))$p.value)),file.path(out,'SPI_diagnostics.csv'),row.names=FALSE)
palette <- c('#EB6D60','#A083BB','#04ABC3','#66AD91')
names(palette)<-groups
set.seed(20261021)
jitter_x <- lapply(values,function(x)runif(length(x),-.075,.075))
# Equal-area scaling across groups makes the control violin narrow, as in
# the reference. The pooled maximum density sets a common width scale.
densities <- lapply(values,function(x)density(x,kernel='gaussian',bw='nrd0',adjust=1,n=1024,
                 from=min(x)-3*bw.nrd0(x),to=max(x)+3*bw.nrd0(x)))
global_density_max <- max(vapply(densities,function(z)max(z$y),numeric(1)))
draw_SPI <- function() {
  par(mar=c(9.0,4.0,2.1,1.0),mgp=c(2.8,.8,0),family='sans',las=1,
      xaxs='i',yaxs='i',bty='n',cex=1.35)
  plot(NA,xlim=c(.4,4.6),ylim=c(1,4.1),xlab='',ylab='SPI',axes=FALSE)
  mtext("One-way ANOVA + Fisher's LSD (BH-FDR)",side=3,line=.5,cex=.68)
  abline(h=1:4,col='#CFCFCF',lwd=1)
  axis(2,at=1:4,labels=1:4,tick=FALSE,cex.axis=1.15)
  for(i in seq_along(groups)) {
    x<-values[[i]]; col<-palette[i]
    den<-densities[[i]]
    w<-den$y/global_density_max*.45
    polygon(c(i-w,rev(i+w)),c(den$x,rev(den$x)),col=adjustcolor(col,alpha.f=.30),border=NA)
    points(i+jitter_x[[i]],x,pch=21,bg=adjustcolor(col,alpha.f=.35),col=adjustcolor(col,alpha.f=.5),cex=.75,lwd=.8)
    q<-summ[i,]
    segments(i,q$Q1,i,q$Q3,col=col,lwd=3)
    segments(i-.075,q$Q1,i+.075,q$Q1,col=col,lwd=3)
    segments(i-.075,q$Q3,i+.075,q$Q3,col=col,lwd=3)
    segments(i-.25,q$median,i+.25,q$median,col=col,lwd=8,lend='butt')
    text(i,q$Q3+.09,q$letter,cex=1.1)
  }
  text(1:4,rep(.91,4),groups,srt=48,adj=1,xpd=NA,cex=1.07)
}
pdf(file.path(out,'SPI_ANOVA_LSD_FDR.pdf'),width=8.8,height=8.0,useDingbats=FALSE)
draw_SPI();dev.off()
png(file.path(out,'SPI_ANOVA_LSD_FDR.png'),width=2640,height=2400,res=300)
draw_SPI();dev.off()

capture.output(sessionInfo(),file=file.path(out,'R_sessionInfo.txt'))
print(anova_table,digits=10); print(lsd,digits=10); print(summ,digits=9)
cat('Verified: all six BH-adjusted LSD P values match pairwise.t.test(pool.sd=TRUE).\n')
