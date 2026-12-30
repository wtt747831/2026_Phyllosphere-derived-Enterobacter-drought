if (.Platform$OS.type == 'windows') invisible(suppressWarnings(try(Sys.setlocale('LC_CTYPE', 'English_United States.utf8'), silent=TRUE)))
args <- commandArgs(trailingOnly=FALSE)
script <- sub('^--file=', '', grep('^--file=', args, value=TRUE)[1])
setwd(dirname(normalizePath(script, winslash='/', mustWork=TRUE)))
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

cells <- source_data_read("Source_Data_Supply_Fig.xlsx", "Suppl.Fig.17", "A2:C13")
sample_id <- cells[[1]]
d <- data.frame(sample = sample_id,
                group = factor(sub("-[0-9]+$", "", sample_id), levels = c("CK", "SynCom C")),
                root = source_data_num(cells, 2L), shoot = source_data_num(cells, 3L))

write.csv(d,'raw_data.csv',row.names=FALSE,fileEncoding='UTF-8')
res <- list(); stats <- list()
for (v in c('root','shoot')) {
 fit <- aov(d[[v]] ~ d$group)
 an <- summary(fit)[[1]]
 means <- tapply(d[[v]],d$group,mean); sds <- tapply(d[[v]],d$group,sd); n <- table(d$group)
 df <- df.residual(fit); mse <- deviance(fit)/df
 diff <- unname(means[2]-means[1]); se <- sqrt(mse*(1/n[1]+1/n[2])); tval <- diff/se
 p <- 2*pt(-abs(tval),df); padj <- p.adjust(p,'BH')
 check <- pairwise.t.test(d[[v]],d$group,p.adjust.method='BH',pool.sd=TRUE)$p.value[1,1]
 stopifnot(isTRUE(all.equal(unname(padj),unname(check),tolerance=1e-12)),length(d[[v]])==12)
 res[[v]] <- list(means=means,sem=sds/sqrt(n),p=padj)
 stats[[v]] <- data.frame(phenotype=v,n_CK=6,n_SynCom_C=6,mean_CK=means[1],SD_CK=sds[1],SEM_CK=sds[1]/sqrt(6),mean_SynCom_C=means[2],SD_SynCom_C=sds[2],SEM_SynCom_C=sds[2]/sqrt(6),difference=diff,ANOVA_F=an[1,'F value'],ANOVA_df1=1,ANOVA_df2=df,ANOVA_P=an[1,'Pr(>F)'],LSD_t=tval,LSD_P=p,BH_adjusted_P=padj,shapiro_residual_P=shapiro.test(residuals(fit))$p.value,row.names=NULL)
}
write.csv(do.call(rbind,stats),'statistics.csv',row.names=FALSE,fileEncoding='UTF-8')
draw <- function() {
 par(mfrow=c(1,2),mar=c(5.2,5.5,3,1.2),mgp=c(3.3,.8,0),las=1, family='sans')
 for (v in c('root','shoot')) {
  s <- res[[v]]; vals <- d[[v]]; ymax <- max(vals,s$means+s$sem)*1.29
  x <- barplot(s$means,ylim=c(0,ymax),col=c('#9BB8CE','#E6AC84'),border=NA,width=.68,space=.65,axes=FALSE,names.arg=c('CK','SynCom C'),cex.names=1.05,ylab=if(v=='root') 'Root fresh weight (g/seedling)' else 'Shoot fresh weight (g/seedling)',cex.lab=1.15)
  axis(2,cex.axis=.95); box(bty='l',lwd=1.1)
  arrows(x,s$means-s$sem,x,s$means+s$sem,angle=90,code=3,length=.055,lwd=1.2)
  offsets <- c(-.105,-.063,-.021,.021,.063,.105)
  for(i in 1:2) points(x[i]+offsets,vals[d$group==levels(d$group)[i]],pch=21,bg=adjustcolor('white',.85),col='#333333',cex=.85,lwd=.8)
  h <- max(vals,s$means+s$sem)+ymax*.065; tick <- ymax*.025
  segments(x[1],h,x[2],h,lwd=1.1); segments(x,h,x,h-tick,lwd=1.1)
  label <- if(s$p<.001) '***' else if(s$p<.01) '**' else if(s$p<.05) '*' else 'ns'
  text(mean(x),h+ymax*.025,label,cex=1.3)
  mtext(if(v=='root') 'a' else 'b',side=3,adj=0,line=.5,font=2,cex=1.3)
 }
}
pdf('fresh_weight_combined.pdf',width=9.2,height=5.1,useDingbats=FALSE); draw(); dev.off()
png('fresh_weight_combined.png',width=9.2,height=5.1,units='in',res=600,type='cairo'); draw(); dev.off()
writeLines(c('Bars: mean; error bars: SEM; points: individual observations (n=6/group).','One-way ANOVA and pooled-error Fisher LSD; BH correction separately for each phenotype (one comparison each).','Two-sided tests; no adjustment across the two different traits.','* adjusted P < 0.05; ** < 0.01; *** < 0.001; ns >= 0.05.'),'README.txt',useBytes=TRUE)
print(do.call(rbind,stats))
