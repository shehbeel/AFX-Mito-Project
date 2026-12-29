root <- normalizePath(Sys.getenv('AFX_ROOT',unset=getwd()),mustWork=TRUE)
Sys.setenv(AFX_ROOT=root); b <- file.path(root,'analyses','manuscript-figures')
args <- commandArgs(trailingOnly=TRUE); ids <- c('Fig1A','Fig1B','Fig1C','Fig1D','Fig2A','Fig2B','Fig2C','Fig2D','Fig3A','Fig3B','Fig3C','FigS1A','FigS1B','FigS1C','FigS1D')
if(length(args)){ if(identical(args,'main')) ids <- ids[!startsWith(ids,'FigS')] else if(identical(args,'supplementary')) ids <- ids[startsWith(ids,'FigS')] else {stopifnot(all(args %in% ids)); ids <- args} }
status <- lapply(ids,function(id){
 script <- file.path(b,id,'code',paste0(id,'_publication.R')); log <- file.path(b,id,'results','run.log'); dir.create(dirname(log),recursive=TRUE,showWarnings=FALSE)
 message('Running ',id); code <- system2(file.path(R.home('bin'),'Rscript'),args=shQuote(script),stdout=log,stderr=log)
 data.frame(Panel=id,Status=if(code==0L)'OK' else 'FAILED',Exit_code=code,Log=log)
}); status <- do.call(rbind,status); utils::write.csv(status,file.path(b,'run_status.csv'),row.names=FALSE); print(status,row.names=FALSE); if(any(status$Exit_code!=0L)) stop('Some panels failed; read their results/run.log files.',call.=FALSE)
