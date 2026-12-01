# Run small synthetic examples in fresh R CLI processes; never uses the research tree.
arg0<-grep('^--file=',commandArgs(FALSE),value=TRUE);entry_arg<-sub('^--file=','',arg0[[1]]);if(!file.exists(entry_arg))entry_arg<-gsub('~+~',' ',entry_arg,fixed=TRUE);entry<-normalizePath(entry_arg,mustWork=TRUE)
locator<-new.env(parent=baseenv());sys.source(file.path(dirname(dirname(entry)),'R/camera_home.R'),locator);root<-locator$resolve_camera_home(entry)
source(file.path(root,'R/camera_engine.R'));e<-environment(run_camera)
args<-commandArgs(TRUE);out<-if(length(args))args[[1]] else tempfile('camera-smoke-')
if(!startsWith(out,'/') || file.exists(out))stop('Use a new absolute output directory.')
dir.create(out,recursive=TRUE);stopifnot(dir.exists(out))
results<-list()
for(p in list.files(file.path(root,'examples'),'[.]json$',full.names=TRUE)) {
 c<-jsonlite::read_json(p);name<-sub('[.]json$','',basename(p));c$output_dir<-file.path(out,name);c$job_id<-name
 config<-file.path(out,paste0(name,'.json'));e$camera_json(c,config)
 rc<-system2(file.path(R.home('bin'),'Rscript'),c('--vanilla',shQuote(file.path(root,'main.R')),'--config',shQuote(config)),stdout=file.path(out,paste0(name,'.stdout')),stderr=file.path(out,paste0(name,'.stderr')))
 stopifnot(rc==0L)
 actual<-readRDS(file.path(c$output_dir,'predictions.rds'));expected<-readRDS(file.path(root,'tests/expected',paste0(name,'.rds')))
 eq<-all.equal(expected,actual,tolerance=1e-10,check.attributes=TRUE)
 ok<-isTRUE(eq) && identical(expected$labels,actual$labels) && identical(expected$cluster,actual$cluster)
 results[[name]]<-list(passed=ok,exit_code=rc,comparison=eq,output_dir=c$output_dir)
}
e$camera_json(list(passed=sum(vapply(results,`[[`,logical(1),'passed')),failed=sum(!vapply(results,`[[`,logical(1),'passed')),tests=results,synthetic_only=TRUE),file.path(out,'test_results.json'))
if(!all(vapply(results,`[[`,logical(1),'passed')))stop('NUMERICAL_REGRESSION_FAILED: see test_results.json')
cat('SMOKE_TESTS_OK',length(results),'synthetic workflows; results:',out,'\n')
