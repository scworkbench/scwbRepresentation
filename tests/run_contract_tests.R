args <- commandArgs(TRUE)
if (length(args) >= 2L) .libPaths(c(args[[1L]], .libPaths()))
test_dir<-if(file.exists('helper_representation_fixture.R'))'.' else 'tests'
source(file.path(test_dir,'helper_representation_fixture.R'),local=.GlobalEnv)
for(file in sort(list.files(test_dir,pattern='^test_.*[.]R$',full.names=TRUE)))source(file,local=.GlobalEnv)
tests<-sort(ls(.GlobalEnv,pattern='^(test_representation_|test_pca_contrast_math$)'))
if (length(args) >= 2L) {
  cases <- setNames(lapply(tests, function(id) {
    force(id)
    function() {
      result <- get(id, envir=.GlobalEnv)()
      if (!is.null(attr(result, "skip")))
        scworkbench::wb_operation_pack_sdk_skip(attr(result, "skip"))
    }
  }), tests)
  report <- scworkbench::wb_operation_pack_sdk_cases(cases)
  saveRDS(report, args[[2L]])
  quit(status = if (isTRUE(report$qualified)) 0L else 1L)
}
passed<-failed<-skipped<-0L
for(name in tests){value<-tryCatch(get(name,.GlobalEnv)(),error=identity)
 if(inherits(value,'error')){failed<-failed+1L;cat('FAIL',name,conditionMessage(value),'\n')}
 else if(!is.null(attr(value,'skip'))){skipped<-skipped+1L;cat('SKIP',name,attr(value,'skip'),'\n')}
 else{passed<-passed+1L;cat('PASS',name,'\n')}
}
cat(sprintf('RESULT discovered=%d executed=%d passed=%d skipped=%d failed=%d\n',length(tests),length(tests),passed,skipped,failed))
if(failed)quit(status=1L)
