d6_prepare_runtime<-function(){
 template<-a1_study_backend()
 a1_study_backend<-function(cache_dir='/tmp/a1-rcpp-cache'){
  e<-list2env(as.list(template,all.names=TRUE),parent=parent.env(template))
  for(k in ls(e,all.names=TRUE)){
   f<-get(k,e)
   if(is.function(f)&&identical(environment(f),template)){environment(f)<-e;assign(k,f,e)}
  }
  e$.mean_evidence<-list();e
 }
 assign('a1_study_backend',a1_study_backend,.GlobalEnv)
 invisible(TRUE)
}
