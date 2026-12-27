# The client supplies only this pack's ordinary, generation-checked handles.
# Convert calling conventions here. Every computation runs through one handle.
limma_calls <- function(ops) {
    force(ops)
    entry <- function(operation, call) list(operation=operation,call=call)
    select <- function(x, roles) {
        if (!inherits(x,"scwb_outputs")) return(x)
        found <- intersect(names(x),roles)
        if (length(found)!=1L) .fail("Select one ",paste(roles,collapse=" or ")," output explicitly.")
        unclass(x)[[found]]
    }
    fit_ref <- function(x) select(x,c("fit","model"))
    design_ref <- function(x) select(x,"design")
    invoke <- function(fn, args, extra=list()) {
        if (length(extra) && (is.null(names(extra)) || any(!nzchar(names(extra))) || anyDuplicated(names(extra))))
            .fail("Supply extra controls by their exact names.")
        both <- intersect(names(args),names(extra))
        if (length(both)) .fail("Duplicate arguments: ",paste(both,collapse=", "))
        args <- c(args,extra)
        unknown <- setdiff(names(args),names(formals(fn)))
        if (length(unknown)) .fail("Unsupported arguments: ",paste(unknown,collapse=", "))
        do.call(fn, Filter(Negate(is.null),args))
    }
    inputs <- function(object,design,block,weights) {
        if (is.null(weights) && inherits(object,"scwb_outputs") && "precision" %in% names(object))
            weights <- select(object,"precision")
        list(expression=select(object,"expression"),design=design_ref(design),
             weights=select(weights,"precision"),block=select(block,"vector"))
    }
    corr <- function(correlation) {
        if (is.numeric(correlation)) list(correlation=correlation)
        else if (!is.null(correlation)) list(correlation_estimate=select(correlation,"estimate"))
        else list()
    }
    voom_call <- function(quality) {
        force(quality)
        function(counts,design,lib.size=NULL,normalize.method="none",block=NULL,correlation=NULL,
                 weights=NULL,span=0.5,adaptive.span=FALSE,plot=FALSE,save.plot=FALSE,...,
                 expression_id=NULL,weights_id=NULL) {
            if (!is.null(weights) || !identical(plot,FALSE) || !identical(save.plot,FALSE))
                .fail("The voom operations do not support prior weights or plots.")
            extra <- list(...)
            if (!is.null(lib.size) && any(c("lib_sizes", "library_sizes") %in% names(extra)) ||
                all(c("lib_sizes", "library_sizes") %in% names(extra)))
                .fail("Supply library sizes once, preferably as lib.size = normalization.")
            if (!is.null(lib.size) && !is.numeric(lib.size)) {
                extra$library_sizes <- select(lib.size, "library_sizes")
            } else if (!is.null(lib.size)) {
                if (!is.numeric(lib.size) || is.null(names(lib.size))) .fail("Name library sizes by sample ID.")
                extra$lib_sizes <- lapply(seq_along(lib.size),function(i)
                    list(sample_id=names(lib.size)[i],size=lib.size[[i]]))
            }
            if (!missing(normalize.method)) extra <- c(extra,list(normalize_method=normalize.method))
            if (!missing(adaptive.span)) extra <- c(extra,list(adaptive_span=adaptive.span))
            if (quality) {
                aliases <- c(method="quality_method",maxiter="max_iter",tol="tolerance")
                k <- which(names(extra) %in% names(aliases))
                if (length(k)) names(extra)[k] <- aliases[names(extra)[k]]
            }
            token <- basename(tempfile("voom_"))
            if (is.null(expression_id)) expression_id <- paste0(token,"_expression")
            if (is.null(weights_id)) weights_id <- paste0(token,"_precision")
            invoke(if (quality) ops$voom_quality else ops$voom,
                c(list(counts=counts,design=design_ref(design),span=span,
                    block=select(block,"vector"),expression_id=expression_id,weights_id=weights_id),
                  corr(correlation)),extra)
        }
    }
    threshold <- function(fc,lfc) {
        if (!is.null(lfc)) return(lfc)
        if (!is.numeric(fc) || length(fc)!=1L || !is.finite(fc) || fc < 1) .fail("Use fc >= 1.")
        log2(fc)
    }
    quality_voom <- voom_call(TRUE)
    list(
      voom=entry("voom",voom_call(FALSE)),
      voomWithQualityWeights=entry("voom_quality",function(counts,design,lib.size=NULL,normalize.method="none",
            plot=FALSE,span=0.5,adaptive.span=FALSE,var.design=NULL,var.group=NULL,method="genebygene",
            maxiter=50,tol=1e-5,trace=FALSE,col=NULL,...) {
          if (!is.null(var.design) || !is.null(var.group) || !identical(trace,FALSE) || !is.null(col))
              .fail("Variance designs, tracing and plot controls are unsupported.")
          quality_voom(counts,design,lib.size,normalize.method,span=span,adaptive.span=adaptive.span,
                       plot=plot,method=method,maxiter=maxiter,tol=tol,...)
      }),
      duplicateCorrelation=entry("duplicate_correlation",function(object,design,ndups=2L,spacing=1L,block=NULL,trim=0.15,weights=NULL,...) {
          if (is.null(block) || !missing(ndups) || !missing(spacing))
              .fail("Use block = subject for repeated measures. Duplicate spots are unsupported.")
          invoke(ops$duplicate_correlation,c(inputs(object,design,block,weights),list(trim=trim)),list(...))
      }),
      lmFit=entry("lm_fit",function(object,design,ndups=NULL,spacing=NULL,block=NULL,correlation=NULL,weights=NULL,method="ls",...) {
          if (!is.null(ndups) || !is.null(spacing)) .fail("Duplicate spots are unsupported.")
          if (!identical(method,"ls")) .fail("Only least squares fitting is supported.")
          invoke(ops$lm_fit,c(inputs(object,design,block,weights),corr(correlation)),list(...))
      }),
      makeContrasts=entry("make_contrasts",function(...,contrasts=NULL,levels) {
          expr <- as.list(substitute(list(...)))[-1L]
          if (!is.null(contrasts) && length(expr)) .fail("Choose expressions or contrasts, not both.")
          if (is.null(contrasts)) contrasts <- vapply(expr,function(x)
              if(is.character(x)) x else deparse1(x),character(1))
          if (!is.character(contrasts) || !length(contrasts)) .fail("Supply contrast expressions.")
          labels <- names(contrasts)
          if (is.null(labels)) labels <- contrasts
          labels[!nzchar(labels)] <- contrasts[!nzchar(labels)]
          entries <- lapply(seq_along(contrasts),function(i)
              list(contrast=labels[[i]],expression=contrasts[[i]]))
          ops$make_contrasts(design=design_ref(levels),expressions=entries)
      }),
      contrasts.fit=entry("contrast_fit",function(fit,contrasts,...) {
          invoke(ops$contrast_fit,list(fit=fit_ref(fit),contrasts=select(contrasts,"contrast_matrix")),list(...))
      }),
      eBayes=entry("moderate_ebayes",function(fit,proportion=0.01,stdev.coef.lim=c(0.1,4),
            trend=FALSE,span=NULL,robust=FALSE,winsor.tail.p=c(0.05,0.1),legacy=NULL,...) {
          if (!identical(stdev.coef.lim,c(0.1,4)) || !is.null(span) || !is.null(legacy) ||
              !identical(winsor.tail.p,c(0.05,0.1))) .fail("Only default variance controls are supported.")
          invoke(ops$moderate_ebayes,list(fit=fit_ref(fit),proportion=proportion,trend=trend,robust=robust),list(...))
      }),
      treat=entry("moderate_treat",function(fit,fc=1.2,lfc=NULL,trend=FALSE,robust=FALSE,...) {
          invoke(ops$moderate_treat,list(fit=fit_ref(fit),lfc=threshold(fc,lfc),trend=trend,robust=robust),list(...))
      }),
      topTable=entry("top_table",function(fit,coef=NULL,number=10,genelist=NULL,adjust.method="BH",sort.by="B",
            resort.by=NULL,p.value=1,fc=NULL,lfc=NULL,confint=FALSE) {
          if (!is.null(genelist) || !is.null(resort.by) || !identical(confint,FALSE))
              .fail("Gene annotations, secondary sorting and confidence intervals are unsupported.")
          if (!is.numeric(number) || length(number)!=1L || is.na(number) || number<0 || number!=floor(number))
              .fail("Use a nonnegative integer or Inf for number.")
          if (!is.null(coef) && !is.character(coef) && !is.numeric(coef)) .fail("Use coefficient names or indices.")
          if (!is.null(fc) && !is.null(lfc)) .fail("Choose either fc or lfc.")
          invoke(ops$top_table,list(fit=fit_ref(fit),coef=if(!is.null(coef)) as.character(coef),
              by_index=is.numeric(coef),number=if(is.infinite(number)) -1L else number,adjust_method=adjust.method,
              sort_by=sort.by,p_value=p.value,lfc=if(is.null(fc)) lfc else threshold(fc,NULL)))
      }),
      decideTests=entry("decide_tests",function(object,method="separate",adjust.method="BH",p.value=0.05,lfc=0) {
          ops$decide_tests(object=fit_ref(object),method=method,adjust_method=adjust.method,p_value=p.value,lfc=lfc)
      })
    )
}
