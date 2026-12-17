site_columns <- c("seq","Relation_to_UCSC_CpG_Island","UCSC_RefGene_Group","Regulatory_Feature_Group")
island_levels <- c("", "Island", "N_Shore", "S_Shore", "N_Shelf", "S_Shelf")
gene_levels <- c("Body","TSS200","TSS1500","1stExon","5'UTR","3'UTR")
reg_levels <- c("", "Gene_Associated","NonGene_Associated","Promoter_Associated",
                "Unclassified",paste0(c("Gene_Associated","NonGene_Associated",
                "Promoter_Associated","Unclassified"),"_Cell_type_specific"))

check_input <- function(data) {
  if (!is.data.frame(data) || !nrow(data)) stop("Supply a non-empty data frame.")
  if (anyDuplicated(names(data))) stop("Column names must be unique.")
  absent <- setdiff(site_columns,names(data))
  if (length(absent)) stop("Missing column: ",paste(absent,collapse=", "))
  for (k in intersect(c("Id",site_columns),names(data))) {
    if (!is.atomic(data[[k]]) || !is.null(dim(data[[k]]))) stop("Invalid column: ",k)
  }
  id <- if ("Id" %in% names(data)) as.character(data[["Id"]]) else as.character(seq_len(nrow(data)))
  if (anyNA(id) || anyDuplicated(id) || any(!grepl("^[A-Za-z0-9_][A-Za-z0-9_.-]*$",id)))
    stop("Use unique Id values with letters, digits, underscores, internal dots or hyphens.")
  seqs <- toupper(as.character(data[["seq"]]))
  invalid <- is.na(seqs) | nchar(seqs)!=2000L | grepl("[^ACGT]",seqs)
  if (any(invalid)) stop("Expected 2000 A/C/G/T bases in seq at row ",which(invalid)[1],".")
  invalid <- substr(seqs,1000,1001)!="CG"
  if (any(invalid)) stop("Expected central CG at positions 1000 and 1001 in row ",which(invalid)[1],".")
  annotation <- function(k) {
    x <- as.character(data[[k]])
    x[is.na(x)] <- ""
    x
  }
  island <- annotation(site_columns[2])
  gene <- annotation(site_columns[3])
  reg <- annotation(site_columns[4])
  if (any(!island %in% island_levels)) stop("Unknown CpG island context.")
  if (any(!reg %in% reg_levels)) stop("Unknown regulatory feature.")
  if (any(grepl("^;|;;|;$",gene)) ||
      any(!unlist(strsplit(unique(gene),";",fixed=TRUE)) %in% gene_levels))
    stop("Unknown or malformed gene group.")
  list(Id=id,seq=seqs,island=island,gene=gene,reg=reg)
}

site_features <- function(x) {
  count <- stringi::stri_count_fixed
  features <- list()
  for (width in c(50,200,500,2000)) {
    seqs <- substr(x$seq,1001-width/2,1000+width/2)
    g <- count(seqs,"G")
    c_count <- count(seqs,"C")
    cg <- count(seqs,"CG")
    features[[paste0("GC_",width)]] <- (g+c_count)/width
    features[[paste0("CpG_",width)]] <- (cg-1)/(width-1)
    features[[paste0("OE_",width)]] <- cg*width/(g*c_count)
  }
  features$island <- as.integer(x$island=="Island")
  features$shore <- as.integer(endsWith(x$island,"Shore"))
  features$shelf <- as.integer(endsWith(x$island,"Shelf"))
  gene <- paste0(";",x$gene,";")
  tokens <- c(body="Body",tss200="TSS200",tss1500="TSS1500",first_exon="1stExon",
              utr5="5'UTR",utr3="3'UTR")
  for (nm in names(tokens)) {
    features[[nm]] <- as.integer(grepl(paste0(";",tokens[[nm]],";"),gene,fixed=TRUE))
  }
  features$gene_blank <- as.integer(x$gene=="")
  features$reg_promoter <- as.integer(startsWith(x$reg,"Promoter_Associated"))
  features$reg_gene <- as.integer(startsWith(x$reg,"Gene_Associated"))
  features$reg_nongene <- as.integer(startsWith(x$reg,"NonGene_Associated"))
  features$reg_specific <- as.integer(endsWith(x$reg,"_Cell_type_specific"))
  features$reg_blank <- as.integer(x$reg=="")
  out <- do.call(cbind,features)
  storage.mode(out) <- "double"
  out
}

model_score <- function(model,x) {
  x <- x[,model$features,drop=FALSE]
  if (model$type=="tree") {
    booster <- xgboost::xgb.load.raw(model$raw)
    return(as.numeric(stats::predict(booster,x,nthread=2L)))
  }
  stats::plogis(model$intercept+drop(x %*% model$weights))
}

#' Score methylation at selected CpG sites
#'
#' @param data Nonempty data frame. Column seq contains exactly 2000 A/C/G/T
#'   bases with CG at 1000 and 1001. Relation_to_UCSC_CpG_Island,
#'   UCSC_RefGene_Group and Regulatory_Feature_Group are required annotation
#'   columns. See Details for the vocabulary. Optional Id must be unique.
#' @param model The frozen model object. Defaults to the verified local file specified
#'   by the methylatlas.model_path option.
#' @details Island contexts are Island, N_Shore, S_Shore, N_Shelf and S_Shelf.
#'   Gene terms are Body, TSS200, TSS1500, 1stExon, 5'UTR and 3'UTR, separated
#'   by semicolons. Regulatory labels are Gene_Associated, NonGene_Associated,
#'   Promoter_Associated or Unclassified, optionally ending in
#'   _Cell_type_specific. An empty string or NA denotes missing annotation.
#'   Extra columns are ignored. Unknown categories and ambiguous bases fail.
#'   Predictions apply to aggregate labels on selected probes.
#' @return A data frame with Id, probability_methylated (score for 1), and
#'   predicted_class (integer, 1 when the score reaches the saved threshold).
#'   Omitted identifiers default to row numbers returned as strings.
#' @examples
#' example <- read.csv(system.file("extdata", "example.csv", package = "methylatlas"))
#' if (nzchar(getOption("methylatlas.model_path", ""))) score_sites(example)
#' @export
score_sites <- function(data,model=load_site_model()) {
  sites <- check_input(data)
  p <- model_score(model,site_features(sites))
  data.frame(Id=sites$Id,probability_methylated=p,predicted_class=as.integer(p>=model$threshold))
}

#' Classify CpG sites
#'
#' @inheritParams score_sites
#' @return Integer classes in input order. 1 indicates methylated and 0 unmethylated.
#' @seealso \code{\link{score_sites}} for inputs and probability output.
#' @examples
#' example <- read.csv(system.file("extdata", "example.csv", package = "methylatlas"))
#' if (nzchar(getOption("methylatlas.model_path", ""))) classify_sites(example)
#' @export
classify_sites <- function(data) {
  score_sites(data)$predicted_class
}
