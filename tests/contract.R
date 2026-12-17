library(methylatlas)
example <- read.csv(system.file("extdata","example.csv",package="methylatlas"),
                    colClasses="character",na.strings=character())
stopifnot(nrow(example) == 4L, all(nchar(example$seq) == 2000L),
          all(substr(example$seq, 1000, 1001) == "CG"))
options(methylatlas.model_path = "")
stopifnot(inherits(try(classify_sites(example), silent = TRUE), "try-error"))
# Exercise input handling using a fixed, synthetic test fixture only.
fixture <- list(type = "test", features = c("GC_50", "GC_200"),
                weights = c(1, -1), intercept = 0, threshold = 0.5)
scores <- score_sites(example, model = fixture)
stopifnot(identical(scores$Id, example$Id),
          identical(scores$predicted_class, as.integer(scores$probability_methylated >= 0.5)),
          identical(score_sites(transform(example, seq = tolower(seq)), model = fixture), scores))
for (bad in list(example[0,],example[,-2],example[,-4],transform(example,Id="repeat"),
                 transform(example,seq=NA_character_),transform(example,seq=strrep("A",2000)),
                 transform(example,seq=strrep("N",2000)),transform(example,seq="ACG"),
                 transform(example,UCSC_RefGene_Group="Body;;TSS200"),
                 transform(example,Regulatory_Feature_Group="unknown"),
                 transform(example,Relation_to_UCSC_CpG_Island="unknown"))) {
  stopifnot(inherits(try(score_sites(bad, model = fixture),silent=TRUE),"try-error"))
}
model_path <- Sys.getenv("METHYLATLAS_TEST_MODEL", "")
if (nzchar(model_path)) {
  options(methylatlas.model_path = model_path)
  p <- score_sites(example)
  stopifnot(identical(classify_sites(example), as.integer(p$probability_methylated >= 0.55744773149490356)))
}
