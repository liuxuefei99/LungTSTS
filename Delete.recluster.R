Delete.recluster=function(Proseurat,FindNei.dim=35){
  Proseurat <- NormalizeData(object = Proseurat, normalization.method = "LogNormalize", scale.factor = 10000) %>% FindVariableFeatures(selection.method = "vst", nfeatures = 2000)
  Proseurat <- ScaleData(Proseurat, vars.to.regress = c("nCount_RNA"))
  Proseurat <- RunPCA(object = Proseurat, features = VariableFeatures(object = Proseurat))
  Proseurat <- RunHarmony(Proseurat, group.by.vars = "Patient", dims.use = 1:31, verbose = TRUE)
  n.harmony <- ncol(Embeddings(Proseurat, "harmony"))
  Proseurat <- FindNeighbors(Proseurat, dims = seq_len(min(FindNei.dim, n.harmony)), reduction = "harmony")
  Proseurat <- FindClusters(Proseurat, resolution = 0.5)
  Proseurat <- RunUMAP(Proseurat, dims = seq_len(min(30L, n.harmony)), reduction = "harmony")
  return(Proseurat)
}