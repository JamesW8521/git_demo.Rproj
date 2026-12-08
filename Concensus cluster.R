

library(ChIPseeker)
library(GenomicRanges)
library(TxDb.Hsapiens.UCSC.hg38.knownGene)
library(TxDb.Hsapiens.UCSC.hg19.knownGene)
library(karyoploteR)
library(BRETIGEA)
library(forestplot)
library(EpiDISH)


table(pD_matched_predict$prediction_labels)

meta.shh <- subset(pD_matched_predict,prediction_labels == 'SHH')

head(meta.shh)

beta <- colnames(beta_norm_hvp)
clinical <- meta.shh$Sample_ID

if (any(duplicated(beta))) warning("Beta 矩阵中存在重复样本名！")
if (any(duplicated(clinical))) warning("临床信息中存在重复样本名！")

# 找到共同样本
common <- intersect(beta, clinical)

# 子集化 Beta 矩阵（按列筛选）
beta.matched.shh <- beta_norm_hvp[, common, drop = FALSE]
head(beta.matched.shh)[1:4,1:4]

# 子集化临床信息（按行筛选）
meta.shh <- meta.shh[meta.shh$Sample_ID %in% common, ]

# 确保临床信息行顺序与 Beta 矩阵列顺序一致
meta.shh <- meta.shh[match(common, meta.shh$Sample_ID), ]

# 检查列名与临床信息是否一致
identical(colnames(beta.matched.shh), meta.shh$Sample_ID) 

save(beta.matched.shh,file = 'beta.matched.shh.RData')
save(meta.shh,file = 'meta.shh.RData')


beta.matched.shh <- as.matrix(beta.matched.shh)


# 定义聚类方法和距离 metric 组合
# methods <- c("hc", "pam")
# distance_metrics <- c("euclidean", "spearman", "pearson")

# 存储不同组合的结果
shh_hc_pearson <- ConsensusClusterPlus(beta.matched.shh,
                                       maxK = 12, 
                                       reps = 1000, 
                                       pItem = 0.8, 
                                       pFeature = 1,
                                       title = "consensus_cluster_hc_pearson",
                                       clusterAlg = "hc", 
                                       distance = "pearson", 
                                       seed = 123,
                                       plot = "png")

save(shh_hc_pearson,file ='shh_hc_pearson.RData')




