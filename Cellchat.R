
library(CellChat)
library(biomaRt)
library(circlize)
library(tidyr)
library(dplyr)
library(scCustomize)
library(Seurat)
library(export)
library(nichenetr)

########################### cellchat ###############################
sce = shhcellCluster

table(sce$celltype_int)

### 创建cellchat对象
cellchat <- createCellChat(object = sce,
                           meta = sce@meta.data,
                           group.by = "celltype_int")

CellChatDB <- CellChatDB.human  
showDatabaseCategory(CellChatDB)
# use a subset of CellChatDB for cell-cell communication analysis
# CellChatDB.use <- subsetDB(CellChatDB, search = "Secreted Signaling") 
# set the used database in the object
cellchat@DB <- CellChatDB

# This step is necessary even if using the whole database
cellchat <- subsetData(cellchat) 

# do parallel ，根据配置设置
# future::plan("multiprocess", workers = 20) 

#识别过表达基因
cellchat <- identifyOverExpressedGenes(cellchat)
#识别过表达配体受体对
cellchat <- identifyOverExpressedInteractions(cellchat)

#计算probability
cellchat <- computeCommunProb(cellchat, type = "triMean")

#通路水平的通讯
cellchat <- computeCommunProbPathway(cellchat)

#计算汇总的通讯网络
cellchat <- aggregateNet(cellchat)

## 8.提取细胞通讯结果
# returns a data frame consisting of all the inferred cell-cell communications at the level of ligands/receptors
# 默认 thresh ：threshold of the p-value for determining significant interaction
df.net <- subsetCommunication(cellchat, thresh = 0.05)

head(df.net)

save(cellchat, file="SHH_cellchat.RData")