




beta_deg <- beta.matched.shh[rownames(beta.matched.shh) %in% rownames(dmp_tss),]
colnames(pd_cons_shh)[9:10] <- c('time','status')

pd_cons_shh$time <- as.numeric(pd_cons_shh$time)
pd_cons_shh$status <- as.numeric(pd_cons_shh$status)

pd_filtered <- subset(pd_cons_shh,!is.na(pd_cons_shh$status))
pd_filtered <- subset(pd_filtered,!is.na(pd_filtered$time))

#pd_filtered <- subset(pd_filtered,K2 == 'Cluster2')


beta <- colnames(beta_deg)
clinical <- pd_filtered$Sample

if (any(duplicated(beta))) warning("Beta 矩阵中存在重复样本名！")
if (any(duplicated(clinical))) warning("临床信息中存在重复样本名！")

# 找到共同样本
common <- intersect(beta, clinical)

# 子集化 Beta 矩阵（按列筛选）
beta_deg_matched <- beta_deg[, common, drop = FALSE]

# 子集化临床信息（按行筛选）
pd_filtered <- pd_filtered[pd_filtered$Sample %in% common, ]

# 确保临床信息行顺序与 Beta 矩阵列顺序一致
pd_filtered <- pd_filtered[match(common, pd_filtered$Sample), ]

# 检查列名与临床信息是否一致
identical(colnames(beta_deg_matched), pd_filtered$Sample) 

### lasso
x <- t(beta_deg_matched)
y <- Surv(pd_filtered$time,pd_filtered$status)

fit <- glmnet(x,y,
              family = "cox",
              alpha = 1,
              nlambda = 100,
              thresh = 1e-07
)

plot(fit, xvar="lambda", label=TRUE)
#graph2pdf(file="/home/wangyanxia/MB_Methylation/Integr_Methylation/Consensus/SHH_Consensus/shh_K2/shh_K2_keygenes/plot_fit.pdf",width = 5,height = 4)
#save(fit,file ='fit_C2_hypo.RData')
#cv.glmnet进行交叉验证
cv.fit <- cv.glmnet(x,y,
                    family = "cox",
                    alpha = 1,
                    lambda = NULL,
                    #type.measure="deviance",
                    nfolds = 20)
plot(cv.fit)

#graph2pdf(file="/home/wangyanxia/MB_Methylation/Integr_Methylation/Consensus/SHH_Consensus/shh_K2/shh_K2_keygenes/plot_cv.fit.pdf",width = 5,height = 4)
#save(cv.fit,file ='cv.fit_C2_hypo.RData')
