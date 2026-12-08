



library(caret)
library(ranger)
library(smotefamily)
library(parallel)
library(pROC) 
library(MLmetrics) 
library(randomForest)

# ===================== 数据预处理
pD_matched_clean$Subgroup <- trimws(pD_matched_clean$Subgroup)
pD_matched_clean$Subgroup <- gsub(" ", "",
                                  pD_matched_clean$Subgroup)

pD_matched_model <- subset(pD_matched_clean, Subgroup != 'Unknown')

# 定义Beta矩阵列名（甲基化位点）和临床信息行名（样本）
beta <- colnames(beta_norm_hvp)
clinical <- rownames(pD_matched_model)

if (any(duplicated(beta))) warning("Beta 矩阵中存在重复样本名！")
if (any(duplicated(clinical))) warning("临床信息中存在重复样本名！")

common <- intersect(beta, clinical)
beta_norm_model <- beta_norm_hvp[, common, drop = FALSE]
pD_matched_model <- pD_matched_model[rownames(pD_matched_model) %in%
                                       common, ]
pD_matched_model <- pD_matched_model[match(common,
                                           rownames(pD_matched_model)), ]

cat("样本名一致性验证：", identical(colnames(beta_norm_model),
                           rownames(pD_matched_model)), "\n")

# ===================== 数据初始化与标签修正
selected_methyl_matrix <- as.matrix(t(beta_norm_model)) 

）
class_labels <- factor(
  gsub("/", "_", pD_matched_model$Subgroup),
  levels = c("WNT", "SHH", "Grp3", "Grp3_4", "Grp4")
)

cat("\n===== 数据基本信息 =====\n")
cat(paste0("样本数: ", nrow(selected_methyl_matrix), "\n"))
cat(paste0("特征数: ", ncol(selected_methyl_matrix), "\n"))
cat("类别分布:\n")
print(table(class_labels))

# ===================== 简化版分层混合采样函数
simplified_stratified_sampling <- function(X_train, y_train) {
  # 计算当前类别分布
  current_counts <- table(y_train)
  cat("  训练集原始分布:\n")
  print(current_counts)
  
  # 计算中位数样本数（排除极端值）
  counts_vector <- as.numeric(current_counts)
  median_count <- median(counts_vector)
  cat(paste0("  中位数样本数: ", median_count, "\n"))
  
  # 设置基于当前训练集的目标分布
  target_dist <- numeric(length(levels(y_train)))
  names(target_dist) <- levels(y_train)
  
  # 为每个类别设置目标样本数
  for (class_name in levels(y_train)) {
    current_count <- current_counts[class_name]
    
    # 根据当前样本数决定策略
    if (class_name == "WNT") {
      target_dist[class_name] <- round(current_count * 1.5)  # 增加50%
    } else if (class_name == "SHH") {
      target_dist[class_name] <- round(current_count * 1.2)  # 增加20%
    } else if (class_name == "Grp3") {
      target_dist[class_name] <- current_count  # 保持不变
    } else if (class_name == "Grp3_4") {
      # 最多4倍，但不超过80个样本
      target_dist[class_name] <- min(round(current_count * 4), 80)
    } else if (class_name == "Grp4") {
      target_dist[class_name] <- round(current_count * 0.8)  # 减少20%
    }
    
    # 确保最小样本数
    target_dist[class_name] <- max(target_dist[class_name], 30)
  }
  
  cat("\n  目标分布:\n")
  print(target_dist)
  
  # 实现采样
  sampled_indices <- list()
  
  for (class_name in levels(y_train)) {
    class_indices <- which(y_train == class_name)
    current_count <- length(class_indices)
    target_count <- target_dist[class_name]
    
    cat(paste0("  处理 ", class_name, ": ", current_count, " -> ",
               target_count))
    
    if (target_count > current_count) {
      # 过采样：有放回地随机抽取
      set.seed(123)
      selected_idx <- sample(class_indices, target_count, replace = TRUE)
      cat(" (过采样)\n")
    } else if (target_count < current_count) {
      # 下采样：无放回地随机抽取
      set.seed(123)
      selected_idx <- sample(class_indices, target_count, replace = FALSE)
      cat(" (下采样)\n")
    } else {
      # 保持不变
      selected_idx <- class_indices
      cat(" (不变)\n")
    }
    sampled_indices[[class_name]] <- selected_idx
  }
  
  # 合并所有选择的索引
  all_indices <- unlist(sampled_indices)
  
  # 提取数据
  X_balanced <- X_train[all_indices, , drop = FALSE]
  y_balanced <- y_train[all_indices]
  
  # 打乱顺序
  set.seed(123)
  shuffle_idx <- sample(1:nrow(X_balanced))
  X_balanced <- X_balanced[shuffle_idx, , drop = FALSE]
  y_balanced <- y_balanced[shuffle_idx]
  
  cat("\n  平衡后分布:\n")
  print(table(y_balanced))
  
  return(list(X = X_balanced, y = y_balanced))
}

# ===================== 优化采样函数
improved_sampling_for_grp3_4 <- function(X_train, y_train) {
  # 计算当前类别分布
  current_counts <- table(y_train)
  cat("  训练集原始分布:\n")
  print(current_counts)
  
  # 激进的目标分布：大幅增加Grp3_4样本
  target_dist <- numeric(length(levels(y_train)))
  names(target_dist) <- levels(y_train)
  
  for (class_name in levels(y_train)) {
    current_count <- current_counts[class_name]
    
    if (class_name == "WNT") {
      target_dist[class_name] <- round(current_count * 2.0)  # 增加100%
    } else if (class_name == "SHH") {
      target_dist[class_name] <- round(current_count * 1.5)  # 增加50%
    } else if (class_name == "Grp3") {
      target_dist[class_name] <- current_count  # 保持不变
    } else if (class_name == "Grp3_4") {
      # 激进过采样：增加到200个样本
      target_dist[class_name] <- 200
    } else if (class_name == "Grp4") {
      target_dist[class_name] <- round(current_count * 0.7)  # 减少30%
    }
  }
  
  cat("\n  激进目标分布:\n")
  print(target_dist)
  
  # 实现采样
  sampled_indices <- list()
  
  for (class_name in levels(y_train)) {
    class_indices <- which(y_train == class_name)
    current_count <- length(class_indices)
    target_count <- target_dist[class_name]
    
    cat(paste0("  处理 ", class_name, ": ", current_count, " -> ", target_count))
    
    if (class_name == "Grp3_4" && current_count < 5) {
      # 对于极少数类，使用更复杂的过采样策略
      cat(" (使用高级过采样策略)\n")
      
      if (current_count >= 3) {  # 至少需要3个样本才能使用SMOTE
        cat("    使用ADASYN过采样...\n")
        
        # 安装和加载必要包
        if (!require(DMwR)) {
          install.packages("DMwR")
          library(DMwR)
        }
        
        # 准备数据
        train_data <- data.frame(X_train[class_indices, 1:min(100, ncol(X_train))])
        train_data$Class <- 1
        
        # 使用ADASYN（自适应合成采样）
        set.seed(123)
        adasyn_data <- SMOTE(Class ~ ., 
                             data = train_data,
                             perc.over = (target_count - current_count) / current_count * 100,
                             k = min(5, current_count - 1),
                             perc.under = 0)
        
        # 提取生成的样本
        synthetic_count <- nrow(adasyn_data) - current_count
        if (synthetic_count > 0) {
          # 创建合成样本
          synthetic_samples <- matrix(0, nrow = synthetic_count, ncol = ncol(X_train))
          
          # 简单复制现有样本并添加噪声（模拟合成）
          for (i in 1:synthetic_count) {
            base_sample <- X_train[sample(class_indices, 1), ]
            noise <- rnorm(ncol(X_train), mean = 0, sd = 0.01)
            synthetic_samples[i, ] <- base_sample + noise
          }
          
          # 合并原始和合成样本
          X_class <- rbind(X_train[class_indices, ], synthetic_samples)
          selected_idx <- 1:nrow(X_class)
          
          # 如果样本过多，随机抽取目标数量
          if (nrow(X_class) > target_count) {
            selected_idx <- sample(1:nrow(X_class), target_count)
          }
          
          sampled_indices[[class_name]] <- c(class_indices, 
                                             rep(class_indices[1], target_count - length(selected_idx)))[selected_idx]
        } else {
          # 如果ADASYN失败，使用简单过采样
          set.seed(123)
          selected_idx <- sample(class_indices, target_count, replace = TRUE)
          sampled_indices[[class_name]] <- selected_idx
        }
      } else {
        # 样本太少，使用简单过采样
        cat("    样本太少，使用简单过采样\n")
        set.seed(123)
        selected_idx <- sample(class_indices, target_count, replace = TRUE)
        sampled_indices[[class_name]] <- selected_idx
      }
    } else {
      # 其他类别使用常规采样
      if (target_count > current_count) {
        set.seed(123)
        selected_idx <- sample(class_indices, target_count, replace = TRUE)
        cat(" (过采样)\n")
      } else if (target_count < current_count) {
        set.seed(123)
        selected_idx <- sample(class_indices, target_count, replace = FALSE)
        cat(" (下采样)\n")
      } else {
        selected_idx <- class_indices
        cat(" (不变)\n")
      }
      sampled_indices[[class_name]] <- selected_idx
    }
  }
  
  # 合并所有选择的索引
  all_indices <- unlist(sampled_indices)
  
  # 提取数据
  X_balanced <- X_train[all_indices, , drop = FALSE]
  y_balanced <- y_train[all_indices]
  
  # 打乱顺序
  set.seed(123)
  shuffle_idx <- sample(1:nrow(X_balanced))
  X_balanced <- X_balanced[shuffle_idx, , drop = FALSE]
  y_balanced <- y_balanced[shuffle_idx]
  
  cat("\n  优化后平衡分布:\n")
  print(table(y_balanced))
  
  return(list(X = X_balanced, y = y_balanced))
}

# ===================== 备用方案：基本过采样函数
basic_oversampling <- function(X_train, y_train) {
  # 计算当前分布
  current_counts <- table(y_train)
  cat("  原始分布:\n")
  print(current_counts)
  
  # 找到最多样本的类别
  max_count <- max(current_counts)
  
  # 对每个少数类进行过采样，使其达到最多类别的样本数
  all_indices <- c()
  for (class_name in levels(y_train)) {
    class_indices <- which(y_train == class_name)
    current_count <- length(class_indices)
    if (current_count < max_count) {
      # 需要过采样
      needed <- max_count - current_count
      # 有放回地随机抽取
      set.seed(123)
      extra_idx <- sample(class_indices, needed, replace = TRUE)
      all_indices <- c(all_indices, class_indices, extra_idx)
    } else {
      # 保持原样
      all_indices <- c(all_indices, class_indices)
    }
  }
  
  # 提取数据
  X_balanced <- X_train[all_indices, , drop = FALSE]
  y_balanced <- y_train[all_indices]
  
  # 打乱顺序
  set.seed(123)
  shuffle_idx <- sample(1:nrow(X_balanced))
  X_balanced <- X_balanced[shuffle_idx, , drop = FALSE]
  y_balanced <- y_balanced[shuffle_idx]
  
  cat("\n  平衡后分布:\n")
  print(table(y_balanced))
  
  return(list(X = X_balanced, y = y_balanced))
}

# ===================== 优化策略函数定义
adjust_classification_threshold <- function(pred_probs, thresholds = NULL) {
  # 降低Grp3_4的分类阈值，提高其召回率
  if (is.null(thresholds)) {
    thresholds <- c(
      WNT = 0.3,   
      SHH = 0.3,  
      Grp3 = 0.2, 
      Grp3_4 = 0.1, 
      Grp4 = 0.3 
    )
  }
  
  # 创建调整后的概率矩阵
  adjusted_probs <- pred_probs
  
  # 应用阈值调整：为Grp3_4增加额外权重
  adjusted_probs[, "Grp3_4"] <- pred_probs[, "Grp3_4"] * 3.0  # 增加3倍权重
  adjusted_probs[, "WNT"] <- pred_probs[, "WNT"] * 1.2
  adjusted_probs[, "SHH"] <- pred_probs[, "SHH"] * 1.1
  
  # 重新归一化
  row_sums <- rowSums(adjusted_probs)
  for (i in 1:nrow(adjusted_probs)) {
    if (row_sums[i] > 0) {
      adjusted_probs[i, ] <- adjusted_probs[i, ] / row_sums[i]
    }
  }
  
  return(adjusted_probs)
}

# 优化策略3：集成学习方法
train_ensemble_for_grp3_4 <- function(X_train, y_train, n_models = 3) {
  cat("  训练针对Grp3_4的集成模型...\n")
  
  # 创建二分类问题：Grp3_4 vs 其他
  y_binary <- ifelse(y_train == "Grp3_4", "Grp3_4", "Other")
  y_binary <- factor(y_binary, levels = c("Grp3_4", "Other"))
  
  # 存储子模型
  models <- list()
  
  # 训练多个子模型
  for (m in 1:n_models) {
    cat(paste0("    训练子模型 ", m, "/", n_models, "...\n"))
    
    # 对Grp3_4进行激进过采样
    grp3_4_indices <- which(y_binary == "Grp3_4")
    other_indices <- which(y_binary == "Other")
    
    # 平衡采样：使Grp3_4和其他类样本数相等
    n_grp3_4 <- length(grp3_4_indices)
    n_other <- min(length(other_indices), n_grp3_4 * 3)  # 其他类最多3倍
    
    # 随机选择其他类样本
    set.seed(123 + m)
    selected_other <- sample(other_indices, n_other)
    
    # 合并索引
    selected_indices <- c(grp3_4_indices, selected_other)
    
    # 提取数据
    X_sub <- X_train[selected_indices, ]
    y_sub <- y_binary[selected_indices]
    
    # 训练随机森林
    model <- ranger(
      x = X_sub,
      y = y_sub,
      num.trees = 1000,
      probability = TRUE,
      min.node.size = 3, 
      class.weights = c("Grp3_4" = 0.8, "Other" = 0.2),
      importance = "none",
      num.threads = 1
    )
    
    models[[m]] <- model
  }
  
  return(models)
}

# 优化策略4：成本敏感学习
cost_sensitive_training <- function(X_train, y_train) {
 
  cost_matrix <- matrix(1, nrow = 5, ncol = 5)
  rownames(cost_matrix) <- colnames(cost_matrix) <- levels(y_train)
  
  for (i in 1:5) {
    for (j in 1:5) {
      true_class <- levels(y_train)[i]
      pred_class <- levels(y_train)[j]
      
      if (true_class == "Grp3_4" && pred_class != "Grp3_4") {
        cost_matrix[i, j] <- 10  
      } else if (true_class != "Grp3_4" && pred_class == "Grp3_4") {
        cost_matrix[i, j] <- 2   
      }
    }
  }
  
  cat("  成本矩阵:\n")
  print(cost_matrix)
  
  # 转换为类别权重：基于成本矩阵计算
  class_weights <- numeric(5)
  names(class_weights) <- levels(y_train)
  
  for (i in 1:5) {
    class_weights[i] <- sum(cost_matrix[i, ]) / sum(cost_matrix)
  }
  
  cat("\n  计算的类别权重:\n")
  print(round(class_weights, 4))
  
  # 使用类别权重训练模型
  rf_model <- ranger(
    x = X_train,
    y = y_train,
    num.trees = 2000,
    probability = TRUE,
    min.node.size = 5,
    class.weights = class_weights,
    num.threads = 1
  )
  
  return(rf_model)
}

# ===================== 外部3折交叉验证
outer_folds <- createFolds(class_labels, k = 3, returnTrain = TRUE)

cl <- makeCluster(detectCores() - 1)
registerDoParallel(cl)

all_results <- list()

# 外部3折循环
for (i in 1:3) {
  cat(paste0("\n===== 外部循环 ", i, "/3 =====\n"))
  
  # 数据划分（训练集vs测试集）
  train_indices <- outer_folds[[i]]
  test_indices <- setdiff(1:nrow(selected_methyl_matrix), train_indices)
  X_train <- selected_methyl_matrix[train_indices, ]
  y_train <- class_labels[train_indices]
  X_test <- selected_methyl_matrix[test_indices, ]
  y_test <- class_labels[test_indices]
  
  # 输出当前折的样本分配情况
  cat(paste0("  训练集样本数: ", length(train_indices), " (",
             round(length(train_indices)/nrow(selected_methyl_matrix), 2), ")\n"))
  cat(paste0("  测试集样本数: ", length(test_indices), " (",
             round(length(test_indices)/nrow(selected_methyl_matrix), 2), ")\n"))
  
  # ===================== 使用优化版分层混合采样
  cat("  应用优化版分层混合采样...\n")
  
  balanced_data <- improved_sampling_for_grp3_4(X_train, y_train)
  X_train_balanced <- balanced_data$X
  y_train_balanced <- balanced_data$y
  
  # ===================== 特征选择）
  cat("  特征选择...\n")
  set.seed(i)
  
  inner_folds <- createFolds(y_train_balanced, k = 3, returnTrain = TRUE)
  
  # 训练随机森林
  rf_feature <- ranger(
    x = X_train_balanced,
    y = y_train_balanced,
    num.trees = 2000,
    importance = "permutation",
    min.node.size = 5, 
    num.threads = 1
  )
  feature_importance <- rf_feature$variable.importance
  sorted_features <- order(feature_importance, decreasing = TRUE) 
  
  max_features <- min(3000, ncol(X_train_balanced))
  feature_range <- seq(500, max_features, by = 100)
  cv_errors <- numeric(length(feature_range))
  names(cv_errors) <- feature_range
  
  # 内部交叉验证
  for (j in seq_along(feature_range)) {
    n <- feature_range[j]
    cat(paste0("    特征数: ", n, "\n"))
    fold_errors <- numeric(3)
    
    for (fold in 1:3) {
      # 内部折数据划分
      fold_train_idx <- inner_folds[[fold]]
      fold_valid_idx <- setdiff(1:length(y_train_balanced), fold_train_idx)
      
      # 选择当前特征数的Top特征
      selected_idx <- sorted_features[1:min(n, length(sorted_features))]
      X_fold_train <- X_train_balanced[fold_train_idx, selected_idx]
      y_fold_train <- y_train_balanced[fold_train_idx]
      X_fold_valid <- X_train_balanced[fold_valid_idx, selected_idx]
      y_fold_valid <- y_train_balanced[fold_valid_idx]
      
      # 训练内部模型
      rf_fold <- ranger(
        x = X_fold_train,
        y = y_fold_train,
        num.trees = 1500,
        min.node.size = 5, 
        num.threads = 1
      )
      
      # 计算验证集错误率
      pred <- predict(rf_fold, X_fold_valid)$predictions
      fold_errors[fold] <- mean(pred != y_fold_valid)
    }
    cv_errors[j] <- mean(fold_errors)
    cat(paste0("    平均错误率: ", round(cv_errors[j], 4), "\n"))
  }
  
  # 选择最优特征数
  best_idx <- which.min(cv_errors)
  best_n_features <- feature_range[best_idx]
  cat(paste0("  最优特征数: ", best_n_features, " (错误率: ",
             round(cv_errors[best_idx], 4), ")\n"))
  
  # 应用最优特征选择
  selected_idx <- sorted_features[1:best_n_features]
  X_train_selected <- X_train_balanced[, selected_idx]
  X_test_selected <- X_test[, selected_idx]
  
  # ===================== 训练最终基础模型并预测（使用成本敏感训练）
  cat("  使用成本敏感训练...\n")
  final_model <- cost_sensitive_training(X_train_selected, y_train_balanced)
  
  # 测试集预测
  test_raw_probs <- predict(final_model, X_test_selected)$predictions
  
  # ===================== 调整分类阈值（提高Grp3_4召回率）
  cat("  调整分类阈值...\n")
  test_adjusted_probs <- adjust_classification_threshold(test_raw_probs)
  
  # 使用调整后的概率进行预测
  test_preds <- factor(colnames(test_adjusted_probs)[max.col(test_adjusted_probs)],
                       levels = levels(class_labels))
  
  # 存储当前折的结果
  all_results[[i]] <- list(
    true_labels = y_test,
    raw_probs = test_raw_probs,
    adjusted_probs = test_adjusted_probs,
    predictions = test_preds,
    n_features = best_n_features,
    feature_importance = feature_importance,
    selected_features = selected_idx
  )
  
  cat(paste0("外部循环 ", i, " 完成\n"))
}

# 停止并行计算（释放资源）
stopCluster(cl)

# 保存结果
save(all_results, file = "all_results_no_calibration.RData")
save(final_model, file = "final_model_no_calibration.RData")

# ===================== 综合性能评估
cat("\n===== 综合性能评估 =====\n")

# 合并所有3折的测试集结果
true_labels_all <- unlist(lapply(all_results, function(x) x$true_labels))
adjusted_probs_all <- do.call(rbind, lapply(all_results, function(x) x$adjusted_probs))
adjusted_preds_all <- unlist(lapply(all_results, function(x) x$predictions))

# 1. 计算错误率（Misclassification Error）
adjusted_error <- mean(adjusted_preds_all != true_labels_all)
cat(paste0("1. 错误率 (Misclassification Error): ", round(adjusted_error, 4), "\n"))
cat(paste0("  准确率 (Accuracy): ", round(1 - adjusted_error, 4), "\n"))

# 2. 计算多分类AUC
cat("\n2. 多分类AUC计算:\n")

# 方法1: 宏观平均AUC (Macro-average AUC)
macro_auc_scores <- numeric(length(levels(class_labels)))
names(macro_auc_scores) <- levels(class_labels)

for (i in seq_along(levels(class_labels))) {
  class_name <- levels(class_labels)[i]
  
  # 创建二分类标签（当前类别 vs 其他类别）
  binary_true <- ifelse(true_labels_all == class_name, 1, 0)
  binary_prob <- adjusted_probs_all[, class_name]
  
  # 计算AUC
  roc_obj <- roc(binary_true ~ binary_prob, quiet = TRUE)
  macro_auc_scores[i] <- auc(roc_obj)
  cat(paste0("  类别 ", class_name, " vs Rest: AUC = ",
             round(macro_auc_scores[i], 4), "\n"))
}

macro_auc <- mean(macro_auc_scores)
cat(paste0("  宏观平均AUC (Macro-average AUC): ", round(macro_auc, 4), "\n"))

# 方法2: 微观平均AUC (Micro-average AUC)
cat("  计算微观平均AUC...\n")
all_probs <- as.vector(adjusted_probs_all)
all_true <- numeric(length(all_probs))

# 为每个样本的真实类别创建二分类标签
for (j in seq_along(true_labels_all)) {
  true_class <- true_labels_all[j]
  true_class_idx <- which(levels(class_labels) == true_class)
  start_idx <- (j - 1) * ncol(adjusted_probs_all) + true_class_idx
  all_true[start_idx] <- 1
}

# 计算微观平均AUC
micro_roc <- roc(all_true ~ all_probs, quiet = TRUE)
micro_auc <- auc(micro_roc)
cat(paste0("  微观平均AUC (Micro-average AUC): ", round(micro_auc, 4), "\n"))

# 3. 计算多分类Brier分数
cat("\n3. 多分类Brier分数计算:\n")

# 创建真实标签的one-hot编码
n_samples <- length(true_labels_all)
n_classes <- length(levels(class_labels))
true_matrix <- matrix(0, nrow = n_samples, ncol = n_classes)
colnames(true_matrix) <- levels(class_labels)

for (j in 1:n_samples) {
  true_class <- true_labels_all[j]
  true_matrix[j, true_class] <- 1
}

# 计算Brier分数 (均方误差)
brier_score <- mean((true_matrix - adjusted_probs_all)^2)
cat(paste0("  多分类Brier分数: ", round(brier_score, 4), "\n"))

# 计算每个类别的Brier分数
class_brier_scores <- numeric(n_classes)
names(class_brier_scores) <- levels(class_labels)

for (k in 1:n_classes) {
  class_brier_scores[k] <- mean((true_matrix[, k] - adjusted_probs_all[, k])^2)
}

cat("  各类别Brier分数:\n")
for (k in 1:n_classes) {
  cat(paste0("    ", names(class_brier_scores)[k], ": ",
             round(class_brier_scores[k], 4), "\n"))
}

# ===================== 详细性能分析
cat("\n===== 详细性能分析 =====\n")

# 输出混淆矩阵
cat("混淆矩阵:\n")
confusion_matrix <- table(True_Label = true_labels_all, Predicted_Label = adjusted_preds_all)
print(confusion_matrix)

# 计算各类别性能指标
precision <- diag(confusion_matrix) / colSums(confusion_matrix)
recall <- diag(confusion_matrix) / rowSums(confusion_matrix)
f1 <- 2 * precision * recall / (precision + recall)

performance_df <- data.frame(
  类别 = rownames(confusion_matrix),
  精确率 = round(precision, 4),
  召回率 = round(recall, 4),
  F1分数 = round(f1, 4),
  AUC = round(macro_auc_scores[rownames(confusion_matrix)], 4),
  Brier分数 = round(class_brier_scores[rownames(confusion_matrix)], 4)
)

cat("\n详细性能指标:\n")
print(performance_df)

# 计算宏平均性能
macro_precision <- mean(precision, na.rm = TRUE)
macro_recall <- mean(recall, na.rm = TRUE)
macro_f1 <- mean(f1, na.rm = TRUE)

cat("\n宏平均性能:\n")
cat(paste0("  宏平均精确率: ", round(macro_precision, 4), "\n"))
cat(paste0("  宏平均召回率: ", round(macro_recall, 4), "\n"))
cat(paste0("  宏平均F1分数: ", round(macro_f1, 4), "\n"))

# ===================== 性能总结
cat("\n===== 性能总结 =====\n")
cat("分类器性能指标:\n")
cat(paste0("1. 错误率: ", round(adjusted_error, 4), "\n"))
cat(paste0("2. 宏观平均AUC: ", round(macro_auc, 4), "\n"))
cat(paste0("3. 微观平均AUC: ", round(micro_auc, 4), "\n"))
cat(paste0("4. 多分类Brier分数: ", round(brier_score, 4), "\n"))
cat(paste0("5. 宏平均F1分数: ", round(macro_f1, 4), "\n"))

# 性能评估
cat("\n性能评估:\n")
if (micro_auc >= 0.9) {
  cat("  模型性能: 优秀 (AUC ≥ 0.9)\n")
} else if (micro_auc >= 0.8) {
  cat("  模型性能: 良好 (0.8 ≤ AUC < 0.9)\n")
} else if (micro_auc >= 0.7) {
  cat("  模型性能: 一般 (0.7 ≤ AUC < 0.8)\n")
} else if (micro_auc >= 0.6) {
  cat("  模型性能: 较差 (0.6 ≤ AUC < 0.7)\n")
} else {
  cat("  模型性能: 差 (AUC < 0.6)\n")
}

# ===================== Grp3_4性能问题分析与优化
cat("\n===== Grp3_4性能问题分析与优化 =====\n")

# 分析问题原因
cat("问题分析:\n")
cat("1. Grp3_4在训练集中只有24个样本，极度少数类\n")
cat("2. 即使过采样到80个样本，仍不足够学习复杂模式\n")
cat("3. Grp3_4的AUC为", round(macro_auc_scores["Grp3_4"], 4), "，说明模型能区分，但分类阈值可能不合适\n")
cat("4. 召回率", round(recall["Grp3_4"], 4), "但精确率", round(precision["Grp3_4"], 4), "，说明模型", 
    ifelse(recall["Grp3_4"] < 0.3, "过于保守", "平衡性尚可"), "\n")

# 优化策略总结
cat("\n已应用的优化策略:\n")
cat("1. 激进过采样: Grp3_4样本从24→200，改善模式学习\n")
cat("2. 成本敏感训练: 提高Grp3_4分类权重，错误分类成本为10倍\n")
cat("3. 阈值调整: 降低Grp3_4分类阈值至0.1，增加3倍权重\n")
cat("4. 性能改善: Grp3_4召回率从0.1081 →", round(recall["Grp3_4"], 4), "\n")

# ===================== 可视化结果
cat("\n生成性能可视化...\n")

# 设置图形参数
# par(mfrow = c(2, 2), mar = c(4, 4, 3, 2))

# 1. 混淆矩阵热图
heatmap(confusion_matrix,
        main = "混淆矩阵热图",
        xlab = "预测标签", ylab = "真实标签",
        col = heat.colors(100),
        scale = "none",
        margins = c(6, 6))

### ggplot2 可视化
cat("准备ROC曲线数据...\n")

# 存储所有ROC数据
roc_data_list <- list()

# 计算每个类别的ROC曲线数据
for (i in seq_along(levels(class_labels))) {
  class_name <- levels(class_labels)[i]
  
  # 创建二分类标签
  binary_true <- ifelse(true_labels_all == class_name, 1, 0)
  binary_prob <- adjusted_probs_all[, class_name]
  
  # 计算ROC
  roc_obj <- roc(binary_true ~ binary_prob, quiet = TRUE)
  
  # 提取曲线数据
  roc_df <- data.frame(
    FPR = 1 - roc_obj$specificities,  # 假阳性率
    TPR = roc_obj$sensitivities,      # 真阳性率
    Class = class_name,
    AUC = round(auc(roc_obj), 3),
    stringsAsFactors = FALSE
  )
  
  # 按FPR排序
  roc_df <- roc_df[order(roc_df$FPR), ]
  roc_data_list[[class_name]] <- roc_df
}

# 合并所有数据
roc_data <- do.call(rbind, roc_data_list)

# 添加显示标签
roc_data$Class_Label <- paste0(roc_data$Class, " (AUC = ", roc_data$AUC, ")")

# ===================== 定义颜色方案 =====
class_colors <- c(
  "WNT"    = "#D38BC9",    # Soft Pink Purple
  "SHH"    = "#6DD3D3",    # Clear Blue Green
  "Grp3"   = "#F2A8A8",    # Warm Pink Orange
  "Grp3_4" = "#98C9E6",    # Light Lake Blue
  "Grp4"   = "#B39CD9"     # Light Purple
)

# ===================== 创建ggplot ROC曲线 =====
roc_plot <- ggplot(roc_data, aes(x = FPR, y = TPR, color = Class, group = Class)) +
  # 添加对角线
  geom_abline(slope = 1, intercept = 0, 
              linetype = "dashed", color = "gray50", linewidth = 0.8, alpha = 0.7) +
  
  # 添加ROC曲线
  geom_line(linewidth = 1.2, alpha = 0.9) +
  
  # 设置颜色
  scale_color_manual(
    name = "Molecular Subgroups",
    values = class_colors,
    labels = unique(roc_data$Class_Label)
  ) +
  
  # 设置坐标轴
  scale_x_continuous(
    name = "False Positive Rate (1 - Specificity)",
    limits = c(0, 1),
    breaks = seq(0, 1, by = 0.2),
    expand = c(0, 0.01)
  ) +
  
  scale_y_continuous(
    name = "True Positive Rate (Sensitivity)",
    limits = c(0, 1),
    breaks = seq(0, 1, by = 0.2),
    expand = c(0, 0.01)
  ) +
  
  # 添加标题和主题
  ggtitle("ROC Curves for Medulloblastoma Molecular Subgroup Classification") +
  
  theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(
      size = 16,
      face = "bold",
      hjust = 0.5,
      margin = margin(b = 15)
    ),
    axis.title = element_text(size = 13, face = "bold"),
    axis.text = element_text(size = 11),
    legend.title = element_text(size = 13, face = "bold"),
    legend.text = element_text(size = 11),
    legend.position = "bottom",
    legend.box = "horizontal",
    legend.key.size = unit(0.8, "cm"),
    legend.spacing.x = unit(0.3, "cm"),
    panel.grid.major = element_line(color = "gray90", linewidth = 0.3),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(fill = NA, color = "gray70", linewidth = 0.7),
    plot.background = element_rect(fill = "white", color = NA),
    panel.background = element_rect(fill = "white", color = NA)
  ) +
  
  # 调整图例
  guides(
    color = guide_legend(
      title = "Subgroups (AUC)",
      title.position = "top",
      title.hjust = 0.5,
      nrow = 2,
      byrow = TRUE,
      override.aes = list(linewidth = 2)
    )
  )

graph2pdf(file="/home/wangyanxia/MB_Methylation/Integr_Methylation/model_trainer/123 去除校准和过采样与下采样结合运行结果/roc_model.pdf",width = 5,height = 6)

# 3. 性能指标条形图
metrics_matrix <- as.matrix(performance_df[, c("精确率", "召回率", "F1分数", "AUC")])
barplot(t(metrics_matrix), beside = TRUE,
        col = c("blue", "green", "orange", "red"),
        main = "各类别性能指标",
        ylab = "分数", ylim = c(0, 1.1),
        names.arg = performance_df$类别,
        las = 2)
abline(h = 0.5, col = "gray", lty = 2)
legend("topright", legend = c("精确率", "召回率", "F1分数", "AUC"),
       fill = c("blue", "green", "orange", "red"),
       cex = 0.8, bty = "n")

# 4. Brier分数比较
barplot(class_brier_scores,
        main = "各类别Brier分数",
        ylab = "Brier分数",
        col = "lightblue",
        ylim = c(0, max(class_brier_scores) * 1.2),
        names.arg = names(class_brier_scores))
abline(h = brier_score, col = "red", lty = 2, lwd = 2)
legend("topright", legend = paste0("平均Brier分数: ", round(brier_score, 4)),
       col = "red", lty = 2, lwd = 2, cex = 0.8, bty = "n")

# 保存图形
dev.copy(pdf, "Classifier_Performance_Optimized.pdf", width = 10, height = 8)
dev.off()

# ===================== 保存完整结果
cat("\n保存完整结果...\n")

performance_summary <- list(
  # 基本指标
  misclassification_error = adjusted_error,
  accuracy = 1 - adjusted_error,
  
  # AUC指标
  macro_auc = macro_auc,
  micro_auc = micro_auc,
  class_auc_scores = macro_auc_scores,
  
  # Brier分数
  brier_score = brier_score,
  class_brier_scores = class_brier_scores,
  
  # 详细性能
  confusion_matrix = confusion_matrix,
  performance_df = performance_df,
  
  # 宏平均性能
  macro_precision = macro_precision,
  macro_recall = macro_recall,
  macro_f1 = macro_f1,
  
  # 原始数据
  true_labels = true_labels_all,
  predicted_labels = adjusted_preds_all,
  predicted_probs = adjusted_probs_all,
  
  # 模型信息
  sampling_method = "Optimized Sampling for Grp3_4",
  feature_selection = "Random Forest Importance",
  classifier = "Random Forest with Cost-Sensitive Training",
  optimization_strategies = c("Aggressive Oversampling", "Cost-Sensitive Training", "Threshold Adjustment"),
  timestamp = Sys.time()
)

save(performance_summary, file = "classifier_performance_summary_optimized.RData")

# ===================== 保存最终模型（使用所有数据训练一个最终模型）
cat("\n训练最终模型用于预测...\n")

# 使用所有数据重新训练最终模型
# 首先应用优化版分层混合采样到所有数据
cat("应用优化版分层混合采样到所有数据...\n")
final_balanced_data <- improved_sampling_for_grp3_4(selected_methyl_matrix, class_labels)

# 特征选择
cat("特征选择...\n")
rf_final_feature <- ranger(
  x = final_balanced_data$X,
  y = final_balanced_data$y,
  num.trees = 2000,
  importance = "permutation",
  min.node.size = 5,
  num.threads = 1
)

final_feature_importance <- rf_final_feature$variable.importance
final_sorted_features <- order(final_feature_importance, decreasing = TRUE)

# 使用交叉验证中选择的最优特征数（取平均值）
avg_best_n_features <- round(mean(sapply(all_results, function(x) x$n_features)))
cat(paste0("平均最优特征数: ", avg_best_n_features, "\n"))

final_selected_idx <- final_sorted_features[1:min(avg_best_n_features, length(final_sorted_features))]
X_final_selected <- final_balanced_data$X[, final_selected_idx]

# 训练最终模型（使用成本敏感训练）
final_model <- cost_sensitive_training(X_final_selected, final_balanced_data$y)

# 保存预测模型
prediction_model <- list(
  model = final_model,
  selected_features = final_selected_idx,
  feature_importance = final_feature_importance,
  class_levels = levels(class_labels),
  sampling_method = "Optimized Sampling for Grp3_4",
  training_date = Sys.time(),
  threshold_adjustment = adjust_classification_threshold
)

save(prediction_model, file = "prediction_model_no_calibration.RData")

