# 设置镜像（国内源，下载快）
options(repos = c(CRAN = "https://mirrors.tuna.tsinghua.edu.cn/CRAN/"))
options(BioC_mirror = "https://mirrors.tuna.tsinghua.edu.cn/bioconductor")

# 安装 BiocManager 和 WGCNA
if (!require("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

BiocManager::install("WGCNA", ask = FALSE)

# ---- 1. 加载包 ----
library(WGCNA)
options(stringsAsFactors = FALSE)
enableWGCNAThreads()

# ---- 2. 文件路径 ----
exprFile   <- "fpkm_filtered.csv"      # 54 样本 × 基因数
colorFile  <- "module_colors.csv"      # 29 个模块颜色，长度 = 基因数，无 header

# ---- 3. 读取数据 ----
datExpr <- read.csv(exprFile, row.names = 1, check.names = FALSE)
refColors <- read.csv(colorFile, header = FALSE)[[1]]

# ---- 4. 数据校验 ----
cat("========== 数据校验 ==========\n")
cat("表达矩阵：", nrow(datExpr), "样本 ×", ncol(datExpr), "基因\n")
cat("模块颜色长度：", length(refColors), "\n")

if(length(refColors) != ncol(datExpr)) {
  stop("错误：模块颜色长度（", length(refColors), 
       "）与基因数（", ncol(datExpr), "）不匹配！")
}

# ---- 5. 随机分半（27 vs 27）----
set.seed(12345)
nSamples <- nrow(datExpr)

select1 <- sample(c(TRUE, FALSE), nSamples, replace = TRUE)
while(sum(select1) != 27) {
  select1 <- sample(c(TRUE, FALSE), nSamples, replace = TRUE)
}
select2 <- !select1

cat("\n========== 样本分组 ==========\n")
cat("Set1 (n=", sum(select1), "): ", 
    paste(rownames(datExpr)[select1], collapse = ", "), "\n\n")
cat("Set2 (n=", sum(select2), "): ", 
    paste(rownames(datExpr)[select2], collapse = ", "), "\n")

# ---- 6. 构建 multiExpr（Full + Set1 + Set2）----
# 关键：三个数据集使用同一套基因顺序，因此共用同一套模块颜色
multiExpr <- list(
  Full = list(data = datExpr),
  Set1 = list(data = datExpr[select1, , drop = FALSE]),
  Set2 = list(data = datExpr[select2, , drop = FALSE])
)

# ---- 7. Module Preservation（以 Full 为 reference）----
cat("\n========== Module Preservation（200 次置换）==========\n")
mp <- modulePreservation(
  multiExpr,
  multiColor = list(Full = refColors, Set1 = refColors, Set2 = refColors),
  networkType = "signed",
  nPermutations = 200,
  randomSeed = 12345,
  verbose = 3
)

# ---- 8. 提取统计量（Full → Set1 和 Full → Set2）----
extractPreservation <- function(mp, ref, test) {
  zStats <- mp$preservation$Z[[paste0("ref.", ref)]][[paste0("inColumnsAlsoPresentIn.", test)]]
  obs    <- mp$preservation$observed[[paste0("ref.", ref)]][[paste0("inColumnsAlsoPresentIn.", test)]]
  
  moduleNames <- rownames(zStats)
  zSummary    <- zStats[, "Zsummary.pres"]
  medianRank  <- obs[, "medianRank.pres"]
  
  # 模块大小（基于 Full 数据）
  modSizeVec <- as.numeric(table(refColors)[moduleNames])
  modSizeVec[is.na(modSizeVec)] <- 0
  
  res <- data.frame(
    Module     = moduleNames,
    ModuleSize = modSizeVec,
    Zsummary   = round(zSummary, 2),
    MedianRank = round(medianRank, 1),
    Status     = ifelse(zSummary > 10, "Strong preservation",
                        ifelse(zSummary > 2,  "Moderate preservation", 
                               "Weak/No preservation")),
    row.names  = NULL
  )
  res[order(-res$Zsummary), ]
}

res_Set1 <- extractPreservation(mp, "Full", "Set1")
res_Set2 <- extractPreservation(mp, "Full", "Set2")

cat("\n========== Full → Set1 ==========\n")
print(res_Set1, row.names = FALSE)

cat("\n========== Full → Set2 ==========\n")
print(res_Set2, row.names = FALSE)

# ---- 9. 保存结果 ----
write.csv(res_Set1, "module_preservation_Full_to_Set1.csv", row.names = FALSE)
write.csv(res_Set2, "module_preservation_Full_to_Set2.csv", row.names = FALSE)

sampleGroup <- data.frame(
  Sample = rownames(datExpr),
  Group  = ifelse(select1, "Set1", "Set2")
)
write.csv(sampleGroup, "sample_grouping.csv", row.names = FALSE)

# ---- 10. 可视化（合并展示）----
plotMods <- !(res_Set1$Module %in% "grey")

png("module_preservation_Zsummary.png", width = 1200, height = 700, res = 120)
par(mfrow = c(1, 2), mar = c(10, 5, 4, 2))

# Set1
barplot(res_Set1$Zsummary[plotMods], 
        names.arg = res_Set1$Module[plotMods], las = 2,
        col = res_Set1$Module[plotMods], ylab = "Zsummary", cex.names = 0.7,
        main = "Full → Set1")
abline(h = 2,  col = "red", lty = 2, lwd = 2)
abline(h = 10, col = "darkgreen", lty = 2, lwd = 2)

# Set2
barplot(res_Set2$Zsummary[plotMods], 
        names.arg = res_Set2$Module[plotMods], las = 2,
        col = res_Set2$Module[plotMods], ylab = "Zsummary", cex.names = 0.7,
        main = "Full → Set2")
abline(h = 2,  col = "red", lty = 2, lwd = 2)
abline(h = 10, col = "darkgreen", lty = 2, lwd = 2)

par(mfrow = c(1, 1))
legend("topright", legend = c("Strong (>10)", "Moderate (2–10)", "Weak (<2)"),
       fill = c("darkgreen", "orange", "red"), bty = "n", inset = c(0, 0.05))
dev.off()

# ---- 11. 汇总（直接用于回复审稿人）----
cat("\n========== 模块稳定性汇总（可直接写入论文）==========\n")

summarize <- function(res, label) {
  strong   <- sum(res$Zsummary > 10, na.rm = TRUE)
  moderate <- sum(res$Zsummary > 2 & res$Zsummary <= 10, na.rm = TRUE)
  weak     <- sum(res$Zsummary <= 2, na.rm = TRUE)
  cat(label, ":\n")
  cat("  Strong preservation (Zsummary > 10)   : ", strong,   " modules\n")
  cat("  Moderate preservation (2 < Z ≤ 10)    : ", moderate, " modules\n")
  cat("  Weak / No preservation (Zsummary ≤ 2) : ", weak,     " modules\n")
  cat("  Median Zsummary                         : ", median(res$Zsummary[plotMods], na.rm = TRUE), "\n\n")
}

summarize(res_Set1, "Full → Set1")
summarize(res_Set2, "Full → Set2")