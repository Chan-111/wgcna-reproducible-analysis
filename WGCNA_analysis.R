# ============================================================================
# WGCNA Analysis Script
# ============================================================================

# 1. 安装和加载包 ------------------------------------------------------------
if (!require("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

if (!require("WGCNA", quietly = TRUE)) {
  BiocManager::install("WGCNA")
}

library(WGCNA)
library(tidyverse)

# 启用多线程（如果可用）
enableWGCNAThreads()

# 设置选项：允许大矩阵运算
options(stringsAsFactors = FALSE)

# 2. 读取表达矩阵 ------------------------------------------------------------
# 假设表达矩阵文件为: expression_matrix.txt
# 行: 基因, 列: 样本, 值为标准化后的表达量 (如 TPM/FPKM)
exprData <- read.table("expression_matrix.txt", header = TRUE, row.names = 1, sep = "\t")


# 确保列顺序一致
exprData <- exprData[, allSamples]

# 转置: WGCNA 要求行是样本，列是基因
datExpr0 <- as.data.frame(t(exprData))

# 3. 数据过滤 ----------------------------------------------------------------
# 过滤缺失值过多的基因
gsg <- goodSamplesGenes(datExpr0, verbose = 3)
if (!gsg$allOK) {
  datExpr0 <- datExpr0[, gsg$goodGenes]
}

# 过滤低表达变异基因 (standard deviation ≤ 0.5)
geneSD <- apply(datExpr0, 2, sd)
datExpr <- datExpr0[, geneSD > 0.5]

cat("After filtering: ", ncol(datExpr), "genes remain.\n")  

# 检查样本聚类（离群样本检测）
sampleTree <- hclust(dist(datExpr), method = "average")
pdf("sample_clustering.pdf", width = 12, height = 6)
par(cex = 0.6)
plot(sampleTree, main = "Sample clustering to detect outliers", sub = "", xlab = "", cex.lab = 1.5, cex.axis = 1.5, cex.main = 2)
abline(h = 15, col = "red")  
dev.off()

# 如有离群样本，可在此切除
# datExpr <- datExpr[cutreeStatic(sampleTree, cutHeight = 15, minSize = 3) == 1, ]

# 4. 构建样本性状表 (Trait Data) ---------------------------------------------
# 从样本名解析 Accession 和 Stage
sampleNames <- rownames(datExpr)

traitData <- data.frame(
  Sample = sampleNames,
  stringsAsFactors = FALSE
)

# 转换为数值型用于 WGCNA 关联分析
# Accession 作为 one-hot 编码
accessionColors <- model.matrix(~ Accession - 1, data = traitData)
stageColors <- model.matrix(~ Stage - 1, data = traitData)

datTraits <- cbind(accessionColors, stageColors)
rownames(datTraits) <- traitData$Sample

# 确保样本一致
datTraits <- datTraits[rownames(datExpr), ]

# 5. 选择软阈值 (Soft-thresholding Power) ------------------------------------
powers <- c(1:20)

#  signed 网络使用 signed 拓扑重叠
sft <- pickSoftThreshold(datExpr, 
                         powerVector = powers, 
                         networkType = "signed",
                         verbose = 5)

# 可视化软阈值选择
pdf("soft_threshold_selection.pdf", width = 10, height = 5)
par(mfrow = c(1, 2))
# Scale-free topology fit index
plot(sft$fitIndices[, 1], -sign(sft$fitIndices[, 3]) * sft$fitIndices[, 2],
     xlab = "Soft Threshold (power)", ylab = "Scale Free Topology Model Fit, signed R^2",
     type = "n", main = "Scale free topology fit")
text(sft$fitIndices[, 1], -sign(sft$fitIndices[, 3]) * sft$fitIndices[, 2],
     labels = powers, col = "red")
abline(h = 0.85, col = "red", lty = 2)  
# Mean connectivity
plot(sft$fitIndices[, 1], sft$fitIndices[, 5],
     xlab = "Soft Threshold (power)", ylab = "Mean Connectivity", 
     type = "n", main = "Mean connectivity")
text(sft$fitIndices[, 1], sft$fitIndices[, 5], labels = powers, col = "red")
dev.off()

softPower <- 16
cat("Selected soft-thresholding power:", softPower, "\n")

# 6. 构建网络并识别模块 (blockwiseModules) -----------------------------------
# 使用您提供的参数
net <- blockwiseModules(datExpr, 
                        power = softPower,
                        networkType = "signed",
                        TOMType = "signed",
                        minModuleSize = 20,
                        mergeCutHeight = 0.25,
                        deepSplit = 2,
                        numericLabels = TRUE,
                        pamRespectsDendro = FALSE,
                        saveTOMs = TRUE,
                        saveTOMFileBase = "TOM_signed",
                        verbose = 3)

# 查看模块信息
table(net$colors)

# 7. 模块聚类树可视化 --------------------------------------------------------
pdf("module_dendrogram.pdf", width = 10, height = 6)
mergedColors <- labels2colors(net$colors)
plotDendroAndColors(net$dendrograms[[1]], mergedColors[net$blockGenes[[1]]],
                    "Module colors", dendroLabels = FALSE, hang = 0.03,
                    addGuide = TRUE, guideHang = 0.05,
                    main = "Clustering dendrogram and module colors")
dev.off()

# 8. 模块-性状关联分析 (Module-Trait Relationship) ----------------------------
# 计算模块特征基因 (MEs)
MEs0 <- moduleEigengenes(datExpr, mergedColors)$eigengenes
MEs <- orderMEs(MEs0)

# 计算模块与性状的关联
moduleTraitCor <- cor(MEs, datTraits, use = "p")
moduleTraitPvalue <- corPvalueStudent(moduleTraitCor, nSamples = nrow(datExpr))

# 可视化关联热图
pdf("module_trait_correlation.pdf", width = 12, height = 10)
textMatrix <- paste(signif(moduleTraitCor, 2), "\n(", signif(moduleTraitPvalue, 1), ")", sep = "")
dim(textMatrix) <- dim(moduleTraitCor)
par(mar = c(8, 10, 3, 3))
labeledHeatmap(Matrix = moduleTraitCor,
               xLabels = names(datTraits),
               yLabels = names(MEs),
               ySymbols = names(MEs),
               colorLabels = FALSE,
               colors = blueWhiteRed(50),
               textMatrix = textMatrix,
               setStdMargins = FALSE,
               cex.text = 0.5,
               zlim = c(-1, 1),
               main = "Module-trait relationships")
dev.off()

# 9. 输出基因模块分配表 -------------------------------------------------------
geneModuleMembership <- data.frame(
  Gene = colnames(datExpr),
  Module = mergedColors,
  ModuleNumber = net$colors,
  stringsAsFactors = FALSE
)

write.csv(geneModuleMembership, "gene_module_assignment.csv", row.names = FALSE)

# 输出每个模块的基因列表
modNames <- unique(mergedColors)
for (mod in modNames) {
  modGenes <- geneModuleMembership$Gene[geneModuleMembership$Module == mod]
  write.table(modGenes, paste0("module_", mod, "_genes.txt"), 
              row.names = FALSE, col.names = FALSE, quote = FALSE)
}

# 10. 提取特定模块的拓扑重叠矩阵 (TOM) 用于可视化 ------------------------------
# 示例: 提取 "blue" 模块的 TOM
# load("TOM_signed-block.1.RData")  # 加载保存的 TOM
# TOM <- as.matrix(TOM)
# 
# selectModule <- "blue"
# selectGenes <- colnames(datExpr)[mergedColors == selectModule]
# selectTOM <- TOM[selectGenes, selectGenes]
# 
# cyt <- exportNetworkToCytoscape(selectTOM,
#                                 edgeFile = paste0("Cytoscape_edges_", selectModule, ".txt"),
#                                 nodeFile = paste0("Cytoscape_nodes_", selectModule, ".txt"),
#                                 weighted = TRUE,
#                                 threshold = 0.02,
#                                 nodeNames = selectGenes,
#                                 nodeAttr = mergedColors[mergedColors == selectModule])

# 11. GS-MM 散点图 (Gene Significance vs Module Membership) -------------------
# 示例: 对 Stage M (30 DAF) 进行分析
stageM <- as.numeric(datTraits[, "StageM"])
geneTraitSignificance <- as.data.frame(cor(datExpr, stageM, use = "p"))
names(geneTraitSignificance) <- "GS.stageM"
GSPvalue <- as.data.frame(corPvalueStudent(as.matrix(geneTraitSignificance), nrow(datExpr)))
names(GSPvalue) <- "p.GS.stageM"

# 对某个模块 (如 "blue") 绘制 GS-MM 图
targetModule <- "blue"
column <- match(targetModule, modNames)
moduleGenes <- mergedColors == targetModule

MM <- as.data.frame(cor(datExpr[, moduleGenes], MEs[, paste0("ME", targetModule)], use = "p"))
names(MM) <- "MM"
MMPvalue <- as.data.frame(corPvalueStudent(as.matrix(MM), nrow(datExpr)))
names(MMPvalue) <- "p.MM"

pdf(paste0("GS_MM_scatter_", targetModule, ".pdf"), width = 7, height = 7)
par(mfrow = c(1, 1))
verboseScatterplot(abs(MM[, 1]), abs(geneTraitSignificance[moduleGenes, 1]),
                   xlab = paste("Module Membership in", targetModule, "module"),
                   ylab = "Gene significance for Stage M",
                   main = paste("Module membership vs. gene significance\n"),
                   cex.main = 1.2, cex.lab = 1.2, cex.axis = 1.2, col = targetModule)
dev.off()

# 12. 保存结果 ---------------------------------------------------------------
save(MEs, moduleTraitCor, moduleTraitPvalue, geneModuleMembership, 
     mergedColors, net, datExpr, datTraits, 
     file = "WGCNA_results.RData")

cat("WGCNA analysis completed!\n")
cat("Modules identified:", length(unique(mergedColors)) - 1, "\n")  # 排除 grey
cat("Total genes analyzed:", ncol(datExpr), "\n")