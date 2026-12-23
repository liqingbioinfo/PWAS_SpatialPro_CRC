# conda activate beforetwas, https://github.com/PMBio/peer/wiki/Tutorial#3-including-covariates-1
library("peer")

# 285 samples
exp <- read.csv("/nobackup/sbcs/liq17/CRC_proteins_2025/data/protein/annot_file_MedianNorm_316.csv",header=T,row.names=1)
exp <- t(as.matrix(exp)) #316 9123:  N X G
cov <- read.csv("/nobackup/sbcs/liq17/CRC_proteins_2025/MetaInfo/covariates.csv",header=T,row.names=1) 
cov <- as.matrix(cov) #316 14: N X C

# run peer
model=PEER()
PEER_setPhenoMean(model,exp)
dim(PEER_getPhenoMean(model))
PEER_setNk(model,0) #0
PEER_getNk(model)
PEER_setCovariates(model,cov)
PEER_update(model)

factor=PEER_getX(model) 
dim(factor)

residuals = PEER_getResiduals(model) # convert to G x N
rownames(residuals) <- rownames(exp)
colnames(residuals) <- colnames(exp)

write.csv(factor, file = "/nobackup/sbcs/liq17/CRC_proteins_2025/data/protein/annot_file_MedianNorm_316_rmCov_Factors.csv", row.names=T, quote=F)
write.csv(residuals, file = "/nobackup/sbcs/liq17/CRC_proteins_2025/data/protein/annot_file_MedianNorm_316_rmCov.csv", row.names=T, quote=F)
residuals_update <- apply(residuals, 2, function(x) {qnorm(rank(x,ties.method="r") / (length(x)+1))})
write.csv(residuals_update, file = "/nobackup/sbcs/liq17/CRC_proteins_2025/data/protein/annot_file_MedianNorm_316_rmCov_INT.csv", row.names=T, quote=F)
