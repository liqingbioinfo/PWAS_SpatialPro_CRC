# conda activate beforetwas, https://github.com/PMBio/peer/wiki/Tutorial#3-including-covariates-1
library("peer")

# 323 samples
module ="GetResidual"
expr_prefix = "annot_file_MedianNorm_Log2_INT_323"

if (module == "GetResidual"){
	exp <- read.csv(paste0("/data/sbcs/GuoLab/backup/liq17/CRC_proteins_2025/data/protein/",expr_prefix,".csv"),header=T,row.names=1)
	exp <- t(as.matrix(exp)) #316 9123:  N X G
	cov <- read.csv("/data/sbcs/GuoLab/backup/liq17/CRC_proteins_2025/MetaInfo/covariates323.csv",header=T,row.names=1) 
	cov <- as.matrix(cov) #316 14: N X C

	# run peer to get residuals 
	model=PEER()
	PEER_setPhenoMean(model,exp)
	dim(PEER_getPhenoMean(model))
	PEER_setNk(model,45) #45 factors for 250≤ N<350
	PEER_getNk(model)
	PEER_setCovariates(model,cov)
	PEER_update(model)

	factor=PEER_getX(model) 
	#dim(factor) 45+14=59

	residuals = PEER_getResiduals(model) # convert to GxN
	rownames(residuals) <- rownames(exp)
	colnames(residuals) <- colnames(exp)

	write.csv(factor, file = paste0("/data/sbcs/GuoLab/backup/liq17/CRC_proteins_2025/data/protein/GetResidual/",expr_prefix,".PEERFactors.csv"), row.names=T, quote=F)
	write.csv(residuals, file = paste0("/data/sbcs/GuoLab/backup/liq17/CRC_proteins_2025/data/protein/GetResidual/",expr_prefix,".rmCovPEER.csv"), row.names=T, quote=F)
	residuals_update <- apply(residuals, 2, function(x) {qnorm(rank(x,ties.method="r") / (length(x)+1))})
	write.csv(residuals_update, file = paste0("/data/sbcs/GuoLab/backup/liq17/CRC_proteins_2025/data/protein/GetResidual/",expr_prefix,".rmCovPEER.INT.csv"), row.names=T, quote=F)
}else if(module =="GetPEERFactors"){
	exp_raw <- read.csv(paste0("/data/sbcs/GuoLab/backup/liq17/CRC_proteins_2025/data/protein/",expr_prefix,".csv"),header=T,row.names=1)
	print(dim(exp_raw))
	exp <- exp_raw[complete.cases(exp_raw), ]
	print(dim(exp))
	exp <- t(as.matrix(exp)) #316 9123:  raw data G X N conver to N X G for PEER
	# run peer to get residuals 
	model=PEER()
	PEER_setPhenoMean(model,exp)
	dim(PEER_getPhenoMean(model))
	PEER_setNk(model,45) #45 factors for 250≤ N<350
	PEER_getNk(model)
	PEER_update(model)
	factor=PEER_getX(model)
	rownames(factor) <- rownames(exp)	
	#dim(factor) 45+14=59
	write.csv(factor, file = paste0("/data/sbcs/GuoLab/backup/liq17/CRC_proteins_2025/data/protein/GetResidual/",expr_prefix,".PEERFactors.csv"), row.names=T, quote=F)
}
