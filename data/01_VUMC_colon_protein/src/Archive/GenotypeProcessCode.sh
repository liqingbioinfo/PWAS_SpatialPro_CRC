############################
####Part 1 VCF files########
############################

##Benefits of bcftools
1. keep all positions. Missing positions from one VCF file will be shown as "./.:.:.:."
2. Allow "rs" and "chr:pos:ref:alt" from different vcf files

VUMC
GT:HDS:GP:DS    0|0: 0.002,0.002: 0.996004,0.003992,4e-06: 0.004

CN
GT:HDS:GP:DS    0|0:0.002,0.002:0.996004,0.003992,4e-06:0.004

FIGI
GT:DS:HDS:GP    0|0:0.31:0.038,0.272:0.7,0.29,0.01

CORECT
GT:DS:HDS:GP    0|0:0:0,0:1,0,0 0|0:0:0,0:1,0,0

RISK
GT:DS:HDS:GP    0|0:0.068:0.002,0.067:0.932,0.068,0

##Check genotype in the original VCF files and the merge VCF files
/work/long_lab/qli/biosoft/bcftools/bcftools query -f '%CHROM\t%POS\t%ID\t%REF\t%ALT\t[%SAMPLE\t%GT\t%DS\t%HDS\t%GP\n]' -i 'CHROM=="chr10" && POS==48883 && REF=="G" && ALT=="A"' \-s 2162_RK1294 RISKS_2020_TOPMed_xingyi_chr10.R03.MAF0001.vcf.gz


##VUMC genotype
#1.1 Filter
for i in {1..22}; do
    /nobackup/sbcs/liq17/biosoft/bcftools/bcftools index chr${i}.dose.vcf.gz
done
seq 1 22 | parallel "/nobackup/sbcs/liq17/biosoft/bcftools/bcftools view -i 'R2>.3 & MAF>.001' --types snps -m 2 -M 2 -Oz chr{}.dose.vcf.gz -o chr{}.R03.MAF0001.dose.vcf.gz"

/nobackup/sbcs/liq17/biosoft/bcftools/bcftools query -f '%CHROM\t%POS\t%ID\t%REF\t%ALT\t[%SAMPLE\t%GT\n]' -i 'CHROM=="chr10" && POS==48883 && REF=="G" && ALT=="A"' \-s 2162_RK1294 input.vcf.gz

#1.2 Extract samples
seq 1 22 | parallel "/nobackup/sbcs/liq17/biosoft/bcftools/bcftools view -S 59samples.txt -Oz -o chr{}.R03.MAF0001.dose.59samples.vcf.gz ../processed_VUMC_59samples/chr{}.R03.MAF0001.dose.vcf.gz"


##UVA genotype

#Add missing genotype data into origial project
#1.1 CNIO2024_TOPMed_xingyi_retrieval,
wk="/nobackup/sbcs/liq17/biosoft" 
wk="/nobackup/sbcs/liq17/biosoft" 
${wk}/bcftools/bcftools index CNIO2024_TOPMed_xingyi_retrieval.vcf.gz
${wk}/bcftools/bcftools annotate --set-id '%CHROM:%POS:%REF:%ALT' -Oz -o CNIO2024_TOPMed_xingyi_retrieval_ID.vcf.gz CNIO2024_TOPMed_xingyi_retrieval.vcf.gz
${wk}/bcftools/bcftools index CNIO2024_TOPMed_xingyi_retrieval_ID.vcf.gz

#1.2 CNIO2024_TOPMed_xingyi


#2.1. RISKS_2020_TOPMed_miss_xingyi, 
${wk}/bcftools/bcftools index RISKS_2020_TOPMed_miss_xingyi.vcf.gz
${wk}/bcftools/bcftools annotate --set-id '%CHROM:%POS:%REF:%ALT' -Oz -o RISKS_2020_TOPMed_miss_xingyi_ID.vcf.gz RISKS_2020_TOPMed_miss_xingyi.vcf.gz
${wk}/bcftools/bcftools index RISKS_2020_TOPMed_miss_xingyi_ID.vcf.gz


#2.2. RISKS_2020_TOPMed_xingyi
#3. CORECT_2020_TOPMed_xingyi
#4. FIGI_2020_TOPMed_xingyi 

#check sex
/nobackup/sbcs/liq17/biosoft/plink2 --vcf ${vcf_name}.vcf.gz --max-alleles 2 --check-sex --make-bed --out ${vcf_name}.impute.sex
#1.1 Filter and Splite into 22 chromes
##
seq 1 22| parallel "/nobackup/sbcs/liq17/biosoft/bcftools/bcftools view -i 'R2>.3 & MAF>.001' --types snps -m 2 -M 2 --regions chr{} -Oz -o ${vcf_name}_1_22/${vcf_name}_chr{}.R03.MAF0001.vcf.gz ../${vcf_name}.vcf.gz"

vcf_name="CNIO2024_TOPMed_xingyi_retrieval_ID" 
seq 1 22| parallel "/nobackup/sbcs/liq17/biosoft/bcftools/bcftools view -i 'R2>.3 & MAF>.001' --types snps -m 2 -M 2 --regions chr{} -Oz -o ${vcf_name}_1_22/${vcf_name}_chr{}.R03.MAF0001.vcf.gz ./a_original_vcf/${vcf_name}.vcf.gz"

vcf_name="RISKS_2020_TOPMed_miss_xingyi_ID" 
seq 1 22| parallel "/nobackup/sbcs/liq17/biosoft/bcftools/bcftools view -i 'R2>.3 & MAF>.001' --types snps -m 2 -M 2 --regions chr{} -Oz -o ${vcf_name}_1_22/${vcf_name}_chr{}.R03.MAF0001.vcf.gz ./a_original_vcf/${vcf_name}.vcf.gz"

## Merge UVA and VUMC for each chrome form 1 to 22
# processed_VUMC_59samples/
# CORECT_2020_TOPMed_xingyi_1_22/CORECT_2020_TOPMed_xingyi_chr${i}.R03.MAF0001.vcf.gz 
# FIGI_2020_TOPMed_xingyi_1_22/FIGI_2020_TOPMed_xingyi_chr${i}.R03.MAF0001.vcf.gz 
# RISKS_2020_TOPMed_xingyi_1_22/RISKS_2020_TOPMed_xingyi_chr${i}.R03.MAF0001.vcf.gz
# RISKS_2020_TOPMed_miss_xingyi_ID_1_22/RISKS_2020_TOPMed_miss_xingyi_ID_chr${i}.R03.MAF0001.vcf.gz
# CNIO2024_TOPMed_xingyi_1_22/CNIO2024_TOPMed_xingyi_chr${i}.R03.MAF0001.vcf.gz
# CNIO2024_TOPMed_xingyi_retrieval_ID_1_22/CNIO2024_TOPMed_xingyi_retrieval_ID_chr${i}.R03.MAF0001.vcf.gz

for file in *.vcf.gz; do
    /nobackup/sbcs/liq17/biosoft/bcftools/bcftools index $file
done

##Merge five vcf files
cd processed_merge_5vcfs
#i=1
#/nobackup/sbcs/liq17/biosoft/bcftools/bcftools merge -Oz -o CRC_Pro_v2.chr${i}.R03.MAF0001.vcf.gz ../RISKS_2020_TOPMed_miss_xingyi_ID_1_22/RISKS_2020_TOPMed_miss_xingyi_ID_chr${i}.R03.MAF0001.vcf.gz ../CNIO2024_TOPMed_xingyi_retrieval_ID_1_22/CNIO2024_TOPMed_xingyi_retrieval_ID_chr${i}.R03.MAF0001.vcf.gz  ../processed_VUMC_59samples/chr${i}.R03.MAF0001.dose.59samples.vcf.gz ../CORECT_2020_TOPMed_xingyi_1_22/CORECT_2020_TOPMed_xingyi_chr${i}.R03.MAF0001.vcf.gz ../FIGI_2020_TOPMed_xingyi_1_22/FIGI_2020_TOPMed_xingyi_chr${i}.R03.MAF0001.vcf.gz ../RISKS_2020_TOPMed_xingyi_1_22/RISKS_2020_TOPMed_xingyi_chr${i}.R03.MAF0001.vcf.gz ../CNIO2024_TOPMed_xingyi_1_22/CNIO2024_TOPMed_xingyi_chr${i}.R03.MAF0001.vcf.gz
seq 1 22 | parallel "/nobackup/sbcs/liq17/biosoft/bcftools/bcftools merge -Oz -o CRC_Pro_v2.chr{}.R03.MAF0001.vcf.gz \
../processed_VUMC_59samples/chr{}.R03.MAF0001.dose.59samples.vcf.gz \
../CORECT_2020_TOPMed_xingyi_1_22/CORECT_2020_TOPMed_xingyi_chr{}.R03.MAF0001.vcf.gz \
../FIGI_2020_TOPMed_xingyi_1_22/FIGI_2020_TOPMed_xingyi_chr{}.R03.MAF0001.vcf.gz \
../RISKS_2020_TOPMed_xingyi_1_22/RISKS_2020_TOPMed_xingyi_chr{}.R03.MAF0001.vcf.gz \
../RISKS_2020_TOPMed_miss_xingyi_ID_1_22/RISKS_2020_TOPMed_miss_xingyi_ID_chr{}.R03.MAF0001.vcf.gz \
../CNIO2024_TOPMed_xingyi_1_22/CNIO2024_TOPMed_xingyi_chr{}.R03.MAF0001.vcf.gz \
../CNIO2024_TOPMed_xingyi_retrieval_ID_1_22/CNIO2024_TOPMed_xingyi_retrieval_ID_chr{}.R03.MAF0001.vcf.gz"


############################
####Part 2 PLINK############
############################

##############################  
####--> bfile format <--#####
##############################

###PLINK2 Genotype files command line
in_vcf="CRC_Pro_v2.chr1.R03.MAF0001.vcf.gz"
out_prefix="CRC_Pro_v2.chr1"

#VCF to bed
seq 1 22 | parallel "/nobackup/sbcs/liq17/biosoft/plink2 --vcf ../CRC_Pro_v2.chr{}.R03.MAF0001.vcf.gz --out CRC_Pro_v2.chr{} --make-bed --max-alleles 2 --output-chr chrM"

cd missing_stats
seq 1 22 | parallel "/nobackup/sbcs/liq17/biosoft/plink2 --bfile ../CRC_Pro_v2.chr{} --missing --out missing_stats.chr{}"

#Remove duplicates variants [Added by Qing. Resutls show no dup.]
seq 1 22 | parallel "/nobackup/sbcs/liq17/biosoft/plink2 --bfile CRC_Pro_v2.chr{} --rm-dup list --out duplicates.chr{}"
seq 1 22 | parallel "/nobackup/sbcs/liq17/biosoft/plink2 --bfile CRC_Pro_v2.chr{} --rm-dup force-first --make-bed --out CRC_Pro_v2.chr{}.nodup"

#QC [MAF 0.01 from the compute_genotype_pcs.py but maf 0.01 from NG: https://www.nature.com/articles/s41588-022-01248-z]
seq 1 22 | parallel "/nobackup/sbcs/liq17/biosoft/plink2 --bfile CRC_Pro_v2.chr{}.nodup --maf 0.01 --geno 0.01 --hwe 1e-6 --make-bed --out CRC_Pro_v2.chr{}.nodup.maf001"

seq 1 22 | parallel "/nobackup/sbcs/liq17/biosoft/plink2 --bfile CRC_Pro_v2.chr{}.nodup.maf001 --missing --out missing_stats.chr{}.nodup.maf001"

## Generate traw(can be transformed to gt.gt) [#COUNTED is the effect allale]
seq 1 22 | parallel "/nobackup/sbcs/liq17/biosoft/plink2 --bfile CRC_Pro_v2.chr{}.nodup.maf001 --recode A-transpose --out CRC_Pro_v2.chr{}.nodup.maf001"


#Remove variants in high LD
cd genotype_pca
seq 1 22 | parallel "/nobackup/sbcs/liq17/biosoft/plink2 --bfile ../CRC_Pro_v2.chr{}.nodup.maf001 --indep-pairwise 200 100 0.1 --out CRC_Pro_v2.chr{}.nodup.maf001.ld01" #[50 5 0.2] 
#pgen format first then bed format AS Error: Fixed-width .bed/.pgen output doesn't support sorting yet.  Generate a regular sorted .pgen first, and then reformat it.
seq 1 22 | parallel "/nobackup/sbcs/liq17/biosoft/plink2 --bfile ../CRC_Pro_v2.chr{}.nodup.maf001 --output-chr chrM --extract CRC_Pro_v2.chr{}.nodup.maf001.ld01.prune.in --sort-vars --make-pgen --out CRC_Pro_v2.chr{}.nodup.maf001.ld01"
seq 1 22 | parallel "/nobackup/sbcs/liq17/biosoft/plink2 --pfile CRC_Pro_v2.chr{}.nodup.maf001.ld01 --output-chr chrM --make-bed --out CRC_Pro_v2.chr{}.nodup.maf001.ld01" 

#pca [we used pc downloaded from GTEx portal]
cd genotype_pca
/nobackup/sbcs/liq17/biosoft/plink2 --bfile CRC_Pro_v2.chr1.nodup.maf001.ld01 --pmerge-list merge_list.txt --make-bed --out CRC_Pro_v2.chr1_22.nodup.maf001.ld01
/nobackup/sbcs/liq17/biosoft/plink2 --bfile CRC_Pro_v2.chr1_22.nodup.maf001.ld01 --pca --out CRC_Pro_v2.chr1_22.nodup.maf001.ld01.pca


##############################  
####--> pgen format <--#####
##############################

###PLINK2 Genotype files command line
in_vcf="CRC_Pro_v2.chr1.R03.MAF0001.vcf.gz"
out_prefix="CRC_Pro_v2.chr1"

#VCF to pgen
seq 1 22 | parallel "/nobackup/sbcs/liq17/biosoft/plink2 \
  --vcf ../CRC_Pro_v2.chr{}.R03.MAF0001.vcf.gz \
  --out CRC_Pro_v2.chr{} \
  --make-pgen \
  --max-alleles 2 \
  --output-chr chrM"
  
cd missing_stats
seq 1 22 | parallel "/nobackup/sbcs/liq17/biosoft/plink2 \
  --pfile ../CRC_Pro_v2.chr{} \
  --missing \
  --out missing_stats.chr{}"

#Remove duplicates variants [Added by Qing. Resutls show no dup.]
seq 1 22 | parallel "/nobackup/sbcs/liq17/biosoft/plink2 \
  --pfile CRC_Pro_v2.chr{} \
  --rm-dup list \
  --out duplicates.chr{}"
  
seq 1 22 | parallel "/nobackup/sbcs/liq17/biosoft/plink2 \
  --pfile CRC_Pro_v2.chr{} \
  --rm-dup force-first \
  --make-pgen \
  --out CRC_Pro_v2.chr{}.nodup"

#QC [MAF 0.01 from the compute_genotype_pcs.py but maf 0.01 from NG: https://www.nature.com/articles/s41588-022-01248-z]
seq 1 22 | parallel "/nobackup/sbcs/liq17/biosoft/plink2 \
  --pfile CRC_Pro_v2.chr{}.nodup \
  --maf 0.01 \
  --geno 0.01 \
  --hwe 1e-6 \
  --make-pgen \
  --out CRC_Pro_v2.chr{}.nodup.maf001"

cd missing_stats_nodup_maf001  
seq 1 22 | parallel "/nobackup/sbcs/liq17/biosoft/plink2 \
  --pfile ../CRC_Pro_v2.chr{}.nodup.maf001 \
  --missing \
  --out nodup.maf001.missing_stats.chr{}"
  
## Generate traw(can be transformed to gt.gt) [#COUNTED is the effect allale]
#!!!Force alternative allele to be effective allele
#Plink2 --ref-allele only indicate which allele to be counted. Usually the alternative allele
#Column 1: Variant ID
#Column 2: The allele you want to be counted (the effect allele)

seq 1 22 | parallel "grep -v \"#\" CRC_Pro_v2.chr{}.nodup.maf001.pvar | awk -v OFS=\" \" '{print \$3, \$5}' > CRC_Pro_v2.chr{}.nodup.maf001.effect_allele"

seq 1 22 | parallel "/nobackup/sbcs/liq17/biosoft/plink2 \
  --pfile CRC_Pro_v2.chr{}.nodup.maf001 \
  --ref-allele force CRC_Pro_v2.chr{}.nodup.maf001.effect_allele 2 1 \
  --export A-transpose \
  --out CRC_Pro_v2.chr{}.nodup.maf001"

# Remove variants in high LD
cd genotype_pca
seq 1 22 | parallel "/nobackup/sbcs/liq17/biosoft/plink2 \
  --pfile ../CRC_Pro_v2.chr{}.nodup.maf001 \
  --indep-pairwise 200 100 0.1 \
  --out CRC_Pro_v2.chr{}.nodup.maf001.ld01"

# Generate a regular (unsorted) pgen file by extracting pruned variants,
# sorting the variants, and writing to pgen format.
seq 1 22 | parallel "/nobackup/sbcs/liq17/biosoft/plink2 \
  --pfile ../CRC_Pro_v2.chr{}.nodup.maf001 \
  --output-chr chrM \
  --extract CRC_Pro_v2.chr{}.nodup.maf001.ld01.prune.in \
  --sort-vars \
  --make-pgen \
  --out CRC_Pro_v2.chr{}.nodup.maf001.ld01"

# Merge chromosomes for PCA analysis using pgen files.
# (Ensure that your merge_list.txt reflects the pgen prefixes for each chromosome.)
/nobackup/sbcs/liq17/biosoft/plink2 \
  --pfile CRC_Pro_v2.chr1.nodup.maf001.ld01 \
  --pmerge-list merge_list.txt \
  --make-pgen \
  --out CRC_Pro_v2.chr1_22.nodup.maf001.ld01

# Perform PCA on the merged pgen file.
# (The PCA output is a text file with eigenvectors; the genotype data remain in pgen format.)
/nobackup/sbcs/liq17/biosoft/plink2 \
  --pfile CRC_Pro_v2.chr1_22.nodup.maf001.ld01 \
  --pca \
  --out CRC_Pro_v2.chr1_22.nodup.maf001.ld01.pca

  
##############################  
####--> dosage format <--#####
##############################

#bcf remove duplicates
cd nodup
seq 1 22| parallel "/nobackup/sbcs/liq17/biosoft/bcftools/bcftools norm --rm-dup snps -Oz -o CRC_Pro_v2.chr{}.R03.MAF0001.nodup.vcf.gz ../CRC_Pro_v2.chr{}.R03.MAF0001.vcf.gz"

#checking missing 
cd missing_stats
seq 1 22 | parallel "/nobackup/sbcs/liq17/biosoft/plink2 \
  --vcf ../CRC_Pro_v2.chr{}.R03.MAF0001.nodup.vcf.gz \
  --missing \
  --out missing_stats.chr{}"
 
##############################
###########E323###############
############################## 
#Extract samples based on missing rate, biallelic
cd E323
seq 1 22 | parallel "/nobackup/sbcs/liq17/biosoft/bcftools/bcftools view \
-S ../../../../../MetaInfo/323samples.txt \
--max-alleles 2 \
-o CRC_Pro_v2_E323.chr{}.R03.MAF0001.nodup.vcf.gz -Oz \
../CRC_Pro_v2.chr{}.R03.MAF0001.nodup.vcf.gz"

cd missing_stats
seq 1 22 | parallel "/nobackup/sbcs/liq17/biosoft/plink2 \
--vcf ../CRC_Pro_v2_E323.chr{}.R03.MAF0001.nodup.vcf.gz \
--missing \
--out missing_stats.chr{}"

#encode into vcf dosage/traw file
cd dosage_pfile

seq 1 22 | parallel "zcat ../CRC_Pro_v2_E323.chr{}.R03.MAF0001.nodup.vcf.gz | grep -v \"#\"  | awk -v OFS=\" \" '{print \$3, \$5}' | grep -E '^rs[0-9]+;chr[0-9]+:[0-9]+:[ACGT]:[ACGT] [ACGT]$' > CRC_Pro_v2_E323.chr{}.dosage.vcf.effect_allele"

'"

seq 1 22 | parallel "/nobackup/sbcs/liq17/biosoft/plink2 \
--vcf ../CRC_Pro_v2_E323.chr{}.R03.MAF0001.nodup.vcf.gz \
--extract CRC_Pro_v2_E323.chr{}.dosage.vcf.effect_allele \
--ref-allele force CRC_Pro_v2_E323.chr{}.dosage.vcf.effect_allele 2 1 \
--snps-only just-acgt \
--maf 0.01 \
--hwe 1e-6 \
--geno 0.01 \
--export A-transpose \
--out CRC_Pro_v2_E323.chr{}.GT"

seq 1 22 | parallel "/nobackup/sbcs/liq17/biosoft/plink2 \
--vcf ../CRC_Pro_v2_E323.chr{}.R03.MAF0001.nodup.vcf.gz dosage=DS \
--extract CRC_Pro_v2_E323.chr{}.GT.traw.variants \
--ref-allele force CRC_Pro_v2_E323.chr{}.dosage.vcf.effect_allele 2 1 \
--snps-only just-acgt \
--export A-transpose \
--out CRC_Pro_v2_E323.chr{}.dosage"

###!!!dosage.traw and GT.traw have big difference in variants. --geno removes a lot of variants in dosage

seq 1 22 | parallel "/nobackup/sbcs/liq17/biosoft/plink2 \
--vcf ../CRC_Pro_v2_E323.chr{}.R03.MAF0001.nodup.vcf.gz \
--extract CRC_Pro_v2_E323.chr{}.dosage.vcf.effect_allele \
--snps-only just-acgt \
--maf 0.01 \
--hwe 1e-6 \
--geno 0.01 \
--make-pgen --out CRC_Pro_v2_E323.chr{}"

seq 1 22 | parallel "/nobackup/sbcs/liq17/biosoft/plink2 \
--pfile CRC_Pro_v2_E323.chr{} \
--keep-allele-order --make-bfile --out CRC_Pro_v2_E323.chr{}"



cd missing_rate
seq 1 22 | parallel "/nobackup/sbcs/liq17/biosoft/plink2 \
--pfile ../CRC_Pro_v2_E323.chr{} \
--missing \
--out missing_stats.chr{}"

#PCA  R>0.9; --> pca
cd genotype_pcs
  
# Remove variants in high LD
seq 1 22 | parallel "/nobackup/sbcs/liq17/biosoft/plink2 \
  --pfile ../CRC_Pro_v2_E323.chr{} \
  --indep-pairwise 200 100 0.1 \
  --out CRC_Pro_v2_E323.chr{}.R03.MAF0001.nodup.ld01"

# Generate a regular (unsorted) pgen file by extracting pruned variants,
# sorting the variants, and writing to pgen format.
seq 1 22 | parallel "/nobackup/sbcs/liq17/biosoft/plink2 \
  --pfile ../CRC_Pro_v2_E323.chr{} \
  --output-chr chrM \
  --extract CRC_Pro_v2_E323.chr{}.R03.MAF0001.nodup.ld01.prune.in \
  --sort-vars \
  --make-pgen \
  --out CRC_Pro_v2_E323.chr{}.R03.MAF0001.nodup.ld01"

# Merge chromosomes for PCA analysis using pgen files.
# (Ensure that your merge_list.txt reflects the pgen prefixes for each chromosome.)
/nobackup/sbcs/liq17/biosoft/plink2 \
  --pfile CRC_Pro_v2_E323.chr1.R03.MAF0001.nodup.ld01 \
  --pmerge-list merge_list.txt \
  --make-pgen \
  --out CRC_Pro_v2_E323.chr1_22.R03.MAF0001.nodup.ld01

# Perform PCA on the merged pgen file.
# (The PCA output is a text file with eigenvectors; the genotype data remain in pgen format.)
/nobackup/sbcs/liq17/biosoft/plink2 \
  --pfile CRC_Pro_v2_E323.chr1_22.R03.MAF0001.nodup.ld01 \
  --pca \
  --out CRC_Pro_v2_E323.chr1_22.R03.MAF0001.nodup.ld01.pca


#Merge chrom 1 to 22
/nobackup/sbcs/liq17/biosoft/plink2 \
--pfile ../CRC_Pro_v2_E323.chr1 \
--pmerge-list merge_list.txt \
--make-pgen \
--out CRC_Pro_v2_E323.chr1_22

/nobackup/sbcs/liq17/biosoft/plink2 \
--pfile CRC_Pro_v2_E323.chr1_22 \
--make-bed \
--keep-allele-order \
--out CRC_Pro_v2_E323.chr1_22

awk '{ split($2,a,";"); print a[1], $2 }' CRC_Pro_v2_E323.chr1_22.bim > CRC_Pro_v2_E323.chr1_22.rs

/nobackup/sbcs/liq17/biosoft/plink2 \
--bfile CRC_Pro_v2_E323.chr1_22 \
--update-name CRC_Pro_v2_E323.chr1_22.rs 1 2 \
--make-bed \
--keep-allele-order \
--out CRC_Pro_v2_E323.chr1_22.rs

/nobackup/sbcs/liq17/biosoft/plink2  --bfile CRC_Pro_v2_E323.chr1_22.rs --rm-dup list --out duplicates
