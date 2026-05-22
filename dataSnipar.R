library(data.table)


infer_siblings <- function(ids, kinship_file){
  
  # k <- fread("/gpfs/space/GI/GV/EGCUT_data/genotype_data/GSA_arrays/4_latest_freeze/additional_files/king/EstBB_genotyping_merged_degree2.kin0")
  # k <- k[InfType=="FS" & Kinship > 0.177 & Kinship < 0.354 & ID1 %in% ebb[Sex==2, vkood] & ID2 %in% ebb[Sex==2, vkood], .(ID1, ID2)]
  k <- fread(kinship_file)
  k <- k[InfType %in% c("FS", "MZ") & Kinship > 0.177 & ID1 %in% ids & ID2 %in% ids, .(ID1, ID2)]
  
  mult_sib <- names(table(c(k$ID1, k$ID2)))[table(c(k$ID1, k$ID2))>1]
  
  # create families of several siblings
  k$FID <- 1:nrow(k)
  fid_excl <- c()
  # if somebody from the pair has more than one sibling
  for(i in 2:nrow(k)){
    if(k[i, ID1] %in% mult_sib | k[i, ID2] %in% mult_sib){
      # keep all the rows with them (and their siblings) from the rows above to a table
      k_tmp <- k[1:(i-1),][ID1 %in% k$ID1[i] | ID1 %in% k$ID2[i] | ID2 %in% k$ID1[i] | ID2 %in% k$ID2[i], ]
      # if there are some
      if(nrow(k_tmp)>0){
        # if some of that families have different FIDs
        if(length(unique(k_tmp$FID))>1){
          # this should be useful when first two parts of the family appears independently
          # for example data.table(ID1=c(1,3,1,3,1,2), ID2=c(2,4,4,2,3,4), FID=1:6)
          # but the procedure should be changed
          # currently, this family would be deleted completely
          # luckly, king orders the relatives in a good way and we don't have such cases
          print(k_tmp)
          fid_excl <- c(fid_excl, unique(k_tmp$FID))
        }
        k[i, FID := k_tmp[1, FID]]
      }
    }
  }
  k <- k[!(FID %in% fid_excl),]
  # k <- merge(k, fids, by.x="ID1", by.y="vkood")
  
  k <- rbind(k[, .(FID, ID1)], k[, .(FID, ID2)], use.names=FALSE)
  k <- unique(k)
  
  return(k)
  
}



# EA PGSs from PGI repository
pgi_ea <-  fread("/hidden_path/SSGAC_PGI_Repository_v2_EstBB.txt", 
                 select = c("FID", "IID", "FATHER_ID", "MOTHER_ID", "PGI_EA_proband", "PGI_EA_paternal", "PGI_EA_maternal"))
colnames(pgi_ea) <- c("FID", "IID", "FATHER_ID", "MOTHER_ID", "proband", "paternal", "maternal")
pgi_ea <- pgi_ea[!is.na(proband), ]

k <- infer_siblings(ids = pgi_ea$IID, kinship_file = "/hidden_path/EstBB_genotyping_merged_degree2.kin0")
k[,FID1 := FID]

pgi_ea[k, FID := FID1, on = .(IID = ID1)]

# Upload and merge the preprocessed dataset with phenotype data and principal genetic components (PCs)
ebb <- fread("~/EA_selection/contemporary_data/data/preprocessedData.tsv")
ebb <- ebb[vkood %in% pgi_ea$IID]

# Turn EA phenotype into numbers
ebb[EduGroupCode == "B", EA_category := 0]
ebb[EduGroupCode == "I", EA_category := 1]
ebb[EduGroupCode == "A", EA_category := 2]

ebb[, YoBcat := paste0("cat", YoB)]
ebb[, wave := fifelse(YoB + AgeAtAgr > 2016, 1L, 0L)]
ebb <- ebb[!is.na(wave), ]


ebb[, `:=`(FID=vkood, IID=vkood)]
ebb[k, FID := FID1, on = .(IID = ID1)]

pheno_children_female <- ebb[Sex == 2, .(FID, IID, children)]
pheno_children_male <- ebb[Sex == 1, .(FID, IID, children)]
pheno_ea_female <- ebb[Sex == 2, .(FID, IID, EA_category)]
pheno_ea_male <- ebb[Sex == 1, .(FID, IID, EA_category)]
pheno_afp <- ebb[, .(FID, IID, AFP)]


covar_f <- ebb[Sex == 2, .(FID, IID, YoBcat, PoB, wave, PC1, PC2, PC3, PC4, PC5, PC6, PC7, PC8, PC9, PC10)]
covar_f[PoB=="", PoB := "missing"]

dummies_base <- model.matrix(~ PoB, data = covar_f)
dummies_base <- dummies_base[, -1]
covar_f <- cbind(covar_f, dummies_base)

dummies_base <- model.matrix(~ YoBcat, data = covar_f)
dummies_base <- dummies_base[, -1]
covar_f <- cbind(covar_f, dummies_base)

# covar[, c("PoB", "YoBcat", "YoBcatcat1920") := NULL]
covar_f[, c("PoB", "YoBcat") := NULL]



covar_m <- ebb[Sex == 1, .(FID, IID, YoBcat, PoB, wave, PC1, PC2, PC3, PC4, PC5, PC6, PC7, PC8, PC9, PC10)]
covar_m[PoB=="", PoB := "missing"]

dummies_base <- model.matrix(~ PoB, data = covar_m)
dummies_base <- dummies_base[, -1]
covar_m <- cbind(covar_m, dummies_base)

dummies_base <- model.matrix(~ YoBcat, data = covar_m)
dummies_base <- dummies_base[, -1]
covar_m <- cbind(covar_m, dummies_base)

# covar[, c("PoB", "YoBcat", "YoBcatcat1920") := NULL]
covar_m[, c("PoB", "YoBcat") := NULL]



write.table(pheno_children_female, "~/EA_selection/contemporary_data/snipar/input_files/pheno_children_female.tsv", row.names = F, quote = F, sep = " ")
write.table(pheno_children_male, "~/EA_selection/contemporary_data/snipar/input_files/pheno_children_male.tsv", row.names = F, quote = F, sep = " ")
write.table(pheno_ea_female, "~/EA_selection/contemporary_data/snipar/input_files/pheno_ea_female.tsv", row.names = F, quote = F, sep = " ")
write.table(pheno_ea_male, "~/EA_selection/contemporary_data/snipar/input_files/pheno_ea_male.tsv", row.names = F, quote = F, sep = " ")
write.table(pheno_afp, "~/EA_selection/contemporary_data/snipar/input_files/pheno_afp.tsv", row.names = F, quote = F, sep = " ")

write.table(covar_f, "~/EA_selection/contemporary_data/snipar/input_files/covar_female.tsv", row.names = F, quote = F, sep = " ")
write.table(covar_m, "~/EA_selection/contemporary_data/snipar/input_files/covar_male.tsv", row.names = F, quote = F, sep = " ")

write.table(pgi_ea, "~/EA_selection/contemporary_data/snipar/input_files/pgi_ea.tsv", row.names = F, quote = F, sep = " ")
