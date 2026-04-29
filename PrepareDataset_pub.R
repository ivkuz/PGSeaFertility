library(data.table)

# Get trait values from concatenated strings
transformConcatValues <- function(concat_vector, criteria){
  if(!(criteria %in% c("min", "max", "first", "last", "mean"))){
    stop('criteria must be "min", "max", "mean", "first" or "last"')
  }
  
  v <- strsplit(as.character(concat_vector), "(;| )+")
  v_names <- vector("character", length(v))
  
  for(i in seq_along(v)){
    v_values <- v[[i]]
    v_values <- v_values[v_values != ""]
    
    if(length(v_values) == 0){
      v_names[i] <- NA
      next
    }
    
    if(criteria %in% c("min", "max", "mean")){
      v_num <- suppressWarnings(as.numeric(v_values))
      v_num <- v_num[!is.na(v_num)]
      if(length(v_num) == 0){
        v_names[i] <- NA
      } else if(criteria == "min"){
        v_names[i] <- as.character(min(v_num))
      } else if(criteria == "max"){
        v_names[i] <- as.character(max(v_num))
      } else{
        v_names[i] <- as.character(mean(v_num))
      }
    } else if(criteria == "first"){
      v_names[i] <- v_values[1]
    } else if(criteria == "last"){
      v_names[i] <- v_values[length(v_values)]
    }
  }
  
  return(v_names)
}

# load table with skoods and vkoods
ebb <- fread("~/EA_selection/contemporary_data/data/generalDataSample.tsv")
length(unique(ebb$`Person skood`))

# load information on samples with imputed genomes (vkoods)
geno <- fread("/hidden_path/EstBB_chr1.psam")

# Exclude non-Europeans (and Southern Europeans)
anc <- fread("/hidden_path/ancestry.txt")
keep_anc <- c("Europe_(East)", "Europe_(North_West)", "Finland")
anc <- anc[Assigned_group %in% keep_anc, ]

# Extract list of vkoods with genomes, one vkood per skood as the genetic data is filtered
ebb <- ebb[`Sample vkood` %in% geno$`#IID` &
             `Sample vkood` %in% anc$sample.ID, ]
colnames(ebb) <- c("skood", "Sex", "YoB", "AgrDate", "Age", "AgeAtAgr", "Nat", "EduCode", "EduName", 
                   "EduGroupCode", "EduGroupName", "vkood", "PoBCountry", "PoB_conc", "BornEst", "PoB")
ebb[, YoA := YoB+AgeAtAgr]
ebb[, PoB := sub(".*[ ;]+", "", sub(" maakond.*", "", PoB_conc))]
ebb[, PoB_conc := NULL]

# Add genetic PCs
pca <- fread("/hidden_path/pcs.txt")
pca[, `FID` := NULL]
ebb <- merge(ebb, pca, by.x = "vkood", by.y = "IID")

# Fertility data from women's health part of the main answerset
fertility <- fread("~/EA_selection/contemporary_data/data/query_fertility3.tsv")
colnames(fertility) <- c("skood", "menstruation", "ageMenstrStop", "everPreg", "numPreg", "numLiveBirth", "ageFirstPreg", "ageLastPreg", "menopauseStartAge")
fertility <- fertility[, c("skood", "menstruation", "everPreg", "numPreg", "numLiveBirth", "ageFirstPreg")]
ebb <- merge(ebb, fertility, by="skood")

# Information from the personality questionnaire 2021
pt_children <- fread("~/EA_selection/contemporary_data/data/pt_children.tsv")
colnames(pt_children) <- c("skood", "ptAgrAge", "pt_marriage", "pt_occupation", "pt_n_child")
pt_children <- merge(pt_children, ebb[, .(skood, Sex)])
pt_children <- pt_children[(Sex == 1 & ptAgrAge > 50) | (Sex == 2 & ptAgrAge > 45)]

# This has been changed on 29.03.2026
pt_children[pt_n_child %in% c("", "DA"), pt_n_child := NA] # No data turns to NA
# Females individuals with "5 or more" children get NA. We'll have exact numbers from the women health source
# Male individuals with "5 or more" get 5, because of small sample, we don't want to loose them
pt_children[Sex == 2 & pt_n_child == "5", pt_n_child := NA] # "5" means "5 or more"
###

pt_children[, Sex := NULL]
pt_children[, pt_n_child := as.integer(pt_n_child)]
ebb <- merge(ebb, pt_children, by="skood", all = T)


# Keep women after childbearing age
ebb_women <- ebb[Sex==2 & AgeAtAgr > 45,]

# Ever pregnant: if False, numPreg and numLiveBirths questions were not shown
ebb_women[, everPreg := sapply(X = everPreg, transformConcatValues, criteria = "last")]
ebb_women[everPreg=="false", everPregint := "0"]
ebb_women[everPreg!="false", everPregint := ""]

# Use number of pregnancies and number of live births to get number of children
ebb_women[, numPreg := sapply(X = numPreg, transformConcatValues, criteria = "last")]
ebb_women[, numLiveBirth := sapply(X = numLiveBirth, transformConcatValues, criteria = "last")]

ebb_women[, children := paste(everPregint, numPreg, numLiveBirth, sep=";")]
# Sometimes numPreg != numLiveBirth; then choose minimal value that is usually number of live births, otherwise in most cases there is one pregnancy fewer than births
# When everPreg == "false", then numPreg and numLiveBirths = "NA"
ebb_women[, children := sapply(X = children, transformConcatValues, criteria = "min")]
ebb_women <- ebb_women[children=="NA", children := NA]
ebb_women[, children := as.integer(children)]
ebb_women <- ebb_women[, .(skood, children)]
ebb <- merge(ebb, ebb_women, by = "skood", all = T)

# Delete children number information if the difference between the answerset and personality questionnaire is more than one
ebb[!is.na(pt_n_child) & !is.na(children) & abs(pt_n_child - children) > 1, `:=`(pt_n_child = NA, children = NA)]

# keep only lines with information on children number
ebb <- ebb[!is.na(children) | !is.na(pt_n_child), ]

# Use max number because a kid could die which would lead to a higher number of live births
# or a kid could be born after 45, then the "personality" children would be higher
# the number of live births is more often higher when isn't equal
ebb[, children := pmax(children, pt_n_child, na.rm = T)]
ebb[, pt_n_child := NULL]



yearAgg <- ebb[, .(
  sumN   = sum(children),
  countN = .N
), by = .(YoB, Sex)]

yearAgg <- yearAgg[order(yearAgg$YoB), ]
yearAgg <- yearAgg[order(yearAgg$Sex), ]

# We will use per-sex years, for which there are more than 10 individuals born
# For men it is 1935-1970; for women it is 1920-1975
# Calculate 3-year-window mean number of children for each sexes
yearAgg[Sex == 1, rollSumN   := frollsum(sumN,   n = 3, align = "center")]
yearAgg[Sex == 1, rollCountN := frollsum(countN, n = 3, align = "center")]
yearAgg[Sex == 2, rollSumN   := frollsum(sumN,   n = 3, align = "center")]
yearAgg[Sex == 2, rollCountN := frollsum(countN, n = 3, align = "center")]

# Merge with main table and substract each individual from the corresponding window
ebb <- yearAgg[ebb, on = c("YoB", "Sex")]
ebb[, mean_children := (rollSumN - children) / (rollCountN - 1)]

ebb <- ebb[(Sex == 1 & YoB >= 1935 & YoB <= 1970) | (Sex == 2 & YoB >= 1920 & YoB <= 1975), ]

# Age of first pregnancy
ebb[, ageFirstPreg := sapply(X = ageFirstPreg, transformConcatValues, criteria = "mean")]
ebb[, ageFirstPreg := as.numeric(ageFirstPreg)]
ebb[, AFP := ageFirstPreg - mean(ageFirstPreg, na.rm = T)]


# Detect unrelated individuals
filterUnelated <- function(kin, individuals, keep = NULL, seed = 100){
  
  set.seed(seed = seed)
  rel <- kin[ID1 %in% individuals & ID2 %in% individuals, .(ID1, ID2)]
  exclude <- c()
  # Exclude relatives of individuals required to keep
  if(!is.null(keep)){
    exclude <- c(exclude, rel[ID1 %in% keep, ID2])
    exclude <- c(exclude, rel[ID2 %in% keep, ID1])
    rel <- rel[!(ID1 %in% exclude) & !(ID2 %in% exclude),]
  }
  i=0
  n=2
  while(n>1){
    i = i + 1
    rel_tab <- as.data.table(table(c(rel$ID1, rel$ID2)))
    rel_tab <- rel_tab[order(N, decreasing=T),]
    print(n)
    n <- rel_tab[1, N]
    hub <- rel_tab[N == n, V1][1] # [1:min(length(rel_tab[N == n, V1]), 100)]
    exclude <- c(exclude, hub)
    rel <- rel[!(ID1 %in% hub) & !(ID2 %in% hub),]
  }
  exclude <- c(exclude, rel$ID1)
  unrelated <- individuals[!(individuals %in% exclude)]
  
  return(unrelated)
}


# KING inferred degree of relatedness op to 2nd
kin <- fread("/hidden_path/EstBB_genotyping_merged_degree2.kin0")
kin <- kin[InfType %in% c("Dup/MZ", "FS", "PO", "2nd")]

# unrelated men
males <- ebb[Sex == 1, vkood]
males_unrel <- filterUnelated(kin = kin, individuals = males, seed = 100)
# unrelated women
females <- ebb[Sex == 2, vkood]
females_unrel <- filterUnelated(kin = kin, individuals = females, seed = 100)
# all unrelated
all_ind <- ebb[, vkood]
all_unrel <- filterUnelated(kin = kin, individuals = all_ind, keep = males_unrel, seed = 100)

ebb[vkood %in% males_unrel, male_unrel := TRUE]
ebb[!(vkood %in% males_unrel), male_unrel := FALSE]
ebb[vkood %in% females_unrel, female_unrel := TRUE]
ebb[!(vkood %in% females_unrel), female_unrel := FALSE]
ebb[vkood %in% all_unrel, unrel := TRUE]
ebb[!(vkood %in% all_unrel), unrel := FALSE]


write.table(ebb, "~/EA_selection/contemporary_data/data/preprocessedData.tsv",
            row.names = F, quote = F, sep = "\t")
