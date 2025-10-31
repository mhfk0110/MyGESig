rm(list = ls())

wilcox.for.subgroup <- function(subsetMY, subsetMETAB, subsetSCAN, 
                                VARS_TO_TEST, SUBGROUP_VAR, SUBGROUPS) {
  
  result.df <- data.frame(
    Variable = character(),
    Subgroup = character(),
    Comparison = character(),
    n_MyBrCa = integer(),
    n_METABRIC = integer(),
    n_SCANB = integer(),
    p_value = numeric(),
    stringsAsFactors = FALSE
  )
  
  for (SUB in SUBGROUPS) {
    # Subset each cohort by the subgroup
    my_sub <- subsetMY %>% filter(.data[[SUBGROUP_VAR]] == SUB)
    met_sub <- subsetMETAB %>% filter(.data[[SUBGROUP_VAR]] == SUB)
    scan_sub <- subsetSCAN %>% filter(.data[[SUBGROUP_VAR]] == SUB)
    
    n_my <- nrow(my_sub)
    n_met <- nrow(met_sub)
    n_scan <- nrow(scan_sub)
    
    # Skip if MyBrCa has no data
    if (n_my == 0) next
    
    # MyBrCa vs METABRIC
    if (n_met > 0) {
      testMETAB <- wilcox.test(my_sub[[VARS_TO_TEST]], met_sub[[VARS_TO_TEST]])
      result.df <- rbind(
        result.df,
        data.frame(
          Variable = VARS_TO_TEST,
          Subgroup = SUB,
          Comparison = "MyBrCa vs METABRIC",
          n_MyBrCa = n_my,
          n_METABRIC = n_met,
          n_SCANB = NA,
          p_value = testMETAB$p.value
        )
      )
    }
    
    # MyBrCa vs SCANB
    if (n_scan > 0) {
      testSCANB <- wilcox.test(my_sub[[VARS_TO_TEST]], scan_sub[[VARS_TO_TEST]])
      result.df <- rbind(
        result.df,
        data.frame(
          Variable = VARS_TO_TEST,
          Subgroup = SUB,
          Comparison = "MyBrCa vs SCANB",
          n_MyBrCa = n_my,
          n_METABRIC = NA,
          n_SCANB = n_scan,
          p_value = testSCANB$p.value
        )
      )
    }
  }
  
  return(result.df)
}



# Patient characteristics of ML prognosis dataset -------------------------
# 1. Load table and subset the variables that we want
MyBrCa.prognosis <- read.csv("../moml/Subsetting_study_cohort/MyBrCa_subset/Full_cohort/MyBrCa_Prognosis_ML_data_Chengetal20216-MyBrCa-PREDICT.csv", 
                             row.names = 1)[, 1:15] # doesn't matter which gene set
SCANB.prognosis <- read.csv("../moml/Subsetting_study_cohort/External_dataset/Full_cohort/MyBrCa_Prognosis_ML_data_LASSO_AICc-cutoff10_Var_retained80-SCANB-PREDICT.csv", 
                            row.names = 1)[, 1:15]
METABRIC.prognosis <- read.csv("../moml/Subsetting_study_cohort/External_dataset/Full_cohort/MyBrCa_Prognosis_ML_data_LASSO_AICc-cutoff10_Var_retained80-METABRIC-PREDICT.csv", 
                               row.names = 1)[, 1:15]

# 2. Combine these dataset into a table
MyBrCa.prognosis$Cohort <- "MyBrCa"
SCANB.prognosis$Cohort <- "SCANB"
METABRIC.prognosis$Cohort <- "METABRIC"
all_data <- bind_rows(MyBrCa.prognosis, SCANB.prognosis, METABRIC.prognosis)

for (col in colnames(all_data)[-1]){
  print(unique(all_data[[col]]))
}

all_data <- all_data %>%
  mutate(
    ERstatus = as.factor(ERstatus),
    PRstatus = as.factor(PRstatus),
    HER2status = as.factor(HER2status),
    Stage = as.factor(Stage),
    Grade = as.factor(Grade),
    Cohort = as.factor(Cohort)
  )



# Classify patients into subgroups ----------------------------------------
# NUMERIC: Age
all_data <- all_data %>%
  mutate(AgeGroup = cut(
    Diagnosis.Age,
    breaks = c(-Inf, 36, 40, 50, 60, Inf),
    labels = c("<36", "36-40", "41-50", "51-60", ">60")
  ))

# NUMERIC: Size
all_data <- all_data %>%
  mutate(SizeGroup = cut(
    Size.cm,
    breaks = c(-Inf, 1, 2, 5, Inf),
    labels = c("≤1", ">1–≤2", ">2–≤5", ">5")
  ))

# NUMERIC: Number of positive lymph nodes
all_data <- all_data %>%
  mutate(NodeGroup = cut(
    Regional.node.positive.1,
    breaks = c(-Inf, 0, 3, 9, Inf),
    labels = c("0", ">1–≤3", ">3–≤9", "≥10")
  ))


subsetMY <- all_data %>% filter(Cohort == "MyBrCa")
subsetMETAB <- all_data %>% filter(Cohort == "METABRIC")
subsetSCAN <- all_data %>% filter(Cohort == "SCANB")








# Check association in numeric variables ----------------------------------
Age.res <- wilcox.for.subgroup(
  subsetMY = subsetMY,
  subsetMETAB = subsetMETAB,
  subsetSCAN = subsetSCAN,
  VARS_TO_TEST = "Diagnosis.Age",
  SUBGROUP_VAR = "AgeGroup",
  SUBGROUPS = c("<36", "36-40", "41-50", "51-60", ">60")
)

Size.res <- wilcox.for.subgroup(
  subsetMY = subsetMY,
  subsetMETAB = subsetMETAB,
  subsetSCAN = subsetSCAN,
  VARS_TO_TEST = "Size.cm",
  SUBGROUP_VAR = "SizeGroup",
  SUBGROUPS = c("≤1", ">1–≤2", ">2–≤5", ">5")
)

Nodes.res <- wilcox.for.subgroup(
  subsetMY = subsetMY,
  subsetMETAB = subsetMETAB,
  subsetSCAN = subsetSCAN,
  VARS_TO_TEST = "Regional.node.positive.1",
  SUBGROUP_VAR = "NodeGroup",
  SUBGROUPS = c("0", ">1–≤3", ">3–≤9", "≥10")
)






