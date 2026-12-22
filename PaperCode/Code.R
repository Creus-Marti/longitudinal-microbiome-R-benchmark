# Copyright (C) 2026 Irene Creus Martí


#Installation of all the packages needed in this document (only the ones that are missing)

options(repos = c(CRAN = "https://cloud.r-project.org"))

#Installers
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
if (!requireNamespace("remotes", quietly = TRUE)) install.packages("remotes")

#Bioconductor + CRAN repositories together, so that the dependencies of GitHub packages
#that come from Bioconductor (e.g. DESeq2, edgeR, metagenomeSeq for MetaLonDA) are also found
options(repos = BiocManager::repositories())


#CRAN packages
paquetes_cran <- c("dplyr", "tidyr", "ggplot2", "tidyverse", "purrr", "tibble",
                   "parafac4microbiome", 
                   "tempted",            
                   "LongDat",            
                   "coda4microbiome",    
                   "MicrobTiSDA",        
                   "MicrobiomeStat",
                   "remotes")
faltan_cran <- paquetes_cran[!paquetes_cran %in% rownames(installed.packages())]
if (length(faltan_cran) > 0) install.packages(faltan_cran)


#Bioconductor packages
paquetes_bioc <- c(BiocFileCache = "BiocFileCache",
                   DESeq2        = "DESeq2",            
                   edgeR         = "edgeR",             
                   metagenomeSeq = "metagenomeSeq",      
                   maaslin3      = "biobakery/maaslin3", 
                   phyloseq      = "phyloseq",
                   microbiome = "microbiome")          
faltan_bioc <- paquetes_bioc[!names(paquetes_bioc) %in% rownames(installed.packages())]
if (length(faltan_bioc) > 0) BiocManager::install(faltan_bioc, update = FALSE, ask = FALSE)


#GitHub packages (package name = GitHub repository)
paquetes_github <- c(
  SparseDOSSA2    = "biobakery/SparseDOSSA2",          
  microbiomeDASim = "williazo/microbiomeDASim",        
  splinectomeR    = "RRShieldsCutler/splinectomeR",    
  MetaLonDA       = "aametwally/MetaLonDA",            
  NBZIMM          = "nyiuab/NBZIMM",                   
  seqtime         = "hallucigenia-sparsa/seqtime",
  metaGEENOME = "Ahmed-A-Mohamed/metaGEENOME",
  ZINQL = "AlbertSL98/ZINQ-L"
)
for (pkg in names(paquetes_github)) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    remotes::install_github(paquetes_github[[pkg]], upgrade = "never", build_vignettes = FALSE)
  }
}


#Check that everything is installed
todos <- c(paquetes_cran, names(paquetes_bioc), names(paquetes_github))
no_instalados <- todos[!todos %in% rownames(installed.packages())]
if (length(no_instalados) > 0){
  stop("These packages could not be installed: ", paste(no_instalados, collapse = ", "))
}


#Loading (the rest of the packages are called with paquete::funcion())
library(BiocFileCache)
library(tidyverse) #includes dplyr, tidyr, ggplot2, purrr and tibble
library(SparseDOSSA2)

##########################################################################
#########################################################################
# Table
#########################################################################
#########################################################################

#########################################################################
## Research question: temporal trends
#########################################################################



#---Simulating the dataset with microbiomeDASim.---



grafico=FALSE #TRUE if we want to visualize the simulated datasets.

VectorReal=list(
  c(rep(0,5),  rep(1,5), rep(0,5) ),
  c(rep(0,5),  rep(1,5), rep(0,5) ),
  
  
  c(rep(0,10),  rep(1,10), rep(0,10) ),
  c(rep(0,10),  rep(1,10), rep(0,10) ),
  
  
  c(rep(0,15),  rep(1,15), rep(0,15) ),
  c(rep(0,15),  rep(1,15), rep(0,15) )
  
)

escenarios <- expand.grid(
  n_treat = c(10, 50),       # Different number of subjects per group
  num_timepoints = c(15, 30, 45)       # Different numbers of time points
)

escenarios$Change=c(5,5, 10, 10,  15, 15) #Number of time points for each interval


if (!file.exists("Datasets_I.RData")) {
  
  
  Datasets_I<-list()
  lista_graficos<-list()
  for (i in 1:dim(escenarios)[1]){
    
    
    set.seed(i)
    Sim1=microbiomeDASim::gen_norm_microbiome(features=8, diff_abun_features=0,n_control=escenarios[i,1], n_treat=escenarios[i,1], control_mean=50, sigma=2, num_timepoints=escenarios[i,3], t_interval=c(1, escenarios[i,3]), rho=0.9, corr_str="compound",func_form="quadratic", beta=c(1,2, 3), IP=seq(0, escenarios[i,2], length.out = 3)[2],missing_pct=0, missing_per_subject=0,miss_val=0)
    
    
    
    inicio <- 1 + escenarios[i, 3]-1 #At the beginning, the parabola is zero, so it actually starts at
    fin <- 2 * escenarios[i, 3]+1 #At the end, the parabola is zero, so it actually ends at 2 * escenarios[i, 3]
    altura_maxima <- 10
    k <- 4 * altura_maxima / (fin - inicio)^2
    beta0 <- -k * inicio * fin
    beta1 <- k * (inicio + fin)
    beta2 <- -k
    
    set.seed(i)
    Sim2=microbiomeDASim::gen_norm_microbiome(features=8, diff_abun_features=4,n_control=escenarios[i,1], n_treat=escenarios[i,1], control_mean=50, sigma=2, num_timepoints=escenarios[i,3], t_interval=c(1+escenarios[i,3], 2*escenarios[i,3]), rho=0.9, corr_str="compound",func_form="quadratic", beta=c(beta0,beta1, beta2), IP=seq(0, escenarios[i,2], length.out = 3)[2],missing_pct=0, missing_per_subject=0,miss_val=0)
    
    
    set.seed(i)
    Sim3=microbiomeDASim::gen_norm_microbiome(features=8, diff_abun_features=0,n_control=escenarios[i,1], n_treat=escenarios[i,1], control_mean=50, sigma=2, num_timepoints=escenarios[i,3], t_interval=c(2*escenarios[i,3]+1, 3*escenarios[i,3]), rho=0.9, corr_str="compound",func_form="quadratic", beta=c(1,2, 3), IP=seq(0, escenarios[i,2], length.out = 3)[2],missing_pct=0, missing_per_subject=0,miss_val=0)
    
    
    Sim1$bug_feat$Indetify=paste0(rownames(Sim1$bug_feat), "_", Sim1$bug_feat$group, "_", Sim1$bug_feat$ID, "_", Sim1$bug_feat$time) 
    Sim2$bug_feat$Indetify=paste0(rownames(Sim2$bug_feat), "_",Sim2$bug_feat$group, "_", Sim2$bug_feat$ID, "_", Sim2$bug_feat$time)
    Sim3$bug_feat$Indetify=paste0(rownames(Sim3$bug_feat), "_",Sim3$bug_feat$group, "_", Sim3$bug_feat$ID, "_", Sim3$bug_feat$time)
    
    metada=rbind(Sim1$bug_feat, Sim2$bug_feat, Sim3$bug_feat)
    
    colnames(Sim1$Y)<-Sim1$bug_feat$Indetify
    colnames(Sim2$Y)<-Sim2$bug_feat$Indetify
    colnames(Sim3$Y)<-Sim3$bug_feat$Indetify
    
    bact=cbind(round(Sim1$Y,0),round(Sim2$Y,0), round(Sim3$Y,0))
    rownames(bact)<-c("Taxa1","Taxa2","Taxa3","Taxa4","Taxa5","Taxa6","Taxa7","Taxa8")
    
    
    
    if (any(sapply(bact, function(x) is.numeric(x) && any(x == 0)))) {
      stop("There is a zero in the dataset.")
    }
    
    final.list<-list(bact, metada, escenarios[i,])
    
    Datasets_I[[i]]<- final.list
    
    
    
    
    if(grafico==TRUE){
      
      metadata=metada
      bact <- as.matrix(bact)
      metadata <- as.data.frame(metadata)
      
      
      bact_long <- as.data.frame(bact) %>%
        tibble::rownames_to_column(var = "Feature") %>%
        pivot_longer(
          cols = -Feature,
          names_to = "Indetify",
          values_to = "Abundancia"
        )
      
      
      datos_grafico <- bact_long %>%
        left_join(
          metadata %>%
            select(Indetify, time, group, ID),
          by = "Indetify"
        )
      
      
      muestras_sin_metadata <- datos_grafico %>%
        filter(is.na(time) | is.na(group) | is.na(ID)) %>%
        distinct(Indetify)
      
      if (nrow(muestras_sin_metadata) > 0) {
        warning(
          "There are bacterial samples without associated metadata: ",
          paste(muestras_sin_metadata$Indetify, collapse = ", ")
        )
      }
      
      
      
      lista_graficos[[i]] <- datos_grafico%>%
        split(.$Feature) %>%
        purrr::imap(function(datos_feature, nombre_feature) {
          
          ggplot(
            datos_feature,
            aes(
              x = time,
              y = Abundancia,
              color = group
            )
          ) +
            geom_line(
              aes(
                group = interaction(group, ID)
              ),
              alpha = 0.3,
              linewidth = 0.5
            ) +
            
            geom_point(
              alpha = 0.6,
              size = 1.5
            ) +
            labs(
              title = paste( nombre_feature),
              x = "Time",
              y = "Abundance",
              color = "Group"
            ) +
            
            theme_minimal(base_size = 12) +
            
            theme(
              plot.title = element_text(
                face = "bold",
                size = 14
              ),
              legend.position = "right",
              panel.grid.minor = element_blank()
            )
        })
      
    }
    
  }
  
  save(Datasets_I, file="Datasets_I.RData")
  
  Chunk0=sessionInfo()
  save(Chunk0, file="Chunk0.RData")
}else{
  load("Datasets_I.RData")
}



#---Simulating the dataset with SparseDOSSA2.---

grafico1=FALSE

escenarios <- expand.grid(
  n_treat = c(10, 50),       # Different number of subjects per group
  num_timepoints = c(15, 30, 45)       # Different numbers of time points
)

escenarios$Change=c(5,5, 10, 10,  15, 15) #Number of time points for each interval

if (!file.exists("Datasets_I_prima.RData")) {
  
  
  
  Datasets_I_prima<-list()
  lista_graficos_prima<-list()
  for (i in 1:dim(escenarios)[1]){
    
    
    #Longitudinal and experimental design parameters
    n_t <- escenarios[i,2] # time points in each subject
    n_s <- escenarios[i,1]*2 # 20 subjects (10 control, 10 treat)
    n_spiked <- 8#number of taxa
    effect_size = 5 # Effect size for parabolic change
    
    
    # Create an initial SparseDOSSA2 object to extract the ACTUAL microbe NAMES from the template
    set.seed(101)
    random_sim <- SparseDOSSA2(template = "Stool", new_features = FALSE)
    random_sim_df <- random_sim$simulated_data
    prevalencee <-rowSums(random_sim_df == 0) #Number of zeros per row
    feature_subset <- names(sort(prevalencee))[1:n_spiked] #The 8 bacteria with the fewest zeros
    
    
    subject_groups <- rep(c("control", "treat"), each = n_s / 2)
    
    # Build the time and group metadata matrix
    time_vec <- rep(1:n_t, times = n_s)
    group_vec <- rep(subject_groups, each = n_t)
    group_numeric <- ifelse(group_vec == "treat", 1, 0)
    
    
    inicio <- 1 + escenarios[i, 3]-1 #At the beginning, the parabola is zero, so it actually starts at 1 + escenarios[i, 3]
    fin <- 2 * escenarios[i, 3]+1 #t the end, the parabola is zero, so it actually ends at 2 * escenarios[i, 3]
    altura_maxima <- 10
    
    k <- 4 * altura_maxima / (fin - inicio)^2
    beta0 <- -k * inicio * fin
    beta1 <- k * (inicio + fin)
    beta2 <- -k
    
    # 2. Build the indicator using the same quadratic equation (beta0 + beta1*t + beta2*t^2)
    parabola_indicator <- ifelse(
      group_numeric == 1 & time_vec >= inicio & time_vec <= fin,
      beta0 + beta1 * time_vec + beta2 * (time_vec^2), 
      0 
    )
    
    mat_metadata <- cbind(
      time = time_vec,
      parabola_effect = parabola_indicator,
      vapply(seq(1, n_spiked), 
             function(k) {
               rep(rnorm(n = n_s), each = n_t)
             },
             rep(0.0, length = n_s * n_t))
    )
    
    colnames(mat_metadata) <- c("time", "parabola_effect", paste0("subject_feature_", seq(1, n_spiked)))
    rownames(mat_metadata) <- paste0("Subject_", rep(1:n_s, each = n_t), "_Time_", time_vec)
    
    # Set up the association  rules for SparseDOSSA 2
    metadata_spike_time <- data.frame(
      feature_spiked = feature_subset,
      effect_size = 0.05, # Adjust the effect size
      metadata_datum = 1 # the 'time' column of mat_metadata
    )
    
    metadata_spike_parabola <- data.frame(
      feature_spiked = feature_subset[1:4], # The first 4 form the parabola in the treated group
      effect_size = effect_size,
      metadata_datum = 2 # the "parabola_effect" column of mat_metadata
    )
    
    metadata_spike_random <- data.frame(
      feature_spiked = feature_subset, #Random effects for the 8 taxa
      effect_size = 1,
      metadata_datum = 3:(n_spiked + 2)
    )
    
    
    
    df_metadata_spike <- rbind(metadata_spike_parabola, metadata_spike_time, metadata_spike_random) %>% 
      dplyr::mutate(associated_property = "abundance")
    
    # Run the simulation with SparseDOSSA 2
    set.seed(i)
    sim_SparseDOSSA2 <- 
      SparseDOSSA2::SparseDOSSA2(
        template = "Stool",
        new_features = FALSE, 
        n_sample = nrow(mat_metadata), 
        spike_metadata = df_metadata_spike,
        metadata_matrix = mat_metadata, 
        verbose = FALSE)
    
    simulated_df <- sim_SparseDOSSA2$simulated_data
    
    simulated_df_subset <- simulated_df[feature_subset, ]
    
    simulated_df_t <- as.data.frame(t(simulated_df_subset)) %>% 
      mutate(.before = 1, 
             ID = paste0("s_", rep(1:n_s, each = n_t)),
             Group = rep(subject_groups, each = n_t),
             Time = rep(1:n_t, times = n_s))
    
    # Rename the 8 taxon columns to Taxa1 through Taxa8
    colnames(simulated_df_t)[4:(3 + n_spiked)] <- paste0("Taxa", 1:n_spiked)
    
    
    if(grafico1==TRUE){
      
      df_long <- simulated_df_t %>%
        pivot_longer(cols = starts_with("Taxa"), 
                     names_to = "Taxon", 
                     values_to = "Abundance")
      
      lis_intz<-list()
      
      for (j in  c(1:n_spiked)) {
        tax=paste0("Taxa", j)
        df_tax <- df_long %>% filter(Taxon == tax)
        
        p <- ggplot(df_tax, aes(x = Time, y = Abundance, group = ID, color = Group)) +
          geom_line(alpha = 0.4) + 
          stat_summary(aes(group = Group), fun = mean, geom = "line", size = 1.2) + 
          stat_summary(aes(group = Group), fun = mean, geom = "point", size = 2) +
          theme_minimal() +
          labs(title =  tax,
               x = "Time",
               y = "Counts",
               color = "Group") +
          scale_color_manual(values = c("control" = "#2b5c8f", "treat" = "#d95f02"))
        
        lis_intz[[j]]<- p
        
      }
      
      lista_graficos_prima[[i]]<-lis_intz
    }
    
    
    
    simulated_df_t2=simulated_df_t[,c(4:11)]+1
    
    if (any(sapply(simulated_df_t2 , function(x) is.numeric(x) && any(x == 0)))) {
      stop("There is a zero in the dataset.")
    }
    
    
    simulated_df_t=cbind(simulated_df_t[,c(1:3)], simulated_df_t2)
    
    Datasets_I_prima[[i]]=simulated_df_t 
  }
  
  save(Datasets_I_prima, file="Datasets_I_prima.RData")
  
  Chunk1=sessionInfo()
  save(Chunk1, file="Chunk1.RData")
}else{
  load("Datasets_I_prima.RData")
}





#---SplinectomeR vs MetaLonDA.---


#Defining functions

summarize_transitions <- function(pval_df, alpha = 0.05) {
  # Summarizes a time-wise p-value profile into contiguous intervals of
  # significance / non-significance.
  
  pval_df <- pval_df[order(pval_df$time), ]
  is_sig <- pval_df$p_value < alpha
  
  
  runs <- rle(is_sig)
  end_idx <- cumsum(runs$lengths)
  start_idx <- c(1,  end_idx[-length(end_idx)] + 1)
  
  data.frame(
    Significativo = runs$values,
    Tiempo_Inicio = pval_df$time[start_idx],
    Tiempo_Fin = pval_df$time[end_idx]
  )
}


calcular_metricas <- function(vector_real, vector_obtenido) {#To obtain sensitivity and specificity
  real <- as.numeric(vector_real)
  obtenido <- as.numeric(vector_obtenido)
  
  stopifnot(length(real) == length(obtenido))
  
  TP <- sum(real == 1 & obtenido == 1) 
  FN <- sum(real == 1 & obtenido == 0) 
  TN <- sum(real == 0 & obtenido == 0) 
  FP <- sum(real == 0 & obtenido == 1) 
  
  sensibilidad <- if ((TP + FN) > 0) TP / (TP + FN) else NA
  especificidad <- if ((TN + FP) > 0) TN / (TN + FP) else NA
  
  return(list(
    Sensitivity = sensibilidad,
    Specificity = especificidad
  ))
}


ComparSpliMeta<-function(mat_bact,meta_df, infoex, vectR){
  
  
  #Preparing the dataset to SplinectomeR
  bact_df0 <- as.data.frame(mat_bact)
  
  
  bact_t <- as.data.frame(t(bact_df0))
  bact_t$Indetify=colnames(bact_df0)
  
  final_dataset <- merge(meta_df, bact_t, by = "Indetify")
  
  
  bug_cols <- grep("^Taxa", names(final_dataset))
  final_dataset[, bug_cols] <- final_dataset[, bug_cols] / rowSums(final_dataset[, bug_cols])
  
  
  final_dataset_long <- tidyr::pivot_longer(final_dataset,
                                            cols = tidyr::starts_with("Taxa"),
                                            names_to = "Feature",
                                            values_to = "relative"
  )
  final_dataset_long$Indetify <- paste0(final_dataset_long$Indetify , final_dataset_long$Feature)
  
  
  allTaxa=unique(final_dataset_long$Feature)
  Bug<-list()
  
  for (i in 1:length(allTaxa)){
    Bug[[i]] <- as.data.frame(dplyr::filter(final_dataset_long, Feature == allTaxa[i]) )  
  }
  
  
  #sliding_spliner
  TiempoCompu=system.time({
    
    set.seed(123)
    results_list2 <- purrr::map(Bug, function(df) {
      splinectomeR::sliding_spliner(
        data = df, 
        xvar = 'time', 
        yvar = 'relative', 
        category = 'group', 
        cases = 'ID',
        ints=infoex$num_timepoints
      )
      
    })
    
  })
  
  
  #Adjusting pvalues 
  results_list3 <- lapply(results_list2, function(x) {
    x_new <- x
    x_new$pval_table$p_value <- p.adjust(x_new$pval_table$p_value, method = "BH")
    return(x_new)
  })
  
  
  results_list2=results_list3
  
  #Extracting results (SplinectomeR)
  
  results_list2_extrResults <- purrr::map(results_list2, function(df) {
    summarize_transitions(df$pval_table)})
  names(results_list2_extrResults)<-allTaxa
  
  
  
  
  
  #Sensitivity, Specificity (SplinectomeR)
  vectors_taxa <- purrr::map(results_list2_extrResults, function(df) {
    vec <- rep(0, infoex[2])
    
    for(i in seq_len(nrow(df))) {
      inicio <- df$Tiempo_Inicio[i]
      fin <- df$Tiempo_Fin[i]
      valor <- if(df$Significativo[i]) 1 else 0
      vec[inicio:fin] <- valor
    }
    
    return(vec)
  })
  
  vectorObtainedS=c(vectors_taxa$Taxa1, vectors_taxa$Taxa2, vectors_taxa$Taxa3,
                    vectors_taxa$Taxa4,vectors_taxa$Taxa5,vectors_taxa$Taxa6,
                    vectors_taxa$Taxa7,vectors_taxa$Taxa8)
  
  
  
  
  ResultS=calcular_metricas(vectR, vectorObtainedS)
  ResultsFinal= c(ResultS$Sensitivity, ResultS$Specificity,   TiempoCompu[1], TiempoCompu[2], TiempoCompu[3])
  names(ResultsFinal)<-c("Sensitivity", "Specificity","Timeuser" , "Timesys", "Timeelapsed")
  
  
  
  
  
  
  #Preparing the dataset to MetaLonDA
  bact_df00 <- as.data.frame(mat_bact)
  metalonda_test_data2=matrix(
    unlist(lapply(bact_df00, function(x) as.numeric(as.character(x)))),
    nrow = nrow(bact_df00),
    dimnames = dimnames(bact_df00)
  )
  n.group = 2
  n.sample = as.numeric(infoex[1])
  n.timepoints = as.numeric(infoex[2])
  meta_ord <- meta_df[match(colnames(mat_bact), meta_df$Indetify), ]
  Time <- meta_ord$time; 
  Group <- factor(meta_ord$group); 
  ID <- factor(meta_ord$ID)
  
  
  TiempoCompu2=system.time({
    output.metalonda.all = 
      MetaLonDA::metalondaAll(Count = metalonda_test_data2, Time = Time, Group = Group,
                              ID = ID, fit.method = "nbinomial", num.intervals = "none", 
                              parall = FALSE, pvalue.threshold = 0.05, adjust.method = "BH", time.unit = "hours", 
                              norm.method = "median_ratio", prefix = "Test_metalondaALL", ylabel = "Read Counts",
                              col = c("black", "green"))
  })
  
  unlink("Test_metalondaALL", recursive = TRUE)
  
  #Extracting Results (MetaLonDA)
  df=output.metalonda.all$output.summary 
  
  
  
  
  max_pos=as.numeric(infoex[2])
  
  
  VectorMetaLonDA <- unlist(lapply(rownames(mat_bact), function(tx) {
    vec <- rep(0, max_pos); sub <- df[df$feature == tx, ]
    for (r in seq_len(nrow(sub))) vec[sub$start[r]:sub$end[r]] <- 1
    vec }))
  
  
  
  
  ResultS2=calcular_metricas(vectR, VectorMetaLonDA)
  ResultsFinal2= c(ResultS2$Sensitivity, ResultS2$Specificity,   TiempoCompu2[1], TiempoCompu2[2], TiempoCompu2[3])
  names(ResultsFinal2)<-c("Sensitivity", "Specificity","Timeuser" , "Timesys", "Timeelapsed")
  
  
  
  #Output of the function
  
  RResultFinal=rbind(c(rep("splinectomeR", 5), rep("MetaLonDA",5)),
                     c("Sensitivity", "Specificity","Timeuser" , "Timesys", "Timeelapsed","Sensitivity", "Specificity","Timeuser" , "Timesys", "Timeelapsed"),
                     c(ResultsFinal, ResultsFinal2))
  
  return(RResultFinal)
  
  
  
  
  
}



#---parafac4microbiome vs tempted---



ComparParafacTempted<-function(mat_bact,meta_df, infoex, vectR){
  
  
  bact_df0 <- as.data.frame(mat_bact)
  
  
  bact_t <- as.data.frame(t(bact_df0))
  bact_t$Indetify=colnames(bact_df0)
  
  final_dataset <- merge(meta_df, bact_t, by = "Indetify")
  
  
  final_dataset_long <- tidyr::pivot_longer(final_dataset,
                                            cols = tidyr::starts_with("Taxa"),
                                            names_to = "Feature",
                                            values_to = "count"
  )
  final_dataset_long$ Indetify  <- paste0(final_dataset_long$Indetify , final_dataset_long$Feature)
  
  final_dataset_long$Subject  <- paste0(final_dataset_long$ID , final_dataset_long$group)
  
  
  data <-  unclass(xtabs(count ~ Subject  + Feature+ time, data = final_dataset_long))
  data=data-1 #We substract 1 because processDataCube adds 1. 
  mode_molde1=tibble::tibble(Subject = c(1:(as.numeric(infoex)[1]*2)), group = sub("^[0-9]+", "", rownames(data))) 
  
  
  tax=cbind(colnames(data),colnames(data),colnames(data),colnames(data),colnames(data))
  colnames(tax) <- c("Kingdom", "Phylum", "Class", "Order", "Family")
  mode_mode2=data.frame(tax)
  rownames(mode_mode2)=colnames(data)
  
  mode_mode3=tibble::tibble(time=c(1:as.numeric(infoex[2])))
  
  
  DataPara = list(data, mode_molde1, mode_mode2, mode_mode3)
  names(DataPara) = c("data", "mode1", "mode2", "mode3")
  
  #PARAFAC4MICROBIOME
  TiempoCompu=system.time({
    #sparsityThreshold = 1 because there are no zeros in the dataset.
    processedPara = parafac4microbiome::processDataCube(DataPara, sparsityThreshold = 1, 
                                                        considerGroups = TRUE, groupVariable = "group", CLR = TRUE,
                                                        centerMode = 1, scaleMode = 2)
    
    minNumComponents=1 #default options
    maxNumComponents=5 #default options
    
    qualityAssessment = parafac4microbiome::assessModelQuality(processedPara$data,minNumComponents, maxNumComponents)
    
    
    colourCols = c("group", "Family", "")
    legendTitles = c("group", "Family", "")
    xLabels = c("Subject index", "Bacteria index", "Time index")
    legendColNums = c(2, 5, 0)
    arrangeModes = c(TRUE, TRUE, FALSE)
    
    
    qualityStability =parafac4microbiome::assessModelStability(dataset =processedPara, minNumComponents, maxNumComponents,  considerGroups = TRUE,
                                                               groupVariable = "group", colourCols =colourCols, legendTitles =legendTitles, xLabels =xLabels, legendColNums =legendColNums, arrangeModes =arrangeModes)
    
  })
  
  concordia=apply(qualityAssessment$metrics$CORCONDIA, 2, mean)
  var=apply(qualityAssessment$metrics$varExp, 2, mean)
  fms=apply(qualityStability$FMS,2,mean)
  
  
  TakeAccount <- which(concordia >= 60)  #Concordia >= 60
  
  cand <- TakeAccount[var[TakeAccount] == max(var[TakeAccount])] #From the ones with concordia >= 60, the ones with highest variance
  
  numComp <- cand[which.max(fms[cand])] #If there is a tie, the one with the highest stability (FMS)
  
  
  
  
  
  
  numComponents = as.numeric(numComp)
  modelChoice = which(qualityAssessment$metrics$varExp[,numComponents] == max(qualityAssessment$metrics$varExp[,numComponents]))
  finalModel = qualityAssessment$models[[numComponents]][[modelChoice]]
  
  
  
  num_pc <- dim(finalModel$Fac[[3]])[2]
  
  
  
  
  Resta <- abs(diff(finalModel$Fac[[3]]))
  
  
  nochange=c(1:(as.numeric(infoex[3])-1), (as.numeric(infoex[3])*2+1):(as.numeric(infoex[2])-1))
  
  
  mu <- apply(Resta[nochange, ,drop = FALSE], 2, mean)
  sd0 <- apply(Resta[nochange, ,drop = FALSE], 2, sd)
  
  umbralA <- mu + sd0
  umbralB <- mu + 2 * sd0
  
  score_A=rep(0, num_pc)
  score_B=rep(0, num_pc)
  
  metrics_A<-list()
  metrics_B<-list()
  
  for (i in 1:num_pc) {
    
    pc_umbralA <- ifelse(Resta[, i] >= umbralA[i], 1, 0)
    pc_umbralB <- ifelse(Resta[, i] >= umbralB[i], 1, 0)
    
    
    metrics_A[[i]] <- calcular_metricas(vectR, c(0, pc_umbralA))
    metrics_B[[i]] <- calcular_metricas(vectR, c(0, pc_umbralB))
    
    
    score_A[i] <- (metrics_A[[i]]$Sensitivity + metrics_A[[i]]$Specificity) / 2
    score_B[i] <- (metrics_B[[i]]$Sensitivity + metrics_B[[i]]$Specificity) / 2
  }
  
  
  restutParaA <- metrics_A[[which.max(score_A)]]
  restutParaB <- metrics_B[[which.max(score_B)]]
  
  
  
  
  Finall=c( restutParaA$Sensitivity, restutParaA$Specificity, restutParaB$Sensitivity, restutParaB$Specificity, TiempoCompu[1], TiempoCompu[2], TiempoCompu[3])
  names(Finall)<-c("Parafac_Sensitivity_A", "Parafac_Specificity_A", "Parafac_Sensitivity_B", "Parafac_Specificity_B", "Timeuser" , "Timesys", "Timeelapsed")
  
  
  
  #TEMPTED
  
  count_table=final_dataset[, c("Taxa1", "Taxa2", "Taxa3", "Taxa4", "Taxa5", "Taxa6", "Taxa7", "Taxa8")]
  final_dataset$IDwell=paste0(final_dataset$ID, final_dataset$group)
  meta_table=final_dataset[,c("IDwell", "group", "time")]
  
  TiempoCompu2=system.time({
    
    
    datlist <- tempted::format_tempted(count_table,
                                       meta_table$time,
                                       meta_table$IDwell,
                                       threshold=1,
                                       pseudo=0,
                                       transform="clr")
    
    mean_svd <- tempted::svd_centralize(datlist, 1)
    
    res_count <- tempted::tempted(mean_svd$datlist,
                                  r=numComponents,
                                  smooth=1e-6,
                                  interval=NULL,
                                  resolution=as.numeric(infoex[2]),
                                  epsilon=1e-4)
    
  })
  
  
  
  
  num_pc <- dim(res_count$Phi_hat)[2]
  
  
  
  
  Resta <- abs(diff(res_count$Phi_hat))
  
  nochange=c(1:(as.numeric(infoex[3])-1), (as.numeric(infoex[3])*2+1):(as.numeric(infoex[2])-1))
  
  
  mu <- apply(Resta[nochange, , drop = FALSE], 2, mean)
  sd1 <- apply(Resta[nochange, , drop = FALSE], 2, sd)
  
  
  umbralA <- mu + sd1
  umbralB <- mu + 2 * sd1
  
  score_A=rep(0, num_pc)
  score_B=rep(0, num_pc)
  
  metrics_A<-list()
  metrics_B<-list()
  
  for (i in 1:num_pc) {
    
    pc_umbralA <- ifelse(Resta[, i] >= umbralA[i], 1, 0)
    pc_umbralB <- ifelse(Resta[, i] >= umbralB[i], 1, 0)
    
    
    metrics_A[[i]] <- calcular_metricas(vectR, c(0, pc_umbralA))
    metrics_B[[i]] <- calcular_metricas(vectR, c(0, pc_umbralB))
    
    
    score_A[i] <- (metrics_A[[i]]$Sensitivity + metrics_A[[i]]$Specificity) / 2
    score_B[i] <- (metrics_B[[i]]$Sensitivity + metrics_B[[i]]$Specificity) / 2
  }
  
  
  restutParaA2 <- metrics_A[[which.max(score_A)]]
  restutParaB2 <- metrics_B[[which.max(score_B)]]
  
  
  
  
  
  Finall2=c( restutParaA2$Sensitivity, restutParaA2$Specificity, restutParaB2$Sensitivity, restutParaB2$Specificity, TiempoCompu2[1], TiempoCompu2[2], TiempoCompu2[3])
  names(Finall2)<-c("Tempted_Sensitivity_A", "Tempted_Specificity_A", "Tempted_Sensitivity_B", "Tempted_Specificity_B", "Timeuser" , "Timesys", "Timeelapsed") 
  
  
  returnRerult=c(Finall,Finall2)
  
  return(returnRerult)
}



#---Extracting results Dataset I---


#Executing the functions to all datasets 
if (!file.exists("SplinecMeta.RData")) {
  resultados_totales <- lapply(seq_along(Datasets_I), function(i) {
    mat_bact <- Datasets_I[[i]][[1]]
    meta_df  <- as.data.frame(Datasets_I[[i]][[2]])
    infoex   <- as.data.frame(Datasets_I[[i]][[3]])
    vectR    <-c(rep(VectorReal[[i]], 4), rep(0, 4 * length(VectorReal[[i]])))
    res <- ComparSpliMeta(mat_bact, meta_df, infoex, vectR)
    return(res)
  })
  
  
  SplinecMeta <- do.call(rbind, lapply(resultados_totales, function(x) as.numeric(x[3, ])))
  colnames(SplinecMeta) <- paste(resultados_totales[[1]][1, ], resultados_totales[[1]][2, ], sep = "_")
  rownames(SplinecMeta) <- paste0("Rep_", seq_along(resultados_totales))
  SplinecMeta <- as.matrix(SplinecMeta)
  
  save(SplinecMeta, file="SplinecMeta.RData")
  Chunk2=sessionInfo()
  save(Chunk2, file="Chunk2.RData")
}else{
  load("SplinecMeta.RData")
}

TotalDat_DatasetIa=cbind(escenarios[,c(1:2)], SplinecMeta)
colnames(TotalDat_DatasetIa)<-c("Subjects per group", "time points", colnames(SplinecMeta))




#Executing the functions to all datasets
if (!file.exists("ParafacTempted.RData")) {
  resultados_totales <- lapply(seq_along(Datasets_I), function(i) {
    mat_bact <- Datasets_I[[i]][[1]]
    meta_df  <- as.data.frame(Datasets_I[[i]][[2]])
    infoex   <- as.data.frame(Datasets_I[[i]][[3]])
    vectR    <- VectorReal[[i]]
    res <- ComparParafacTempted(mat_bact, meta_df, infoex, vectR)
    return(res)
  })
  
  
  ParafacTempted <- do.call(rbind, resultados_totales)
  rownames(ParafacTempted) <- paste0("Rep_", seq_along(resultados_totales))
  ParafacTempted <- as.matrix(ParafacTempted)
  
  save(ParafacTempted, file="ParafacTempted.RData")
  
  Chunk3=sessionInfo()
  save(Chunk3, file="Chunk3.RData")
}else{
  load("ParafacTempted.RData")
}


TotalDat_DatasetI_b=cbind(escenarios[,c(1:2)], ParafacTempted)
colnames(TotalDat_DatasetI_b)<-c("Subjects per group", "time points", "Parafac_Sensitivity_A", "Parafac_Specificity_A" , "Parafac_Sensitivity_B", "Parafac_Specificity_B", "Parafac_Timeuser" ,            "Parafac_Timesys"   ,            "Parafac_Timeelapsed"   ,        "Tempted_Sensitivity_A", "Tempted_Specificity_A", "Tempted_Sensitivity_B","Tempted_Specificity_B", "Tempted_Timeuser",              "Tempted_Timesys",               "Tempted_Timeelapsed" ) 



TotalDataset_DatasetI=cbind(TotalDat_DatasetIa[,c(1:4,7:9,12)], TotalDat_DatasetI_b[,c(3:6, 9:13 ,16)])
TotalDataset_DatasetI



#---Extracting results Dataset I'---

#Executing the functions to all datasets 
if (!file.exists("SplinecMeta_prima.RData")) {
  resultados_totales <- lapply(seq_along(Datasets_I_prima), function(i) {
    dataset  <- Datasets_I_prima[[i]]
    mat_bact <- t(dataset[, grep("^Taxa", colnames(dataset))])
    meta_df  <- data.frame(
      ID        = as.numeric(sub("s_", "", dataset$ID)),  # "s_1" -> 1
      time      = dataset$Time,
      group     = dataset$Group,
      Sample_ID = rownames(dataset),
      Indetify  = rownames(dataset)
    )
    infoex   <- as.data.frame(Datasets_I[[i]][[3]])
    vectR    <-c(rep(VectorReal[[i]], 4), rep(0, 4 * length(VectorReal[[i]])))
    res <- ComparSpliMeta(mat_bact, meta_df, infoex, vectR)
    return(res)
  })
  
  
  SplinecMeta_prima <- do.call(rbind, lapply(resultados_totales, function(x) as.numeric(x[3, ])))
  colnames(SplinecMeta_prima) <- paste(resultados_totales[[1]][1, ], resultados_totales[[1]][2, ], sep = "_")
  rownames(SplinecMeta_prima) <- paste0("Rep_", seq_along(resultados_totales))
  SplinecMeta_prima <- as.matrix(SplinecMeta_prima)
  
  save(SplinecMeta_prima, file="SplinecMeta_prima.RData")
  
  Chunk4=sessionInfo()
  save(Chunk4, file="Chunk4.RData")
}else{
  load("SplinecMeta_prima.RData")
}

TotalDat_DatasetI_prima_a=cbind(escenarios[,c(1:2)], SplinecMeta_prima)
colnames(TotalDat_DatasetI_prima_a)<-c("Subjects per group", "time points", colnames(SplinecMeta_prima))




#Executing the functions to all datasets 
if (!file.exists("ParafacTempted_prima.RData")) {
  resultados_totales <- lapply(seq_along(Datasets_I_prima), function(i) {
    dataset  <- Datasets_I_prima[[i]]
    mat_bact <- t(dataset[, grep("^Taxa", colnames(dataset))])
    meta_df  <- data.frame(
      ID        = as.numeric(sub("s_", "", dataset$ID)),  # "s_1" -> 1
      time      = dataset$Time,
      group     = dataset$Group,
      Sample_ID = rownames(dataset),
      Indetify  = rownames(dataset)
    )
    infoex   <- as.data.frame(Datasets_I[[i]][[3]])
    vectR    <- VectorReal[[i]]
    res <- ComparParafacTempted(mat_bact, meta_df, infoex, vectR)
    return(res)
  })
  
  ParafacTempted_prima <- do.call(rbind, resultados_totales)
  rownames(ParafacTempted_prima) <- paste0("Rep_", seq_along(resultados_totales))
  ParafacTempted_prima <- as.matrix(ParafacTempted_prima)
  
  save(ParafacTempted_prima, file="ParafacTempted_prima.RData")
  
  Chunk5=sessionInfo()
  save(Chunk5, file="Chunk5.RData")
}else{
  load("ParafacTempted_prima.RData")
}


TotalDat_DatasetI_prima_b=cbind(escenarios[,c(1:2)], ParafacTempted_prima)
colnames(TotalDat_DatasetI_prima_b)<-c("Subjects per group", "time points", "Parafac_Sensitivity_A", "Parafac_Specificity_A" , "Parafac_Sensitivity_B", "Parafac_Specificity_B", "Parafac_Timeuser" ,            "Parafac_Timesys"   ,            "Parafac_Timeelapsed"   ,        "Tempted_Sensitivity_A", "Tempted_Specificity_A", "Tempted_Sensitivity_B","Tempted_Specificity_B", "Tempted_Timeuser",              "Tempted_Timesys",               "Tempted_Timeelapsed" ) 



TotalDataset_DatasetI_prima=cbind(TotalDat_DatasetI_prima_a[,c(1:4,7:9,12)], TotalDat_DatasetI_prima_b[,c(3:6, 9:13 ,16)])
TotalDataset_DatasetI_prima


#########################################################################
## Research question: taxa associated with covariates
#########################################################################

#---Simulating the dataset with microbiomeDASim.---




if (!file.exists("Datasets_II.RData")) {

 
Datasets_II<-list()
lista_graficosII<-list()
for (i in 1:dim(escenarios)[1]){
  


beta0 <- 20                 
beta1 <- escenarios[i, 3]      



set.seed(i)
Sim=microbiomeDASim::gen_norm_microbiome(features=8, diff_abun_features=4,n_control=escenarios[i,1], n_treat=escenarios[i,1], control_mean=50, sigma=2, num_timepoints=escenarios[i,2], t_interval=c(1, escenarios[i,2]), rho=0.9, corr_str="compound",func_form="M", beta=c(beta0,beta1), IP=round(seq(1, escenarios[i,2], length.out = 5)[c(2:4)]),missing_pct=0, missing_per_subject=0,miss_val=0)




metada=Sim$bug_feat


set.seed(123)
covar=sample(seq(0.1,5,0.1), size =  dim(metada)[1], replace = TRUE)



metada$covariate=covar
  
  
bact=round(Sim$Y,0)
rownames(bact)<-c("Taxa1","Taxa2","Taxa3","Taxa4","Taxa5","Taxa6","Taxa7","Taxa8")

if (any(sapply(bact, function(x) is.numeric(x) && any(x == 0)))) {
      stop("There is a zero in the dataset.")
}

  final.list<-list(bact, metada, escenarios[i,])
   
Datasets_II[[i]]<- final.list




if(grafico==TRUE){
    
  
  bact_df <- as.data.frame(t(bact))
  bact_df$Identify <- rownames(bact_df)
  
  metadata=metada
  metadata <- as.data.frame(metadata)
  metadata$Identify<-rownames(metadata)
  
  datos_grafico <- bact_df %>%
    left_join(
      metadata %>%
        select(Identify, ID, time, group, covariate),
      by = "Identify"
    )
  

  datos_largo <- datos_grafico %>%
  pivot_longer(
    cols = starts_with("Taxa"),       
    names_to = "Feature",             
    values_to = "Abundancia"          
  )
  
  
  lista_graficosII[[i]] <- datos_largo %>%
    split(.$Feature) %>%
    purrr::imap(function(datos_feature, nombre_feature) {
      
      ggplot(
        datos_feature,
        aes(
          x = time,
          y = Abundancia,
          color = group
        )
      ) +
        geom_line(
          aes(
            group = interaction(group, ID)
          ),
          alpha = 0.3,
          linewidth = 0.5
        ) +
        
        geom_point(
          alpha = 0.6,
          size = 1.5
        ) +
        labs(
          title = paste( nombre_feature),
          x = "Time",
          y = "Abundance",
          color = "Group"
        ) +
        
        theme_minimal(base_size = 12) +
        
        theme(
          plot.title = element_text(
            face = "bold",
            size = 14
          ),
          legend.position = "right",
          panel.grid.minor = element_blank()
        )
    })

}

}

save(Datasets_II, file="Datasets_II.RData")

Chunk6=sessionInfo()
save(Chunk6, file="Chunk6.RData")
}else{
  load("Datasets_II.RData")
}



#---Simulating the dataset with SparseDOSSA2.---


if (!file.exists("Datasets_II_prima.RData")) {

  
  
Datasets_II_prima<-list()
lista_graficos_prima<-list()
for (i in 1:dim(escenarios)[1]){
  

#Longitudinal and experimental design parameters
n_t <- escenarios[i,2] # 15 time points in each subject
n_s <- escenarios[i,1]*2 # 20 subjects (10 control, 10 treat)
n_spiked <- 8#number of taxa
effect_size = 10 # Effect size


#Create an initial SparseDOSSA2 object to extract the ACTUAL microbe NAMES from the template
set.seed(101)
random_sim <- SparseDOSSA2(template = "Stool", new_features = FALSE)
random_sim_df <- random_sim$simulated_data
prevalencee <-rowSums(random_sim_df == 0) #Number of zeros per row
feature_subset <- names(sort(prevalencee))[1:n_spiked] #The 8 bacteria with the fewest zeros




subject_groups <- rep(c("control", "treat"), each = n_s / 2)


  time_vec <- rep(1:n_t, times = n_s)
  group_vec <- rep(subject_groups, each = n_t)
  group_numeric <- ifelse(group_vec == "treat", 1, 0)
  

  
  beta0 <- 20                 
  beta1 <- escenarios[i, 3]   
  IP=round(seq(1, escenarios[i,2], length.out = 5)[c(2:4)])
  timepoints=c(1:escenarios[i,2])
  
  
  beta=c(beta0, beta1)
  #modified from Extracted from microbiomeDASim ( https://github.com/williazo/microbiomeDASim?tab=readme-ov-file )
   mu_IP1 <- as.numeric(t(beta) %*% c(0, IP[1]))
        beta_2 <- (0 - mu_IP1)/(IP[2] - IP[1])
        beta_3 <- (mu_IP1 - 0)/(IP[3] - IP[2])
        beta_4 <- (0 - mu_IP1)/(max(timepoints) - IP[3])
        beta <- c(beta, mu_IP1, beta_2, beta_3, beta_4)
        
    #Extracted from microbiomeDASim ( https://github.com/williazo/microbiomeDASim?tab=readme-ov-file )
    design_mat <- cbind(rep(1, length(timepoints)),
                            I(timepoints < IP[1]) * timepoints,
                            I(timepoints >= IP[1]
                                & timepoints < IP[2]) |
                                I(timepoints >= IP[3]),
                            I(timepoints >= IP[1]
                                & timepoints < IP[2]) * (timepoints - IP[1]),
                            I(timepoints >= IP[2]
                                & timepoints < IP[3]) * (timepoints - IP[2]),
                            I(timepoints >= IP[3]) * (timepoints - IP[3]))
    
    #Extracted from microbiomeDASim ( https://github.com/williazo/microbiomeDASim?tab=readme-ov-file )
    mu=design_mat %*% beta
    
   mu_norm <- (mu - min(mu)) / (max(mu) - min(mu))
    mu_long <- rep(mu_norm, times = n_s)
    
     parabola_indicator <- ifelse(
   group_numeric == 1,
    mu_long, 
    0        
  )
     
  

  mat_metadata <- cbind(
    time = time_vec,
    parabola_effect = parabola_indicator,
    vapply(seq(1, n_spiked), 
           function(k) {
             rep(rnorm(n = n_s), each = n_t)
           },
           rep(0.0, length = n_s * n_t))
  )
  
  colnames(mat_metadata) <- c("time", "parabola_effect", paste0("subject_feature_", seq(1, n_spiked)))
  rownames(mat_metadata) <- paste0("Subject_", rep(1:n_s, each = n_t), "_Time_", time_vec)
  
  # 2. Set up the association  rules for SparseDOSSA 2
    metadata_spike_time <- data.frame(
      feature_spiked = feature_subset,
      effect_size = 0.05, # Adjust the effect size
      metadata_datum = 1 # the 'time' column of mat_metadata
    )

  metadata_spike_parabola <- data.frame(
    feature_spiked = feature_subset[1:4], # he first 4 form the parabola in the treated group
    effect_size = effect_size,
    metadata_datum = 2 
  )
  
  metadata_spike_random <- data.frame(
    feature_spiked = feature_subset, # Random effects for the 8 taxa
    effect_size = 0.5,
    metadata_datum = 3:(n_spiked + 2)
  )
  
  
  df_metadata_spike <- rbind(metadata_spike_parabola, metadata_spike_time, metadata_spike_random) %>% 
  dplyr::mutate(associated_property = "abundance")
  
  # Run the simulation with SparseDOSSA 2
   set.seed(i)
  sim_SparseDOSSA2 <- 
    SparseDOSSA2::SparseDOSSA2(
      template = "Stool",
      new_features = FALSE, 
      n_sample = nrow(mat_metadata), 
      spike_metadata = df_metadata_spike,
      metadata_matrix = mat_metadata, 
      verbose = FALSE)
  
  simulated_df <- sim_SparseDOSSA2$simulated_data

  simulated_df_subset <- simulated_df[feature_subset, ]
  
  simulated_df_t <- as.data.frame(t(simulated_df_subset)) %>% 
    mutate(.before = 1, 
           ID = paste0("s_", rep(1:n_s, each = n_t)),
           Group = rep(subject_groups, each = n_t),
           Time = rep(1:n_t, times = n_s))
  
  # Rename the 8 taxon columns to Taxa1 through Taxa8
  colnames(simulated_df_t)[4:(3 + n_spiked)] <- paste0("Taxa", 1:n_spiked)
  

if(grafico1==TRUE){
  
  df_long <- simulated_df_t %>%
    pivot_longer(cols = starts_with("Taxa"), 
                 names_to = "Taxon", 
                 values_to = "Abundance")
  
  lis_intz<-list()
  
  for (j in  c(1:n_spiked)) {
    tax=paste0("Taxa", j)
    df_tax <- df_long %>% filter(Taxon == tax)
    
    p <- ggplot(df_tax, aes(x = Time, y = Abundance, group = ID, color = Group)) +
      geom_line(alpha = 0.4) + 
      stat_summary(aes(group = Group), fun = mean, geom = "line", size = 1.2) + 
      stat_summary(aes(group = Group), fun = mean, geom = "point", size = 2) +
      theme_minimal() +
      labs(title =  tax,
           x = "Time",
           y = "Counts",
           color = "Group") +
      scale_color_manual(values = c("control" = "#2b5c8f", "treat" = "#d95f02"))
   
    lis_intz[[j]]<- p
   
  }
  
  lista_graficos_prima[[i]]<-lis_intz
}


  simulated_df_t2=simulated_df_t[,c(4:11)]+1
  
  if (any(sapply(simulated_df_t2 , function(x) is.numeric(x) && any(x == 0)))) {
      stop("There is a zero in the dataset.")
}
  
  
  set.seed(123)
 covar=sample(seq(0.1,5,0.1), size =  dim(simulated_df_t)[1], replace = TRUE)
 
  simulated_df_t=cbind(simulated_df_t[,c(1:3)], covariate=covar, simulated_df_t2)
  
  Datasets_II_prima[[i]]=simulated_df_t 
  
}

save(Datasets_II_prima, file="Datasets_II_prima.RData")

Chunk7=sessionInfo()
save(Chunk7, file="Chunk7.RData")
}else{
  load("Datasets_II_prima.RData")
}





#---LongDat vs NBZIMM---


LongDatNBZIMM<-function(mat_bact,meta_df, infoex, vectR  ){
  
  #Preparing the data to LongDat
  bact_df <- as.data.frame(t(mat_bact))
  bact_df$Sample_ID <- rownames(bact_df)
  
  master=meta_df %>%
    dplyr::mutate(group01 = as.numeric(group %in% c("Treatment", "treat"))) %>%
    dplyr::select(Sample_ID, Individual = ID, time, group = group01, covariate) %>%
    dplyr::inner_join(bact_df, by = "Sample_ID") %>%
    dplyr::select(-Sample_ID) %>%
    as.data.frame()
  
  

 #LonDat
   TiempoCompu1=system.time({
  set.seed(123)
  test_group   <- LongDat::longdat_disc(
    input        = master,
    data_type    = "count",
    test_var     = "group",
    variable_col = min(grep("^Taxa", names(master))),
    fac_var      = which(names(master) %in% c("Individual", "time", "group")),
    adjustMethod = "BH",
    model_q      = 0.05,
    posthoc_q    = 0.05,
    theta_cutoff = Inf,
    nonzero_count_cutoff1 = 0,
    nonzero_count_cutoff2 = 0)

 set.seed(123)
test_age <- LongDat::longdat_cont(
   input        = master,
    data_type    = "count",
    test_var     = "covariate",
    variable_col = min(grep("^Taxa", names(master))),
    fac_var      = which(names(master) %in% c("Individual", "time", "group")),
    adjustMethod = "BH",
    model_q      = 0.05,
    posthoc_q    = 0.05,
    theta_cutoff = Inf,
    nonzero_count_cutoff1 = 0,
    nonzero_count_cutoff2 = 0)

})
  
 
   
   taxa <- rownames(mat_bact)
LongDatRes <- c(as.numeric(grepl("^OK", test_group$Result_table$Signal[match(taxa, test_group$Result_table$Feature)])),
                as.numeric(grepl("^OK", test_age$Result_table$Signal[match(taxa, test_age$Result_table$Feature)])))



ResFinalLonDat=calcular_metricas(vectR,LongDatRes)

RESSFINlondat=c(ResFinalLonDat$Sensitivity, ResFinalLonDat$Specificity, TiempoCompu1[1], TiempoCompu1[2], TiempoCompu1[3])
names(RESSFINlondat)<-c("LongDat_Sensitivity", "LongDat_Specificity", "LongDat_Timeuser" , "LongDat_Timesys", "LongDat_Timeelapsed") 


#NBZIMM

otu = master[,c("Taxa1","Taxa2","Taxa3","Taxa4","Taxa5","Taxa6","Taxa7","Taxa8")] 
sam =  master
sam$Total.Read.Counts=apply(otu,1,sum)

       

TiempoCompu2=system.time({
  set.seed(123)
f2 = NBZIMM::mms(y = otu, fixed = ~  group + covariate + time + offset(log(Total.Read.Counts)), 
        random = ~ 1 | Individual, data = sam,
        min.p = 0, method = "nb")

})





pvaluesTreatment=c(summary(f2$fit$Taxa1)$tTable[2,5],  
                   summary(f2$fit$Taxa2)$tTable[2,5],
                   summary(f2$fit$Taxa3)$tTable[2,5],
                   summary(f2$fit$Taxa4)$tTable[2,5],
                   summary(f2$fit$Taxa5)$tTable[2,5],
                   summary(f2$fit$Taxa6)$tTable[2,5],
                   summary(f2$fit$Taxa7)$tTable[2,5],
                   summary(f2$fit$Taxa8)$tTable[2,5])

pvaluesAge=c(summary(f2$fit$Taxa1)$tTable[3,5],  
                   summary(f2$fit$Taxa2)$tTable[3,5],
                   summary(f2$fit$Taxa3)$tTable[3,5],
                   summary(f2$fit$Taxa4)$tTable[3,5],
                   summary(f2$fit$Taxa5)$tTable[3,5],
                   summary(f2$fit$Taxa6)$tTable[3,5],
                   summary(f2$fit$Taxa7)$tTable[3,5],
                   summary(f2$fit$Taxa8)$tTable[3,5])


BHpvaluesTreatment=p.adjust(pvaluesTreatment, method = "BH")

BHpvaluesAge=p.adjust(pvaluesAge, method = "BH")


matrix<-c(ifelse(BHpvaluesTreatment<0.05,1,0),ifelse(BHpvaluesAge<0.05,1,0))


ResZIMB=calcular_metricas(vectR,matrix)


RESSFINZIM=c(ResZIMB$Sensitivity, ResZIMB$Specificity, TiempoCompu2[1], TiempoCompu2[2], TiempoCompu2[3])
names(RESSFINZIM)<-c("NBZIMM_Sensitivity", "NBZIMM_Specificity", "NBZIMM_Timeuser" , "NBZIMM_Timesys", "NBZIMM_Timeelapsed") 


#return

fin=c(RESSFINlondat,RESSFINZIM)
return(fin)
}







#---Extracting results for Dataset II.---


vectR    <- c(1,1,1,1,0,0,0,0,
              0,0,0,0,0,0,0,0)

#Executing the functions to all datasets 
if (!file.exists("LongDatNBZIMM.RData")) {
resultados_totales <- lapply(seq_along(Datasets_II), function(i) {
  mat_bact <- Datasets_II[[i]][[1]]
  meta_df  <- as.data.frame(Datasets_II[[i]][[2]])
  infoex   <- as.data.frame(Datasets_II[[i]][[3]])
  res <- LongDatNBZIMM(mat_bact, meta_df, infoex, vectR)
  return(res)
})


Compar_LongDatNBZIMM <- do.call(rbind, resultados_totales)
rownames(Compar_LongDatNBZIMM) <- paste0("Rep_", seq_along(resultados_totales))
Compar_LongDatNBZIMM <- as.matrix(Compar_LongDatNBZIMM)

save(Compar_LongDatNBZIMM, file="LongDatNBZIMM.RData")

Chunk8=sessionInfo()
save(Chunk8, file="Chunk8.RData")
}else{
  load("LongDatNBZIMM.RData")
}

FinalLonDat_taxa_covar_DatasetII=cbind( subjects=c(10,50,10,50,10,50),tp=c(15,15,30,30,45, 45),  Compar_LongDatNBZIMM[,c(1,2,5:7,10)])
FinalLonDat_taxa_covar_DatasetII



#---Extracting results for Dataset II'.---


#Executing the functions to all datasets 
if (!file.exists("LongDatNBZIMM_prima.RData")) {
  resultados_totales <- lapply(seq_along(Datasets_II_prima), function(i) {
    dataset  <- Datasets_II_prima[[i]]
    mat_bact <- t(dataset[, grep("^Taxa", colnames(dataset))])
    meta_df  <- data.frame(
      ID        = as.numeric(sub("s_", "", dataset$ID)),  # "s_1" -> 1
      time      = dataset$Time,
      group     = dataset$Group,
      Sample_ID = rownames(dataset),
      covariate = dataset$covariate
    )
    infoex   <- as.data.frame(Datasets_II[[i]][[3]])
    res <- LongDatNBZIMM(mat_bact, meta_df, infoex, vectR)
    return(res)
  })
  
  
  Compar_LongDatNBZIMM_prima <- do.call(rbind, resultados_totales)
  rownames(Compar_LongDatNBZIMM_prima) <- paste0("Rep_", seq_along(resultados_totales))
  Compar_LongDatNBZIMM_prima <- as.matrix(Compar_LongDatNBZIMM_prima)
  
  save(Compar_LongDatNBZIMM_prima, file="LongDatNBZIMM_prima.RData")
  
  Chunk9=sessionInfo()
  save(Chunk9, file="Chunk9.RData")
}else{
  load("LongDatNBZIMM_prima.RData")
}


FinalLonDat_taxa_covar_DatasetII_prima=cbind( subjects=c(10,50,10,50,10,50),tp=c(15,15,30,30,45, 45),  Compar_LongDatNBZIMM_prima[,c(1,2,5:7,10)])
FinalLonDat_taxa_covar_DatasetII_prima

#########################################################################
## Networks
#########################################################################


#---Simulation---


grafico3 <- FALSE



escenarios2<- data.frame(
  n_bact = c(8, 8, 8, 16, 16),       # Different number of taxa
  num_timepoints = c(15, 30, 45, 30, 45)       # Different numbers of time points
)


if (!file.exists("Datasets_III.RData")) {
  
  
  Datasets_III<-list()
  lista_graficos<-list()
  for (i in 1:dim(escenarios2)[1]){
    
    
    set.seed(i)
    Sim=microbiomeDASim::gen_norm_microbiome(features=escenarios2[i,1], diff_abun_features=0,n_control=1, n_treat=0, control_mean=50, sigma=2, num_timepoints=escenarios2[i,2], t_interval=c(1, escenarios2[i,2]), rho=0.9, corr_str="compound",func_form="linear", beta=c(0,0),missing_pct=0, missing_per_subject=0,miss_val=0)
    
    
    Sim$Y[2,]=Sim$Y[1,]+1  #bact 1 and 2 related
    Sim$Y[4,]=Sim$Y[3,]+1  #bact 3 and 4 related
    
    if(escenarios2[i,1]==16){
      Sim$Y[6,]=Sim$Y[5,]+1 #bact 5 and 6 related
      Sim$Y[8,]=Sim$Y[7,]+1 #bact 7 and 8 related
    }
    
    
    
    metada=Sim$bug_feat
    
    bact=round(Sim$Y,0)
    
    if(escenarios2[i,1]==8){
      rownames(bact)<-c("Taxa1","Taxa2","Taxa3","Taxa4","Taxa5","Taxa6","Taxa7","Taxa8")  
    }else{
      rownames(bact)<-c("Taxa1","Taxa2","Taxa3","Taxa4","Taxa5","Taxa6","Taxa7","Taxa8",                      "Taxa9","Taxa10","Taxa11","Taxa12","Taxa13","Taxa14","Taxa15","Taxa16")  
    }
    
    
    
    
    if (any(sapply(bact, function(x) is.numeric(x) && any(x == 0)))) {
      stop("There is a zero in the dataset.")
    }
    
    
    #Extracting real vector
    
    if(escenarios2[i,1]==8){
      matriz_binariaD <-rbind(c(0,1,0,0), c(1,0,0,0),c(0,0,0,1), c(0,0,1,0)) 
      matriz_binariaB=matrix(0,4,4)
    }else{
      matriz_binariaD <-rbind(c(0,1,0,0,0,0,0,0), c(1,0,0,0,0,0,0,0),c(0,0,0,1,0,0,0,0), c(0,0,1,0,0,0,0,0),c(0,0,0,0,0,1,0,0), c(0,0,0,0,1,0,0,0), c(0,0,0,0,0,0,0,1), c(0,0,0,0,0,0,1,0)) 
      matriz_binariaB=matrix(0,8,8)
    }
    
    matrizTotal=rbind(cbind(matriz_binariaD, matriz_binariaB),
                      cbind(matriz_binariaB, matriz_binariaB))
    
    VectReal2=as.vector(matrizTotal)
    n <- dim(matrizTotal)[1] 
    resultado <- paste0(rep(1:n, each = n), rep(1:n, times = n))
    names(VectReal2)<-resultado
    
    
    
    final.list<-list(bact, metada, escenarios2[i,], VectReal2)
    
    Datasets_III[[i]]<- final.list
    
    
    
    
    if(grafico==TRUE){
      
      
      bact_df <- as.data.frame(t(bact))
      bact_df$Identify <- rownames(bact_df)
      
      metadata=metada
      metadata <- as.data.frame(metadata)
      metadata$Identify<-rownames(metadata)
      
      datos_grafico <- bact_df %>%
        left_join(
          metadata %>%
            select(Identify, ID, time, group),
          by = "Identify"
        )
      
      
      datos_largo <- datos_grafico %>%
        pivot_longer(
          cols = starts_with("Taxa"),       
          names_to = "Feature",             
          values_to = "Abundancia"         
        )
      
      
      lista_graficosIII<-ggplot(datos_largo, aes(x = time, y = Abundancia, color = Feature, group = Feature)) +
        geom_line(linewidth = 1) +    
        geom_point(size = 2) +        
        theme_minimal() +            
        labs(
          x = "Tiempo",
          y = "Abundancia",
          color = "Taxa",
          title = "Evolución de la abundancia por Taxa"
        )
    }
    
    
  }
  
  save(Datasets_III, file="Datasets_III.RData")
  
  Chunk10=sessionInfo()
  save(Chunk10, file="Chunk10.RData")
}else{
  load("Datasets_III.RData")
}



#--- Simulation with SparseDOSSA2---




grafico1=FALSE

if (!file.exists("Datasets_III_prima.RData")) {
  
  
  
  Datasets_III_prima<-list()
  lista_graficos_prima<-list()
  for (i in 1:dim(escenarios2)[1]){
    
    
    #Longitudinal and experimental design parameters
    n_t <- escenarios2[i,2] # time points in each subject
    n_s <- 1 #subjects
    n_spiked <- escenarios2[i,1]#number of taxa
    effect_size = 10 # Effect size 
    
    
    # Create an initial SparseDOSSA2 object to extract the ACTUAL microbe NAMES from the template
    set.seed(i)
    random_sim <- SparseDOSSA2(template = "Stool", new_features = FALSE)
    random_sim_df <- random_sim$simulated_data
    prevalencee <-rowSums(random_sim_df == 0) #Number of zeros per row
    feature_subset <- names(sort(prevalencee))[1:n_spiked] #The bacteria with the fewest zeros
    
    
    subject_groups <- rep("control", each = n_s)
    
    
    time_vec <- rep(1:n_t, times = n_s)
    group_vec <- rep(subject_groups, each = n_t)
    group_numeric <- ifelse(group_vec == "treat", 1, 0)
    
    mat_metadata <- cbind(
      time = time_vec,
      vapply(seq(1, n_spiked), 
             function(k) {
               rep(rnorm(n = n_s), each = n_t)
             },
             rep(0.0, length = n_s * n_t))
    )
    
    colnames(mat_metadata) <- c("time", paste0("subject_feature_", seq(1, n_spiked)))
    rownames(mat_metadata) <- paste0("Subject_", rep(1:n_s, each = n_t), "_Time_", time_vec)
    
    #Set up the association  rules for SparseDOSSA 2
    metadata_spike_time <- data.frame(
      feature_spiked = feature_subset,
      effect_size = 0.05, #Adjust the effect size
      metadata_datum = 1 # the 'time' column of mat_metadata
    )
    
    
    metadata_spike_random <- data.frame(
      feature_spiked = feature_subset, #Random effects for the 8 taxa
      effect_size = 0.5,
      metadata_datum = 2:(n_spiked + 1)
    )
    
    
    df_metadata_spike <- rbind(metadata_spike_time, metadata_spike_random) %>% 
      dplyr::mutate(associated_property = "abundance")
    
    # Run the simulation with SparseDOSSA 2
    set.seed(i)
    sim_SparseDOSSA2 <- 
      SparseDOSSA2::SparseDOSSA2(
        template = "Stool",
        new_features = FALSE, 
        n_sample = nrow(mat_metadata), 
        spike_metadata = df_metadata_spike,
        metadata_matrix = mat_metadata, 
        verbose = FALSE)
    
    simulated_df <- sim_SparseDOSSA2$simulated_data
    
    simulated_df_subset <- simulated_df[feature_subset, ]
    
    simulated_df_t <- as.data.frame(t(simulated_df_subset)) %>% 
      mutate(.before = 1, 
             ID = paste0("s_", rep(1:n_s, each = n_t)),
             Group = rep(subject_groups, each = n_t),
             Time = rep(1:n_t, times = n_s))
    
    # Rename the 8 taxon columns to Taxa1 through Taxa8
    colnames(simulated_df_t)[4:(3 + n_spiked)] <- paste0("Taxa", 1:n_spiked)
    
    simulated_df_t[,"Taxa2"]= simulated_df_t[,"Taxa1"]+1  #bact 1 and 2 related
    simulated_df_t[,"Taxa4"]= simulated_df_t[,"Taxa3"]+1  #bact 3 and 4 related
    
    if(escenarios2[i,1]==16){
      simulated_df_t[,"Taxa6"]= simulated_df_t[,"Taxa5"]+1 #bact 5 and 6 related
      simulated_df_t[,"Taxa8"]= simulated_df_t[,"Taxa7"]+1 #bact 7 and 8 related
    }
    
    
    
    
    
    
    if(grafico1==TRUE){
      
      df_long <- simulated_df_t %>%
        pivot_longer(
          cols = starts_with("Taxa"),       
          names_to = "Taxon",               
          values_to = "Abundance"           
        )
      
      
      ppp<-ggplot(df_long, aes(x = Time, y = Abundance, color = Taxon, group = Taxon)) +
        geom_line(linewidth = 0.8) +        
        geom_point(size = 1.5) +            
        theme_minimal() +                   
        labs(
          title = "Abundancia de Taxones a lo largo del Tiempo",
          x = "Tiempo",
          y = "Abundancia",
          color = "Taxón"
        ) +
        theme(
          plot.title = element_text(face = "bold", size = 14),
          legend.position = "right"
        )
      
      lista_graficos_prima[[i]]<-ppp
    }
    
    
    simulated_df_t2=simulated_df_t[,c(4:dim(simulated_df_t)[2])]+1
    
    if (any(sapply(simulated_df_t2 , function(x) is.numeric(x) && any(x == 0)))) {
      stop("There is a zero in the dataset.")
    }
    
    simulated_df_t=cbind(simulated_df_t[,c(1:3)],
                         simulated_df_t2)
    #Extracting Real vector:
    n_total <- escenarios2[i, 1]
    indices <- seq(from = n_total - n_total / 2+1, to = n_total, by = 1)
    omega_sub <- sim_SparseDOSSA2$params$Omega[feature_subset, feature_subset]
    cov_sub <- solve(omega_sub)
    cor_sub <- cov2cor(cov_sub)
    
    diag(cor_sub ) <- 0 
    
    B_A=cor_sub[indices, c(1:(indices[1]-1))]
    B_B=cor_sub[ c(1:(indices[1]-1)), indices]
    B_C=cor_sub[indices, indices]
    
    #correlation patrix in parts
    matriz_binariaA <- ifelse(B_A>= 0.7, 1, 0)
    
    matriz_binariaB <- ifelse(B_B>= 0.7, 1, 0)
    matriz_binariaC <- ifelse(B_C>= 0.7, 1, 0)
    
    if(escenarios2[i,1]==8){
      matriz_binariaD <-rbind(c(0,1,0,0), c(1,0,0,0),c(0,0,0,1), c(0,0,1,0))  
    }else{
      matriz_binariaD <-rbind(c(0,1,0,0,0,0,0,0), c(1,0,0,0,0,0,0,0),c(0,0,0,1,0,0,0,0), c(0,0,1,0,0,0,0,0),c(0,0,0,0,0,1,0,0), c(0,0,0,0,1,0,0,0), c(0,0,0,0,0,0,0,1), c(0,0,0,0,0,0,1,0)) 
    }
    
    matrizTotal=rbind(cbind(matriz_binariaD, matriz_binariaB),
                      cbind(matriz_binariaA, matriz_binariaC))
    
    VectReal2=as.vector(matrizTotal)
    n <- dim(matrizTotal)[1] 
    resultado <- paste0(rep(1:n, each = n), rep(1:n, times = n))
    names(VectReal2)<-resultado
    
    
    
    Datasets_III_prima[[i]]<-list(simulated_df_t , VectReal2)
    
  }
  
  save(Datasets_III_prima, file="Datasets_III_prima.RData")
  
  Chunk11=sessionInfo()
  save(Chunk11, file="Chunk11.RData")
}else{
  load("Datasets_III_prima.RData")
}








#---MicrobTiSDA vs seqtime---




ComparMicrobTiSDASeqtime<-function(mat_bact, meta_df, vectR){
  
  taxa=rownames(mat_bact)
  n=length(taxa)
  
  if (length(vectR)!=n^2) {
    stop("The dataset has ", n, " taxa, but the real vector has ", length(vectR), " elements (", n^2, " were expected).")
  }
  
  vectorReal=as.numeric(vectR)
  
  
  #Preparing the dataset to MicrobTiSDA
  sim_data <- as.data.frame(mat_bact)
  sim_meta <- data.frame(
    row.names = meta_df$Sample_ID,
    time = meta_df$time,
    SubjectID = rep("Sujeto_1", ncol(mat_bact))
  )
  
  
  #MicrobTiSDA
  TiempoCompu1=system.time({
    
    set.seed(123)
    data_interact<-tryCatch({
      
      data_filt <- MicrobTiSDA::Data.filter(
        Data = sim_data,
        metadata = sim_meta,
        OTU_counts_filter_value = 0,
        OTU_filter_value = 0,
        Group_var = "SubjectID"
      )
      
      data_trans <- MicrobTiSDA::Data.trans(
        Data = data_filt,
        metadata = sim_meta,
        Group_var = "SubjectID"
      )
      
      MicrobTiSDA::Spec.interact(
        Data = data_trans,
        metadata = sim_meta,
        Group_var = "SubjectID",
        num_iterations = 100
      )
      
    }, error=function(e){
      warning("MicrobTiSDA: ", conditionMessage(e))
      NULL
    })
    
  })
  
  
  #Sensitivity, Specificity (MicrobTiSDA)
  if (is.null(data_interact)) {
    ResMicrob=list(Sensitivity=NA, Specificity=NA)
  }else{
    
    matrizMicrob=data_interact$results$Sujeto_1$final_interaction_matrix[taxa,taxa]
    binariaMicrob=ifelse(t(matrizMicrob)!=0, 1, 0) #We transpose it to have the same order as seqtime and the real matrix
    diag(binariaMicrob)<-0 #The relationship of a taxon with itself is considered zero.
    ResMicrob=calcular_metricas(vectorReal, as.vector(binariaMicrob))
  }
  
  RESSFINMicrob=c(ResMicrob$Sensitivity, ResMicrob$Specificity, TiempoCompu1[1], TiempoCompu1[2], TiempoCompu1[3])
  names(RESSFINMicrob)<-c("MicrobTiSDA_Sensitivity", "MicrobTiSDA_Specificity", "MicrobTiSDA_Timeuser" , "MicrobTiSDA_Timesys", "MicrobTiSDA_Timeelapsed")
  
  
  #seqtime
  
  
  
  TiempoCompu2=system.time({
    
    set.seed(123)
    Aest<-tryCatch({
      seqtime::limits(mat_bact, 2)$Aest
    }, error=function(e){
      warning("seqtime: ", conditionMessage(e))
      NULL
    })
    
  })
  
  
  #Sensitivity, Specificity (seqtime)
  if (is.null(Aest)) {
    ResSeqtime=list(Sensitivity=NA, Specificity=NA)
  }else{
    binariaSeqtime=ifelse(Aest!=0, 1, 0)
    diag(binariaSeqtime)<-0 #The relationship of a taxon with itself is considered zero.
    ResSeqtime=calcular_metricas(vectorReal, as.vector(binariaSeqtime))
  }
  
  RESSFINSeqtime=c(ResSeqtime$Sensitivity, ResSeqtime$Specificity, TiempoCompu2[1], TiempoCompu2[2], TiempoCompu2[3])
  names(RESSFINSeqtime)<-c("seqtime_Sensitivity", "seqtime_Specificity", "seqtime_Timeuser" , "seqtime_Timesys", "seqtime_Timeelapsed")
  
  
  #return
  
  fin=c(Taxa=n, TimePoints=ncol(mat_bact), RESSFINMicrob, RESSFINSeqtime)
  return(fin)
}




#---Extracting results for Dataset III.---


#Executing the functions to all datasets 
if (!file.exists("MicrobTiSDASeqtime.RData")) {
  resultados_totales <- lapply(seq_along(Datasets_III), function(i) {
    mat_bact <- Datasets_III[[i]][[1]]
    meta_df  <- as.data.frame(Datasets_III[[i]][[2]])
    vectR    <- Datasets_III[[i]][[4]]
    res <- ComparMicrobTiSDASeqtime(mat_bact, meta_df, vectR)
    return(res)
  })
  
  
  Compar_MicrobTiSDASeqtime <- do.call(rbind, resultados_totales)
  rownames(Compar_MicrobTiSDASeqtime) <- paste0("Rep_", seq_along(resultados_totales))
  Compar_MicrobTiSDASeqtime <- as.matrix(Compar_MicrobTiSDASeqtime)
  
  save(Compar_MicrobTiSDASeqtime, file="MicrobTiSDASeqtime.RData")
  
  Chunk12=sessionInfo()
  save(Chunk12, file="Chunk12.RData")
}else{
  load("MicrobTiSDASeqtime.RData")
}

TotDat_DatasetIII=Compar_MicrobTiSDASeqtime[,c(1:4,7:9,12)]
TotDat_DatasetIII



#---Extracting results for Dataset III'.---


#Executing the functions to all datasets 
if (!file.exists("MicrobTiSDASeqtime_prima.RData")) {
resultados_totales <- lapply(seq_along(Datasets_III_prima), function(i) {
  dataset  <- Datasets_III_prima[[i]][[1]]
  mat_bact <- t(dataset[,grep("^Taxa", colnames(dataset))])
  meta_df  <- cbind(dataset[,c(1:3)], Sample_ID=rownames(dataset))
  colnames(meta_df) <- c("ID", "group", "time", "Sample_ID")
  vectR    <- Datasets_III_prima[[i]][[2]]
  res <- ComparMicrobTiSDASeqtime(mat_bact, meta_df, vectR)
  return(res)
})


Compar_MicrobTiSDASeqtime_prima <- do.call(rbind, resultados_totales)
rownames(Compar_MicrobTiSDASeqtime_prima) <- paste0("Rep_", seq_along(resultados_totales))
Compar_MicrobTiSDASeqtime_prima <- as.matrix(Compar_MicrobTiSDASeqtime_prima)

save(Compar_MicrobTiSDASeqtime_prima, file="MicrobTiSDASeqtime_prima.RData")

Chunk13=sessionInfo()
save(Chunk13, file="Chunk13.RData")
}else{
  load("MicrobTiSDASeqtime_prima.RData")
}


TotDat_DatasetIII_prima=Compar_MicrobTiSDASeqtime_prima[,c(1:4,7:9,12)]
TotDat_DatasetIII_prima


#########################################################################
## Research question: differences in microbiome abundance 
#########################################################################


#---LinDA vs MaAsLin3---



ComparLinDAMaaslin3<-function(mat_bact, meta_df, infoex, vectR){
  
  #Preparing the dataset
  meta_df  <- as.data.frame(meta_df)
  meta_ord <- meta_df[match(colnames(mat_bact), meta_df$Sample_ID), ]

  if (any(is.na(meta_ord$Sample_ID))) {
    stop("There are samples in mat_bact without metadata.")
  }

  meta_DA <- data.frame(
    Sample_ID = meta_ord$Sample_ID,
    SubjectID = paste0(meta_ord$ID, meta_ord$group),
    time      = as.numeric(meta_ord$time),
    group01   = as.numeric(meta_ord$group %in% c("Treatment", "treat")) #1 = treat, 0 = control
  )
  meta_DA$group <- factor(ifelse(meta_DA$group01 == 1, "treat", "control"), levels = c("control", "treat"))
  rownames(meta_DA) <- meta_DA$Sample_ID
  
  
  taxa=rownames(mat_bact)


#LinDA (MicrobiomeStat package)
TiempoCompu1=system.time({

  set.seed(123)
  res_linda<-tryCatch({

    MicrobiomeStat::linda(
      feature.dat = mat_bact,                 
      meta.dat = meta_DA,
      formula = "~ group + time + (1|SubjectID)",
      feature.dat.type = "count",
      prev.filter = 0,
      mean.abund.filter = 0,
      is.winsor = FALSE,
      p.adj.method = "BH",
      alpha = 0.05,
      verbose = FALSE
    ) #zero imputation is not carried out because the dataset do not have zeros.

  }, error=function(e){
    warning("LinDA: ", conditionMessage(e))
    NULL
  })

})


#Sensitivity, Specificity (LinDA)
LinDARes=ifelse(res_linda$output$grouptreat$padj<0.05, 1, 0)
ResLinDA=calcular_metricas(vectR, LinDARes)

RESSFINLinDA=c(ResLinDA$Sensitivity, ResLinDA$Specificity, TiempoCompu1[1], TiempoCompu1[2], TiempoCompu1[3])
names(RESSFINLinDA)<-c("LinDA_Sensitivity", "LinDA_Specificity", "LinDA_Timeuser" , "LinDA_Timesys", "LinDA_Timeelapsed")



#MaAsLin3

input_maaslin=as.data.frame(t(mat_bact)) 
salida_maaslin=file.path(tempdir(), "Maaslin3_DA")

TiempoCompu2=system.time({

  set.seed(123)
  res_maaslin<-tryCatch({
  maaslin3::maaslin3(
  input_data = input_maaslin,
  input_metadata = meta_DA,
  output = salida_maaslin,
  formula = "~ group + time + (1|SubjectID)",
  normalization = "TSS",
  transform = "LOG",
  min_abundance = 0,
  min_prevalence = 0,
  max_significance = 0.05,
  correction = "BH",
  standardize = FALSE,
  median_comparison_abundance = TRUE,
  evaluate_only = "abundance",
  warn_prevalence = FALSE,
  plot_summary_plot = FALSE,
  plot_associations = FALSE,
  save_models = FALSE,
  verbosity = "ERROR"
)
  }, error=function(e){
    warning("MaAsLin3: ", conditionMessage(e))
    NULL
  })

})

unlink(salida_maaslin, recursive = TRUE)


#Sensitivity, Specificity (MaAsLin3)
  tabla_maaslin=res_maaslin$fit_data_abundance$results
  tabla_maaslin=tabla_maaslin[tabla_maaslin$metadata == "group", ]
  qval_maaslin=tabla_maaslin$qval_individual[match(taxa, tabla_maaslin$feature)]
  MaaslinRes=ifelse(!is.na(qval_maaslin) & qval_maaslin<0.05, 1, 0)
  ResMaaslin=calcular_metricas(vectR, MaaslinRes)


RESSFINMaaslin=c(ResMaaslin$Sensitivity, ResMaaslin$Specificity, TiempoCompu2[1], TiempoCompu2[2], TiempoCompu2[3])
names(RESSFINMaaslin)<-c("MaAsLin3_Sensitivity", "MaAsLin3_Specificity", "MaAsLin3_Timeuser" , "MaAsLin3_Timesys", "MaAsLin3_Timeelapsed")


#return
fin=c(RESSFINLinDA, RESSFINMaaslin)
return(fin)
}



#---metaGEENOME vs ZINQ-L---




ComparMetaGEENOMEZINQL<-function(mat_bact, meta_df, infoex, vectR){
  
  #Preparing the dataset
  meta_df  <- as.data.frame(meta_df)
  meta_ord <- meta_df[match(colnames(mat_bact), meta_df$Sample_ID), ]
  
  if (any(is.na(meta_ord$Sample_ID))) {
    stop("There are samples in mat_bact without metadata.")
  }
  
  meta_DA <- data.frame(
    Sample_ID = meta_ord$Sample_ID,
    SubjectID = paste0(meta_ord$ID, meta_ord$group),
    time      = as.numeric(meta_ord$time),
    group01   = as.numeric(meta_ord$group %in% c("Treatment", "treat")) #1 = treat, 0 = control
  )
  meta_DA$group <- factor(ifelse(meta_DA$group01 == 1, "treat", "control"), levels = c("control", "treat"))
  rownames(meta_DA) <- meta_DA$Sample_ID
  
  
  taxa=rownames(mat_bact)
  
  mat_bact1=mat_bact-1 #The method adds a pseudo count (1) to avoid zeros, as there are not zeros we rest this pseudocount so the method analyse the data
  
  mat_bact1_rev <- mat_bact1[nrow(mat_bact1):1, ]
  rownames(mat_bact1_rev)<-paste0("Taxa",c(1:8))
  
  tax=cbind(taxa,taxa,taxa,taxa,taxa)
  
  colnames(tax) <- c("Kingdom", "Phylum", "Class", "Order", "Family")
  rownames(tax) <- taxa
  
  physeq_DA <- phyloseq::phyloseq(
    phyloseq::otu_table(mat_bact1_rev , taxa_are_rows = TRUE),
    phyloseq::sample_data(meta_DA),
    phyloseq::tax_table(tax)
  )
  
  
  
  #Input in metaGEENOME
  physeq = physeq_DA
  variables = c("group", "time")
  id = "SubjectID"
  sample_var = "Sample_ID"
  group_var = NULL  
  out_cut = 0
  zero_cut = 1
  lib_cut = 0           
  neg_lb = FALSE
  model_form = c("group", "time")
  alpha = 0.05
  n_cl = 1
  prv_cut = 0
  AlphaBetaDiversity = FALSE
  color_label = "group"
  BetaDiversity.distance = "bray" 
  shape_label = "group"
  axes = c(1, 2)
  permanova.distance = "bray" 
  permanova.strata = NULL 
  Permanova.strata=NULL
  permanova.permutation_number=999#
  adj_pvalue = "BH"
  GEE_analysis = TRUE 
  fill_Alpha = "Family"
  
  
  
  #metaGEENOME writes the results in the working directory, so it is executed in a temporary folder
  carpeta_meta=file.path(tempdir(), "metaGEENOME_DA")
  dir.create(carpeta_meta, showWarnings = FALSE)
  dir_original=getwd()
  
  TiempoCompu1=system.time({
    
    set.seed(123)
    res_meta <- tryCatch({
      setwd(carpeta_meta)
      assign("Permanova.strata", NULL, envir = .GlobalEnv)  
      list2env(list(
        physeq = physeq, variables = variables, id = id, sample_var = sample_var,
        group_var = group_var, out_cut = out_cut, zero_cut = zero_cut, lib_cut = lib_cut,
        neg_lb = neg_lb, model_form = model_form, alpha = alpha, n_cl = n_cl,
        prv_cut = prv_cut, AlphaBetaDiversity = AlphaBetaDiversity, color_label = color_label,
        BetaDiversity.distance = BetaDiversity.distance, shape_label = shape_label, axes = axes,
        permanova.distance = permanova.distance, permanova.strata = permanova.strata,
        Permanova.strata = NULL, permanova.permutation_number = permanova.permutation_number,
        adj_pvalue = adj_pvalue, GEE_analysis = GEE_analysis, fill_Alpha = fill_Alpha
      ), envir = .GlobalEnv)
      metaGEENOME::metaGEENOME(
        physeq, variables, id, sample_var, group_var, out_cut, zero_cut,
        lib_cut, neg_lb, model_form, alpha, n_cl, prv_cut, AlphaBetaDiversity,
        color_label, BetaDiversity.distance, shape_label, axes, permanova.distance,
        permanova.strata, permanova.permutation_number, adj_pvalue, GEE_analysis, fill_Alpha
      )
    }, error = function(e){
      warning("metaGEENOME: ", conditionMessage(e))
      NULL
    }, finally = setwd(dir_original))
    
  })
  
  
  ruta_global <- file.path(carpeta_meta, "metaGEENOME_plots", "metaGEENOME_global.csv")
  if (!file.exists(ruta_global)){
    warning("metaGEENOME no generó el archivo global (¿falló la ejecución?)")
    ResMeta=data.frame(Sensitivity=NA, Specificity=NA)
    unlink(carpeta_meta, recursive = TRUE)
  }else{
    
    global_meta <- read.csv(ruta_global, row.names = 1, check.names = FALSE)
    
    p_taxon=global_meta$AdjPvalue[-length(global_meta$AdjPvalue)]
    names(p_taxon)=c("Taxa7","Taxa6", "Taxa5","Taxa4","Taxa3","Taxa2","Taxa1")
    
    p_taxon2 <- rev(p_taxon)              
    
    unlink(carpeta_meta, recursive = TRUE)
    
    
    #Sensitivity, Specificity (metaGEENOME)
    MetaRes=ifelse(p_taxon2<0.05, 1, 0)
    ResMeta=calcular_metricas(vectR[-length(vectR)], MetaRes)
  }
  
  
  
  
  RESSFINMeta=c(ResMeta$Sensitivity, ResMeta$Specificity, TiempoCompu1[1], TiempoCompu1[2], TiempoCompu1[3])
  names(RESSFINMeta)<-c("metaGEENOME_Sensitivity", "metaGEENOME_Specificity", "metaGEENOME_Timeuser" , "metaGEENOME_Timesys", "metaGEENOME_Timeelapsed")
  
  
  
  #ZINQ-L, MinP
  TiempoCompu2=system.time({
    
    set.seed(123)
    pvalores_zinql<-tryCatch({
      
      sapply(taxa, function(tx) {
        
        meta_zinql <- data.frame(
          group     = meta_DA$group01,
          time      = meta_DA$time,
          SubjectID = meta_DA$SubjectID
        )
        
        
        
        fit_zinql <- ZINQL::ZINQL_fit(
          y       =  as.numeric(mat_bact[tx, ]/colSums(mat_bact)),
          meta    = meta_zinql,
          formula = y ~ group + time  + (1 | SubjectID),
          C       = "group",
          taus    = c(0.1, 0.25, 0.5, 0.75, 0.9),
          method  = "MinP",         
          n.positive.cut=0,
          seed    = 123
        )
        
      })
      
      
      
      
      
    }, error=function(e){
      warning("ZINQ-L: ", conditionMessage(e))
      NULL
    })
    
  })
  
  
  #BH
  FinalPvalues=p.adjust(as.numeric(pvalores_zinql[1,]), "BH")
  
  #Sensitivity, Specificity (ZINQ-L)
  ZINQLRes=ifelse( FinalPvalues<0.05, 1, 0)
  ResZINQL=calcular_metricas(vectR, ZINQLRes)
  
  
  RESSFINZINQL=c(ResZINQL$Sensitivity, ResZINQL$Specificity, TiempoCompu2[1], TiempoCompu2[2], TiempoCompu2[3])
  names(RESSFINZINQL)<-c("ZINQL_MinP_Sensitivity", "ZINQL_MinP_Specificity", "ZINQL_MinP_Timeuser" , "ZINQL_MinP_Timesys", "ZINQL_MinP_Timeelapsed")
  
  
  #ZINQ-L, Cauchy
  TiempoCompu3=system.time({
    
    set.seed(123)
    pvalores_zinql3<-tryCatch({
      
      sapply(taxa, function(tx) {
        
        meta_zinql <- data.frame(
          group     = meta_DA$group01,
          time      = meta_DA$time,
          SubjectID = meta_DA$SubjectID
        )
        
        
        
        fit_zinql <- ZINQL::ZINQL_fit(
          y       = as.numeric(mat_bact[tx, ]/colSums(mat_bact)),
          meta    = meta_zinql,
          formula = y ~ group + time  + (1 | SubjectID),
          C       = "group",
          taus    = c(0.1, 0.25, 0.5, 0.75, 0.9),
          method  = "Cauchy",          # o "MinP" / "Cauchy"
          n.positive.cut=0,
          seed    = 123
        )
        
      })
      
      
      
      
      
    }, error=function(e){
      warning("ZINQ-L: ", conditionMessage(e))
      NULL
    })
    
  })
  
  
  #BH
  FinalPvalues3=p.adjust(as.numeric(pvalores_zinql3[1,]), "BH")
  
  #Sensitivity, Specificity (ZINQ-L)
  ZINQLRes3=ifelse( FinalPvalues3<0.05, 1, 0)
  ResZINQL3=calcular_metricas(vectR, ZINQLRes3)
  
  
  RESSFINZINQL3=c(ResZINQL3$Sensitivity, ResZINQL3$Specificity, TiempoCompu3[1], TiempoCompu3[2], TiempoCompu3[3])
  names(RESSFINZINQL3)<-c("ZINQL_Cauchy_Sensitivity", "ZINQL_Cauchy_Specificity", "ZINQL_Cauchy_Timeuser" , "ZINQL_Cauchy_Timesys", "ZINQL_Cauchy_Timeelapsed")
  
  
  #return
  fin=c(RESSFINMeta, RESSFINZINQL, RESSFINZINQL3)
  return(fin)
}


  
  




#---MetaLonDA---


ComparMetaLonDADA<-function(mat_bact, meta_df, infoex, vectR){

  #Preparing the dataset to MetaLonDA
bact_df00 <- as.data.frame(mat_bact)
metalonda_test_data2=matrix(
  unlist(lapply(bact_df00, function(x) as.numeric(as.character(x)))),
  nrow = nrow(bact_df00),
  dimnames = dimnames(bact_df00)
)
n.group = 2
n.sample = as.numeric(infoex[1])
n.timepoints = as.numeric(infoex[2])
meta_ord <- meta_df[match(colnames(mat_bact), meta_df$Sample_ID), ]
Time <- meta_ord$time; 
Group <- factor(meta_ord$group); 
ID <- factor(meta_ord$ID)

TiempoCompu2=system.time({
output.metalonda.all = 
MetaLonDA::metalondaAll(Count = metalonda_test_data2, Time = Time, Group = Group,
                                    ID = ID, fit.method = "nbinomial", num.intervals = "none", 
                                    parall = FALSE, pvalue.threshold = 0.05, adjust.method = "BH", time.unit = "hours", 
                                    norm.method = "median_ratio", prefix = "Test_metalondaALL", ylabel = "Read Counts",
                                    col = c("black", "green"))
  })
 
unlink("Test_metalondaALL", recursive = TRUE)

#Extracting Results (MetaLonDA)
df=output.metalonda.all$output.summary 


max_pos <- as.numeric(infoex[2])
taxa <- rownames(mat_bact)


MetaLonDARes <- as.numeric(taxa %in% df$feature)
names(MetaLonDARes) <- taxa


ResultS2=calcular_metricas(vectR, MetaLonDARes)
RESSFINMetaLonDA= c(ResultS2$Sensitivity, ResultS2$Specificity,   TiempoCompu2[1], TiempoCompu2[2], TiempoCompu2[3])
names(RESSFINMetaLonDA)<-c("Sensitivity_MetaLonDA", "Specificity_MetaLonDA","Timeuser_MetaLonDA" , "Timesys_MetaLonDA", "Timeelapsed_MetaLonDA")


  
return(RESSFINMetaLonDA)
}




#---Extracting results for Dataset II.---



vectR_DA <- c(1,1,1,1,0,0,0,0) 

if (!file.exists("LinDAMaaslin3.RData")) {
resultados_totales <- lapply(seq_along(Datasets_II), function(i) {
  mat_bact <- Datasets_II[[i]][[1]]
  meta_df  <- as.data.frame(Datasets_II[[i]][[2]])
  infoex   <- as.data.frame(Datasets_II[[i]][[3]])
  res <- ComparLinDAMaaslin3(mat_bact, meta_df, infoex, vectR_DA)
  return(res)
})


Compar_LinDAMaaslin3 <- do.call(rbind, resultados_totales)
rownames(Compar_LinDAMaaslin3) <- paste0("Rep_", seq_along(resultados_totales))
Compar_LinDAMaaslin3 <- as.matrix(Compar_LinDAMaaslin3)

save(Compar_LinDAMaaslin3, file="LinDAMaaslin3.RData")

Chunk14=sessionInfo()
save(Chunk14, file="Chunk14.RData")
}else{
  load("LinDAMaaslin3.RData")
}



if (!file.exists("MetaGEENOMEZINQL.RData")) {
resultados_totales <- lapply(seq_along(Datasets_II), function(i) {
  mat_bact <- Datasets_II[[i]][[1]]
  meta_df  <- as.data.frame(Datasets_II[[i]][[2]])
  infoex   <- as.data.frame(Datasets_II[[i]][[3]])
  res <- ComparMetaGEENOMEZINQL(mat_bact, meta_df, infoex, vectR_DA)
  return(res)
})


Compar_MetaGEENOMEZINQL <- do.call(rbind, resultados_totales)
rownames(Compar_MetaGEENOMEZINQL) <- paste0("Rep_", seq_along(resultados_totales))
Compar_MetaGEENOMEZINQL <- as.matrix(Compar_MetaGEENOMEZINQL)

save(Compar_MetaGEENOMEZINQL, file="MetaGEENOMEZINQL.RData")

Chunk15=sessionInfo()
save(Chunk15, file="Chunk15.RData")
}else{
  load("MetaGEENOMEZINQL.RData")
}



if (!file.exists("MetaLonDADA.RData")) {
resultados_totales <- lapply(seq_along(Datasets_II), function(i) {
  mat_bact <- Datasets_II[[i]][[1]]
  meta_df  <- as.data.frame(Datasets_II[[i]][[2]])
  infoex   <- as.data.frame(Datasets_II[[i]][[3]])
  res <- ComparMetaLonDADA(mat_bact, meta_df, infoex, vectR_DA)
  return(res)
})


Compar_MetaLonDADA <- do.call(rbind, resultados_totales)
rownames(Compar_MetaLonDADA) <- paste0("Rep_", seq_along(resultados_totales))
Compar_MetaLonDADA <- as.matrix(Compar_MetaLonDADA)

save(Compar_MetaLonDADA, file="MetaLonDADA.RData")

Chunk16=sessionInfo()
save(Chunk16, file="Chunk16.RData")
}else{
  load("MetaLonDADA.RData")
}


TotalDatDA=cbind(escenarios[,c(1:2)], Compar_LinDAMaaslin3, Compar_MetaGEENOMEZINQL, Compar_MetaLonDADA)
colnames(TotalDatDA)<-c("Subjects per group", "time points", colnames(Compar_LinDAMaaslin3), colnames(Compar_MetaGEENOMEZINQL), colnames(Compar_MetaLonDADA))

TotalDatDA_DatasetII=TotalDatDA[,c(1:4,7:9,12:14,17:19,22:24,27:29,32)]
TotalDatDA_DatasetII



#---Extracting results for Dataset II'.---


#Preparing the datasets II' with the same structure as Dataset II
preparar_prima_DA <- function(dataset){
  mat_bact <- t(dataset[, grep("^Taxa", colnames(dataset))])
  meta_df  <- data.frame(
    ID        = as.numeric(sub("s_", "", dataset$ID)),  
    time      = dataset$Time,
    group     = dataset$Group,
    Sample_ID = rownames(dataset),
    covariate = dataset$covariate
  )
  list(mat_bact = mat_bact, meta_df = meta_df)
}


#Executing the functions to all datasets
if (!file.exists("LinDAMaaslin3_prima.RData")) {
  resultados_totales <- lapply(seq_along(Datasets_II_prima), function(i) {
    datos    <- preparar_prima_DA(Datasets_II_prima[[i]])
    infoex   <- as.data.frame(Datasets_II[[i]][[3]])
    res <- ComparLinDAMaaslin3(datos$mat_bact, datos$meta_df, infoex, vectR_DA)
    return(res)
  })
  
  
  Compar_LinDAMaaslin3_prima <- do.call(rbind, resultados_totales)
  rownames(Compar_LinDAMaaslin3_prima) <- paste0("Rep_", seq_along(resultados_totales))
  Compar_LinDAMaaslin3_prima <- as.matrix(Compar_LinDAMaaslin3_prima)
  
  save(Compar_LinDAMaaslin3_prima, file="LinDAMaaslin3_prima.RData")
  
  Chunk17=sessionInfo()
  save(Chunk17, file="Chunk17.RData")
}else{
  load("LinDAMaaslin3_prima.RData")
}



if (!file.exists("MetaGEENOMEZINQL_prima.RData")) {
  resultados_totales <- lapply(seq_along(Datasets_II_prima), function(i) {
    datos    <- preparar_prima_DA(Datasets_II_prima[[i]])
    infoex   <- as.data.frame(Datasets_II[[i]][[3]])
    res <- ComparMetaGEENOMEZINQL(datos$mat_bact, datos$meta_df, infoex, vectR_DA)
    return(res)
  })
  
  
  Compar_MetaGEENOMEZINQL_prima <- do.call(rbind, resultados_totales)
  rownames(Compar_MetaGEENOMEZINQL_prima) <- paste0("Rep_", seq_along(resultados_totales))
  Compar_MetaGEENOMEZINQL_prima <- as.matrix(Compar_MetaGEENOMEZINQL_prima)
  
  save(Compar_MetaGEENOMEZINQL_prima, file="MetaGEENOMEZINQL_prima.RData")
  
  Chunk18=sessionInfo()
  save(Chunk18, file="Chunk18.RData")
}else{
  load("MetaGEENOMEZINQL_prima.RData")
}



if (!file.exists("MetaLonDADA_prima.RData")) {
  resultados_totales <- lapply(seq_along(Datasets_II_prima), function(i) {
    datos    <- preparar_prima_DA(Datasets_II_prima[[i]])
    infoex   <- as.data.frame(Datasets_II[[i]][[3]])
    res <- ComparMetaLonDADA(datos$mat_bact, datos$meta_df, infoex, vectR_DA)
    return(res)
  })
  
  
  Compar_MetaLonDADA_prima <- do.call(rbind, resultados_totales)
  rownames(Compar_MetaLonDADA_prima) <- paste0("Rep_", seq_along(resultados_totales))
  Compar_MetaLonDADA_prima <- as.matrix(Compar_MetaLonDADA_prima)
  
  save(Compar_MetaLonDADA_prima, file="MetaLonDADA_prima.RData")
  
  Chunk19=sessionInfo()
  save(Chunk19, file="Chunk19.RData")
}else{
  load("MetaLonDADA_prima.RData")
}


TotalDatDA_prima=cbind(escenarios[,c(1:2)], Compar_LinDAMaaslin3_prima, Compar_MetaGEENOMEZINQL_prima, Compar_MetaLonDADA_prima)
colnames(TotalDatDA_prima)<-c("Subjects per group", "time points", colnames(Compar_LinDAMaaslin3_prima), colnames(Compar_MetaGEENOMEZINQL_prima), colnames(Compar_MetaLonDADA_prima))

TotalDatDA_DatasetII_prima=TotalDatDA_prima[,c(1:4,7:9,12:14,17:19,22:24,27:29,32)]
TotalDatDA_DatasetII_prima

#########################################################################
## Research question: cluster taxa
#########################################################################

#---parafac4microbiome vs tempted---



calcular_metricas_cluster <- function(vector_real, vector_cluster) {
  #The labels of the clusters are arbitrary (cluster 1 or 2), so both possible assignments are evaluated
  #and the one with the highest mean between sensitivity and specificity is kept.
  opcion1 <- ifelse(vector_cluster == 1, 1, 0)
  opcion2 <- ifelse(vector_cluster == 2, 1, 0)
  
  metr1 <- calcular_metricas(vector_real, opcion1)
  metr2 <- calcular_metricas(vector_real, opcion2)
  
  score1 <- (metr1$Sensitivity + metr1$Specificity) / 2
  score2 <- (metr2$Sensitivity + metr2$Specificity) / 2
  
  if (score1 >= score2) {
    return(metr1)
  } else {
    return(metr2)
  }
}



ComparParafacTemptedClusterTaxa<-function(mat_bact, meta_df, infoex){
  
  
  #Preparing the dataset
  bact_t <- as.data.frame(t(mat_bact))
  bact_t$Sample_ID=colnames(mat_bact)
  
  final_dataset0 <- merge(meta_df[, c("Sample_ID", "ID", "time", "group")], bact_t, by = "Sample_ID")
  
  taxa=rownames(mat_bact)
  
  
  final_dataset_long0 <- tidyr::pivot_longer(final_dataset0,
                                             cols = tidyr::starts_with("Taxa"),
                                             names_to = "Feature",
                                             values_to = "count"
  )
  
  final_dataset_long0$Subject  <- paste0(final_dataset_long0$ID , final_dataset_long0$group)
  
  
  
  final_dataset_long=final_dataset_long0[final_dataset_long0$group%in% c("Treatment", "treat"),]
  
  
  data <-  unclass(xtabs(count ~ Subject  + Feature+ time, data = final_dataset_long))
  data=data-1 #We substract 1 because processDataCube adds 1.
  mode_molde1=tibble::tibble(Subject = c(1:(as.numeric(infoex)[1])), group = sub("^[0-9]+", "", rownames(data)))
  
  
  tax=cbind(colnames(data),colnames(data),colnames(data),colnames(data),colnames(data))
  colnames(tax) <- c("Kingdom", "Phylum", "Class", "Order", "Family")
  mode_mode2=data.frame(tax)
  rownames(mode_mode2)=colnames(data)
  
  mode_mode3=tibble::tibble(time=c(1:as.numeric(infoex[2])))
  
  
  DataPara = list(data, mode_molde1, mode_mode2, mode_mode3)
  names(DataPara) = c("data", "mode1", "mode2", "mode3")
  
  
  #PARAFAC4MICROBIOME
  TiempoCompu=system.time({
    #sparsityThreshold = 1 because there are no zeros in the dataset.
    processedPara = parafac4microbiome::processDataCube(DataPara, sparsityThreshold = 1,
                                                        considerGroups = TRUE, groupVariable = "group", CLR = TRUE,
                                                        centerMode = 1, scaleMode = 2)
    
    minNumComponents=1 #default options
    maxNumComponents=5 #default options
    
    qualityAssessment = parafac4microbiome::assessModelQuality(processedPara$data,minNumComponents, maxNumComponents)
    
    
    colourCols = c("group", "Family", "")
    legendTitles = c("group", "Family", "")
    xLabels = c("Subject index", "Bacteria index", "Time index")
    legendColNums = c(2, 5, 0)
    arrangeModes = c(TRUE, TRUE, FALSE)
    
    
    qualityStability =parafac4microbiome::assessModelStability(dataset =processedPara, minNumComponents, maxNumComponents,  considerGroups = TRUE,
                                                               groupVariable = "group", colourCols =colourCols, legendTitles =legendTitles, xLabels =xLabels, legendColNums =legendColNums, arrangeModes =arrangeModes)
    
    
    concordia=apply(qualityAssessment$metrics$CORCONDIA, 2, mean)
    var=apply(qualityAssessment$metrics$varExp, 2, mean)
    fms=apply(qualityStability$FMS,2,mean)
    
    
    TakeAccount <- which(concordia >= 60)  #Concordia >= 60
    
    cand <- TakeAccount[var[TakeAccount] == max(var[TakeAccount])] #From the ones with concordia >= 60, the ones with highest variance
    
    numComp <- cand[which.max(fms[cand])] #If there is a tie, the one with the highest stability (FMS)
    
    
    numComponents = as.numeric(numComp)
    modelChoice = which(qualityAssessment$metrics$varExp[,numComponents] == max(qualityAssessment$metrics$varExp[,numComponents]))
    finalModel = qualityAssessment$models[[numComponents]][[modelChoice]]
    
    
    
    transformedA = parafac4microbiome::transformPARAFACloadings(finalModel$Fac, modeToCorrect=2)
    
    
    cargasSujetos=as.matrix(transformedA)
    set.seed(123)
    clusterPara=kmeans(cargasSujetos, centers = 2, nstart = 25)$cluster
    
  })
  
  
  #Sensitivity, Specificity (parafac4microbiome)
  real_para=as.numeric(processedPara$mode2$Family %in% c("Taxa1", "Taxa2", "Taxa3" ,"Taxa4")) #1 = treat, 0 = control
  
  ResPara=calcular_metricas_cluster(real_para, clusterPara)
  
  
  Finall=c(numComponents, ResPara$Sensitivity, ResPara$Specificity, TiempoCompu[1], TiempoCompu[2], TiempoCompu[3])
  names(Finall)<-c("NumComponents", "Parafac_Sensitivity", "Parafac_Specificity", "Parafac_Timeuser" , "Parafac_Timesys", "Parafac_Timeelapsed")
  
  
  
  
  #TEMPTED
  final_dataset=final_dataset0[final_dataset0$group%in% c("Treatment", "treat"),]
  count_table=final_dataset[, taxa]
  final_dataset$IDwell=paste0(final_dataset$ID, final_dataset$group)
  meta_table=final_dataset[,c("IDwell", "group", "time")]
  
  TiempoCompu2=system.time({
    datlist <- tempted::format_tempted(count_table,
                                       meta_table$time,
                                       meta_table$IDwell,
                                       threshold=1,
                                       pseudo=0,
                                       transform="clr")
    
    mean_svd <- tempted::svd_centralize(datlist, 1)
    
    res_count <- tempted::tempted(mean_svd$datlist,
                                  r=numComponents,
                                  smooth=1e-6,
                                  interval=NULL,
                                  resolution=as.numeric(infoex[2]),
                                  epsilon=1e-4)
    
    
    #Clustering subjects (post-hoc analysis): k-means with 2 clusters on the subject loadings
    LambdaT=res_count$Lambda[1:numComponents]
    
    FacTemp=list(as.matrix(res_count$A_hat[, 1:numComponents, drop = FALSE]),
                 as.matrix(res_count$B_hat[, 1:numComponents, drop = FALSE]),
                 as.matrix(res_count$Phi_hat[, 1:numComponents, drop = FALSE]) %*% diag(LambdaT, nrow = numComponents))
    
    cargasSujetos2=parafac4microbiome::transformPARAFACloadings(FacTemp, 2)
    rownames(cargasSujetos2)=rownames(res_count$B_hat)
    
    set.seed(123)
    clusterTemp=kmeans(cargasSujetos2, centers = 2, nstart = 25)$cluster
    
    
  })
  
  
  #Sensitivity, Specificity (Tempted)
  
  sujetosTemp=rownames(cargasSujetos2)
  
  
  real_temp=as.numeric(sujetosTemp %in% c("Taxa1", "Taxa2", "Taxa3" ,"Taxa4")) 
  
  ResTemp=calcular_metricas_cluster(real_temp, clusterTemp)
  
  
  Finall2=c(ResTemp$Sensitivity, ResTemp$Specificity, TiempoCompu2[1], TiempoCompu2[2], TiempoCompu2[3])
  names(Finall2)<-c("Tempted_Sensitivity", "Tempted_Specificity", "Tempted_Timeuser" , "Tempted_Timesys", "Tempted_Timeelapsed")
  
  
  #return
  
  returnRerult=c(Finall,Finall2)
  return(returnRerult)
}



#---MicrobTiSDA---



ComparMicrobTisDA<-function(mat_bact, meta_df, infoex){
  
  
  
  #Preparing the dataset to MicrobTiSDA
  meta_df  <- as.data.frame(meta_df)
  meta_ord <- meta_df[match(colnames(mat_bact), meta_df$Sample_ID), ]
  
  sim_data <- as.data.frame(mat_bact)
  sim_meta <- data.frame(
    time  = meta_ord$time,
    grouppp = as.character(meta_ord$group),
    subject = as.character(meta_ord$ID),
    rowID = colnames(mat_bact)
  )
  
  row.names(sim_meta) = colnames(mat_bact)
  
  #MicrobTiSDA
  TiempoCompu1 = system.time({
    
    set.seed(123)
    
    data_filt <- MicrobTiSDA::Data.filter(
      Data = sim_data,
      metadata = sim_meta,
      OTU_counts_filter_value = 0,
      OTU_filter_value = 0,
      Group_var = "grouppp"
    )
    
    data_trans <- MicrobTiSDA::Data.trans(
      Data = data_filt,
      metadata = sim_meta,
      Group_var = "grouppp"
    )
    
    
    
    data_design <- MicrobTiSDA::Design(
      metadata = sim_meta,
      Group_var = "grouppp",
      Pre_processed_Data = data_trans,
      Sample_Time = "time",
      Sample_ID = "rowID"
    )
    
    data_model <- MicrobTiSDA::Reg.SPLR(
      Data_for_Reg = data_design,
      pre_processed_data = data_trans,
      z_score = NA,
      unique_values = 0,
      seed = 123
    )
    
    data_pred <- MicrobTiSDA::Pred.data(
      Fitted_models = data_model,
      metadata = sim_meta,
      Group = "grouppp",
      time_step = 1,
      Sample_Time = "time"
    )
    
    data_clust <- MicrobTiSDA::Data.cluster(
      predicted_data = data_pred,
      clust_method = "average"
    )
    
  })
  
  
  
  
  #Sensitivity, Specificity (MicrobTiSDA)
  nombres <- names(data_clust$cluster_results)
  hc <- data_clust$cluster_results[[ nombres[tolower(nombres) %in% c("treatment", "treat")] ]]
  clusterMicrob <- cutree(hc, k = 2)
  
  taxaMicrob <- names(clusterMicrob)
  real_microb <- as.numeric(taxaMicrob %in% c("Taxa1", "Taxa2", "Taxa3", "Taxa4")) #1 = treat, 0 = control
  
  ResMicrob <- calcular_metricas_cluster(real_microb, clusterMicrob)
  SensMicrob <- ResMicrob$Sensitivity
  SpecMicrob <- ResMicrob$Specificity
  
  
  
  Finall3 = c(SensMicrob, SpecMicrob, TiempoCompu1[1], TiempoCompu1[2], TiempoCompu1[3])
  names(Finall3) <- c("MicrobTiSDA_Sensitivity", "MicrobTiSDA_Specificity",
                      "MicrobTiSDA_Timeuser", "MicrobTiSDA_Timesys", "MicrobTiSDA_Timeelapsed")
  
  #return
  return(Finall3)
}





#---Extracting results for Dataset II.---


#Executing the functions to all datasets 
if (!file.exists("ParafacTemptedClusterTaxa.RData")) {
  resultados_totales <- lapply(seq_along(Datasets_II), function(i) {
    mat_bact <- Datasets_II[[i]][[1]]
    meta_df  <- as.data.frame(Datasets_II[[i]][[2]])
    infoex   <- as.data.frame(Datasets_II[[i]][[3]])
    res <- ComparParafacTemptedClusterTaxa(mat_bact, meta_df, infoex)
    return(res)
  })
  
  
  Compar_ParafacTemptedClusterTaxa <- do.call(rbind, resultados_totales)
  rownames(Compar_ParafacTemptedClusterTaxa) <- paste0("Rep_", seq_along(resultados_totales))
  Compar_ParafacTemptedClusterTaxa <- as.matrix(Compar_ParafacTemptedClusterTaxa)
  
  save(Compar_ParafacTemptedClusterTaxa, file="ParafacTemptedClusterTaxa.RData")
  
  Chunk20=sessionInfo()
  save(Chunk20, file="Chunk20.RData")
}else{
  load("ParafacTemptedClusterTaxa.RData")
}



if (!file.exists("MicrobTisDAClusterTaxa.RData")) {
  resultados_totales <- lapply(seq_along(Datasets_II), function(i) {
    mat_bact <- Datasets_II[[i]][[1]]
    meta_df  <- as.data.frame(Datasets_II[[i]][[2]])
    infoex   <- as.data.frame(Datasets_II[[i]][[3]])
    res <- ComparMicrobTisDA(mat_bact, meta_df, infoex)
    return(res)
  })
  
  
  Compar_MicrobTisDAClusterTaxa <- do.call(rbind, resultados_totales)
  rownames(Compar_MicrobTisDAClusterTaxa) <- paste0("Rep_", seq_along(resultados_totales))
  Compar_MicrobTisDAClusterTaxa <- as.matrix(Compar_MicrobTisDAClusterTaxa)
  
  save(Compar_MicrobTisDAClusterTaxa, file="MicrobTisDAClusterTaxa.RData")
  
  Chunk21=sessionInfo()
  save(Chunk21, file="Chunk21.RData")
}else{
  load("MicrobTisDAClusterTaxa.RData")
}


ClusterTaxa_DatasetII=cbind(
  escenarios[,1],
  escenarios[,2],
  Compar_ParafacTemptedClusterTaxa[,c(2:3, 6,7,8,11)],
  Compar_MicrobTisDAClusterTaxa[,c(1,2,5)]
)
colnames(ClusterTaxa_DatasetII)<-c("Subjects per group", "time points", colnames(Compar_ParafacTemptedClusterTaxa[,c(2:3, 6,7,8,11)]), colnames(Compar_MicrobTisDAClusterTaxa[,c(1,2,5)]))


ClusterTaxa_DatasetII



#---Extracting results for Dataset II'.---


#Executing the functions to all datasets 
if (!file.exists("ParafacTemptedClusterTaxa_prima.RData")) {
  resultados_totales <- lapply(seq_along(Datasets_II_prima), function(i) {
  dataset  <- Datasets_II_prima[[i]]
  mat_bact <- t(dataset[, grep("^Taxa", colnames(dataset))])
  meta_df  <- data.frame(
    ID        = as.numeric(sub("s_", "", dataset$ID)),  # "s_1" -> 1
    time      = dataset$Time,
    group     = dataset$Group,
    Sample_ID = rownames(dataset),
    covariate = dataset$covariate
  )
  infoex   <- as.data.frame(Datasets_II[[i]][[3]])
  res <-ComparParafacTemptedClusterTaxa(mat_bact, meta_df, infoex)
  return(res)
})


Compar_ParafacTemptedClusterTaxa_prima <- do.call(rbind, resultados_totales)
rownames(Compar_ParafacTemptedClusterTaxa_prima) <- paste0("Rep_", seq_along(resultados_totales))
Compar_ParafacTemptedClusterTaxa_prima <- as.matrix(Compar_ParafacTemptedClusterTaxa_prima)

save(Compar_ParafacTemptedClusterTaxa_prima, file="ParafacTemptedClusterTaxa_prima.RData")

Chunk22=sessionInfo()
save(Chunk22, file="Chunk22.RData")
}else{
  load("ParafacTemptedClusterTaxa_prima.RData")
}



if (!file.exists("MicrobTisDAClusterTaxa_prima.RData")) {
 resultados_totales <- lapply(seq_along(Datasets_II_prima), function(i) {
  dataset  <- Datasets_II_prima[[i]]
  mat_bact <- t(dataset[, grep("^Taxa", colnames(dataset))])
  meta_df  <- data.frame(
    ID        = as.numeric(sub("s_", "", dataset$ID)),  # "s_1" -> 1
    time      = dataset$Time,
    group     = dataset$Group,
    Sample_ID = rownames(dataset),
    covariate = dataset$covariate
  )
  infoex   <- as.data.frame(Datasets_II[[i]][[3]])
  res <- ComparMicrobTisDA(mat_bact, meta_df, infoex)
  return(res)
})


Compar_MicrobTisDAClusterTaxa_prima <- do.call(rbind, resultados_totales)
rownames(Compar_MicrobTisDAClusterTaxa_prima) <- paste0("Rep_", seq_along(resultados_totales))
Compar_MicrobTisDAClusterTaxa_prima <- as.matrix(Compar_MicrobTisDAClusterTaxa_prima)

save(Compar_MicrobTisDAClusterTaxa_prima, file="MicrobTisDAClusterTaxa_prima.RData")

Chunk23=sessionInfo()
save(Chunk23, file="Chunk23.RData")
}else{
  load("MicrobTisDAClusterTaxa_prima.RData")
}


ClusterTaxa_DatasetII_prima=cbind(
escenarios[,1],
escenarios[,2],
Compar_ParafacTemptedClusterTaxa_prima[,c(2:3, 6,7,8,11)],
Compar_MicrobTisDAClusterTaxa_prima[,c(1,2,5)]
)
colnames(ClusterTaxa_DatasetII_prima)<-c("Subjects per group", "time points", colnames(Compar_ParafacTemptedClusterTaxa_prima[,c(2:3, 6,7,8,11)]), colnames(Compar_MicrobTisDAClusterTaxa_prima[,c(1,2,5)]))


ClusterTaxa_DatasetII_prima





#########################################################################
## Research question: cluster subjects 
#########################################################################

#---coda4microbiome---



ComparCoda4<-function(mat_bact, meta_df, infoex){


#Preparing the dataset
bact_t <- as.data.frame(t(mat_bact))
bact_t$Sample_ID=colnames(mat_bact)

final_dataset <- merge(meta_df[, c("Sample_ID", "ID", "time", "group")], bact_t, by = "Sample_ID")

final_dataset$IDwell=paste0(final_dataset$ID, final_dataset$group)
final_dataset$group01=as.numeric(final_dataset$group %in% c("Treatment", "treat")) #1 = treat, 0 = control
final_dataset$Subject=sprintf("S%03d%s", final_dataset$ID, final_dataset$group)
final_dataset=final_dataset[order(final_dataset$Subject, final_dataset$time), ]
rownames(final_dataset)<-final_dataset$Sample_ID

taxa=rownames(mat_bact)


#Real vector (one value per subject: 1 = treat, 0 = control)
real_subject=tapply(final_dataset$group01, final_dataset$Subject, function(x) x[1])

stopifnot(identical(names(real_subject), unique(final_dataset$Subject)))


#Preparing the dataset to coda4microbiome
x_coda=final_dataset[, taxa]
y_coda=factor(final_dataset$group01, levels=c(0,1))


#coda4microbiome
TiempoCompu1=system.time({

  set.seed(123)
  res_coda<-tryCatch({

    coda4microbiome::coda_glmnet_longitudinal(
      x = x_coda,
      y = y_coda,
      x_time = final_dataset$time,
      subject_id = final_dataset$Subject,
      ini_time = min(final_dataset$time),
      end_time = max(final_dataset$time),
      showPlots = FALSE
    )

  }, error=function(e){
    warning("coda4microbiome: ", conditionMessage(e))
    NULL
  })

})


#Sensitivity, Specificity (coda4microbiome)
  pred_coda=res_coda$predictions
  prob=plogis(pred_coda)
  clase_coda=ifelse(prob>=0.5, as.numeric( levels(factor(y_coda))[2]), as.numeric( levels(factor(y_coda))[1]))
  ResCoda=calcular_metricas(real_subject, clase_coda)
  

RESSFINCoda=c(ResCoda$Sensitivity, ResCoda$Specificity, TiempoCompu1[1], TiempoCompu1[2], TiempoCompu1[3])
names(RESSFINCoda)<-c("coda4microbiome_Sensitivity", "coda4microbiome_Specificity", "coda4microbiome_Timeuser" , "coda4microbiome_Timesys", "coda4microbiome_Timeelapsed")




#return
return(RESSFINCoda)
}




#---parafac4microbiome vs tempted---



ComparParafacTemptedCluster<-function(mat_bact, meta_df, infoex){


#Preparing the dataset
bact_t <- as.data.frame(t(mat_bact))
bact_t$Sample_ID=colnames(mat_bact)

final_dataset <- merge(meta_df[, c("Sample_ID", "ID", "time", "group")], bact_t, by = "Sample_ID")

taxa=rownames(mat_bact)


final_dataset_long <- tidyr::pivot_longer(final_dataset,
    cols = tidyr::starts_with("Taxa"),
    names_to = "Feature",
    values_to = "count"
)

final_dataset_long$Subject  <- paste0(final_dataset_long$ID , final_dataset_long$group)


data <-  unclass(xtabs(count ~ Subject  + Feature+ time, data = final_dataset_long))
data=data-1 #We substract 1 because processDataCube adds 1.
mode_molde1=tibble::tibble(Subject = c(1:(as.numeric(infoex)[1]*2)), group = sub("^[0-9]+", "", rownames(data)))


tax=cbind(colnames(data),colnames(data),colnames(data),colnames(data),colnames(data))
colnames(tax) <- c("Kingdom", "Phylum", "Class", "Order", "Family")
mode_mode2=data.frame(tax)
rownames(mode_mode2)=colnames(data)

mode_mode3=tibble::tibble(time=c(1:as.numeric(infoex[2])))


DataPara = list(data, mode_molde1, mode_mode2, mode_mode3)
names(DataPara) = c("data", "mode1", "mode2", "mode3")


#PARAFAC4MICROBIOME
TiempoCompu=system.time({
#sparsityThreshold = 1 because there are no zeros in the dataset.
processedPara = parafac4microbiome::processDataCube(DataPara, sparsityThreshold = 1,
considerGroups = TRUE, groupVariable = "group", CLR = TRUE,
centerMode = 1, scaleMode = 2)

minNumComponents=1 #default options
maxNumComponents=5 #default options

qualityAssessment = parafac4microbiome::assessModelQuality(processedPara$data,minNumComponents, maxNumComponents)


colourCols = c("group", "Family", "")
legendTitles = c("group", "Family", "")
xLabels = c("Subject index", "Bacteria index", "Time index")
legendColNums = c(2, 5, 0)
arrangeModes = c(TRUE, TRUE, FALSE)


qualityStability =parafac4microbiome::assessModelStability(dataset =processedPara, minNumComponents, maxNumComponents,  considerGroups = TRUE,
groupVariable = "group", colourCols =colourCols, legendTitles =legendTitles, xLabels =xLabels, legendColNums =legendColNums, arrangeModes =arrangeModes)


concordia=apply(qualityAssessment$metrics$CORCONDIA, 2, mean)
var=apply(qualityAssessment$metrics$varExp, 2, mean)
fms=apply(qualityStability$FMS,2,mean)


TakeAccount <- which(concordia >= 60)  #Concordia >= 60

cand <- TakeAccount[var[TakeAccount] == max(var[TakeAccount])] #From the ones with concordia >= 60, the ones with highest variance

numComp <- cand[which.max(fms[cand])] #If there is a tie, the one with the highest stability (FMS)


numComponents = as.numeric(numComp)
modelChoice = which(qualityAssessment$metrics$varExp[,numComponents] == max(qualityAssessment$metrics$varExp[,numComponents]))
finalModel = qualityAssessment$models[[numComponents]][[modelChoice]]




transformedA = parafac4microbiome::transformPARAFACloadings(finalModel$Fac, modeToCorrect=1)


cargasSujetos=as.matrix(transformedA)
set.seed(123)
clusterPara=kmeans(cargasSujetos, centers = 2, nstart = 25)$cluster

 })


#Sensitivity, Specificity (parafac4microbiome)
real_para=as.numeric(processedPara$mode1$group %in% c("Treatment", "treat")) #1 = treat, 0 = control

ResPara=calcular_metricas_cluster(real_para, clusterPara)


Finall=c(numComponents, ResPara$Sensitivity, ResPara$Specificity, TiempoCompu[1], TiempoCompu[2], TiempoCompu[3])
names(Finall)<-c("NumComponents", "Parafac_Sensitivity", "Parafac_Specificity", "Parafac_Timeuser" , "Parafac_Timesys", "Parafac_Timeelapsed")




#TEMPTED

count_table=final_dataset[, taxa]
final_dataset$IDwell=paste0(final_dataset$ID, final_dataset$group)
meta_table=final_dataset[,c("IDwell", "group", "time")]

TiempoCompu2=system.time({
datlist <- tempted::format_tempted(count_table,
                                   meta_table$time,
                                   meta_table$IDwell,
                                   threshold=1,
                                   pseudo=0,
                                   transform="clr")

mean_svd <- tempted::svd_centralize(datlist, 1)

res_count <- tempted::tempted(mean_svd$datlist,
                              r=numComponents,
                              smooth=1e-6,
                              interval=NULL,
                              resolution=as.numeric(infoex[2]),
                              epsilon=1e-4)


#Clustering subjects (post-hoc analysis): k-means with 2 clusters on the subject loadings
LambdaT=res_count$Lambda[1:numComponents]

FacTemp=list(as.matrix(res_count$A_hat[, 1:numComponents, drop = FALSE]),
             as.matrix(res_count$B_hat[, 1:numComponents, drop = FALSE]),
             as.matrix(res_count$Phi_hat[, 1:numComponents, drop = FALSE]) %*% diag(LambdaT, nrow = numComponents))

cargasSujetos2=parafac4microbiome::transformPARAFACloadings(FacTemp, 1)
rownames(cargasSujetos2)=rownames(res_count$A_hat)

set.seed(123)
clusterTemp=kmeans(cargasSujetos2, centers = 2, nstart = 25)$cluster


})


#Sensitivity, Specificity (Tempted)

sujetosTemp=rownames(cargasSujetos2)


real_temp=as.numeric(meta_table$group[match(sujetosTemp, meta_table$IDwell)] %in% c("Treatment", "treat")) #1 = treat, 0 = control

ResTemp=calcular_metricas_cluster(real_temp, clusterTemp)


Finall2=c(ResTemp$Sensitivity, ResTemp$Specificity, TiempoCompu2[1], TiempoCompu2[2], TiempoCompu2[3])
names(Finall2)<-c("Tempted_Sensitivity", "Tempted_Specificity", "Tempted_Timeuser" , "Tempted_Timesys", "Tempted_Timeelapsed")


#return

returnRerult=c(Finall,Finall2)
return(returnRerult)
}




#---Extracting results for Dataset II.---


#Executing the functions to all datasets
if (!file.exists("Coda4.RData")) {
resultados_totales <- lapply(seq_along(Datasets_II), function(i) {
  mat_bact <- Datasets_II[[i]][[1]]
  meta_df  <- as.data.frame(Datasets_II[[i]][[2]])
  infoex   <- as.data.frame(Datasets_II[[i]][[3]])
  res <- ComparCoda4(mat_bact, meta_df, infoex)
  return(res)
})


Compar_Coda4 <- do.call(rbind, resultados_totales)
rownames(Compar_Coda4) <- paste0("Rep_", seq_along(resultados_totales))
Compar_Coda4 <- as.matrix(Compar_Coda4)

save(Compar_Coda4, file="Coda4.RData")
Chunk24=sessionInfo()
save(Chunk24, file="Chunk24.RData")
}else{
  load("Coda4.RData")
}



#Executing the functions to all datasets
if (!file.exists("ParafacTemptedCluster.RData")) {
resultados_totales <- lapply(seq_along(Datasets_II), function(i) {
  mat_bact <- Datasets_II[[i]][[1]]
  meta_df  <- as.data.frame(Datasets_II[[i]][[2]])
  infoex   <- as.data.frame(Datasets_II[[i]][[3]])
  res <- ComparParafacTemptedCluster(mat_bact, meta_df, infoex)
  return(res)
})


Compar_ParafacTemptedCluster <- do.call(rbind, resultados_totales)
rownames(Compar_ParafacTemptedCluster) <- paste0("Rep_", seq_along(resultados_totales))
Compar_ParafacTemptedCluster <- as.matrix(Compar_ParafacTemptedCluster)

save(Compar_ParafacTemptedCluster, file="ParafacTemptedCluster.RData")

Chunk25=sessionInfo()
save(Chunk25, file="Chunk25.RData")
}else{
  load("ParafacTemptedCluster.RData")
}


TotalDatCluster=cbind(escenarios[,c(1:2)], Compar_Coda4, Compar_ParafacTemptedCluster)
colnames(TotalDatCluster)<-c("Subjects per group", "time points", colnames(Compar_Coda4), colnames(Compar_ParafacTemptedCluster))

ClusterSubject_DatasetII=TotalDatCluster[,c(1:4,7,9,10,13,14,15,18)]
ClusterSubject_DatasetII



#---Extracting results for Dataset II'.---


#Executing the functions to all datasets
if (!file.exists("Coda4_prima.RData")) {
  resultados_totales <- lapply(seq_along(Datasets_II_prima), function(i) {
    dataset  <- Datasets_II_prima[[i]]
    mat_bact <- t(dataset[, grep("^Taxa", colnames(dataset))])
    meta_df  <- data.frame(
      ID        = as.numeric(sub("s_", "", dataset$ID)),  # "s_1" -> 1
      time      = dataset$Time,
      group     = dataset$Group,
      Sample_ID = rownames(dataset),
      covariate = dataset$covariate
    )
    infoex   <- as.data.frame(Datasets_II[[i]][[3]])
    res <- ComparCoda4(mat_bact, meta_df, infoex)
    return(res)
  })
  
  
  Compar_Coda4_prima <- do.call(rbind, resultados_totales)
  rownames(Compar_Coda4_prima) <- paste0("Rep_", seq_along(resultados_totales))
  Compar_Coda4_prima <- as.matrix(Compar_Coda4_prima)
  
  save(Compar_Coda4_prima, file="Coda4_prima.RData")
  Chunk26=sessionInfo()
  save(Chunk26, file="Chunk26.RData")
}else{
  load("Coda4_prima.RData")
}



#Executing the functions to all datasets
if (!file.exists("ParafacTemptedCluster_prima.RData")) {
  resultados_totales <- lapply(seq_along(Datasets_II_prima), function(i) {
    dataset  <- Datasets_II_prima[[i]]
    mat_bact <- t(dataset[, grep("^Taxa", colnames(dataset))])
    meta_df  <- data.frame(
      ID        = as.numeric(sub("s_", "", dataset$ID)),  # "s_1" -> 1
      time      = dataset$Time,
      group     = dataset$Group,
      Sample_ID = rownames(dataset),
      covariate = dataset$covariate
    )
    infoex   <- as.data.frame(Datasets_II[[i]][[3]])
    res <- ComparParafacTemptedCluster(mat_bact, meta_df, infoex)
    return(res)
  })
  
  
  Compar_ParafacTemptedCluster_prima <- do.call(rbind, resultados_totales)
  rownames(Compar_ParafacTemptedCluster_prima) <- paste0("Rep_", seq_along(resultados_totales))
  Compar_ParafacTemptedCluster_prima <- as.matrix(Compar_ParafacTemptedCluster_prima)
  
  save(Compar_ParafacTemptedCluster_prima, file="ParafacTemptedCluster_prima.RData")
  
  Chunk27=sessionInfo()
  save(Chunk27, file="Chunk27.RData")
}else{
  load("ParafacTemptedCluster_prima.RData")
}


TotalDatCluster_prima=cbind(escenarios[,c(1:2)], Compar_Coda4_prima, Compar_ParafacTemptedCluster_prima)
colnames(TotalDatCluster_prima)<-c("Subjects per group", "time points", colnames(Compar_Coda4_prima), colnames(Compar_ParafacTemptedCluster_prima))



ClusterSubject_DatasetII_prima=TotalDatCluster_prima[,c(1:4,7,9,10,13,14,15,18)]
ClusterSubject_DatasetII_prima


#########################################################################
#########################################################################
# Figures
#########################################################################
#########################################################################



# -----------------------------
# Figure 1
# -----------------------------


# Matriz SI/NO basada en tu tabla
input_matrix <- tribble(
  ~Method,              ~Taxa, ~Time_points, ~Subjects,    ~Classes_per_subject,            ~Same_timepoints_per_subject,
  "SplinectomeR",        1,               1,               1,                    1,            0,
  "seqtime",             1,               1,               0,                    0,            0,
  "MetaLonDA",           1,               1,               1,                    1,            0,
  "pldist",              1,               1,               1,                    1,            0,
  "NBZIMM",              1,               1,               1,                    1,            0,
  "microbiomeDASim",     0,               0,               0,                    0,            0,
  "BiomeHorizon",        1,               1,               1,                    0,            0,
  "LinDA",               1,               1,               1,                    1,            0,
  "coda4microbiome",     1,               1,               1,                    1,            0,
  "LongDat",             1,               1,               1,                    1,            0,
  "Tempted",             1,               1,               1,                    0,            0,
  "parafac4microbiome",  1,               1,               1,                    0,            1,
  "CoDaLoMic",           1,               1,               0,                    0,            0,
  "MicrobTiSDA",         1,               1,               1,                    1,            0,
  "metaGEENOME",         1,               1,               1,                    1,            1,
  "ZINQ-L",              1,               1,               1,                    1,            0,
  "MaAsLin3",            1,               1,               1,                    1,            0,
  "SparseDOSSA2",        0,               0,               0,                    0,            0
)



# Convertir a formato largo
input_long <- input_matrix %>%
  pivot_longer(-Method, names_to = "Characteristic", values_to = "Value")


# Plot
g1 <- ggplot(input_long, aes(x = Method, y = Characteristic, fill = factor(Value))) +
  geom_tile(color = "white") +
  scale_fill_manual(values = c("0" = "grey90", "1" = "steelblue"),
                    labels = c("No", "Yes")) +
  theme_minimal(base_size = 12) +
  theme(
    axis.text.x = element_text(size = 14, angle = 45, hjust = 1),
    axis.text.y = element_text(size = 14),
    axis.title.x = element_text(size = 18),   # ← tamaño del título del eje X
    axis.title.y = element_text(size = 18)    # ← tamaño del título del eje Y
  ) +
  labs(fill = "Included",
       title = "Input Characteristics by Method")


g1

ggsave("input_data_heatmap.png", plot = g1,
       width = 10, height = 7, dpi = 300, bg = "white")

# -----------------------------
# Figure 2
# -----------------------------



rq_matrix <- tribble(
  ~Method, ~Prediction, ~Visualization, ~Simulating_microbiome_datasets, ~Assessment_of_noise, ~Bacterial_pairwise_interactions, ~Networks,
  ~Differences_in_microbiome_abundance, ~Microbial_signatures, ~Cluster_taxa,  ~Cluster_samples, ~Cluster_subjects, ~Bacterial_group_dynamics, ~Variance_analysis,~Trends_over_time, ~Taxa_associated_with_covariates,
  
  "SplinectomeR",        0,0,0,0,0,0, 0,0,0,0,0,0,0,1,0,
  "seqtime",             1,1,1,1,1,1, 0,0,0,0,0,0,0,0,0,
  "MetaLonDA",           0,0,0,0,0,0, 1,0,0,0,0,0,0,1,0,
  "pldist",              0,0,0,0,0,0, 0,0,0,0,0,0,1,0,0, 
  "NBZIMM",              0,0,0,0,0,0, 0,0,0,0,0,0,0,0,1,
  "microbiomeDASim",     0,0,1,0,0,0, 0,0,0,0,0,0,0,0,0,
  "BiomeHorizon",        0,1,0,0,0,0, 0,0,0,0,0,0,0,0,0,
  "LinDA",               0,0,0,0,0,0, 1,0,0,0,0,0,0,0,0,
  "coda4microbiome",     0,0,0,0,0,0, 0,1,0,0,1,0,0,0,0,
  "LongDat",             0,0,0,0,0,0, 0,0,0,0,0,0,0,0,1,
  "Tempted",             0,0,0,0,0,0, 0,0,1,0,1,0,0,1,0,
  "parafac4microbiome",  0,0,0,0,0,0, 0,0,1,0,1,0,0,1,0,
  "CoDaLoMic",           1,1,0,0,1,0, 0,0,0,0,0,1,1,0,0,
  "MicrobTiSDA",         0,0,0,0,0,1, 0,1,1,1,0,0,0,0,0,
  "metaGEENOME",         0,0,0,0,0,0, 1,0,0,0,0,0,0,0,0,
  "ZINQ-L",              0,0,0,0,0,0, 1,0,0,0,0,0,0,0,0,
  "MaAsLin3",            0,0,0,0,0,0, 1,0,0,0,0,0,0,0,0,
  "SparseDOSSA2",        0,0,1,0,0,0, 0,0,0,0,0,0,0,0,0,
)


rq_long <- rq_matrix %>%
  pivot_longer(-Method, names_to = "ResearchQuestion", values_to = "Value")

g2<-ggplot(rq_long, aes(x = Method, y = ResearchQuestion, fill = factor(Value))) +
  geom_tile(color = "white") +
  scale_fill_manual(values = c("0" = "grey90", "1" = "darkorange"),
                    labels = c("No", "Yes")) +
  theme_minimal(base_size = 12) +
  theme(
    axis.text.x = element_text(size = 14, angle = 45, hjust = 1),
    axis.text.y = element_text(size = 14),
    axis.title.x = element_text(size = 18),   # ← tamaño del título del eje X
    axis.title.y = element_text(size = 18)    # ← tamaño del título del eje Y
  ) +
  labs(fill = "Included",
       title = "Research Questions Addressed by Each Method")



g2

ggsave("research_question_heatmap.png", plot = g2,
       width = 10, height = 7, dpi = 300, bg = "white")



#Session information



if(!file.exists("Chunk28.RData")){
  Chunk28=sessionInfo()
  save(Chunk28, file="Chunk28.RData")  
}else{
  load("Chunk28.RData")
}


TOTAL_chunk=28


#########################################################################
#########################################################################
# Session Information
#########################################################################
#########################################################################


archivos <- paste0("Chunk", 0:TOTAL_chunk, ".RData")

nombres_ok <- archivos[file.exists(archivos)]
faltan     <- setdiff(archivos, nombres_ok)
if (length(faltan) > 0) warning("Missing sessionInfo files: ", paste(faltan, collapse = ", "))
if (length(nombres_ok) == 0) stop("No ChunkX.RData files found in ", getwd())

num_chunk <- as.integer(gsub("\\D", "", nombres_ok))

#Load each file into its own environment (so it does not matter what the object is called)
sesiones <- lapply(nombres_ok, function(f) {
  e <- new.env()
  load(f, envir = e)
  get(ls(e)[1], envir = e)
})

#Table with one row per chunk, package and version (attached or loaded only)
detalle <- do.call(rbind, lapply(seq_along(sesiones), function(i) {
  do.call(rbind, lapply(c("otherPkgs", "loadedOnly"), function(campo) {
    pk <- sesiones[[i]][[campo]]
    if (length(pk) == 0) return(NULL)
    data.frame(Chunk = num_chunk[i], Package = names(pk),
               Version = vapply(pk, `[[`, character(1), "Version"),
               Campo = campo, Sesion = i, stringsAsFactors = FALSE)
  }))
}))

#Keep only the chunks where these packages were actually used     
quitar <- (detalle$Package == "microbiomeDASim" & !detalle$Chunk %in% c(0, 6, 10)) |
  (detalle$Package == "emmeans"         & !detalle$Chunk %in% c(8, 9))
detalle <- detalle[!quitar, ]

#Compress chunk numbers into ranges: 0,1,2,5,7,8 -> "0-2, 5, 7-8"
rangos <- function(x) {
  x <- sort(unique(x))
  grupos <- split(x, cumsum(c(1, diff(x) != 1)))
  paste(vapply(grupos, function(g)
    if (length(g) == 1) as.character(g) else paste0(g[1], "-", g[length(g)]),
    character(1)), collapse = ", ")
}

#Packages with more than one version across chunks
multi <- names(which(tapply(detalle$Version, detalle$Package,
                            function(v) length(unique(v)) > 1)))

#Build the package list: one entry per package-version pair
construir <- function(paquetes) {
  sub <- detalle[detalle$Package %in% paquetes, ]
  claves <- unique(sub[, c("Package", "Version")])
  claves$Primero <- mapply(function(p, v) min(sub$Chunk[sub$Package == p & sub$Version == v]),
                           claves$Package, claves$Version)
  claves <- claves[order(tolower(claves$Package), claves$Primero), ]
  res <- lapply(seq_len(nrow(claves)), function(k) {
    p <- claves$Package[k]; v <- claves$Version[k]
    filas <- sub[sub$Package == p & sub$Version == v, ]
    desc <- sesiones[[filas$Sesion[1]]][[filas$Campo[1]]][[p]]
    if (p %in% multi) {
      etiqueta <- if (length(unique(filas$Chunk)) == 1) "Chunk " else "Chunks "
      desc$Version <- paste0(v, " (", etiqueta, rangos(filas$Chunk), ")")
    }
    desc
  })
  names(res) <- claves$Package
  res
}

#A package attached in any chunk goes under "other attached packages"
adjuntos <- unique(detalle$Package[detalle$Campo == "otherPkgs"])

SesionCombinada <- sesiones[[length(sesiones)]]
SesionCombinada$basePkgs   <- unique(unlist(lapply(sesiones, `[[`, "basePkgs")))
SesionCombinada$otherPkgs  <- construir(adjuntos)
SesionCombinada$loadedOnly <- construir(setdiff(unique(detalle$Package), adjuntos))

SesionCombinada



