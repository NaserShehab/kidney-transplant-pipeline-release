process_raw_data <- function(samples_file, protein_groups_file, protein_metadata_file, ktr_file) {
    # Load and preprocess sample metadata
    samples_d <- read.csv(samples_file, sep = "\t", stringsAsFactors = FALSE)

    # Remove LTx samples
    samples_d <- samples_d[is.na(samples_d$LTXnr), ]

    # Remove potential outliers and select relevant columns
    samples_d <- samples_d[samples_d$potential_outlier == FALSE, 
                        c('labeling', 'label', 'runOrder', 'batch')]

    rownames(samples_d) <- samples_d$runOrder

    # Load and clean protein data
    proteins <- read.csv(protein_groups_file, stringsAsFactors = FALSE)

    # Assign first column as rownames and remove it
    protein_ids <- proteins[, 1]
    proteins <- proteins[, -1]
    rownames(proteins) <- protein_ids

    # Clean column names
    colnames(proteins) <- as.numeric(gsub("X21mdv080.b[123].", "", colnames(proteins)))

    # Retain only columns matching sample run orders
    valid_samples <- colnames(proteins) %in% samples_d$runOrder
    proteins <- proteins[, valid_samples, drop = FALSE]

    # Load and clean metadata
    proteins_metadata <- read.csv(protein_metadata_file, stringsAsFactors = FALSE)
    proteins_metadata$protein_group_id <- trimws(proteins_metadata$protein_group_id)
    proteins_metadata$hgnc_symbol <- sub("\\_.*", "", proteins_metadata$consensus_protein_description)
    rownames(proteins_metadata) <- proteins_metadata$protein_group_id

    # Create protein data object
    proteins <- t(proteins) # transpose so we have samples, features
    proteins <- proteins[match(samples_d$runOrder, rownames(proteins)),]
    colnames(proteins) <- proteins_metadata$hgnc_symbol
    colnames(proteins) <- make.names(colnames(proteins), unique = TRUE)
    proteins_obj <- list(proteins = proteins)

    # Transform
    proteins_log <- log2(proteins + 1)

    # Remove features with zero median
    medians <- Biobase::rowMedians(as.matrix(t(proteins_log)))
    proteins_log <- proteins_log[, medians != 0, drop = FALSE]

    # Replace zero with NA
    proteins_log[proteins_log == 0] <- NA

    # Select only proteins with < 25% missing values
    valid_proteins <- colMeans(is.na(proteins_log)) < 0.25
    proteins_log <- proteins_log[, valid_proteins, drop = FALSE]

    # Quantile normalization
    proteins_quant_norm <- as.data.frame(t(preprocessCore::normalize.quantiles(as.matrix(t(proteins_log)))))
    rownames(proteins_quant_norm) <- rownames(proteins_log)
    colnames(proteins_quant_norm) <- colnames(proteins_log)

    # Update protein object
    proteins_obj$proteins_log_transform <- proteins_log
    proteins_obj$proteins_quant_norm <- proteins_quant_norm

    # Load and preprocess clinical data
    ktr_d <- haven::read_sav(ktr_file)

    # Extract sample numbers from labeling and reformat
    sample_data_num <- sapply(strsplit(samples_d$labeling, '_'), '[', 2)
    sample_data_suffix <- sapply(strsplit(samples_d$labeling, '_'), '[', 3)
    sample_data_suffix <- ifelse(sample_data_suffix == 'nwe', 'NWE', 'OUD')
    sample_data_num <- paste(sample_data_suffix, sample_data_num)

    # Extract biobank numbers from clinical data
    ktr_d_num <- sapply(strsplit(ktr_d$code_biobank, '-'), '[', 3)

    # Match and reorder clinical data to align with samples
    matching_idx <- match(sample_data_num, ktr_d_num)
    ktr_d <- ktr_d[matching_idx, ]

    # Extract variables of interest
    sex <- ktr_d$geslacht
    age <- ktr_d$alg_lft
    bmi <- ktr_d$bmi
    visit_date <- as.Date(ktr_d$algdat)
    tx_date <- as.Date(ktr_d$tpregdat)

    # Time-to-event and status processing
    death_censored_date <- ktr_d$FAGRA1
    death_censored_date[is.na(death_censored_date)] <- ktr_d$DAT_LAST[is.na(death_censored_date)]
    death_censored_date <- as.Date(death_censored_date)

    time_to_event_days <- as.numeric(death_censored_date - visit_date)
    status <- ktr_d$event_gf
    time_to_visit_days <- as.numeric(visit_date - tx_date)

    # Calculate kidney function markers
    cysc <- as.numeric(ktr_d$cyst_c_blo)
    creat <- as.numeric(ktr_d$krea_blo)

    egfr_d <- data.frame(
    age = age,
    sex = ifelse(sex == 1, "male", "female"),
    creat = creat,
    cysc = cysc
    )

    # egfr calculations
    egfr_creat <- apply(egfr_d, 1, function(row) 
    eGFR_creatinine(
        creatinine = as.numeric(row['creat']), 
        age = as.numeric(row['age']), 
        sex = row['sex']
    ))

    egfr_cys <- apply(egfr_d, 1, function(row) 
    eGFR_cystatin_c(
        cystatin_c = as.numeric(row['cysc']), 
        age = as.numeric(row['age']), 
        sex = row['sex']
    ))

    # Extract medications
    # IMMUUNSUPPRESSIVA
    immunosuppressives <- c("tacrolimus", "advagraf", "prograft", "envarsus", 
                            "ciclosporine", "NEORAL", "MMF", "mycofenolzuur", 
                            "MYFORTIC", "CELLCEPT", "azathioprine", "IMURAN", 
                            "everolimus", "CERTICAN", "sirolimus", 
                            "RAPAMUNE", "PREDNISO(LO)N", "prednisolon", "prednison", 
                            "belatacept"
    )

    # VITAMIN D
    vitamin_d <- c("VIT.D", "vit.d", "colecalciferol", "D-CURA", "D-VITA", "DEVARON", 
                "DIVISUN", "CHOLECALCIFEROL", "alfacalcidol", "ETALPHA", "calcipotriol", 
                "calcitriol", "SILKIS", "ROCALTROL", "dihydrotachysterol", "DIHYDRAL", 
                "paricalcitol", "ZEMPLAR"
    )

    # CALCIUM ANTAGONISTS
    calcium_antagonists <- c("amlodipine", "NORVASC", "lercanidipine", "LERDIP", "barnidipine", 
                            "CYRESS", "nifedipine", "ADALAT", "diltiazem", "TILDIEM", "verapamil", 
                            "ISOPTIN"
    )

    # BETABLOCKERS
    betablockers <- c("atenolol", "bisoprolol", "EMCOR", "carvedilol", "labetolol", 
                    "TRANDATE", "metoprolol", "SELOKEEN", "sotalol"
    )

    # ACE INHIBITORS
    ace_inhibitors <- c("fosinopril", "enalapril", "RENITEC", "lisinopril", "ZESTRIL", 
                        "perindopril", "COVERSYL", "quinapril"
    )

    # ARB
    arb <- c("candersartan", "ATACAND", "irbersartan", "APROVEL", "losartan", 
            "COZAAR", "olmesartan", "OLMETEC", "telmisartan", "MICARDIS", 
            "valsartan", "DIOVAN"
    )

    # ALPHA BLOCKERS
    alpha_blockers <- c("doxazosine", "CARDURA", "tamsulosine", "OMNIC"
    )

    # LOOP DIURETICS
    loop_diuretics <- c("bumetanide", "BURINEX", "furosemide", "LASIX"
    )

    # THIAZIDE DIURETICS
    thiazide_diuretics <- c("hydrochloorthiazide", "HCT", "chloortalidon"
    )

    # POTASSIUM-SPARING DIURETICS
    potassium_sparing_diuretics <- c("eplerenon", "INSPRA", "spironolacton", "triamtereen"
    )

    # CHOLESTEROL LOWERING
    cholesterol_lowering <- c("simvastatine", "ZOCOR", "atorvastatine", "LIPITOR", "pravastatine", 
                            "SELEKTINE", "rosuvastatine", "CRESTOR", "fluvastatine", "ezetimibe", 
                            "EZETROL", "gemfibrozil", "LOPID", "alirocumab", "PRALUENT", 
                            "evolocumab", "REPATHA"
    )

    # BLOOD GLUCOSE
    blood_glucose <- c("metformine", "GLUCIENT", "VOKANAMET", "XIGDUO", "SYNJARDY", 
                        "SEGLUROMET", "JENTADUETO", "GLUCOVANCE", "COMPETACT", "EUCREAS", 
                        "JANUMET", "VELMETIA", "gliclazide", "DIAMICRON", "glibenclamide", 
                        "glimepiride", "AMARYL", "tolbutamide", "canagliflozine", "INVOKANA", 
                        "dapagliflozine", "FORXIGA", "empagliflozine", "JARDIANCE", 
                        "ertugliflozine", "STEGLATRO", "linagliptine", "TRAJENTA", "saxagliptine", 
                        "ONGLYZA", "vildagliptine", "GALVUS", "sitagliptine", "JANUVIA", 
                        "dulaglutide", "TRULICITY", "exenatide", "BYDUREON", "BYETTA", 
                        "liraglutide", "VICTOZA", "lixisenatide", "LYXUMIA", "semaglutide", 
                        "OZEMPIC"
    )

    # INSULINE
    insulin <- c("insuline", "INSULATARD", "NOVORAPID", "TRESIBA", "LEVEMIR", 
                "LANTUS", "APIDRA", "HUMALOG", "ACTARAPID", "HUMULINE", "NOVOMIX", 
                "MIXTARD"
    )

    # ANTICOAG
    blood_thinners <- c("acetylsalicylzuur", "MIGRAFIN", "ASPIRINE", "DUOPLAVIN", "ASCAL", 
                        "CARBASALAATCALCIUM", "dipyridamol", "PERSANTIN", "clopidogrel", 
                        "GREPID", "ISCOVER", "PLAVIX", "apixaban", "ELIQUIS", "dabigatran", 
                        "PRADAXA", "edoxaban", "LIXIANA", "rivaroxaban", "XARELTO", 
                        "acenocoumarol", "SINTROM", "fenprocoumon", "MARCOUMAR"
    )

    # PPI
    ppi <- c("omeprazol", "LOSEC", "LOSECOSAN", "OMECAT", "esomeprazol", "NEXIUM", 
            "lansoprazol", "PREZAL", "pantoprazol", "PANTOZOL", "rabeprazol", "PARIET"
    )

    # H2 ANTAGONISTS
    h2_antagonists <- c("cimetidine", "famotidine", "nizatidine", "ZANTAC"
    )

    # MUCOSAL PROTECTANTS
    mucosal_protectants <- c("misoprostol", "CYTOTEC", "sucralfaat"
    )

    # ANTACIDS
    antacids <- c("algeldraat", "ANTAGEL", "GASTILOX", "MAALOX", "alginezuur", "GAVISCON", 
                "aluminumhydroximag.carb", "ca.carbonaat_mg.carbonaat", "RENNIE", 
                "magnesiumhydroxide"
    )

    # IRON PREPARATIONS
    iron_preparations <- c("ferrochloride", "FERROCHLORIDEDRANK", "ferrofumaraat", "ferrogluconaat", 
                            "LOSFERRON", "ferrosulfaat", "ferrioxidesaccharaat", "FERRACIN", 
                            "ferro", "ferrioxidesaccharaat", "ijzerisomaltoside.1000", "MONOFER", 
                            "ijzerdexrancomplex"
    )

    # CALCIUM REGULATORS
    calcium_regulators <- c("calcitonine", "cinacalcet", "MIMPARA", "denosumab", "PROLIA", 
                            "XGEVA", "etelcalcetide", "PARSABIV", "parathyroidhormoon", 
                            "NATPAR", "strontiumranelaat", "PROTELOS", "teriparatide", "FORSTEO"
    )

    # EPO
    epo <- c("darbepoetine", "ARANESP", "epoetine_alfa", "BINOCRIT", "EPREX", 
            "epoetine_beta", "NEORECORMON", "epoetine_zeta", "RETACRIT", "mircera"
    )

    # BENZODIAZEPINE
    benzodiazepine <- c("alprazolam", "xanax", "bromazepam", "brotizolam", "clobazam", 
                        "FRISIUM", "clorazepinezuur", "TRANXENE", "diazepam", "STESOLID", 
                        "flunitrazepam", "flurazepam", "loprazolam", "lorazepam", "TEMESTA", 
                        "lormetazepam", "midazolam", "OZALIN", "nitrazepam", "oxazepam", 
                        "SERESTA", "prazepam", "remimazolam", "temazepam", "zolpidem", 
                        "ZOLPIDEM", "zopiclon", "ZOPICLON"
    )

    # ANTIBIOTICS
    antibiotics <- c("CIPROFLOXACINE", "CIPROXIN", "LEVOFLOXACINE", "TAVANIC", 
                    "MOXIFLOXACINE", "AVELOX", "norfloxacine", "ofloxacine", "amoxicilline", 
                    "AMOXICILLINE", "AMOXICILLINE_CLAVULAANZUUR", "AUGMENTIN", "BENZATHINEBENZYLPENICILLINE", 
                    "benyzlpenicilline", "NATRIUMBENZYLPENICILLINE", "FENETICILLINE", 
                    "BROXIL", "FENOXYMETHYLPENICILLINE", "ACIPEN-V", "FLUCLOXACILLINE", 
                    "FLOXAPEN", "DEMECLOCYCLINE", "LEDERMYCIN", "DOXYCYCLINE", "DOXY", 
                    "EFRACEA", "VIBRAMYCIN", "MINOCYCLINE", "TETRACYCLINE", "TETRACYCLINEMONDSPOELING", 
                    "TIGECYCLINE", "TYGACIL", "CEFTRIAXON", "CEFTAZIDIM", "CEFUROXIM", 
                    "CEFTIBUTEN", "CEFOTAXIM", "CEFACLOR", "CECLOR", "CEFALEXINE", 
                    "KEFORAL", "CEFAMANDOL", "MANDOL", "CEFTAROLINEFOSAMIL", "ZINFORO", 
                    "CEFUROXIMAXETIL", "ZINNAT", "CEFAZOLINE", "CEFAZOLINE", "KEFZOL", 
                    "IMIPENEM", "ERTAPENEM", "INVANZ", "MEROPENEM", "MERONEM", "AMIKACINE", 
                    "GENTAMICINE", "GARACOL", "TOBRAMYCINE", "OBRACIN", "AZITROMYCINE", 
                    "ZITHROMAX", "CLARITROMYCINE", "KLACID", "ERYTROMYCINE", "ROXITROMYCINE", 
                    "RIFABUTINE", "MYCOBUTIN", "RIFAMPICINE", "RIFADIN", "RIFAXIMINE", 
                    "XIFAXAN", "KETOCONAZOL", "KETOCONAZOLE", "MICONAZOL", "DAKTARIN", 
                    "COTRIMOXAZOL", "BACTRIMEL", "TRIMETHOPRIM", "ROKIPRIM", "SULFADIAZINE", 
                    "LINEZOLID", "ZYVOXID", "TEDIZOLID", "SIVEXTRO"
    )

    group_names <- c('immunosuppressives', 'vitamin_d', 'calcium_antagonists', 'betablockers', 
                    'ace_inhibitors', 'arb', 'alpha_blockers', 'loop_diuretics', 
                    'thiazide_diuretics', 'potassium_sparing_diuretics', 
                    'cholesterol_lowering', 'blood_glucose', 'insulin', 
                    'blood_thinners', 'ppi', 'h2_antagonists', 'mucosal_protectants', 
                    'antacids', 'iron_preparations', 'calcium_regulators', 'epo', 
                    'benzodiazepine', 'antibiotics'
    )


    # Create an empty dataframe with the same number of rows as KTR_D
    meds_df <- as.data.frame(matrix(0, nrow = nrow(ktr_d), ncol = length(group_names)))
    colnames(meds_df) <- group_names

    # Convert medication text field to lowercase
    medications_lower <- tolower(ktr_d$opm_medicatie)
    medications_lower[is.na(medications_lower)] <- "" 

    for (group in group_names) {
    meds <- get(group)  # Directly get the vector of medication names
    meds_lower <- tolower(meds)  # Convert medication list to lowercase for case-insensitive matching
    
    meds_df[[group]] <- as.integer(sapply(medications_lower, function(med_list) any(grepl(paste(meds_lower, collapse = "|"), med_list))))
    }

    # Extract total protein
    total_protein <- as.numeric(ktr_d$total_protein)


    # Get donor type
    donor_type <- as.numeric(as.character(ktr_d$tddbddcd))
    donor_type <- factor(ifelse(donor_type == 0, "DCD", ifelse(donor_type == 1, "DBD", "Living")))

    # Save processed data
    clinical_data_processed <- data.frame(
        ID = as.character(ktr_d$dlnr),
        status = status,
        time_to_event_days = time_to_event_days,
        time_to_visit_days = time_to_visit_days,
        visit_date = visit_date,
        tx_date = tx_date,
        donor_type = donor_type,
        sex = sex,
        age = age,
        bmi = bmi,
        eGFR_creat = egfr_creat,
        eGFR_cys = egfr_cys,
        total_protein = total_protein,
        batch = factor(samples_d$batch),
        meds_df
    )

    # Remove samples with negative time to event
    time_neg_idx <- which(clinical_data_processed$time_to_event_days < 0)
    if (length(time_neg_idx) > 0) {
        proteins_quant_norm <- proteins_quant_norm[-time_neg_idx, ]
        clinical_data_processed <- clinical_data_processed[-time_neg_idx, ]
    }

    return(
        list(
            proteins_normalized = proteins_quant_norm,
            proteins_metadata = proteins_metadata,
            clinical_data_processed = clinical_data_processed
        )
    )
}


run_de_analysis <- function(proteins_data, proteins_metadata, clinical_data) {
    # Transpose proteins_data for limma
    proteins_data <- as.data.frame(t(proteins_data))

    # set row names to protein group ids
    rownames(proteins_metadata) <- proteins_metadata$protein_group_id

    # Extract relevant clinical vars
    status <- clinical_data$status                 
    time_to_event_days <- clinical_data$time_to_event_days
    batch <- clinical_data$batch
    bmi <- clinical_data$bmi
    sex <- clinical_data$sex
    age <- clinical_data$age
    log_total_protein <- log2(clinical_data$total_protein + 1)
    time_to_visit_days <- clinical_data$time_to_visit_days
    egfr_creat <- clinical_data$eGFR_creat
    egfr_cys <- clinical_data$eGFR_cys


    # Impute cysC and proteinuria
    impute_data <- clinical_data[, c("total_protein", "age", "bmi", "eGFR_creat", "eGFR_cys", 
                                    "batch", "sex", "time_to_visit_days")]
    impute_data <- data.frame(log_total_protein=log_total_protein,
                            age=age, bmi=bmi, eGFR_creat = egfr_creat,
                            eGFR_cys = egfr_cys, sex = sex,
                            time_to_visit_days = time_to_visit_days)
    imputed <- mice::mice(impute_data, method = "pmm", m = 10, maxit = 10, seed = 123)

    # Get all imputed datasets
    imputed_values <- mice::complete(imputed, "long")
    log_total_protein_imputed <- aggregate(imputed_values$log_total_protein, 
                                        by = list(imputed_values$.id), 
                                        FUN = median)$x

    egfr_cys_imputed <- aggregate(imputed_values$eGFR_cys, 
                                by = list(imputed_values$.id), 
                                FUN = median)$x

    # Define response variable
    variable <- factor(status, levels = c(0, 1), labels = c('Control', 'Graft_Failure'))

    # Construct design matrices
    design_creat <- model.matrix(~ variable + batch + age + sex + bmi + time_to_visit_days + egfr_creat + 0)
    design_cys <- model.matrix(~ variable + batch + age + sex + bmi + time_to_visit_days + egfr_cys_imputed + 0)
    design_creat_prot <- model.matrix(~ variable + batch + age + sex + bmi + time_to_visit_days + egfr_creat + log_total_protein_imputed + 0)
    design_cys_prot <- model.matrix(~ variable + batch + age + sex + bmi + time_to_visit_days + egfr_cys_imputed + log_total_protein_imputed + 0)

    # Run analysis
    results_creat <- run_limma_analysis(proteins_data, design_creat, "creat")
    results_creat_prot <- run_limma_analysis(proteins_data, design_creat_prot, "creat_prot")
    results_cys <- run_limma_analysis(proteins_data, design_cys, "cys")
    results_cys_prot <- run_limma_analysis(proteins_data, design_cys_prot, "cys_prot")

    # Update clinical data with imputed values
    clinical_data_imputed <- clinical_data
    clinical_data_imputed$log_total_protein_imputed <- log_total_protein_imputed
    clinical_data_imputed$eGFR_cys_imputed <- egfr_cys_imputed

    return(
        list(
            de_creat = results_creat,
            de_creat_prot = results_creat_prot,
            de_cys = results_cys,
            de_cys_prot = results_cys_prot,
            clinical_data_imputed = clinical_data_imputed
       )
    )
}


feature_selection <- function(proteins_data, clinical_data_imputed, n_splits, workers) {
    # Extract time and event status
    time <- as.numeric(clinical_data_imputed$time_to_event_days)
    event_status <- clinical_data_imputed$status

    # Run feature selection
    boruta_results <- boruta_feature_selection(proteins_data = proteins_data,
                                               time_var = time,
                                               event_status = event_status,
                                               n_bootstrap = n_splits,
                                               seed = 42,
                                               workers = workers)

    # Create signatures at different thresholds
    selected_proteins_percentage <- boruta_results$feature_counts / (n_splits/100)
    protein_signatures <- list(
        all = names(selected_proteins_percentage),
        threshold_20 = names(selected_proteins_percentage[selected_proteins_percentage > 20]),
        threshold_50 = names(selected_proteins_percentage[selected_proteins_percentage > 50]),
        threshold_80 = names(selected_proteins_percentage[selected_proteins_percentage > 80])
    )

    # Create frequency plot
    boruta_selected <- unlist(boruta_results$selected_features)
    boruta_selected <- boruta_selected[!(boruta_selected %in% c("time", "status"))]
    freq_df_boruta <- data.frame(protein = names(table(boruta_selected)), freq_selected = as.numeric(table(boruta_selected)))
    freq_df_boruta <- freq_df_boruta[order(freq_df_boruta$freq_selected, decreasing = TRUE), ]
    p <- plot_selection_frequency(selection_df = freq_df_boruta,
                                  title = "Boruta-Selected Proteins",
                                  n_bootstrap = n_splits,
                                  max_proteins = 40)



    return(
        list(
            boruta_raw_results = boruta_results,
            protein_signatures = protein_signatures,
            frequency_plot = p,
            frequency_table = freq_df_boruta
        )
    )
}


train_survival_models <- function(proteins_data, clinical_data_imputed, boruta_analysis_results, workers, run_sensitivity = FALSE, n_splits = 100) {
    # Convert categoricals to factors
    clinical_data_imputed$sex <- factor(clinical_data_imputed$sex)
    clinical_data_imputed$batch <- factor(clinical_data_imputed$batch)

    # Use Boruta-selected proteins
    protein_signatures <- boruta_analysis_results$protein_signatures
    proteomic_signature_20 <- protein_signatures$threshold_20

    # Extract raw boruta results
    boruta_results <- boruta_analysis_results$boruta_raw_results

    # Prepare clinical variables
    clinical_vars_creat <- c("age", "bmi", "sex", "eGFR_creat", "log_total_protein_imputed", "batch", "time_to_visit_days")
    clinical_vars_cys <- c("age", "bmi", "sex", "eGFR_cys_imputed", "log_total_protein_imputed", "batch", "time_to_visit_days")

    # Create df
    master_data <- data.frame(
        time = as.numeric(clinical_data_imputed$time_to_event_days),
        status = clinical_data_imputed$status,
        proteins_data,
        clinical_data_imputed
    )

    # Main model dataset
    data_20_creat <- master_data[, names(master_data) %in% c(proteomic_signature_20, clinical_vars_creat, "time", "status")]

    # Run main model
    main_model_results <- run_rsf_models(
        data = data_20_creat,
        clinical_vars = clinical_vars_creat,
        proteomic_signature = proteomic_signature_20,
        boruta_selection_results = boruta_results,
        seed = 1234123,
        workers = workers
    )

    # Initialize
    all_results <- list(
        main_model_creat_20 = main_model_results
    )

    # Only create sensitivity analysis datasets if requested
    if (run_sensitivity) {
        proteomic_signature_50 <- protein_signatures$threshold_50
        proteomic_signature_80 <- protein_signatures$threshold_80
        proteomic_signature_all <- protein_signatures$all

        data_50_creat <- master_data[, names(master_data) %in% c(proteomic_signature_50, clinical_vars_creat, "time", "status")]
        data_80_creat <- master_data[, names(master_data) %in% c(proteomic_signature_80, clinical_vars_creat, "time", "status")]
        data_all_creat <- master_data[, names(master_data) %in% c(proteomic_signature_all, clinical_vars_creat, "time", "status")]

        data_20_cys <- master_data[, names(master_data) %in% c(proteomic_signature_20, clinical_vars_cys, "time", "status")]
        data_50_cys <- master_data[, names(master_data) %in% c(proteomic_signature_50, clinical_vars_cys, "time", "status")]
        data_80_cys <- master_data[, names(master_data) %in% c(proteomic_signature_80, clinical_vars_cys, "time", "status")]
        data_all_cys <- master_data[, names(master_data) %in% c(proteomic_signature_all, clinical_vars_cys, "time", "status")]

        sensitivity_results <- list()
        
        # Creatinine-based models
        sensitivity_results$model_creat_50 <- run_rsf_models(
          data = data_50_creat,
          clinical_vars = clinical_vars_creat,
          proteomic_signature = proteomic_signature_50,
          boruta_selection_results = boruta_results,
          seed = 1234123,
          workers = workers)
        
        sensitivity_results$model_creat_80 <- run_rsf_models(
          data = data_80_creat,
          clinical_vars = clinical_vars_creat,
          proteomic_signature = proteomic_signature_80,
          boruta_selection_results = boruta_results,
          seed = 1234123,
          workers = workers)

        sensitivity_results$model_creat_all <- run_rsf_models(
          data = data_all_creat,
          clinical_vars = clinical_vars_creat,
          proteomic_signature = proteomic_signature_all,
          boruta_selection_results = boruta_results,
          seed = 1234123,
          workers = workers)
        
        # Cystatin C-based models
        sensitivity_results$model_cys_20 <- run_rsf_models(
          data = data_20_cys,
          clinical_vars = clinical_vars_cys,
          proteomic_signature = proteomic_signature_20,
          boruta_selection_results = boruta_results,
          seed = 1234123,
          workers = workers)
        
        sensitivity_results$model_cys_50 <- run_rsf_models(
          data = data_50_cys,
          clinical_vars = clinical_vars_cys,
          proteomic_signature = proteomic_signature_50,
          boruta_selection_results = boruta_results,
          seed = 1234123,
          workers = workers)
        
        sensitivity_results$model_cys_80 <- run_rsf_models(
          data = data_80_cys,
          clinical_vars = clinical_vars_cys,
          proteomic_signature = proteomic_signature_80,
          boruta_selection_results = boruta_results,
          seed = 1234123,
          workers = workers)
        
        sensitivity_results$model_cys_all <- run_rsf_models(
          data = data_all_cys,
          clinical_vars = clinical_vars_cys,
          proteomic_signature = proteomic_signature_all,
          boruta_selection_results = boruta_results,
          seed = 1234123,
          workers = workers)
        
        # Combine all results
        all_results$sensitivity_models <- sensitivity_results
    }
    return(all_results)
}


create_fs_frequency_plot <- function(main_model_results, n_splits) {
  freq_df <- extract_selected_proteins(main_model_results)
  frequency_plot <- plot_selection_frequency(
    selection_df = freq_df,
    title = "Forward-Selected Proteins",
    n_bootstrap = n_splits,
    max_proteins = 40
  )
  return(frequency_plot)
}


# Paired sign-flip permutation test
run_permutations <- function(survival_model_results, boruta_analysis_results, proteins_data, clinical_data, proteomic_signature, n_permutations) {
    # Extract the list of fitted models
    model_list <- lapply(survival_model_results, function(x) x$models)

    # Extract the training indices from the boruta results
    train_indices <- boruta_analysis_results$boruta_raw_results$train_indices

    # Subset proteins to only the selected signature
    proteins_data <- proteins_data[, proteomic_signature, drop = FALSE]

    # Prepare survival components
    time <- as.numeric(clinical_data$time_to_event_days)
    event_status <- clinical_data$status
    clinical_vars <- c("age", "bmi", "sex", "eGFR_creat", "log_total_protein_imputed", "batch", "time_to_visit_days")

    # Create combined dataset
    master_data <- data.frame(
        time = time,
        status = event_status,
        proteins_data,
        clinical_data[, clinical_vars]
    )

    # Run permutation test
    perm_results <- run_permutation_tests(
        model_list = model_list,
        data_mat = master_data,
        train_indices = train_indices,
        time = time,
        status = event_status,
        proteomic_signature = proteomic_signature,
        clinical_parameters = clinical_vars,
        B_perm = n_permutations,
        na_mode = 'knn'
    )
    return(perm_results)
}


# Manuscript figures
generate_manuscript_figures <- function(
    de_results_list,
    boruta_analysis_results,
    survival_model_results_main,
    permutation_results,
    proteins_data,
    clinical_data_imputed,
    string_mapping_file,
    n_splits,
    n_permutations,
    out_dir = here::here("results","manuscript","figures")){
  
  suppressPackageStartupMessages({
    library(ggplot2); library(ggrepel); library(cowplot)
    library(ggpubr);  library(limma);   library(survival)
    library(dplyr);   library(viridis); library(contsurvplot)
  })
  
  # guard against implicit plotting in non-interactive session
  if (!interactive()) {
    dummy_pdf <- file.path(tempdir(), "._dummy_graphics_device.pdf")
    grDevices::pdf(dummy_pdf)
    on.exit({
      try(grDevices::dev.off(), silent = TRUE)
      try(unlink(dummy_pdf, force = TRUE), silent = TRUE)
    }, add = TRUE)
  }
  
  # theme
  FS <- 16
  manuscript_theme <- theme_bw(base_size = FS) +
    theme(
      panel.grid.minor = element_blank(),
      panel.grid.major = element_blank(),
      panel.border     = element_blank(),
      axis.title       = element_text(size = FS, face = "bold"),
      axis.text        = element_text(size = FS - 2, colour = "black"),
      legend.text      = element_text(size = FS - 2),
      legend.title     = element_text(size = FS - 1, face = "bold"),
      plot.title       = element_blank(),
      plot.margin      = margin(8, 8, 8, 8),
      axis.line = element_line(color = "black"),
    )
  theme_set(manuscript_theme)
  
  # i/o
  ensure_dir_exists <- function(path) { dir.create(path, recursive = TRUE, showWarnings = FALSE); path }
  out_dir <- ensure_dir_exists(out_dir)
  
  # STRING mapper
  strmap <- tryCatch(read.csv(string_mapping_file), error = function(e) NULL)
  relabel <- function(x){
    if (is.null(strmap)) return(x)
    idx <- match(x, strmap$myprotein)
    ifelse(is.na(idx), x, strmap$string_name[idx])
  }
  
  # ------------ FIGURE 2: volcano + boruta frequency + forward selection frequency
  
  # Volcano from DE (creat_prot)
  de_tab <- de_results_list$de_creat_prot
  de_tab$hgnc_symbol <- relabel(de_tab$hgnc_symbol)
  vol_p <- create_volcano_plot(
    de_results   = de_tab,
    correction_type = "creat_prot",
    p_threshold  = 0.05,
    fc_threshold = log2(1.5)
  ) + theme(legend.position = "inside",
            legend.position.inside = c(0.2, 0.2),
            legend.title = element_blank())
  
  # Boruta frequency
  boruta_freq <- boruta_analysis_results$frequency_table
  boruta_freq$protein <- relabel(boruta_freq$protein)
  boruta_p <- plot_selection_frequency(
    selection_df = boruta_freq,
    title = element_blank(),
    n_bootstrap = n_splits,
    max_proteins = 40
  )
  
  # Forward-selection frequency
  fsel_freq <- extract_selected_proteins(survival_model_results_main)
  fsel_freq$protein <- relabel(fsel_freq$protein)
  forward_p <- plot_selection_frequency(
    selection_df = fsel_freq,
    title = element_blank(),
    n_bootstrap = n_splits,
    max_proteins = 40
  ) + ylim(0, min(n_splits, max(fsel_freq$freq_selected, na.rm = TRUE)))
  
  fig2 <- plot_grid(
    vol_p,
    plot_grid(boruta_p, forward_p, ncol = 2, labels = c("B","C"), label_size = FS+6),
    ncol = 1,
    labels = "A",
    label_size = FS+6,
    rel_heights = c(0.4, 0.6)
  )
  f_fig2 <- file.path(out_dir, "Figure2.pdf")
  ggsave(f_fig2, fig2, width = 14, height = 14, dpi = 600)
  
  
  # ------------ FIGURE 3: forest + PCA + survival heatmaps
  # Panel A: forest for significant DE (creat_prot)
  de_sig <- de_tab[de_tab$significance != "Not Significant", ]
  if (!all(c("CI.L","CI.R") %in% names(de_sig))) {
    stop("CI.L / CI.R not found in DE table. Ensure run_limma_analysis(confint=TRUE).")
  }
  plot_data <- de_sig %>%
    mutate(
      display_name = hgnc_symbol,
      CI_low  = CI.L,
      CI_high = CI.R,
      Regulation = ifelse(logFC > 0, "Upregulated", "Downregulated")
    )
  panel_a <- ggplot(plot_data, aes(x = logFC, y = reorder(display_name, logFC))) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey") +
    geom_errorbarh(aes(xmin = CI_low, xmax = CI_high, color = Regulation), height = 0.2, linewidth = 1) +
    geom_point(aes(color = Regulation), size = 3) +
    labs(title = "", x = bquote(bold(Log[2] ~ "Fold Change (95% CI)")), y = NULL) +
    scale_color_manual(values = c("Upregulated" = "#D62728", "Downregulated" = "#1F77B4")) +
    theme(legend.position = "none", axis.title.x = element_text(face = "bold"))
  
  
  
  # PCA (batch/covariate adjusted, with % variance & 95% ellipse)
  sig20 <- intersect(boruta_analysis_results$protein_signatures$threshold_20, colnames(proteins_data))
  X <- proteins_data[, sig20, drop = FALSE]
  
  # impute
  if (anyNA(X)) {
    imp <- mice::mice(as.data.frame(X), m = 10, method = "pmm", maxit = 5, printFlag = FALSE)
    comps <- mice::complete(imp, "all")
    arr <- array(NA_real_, dim = c(nrow(X), ncol(X), length(comps)))
    for (i in seq_along(comps)) arr[,,i] <- as.matrix(comps[[i]])
    X <- apply(arr, c(1, 2), stats::median)
    X <- as.matrix(X)
  }
  # drop zero-variance features
  if (ncol(X) > 0) {
    keep <- apply(X, 2, function(v) stats::sd(v, na.rm = TRUE) > 0)
    X <- X[, keep, drop = FALSE]
  }
  stopifnot(ncol(X) >= 2)
  
  
  sex_num <- if (is.factor(clinical_data_imputed$sex)) as.numeric(clinical_data_imputed$sex) - 1 else as.numeric(clinical_data_imputed$sex)
  covar <- with(clinical_data_imputed, data.frame(
    age, sex = sex_num, bmi, eGFR_creat, log_total_protein_imputed, time_to_visit_days
  ))
  
  X_adj <- t(limma::removeBatchEffect(t(X),
                                      covariates = as.matrix(covar),
                                      batch = factor(clinical_data_imputed$batch),
                                      group = factor(clinical_data_imputed$status)))
  
  pca_res <- prcomp(X_adj, scale. = TRUE)
  pca_df <- data.frame(
    PC1 = pca_res$x[,1],
    PC2 = pca_res$x[,2],
    Status = factor(clinical_data_imputed$status, levels = c(0,1), labels = c("No DCGF","DCGF"))
  )
  panel_b_full <- ggplot(pca_df, aes(PC1, PC2, color = Status)) +
    geom_point(alpha = 0.8, size = 2.5) +
    stat_ellipse(geom = "polygon", level = 0.95, linewidth = 0.1, aes(fill = Status, color = Status), alpha = 0.2) +
    labs(
      title = "",
      x = paste0("PC1 (", round(summary(pca_res)$importance[2,1] * 100, 1), "%)"),
      y = paste0("PC2 (", round(summary(pca_res)$importance[2,2] * 100, 1), "%)")
    ) +
    theme(legend.position = "right")
  
  # grab PCA legend for side column & strip from panel
  .get_plot_component <- function(p, name_pattern = "guide-box"){
    g <- ggplotGrob(p); ids <- grep(name_pattern, vapply(g$grobs, function(z) z$name %||% "", character(1)))
    if (length(ids)) g$grobs[[ids[1]]] else NULL
  }
  pca_legend <- .get_plot_component(panel_b_full, "guide-box")
  panel_b    <- panel_b_full + theme(legend.position = "none")
  
  key_proteins <- list(
    confounded_hits  = c("B2M", "PTGDS", "CST3", "LRFN1"),
    independent_hits = c("APOL1", "APOC1", "PON3", "LBP")
  )
  names(proteins_data) <- relabel(names(proteins_data))
  combined_data <- cbind(clinical_data_imputed, proteins_data[, unique(unlist(key_proteins)), drop = FALSE])
  combined_data$sex   <- factor(combined_data$sex, levels = c(0,1), labels = c("Female","Male"))
  combined_data$batch <- factor(combined_data$batch)
  
  make_heatmap <- function(protein_name, formula_rhs = NULL, resolution = 50){
    if (!protein_name %in% names(combined_data)) return(NULL)
    f <- if (is.null(formula_rhs)) {
      as.formula(paste0("Surv(time_to_event_days, status) ~ ", protein_name))
    } else {
      as.formula(paste0("Surv(time_to_event_days, status) ~ ", protein_name, " + ", formula_rhs))
    }
    m <- survival::coxph(f, data = combined_data, x = TRUE)
    horizon <- seq(min(m$x[,1], na.rm = TRUE), max(m$x[,1], na.rm = TRUE), length.out = resolution)
    contsurvplot::plot_surv_heatmap(
      time   = "time_to_event_days",
      status = "status",
      variable = protein_name,
      data   = combined_data,
      model  = m,
      horizon = horizon,
      contour_lines = TRUE,
      contour_labels = TRUE,
      contour_label_size = 3.5
    ) +
      viridis::scale_fill_viridis(option = "B", limits = c(0,1)) +
      labs(title = protein_name, x = "Time to Graft Failure (Days)", y = "Normalized Abundance",
           fill = bquote(bold("Survival\nProbability")))
  }
  
  unadj_plots <- Filter(Negate(is.null), lapply(key_proteins$confounded_hits,  make_heatmap))
  adj_rhs <- "age + sex + bmi + eGFR_creat + log_total_protein_imputed + time_to_visit_days + batch"
  adj_plots  <- Filter(Negate(is.null), lapply(key_proteins$independent_hits, function(p) make_heatmap(p, adj_rhs)))
  
  
  if (!length(unadj_plots) || !length(adj_plots)) {
    stop("Heatmap panels could not be generated (missing proteins or model failure).")
  }
  
  # one heatmap legend for the side column
  shared_heatmap_legend <- .get_plot_component(unadj_plots[[1]], "guide-box")
  
  # strip legends, set x in years and replicate y-limits per panel
  plots_for_grid <- lapply(c(unadj_plots, adj_plots), function(p){
    d <- p$data
    yr <- range(d$cont, na.rm = TRUE)
    if (any(!is.finite(yr))) yr <- c(0,1)  # fallback to avoid Inf/NA crash
    p +
      theme(legend.position = "none",
            axis.title.x = element_blank(),
            axis.title.y = element_blank(),
            axis.text.x  = element_text(angle = 0, hjust = 0.5, size = FS - 2),
            axis.text.y  = element_text(angle = 0, hjust = 0.5, size = FS - 2)) +
      scale_x_continuous(n.breaks = 6, labels = function(x) round(x / 365)) +
      coord_cartesian(xlim = c(200, 2700), ylim = yr)
  })
  
  heatmap_grid <- cowplot::plot_grid(
    plotlist = plots_for_grid,
    nrow = 2,
    labels = c("C",
               rep(" ", length(unadj_plots)-1),
               "D",
               rep(" ", length(adj_plots)-1)),
    byrow = TRUE, align = "v", axis = "l",
    label_size = FS + 2, label_fontface = "bold"
  )
  
  y_title_heatmaps <- cowplot::ggdraw() + cowplot::draw_label("Normalized Abundance", fontface = 'bold', angle = 90, size = FS)
  x_title_heatmaps <- cowplot::ggdraw() + cowplot::draw_label("Time-to-DCGF (years)",  fontface = 'bold', size = FS)
  x_title_heatmaps <- cowplot::plot_grid(NULL, x_title_heatmaps, ncol = 2, rel_widths = c(0.05, 1))
  
  bottom_row <- cowplot::plot_grid(y_title_heatmaps, heatmap_grid, ncol = 2, rel_widths = c(0.05, 1))
  bottom_row <- cowplot::plot_grid(bottom_row, x_title_heatmaps, ncol = 1, rel_heights = c(1, 0.05))
  
  top_row <- cowplot::plot_grid(panel_a, panel_b, ncol = 2,
                                labels = c("A","B"), label_size = FS + 2, label_fontface = "bold")
  legend_panel <- cowplot::plot_grid(pca_legend, shared_heatmap_legend, ncol = 1, align = "v", greedy = FALSE, scale = 5)
  
  top_row_scaled <- cowplot::plot_grid(NULL, top_row, nrow = 1, rel_widths = c(.05, 1))
  main_content   <- cowplot::plot_grid(top_row_scaled, bottom_row, ncol = 1, rel_heights = c(0.8, 1))
  
  figure3 <- cowplot::plot_grid(main_content, legend_panel, ncol = 2, rel_widths = c(1, 0.1))
  f_fig3  <- file.path(out_dir, "Figure3.pdf")
  ggsave(f_fig3, figure3, width = 14, height = 10, dpi = 600)
  
  
  # ------------ FIGURE 4: performance difference box + perm histograms
  
  # Collect raw metric vectors
  get_vec <- function(what, model) .get_metric_vec(survival_model_results_main, model, what)
  df_cindex <- rbind(
    data.frame(model="Clinical",  value=get_vec("c_index","clinical")),
    data.frame(model="Proteomic", value=get_vec("c_index","proteomic")),
    data.frame(model="Combined",  value=get_vec("c_index","combined"))
  )
  df_crps <- rbind(
    data.frame(model="Clinical",  value=get_vec("crps","clinical")),
    data.frame(model="Proteomic", value=get_vec("crps","proteomic")),
    data.frame(model="Combined",  value=get_vec("crps","combined"))
  )

  # ensure consistent order
  lvl <- c("Clinical","Proteomic","Combined")
  df_cindex$model <- factor(df_cindex$model, levels = lvl)
  df_crps$model   <- factor(df_crps$model,   levels = lvl)
  
  # add split ids so rows align across models
  df_cindex$split_id <- ave(df_cindex$value, df_cindex$model, FUN = seq_along)
  df_crps$split_id   <- ave(df_crps$value,   df_crps$model,   FUN = seq_along)
  
  # pull aligned vectors by split_id
  c_clin <- df_cindex$value[df_cindex$model == "Clinical"  ][order(df_cindex$split_id[df_cindex$model == "Clinical"  ])]
  c_prot <- df_cindex$value[df_cindex$model == "Proteomic" ][order(df_cindex$split_id[df_cindex$model == "Proteomic" ])]
  c_comb <- df_cindex$value[df_cindex$model == "Combined"  ][order(df_cindex$split_id[df_cindex$model == "Combined"  ])]
  
  r_clin <- df_crps$value[df_crps$model == "Clinical"  ][order(df_crps$split_id[df_crps$model == "Clinical"  ])]
  r_prot <- df_crps$value[df_crps$model == "Proteomic" ][order(df_crps$split_id[df_crps$model == "Proteomic" ])]
  r_comb <- df_crps$value[df_crps$model == "Combined"  ][order(df_crps$split_id[df_crps$model == "Combined"  ])]
  
  # build long delta frames
  comparisons <- c("Combined - Clinical","Proteomic - Clinical","Combined - Proteomic")

  pal <- c(
    "Combined - Clinical"  = "#0072B2",
    "Proteomic - Clinical" = "#009E73",
    "Combined - Proteomic" = "#D55E00"
  )
  
  df_cindex_delta <- data.frame(
    comparison = factor(rep(comparisons, each = length(c_clin)), levels = comparisons),
    delta      = c(c_comb - c_clin,
                   c_prot - c_clin,
                   c_comb - c_prot)
  )
  
  df_crps_delta <- data.frame(
    comparison = factor(rep(comparisons, each = length(r_clin)), levels = comparisons),
    delta      = c(r_comb - r_clin,
                   r_prot - r_clin,
                   r_comb - r_prot)
  )
  
  # permutation p-value
  star  <- function(p) if (p < 1e-3) "***" else if (p < 1e-2) "**" else if (p < 5e-2) "*" else "n.s."
  pvals <- permutation_results$p.value
  stars_c <- data.frame(
    comparison = factor(comparisons, levels = comparisons),
    label      = c(star(pvals["comb_clin_cindex"]),
                   star(pvals["prot_clin_cindex"]),
                   star(pvals["comb_prot_cindex"]))
  )
  ymax_c <- max(df_cindex_delta$delta, na.rm = TRUE)
  stars_c$y <- ymax_c + 0.01
  
  cindex_plot <- ggplot(df_cindex_delta, aes(comparison, delta, fill = comparison)) +
    geom_boxplot(width = 0.6, notch = TRUE, outlier.alpha = 0.25) +
    geom_hline(yintercept = 0, linetype = "dashed") +
    scale_fill_manual(values = pal) +
    labs(x = NULL, y = expression(Delta*"C-Index")) +
    guides(fill = "none") +
    expand_limits(y = ymax_c + 0.015) +
    geom_text(data = stars_c, aes(x = comparison, y = y, label = label),
              inherit.aes = FALSE, fontface = "bold", size = 4) +
    theme(
      axis.line    = element_blank(),
      axis.text.x  = element_blank(),
      axis.ticks.x = element_blank()
    )
  
  # CRPS
  stars_r <- data.frame(
    comparison = factor(comparisons, levels = comparisons),
    label      = c(star(pvals["comb_clin_crps"]),
                   star(pvals["prot_clin_crps"]),
                   star(pvals["comb_prot_crps"]))
  )
  xlab_short <- c(
    "Combined - Clinical"  = "Comb-Clin",
    "Proteomic - Clinical" = "Prot-Clin",
    "Combined - Proteomic" = "Comb-Prot"
  )
  ymax_r <- max(df_crps_delta$delta, na.rm = TRUE)
  stars_r$y <- ymax_r + 0.007
  
  crps_plot <- ggplot(df_crps_delta, aes(comparison, delta, fill = comparison)) +
    geom_boxplot(width = 0.6, notch = TRUE, outlier.alpha = 0.25) +
    geom_hline(yintercept = 0, linetype = "dashed") +
    scale_fill_manual(values = pal) +
    labs(x = NULL, y = expression(Delta*"CRPS")) +
    guides(fill = "none") +
    expand_limits(y = ymax_r + 0.01) +
    geom_text(data = stars_r, aes(x = comparison, y = y, label = label),
              inherit.aes = FALSE, fontface = "bold", size = 4) +
    scale_x_discrete(labels = xlab_short) +
    theme(
      axis.line    = element_blank(),
      axis.text.x  = element_text(angle = 0, hjust = 0.5, size = FS - 2)
    )
  
  # Null histograms
  make_perm_hist <- function(null_vec, obs_val, p_val, label_txt, accent_col){
    # center the nulls and the observed by the same mean
    mu <- mean(null_vec, na.rm = TRUE)
    df <- data.frame(diff = null_vec - mu)
    obs_centered <- obs_val - mu
    
    # formatting
    fmt_delta <- function(x) sprintf("%.3f", x)
    fmt_p_plotmath <- function(p){
      if (is.na(p)) return("paste('p = NA')")
      if (p < 0.001) return("p < 0.001")
      if (p < 0.01)  return(paste0("paste('p = ', '", sprintf('%.3f', p), "')"))
      paste0("paste('p = ', '", sprintf('%.2f', p), "')")
    }
    
    delta_line <- paste0("paste(Delta[obs], ' = ', '", fmt_delta(obs_val), "')")
    p_line     <- fmt_p_plotmath(p_val)
    badge_expr <- paste0("atop(", delta_line, ", ", p_line, ")")
    
    ggplot(df, aes(x = diff)) +
      geom_histogram(bins = 20, fill = "grey85", color = "black", alpha = 0.8) +
      geom_vline(xintercept = obs_centered, color = accent_col, linewidth = 1.5, linetype = "dashed") +
      theme_minimal(base_size = FS) +
      theme(
        plot.title = element_blank(),
        axis.title = element_blank(),
        axis.text  = element_blank(),
        axis.ticks = element_blank(),
        panel.grid = element_blank(),
        axis.line  = element_blank()
      ) +
      annotate("text", x = -Inf, y = Inf, label = label_txt,
               hjust = 0, vjust = 2, fontface = "bold", size = 3) +
      annotate("label", x = Inf, y = Inf, label = badge_expr, parse = TRUE,
               hjust = 1.1, vjust = 1.1, size = 3.3,
               label.size = 0.4, label.r = grid::unit(4, "pt"),
               color = accent_col, fill = "white") +
      coord_cartesian(clip = "off")
  }
  
  perm <- permutation_results$perm
  p_cc <- make_perm_hist(perm["comb_clin_cindex",], 
                         permutation_results$statistic["comb_clin_cindex"], 
                         pvals["comb_clin_cindex"],
                         "Combined - Clinical",
                         pal["Combined - Clinical"])
  p_pc <- make_perm_hist(perm["prot_clin_cindex",], 
                         permutation_results$statistic["prot_clin_cindex"], 
                         pvals["prot_clin_cindex"],
                         "Proteomic - Clinical",
                         pal["Proteomic - Clinical"])
  p_cp <- make_perm_hist(perm["comb_prot_cindex",],  
                         permutation_results$statistic["comb_prot_cindex"], 
                         pvals["comb_prot_cindex"],
                         "Combined - Proteomic",
                         pal["Combined - Proteomic"])
  
  pr_cc <- make_perm_hist(perm["comb_clin_crps",],   
                          permutation_results$statistic["comb_clin_crps"], 
                          pvals["comb_clin_crps"],
                          "Combined - Clinical",
                          pal["Combined - Clinical"])
  pr_pc <- make_perm_hist(perm["prot_clin_crps",],   
                          permutation_results$statistic["prot_clin_crps"], 
                          pvals["prot_clin_crps"],
                          "Proteomic - Clinical",
                          pal["Proteomic - Clinical"])
  pr_cp <- make_perm_hist(perm["comb_prot_crps",],   
                          permutation_results$statistic["comb_prot_crps"], 
                          pvals["comb_prot_crps"],
                          "Combined - Proteomic",
                          pal["Combined - Proteomic"])
  
  fig4a <- cowplot::plot_grid(
    cindex_plot,
    cowplot::plot_grid(p_cc, p_pc, p_cp, ncol = 1),
    labels = c("A"), label_size = FS + 2,
    ncol = 2, rel_widths = c(2, 1)
  )
  fig4b <- cowplot::plot_grid(
    crps_plot,
    cowplot::plot_grid(pr_cc, pr_pc, pr_cp, ncol = 1),
    labels = c("B"), label_size = FS + 2,
    ncol = 2, rel_widths = c(2, 1)
  )
  fig4 <- cowplot::plot_grid(fig4a, fig4b, ncol = 1)
  
  f_fig4 <- file.path(out_dir, "Figure4.pdf")
  ggsave(f_fig4, fig4, width = 11, height = 8, dpi = 600)
  
  # Return file vector
  out_files <- c(f_fig2, f_fig3, f_fig4)
  out_files[!is.na(out_files) & file.exists(out_files)]
}


# Manuscript tables
generate_manuscript_tables <- function(
    de_results_list,
    survival_model_results_main,
    permutation_results,
    boruta_analysis_results,
    clinical_data_processed,
    string_mapping_file,
    n_splits,
    out_dir = here::here("results", "manuscript", "tables")
){
  suppressPackageStartupMessages({
    library(dplyr); library(gt); library(tableone); library(labelled)
  })
  # i/o
  ensure_dir <- function(p) { dir.create(p, recursive = TRUE, showWarnings = FALSE); p }
  ensure_dir(out_dir)
  
  # STRING mapping
  strmap <- tryCatch(read.csv(string_mapping_file), error = function(e) NULL)
  relabel <- function(x){
    if (is.null(strmap)) return(x)
    idx <- match(x, strmap$myprotein)
    ifelse(is.na(idx), x, strmap$string_name[idx])
  }
  
  # ------------------- Table 1: DE
  de_tab <- de_results_list$de_creat_prot

  sig_rows <- if ("significance" %in% names(de_tab)) {
    de_tab$significance != "Not Significant"
  } else {
    ("adj.P.Val" %in% names(de_tab)) && ("logFC" %in% names(de_tab)) &&
      (de_tab$adj.P.Val < 0.05 & abs(de_tab$logFC) > log2(1.5))
  }
  de_small <- de_tab[sig_rows, , drop = FALSE]
  if ("hgnc_symbol" %in% names(de_small)) {
    de_small$hgnc_symbol <- relabel(de_small$hgnc_symbol)
  } else if ("Gene" %in% names(de_small)) {
    de_small$Gene <- relabel(de_small$Gene)
    names(de_small)[names(de_small) == "Gene"] <- "hgnc_symbol"
  } else {
    de_small$hgnc_symbol <- rownames(de_small)
    de_small$hgnc_symbol <- relabel(de_small$hgnc_symbol)
  }
  if (!"adj.P.Val" %in% names(de_small) && "adj.P.Val" %in% names(de_tab)) {
    de_small$adj.P.Val <- de_tab$adj.P.Val[sig_rows]
  }
  de_tbl <- de_small %>%
    transmute(
      hgnc_symbol,
      logFC = round(logFC, 2),
      adj.P.Val = ifelse(adj.P.Val < 0.001, "<0.001", sprintf("%.3f", adj.P.Val)),
      Regulation = ifelse(logFC > 0, "Increased", "Decreased")
    ) %>%
    arrange(desc(abs(logFC))) %>%
    gt() %>%
    tab_header(
      title    = md("**Differential expression**"),
      subtitle = md("**Differentially abundant plasma proteins associated with DCGF**")
    ) %>%
    cols_label(
      hgnc_symbol = md("**Protein**"),
      logFC       = md("**Log\u2082 Fold Change**"),
      adj.P.Val   = md("**Adjusted p-value**"),
      Regulation  = md("**Regulation**")
    ) %>%
    tab_style(style = cell_text(color = "red"),
              locations = cells_body(columns = Regulation, rows = Regulation == "Increased")) %>%
    tab_style(style = cell_text(color = "blue"),
              locations = cells_body(columns = Regulation, rows = Regulation == "Decreased")) %>%
    tab_footnote(
      footnote = md("Proteins with FDR-adjusted p<0.05 and |FC|>1.5 after adjustment for age, sex, BMI, batch, post-Tx time, eGFR, proteinuria."),
      locations = cells_column_labels(columns = hgnc_symbol)
    ) %>%
    tab_options(table.font.size = 11, heading.title.font.size = 14, heading.subtitle.font.size = 12)
  f_de <- file.path(out_dir, "de_table.docx")
  gtsave(de_tbl, f_de)
  
  # ------------------- Table 2: Model performance
  fmt_ci <- function(x) sprintf("%.3f", x)
  ci_str <- function(v) {
    v <- as.numeric(v)
    med <- median(v, na.rm = TRUE)
    q   <- quantile(v, c(0.025, 0.975), na.rm = TRUE, names = FALSE)
    paste0(fmt_ci(med), " (", fmt_ci(q[1]), "-", fmt_ci(q[2]), ")")
  }
  get_vec <- function(what, model) .get_metric_vec(survival_model_results_main, model, what)
  
  mods <- c("Clinical", "Proteomic", "Combined")
  mkeys <- c("clinical", "proteomic", "combined")
  
  perf_df <- data.frame(
    Model   = mods,
    `C-index (95% CI)` = vapply(mkeys, function(m) ci_str(get_vec("c_index", m)), character(1)),
    `CRPS (95% CI)`    = vapply(mkeys, function(m) ci_str(get_vec("crps",    m)), character(1)),
    check.names = FALSE
  )
  
  # permutation p-values footnotes
  pval <- permutation_results$p.value
  fmt_p <- function(p){
    if (is.na(p)) return("")
    if (p < 0.001) "**p<0.001**" else if (p < 0.05) paste0("**p=", sprintf("%.3f**", p)) else paste0("p=", sprintf("%.3f", p))
  }
  
  perf_tbl <- perf_df %>%
    gt() %>%
    tab_header(
      title    = md("**Model performance**"),
      subtitle = md("**Predictive performance for DCGF (100 stratified train-test splits)**")
    ) %>%
    tab_footnote(md(paste0("Clinical vs. Proteomic: ", fmt_p(pval["prot_clin_cindex"]))),
                 locations = cells_body(columns = `C-index (95% CI)`, rows = Model == "Proteomic")) %>%
    tab_footnote(md(paste0("Clinical vs. Combined: ",  fmt_p(pval["comb_clin_cindex"]))),
                 locations = cells_body(columns = `C-index (95% CI)`, rows = Model == "Combined")) %>%
    tab_footnote(md(paste0("Proteomic vs. Combined: ", fmt_p(pval["comb_prot_cindex"]))),
                 locations = cells_body(columns = `C-index (95% CI)`, rows = Model == "Combined")) %>%
    tab_footnote(md(paste0("Clinical vs. Proteomic: ", fmt_p(pval["prot_clin_crps"]))),
                 locations = cells_body(columns = `CRPS (95% CI)`, rows = Model == "Proteomic")) %>%
    tab_footnote(md(paste0("Clinical vs. Combined: ",  fmt_p(pval["comb_clin_crps"]))),
                 locations = cells_body(columns = `CRPS (95% CI)`, rows = Model == "Combined")) %>%
    tab_footnote(md(paste0("Proteomic vs. Combined: ", fmt_p(pval["comb_prot_crps"]))),
                 locations = cells_body(columns = `CRPS (95% CI)`, rows = Model == "Combined")) %>%
    tab_options(table.font.size = 11, heading.title.font.size = 14, heading.subtitle.font.size = 12)
  f_perf <- file.path(out_dir, "model_performance.docx")
  gtsave(perf_tbl, f_perf)
  
  # ------------------- Table 3: Baseline characteristics
  clin <- clinical_data_processed
  
  # declare variables
  categoricals <- c("status","donor_type","sex","batch","immunosuppressives","vitamin_d",
                    "calcium_antagonists","betablockers","ace_inhibitors","arb","alpha_blockers",
                    "loop_diuretics","thiazide_diuretics","potassium_sparing_diuretics",
                    "cholesterol_lowering","blood_glucose","insulin","blood_thinners","ppi",
                    "h2_antagonists","mucosal_protectants","antacids","iron_preparations",
                    "calcium_regulators","epo","benzodiazepine","antibiotics")
  categoricals <- intersect(categoricals, names(clin))
  
  # Convert time variables days to years
  clin$time_to_visit_years <- round(clin$time_to_visit_days/364, 2)
  clin$time_to_event_years <- round(clin$time_to_event_days/364, 2)
  
  clin <- subset(clin, select = -c(time_to_visit_days, time_to_event_days))
  clin <- clin[, c(ncol(clin), ncol(clin)-1, 3:ncol(clin)-2)]
  
  # numeric normal vars
  numeric_normal <- intersect(c("age","bmi","eGFR_creat","eGFR_cys","total_protein"), names(clin))
  
  vars_all <- setdiff(names(clin), c("ID","id","visit_date","tx_date"))
  vars_all <- setdiff(vars_all, "status")  # status used as strata
  for (v in categoricals) clin[[v]] <- as.factor(clin[[v]])
  
  # pretty labels
  pretty_map <- c(
    status="Graft Failure", time_to_event_years="Follow-up time (years)", time_to_visit_years="Post-transplantation time (years)",
    donor_type="Donor Type", sex="Sex", age="Age", bmi="BMI", eGFR_creat="eGFR (Creatinine)",
    eGFR_cys="eGFR (Cystatin C)", total_protein="Total Protein", batch="Batch",
    immunosuppressives="Immunosuppressives", vitamin_d="Vitamin D", calcium_antagonists="Calcium Antagonists",
    betablockers="Betablockers", ace_inhibitors="ACE Inhibitors", arb="ARB", alpha_blockers="Alpha Blockers",
    loop_diuretics="Loop Diuretics", thiazide_diuretics="Thiazide Diuretics",
    potassium_sparing_diuretics="Potassium Sparing Diuretics", cholesterol_lowering="Cholesterol Lowering",
    blood_glucose="Blood Glucose", insulin="Insulin", blood_thinners="Blood Thinners", ppi="PPI",
    h2_antagonists="H2 Antagonists", mucosal_protectants="Mucosal Protectants", antacids="Antacids",
    iron_preparations="Iron Preparations", calcium_regulators="Calcium Regulators", epo="EPO",
    benzodiazepine="Benzodiazepine", antibiotics="Antibiotics"
  )
  common <- intersect(names(pretty_map), names(clin))
  labelled::var_label(clin[common]) <- unname(pretty_map[common])
  
  tbl1 <- CreateTableOne(
    vars       = intersect(vars_all, names(clin)),
    strata     = "status",
    data       = clin,
    factorVars = categoricals,
    addOverall = TRUE
  )
  t1 <- print(tbl1, catDigits = 2, contDigits = 2, pDigits = 3,
              quote = FALSE, noSpaces = TRUE, printToggle = FALSE,
              varLabels = TRUE, nonnormal = setdiff(vars_all, c(categoricals, numeric_normal)))
  
  # gt formatting
  total_n     <- nrow(clin)
  no_fail_n   <- sum(clin$status == 0, na.rm = TRUE)
  fail_n      <- sum(clin$status == 1, na.rm = TRUE)
  t1_df       <- as.data.frame(t1)
  t1_df$Variable <- rownames(t1_df)
  rownames(t1_df) <- NULL
  t1_df <- t1_df[, c("Variable","Overall","0","1","p")]
  t1_df <- t1_df[-1, , drop = FALSE]
  
  base_tbl <- t1_df %>%
    gt() %>%
    tab_header(
      title    = md("**Baseline characteristics**"),
      subtitle = md("**Patient characteristics at time of blood sampling**")
    ) %>%
    cols_label(
      Variable = md("**Characteristic**"),
      Overall  = md(paste0("**Overall (n = ", total_n, ")**")),
      `0`      = md(paste0("**No DCGF (n = ", no_fail_n, ")**")),
      `1`      = md(paste0("**DCGF (n = ", fail_n, ")**")),
      p        = md("**p-value**")
    ) %>%
    fmt_number(columns = c(Overall, `0`, `1`), decimals = 2) %>%
    fmt_number(columns = p, decimals = 3) %>%
    cols_align(align = "center", columns = c("Overall","0","1","p")) %>%
    sub_missing(columns = everything(), missing_text = "-") %>%
    tab_footnote(
      footnote = md("Mean (SD) for normal; median [IQR] for non-normal; n (%) for categorical."),
      locations = cells_column_labels(columns = Variable)
    ) %>%
    tab_footnote(
      footnote = md("p-values: t-test (normal), Wilcoxon (non-normal), Chi-square/Fisher (categorical). Two-sided, alpha=0.05"),
      locations = cells_column_labels(columns = p)
    ) %>%
    tab_options(table.font.size = 11, heading.title.font.size = 14, heading.subtitle.font.size = 12, data_row.padding = px(2))
  f_base <- file.path(out_dir, "baseline_characteristics.docx")
  gtsave(base_tbl, f_base)
  
  # ------------------- Table 4: Top Boruta features
  boruta_freq <- boruta_analysis_results$frequency_table
  boruta_freq$protein <- relabel(boruta_freq$protein)
  top_features <- boruta_freq %>%
    mutate(Selection_Percentage = 100 * freq_selected / n_splits) %>%
    filter(Selection_Percentage >= 20) %>%
    arrange(desc(Selection_Percentage)) %>%
    transmute(Protein = protein,
              `Selection Frequency` = paste0(sprintf("%.2f", Selection_Percentage), "%")) %>%
    gt() %>%
    tab_header(
      title    = md("**Boruta feature selection**"),
      subtitle = md("**Top proteins (≥20% selection frequency)**")
    ) %>%
    tab_footnote(
      footnote = md(paste0("Frequencies based on ", n_splits, " stratified resampling iterations.")),
      locations = cells_column_labels(columns = `Selection Frequency`)
    ) %>%
    tab_options(table.font.size = 11, heading.title.font.size = 14, heading.subtitle.font.size = 12)
  f_bor <- file.path(out_dir, "top_boruta_features.docx")
  gtsave(top_features, f_bor)
  
  # return paths for targets
  c(f_de, f_perf, f_base, f_bor)
}
