.libPaths("E:/R_library")

library(readxl)
library(dplyr)
library(tidyr)
library(stringr)
library(purrr)
library(openxlsx)
library(janitor)
library(readr)
library(haven)
library(Hmisc)
library(pracma)
library(dplyr)
library(tidyr)
library(broom)
library(broom.mixed)
library(ggplot2)
library(tibble)
library(lmerTest)
library(grid)
library(pracma)
library(dplyr)
library(tidyr)
library(broom)
library(broom.mixed)
library(ggplot2)
library(tibble)
library(lmerTest)
library(grid)
library(openxlsx)   # 用于 write.xlsx
library(broom)
library(haven)
library(compareGroups)



rm(list=ls())
# set working directory
setwd("D:/OneDrive/Papers/2.1 中老年人骨量肌肉和脂肪酸/Output")
####theme主题####
theme_shared <-   theme_minimal(base_size = 14) +
  theme(
    plot.title = element_text(size = 16, face = "bold", hjust = 0),
    axis.title = element_text(face = "bold"),
    legend.title = element_text(face = "bold"),
    axis.text = element_text(face = "bold", color = "black"),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.background = element_rect(fill = "white", color = NA),
    strip.text = element_text(face = "bold", size = 14, color = "black"),
    panel.border = element_rect(color = "black", fill = NA, size = 0.8),
    plot.background = element_rect(fill = "white", color = NA),
    panel.spacing = unit(1.5, "lines"),
    axis.ticks = element_line(color = "black", linewidth = 0.6)
  )
####*****共用的函数*****####
####数据前处理####
# 标准化
scale_columns <- function(data, cols) {
  for (col in cols) {
    new_col <- paste0(col, "_z")
    data[[new_col]] <- as.numeric(scale(data[[col]], center = TRUE, scale = TRUE))
  }
  return(data)
}
calculate_auc_slope <- function(prefixes,
                                data,
                                base_names,
                                age_var = "Mage",
                                id_var = "ID",
                                position = c("prefix", "suffix")) {
  
  position <- match.arg(position)
  
  # 初始化结果
  Metabolites_target_AUC_slope <- data.frame(ID = data[[id_var]])
  
  for (metab in base_names) {
    
    if (position == "prefix") {
      metab_vars <- paste0(prefixes, metab)
      age_vars   <- paste0(prefixes, age_var)
    } else {
      metab_vars <- paste0(metab, "_", prefixes)
      age_vars   <- paste0(age_var, "_", prefixes)
    }
    
    if (all(metab_vars %in% names(data)) && all(age_vars %in% names(data))) {
      
      auc_values <- numeric(nrow(data))
      slope_values <- numeric(nrow(data))
      
      for (i in 1:nrow(data)) {
        
        ages <- as.numeric(data[i, age_vars])
        values <- as.numeric(data[i, metab_vars])
        
        if (any(is.na(ages)) || any(is.na(values))) {
          auc_values[i] <- NA
          slope_values[i] <- NA
        } else {
          auc_values[i] <- pracma::trapz(ages, values)
          slope_values[i] <- coef(lm(values ~ ages))[2]
        }
      }
      
      Metabolites_target_AUC_slope[[paste0(metab, "_AUC")]] <- auc_values
      Metabolites_target_AUC_slope[[paste0(metab, "_slope")]] <- slope_values
    }
  }
  
  return(Metabolites_target_AUC_slope)
}


summarize_all_variables <- function(
    data,
    categorical_unique_max = 10,
    exclude_vars = NULL
) {
  
  library(dplyr)
  
  # 如果有不想统计的变量，例如 ID
  if (!is.null(exclude_vars)) {
    data_use <- data %>%
      dplyr::select(-any_of(exclude_vars))
  } else {
    data_use <- data
  }
  
  
  result_list <- list()
  
  
  for (var in names(data_use)) {
    
    x <- data_use[[var]]
    
    n_total <- length(x)
    n_missing <- sum(is.na(x))
    n_nonmissing <- sum(!is.na(x))
    
    unique_nonmissing <- unique(x[!is.na(x)])
    n_unique <- length(unique_nonmissing)
    
    
    # 自动判断变量类型
    
    is_categorical <-
      is.factor(x) |
      is.character(x) |
      is.logical(x) |
      (
        (is.numeric(x) | is.integer(x)) &
          n_unique <= categorical_unique_max
      )
    
    
    # 定性变量
    
    if (is_categorical) {
      
      x_char <- as.character(x)
      
      tab <- table(
        x_char,
        useNA = "no"
      )
      
      
      if (length(tab) > 0) {
        
        tmp <- data.frame(
          
          Variable = var,
          
          Type = "Categorical",
          
          Level = names(tab),
          
          N = as.numeric(tab),
          
          Percent = round(
            as.numeric(tab) /
              n_nonmissing *
              100,
            2
          ),
          
          Mean_SD = NA_character_,
          
          Median_IQR = NA_character_,
          
          Min_Max = NA_character_,
          
          N_total = n_total,
          
          N_nonmissing = n_nonmissing,
          
          N_missing = n_missing,
          
          Missing_percent = round(
            n_missing /
              n_total *
              100,
            2
          ),
          
          N_unique = n_unique,
          
          stringsAsFactors = FALSE
        )
        
        
        result_list[[var]] <- tmp
        
      } else {
        
        result_list[[var]] <- data.frame(
          
          Variable = var,
          Type = "Categorical",
          Level = NA_character_,
          N = NA_real_,
          Percent = NA_real_,
          Mean_SD = NA_character_,
          Median_IQR = NA_character_,
          Min_Max = NA_character_,
          N_total = n_total,
          N_nonmissing = n_nonmissing,
          N_missing = n_missing,
          Missing_percent = round(
            n_missing / n_total * 100,
            2
          ),
          N_unique = 0,
          
          stringsAsFactors = FALSE
        )
      }
      
      
    } else {
      
      # 定量变量
      
      x_num <- as.numeric(x)
      x_valid <- x_num[!is.na(x_num)]
      
      
      if (length(x_valid) > 0) {
        
        mean_value <- mean(
          x_valid
        )
        
        sd_value <- sd(
          x_valid
        )
        
        median_value <- median(
          x_valid
        )
        
        q1 <- quantile(
          x_valid,
          0.25,
          names = FALSE
        )
        
        q3 <- quantile(
          x_valid,
          0.75,
          names = FALSE
        )
        
        min_value <- min(
          x_valid
        )
        
        max_value <- max(
          x_valid
        )
        
        
        tmp <- data.frame(
          
          Variable = var,
          
          Type = "Continuous",
          
          Level = NA_character_,
          
          N = n_nonmissing,
          
          Percent = NA_real_,
          
          Mean_SD = paste0(
            round(mean_value, 3),
            " ± ",
            round(sd_value, 3)
          ),
          
          Median_IQR = paste0(
            round(median_value, 3),
            " (",
            round(q1, 3),
            ", ",
            round(q3, 3),
            ")"
          ),
          
          Min_Max = paste0(
            round(min_value, 3),
            " – ",
            round(max_value, 3)
          ),
          
          N_total = n_total,
          
          N_nonmissing = n_nonmissing,
          
          N_missing = n_missing,
          
          Missing_percent = round(
            n_missing /
              n_total *
              100,
            2
          ),
          
          N_unique = n_unique,
          
          stringsAsFactors = FALSE
        )
        
        
      } else {
        
        tmp <- data.frame(
          
          Variable = var,
          Type = "Continuous",
          Level = NA_character_,
          N = 0,
          Percent = NA_real_,
          Mean_SD = NA_character_,
          Median_IQR = NA_character_,
          Min_Max = NA_character_,
          N_total = n_total,
          N_nonmissing = 0,
          N_missing = n_missing,
          Missing_percent = 100,
          N_unique = 0,
          
          stringsAsFactors = FALSE
        )
      }
      
      
      result_list[[var]] <- tmp
    }
  }
  
  
  # 合并结果
  
  result <- bind_rows(
    result_list
  )
  
  
  return(result)
}
####数据分析####
process_lmer <- function(X, Y, data, covariates, gender_label) {
  
  library(lme4)
  library(lmerTest)
  library(dplyr)
  
  # 用反引号保护变量名
  safe_var <- function(v) paste0("`", v, "`")
  
  results_list <- list()
  counter <- 1
  
  for (x in X) {
    for (y in Y) {
      
      # ========= 构建公式
      x_safe  <- safe_var(x)
      y_safe  <- safe_var(y)
      cov_safe <- sapply(covariates, safe_var)
      
      formula_text <- paste(
        y_safe, "~",
        x_safe, "+",
        paste(cov_safe, collapse = " + "),
        "+ (1|ID)"
      )
      
      formula_full <- as.formula(formula_text)
      
      # ========= 运行模型
      lme_model <- tryCatch(
        suppressMessages(
          suppressWarnings(
            lmer(
              formula_full,
              data = data,
              control = lmerControl(
                optimizer = "bobyqa",
                optCtrl = list(maxfun = 1e5)
              )
            )
          )
        ),
        error = function(e) NULL
      )
      
      if (is.null(lme_model)) next
      
      is_singular <- isSingular(lme_model)
      
      # ========= 提取系数
      sum_model <- summary(lme_model)
      coef_df <- as.data.frame(sum_model$coefficients)
      coef_df$Term <- rownames(coef_df)
      
      # 去掉反引号
      coef_df$Term_clean <- gsub("`", "", coef_df$Term)
      
      # 匹配该变量所有行（连续或分类）
      coef_x <- coef_df[startsWith(coef_df$Term_clean, x), ]
      if (nrow(coef_x) == 0) next
      
      # ========= 提取 Level（不用正则）
      coef_x$Level <- substring(
        coef_x$Term_clean,
        nchar(x) + 1
      )
      
      coef_x$Level <- ifelse(
        coef_x$Level == "",
        "Continuous",
        coef_x$Level
      )
      
      # ========= 判断变量类型 
      variable_type <- if (is.factor(data[[x]])) {
        "Categorical"
      } else {
        "Continuous"
      }
      
      # ========= 计算CI和显著性
      coef_x <- coef_x %>%
        mutate(
          Outcome = y,
          Predictor = x,
          Variable_Type = variable_type,
          
          CI_low  = Estimate - 1.96 * `Std. Error`,
          CI_high = Estimate + 1.96 * `Std. Error`,
          P_value = `Pr(>|t|)`,
          
          Significance = ifelse(
            P_value < 0.05,
            "Significant",
            "Not Significant"
          ),
          
          Singular_Fit = is_singular,
          Warning_Message = ifelse(
            is_singular,
            "boundary (singular) fit",
            NA_character_
          )
        )
      
      # ========= 方差信息
      vc_df <- as.data.frame(VarCorr(lme_model))
      
      coef_x$Random_Intercept_Var <-
        vc_df$vcov[vc_df$grp == "ID"]
      
      coef_x$Residual_Var <-
        vc_df$vcov[vc_df$grp == "Residual"]
      
      # ========= 性别标签
      coef_x$Gender <- switch(
        as.character(gender_label),
        "0" = "Female",
        "1" = "Male",
        "2" = "All",
        NA
      )
      
      # ========= 存储
      results_list[[counter]] <-
        coef_x[, c("Outcome", "Predictor", "Variable_Type",
                   "Level", "Estimate", "Std. Error",
                   "CI_low", "CI_high",
                   "P_value", "Significance",
                   "Gender", "Warning_Message",
                   "Singular_Fit",
                   "Random_Intercept_Var",
                   "Residual_Var")]
      
      counter <- counter + 1
    }
  }
  
  bind_rows(results_list)
}

process_glm <- function(X, Y, data, covariates, gender_label) {
  
  gender_forest_data <- data.frame()
  
  bt <- function(x) paste0("`", x, "`")
  
  regex_escape <- function(x) {
    gsub("([][{}()+*^$.|\\\\?\\-])", "\\\\\\1", x)
  }
  
  for (x in X) {
    for (y in Y) {
      
      formula <- as.formula(
        paste(
          bt(y), "~",
          bt(x), "+",
          paste(bt(covariates), collapse = "+")
        )
      )
      
      model <- glm(formula, data = data, family = gaussian())
      
      coef_df <- as.data.frame(summary(model)$coefficients)
      coef_df$Term <- rownames(coef_df)
      
      # 关键：用“裸 x”，而不是 `x`
      x_esc <- regex_escape(x)
      
      coef_x <- coef_df[
        grepl(paste0("^", x_esc), coef_df$Term),
        ,
        drop = FALSE
      ]
      
      if (nrow(coef_x) == 0) next
      
      coef_x$Outcome   <- y
      coef_x$Predictor <- x
      
      coef_x$Level <- gsub(paste0("^", x_esc), "", coef_x$Term)
      coef_x$Level <- ifelse(coef_x$Level == "", "Continuous", coef_x$Level)
      
      coef_x$CI_low  <- coef_x$Estimate - 1.96 * coef_x$`Std. Error`
      coef_x$CI_high <- coef_x$Estimate + 1.96 * coef_x$`Std. Error`
      
      coef_x$Significance <- ifelse(
        coef_x$`Pr(>|t|)` < 0.05,
        "Significant",
        "Not Significant"
      )
      
      coef_x$Gender <- switch(
        as.character(gender_label),
        "0" = "Female",
        "1" = "Male",
        "2" = "All",
        NA
      )
      
      gender_forest_data <- rbind(
        gender_forest_data,
        coef_x[, c(
          "Outcome", "Predictor", "Level",
          "Estimate", "Std. Error",
          "CI_low", "CI_high",
          "Pr(>|t|)", "Significance", "Gender"
        )]
      )
    }
  }
  
  colnames(gender_forest_data)[
    colnames(gender_forest_data) == "Pr(>|t|)"
  ] <- "P_value"
  
  gender_forest_data
}

process_lmer_inter <- function(
    X,
    Y,
    data,
    covariates = NULL,
    gender_label,
    interaction_var = NULL,
    interaction_as_factor = FALSE,
    id_var = "ID"
) {
  
  library(lme4)
  library(lmerTest)
  library(dplyr)
  
  # 1. 辅助函数
  
  # 用反引号保护变量名
  safe_var <- function(v) {
    paste0("`", v, "`")
  }
  
  # 判断变量是否为分类变量
  is_categorical <- function(v) {
    is.factor(v) || is.character(v)
  }
  
  # 从模型系数名称中提取变量水平
  extract_level <- function(term, prefix) {
    
    term_parts <- strsplit(
      term,
      split = ":",
      fixed = TRUE
    )[[1]]
    
    matched_part <- term_parts[
      startsWith(term_parts, prefix)
    ]
    
    if (length(matched_part) == 0) {
      return(NA_character_)
    }
    
    level <- substring(
      matched_part[1],
      nchar(prefix) + 1
    )
    
    if (level == "") {
      level <- "Continuous"
    }
    
    level
  }
  
  # 构建便于阅读的系数名称
  make_term_component <- function(variable, level) {
    
    if (is.na(level)) {
      return(NA_character_)
    }
    
    if (level == "Continuous") {
      return(variable)
    }
    
    paste0(
      variable,
      " [",
      level,
      "]"
    )
  }
  
  # 2. 检查变量
  
  variables_needed <- unique(
    c(
      X,
      Y,
      covariates,
      interaction_var,
      id_var
    )
  )
  
  missing_variables <- setdiff(
    variables_needed,
    colnames(data)
  )
  
  if (length(missing_variables) > 0) {
    
    stop(
      paste0(
        "数据中缺少以下变量：",
        paste(
          missing_variables,
          collapse = ", "
        )
      )
    )
  }
  
  # 3. 性别标签
  
  gender_map <- c(
    "0" = "Female",
    "1" = "Male",
    "2" = "All"
  )
  
  gender_character <- as.character(
    gender_label
  )
  
  if (gender_character %in% names(gender_map)) {
    
    gender_name <- unname(
      gender_map[gender_character]
    )
    
  } else {
    
    # 也允许直接输入Female、Male或All
    gender_name <- gender_character
  }
  
  # 4. 循环运行模型
  
  results_list <- list()
  counter <- 1
  
  for (x in X) {
    
    for (y in Y) {
      
      # 4.1 建立内部临时变量
      #
      # 可以避免变量名中的空格、冒号和减号影响模型
      
      data_model <- data
      
      data_model[[".y_var_internal"]] <-
        data_model[[y]]
      
      data_model[[".x_var_internal"]] <-
        data_model[[x]]
      
      if (!is.null(interaction_var)) {
        
        if (interaction_as_factor) {
          
          data_model[[".time_var_internal"]] <-
            factor(
              data_model[[interaction_var]]
            )
          
        } else {
          
          data_model[[".time_var_internal"]] <-
            data_model[[interaction_var]]
        }
      }
      
      # 4.2 判断暴露和时间变量类型
      
      exposure_variable_type <- if (
        is_categorical(
          data_model[[".x_var_internal"]]
        )
      ) {
        
        "Categorical"
        
      } else {
        
        "Continuous"
      }
      
      if (!is.null(interaction_var)) {
        
        time_variable_type <- if (
          is_categorical(
            data_model[[".time_var_internal"]]
          )
        ) {
          
          "Categorical"
          
        } else {
          
          "Continuous"
        }
        
      } else {
        
        time_variable_type <- NA_character_
      }
      
      # 4.3 处理协变量
      #
      # 避免暴露、结局、时间和ID被重复加入模型
      
      covariates_use <- setdiff(
        covariates,
        c(
          x,
          y,
          interaction_var,
          id_var
        )
      )
      
      if (length(covariates_use) > 0) {
        
        covariate_terms <- vapply(
          covariates_use,
          safe_var,
          FUN.VALUE = character(1)
        )
        
      } else {
        
        covariate_terms <- character(0)
      }
      
      # 4.4 设置暴露部分
      
      if (is.null(interaction_var)) {
        
        # 不包含时间交互
        exposure_term <- ".x_var_internal"
        
      } else {
        
        # 包含：
        # 暴露主效应
        # 时间主效应
        # 暴露×时间交互效应
        exposure_term <-
          ".x_var_internal * .time_var_internal"
      }
      
      # 4.5 固定使用随机截距
      #
      # 无论什么情况，均不使用随机斜率
      
      random_term <- paste0(
        "(1 | ",
        safe_var(id_var),
        ")"
      )
      
      # 4.6 构建模型公式
      
      right_hand_terms <- c(
        exposure_term,
        covariate_terms,
        random_term
      )
      
      formula_text <- paste(
        ".y_var_internal ~",
        paste(
          right_hand_terms,
          collapse = " + "
        )
      )
      
      formula_full <- as.formula(
        formula_text
      )
      
      # 4.7 运行线性混合效应模型
      
      model_error <- NA_character_
      
      lme_model <- tryCatch(
        
        suppressMessages(
          suppressWarnings(
            lmer(
              formula_full,
              data = data_model,
              REML = TRUE,
              control = lmerControl(
                optimizer = "bobyqa",
                optCtrl = list(
                  maxfun = 1e5
                )
              )
            )
          )
        ),
        
        error = function(e) {
          
          model_error <<- e$message
          
          NULL
        }
      )
      
      if (is.null(lme_model)) {
        
        message(
          "模型运行失败：",
          x,
          " → ",
          y,
          "；",
          model_error
        )
        
        next
      }
      
      is_singular <- isSingular(
        lme_model,
        tol = 1e-4
      )
      
      # 5. 提取模型系数
      
      sum_model <- summary(
        lme_model
      )
      
      coef_df <- as.data.frame(
        sum_model$coefficients,
        check.names = FALSE
      )
      
      coef_df$Internal_Term <- rownames(
        coef_df
      )
      
      rownames(coef_df) <- NULL
      
      # 5.1 暴露主效应
      
      main_effect_index <-
        startsWith(
          coef_df$Internal_Term,
          ".x_var_internal"
        ) &
        !grepl(
          ":",
          coef_df$Internal_Term,
          fixed = TRUE
        )
      
      # 5.2 暴露×时间交互效应
      
      if (!is.null(interaction_var)) {
        
        interaction_index <-
          grepl(
            ".x_var_internal",
            coef_df$Internal_Term,
            fixed = TRUE
          ) &
          grepl(
            ".time_var_internal",
            coef_df$Internal_Term,
            fixed = TRUE
          ) &
          grepl(
            ":",
            coef_df$Internal_Term,
            fixed = TRUE
          )
        
      } else {
        
        interaction_index <- rep(
          FALSE,
          nrow(coef_df)
        )
      }
      
      # 仅保留暴露主效应和暴露×时间交互效应
      coef_x <- coef_df[
        main_effect_index |
          interaction_index,
        ,
        drop = FALSE
      ]
      
      if (nrow(coef_x) == 0) {
        next
      }
      
      # 6. 区分主效应和交互效应
      
      coef_x$Term_Type <- ifelse(
        grepl(
          ":",
          coef_x$Internal_Term,
          fixed = TRUE
        ),
        "Interaction",
        "Main_effect"
      )
      
      # 6.1 提取暴露水平
      
      coef_x$Exposure_Level <- vapply(
        coef_x$Internal_Term,
        extract_level,
        prefix = ".x_var_internal",
        FUN.VALUE = character(1)
      )
      
      # 6.2 提取时间水平
      
      if (!is.null(interaction_var)) {
        
        coef_x$Time_Level <- vapply(
          coef_x$Internal_Term,
          extract_level,
          prefix = ".time_var_internal",
          FUN.VALUE = character(1)
        )
        
      } else {
        
        coef_x$Time_Level <- NA_character_
      }
      
      # 6.3 生成Level列
      
      coef_x$Level <- ifelse(
        coef_x$Term_Type == "Main_effect",
        coef_x$Exposure_Level,
        paste0(
          coef_x$Exposure_Level,
          " × ",
          coef_x$Time_Level
        )
      )
      
      # 6.4 生成人类可读的系数名称
      
      exposure_label <- mapply(
        make_term_component,
        variable = x,
        level = coef_x$Exposure_Level,
        USE.NAMES = FALSE
      )
      
      if (!is.null(interaction_var)) {
        
        time_label <- mapply(
          make_term_component,
          variable = interaction_var,
          level = coef_x$Time_Level,
          USE.NAMES = FALSE
        )
        
      } else {
        
        time_label <- rep(
          NA_character_,
          nrow(coef_x)
        )
      }
      
      coef_x$Term_Label <- ifelse(
        coef_x$Term_Type == "Main_effect",
        exposure_label,
        paste0(
          exposure_label,
          " × ",
          time_label
        )
      )
      
      # 7. 整理系数结果
      
      coef_x <- coef_x %>%
        mutate(
          Outcome = y,
          Predictor = x,
          
          Interaction_Variable = if (
            is.null(interaction_var)
          ) {
            NA_character_
          } else {
            interaction_var
          },
          
          Variable_Type =
            exposure_variable_type,
          
          Time_Variable_Type =
            time_variable_type,
          
          CI_low =
            Estimate -
            1.96 * `Std. Error`,
          
          CI_high =
            Estimate +
            1.96 * `Std. Error`,
          
          P_value =
            `Pr(>|t|)`,
          
          Significance = ifelse(
            P_value < 0.05,
            "Significant",
            "Not Significant"
          ),
          
          Singular_Fit =
            is_singular,
          
          Warning_Message = ifelse(
            is_singular,
            "boundary (singular) fit",
            NA_character_
          ),
          
          Gender =
            gender_name,
          
          N =
            nobs(lme_model),
          
          Model_Formula =
            formula_text
        )
      
      # 8. 提取随机截距方差和残差方差
      
      vc_df <- as.data.frame(
        VarCorr(lme_model)
      )
      
      random_intercept_var <- vc_df %>%
        filter(
          grp == id_var,
          var1 == "(Intercept)"
        ) %>%
        pull(vcov)
      
      residual_var <- vc_df %>%
        filter(
          grp == "Residual"
        ) %>%
        pull(vcov)
      
      coef_x$Random_Intercept_Var <- if (
        length(random_intercept_var) > 0
      ) {
        random_intercept_var[1]
      } else {
        NA_real_
      }
      
      coef_x$Residual_Var <- if (
        length(residual_var) > 0
      ) {
        residual_var[1]
      } else {
        NA_real_
      }
      
      # 9. 保存结果
      
      results_list[[counter]] <- coef_x %>%
        dplyr::select(
          Outcome,
          Predictor,
          Interaction_Variable,
          Term_Type,
          Term_Label,
          Variable_Type,
          Time_Variable_Type,
          Level,
          Exposure_Level,
          Time_Level,
          Estimate,
          `Std. Error`,
          CI_low,
          CI_high,
          P_value,
          Significance,
          Gender,
          N,
          Warning_Message,
          Singular_Fit,
          Random_Intercept_Var,
          Residual_Var,
          Model_Formula
        )
      
      counter <- counter + 1
    }
  }
  
  # 10. 合并所有结果
  
  if (length(results_list) == 0) {
    
    warning(
      "没有成功提取到任何模型结果。"
    )
    
    return(
      tibble()
    )
  }
  
  bind_rows(
    results_list
  )
}

process_FA_protein_DXA_mediation <- function(
    path_df,
    data_female,
    data_male,
    Y_fat,
    Y_lean1,
    Y_lean2,
    cov_female_protein = NULL,
    cov_male_protein = NULL,
    cov_female_fat = NULL,
    cov_female_lean = NULL,
    cov_female_lean2 = NULL,
    cov_male_fat = NULL,
    cov_male_lean = NULL,
    cov_male_lean2 = NULL,
    sims = 5000,
    boot = TRUE,
    control_value = 0,
    treat_value = 1,
    min_n = 30,
    adjust_fdr = TRUE,
    seed = 0920,
    verbose = TRUE
) {
  
  if (!requireNamespace("dplyr", quietly = TRUE)) {
    stop("请先安装 dplyr")
  }
  
  if (!requireNamespace("mediation", quietly = TRUE)) {
    stop("请先安装 mediation")
  }
  
  
  bt <- function(x) {
    paste0("`", x, "`")
  }
  
  get_coef <- function(model, var, col) {
    
    tmp <- summary(model)$coefficients
    
    if (var %in% rownames(tmp)) {
      return(as.numeric(tmp[var, col]))
    }
    
    var2 <- paste0("`", var, "`")
    
    if (var2 %in% rownames(tmp)) {
      return(as.numeric(tmp[var2, col]))
    }
    
    NA_real_
  }
  
  get_med <- function(x, name) {
    
    if (name %in% names(x)) {
      return(x[[name]])
    }
    
    NA_real_
  }
  
  show_progress <- function(
    i,
    n,
    exposure,
    mediator,
    outcome,
    gender,
    bar_width = 30
  ) {
    
    percent <- i / n
    n_done <- floor(percent * bar_width)
    
    bar <- paste0(
      strrep("=", n_done),
      strrep("-", bar_width - n_done)
    )
    
    cat(
      "\r",
      sprintf(
        "[%d/%d | %5.1f%%] [%s] %s | FA: %s | Protein: %s | DXA: %s",
        i,
        n,
        percent * 100,
        bar,
        gender,
        exposure,
        mediator,
        outcome
      ),
      sep = ""
    )
    
    flush.console()
  }
  
  show_error <- function(
    i,
    n,
    stage,
    gender,
    exposure,
    mediator,
    outcome,
    error_message
  ) {
    
    cat(
      "\n\n",
      "[ERROR ", i, "/", n, "] ", stage, "\n",
      "Gender: ", gender, "\n",
      "FA: ", exposure, "\n",
      "Protein: ", mediator, "\n",
      "DXA: ", outcome, "\n",
      "原因: ", error_message, "\n\n",
      sep = ""
    )
    
    flush.console()
  }
  
  get_data <- function(gender) {
    
    if (gender == "Female") {
      return(data_female)
    }
    
    if (gender == "Male") {
      return(data_male)
    }
    
    NULL
  }
  
  get_cov_protein <- function(gender) {
    
    if (gender == "Female") {
      return(cov_female_protein)
    }
    
    if (gender == "Male") {
      return(cov_male_protein)
    }
    
    NULL
  }
  
  get_cov_outcome <- function(outcome, gender) {
    
    if (outcome %in% Y_fat) {
      
      if (gender == "Female") {
        return(cov_female_fat)
      }
      
      if (gender == "Male") {
        return(cov_male_fat)
      }
    }
    
    if (outcome %in% Y_lean1) {
      
      if (gender == "Female") {
        return(cov_female_lean)
      }
      
      if (gender == "Male") {
        return(cov_male_lean)
      }
    }
    
    if (outcome %in% Y_lean2) {
      
      if (gender == "Female") {
        return(cov_female_lean2)
      }
      
      if (gender == "Male") {
        return(cov_male_lean2)
      }
    }
    
    NULL
  }
  
  get_outcome_type <- function(outcome) {
    
    if (outcome %in% Y_fat) {
      return("Fat")
    }
    
    if (outcome %in% Y_lean1) {
      return("Lean/BMD")
    }
    
    if (outcome %in% Y_lean2) {
      return("LeanFatRatio")
    }
    
    NA_character_
  }
  
  required_cols <- c(
    "FA",
    "Protein",
    "DXA",
    "Gender"
  )
  
  missing_cols <- setdiff(
    required_cols,
    names(path_df)
  )
  
  if (length(missing_cols) > 0) {
    
    stop(
      paste0(
        "path_df 缺少以下列：",
        paste(missing_cols, collapse = ", ")
      )
    )
  }
  
  mediation_pairs <- path_df %>%
    dplyr::transmute(
      Gender = as.character(Gender),
      Exposure = as.character(FA),
      Mediator = as.character(Protein),
      Outcome = as.character(DXA)
    ) %>%
    dplyr::distinct()
  
  invalid_gender <- setdiff(
    unique(mediation_pairs$Gender),
    c("Female", "Male")
  )
  
  if (length(invalid_gender) > 0) {
    
    stop(
      paste0(
        "Gender 中存在无法识别的值：",
        paste(invalid_gender, collapse = ", "),
        "\nGender 必须为 Female 或 Male。"
      )
    )
  }
  
  if (nrow(mediation_pairs) == 0) {
    stop("没有候选中介组合。")
  }
  
  n_pairs <- nrow(mediation_pairs)
  
  cat(
    "\n",
    "FA → Protein → DXA mediation analysis\n",
    "分析性别：",
    paste(unique(mediation_pairs$Gender), collapse = ", "),
    "\n",
    "候选中介组合：", n_pairs, "\n",
    "Female：", sum(mediation_pairs$Gender == "Female"), "\n",
    "Male：", sum(mediation_pairs$Gender == "Male"), "\n",
    "Bootstrap：", boot, "\n",
    "sims：", sims, "\n",
    "seed：", seed, "\n\n",
    sep = ""
  )
  
  results <- vector("list", n_pairs)
  failed <- vector("list", n_pairs)
  
  for (i in seq_len(n_pairs)) {
    
    gender <- mediation_pairs$Gender[i]
    x <- mediation_pairs$Exposure[i]
    m <- mediation_pairs$Mediator[i]
    y <- mediation_pairs$Outcome[i]
    
    show_progress(
      i = i,
      n = n_pairs,
      gender = gender,
      exposure = x,
      mediator = m,
      outcome = y
    )
    
    dat <- get_data(gender)
    
    if (is.null(dat)) {
      
      error_message <- "无法找到该性别对应的数据"
      
      failed[[i]] <- data.frame(
        Gender = gender,
        Exposure = x,
        Mediator = m,
        Outcome = y,
        Stage = "Data selection",
        Error = error_message,
        stringsAsFactors = FALSE
      )
      
      show_error(
        i = i,
        n = n_pairs,
        stage = "Data selection",
        gender = gender,
        exposure = x,
        mediator = m,
        outcome = y,
        error_message = error_message
      )
      
      next
    }
    
    outcome_type <- get_outcome_type(y)
    cov_M <- get_cov_protein(gender)
    cov_Y <- get_cov_outcome(y, gender)
    
    if (is.na(outcome_type)) {
      
      error_message <- "无法识别 Outcome 类型"
      
      failed[[i]] <- data.frame(
        Gender = gender,
        Exposure = x,
        Mediator = m,
        Outcome = y,
        Stage = "Outcome type",
        Error = error_message,
        stringsAsFactors = FALSE
      )
      
      show_error(
        i = i,
        n = n_pairs,
        stage = "Outcome type",
        gender = gender,
        exposure = x,
        mediator = m,
        outcome = y,
        error_message = error_message
      )
      
      next
    }
    
    if (is.null(cov_M)) {
      
      error_message <- "没有提供 FA → Protein 对应的混杂因素"
      
      failed[[i]] <- data.frame(
        Gender = gender,
        Exposure = x,
        Mediator = m,
        Outcome = y,
        Stage = "Mediator covariates",
        Error = error_message,
        stringsAsFactors = FALSE
      )
      
      show_error(
        i = i,
        n = n_pairs,
        stage = "Mediator covariates",
        gender = gender,
        exposure = x,
        mediator = m,
        outcome = y,
        error_message = error_message
      )
      
      next
    }
    
    if (is.null(cov_Y)) {
      
      error_message <- "没有提供 FA + Protein → DXA 对应的混杂因素"
      
      failed[[i]] <- data.frame(
        Gender = gender,
        Exposure = x,
        Mediator = m,
        Outcome = y,
        Stage = "Outcome covariates",
        Error = error_message,
        stringsAsFactors = FALSE
      )
      
      show_error(
        i = i,
        n = n_pairs,
        stage = "Outcome covariates",
        gender = gender,
        exposure = x,
        mediator = m,
        outcome = y,
        error_message = error_message
      )
      
      next
    }
    
    cov_M <- unique(
      setdiff(
        cov_M,
        c(x, m, y)
      )
    )
    
    cov_Y <- unique(
      setdiff(
        cov_Y,
        c(x, m, y)
      )
    )
    
    vars_needed <- unique(
      c(
        x,
        m,
        y,
        cov_M,
        cov_Y
      )
    )
    
    missing_vars <- setdiff(
      vars_needed,
      names(dat)
    )
    
    if (length(missing_vars) > 0) {
      
      error_message <- paste0(
        "数据中缺少变量：",
        paste(missing_vars, collapse = ", ")
      )
      
      failed[[i]] <- data.frame(
        Gender = gender,
        Exposure = x,
        Mediator = m,
        Outcome = y,
        Stage = "Variable check",
        Error = error_message,
        stringsAsFactors = FALSE
      )
      
      show_error(
        i = i,
        n = n_pairs,
        stage = "Variable check",
        gender = gender,
        exposure = x,
        mediator = m,
        outcome = y,
        error_message = error_message
      )
      
      next
    }
    
    dat <- dat[
      stats::complete.cases(
        dat[, vars_needed, drop = FALSE]
      ),
      vars_needed,
      drop = FALSE
    ]
    
    dat <- droplevels(dat)
    
    N <- nrow(dat)
    
    if (N < min_n) {
      
      error_message <- paste0(
        "有效样本量过少，N = ",
        N
      )
      
      failed[[i]] <- data.frame(
        Gender = gender,
        Exposure = x,
        Mediator = m,
        Outcome = y,
        Stage = "Sample size",
        Error = error_message,
        stringsAsFactors = FALSE
      )
      
      show_error(
        i = i,
        n = n_pairs,
        stage = "Sample size",
        gender = gender,
        exposure = x,
        mediator = m,
        outcome = y,
        error_message = error_message
      )
      
      next
    }
    
    if (
      length(unique(dat[[x]])) < 2 ||
      length(unique(dat[[m]])) < 2 ||
      length(unique(dat[[y]])) < 2
    ) {
      
      error_message <- "X、M 或 Y 在当前样本中没有足够变异"
      
      failed[[i]] <- data.frame(
        Gender = gender,
        Exposure = x,
        Mediator = m,
        Outcome = y,
        Stage = "Variation check",
        Error = error_message,
        stringsAsFactors = FALSE
      )
      
      show_error(
        i = i,
        n = n_pairs,
        stage = "Variation check",
        gender = gender,
        exposure = x,
        mediator = m,
        outcome = y,
        error_message = error_message
      )
      
      next
    }
    
    formula_M <- stats::as.formula(
      paste(
        bt(m),
        "~",
        paste(
          bt(c(x, cov_M)),
          collapse = " + "
        )
      )
    )
    
    formula_Y <- stats::as.formula(
      paste(
        bt(y),
        "~",
        paste(
          bt(c(x, m, cov_Y)),
          collapse = " + "
        )
      )
    )
    
    formula_total <- stats::as.formula(
      paste(
        bt(y),
        "~",
        paste(
          bt(c(x, cov_Y)),
          collapse = " + "
        )
      )
    )
    
    model_M_error <- NULL
    
    model_M <- tryCatch(
      
      stats::lm(
        formula_M,
        data = dat
      ),
      
      error = function(e) {
        model_M_error <<- conditionMessage(e)
        NULL
      }
    )
    
    if (is.null(model_M)) {
      
      failed[[i]] <- data.frame(
        Gender = gender,
        Exposure = x,
        Mediator = m,
        Outcome = y,
        Stage = "Mediator model",
        Error = model_M_error,
        stringsAsFactors = FALSE
      )
      
      show_error(
        i = i,
        n = n_pairs,
        stage = "Mediator model",
        gender = gender,
        exposure = x,
        mediator = m,
        outcome = y,
        error_message = model_M_error
      )
      
      next
    }
    
    model_Y_error <- NULL
    
    model_Y <- tryCatch(
      
      stats::lm(
        formula_Y,
        data = dat
      ),
      
      error = function(e) {
        model_Y_error <<- conditionMessage(e)
        NULL
      }
    )
    
    if (is.null(model_Y)) {
      
      failed[[i]] <- data.frame(
        Gender = gender,
        Exposure = x,
        Mediator = m,
        Outcome = y,
        Stage = "Outcome model",
        Error = model_Y_error,
        stringsAsFactors = FALSE
      )
      
      show_error(
        i = i,
        n = n_pairs,
        stage = "Outcome model",
        gender = gender,
        exposure = x,
        mediator = m,
        outcome = y,
        error_message = model_Y_error
      )
      
      next
    }
    
    model_total_error <- NULL
    
    model_total <- tryCatch(
      
      stats::lm(
        formula_total,
        data = dat
      ),
      
      error = function(e) {
        model_total_error <<- conditionMessage(e)
        NULL
      }
    )
    
    if (is.null(model_total)) {
      
      failed[[i]] <- data.frame(
        Gender = gender,
        Exposure = x,
        Mediator = m,
        Outcome = y,
        Stage = "Total model",
        Error = model_total_error,
        stringsAsFactors = FALSE
      )
      
      show_error(
        i = i,
        n = n_pairs,
        stage = "Total model",
        gender = gender,
        exposure = x,
        mediator = m,
        outcome = y,
        error_message = model_total_error
      )
      
      next
    }
    
    model_M$call$formula <- formula_M
    model_Y$call$formula <- formula_Y
    model_total$call$formula <- formula_total
    
    med_error <- NULL
    
    set.seed(seed)
    
    med_fit <- tryCatch(
      
      mediation::mediate(
        model.m = model_M,
        model.y = model_Y,
        treat = x,
        mediator = m,
        control.value = control_value,
        treat.value = treat_value,
        sims = sims,
        boot = boot
      ),
      
      error = function(e) {
        med_error <<- conditionMessage(e)
        NULL
      }
    )
    
    if (is.null(med_fit)) {
      
      failed[[i]] <- data.frame(
        Gender = gender,
        Exposure = x,
        Mediator = m,
        Outcome = y,
        Stage = "Mediation",
        Error = med_error,
        stringsAsFactors = FALSE
      )
      
      show_error(
        i = i,
        n = n_pairs,
        stage = "Mediation",
        gender = gender,
        exposure = x,
        mediator = m,
        outcome = y,
        error_message = med_error
      )
      
      next
    }
    
    ACME_CI <- get_med(
      med_fit,
      "d.avg.ci"
    )
    
    ADE_CI <- get_med(
      med_fit,
      "z.avg.ci"
    )
    
    Total_CI <- get_med(
      med_fit,
      "tau.ci"
    )
    
    Prop_CI <- get_med(
      med_fit,
      "n.avg.ci"
    )
    
    results[[i]] <- data.frame(
      
      Gender = gender,
      Outcome_type = outcome_type,
      Exposure = x,
      Mediator = m,
      Outcome = y,
      N = N,
      
      Covariates_X_M = paste(
        cov_M,
        collapse = "; "
      ),
      
      Covariates_X_M_Y = paste(
        cov_Y,
        collapse = "; "
      ),
      
      a_beta = get_coef(
        model_M,
        x,
        "Estimate"
      ),
      
      a_P = get_coef(
        model_M,
        x,
        "Pr(>|t|)"
      ),
      
      b_beta = get_coef(
        model_Y,
        m,
        "Estimate"
      ),
      
      b_P = get_coef(
        model_Y,
        m,
        "Pr(>|t|)"
      ),
      
      c_total_beta = get_coef(
        model_total,
        x,
        "Estimate"
      ),
      
      c_total_P = get_coef(
        model_total,
        x,
        "Pr(>|t|)"
      ),
      
      c_prime_beta = get_coef(
        model_Y,
        x,
        "Estimate"
      ),
      
      c_prime_P = get_coef(
        model_Y,
        x,
        "Pr(>|t|)"
      ),
      
      ACME = as.numeric(
        get_med(
          med_fit,
          "d.avg"
        )
      ),
      
      ACME_CI_low =
        if (length(ACME_CI) >= 1) {
          as.numeric(ACME_CI[1])
        } else {
          NA_real_
        },
      
      ACME_CI_high =
        if (length(ACME_CI) >= 2) {
          as.numeric(ACME_CI[2])
        } else {
          NA_real_
        },
      
      ACME_P = as.numeric(
        get_med(
          med_fit,
          "d.avg.p"
        )
      ),
      
      ADE = as.numeric(
        get_med(
          med_fit,
          "z.avg"
        )
      ),
      
      ADE_CI_low =
        if (length(ADE_CI) >= 1) {
          as.numeric(ADE_CI[1])
        } else {
          NA_real_
        },
      
      ADE_CI_high =
        if (length(ADE_CI) >= 2) {
          as.numeric(ADE_CI[2])
        } else {
          NA_real_
        },
      
      ADE_P = as.numeric(
        get_med(
          med_fit,
          "z.avg.p"
        )
      ),
      
      Total_effect = as.numeric(
        get_med(
          med_fit,
          "tau.coef"
        )
      ),
      
      Total_CI_low =
        if (length(Total_CI) >= 1) {
          as.numeric(Total_CI[1])
        } else {
          NA_real_
        },
      
      Total_CI_high =
        if (length(Total_CI) >= 2) {
          as.numeric(Total_CI[2])
        } else {
          NA_real_
        },
      
      Total_P = as.numeric(
        get_med(
          med_fit,
          "tau.p"
        )
      ),
      
      Prop_mediated = as.numeric(
        get_med(
          med_fit,
          "n.avg"
        )
      ),
      
      Prop_CI_low =
        if (length(Prop_CI) >= 1) {
          as.numeric(Prop_CI[1])
        } else {
          NA_real_
        },
      
      Prop_CI_high =
        if (length(Prop_CI) >= 2) {
          as.numeric(Prop_CI[2])
        } else {
          NA_real_
        },
      
      Prop_P = as.numeric(
        get_med(
          med_fit,
          "n.avg.p"
        )
      ),
      
      stringsAsFactors = FALSE
    )
    
    if (verbose) {
      
      cat(
        "\n",
        "[SUCCESS ",
        i,
        "/",
        n_pairs,
        "] ",
        gender,
        " | ",
        x,
        " → ",
        m,
        " → ",
        y,
        " | N=",
        N,
        " | ACME=",
        signif(
          results[[i]]$ACME,
          4
        ),
        " | P=",
        signif(
          results[[i]]$ACME_P,
          3
        ),
        "\n",
        sep = ""
      )
    }
  }
  
  cat("\n\n")
  
  mediation_results <- dplyr::bind_rows(
    results
  )
  
  failed_results <- dplyr::bind_rows(
    failed
  )
  
  if (nrow(mediation_results) == 0) {
    
    warning(
      "没有成功完成的中介分析，请查看 $failed。"
    )
    
    return(
      list(
        pairs = mediation_pairs,
        results = mediation_results,
        failed = failed_results
      )
    )
  }
  
  if (adjust_fdr) {
    
    mediation_results <- mediation_results %>%
      dplyr::group_by(
        Gender,
        Exposure,
        Outcome
      ) %>%
      dplyr::mutate(
        
        ACME_FDR = stats::p.adjust(
          ACME_P,
          method = "BH"
        ),
        
        b_FDR = stats::p.adjust(
          b_P,
          method = "BH"
        )
        
      ) %>%
      dplyr::ungroup()
    
  } else {
    
    mediation_results$ACME_FDR <-
      mediation_results$ACME_P
    
    mediation_results$b_FDR <-
      mediation_results$b_P
  }
  
  mediation_results <- mediation_results %>%
    dplyr::mutate(
      
      ACME_significance = dplyr::case_when(
        
        !is.na(ACME_FDR) &
          ACME_FDR < 0.05 ~
          "FDR significant",
        
        !is.na(ACME_P) &
          ACME_P < 0.05 ~
          "Nominal significant",
        
        TRUE ~
          "Not significant"
      )
      
    ) %>%
    dplyr::arrange(
      Gender,
      Exposure,
      Outcome,
      ACME_P
    )
  
  mediation_sig <- mediation_results %>%
    dplyr::filter(
      !is.na(ACME_P),
      ACME_P < 0.05
    )
  
  mediation_FDR_sig <- mediation_results %>%
    dplyr::filter(
      !is.na(ACME_FDR),
      ACME_FDR < 0.05
    )
  
  cat(
    "Mediation analysis finished\n",
    "seed：", seed, "\n",
    "候选组合：", nrow(mediation_pairs), "\n",
    "成功模型：", nrow(mediation_results), "\n",
    "失败模型：", nrow(failed_results), "\n",
    "ACME P < 0.05：", nrow(mediation_sig), "\n",
    "ACME FDR < 0.05：", nrow(mediation_FDR_sig), "\n",
    sep = ""
  )
  
  return(
    list(
      pairs = mediation_pairs,
      results = mediation_results,
      significant = mediation_sig,
      FDR_significant = mediation_FDR_sig,
      failed = failed_results
    )
  )
}

select_top10_proteins_rf <- function(
    sig_results,
    data,
    min_proteins = 10,
    top_n = 10,
    ntree = 1000,
    seed = 0920
) {
  
  library(dplyr)
  library(randomForest)
  library(purrr)
  library(tibble)
  
  # 1. 获取所有 Outcome
  outcomes <- unique(sig_results$Outcome)
  
  result_list <- list()
  model_list <- list()
  
  
  # 2. 对每个 Outcome 分别运行
  for (y in outcomes) {
    
    cat("\n====================================\n")
    cat("Outcome:", y, "\n")
    
    
    # 当前 Outcome 显著相关的蛋白质
    proteins <- sig_results %>%
      filter(Outcome == y) %>%
      pull(Predictor) %>%
      unique()
    
    
    cat("候选蛋白质数量:", length(proteins), "\n")
    
    
    # 少于10个蛋白质则跳过
    if (length(proteins) < min_proteins) {
      
      cat("少于", min_proteins, "个蛋白质，跳过。\n")
      next
    }
    
    
    # 检查变量是否存在
    proteins <- proteins[
      proteins %in% colnames(data)
    ]
    
    if (!y %in% colnames(data)) {
      cat("Outcome 不存在于 data 中，跳过。\n")
      next
    }
    
    
    if (length(proteins) < min_proteins) {
      cat("数据中实际可用蛋白质少于", min_proteins, "个，跳过。\n")
      next
    }
    
    
    # 3. 构建 RF 数据
    rf_data <- data %>%
      dplyr::select(
        all_of(y),
        all_of(proteins)
      ) %>%
      filter(complete.cases(.))
    
    
    cat("Random Forest 样本量:", nrow(rf_data), "\n")
    
    
    # 4. Random Forest
    set.seed(seed)
    
    rf_model <- randomForest(
      x = rf_data[, proteins, drop = FALSE],
      y = rf_data[[y]],
      ntree = ntree,
      importance = TRUE
    )
    
    
    # 5. 提取变量重要性
    imp <- importance(rf_model)
    
    importance_df <- data.frame(
      Protein = rownames(imp),
      IncNodePurity = imp[, "IncNodePurity"],
      IncMSE = imp[, "%IncMSE"],
      stringsAsFactors = FALSE
    ) %>%
      arrange(desc(IncMSE)) %>%
      mutate(
        Outcome = y,
        Rank = row_number()
      )
    
    
    # 6. Top 10
    top10 <- importance_df %>%
      slice_head(n = top_n)
    
    
    result_list[[y]] <- top10
    model_list[[y]] <- rf_model
    
    cat("完成:", y, "\n")
  }
  
  
  # 7. 合并所有 Outcome
  
  if (length(result_list) == 0) {
    
    top10_all <- data.frame()
    
  } else {
    
    top10_all <- bind_rows(result_list)
  }
  
  
  return(
    list(
      top10 = top10_all,
      models = model_list
    )
  )
}
####修改变量名####
recode_AUC_outcome_enhanced <- function(data, outcome_col = "Outcome") {
  
  outcome_mapping <- c(
    # Bone outcomes - 你的实际变量名
    "MTotalBMD"    = "Whole Body BMD",
    "MSpineBMD"    = "Lumbar Spine BMD",
    "MTotalHipBMD" = "Total Hip BMD",
    "MHipNeckBMD"  = "Femoral Neck BMD",
    
    # Bone outcomes - 如果以后有这种命名，也能识别
    "WBTOT_BMD" = "Whole Body BMD",
    "TOT_BMD"   = "Lumbar Spine BMD",
    "HTOT_BMD"  = "Total Hip BMD",
    "NECK_BMD"  = "Femoral Neck BMD",
    
    # Fat outcomes - 你的实际变量名
    "TB_PFat"      = "Whole Body Fat %",
    "Trunk_PFat"   = "Trunk Fat %",
    "Android_PFat" = "Android Fat %",
    "Gynoid_PFat"  = "Gynoid Fat %",
    "A_G_ratio"    = "Android-to-Gynoid Fat Ratio",
    "FMI"          = "Fat Mass Index",
    
    # Fat outcomes - 兼容以前命名
    "WBTOT_PFAT"   = "Whole Body Fat %",
    "TRUNK_PFAT"   = "Trunk Fat %",
    "ANDROID_PFAT" = "Android Fat %",
    "GYNOID_PFAT"  = "Gynoid Fat %",
    "AGRatio"      = "Android-to-Gynoid Fat Ratio",
    
    # Muscle / lean outcomes
    "ASM"        = "Appendicular Skeletal Muscle Mass",
    "ASMI"        = "Appendicular Skeletal Muscle Mass Index",
    "ASM_weight_ratio"     = "Appendicular Skeletal Muscle Mass-to-Weight Ratio",
    "TBFFI"       = "Whole Body Fat-Free Mass Index",
    "TBLI"        = "Whole Body Lean Index",
    "FatfreeFatRatio" = "Fat-Free-to-Fat Mass Ratio"
  )
  
  smart_recode <- function(x) {
    
    if (is.na(x)) return(NA_character_)
    
    base <- x %>%
      as.character() %>%
      sub("_AUC_z$", "", ., ignore.case = TRUE) %>%
      sub("_AUC$", "", ., ignore.case = TRUE) %>%
      sub("AUC$", "", ., ignore.case = TRUE) %>%   # 关键：处理 MTotalBMDAUC 这种
      sub("_z$", "", ., ignore.case = TRUE)
    
    if (base %in% names(outcome_mapping)) {
      return(outcome_mapping[[base]])
    } else {
      return(base)
    }
  }
  
  new_labels <- vapply(
    data[[outcome_col]],
    smart_recode,
    FUN.VALUE = character(1),
    USE.NAMES = FALSE
  )
  
  valid_levels <- c(
    "Whole Body Fat %",
    "Trunk Fat %",
    "Android Fat %",
    "Gynoid Fat %",
    "Android-to-Gynoid Fat Ratio",
    "Fat Mass Index",
    
    "Whole Body BMD",
    "Lumbar Spine BMD",
    "Total Hip BMD",
    "Femoral Neck BMD",
    
    "Appendicular Skeletal Muscle Mass",
    "Appendicular Skeletal Muscle Mass Index",
    "Appendicular Skeletal Muscle Mass-to-Weight Ratio",
    "Whole Body Lean Mass Index",
    "Whole Body Fat-Free Mass Index",
    "Fat-Free-to-Fat Mass Ratio"
  )
  
  # 防止有未映射变量被转成 NA
  extra_levels <- setdiff(unique(new_labels), valid_levels)
  
  data[[outcome_col]] <- factor(
    new_labels,
    levels = c(valid_levels, extra_levels),
    ordered = TRUE
  )
  
  return(data)
}

recode_fatty <- function(data, var) {
  if (!var %in% colnames(data)) {
    stop(paste("Column", var, "not found in the data."))
  }
  
  # 定义脂肪酸名称映射
  fa_mapping <- list(
    "DHAFA" = "C22:6 n-3",
    "LAFA" = "C18:2 n-6",
    "FAw3FA" = "n3PUFA",
    "FAw6FA" = "n6PUFA",
    "PUFAFA" = "PUFA",
    "MUFAFA" = "MUFA",
    "SFAFA" = "SFA",
    "FAw6w3FA" = "n6PUFA/n3PUFA",
    "P_MUFA" = "PUFA/MUFA"
  )
  
  for (fa_name in names(fa_mapping)) {
    data[[var]] <- ifelse(grepl(fa_name, data[[var]]), 
                          fa_mapping[[fa_name]], 
                          data[[var]])
  }
  
  # 将 Predictor 列转换为因子，并指定顺序
  levels_original <- c("C22:6 n-3","C18:2 n-6","n3PUFA","n6PUFA","SFA","MUFA","PUFA","n6PUFA/n3PUFA","PUFA/MUFA")
  
  data[[var]] <- factor(data[[var]],  levels = levels_original)
  
  return(data)
}
####数据可视化####
plot_single_forest <- function(
    data,
    ncol = 5,
    point_color = "#1A365D",
    x_title = "Estimate (95% CI)",
    title = "ALSPAC (FOM)",
    subtitle = NULL,
    predictor_wrap_width = 18,
    outcome_wrap_width = 24,
    x_break_number = 4,
    x_expand = 0.03
) {
  
  # 加载需要的包
  requireNamespace("dplyr")
  requireNamespace("ggplot2")
  requireNamespace("scales")
  requireNamespace("stringr")
  requireNamespace("grid")
  
  # 检查必要变量
  required_vars <- c(
    "Outcome",
    "Predictor",
    "Estimate",
    "CI_low",
    "CI_high",
    "P_value"
  )
  
  missing_vars <- setdiff(
    required_vars,
    colnames(data)
  )
  
  if (length(missing_vars) > 0) {
    stop(
      paste0(
        "数据中缺少以下变量：",
        paste(missing_vars, collapse = ", ")
      )
    )
  }
  
  
  # 1. 保存原始Outcome和Predictor的因子顺序
  
  if (is.factor(data$Outcome)) {
    
    outcome_order_original <- levels(
      data$Outcome
    )
    
  } else {
    
    outcome_order_original <- unique(
      as.character(data$Outcome)
    )
  }
  
  
  if (is.factor(data$Predictor)) {
    
    predictor_order_original <- levels(
      data$Predictor
    )
    
  } else {
    
    predictor_order_original <- unique(
      as.character(data$Predictor)
    )
  }
  
  
  # 2. 整理绘图数据
  
  plot_data <- data %>%
    dplyr::mutate(
      
      Estimate = suppressWarnings(
        as.numeric(
          as.character(Estimate)
        )
      ),
      
      CI_low = suppressWarnings(
        as.numeric(
          as.character(CI_low)
        )
      ),
      
      CI_high = suppressWarnings(
        as.numeric(
          as.character(CI_high)
        )
      ),
      
      P_value = suppressWarnings(
        as.numeric(
          as.character(P_value)
        )
      ),
      
      Outcome = factor(
        as.character(Outcome),
        levels = outcome_order_original,
        ordered = TRUE
      ),
      
      Predictor = factor(
        as.character(Predictor),
        levels = predictor_order_original,
        ordered = TRUE
      ),
      
      P_group = factor(
        dplyr::if_else(
          !is.na(P_value) & P_value < 0.05,
          "P < 0.05",
          "P ≥ 0.05"
        ),
        levels = c(
          "P < 0.05",
          "P ≥ 0.05"
        )
      )
    ) %>%
    
    dplyr::filter(
      is.finite(Estimate),
      is.finite(CI_low),
      is.finite(CI_high),
      !is.na(Outcome),
      !is.na(Predictor)
    ) %>%
    
    droplevels()
  
  
  # 3. 提取筛选后的最终顺序
  
  outcome_order <- levels(
    plot_data$Outcome
  )
  
  predictor_order <- levels(
    plot_data$Predictor
  )
  
  # 4. 自动生成副标题
  
  if (is.null(subtitle)) {
    
    subtitle_info <- character(0)
    
    if ("Gender" %in% colnames(plot_data)) {
      
      gender_value <- unique(
        stats::na.omit(
          as.character(plot_data$Gender)
        )
      )
      
      if (length(gender_value) == 1) {
        
        subtitle_info <- c(
          subtitle_info,
          paste0(
            "Gender: ",
            gender_value
          )
        )
      }
    }
    
    
    if ("Model" %in% colnames(plot_data)) {
      
      model_value <- unique(
        stats::na.omit(
          as.character(plot_data$Model)
        )
      )
      
      if (length(model_value) == 1) {
        
        subtitle_info <- c(
          subtitle_info,
          paste0(
            "Model: ",
            model_value
          )
        )
      }
    }
    
    
    if (length(subtitle_info) > 0) {
      
      subtitle_use <- paste(
        subtitle_info,
        collapse = " | "
      )
      
    } else {
      
      subtitle_use <- NULL
    }
    
  } else {
    
    subtitle_use <- subtitle
  }
  
  
  # 5. 绘图
  
  p <- ggplot2::ggplot(
    data = plot_data,
    ggplot2::aes(
      x = Estimate,
      y = Predictor
    )
  ) +
    
    # 零效应参考线
    ggplot2::geom_vline(
      xintercept = 0,
      linetype = "dashed",
      linewidth = 0.55,
      color = "grey45"
    ) +
    
    # 95%置信区间
    ggplot2::geom_errorbar(
      ggplot2::aes(
        xmin = CI_low,
        xmax = CI_high,
        alpha = P_group
      ),
      orientation = "y",
      width = 0.22,
      linewidth = 0.70,
      color = point_color
    ) +
    
    # 点估计
    ggplot2::geom_point(
      ggplot2::aes(
        fill = P_group,
        alpha = P_group
      ),
      shape = 21,
      size = 2,
      stroke = 0.85,
      color = point_color
    ) +
    
    # 每个Outcome分面使用独立横坐标
    ggplot2::facet_wrap(
      ~ Outcome,
      ncol = ncol,
      scales = "free_x",
      drop = FALSE,
      labeller = ggplot2::labeller(
        Outcome = ggplot2::label_wrap_gen(
          width = outcome_wrap_width
        )
      )
    ) +
    
    # 不指定统一limits和breaks
    # 每个分面根据自身数据自动生成横坐标
    ggplot2::scale_x_continuous(
      breaks = scales::breaks_pretty(
        n = x_break_number
      ),
      labels = scales::label_number(
        accuracy = NULL,
        trim = TRUE
      ),
      expand = ggplot2::expansion(
        mult = c(
          x_expand,
          x_expand
        )
      )
    ) +
    
    # Predictor第一个水平显示在最上面
    ggplot2::scale_y_discrete(
      limits = rev(
        predictor_order
      ),
      drop = FALSE,
      labels = function(x) {
        
        stringr::str_wrap(
          x,
          width = predictor_wrap_width
        )
      }
    ) +
    
    # 显著结果实心，非显著结果空心
    ggplot2::scale_fill_manual(
      values = c(
        "P < 0.05" = point_color,
        "P ≥ 0.05" = "white"
      ),
      guide = "none"
    ) +
    
    # 非显著结果降低透明度
    ggplot2::scale_alpha_manual(
      values = c(
        "P < 0.05" = 1,
        "P ≥ 0.05" = 0.28
      ),
      guide = "none"
    ) +
    
    # 不设置统一xlim，否则会覆盖free_x
    ggplot2::coord_cartesian(
      clip = "off"
    ) +
    
    ggplot2::labs(
      title = title,
      subtitle = NULL,
      x = x_title,
      y = NULL,
      caption = NULL
    ) +
    
    ggplot2::theme_classic(
      base_size = 11
    ) +
    
    ggplot2::theme(
      
      # 不显示图例
      legend.position = "none",
      
      # 横坐标主网格线
      panel.grid.major.x = ggplot2::element_line(
        color = "grey90",
        linewidth = 0.35
      ),
      
      panel.grid.minor.x = ggplot2::element_blank(),
      panel.grid.major.y = ggplot2::element_blank(),
      panel.grid.minor.y = ggplot2::element_blank(),
      
      # 分面边框
      panel.border = ggplot2::element_rect(
        color = "grey75",
        fill = NA,
        linewidth = 0.45
      ),
      
      # 分面标题背景
      strip.background = ggplot2::element_rect(
        fill = "#EEF2F6",
        color = "grey75",
        linewidth = 0.45
      ),
      
      # 分面标题
      strip.text = ggplot2::element_text(
        face = "bold",
        size = 10,
        lineheight = 0.95,
        margin = ggplot2::margin(
          t = 6,
          r = 5,
          b = 6,
          l = 5
        )
      ),
      
      axis.line.y = ggplot2::element_blank(),
      axis.ticks.y = ggplot2::element_blank(),
      
      # 横坐标刻度
      axis.text.x = ggplot2::element_text(
        color = "black",
        size = 9
      ),
      
      # Predictor名称
      axis.text.y = ggplot2::element_text(
        color = "black",
        size = 8.5,
        lineheight = 0.9
      ),
      
      # 横坐标标题
      axis.title.x = ggplot2::element_text(
        face = "bold",
        size = 11,
        margin = ggplot2::margin(
          t = 9
        )
      ),
      
      # 主标题
      plot.title = ggplot2::element_text(
        face = "bold",
        size = 15,
        hjust = 0
      ),
      
      # 副标题
      plot.subtitle = ggplot2::element_text(
        size = 10,
        color = "grey30",
        margin = ggplot2::margin(
          b = 8
        )
      ),
      
      # 图注
      plot.caption = ggplot2::element_text(
        size = 8.5,
        color = "grey35",
        hjust = 0,
        lineheight = 1.1,
        margin = ggplot2::margin(
          t = 10
        )
      ),
      
      # 分面之间的距离
      panel.spacing = grid::unit(
        1.1,
        "lines"
      ),
      
      # 整体边距
      plot.margin = ggplot2::margin(
        t = 12,
        r = 15,
        b = 10,
        l = 10
      )
    )
  
  
  return(p)
}
####*****总库*****####
dataalspac <- read_sav("D:/OneDrive/Papers/2.1 中老年人骨量肌肉和脂肪酸/Database/ALSPAC原始数据/Li_B4535_22Oct25.sav")

labels <- sapply(dataalspac, function(x) {
  lb <- attr(x, "label")
  if (is.null(lb)) NA else lb
})

## 变量对照表
var_table <- data.frame(
  var_name = names(labels),
  label = labels,
  stringsAsFactors = FALSE
)

# 变量取值对照表
label_table <- lapply(names(dataalspac), function(v){
  
  labs <- attr(dataalspac[[v]], "labels")
  
  if(!is.null(labs)){
    data.frame(
      variable = v,
      value = as.numeric(labs),
      label = names(labs)
    )
  }
})

label_table <- do.call(rbind, label_table)

a <- var_table[var_table$var_name == "tn6_F7",]
a <- label_table[label_table$variable == "fm1ob100",]# HRT,1为Yes，2为No
a1 <- label_table[label_table$variable == "fm1sa202",] # 补充剂，1为Yes，0为No
a2 <- label_table[label_table$variable == "fm1ob120",]
a3 <- label_table[label_table$variable == "fm1dx219",]	

a <- label_table[label_table$variable == "IL8_FOM1",]
a <- var_table[var_table$var_name == "IL8_FOM1",]

####G0数据库：双胎的母亲，只保留一个ID####
dup_id <- unique(dataalspac$cidB4535[
  duplicated(dataalspac$cidB4535)
])
dup_rows_all <- dataalspac[
  dataalspac$cidB4535 %in% dup_id, 
]
####剔除重复的
dataalspac_sum <- dataalspac %>%
  group_by(cidB4535) %>%
  slice(1) %>%
  ungroup()
####************fatty acids数据************####
## 查看FOM脂肪酸变量
fa_table <- subset(
  var_table,
  grepl("fatty acid", label, ignore.case=TRUE) &
    grepl("FOM", label, ignore.case=TRUE)
)

fa_table <- fa_table[
  grepl("^Ratio", fa_table$label, ignore.case = TRUE) &
    !grepl("conjugated", fa_table$label, ignore.case = TRUE),
]
# 最终的脂肪酸数据
FA_data <- dataalspac_sum[,c("cidB4535", fa_table$var_name)]
# 计算脂肪酸比值
FA_data$FAw6w3FA_FOM1 <-FA_data$FAw6FA_FOM1/FA_data$FAw3FA_FOM1
FA_data$FAw6w3FA_FOM2 <-FA_data$FAw6FA_FOM2/FA_data$FAw3FA_FOM2

FA_data$P_MUFA_FOM1 <-FA_data$PUFAFA_FOM1/FA_data$MUFAFA_FOM1
FA_data$P_MUFA_FOM2 <-FA_data$PUFAFA_FOM2/FA_data$MUFAFA_FOM2

####FOM1的脂肪酸####
FA_FOM1 <- FA_data %>%
  dplyr::select(cidB4535, ends_with("FOM1")) %>%
  tidyr::drop_na()

FA_dup <- FA_FOM1[FA_FOM1$cidB4535 %in% dup_id,]

FA_FOM2 <- FA_data %>%
  dplyr::select(cidB4535, ends_with("FOM2")) %>%
  tidyr::drop_na()

####FOM1和FOM2的均值####
FA_vars <- c("DHAFA", "LAFA", "FAw3FA", "FAw6FA", "PUFAFA", "MUFAFA", "SFAFA","FAw6w3FA", "P_MUFA")

# 计算均值，不允许有缺失值
for (fa in FA_vars) {
  
  col_fom1 <- paste0(fa, "_FOM1")
  col_fom2 <- paste0(fa, "_FOM2")
  mean_col <- paste0(fa, "_mean")
  
  # 只有FOM1和FOM2均不缺失时才计算均值
  FA_data[[mean_col]] <- ifelse(
    !is.na(FA_data[[col_fom1]]) &
      !is.na(FA_data[[col_fom2]]),
    
    (
      FA_data[[col_fom1]] +
        FA_data[[col_fom2]]
    ) / 2,
    
    NA_real_
  )
}
#FA_mean_data <- FA_data[, c("cidB4535", paste0(FA_vars, "_mean"))]
FA_mean_data <- FA_data [complete.cases(FA_data ),]
#********验证平均值计算是否正确
colnames(FA_mean_data)
a <- FA_mean_data[,c("DHAFA_FOM1", "DHAFA_FOM2", "DHAFA_mean")]
####************BMD变量处理************####
## 提取 BMD + Age 变量
bmd_table <- subset(
  var_table,
  (grepl("Total BMD", label, ignore.case = TRUE) |
     grepl("Spine BMD", label, ignore.case = TRUE) |
     grepl("Hip Total BMD", label, ignore.case = TRUE) |
     grepl("Hip Neck BMD", label, ignore.case = TRUE) |
     grepl("Total Fat Mass", label, ignore.case = TRUE) |
     grepl("Age at attendance", label, ignore.case = TRUE)) &
    grepl("FOM", label, ignore.case = TRUE)
)

## 提取变量名
bmd_vars <- bmd_table$var_name

## 在对照表修改列名
bmd_table$FOM <- sub(".*FOM\\s*([0-9]+).*", "\\1", bmd_table$label)
bmd_table$type <- NA
bmd_table$type[grepl("Total BMD", bmd_table$label, ignore.case=TRUE)] <- "MTotalBMD"
bmd_table$type[grepl("Spine BMD", bmd_table$label, ignore.case=TRUE)] <- "MSpineBMD"
bmd_table$type[grepl("Hip Total BMD", bmd_table$label, ignore.case=TRUE)] <- "MTotalHipBMD"
bmd_table$type[grepl("Hip Neck BMD", bmd_table$label, ignore.case=TRUE)] <- "MHipNeckBMD"
bmd_table$type[grepl("Total Fat Mass", bmd_table$label, ignore.case=TRUE)] <- "MTotalFatMass"
bmd_table$type[grepl("Age at attendance", bmd_table$label, ignore.case=TRUE)] <- "Mage"
bmd_table$colnames <- paste0(bmd_table$type, "FOM", bmd_table$FOM)

DXA_data <- dataalspac_sum[,c("cidB4535",bmd_table$var_name)]
# 根据对照组修改变量名
for(i in 1:nrow(bmd_table)){
  names(DXA_data)[names(DXA_data)==bmd_table$var_name[i]] <- bmd_table$colnames[i]
}
# 去掉标签
DXA_data <- data.frame(haven::zap_labels(DXA_data))
####DXA宽数据，算出BMDAUC####
DXA_data_wide <- DXA_data[complete.cases(DXA_data),]

bone_prefix <- c("MTotalBMD","MSpineBMD","MTotalHipBMD","MHipNeckBMD")
age_vars    <- paste0("MageFOM", 1:4)

for (pre in bone_prefix) {
  bmd_vars <- paste0(pre,"FOM",1:4)
  auc_name <- paste0(pre,"AUC")
  
  DXA_data_wide[[auc_name]] <- sapply(seq_len(nrow(DXA_data_wide)), function(i){
    ages   <- as.numeric(DXA_data_wide[i, age_vars])
    values <- as.numeric(DXA_data_wide[i, bmd_vars])
    if (any(is.na(ages)) || any(is.na(values))) return(NA_real_)
    trapz(ages, values)
  })
}

BMD_data_wide_AUC <- DXA_data_wide[,c("cidB4535","MTotalBMDAUC","MSpineBMDAUC","MTotalHipBMDAUC","MHipNeckBMDAUC")]
####验证AUC计算####
test_age_vars <- c("MageFOM1", "MageFOM2", "MageFOM3", "MageFOM4")
test_bmd_vars <- c("MTotalBMDFOM1", "MTotalBMDFOM2", "MTotalBMDFOM3", "MTotalBMDFOM4")

x_values <- as.numeric(DXA_data_wide[2, test_age_vars])
y_values <- as.numeric(DXA_data_wide[2, test_bmd_vars])

print("年龄轴 (X):")
print(x_values)
print("BMD数值轴 (Y):")
print(y_values)

# 调用函数计算单人的 AUC
single_auc_result <- trapz(x_values, y_values)
print(paste("受试者的 MTotalBMD AUC 为:", single_auc_result))
####骨密度长数据####
DXA_long <- DXA_data %>%
  pivot_longer(
    cols = -cidB4535,                     
    names_to = c(".value", "FOM"),       
    names_pattern = "(.*)FOM([1-4])"    
  ) %>%
  tidyr::drop_na() %>% 
  arrange(cidB4535, FOM)

#*************有重复观测，取unique ID的第一条观测
DXA_long <- DXA_long %>%
  group_by(cidB4535, FOM) %>%
  slice(1) %>%
  ungroup()

a <- unique(DXA_long$cidB4535)
table(DXA_long$FOM)
####计算四次随访的平均体脂####
DXA_data$MTotalFatMass_mean <- rowMeans(DXA_data[, c("MTotalFatMassFOM1","MTotalFatMassFOM2","MTotalFatMassFOM3","MTotalFatMassFOM4")], na.rm = TRUE)
MTotalFatMass <- DXA_data[,c("cidB4535","MTotalFatMass_mean","MageFOM1")]
MTotalFatMass <- MTotalFatMass[complete.cases(MTotalFatMass),]
####************体脂肌肉变量处理************####
patterns <- c(
  "Total Fat Mass",
  "Trunk Fat Mass",
  "Android Fat Mass",
  "Gynoid Fat Mass",
  
  "Total Total Mass",
  "Trunk Total Mass",
  "Android Total Mass",
  "Gynoid Total Mass",
  
  "Arms Lean Mass", #肌肉
  "Legs Lean Mass",

  "Total Fat Free Mass", #肌肉+BMC
  "Total Lean Mass",
  "Height",
  "Weight",
  "Age at attendance"
)

Fat_ASM_names <- var_table[
  grepl(paste(patterns, collapse = "|"), var_table$label, ignore.case = TRUE) &
    grepl("FOM", var_table$label, ignore.case = TRUE) &
    !grepl("Sitting", var_table$label, ignore.case = TRUE),
]

Fat_ASM_data <- dataalspac_sum[,c("cidB4535", Fat_ASM_names$var_name)]

# 变量重新命名
Fat_ASM_data <- Fat_ASM_data %>%
  rename_with(
    ~ Fat_ASM_names$label[match(., Fat_ASM_names$var_name)],
    .cols = all_of(Fat_ASM_names$var_name)
  )


# 计算体脂percentage
visits <- c("FOM1", "FOM2", "FOM3", "FOM4")
for (v in visits) {
  # Total body PFat
  Fat_ASM_data[[paste0("TB_PFat_", v)]] <-
    Fat_ASM_data[[paste0("Total Fat Mass (g): ", v)]] /
    Fat_ASM_data[[paste0("Total Total Mass (g): ", v)]]
  # Trunk
  Fat_ASM_data[[paste0("Trunk_PFat_", v)]] <-
    Fat_ASM_data[[paste0("Trunk Fat Mass  (g): ", v)]] /
    Fat_ASM_data[[paste0("Trunk Total Mass (g): ", v)]]
  # Android
  Fat_ASM_data[[paste0("Android_PFat_", v)]] <-
    Fat_ASM_data[[paste0("Android Fat Mass (g): ", v)]] /
    Fat_ASM_data[[paste0("Android Total Mass (g): ", v)]]
  # Gynoid
  Fat_ASM_data[[paste0("Gynoid_PFat_", v)]] <-
    Fat_ASM_data[[paste0("Gynoid Fat Mass (g): ", v)]] /
    Fat_ASM_data[[paste0("Gynoid Total Mass (g): ", v)]]
  # A/G
  Fat_ASM_data[[paste0("A_G_ratio_", v)]] <-
    Fat_ASM_data[[paste0("Android_PFat_", v)]] /
    Fat_ASM_data[[paste0("Gynoid_PFat_", v)]] 
 # 计算FMI
  height_m <- Fat_ASM_data[[paste0("Height (cm): ", v)]] * 0.01
  Fat_ASM_data[[paste0("FMI_", v)]] <-
    Fat_ASM_data[[paste0("Total Fat Mass (g): ", v)]]* 0.001 /
    (height_m^2)
}

colnames(Fat_ASM_data) <- gsub(
  "Total Fat Free Mass \\(g\\): ",
  "TB_Fat_free_",
  colnames(Fat_ASM_data)
)

# 计算ASMI,TBFFI,TBLI
for (v in visits) {
  
  height_m <- Fat_ASM_data[[paste0("Height (cm): ", v)]] * 0.01
  
  Fat_ASM_data[[paste0("ASM_", v)]] <-
    (
      Fat_ASM_data[[paste0("Arms Lean Mass (g) : ", v)]] +
        Fat_ASM_data[[paste0("Legs Lean Mass (g): ", v)]]
    ) * 0.001 
  
  Fat_ASM_data[[paste0("ASMI_", v)]] <-
    (
      Fat_ASM_data[[paste0("Arms Lean Mass (g) : ", v)]] +
        Fat_ASM_data[[paste0("Legs Lean Mass (g): ", v)]]
    ) * 0.001 / (height_m^2)
  
  Fat_ASM_data[[paste0("ASM_weight_ratio_", v)]] <-
    (
      Fat_ASM_data[[paste0("Arms Lean Mass (g) : ", v)]] +
        Fat_ASM_data[[paste0("Legs Lean Mass (g): ", v)]]
    ) * 0.001 / (Fat_ASM_data[[paste0("Weight (kg): ", v)]])
  
  Fat_ASM_data[[paste0("TBFFI_", v)]] <-
    Fat_ASM_data[[paste0("TB_Fat_free_", v)]] * 0.001 / (height_m^2)
  
  Fat_ASM_data[[paste0("TBLI_", v)]] <-
    Fat_ASM_data[[paste0("Total Lean Mass (g): ", v)]] * 0.001 / (height_m^2)
  
  Fat_ASM_data[[paste0("FatfreeFatRatio_", v)]] <-
      Fat_ASM_data[[paste0("TB_Fat_free_", v)]] /
        Fat_ASM_data[[paste0("Total Fat Mass (g): ", v)]]
}

colnames(Fat_ASM_data) <- gsub(
  "Age at attendance \\(years\\): ",
  "Mage_",
  colnames(Fat_ASM_data)
)
# 筛选想要的变量
Fat_ASM_data_filter <- Fat_ASM_data %>%
  dplyr::select(cidB4535, matches("TB_PFat|Trunk_PFat|Android_PFat|Gynoid_PFat|ratio|FMI|ASM|ASMI|TB_Fat_free|Mage|TBFFI|TBLI|FatfreeFatRatio|ASM_weight_ratio"))
####验证瘦体重是肌肉还是肌肉+BMC####
patterns <- c(
  "Total Fat Mass",
  "Total Total Mass",
  "Total Lean Mass",
  "Total BMC",
  "Total Bone Mass",
  "Total Fat Free Mass",
  "Total Tissue Mass ",
  "Trunk Lean"
)

Fat_ASM_names <- var_table[
  grepl(paste(patterns, collapse = "|"), var_table$label, ignore.case = TRUE) &
    grepl("FOM1", var_table$label, ignore.case = TRUE) &
    !grepl("Sitting", var_table$label, ignore.case = TRUE),
]
a <- dataalspac_sum[,c("cidB4535", Fat_ASM_names$var_name)]

#### 验证瘦体重是否是全身的肌肉相加
# Total Tissue Mass = Total Fat Mass + Total Lean Mass
# Total Fat Free Mass = Total Lean Mass + Total BMC
# Total Mass = Total Fat Mass + Total Lean Mass + Total BMC

####计算平均肌肉+BMC####
Fat_ASM_data_filter$TB_Fat_free_mean <- rowMeans(Fat_ASM_data_filter[, c("TB_Fat_free_FOM1","TB_Fat_free_FOM2","TB_Fat_free_FOM3","TB_Fat_free_FOM4")], na.rm = TRUE)
####肌肉+体脂长数据####
Fat_ASM_data_filter_clean <- Fat_ASM_data_filter %>%
  mutate(across(-cidB4535, zap_labels))

Fat_ASM_long <- Fat_ASM_data_filter_clean %>%
  pivot_longer(
    cols = -cidB4535,
    names_to = c(".value", "FOM"),
    names_pattern = "(.+)_FOM(\\d+)"
  )%>%
  tidyr::drop_na()
colnames(Fat_ASM_long)
####************蛋白质************####
## 提取变量
protein_table <- subset(
  var_table,
  (grepl("NPX", label, ignore.case = TRUE) &
    grepl("FOM", label, ignore.case = TRUE))
)
protein_vars <- protein_table$var_name

protein_data <- dataalspac_sum[,c("cidB4535",protein_vars)]

# 剔除缺失值
protein_data_clean <- protein_data %>%
  filter(
    !if_all(
      all_of(protein_vars),
      ~ is.na(.) | . %in% c(-1, -11, -9999)
    )
  )

####******其他变量******####
Other_cov_table <- subset(
  var_table,
  (grepl("Vitamin D", label, ignore.case = TRUE) |
     grepl("calcium", label, ignore.case = TRUE) |
     grepl("bisphosphonate", label, ignore.case = TRUE) |
     grepl("contraceptive", label, ignore.case = TRUE) |
     grepl("Had a period/menstrual bleeding in the previous 12 month", label, ignore.case = TRUE)|
     grepl("Currently taking hormone replacement therapy", label, ignore.case = TRUE)
     ) &
    grepl("FOM", label, ignore.case = TRUE) &
    !grepl("How long", label, ignore.case = TRUE) &
    !grepl("Length", label, ignore.case = TRUE) 
)

Other_cov_table$FOM <- sub(".*FOM\\s*([0-9]+).*", "\\1", Other_cov_table$label)

Other_cov_table$type[grepl("Currently taking oral contraceptives", Other_cov_table$label, ignore.case=TRUE)] <- "oral_contraceptives"
Other_cov_table$type[grepl("Currently using contraceptive injection", Other_cov_table$label, ignore.case=TRUE)] <- "injection_contraceptives"
Other_cov_table$type[grepl("period/menstrual", Other_cov_table$label, ignore.case=TRUE)] <- "menopause"

Other_cov_table$type[grepl("Hormone Replacement Therapy tablets|hormone replacement therapy - tablets",Other_cov_table$label,ignore.case = TRUE)] <- "HRT_tables"
Other_cov_table$type[grepl("Hormone Replacement Therapy creams|hormone replacement therapy - cream",Other_cov_table$label,ignore.case = TRUE)] <- "HRT_creams"
Other_cov_table$type[grepl("Hormone Replacement Therapy patches|hormone replacement therapy - patches",Other_cov_table$label,ignore.case = TRUE)] <- "HRT_patchs"
Other_cov_table$type[Other_cov_table$label == "Currently taking hormone replacement therapy: FOM1"] <- "HRT"

Other_cov_table$type[Other_cov_table$label == "DV: Taking any calcium (without Vitamin D) supplements: FOM1"] <- "Mcalcium"
Other_cov_table$type[Other_cov_table$label == "DV: Taking any Vitamin D supplements (with or without calcium): FOM1"] <- "MvitaminD"
Other_cov_table$type[Other_cov_table$label == "DV: Taking any bisphosphonate: FOM1"] <- "Mbisphosphonate"

Other_cov_table$colnames <- paste0(Other_cov_table$type, "FOM", Other_cov_table$FOM)
Other_cov_table <- Other_cov_table[complete.cases(Other_cov_table),]

# 提取数据库中的变量并且修改变量名
Other_cov_data <- dataalspac_sum[,c("cidB4535",Other_cov_table$var_name)]

for(i in 1:nrow(Other_cov_table)){
  names(Other_cov_data)[names(Other_cov_data)==Other_cov_table$var_name[i]] <- Other_cov_table$colnames[i]
}
table(Other_cov_data$MvitaminDFOM1)
table(Other_cov_data$McalciumFOM1)
####混杂取值情况####
## 1. 去掉 haven 标签
Other_cov_data_clean <- haven::zap_labels(Other_cov_data)

## 2. 去掉 ID 列
data_summary <- Other_cov_data_clean %>%
  dplyr::select(-any_of("cidB4535"))

## 3. 自动判断变量类型的函数
judge_var_type <- function(x, cat_cutoff = 10) {
  
  x_nonmiss <- x[!is.na(x)]
  
  if (length(x_nonmiss) == 0) {
    return("all_missing")
  }
  
  if (is.character(x) || is.factor(x) || is.logical(x)) {
    return("categorical")
  }
  
  if (is.numeric(x)) {
    
    n_unique <- dplyr::n_distinct(x_nonmiss)
    
    if (n_unique <= cat_cutoff) {
      return("categorical")
    } else {
      return("continuous")
    }
  }
  
  return("categorical")
}

## 4. 判断每个变量属于连续变量还是定性变量
var_type_df <- tibble(
  variable = names(data_summary),
  var_type = sapply(data_summary, judge_var_type)
)

continuous_vars <- var_type_df %>%
  filter(var_type == "continuous") %>%
  pull(variable)

categorical_vars <- var_type_df %>%
  filter(var_type %in% c("categorical", "all_missing")) %>%
  pull(variable)

## 5. 连续变量汇总函数
summarize_continuous <- function(x, var_name) {
  
  x_nonmiss <- x[!is.na(x)]
  
  if (length(x_nonmiss) == 0) {
    
    return(tibble(
      variable = var_name,
      type = "continuous",
      level = NA_character_,
      N = 0,
      missing = sum(is.na(x)),
      mean = NA_real_,
      sd = NA_real_,
      median = NA_real_,
      Q1 = NA_real_,
      Q3 = NA_real_,
      min = NA_real_,
      max = NA_real_,
      freq = NA_integer_,
      percent = NA_real_
    ))
  }
  
  tibble(
    variable = var_name,
    type = "continuous",
    level = NA_character_,
    N = sum(!is.na(x)),
    missing = sum(is.na(x)),
    mean = mean(x, na.rm = TRUE),
    sd = sd(x, na.rm = TRUE),
    median = median(x, na.rm = TRUE),
    Q1 = as.numeric(quantile(x, 0.25, na.rm = TRUE)),
    Q3 = as.numeric(quantile(x, 0.75, na.rm = TRUE)),
    min = min(x, na.rm = TRUE),
    max = max(x, na.rm = TRUE),
    freq = NA_integer_,
    percent = NA_real_
  )
}

## 6. 定性变量汇总函数
summarize_categorical <- function(x, var_name) {
  
  x_chr <- as.character(x)
  x_chr[is.na(x_chr)] <- "Missing"
  
  freq_tab <- as.data.frame(table(x_chr), stringsAsFactors = FALSE)
  names(freq_tab) <- c("level", "freq")
  
  total_n <- sum(freq_tab$freq)
  missing_n <- sum(freq_tab$freq[freq_tab$level == "Missing"])
  non_missing_n <- total_n - missing_n
  
  freq_tab %>%
    mutate(
      variable = var_name,
      type = "categorical",
      N = non_missing_n,
      missing = missing_n,
      percent = freq / total_n * 100,
      mean = NA_real_,
      sd = NA_real_,
      median = NA_real_,
      Q1 = NA_real_,
      Q3 = NA_real_,
      min = NA_real_,
      max = NA_real_
    ) %>%
    dplyr::select(
      variable, type, level, N, missing,
      mean, sd, median, Q1, Q3, min, max,
      freq, percent
    )
}

## 7. 分别汇总连续变量和定性变量
continuous_result <- map_dfr(
  continuous_vars,
  ~ summarize_continuous(data_summary[[.x]], .x)
)

categorical_result <- map_dfr(
  categorical_vars,
  ~ summarize_categorical(data_summary[[.x]], .x)
)

## 8. 合并结果
result <- bind_rows(
  continuous_result,
  categorical_result
) %>%
  arrange(match(variable, names(data_summary)))

####混杂长数据####
#*********HRT
for(i in 2:4){
  cols <- paste0(c("HRT_tables","HRT_patchs","HRT_creams"), "FOM", i)
  newcol <- paste0("HRTFOM", i)
  
  Other_cov_data[[newcol]] <- ifelse(
    rowSums(!is.na(Other_cov_data[, cols])) == 0,
    NA,
    as.integer(rowSums(Other_cov_data[, cols] == 1, na.rm = TRUE) > 0)
  )
}
# HRT_FOM1也要修改一下赋值，统一为0为No
Other_cov_data$HRTFOM1[Other_cov_data$HRTFOM1 == 2] <- 0
#*********避孕药
for(i in 1:4){
  cols <- paste0(c("oral_contraceptives","injection_contraceptives"), "FOM", i)
  newcol <- paste0("contraceptivesFOM", i)
  
  Other_cov_data[[newcol]] <- ifelse(
    rowSums(!is.na(Other_cov_data[, cols])) == 0,
    NA,
    as.integer(rowSums(Other_cov_data[, cols] == 1, na.rm = TRUE) > 0)
  )
}



a <- Other_cov_data %>%
  dplyr::select(HRT_tablesFOM2, HRT_patchsFOM2, HRT_creamsFOM2, HRTFOM2)

a <- Other_cov_data %>%
  dplyr::select(oral_contraceptivesFOM2, injection_contraceptivesFOM2, contraceptivesFOM2)

#*********转换长数据
Other_cov_data_filter <- Other_cov_data[,c("cidB4535","MvitaminDFOM1", "McalciumFOM1", "MbisphosphonateFOM1",
                                           "contraceptivesFOM1","contraceptivesFOM2","contraceptivesFOM3","contraceptivesFOM4",
                                           "menopauseFOM1","menopauseFOM2","menopauseFOM3","menopauseFOM4",
                                           "HRTFOM1","HRTFOM2","HRTFOM3","HRTFOM4"
                                           )]

static_vars <- c("MvitaminD", "Mcalcium", "Mbisphosphonate")

Other_cov_long <- Other_cov_data_filter %>%
  pivot_longer(
    cols = contains("FOM"),
    names_to = c(".value", "FOM"),
    names_pattern = "(.*)FOM(\\d+)"
  ) %>%
  # 让单时点变量在 FOM1-4 保持一致
  group_by(cidB4535) %>%
  mutate(across(all_of(static_vars), ~ first(na.omit(.)))) %>%
  ungroup()

Other_cov_long <- Other_cov_long[complete.cases(Other_cov_long),]
#*********绝经方式重新赋值，1为绝经，0为没有
Other_cov_long$menopause[Other_cov_long$menopause == 1] <- 0
Other_cov_long$menopause[Other_cov_long$menopause == 2] <- 1

a <- dataalspac_sum[dataalspac_sum$cidB4535 == "500",c("cidB4535","fm1ob120","fm2ob120","fm3ob120","fm4ob120")]
table(Other_cov_long$MvitaminD)
table(Other_cov_long$Mcalcium)
table(Other_cov_long$Mbisphosphonate)
table(Other_cov_long$contraceptives)
table(Other_cov_long$menopause)
table(Other_cov_long$HRT)
#*********定性定量变量定义好
factor_name<-c("Mcalcium","MvitaminD","Mbisphosphonate","HRT","contraceptives","menopause")
for(i in factor_name ){
  Other_cov_long[[i]] <-  as.factor(Other_cov_long[[i]])
}

####混杂宽数据####
# 新建变量保存多个时点的变量/筛选出最终混杂/定性定量定义好
Other_cov_data_wide <- Other_cov_data %>%
  rowwise() %>%
  mutate(
    contraceptives_follow = {
      vals <- c_across(matches("oral_contraceptivesFOM|injection_contraceptivesFOM"))
      if (all(is.na(vals))) NA_integer_ else as.integer(any(vals == 1, na.rm = TRUE))
    },
    HRT_follow = {
      vals <- c_across(matches("HRTFOM|HRT_creamsFOM|HRT_tablesFOM|HRT_patchsFOM"))
      if (all(is.na(vals))) NA_integer_ else as.integer(any(vals == 1, na.rm = TRUE))
    },
    menopause_follow = { #注意绝经是回答2也就是“没有月经出血”才重新赋值为1
      vals <- c_across(matches("menopauseFOM"))
      if (all(is.na(vals))) NA_integer_
      else if (any(vals == 2, na.rm = TRUE)) 1L
      else 0L
    }
  ) %>%
  ungroup()

table(Other_cov_data_wide$contraceptives_follow)
table(Other_cov_data_wide$HRT_follow)
# a <- Other_cov_data_wide %>%
#   select(
#     cidB4535,
#     contains("oral_contraceptivesFOM"),
#     contains("injection_contraceptivesFOM"),
#     contraceptives_follow
#   )

# a <- Other_cov_data_wide %>%
#   select(
#     cidB4535,
#     contains("HRT"),
#     HRT_follow
#   )

# a <- Other_cov_data_wide %>%
#   select(
#     cidB4535,
#     contains("menopause"),
#     menopause_follow
#   )
# a <- dataalspac_sum[,c("fm1ob120","fm2ob120","fm2ob120","fm2ob120")]
# a <- a[complete.cases(a),]
#******************最终纳入的混杂
Other_cov_data_final <- Other_cov_data_wide[,c("cidB4535","McalciumFOM1","MvitaminDFOM1","MbisphosphonateFOM1","HRT_follow","contraceptives_follow","menopause_follow")]
Other_cov_data_final <- Other_cov_data_final[complete.cases(Other_cov_data_final),]
#******************混杂定量定性定义好
factor_name<-c("McalciumFOM1","MvitaminDFOM1","MbisphosphonateFOM1","HRT_follow","contraceptives_follow","menopause_follow")
for(i in factor_name ){
  Other_cov_data_final[[i]] <-  as.factor(Other_cov_data_final[[i]])
}
####身高体重####
a1 <- var_table[grepl("Weight", var_table$label, ignore.case = TRUE), ]

HeightWeight_names <- var_table[
  var_table$label %in% c(
    "Height (cm): FOM1",
    "Height (cm): FOM2",
    "Height (cm): FOM3",
    "Height (cm): FOM4",
    
    "Weight (kg): FOM1",
    "Weight (kg): FOM2",
    "Weight (kg): FOM3",
    "Weight (kg): FOM4"
  ),
]

HeightWeight_names <- HeightWeight_names %>%
  mutate(
    
    # 判断身高或体重
    Part = case_when(
      str_detect(label, regex("Height", ignore_case = TRUE)) ~ "Height",
      str_detect(label, regex("Weight", ignore_case = TRUE)) ~ "Weight",
      TRUE ~ NA_character_
    ),
    
    # 提取FOM1、FOM2、FOM3、FOM4
    Visit = str_extract(
      label,
      "FOM\\d+"
    ),
    
    # 生成Height_FOM1、Weight_FOM1等新变量名
    New_names = paste0(
      Part,
      "_",
      Visit
    )
  )

HeightWeight_data <- dataalspac_sum[,colnames(dataalspac_sum) %in% c("cidB4535", HeightWeight_names$var_name)]
HeightWeight_data <- HeightWeight_data %>%
  rename_with(
    ~ HeightWeight_names$New_name[match(., HeightWeight_names$var_name)],
    .cols = all_of(HeightWeight_names$var_name)
  )
colnames(HeightWeight_data)
#********转换为长数据
HeightWeight_data_clean <- HeightWeight_data %>%
  mutate(across(-cidB4535, zap_labels))

HeightWeight_long <- HeightWeight_data_clean %>%
  mutate(
    across(
      -cidB4535,
      ~ haven::zap_labels(.x)
    )
  ) %>%
  pivot_longer(
    cols = -cidB4535,
    names_to = c(".value", "FOM"),
    names_pattern = "^(Height|Weight)_FOM(\\d+)$"
  ) %>%
  mutate(
    FOM = as.integer(FOM)
  ) %>%
  dplyr::select(
    cidB4535,
    Height,
    Weight,
    FOM
  ) %>%
  arrange(
    cidB4535,
    FOM
  )%>%
  tidyr::drop_na()


HeightWeight_long <- HeightWeight_long %>%
  mutate(
    BMI = Weight / (Height / 100)^2
  )
####******混杂定义******####
Covariates_glm_lean <- c("Mage","MTotalFatMass","McalciumFOM1","MvitaminDFOM1","HRT_follow","contraceptives_follow","menopause_follow") #,"MbisphosphonateFOM1"
Covariates_glm_fat <- c("Mage","TB_Fat_free","McalciumFOM1","MvitaminDFOM1","HRT_follow","contraceptives_follow","menopause_follow") #,"MbisphosphonateFOM1"

Covariates_lmer_lean <- c("Mage","MTotalFatMass","Mcalcium","MvitaminD","Mbisphosphonate","HRT","contraceptives","menopause") 
Covariates_lmer_fat <- c("Mage","TB_Fat_free","Mcalcium","MvitaminD","Mbisphosphonate","HRT","contraceptives","menopause") 

Covariates_lmer_inter_lean <- c("MageFOM1","MTotalFatMass","Mcalcium","MvitaminD","Mbisphosphonate","HRT","contraceptives","menopause") 
Covariates_lmer_inter_fat <- c("MageFOM1","TB_Fat_free","Mcalcium","MvitaminD","Mbisphosphonate","HRT","contraceptives","menopause") 
####******LMM分析-FOM1脂肪酸******####
data_list <- list(Other_cov_long, DXA_long, dplyr::select(Fat_ASM_long, -"Mage"))
Cov_DXA <- data_list %>% purrr::reduce(dplyr::inner_join, by = c("cidB4535","FOM")) %>%
  dplyr::filter(stats::complete.cases(.))

data_list <- list(FA_FOM1,Cov_DXA)
data2 <- data_list %>% purrr::reduce(dplyr::inner_join, by = "cidB4535") %>%
  dplyr::filter(stats::complete.cases(.))
# 查看重复观测
dup_id <- unique(data2[, c("cidB4535","FOM")][
  duplicated(data2[, c("cidB4535","FOM")]), 
])
dup_row_data2 <- data2[
  data2$cidB4535 %in% dup_id$cidB4535 &
    data2$FOM %in% dup_id$FOM,
]
#**************暴露结局标准化
data2_filter_z <- scale_columns(data2, c(colnames(data2)[grepl("_FOM1", colnames(data2))], setdiff(c(colnames(DXA_long), colnames(Fat_ASM_long)),c("cidB4535","FOM","Mage"))))

a <- unique(data2_filter_z$cidB4535)

colnames(data2_filter_z) <- recode(colnames(data2_filter_z),
                                   "cidB4535" = "ID")

####LMM####
X <- paste0(colnames(data2)[grepl("_FOM1", colnames(data2))],"_z")
Y_fat <- c("TB_PFat_z",  "Trunk_PFat_z", "Android_PFat_z", "Gynoid_PFat_z", "A_G_ratio_z","FMI_z")
Y_lean1 <- c("MTotalBMD_z", "MSpineBMD_z","MTotalHipBMD_z","MHipNeckBMD_z","ASM_z", "ASMI_z", "TBFFI_z","TBLI_z") #,"ASM_weight_ratio_z"
Y_lean2 <- c("FatfreeFatRatio_z")

lmm_results2_fat <- process_lmer(X, Y_fat, data2_filter_z, Covariates_lmer_fat,0)

lmm_results2_lean <- rbind(process_lmer(X, Y_lean1, data2_filter_z, Covariates_lmer_lean,0),
                           process_lmer(X, Y_lean2, data2_filter_z, setdiff(Covariates_lmer_lean, "MTotalFatMass"),0)
                           )
lmm_results2 <- rbind(lmm_results2_fat, lmm_results2_lean)
lmm_results2_sig <- lmm_results2[lmm_results2$P_value < 0.05,]
####可视化####
plot_data1 <- recode_AUC_outcome_enhanced(lmm_results2, "Outcome")
plot_data1 <- recode_fatty(plot_data1, "Predictor")

p_forest <- plot_single_forest(
  data = plot_data1,
  
  ncol = 5,
  
  point_color = "#1A365D",
  
  x_title = "Estimate (95% CI)",
  
  title = "ALSPAC (G0): FA (FOM1) & DXA (FOM1-4)",
  
  subtitle = NULL
  
)

ggsave(
  filename = "Figure 3_G0.pdf",
  plot = p_forest,
  width = 16,
  height = 12,
  units = "in",
  bg = "white",
  limitsize = FALSE
)

####可视化-火山图####
plot_data1 <- recode_AUC_outcome_enhanced(lmm_results2, "Outcome")
plot_data1 <- recode_fatty(plot_data1, "Predictor")

plot_volcano_elegant_gender <- function(
    data,
    title = NULL,
    colors = c("#D4A99A", "#9AA9B1"),
    p_cutoff = 0.05,
    outcome_wrap_width = 22,
    facet_nrow = NULL,
    facet_ncol = NULL,
    show_legend = TRUE,
    show_title = TRUE,
    label_significant = TRUE,
    label_size = 3.0,
    max_labels_per_gender = 8
) {
  
  library(ggplot2)
  library(dplyr)
  library(ggrepel)
  library(grid)
  
  # 1. 数据准备
  
  plot_data <- data %>%
    mutate(
      Gender = factor(
        Gender,
        levels = c("Female", "Male")
      ),
      
      # 防止 P = 0 导致 Inf
      P_value_plot = ifelse(
        P_value <= 0,
        .Machine$double.xmin,
        P_value
      ),
      
      neg_log10_p = -log10(P_value_plot),
      
      Significant = ifelse(
        P_value < p_cutoff,
        "P < 0.05",
        "P ≥ 0.05"
      )
    )
  
  
  # 2. 性别颜色
  
  gender_colors <- setNames(
    colors,
    c("Female", "Male")
  )
  
  
  # 3. 筛选需要标注的显著脂肪酸
  #
  # 每个 Outcome × Gender：
  # 只标 P 值最小的前 N 个
  # 防止标签过多
  
  label_data <- plot_data %>%
    filter(
      P_value < p_cutoff
    ) 
  
  # 4. 将标签进一步分为左侧和右侧
  #
  # Estimate < 0：标签向左
  # Estimate >= 0：标签向右
  
  label_left <- label_data %>%
    filter(
      Estimate < 0
    )
  
  label_right <- label_data %>%
    filter(
      Estimate >= 0
    )
  
  
  # 5. 绘制基础火山图
  
  p <- ggplot(
    plot_data,
    aes(
      x = Estimate,
      y = neg_log10_p
    )
  ) +
    
    
    # β = 0
    
    geom_vline(
      xintercept = 0,
      linetype = "dotdash",
      color = "#64748B",
      linewidth = 0.45
    ) +
    
    
    # P = 0.05
    
    geom_hline(
      yintercept = -log10(p_cutoff),
      linetype = "dashed",
      color = "#94A3B8",
      linewidth = 0.45
    ) +
    
    
    # 非显著结果
    
    geom_point(
      data = plot_data %>%
        filter(
          P_value >= p_cutoff
        ),
      
      aes(
        color = Gender,
        fill = Gender
      ),
      
      shape = 21,
      size = 2.0,
      stroke = 0.5,
      alpha = 0.25
    ) +
    
    
    # 显著结果
    
    geom_point(
      data = plot_data %>%
        filter(
          P_value < p_cutoff
        ),
      
      aes(
        color = Gender,
        fill = Gender
      ),
      
      shape = 21,
      size = 2.0,
      stroke = 0.8,
      alpha = 0.95
    ) +
    
    
    # Outcome 分面
    
    facet_wrap(
      ~ Outcome,
      nrow = facet_nrow,
      ncol = facet_ncol,
      
      labeller = labeller(
        Outcome = label_wrap_gen(
          width = outcome_wrap_width
        )
      )
    ) +
    
    
    # 性别颜色
    
    scale_color_manual(
      values = gender_colors,
      name = "Gender"
    ) +
    
    scale_fill_manual(
      values = gender_colors,
      name = "Gender"
    ) +
    
    
    # Y轴
    
    scale_y_continuous(
      expand = expansion(
        mult = c(
          0.05,
          0.25
        )
      )
    ) +
    
    
    # X轴
    #
    # 左右留出较大空间给标签
    
    scale_x_continuous(
      expand = expansion(
        mult = c(
          0.30,
          0.30
        )
      )
    ) +
    
    
    # 坐标轴标题
    
    labs(
      x = expression(beta),
      y = expression(-log[10](italic(P))),
      title = if(show_title) title else NULL
    ) +
    
    
    # 6. 主题
    
    theme_classic(
      base_size = 14
    ) +
    
    theme(
      
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      
      
      # 分面标题
      strip.background = element_rect(
        fill = "#F8FAFC",
        color = "#E2E8F0",
        linewidth = 0.6
      ),
      
      strip.text = element_text(
        face = "bold",
        size = 13,
        color = "#0F172A",
        lineheight = 1.1,
        margin = margin(
          b = 6,
          t = 6
        )
      ),
      
      
      # 坐标轴
      axis.line = element_line(
        color = "#CBD5E1",
        linewidth = 0.5
      ),
      
      axis.text = element_text(
        size = 11,
        color = "#475569"
      ),
      
      axis.title = element_text(
        size = 14,
        face = "bold",
        color = "#0F172A"
      ),
      
      axis.title.x = element_text(
        margin = margin(
          t = 8
        )
      ),
      
      axis.title.y = element_text(
        margin = margin(
          r = 8
        )
      ),
      
      
      # 分面间距
      panel.spacing = unit(
        1.4,
        "lines"
      ),
      
      
      # 图边距
      plot.margin = unit(
        c(
          0.6,
          0.8,
          0.6,
          0.8
        ),
        "cm"
      ),
      
      
      # 主标题
      plot.title = element_text(
        face = "bold",
        size = 18,
        color = "#0F172A",
        margin = margin(
          b = 10
        )
      )
    )
  
  
  # 7. 添加脂肪酸标签
  #
  # 左右分别 repel
  
  if (
    label_significant &&
    nrow(label_data) > 0
  ) {
    
    
    # 左侧标签
    
    if (
      nrow(label_left) > 0
    ) {
      
      p <- p +
        
        geom_text_repel(
          data = label_left,
          
          aes(
            label = Predictor,
            color = Gender
          ),
          
          size = label_size,
          
          fontface = "plain",
          
          direction = "both",
          
          hjust = 1,
          
          # 标签与点之间距离
          box.padding = 0.7,
          
          point.padding = 0.35,
          
          # 标签之间排斥力度
          force = 4,
          
          # 标签与原始点之间吸引力
          force_pull = 0.3,
          
          # 连线
          min.segment.length = 0,
          
          segment.color = "black",
          
          segment.linewidth = 0.3,
          
          segment.alpha = 0.7,
          
          # 允许 ggrepel 充分寻找位置
          max.time = 5,
          
          max.iter = 20000,
          
          # 不因为重叠而自动删除标签
          max.overlaps = Inf,
          
          show.legend = FALSE,
          
          seed = 123
        )
    }
    
    
    # 右侧标签
    
    if (
      nrow(label_right) > 0
    ) {
      
      p <- p +
        
        geom_text_repel(
          data = label_right,
          
          aes(
            label = Predictor,
            color = Gender
          ),
          
          size = label_size,
          
          fontface = "plain",
          
          direction = "both",
          
          hjust = 0,
          
          # 标签与点之间距离
          box.padding = 0.7,
          
          point.padding = 0.35,
          
          # 标签之间排斥力度
          force = 4,
          
          # 标签与原始点之间吸引力
          force_pull = 0.3,
          
          # 连线
          min.segment.length = 0,
          
          segment.color = "#94A3B8",
          
          segment.linewidth = 0.3,
          
          segment.alpha = 0.7,
          
          # 增加计算时间
          max.time = 5,
          
          max.iter = 20000,
          
          # 不自动删除标签
          max.overlaps = Inf,
          
          show.legend = FALSE,
          
          seed = 123
        )
    }
  }
  
  
  # 8. 图例
  
  if (
    !show_legend
  ) {
    
    p <- p +
      
      theme(
        legend.position = "none"
      )
    
  } else {
    
    p <- p +
      
      theme(
        
        legend.position = "top",
        
        legend.direction = "horizontal",
        
        legend.justification = "left",
        
        legend.text = element_text(
          size = 10,
          color = "#334155",
          face = "bold"
        ),
        
        legend.title = element_text(
          size = 10,
          color = "#0F172A",
          face = "bold"
        ),
        
        legend.margin = margin(
          b = 8
        )
      ) +
      
      guides(
        
        color = guide_legend(
          override.aes = list(
            size = 3.5,
            alpha = 1
          )
        ),
        
        fill = guide_legend(
          override.aes = list(
            size = 3.5,
            alpha = 1
          )
        )
      )
  }
  
  return(p)
}


p_gender_volcano <- plot_volcano_elegant_gender(
  data = plot_data1,
  
  title = "ALSPAC (G0): FA (FOM1) & DXA (FOM1-4)",
  
  colors = c(
    "#D4A99A",
    "#9AA9B1"
  ),
  p_cutoff = 0.05,
  
  outcome_wrap_width = 25,
  
  facet_ncol = 5,
  
  label_significant = TRUE
)

ggsave(
  filename = "Figure 3_G0.pdf",
  plot = p_gender_volcano,
  width = 20,
  height = 14,
  units = "in",
  bg = "white",
  limitsize = FALSE
)
###验证LMM####
y_safe <- "MSpineBMD_z"
x_safe <- "FAw6FA_FOM1_z"
cov_safe <- Covariates_lmer_lean
data <- data2_filter_z

formula_text <- paste(
  y_safe, "~",
  x_safe, "+",
  paste(cov_safe, collapse = " + "),
  "+ (1|ID)"
)

formula_full <- as.formula(formula_text)


model <-    lmer(
  formula_full,
  data = data,
  control = lmerControl(
    optimizer = "bobyqa",
    optCtrl = list(maxfun = 1e5)
  )
)

summary(model)
####LMM*时间交互效应####
FOM1_age <- DXA_long[DXA_long$FOM == 1,c("cidB4535","Mage")]
colnames(FOM1_age) <- recode(colnames(FOM1_age),
                             "Mage" = "MageFOM1"
                             )

data2_inter <- merge(data2_filter_z, FOM1_age, by.x = "ID", by.y = "cidB4535")

colnames(data2_inter) <- recode(colnames(data2_inter),
                                "FOM"= "Visit")
data2_inter$Visit <- paste0("FOM", data2_inter$Visit)


X <- paste0(colnames(data2)[grepl("_FOM1", colnames(data2))],"_z")
Y_fat <- c("TB_PFat_z",  "Trunk_PFat_z", "Android_PFat_z", "Gynoid_PFat_z", "A_G_ratio_z","FMI_z")
Y_lean1 <- c("MTotalBMD_z", "MSpineBMD_z","MTotalHipBMD_z","MHipNeckBMD_z","ASM_z", "ASMI_z", "TBFFI_z","TBLI_z") #,"ASM_weight_ratio_z"
Y_lean2 <- c("FatfreeFatRatio_z")

lmm_results2_inter_fat <- process_lmer_inter(X, Y_fat, data2_inter, Covariates_lmer_inter_fat, 0, "Visit", TRUE)

lmm_results2_inter_lean <- rbind(process_lmer_inter(X, Y_lean1, data2_inter, Covariates_lmer_inter_lean, 0, "Visit", TRUE),
                                 process_lmer_inter(X, Y_lean2, data2_inter, setdiff(Covariates_lmer_inter_lean, "MTotalFatMass"), 0, "Visit", TRUE)
                                 )

lmm_results2_inter_output <- rbind(lmm_results2_inter_fat, lmm_results2_inter_lean)

lmm_results2_inter_output <- lmm_results2_inter_output[lmm_results2_inter_output$Term_Type == "Interaction",c("Outcome", "Term_Label", "Estimate", "Std. Error", "P_value","Significance", "Gender")]

lmm_results2_inter_output <- recode_AUC_outcome_enhanced(lmm_results2_inter_output, "Outcome")
lmm_results2_inter_output <- recode_fatty(lmm_results2_inter_output, "Term_Label")
lmm_results2_inter_output_sig <- lmm_results2_inter_output[lmm_results2_inter_output$P_value < 0.05,]

writexl::write_xlsx(lmm_results2_inter_output, "lmm_results2_inter_output_G0.xlsx")

####******中介效应分析******####
F1age <- DXA_long[DXA_long$FOM == "1",c("cidB4535", "Mage")]
F1BMI <- HeightWeight_long[HeightWeight_long$FOM == "1", c("cidB4535", "BMI")]

data_list <- list(F1age, Other_cov_data_final, F1BMI, FA_FOM1, dplyr::select(DXA_long[DXA_long$FOM == "2",], -"Mage"), dplyr::select(Fat_ASM_long[Fat_ASM_long$FOM == "2", ], -"Mage"), protein_data_clean)
data_med_v1 <- data_list %>% purrr::reduce(dplyr::inner_join, by = "cidB4535") %>%
  dplyr::filter(stats::complete.cases(.))

data_med_final <- scale_columns(data_med_v1, c(setdiff(colnames(FA_FOM1), "cidB4535"), setdiff(c(colnames(DXA_long), colnames(Fat_ASM_long)),c("cidB4535","FOM","Mage")), protein_vars))

summary_data_med <- summarize_all_variables(
  data = data_med_final,
  categorical_unique_max = 10
)
####脂肪酸&体成分####
X <- paste0(setdiff(colnames(FA_FOM1), "cidB4535") ,"_z")
Y_fat <- c("TB_PFat_z",  "Trunk_PFat_z", "Android_PFat_z", "Gynoid_PFat_z", "A_G_ratio_z","FMI_z")
Y_lean1 <- c("MTotalBMD_z", "MSpineBMD_z","MTotalHipBMD_z","MHipNeckBMD_z","ASM_z", "ASMI_z", "TBFFI_z","TBLI_z") #,"ASM_weight_ratio_z"
Y_lean2 <- c("FatfreeFatRatio_z")

FA_fat_results <- process_glm(X, Y_fat, data_med_final, covariates = Covariates_glm_fat, 0)
FA_lean_results1 <- process_glm(X, Y_lean1, data_med_final, covariates = Covariates_glm_lean, 0)
FA_lean_results2 <- process_glm(X, Y_lean2, data_med_final, covariates = setdiff(Covariates_glm_lean, "MTotalFatMass"), 0)

FA_DXA_results <- rbind(FA_fat_results, FA_lean_results1, FA_lean_results2)
FA_DXA_results_sig <- FA_DXA_results[FA_DXA_results$P_value < 0.05,]

FA_DXA_overlap <- FA_DXA_results_sig %>%
  inner_join(
    lmm_results2_sig,
    by = c(
      "Gender",
      "Predictor",
      "Outcome"
    ),
    suffix = c("_FA_DXA", "_lmer")
  )

FA_DXA_overlap_sig <- FA_DXA_overlap[,c("Predictor", "Outcome", "Gender")]
FA_DXA_overlap_sig_highlight <- recode_AUC_outcome_enhanced(FA_DXA_overlap_sig, "Outcome")
FA_DXA_overlap_sig_highlight <- recode_fatty(FA_DXA_overlap_sig_highlight, "Predictor")
####可视化####
FA_DXA_results_output <- recode_AUC_outcome_enhanced(FA_DXA_results, "Outcome")
FA_DXA_results_output <- recode_fatty(FA_DXA_results_output, "Predictor")
FA_DXA_results_output$Model <- "FA(FOM1)&DXA(FOM2)"

plot_lmm_gender_forest <- function(
    data,
    model = "LMM_FAF7",
    gender_order = c("Female", "Male"),
    gender_labels = c("Female", "Male"),
    gender_colors = c("#DB2777", "#1D4ED8"),
    gender_shapes = c(22, 24),
    outcome_order = NULL,
    predictor_order = NULL,
    highlight_data = NULL,
    highlight_color = "#D62728",
    predictor_label_hjust = 1.04,
    predictor_label_size = 2.65,
    panel_spacing_x = 5.2,
    left_margin = 80,
    ncol = 6,
    x_limit = NULL,
    axis_expand = 1.08,
    x_title = "LMM standardized estimate (95% CI)",
    title = paste0(
      "Associations of fatty acids with body-composition outcomes ",
      "according to gender"
    ),
    show_order = FALSE,
    show_legend = TRUE
) {
  
  library(dplyr)
  library(ggplot2)
  library(tibble)
  library(grid)
  
  required_vars <- c(
    "Outcome",
    "Predictor",
    "Estimate",
    "CI_low",
    "CI_high",
    "P_value",
    "Gender",
    "Model"
  )
  
  missing_vars <- setdiff(
    required_vars,
    colnames(data)
  )
  
  if (length(missing_vars) > 0) {
    stop(
      "数据中缺少以下变量：",
      paste(
        missing_vars,
        collapse = ", "
      )
    )
  }
  
  if (
    length(gender_order) != length(gender_labels) ||
    length(gender_order) != length(gender_colors) ||
    length(gender_order) != length(gender_shapes)
  ) {
    stop(
      paste0(
        "gender_order、gender_labels、gender_colors和",
        "gender_shapes的长度必须一致。"
      )
    )
  }
  
  predictor_levels_original <- if (
    is.factor(data$Predictor)
  ) {
    levels(data$Predictor)
  } else {
    unique(
      as.character(
        data$Predictor
      )
    )
  }
  
  outcome_levels_original <- if (
    is.factor(data$Outcome)
  ) {
    levels(data$Outcome)
  } else {
    unique(
      as.character(
        data$Outcome
      )
    )
  }
  
  gender_label_map_original <- setNames(
    gender_labels,
    gender_order
  )
  
  gender_color_map_original <- setNames(
    gender_colors,
    gender_order
  )
  
  gender_shape_map_original <- setNames(
    gender_shapes,
    gender_order
  )
  
  plot_data <- data %>%
    filter(
      Model == model,
      Gender %in% gender_order
    ) %>%
    mutate(
      Outcome = as.character(
        Outcome
      ),
      Predictor = as.character(
        Predictor
      ),
      Gender = as.character(
        Gender
      ),
      across(
        c(
          Estimate,
          CI_low,
          CI_high,
          P_value
        ),
        ~ suppressWarnings(
          as.numeric(
            as.character(.x)
          )
        )
      )
    ) %>%
    filter(
      is.finite(Estimate),
      is.finite(CI_low),
      is.finite(CI_high)
    )
  
  if (nrow(plot_data) == 0) {
    stop(
      paste0(
        "筛选后没有数据。请检查 model = ",
        model,
        " 以及 Gender 设置。"
      )
    )
  }
  
  if (
    "Predictor_raw" %in%
    colnames(plot_data)
  ) {
    
    plot_data$Predictor_raw <- as.character(
      plot_data$Predictor_raw
    )
    
  } else {
    
    plot_data$Predictor_raw <-
      plot_data$Predictor
  }
  
  if (
    "Outcome_raw" %in%
    colnames(plot_data)
  ) {
    
    plot_data$Outcome_raw <- as.character(
      plot_data$Outcome_raw
    )
    
  } else {
    
    plot_data$Outcome_raw <-
      plot_data$Outcome
  }
  
  plot_data$Highlight <- FALSE
  
  if (!is.null(highlight_data)) {
    
    highlight_required <- c(
      "Predictor",
      "Outcome",
      "Gender"
    )
    
    highlight_missing <- setdiff(
      highlight_required,
      colnames(highlight_data)
    )
    
    if (length(highlight_missing) > 0) {
      stop(
        "highlight_data中缺少以下变量：",
        paste(
          highlight_missing,
          collapse = ", "
        )
      )
    }
    
    highlight_key <- highlight_data %>%
      transmute(
        Predictor_raw =
          as.character(Predictor),
        Outcome_raw =
          as.character(Outcome),
        Gender =
          as.character(Gender),
        Highlight = TRUE
      ) %>%
      distinct()
    
    plot_data <- plot_data %>%
      dplyr::select(
        -Highlight
      ) %>%
      left_join(
        highlight_key,
        by = c(
          "Predictor_raw",
          "Outcome_raw",
          "Gender"
        )
      ) %>%
      mutate(
        Highlight = if_else(
          is.na(Highlight),
          FALSE,
          Highlight
        )
      )
    
    message(
      "成功匹配的 highlight 结果数：",
      sum(
        plot_data$Highlight,
        na.rm = TRUE
      )
    )
  }
  
  genders_present <- unique(
    plot_data$Gender
  )
  
  available_genders <- gender_order[
    gender_order %in%
      genders_present
  ]
  
  if (length(available_genders) == 0) {
    stop(
      "当前数据中没有可用于绘图的Gender。"
    )
  }
  
  gender_order <- available_genders
  
  gender_labels <- unname(
    gender_label_map_original[
      gender_order
    ]
  )
  
  gender_colors <- unname(
    gender_color_map_original[
      gender_order
    ]
  )
  
  gender_shapes <- unname(
    gender_shape_map_original[
      gender_order
    ]
  )
  
  outcomes_present <- unique(
    plot_data$Outcome
  )
  
  if (is.null(outcome_order)) {
    
    outcome_order <-
      outcome_levels_original[
        outcome_levels_original %in%
          outcomes_present
      ]
    
    outcome_extra <- setdiff(
      outcomes_present,
      outcome_order
    )
    
    outcome_order <- c(
      outcome_order,
      outcome_extra
    )
    
  } else {
    
    outcome_order <- as.character(
      outcome_order
    )
    
    outcome_order <- outcome_order[
      outcome_order %in%
        outcomes_present
    ]
    
    outcome_extra <- setdiff(
      outcomes_present,
      outcome_order
    )
    
    outcome_order <- c(
      outcome_order,
      outcome_extra
    )
  }
  
  predictors_present <- unique(
    plot_data$Predictor
  )
  
  if (is.null(predictor_order)) {
    
    predictor_order <-
      predictor_levels_original[
        predictor_levels_original %in%
          predictors_present
      ]
    
    predictor_extra <- setdiff(
      predictors_present,
      predictor_order
    )
    
    predictor_order <- c(
      predictor_order,
      predictor_extra
    )
    
  } else {
    
    predictor_order <- as.character(
      predictor_order
    )
    
    predictor_order <- predictor_order[
      predictor_order %in%
        predictors_present
    ]
    
    predictor_extra <- setdiff(
      predictors_present,
      predictor_order
    )
    
    predictor_order <- c(
      predictor_order,
      predictor_extra
    )
  }
  
  predictor_order <- unique(
    predictor_order
  )
  
  if (length(predictor_order) == 0) {
    stop(
      "没有可用于绘图的脂肪酸变量。"
    )
  }
  
  if (isTRUE(show_order)) {
    
    print(
      data.frame(
        Plot_order_from_top =
          seq_along(
            predictor_order
          ),
        Predictor =
          predictor_order,
        row.names = NULL
      )
    )
  }
  
  gender_label_map <- setNames(
    gender_labels,
    gender_order
  )
  
  color_values <- setNames(
    gender_colors,
    gender_labels
  )
  
  shape_values <- setNames(
    gender_shapes,
    gender_labels
  )
  
  if (length(gender_order) == 1) {
    
    gender_offsets <- setNames(
      0,
      gender_order
    )
    
  } else {
    
    gender_offsets <- setNames(
      seq(
        from = 0.20,
        to = -0.20,
        length.out =
          length(
            gender_order
          )
      ),
      gender_order
    )
  }
  
  plot_data <- plot_data %>%
    mutate(
      
      Outcome = factor(
        Outcome,
        levels = outcome_order
      ),
      
      Predictor = factor(
        Predictor,
        levels = rev(
          predictor_order
        )
      ),
      
      Gender_label = factor(
        unname(
          gender_label_map[
            Gender
          ]
        ),
        levels = gender_labels
      ),
      
      y_base = as.numeric(
        Predictor
      ),
      
      y_offset = unname(
        gender_offsets[
          Gender
        ]
      ),
      
      y_position =
        y_base +
        y_offset,
      
      Significance = factor(
        if_else(
          !is.na(P_value) &
            P_value < 0.05,
          "P < 0.05",
          "P ≥ 0.05"
        ),
        levels = c(
          "P < 0.05",
          "P ≥ 0.05"
        )
      ),
      
      Fill_group = if_else(
        Significance ==
          "P < 0.05",
        paste0(
          as.character(
            Gender_label
          ),
          "__significant"
        ),
        paste0(
          as.character(
            Gender_label
          ),
          "__nonsignificant"
        )
      )
    ) %>%
    arrange(
      Outcome,
      Predictor,
      Gender_label
    )
  
  label_data <- plot_data %>%
    group_by(
      Outcome,
      Predictor
    ) %>%
    summarise(
      Highlight = any(
        Highlight,
        na.rm = TRUE
      ),
      .groups = "drop"
    ) %>%
    mutate(
      y_position =
        as.numeric(
          Predictor
        ),
      Predictor_label =
        as.character(
          Predictor
        )
    )
  
  duplicate_results <- plot_data %>%
    count(
      Outcome,
      Predictor,
      Gender,
      name = "n"
    ) %>%
    filter(
      n > 1
    )
  
  if (nrow(duplicate_results) > 0) {
    warning(
      paste0(
        "部分Outcome × Predictor × Gender组合存在重复结果，",
        "图中可能出现重叠点。"
      )
    )
  }
  
  if (is.null(x_limit)) {
    
    x_max <- max(
      abs(
        c(
          plot_data$Estimate,
          plot_data$CI_low,
          plot_data$CI_high
        )
      ),
      na.rm = TRUE
    )
    
    if (
      !is.finite(x_max) ||
      x_max == 0
    ) {
      x_max <- 1
    }
    
    x_max <-
      x_max *
      axis_expand
    
    x_range <- c(
      -x_max,
      x_max
    )
    
  } else if (
    length(x_limit) == 1
  ) {
    
    x_max <- abs(
      as.numeric(
        x_limit
      )
    )
    
    if (
      !is.finite(x_max) ||
      x_max == 0
    ) {
      stop(
        "x_limit必须是大于0的数值。"
      )
    }
    
    x_range <- c(
      -x_max,
      x_max
    )
    
  } else if (
    length(x_limit) == 2
  ) {
    
    x_range <- sort(
      as.numeric(
        x_limit
      )
    )
    
    if (
      any(
        !is.finite(
          x_range
        )
      ) ||
      x_range[1] ==
      x_range[2]
    ) {
      stop(
        "x_limit的两个值必须为不同的有限数值。"
      )
    }
    
  } else {
    
    stop(
      "x_limit必须是一个数值或长度为2的数值向量。"
    )
  }
  
  n_predictors <- length(
    predictor_order
  )
  
  zebra_data <- tibble(
    y_idx =
      seq_len(
        n_predictors
      )
  ) %>%
    filter(
      y_idx %% 2 == 1
    )
  
  significant_fill_names <- paste0(
    gender_labels,
    "__significant"
  )
  
  nonsignificant_fill_names <- paste0(
    gender_labels,
    "__nonsignificant"
  )
  
  fill_values <- c(
    
    setNames(
      gender_colors,
      significant_fill_names
    ),
    
    setNames(
      rep(
        "#FFFFFF",
        length(
          gender_labels
        )
      ),
      nonsignificant_fill_names
    )
  )
  
  p <- ggplot() +
    
    geom_rect(
      data = zebra_data,
      aes(
        xmin = -Inf,
        xmax = Inf,
        ymin =
          y_idx - 0.5,
        ymax =
          y_idx + 0.5
      ),
      inherit.aes = FALSE,
      fill = "#F8FAFC",
      alpha = 0.85
    ) +
    
    geom_vline(
      xintercept = 0,
      color = "#64748B",
      linewidth = 0.50,
      linetype = "dashed"
    ) +
    
    geom_segment(
      data = plot_data,
      aes(
        x = CI_low,
        xend = CI_high,
        y = y_position,
        yend = y_position,
        color = Gender_label,
        alpha = Significance
      ),
      linewidth = 0.85,
      lineend = "round"
    ) +
    
    geom_point(
      data = plot_data,
      aes(
        x = Estimate,
        y = y_position,
        color = Gender_label,
        fill = Fill_group,
        shape = Gender_label
      ),
      size = 2.8,
      stroke = 0.85
    ) +
    
    geom_text(
      data =
        label_data %>%
        filter(
          !Highlight
        ),
      aes(
        x = -Inf,
        y = y_position,
        label = Predictor_label
      ),
      inherit.aes = FALSE,
      hjust = predictor_label_hjust,
      size = predictor_label_size,
      color = "#334155",
      show.legend = FALSE
    ) +
    
    geom_text(
      data =
        label_data %>%
        filter(
          Highlight
        ),
      aes(
        x = -Inf,
        y = y_position,
        label = Predictor_label
      ),
      inherit.aes = FALSE,
      hjust = predictor_label_hjust,
      size = predictor_label_size,
      color = highlight_color,
      fontface = "bold",
      show.legend = FALSE
    ) +
    
    facet_wrap(
      ~ Outcome,
      ncol = ncol,
      scales = "free_x",
      labeller = labeller(
        Outcome =
          label_wrap_gen(
            width = 24
          )
      )
    ) +
    
    scale_color_manual(
      name = "Sex",
      values =
        color_values,
      breaks =
        gender_labels,
      drop = FALSE
    ) +
    
    scale_shape_manual(
      name = "Sex",
      values =
        shape_values,
      breaks =
        gender_labels,
      drop = FALSE
    ) +
    
    scale_fill_manual(
      values =
        fill_values,
      guide = "none"
    ) +
    
    scale_alpha_manual(
      values = c(
        "P < 0.05" = 1,
        "P ≥ 0.05" = 0.30
      ),
      guide = "none"
    ) +
    
    scale_x_continuous(
      #limits = x_range,
      labels =
        scales::label_number(
          accuracy = 0.01,
          trim = TRUE
        ),
      expand =
        expansion(
          mult = c(
            0.08,
            0.08
          )
        )
    ) +
    
    scale_y_continuous(
      breaks =
        seq_len(
          n_predictors
        ),
      labels = NULL,
      expand =
        expansion(
          add = c(
            0.65,
            0.65
          )
        )
    ) +
    
    coord_cartesian(
      clip = "off"
    ) +
    
    labs(
      x = x_title,
      y = NULL,
      title = title,
      subtitle = NULL
    ) +
    
    guides(
      
      color =
        guide_legend(
          order = 1,
          override.aes =
            list(
              shape =
                gender_shapes,
              fill =
                gender_colors,
              alpha = 1,
              size = 3.2
            )
        ),
      
      shape =
        guide_legend(
          order = 1
        )
    ) +
    
    theme_minimal(
      base_size = 11,
      base_family = "sans"
    ) +
    
    theme(
      
      panel.grid.major.y =
        element_blank(),
      
      panel.grid.minor =
        element_blank(),
      
      panel.grid.major.x =
        element_line(
          color = "#E8EDF3",
          linewidth = 0.40
        ),
      
      panel.border =
        element_rect(
          color = "#D7DEE7",
          fill = NA,
          linewidth = 0.60
        ),
      
      panel.background =
        element_blank(),
      
      strip.background =
        element_rect(
          fill = "#F1F5F9",
          color = "#D7DEE7",
          linewidth = 0.60
        ),
      
      strip.text =
        element_text(
          size = 10.5,
          face = "bold",
          color = "#0F172A",
          lineheight = 0.95,
          margin =
            ggplot2::margin(
              t = 7,
              r = 5,
              b = 7,
              l = 5
            )
        ),
      
      axis.text.y =
        element_blank(),
      
      axis.ticks.y =
        element_blank(),
      
      axis.text.x =
        element_text(
          size = 10.5,
          color = "#475569"
        ),
      
      axis.title.x =
        element_text(
          size = 11,
          face = "bold",
          color = "#0F172A",
          margin =
            ggplot2::margin(
              t = 10
            )
        ),
      
      plot.title =
        element_text(
          size = 16,
          face = "bold",
          color = "#0F172A",
          hjust = 0,
          margin =
            ggplot2::margin(
              b = 4
            )
        ),
      
      legend.position =
        if (isTRUE(show_legend)) "top" else "none",
      
      legend.justification =
        "left",
      
      legend.direction =
        "horizontal",
      
      legend.title =
        element_text(
          size = 10,
          face = "bold",
          color = "#1E293B"
        ),
      
      legend.text =
        element_text(
          size = 9.5,
          color = "#334155"
        ),
      
      legend.key.width =
        unit(
          0.9,
          "cm"
        ),
      
      legend.box.margin =
        ggplot2::margin(
          b = 0,
          l = -8
        ),
      
      panel.spacing.x =
        unit(
          panel_spacing_x,
          "lines"
        ),
      
      panel.spacing.y =
        unit(
          1.4,
          "lines"
        ),
      
      plot.margin =
        ggplot2::margin(
          t = 15,
          r = 20,
          b = 15,
          l = left_margin
        )
    )
  
  return(p)
}

p1 <- plot_lmm_gender_forest(
  data = FA_DXA_results_output,
  model = "FA(FOM1)&DXA(FOM2)",
  gender_order = c("Female", "Male"),
  gender_labels = c("Female", "Male"),
  gender_colors = c("#D55E00", "#0072B2"),
  gender_shapes = c(22, 24),
  highlight_data = FA_DXA_overlap_sig_highlight,
  highlight_color = "#D62728",
  
  predictor_label_hjust = 1.1,
  predictor_label_size = 3.5,
  
  panel_spacing_x = 7.2,
  left_margin = 100,
  
  ncol = 5,
  x_title = "Estimate (95% CI)",
  title = "ALSPAC(G0): FA (FOM1) & DXA (FOM2)",
  show_legend = FALSE
)

ggsave(
  filename = "G0_FA&DXA_med.pdf",
  plot = p1,
  width = 18,
  height = 15,
  units = "in",
  bg = "white",
  limitsize = FALSE
)

ggsave(
  filename = "G0_FA&DXA_med.png",
  plot = p1,
  width = 18,
  height = 15,
  units = "in",
  dpi = 500,
  bg = "white"
)
####脂肪酸&蛋白质####
X <- paste0(setdiff(colnames(FA_FOM1), "cidB4535") ,"_z")
Y <- paste0(protein_vars,"_z")

FA_protein_results <- process_glm(X, Y, data_med_final, covariates = c(setdiff(Covariates_glm_fat,"TB_Fat_free"),"BMI"), 0)

FA_protein_results <- FA_protein_results %>%
  group_by(Predictor) %>%
  mutate(
    P_FDR = p.adjust(
      P_value,
      method = "fdr"
    )
  ) %>%
  ungroup()

FA_protein_results_sig <- FA_protein_results[FA_protein_results$P_FDR < 0.05,]

#***********导出
FA_protein_results_output <- recode_fatty(FA_protein_results, "Predictor")
FA_protein_results_output <- FA_protein_results_output %>%
  mutate(
    Outcome = Outcome %>%
      str_remove("_FOM1_z$")
  )
FA_protein_results_output$Significance <- ifelse(
  FA_protein_results_output$P_FDR < 0.05,
  "Significant",
  "Not Significant"
)
colnames(FA_protein_results_output) <- recode(colnames(FA_protein_results_output), "Gender" = "Sex")
FA_protein_results_output <- FA_protein_results_output[,c("Outcome","Predictor","Estimate","Std. Error","P_value","P_FDR","Significance","Sex")]

####蛋白质&体成分####
X <- unique(FA_protein_results_sig$Outcome)
Y_fat <- c("TB_PFat_z",  "Trunk_PFat_z", "Android_PFat_z", "Gynoid_PFat_z", "A_G_ratio_z","FMI_z")
Y_lean1 <- c("MTotalBMD_z", "MSpineBMD_z","MTotalHipBMD_z","MHipNeckBMD_z","ASM_z", "ASMI_z", "TBFFI_z","TBLI_z") #,"ASM_weight_ratio_z"
Y_lean2 <- c("FatfreeFatRatio_z")

protein_fat_results_female <- process_glm(X, Y_fat, data_med_final, covariates = Covariates_glm_fat, 0)
protein_lean_results_female1 <- process_glm(X, Y_lean1, data_med_final, covariates = Covariates_glm_lean, 0)
protein_lean_results_female2 <- process_glm(X, Y_lean2, data_med_final, covariates = setdiff(Covariates_glm_fat,"TB_Fat_free"), 0)

protein_DXA_results <- rbind(protein_fat_results_female, protein_lean_results_female1, protein_lean_results_female2)
protein_DXA_results$P_FDR <-  p.adjust(protein_DXA_results$P_value,method = "fdr")

protein_DXA_results_sig <- protein_DXA_results[protein_DXA_results$P_FDR < 0.05,]
head(protein_DXA_results_sig)
a <- protein_DXA_results_sig[order(protein_DXA_results_sig$Outcome),]

#*************随机森林筛选
rf_results <- select_top10_proteins_rf(
  sig_results = protein_DXA_results_sig,
  data = data_med_final,
  min_proteins = 10,
  top_n = 3,
  ntree = 1000,
  seed = 0920
)
#*************随机森林筛选后的蛋白质
protein_n <- protein_DXA_results_sig %>%
  distinct(Outcome, Predictor) %>%
  count(Outcome, name = "n_proteins")


# RF筛选后的 protein_DXA_results_sig
protein_DXA_results_sig_RF <- protein_DXA_results_sig %>%
  
  # 加入每个Outcome的候选蛋白数量
  left_join(
    protein_n,
    by = "Outcome"
  ) %>%
  
  # 加入RF Top10信息
  left_join(
    rf_results$top10 %>%
      dplyr::select(
        Outcome,
        Predictor = Protein,
        RF_Rank = Rank,
        RF_IncMSE = IncMSE,
        RF_IncNodePurity = IncNodePurity
      ),
    by = c("Outcome", "Predictor")
  ) %>%
  
  # ≥10个蛋白：只保留RF Top10
  # <10个蛋白：全部保留
  filter(
    n_proteins < 10 |
      !is.na(RF_Rank)
  ) %>%
  
  # 排序
  arrange(
    Outcome,
    RF_Rank
  )

#***********导出
protein_DXA_results_output <- recode_AUC_outcome_enhanced(protein_DXA_results, "Outcome")
protein_DXA_results_output <- protein_DXA_results_output %>%
  mutate(
    Predictor = Predictor %>%
      str_remove("_FOM1_z$")
  )
protein_DXA_results_output$Significance <- ifelse(
  protein_DXA_results_output$P_FDR < 0.05,
  "Significant",
  "Not Significant"
)
colnames(protein_DXA_results_output) <- recode(colnames(protein_DXA_results_output), "Gender" = "Sex")
protein_DXA_results_output <- protein_DXA_results_output[,c("Outcome","Predictor","Estimate","Std. Error","P_value","P_FDR","Significance","Sex")]

writexl::write_xlsx(
  list(
    TableS1  = FA_protein_results_output,
    TableS2  = protein_DXA_results_output
  ),
  path = "Supplemental Tables_G0.xlsx"
)
####看脂肪酸&蛋白质&体成分####
#### 1. 整理 FA → Protein
FA_protein_path <- FA_protein_results_sig %>%
  transmute(
    Gender,
    
    FA = Predictor,
    Protein = Outcome,
    
    beta_FA_Protein = Estimate,
    CI_low_FA_Protein = CI_low,
    CI_high_FA_Protein = CI_high,
    P_FA_Protein = P_value,
    FDR_FA_Protein = P_FDR
  )


#### 2. 整理 Protein → DXA
Protein_DXA_path <- protein_DXA_results_sig_RF %>%
  transmute(
    Gender,
    
    Protein = Predictor,
    DXA = Outcome,
    
    beta_Protein_DXA = Estimate,
    CI_low_Protein_DXA = CI_low,
    CI_high_Protein_DXA = CI_high,
    P_Protein_DXA = P_value,
    FDR_Protein_DXA = P_FDR
  )


#### 3. 按 Protein + Gender 串起来
FA_Protein_DXA_path <- FA_protein_path %>%
  inner_join(
    Protein_DXA_path,
    by = c("Protein", "Gender")
  ) %>%
  arrange(
    Gender,
    FA,
    Protein,
    DXA
  )


#*******************过滤
FA_Protein_DXA_overlap <- FA_Protein_DXA_path %>%
  semi_join(
    FA_DXA_overlap_sig,
    by = c(
      "FA" = "Predictor",
      "DXA" = "Outcome",
      "Gender" = "Gender"
    )
  )

FA_Protein_DXA_overlap_filter <- FA_Protein_DXA_overlap[,c("FA","Protein","DXA","Gender")]


####中介效应分析####
Y_fat <- c("TB_PFat_z",  "Trunk_PFat_z", "Android_PFat_z", "Gynoid_PFat_z", "A_G_ratio_z","FMI_z")
Y_lean1 <- c("MTotalBMD_z", "MSpineBMD_z","MTotalHipBMD_z","MHipNeckBMD_z","ASM_z", "ASMI_z", "TBFFI_z","TBLI_z") #,"ASM_weight_ratio_z"
Y_lean2 <- c("FatfreeFatRatio_z")

med_FA_protein_DXA <- process_FA_protein_DXA_mediation(
  
  path_df = FA_Protein_DXA_overlap_filter,
  
  data_female = data_med_final,
  data_male = data.frame(),

  Y_fat = Y_fat,
  Y_lean1 = Y_lean1,
  Y_lean2 = Y_lean2,
  
  cov_female_protein = c(setdiff(Covariates_glm_lean, "MTotalFatMass"),"BMI"),
  cov_female_fat = Covariates_glm_fat,
  cov_female_lean =  Covariates_glm_lean,
  cov_female_lean2 = setdiff(Covariates_glm_lean, "MTotalFatMass"),

  sims = 5000,
  boot = TRUE,
  
  control_value = 0,
  treat_value = 1,
  
  min_n = 30,
  
  adjust_fdr = TRUE,
  
  verbose = TRUE,
  
  seed = 0920
)

writexl::write_xlsx(med_FA_protein_DXA$results, path = "med_FA_protein_DXA_all_G0_FOM2.xlsx")
writexl::write_xlsx(med_FA_protein_DXA$FDR_significant, path = "med_FA_protein_DXA_FDR_G0_FOM2.xlsx")
####可视化####
med_FA_protein_DXA_plotdata <- read_excel("D:/OneDrive/Papers/2.1 中老年人骨量肌肉和脂肪酸/Output/med_FA_protein_DXA_FDR_G0_FOM2.xlsx",sheet=1)
med_FA_protein_DXA_plotdata <- med_FA_protein_DXA_plotdata[med_FA_protein_DXA_plotdata$Outcome != "FatfreeFatRatio_z",]

a <- read_excel("D:/OneDrive/Papers/2.1 中老年人骨量肌肉和脂肪酸/Output/med_FA_protein_DXA_all_G0_FOM2.xlsx",sheet=1)

med_plot_final <- med_FA_protein_DXA_plotdata %>%
  mutate(
    Protein = Mediator %>%
      str_remove("_FOM1_z$")
  )

med_plot_final <- recode_fatty(
  med_plot_final,
  "Exposure"
)

med_plot_final <- recode_AUC_outcome_enhanced(
  med_plot_final,
  "Outcome"
)
head(med_plot_final)

#*************************可视化函数
plot_mediation_network_by_fattyacid2 <- function(
    data,
    fdr_cutoff = 0.05,
    show_only_sig = TRUE,
    gender = NULL,
    min_links_per_protein = 1,
    ncol = 2,
    fatty_acid_color = "#4F6573",
    negative_color = "#3B73A5",
    positive_color = "#C05A78",
    edge_width = 0.8,
    output_file = NULL,
    width = 15,
    height = NULL,
    dpi = 600
) {
  
  library(dplyr)
  library(ggplot2)
  
  # 1. 确定蛋白质变量
  
  if ("Protein" %in% names(data)) {
    protein_var <- "Protein"
  } else if ("Mediator" %in% names(data)) {
    protein_var <- "Mediator"
  } else {
    stop("数据中必须存在 Protein 或 Mediator 变量。")
  }
  
  
  # 2. 检查必要变量
  
  required_vars <- c(
    "Exposure",
    protein_var,
    "Outcome",
    "Outcome_type",
    "Gender",
    "ACME",
    "ACME_FDR"
  )
  
  missing_vars <- setdiff(
    required_vars,
    names(data)
  )
  
  if (length(missing_vars) > 0) {
    stop(
      paste0(
        "数据中缺少以下变量：",
        paste(missing_vars, collapse = ", ")
      )
    )
  }
  
  
  # 3. 数据筛选
  
  dat <- data
  
  if (!is.null(gender)) {
    dat <- dat %>%
      filter(
        Gender %in% gender
      )
  }
  
  if (show_only_sig) {
    dat <- dat %>%
      filter(
        !is.na(ACME_FDR),
        ACME_FDR < fdr_cutoff
      )
  }
  
  if (nrow(dat) == 0) {
    stop("没有符合条件的显著中介结果。")
  }
  
  
  # 4. 保留脂肪酸原始顺序
  
  if (is.factor(data$Exposure)) {
    
    exposure_levels <- levels(
      data$Exposure
    )
    
  } else {
    
    exposure_levels <- unique(
      as.character(
        data$Exposure
      )
    )
    
  }
  
  exposure_levels <- exposure_levels[
    exposure_levels %in%
      as.character(
        dat$Exposure
      )
  ]
  
  
  # 5. 体成分结局全称
  
  outcome_mapping <- c(
    "Whole Body Fat %" =
      "Whole Body Fat %",
    
    "Trunk Fat %" =
      "Trunk Fat %",
    
    "Android Fat %" =
      "Android Fat %",
    
    "Gynoid Fat %" =
      "Gynoid Fat %",
    
    "Android-to-Gynoid Fat Ratio" =
      "Android-to-Gynoid Fat Ratio",
    
    "Fat Mass Index" =
      "Fat Mass Index",
    
    "Lumbar Spine BMD" =
      "Lumbar Spine BMD",
    
    "Total Hip BMD" =
      "Total Hip BMD",
    
    "Femoral Neck BMD" =
      "Femoral Neck BMD",
    
    "Appendicular Skeletal Muscle Mass Index" =
      "Appendicular Skeletal Muscle Mass Index",
    
    "Whole Body Fat-Free Mass Index" =
      "Whole Body Fat-Free Mass Index",
    
    "Whole Body Lean Index" =
      "Whole Body Lean Index",
    
    "Fat-Free-to-Fat Mass Ratio" =
      "Fat-Free-to-Fat Mass Ratio"
  )
  
  
  # 6. 体成分结局排序
  
  preferred_outcomes <- c(
    "Whole Body Fat %",
    "Trunk Fat %",
    "Android Fat %",
    "Gynoid Fat %",
    "Android-to-Gynoid Fat Ratio",
    "Fat Mass Index",
    "Lumbar Spine BMD",
    "Total Hip BMD",
    "Femoral Neck BMD",
    "Appendicular Skeletal Muscle Mass Index",
    "Whole Body Fat-Free Mass Index",
    "Whole Body Lean Index",
    "Fat-Free-to-Fat Mass Ratio"
  )
  
  
  # 7. 整理变量
  
  dat <- dat %>%
    mutate(
      
      Exposure = as.character(
        Exposure
      ),
      
      Protein = as.character(
        .data[[protein_var]]
      ),
      
      Protein_label = Protein %>%
        gsub(
          "_FOM1_z$",
          "",
          .
        ) %>%
        gsub(
          "_F[0-9]+_z$",
          "",
          .
        ) %>%
        gsub(
          "_z$",
          "",
          .
        ),
      
      Outcome = as.character(
        Outcome
      ),
      
      Outcome_type = as.character(
        Outcome_type
      ),
      
      Gender = as.character(
        Gender
      ),
      
      Outcome_type = recode(
        Outcome_type,
        "Lean/BMD" = "Lean / BMD",
        "LeanFatRatio" = "Lean/Fat ratio",
        .default = Outcome_type
      ),
      
      Outcome_label = ifelse(
        Outcome %in% names(
          outcome_mapping
        ),
        unname(
          outcome_mapping[
            Outcome
          ]
        ),
        Outcome
      )
      
    )
  
  
  # 8. 聚合同一中介路径
  
  dat <- dat %>%
    group_by(
      Gender,
      Exposure,
      Protein_label,
      Outcome,
      Outcome_label,
      Outcome_type
    ) %>%
    summarise(
      
      ACME = median(
        ACME,
        na.rm = TRUE
      ),
      
      ACME_FDR = min(
        ACME_FDR,
        na.rm = TRUE
      ),
      
      .groups = "drop"
      
    ) %>%
    mutate(
      
      abs_ACME = abs(
        ACME
      ),
      
      Direction = ifelse(
        ACME >= 0,
        "Positive",
        "Negative"
      )
      
    )
  
  
  # 9. 筛选至少连接一定数量结局的蛋白质
  
  protein_keep <- dat %>%
    group_by(
      Gender,
      Exposure,
      Protein_label
    ) %>%
    summarise(
      
      n_links = n_distinct(
        Outcome
      ),
      
      .groups = "drop"
      
    ) %>%
    filter(
      n_links >= min_links_per_protein
    )
  
  dat <- dat %>%
    semi_join(
      protein_keep,
      by = c(
        "Gender",
        "Exposure",
        "Protein_label"
      )
    )
  
  if (nrow(dat) == 0) {
    stop(
      "在当前 min_links_per_protein 条件下没有剩余结果。"
    )
  }
  
  
  # 10. Panel设置
  
  multi_gender <- n_distinct(
    dat$Gender
  ) > 1
  
  if (multi_gender) {
    
    dat <- dat %>%
      mutate(
        
        Panel = paste(
          Exposure,
          Gender,
          sep = " · "
        )
        
      )
    
  } else {
    
    dat <- dat %>%
      mutate(
        
        Panel = Exposure
        
      )
    
  }
  
  
  # 11. Panel排序
  
  panel_info <- dat %>%
    distinct(
      Panel,
      Exposure,
      Gender
    ) %>%
    mutate(
      
      Exposure_rank = match(
        Exposure,
        exposure_levels
      ),
      
      Gender_rank = match(
        Gender,
        c(
          "Female",
          "Male"
        )
      ),
      
      Gender_rank = ifelse(
        is.na(
          Gender_rank
        ),
        99,
        Gender_rank
      )
      
    ) %>%
    arrange(
      Gender_rank,
      Exposure_rank
    )
  
  panel_levels <- panel_info$Panel
  
  dat <- dat %>%
    mutate(
      
      Panel = factor(
        Panel,
        levels = panel_levels
      )
      
    )
  
  
  # 12. 结局节点位置
  
  outcome_nodes <- dat %>%
    distinct(
      Panel,
      Exposure,
      Gender,
      Outcome,
      Outcome_label,
      Outcome_type
    ) %>%
    mutate(
      
      type_rank = case_when(
        
        Outcome_type == "Fat" ~ 1,
        
        Outcome_type == "Lean / BMD" ~ 2,
        
        Outcome_type == "Lean/Fat ratio" ~ 3,
        
        TRUE ~ 4
        
      ),
      
      outcome_rank = match(
        Outcome,
        preferred_outcomes
      ),
      
      outcome_rank = ifelse(
        is.na(
          outcome_rank
        ),
        999,
        outcome_rank
      )
      
    ) %>%
    arrange(
      Panel,
      type_rank,
      outcome_rank,
      Outcome
    ) %>%
    group_by(
      Panel
    ) %>%
    mutate(
      
      local_rank = row_number(),
      
      type_change = c(
        0,
        diff(
          type_rank
        )
      ),
      
      extra_gap = cumsum(
        ifelse(
          type_change > 0,
          1.1,
          0
        )
      ),
      
      y_raw = local_rank +
        extra_gap
      
    ) %>%
    mutate(
      
      y_out = if (n() == 1) {
        
        rep(
          0.5,
          n()
        )
        
      } else {
        
        1 -
          (
            y_raw -
              min(
                y_raw
              )
          ) /
          (
            max(
              y_raw
            ) -
              min(
                y_raw
              )
          )
        
      }
      
    ) %>%
    ungroup()
  
  
  # 13. 加入结局节点位置
  
  dat_temp <- dat %>%
    left_join(
      
      outcome_nodes %>%
        dplyr::select(
          Panel,
          Outcome,
          y_out
        ),
      
      by = c(
        "Panel",
        "Outcome"
      )
      
    )
  
  
  # 14. 蛋白质节点位置
  
  protein_nodes <- dat_temp %>%
    group_by(
      Panel,
      Exposure,
      Gender,
      Protein_label
    ) %>%
    summarise(
      
      mean_outcome_position = mean(
        y_out,
        na.rm = TRUE
      ),
      
      n_links = n_distinct(
        Outcome
      ),
      
      mean_abs_ACME = mean(
        abs_ACME,
        na.rm = TRUE
      ),
      
      .groups = "drop"
      
    ) %>%
    arrange(
      Panel,
      desc(
        mean_outcome_position
      ),
      desc(
        n_links
      ),
      desc(
        mean_abs_ACME
      ),
      Protein_label
    ) %>%
    group_by(
      Panel
    ) %>%
    mutate(
      
      protein_rank = row_number(),
      
      y_protein = if (n() == 1) {
        
        rep(
          0.5,
          n()
        )
        
      } else {
        
        seq(
          0.95,
          0.05,
          length.out = n()
        )
        
      }
      
    ) %>%
    ungroup()
  
  
  # 15. 脂肪酸节点
  
  fattyacid_nodes <- dat %>%
    distinct(
      Panel,
      Exposure,
      Gender
    ) %>%
    mutate(
      
      y_exposure = 0.5
      
    )
  
  
  # 16. 合并节点位置
  
  dat <- dat %>%
    left_join(
      
      protein_nodes %>%
        dplyr::select(
          Panel,
          Protein_label,
          y_protein
        ),
      
      by = c(
        "Panel",
        "Protein_label"
      )
      
    ) %>%
    left_join(
      
      outcome_nodes %>%
        dplyr::select(
          Panel,
          Outcome,
          y_out
        ),
      
      by = c(
        "Panel",
        "Outcome"
      )
      
    ) %>%
    left_join(
      
      fattyacid_nodes %>%
        dplyr::select(
          Panel,
          y_exposure
        ),
      
      by = "Panel"
      
    )
  
  
  # 17. 连线数据
  
  left_edges <- dat %>%
    distinct(
      Panel,
      Exposure,
      Gender,
      Protein_label,
      y_exposure,
      y_protein
    )
  
  right_edges <- dat
  
  
  # 18. 图形设置
  
  outcome_shapes <- c(
    "Fat" = 21,
    "Lean / BMD" = 22,
    "Lean/Fat ratio" = 24
  )
  
  direction_colors <- c(
    "Negative" = negative_color,
    "Positive" = positive_color
  )
  
  header_df <- panel_info %>%
    transmute(
      
      Panel = factor(
        Panel,
        levels = panel_levels
      )
      
    )
  
  
  # 19. 作图
  
  p <- ggplot() +
    
    # 脂肪酸 → 蛋白质
    geom_curve(
      
      data = left_edges,
      
      aes(
        x = 0.92,
        y = y_exposure,
        xend = 1.86,
        yend = y_protein,
        group = interaction(
          Panel,
          Protein_label
        )
      ),
      
      curvature = 0.10,
      color = fatty_acid_color,
      linewidth = 0.55,
      alpha = 0.18,
      lineend = "round"
      
    ) +
    
    # 蛋白质 → 体成分
    geom_curve(
      
      data = right_edges,
      
      aes(
        x = 2.04,
        y = y_protein,
        xend = 2.96,
        yend = y_out,
        color = Direction,
        group = interaction(
          Panel,
          Protein_label,
          Outcome
        )
      ),
      
      curvature = 0.08,
      linewidth = edge_width,
      alpha = 0.72,
      lineend = "round"
      
    ) +
    
    # 脂肪酸节点
    geom_point(
      
      data = fattyacid_nodes,
      
      aes(
        x = 0.82,
        y = y_exposure
      ),
      
      shape = 21,
      size = 4.8,
      fill = fatty_acid_color,
      color = "white",
      stroke = 0.8
      
    ) +
    
    # 蛋白质节点
    geom_point(
      
      data = protein_nodes,
      
      aes(
        x = 1.95,
        y = y_protein
      ),
      
      shape = 21,
      size = 2.5,
      fill = "white",
      color = "grey25",
      stroke = 0.65
      
    ) +
    
    # 体成分节点
    geom_point(
      
      data = outcome_nodes,
      
      aes(
        x = 3.05,
        y = y_out,
        shape = Outcome_type
      ),
      
      size = 2.9,
      fill = "white",
      color = "grey25",
      stroke = 0.65
      
    ) +
    
    # 脂肪酸文字
    geom_text(
      
      data = fattyacid_nodes,
      
      aes(
        x = 0.73,
        y = y_exposure,
        label = Exposure
      ),
      
      hjust = 1,
      size = 3.3,
      fontface = "bold",
      color = "grey10"
      
    ) +
    
    # 蛋白质文字
    geom_text(
      
      data = protein_nodes,
      
      aes(
        x = 1.89,
        y = y_protein,
        label = Protein_label
      ),
      
      hjust = 1,
      size = 2.8,
      color = "grey10"
      
    ) +
    
    # 体成分文字：使用全称
    geom_text(
      
      data = outcome_nodes,
      
      aes(
        x = 3.11,
        y = y_out,
        label = Outcome_label
      ),
      
      hjust = 0,
      size = 3.0,
      color = "grey10"
      
    ) +
    
    # 标题
    geom_text(
      
      data = header_df,
      
      aes(
        x = 0.82,
        y = 1.08,
        label = "Fatty acid"
      ),
      
      fontface = "bold",
      size = 3.3
      
    ) +
    
    geom_text(
      
      data = header_df,
      
      aes(
        x = 1.95,
        y = 1.08,
        label = "Protein mediator"
      ),
      
      fontface = "bold",
      size = 3.3
      
    ) +
    
    geom_text(
      
      data = header_df,
      
      aes(
        x = 3.05,
        y = 1.08,
        label = "Body composition"
      ),
      
      fontface = "bold",
      size = 3.3
      
    ) +
    
    scale_color_manual(
      
      values = direction_colors,
      
      breaks = c(
        "Negative",
        "Positive"
      ),
      
      labels = c(
        "Negative ACME",
        "Positive ACME"
      ),
      
      name = "Indirect effect"
      
    ) +
    
    scale_shape_manual(
      
      values = outcome_shapes,
      
      breaks = c(
        "Fat",
        "Lean / BMD",
        "Lean/Fat ratio"
      ),
      
      labels = c(
        "Fat",
        "Lean / BMD",
        "Lean/Fat ratio"
      ),
      
      name = "Outcome type"
      
    ) +
    
    facet_wrap(
      ~ Panel,
      ncol = ncol
    ) +
    
    coord_cartesian(
      
      xlim = c(
        0.35,
        4.30
      ),
      
      ylim = c(
        0,
        1.11
      ),
      
      clip = "off"
      
    ) +
    
    labs(
      x = NULL,
      y = NULL
    ) +
    
    guides(
      
      color = guide_legend(
        order = 1,
        override.aes = list(
          linewidth = 1.4,
          alpha = 1
        )
      ),
      
      shape = guide_legend(
        order = 2
      )
      
    ) +
    
    theme_void(
      base_size = 10
    ) +
    
    theme(
      
      strip.background = element_rect(
        fill = "grey95",
        color = "grey78",
        linewidth = 0.4
      ),
      
      strip.text = element_text(
        size = 11,
        face = "bold",
        color = "grey10"
      ),
      
      panel.spacing.x = grid::unit(
        0.8,
        "lines"
      ),
      
      panel.spacing.y = grid::unit(
        0.9,
        "lines"
      ),
      
      legend.position = "bottom",
      
      legend.box = "horizontal",
      
      legend.title = element_text(
        size = 9,
        face = "bold"
      ),
      
      legend.text = element_text(
        size = 8.5
      ),
      
      plot.margin = ggplot2::margin(
        6,
        90,
        6,
        45
      )
      
    )
  
  
  # 20. 自动计算图高
  
  if (is.null(height)) {
    
    max_protein <- protein_nodes %>%
      count(
        Panel
      ) %>%
      summarise(
        n = max(
          n
        )
      ) %>%
      pull(
        n
      )
    
    n_panels <- n_distinct(
      dat$Panel
    )
    
    n_rows <- ceiling(
      n_panels /
        ncol
    )
    
    height <- max(
      8,
      n_rows *
        (
          1.9 +
            0.19 *
            max_protein
        )
    )
    
  }
  
  if (!is.null(output_file)) {
    
    ggsave(
      
      filename = output_file,
      plot = p,
      width = width,
      height = height,
      units = "in",
      dpi = dpi,
      bg = "white",
      limitsize = FALSE
      
    )
    
  }
  
  
  return(
    p
  )
}


p_net3 <- plot_mediation_network_by_fattyacid2(
  
  med_plot_final,
  fdr_cutoff = 0.05,
  gender = "Female",
  min_links_per_protein = 1,
  ncol = 2
)

ggsave(
  "Figure_mediation_network_direction.png",
  p_net3,
  width = 15,
  height = 12,
  units = "in",
  bg = "white",
  limitsize = FALSE,
  dpi = 600
  
)

# ggsave(
#   "Figure_mediation_network_direction.pdf",
#   p_net3,
#   width = 13,
#   height = 12,
#   units = "in",
#   bg = "white",
#   limitsize = FALSE
# )
#*************正文描述
a <- med_FA_protein_DXA_plotdata
a$ACME <- round(a$ACME, 3)
a$ACME_CI_low <- round(a$ACME_CI_low, 3)
a$ACME_CI_high <- round(a$ACME_CI_high, 3)

a1 <- a[a$ACME < 0,]
min(a1$ACME)
max(a1$ACME)
min(a1$ACME_CI_low)
max(a1$ACME_CI_high)

a1 <- a[a$ACME > 0,]
min(a1$ACME)
max(a1$ACME)
min(a1$ACME_CI_low)
max(a1$ACME_CI_high)
####验证中介效应分析####
library(dplyr)
library(mediation)

# 1. 指定一个暴露、一个中介、一个结局
x <- "FAw6FA_FOM1_z"
m <- "IL6_FOM1_z"
y <- "A_G_ratio_z"

gender <- "Female"


# 2. 指定两套不同的混杂因素

# FA → Protein
cov_M <- c(setdiff(Covariates_glm_lean, "MTotalFatMass"),"BMI")

# FA + Protein → DXA
# 因为这里结局 WBTOT_PFAT_z 属于 Y_fat
cov_Y <- Covariates_glm_fat


# 3. 去掉可能重复的变量
cov_M <- unique(
  setdiff(
    cov_M,
    c(x, m, y)
  )
)

cov_Y <- unique(
  setdiff(
    cov_Y,
    c(x, m, y)
  )
)


# 4. 筛选女性
dat_test <- data_med_final


# 5. 三个模型使用完全相同的 complete-case 样本
vars_needed <- unique(
  c(
    x,
    m,
    y,
    cov_M,
    cov_Y
  )
)

dat_test <- dat_test %>%
  dplyr::select(
    all_of(vars_needed)
  ) %>%
  filter(
    complete.cases(.)
  ) %>%
  droplevels()


# 6. 查看最终样本量
cat(
  "最终分析样本量 N =",
  nrow(dat_test),
  "\n"
)


# 7. 看 X、M、Y 的分布
summary(dat_test[[x]])
summary(dat_test[[m]])
summary(dat_test[[y]])


# 8. 检查分类协变量
for (v in unique(c(cov_M, cov_Y))) {
  
  if (
    is.factor(dat_test[[v]]) ||
    is.character(dat_test[[v]])
  ) {
    
    cat(
      "\n",
      v,
      "\n"
    )
    
    print(
      table(dat_test[[v]])
    )
  }
}


# 9. 构建 mediator model
# Protein ~ FA + cov_M

formula_M <- as.formula(
  paste(
    paste0("`", m, "`"),
    "~",
    paste(
      paste0(
        "`",
        c(x, cov_M),
        "`"
      ),
      collapse = " + "
    )
  )
)

formula_M


# 10. 构建 outcome model
# DXA ~ FA + Protein + cov_Y

formula_Y <- as.formula(
  paste(
    paste0("`", y, "`"),
    "~",
    paste(
      paste0(
        "`",
        c(x, m, cov_Y),
        "`"
      ),
      collapse = " + "
    )
  )
)

formula_Y


# 11. 构建 total effect model
# DXA ~ FA + cov_Y

formula_total <- as.formula(
  paste(
    paste0("`", y, "`"),
    "~",
    paste(
      paste0(
        "`",
        c(x, cov_Y),
        "`"
      ),
      collapse = " + "
    )
  )
)

formula_total


# 12. 拟合 mediator model
model_M <- lm(
  formula_M,
  data = dat_test
)

summary(model_M)


# 13. 拟合 outcome model
model_Y <- lm(
  formula_Y,
  data = dat_test
)

summary(model_Y)


# 14. 拟合 total effect model
model_total <- lm(
  formula_total,
  data = dat_test
)

summary(model_total)


# 15. 修复 formula call
# 与你的函数保持一致，避免 bootstrap 找不到公式

model_M$call$formula <- formula_M
model_Y$call$formula <- formula_Y
model_total$call$formula <- formula_total


# 18. 正式 mediation
set.seed(0920)

med_test <- mediation::mediate(
  
  model.m = model_M,
  model.y = model_Y,
  
  treat = x,
  mediator = m,
  
  control.value = 0,
  treat.value = 1,
  
  boot = TRUE,
  sims = 5000
)


# 19. 查看完整中介结果
summary(med_test)
####******LMM分析-FOM1&FOM2脂肪酸均值******####
data_list <- list(Other_cov_long, DXA_long, dplyr::select(Fat_ASM_long, -"Mage"))
Cov_DXA <- data_list %>% purrr::reduce(dplyr::inner_join, by = c("cidB4535","FOM")) %>%
  dplyr::filter(stats::complete.cases(.))

data_list <- list(FA_mean_data,Cov_DXA)
data3 <- data_list %>% purrr::reduce(dplyr::inner_join, by = "cidB4535") %>%
  dplyr::filter(stats::complete.cases(.))
# 查看重复观测
dup_id <- unique(data3[, c("cidB4535","FOM")][
  duplicated(data3[, c("cidB4535","FOM")]), 
])
dup_row_data3 <- data3[
  data3$cidB4535 %in% dup_id$cidB4535 &
    data3$FOM %in% dup_id$FOM,
]
#**************暴露结局标准化
data3_filter_z <- scale_columns(data3, c(colnames(data3)[grepl("mean", colnames(data3))],
                                         setdiff(c(colnames(DXA_long), colnames(Fat_ASM_long)),c("cidB4535","FOM","Mage"))))

a <- unique(data3_filter_z$cidB4535)
####LMM####
colnames(data3_filter_z) <- recode(colnames(data3_filter_z),
                                   "cidB4535" = "ID")

X <- colnames(data3_filter_z)[grepl("mean_z", colnames(data3_filter_z))]
Y_fat <- c("TB_PFat_z",  "Trunk_PFat_z", "Android_PFat_z", "Gynoid_PFat_z", "A_G_ratio_z","FMI_z")
Y_lean1 <- c("MTotalBMD_z", "MSpineBMD_z","MTotalHipBMD_z","MHipNeckBMD_z","ASM_z", "ASMI_z", "TBFFI_z","TBLI_z") #,"ASM_weight_ratio_z"
Y_lean2 <- c("FatfreeFatRatio_z")

lmm_results3_fat <- process_lmer(X, Y_fat, data3_filter_z, Covariates_lmer_fat,0)
lmm_results3_fat_sig <- lmm_results3_fat[lmm_results3_fat$P_value < 0.05,]

lmm_results3_lean <- rbind(process_lmer(X, Y_lean1, data3_filter_z, Covariates_lmer_lean, 0),
                           process_lmer(X, Y_lean2, data3_filter_z, setdiff(Covariates_lmer_lean, "MTotalFatMass"), 0)
                           )
lmm_results3_lean_sig <- lmm_results3_lean[lmm_results3_lean$P_value < 0.05,]
####可视化####
lmm_results3 <- rbind(lmm_results3_fat, lmm_results3_lean)
plot_data2 <- recode_AUC_outcome_enhanced(lmm_results3, "Outcome")
plot_data2 <- recode_fatty(plot_data2, "Predictor")


p_forest <- plot_single_forest(
  data = plot_data2,
  
  ncol = 5,
  
  point_color = "#1A365D",
  
  x_title = "Estimate (95% CI)",
  
  title = "ALSPAC (G0): FA (FOM1&FOM2) & DXA (FOM1-4)",
  
  subtitle = NULL
  
)

ggsave(
  filename = "ALSPAC_FOM_sup.png",
  plot = p_forest,
  width = 16,
  height = 12,
  units = "in",
  dpi = 600,
  bg = "white",
  limitsize = FALSE
)
####结果输出作图####
lmm_results2_output <- rbind(lmm_results2_fat, lmm_results2_lean)
lmm_results2_output$Model <- "LMM_FOM1"
lmm_results3_output <- rbind(lmm_results3_fat, lmm_results3_lean)
lmm_results3_output$Model <- "LMM_FOM1&FOM2"


writexl::write_xlsx(
  list(
    Inter_time = lmm_results2_inter_output,
    lmm_results = rbind(lmm_results2_output, lmm_results3_output)
  ),
  path = "ALSPAC_results_G0.xlsx"
)
####******其他分析******####
####特征表####
sta_data <- data2_filter_z %>%
  mutate(
    FOM = as.integer(FOM)
  ) %>%
  left_join(
    HeightWeight_long %>%
      mutate(
        FOM = as.integer(FOM)
      ),
    by = c(
      "ID" = "cidB4535",
      "FOM" = "FOM"
    )
  )
sta_data$MTotalFatMass <- sta_data$MTotalFatMass*0.001
sta_data$TB_Fat_free <- sta_data$TB_Fat_free*0.001

formula_text <- paste("~",paste(c("Mage","Height","Weight","MTotalFatMass","TB_Fat_free","HRT","contraceptives","menopause","MvitaminD","Mcalcium","Mbisphosphonate"), collapse = " + "))

Table1a <- descrTable(as.formula(formula_text),data = sta_data[sta_data$FOM == 1,],method = NA,show.all = TRUE)
print(Table1a)
export2word(Table1a, file = "Table1a.docx")

Table1b <- descrTable(as.formula(formula_text),data = sta_data[sta_data$FOM == 2,],method = NA,show.all = TRUE)
print(Table1b)
export2word(Table1b, file = "Table1b.docx")

Table1c <- descrTable(as.formula(formula_text),data = sta_data[sta_data$FOM == 3,],method = NA,show.all = TRUE)
print(Table1c)
export2word(Table1c, file = "Table1c.docx")

Table1d <- descrTable(as.formula(formula_text),data = sta_data[sta_data$FOM == 4,],method = NA,show.all = TRUE)
print(Table1d)
export2word(Table1d, file = "Table1d.docx")
####体成分可视化####
# 1. 定义变量顺序
#    顺序：体脂 → 骨密度 → 骨骼肌/瘦体重

outcome_vars <- c(
  
  # Fat outcomes
  
  "TB_PFat",
  "Trunk_PFat",
  "Android_PFat",
  "Gynoid_PFat",
  "A_G_ratio",
  "FMI",
  
  
  # Bone outcomes
  
  "MTotalBMD",
  "MSpineBMD",
  "MTotalHipBMD",
  "MHipNeckBMD",
  
  
  # Muscle / lean outcomes
  
  "ASM",
  "ASMI",
  "TBFFI",
  "TBLI",
  "FatfreeFatRatio"
)


# 2. 定义分面标题
#    该向量的顺序同时决定最终分面顺序

outcome_labels <- c(
  
  # Fat outcomes
  
  "TB_PFat" =
    "Whole Body Fat %",
  
  "Trunk_PFat" =
    "Trunk Fat %",
  
  "Android_PFat" =
    "Android Fat %",
  
  "Gynoid_PFat" =
    "Gynoid Fat %",
  
  "A_G_ratio" =
    "Android-to-Gynoid Fat Ratio",
  
  "FMI" =
    "Fat Mass Index",
  
  # Bone outcomes
  
  "MTotalBMD" =
    "Whole Body BMD (g/cm²)",
  
  "MSpineBMD" =
    "Lumbar Spine BMD (g/cm²)",
  
  "MTotalHipBMD" =
    "Total Hip BMD (g/cm²)",
  
  "MHipNeckBMD" =
    "Femoral Neck BMD (g/cm²)",
  
  
  # Muscle / lean outcomes
  
  "ASM" =
    "Appendicular Skeletal Muscle Mass (kg)",
  
  "ASMI" =
    "Appendicular Skeletal Muscle Mass Index (kg/m²)",
  
  "TBFFI" =
    "Whole Body Fat-Free Mass Index (kg/m²)",
  
  "TBLI" =
    "Whole Body Skeletal Muscle Mass Index (kg/m²)",
  
  "FatfreeFatRatio" =
    "Fat-Free-to-Fat Mass Ratio"
)


# 3. 检查数据中是否缺少变量

missing_outcomes <- setdiff(outcome_vars, colnames(data2))

if (length(missing_outcomes) > 0) {
  warning(
    paste0(
      "以下结局变量在 data2 中不存在：",
      paste(missing_outcomes, collapse = ", ")
    )
  )
}


# 4. 转换成长数据

body_long <- data2 %>%
  dplyr::select(
    cidB4535,
    FOM,
    Mage,
    any_of(outcome_vars)
  ) %>%
  pivot_longer(
    cols = any_of(outcome_vars),
    names_to = "Outcome_raw",
    values_to = "Outcome_Value"
  ) %>%
  mutate(
    
    # 随访时点
    FOM = factor(
      as.character(FOM),
      levels = c("1", "2", "3", "4"),
      labels = c("FOM1", "FOM2", "FOM3", "FOM4")
    ),
    
    # 使用因子水平固定分面顺序
    Outcome = factor(
      Outcome_raw,
      levels = names(outcome_labels),
      labels = unname(outcome_labels)
    )
  ) %>%
  filter(
    !is.na(FOM),
    !is.na(Outcome),
    !is.na(Outcome_Value)
  )

# 5. 按照每个结局、每个随访时点剔除极端值
#    保留 Q1 - 3×IQR 至 Q3 + 3×IQR

body_long_clean <- body_long %>%
  group_by(Outcome, FOM) %>%
  mutate(
    Q1 = quantile(
      Outcome_Value,
      probs = 0.25,
      na.rm = TRUE
    ),
    
    Q3 = quantile(
      Outcome_Value,
      probs = 0.75,
      na.rm = TRUE
    ),
    
    IQR_value = Q3 - Q1,
    
    lower_bound = Q1 - 3 * IQR_value,
    upper_bound = Q3 + 3 * IQR_value
  ) %>%
  filter(
    Outcome_Value >= lower_bound,
    Outcome_Value <= upper_bound
  ) %>%
  dplyr::select(
    -Q1,
    -Q3,
    -IQR_value,
    -lower_bound,
    -upper_bound
  ) %>%
  ungroup()


# 6. 计算各随访时点的中位数

stats_data <- body_long_clean %>%
  group_by(Outcome, FOM) %>%
  summarise(
    median_value = median(
      Outcome_Value,
      na.rm = TRUE
    ),
    
    mean_age = sprintf(
      "%.1f",
      mean(Mage, na.rm = TRUE)
    ),
    
    y_max = max(
      Outcome_Value,
      na.rm = TRUE
    ),
    
    y_min = min(
      Outcome_Value,
      na.rm = TRUE
    ),
    
    .groups = "drop"
  )


# 7. 绘图

p <- ggplot(
  body_long_clean,
  aes(
    x = FOM,
    y = Outcome_Value
  )
) +
  
  # 小提琴图
  geom_violin(
    alpha = 0.5,
    fill = "skyblue",
    color = "black",
    linewidth = 0.4,
    trim = TRUE,
    na.rm = TRUE
  ) +
  
  # 箱线图
  geom_boxplot(
    width = 0.25,
    outlier.shape = NA,
    fill = "white",
    color = "black",
    linewidth = 0.5,
    na.rm = TRUE
  ) +
  
  # 中位数连接线
  geom_line(
    data = stats_data,
    aes(
      x = FOM,
      y = median_value,
      group = 1
    ),
    linewidth = 1.2,
    color = "#5DB9AF",
    inherit.aes = FALSE
  ) +
  
  # 中位数点
  geom_point(
    data = stats_data,
    aes(
      x = FOM,
      y = median_value
    ),
    size = 3,
    shape = 18,
    color = "#5DB9AF",
    inherit.aes = FALSE
  ) +
  
  # 分面
  facet_wrap(
    ~ Outcome,
    ncol = 3,
    scales = "free_y",
    drop = FALSE,
    
    # 分面标题每行最多约20个字符
    labeller = labeller(
      Outcome = label_wrap_gen(width = 26)
    )
  ) +
  
  labs(
    x = "Follow-up Visits",
    y = NULL
  ) +
  
  theme_shared +
  
  theme(
    strip.background = element_rect(
      fill = "skyblue",
      color = "black",
      linewidth = 0.5
    ),
    
    strip.text = element_text(
      face = "bold",
      size = 11,
      lineheight = 0.95,
      margin = margin(
        t = 5,
        r = 3,
        b = 5,
        l = 3
      )
    )
  )

ggsave(
  filename = "FOM_Body_Composition.png",
  plot = p,
  width = 12,
  height = 12,
  units = "in",
  dpi = 500,
  bg = "white"
)
####脂肪酸可视化####
recode_fatty <- function(data, var) {
  if (!var %in% colnames(data)) {
    stop(paste("Column", var, "not found in the data."))
  }
  
  # 定义脂肪酸名称映射
  fa_mapping <- list(
    "DHAFA" = "C22:6 n-3",
    "LAFA" = "C18:2 n-6",
    "FAw3FA" = "n3PUFA",
    "FAw6FA" = "n6PUFA",
    "PUFAFA" = "PUFA",
    "MUFAFA" = "MUFA",
    "SFAFA" = "SFA",
    "FAw6w3FA" = "n6PUFA/n3PUFA",
    "P_MUFA" = "PUFA/MUFA"
  )
  
  for (fa_name in names(fa_mapping)) {
    data[[var]] <- ifelse(grepl(fa_name, data[[var]]), 
                          fa_mapping[[fa_name]], 
                          data[[var]])
  }
  
  # 将 Predictor 列转换为因子，并指定顺序
  levels_original <- c("C22:6 n-3","C18:2 n-6","n3PUFA","n6PUFA","SFA","MUFA","PUFA","n6PUFA/n3PUFA","PUFA/MUFA")
  
  data[[var]] <- factor(data[[var]],  levels = levels_original)
  
  return(data)
}

FA_cols <- setdiff(colnames(FA_mean_data), "cidB4535")

# 转换为长格式
FA_sta_long <- FA_mean_data %>%
  mutate(across(everything(), zap_labels)) %>%
  dplyr::select(all_of(FA_cols)) %>%
  pivot_longer(
    cols = everything(),
    names_to = c("Fatty_Acid", "Group"),
    names_sep = "_(?=[^_]+$)",  # 按最后一个 "_" 分割
    values_to = "Value"
  )

# 修正 Group 名称（FOM1/FOM2/Mean）
FA_sta_long$Group <- recode(FA_sta_long$Group,
                            "FOM1" = "FOM1",
                            "FOM2" = "FOM2",
                            "mean" = "Mean")

FA_sta_long <- recode_fatty(FA_sta_long, "Fatty_Acid")

# 定义颜色
group_colors <- c("FOM1" = "#3C9D9B", "FOM2" = "#FF8C69", "Mean" = "#66CDAA")


p <- ggplot(FA_sta_long, aes(x = Group, y = Value, fill = Group)) +
  geom_violin(alpha = 0.7, color = "black", linewidth = 0.3, trim = TRUE) +
  
  # 中位数（黑点）
  stat_summary(fun = median, geom = "point", shape = 16, size = 2, color = "black") +
  
  # 均值（红点）
  #stat_summary(fun = mean, geom = "point", shape = 16, size = 2, color = "red") +
  
  # 修改：按Fatty_Acid分面
  facet_wrap(~ Fatty_Acid, scales = "free_y", nrow = 3, ncol = 3) +
  
  # 颜色设置
  scale_fill_manual(values = c("FOM1" = "#3C9D9B", 
                               "FOM2" = "#FF8C69", 
                               "Mean" = "#66CDAA")) +
  
  labs(
    x = "",
    y = "Fatty Acids Level",
    title = ""
  ) +
  
  theme_shared +
  theme(
    strip.background = element_rect(fill = "#C2DEFF", color = "black", linewidth = 0.5),
    legend.position = "none"
  ) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.1)))

ggsave(
  filename = "FOM_FA.png",
  plot = p,
  width = 10,
  height = 8,
  units = "in",
  dpi = 500,
  bg = "white"
)
####流程图样本量计算####
BMDFOM1_sample <- DXA_long[DXA_long$FOM == 1,]
BMDFOM2_sample <- DXA_long[DXA_long$FOM == 2,]
BMDFOM3_sample <- DXA_long[DXA_long$FOM == 3,]
BMDFOM4_sample <- DXA_long[DXA_long$FOM == 4,]

#**********FOM2脂肪酸
FA_FOM2 <- FA_data %>%
  dplyr::select(cidB4535, ends_with("FOM2")) %>%
  tidyr::drop_na()
# 有重复观测，取unique ID的第一条观测
FA_FOM2 <- FA_FOM2 %>%
  group_by(cidB4535) %>%
  slice(1) %>%
  ungroup()
####图1随访时间间隔计算####
Age_data <- DXA_data[,c("cidB4535", "MageFOM1", "MageFOM2","MageFOM3","MageFOM4")]

Age_data$F12 <- Age_data$MageFOM2-Age_data$MageFOM1
Age_data$F13 <- Age_data$MageFOM3-Age_data$MageFOM1
Age_data$F14 <- Age_data$MageFOM4-Age_data$MageFOM1

round(mean(Age_data$F12, na.rm = TRUE),1)
round(mean(Age_data$F13, na.rm = TRUE),1)
round(mean(Age_data$F14, na.rm = TRUE),1)