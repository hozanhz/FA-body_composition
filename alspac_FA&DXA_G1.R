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

#******分组标准化
scale_columns_group <- function(data, vars, group_var) {
  data %>%
    group_by(.data[[group_var]]) %>%
    mutate(
      across(
        all_of(vars),
        ~ as.numeric(scale(.x), center = TRUE, scale = TRUE),
        .names = "{.col}_z"
      )
    ) %>%
    ungroup()
}
####计算新变量####
#******计算AUC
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
        "+ (1|cidB4535)"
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
        vc_df$vcov[vc_df$grp == "cidB4535"]
      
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
        select(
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
  
  set.seed(seed)
  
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


plot_mediation_forest <- function(
    data,
    fdr_cutoff = 0.05,
    show_only_sig = TRUE,
    outcome_position = c("right", "left"),
    output_file = NULL,
    width = 13,
    height = NULL,
    dpi = 600
) {
  
  library(dplyr)
  library(ggplot2)
  library(patchwork)
  
  outcome_position <- match.arg(outcome_position)
  
  required_vars <- c(
    "Exposure",
    "Protein",
    "Outcome",
    "Gender",
    "ACME",
    "ACME_CI_low",
    "ACME_CI_high",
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
  
  dat <- data
  
  if (show_only_sig) {
    dat <- dat %>%
      filter(
        !is.na(ACME_FDR),
        ACME_FDR < fdr_cutoff
      )
  }
  
  if (nrow(dat) == 0) {
    stop("没有符合条件的中介分析结果。")
  }
  
  if (is.factor(data$Exposure)) {
    
    exposure_levels <- levels(data$Exposure)
    
    exposure_levels <- exposure_levels[
      exposure_levels %in%
        as.character(dat$Exposure)
    ]
    
  } else {
    
    exposure_levels <- unique(
      as.character(dat$Exposure)
    )
  }
  
  dat <- dat %>%
    mutate(
      .original_order = row_number(),
      
      Exposure = factor(
        as.character(Exposure),
        levels = exposure_levels,
        ordered = TRUE
      ),
      
      Protein = as.character(Protein),
      Outcome = as.character(Outcome),
      Gender = as.character(Gender)
    ) %>%
    arrange(
      Exposure,
      .original_order
    )
  
  dat <- dat %>%
    mutate(
      row_id = rev(seq_len(n()))
    )
  
  exposure_position_df <- dat %>%
    group_by(Exposure) %>%
    summarise(
      y = max(row_id),
      .groups = "drop"
    )
  
  exposure_range <- dat %>%
    group_by(Exposure) %>%
    summarise(
      y_min = min(row_id),
      y_max = max(row_id),
      .groups = "drop"
    ) %>%
    arrange(desc(y_max))
  
  if (nrow(exposure_range) > 1) {
    
    separator_df <- exposure_range[
      seq_len(nrow(exposure_range) - 1),
      ,
      drop = FALSE
    ] %>%
      mutate(
        separator_y = y_min - 0.5
      )
    
  } else {
    
    separator_df <- data.frame(
      separator_y = numeric(0)
    )
  }
  
  dat <- dat %>%
    mutate(
      row_background = ifelse(
        seq_len(n()) %% 2 == 0,
        "grey",
        "white"
      )
    )
  
  x_min <- min(
    c(
      dat$ACME_CI_low,
      dat$ACME,
      0
    ),
    na.rm = TRUE
  )
  
  x_max <- max(
    c(
      dat$ACME_CI_high,
      dat$ACME,
      0
    ),
    na.rm = TRUE
  )
  
  x_range <- x_max - x_min
  
  if (x_range == 0) {
    x_range <- 1
  }
  
  x_min_plot <- x_min - 0.08 * x_range
  x_max_plot <- x_max + 0.08 * x_range
  
  background_df <- dat %>%
    transmute(
      row_id,
      xmin = -Inf,
      xmax = Inf,
      ymin = row_id - 0.5,
      ymax = row_id + 0.5,
      row_background
    )
  
  title_line_y <- nrow(dat) + 0.46
  
  add_background <- function() {
    
    geom_rect(
      data = background_df %>%
        filter(row_background == "grey"),
      aes(
        xmin = xmin,
        xmax = xmax,
        ymin = ymin,
        ymax = ymax
      ),
      inherit.aes = FALSE,
      fill = "grey95",
      color = NA
    )
  }
  
  add_separator <- function() {
    
    geom_hline(
      data = separator_df,
      aes(
        yintercept = separator_y
      ),
      inherit.aes = FALSE,
      linewidth = 0.35,
      color = "grey75"
    )
  }
  
  add_title_line <- function() {
    
    geom_hline(
      yintercept = title_line_y,
      linewidth = 0.7,
      color = "black"
    )
  }
  
  common_theme <- theme_void() +
    theme(
      plot.margin = margin(
        t = 5,
        r = 5,
        b = 5,
        l = 5
      )
    )
  
  p_exposure <- ggplot() +
    add_background() +
    add_separator() +
    add_title_line() +
    geom_text(
      data = exposure_position_df,
      aes(
        x = 0,
        y = y,
        label = Exposure
      ),
      hjust = 0,
      size = 4.3,
      fontface = "bold"
    ) +
    scale_x_continuous(
      limits = c(0, 1)
    ) +
    scale_y_continuous(
      limits = c(
        0.5,
        nrow(dat) + 0.5
      ),
      expand = c(0, 0)
    ) +
    labs(
      title = "Fatty acid"
    ) +
    common_theme +
    theme(
      plot.title = element_text(
        size = 14,
        face = "bold",
        hjust = 0
      )
    )
  
  p_protein <- ggplot() +
    add_background() +
    add_separator() +
    add_title_line() +
    geom_text(
      data = dat,
      aes(
        x = 0,
        y = row_id,
        label = Protein
      ),
      hjust = 0,
      size = 4.0
    ) +
    scale_x_continuous(
      limits = c(0, 1)
    ) +
    scale_y_continuous(
      limits = c(
        0.5,
        nrow(dat) + 0.5
      ),
      expand = c(0, 0)
    ) +
    labs(
      title = "Protein mediator"
    ) +
    common_theme +
    theme(
      plot.title = element_text(
        size = 14,
        face = "bold",
        hjust = 0
      )
    )
  
  p_outcome <- ggplot() +
    add_background() +
    add_separator() +
    add_title_line() +
    geom_text(
      data = dat,
      aes(
        x = 0,
        y = row_id,
        label = Outcome
      ),
      hjust = 0,
      size = 4.0
    ) +
    scale_x_continuous(
      limits = c(0, 1)
    ) +
    scale_y_continuous(
      limits = c(
        0.5,
        nrow(dat) + 0.5
      ),
      expand = c(0, 0)
    ) +
    labs(
      title = "Body composition"
    ) +
    common_theme +
    theme(
      plot.title = element_text(
        size = 14,
        face = "bold",
        hjust = 0
      )
    )
  
  p_forest <- ggplot(
    dat,
    aes(
      x = ACME,
      y = row_id,
      color = Gender
    )
  ) +
    add_background() +
    add_separator() +
    add_title_line() +
    geom_vline(
      xintercept = 0,
      linetype = 2,
      linewidth = 0.6,
      color = "grey35"
    ) +
    geom_errorbarh(
      aes(
        xmin = ACME_CI_low,
        xmax = ACME_CI_high
      ),
      height = 0.20,
      linewidth = 0.65
    ) +
    geom_point(
      size = 3
    ) +
    scale_color_manual(
      values = c(
        "Female" = "#B65A78",
        "Male" = "#3B73A5"
      ),
      drop = FALSE
    ) +
    scale_x_continuous(
      limits = c(
        x_min_plot,
        x_max_plot
      ),
      expand = c(0, 0)
    ) +
    scale_y_continuous(
      limits = c(
        0.5,
        nrow(dat) + 0.5
      ),
      expand = c(0, 0)
    ) +
    labs(
      title = "Indirect effect",
      x = "ACME (95% CI)",
      y = NULL,
      color = NULL
    ) +
    theme_classic() +
    theme(
      axis.text.y = element_blank(),
      axis.ticks.y = element_blank(),
      axis.line.y = element_blank(),
      
      plot.title = element_text(
        size = 14,
        face = "bold",
        hjust = 0.5
      ),
      
      axis.title.x = element_text(
        size = 12,
        face = "bold"
      ),
      
      axis.text.x = element_text(
        size = 10
      ),
      
      legend.position = "bottom",
      
      legend.text = element_text(
        size = 10
      ),
      
      plot.margin = margin(
        t = 5,
        r = 5,
        b = 5,
        l = 5
      )
    )
  
  if (outcome_position == "right") {
    
    final_plot <-
      p_exposure +
      p_protein +
      p_forest +
      p_outcome +
      plot_layout(
        widths = c(
          1.15,
          1.0,
          2.25,
          1.65
        ),
        guides = "collect"
      )
    
  } else {
    
    final_plot <-
      p_exposure +
      p_protein +
      p_outcome +
      p_forest +
      plot_layout(
        widths = c(
          1.15,
          1.0,
          1.65,
          2.25
        ),
        guides = "collect"
      )
  }
  
  final_plot <- final_plot &
    theme(
      legend.position = "bottom"
    )
  
  if (is.null(height)) {
    
    height <- max(
      5.5,
      0.43 * nrow(dat) + 1.8
    )
  }
  
  if (!is.null(output_file)) {
    
    ggsave(
      filename = output_file,
      plot = final_plot,
      width = width,
      height = height,
      dpi = dpi,
      bg = "white"
    )
  }
  
  return(final_plot)
}


plot_lmm_gender_forest <- function(
    data,
    model = "LMM_FAF7",
    gender_order = c("Female", "Male"),
    gender_labels = c("Female", "Male"),
    gender_colors = c("#DB2777", "#1D4ED8"),
    gender_shapes = c(22, 24),
    outcome_order = NULL,
    predictor_order = NULL,
    ncol = 6,
    x_limit = NULL,
    axis_expand = 1.08,
    x_title = "LMM standardized estimate (95% CI)",
    title = paste0(
      "Associations of fatty acids with body-composition outcomes ",
      "according to gender"
    ),
    show_order = FALSE
) {
  
  # 1. 检查必要变量
  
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
      paste(missing_vars, collapse = ", ")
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
  
  # 2. 在转换成字符型之前保存原始因子水平
  #
  # 这里保存的是recode_fatty_G1()设定的顺序
  
  predictor_levels_original <- if (is.factor(data$Predictor)) {
    levels(data$Predictor)
  } else {
    unique(as.character(data$Predictor))
  }
  
  outcome_levels_original <- if (is.factor(data$Outcome)) {
    levels(data$Outcome)
  } else {
    unique(as.character(data$Outcome))
  }
  
  # 3. 保存原始性别映射
  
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
  
  # 4. 筛选模型及性别
  
  plot_data <- data %>%
    filter(
      Model == model,
      Gender %in% gender_order
    ) %>%
    mutate(
      Outcome = as.character(Outcome),
      Predictor = as.character(Predictor),
      Gender = as.character(Gender),
      
      across(
        c(
          Estimate,
          CI_low,
          CI_high,
          P_value
        ),
        ~ suppressWarnings(
          as.numeric(as.character(.x))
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
        "筛选后没有数据。请检查Model是否为“",
        model,
        "”，以及Gender名称是否正确。"
      )
    )
  }
  
  # 5. 只保留数据中实际存在的性别
  
  genders_present <- unique(
    plot_data$Gender
  )
  
  available_genders <- gender_order[
    gender_order %in% genders_present
  ]
  
  missing_genders <- setdiff(
    gender_order,
    available_genders
  )
  
  if (length(missing_genders) > 0) {
    warning(
      "以下Gender在当前数据中不存在：",
      paste(missing_genders, collapse = ", ")
    )
  }
  
  if (length(available_genders) == 0) {
    stop("当前数据中没有可用于绘图的Gender。")
  }
  
  gender_order <- available_genders
  
  gender_labels <- unname(
    gender_label_map_original[gender_order]
  )
  
  gender_colors <- unname(
    gender_color_map_original[gender_order]
  )
  
  gender_shapes <- unname(
    gender_shape_map_original[gender_order]
  )
  
  # 6. 设置Outcome顺序
  
  outcomes_present <- unique(
    plot_data$Outcome
  )
  
  if (is.null(outcome_order)) {
    
    # 优先采用recode_outcome_G1()设定的因子水平
    outcome_order <- outcome_levels_original[
      outcome_levels_original %in% outcomes_present
    ]
    
    # 未包含在原因子水平中的结局放在最后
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
      outcome_order %in% outcomes_present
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
  
  # 7. 设置脂肪酸顺序
  #
  # 这是修正排序问题的核心部分：
  # 使用原始factor levels，而不是unique(plot_data$Predictor)
  
  predictors_present <- unique(
    plot_data$Predictor
  )
  
  if (is.null(predictor_order)) {
    
    # 使用recode_fatty_G1()中设置的因子水平
    predictor_order <- predictor_levels_original[
      predictor_levels_original %in% predictors_present
    ]
    
    # 未列入预设水平的变量放在最后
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
      predictor_order %in% predictors_present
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
    stop("没有可用于绘图的脂肪酸变量。")
  }
  
  # 可选择打印最终绘图顺序
  if (isTRUE(show_order)) {
    
    print(
      data.frame(
        Plot_order_from_top = seq_along(
          predictor_order
        ),
        Predictor = predictor_order,
        row.names = NULL
      )
    )
  }
  
  # 8. 性别标签、颜色及形状
  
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
  
  # 9. 设置不同性别在同一脂肪酸行的上下偏移
  #
  # gender_order中第一个性别位于上方
  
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
        length.out = length(gender_order)
      ),
      gender_order
    )
  }
  
  # 10. 构建绘图变量
  
  plot_data <- plot_data %>%
    mutate(
      Outcome = factor(
        Outcome,
        levels = outcome_order
      ),
      
      # rev()的作用：
      # predictor_order中的第一个变量最终显示在图的最上方
      Predictor = factor(
        Predictor,
        levels = rev(predictor_order)
      ),
      
      Gender_label = factor(
        unname(gender_label_map[Gender]),
        levels = gender_labels
      ),
      
      y_base = as.numeric(
        Predictor
      ),
      
      y_offset = unname(
        gender_offsets[Gender]
      ),
      
      y_position = y_base + y_offset,
      
      Significance = factor(
        if_else(
          !is.na(P_value) & P_value < 0.05,
          "P < 0.05",
          "P ≥ 0.05"
        ),
        levels = c(
          "P < 0.05",
          "P ≥ 0.05"
        )
      ),
      
      Fill_group = if_else(
        Significance == "P < 0.05",
        paste0(
          as.character(Gender_label),
          "__significant"
        ),
        paste0(
          as.character(Gender_label),
          "__nonsignificant"
        )
      )
    ) %>%
    arrange(
      Outcome,
      Predictor,
      Gender_label
    )
  
  # 11. 检查重复结果
  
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
  
  # 12. 计算横坐标范围
  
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
    
    if (!is.finite(x_max) || x_max == 0) {
      x_max <- 1
    }
    
    x_max <- x_max * axis_expand
    
    x_range <- c(
      -x_max,
      x_max
    )
    
  } else if (length(x_limit) == 1) {
    
    x_max <- abs(
      as.numeric(x_limit)
    )
    
    if (!is.finite(x_max) || x_max == 0) {
      stop("x_limit必须是大于0的数值。")
    }
    
    x_range <- c(
      -x_max,
      x_max
    )
    
  } else if (length(x_limit) == 2) {
    
    x_range <- sort(
      as.numeric(x_limit)
    )
    
    if (
      any(!is.finite(x_range)) ||
      x_range[1] == x_range[2]
    ) {
      stop("x_limit的两个值必须为不同的有限数值。")
    }
    
  } else {
    
    stop(
      "x_limit必须是一个数值或长度为2的数值向量。"
    )
  }
  
  x_breaks <- pretty(
    x_range,
    n = 5
  )
  
  x_breaks <- x_breaks[
    x_breaks >= x_range[1] &
      x_breaks <= x_range[2]
  ]
  
  # 13. 构建隔行背景
  
  n_predictors <- length(
    predictor_order
  )
  
  zebra_data <- tibble(
    y_idx = seq_len(
      n_predictors
    )
  ) %>%
    filter(
      y_idx %% 2 == 1
    )
  
  # 14. 显著和非显著点的填充色
  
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
        length(gender_labels)
      ),
      nonsignificant_fill_names
    )
  )
  
  # 15. 绘图
  
  p <- ggplot() +
    
    # 隔行浅色背景
    geom_rect(
      data = zebra_data,
      aes(
        xmin = -Inf,
        xmax = Inf,
        ymin = y_idx - 0.5,
        ymax = y_idx + 0.5
      ),
      inherit.aes = FALSE,
      fill = "#F8FAFC",
      alpha = 0.85
    ) +
    
    # 零效应参考线
    geom_vline(
      xintercept = 0,
      color = "#64748B",
      linewidth = 0.50,
      linetype = "dashed"
    ) +
    
    # 95%置信区间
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
    
    # 点估计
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
    
    # 只按照结局分面
    # 女性与男性位于同一面板
    facet_wrap(
      ~ Outcome,
      ncol = ncol,
      scales = "free_x",
      labeller = labeller(
        Outcome = label_wrap_gen(
          width = 28
        )
      )
    ) +
    
    scale_color_manual(
      name = "Sex",
      values = color_values,
      breaks = gender_labels,
      drop = FALSE
    ) +
    
    scale_shape_manual(
      name = "Sex",
      values = shape_values,
      breaks = gender_labels,
      drop = FALSE
    ) +
    
    scale_fill_manual(
      values = fill_values,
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
      labels = scales::label_number(
        accuracy = 0.01,
        trim = TRUE
      ),
      expand = expansion(
        mult = c(0.08, 0.08)
      )
      
    ) +
    
    scale_y_continuous(
      breaks = seq_len(
        n_predictors
      ),
      
      # 因为Predictor水平已经反转，
      # 此处标签顺序也是从底部到顶部排列
      labels = levels(
        plot_data$Predictor
      ),
      
      expand = expansion(
        add = c(
          0.65,
          0.65
        )
      )
    ) +
    
    coord_cartesian(
      #xlim = x_range,
      clip = "off"
    ) +
    
    labs(
      x = x_title,
      y = NULL,
      title = title,
      subtitle = NULL
    ) +
    
    # 颜色和形状使用相同标题、相同标签，
    # ggplot2会将二者合并为一个Gender图例
    guides(
      color = guide_legend(
        order = 1,
        override.aes = list(
          shape = gender_shapes,
          fill = gender_colors,
          alpha = 1,
          size = 3.2
        )
      ),
      shape = guide_legend(
        order = 1
      )
    ) +
    
    theme_minimal(
      base_size = 11,
      base_family = "sans"
    ) +
    
    theme(
      panel.grid.major.y = element_blank(),
      panel.grid.minor = element_blank(),
      
      panel.grid.major.x = element_line(
        color = "#E8EDF3",
        linewidth = 0.40
      ),
      
      panel.border = element_rect(
        color = "#D7DEE7",
        fill = NA,
        linewidth = 0.60
      ),
      
      panel.background = element_blank(),
      
      strip.background = element_rect(
        fill = "#F1F5F9",
        color = "#D7DEE7",
        linewidth = 0.60
      ),
      
      strip.text = element_text(
        size = 10.5,
        face = "bold",
        color = "#0F172A",
        lineheight = 0.95,
        margin = margin(
          t = 7,
          r = 5,
          b = 7,
          l = 5
        )
      ),
      
      axis.text.y = element_text(
        size = 8.8,
        color = "#334155",
        margin = margin(
          r = 5
        )
      ),
      
      axis.text.x = element_text(
        size = 9,
        color = "#475569"
      ),
      
      axis.title.x = element_text(
        size = 11,
        face = "bold",
        color = "#0F172A",
        margin = margin(
          t = 10
        )
      ),
      
      plot.title = element_text(
        size = 16,
        face = "bold",
        color = "#0F172A",
        hjust = 0,
        margin = margin(
          b = 4
        )
      ),
      
      plot.subtitle = element_text(
        size = 9.5,
        color = "#64748B",
        hjust = 0,
        lineheight = 1.20,
        margin = margin(
          b = 13
        )
      ),
      
      legend.position = "top",
      legend.justification = "left",
      legend.direction = "horizontal",
      
      legend.title = element_text(
        size = 10,
        face = "bold",
        color = "#1E293B"
      ),
      
      legend.text = element_text(
        size = 9.5,
        color = "#334155"
      ),
      
      legend.key.width = unit(
        0.9,
        "cm"
      ),
      
      legend.box.margin = margin(
        b = 0,
        l = -8
      ),
      
      panel.spacing.x = unit(
        1.4,
        "lines"
      ),
      
      panel.spacing.y = unit(
        1.4,
        "lines"
      ),
      
      plot.margin = margin(
        t = 15,
        r = 20,
        b = 15,
        l = 15
      )
    )
  
  return(p)
}
####修改变量名####
recode_AUC_outcome_enhanced <- function(data, outcome_col = "Outcome") {
  
  outcome_mapping <- c(
    "TB_PFat"              = "Whole Body Fat %",
    "Trunk_PFat"           = "Trunk Fat %",
    "Android_PFat"         = "Android Fat %",
    "Gynoid_PFat"          = "Gynoid Fat %",
    "AG_ratio"             = "Android-to-Gynoid Fat Ratio",
    "FMI"                  = "Fat Mass Index",
    "TB_BMD"               = "Whole Body BMD",
    "TBLH_BMD"             = "Whole Body Less Head BMD",
    "Spine_BMD"            = "Lumbar Spine BMD",
    "Pelvis_BMD"           = "Pelvis BMD",
    "ASM"                  = "Appendicular Skeletal Muscle Mass",
    "ASMI"                 = "Appendicular Skeletal Muscle Mass Index",
    "TBLI"                 = "Whole Body Lean Mass Index",
    "TBFFI"                = "Whole Body Fat-Free Mass Index",
    #"TBSMI"                = "Whole Body Skeletal Muscle Mass Index",
    "TB_FatfreeFatRatio"   = "Fat-Free-to-Fat Mass Ratio"
  )
  
  # 去除结尾的AUC、AUC_z或z
  outcome_raw <- sub(
    "(_?AUC(_z)?|_z)$",
    "",
    as.character(data[[outcome_col]]),
    ignore.case = TRUE
  )
  
  # 重命名，未定义的指标保留原名称
  outcome_new <- dplyr::recode(
    outcome_raw,
    !!!outcome_mapping,
    .default = outcome_raw
  )
  
  # 预定义指标按mapping顺序排列，其他指标放最后
  outcome_levels <- c(
    unname(outcome_mapping),
    setdiff(unique(outcome_new), unname(outcome_mapping))
  )
  
  data[[outcome_col]] <- factor(
    outcome_new,
    levels = outcome_levels,
    ordered = TRUE
  )
  
  data
}

recode_fatty <- function(data, var) {
  
  if (!var %in% colnames(data)) {
    stop(
      paste("Column", var, "not found in the data.")
    )
  }
  
  # 1. 实际变量名与显示名称一一对应

  fa_mapping <- c(
    
    # 原有汇总脂肪酸变量
    "DHAFA"  = "C22:6 n-3",
    "LAFA"   = "C18:2 n-6",
    "FAw3FA" = "n3PUFA",
    "FAw6FA" = "n6PUFA",
    "SFAFA"  = "SFA",
    "MUFAFA" = "MUFA",
    "PUFAFA" = "PUFA",
    "n6n3FA" = "n6PUFA/n3PUFA",
    "P_MFA"  = "PUFA/MUFA",
    
    # 饱和脂肪酸
    "c140pc_F7" = "C14:0",
    "c160pc_F7" = "C16:0",
    "c180pc_F7" = "C18:0",
    "c200pc_F7" = "C20:0",
    "c220pc_F7" = "C22:0",
    "c240pc_F7" = "C24:0",
    
    # 单不饱和脂肪酸
    "c161n7pc_F7" = "C16:1 n-7",
    "c181n7pc_F7" = "C18:1 n-7",
    "c181n9pc_F7" = "C18:1 n-9",
    "c201n9pc_F7" = "C20:1 n-9",
    "c241n9pc_F7" = "C24:1 n-9",
    
    # n-6多不饱和脂肪酸
    "c182n6pc_F7" = "C18:2 n-6",
    "c183n6pc_F7" = "C18:3 n-6",
    "c202n6pc_F7" = "C20:2 n-6",
    "c203n6pc_F7" = "C20:3 n-6",
    "c204n6pc_F7" = "C20:4 n-6",
    "c224n6pc_F7" = "C22:4 n-6",
    "c225n6pc_F7" = "C22:5 n-6",
    
    # n-3多不饱和脂肪酸
    "c183n3pc_F7" = "C18:3 n-3",
    "c205n3pc_F7" = "C20:5 n-3",
    "c225n3pc_F7" = "C22:5 n-3",
    "c226n3pc_F7" = "C22:6 n-3",
    
    # n-9脂肪酸
    "c203n9pc_F7" = "C20:3 n-9",
    
    # 总脂肪酸
    "tsfa_F7"  = "SFA",
    "tmufa_F7" = "MUFA",
    "PUFA"     = "PUFA",
    "tn6_F7"   = "n6PUFA",
    "tn3_F7"   = "n3PUFA",
    
    # 比值指标
    "n6_n3PUFAs"   = "n6PUFA/n3PUFA",
    "LA_ALA"       = "LA/ALA",
    "AA_EPADHA"    = "AA/(EPA+DHA)",
    "P_MUFA_ratio" = "PUFA/MUFA"
  )
  
  # 2. 单个字符串重新编码
  #
  # 支持：
  # DHAFA_z
  # DHAFA_mean_z
  # DHAFA_z × Visit [TF4]
  # DHAFA_mean_z × Visit [F24]

  recode_one_fatty_acid <- function(x) {
    
    if (is.na(x)) {
      return(NA_character_)
    }
    
    x <- trimws(as.character(x))
    
    # 判断是否包含交互项符号
    has_interaction <- grepl(
      "×",
      x,
      fixed = TRUE
    )
    
    if (has_interaction) {
      
      # 提取×前面的脂肪酸变量
      predictor_part <- sub(
        pattern = "\\s*×\\s*.*$",
        replacement = "",
        x = x,
        perl = TRUE
      )
      
      # 提取×后面的交互项内容
      interaction_part <- sub(
        pattern = "^.*?\\s*×\\s*",
        replacement = "",
        x = x,
        perl = TRUE
      )
      
    } else {
      
      predictor_part <- x
      interaction_part <- NULL
    }
    
    # 只删除脂肪酸变量名称末尾的_mean_z或_z
    predictor_part <- sub(
      pattern = "(_mean)?_z$",
      replacement = "",
      x = predictor_part,
      perl = TRUE
    )
    
    # 映射脂肪酸名称
    if (predictor_part %in% names(fa_mapping)) {
      
      predictor_new <- unname(
        fa_mapping[predictor_part]
      )
      
    } else {
      
      # 未匹配到的变量保留原名称
      predictor_new <- predictor_part
    }
    
    # 把交互项重新拼回去
    if (has_interaction) {
      
      paste0(
        predictor_new,
        " × ",
        interaction_part
      )
      
    } else {
      
      predictor_new
    }
  }
  
  # 应用于整列
  predictor_clean <- vapply(
    as.character(data[[var]]),
    recode_one_fatty_acid,
    FUN.VALUE = character(1)
  )
  
  # 3. 脂肪酸基础显示顺序

  fatty_levels <- c(
    
    # 饱和脂肪酸
    "C14:0",
    "C16:0",
    "C18:0",
    "C20:0",
    "C22:0",
    "C24:0",
    
    # 单不饱和脂肪酸
    "C16:1 n-7",
    "C18:1 n-7",
    "C18:1 n-9",
    "C20:1 n-9",
    "C24:1 n-9",
    
    # n-6多不饱和脂肪酸
    "C18:2 n-6",
    "C18:3 n-6",
    "C20:2 n-6",
    "C20:3 n-6",
    "C20:4 n-6",
    "C22:4 n-6",
    "C22:5 n-6",
    
    # n-3多不饱和脂肪酸
    "C18:3 n-3",
    "C20:5 n-3",
    "C22:5 n-3",
    "C22:6 n-3",
    
    # n-9脂肪酸
    "C20:3 n-9",
    
    # 脂肪酸类别
    "SFA",
    "MUFA",
    "PUFA",
    "n6PUFA",
    "n3PUFA",
    
    # 比值指标
    "n6PUFA/n3PUFA",
    "PUFA/MUFA",
    "LA/ALA",
    "AA/(EPA+DHA)"
  )
  
  fatty_levels <- unique(fatty_levels)
  
  # 4. 动态排列主效应和交互项
  #
  # 例如将：
  # C22:6 n-3
  # C22:6 n-3 × Visit [TF4]
  # C22:6 n-3 × Visit [F24]
  # 排在相邻位置

  observed_levels <- unique(
    predictor_clean[
      !is.na(predictor_clean)
    ]
  )
  
  # 去掉交互项后缀，获取基础脂肪酸名称
  base_fatty_name <- sub(
    pattern = "\\s*×\\s*.*$",
    replacement = "",
    x = observed_levels,
    perl = TRUE
  )
  
  # 按fatty_levels确定脂肪酸基础顺序
  base_order <- match(
    base_fatty_name,
    fatty_levels
  )
  
  # 没有预定义顺序的变量放到最后
  unmatched <- is.na(base_order)
  
  if (any(unmatched)) {
    
    base_order[unmatched] <- length(fatty_levels) +
      seq_len(sum(unmatched))
  }
  
  # 相同脂肪酸内部按照数据中首次出现的顺序排列
  order_information <- data.frame(
    Label = observed_levels,
    Base_order = base_order,
    Appearance_order = seq_along(observed_levels),
    stringsAsFactors = FALSE
  )
  
  order_information <- order_information[
    order(
      order_information$Base_order,
      order_information$Appearance_order
    ),
  ]
  
  final_levels <- order_information$Label
  
  # 5. 设置因子

  data[[var]] <- factor(
    predictor_clean,
    levels = final_levels,
    ordered = TRUE
  )
  
  return(data)
}

####可视化函数####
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
a <- label_table[label_table$variable == "kz021",]


####剔除双胎####
dup_id <- unique(dataalspac$cidB4535[
  duplicated(dataalspac$cidB4535)
])
dup_rows_all <- dataalspac[
  dataalspac$cidB4535 %in% dup_id, 
]

dataalspac_G1 <- dataalspac[!dataalspac$cidB4535 %in% dup_rows_all$cidB4535,]
####*****混杂*****####
#a <- var_table[grepl("Age", var_table$label), ]
####年龄####
Age_names <- var_table[var_table$label %in% c("Age (months) at Focus @ 7 visit",
                                              "DV: Age at DXA scan (months): F9",
                                              "Age (months) at F11+ visit",
                                              "DV: Age of study child at attendance (months): TF2",
                                              "DV: Age of study child at attendance (months): TF3",
                                              "Age in years at clinic visit: TF4",
                                              "Age at clinic visit (in months): F@24"
), ]

Age_names$New_names <- paste0(
  "Age_",
  gsub("@", "", regmatches(
    Age_names$label,
    regexpr("(TF|F)@?\\d+|Focus\\s*@\\s*\\d+", Age_names$label)
  )) %>%
    gsub("Focus\\s*", "F", .)
)

# 对列名重新命名
Age_data <- dataalspac_G1[,colnames(dataalspac_G1) %in% c("cidB4535", Age_names$var_name)]
Age_data <- Age_data %>%
  rename_with(
    ~ Age_names$New_name[match(., Age_names$var_name)],
    .cols = all_of(Age_names$var_name)
  )
Age_data <- Age_data %>%
  mutate(across(
    c(Age_F7, Age_F9, Age_F11, Age_TF2, Age_TF3, Age_F24),
    ~ . / 12
  ))
####长数据
Age_data_clean <- Age_data %>%
  mutate(across(-cidB4535, zap_labels))

Age_long <- Age_data_clean %>%
  pivot_longer(
    cols = -cidB4535,
    names_to = c(".value", "Visit"),
    names_pattern = "(Age)_([A-Z]+\\d+)"
  ) %>%
  filter(if_all(everything(), ~ !is.na(.)))
####能量####
#a <- var_table[grepl("Energy", var_table$label), ]
Energy_names <- var_table[var_table$label %in% c("DV: Energy intake (kcal) DD mean: F7",
                                                 "DV: Energy intake (kcal) DD mean: F10",
                                                 "DV: Energy intake (kcal) diet diary mean: TF2"
), ]

Energy_names$New_names <- paste0(
  "Energy_",
  gsub("@", "", regmatches(
    Energy_names$label,
    regexpr("(TF|F)@?\\d+|Focus\\s*@\\s*\\d+", Energy_names$label)
  )) %>%
    gsub("Focus\\s*", "F", .)
)

# 对列名重新命名
Energy_data <- dataalspac_G1[,colnames(dataalspac_G1) %in% c("cidB4535", Energy_names$var_name)]
Energy_data <- Energy_data %>%
  rename_with(
    ~ Energy_names$New_name[match(., Energy_names$var_name)],
    .cols = all_of(Energy_names$var_name)
  )

Energy_data$Energy_mean <- rowMeans(
  Energy_data[, c("Energy_F7", "Energy_F10", "Energy_TF2")],
  na.rm = TRUE
)
####其他变量####
a <- var_table[grepl("kz021", var_table$var_name), ]

Cov_names <- var_table[var_table$label %in% c("Participant assigned sex at birth",
                                              "Grouped age of mother at delivery",
                                              "Preferred birthweight (grams)",
                                              "The best gestation we can get - Length of pregnancy (weeks)"
), ]
# 1为男，2为女
Cov_names$New_names[Cov_names$label == "Participant assigned sex at birth"] <- "Sex"
Cov_names$New_names[Cov_names$label == "Grouped age of mother at delivery"] <- "Mother_age"
Cov_names$New_names[Cov_names$label == "Preferred birthweight (grams)"] <- "Birthweight"
Cov_names$New_names[Cov_names$label == "The best gestation we can get - Length of pregnancy (weeks)"] <- "Pregnancy_weeks"

# 对列名重新命名
Cov_data <- dataalspac_G1[,colnames(dataalspac_G1) %in% c("cidB4535", Cov_names$var_name)]
Cov_data <- Cov_data %>%
  rename_with(
    ~ Cov_names$New_name[match(., Cov_names$var_name)],
    .cols = all_of(Cov_names$var_name)
  )
####合并所有混杂，并定义定性定量####
data_list <- list(Cov_data, Age_data[,c("cidB4535", "Age_F7")], Energy_data[,c("cidB4535", "Energy_mean")])
Cov_all <- data_list %>% purrr::reduce(dplyr::inner_join, by = "cidB4535") %>%
  dplyr::filter(stats::complete.cases(.))

Cov_all <- Cov_all %>%
  mutate(
    Gestation_group = case_when(
      Pregnancy_weeks < 37 ~ "0",
      Pregnancy_weeks >= 37 & Pregnancy_weeks <= 41 ~ "1",
      Pregnancy_weeks >= 42 ~ "2"
    )
  )
colnames(Cov_all)
#******************混杂定量定性定义好
factor_name<-c("Sex","Gestation_group")
for(i in factor_name ){
  Cov_all[[i]] <-  as.factor(Cov_all[[i]])
}

numeric_name<-c("Age_F7","Birthweight", "Mother_age", "Energy_mean")
for(i in numeric_name ){
  Cov_all[[i]] <-  as.numeric(Cov_all[[i]])
}
####身高体重####
a1 <- var_table[grepl("Height", var_table$label, ignore.case = TRUE), ]

HeightWeight_names <- var_table[var_table$label %in% c(
                                              "Height (cm): F7",
                                              "Height (cm): F9",
                                              "Height (cm): F11",
                                              "M5: Height (cms): TF2",
                                              "M5: Height (cms): TF3",
                                              "M5: Height (cms): TF4",
                                              "Standing height (mm): F@24",
                                              
                                              "Weight (kg): F7",
                                              "Weight (kg): F9",
                                              "Weight (kg): F11",
                                              "M15: Weight (Kgs): TF2",
                                              "M15: Weight (Kgs): TF3",
                                              "M15: Weight (kgs): TF4",
                                              "Weight (kg): F@24"
), ]

HeightWeight_names <- HeightWeight_names %>%
  mutate(
    Part = case_when(
      str_detect(label, regex("Height",  ignore_case = TRUE)) ~ "Height",
      str_detect(label, regex("Weight",  ignore_case = TRUE)) ~ "Weight",
      
      TRUE ~ NA_character_
    ),
    Type = case_when(
      str_detect(label, regex("Height", ignore_case = TRUE)) ~ "",
      str_detect(label, regex("Weight", ignore_case = TRUE)) ~ "",
      TRUE ~ NA_character_
    ),
    Visit = str_extract(label, "(TF|F)@?\\d+") %>%
      str_replace("@", ""),
    
    New_names = paste(Part, Type, Visit, sep = "_")
  )
HeightWeight_names$New_names <- gsub("__", "_", HeightWeight_names$New_names)

HeightWeight_data <- dataalspac_G1[,colnames(dataalspac_G1) %in% c("cidB4535", HeightWeight_names$var_name)]
HeightWeight_data <- HeightWeight_data %>%
  rename_with(
    ~ HeightWeight_names$New_name[match(., HeightWeight_names$var_name)],
    .cols = all_of(HeightWeight_names$var_name)
  )
# mm转换为cm
HeightWeight_data$Height_F24 <- HeightWeight_data$Height_F24*0.1
#********转换为长数据
HeightWeight_data_clean <- HeightWeight_data %>%
  mutate(across(-cidB4535, zap_labels))

HeightWeight_long <- HeightWeight_data_clean %>%
  pivot_longer(
    cols = -cidB4535,
    names_to = c(".value", "Visit"),
    names_pattern = "(Height|Weight)_([A-Z]+\\d+)"
  )

HeightWeight_long <- HeightWeight_long %>%
  mutate(
    BMI = Weight / (Height / 100)^2
  )
####*****F7/TF3/TF4/F24基于代谢组脂肪酸变量*****####
# FA_names <- var_table[grepl("Fatty acids", var_table$label), ]
# a <-var_table[grepl("DHA", var_table$var_name), ]
a1 <-var_table[grepl("_TF4", var_table$var_name), ]

fa_vars <- c("DHA","LA","FAw3","FAw6","PUFA","MUFA","SFA")
tp_ratio <- c("F7","TF3")
tp_raw <- c("TF4","F24","F7","TF3") #没有比值
raw_vars <- c(
  as.vector(outer(fa_vars, tp_ratio, function(fa, tp) {
    paste0(fa, "FA_", tp)
  })),
  as.vector(outer(fa_vars, tp_raw, paste, sep = "_")),
  paste0("TotFA_", tp_raw)
)
# 提取变量名
FA_multi_names <- var_table[var_table$var_name %in% c(raw_vars),]
FA_mean <- dataalspac_G1[, c("cidB4535", FA_multi_names$var_name)]

# 计算 TF4、F24 percentage
for (v in fa_vars) {
  FA_mean[[paste0(v,"FA_TF4")]] <- 
    FA_mean[[paste0(v,"_TF4")]] / FA_mean$TotFA_TF4 * 100
}
for (v in fa_vars) {
  FA_mean[[paste0(v,"FA_F24")]] <- 
    FA_mean[[paste0(v,"_F24")]] / FA_mean$TotFA_F24 * 100
}
# 计算比值,注意是percentage的比值
FA_mean$n6n3FA_F7  <- FA_mean$FAw6FA_F7  / FA_mean$FAw3FA_F7
FA_mean$n6n3FA_TF3 <- FA_mean$FAw6FA_TF3 / FA_mean$FAw3FA_TF3
FA_mean$n6n3FA_TF4 <- FA_mean$FAw6FA_TF4 / FA_mean$FAw3FA_TF4
FA_mean$n6n3FA_F24 <- FA_mean$FAw6FA_F24 / FA_mean$FAw3FA_F24

FA_mean$P_MFA_F7  <- FA_mean$PUFAFA_F7  / FA_mean$MUFAFA_F7
FA_mean$P_MFA_TF3 <- FA_mean$PUFAFA_TF3/ FA_mean$MUFAFA_TF3
FA_mean$P_MFA_TF4 <- FA_mean$PUFAFA_TF4 / FA_mean$MUFAFA_TF4
FA_mean$P_MFA_F24 <- FA_mean$PUFAFA_F24 / FA_mean$MUFAFA_F24

fa_vars2 <- c("DHA","LA","FAw3","FAw6","PUFA","MUFA","SFA","n6n3","P_M")
time_points <- c("F7","TF3","TF4","F24")
# 计算 mean,不允许有缺失值
for (v in fa_vars2) {
  FA_mean[[paste0(v,"FA_mean")]] <- 
    rowMeans(FA_mean[, paste0(v,"FA_",time_points)], na.rm = FALSE)
}
colnames(FA_mean)
FA_mean_filter <- FA_mean[,c("cidB4535","DHAFA_mean","LAFA_mean","FAw3FA_mean","FAw6FA_mean", "PUFAFA_mean", "MUFAFA_mean", "SFAFA_mean","n6n3FA_mean","P_MFA_mean")]
FA_mean_filter <- FA_mean_filter[complete.cases(FA_mean_filter),]
####长数据####
FA_mean_clean <- FA_mean %>%
  mutate(across(-cidB4535, zap_labels))

FA_mean_long <- FA_mean_clean %>%
  pivot_longer(
    cols = -cidB4535,
    names_to = c(".value", "Visit"),
    names_pattern = "(DHAFA|LAFA|FAw3FA|FAw6FA|PUFAFA|MUFAFA|SFAFA|n6n3FA|P_MFA)_([A-Z]+\\d+)"
  )%>%
  filter(if_all(everything(), ~ !is.na(.)))

table(FA_mean_long$Visit)
####*****F7脂肪酸变量*****####
FA_names_F7 <- var_table[
  grepl("percent", var_table$label, ignore.case = TRUE) &
    grepl("in total fatty acids, Focus@7", var_table$label, ignore.case = TRUE),
]

FA_F7 <- dataalspac_G1[,colnames(dataalspac_G1) %in% c("cidB4535", FA_names_F7$var_name)]
# 计算比值
FA_F7$n6_n3PUFAs <- FA_F7$tn6_F7 / FA_F7$tn3_F7
FA_F7$LA_ALA <- FA_F7$c182n6pc_F7 / FA_F7$c183n3pc_F7
FA_F7$AA_EPADHA <- FA_F7$c204n6pc_F7 /(FA_F7$c205n3pc_F7 + FA_F7$c226n3pc_F7)
FA_F7$PUFA <- FA_F7$tn6_F7 + FA_F7$tn3_F7
FA_F7$P_MUFA_ratio <- FA_F7$PUFA/FA_F7$tmufa_F7

FA_F7_final <- FA_F7[complete.cases(FA_F7),]
####*****BMD*****####
# a2 <- var_table[var_table$label %in% c("DV: Total body BMC adjusted for area (g): DXA: F11", 
#                                        "DV: Total body less head - BMD (g/cm2): DXA: F11"
# ), ]
# a3 <- dataalspac_G1[,colnames(dataalspac_G1) %in% c("cidB4535", a2$var_name)]
a1 <- var_table[grepl("BMD", var_table$label), ]

# 去头BMD
TBLH_BMD_names <- var_table[grepl("Total body less Head", var_table$label, ignore.case = TRUE) & 
                              grepl("BMD", var_table$label, ignore.case = TRUE)  &
                              !grepl("Change", var_table$label, ignore.case = TRUE), ]
TBLH_BMD_names$New_name <- paste0(
  "TBLH_BMD_",
  sub(".*:\\s*", "", TBLH_BMD_names$label)
)

TBLH_BMD_name_F24 <- var_table[var_table$label %in% c("Total body bone mineral content (BMC: g): F@24",
                              "Total body bone area (cmˆ2): F@24",
                              "Head bone mineral content (BMC: g): F@24",
                              "Head bone area (cmˆ2): F@24"),]
TBLH_BMD_F24 <- dataalspac_G1[,colnames(dataalspac_G1) %in% c("cidB4535", TBLH_BMD_name_F24$var_name)]
TBLH_BMD_F24$TBLH_BMD_F24 <- (TBLH_BMD_F24$FKDX2001 - TBLH_BMD_F24$FKDX2011)/(TBLH_BMD_F24$FKDX2002 - TBLH_BMD_F24$FKDX2012)

# 全身BMD
TB_BMD_names <- var_table[var_table$label %in% c("Total - BMD (g/cm2): F9", 
                                             "Total - BMD (g/cm2): DXA: F11",
                                             "Total - BMD (g/cm2): DXA: TF2",
                                             "Total - BMD (g/cm^2): DXA: TF3",
                                             "Total: BMD (g/cm^2): TF4",
                                             "Total body bone mineral density (BMD: g/cmˆ2): F@24",
                                             
                                             "Total - BMC (g): F9",
                                             "Total - BMC (g): DXA: F11",
                                             "Total - BMC (g): DXA: TF2",
                                             "Total - BMC (g): DXA: TF3",
                                             "Total: BMC (g): TF4",
                                             "Total body bone mineral content (BMC: g): F@24",
                                             
                                             "Spine - BMD (g/cm2): F9",
                                             "Spine - BMD (g/cm2): DXA: F11",
                                             "Spine - BMD (g/cm2): DXA: TF2",
                                             "Spine - BMD (g/cm^2): DXA: TF3",
                                             "Spine: BMD (g/cm^2): TF4",
                                             "Spine bone mineral density (BMD: g/cmˆ2): F@24",
                                             
                                             "Pelvis - BMD (g/cm2): F9",
                                             "Pelvis - BMD (g/cm2): DXA: F11",
                                             "Pelvis - BMD (g/cm2): DXA: TF2",
                                             "Pelvis - BMD (g/cm^2): DXA: TF3",
                                             "Pelvis: BMD (g/cm^2): TF4",
                                             "Pelvis bone mineral density (BMD: g/cmˆ2): F@24"
                                             
                                             ), ]

TB_BMD_names <- TB_BMD_names %>%
  mutate(
    Part = case_when(
      str_detect(label, regex("Total", ignore_case = TRUE)) ~ "TB",
      str_detect(label, regex("Spine",  ignore_case = TRUE)) ~ "Spine",
      str_detect(label, regex("Pelvis",  ignore_case = TRUE)) ~ "Pelvis",
      TRUE ~ NA_character_
    ),
    Type = case_when(
      str_detect(label, regex("BMD",  ignore_case = TRUE)) ~ "BMD",
      str_detect(label, regex("BMC", ignore_case = TRUE)) ~ "BMC",
      TRUE ~ NA_character_
    ),
    Visit = str_extract(label, "(TF|F)@?\\d+") %>%
      str_replace("@", ""),
    
    New_names = paste(Part, Type, Visit, sep = "_")
  )


# 对列名重新命名
BMD_data <- dataalspac_G1[,colnames(dataalspac_G1) %in% c("cidB4535", TBLH_BMD_names$var_name, TB_BMD_names$var_name)]
BMD_data <- BMD_data %>%
  rename_with(
    ~ TBLH_BMD_names$New_name[match(., TBLH_BMD_names$var_name)],
    .cols = all_of(TBLH_BMD_names$var_name)
  ) %>%
  rename_with(
    ~ TB_BMD_names$New_name[match(., TB_BMD_names$var_name)],
    .cols = all_of(TB_BMD_names$var_name)
  )
BMD_data <- left_join(BMD_data, TBLH_BMD_F24[,c("cidB4535", "TBLH_BMD_F24")], by = "cidB4535")
####长数据####
BMD_data_clean <- BMD_data %>%
  mutate(across(-cidB4535, zap_labels))

BMD_long <- BMD_data_clean %>%
  pivot_longer(
    cols = -cidB4535,
    names_to = c(".value", "Visit"),
    names_pattern = "(TB_BMD|TB_BMC|TBLH_BMD|Spine_BMD|Pelvis_BMD)_([A-Z]+\\d+)"
  )%>%
  filter(!is.na(TB_BMD) & !is.na(TBLH_BMD))

table(BMD_long$Visit)
####验证Lean是肌肉还是肌肉+BMC####
# a1 <-var_table[grepl("F9", var_table$label,ignore.case = TRUE), ]
# 
# Vars <- var_table[var_table$label %in% c("Total Body - lean mass (g): F9",
#                                          "Total - BMC (g): F9",
#                                          "Total Body - fat mass (g): F9",
#                                          "DV: DXA weight (Kg): F9"
# ), ]
# a <- dataalspac_G1[,colnames(dataalspac_G1) %in% c("cidB4535", Vars$var_name)]
####*****ASM*****####
a2 <- var_table[grepl("mass", var_table$label, ignore.case = TRUE), ]
a1 <- var_table[grepl("Weight", var_table$label, ignore.case = TRUE), ]


ASM_names <- var_table[var_table$label %in% c("Total Body - lean mass (g): F9", 
                                              "Total Body - lean mass (g): DXA: F11",
                                              "Total Body - lean mass (g): DXA: TF2",
                                              "Total - lean mass (g): DXA: TF3",
                                              "Total: lean mass (g): TF4",
                                              "Total body lean mass (g): F@24",

                                              "Arms - lean mass (g): F9",
                                              "Arms - lean mass (g): DXA: F11",
                                              "Arms - lean mass (g): DXA: TF2",
                                              "Arms - lean mass (g): DXA: TF3",
                                              "Arms: lean mass (g): TF4",
                                              "Arms leg mass (g): F@24",

                                              "Legs - lean mass (g): F9",
                                              "Legs - lean mass (g): DXA: F11",
                                              "Legs - lean mass (g): DXA: TF2",
                                              "Legs - lean mass (g): DXA: TF3",
                                              "Legs: lean mass (g): TF4",
                                              "Legs leg mass (g): F@24",
                                              
                                              # "Arms - bone mass (g): F9",
                                              # "Arms - bone mass (g): DXA: F11",
                                              # "Arms - bone mass (g): DXA: TF2",
                                              # "Arms - bone mass (g): DXA: TF3",
                                              # "Arms: bone mass (g): TF4",
                                              # 
                                              # "Legs - bone mass (g): F9",
                                              # "Legs - bone mass (g): DXA: F11",
                                              # "Legs - bone mass (g): DXA: TF2",
                                              # "Legs - bone mass (g): DXA: TF3",
                                              # "Legs: bone mass (g): TF4",

                                              "Height (cm): F9",
                                              "Height (cm): F11",
                                              "M5: Height (cms): TF2",
                                              "M5: Height (cms): TF3",
                                              "M5: Height (cms): TF4",
                                              "Standing height (mm): F@24",
                                              
                                              "Weight (kg): F7",
                                              "Weight (kg): F9",
                                              "Weight (kg): F11",
                                              "M15: Weight (Kgs): TF2",
                                              "M15: Weight (Kgs): TF3",
                                              "M15: Weight (kgs): TF4",
                                              "Weight (kg): F@24",

                                              "Appendicular lean mass index: F@24"
), ]

ASM_names <- ASM_names %>%
  mutate(
    Part = case_when(
      str_detect(label, regex("Total", ignore_case = TRUE)) ~ "TB",
      str_detect(label, regex("Arms",  ignore_case = TRUE)) ~ "Arms",
      str_detect(label, regex("Legs",  ignore_case = TRUE)) ~ "Legs",
      str_detect(label, regex("Height",  ignore_case = TRUE)) ~ "Height",
      str_detect(label, regex("Weight",  ignore_case = TRUE)) ~ "Weight",
      str_detect(label, regex("Appendicular lean mass index: F@24",  ignore_case = TRUE)) ~ "ASMI",
      TRUE ~ NA_character_
    ),
    Type = case_when(
      str_detect(label, regex("Appendicular lean mass index: F@24",  ignore_case = TRUE)) ~ "",
      str_detect(label, regex("lean mass", ignore_case = TRUE)) ~ "Lean",
      str_detect(label, regex("leg mass", ignore_case = TRUE)) ~ "Lean",
      str_detect(label, regex("Height", ignore_case = TRUE)) ~ "",
      str_detect(label, regex("Weight", ignore_case = TRUE)) ~ "",
      TRUE ~ NA_character_
    ),
    Visit = str_extract(label, "(TF|F)@?\\d+") %>%
      str_replace("@", ""),
    
    New_names = paste(Part, Type, Visit, sep = "_")
  )
ASM_names$New_names <- gsub("__", "_", ASM_names$New_names)
  
ASM_data <- dataalspac_G1[,colnames(dataalspac_G1) %in% c("cidB4535", ASM_names$var_name)]
ASM_data <- ASM_data %>%
  rename_with(
    ~ ASM_names$New_name[match(., ASM_names$var_name)],
    .cols = all_of(ASM_names$var_name)
  )
ASM_data$Height_F24 <- ASM_data$Height_F24 * 0.1

# 计算附肢骨骼肌指数
visits <- c("F9", "F11", "TF2", "TF3", "TF4","F24")

for (v in visits) {
  
  ASM_data[[paste0("ASM_", v)]] <- 
    (ASM_data[[paste0("Arms_Lean_", v)]] + ASM_data[[paste0("Legs_Lean_", v)]])/ 1000 
  
  ASM_data[[paste0("ASMI_", v)]] <- 
    (ASM_data[[paste0("Arms_Lean_", v)]] + ASM_data[[paste0("Legs_Lean_", v)]])/ 1000 /
    ((ASM_data[[paste0("Height_", v)]] / 100)^2 )
  
  ASM_data[[paste0("ASM_weight_ratio_", v)]] <- 
    (ASM_data[[paste0("Arms_Lean_", v)]] + ASM_data[[paste0("Legs_Lean_", v)]])/ 1000 /
    (ASM_data[[paste0("Weight_", v)]])
}

ASM_data_final <- ASM_data %>%
  dplyr::select(cidB4535, matches("TB_Lean|ASM|ASMI|ASM_weight_ratio"))
####长数据####
ASM_data_clean <- ASM_data_final %>%
  mutate(across(-cidB4535, zap_labels))

ASM_long <- ASM_data_clean %>%
  pivot_longer(
    cols = -cidB4535,
    names_to = c(".value", "Visit"),
    names_pattern = "(TB_Lean|ASM|ASMI|ASM_weight_ratio)_([A-Z]+\\d+)"
  )%>%
  filter(!is.na(TB_Lean) & !is.na(ASMI))
####*****Fat+FFI+TBLI*****####
a2 <- var_table[grepl("leg", var_table$label), ]

Fat_names <- var_table[var_table$label %in% c("Android - fat mass (g): DXA: TF2",
                                              "Android - fat mass (g): DXA: TF3",
                                              "Android: fat mass (g): TF4",
                                              "Android fat mass (g): F@24",

                                              "Android - lean mass (g): DXA: TF2",
                                              "Android - lean mass (g): DXA: TF3",
                                              "Android: lean mass (g): TF4",
                                              "Android leg mass (g): F@24", 
                                              
                                              "Android - bone mass (g): DXA: TF2",
                                              "Android - bone mass (g): DXA: TF3",
                                              "Android: bone mass (g): TF4",
                                              "Android bone mass (g): F@24",
                                              
                                              "Gynoid - fat mass (g): DXA: TF2",
                                              "Gynoid - fat mass (g): DXA: TF3",
                                              "Gynoid: fat mass (g): TF4",
                                              "Gynoid fat mass (g): F@24",
                                              
                                              "Gynoid - lean mass (g): DXA: TF2",
                                              "Gynoid - lean mass (g): DXA: TF3",
                                              "Gynoid: lean mass (g): TF4",
                                              "Gynoid leg mass (g): F@24", 
                                              
                                              "Gynoid - bone mass (g): DXA: TF2",
                                              "Gynoid - bone mass (g): DXA: TF3",
                                              "Gynoid: bone mass (g): TF4",
                                              "Gynoid bone mass (g): F@24",

                                              "Trunk - fat mass (g): F9",
                                              "Trunk - fat mass (g): DXA: F11",
                                              "Trunk - fat mass (g): DXA: TF2",
                                              "Trunk - fat mass (g): DXA: TF3",
                                              "Trunk: fat mass (g): TF4",
                                              "Trunk fat mass (g): F@24",

                                              "Trunk - lean mass (g): F9",
                                              "Trunk - lean mass (g): DXA: F11",
                                              "Trunk - lean mass (g): DXA: TF2",
                                              "Trunk - lean mass (g): DXA: TF3",
                                              "Trunk: lean mass (g): TF4",
                                              "Trunk leg mass (g): F@24",
                                              
                                              "Trunk - bone mass (g): F9",
                                              "Trunk - bone mass (g): DXA: F11",
                                              "Trunk - bone mass (g): DXA: TF2",
                                              "Trunk - bone mass (g): DXA: TF3",
                                              "Trunk: bone mass (g): TF4",
                                              "Trunk bone mass (g): F@24",
                                              
                                              "Total Body - fat mass (g): F9",
                                              "Total Body - fat mass (g): DXA: F11",
                                              "Total Body - fat mass (g): DXA: TF2",
                                              "Total - fat mass (g): DXA: TF3",
                                              "Total: fat mass (g): TF4",
                                              "Total body fat mass (g): F@24",
                                              
                                              "Total Body - lean mass (g): F9", 
                                              "Total Body - lean mass (g): DXA: F11",
                                              "Total Body - lean mass (g): DXA: TF2",
                                              "Total - lean mass (g): DXA: TF3",
                                              "Total: lean mass (g): TF4",
                                              "Total body lean mass (g): F@24",
                                              
                                              "Total Body - bone mass (g): F9",
                                              "Total Body - bone mass (g): DXA: F11",
                                              "Total Body - bone mass (g): DXA: TF2",
                                              "Total - bone mass (g): DXA: TF3",
                                              "Total: bone mass (g): TF4",
                                              "Total body bone mass (g): F@24",
                                              
                                              "Height (cm): F9",
                                              "Height (cm): F11",
                                              "M5: Height (cms): TF2",
                                              "M5: Height (cms): TF3",
                                              "M5: Height (cms): TF4",
                                              "Standing height (mm): F@24"
                                              ), ]

Fat_names <- Fat_names %>%
  mutate(
    Part = case_when(
      str_detect(label, regex("Total", ignore_case = TRUE)) ~ "TB",
      str_detect(label, regex("Trunk",  ignore_case = TRUE)) ~ "Trunk",
      str_detect(label, regex("Android",  ignore_case = TRUE)) ~ "Android",
      str_detect(label, regex("Gynoid",  ignore_case = TRUE)) ~ "Gynoid",
      str_detect(label, regex("Height",  ignore_case = TRUE)) ~ "Height",
      TRUE ~ NA_character_
    ),
    Type = case_when(
      str_detect(label, regex("lean mass", ignore_case = TRUE)) ~ "Lean",
      str_detect(label, regex("leg mass", ignore_case = TRUE)) ~ "Lean",
      str_detect(label, regex("fat mass", ignore_case = TRUE)) ~ "Fat",
      str_detect(label, regex("bone mass", ignore_case = TRUE)) ~ "Bone",
      str_detect(label, regex("Height",  ignore_case = TRUE)) ~ "",
      TRUE ~ NA_character_
    ),
    Visit = str_extract(label, "(TF|F)@?\\d+") %>%
      str_replace("@", ""),
    
    New_names = paste(Part, Type, Visit, sep = "_")
  )
Fat_names$New_names <- gsub("__", "_", Fat_names$New_names)

Fat_data <- dataalspac_G1[,colnames(dataalspac_G1) %in% c("cidB4535", Fat_names$var_name)]

Fat_data <- Fat_data %>%
  rename_with(
    ~ Fat_names$New_name[match(., Fat_names$var_name)],
    .cols = all_of(Fat_names$var_name)
  )
# 注意F24的身高的单位是mm
Fat_data$Height_F24 <- Fat_data$Height_F24*0.1
# 计算体脂比值
visits <- c("F9", "F11", "TF2", "TF3", "TF4", "F24")
parts  <- c("Trunk", "TB")
for (v in visits) {
  for (p in parts) {
    Fat_data[[paste0(p, "_PFat_", v)]] <-
      Fat_data[[paste0(p, "_Fat_", v)]] /
      (Fat_data[[paste0(p, "_Fat_", v)]] +
         Fat_data[[paste0(p, "_Lean_", v)]] + 
         Fat_data[[paste0(p, "_Bone_", v)]])
  }
}

for (v in visits) {
  for (p in c("TB")) {
    Fat_data[[paste0(p, "_Fat_free_", v)]] <-
         Fat_data[[paste0(p, "_Lean_", v)]] + 
         Fat_data[[paste0(p, "_Bone_", v)]]
  }
}

for (v in visits) {
  for (p in c("TB")) {
    Fat_data[[paste0(p, "_FatfreeFatRatio_", v)]] <-
      #log(
      (Fat_data[[paste0(p, "_Lean_", v)]] + 
      Fat_data[[paste0(p, "_Bone_", v)]])/
      Fat_data[[paste0(p, "_Fat_", v)]]
      #)
  }
}

visits2 <- c( "TF2", "TF3", "TF4", "F24")
parts2  <- c("Gynoid", "Android")
for (v in visits2) {
  for (p in parts2) {
    Fat_data[[paste0(p, "_PFat_", v)]] <-
      Fat_data[[paste0(p, "_Fat_", v)]] /
      (Fat_data[[paste0(p, "_Fat_", v)]] +
         Fat_data[[paste0(p, "_Lean_", v)]] + 
         Fat_data[[paste0(p, "_Bone_", v)]])
  }
}
# 计算体脂,瘦体重相关指数
for (v in visits) {
  Fat_data[[paste0("FMI_", v)]] <- 
    Fat_data[[paste0("TB_Fat_", v)]]/ 1000 /
    ((Fat_data[[paste0("Height_", v)]] / 100)^2 )
  
  Fat_data[[paste0("TBFFI_", v)]] <- 
    Fat_data[[paste0("TB_Fat_free_", v)]]/ 1000 /
    ((Fat_data[[paste0("Height_", v)]] / 100)^2 )
  
  Fat_data[[paste0("TBLI_", v)]] <- 
    Fat_data[[paste0("TB_Lean_", v)]]/ 1000 /
    ((Fat_data[[paste0("Height_", v)]] / 100)^2 )
  
}

# 计算A/G，percentage
for (v in visits2) {
  android <- Fat_data[[paste0("Android_PFat_", v)]]
  gynoid  <- Fat_data[[paste0("Gynoid_PFat_", v)]]
  
  Fat_data[[paste0("AG_ratio_", v)]] <-
    ifelse(gynoid > 0, android / gynoid, NA)
}

Fat_data_final <- Fat_data %>%
  select(cidB4535, matches("PFat|ratio|TB_Fat|FMI|TBFFI|TBLI|FatfreeFatRatio"))
colnames(Fat_data_final)
# 计算平均体脂和瘦体重+BMC
colnames(Fat_data)
Fat_data$TB_Fat_free_mean <- rowMeans(Fat_data[, c("TB_Fat_free_F9","TB_Fat_free_F11","TB_Fat_free_TF2","TB_Fat_free_TF3","TB_Fat_free_TF4","TB_Fat_free_F24")], na.rm = TRUE)
Fat_data$TB_Fat_mean <- rowMeans(Fat_data[, c("TB_Fat_F9","TB_Fat_F11","TB_Fat_TF2","TB_Fat_TF3","TB_Fat_TF4","TB_Fat_F24")], na.rm = TRUE)
####验证Trunk leg mass (g): F@24中的leg是不是笔误，应该为lean?####
# Vars <- var_table[var_table$label %in% c("Trunk leg mass (g): F@24",
#                                          "Trunk fat mass (g): F@24",
#                                          "Trunk bone mass (g): F@24"
# ), ]

Vars <- var_table[var_table$label %in% c("Trunk leg mass (g): F@24",
                                         "Trunk fat mass (g): F@24",
                                         "Trunk bone mass (g): F@24",
                                         "Legs bone mass (g): F@24",
                                         "Legs fat mass (g): F@24",
                                         "Legs leg mass (g): F@24",
                                         "Arms leg mass (g): F@24",
                                         "Standing height (mm): F@24",
                                         "Lean mass index (LMI) of trunk and legs: F@24",
                                         "Appendicular lean mass index: F@24"
), ]
a <- dataalspac_G1[,colnames(dataalspac_G1) %in% c("cidB4535", Vars$var_name)]
# 用附肢ASMI验证
a <- ASM_data[,c("cidB4535", "Height_F24", "Arms_Lean_F24", "Legs_Lean_F24", "ASMI_F24")]
a$ASM <- a$Arms_Lean_F24+a$Legs_Lean_F24
a$ASMIF24 <- (a$ASM/1000)/(a$Height_F24/1000)/(a$Height_F24/1000)
####长数据####
Fat_data_clean <- Fat_data_final %>%
  mutate(across(-cidB4535, zap_labels))

Fat_long <- Fat_data_clean %>%
  pivot_longer(
    cols = -cidB4535,
    names_to = c(".value", "Visit"),
    names_pattern = "(TB_PFat|Trunk_PFat|Android_PFat|Gynoid_PFat|AG_ratio|TB_Fat|FMI|TBFFI|TBLI|TB_FatfreeFatRatio)_([A-Z]+\\d+)"
  )
colnames(Fat_long)
Fat_long1 <- Fat_long[,c("cidB4535","Visit","Trunk_PFat","TB_PFat","TB_Fat","FMI","TBFFI","TBLI","TB_FatfreeFatRatio")]
Fat_long1 <- Fat_long1[complete.cases(Fat_long1),]

Fat_long2 <- Fat_long[,c("cidB4535","Visit","Gynoid_PFat","Android_PFat","AG_ratio","TB_Fat")]
Fat_long2 <- Fat_long2[complete.cases(Fat_long2),]
####*****蛋白质组*****####
protein_names <- var_table[
  grepl("NPX", var_table$label, ignore.case = TRUE) &
    grepl("F9", var_table$label, ignore.case = TRUE),
]

protein_F9 <- dataalspac_G1[,colnames(dataalspac_G1) %in% c("cidB4535", protein_names$var_name)]
protein_F9 <- protein_F9[complete.cases(protein_F9),]

protein_alspac <- protein_names %>%
  mutate(
    var_name = var_name %>%
      str_remove("_F9$")
  )

writexl::write_xlsx(protein_alspac, "protein_alspac.xlsx")
###*****混杂定义*****#####
# Cov_lmer_all_fat <- c("Age","Sex","TB_Fat_free","Birthweight", "Mother_age", "Energy_mean", "Gestation_group")
# Cov_lmer_all_lean <- c("Age","Sex","TB_Fat","Birthweight", "Mother_age", "Energy_mean", "Gestation_group")
# 
# Cov_glm_all_fat <- c("Age_F7","Sex","TB_Fat_free_mean","Birthweight", "Mother_age", "Energy_mean", "Gestation_group")
# Cov_glm_all_lean <- c("Age_F7","Sex","TB_Fat_mean","Birthweight", "Mother_age", "Energy_mean", "Gestation_group")

Cov_lmer_all_fat <- c("Age","TB_Fat_free","Birthweight", "Mother_age", "Energy_mean", "Gestation_group")
Cov_lmer_all_lean <- c("Age","TB_Fat","Birthweight", "Mother_age", "Energy_mean", "Gestation_group")

Cov_lmer_all_inter_fat1 <- c("Age_F7","TB_Fat_free","Birthweight", "Mother_age", "Energy_mean", "Gestation_group")
Cov_lmer_all_inter_lean1 <- c("Age_F7","TB_Fat","Birthweight", "Mother_age", "Energy_mean", "Gestation_group")

Cov_lmer_all_inter_fat2 <- c("Age_TF3","TB_Fat_free","Birthweight", "Mother_age", "Energy_mean", "Gestation_group")
Cov_lmer_all_inter_lean2 <- c("Age_TF3","TB_Fat","Birthweight", "Mother_age", "Energy_mean", "Gestation_group")

Cov_glm_all_fat <- c("Age_F7","TB_Lean","Birthweight", "Mother_age", "Energy_mean", "Gestation_group")
Cov_glm_all_lean <- c("Age_F7","TB_Fat","Birthweight", "Mother_age", "Energy_mean", "Gestation_group")
####*****lmer:F7脂肪酸&DXA*****####
####数据合并+前处理####
data_list <- list(Age_long, BMD_long, ASM_long, Fat_long1)
data1_long <- data_list %>% purrr::reduce(dplyr::inner_join, by = c("cidB4535", "Visit")) %>%
  dplyr::filter(stats::complete.cases(.))

data_list <- list(Cov_all, FA_F7_final, data1_long)
data1 <- data_list %>% purrr::reduce(dplyr::inner_join, by = "cidB4535") %>%
  dplyr::filter(stats::complete.cases(.))
data1$TB_Fat_free <- data1$TB_BMC + data1$TB_Lean
# 注意用left_join
data1 <- left_join(data1, select(Fat_long2,-"TB_Fat"), by = c("cidB4535", "Visit"))
data1$Visit <- factor(
  data1$Visit,
  levels = c("F9", "F11", "TF2","TF3", "TF4", "F24")
)
#********Z分数转换
#data1_FAz <- scale_columns(data1, setdiff(colnames(FA_F7_final),c("cidB4535")))
#data1_final <- scale_columns_group(data1_FAz, setdiff(c(colnames(BMD_long),colnames(ASM_long),colnames(Fat_long1),colnames(Fat_long2)),c("cidB4535", "Visit")), "Sex")
data1_final_inter <- scale_columns(data1, c(setdiff(c(colnames(BMD_long),colnames(ASM_long),colnames(Fat_long1),colnames(Fat_long2)),c("cidB4535", "Visit")),setdiff(colnames(FA_F7_final),c("cidB4535")) ))
#********根据性别z分数转换
data1_FAz <- scale_columns_group(data1, setdiff(colnames(FA_F7_final),c("cidB4535")), "Sex")
data1_final <- scale_columns_group(data1_FAz, setdiff(c(colnames(BMD_long),colnames(ASM_long),colnames(Fat_long1),colnames(Fat_long2)),c("cidB4535", "Visit")), "Sex")

a <- unique(data1_final$cidB4535)

data1_final_female <- data1_final[data1_final$Sex == "2",]
data1_final_male <- data1_final[data1_final$Sex == "1",]
table(data1_final_female$Visit)
####lmer####
colnames(data1_final)
X <- paste0(setdiff(colnames(FA_F7_final),c("cidB4535")),"_z")
Y_fat <- c("Trunk_PFat_z","TB_PFat_z","Gynoid_PFat_z","Android_PFat_z","AG_ratio_z","FMI_z")
Y_lean1 <- c("TB_BMD_z","TBLH_BMD_z","Spine_BMD_z","Pelvis_BMD_z","ASM_z","ASMI_z","TBFFI_z","TBLI_z")#,"ASM_weight_ratio_z"
Y_lean2 <- c("TB_FatfreeFatRatio_z")#,"ASM_weight_ratio_z"

lmer_results1_fat_all_female <- process_lmer(X, Y_fat, data1_final_female, Cov_lmer_all_fat, 0)
lmer_results1_fat_all_male <- process_lmer(X, Y_fat, data1_final_male, Cov_lmer_all_fat, 1)

lmer_results1_lean_all_female <- rbind(process_lmer(X, Y_lean1, data1_final_female, Cov_lmer_all_lean, 0),
                                       process_lmer(X, Y_lean2, data1_final_female, setdiff(Cov_lmer_all_lean,"TB_Fat"), 0)
                                       )

lmer_results1_lean_all_male <- rbind(process_lmer(X, Y_lean1, data1_final_male, Cov_lmer_all_lean, 1),
                                     process_lmer(X, Y_lean2, data1_final_male, setdiff(Cov_lmer_all_lean,"TB_Fat"), 1)
                                     )

lmer_results1 <- rbind(lmer_results1_fat_all_female, lmer_results1_fat_all_male, lmer_results1_lean_all_female, lmer_results1_lean_all_male)
lmer_results1_sig <- lmer_results1[lmer_results1$P_value < 0.05,]
a <- rbind(lmer_results1_lean_all_female, lmer_results1_lean_all_male)
a1 <- a[a$P_value < 0.05,]
####可视化####
lmer_results1_plotdata <- recode_AUC_outcome_enhanced(lmer_results1, "Outcome")
lmer_results1_plotdata <- recode_fatty(lmer_results1_plotdata, "Predictor")
lmer_results1_plotdata$Model <- "LMM_FAF7"

p1 <- plot_lmm_gender_forest(
  data = lmer_results1_plotdata,
  model = "LMM_FAF7",
  gender_order = c("Female", "Male"),
  gender_labels = c("Female", "Male"),
  gender_colors = c("#D55E00","#0072B2"), # 高级质感：玫瑰玫红 与 皇家深蓝（学术界标准男女对比色）
  gender_shapes = c(22, 24),               # 22-方形 (Female), 24-正三角 (Male)
  ncol = 5,                                # 您的因变量较多，分成 4 列在 16 英寸宽的画布下刚好平铺
  x_title = "Estimate (95% CI)",
  title = "ALSPAC (G1): FA (F7) & DXA (F9, F11, TF2, TF3, TF4, F24)"
)

# ggsave(
#   filename = "Figure 2-ALSPAC_G1_LMM_FAF7.pdf",
#   plot = p1,
#   width = 16,
#   height = 31,
#   units = "in",
#   bg = "white",
#   limitsize = FALSE
# )

ggsave(
  filename = "Figure 2-ALSPAC_G1_LMM_FAF7.png",
  plot = p1,
  width = 16,
  height = 31,
  units = "in",
  dpi = 600,
  bg = "white",
  limitsize = FALSE
)
####可视化-火山图####
lmer_results1_plotdata <- recode_AUC_outcome_enhanced(lmer_results1, "Outcome")
lmer_results1_plotdata <- recode_fatty(lmer_results1_plotdata, "Predictor")
lmer_results1_plotdata$Model <- "LMM_FAF7"

plot_FA_bubble_heatmap_gender <- function(
    data,
    title = NULL,
    colors = c("#5B8FA8", "#F1F5F9", "#D99A88"),
    p_cutoff = 0.05,
    show_title = TRUE,
    show_legend = TRUE,
    predictor_angle = 45,
    predictor_text_size = 9,
    outcome_text_size = 11,
    point_size_range = c(1.5, 6),
    p_size_cap = 6,
    beta_limit = NULL,
    gender_ncol = 1,
    gender_order = c("Female", "Male"),
    outcome_order = NULL,
    predictor_order = NULL,
    show_significant_border = TRUE,
    show_significance_star = TRUE,
    star_size = 2.2,
    star_color = "#111827",
    star_stroke = 0.6,
    panel_spacing = 1.2
) {
  
  library(ggplot2)
  library(dplyr)
  library(grid)
  library(scales)
  
  required_columns <- c(
    "Predictor",
    "Outcome",
    "Gender",
    "Estimate",
    "P_value"
  )
  
  if (!all(required_columns %in% colnames(data))) {
    stop(
      "数据中必须包含 Predictor、Outcome、Gender、Estimate 和 P_value。"
    )
  }
  
  if (is.factor(data$Predictor)) {
    
    original_predictor_levels <- levels(
      data$Predictor
    )
    
  } else {
    
    original_predictor_levels <- unique(
      as.character(data$Predictor)
    )
  }
  
  if (is.factor(data$Outcome)) {
    
    original_outcome_levels <- levels(
      data$Outcome
    )
    
  } else {
    
    original_outcome_levels <- unique(
      as.character(data$Outcome)
    )
  }
  
  plot_data <- data %>%
    mutate(
      
      Gender = factor(
        Gender,
        levels = gender_order
      ),
      
      Estimate = as.numeric(
        Estimate
      ),
      
      P_value = as.numeric(
        P_value
      ),
      
      P_value_plot = case_when(
        is.na(P_value) ~ NA_real_,
        P_value <= 0 ~ .Machine$double.xmin,
        P_value > 1 ~ 1,
        TRUE ~ P_value
      ),
      
      neg_log10_p = -log10(
        P_value_plot
      ),
      
      neg_log10_p_size = pmin(
        neg_log10_p,
        p_size_cap
      ),
      
      Significant = case_when(
        is.na(P_value) ~ FALSE,
        P_value < p_cutoff ~ TRUE,
        TRUE ~ FALSE
      ),
      
      Outcome = as.character(
        Outcome
      ),
      
      Predictor = as.character(
        Predictor
      )
    ) %>%
    filter(
      !is.na(Gender),
      !is.na(Estimate),
      !is.na(P_value),
      !is.na(Predictor),
      !is.na(Outcome)
    )
  
  if (is.null(predictor_order)) {
    predictor_order <- original_predictor_levels
  }
  
  if (is.null(outcome_order)) {
    outcome_order <- original_outcome_levels
  }
  
  predictor_order <- predictor_order[
    predictor_order %in%
      unique(plot_data$Predictor)
  ]
  
  outcome_order <- outcome_order[
    outcome_order %in%
      unique(plot_data$Outcome)
  ]
  
  plot_data <- plot_data %>%
    mutate(
      
      Predictor = factor(
        Predictor,
        levels = predictor_order,
        ordered = TRUE
      ),
      
      Outcome = factor(
        Outcome,
        levels = rev(outcome_order),
        ordered = TRUE
      )
    )
  
  if (is.null(beta_limit)) {
    
    beta_limit <- max(
      abs(plot_data$Estimate),
      na.rm = TRUE
    )
    
    beta_limit <- ceiling(
      beta_limit * 100
    ) / 100
  }
  
  if (
    !is.finite(beta_limit) ||
    beta_limit <= 0
  ) {
    beta_limit <- 1
  }
  
  size_breaks <- c(
    1,
    2,
    3,
    4,
    5,
    6,
    8,
    10
  )
  
  size_breaks <- size_breaks[
    size_breaks <= p_size_cap
  ]
  
  if (length(size_breaks) == 0) {
    size_breaks <- p_size_cap
  }
  
  p <- ggplot(
    plot_data,
    aes(
      x = Predictor,
      y = Outcome
    )
  )
  
  if (show_significant_border) {
    
    p <- p +
      
      geom_point(
        data = plot_data %>%
          filter(!Significant),
        
        aes(
          size = neg_log10_p_size,
          fill = Estimate
        ),
        
        shape = 21,
        color = "#CBD5E1",
        stroke = 0.25,
        alpha = 0.70
      ) +
      
      geom_point(
        data = plot_data %>%
          filter(Significant),
        
        aes(
          size = neg_log10_p_size,
          fill = Estimate
        ),
        
        shape = 21,
        color = "#1F2937",
        stroke = 0.65,
        alpha = 1
      )
    
  } else {
    
    p <- p +
      
      geom_point(
        aes(
          size = neg_log10_p_size,
          fill = Estimate
        ),
        
        shape = 21,
        color = NA,
        alpha = 0.90
      )
  }
  
  if (show_significance_star) {
    
    star_data <- plot_data %>%
      filter(
        Significant
      )
    
    p <- p +
      
      geom_point(
        data = star_data,
        
        mapping = aes(
          x = Predictor,
          y = Outcome
        ),
        
        inherit.aes = FALSE,
        
        shape = 8,
        
        size = star_size,
        
        color = star_color,
        
        stroke = star_stroke,
        
        show.legend = FALSE
      )
  }
  
  p <- p +
    
    facet_wrap(
      ~ Gender,
      ncol = gender_ncol,
      scales = "fixed"
    ) +
    
    scale_x_discrete(
      drop = FALSE
    ) +
    
    scale_y_discrete(
      drop = FALSE
    ) +
    
    scale_fill_gradient2(
      
      low = colors[1],
      
      mid = colors[2],
      
      high = colors[3],
      
      midpoint = 0,
      
      limits = c(
        -beta_limit,
        beta_limit
      ),
      
      oob = scales::squish,
      
      name = expression(beta)
    ) +
    
    scale_size_continuous(
      
      range = point_size_range,
      
      breaks = size_breaks,
      
      labels = size_breaks,
      
      name = expression(
        -log[10](italic(P))
      )
    ) +
    
    labs(
      
      x = NULL,
      
      y = NULL,
      
      title = if (show_title) {
        title
      } else {
        NULL
      }
    ) +
    
    guides(
      
      fill = guide_colorbar(
        
        title.position = "top",
        
        title.hjust = 0.5,
        
        barwidth = unit(
          5.5,
          "cm"
        ),
        
        barheight = unit(
          0.35,
          "cm"
        ),
        
        order = 1
      ),
      
      size = guide_legend(
        
        title.position = "top",
        
        title.hjust = 0.5,
        
        order = 2,
        
        override.aes = list(
          fill = "#CBD5E1",
          color = "#64748B",
          alpha = 1
        )
      )
    ) +
    
    theme_classic(
      base_size = 13
    ) +
    
    theme(
      
      panel.grid.major.x = element_line(
        color = "#E8EEF4",
        linewidth = 0.45
      ),
      
      panel.grid.major.y = element_line(
        color = "#E8EEF4",
        linewidth = 0.45
      ),
      
      panel.grid.minor = element_blank(),
      
      axis.line = element_blank(),
      
      axis.ticks = element_blank(),
      
      axis.text.x = element_text(
        
        size = predictor_text_size,
        
        color = "#334155",
        
        angle = predictor_angle,
        
        hjust = ifelse(
          predictor_angle == 0,
          0.5,
          1
        ),
        
        vjust = ifelse(
          predictor_angle == 0,
          0.5,
          1
        )
      ),
      
      axis.text.y = element_text(
        size = outcome_text_size,
        color = "#334155"
      ),
      
      strip.background = element_rect(
        fill = "#F8FAFC",
        color = "#CBD5E1",
        linewidth = 0.6
      ),
      
      strip.text = element_text(
        face = "bold",
        size = 13,
        color = "#0F172A",
        margin = margin(
          t = 7,
          b = 7
        )
      ),
      
      panel.spacing = unit(
        panel_spacing,
        "lines"
      ),
      
      plot.title = element_text(
        face = "bold",
        size = 18,
        color = "#0F172A",
        margin = margin(
          b = 12
        )
      ),
      
      legend.position = if (show_legend) {
        "top"
      } else {
        "none"
      },
      
      legend.box = "horizontal",
      
      legend.box.just = "left",
      
      legend.title = element_text(
        size = 11,
        face = "bold",
        color = "#0F172A"
      ),
      
      legend.text = element_text(
        size = 10,
        color = "#475569"
      ),
      
      plot.margin = margin(
        10,
        15,
        10,
        10
      )
    )
  
  return(p)
}

p_gender_bubble <- plot_FA_bubble_heatmap_gender(
  
  data = lmer_results1_plotdata,
  
  title = "ALSPAC (G1): FA (F7) & DXA (F9, F11, TF2, TF3, TF4, F24)",
  
  colors = c(
    "#6F94A6",
    "#F8FAFC",
    "#D4A99A"
  ),
  
  p_cutoff = 0.05,
  
  predictor_angle = 45,
  
  predictor_text_size = 9,
  
  outcome_text_size = 11,
  
  point_size_range = c(
    1.5,
    6
  ),
  
  p_size_cap = 6,
  
  gender_ncol = 1,
  
  show_significant_border = TRUE,
  
  show_significance_star = TRUE,
  
  star_size = 2.2,
  
  star_color = "grey40",
  
  star_stroke = 0.6
)

ggsave(
  filename = "Figure 2-ALSPAC_G1_LMM_FAF7_bubble.pdf",
  plot = p_gender_bubble,
  width = 16,
  height = 12,
  units = "in",
  bg = "white",
  limitsize = FALSE
)
####验证lmer####
x <-"c183n3pc_F7_z"
y  <- "TBLH_BMD_z"

formula_text <- paste(
  y, "~",
  x, "+",
  paste(Cov_lmer_all_lean, collapse = " + "),
  "+ (1|cidB4535)"
)
formula_full <- as.formula(formula_text)

model <- lmer(formula_full,data = data1_final_female)
summary(model)
####lmer*时间交互效应####
X <- paste0(setdiff(colnames(FA_F7_final),c("cidB4535")),"_z")
Y_fat <- c("Trunk_PFat_z","TB_PFat_z","Gynoid_PFat_z","Android_PFat_z","AG_ratio_z","FMI_z")
Y_lean1 <- c("TB_BMD_z","TBLH_BMD_z","Spine_BMD_z","Pelvis_BMD_z","ASM_z","ASMI_z","TBFFI_z","TBLI_z")#,"ASM_weight_ratio_z"
Y_lean2 <- c("TB_FatfreeFatRatio_z")#,"ASM_weight_ratio_z"

lmer_results1_fat_all_inter_female <- process_lmer_inter(X, Y_fat, data1_final_female, Cov_lmer_all_inter_fat1, 0, "Visit", TRUE, "cidB4535")
lmer_results1_fat_all_inter_male <- process_lmer_inter(X, Y_fat, data1_final_male, Cov_lmer_all_inter_fat1, 1, "Visit", TRUE, "cidB4535")

lmer_results1_lean_all_inter_female <- rbind(process_lmer_inter(X, Y_lean1, data1_final_female, Cov_lmer_all_inter_lean1, 0, "Visit", TRUE, "cidB4535"),
                                             process_lmer_inter(X, Y_lean2, data1_final_female, setdiff(Cov_lmer_all_inter_lean1,"TB_Fat"), 0, "Visit", TRUE, "cidB4535")
                                             )

lmer_results1_lean_all_inter_male <- rbind(process_lmer_inter(X, Y_lean1, data1_final_male, Cov_lmer_all_inter_lean1, 1, "Visit", TRUE, "cidB4535"),
                                           process_lmer_inter(X, Y_lean2, data1_final_male, setdiff(Cov_lmer_all_inter_lean1,"TB_Fat"), 1, "Visit", TRUE, "cidB4535")
                                           )

lmer_results1_inter_output <- rbind(lmer_results1_fat_all_inter_female, lmer_results1_fat_all_inter_male,
                                    lmer_results1_lean_all_inter_female, lmer_results1_lean_all_inter_male
                                    )

lmer_results1_inter_output <- lmer_results1_inter_output[lmer_results1_inter_output$Term_Type == "Interaction",c("Outcome", "Term_Label", "Estimate", "Std. Error", "P_value","Significance", "Gender")]

lmer_results1_inter_output <- recode_AUC_outcome_enhanced(lmer_results1_inter_output, "Outcome")
lmer_results1_inter_output <- recode_fatty(lmer_results1_inter_output, "Term_Label")
lmer_results1_inter_output_sig <- lmer_results1_inter_output[lmer_results1_inter_output$P_value < 0.05,]
####lmer*性别交互效应####
X <- paste0(setdiff(colnames(FA_F7_final),c("cidB4535")),"_z")
Y_fat <- c("Trunk_PFat_z","TB_PFat_z","Gynoid_PFat_z","Android_PFat_z","AG_ratio_z","FMI_z")
Y_lean1 <- c("TB_BMD_z","TBLH_BMD_z","Spine_BMD_z","Pelvis_BMD_z","ASM_z","ASMI_z","TBFFI_z","TBLI_z")#,"ASM_weight_ratio_z"
Y_lean2 <- c("TB_FatfreeFatRatio_z")#,"ASM_weight_ratio_z"

lmer_results1_fat_all_inter_sex <- process_lmer_inter(X, Y_fat, data1_final_inter, Cov_lmer_all_fat, 2, "Sex", TRUE, "cidB4535")
lmer_results1_lean_all_inter_sex <- rbind(process_lmer_inter(X, Y_lean1, data1_final_inter, Cov_lmer_all_lean, 2, "Sex", TRUE, "cidB4535"),
                                          process_lmer_inter(X, Y_lean2, data1_final_inter, setdiff(Cov_lmer_all_lean, "TB_Fat"), 2, "Sex", TRUE, "cidB4535")
                                          )

lmer_results1_interSex_output <- rbind(lmer_results1_fat_all_inter_sex[lmer_results1_fat_all_inter_sex$Term_Type == "Interaction",], lmer_results1_lean_all_inter_sex[lmer_results1_lean_all_inter_sex$Term_Type == "Interaction",])

lmer_results1_interSex_output <- recode_fatty(lmer_results1_interSex_output, "Term_Label")
lmer_results1_interSex_output <- recode_AUC_outcome_enhanced(lmer_results1_interSex_output, "Outcome")

levels(lmer_results1_interSex_output$Term_Label) <- 
  gsub(
    pattern = "Sex [2]",
    replacement = "Sex (Male vs. Female)",
    x = levels(lmer_results1_interSex_output$Term_Label),
    fixed = TRUE
  )

lmer_results1_interSex_output <- lmer_results1_interSex_output[,c("Outcome", "Term_Label", "Estimate", "Std. Error", "P_value", "Significance")]

writexl::write_xlsx(lmer_results1_interSex_output, "lmer_results1_interSex_output_G1.xlsx")

####*****中介效应*****####
data_list <- list(Age_long, BMD_long, ASM_long, Fat_long1)
DXA_long <- data_list %>% purrr::reduce(dplyr::inner_join, by = c("cidB4535", "Visit")) %>%
  dplyr::filter(stats::complete.cases(.))

HeightWeight_F7 <- HeightWeight_long[HeightWeight_long$Visit == "F7",c("cidB4535","BMI")] 

data_list <- list(Cov_all, HeightWeight_F7, FA_F7_final, DXA_long[DXA_long$Visit == "F11",], protein_F9)
data_med_v1 <- data_list %>% purrr::reduce(dplyr::inner_join, by = "cidB4535") %>%
  dplyr::filter(stats::complete.cases(.))
# 注意用left_join
#data_med_v1 <- left_join(data_med_v1, dplyr::select(Fat_long2[Fat_long2$Visit == "TF2",],-"TB_Fat"), by = c("cidB4535", "Visit"))

Protein_var <- setdiff(colnames(protein_F9),c("cidB4535"))

var <- c(setdiff(colnames(FA_F7_final),c("cidB4535")), setdiff(colnames(DXA_long),c("cidB4535","Visit","Age")), Protein_var) #, "Gynoid_PFat","Android_PFat","AG_ratio"
#setdiff(colnames(Fat_long2),c("cidB4535","Visit","TB_Fat")),
data_analyse_med_all <- scale_columns_group(data_med_v1, var, "Sex")
data_analyse_med_female <- scale_columns(data_med_v1[data_med_v1$Sex == 2,], var)
data_analyse_med_male <- scale_columns(data_med_v1[data_med_v1$Sex == 1,], var)
####脂肪酸&体成分####
X <- paste0(setdiff(colnames(FA_F7_final),c("cidB4535")),"_z")
Y_fat <- c("Trunk_PFat_z","TB_PFat_z","FMI_z") #,"Gynoid_PFat_z","Android_PFat_z","AG_ratio_z"
Y_lean1 <- c("TB_BMD_z","TBLH_BMD_z","Spine_BMD_z","Pelvis_BMD_z","ASM_z","ASMI_z","TBFFI_z","TBLI_z")#,"ASM_weight_ratio_z"
Y_lean2 <- c("TB_FatfreeFatRatio_z")#,"ASM_weight_ratio_z"

FA_fat_results_female <- process_glm(X, Y_fat, data_analyse_med_female, covariates = Cov_glm_all_fat, 0)
FA_lean_results_female1 <- process_glm(X, Y_lean1, data_analyse_med_female, covariates = Cov_glm_all_lean, 0)
FA_lean_results_female2 <- process_glm(X, Y_lean2, data_analyse_med_female, covariates = setdiff(Cov_glm_all_fat, "TB_Lean"), 0)

FA_fat_results_male <- process_glm(X, Y_fat, data_analyse_med_male, covariates = Cov_glm_all_fat, 1)
FA_lean_results_male1 <- process_glm(X, Y_lean1, data_analyse_med_male, covariates = Cov_glm_all_lean, 1)
FA_lean_results_male2 <- process_glm(X, Y_lean2, data_analyse_med_male, covariates = setdiff(Cov_glm_all_fat, "TB_Lean"), 1)

FA_DXA_results <- rbind(FA_fat_results_female, FA_lean_results_female1, FA_lean_results_female2, FA_fat_results_male, FA_lean_results_male1, FA_lean_results_male2)
FA_DXA_results_sig <- FA_DXA_results[FA_DXA_results$P_value < 0.05,]

FA_DXA_overlap <- FA_DXA_results_sig %>%
  inner_join(
    lmer_results1_sig,
    by = c(
      "Gender",
      "Predictor",
      "Outcome"
    ),
    suffix = c("_FA_DXA", "_lmer")
  )

FA_DXA_overlap_sig <- FA_DXA_overlap[,c("Predictor", "Outcome", "Gender")]
head(FA_DXA_overlap_sig)
#writexl::write_xlsx(FA_DXA_overlap_sig, "FA_DXA_overlap_sig.xlsx")
FA_DXA_overlap_sig_highlight <- recode_AUC_outcome_enhanced(FA_DXA_overlap_sig, "Outcome")
FA_DXA_overlap_sig_highlight <- recode_fatty(FA_DXA_overlap_sig_highlight, "Predictor")
####可视化####
FA_DXA_results_plotdata <- recode_AUC_outcome_enhanced(FA_DXA_results, "Outcome")
FA_DXA_results_plotdata <- recode_fatty(FA_DXA_results_plotdata, "Predictor")
FA_DXA_results_plotdata$Model <- "F7F11"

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
  data = FA_DXA_results_plotdata,
  model = "F7F11",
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
  
  ncol = 6,
  x_title = "Estimate (95% CI)",
  title = "ALSPAC (G1): FA (F7) & DXA (F11)"
)

ggsave(
  filename = "Figure 2_sup1.pdf",
  plot = p1,
  width = 20,
  height = 24,
  units = "in",
  bg = "white",
  limitsize = FALSE
)

ggsave(
  filename = "Figure 2_sup1.png",
  plot = p1,
  width = 21,
  height = 24,
  units = "in",
  dpi = 500,
  bg = "white"
)
####脂肪酸&蛋白质####
X <- paste0(setdiff(colnames(FA_F7_final),c("cidB4535")),"_z")
Y <- paste0(Protein_var, "_z")

FA_protein_results_female <- process_glm(X, Y, data_analyse_med_female, covariates = c(setdiff(Cov_glm_all_fat, "TB_Lean"),"BMI"), 0)
FA_protein_results_female <- FA_protein_results_female %>%
  group_by(Predictor) %>%
  mutate(
    P_FDR = p.adjust(
      P_value,
      method = "fdr"
    )
  ) %>%
  ungroup()

FA_protein_results_male <- process_glm(X, Y, data_analyse_med_male, covariates = c(setdiff(Cov_glm_all_fat, "TB_Lean"),"BMI"), 1)
FA_protein_results_male <- FA_protein_results_male %>%
  group_by(Predictor) %>%
  mutate(
    P_FDR = p.adjust(
      P_value,
      method = "fdr"
    )
  ) %>%
  ungroup()

FA_protein_results <- rbind(FA_protein_results_female, FA_protein_results_male)
FA_protein_results_sig <- FA_protein_results[FA_protein_results$P_FDR < 0.05,]
head(FA_protein_results_sig)
writexl::write_xlsx(FA_protein_results_sig, "FA_protein_results_sig.xlsx")
head(FA_protein_results_sig)
#***********导出
FA_protein_results_output <- recode_fatty(FA_protein_results, "Predictor")
FA_protein_results_output <- FA_protein_results_output %>%
  mutate(
    Outcome = Outcome %>%
      str_remove("_F9_z$")
  )
FA_protein_results_output$Significance <- ifelse(
  FA_protein_results_output$P_FDR < 0.05,
  "Significant",
  "Not Significant"
)
colnames(FA_protein_results_output) <- recode(colnames(FA_protein_results_output), "Gender" = "Sex")
FA_protein_results_output <- FA_protein_results_output[,c("Outcome","Predictor","Estimate","Std. Error","P_value","P_FDR","Significance","Sex")]

####可视化####
plot_FA_protein_forest <- function(
    data,
    female_color = "#B85C7A",
    male_color = "#3E78A8",
    gender_gap = 0.22,
    digits = 3,
    output_file = NULL,
    width = 12,
    height = NULL,
    dpi = 600
) {
  
  library(dplyr)
  library(ggplot2)
  library(patchwork)
  
  required_vars <- c(
    "Outcome",
    "Predictor",
    "Estimate",
    "CI_low",
    "CI_high",
    "Gender"
  )
  
  missing_vars <- setdiff(
    required_vars,
    names(data)
  )
  
  if (length(missing_vars) > 0) {
    stop(
      paste0(
        "数据缺少以下变量：",
        paste(missing_vars, collapse = ", ")
      )
    )
  }
  
  dat <- data %>%
    mutate(
      .original_order = row_number(),
      Fatty_acid = as.character(Predictor),
      Protein_label = as.character(Outcome),
      Gender = as.character(Gender)
    )
  
  if (is.factor(data$Predictor)) {
    
    fa_levels <- levels(data$Predictor)
    
    fa_levels <- fa_levels[
      fa_levels %in% unique(dat$Fatty_acid)
    ]
    
  } else {
    
    fa_levels <- unique(
      dat$Fatty_acid
    )
  }
  
  dat <- dat %>%
    mutate(
      Fatty_acid = factor(
        Fatty_acid,
        levels = fa_levels
      )
    )
  
  pair_order <- dat %>%
    group_by(
      Fatty_acid,
      Protein_label
    ) %>%
    summarise(
      first_order = min(
        .original_order
      ),
      .groups = "drop"
    ) %>%
    mutate(
      FA_order = match(
        as.character(Fatty_acid),
        fa_levels
      )
    ) %>%
    arrange(
      FA_order,
      first_order
    ) %>%
    mutate(
      row_id = rev(
        seq_len(n())
      )
    )
  
  gender_info <- dat %>%
    group_by(
      Fatty_acid,
      Protein_label
    ) %>%
    summarise(
      n_gender = n_distinct(
        Gender
      ),
      .groups = "drop"
    )
  
  dat <- dat %>%
    left_join(
      pair_order %>%
        dplyr::select(
          Fatty_acid,
          Protein_label,
          row_id
        ),
      by = c(
        "Fatty_acid",
        "Protein_label"
      )
    ) %>%
    left_join(
      gender_info,
      by = c(
        "Fatty_acid",
        "Protein_label"
      )
    ) %>%
    mutate(
      
      gender_offset = case_when(
        
        n_gender == 1 ~ 0,
        
        Gender == "Female" ~ gender_gap,
        
        Gender == "Male" ~ -gender_gap,
        
        TRUE ~ 0
      ),
      
      y_plot = row_id +
        gender_offset,
      
      effect_label = paste0(
        formatC(
          Estimate,
          format = "f",
          digits = digits
        ),
        " (",
        formatC(
          CI_low,
          format = "f",
          digits = digits
        ),
        ", ",
        formatC(
          CI_high,
          format = "f",
          digits = digits
        ),
        ")"
      )
    )
  
  fa_position <- pair_order %>%
    group_by(
      Fatty_acid
    ) %>%
    summarise(
      y = max(
        row_id
      ),
      .groups = "drop"
    )
  
  fa_range <- pair_order %>%
    group_by(
      Fatty_acid
    ) %>%
    summarise(
      ymin = min(
        row_id
      ),
      ymax = max(
        row_id
      ),
      .groups = "drop"
    ) %>%
    arrange(
      desc(ymax)
    )
  
  if (nrow(fa_range) > 1) {
    
    separator_df <- fa_range[
      seq_len(
        nrow(fa_range) - 1
      ),
      ,
      drop = FALSE
    ] %>%
      mutate(
        separator_y = ymin - 0.5
      )
    
  } else {
    
    separator_df <- data.frame(
      separator_y = numeric(0)
    )
  }
  
  row_background <- pair_order %>%
    arrange(
      desc(row_id)
    ) %>%
    mutate(
      shade = seq_len(n()) %% 2 == 0,
      ymin = row_id - 0.5,
      ymax = row_id + 0.5
    )
  
  x_min <- min(
    c(
      dat$CI_low,
      dat$Estimate,
      0
    ),
    na.rm = TRUE
  )
  
  x_max <- max(
    c(
      dat$CI_high,
      dat$Estimate,
      0
    ),
    na.rm = TRUE
  )
  
  x_range <- x_max - x_min
  
  if (
    !is.finite(x_range) ||
    x_range == 0
  ) {
    x_range <- 1
  }
  
  x_min_plot <- x_min -
    0.08 * x_range
  
  x_max_plot <- x_max +
    0.08 * x_range
  
  n_rows <- nrow(
    pair_order
  )
  
  y_limits <- c(
    0.5,
    n_rows + 0.5
  )
  
  background_layer <- function() {
    
    geom_rect(
      data = row_background %>%
        filter(shade),
      
      aes(
        xmin = -Inf,
        xmax = Inf,
        ymin = ymin,
        ymax = ymax
      ),
      
      inherit.aes = FALSE,
      fill = "#F5F5F5",
      color = NA
    )
  }
  
  separator_layer <- function() {
    
    geom_hline(
      data = separator_df,
      
      aes(
        yintercept = separator_y
      ),
      
      inherit.aes = FALSE,
      color = "grey76",
      linewidth = 0.45
    )
  }
  
  theme_text_panel <- theme_void() +
    theme(
      
      plot.title = element_text(
        size = 12.5,
        face = "bold",
        hjust = 0
      ),
      
      plot.margin = margin(
        5,
        4,
        5,
        4
      )
    )
  
  p_fa <- ggplot() +
    
    background_layer() +
    
    separator_layer() +
    
    geom_text(
      data = fa_position,
      
      aes(
        x = 0,
        y = y,
        label = Fatty_acid
      ),
      
      hjust = 0,
      vjust = 0.5,
      size = 3.9,
      fontface = "bold"
    ) +
    
    scale_x_continuous(
      limits = c(
        0,
        1
      ),
      expand = c(
        0,
        0
      )
    ) +
    
    scale_y_continuous(
      limits = y_limits,
      expand = c(
        0,
        0
      )
    ) +
    
    labs(
      title = "Fatty acid"
    ) +
    
    theme_text_panel
  
  p_protein <- ggplot() +
    
    background_layer() +
    
    separator_layer() +
    
    geom_text(
      data = pair_order,
      
      aes(
        x = 0,
        y = row_id,
        label = Protein_label
      ),
      
      hjust = 0,
      size = 3.7,
      color = "grey15"
    ) +
    
    scale_x_continuous(
      limits = c(
        0,
        1
      ),
      expand = c(
        0,
        0
      )
    ) +
    
    scale_y_continuous(
      limits = y_limits,
      expand = c(
        0,
        0
      )
    ) +
    
    labs(
      title = "Protein"
    ) +
    
    theme_text_panel
  
  p_forest <- ggplot() +
    
    background_layer() +
    
    separator_layer() +
    
    geom_vline(
      xintercept = 0,
      linetype = "dashed",
      linewidth = 0.55,
      color = "grey45"
    ) +
    
    geom_segment(
      data = dat,
      
      aes(
        x = CI_low,
        xend = CI_high,
        y = y_plot,
        yend = y_plot,
        color = Gender
      ),
      
      linewidth = 0.8,
      lineend = "round"
    ) +
    
    geom_segment(
      data = dat,
      
      aes(
        x = CI_low,
        xend = CI_low,
        y = y_plot - 0.055,
        yend = y_plot + 0.055,
        color = Gender
      ),
      
      linewidth = 0.65
    ) +
    
    geom_segment(
      data = dat,
      
      aes(
        x = CI_high,
        xend = CI_high,
        y = y_plot - 0.055,
        yend = y_plot + 0.055,
        color = Gender
      ),
      
      linewidth = 0.65
    ) +
    
    geom_point(
      data = dat,
      
      aes(
        x = Estimate,
        y = y_plot,
        color = Gender
      ),
      
      size = 2.7
    ) +
    
    scale_color_manual(
      values = c(
        "Female" = female_color,
        "Male" = male_color
      ),
      drop = FALSE,
      name = NULL
    ) +
    
    scale_x_continuous(
      limits = c(
        x_min_plot,
        x_max_plot
      ),
      expand = c(
        0,
        0
      )
    ) +
    
    scale_y_continuous(
      limits = y_limits,
      expand = c(
        0,
        0
      )
    ) +
    
    labs(
      title = "Association with circulating protein",
      x = expression(
        beta~"(95% CI)"
      ),
      y = NULL
    ) +
    
    theme_classic(
      base_size = 10
    ) +
    
    theme(
      
      axis.text.y = element_blank(),
      
      axis.ticks.y = element_blank(),
      
      axis.line.y = element_blank(),
      
      plot.title = element_text(
        size = 12.5,
        face = "bold",
        hjust = 0.5
      ),
      
      axis.title.x = element_text(
        size = 10.5,
        face = "bold"
      ),
      
      axis.text.x = element_text(
        size = 9
      ),
      
      legend.position = "bottom",
      
      legend.direction = "horizontal",
      
      legend.text = element_text(
        size = 9
      ),
      
      plot.margin = margin(
        5,
        6,
        5,
        6
      )
    )
  
  p_effect <- ggplot() +
    
    background_layer() +
    
    separator_layer() +
    
    geom_text(
      data = dat,
      
      aes(
        x = 0,
        y = y_plot,
        label = effect_label,
        color = Gender
      ),
      
      hjust = 0,
      size = 3.1
    ) +
    
    scale_color_manual(
      values = c(
        "Female" = female_color,
        "Male" = male_color
      ),
      drop = FALSE,
      guide = "none"
    ) +
    
    scale_x_continuous(
      limits = c(
        0,
        1
      ),
      expand = c(
        0,
        0
      )
    ) +
    
    scale_y_continuous(
      limits = y_limits,
      expand = c(
        0,
        0
      )
    ) +
    
    labs(
      title = expression(
        beta~"(95% CI)"
      )
    ) +
    
    theme_text_panel
  
  final_plot <-
    p_fa +
    p_protein +
    p_forest +
    p_effect +
    
    plot_layout(
      widths = c(
        1.35,
        1.15,
        2.6,
        1.3
      ),
      guides = "collect"
    )
  
  final_plot <- final_plot &
    theme(
      legend.position = "bottom"
    )
  
  if (is.null(height)) {
    
    height <- max(
      6,
      0.48 * n_rows + 2
    )
  }
  
  if (!is.null(output_file)) {
    
    ggsave(
      filename = output_file,
      plot = final_plot,
      width = width,
      height = height,
      units = "in",
      dpi = dpi,
      bg = "white",
      limitsize = FALSE
    )
  }
  
  return(final_plot)
}

p_FA_protein <- plot_FA_protein_forest(
  FA_protein_results_sig,
  gender_gap = 0.27
)

ggsave(
  "FA_protein_forest.pdf",
  p_FA_protein,
  width = 9,
  height = 15,
  units = "in",
  bg = "white",
  limitsize = FALSE
)

####蛋白质&体成分####
X <- unique(FA_protein_results_sig$Outcome)
Y_fat <- c("Trunk_PFat_z","TB_PFat_z","FMI_z")#,"Gynoid_PFat_z","Android_PFat_z","AG_ratio_z"
Y_lean1 <- c("TB_BMD_z","TBLH_BMD_z","Spine_BMD_z","Pelvis_BMD_z","ASM_z","ASMI_z","TBFFI_z","TBLI_z")#,"ASM_weight_ratio_z"
Y_lean2 <- c("TB_FatfreeFatRatio_z")#,"ASM_weight_ratio_z"

protein_fat_results_female <- process_glm(X, Y_fat, data_analyse_med_female, covariates = Cov_glm_all_fat, 0)
protein_lean_results_female1 <- process_glm(X, Y_lean1, data_analyse_med_female, covariates = Cov_glm_all_lean, 0)
protein_lean_results_female2 <- process_glm(X, Y_lean2, data_analyse_med_female, covariates = setdiff(Cov_glm_all_fat, "TB_Lean"), 0)
protein_DXA_results_female <- rbind(protein_fat_results_female, protein_lean_results_female1, protein_lean_results_female2)
protein_DXA_results_female <- protein_DXA_results_female %>%
  group_by(Outcome) %>%
  mutate(
    P_FDR = p.adjust(
      P_value,
      method = "fdr"
    )
  ) %>%
  ungroup()

protein_fat_results_male <- process_glm(X, Y_fat, data_analyse_med_male, covariates = Cov_glm_all_fat, 1)
protein_lean_results_male1 <- process_glm(X, Y_lean1, data_analyse_med_male, covariates = Cov_glm_all_lean, 1)
protein_lean_results_male2 <- process_glm(X, Y_lean2, data_analyse_med_male, covariates = setdiff(Cov_glm_all_fat, "TB_Lean"), 1)
protein_DXA_results_male <- rbind( protein_fat_results_male, protein_lean_results_male1, protein_lean_results_male2)
protein_DXA_results_male <- protein_DXA_results_male %>%
  group_by(Outcome) %>%
  mutate(
    P_FDR = p.adjust(
      P_value,
      method = "fdr"
    )
  ) %>%
  ungroup()

protein_DXA_results_sig <- rbind(protein_DXA_results_female[protein_DXA_results_female$P_FDR< 0.05,], protein_DXA_results_male[protein_DXA_results_male$P_FDR < 0.05,])
head(protein_DXA_results_sig)
#***********导出
protein_DXA_results <- rbind(protein_DXA_results_female, protein_DXA_results_male)
protein_DXA_results_output <- recode_AUC_outcome_enhanced(protein_DXA_results, "Outcome")
protein_DXA_results_output <- protein_DXA_results_output %>%
  mutate(
    Predictor = Predictor %>%
      str_remove("_F9_z$")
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
  path = "Supplemental Tables_G1.xlsx"
)
#writexl::write_xlsx(protein_DXA_results_sig, "protein_DXA_results_sig.xlsx")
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
Protein_DXA_path <- protein_DXA_results_sig %>%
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
####中介分析####
Y_fat <- c("Trunk_PFat_z","TB_PFat_z","FMI_z")
Y_lean1 <- c("TB_BMD_z","TBLH_BMD_z","Spine_BMD_z","Pelvis_BMD_z","ASM_z","ASMI_z","TBFFI_z","TBLI_z")#,"ASM_weight_ratio_z"
Y_lean2 <- c("TB_FatfreeFatRatio_z")#,"ASM_weight_ratio_z"

mediation_results <- process_FA_protein_DXA_mediation(
  path_df = FA_Protein_DXA_overlap_filter,
  data_female = data_analyse_med_female,
  data_male = data_analyse_med_male,
  Y_fat = Y_fat,
  Y_lean1 = Y_lean1,
  Y_lean2 = Y_lean2,
  cov_female_protein = c(setdiff(Cov_glm_all_fat, "TB_Lean"),"BMI"),
  cov_female_fat = Cov_glm_all_fat,
  cov_female_lean = Cov_glm_all_lean,
  cov_female_lean2 = setdiff(Cov_glm_all_fat, "TB_Lean"),
  
  cov_male_protein = c(setdiff(Cov_glm_all_fat, "TB_Lean"),"BMI"),
  cov_male_fat = Cov_glm_all_fat,
  cov_male_lean = Cov_glm_all_lean,
  cov_male_lean2 = setdiff(Cov_glm_all_fat, "TB_Lean"),
  sims = 5000,
  boot = TRUE,
  seed = 0920
)

writexl::write_xlsx(mediation_results$results, path = "med_FA_protein_DXA_all_G1.xlsx")
writexl::write_xlsx(mediation_results$FDR_significant, path = "med_FA_protein_DXA_FDR_G1.xlsx")

####可视化####
mediation_results_plotdata <- read_excel("D:/OneDrive/Papers/2.1 中老年人骨量肌肉和脂肪酸/Output/med_FA_protein_DXA_FDR_G1.xlsx",sheet=1)
mediation_results_plotdata <- mediation_results_plotdata[mediation_results_plotdata$Outcome != "TB_FatfreeFatRatio_z",]


med_plot_final <- mediation_results_plotdata %>%
  mutate(
    Protein = Mediator %>%
      str_remove("_F9_z$")
  )

med_plot_final <- recode_fatty(
  med_plot_final,
  "Exposure"
)

med_plot_final <- recode_AUC_outcome_enhanced(
  med_plot_final,
  "Outcome"
)

med_forest <- plot_mediation_forest(
  data = med_plot_final,
  fdr_cutoff = 0.05,
  show_only_sig = TRUE,
  output_file =
    "D:/OneDrive/Papers/2.1 中老年人骨量肌肉和脂肪酸/Output/G1_FA_protein_DXA_mediation.png",
  width = 13,
  dpi = 600
)

med_forest <- plot_mediation_forest(
  data = med_plot_final,
  fdr_cutoff = 0.05,
  show_only_sig = TRUE,
  output_file =
    "D:/OneDrive/Papers/2.1 中老年人骨量肌肉和脂肪酸/Output/G1_FA_protein_DXA_mediation.pdf",
  width = 13,
  dpi = 600
)

#********正文描述
a <- mediation_results_plotdata
a$ACME <- round(a$ACME, 3)
a$ACME_CI_low <- round(a$ACME_CI_low, 3)
a$ACME_CI_high <- round(a$ACME_CI_high, 3)

a1 <- a[a$ACME >0,]
min(a1$ACME)
max(a1$ACME)
min(a1$ACME_CI_low)
max(a1$ACME_CI_high)
####验证中介分析####
library(dplyr)
library(mediation)

# 1. 指定一个暴露、一个中介、一个结局
x <- "P_MUFA_ratio_z"
m <- "FGF21_F9_z"
y <- "FMI_z"

gender <- "Male"


# 2. 指定两套不同的混杂因素

# FA → Protein
cov_M <- c(setdiff(Cov_glm_all_fat, "TB_Lean"),"BMI")

# FA + Protein → DXA
# 因为这里结局 WBTOT_PFAT_z 属于 Y_fat
cov_Y <- Cov_glm_all_fat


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
dat_test <- data_analyse_med_male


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

####*****lmer:F7/TF3/TF4/F24脂肪酸&DXA*****####
####数据合并+前处理####
data_list <- list(Age_long, BMD_long, ASM_long, Fat_long1, FA_mean_long)
data2_long <- data_list %>% purrr::reduce(dplyr::inner_join, by = c("cidB4535", "Visit")) %>%
  dplyr::filter(stats::complete.cases(.))

data_list <- list(Cov_all, data2_long)
data2 <- data_list %>% purrr::reduce(dplyr::inner_join, by = "cidB4535") %>%
  dplyr::filter(stats::complete.cases(.))

data2$TB_Fat_free <- data2$TB_BMC + data2$TB_Lean
# 注意用left_join
data2 <- left_join(data2, select(Fat_long2,-"TB_Fat"), by = c("cidB4535", "Visit"))
#********Z分数转换
# data2_FAz <- scale_columns(data2, setdiff(colnames(FA_mean_long),c("cidB4535", "Visit")))
# data2_final <- scale_columns_group(data2_FAz, setdiff(c(colnames(BMD_long),colnames(ASM_long),colnames(Fat_long1),colnames(Fat_long2)),c("cidB4535", "Visit")), "Sex")
# table(data2_final$Visit)
#********根据性别Z分数转换
data2_FAz <- scale_columns_group(data2, setdiff(colnames(FA_mean_long),c("cidB4535", "Visit")),"Sex")
data2_final <- scale_columns_group(data2_FAz, setdiff(c(colnames(BMD_long),colnames(ASM_long),colnames(Fat_long1),colnames(Fat_long2)),c("cidB4535", "Visit")),"Sex")

table(data2_final$Visit)
data2_final$Visit <- factor(
  data2_final$Visit,
  levels = c("TF3", "TF4", "F24")
)
a <- unique(data2_final$cidB4535)

data2_final_female <- data2_final[data2_final$Sex == "2",]
data2_final_male <- data2_final[data2_final$Sex == "1",]
####lmer####
X <- paste0(setdiff(colnames(FA_mean_long),c("cidB4535", "Visit")),"_z")
Y_fat <- c("Trunk_PFat_z","TB_PFat_z","Gynoid_PFat_z","Android_PFat_z","AG_ratio_z","FMI_z")
Y_lean1 <- c("TB_BMD_z","TBLH_BMD_z","Spine_BMD_z","Pelvis_BMD_z","ASM_z","ASMI_z","TBFFI_z","TBLI_z")#,"ASM_weight_ratio_z"
Y_lean2 <- c("TB_FatfreeFatRatio_z")#,"ASM_weight_ratio_z"

lmer_results2_fat_all_female <- process_lmer(X, Y_fat, data2_final_female, Cov_lmer_all_fat, 0)
lmer_results2_fat_all_male <- process_lmer(X, Y_fat, data2_final_male, Cov_lmer_all_fat, 1)

lmer_results2_lean_all_female <- rbind(process_lmer(X, Y_lean1, data2_final_female, Cov_lmer_all_lean, 0),
                                       process_lmer(X, Y_lean2, data2_final_female, setdiff(Cov_lmer_all_lean, "TB_Fat"), 0)
                                       )

lmer_results2_lean_all_male <- rbind(process_lmer(X, Y_lean1, data2_final_male, Cov_lmer_all_lean, 1),
                                     process_lmer(X, Y_lean2, data2_final_male, setdiff(Cov_lmer_all_lean, "TB_Fat"), 1)
                                     )

a <- rbind(lmer_results2_lean_all_female, lmer_results2_lean_all_male)
a1 <- a[a$P_value < 0.05,]
####导出结果####
lmm_results_ouput1 <- rbind(lmer_results1_fat_all_female,lmer_results1_fat_all_male, lmer_results1_lean_all_female, lmer_results1_lean_all_male)[,c("Outcome","Predictor", "Level","Estimate","Std. Error","CI_low","CI_high","P_value","Significance","Gender")]
lmm_results_ouput1$Model <- "LMM_FAF7"

lmm_results_ouput2 <- rbind(lmer_results2_fat_all_female, lmer_results2_fat_all_male, lmer_results2_lean_all_female, lmer_results2_lean_all_male)[,c("Outcome","Predictor", "Level","Estimate","Std. Error","CI_low","CI_high","P_value","Significance","Gender")]
lmm_results_ouput2$Model <- "LMM_FAMean"

writexl::write_xlsx(
  list(
    Inter_time = lmer_results1_inter_output,
    Inter_sex = lmer_results1_interSex_output,
    lmm_results = rbind(lmm_results_ouput1, lmm_results_ouput2)
  ),
  path = "ALSPAC_results_G1.xlsx"
)
####基线表####
data_des <- left_join(data1_final, HeightWeight_long, by = c("cidB4535","Visit"))
data_des$TB_Fat <- data_des$TB_Fat*0.001
data_des$TB_Fat_free <- data_des$TB_Fat_free*0.001
table(data_des$Visit)
a <- unique(data_des$cidB4535)

formula_text <- paste("~",paste(c("Age_F7","Age","Height","Weight","TB_Fat","TB_Fat_free", "Sex","Birthweight", "Mother_age", "Energy_mean","Gestation_group"), collapse = " + "))

library(dplyr)
library(compareGroups)

# 需要分析的访视
visit_list <- c(
  "F9",
  "F11",
  "TF2",
  "TF3",
  "TF4",
  "F24"
)

# 用于保存每个访视的结果
Table1a_list <- setNames(
  vector("list", length(visit_list)),
  visit_list
)

for (visit_i in visit_list) {
  
  # 提取当前访视数据
  data_visit <- data_des %>%
    filter(
      as.character(Visit) == visit_i
    )
  
  # 输出当前访视及样本量
  message(
    "正在处理：", visit_i,
    "；行数：", nrow(data_visit),
    "；受试者数：", n_distinct(data_visit$cidB4535)
  )
  
  # 生成描述性统计表
  table_visit <- descrTable(
    as.formula(formula_text),
    data = data_visit,
    method = NA,
    show.all = TRUE
  )
  
  # 保存到列表
  Table1a_list[[visit_i]] <- table_visit
  
  # 在控制台打印
  print(table_visit)
  
  # 分别导出Word文件
  export2word(
    table_visit,
    file = paste0(
      "Table1a_G1_",
      visit_i,
      ".docx"
    )
  )
}

# F7的身高体重
HeightWeight_F7 <- HeightWeight_long[HeightWeight_long$Visit == "F7" & HeightWeight_long$cidB4535 %in% data_des$cidB4535,]

formula_text <- paste("~",paste(c("Height","Weight"), collapse = " + "))

Table1a <- descrTable(as.formula(formula_text),data = HeightWeight_F7, method = NA,show.all = TRUE)
print(Table1a)
# unique ID的出生就不变的变量
data_des_unique <- data_des %>%
  distinct(cidB4535, .keep_all = TRUE)

formula_text <- paste("~",paste(c("Sex","Birthweight", "Mother_age", "Energy_mean","Gestation_group"), collapse = " + "))

Table1a <- descrTable(as.formula(formula_text),data = data_des_unique, method = NA,show.all = TRUE)
print(Table1a)
####*****脂肪酸和骨量可视化*****####
####体成分可视化####
library(dplyr)
library(tidyr)
library(ggplot2)
library(grid)

# 1. 结局变量
outcome_vars <- c(
  # Fat outcomes
  "TB_PFat",
  "Trunk_PFat",
  "Android_PFat",
  "Gynoid_PFat",
  "AG_ratio",
  "FMI",
  # Bone outcomes
  "TB_BMD",
  "TBLH_BMD",
  "Spine_BMD",
  "Pelvis_BMD",
  # Muscle / lean outcomes
  "ASM",
  "ASMI",
  "TBFFI",
  "TBLI",
  "TB_FatfreeFatRatio"
)

# 2. 结局显示名称及单位

outcome_label_map <- c(
  # Fat outcomes
  "TB_PFat"            = "Whole Body Fat (%)",
  "Trunk_PFat"         = "Trunk Fat (%)",
  "Android_PFat"       = "Android Fat (%)",
  "Gynoid_PFat"        = "Gynoid Fat (%)",
  "AG_ratio"           = "Android-to-Gynoid Fat Ratio",
  "FMI"                = "Fat Mass Index (kg/m²)",
  # Bone outcomes
  "TB_BMD"             = "Whole Body BMD (g/cm²)",
  "TBLH_BMD"           = "Total Body Less Head BMD (g/cm²)",
  "Spine_BMD"          = "Lumbar Spine BMD (g/cm²)",
  "Pelvis_BMD"         = "Pelvis BMD (g/cm²)",
  # Muscle / lean outcomes
  "ASM"                = "Appendicular Skeletal Muscle Mass (kg)",
  "ASMI"               = "Appendicular Skeletal Muscle Mass Index (kg/m²)",
  "TBFFI"              = "Whole Body Fat-Free Mass Index (kg/m²)",
  "TBLI"               = "Whole Body Lean Mass Index (kg/m²)",
  "TB_FatfreeFatRatio" = "Fat-Free-to-Fat Mass Ratio"
)

# 3. 时点设置

# 只有四个时点的结局
four_visit_vars <- c(
  "Android_PFat",
  "Gynoid_PFat",
  "AG_ratio"
)
# 所有时点固定顺序
six_visit_levels <- c(
  "F9",
  "F11",
  "TF2",
  "TF3",
  "TF4",
  "F24"
)
# 四时点结局固定顺序
four_visit_levels <- c(
  "TF2",
  "TF3",
  "TF4",
  "F24"
)

# 4. 检查变量是否存在
missing_outcomes <- setdiff(
  outcome_vars,
  names(data1)
)
if (length(missing_outcomes) > 0) {
  warning(
    paste0(
      "data1中不存在以下变量：",
      paste(missing_outcomes, collapse = ", ")
    )
  )
}
# 只保留data1中实际存在的结局变量
available_outcomes <- intersect(
  outcome_vars,
  names(data1)
)
if (length(available_outcomes) == 0) {
  stop("data1中不存在任何指定的体成分结局变量。")
}

# 5. 固定结局分面顺序

outcome_display_order <- unname(
  outcome_label_map[available_outcomes]
)

# 6. 转换成长数据

body_long <- data1 %>%
  dplyr::select(
    cidB4535,
    Visit,
    Age,
    Sex,
    all_of(available_outcomes)
  ) %>%
  pivot_longer(
    cols = all_of(available_outcomes),
    names_to = "Outcome_raw",
    values_to = "Outcome_Value"
  ) %>%
  mutate(
    # 添加显示名称及单位
    Outcome = unname(
      outcome_label_map[Outcome_raw]
    ),
    # Visit转为字符
    Visit_original = trimws(
      as.character(Visit)
    ),
    # 统一随访时点名称
    FOM_character = case_when(
      Visit_original %in% c("1", "F9")  ~ "F9",
      Visit_original %in% c("2", "F11") ~ "F11",
      Visit_original %in% c("3", "TF2") ~ "TF2",
      Visit_original %in% c("4", "TF3") ~ "TF3",
      Visit_original %in% c("5", "TF4") ~ "TF4",
      Visit_original %in% c("6", "F24") ~ "F24",
      TRUE ~ NA_character_
    ),
    # 固定随访时点顺序
    FOM = factor(
      FOM_character,
      levels = six_visit_levels,
      ordered = TRUE
    ),
    # 固定分面顺序
    Outcome = factor(
      Outcome,
      levels = outcome_display_order,
      ordered = TRUE
    )
  )

# 7. 保留对应随访时点
body_long <- body_long %>%
  filter(
    !is.na(Outcome),
    !is.na(FOM),
    !is.na(Outcome_Value),
    !is.na(Sex)
  ) %>%
  filter(
    # 三个四时点变量仅保留TF2、TF3、TF4和F24
    (
      Outcome_raw %in% four_visit_vars &
        FOM_character %in% four_visit_levels
    ) |
      # 其他变量保留六个时点
      (
        !Outcome_raw %in% four_visit_vars &
          FOM_character %in% six_visit_levels
      )
  )

# 8. 统一性别变量
#    当前设置：1 = Male，2 = Female

body_long <- body_long %>%
  mutate(
    Sex_original = trimws(
      as.character(Sex)
    ),
    Sex = case_when(
      Sex_original %in% c(
        "2",
        "Female",
        "female",
        "F",
        "Women",
        "Woman"
      ) ~ "Female",
      Sex_original %in% c(
        "1",
        "Male",
        "male",
        "M",
        "Men",
        "Man"
      ) ~ "Male",
      TRUE ~ NA_character_
    ),
    Sex = factor(
      Sex,
      levels = c(
        "Female",
        "Male"
      )
    )
  ) %>%
  filter(
    !is.na(Sex)
  )
# 检查性别重编码结果
print(
  table(
    body_long$Sex_original,
    body_long$Sex,
    useNA = "ifany"
  )
)

# 9. 按结局、时点和性别去除极端异常值
#    规则：Q1 - 3×IQR 至 Q3 + 3×IQR

body_long_clean <- body_long %>%
  group_by(
    Outcome,
    FOM,
    Sex
  ) %>%
  mutate(
    Q1_outlier = quantile(
      Outcome_Value,
      probs = 0.25,
      na.rm = TRUE,
      names = FALSE
    ),
    Q3_outlier = quantile(
      Outcome_Value,
      probs = 0.75,
      na.rm = TRUE,
      names = FALSE
    ),
    IQR_outlier = Q3_outlier - Q1_outlier,
    lower_bound = Q1_outlier - 3 * IQR_outlier,
    upper_bound = Q3_outlier + 3 * IQR_outlier
  ) %>%
  filter(
    Outcome_Value >= lower_bound,
    Outcome_Value <= upper_bound
  ) %>%
  dplyr::select(
    -Q1_outlier,
    -Q3_outlier,
    -IQR_outlier,
    -lower_bound,
    -upper_bound
  ) %>%
  ungroup()

# 10. 计算中位数及四分位间距

stats_data <- body_long_clean %>%
  group_by(
    Outcome,
    FOM,
    Sex
  ) %>%
  summarise(
    N = sum(
      !is.na(Outcome_Value)
    ),
    median_value = median(
      Outcome_Value,
      na.rm = TRUE
    ),
    Q1 = quantile(
      Outcome_Value,
      probs = 0.25,
      na.rm = TRUE,
      names = FALSE
    ),
    Q3 = quantile(
      Outcome_Value,
      probs = 0.75,
      na.rm = TRUE,
      names = FALSE
    ),
    mean_age_value = ifelse(
      all(is.na(Age)),
      NA_real_,
      mean(
        Age,
        na.rm = TRUE
      )
    ),
    .groups = "drop"
  )
# 检查每个结局、时点和性别的样本量
print(
  stats_data %>%
    dplyr::select(
      Outcome,
      FOM,
      Sex,
      N
    )
)

# 11. 绘图主题
theme_shared <- theme_bw(
  base_size = 12
) +
  theme(
    panel.grid.major = element_line(
      color = "grey90",
      linewidth = 0.35
    ),
    panel.grid.minor = element_blank(),
    axis.text = element_text(
      color = "black"
    ),
    axis.title = element_text(
      color = "black"
    ),
    strip.text = element_text(
      face = "bold"
    )
  )

# 12. 绘图

sex_colors <- c(
  "Female" = "#D4A08D",
  "Male"   = "#68B5B5"
)
sex_shapes <- c(
  "Female" = 21,
  "Male"   = 22
)
dodge_position <- position_dodge(
  width = 0.25
)
p <- ggplot(
  stats_data,
  aes(
    x = FOM,
    y = median_value,
    color = Sex,
    fill = Sex,
    shape = Sex,
    group = Sex
  )
) +
  # 四分位间距
  geom_errorbar(
    aes(
      ymin = Q1,
      ymax = Q3
    ),
    position = dodge_position,
    width = 0.08,
    linewidth = 0.8,
    na.rm = TRUE
  ) +
  # 连接同一性别不同随访时点的中位数
  geom_line(
    position = dodge_position,
    linewidth = 0.9,
    na.rm = TRUE
  ) +
  # 中位数点
  geom_point(
    position = dodge_position,
    size = 3,
    stroke = 0.7,
    na.rm = TRUE
  ) +
  facet_wrap(
    ~ Outcome,
    ncol = 5,
    scales = "free_y",
    drop = TRUE,
    # 分面标题超过24个字符自动换行
    labeller = labeller(
      Outcome = label_wrap_gen(
        width = 26,
        multi_line = TRUE
      )
    )
  ) +
  scale_x_discrete(
    drop = TRUE
  ) +
  scale_color_manual(
    values = sex_colors,
    name = "Sex"
  ) +
  scale_fill_manual(
    values = sex_colors,
    name = "Sex"
  ) +
  scale_shape_manual(
    values = sex_shapes,
    name = "Sex"
  ) +
  scale_y_continuous(
    expand = expansion(
      mult = c(0.08, 0.08)
    )
  ) +
  labs(
    x = NULL,
    y = "Median (IQR)"
  ) +
  theme_shared +
  theme(
    strip.background = element_rect(
      fill = "#C7E3CA",
      color = "grey40",
      linewidth = 0.5
    ),
    strip.text = element_text(
      face = "bold",
      size = 10,
      lineheight = 0.95,
      margin = margin(
        t = 6,
        r = 4,
        b = 6,
        l = 4
      )
    ),
    panel.spacing = grid::unit(
      0.8,
      "lines"
    ),
    # 图例放在底部
    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.box = "horizontal",
    legend.title = element_text(
      size = 11,
      face = "bold"
    ),
    legend.text = element_text(
      size = 10
    ),
    legend.key.width = grid::unit(
      1.3,
      "lines"
    ),
    legend.spacing.x = grid::unit(
      0.2,
      "cm"
    ),
    # 不显示X轴标题
    axis.title.x = element_blank(),
    axis.text.x = element_text(
      angle = 0,
      hjust = 0.5,
      color = "black",
      face = "bold"
    ),
    plot.margin = margin(
      t = 8,
      r = 8,
      b = 4,
      l = 8
    )
  ) +
  guides(
    color = guide_legend(
      order = 1,
      title.position = "left",
      title.hjust = 0.5,
      override.aes = list(
        linewidth = 0.9,
        size = 3
      )
    ),
    fill = "none",
    shape = "none"
  )

# 13. 保存图片
ggsave(
  filename = "G1_Body_Composition.png",
  plot = p,
  width = 15,
  height = 9,
  units = "in",
  dpi = 500,
  bg = "white"
)
####脂肪酸均值可视化####
library(dplyr)
library(tidyr)
library(ggplot2)
library(haven)
library(grid)

# 1. 脂肪酸变量
fatty_acid_vars <- c(
  "DHAFA",
  "LAFA",
  "FAw3FA",
  "FAw6FA",
  "SFAFA",
  "MUFAFA",
  "PUFAFA",
  "n6n3FA",
  "P_MFA"
)
# 2. 测量时点及显示顺序

# 四个实际测量时点
visit_levels <- c(
  "F7",
  "TF3",
  "TF4",
  "F24"
)
# 包括个体多时点均值
group_levels <- c(
  "F7",
  "TF3",
  "TF4",
  "F24",
  "Mean"
)
# 3. 构建需要提取的脂肪酸变量名
visit_fa_cols <- as.vector(
  outer(
    fatty_acid_vars,
    visit_levels,
    paste,
    sep = "_"
  )
)
mean_fa_cols <- paste0(
  fatty_acid_vars,
  "_mean"
)
all_expected_fa_cols <- c(
  visit_fa_cols,
  mean_fa_cols
)
# 仅保留FA_mean_clean中实际存在的变量
selected_fa_cols <- intersect(
  all_expected_fa_cols,
  colnames(FA_mean_clean)
)

# 5. 合并性别变量并转换成长数据
FA_sta_long <- FA_mean_clean %>%
  left_join(
    Cov_all %>%
      dplyr::select(
        cidB4535,
        Sex
      ) %>%
      distinct(
        cidB4535,
        .keep_all = TRUE
      ),
    by = "cidB4535"
  ) %>%
  dplyr::select(
    cidB4535,
    Sex,
    all_of(selected_fa_cols)
  ) %>%
  mutate(
    # 删除haven标签
    Sex = haven::zap_labels(Sex),
    across(
      all_of(selected_fa_cols),
      haven::zap_labels
    )
  ) %>%
  pivot_longer(
    cols = all_of(selected_fa_cols),
    # 按最后一个下划线拆分变量名
    names_to = c(
      "Fatty_Acid",
      "Group"
    ),
    names_pattern = "^(.*)_([^_]+)$",
    values_to = "Value"
  ) %>%
  mutate(
    # 将mean改为Mean
    Group = dplyr::recode(
      as.character(Group),
      "mean" = "Mean",
      .default = as.character(Group)
    ),
    # 固定时点顺序
    Group = factor(
      Group,
      levels = group_levels,
      ordered = TRUE
    ),
    # 转换数值型
    Value = as.numeric(Value),
    # 保存原始性别编码
    Sex_original = trimws(
      as.character(Sex)
    ),
    # 性别重编码：1 = Male，2 = Female
    Sex = case_when(
      Sex_original %in% c(
        "2",
        "Female",
        "female",
        "F",
        "Women",
        "Woman"
      ) ~ "Female",
      Sex_original %in% c(
        "1",
        "Male",
        "male",
        "M",
        "Men",
        "Man"
      ) ~ "Male",
      TRUE ~ NA_character_
    ),
    # 固定图例顺序
    Sex = factor(
      Sex,
      levels = c(
        "Female",
        "Male"
      )
    )
  ) %>%
  # 转换脂肪酸显示名称
  recode_fatty(
    var = "Fatty_Acid"
  ) %>%
  # 删除缺失值
  drop_na()

# 7. 固定脂肪酸分面顺序
fatty_acid_order_data <- data.frame(
  Fatty_Acid = fatty_acid_vars,
  stringsAsFactors = FALSE
) %>%
  recode_fatty(
    var = "Fatty_Acid"
  )
fatty_acid_display_order <- as.character(
  fatty_acid_order_data$Fatty_Acid
)
FA_sta_long <- FA_sta_long %>%
  mutate(
    Fatty_Acid = factor(
      Fatty_Acid,
      levels = fatty_acid_display_order,
      ordered = TRUE
    )
  ) %>%
  filter(
    !is.na(Fatty_Acid)
  )

# 8. 按脂肪酸、时点和性别计算中位数及四分位间距
FA_stats <- FA_sta_long %>%
  group_by(
    Fatty_Acid,
    Group,
    Sex
  ) %>%
  summarise(
    N = sum(
      !is.na(Value)
    ),
    Median = median(
      Value,
      na.rm = TRUE
    ),
    Q1 = quantile(
      Value,
      probs = 0.25,
      na.rm = TRUE,
      names = FALSE,
      type = 7
    ),
    Q3 = quantile(
      Value,
      probs = 0.75,
      na.rm = TRUE,
      names = FALSE,
      type = 7
    ),
    .groups = "drop"
  ) 

# 9. 检查各组样本量

FA_check <- FA_stats %>%
  dplyr::select(
    Fatty_Acid,
    Group,
    Sex,
    N
  ) %>%
  arrange(
    Fatty_Acid,
    Group,
    Sex
  )

# 10. 设置性别颜色
sex_colors <- c(
  "Female" = "#F39A5A",
  "Male"   = "#58B8BF"
)
# 男女在同一时点左右错开
dodge_width <- 0.45
dodge_position <- position_dodge(
  width = dodge_width
)

# 11. 统一绘图主题
theme_shared <- theme_bw(
  base_size = 12
) +
  theme(
    panel.grid.major.x = element_blank(),
    panel.grid.major.y = element_line(
      color = "grey88",
      linewidth = 0.35
    ),
    panel.grid.minor = element_blank(),
    axis.text = element_text(
      color = "black"
    ),
    axis.title = element_text(
      color = "black"
    ),
    strip.text = element_text(
      face = "bold"
    )
  )

# 12. 绘图：中位数和四分位间距
p <- ggplot(
  FA_stats,
  aes(
    x = Group,
    y = Median,
    color = Sex,
    group = Sex
  )
) +
  # 四分位间距：Q1至Q3
  geom_errorbar(
    aes(
      ymin = Q1,
      ymax = Q3
    ),
    position = dodge_position,
    width = 0,
    linewidth = 0.85,
    na.rm = TRUE
  ) +
  # 中位数点
  geom_point(
    position = dodge_position,
    shape = 16,
    size = 2.8,
    na.rm = TRUE
  ) +
  # 9个脂肪酸指标，3×3排列
  facet_wrap(
    ~ Fatty_Acid,
    scales = "free_y",
    nrow = 3,
    ncol = 3,
    drop = FALSE,
    # 长分面标题自动换行
    labeller = labeller(
      Fatty_Acid = label_wrap_gen(
        width = 20,
        multi_line = TRUE
      )
    )
  ) +
  scale_x_discrete(
    limits = group_levels,
    drop = FALSE
  ) +
  scale_color_manual(
    values = sex_colors,
    breaks = c(
      "Female",
      "Male"
    ),
    name = "Sex",
    drop = FALSE
  ) +
  scale_y_continuous(
    expand = expansion(
      mult = c(
        0.08,
        0.12
      )
    )
  ) +
  labs(
    x = NULL,
    y = "Median (IQR)"
  ) +
  theme_shared +
  theme(
    strip.background = element_rect(
      fill = "#C7E3CA",
      color = "grey40",
      linewidth = 0.5
    ),
    strip.text = element_text(
      face = "bold",
      size = 10.5,
      lineheight = 0.95,
      margin = margin(
        t = 5,
        r = 3,
        b = 5,
        l = 3
      )
    ),
    axis.text.x = element_text(
      angle = 0,
      hjust = 0.5,
      color = "black",
      face = "bold",
      size = 9.5
    ),
    axis.title.x = element_blank(),
    axis.title.y = element_text(
      face = "bold",
      size = 11
    ),
    # 图例放在底部
    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.title = element_text(
      face = "bold",
      size = 11
    ),
    legend.text = element_text(
      size = 10
    ),
    legend.key.width = grid::unit(
      1.2,
      "lines"
    ),
    legend.spacing.x = grid::unit(
      0.15,
      "cm"
    ),
    panel.spacing = grid::unit(
      0.9,
      "lines"
    ),
    plot.margin = margin(
      t = 8,
      r = 8,
      b = 4,
      l = 8
    )
  ) +
  guides(
    color = guide_legend(
      title.position = "left",
      title.hjust = 0.5,
      override.aes = list(
        shape = 16,
        size = 3,
        linewidth = 0.9
      )
    )
  )


ggsave(
  filename = "G1_FA_mean.png",
  plot = p,
  width = 10,
  height = 8,
  units = "in",
  dpi = 500,
  bg = "white"
)
#### F7脂肪酸可视化 ####
FA_labels <- c(
  
  # 饱和脂肪酸
  "c140pc_F7"    = "C14:0",
  "c160pc_F7"    = "C16:0",
  "c180pc_F7"    = "C18:0",
  "c200pc_F7"    = "C20:0",
  "c220pc_F7"    = "C22:0",
  "c240pc_F7"    = "C24:0",
  
  # 单不饱和脂肪酸
  "c161n7pc_F7"  = "C16:1 n-7",
  "c181n7pc_F7"  = "C18:1 n-7",
  "c181n9pc_F7"  = "C18:1 n-9",
  "c201n9pc_F7"  = "C20:1 n-9",
  "c241n9pc_F7"  = "C24:1 n-9",
  
  # n-6多不饱和脂肪酸
  "c182n6pc_F7"  = "C18:2 n-6",
  "c183n6pc_F7"  = "C18:3 n-6",
  "c202n6pc_F7"  = "C20:2 n-6",
  "c203n6pc_F7"  = "C20:3 n-6",
  "c204n6pc_F7"  = "C20:4 n-6",
  "c224n6pc_F7"  = "C22:4 n-6",
  "c225n6pc_F7"  = "C22:5 n-6",
  
  # n-3多不饱和脂肪酸
  "c183n3pc_F7"  = "C18:3 n-3",
  "c205n3pc_F7"  = "C20:5 n-3",
  "c225n3pc_F7"  = "C22:5 n-3",
  "c226n3pc_F7"  = "C22:6 n-3",
  
  # n-9脂肪酸
  "c203n9pc_F7"  = "C20:3 n-9",
  
  # 总脂肪酸
  "tsfa_F7"      = "Total SFA",
  "tmufa_F7"     = "Total MUFA",
  "PUFA"         = "Total PUFA",
  "tn6_F7"       = "Total n-6 PUFA",
  "tn3_F7"       = "Total n-3 PUFA",
  
  # 比值指标
  "n6_n3PUFAs"   = "n-6/n-3 PUFA",
  "LA_ALA"       = "LA/ALA",
  "AA_EPADHA"    = "AA/(EPA+DHA)",
  "P_MUFA_ratio" = "PUFA/MUFA"
)


FA_vars <- names(FA_labels)


#### 2. 脂肪酸名称转换函数

rename_fatty_acid <- function(x, labels = FA_labels) {
  
  x <- as.character(x)
  
  new_name <- unname(
    labels[x]
  )
  
  # 未在名称表中的变量保留原始名称
  new_name[is.na(new_name)] <- x[is.na(new_name)]
  
  new_name
}


#### 3. 安全转换为数值型

safe_numeric <- function(x) {
  
  # 删除haven变量标签
  if (inherits(x, c("haven_labelled", "labelled"))) {
    x <- haven::zap_labels(x)
  }
  
  # 因子先转字符，避免直接转为因子内部编码
  if (is.factor(x)) {
    x <- as.character(x)
  }
  
  suppressWarnings(
    as.numeric(x)
  )
}


#### 4. 性别转换函数
####
#### 默认编码：
#### 1 = Male
#### 2 = Female
####
#### 同时兼容字符形式：
#### Male、Female、M、F、男、女等

recode_sex_plot <- function(x) {
  
  # 获取原始标签或字符值
  
  if (inherits(x, c("haven_labelled", "labelled"))) {
    
    x_label <- as.character(
      haven::as_factor(
        x,
        levels = "labels"
      )
    )
    
    x_number <- suppressWarnings(
      as.numeric(
        haven::zap_labels(x)
      )
    )
    
  } else {
    
    x_label <- as.character(x)
    
    if (is.factor(x)) {
      
      x_number <- suppressWarnings(
        as.numeric(
          as.character(x)
        )
      )
      
    } else {
      
      x_number <- suppressWarnings(
        as.numeric(x)
      )
    }
  }
  
  x_label <- trimws(
    tolower(x_label)
  )
  
  # 重新编码
  
  sex_new <- dplyr::case_when(
    
    x_number == 1 |
      x_label %in% c(
        "1",
        "male",
        "m",
        "man",
        "men",
        "boy",
        "男",
        "男性"
      ) ~ "Male",
    
    x_number == 2 |
      x_label %in% c(
        "2",
        "female",
        "f",
        "woman",
        "women",
        "girl",
        "女",
        "女性"
      ) ~ "Female",
    
    TRUE ~ NA_character_
  )
  
  factor(
    sex_new,
    levels = c(
      "Female",
      "Male"
    )
  )
}



# 按照FA_labels的顺序，保留数据中实际存在的变量
FA_vars_available <- FA_vars[
  FA_vars %in% names(FA_F7_final)
]

# 最终横坐标排列顺序
FA_levels <- unique(
  unname(
    FA_labels[FA_vars_available]
  )
)


#### 6. 整理性别数据

sex_data <- Cov_all %>%
  
  dplyr::select(
    cidB4535,
    Sex
  ) %>%
  
  # 保证ID类型一致
  mutate(
    cidB4535 = as.character(cidB4535)
  ) %>%
  
  # 每个参与者只保留一条性别记录
  distinct(
    cidB4535,
    .keep_all = TRUE
  ) %>%
  
  mutate(
    Sex_plot = recode_sex_plot(Sex)
  )




sex_data <- sex_data %>%
  dplyr::select(
    cidB4535,
    Sex_plot
  )


#### 7. 转换成长数据并合并性别

FA_F7_long <- FA_F7_final %>%
  
  mutate(
    cidB4535 = as.character(cidB4535)
  ) %>%
  
  dplyr::select(
    cidB4535,
    all_of(FA_vars_available)
  ) %>%
  
  # 脂肪酸变量转为数值型
  mutate(
    across(
      all_of(FA_vars_available),
      safe_numeric
    )
  ) %>%
  
  # 合并性别
  left_join(
    sex_data,
    by = "cidB4535"
  ) %>%
  
  # 宽数据转成长数据
  tidyr::pivot_longer(
    cols = all_of(FA_vars_available),
    names_to = "Fatty_Acid_raw",
    values_to = "Value"
  ) %>%
  
  # 删除缺失值和无限值
  filter(
    !is.na(Value),
    is.finite(Value),
    !is.na(Sex_plot)
  ) %>%
  
  mutate(
    
    # 转换显示名称
    Fatty_Acid = rename_fatty_acid(
      Fatty_Acid_raw
    ),
    
    # 固定脂肪酸顺序
    Fatty_Acid = factor(
      Fatty_Acid,
      levels = FA_levels,
      ordered = TRUE
    ),
    
    # 固定性别顺序
    Sex_plot = factor(
      Sex_plot,
      levels = c(
        "Female",
        "Male"
      )
    )
  ) %>%
  
  filter(
    !is.na(Fatty_Acid)
  )

#### 8. 输出分性别描述性统计

FA_range_summary_sex <- FA_F7_long %>%
  
  group_by(
    Fatty_Acid,
    Sex_plot
  ) %>%
  
  summarise(
    
    N = sum(
      !is.na(Value)
    ),
    
    Minimum = min(
      Value,
      na.rm = TRUE
    ),
    
    Q1 = quantile(
      Value,
      probs = 0.25,
      na.rm = TRUE
    ),
    
    Median = median(
      Value,
      na.rm = TRUE
    ),
    
    Mean = mean(
      Value,
      na.rm = TRUE
    ),
    
    SD = sd(
      Value,
      na.rm = TRUE
    ),
    
    Q3 = quantile(
      Value,
      probs = 0.75,
      na.rm = TRUE
    ),
    
    Maximum = max(
      Value,
      na.rm = TRUE
    ),
    
    .groups = "drop"
  )


#### 9. 设置pseudo-log纵坐标
####
#### 避免不同脂肪酸量级差异过大
#### 同时允许显示0值

y_min_FA <- 0
y_max_FA <- 200


pseudo_y_trans <- scales::pseudo_log_trans(
  base = 10,
  sigma = 0.05
)


y_breaks_FA <- c(
  0,
  0.05,
  0.1,
  0.2,
  0.5,
  1,
  2,
  5,
  10,
  20,
  50,
  100,
  150,
  200
)


#### 10. 纵坐标标签函数

format_FA_axis <- function(x) {
  
  vapply(
    x,
    function(z) {
      
      if (is.na(z)) {
        return(NA_character_)
      }
      
      if (z == 0) {
        return("0")
      }
      
      digits <- if (abs(z) < 0.1) {
        
        2
        
      } else if (abs(z) < 10) {
        
        1
        
      } else {
        
        0
      }
      
      result <- formatC(
        z,
        format = "f",
        digits = digits
      )
      
      if (digits > 0) {
        
        result <- sub(
          "0+$",
          "",
          result
        )
        
        result <- sub(
          "\\.$",
          "",
          result
        )
      }
      
      result
    },
    character(1)
  )
}


#### 11. 创建pseudo-log坐标转换
####
#### 使用coord转换而不是scale转换
#### 小提琴图的密度仍然按照原始数值计算
####
#### ylim仅限制显示范围，不会在统计前删除数据

if (
  "coord_transform" %in%
  getNamespaceExports("ggplot2")
) {
  
  coord_FA <- ggplot2::coord_transform(
    y = pseudo_y_trans,
    ylim = c(
      y_min_FA,
      y_max_FA
    ),
    clip = "on"
  )
  
} else {
  
  coord_FA <- ggplot2::coord_trans(
    y = pseudo_y_trans,
    ylim = c(
      y_min_FA,
      y_max_FA
    ),
    clip = "on"
  )
}


#### 12. 设置性别颜色和均值点形状

sex_colors <- c(
  "Female" = "#C9A4A1",
  "Male"   = "#65AAA3"
)


sex_shapes <- c(
  "Female" = 23,  # 菱形
  "Male"   = 22   # 方形
)


# 女性和男性在每种脂肪酸下左右错开
position_sex <- position_dodge(
  width = 0.78
)


#### 13. 绘图
####
#### 横坐标：脂肪酸
#### 纵坐标：数值
#### 女性和男性左右并列

p_FA_F7_sex <- ggplot(
  FA_F7_long,
  aes(
    x = Fatty_Acid,
    y = Value,
    group = interaction(
      Fatty_Acid,
      Sex_plot
    )
  )
) +
  
  # 分性别小提琴图
  
  geom_violin(
    aes(
      fill = Sex_plot,
      color = Sex_plot
    ),
    position = position_sex,
    orientation = "x",
    width = 0.82,
    alpha = 0.62,
    linewidth = 0.35,
    trim = TRUE,
    scale = "width",
    na.rm = TRUE
  ) +
  
  # 分性别箱线图
  
  geom_boxplot(
    aes(
      color = Sex_plot
    ),
    position = position_sex,
    orientation = "x",
    width = 0.14,
    fill = "white",
    linewidth = 0.45,
    outlier.shape = NA,
    na.rm = TRUE
  ) +
  
  # 分性别均值点
  
  stat_summary(
    aes(
      fill = Sex_plot,
      shape = Sex_plot
    ),
    fun = mean,
    geom = "point",
    position = position_sex,
    orientation = "x",
    size = 2.8,
    color = "white",
    stroke = 0.65,
    na.rm = TRUE
  ) +
  
  # 固定脂肪酸横坐标顺序
  
  scale_x_discrete(
    limits = FA_levels,
    drop = TRUE
  ) +
  
  # 纵坐标刻度
  
  scale_y_continuous(
    breaks = y_breaks_FA,
    labels = format_FA_axis,
    expand = expansion(
      mult = c(
        0,
        0.03
      )
    ),
    guide = guide_axis(
      check.overlap = TRUE
    )
  ) +
  
  # 性别填充色
  
  scale_fill_manual(
    values = sex_colors,
    breaks = c(
      "Female",
      "Male"
    ),
    labels = c(
      "Female",
      "Male"
    ),
    name = "Sex"
  ) +
  
  # 性别边框颜色
  
  scale_color_manual(
    values = sex_colors,
    breaks = c(
      "Female",
      "Male"
    ),
    labels = c(
      "Female",
      "Male"
    ),
    name = "Sex"
  ) +
  
  # 均值点形状
  
  scale_shape_manual(
    values = sex_shapes,
    breaks = c(
      "Female",
      "Male"
    ),
    labels = c(
      "Female",
      "Male"
    ),
    name = "Sex"
  ) +
  
  # pseudo-log坐标转换
  coord_FA +
  
  labs(
    x = NULL,
    y = "Fatty acid proportion or ratio"
  ) +
  
  theme_bw(
    base_size = 12
  ) +
  
  theme(
    
    # 网格线
    
    panel.grid.major.x = element_blank(),
    
    panel.grid.major.y = element_line(
      color = "grey90",
      linewidth = 0.30
    ),
    
    panel.grid.minor = element_blank(),
    
    # 面板边框
    panel.border = element_rect(
      color = "black",
      fill = NA,
      linewidth = 0.65
    ),
    
    # 横坐标文字
    
    axis.text.x = element_text(
      angle = 55,
      hjust = 1,
      vjust = 1,
      size = 9,
      face = "bold",
      color = "black"
    ),
    
    # 纵坐标文字
    
    axis.text.y = element_text(
      size = 10,
      color = "black"
    ),
    
    # 坐标轴刻度
    
    axis.ticks = element_line(
      color = "black",
      linewidth = 0.5
    ),
    
    # 坐标轴标题
    
    axis.title.y = element_text(
      size = 12,
      face = "bold",
      color = "black",
      margin = margin(
        r = 10
      )
    ),
    
    axis.title.x = element_blank(),
    
    # 图例
    
    legend.position = "bottom",
    
    legend.direction = "horizontal",
    
    legend.title = element_text(
      size = 11,
      face = "bold"
    ),
    
    legend.text = element_text(
      size = 10
    ),
    
    legend.key.width = grid::unit(
      1.1,
      "cm"
    ),
    
    legend.spacing.x = grid::unit(
      0.15,
      "cm"
    ),
    
    # 图形背景和边距
    
    plot.background = element_rect(
      fill = "white",
      color = NA
    ),
    
    plot.margin = margin(
      t = 10,
      r = 15,
      b = 10,
      l = 15
    )
  )

ggsave(
  filename = "G1_FA_F7.png",
  plot = p_FA_F7_sex,
  width = 17,
  height = 7.5,
  units = "in",
  dpi = 500,
  bg = "white"
)