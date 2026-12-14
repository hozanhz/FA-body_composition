rm(list=ls())
#####Window####
.libPaths("E:/R_library")
setwd("D:/OneDrive/Papers/2.1 中老年人骨量肌肉和脂肪酸/Output")
path_root <- "D:/OneDrive/Papers/"

####Mac路径####
.libPaths("/Users/hongzhen/Rlibrary")
setwd("/Users/hongzhen/Library/CloudStorage/OneDrive-Personal/Papers/2.1 中老年人骨量肌肉和脂肪酸/Output")
path_root <- "/Users/hongzhen/Library/CloudStorage/OneDrive-Personal/Papers/"

####library####
# dir_kegg <- "/Users/hongzhen/Library/CloudStorage/OneDrive-Personal/Papers/12.机制研究/Output/ekegg_all_data.xlsx"
# dir_gesa <- "/Users/hongzhen/Library/CloudStorage/OneDrive-Personal/Papers/12.机制研究/Output/gsea_result.xls"
# required_packages <- c("dplyr", "readxl", "stringr","ggplot2","gridExtra","rms","pdftools","ggrcs","grid","qgcomp",
#                        "compareGroups","tidyr","patchwork","lmerTest","lme4","ggpubr","Hmisc")  # 在这里添加你需要的包
# new_packages <- required_packages[!(required_packages %in% installed.packages()[,"Package"])]
# if(length(new_packages)) {
#   install.packages(new_packages)
# }
# lapply(required_packages, library, character.only = TRUE)
# install.packages("impute")
# BiocManager::install("preprocessCore")
# BiocManager::install("rms")
# install.packages("Matrix")
library(ggeffects)
library(ggtext)
library(dplyr)
library(readxl)
library(stringr)
library(ggplot2)
library(gridExtra)
library(rms)
library(pdftools)#pdf_combine
library(ggrcs)
library(grid)#textGrob
#library(qgcomp)
library(compareGroups)#table 1
library(tidyr)
library(patchwork)  # 加载 patchwork 包
library(Matrix)
library(lmerTest)
library(lme4)
library(ggpubr)
library(Hmisc)
library(Cairo)
library(haven)#读取sav格式文件
library(cowplot)#拼图
# library(WGCNA)
library(igraph)
library(Hmisc)
library(caret)
library(xgboost)
library(ROCit)
library(pROC)
library(shapviz)
library(extrafont)#loadfonts函数
library(patchwork)
library(gridGraphics)
library(gridExtra)
library(igraph)
library(openxlsx)
library(circlize)
library(psych)
library(grid)
library(gridExtra)
library(figpatch)# 外部导图进来
library(dplyr)
library(readxl)
library(ggplot2)
library(cowplot)#拼图
#library(TwoSampleMR)
library(pracma)
library(metafor)
library(forestploter)
library(grid)
library(gridExtra)
library(grid)
library(gridExtra)
library(lubridate)
library(purrr)
library(tibble)
library(ggtext) 
library(mediation)
library(ggh4x)

####*********共用的函数*********####
####画图的主题theme####
theme1 <- theme_bw() +
  theme(
  text = element_text(family = "Helvetica", size = 14), 
  strip.text = element_text(face = "bold", size = 16, color = "white"),  
  strip.background = element_rect(fill = "darkblue", color = "black", linewidth = 1.5), 
  axis.title = element_text(face = "bold", size = 16, color = "black"), 
  axis.text.y = element_text(hjust = 1, vjust = 1),
  panel.grid.major = element_line(color = "grey90", linewidth = 0.4), 
  panel.grid.minor = element_blank(), 
  legend.position = "bottom", 
  legend.title = element_text(face = "bold", size = 14) 
  #panel.border = element_rect(color = "black", fill = NA, linewidth = 1.0)
)

theme2 <- theme_bw() +
  theme(
    text = element_text(family = "Helvetica", size = 14), 
    strip.text = element_text(face = "bold", size = 16, color = "white"),  
    strip.background = element_rect(fill = "darkblue", color = "black", linewidth = 1.5), 
    axis.title = element_text(face = "bold", size = 16, color = "black"), 
    axis.text.y = element_text(hjust = 1, vjust = 1), 
    axis.text.x = element_text(angle = 45, hjust = 1),
    panel.grid.major = element_line(color = "grey90", linewidth = 0.4),
    panel.grid.minor = element_blank(), 
    legend.position = "bottom", 
    legend.title = element_text(face = "bold", size = 14), 
    plot.title = element_text(face = "bold", size = 18, color = "black", hjust = 0)
    #panel.border = element_rect(color = "black", fill = NA, linewidth = 1.0)
  )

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
####修改变量名的函数####
# 同时修改F0和F3的脂肪酸
recode_F0F3_FA <- function(
    data,
    predictor_col = "Predictor",
    set_factor = TRUE,
    order_direction = c("forward", "reverse")
) {
  
  # 0. 参数检查
  order_direction <- match.arg(order_direction)
  
  if (!predictor_col %in% colnames(data)) {
    stop(
      paste0(
        "数据中不存在变量：",
        predictor_col
      )
    )
  }
  
  
  # 1. 脂肪酸变量片段与展示名称的映射
  fa_patterns <- c(
    
    # 饱和脂肪酸
    "(?:F\\d+)?RBC14_0(?:_z)?" = "C14:0",
    "(?:F\\d+)?RBC15_0(?:_z)?" = "C15:0",
    "(?:F\\d+)?RBC16_0(?:_z)?" = "C16:0",
    "(?:F\\d+)?RBC17_0(?:_z)?" = "C17:0",
    "(?:F\\d+)?RBC18_0(?:_z)?" = "C18:0",
    "(?:F\\d+)?RBC20_0(?:_z)?" = "C20:0",
    "(?:F\\d+)?RBC22_0(?:_z)?" = "C22:0",
    "(?:F\\d+)?RBC23_0(?:_z)?" = "C23:0",
    "(?:F\\d+)?RBC24_0(?:_z)?" = "C24:0",
    
    # 单不饱和脂肪酸
    "(?:F\\d+)?RBC16_1(?:_z)?" = "C16:1 n-7",
    "(?:F\\d+)?RBC18_1(?:_z)?" = "C18:1 n-9",
    "(?:F\\d+)?RBC20_1(?:_z)?" = "C20:1 n-9",
    "(?:F\\d+)?RBC22_1(?:_z)?" = "C22:1 n-9",
    "(?:F\\d+)?RBC24_1(?:_z)?" = "C24:1 n-9",
    
    # n-3 多不饱和脂肪酸
    "(?:F\\d+)?RBCa?18_3(?:_z)?" = "C18:3 n-3",
    "(?:F\\d+)?RBC20_3(?:_z)?"   = "C20:3 n-3",
    "(?:F\\d+)?RBC20_5(?:_z)?"   = "C20:5 n-3",
    "(?:F\\d+)?RBC22_5(?:_z)?"   = "C22:5 n-3",
    "(?:F\\d+)?RBC22_6(?:_z)?"   = "C22:6 n-3",
    
    # n-6 多不饱和脂肪酸
    "(?:F\\d+)?RBC18_2(?:_z)?" = "C18:2 n-6",
    "(?:F\\d+)?RBC20_2(?:_z)?" = "C20:2 n-6",
    "(?:F\\d+)?RBC20_4(?:_z)?" = "C20:4 n-6",
    "(?:F\\d+)?RBC22_4(?:_z)?" = "C22:4 n-6",
    
    # 比值优先匹配
    "(?:F\\d+)?PUFA_MUFA(?:_z)?"  = "PUFA/MUFA",
    "(?:F\\d+)?n6n3ratio(?:_z)?"  = "n6PUFA/n3PUFA",
    "(?:F\\d+)?LA_ALA(?:_z)?"     = "LA/ALA",
    "(?:F\\d+)?AA_EPA_DHA(?:_z)?" = "AA/(EPA+DHA)",
    
    # 脂肪酸类别
    "(?:F\\d+)?n3PUFA(?:_z)?" = "n3PUFA",
    "(?:F\\d+)?n6PUFA(?:_z)?" = "n6PUFA",
    "(?:F\\d+)?SFA(?:_z)?"    = "SFA",
    "(?:F\\d+)?MUFA(?:_z)?"   = "MUFA",
    "(?:F\\d+)?PUFA(?:_z)?"   = "PUFA"
  )
  
  
  # 2. 单个字符串智能重命名
  smart_recode <- function(x) {
    
    if (is.na(x)) {
      return(NA_character_)
    }
    
    x_new <- trimws(
      as.character(x)
    )
    
    
    # 删除开头的 Mean
    #
    # 可处理：
    # MeanF0RBC14_0
    # Mean_RBC14_0
    # Mean-RBC14_0
    # Mean RBC14_0
    # MeanC14:0
    x_new <- sub(
      pattern = "^\\s*Mean[_\\s-]*",
      replacement = "",
      x = x_new,
      ignore.case = TRUE,
      perl = TRUE
    )
    
    
    # 只替换脂肪酸变量片段
    # 保留交互项等其他信息
    for (pattern in names(fa_patterns)) {
      
      if (
        grepl(
          pattern = pattern,
          x = x_new,
          ignore.case = TRUE,
          perl = TRUE
        )
      ) {
        
        x_new <- sub(
          pattern = pattern,
          replacement = fa_patterns[[pattern]],
          x = x_new,
          ignore.case = TRUE,
          perl = TRUE
        )
        
        # 每个字符串只匹配一种脂肪酸
        break
      }
    }
    
    
    # 再次清除开头可能残留的 Mean
    x_new <- sub(
      pattern = "^\\s*Mean[_\\s-]*",
      replacement = "",
      x = x_new,
      ignore.case = TRUE,
      perl = TRUE
    )
    
    
    # 清除首尾空格
    x_new <- trimws(x_new)
    
    return(x_new)
  }
  
  
  # 3. 应用重命名
  data[[predictor_col]] <- vapply(
    X = as.character(
      data[[predictor_col]]
    ),
    FUN = smart_recode,
    FUN.VALUE = character(1)
  )
  
  
  # 4. 设置脂肪酸基础排列顺序
  fa_levels <- c(
    
    # 饱和脂肪酸
    "C14:0",
    "C15:0",
    "C16:0",
    "C17:0",
    "C18:0",
    "C20:0",
    "C22:0",
    "C23:0",
    "C24:0",
    
    # 单不饱和脂肪酸
    "C16:1 n-7",
    "C18:1 n-9",
    "C20:1 n-9",
    "C22:1 n-9",
    "C24:1 n-9",
    
    # n-3 多不饱和脂肪酸
    "C18:3 n-3",
    "C20:3 n-3",
    "C20:5 n-3",
    "C22:5 n-3",
    "C22:6 n-3",
    
    # n-6 多不饱和脂肪酸
    "C18:2 n-6",
    "C20:2 n-6",
    "C20:4 n-6",
    "C22:4 n-6",
    
    # 脂肪酸类别及比值
    "n3PUFA",
    "n6PUFA",
    "SFA",
    "MUFA",
    "PUFA",
    "PUFA/MUFA",
    "n6PUFA/n3PUFA",
    "LA/ALA",
    "AA/(EPA+DHA)"
  )
  
  
  # 5. 动态设置因子水平
  if (set_factor) {
    
    observed_labels <- unique(
      data[[predictor_col]][
        !is.na(data[[predictor_col]])
      ]
    )
    
    
    # 删除交互项部分，提取基础脂肪酸名称
    #
    # 例如：
    # C14:0 × Times [F2]
    # 转换为：
    # C14:0
    base_labels <- sub(
      pattern = "\\s*×.*$",
      replacement = "",
      x = observed_labels,
      perl = TRUE
    )
    
    
    # 额外清除基础名称开头的 Mean
    base_labels <- sub(
      pattern = "^\\s*Mean[_\\s-]*",
      replacement = "",
      x = base_labels,
      ignore.case = TRUE,
      perl = TRUE
    )
    
    
    # 根据 fa_levels 获取基础排序位置
    base_order <- match(
      base_labels,
      fa_levels
    )
    
    
    # 未在 fa_levels 中定义的名称放在最后
    missing_order <- is.na(base_order)
    
    if (any(missing_order)) {
      
      base_order[missing_order] <-
        length(fa_levels) +
        seq_len(
          sum(missing_order)
        )
    }
    
    
    # 相同脂肪酸下，按照数据首次出现顺序排列
    level_information <- data.frame(
      Label = observed_labels,
      Base_order = base_order,
      Appearance_order = seq_along(observed_labels),
      stringsAsFactors = FALSE
    )
    
    
    level_information <- level_information[
      order(
        level_information$Base_order,
        level_information$Appearance_order
      ),
      ,
      drop = FALSE
    ]
    
    
    # 默认按照 fa_levels 顺序排列
    final_levels <- level_information$Label
    
    
    # 如果选择 reverse，则倒序排列
    if (order_direction == "reverse") {
      final_levels <- rev(final_levels)
    }
    
    
    # 设置 factor
    data[[predictor_col]] <- factor(
      data[[predictor_col]],
      levels = final_levels
    )
  }
  
  
  return(data)
}

# 修改靶向脂肪酸
recode_fatty_target <- function(data, var) {
  # 确保输入的列名存在
  if (!var %in% colnames(data)) {
    stop(paste("Column", var, "not found in the data."))
  }
  
  # 定义脂肪酸名称映射
  fa_mapping <- list(
    "Myristic.acid" = "C14:0",
    "Palmitoleic.acid" = "C16:1 n-7",
    "Alpha_Linolenic.acid" = "C18:3 n-3",
    "Linoleic.acid" = "C18:2 n-6",
    "Eicosapentaenoic.acid" = "C20:5 n-3",
    "Arachidonic.acid" = "C20:4 n-6",
    "Docosahexaenoic.acid" = "C22:6 n-3",
    "Docosapentaenoic.acid" = "C22:5 n-3",
    "Adrenic.acid" = "C22:4 n-6",
    "Oleic.acid" = "C18:1 n-9",
    "LA_ALA_ratio_z"     = "LA/ALA",
    "AA_EPA_DHA_ratio_z" = "AA/(EPA+DHA)"
    
  )
  
  # 应用智能重新编码
  for (fa_name in names(fa_mapping)) {
    data[[var]] <- ifelse(grepl(fa_name, data[[var]]), 
                          fa_mapping[[fa_name]], 
                          data[[var]])
  }
  
  # 将 Predictor 列转换为因子，并指定顺序
  levels_original <- c("C14:0", "C16:1 n-7","C18:1 n-9",
                       "C18:3 n-3","C20:5 n-3","C22:5 n-3","C22:6 n-3",
                       "C18:2 n-6","C20:4 n-6","C22:4 n-6", "LA/ALA", "AA/(EPA+DHA)")
  
  # 倒序排列
  data[[var]] <- factor(data[[var]],  levels = rev(levels_original))
  
  return(data)
}

# 修改F0骨量名
recode_AUC_Bone_enhanced <- function(data, outcome_col = "Outcome") {
  
  # 变量名映射：AUC 和非 AUC 会先统一去掉后缀，再映射
  outcome_mapping <- c(
    # Bone outcomes
    "WBTOT_BMD" = "Whole Body BMD",
    "Spine_BMD" = "Spine BMD",
    "TOT_BMD"   = "Lumbar Spine BMD",
    "HTOT_BMD"  = "Total Hip BMD",
    "NECK_BMD"  = "Femoral Neck BMD",
    
    # Fat outcomes
    "WBTOT_PFAT"   = "Whole Body Fat %",
    "TRUNK_PFAT"   = "Trunk Fat %",
    "ANDROID_PFAT" = "Android Fat %",
    "GYNOID_PFAT"  = "Gynoid Fat %",
    "AGRatio" = "A/G Ratio", #"Android-to-Gynoid Fat Ratio",
    "FMI"  = "Fat Mass Index",
    
    
    # Muscle-related outcomes
    "ASM"  = "ASM", #"Appendicular Skeletal Muscle Mass",
    "ASMI"  = "ASMI",#"Appendicular Skeletal Muscle Mass Index",
    "ASM_FM"  = "ASM/FM Ratio", #"Appendicular Muscle-to-Fat Mass Ratio",
    "BMC_FM" = "BMC/FM Ratio", #"Whole Body BMC-to-Fat Mass Ratio",
    "LeanFatRatio" = "FFM/FM Ratio", #"Fat-Free-to-Fat Mass Ratio",
    
    "TBFFI" = "Whole Body Fat-Free Mass Index",
    "TBSMI" = "Whole Body Lean Index",
    "ASM_weight_ratio" = "Appendicular Skeletal Muscle Mass-to-Weight Ratio"
  )
  
  smart_recode <- function(x) {
    if (is.na(x)) return(NA_character_)
    
    # 关键：去掉 _AUC_z、_AUC、_z
    base <- x %>%
      as.character() %>%
      sub("_AUC_z$", "", ., ignore.case = TRUE) %>%
      sub("_AUC$", "", ., ignore.case = TRUE) %>%
      sub("_z$", "", ., ignore.case = TRUE)
    
    if (base %in% names(outcome_mapping)) {
      return(outcome_mapping[[base]])
    } else {
      return(base)
    }
  }
  
  data[[outcome_col]] <- vapply(
    data[[outcome_col]],
    smart_recode,
    FUN.VALUE = character(1),
    USE.NAMES = FALSE
  )
  
  # 设置推荐显示顺序
  valid_levels <- c(
    "Whole Body Fat %",
    "Trunk Fat %",
    "Android Fat %",
    "Gynoid Fat %",
    "A/G Ratio",
    "Fat Mass Index",
    
    "Whole Body BMD",
    "Spine BMD", 
    "Lumbar Spine BMD",
    "Total Hip BMD",
    "Femoral Neck BMD",
    
    "ASM",
    "ASMI",
    
    "BMC/FM Ratio",
    "ASM/FM Ratio",
    "FFM/FM Ratio"
    
  )
  
  data[[outcome_col]] <- factor(
    data[[outcome_col]],
    levels = valid_levels,
    ordered = TRUE
  )
  
  return(data)
}

recode_fatty_G1 <- function(data, var) {
  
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

recode_outcome_G1 <- function(data, outcome_col = "Outcome") {
  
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

recode_fatty_G0 <- function(data, var) {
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

recode_outcome_G0 <- function(data, outcome_col = "Outcome") {
  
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

####数据前处理####
#******标准化
scale_columns <- function(data, cols) {
  for (col in cols) {
    new_col <- paste0(col, "_z")
    data[[new_col]] <- as.numeric(scale(data[[col]], center = TRUE, scale = TRUE))
  }
  return(data)
}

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
#******计算脂肪酸z分平均值
calc_mean_zscore_FAs <- function(data, prefix1 = "F0", prefix2 = "F3") {
  # 找出指定时间点的Z分数列
  cols1 <- grep(paste0("^", prefix1, ".*_z$"), colnames(data), value = TRUE)
  cols2 <- grep(paste0("^", prefix2, ".*_z$"), colnames(data), value = TRUE)
  
  # 去掉前缀，只保留脂肪酸名部分
  names1 <- sub(paste0("^", prefix1), "", cols1)
  names2 <- sub(paste0("^", prefix2), "", cols2)
  
  # 找出共有脂肪酸
  common_names <- intersect(names1, names2)
  
  # 为每个共有脂肪酸计算Z分数均值
  for (name in common_names) {
    col1 <- paste0(prefix1, name)
    col2 <- paste0(prefix2, name)
    mean_col <- paste0("Mean", name)  # 新变量名，如 Mean_RBC14_0_Z
    
    data[[mean_col]] <- rowMeans(
      data[, c(col1, col2)], 
      na.rm = TRUE
    )
  }
  
  return(data)
}

#******对结果进行格式化
# 固定保留小数位数
format_fixed <- function(x, digits) {
  
  result <- rep(NA_character_, length(x))
  
  result[!is.na(x)] <- formatC(
    x[!is.na(x)],
    format = "f",
    digits = digits
  )
  
  result
}

# 格式化P值
format_p_value <- function(x) {
  
  result <- rep(NA_character_, length(x))
  
  result[
    !is.na(x) & x < 0.001
  ] <- "<0.001"
  
  result[
    !is.na(x) & x >= 0.001
  ] <- formatC(
    x[!is.na(x) & x >= 0.001],
    format = "f",
    digits = 3
  )
  
  result
}

####计算新变量####
#******计算AUC
calculate_auc_slope <- function(prefixes = c("F0", "F2", "F3", "F4"), 
                                data, 
                                base_names,
                                age_suffix = "age") {
  
  Metabolites_target_AUC_slope <- data.frame(ID = data$ID)
  
  for (metab in base_names) {
    
    metab_vars <- paste0(prefixes, metab)
    
    # 动态生成 age 变量名
    age_vars <- paste0(prefixes, age_suffix)
    
    if (all(metab_vars %in% names(data)) && all(age_vars %in% names(data))) {
      
      auc_values <- numeric(nrow(data))
      slope_values <- numeric(nrow(data))
      
      for (i in 1:nrow(data)) {
        
        ages <- unlist(data[i, age_vars])
        values <- unlist(data[i, metab_vars])
        
        if (any(is.na(ages)) || any(is.na(values))) {
          auc_values[i] <- NA
          slope_values[i] <- NA
        } else {
          auc_values[i] <- trapz(ages, values)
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
process_glm <- function(X, Y, data, covariates = NULL, gender_label) {
  
  gender_forest_data <- data.frame()
  
  # 给变量名加反引号，处理空格、特殊符号
  bt <- function(x) paste0("`", x, "`")
  
  for (x in X) {
    for (y in Y) {
      
      # 构建公式
      rhs_vars <- c(x, covariates)
      
      formula <- as.formula(
        paste(
          bt(y), "~",
          paste(bt(rhs_vars), collapse = " + ")
        )
      )
      
      model <- glm(formula, data = data, family = gaussian())
      
      coef_df <- as.data.frame(summary(model)$coefficients)
      coef_df$Term <- rownames(coef_df)
      
      # 用 model.matrix 的 assign 属性定位属于 x 的系数
      mm <- model.matrix(model)
      assign_vec <- attr(mm, "assign")
      term_labels <- attr(terms(model), "term.labels")
      
      # term_labels 里变量名可能是 `变量名`
      term_labels_clean <- gsub("^`|`$", "", term_labels)
      
      x_term_id <- which(term_labels_clean == x)
      
      if (length(x_term_id) == 0) next
      
      x_coef_terms <- colnames(mm)[assign_vec == x_term_id]
      
      coef_x <- coef_df[
        coef_df$Term %in% x_coef_terms,
        ,
        drop = FALSE
      ]
      
      if (nrow(coef_x) == 0) next
      
      coef_x$Outcome   <- y
      coef_x$Predictor <- x
      
      # 提取分类变量的 level
      prefix <- term_labels[x_term_id]
      coef_x$Level <- sub(
        pattern = paste0("^", gsub("([][{}()+*^$.|\\\\?\\-])", "\\\\\\1", prefix)),
        replacement = "",
        x = coef_x$Term
      )
      
      coef_x$Level <- ifelse(
        coef_x$Level == "",
        "Continuous",
        coef_x$Level
      )
      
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
      
      # ========= 运行模型 =========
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

# 总体人群中介分析
process_FA_protein_DXA_mediation_overall <- function(
    path_df,
    data,
    Y_fat,
    Y_lean1,
    Y_lean2,
    cov_protein = NULL,
    cov_fat = NULL,
    cov_lean = NULL,
    cov_lean2 = NULL,
    sims = 5000,
    boot = TRUE,
    control_value = 0,
    treat_value = 1,
    min_n = 30,
    adjust_fdr = TRUE,
    seed = 0920,
    verbose = TRUE
) {
  
  # 0. 检查R包

  if (!requireNamespace("dplyr", quietly = TRUE)) {
    stop("请先安装 dplyr：install.packages('dplyr')")
  }
  
  if (!requireNamespace("mediation", quietly = TRUE)) {
    stop("请先安装 mediation：install.packages('mediation')")
  }
  
  
  # 1. 内部辅助函数

  # 给变量名加反引号，避免变量名中存在特殊符号
  bt <- function(x) {
    paste0("`", x, "`")
  }
  
  
  # 提取线性模型系数
  get_coef <- function(model, variable, column) {
    
    coef_table <- summary(model)$coefficients
    
    if (variable %in% rownames(coef_table)) {
      return(as.numeric(coef_table[variable, column]))
    }
    
    variable_backtick <- paste0("`", variable, "`")
    
    if (variable_backtick %in% rownames(coef_table)) {
      return(as.numeric(coef_table[variable_backtick, column]))
    }
    
    NA_real_
  }
  
  
  # 提取mediation结果
  get_med <- function(object, name) {
    
    if (name %in% names(object)) {
      return(object[[name]])
    }
    
    NA_real_
  }
  
  
  # 提取置信区间
  get_ci_value <- function(object, name, index) {
    
    ci <- get_med(object, name)
    
    if (
      length(ci) >= index &&
      !is.na(ci[index])
    ) {
      return(as.numeric(ci[index]))
    }
    
    NA_real_
  }
  
  
  # 创建失败记录
  make_failure <- function(
    exposure,
    mediator,
    outcome,
    stage,
    error_message,
    N = NA_integer_
  ) {
    
    data.frame(
      Gender = "All",
      Exposure = exposure,
      Mediator = mediator,
      Outcome = outcome,
      N = N,
      Stage = stage,
      Error = error_message,
      stringsAsFactors = FALSE
    )
  }
  
  
  # 显示运行进度
  show_progress <- function(
    i,
    n,
    exposure,
    mediator,
    outcome,
    bar_width = 30
  ) {
    
    percent <- i / n
    n_done <- floor(percent * bar_width)
    
    progress_bar <- paste0(
      strrep("=", n_done),
      strrep("-", bar_width - n_done)
    )
    
    cat(
      "\r",
      sprintf(
        "[%d/%d | %5.1f%%] [%s] All | FA: %s | Protein: %s | DXA: %s",
        i,
        n,
        percent * 100,
        progress_bar,
        exposure,
        mediator,
        outcome
      ),
      sep = ""
    )
    
    flush.console()
  }
  
  
  # 显示错误信息
  show_error <- function(
    i,
    n,
    stage,
    exposure,
    mediator,
    outcome,
    error_message
  ) {
    
    cat(
      "\n\n",
      "[ERROR ", i, "/", n, "] ", stage, "\n",
      "Population: All\n",
      "FA: ", exposure, "\n",
      "Protein: ", mediator, "\n",
      "DXA: ", outcome, "\n",
      "原因: ", error_message, "\n\n",
      sep = ""
    )
    
    flush.console()
  }
  
  
  # 根据结局变量获取结局类型和协变量
  get_outcome_information <- function(outcome) {
    
    if (outcome %in% Y_fat) {
      return(
        list(
          type = "Fat",
          covariates = cov_fat
        )
      )
    }
    
    if (outcome %in% Y_lean1) {
      return(
        list(
          type = "Lean/BMD",
          covariates = cov_lean
        )
      )
    }
    
    if (outcome %in% Y_lean2) {
      return(
        list(
          type = "LeanFatRatio",
          covariates = cov_lean2
        )
      )
    }
    
    list(
      type = NA_character_,
      covariates = NULL
    )
  }
  
  
  # 安全运行lm模型
  fit_lm_safely <- function(formula, data) {
    
    error_message <- NULL
    
    model <- tryCatch(
      stats::lm(
        formula = formula,
        data = data
      ),
      error = function(e) {
        error_message <<- conditionMessage(e)
        NULL
      }
    )
    
    list(
      model = model,
      error = error_message
    )
  }
  
  
  # 2. 检查输入数据

  if (!is.data.frame(path_df)) {
    stop("path_df 必须是data.frame或tibble。")
  }
  
  if (!is.data.frame(data)) {
    stop("data 必须是data.frame或tibble。")
  }
  
  required_path_columns <- c(
    "FA",
    "Protein",
    "DXA"
  )
  
  missing_path_columns <- setdiff(
    required_path_columns,
    names(path_df)
  )
  
  if (length(missing_path_columns) > 0) {
    
    stop(
      paste0(
        "path_df缺少以下列：",
        paste(missing_path_columns, collapse = ", ")
      )
    )
  }
  
  
  # 3. 整理候选中介路径

  mediation_pairs <- path_df |>
    dplyr::transmute(
      Exposure = as.character(FA),
      Mediator = as.character(Protein),
      Outcome = as.character(DXA)
    ) |>
    dplyr::filter(
      !is.na(Exposure),
      !is.na(Mediator),
      !is.na(Outcome),
      Exposure != "",
      Mediator != "",
      Outcome != ""
    ) |>
    dplyr::distinct()
  
  mediation_pairs <- data.frame(
    Gender = "All",
    mediation_pairs,
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
  
  if (nrow(mediation_pairs) == 0) {
    stop("path_df中没有有效的候选中介组合。")
  }
  
  n_pairs <- nrow(mediation_pairs)
  
  
  # 4. 显示分析设置

  if (verbose) {
    
    cat(
      "\n",
      "FA → Protein → DXA mediation analysis\n",
      "分析人群：All\n",
      "候选中介组合：", n_pairs, "\n",
      "Bootstrap：", boot, "\n",
      "sims：", sims, "\n",
      "control.value：", control_value, "\n",
      "treat.value：", treat_value, "\n",
      "seed：", seed, "\n\n",
      sep = ""
    )
  }
  
  
  # 5. 循环进行中介分析

  results <- vector(
    mode = "list",
    length = n_pairs
  )
  
  failed <- vector(
    mode = "list",
    length = n_pairs
  )
  
  
  for (i in seq_len(n_pairs)) {
    
    x <- mediation_pairs$Exposure[i]
    m <- mediation_pairs$Mediator[i]
    y <- mediation_pairs$Outcome[i]
    
    if (verbose) {
      show_progress(
        i = i,
        n = n_pairs,
        exposure = x,
        mediator = m,
        outcome = y
      )
    }
    
    
    # 5.1 识别结局类型及对应协变量

    outcome_information <- get_outcome_information(y)
    
    outcome_type <- outcome_information$type
    cov_M <- cov_protein
    cov_Y <- outcome_information$covariates
    
    
    if (is.na(outcome_type)) {
      
      error_message <- paste0(
        "无法识别Outcome类型。该变量未包含在",
        "Y_fat、Y_lean1或Y_lean2中。"
      )
      
      failed[[i]] <- make_failure(
        exposure = x,
        mediator = m,
        outcome = y,
        stage = "Outcome type",
        error_message = error_message
      )
      
      if (verbose) {
        show_error(
          i = i,
          n = n_pairs,
          stage = "Outcome type",
          exposure = x,
          mediator = m,
          outcome = y,
          error_message = error_message
        )
      }
      
      next
    }
    
    
    if (is.null(cov_M)) {
      
      error_message <- paste0(
        "未提供FA → Protein模型的协变量。",
        "如果不调整协变量，请设置cov_protein = character(0)。"
      )
      
      failed[[i]] <- make_failure(
        exposure = x,
        mediator = m,
        outcome = y,
        stage = "Mediator covariates",
        error_message = error_message
      )
      
      if (verbose) {
        show_error(
          i = i,
          n = n_pairs,
          stage = "Mediator covariates",
          exposure = x,
          mediator = m,
          outcome = y,
          error_message = error_message
        )
      }
      
      next
    }
    
    
    if (is.null(cov_Y)) {
      
      error_message <- paste0(
        "未提供FA + Protein → DXA模型的协变量。",
        "如果不调整协变量，请设置对应协变量为character(0)。"
      )
      
      failed[[i]] <- make_failure(
        exposure = x,
        mediator = m,
        outcome = y,
        stage = "Outcome covariates",
        error_message = error_message
      )
      
      if (verbose) {
        show_error(
          i = i,
          n = n_pairs,
          stage = "Outcome covariates",
          exposure = x,
          mediator = m,
          outcome = y,
          error_message = error_message
        )
      }
      
      next
    }
    
    
    # 删除X、M、Y本身，避免重复放入协变量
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
    
    
    # 5.2 检查变量是否存在

    variables_needed <- unique(
      c(
        x,
        m,
        y,
        cov_M,
        cov_Y
      )
    )
    
    missing_variables <- setdiff(
      variables_needed,
      names(data)
    )
    
    
    if (length(missing_variables) > 0) {
      
      error_message <- paste0(
        "总体数据中缺少变量：",
        paste(missing_variables, collapse = ", ")
      )
      
      failed[[i]] <- make_failure(
        exposure = x,
        mediator = m,
        outcome = y,
        stage = "Variable check",
        error_message = error_message
      )
      
      if (verbose) {
        show_error(
          i = i,
          n = n_pairs,
          stage = "Variable check",
          exposure = x,
          mediator = m,
          outcome = y,
          error_message = error_message
        )
      }
      
      next
    }
    
    
    # 5.3 完整病例分析

    analysis_data <- data[
      stats::complete.cases(
        data[, variables_needed, drop = FALSE]
      ),
      variables_needed,
      drop = FALSE
    ]
    
    analysis_data <- droplevels(analysis_data)
    
    N <- nrow(analysis_data)
    
    
    if (N < min_n) {
      
      error_message <- paste0(
        "完整病例样本量过少，N = ",
        N,
        "，低于min_n = ",
        min_n
      )
      
      failed[[i]] <- make_failure(
        exposure = x,
        mediator = m,
        outcome = y,
        stage = "Sample size",
        error_message = error_message,
        N = N
      )
      
      if (verbose) {
        show_error(
          i = i,
          n = n_pairs,
          stage = "Sample size",
          exposure = x,
          mediator = m,
          outcome = y,
          error_message = error_message
        )
      }
      
      next
    }
    
    
    # 5.4 检查X、M、Y是否存在足够变异

    if (
      length(unique(analysis_data[[x]])) < 2 ||
      length(unique(analysis_data[[m]])) < 2 ||
      length(unique(analysis_data[[y]])) < 2
    ) {
      
      error_message <- "X、M或Y在当前完整病例中没有足够变异。"
      
      failed[[i]] <- make_failure(
        exposure = x,
        mediator = m,
        outcome = y,
        stage = "Variation check",
        error_message = error_message,
        N = N
      )
      
      if (verbose) {
        show_error(
          i = i,
          n = n_pairs,
          stage = "Variation check",
          exposure = x,
          mediator = m,
          outcome = y,
          error_message = error_message
        )
      }
      
      next
    }
    
    
    # 5.5 创建三个模型公式

    # a路径：FA → Protein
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
    
    
    # b路径和直接效应c'：FA + Protein → DXA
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
    
    
    # 总效应c：FA → DXA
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
    
    
    # 5.6 拟合中介模型

    fit_M <- fit_lm_safely(
      formula = formula_M,
      data = analysis_data
    )
    
    
    if (is.null(fit_M$model)) {
      
      failed[[i]] <- make_failure(
        exposure = x,
        mediator = m,
        outcome = y,
        stage = "Mediator model",
        error_message = fit_M$error,
        N = N
      )
      
      if (verbose) {
        show_error(
          i = i,
          n = n_pairs,
          stage = "Mediator model",
          exposure = x,
          mediator = m,
          outcome = y,
          error_message = fit_M$error
        )
      }
      
      next
    }
    
    
    # 5.7 拟合结局模型

    fit_Y <- fit_lm_safely(
      formula = formula_Y,
      data = analysis_data
    )
    
    
    if (is.null(fit_Y$model)) {
      
      failed[[i]] <- make_failure(
        exposure = x,
        mediator = m,
        outcome = y,
        stage = "Outcome model",
        error_message = fit_Y$error,
        N = N
      )
      
      if (verbose) {
        show_error(
          i = i,
          n = n_pairs,
          stage = "Outcome model",
          exposure = x,
          mediator = m,
          outcome = y,
          error_message = fit_Y$error
        )
      }
      
      next
    }
    
    
    # 5.8 拟合总效应模型

    fit_total <- fit_lm_safely(
      formula = formula_total,
      data = analysis_data
    )
    
    
    if (is.null(fit_total$model)) {
      
      failed[[i]] <- make_failure(
        exposure = x,
        mediator = m,
        outcome = y,
        stage = "Total model",
        error_message = fit_total$error,
        N = N
      )
      
      if (verbose) {
        show_error(
          i = i,
          n = n_pairs,
          stage = "Total model",
          exposure = x,
          mediator = m,
          outcome = y,
          error_message = fit_total$error
        )
      }
      
      next
    }
    
    
    model_M <- fit_M$model
    model_Y <- fit_Y$model
    model_total <- fit_total$model
    
    model_M$call$formula <- formula_M
    model_Y$call$formula <- formula_Y
    model_total$call$formula <- formula_total
    
    
    # 5.9 中介效应分析

    mediation_error <- NULL
    
    # 每一条路径使用独立但可重复的随机种子
    set.seed(seed)
    
    mediation_fit <- tryCatch(
      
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
        mediation_error <<- conditionMessage(e)
        NULL
      }
    )
    
    
    if (is.null(mediation_fit)) {
      
      failed[[i]] <- make_failure(
        exposure = x,
        mediator = m,
        outcome = y,
        stage = "Mediation",
        error_message = mediation_error,
        N = N
      )
      
      if (verbose) {
        show_error(
          i = i,
          n = n_pairs,
          stage = "Mediation",
          exposure = x,
          mediator = m,
          outcome = y,
          error_message = mediation_error
        )
      }
      
      next
    }
    
    
    # 5.10 整理结果

    results[[i]] <- data.frame(
      
      Gender = "All",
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
      
      # a路径：X → M
      a_beta = get_coef(
        model = model_M,
        variable = x,
        column = "Estimate"
      ),
      
      a_P = get_coef(
        model = model_M,
        variable = x,
        column = "Pr(>|t|)"
      ),
      
      # b路径：M → Y，控制X
      b_beta = get_coef(
        model = model_Y,
        variable = m,
        column = "Estimate"
      ),
      
      b_P = get_coef(
        model = model_Y,
        variable = m,
        column = "Pr(>|t|)"
      ),
      
      # 总效应c
      c_total_beta = get_coef(
        model = model_total,
        variable = x,
        column = "Estimate"
      ),
      
      c_total_P = get_coef(
        model = model_total,
        variable = x,
        column = "Pr(>|t|)"
      ),
      
      # 直接效应c'
      c_prime_beta = get_coef(
        model = model_Y,
        variable = x,
        column = "Estimate"
      ),
      
      c_prime_P = get_coef(
        model = model_Y,
        variable = x,
        column = "Pr(>|t|)"
      ),
      
      # 平均中介效应
      ACME = as.numeric(
        get_med(
          mediation_fit,
          "d.avg"
        )
      ),
      
      ACME_CI_low = get_ci_value(
        mediation_fit,
        "d.avg.ci",
        1
      ),
      
      ACME_CI_high = get_ci_value(
        mediation_fit,
        "d.avg.ci",
        2
      ),
      
      ACME_P = as.numeric(
        get_med(
          mediation_fit,
          "d.avg.p"
        )
      ),
      
      # 平均直接效应
      ADE = as.numeric(
        get_med(
          mediation_fit,
          "z.avg"
        )
      ),
      
      ADE_CI_low = get_ci_value(
        mediation_fit,
        "z.avg.ci",
        1
      ),
      
      ADE_CI_high = get_ci_value(
        mediation_fit,
        "z.avg.ci",
        2
      ),
      
      ADE_P = as.numeric(
        get_med(
          mediation_fit,
          "z.avg.p"
        )
      ),
      
      # 总效应
      Total_effect = as.numeric(
        get_med(
          mediation_fit,
          "tau.coef"
        )
      ),
      
      Total_CI_low = get_ci_value(
        mediation_fit,
        "tau.ci",
        1
      ),
      
      Total_CI_high = get_ci_value(
        mediation_fit,
        "tau.ci",
        2
      ),
      
      Total_P = as.numeric(
        get_med(
          mediation_fit,
          "tau.p"
        )
      ),
      
      # 中介比例
      Prop_mediated = as.numeric(
        get_med(
          mediation_fit,
          "n.avg"
        )
      ),
      
      Prop_CI_low = get_ci_value(
        mediation_fit,
        "n.avg.ci",
        1
      ),
      
      Prop_CI_high = get_ci_value(
        mediation_fit,
        "n.avg.ci",
        2
      ),
      
      Prop_P = as.numeric(
        get_med(
          mediation_fit,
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
        "] All | ",
        x,
        " → ",
        m,
        " → ",
        y,
        " | N=",
        N,
        " | ACME=",
        signif(results[[i]]$ACME, 4),
        " | P=",
        signif(results[[i]]$ACME_P, 3),
        "\n",
        sep = ""
      )
    }
  }
  
  
  if (verbose) {
    cat("\n")
  }
  
  
  # 6. 合并所有结果

  mediation_results <- dplyr::bind_rows(results)
  failed_results <- dplyr::bind_rows(failed)
  
  
  if (nrow(mediation_results) == 0) {
    
    warning(
      "没有成功完成的中介分析，请查看返回结果中的$failed。"
    )
    
    return(
      list(
        pairs = mediation_pairs,
        results = mediation_results,
        significant = data.frame(),
        FDR_significant = data.frame(),
        failed = failed_results
      )
    )
  }
  
  
  # 7. FDR校正

  if (adjust_fdr) {
    
    mediation_results <- mediation_results |>
      # dplyr::group_by(
      #   Gender,
      #   Exposure,
      #   Outcome
      # ) |>
      dplyr::mutate(
        
        # 每个FA–Outcome组合内，对所有候选蛋白进行校正
        ACME_FDR = stats::p.adjust(
          ACME_P,
          method = "BH"
        ),
        
        b_FDR = stats::p.adjust(
          b_P,
          method = "BH"
        )
      ) |>
      dplyr::ungroup()
    
  } else {
    
    mediation_results$ACME_FDR <-
      mediation_results$ACME_P
    
    mediation_results$b_FDR <-
      mediation_results$b_P
  }
  
  
  # 8. 标记并排序结果

  mediation_results <- mediation_results |>
    dplyr::mutate(
      
      ACME_significance = dplyr::case_when(
        
        !is.na(ACME_FDR) &
          ACME_FDR < 0.05 ~
          "FDR < 0.05",
        
        !is.na(ACME_P) &
          ACME_P < 0.05 ~
          "P < 0.05 only",
        
        TRUE ~
          "P >= 0.05"
      )
    ) |>
    dplyr::arrange(
      Exposure,
      Outcome,
      ACME_P
    )
  
  
  mediation_significant <- mediation_results |>
    dplyr::filter(
      !is.na(ACME_P),
      ACME_P < 0.05
    )
  
  
  mediation_FDR_significant <- mediation_results |>
    dplyr::filter(
      !is.na(ACME_FDR),
      ACME_FDR < 0.05
    )
  
  
  # 9. 输出运行汇总

  if (verbose) {
    
    cat(
      "\nMediation analysis finished\n",
      "Population：All\n",
      "seed：", seed, "\n",
      "候选组合：", nrow(mediation_pairs), "\n",
      "成功模型：", nrow(mediation_results), "\n",
      "失败模型：", nrow(failed_results), "\n",
      "ACME P < 0.05：", nrow(mediation_significant), "\n",
      "ACME FDR < 0.05：",
      nrow(mediation_FDR_significant),
      "\n",
      sep = ""
    )
  }
  
  
  # 10. 返回结果

  return(
    list(
      pairs = mediation_pairs,
      results = mediation_results,
      significant = mediation_significant,
      FDR_significant = mediation_FDR_significant,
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
      plot.margin = ggplot2::margin(
        t = 0,
        r = 0,
        b = 0,
        l = 0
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
      
      plot.margin = ggplot2::margin(
        t = 0,
        r = 0,
        b = 0,
        l = 0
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
####可视化函数####
plot_forest <- function(data, x_title, title, model1, model2, colors = c("#2E86AB", "#A23B72"),
                        outcome_wrap_width = 22, facet_nrow = NULL, facet_ncol = NULL) {
  
  # 计算缩放比例
  m1_median <- median(abs(data$Estimate[data$Model == model1]), na.rm = TRUE)
  m2_median <- median(abs(data$Estimate[data$Model == model2]), na.rm = TRUE)
  scale_factor <- m2_median / m1_median
  
  # 缩放第二个模型
  data <- data %>%
    mutate(
      Estimate_scaled = ifelse(Model == model2, Estimate / scale_factor, Estimate),
      CI_low_scaled   = ifelse(Model == model2, CI_low / scale_factor, CI_low),
      CI_high_scaled  = ifelse(Model == model2, CI_high / scale_factor, CI_high)
    )
  
  # Predictor 顺序
  predictor_levels <- levels(factor(data$Predictor))
  n_predictors <- length(predictor_levels)
  
  # 自动生成颜色向量，名字对应模型
  model_colors <- setNames(colors, c(model1, model2))
  
  # 绘图
  p <- ggplot(
    data, 
    aes(
      x = Predictor, 
      y = Estimate_scaled, 
      ymin = CI_low_scaled, 
      ymax = CI_high_scaled,
      color = Model,
      fill = Model
    )
  ) +
    geom_hline(yintercept = 0, linetype = "dotted", color = "gray20", linewidth = 0.3) +
    geom_vline(xintercept = seq(1.5, n_predictors - 0.5, by = 1),
               linetype = "dashed", color = "gray20", linewidth = 0.3) +
    geom_pointrange(position = position_dodge(width = 0.6), size = 0.8, fatten = 1.2) +
    coord_flip() +
    facet_wrap(
      ~ Gender + Outcome,
      nrow = facet_nrow,
      ncol = facet_ncol,
      labeller = labeller(
        Outcome = label_wrap_gen(width = outcome_wrap_width)
      )
    ) +
    scale_color_manual(values = model_colors, name = "Model") +
    scale_fill_manual(values = model_colors, name = "Model") +
    scale_y_continuous(
      name = paste0(substr(model1, 1, 3), " Estimate (95% CI)"),
      sec.axis = sec_axis(~ . * scale_factor, name = paste0(substr(model2, 1, 3), " Estimate (95% CI)"))
    ) +
    labs(x = x_title, title = title) +
    theme_bw(base_size = 12) +
    theme(
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      panel.background = element_rect(fill = "white"),
      strip.text = element_text(
        face = "bold",
        size = 10,
        color = "black",
        lineheight = 0.9
      ),
      axis.text.y = element_markdown(size = 10, color = "black"),
      axis.text.x = element_text(size = 9, color = "black"),
      axis.text.x.top = element_text(size = 9, color = "black",angle = 45, vjust = 0.5),
      axis.title = element_text(size = 11, face = "bold"),
      axis.title.y = element_text(size = 12, face = "bold"),
      #axis.title.y.right = element_text(color = model_colors[2]),
      #axis.title.y.left = element_text(color = model_colors[1]),
      legend.title = element_text(face = "bold", size = 10),
      legend.position = "bottom",
      legend.key = element_rect(fill = "white"),
      legend.direction = "horizontal", 
      legend.text = element_text(size = 9),
      legend.spacing = unit(0.1, "cm"),
      strip.background = element_rect(fill = "#EAF0F6", color = "grey50", size = 0.5),
      panel.border = element_rect(color = "grey50", fill = NA, size = 0.5),
      panel.spacing = unit(2.0, "lines"),
      plot.margin = unit(c(0.5, 0.6, 0, 0.3), "cm"),# 上、右、下、左的边距
      plot.title = element_text(
        face = "bold",
        size = 16,
        color = "black",
        hjust = 0   
      )
    ) +
    geom_text(
      aes(label = ifelse(P_value < 0.05, "*", "")),
      position = position_dodge(width = 0.6),
      hjust = -0.8, color = "red", size = 4, fontface = "bold"
    )+
    guides(
      color = guide_legend(override.aes = list(
        size = 0.3,
        linewidth = 0.5,
        pointsize = 1
      )),
      fill = guide_legend(override.aes = list(
        size = 0.3,
        linewidth = 0.5,
        pointsize = 1
      ))
    ) 
  
  return(p)
}


plot_forest_elegant <- function(data, x_title, title, model1, model2, 
                                colors = c("#1A365D", "#C53030"),
                                outcome_wrap_width = 22, 
                                facet_nrow = NULL, 
                                facet_ncol = NULL) {
  
  # 1. 计算缩放比例
  m1_median <- median(abs(data$Estimate[data$Model == model1]), na.rm = TRUE)
  m2_median <- median(abs(data$Estimate[data$Model == model2]), na.rm = TRUE)
  scale_factor <- m2_median / m1_median
  
  # 2. 缩放第二个模型
  data <- data %>%
    mutate(
      Estimate_scaled = ifelse(Model == model2, Estimate / scale_factor, Estimate),
      CI_low_scaled   = ifelse(Model == model2, CI_low / scale_factor, CI_low),
      CI_high_scaled  = ifelse(Model == model2, CI_high / scale_factor, CI_high)
    )
  
  # 3. Predictor 顺序和交替底色
  data$Predictor <- factor(data$Predictor)
  predictor_levels <- levels(data$Predictor)
  n_predictors <- length(predictor_levels)
  
  bg_data <- data.frame(
    xmin = seq(0.5, n_predictors - 0.5, by = 2),
    xmax = seq(1.5, n_predictors + 0.5, by = 2)
  )
  bg_data$xmax[bg_data$xmax > n_predictors + 0.5] <- n_predictors + 0.5
  
  model_colors <- setNames(colors, c(model1, model2))
  
  # 4. 绘图
  p <- ggplot(data) +
    
    geom_rect(
      data = bg_data,
      aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf),
      fill = "#c8d0db",
      alpha = 0.5,
      inherit.aes = FALSE
    ) +
    
    geom_hline(
      yintercept = 0,
      linetype = "twodash",
      color = "#94A3B8",
      linewidth = 0.4
    ) +
    
    aes(
      x = Predictor, 
      y = Estimate_scaled, 
      ymin = CI_low_scaled, 
      ymax = CI_high_scaled,
      color = Model,
      fill = Model
    ) +
    
    geom_pointrange(
      position = position_dodge(width = 0.6),
      size = 0.5,
      fatten = 4.5,
      shape = 21,
      stroke = 1.2
    ) +
    
    # 关键修改 1：关闭裁剪，避免星号显示不全
    coord_flip(clip = "off") +
    
    facet_wrap(
      ~ Gender + Outcome,
      nrow = facet_nrow,
      ncol = facet_ncol,
      labeller = labeller(
        Outcome = label_wrap_gen(width = outcome_wrap_width)
      )
    ) +
    
    scale_color_manual(values = model_colors, name = "") +
    scale_fill_manual(values = model_colors, name = "") +
    
    # 关键修改 2：右侧多留空间给星号
    scale_y_continuous(
      name = paste0(substr(model1, 1, 3), " Estimate (95% CI)"),
      sec.axis = sec_axis(
        ~ . * scale_factor,
        name = paste0(substr(model2, 1, 3), " Estimate (95% CI)")
      ),
      expand = expansion(mult = c(0.08, 0.25))
    ) +
    
    labs(
      x = x_title,
      title = title,
      subtitle = NULL
    ) +
    
    theme_classic(base_size = 12) +
    
    theme(
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      
      strip.background = element_blank(), 
      strip.text = element_text(
        face = "bold",
        size = 12,
        color = "#1E293B",
        lineheight = 1.2,
        hjust = 0.5,
        margin = margin(b = 10, t = 5)
      ),
      
      axis.line = element_line(color = "#CBD5E1", linewidth = 0.5),
      axis.text.y = ggtext::element_markdown(size = 10, color = "#334155"),
      axis.text.x = element_text(size = 9, color = "#64748B"),
      axis.text.x.top = element_text(
        size = 9,
        color = "#64748B",
        angle = 30,
        vjust = 0.5,
        hjust = 0
      ),
      axis.title = element_text(size = 14, face = "bold", color = "#1E293B"),
      axis.title.x.bottom = element_text(margin = margin(t = 18)),
      axis.title.x.top = element_text(margin = margin(b = 18)),
      
      legend.position = "bottom",
      legend.direction = "horizontal", 
      legend.text = element_text(size = 9.5, color = "#334155", face = "bold"),
      legend.margin = margin(b = 10),
      
      panel.spacing = unit(2, "lines"),
      
      # 关键修改 3：右边距加大，避免星号被整体画布裁剪
      plot.margin = unit(c(0.8, 1.8, 0.5, 0.5), "cm"),
      
      plot.title = element_text(
        face = "bold",
        size = 20,
        color = "#0F172A",
        hjust = 0,
        margin = margin(b = 4)
      ),
      plot.subtitle = element_text(
        size = 11,
        color = "#64748B",
        hjust = 0,
        margin = margin(b = 20)
      )
    ) +
    
    # 显著性星号
    geom_text(
      aes(
        y = CI_high_scaled,
        label = ifelse(P_value < 0.05, "*", "")
      ),
      position = position_dodge(width = 0.6),
      hjust = -0.15,
      vjust = 0.7,
      color = "#DC2626",
      size = 6,
      fontface = "bold"
    ) +
    
    guides(
      color = guide_legend(
        override.aes = list(size = 0.8, fatten = 3.5, stroke = 1)
      ),
      fill = guide_legend(
        override.aes = list(size = 0.8, fatten = 3.5, stroke = 1)
      )
    )
  
  return(p)
}

plot_forest_elegant <- function(data, x_title, title = NULL, model1, model2, 
                                colors = c("#1A365D", "#C53030"),
                                outcome_wrap_width = 22, 
                                facet_nrow = NULL, 
                                facet_ncol = NULL,
                                show_legend = TRUE,   
                                show_title = TRUE) {  # 新增：是否显示大标题
  
  # 1. 计算缩放比例
  m1_median <- median(abs(data$Estimate[data$Model == model1]), na.rm = TRUE)
  m2_median <- median(abs(data$Estimate[data$Model == model2]), na.rm = TRUE)
  scale_factor <- m2_median / m1_median
  
  # 2. 缩放第二个模型
  data <- data %>%
    mutate(
      Estimate_scaled = ifelse(Model == model2, Estimate / scale_factor, Estimate),
      CI_low_scaled   = ifelse(Model == model2, CI_low / scale_factor, CI_low),
      CI_high_scaled  = ifelse(Model == model2, CI_high / scale_factor, CI_high)
    )
  
  # 3. Predictor 顺序和交替底色
  data$Predictor <- factor(data$Predictor)
  predictor_levels <- levels(data$Predictor)
  n_predictors <- length(predictor_levels)
  
  bg_data <- data.frame(
    xmin = seq(0.5, n_predictors - 0.5, by = 2),
    xmax = seq(1.5, n_predictors + 0.5, by = 2)
  )
  bg_data$xmax[bg_data$xmax > n_predictors + 0.5] <- n_predictors + 0.5
  
  model_colors <- setNames(colors, c(model1, model2))
  
  # 4. 绘图
  p <- ggplot(data) +
    geom_rect(
      data = bg_data,
      aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf),
      fill = "#c8d0db",
      alpha = 0.3, # 稍微调淡一点，合并后更优雅
      inherit.aes = FALSE
    ) +
    geom_hline(
      yintercept = 0,
      linetype = "twodash",
      color = "#94A3B8",
      linewidth = 0.4
    ) +
    aes(
      x = Predictor, 
      y = Estimate_scaled, 
      ymin = CI_low_scaled, 
      ymax = CI_high_scaled,
      color = Model,
      fill = Model
    ) +
    geom_pointrange(
      position = position_dodge(width = 0.6),
      size = 0.4, # 稍微减小尺寸，合并后不会显得太粗糙
      fatten = 4,
      shape = 21,
      stroke = 1.0
    ) +
    coord_flip(clip = "off") +
    facet_wrap(
      ~ Gender + Outcome,
      nrow = facet_nrow,
      ncol = facet_ncol,
      labeller = labeller(
        Outcome = label_wrap_gen(width = outcome_wrap_width)
      )
    ) +
    scale_color_manual(values = model_colors, name = "") +
    scale_fill_manual(values = model_colors, name = "") +
    scale_y_continuous(
      name = paste0(substr(model1, 1, 3), " Estimate (95% CI)"),
      sec.axis = sec_axis(
        ~ . * scale_factor,
        name = paste0(substr(model2, 1, 3), " Estimate (95% CI)")
      ),
      expand = expansion(mult = c(0.08, 0.25))
    ) +
    labs(
      x = x_title,
      title = if(show_title) title else NULL,
      subtitle = NULL
    ) +
    theme_classic(base_size = 11) + # 略微调小基本字号，合并图更紧凑
    theme(
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      strip.background = element_blank(), 
      strip.text = element_text(face = "bold", size = 11, color = "#1E293B", lineheight = 1.1, margin = margin(b = 8, t = 4)),
      axis.line = element_line(color = "#CBD5E1", linewidth = 0.5),
      axis.text.y = ggtext::element_markdown(size = 9, color = "#334155"),
      axis.text.x = element_text(size = 8, color = "#64748B"),
      axis.text.x.top = element_text(size = 8, color = "#64748B", angle = 30, vjust = 0.5, hjust = 0),
      axis.title = element_text(size = 12, face = "bold", color = "#1E293B"),
      axis.title.x.bottom = element_text(margin = margin(t = 12)),
      axis.title.x.top = element_text(margin = margin(b = 12)),
      panel.spacing = unit(1.5, "lines"),
      plot.margin = unit(c(0.5, 1.5, 0.5, 0.5), "cm"),
      plot.title = element_text(face = "bold", size = 16, color = "#0F172A", margin = margin(b = 4))
    ) +
    geom_text(
      aes(y = CI_high_scaled, label = ifelse(P_value < 0.05, "*", "")),
      position = position_dodge(width = 0.6),
      hjust = -0.15, vjust = 0.7, color = "#DC2626", size = 5.5, fontface = "bold"
    ) +
    guides(
      color = guide_legend(override.aes = list(size = 0.8, fatten = 3.5, stroke = 1)),
      fill = guide_legend(override.aes = list(size = 0.8, fatten = 3.5, stroke = 1))
    )
  
  # 控制图例显示
  if (!show_legend) {
    p <- p + theme(legend.position = "none")
  } else {
    p <- p + theme(legend.position = "bottom", legend.direction = "horizontal",
                   legend.text = element_text(size = 10, color = "#334155", face = "bold"),
                   legend.margin = margin(t = 10, b = 10))
  }
  
  return(p)
}

plot_forest_elegant_gender <- function(
    data,
    x_title = "Fatty acid",
    title = NULL,
    
    # auto：自动判断；gender：女性/男性；overall：总体人群
    analysis_mode = c("auto", "gender", "overall"),
    
    colors = c(
      "Female" = "#EC4899",
      "Male"   = "#2563EB"
    ),
    
    overall_color = "#2F6F89",
    
    # 可选：指定脂肪酸显示顺序
    predictor_order = NULL,
    
    outcome_wrap_width = 22,
    facet_nrow = NULL,
    facet_ncol = NULL,
    
    p_cutoff = 0.05,
    point_size = 2.6,
    star_size = 4.2,
    
    # NULL表示：分性别时显示，总体分析时不显示
    show_legend = NULL,
    show_title = TRUE
) {
  
  # 0. 检查程序包和变量
  
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("请先安装 ggplot2：install.packages('ggplot2')")
  }
  
  analysis_mode <- match.arg(analysis_mode)
  
  dat <- as.data.frame(data)
  
  required_vars <- c(
    "Predictor",
    "Outcome",
    "Estimate",
    "CI_low",
    "CI_high",
    "P_value"
  )
  
  missing_vars <- setdiff(required_vars, names(dat))
  
  if (length(missing_vars) > 0) {
    stop(
      paste0(
        "数据中缺少以下变量：",
        paste(missing_vars, collapse = ", ")
      )
    )
  }
  
  # 1. 判断总体分析或性别分层分析
  
  overall_labels <- c(
    "all",
    "overall",
    "total",
    "pooled",
    "combined",
    "both sexes",
    "overall population"
  )
  
  female_labels <- c(
    "female",
    "females",
    "woman",
    "women",
    "f"
  )
  
  male_labels <- c(
    "male",
    "males",
    "man",
    "men",
    "m"
  )
  
  if (analysis_mode == "auto") {
    
    if (!"Gender" %in% names(dat)) {
      
      analysis_mode <- "overall"
      
    } else {
      
      gender_original <- tolower(
        trimws(as.character(dat$Gender))
      )
      
      has_overall <- any(
        gender_original %in% overall_labels,
        na.rm = TRUE
      )
      
      has_sex_specific <- any(
        gender_original %in%
          c(female_labels, male_labels),
        na.rm = TRUE
      )
      
      if (has_overall && has_sex_specific) {
        
        stop(
          paste0(
            "数据中同时存在总体和性别分层结果。",
            "请明确设置 analysis_mode = 'overall' ",
            "或 analysis_mode = 'gender'。"
          )
        )
        
      } else if (has_overall) {
        
        analysis_mode <- "overall"
        
      } else if (has_sex_specific) {
        
        analysis_mode <- "gender"
        
      } else {
        
        stop(
          "无法根据 Gender 变量判断分析类型，请手动设置 analysis_mode。"
        )
      }
    }
  }
  
  # 2. 处理总体人群
  
  if (analysis_mode == "overall") {
    
    if ("Gender" %in% names(dat)) {
      
      gender_original <- tolower(
        trimws(as.character(dat$Gender))
      )
      
      overall_rows <- gender_original %in% overall_labels
      sex_specific_rows <- gender_original %in%
        c(female_labels, male_labels)
      
      # 如果同时包含All、Female、Male，只保留All
      if (any(overall_rows, na.rm = TRUE)) {
        
        dat <- dat[
          !is.na(overall_rows) & overall_rows,
          ,
          drop = FALSE
        ]
        
      } else if (any(sex_specific_rows, na.rm = TRUE)) {
        
        stop(
          paste0(
            "当前数据似乎只包含女性和男性分层结果，",
            "不能将其当作总体分析结果。",
            "请传入总体模型的结果。"
          )
        )
      }
    }
    
    dat$Gender <- factor(
      rep("Overall", nrow(dat)),
      levels = "Overall"
    )
    
    group_colors <- c(
      "Overall" = overall_color
    )
    
    if (is.null(show_legend)) {
      show_legend <- FALSE
    }
  }
  
  # 3. 处理女性/男性分层结果
  
  if (analysis_mode == "gender") {
    
    if (!"Gender" %in% names(dat)) {
      stop("性别分层分析的数据必须包含 Gender 变量。")
    }
    
    gender_original <- tolower(
      trimws(as.character(dat$Gender))
    )
    
    gender_standard <- ifelse(
      gender_original %in% female_labels,
      "Female",
      ifelse(
        gender_original %in% male_labels,
        "Male",
        NA_character_
      )
    )
    
    dat$Gender <- gender_standard
    
    # 排除All等非性别分层结果
    dat <- dat[
      !is.na(dat$Gender),
      ,
      drop = FALSE
    ]
    
    dat$Gender <- factor(
      dat$Gender,
      levels = c("Female", "Male")
    )
    
    # 同时兼容有名称和无名称的颜色向量
    if (
      !is.null(names(colors)) &&
      all(c("Female", "Male") %in% names(colors))
    ) {
      
      group_colors <- colors[c("Female", "Male")]
      
    } else {
      
      if (length(colors) < 2) {
        stop("性别分层分析需要提供两个颜色。")
      }
      
      group_colors <- stats::setNames(
        colors[1:2],
        c("Female", "Male")
      )
    }
    
    if (is.null(show_legend)) {
      show_legend <- TRUE
    }
  }
  
  if (nrow(dat) == 0) {
    stop("没有可用于绘图的数据。")
  }
  
  # 4. 将结果变量转换为数值型
  
  numeric_vars <- c(
    "Estimate",
    "CI_low",
    "CI_high",
    "P_value"
  )
  
  for (variable in numeric_vars) {
    
    dat[[variable]] <- suppressWarnings(
      as.numeric(
        as.character(dat[[variable]])
      )
    )
  }
  
  # 删除缺少核心绘图信息的行
  complete_rows <- stats::complete.cases(
    dat[, c(
      "Predictor",
      "Outcome",
      "Estimate",
      "CI_low",
      "CI_high"
    )]
  )
  
  dat <- dat[
    complete_rows,
    ,
    drop = FALSE
  ]
  
  if (nrow(dat) == 0) {
    stop("删除缺失值后，没有可用于绘图的数据。")
  }
  
  # 显著性星号
  dat$.significance <- ifelse(
    !is.na(dat$P_value) &
      dat$P_value < p_cutoff,
    "*",
    ""
  )
  
  # 5. 设置脂肪酸顺序
  
  observed_predictors <- unique(
    as.character(dat$Predictor)
  )
  
  if (is.null(predictor_order)) {
    
    if (is.factor(data$Predictor)) {
      
      predictor_levels <- levels(data$Predictor)
      
      predictor_levels <- predictor_levels[
        predictor_levels %in% observed_predictors
      ]
      
      # 补充可能没有包含在原factor levels中的变量
      predictor_levels <- c(
        predictor_levels,
        setdiff(
          observed_predictors,
          predictor_levels
        )
      )
      
    } else {
      
      predictor_levels <- observed_predictors
    }
    
  } else {
    
    predictor_levels <- c(
      predictor_order[
        predictor_order %in% observed_predictors
      ],
      setdiff(
        observed_predictors,
        predictor_order
      )
    )
  }
  
  dat$Predictor <- factor(
    as.character(dat$Predictor),
    levels = predictor_levels
  )
  
  # 6. 设置结局顺序
  
  observed_outcomes <- unique(
    as.character(dat$Outcome)
  )
  
  if (is.factor(data$Outcome)) {
    
    outcome_levels <- levels(data$Outcome)
    
    outcome_levels <- outcome_levels[
      outcome_levels %in% observed_outcomes
    ]
    
    outcome_levels <- c(
      outcome_levels,
      setdiff(
        observed_outcomes,
        outcome_levels
      )
    )
    
  } else {
    
    outcome_levels <- observed_outcomes
  }
  
  dat$Outcome <- factor(
    as.character(dat$Outcome),
    levels = outcome_levels
  )
  
  # 7. 交替背景数据
  
  n_predictors <- length(predictor_levels)
  
  shaded_positions <- seq(
    from = 1,
    to = n_predictors,
    by = 2
  )
  
  bg_data <- data.frame(
    xmin = shaded_positions - 0.5,
    xmax = shaded_positions + 0.5
  )
  
  # 8. 男女并排或总体单点
  
  if (analysis_mode == "gender") {
    
    position_object <- ggplot2::position_dodge(
      width = 0.62
    )
    
  } else {
    
    position_object <- ggplot2::position_identity()
  }
  
  # 9. 绘图
  
  p <- ggplot2::ggplot(
    dat,
    ggplot2::aes(
      x = Predictor,
      y = Estimate,
      colour = Gender,
      fill = Gender,
      group = Gender
    )
  ) +
    
    # 交替背景
    ggplot2::geom_rect(
      data = bg_data,
      ggplot2::aes(
        xmin = xmin,
        xmax = xmax,
        ymin = -Inf,
        ymax = Inf
      ),
      inherit.aes = FALSE,
      fill = "#F1F5F9",
      alpha = 0.65,
      colour = NA
    ) +
    
    # 零效应线
    ggplot2::geom_hline(
      yintercept = 0,
      linetype = "dotdash",
      colour = "#64748B",
      linewidth = 0.5
    ) +
    
    # 95%置信区间
    ggplot2::geom_errorbar(
      ggplot2::aes(
        ymin = CI_low,
        ymax = CI_high
      ),
      position = position_object,
      width = 0.18,
      linewidth = 0.7,
      show.legend = FALSE
    ) +
    
    # 点估计
    ggplot2::geom_point(
      position = position_object,
      shape = 21,
      size = point_size,
      stroke = 0.9
    ) +
    
    # P < 0.05显示星号
    ggplot2::geom_text(
      ggplot2::aes(
        y = CI_high,
        label = .significance
      ),
      position = position_object,
      hjust = -0.35,
      vjust = 0.55,
      colour = "#DC2626",
      size = star_size,
      fontface = "bold",
      show.legend = FALSE
    ) +
    
    ggplot2::coord_flip(
      clip = "off"
    ) +
    
    ggplot2::facet_wrap(
      ~ Outcome,
      nrow = facet_nrow,
      ncol = facet_ncol,
      labeller = ggplot2::labeller(
        Outcome = ggplot2::label_wrap_gen(
          width = outcome_wrap_width
        )
      )
    ) +
    
    ggplot2::scale_colour_manual(
      values = group_colors,
      drop = FALSE,
      name = NULL
    ) +
    
    ggplot2::scale_fill_manual(
      values = group_colors,
      drop = FALSE,
      name = NULL
    ) +
    
    ggplot2::scale_y_continuous(
      expand = ggplot2::expansion(
        mult = c(0.08, 0.17)
      )
    ) +
    
    ggplot2::labs(
      x = x_title,
      y = "Estimate (95% CI)",
      title = if (isTRUE(show_title)) title else NULL
    ) +
    
    ggplot2::theme_classic(
      base_size = 14
    ) +
    
    ggplot2::theme(
      panel.grid.major = ggplot2::element_blank(),
      panel.grid.minor = ggplot2::element_blank(),
      
      strip.background = ggplot2::element_rect(
        fill = "#F8FAFC",
        colour = "#E2E8F0",
        linewidth = 0.6
      ),
      
      strip.text = ggplot2::element_text(
        face = "bold",
        size = 13,
        colour = "#0F172A",
        lineheight = 1.1,
        margin = ggplot2::margin(
          t = 6,
          r = 4,
          b = 6,
          l = 4
        )
      ),
      
      axis.line = ggplot2::element_line(
        colour = "#CBD5E1",
        linewidth = 0.5
      ),
      
      axis.text.y = ggplot2::element_text(
        size = 12,
        colour = "#334155"
      ),
      
      axis.text.x = ggplot2::element_text(
        size = 11,
        colour = "#475569"
      ),
      
      axis.title = ggplot2::element_text(
        size = 18,
        face = "bold",
        colour = "#0F172A"
      ),
      
      axis.title.x = ggplot2::element_text(
        margin = ggplot2::margin(t = 10)
      ),
      
      panel.spacing = grid::unit(
        1.2,
        "lines"
      ),
      
      plot.margin = grid::unit(
        c(0.5, 0.7, 0.5, 0.5),
        "cm"
      ),
      
      plot.title = ggplot2::element_text(
        face = "bold",
        size = 18,
        colour = "#0F172A",
        margin = ggplot2::margin(b = 8)
      )
    ) +
    
    ggplot2::guides(
      colour = ggplot2::guide_legend(
        override.aes = list(
          shape = 21,
          size = 4,
          stroke = 0.9
        )
      ),
      fill = "none"
    )
  
  # 10. 图例设置
  
  if (!isTRUE(show_legend)) {
    
    p <- p +
      ggplot2::theme(
        legend.position = "none"
      )
    
  } else {
    
    p <- p +
      ggplot2::theme(
        legend.position = "top",
        legend.direction = "horizontal",
        legend.justification = "left",
        
        legend.text = ggplot2::element_text(
          size = 10,
          colour = "#334155",
          face = "bold"
        ),
        
        legend.title = ggplot2::element_blank(),
        
        legend.margin = ggplot2::margin(
          b = 8
        )
      )
  }
  
  return(p)
}

plot_FA_bubble_heatmap <- function(
    data,
    title = "GNHS (Erythrocyte Membrane): FA (F0) & DXA (F1–4)",
    p_cutoff = 0.05,
    beta_limit = NULL,
    circle_size = 5.2,
    star_size = 1.4,
    star_halo_size = 2.2,
    output_file = NULL,
    
    # auto根据文件扩展名判断，也可以指定png或pdf
    output_format = c("auto", "png", "pdf"),
    
    width = 14.2,
    height = 10,
    dpi = 600
) {
  
  library(dplyr)
  library(ggplot2)
  library(grid)
  
  output_format <- match.arg(output_format)
  
  # 1. 设置脂肪酸顺序
  predictor_order <- c(
    "C14:0", "C16:0", "C18:0", "C20:0", "C22:0", "C24:0",
    "C16:1 n-7", "C18:1 n-9", "C20:1 n-9", "C24:1 n-9",
    "C18:3 n-3", "C20:3 n-3", "C20:5 n-3", "C22:6 n-3",
    "C18:2 n-6", "C20:2 n-6", "C20:4 n-6",
    "SFA", "MUFA", "PUFA", "n3PUFA", "n6PUFA",
    "n6PUFA/n3PUFA", "PUFA/MUFA", "LA/ALA", "AA/(EPA+DHA)"
  )
  
  # 2. 设置体成分结局顺序
  outcome_order <- c(
    "Whole Body Fat %",
    "Trunk Fat %",
    "Android Fat %",
    "Gynoid Fat %",
    "A/G Ratio",
    "Fat Mass Index",
    
    "Whole Body BMD",
    "Lumbar Spine BMD",
    "Total Hip BMD",
    "Femoral Neck BMD",
    
    "ASM",
    "ASMI",
    
    "BMC/FM Ratio",
    "ASM/FM Ratio",
    "FFM/FM Ratio"
    
    # "Appendicular Skeletal Muscle Mass",
    # "Appendicular Skeletal Muscle Mass Index",
    # 
    # "Whole Body BMC-to-Fat Mass Ratio",
    # "Appendicular Muscle-to-Fat Mass Ratio",
    # "Fat-Free-to-Fat Mass Ratio",
    # 
    # "Whole Body Lean Index",
    # "Whole Body Fat-Free Mass Index"
  )
  
  # 3. 检查必需变量
  required_variables <- c(
    "Predictor",
    "Outcome",
    "Estimate",
    "P_value"
  )
  
  missing_variables <- setdiff(
    required_variables,
    names(data)
  )
  
  if (length(missing_variables) > 0) {
    stop(
      paste0(
        "数据中缺少以下变量：",
        paste(missing_variables, collapse = ", ")
      )
    )
  }
  
  # 4. 整理绘图数据
  plot_data <- data %>%
    mutate(
      Predictor = as.character(Predictor),
      Outcome = as.character(Outcome),
      Estimate = as.numeric(Estimate),
      P_value = as.numeric(P_value),
      
      Predictor_group = case_when(
        Predictor %in% predictor_order[1:17] ~
          "Individual fatty acids",
        
        Predictor %in% predictor_order[18:22] ~
          "Fatty acid classes",
        
        Predictor %in% predictor_order[23:26] ~
          "Ratios",
        
        TRUE ~ NA_character_
      ),
      
      Outcome_group = case_when(
        Outcome %in% outcome_order[1:6] ~
          "Fat",
        
        Outcome %in% outcome_order[7:10] ~
          "Bone",
        
        Outcome %in% outcome_order[11:12] ~
          "Muscle",
        
        Outcome %in% outcome_order[13:15] ~
          "Ratios",
        
        TRUE ~ NA_character_
      )
    ) %>%
    filter(
      !is.na(Predictor_group),
      !is.na(Outcome_group),
      !is.na(Estimate)
    ) %>%
    mutate(
      Predictor = factor(
        Predictor,
        levels = predictor_order
      ),
      
      Outcome = factor(
        Outcome,
        levels = rev(outcome_order)
      ),
      
      Predictor_group = factor(
        Predictor_group,
        levels = c(
          "Individual fatty acids",
          "Fatty acid classes",
          "Ratios"
        )
      ),
      
      Outcome_group = factor(
        Outcome_group,
        levels = c(
          "Fat",
          "Bone",
          "Muscle",
          "Ratios"
        )
      )
    )
  
  if (nrow(plot_data) == 0) {
    stop(
      paste0(
        "整理后没有可用于绘图的数据，",
        "请检查 Predictor 和 Outcome 的名称。"
      )
    )
  }
  
  # 5. 设置对称的β颜色范围
  if (is.null(beta_limit)) {
    
    maximum_beta <- max(
      abs(plot_data$Estimate),
      na.rm = TRUE
    )
    
    if (!is.finite(maximum_beta)) {
      stop("Estimate 中没有有效数值。")
    }
    
    beta_limit <- max(
      0.005,
      ceiling(maximum_beta / 0.005) * 0.005
    )
  }
  
  # 6. 提取P值小于阈值的结果
  significant_data <- plot_data %>%
    filter(
      !is.na(P_value),
      P_value < p_cutoff
    )
  
  # 7. 绘制气泡热图
  p <- ggplot(
    plot_data,
    aes(
      x = Predictor,
      y = Outcome,
      fill = Estimate
    )
  ) +
    
    geom_point(
      shape = 21,
      size = circle_size,
      colour = "#D5DADF",
      stroke = 0.45
    ) +
    
    # 白色星号外层
    geom_point(
      data = significant_data,
      aes(
        x = Predictor,
        y = Outcome
      ),
      inherit.aes = FALSE,
      shape = 8,
      size = star_halo_size,
      colour = "white",
      stroke = 0.70,
      show.legend = FALSE
    ) +
    
    # 深色星号
    geom_point(
      data = significant_data,
      aes(
        x = Predictor,
        y = Outcome
      ),
      inherit.aes = FALSE,
      shape = 8,
      size = star_size,
      colour = "#202428",
      stroke = 0.55,
      show.legend = FALSE
    ) +
    
    facet_grid(
      rows = vars(Outcome_group),
      cols = vars(Predictor_group),
      scales = "free",
      space = "free"
    ) +
    
    scale_fill_gradient2(
      low = "#4F8199",
      mid = "#F7F8FA",
      high = "#D58C7B",
      midpoint = 0,
      limits = c(-beta_limit, beta_limit),
      name = expression(beta)
    ) +
    
    labs(
      title = title,
      x = NULL,
      y = NULL
    ) +
    
    theme_minimal(
      base_family = "Arial",
      base_size = 14
    ) +
    
    theme(
      plot.title = element_text(
        size = 17,
        face = "bold",
        colour = "#1E2A32",
        hjust = 0
      ),
      
      panel.grid.major = element_line(
        colour = "#E6EAEE",
        linewidth = 0.35
      ),
      
      panel.grid.minor = element_blank(),
      
      panel.background = element_rect(
        fill = "#FBFCFD",
        colour = NA
      ),
      
      panel.border = element_rect(
        colour = "#CED5DB",
        fill = NA,
        linewidth = 0.55
      ),
      
      axis.text.x = element_text(
        angle = 52,
        hjust = 1,
        vjust = 1,
        colour = "#2F3940"
      ),
      
      axis.text.y = element_text(
        colour = "#2F3940"
      ),
      
      strip.background = element_rect(
        fill = "#EEF2F4",
        colour = NA
      ),
      
      strip.text = element_text(
        size = 14,
        face = "bold",
        colour = "#46535C"
      ),
      
      strip.placement = "outside",
      
      # 修改：Legend放在右侧
      legend.position = "right",
      legend.direction = "vertical",
      legend.box = "vertical",
      legend.box.just = "center",
      
      legend.title = element_text(
        face = "plain",
        size = 14,
        angle = 0,
        vjust = 0.5,
        margin = margin(b = 8)
      ),
      
      legend.text = element_text(
        size = 12
      ),
      
      plot.margin = margin(
        t = 12,
        r = 18,
        b = 8,
        l = 12
      )
    ) +
    
    # 修改：右侧竖直色条
    guides(
      fill = guide_colourbar(
        title.position = "top",
        title.hjust = 0.5,
        label.position = "right",
        direction = "vertical",
        barwidth = grid::unit(4, "mm"),
        barheight = grid::unit(55, "mm"),
        ticks = TRUE
      )
    )
  
  # 8. 导出PNG或PDF
  if (!is.null(output_file)) {
    
    file_extension <- tolower(
      tools::file_ext(output_file)
    )
    
    # 自动根据扩展名判断格式
    if (output_format == "auto") {
      
      if (!file_extension %in% c("png", "pdf")) {
        stop(
          paste0(
            "当 output_format = 'auto' 时，",
            "output_file 必须以 .png 或 .pdf 结尾。"
          )
        )
      }
      
      selected_format <- file_extension
      
    } else {
      
      selected_format <- output_format
      
      # 没有扩展名则自动添加
      if (file_extension == "") {
        
        output_file <- paste0(
          output_file,
          ".",
          selected_format
        )
        
      } else if (file_extension != selected_format) {
        
        stop(
          paste0(
            "output_file 的扩展名为 .",
            file_extension,
            "，但 output_format 设置为 ",
            selected_format,
            "，两者不一致。"
          )
        )
      }
    }
    
    # 自动创建输出文件夹
    output_directory <- dirname(output_file)
    
    if (!dir.exists(output_directory)) {
      dir.create(
        output_directory,
        recursive = TRUE
      )
    }
    
    # 导出PNG
    if (selected_format == "png") {
      
      ggsave(
        filename = output_file,
        plot = p,
        device = "png",
        width = width,
        height = height,
        units = "in",
        dpi = dpi,
        bg = "white",
        limitsize = FALSE
      )
    }
    
    # 导出PDF
    if (selected_format == "pdf") {
      
      # 优先使用R自带的cairo_pdf，不需要library(Cairo)
      pdf_device <- if (capabilities("cairo")) {
        grDevices::cairo_pdf
      } else {
        grDevices::pdf
      }
      
      ggsave(
        filename = output_file,
        plot = p,
        device = pdf_device,
        width = width,
        height = height,
        units = "in",
        bg = "white",
        limitsize = FALSE
      )
    }
    
    message(
      paste0(
        "图片已导出：",
        normalizePath(
          output_file,
          winslash = "/",
          mustWork = FALSE
        )
      )
    )
  }
  
  return(p)
}

plot_FA_bubble_heatmap2 <- function(
    data,
    compare_data,
    title = "FA (Erythrocyte Membrane, F0) & DXA (F1–4)",
    p_cutoff = 0.05,
    same_direction_only = FALSE,
    
    # 共同显著标记参数
    show_common = TRUE,
    
    # 保留该参数以兼容原来的函数调用，
    # 但不再生成共同显著图例
    common_label = "Significant in both models",
    
    common_ring_size = 1.5,
    common_ring_colour = "#263746",
    
    beta_limit = NULL,
    circle_size = 5.2,
    star_size = 1.4,
    star_halo_size = 2.2,
    
    output_file = NULL,
    output_format = c(
      "auto",
      "png",
      "pdf"
    ),
    width = 14.2,
    height = 10,
    dpi = 600
) {
  
  output_format <- match.arg(
    output_format
  )
  
  
  # 1. 固定脂肪酸和体成分顺序

  predictor_order <- c(
    
    # 单个脂肪酸
    "C14:0",
    "C16:0",
    "C18:0",
    "C20:0",
    "C22:0",
    "C24:0",
    
    "C16:1 n-7",
    "C18:1 n-9",
    "C20:1 n-9",
    "C24:1 n-9",
    
    "C18:3 n-3",
    "C20:3 n-3",
    "C20:5 n-3",
    "C22:6 n-3",
    
    "C18:2 n-6",
    "C20:2 n-6",
    "C20:4 n-6",
    
    # 脂肪酸类别
    "SFA",
    "MUFA",
    "PUFA",
    "n3PUFA",
    "n6PUFA",
    
    # 比值
    "n6PUFA/n3PUFA",
    "PUFA/MUFA",
    "LA/ALA",
    "AA/(EPA+DHA)"
  )
  
  
  outcome_order <- c(
    
    # Fat
    "Whole Body Fat %",
    "Trunk Fat %",
    "Android Fat %",
    "Gynoid Fat %",
    "A/G Ratio",
    "Fat Mass Index",
    
    # Bone
    "Whole Body BMD",
    "Lumbar Spine BMD",
    "Total Hip BMD",
    "Femoral Neck BMD",
    
    # Muscle
    "ASM",
    "ASMI",
    
    # Ratios
    "BMC/FM Ratio",
    "ASM/FM Ratio",
    "FFM/FM Ratio"
  )
  
  
  # 2. 数据检查

  prepare_data <- function(df) {
    
    required <- c(
      "Predictor",
      "Outcome",
      "Estimate",
      "P_value"
    )
    
    missing <- setdiff(
      required,
      names(df)
    )
    
    if (length(missing) > 0) {
      stop(
        "缺少变量：",
        paste(
          missing,
          collapse = ", "
        )
      )
    }
    
    if (!"Gender" %in% names(df)) {
      df$Gender <- "All"
    }
    
    df %>%
      mutate(
        
        Predictor = as.character(
          Predictor
        ),
        
        Outcome = as.character(
          Outcome
        ),
        
        Gender = as.character(
          Gender
        ),
        
        Estimate = suppressWarnings(
          as.numeric(
            as.character(Estimate)
          )
        ),
        
        P_value = suppressWarnings(
          as.numeric(
            as.character(P_value)
          )
        )
      )
  }
  
  
  data1 <- prepare_data(
    data
  )
  
  data2 <- prepare_data(
    compare_data
  )
  
  keys <- c(
    "Predictor",
    "Outcome",
    "Gender"
  )
  
  if (
    anyDuplicated(data1[keys]) ||
    anyDuplicated(data2[keys])
  ) {
    stop(
      "存在重复的脂肪酸 × 体成分 × Gender组合。"
    )
  }
  
  
  # 3. 提取两个模型共同显著结果

  common_sig <- data1 %>%
    
    filter(
      is.finite(Estimate),
      is.finite(P_value),
      P_value < p_cutoff
    ) %>%
    
    transmute(
      Predictor,
      Outcome,
      Gender,
      Beta_1 = Estimate,
      P_1 = P_value
    ) %>%
    
    inner_join(
      
      data2 %>%
        
        filter(
          is.finite(Estimate),
          is.finite(P_value),
          P_value < p_cutoff
        ) %>%
        
        transmute(
          Predictor,
          Outcome,
          Gender,
          Beta_2 = Estimate,
          P_2 = P_value
        ),
      
      by = keys
    ) %>%
    
    mutate(
      Same_Direction =
        sign(Beta_1) ==
        sign(Beta_2)
    )
  
  
  if (same_direction_only) {
    
    common_sig <- common_sig %>%
      filter(
        Same_Direction
      )
  }
  
  
  # 4. 绘图数据及分组

  plot_data <- data1 %>%
    
    mutate(
      
      Predictor_group = case_when(
        
        Predictor %in%
          predictor_order[1:17] ~
          "Individual fatty acids",
        
        Predictor %in%
          predictor_order[18:22] ~
          "Fatty acid classes",
        
        Predictor %in%
          predictor_order[23:26] ~
          "Ratios",
        
        TRUE ~ NA_character_
      ),
      
      Outcome_group = case_when(
        
        Outcome %in%
          outcome_order[1:6] ~
          "Fat",
        
        Outcome %in%
          outcome_order[7:10] ~
          "Bone",
        
        Outcome %in%
          outcome_order[11:12] ~
          "Muscle",
        
        Outcome %in%
          outcome_order[13:15] ~
          "Ratios",
        
        TRUE ~ NA_character_
      )
    ) %>%
    
    filter(
      !is.na(Predictor_group),
      !is.na(Outcome_group),
      is.finite(Estimate)
    ) %>%
    
    mutate(
      
      Predictor = factor(
        Predictor,
        levels = predictor_order
      ),
      
      Outcome = factor(
        Outcome,
        levels = rev(
          outcome_order
        )
      ),
      
      Predictor_group = factor(
        Predictor_group,
        levels = c(
          "Individual fatty acids",
          "Fatty acid classes",
          "Ratios"
        )
      ),
      
      Outcome_group = factor(
        Outcome_group,
        levels = c(
          "Fat",
          "Bone",
          "Muscle",
          "Ratios"
        )
      )
    )
  
  
  if (nrow(plot_data) == 0) {
    stop(
      "没有可用于绘图的数据。"
    )
  }
  
  
  # 5. 显著性标记

  significant_data <- plot_data %>%
    
    filter(
      is.finite(P_value),
      P_value < p_cutoff
    )
  
  
  common_data <- plot_data %>%
    
    semi_join(
      common_sig,
      by = keys
    )
  
  
  cat(
    "模型1显著关联：",
    nrow(significant_data),
    "\n"
  )
  
  cat(
    "两个模型共同显著：",
    nrow(common_data),
    "\n"
  )
  
  
  # 6. β颜色范围

  if (is.null(beta_limit)) {
    
    maximum_beta <- max(
      abs(plot_data$Estimate),
      na.rm = TRUE
    )
    
    beta_limit <- max(
      0.005,
      ceiling(
        maximum_beta / 0.005
      ) * 0.005
    )
  }
  
  
  # 7. 绘制所有气泡

  p <- ggplot(
    plot_data,
    aes(
      x = Predictor,
      y = Outcome,
      fill = Estimate
    )
  ) +
    
    geom_point(
      shape = 21,
      size = circle_size,
      colour = "#D5DADF",
      stroke = 0.45
    )
  
  
  # 8. 共同显著外圈
  #    保留外圈，但不生成图例

  if (
    show_common &&
    nrow(common_data) > 0
  ) {
    
    p <- p +
      
      geom_point(
        data = common_data,
        
        aes(
          x = Predictor,
          y = Outcome
        ),
        
        inherit.aes = FALSE,
        
        # 固定形状，不映射到Common_Label
        shape = 21,
        
        size = circle_size +
          common_ring_size,
        
        fill = NA,
        
        colour =
          common_ring_colour,
        
        stroke = 0.85,
        
        # 关闭共同显著外圈图例
        show.legend = FALSE
      )
  }
  
  
  # 9. 添加星号、分面和主题

  p <- p +
    
    # 白色星号外层
    geom_point(
      data = significant_data,
      
      aes(
        x = Predictor,
        y = Outcome
      ),
      
      inherit.aes = FALSE,
      
      shape = 8,
      
      size = star_halo_size,
      
      colour = "white",
      
      stroke = 0.70,
      
      show.legend = FALSE
    ) +
    
    # 深色星号
    geom_point(
      data = significant_data,
      
      aes(
        x = Predictor,
        y = Outcome
      ),
      
      inherit.aes = FALSE,
      
      shape = 8,
      
      size = star_size,
      
      colour = "#202428",
      
      stroke = 0.55,
      
      show.legend = FALSE
    ) +
    
    facet_grid(
      rows = vars(
        Outcome_group
      ),
      
      cols = vars(
        Predictor_group
      ),
      
      scales = "free",
      
      space = "free",
      
      drop = TRUE
    ) +
    
    # 各分面只显示本组变量
    scale_x_discrete(
      
      limits = function(x) {
        
        predictor_order[
          predictor_order %in% x
        ]
      },
      
      drop = TRUE
    ) +
    
    scale_y_discrete(
      
      limits = function(y) {
        
        rev(outcome_order)[
          rev(outcome_order) %in% y
        ]
      },
      
      drop = TRUE
    ) +
    
    scale_fill_gradient2(
      
      low = "#4F8199",
      
      mid = "#F7F8FA",
      
      high = "#D58C7B",
      
      midpoint = 0,
      
      limits = c(
        -beta_limit,
        beta_limit
      ),
      
      name = expression(beta)
    ) +
    
    labs(
      title = title,
      x = NULL,
      y = NULL
    ) +
    
    theme_minimal(
      base_family = "Arial",
      base_size = 14
    ) +
    
    theme(
      
      plot.title = element_text(
        size = 17,
        face = "bold",
        colour = "#1E2A32",
        hjust = 0
      ),
      
      panel.grid.major = element_line(
        colour = "#E6EAEE",
        linewidth = 0.35
      ),
      
      panel.grid.minor =
        element_blank(),
      
      panel.background =
        element_rect(
          fill = "#FBFCFD",
          colour = NA
        ),
      
      panel.border = element_rect(
        colour = "#CED5DB",
        fill = NA,
        linewidth = 0.55
      ),
      
      axis.text.x = element_text(
        angle = 52,
        hjust = 1,
        vjust = 1,
        size = 16,
        colour = "#2F3940"
      ),
      
      axis.text.y = element_text(
        colour = "#2F3940",
        size = 16
      ),
      
      strip.background =
        element_rect(
          fill = "#EEF2F4",
          colour = NA
        ),
      
      strip.text = element_text(
        size = 14,
        face = "bold",
        colour = "#46535C"
      ),
      
      strip.placement = "outside",
      
      panel.spacing.x = unit(
        0.15,
        "cm"
      ),
      
      panel.spacing.y = unit(
        0.12,
        "cm"
      ),
      
      # 右侧仅保留β颜色图例
      legend.position = "right",
      
      legend.direction =
        "vertical",
      
      legend.title = element_text(
        size = 14,
        face = "plain",
        margin = margin(
          b = 8
        )
      ),
      
      legend.text =
        element_text(
          size = 12
        ),
      
      plot.margin = margin(
        12,
        18,
        8,
        12
      )
    ) +
    
    guides(
      
      # 保留右侧β色标
      fill = guide_colourbar(
        position = "right",
        order = 1,
        title.position = "top",
        title.hjust = 0.5,
        direction = "vertical",
        label.position = "right",
        barwidth = unit(
          4,
          "mm"
        ),
        barheight = unit(
          55,
          "mm"
        ),
        ticks = TRUE
      ),
      
      # 彻底关闭shape图例
      shape = "none"
    )
  
  
  # 10. 导出图片

  if (!is.null(output_file)) {
    
    ext <- tolower(
      tools::file_ext(
        output_file
      )
    )
    
    if (output_format == "auto") {
      
      if (
        !ext %in% c(
          "png",
          "pdf"
        )
      ) {
        stop(
          "output_file必须以.png或.pdf结尾。"
        )
      }
      
      selected_format <- ext
      
    } else {
      
      selected_format <-
        output_format
      
      if (ext == "") {
        
        output_file <- paste0(
          output_file,
          ".",
          selected_format
        )
        
      } else if (
        ext != selected_format
      ) {
        
        stop(
          "输出扩展名与output_format不一致。"
        )
      }
    }
    
    
    dir.create(
      dirname(
        output_file
      ),
      recursive = TRUE,
      showWarnings = FALSE
    )
    
    
    pdf_device <- if (
      capabilities("cairo")
    ) {
      
      grDevices::cairo_pdf
      
    } else {
      
      grDevices::pdf
    }
    
    
    ggsave(
      filename = output_file,
      
      plot = p,
      
      device = if (
        selected_format == "png"
      ) {
        "png"
      } else {
        pdf_device
      },
      
      width = width,
      
      height = height,
      
      units = "in",
      
      dpi = dpi,
      
      bg = "white",
      
      limitsize = FALSE
    )
    
    
    # 同时导出共同显著结果
    common_file <- file.path(
      
      dirname(
        output_file
      ),
      
      paste0(
        tools::file_path_sans_ext(
          basename(
            output_file
          )
        ),
        "_CommonSignificant.csv"
      )
    )
    
    
    write.csv(
      common_sig,
      common_file,
      row.names = FALSE
    )
    
    
    message(
      "图片已保存：",
      output_file
    )
    
    message(
      "共同显著结果已保存：",
      common_file
    )
  }
  
  
  # 保存共同显著结果为图形属性
  attr(
    p,
    "common_significant"
  ) <- common_sig
  
  
  return(p)
}


# 三个队列的中介效应可视化
plot_mediation_forest_all1 <- function(
    data,
    fdr_cutoff = 0.05,
    show_only_sig = TRUE,
    output_file = NULL,
    width = 15,
    height = NULL,
    dpi = 600
) {
  
  library(dplyr)
  library(ggplot2)
  library(patchwork)
  
  
  # 1. 检查必要变量
  
  required_vars <- c(
    "Exposure",
    "Protein",
    "Outcome",
    "Gender",
    "Cohort",
    "ACME",
    "ACME_CI_low",
    "ACME_CI_high",
    "Prop_mediated"
  )
  
  missing_vars <- setdiff(
    required_vars,
    names(data)
  )
  
  if (length(missing_vars) > 0) {
    
    stop(
      paste0(
        "数据中缺少以下变量：",
        paste(
          missing_vars,
          collapse = ", "
        )
      )
    )
  }
  
  
  # 2. 筛选显著中介结果
  
  dat <- data
  
  if (show_only_sig) {
    
    if ("ACME_FDR" %in% names(dat)) {
      
      dat <- dat %>%
        filter(
          !is.na(ACME_FDR),
          ACME_FDR < fdr_cutoff
        )
      
    } else if ("ACME_significance" %in% names(dat)) {
      
      dat <- dat %>%
        filter(
          !is.na(ACME_significance),
          ACME_significance == "FDR significant"
        )
      
    } else {
      
      stop(
        paste0(
          "show_only_sig = TRUE，但数据中既没有 ACME_FDR，",
          "也没有 ACME_significance。"
        )
      )
    }
  }
  
  
  if (nrow(dat) == 0) {
    
    stop(
      "没有符合条件的中介分析结果。"
    )
  }
  
  
  # 3. 保存原始顺序
  
  dat <- dat %>%
    mutate(
      .original_order = row_number(),
      Cohort = as.character(Cohort),
      Exposure = as.character(Exposure),
      Protein = as.character(Protein),
      Outcome = as.character(Outcome),
      Gender = as.character(Gender)
    )
  
  
  # 4. Cohort 顺序
  
  cohort_levels <- dat %>%
    distinct(
      Cohort,
      .keep_all = TRUE
    ) %>%
    arrange(
      .original_order
    ) %>%
    pull(
      Cohort
    )
  
  
  # 5. ALSPAC-G0 脂肪酸预设顺序
  
  g0_exposure_order <- c(
    "C22:6 n-3",
    "C18:2 n-6",
    "n3PUFA",
    "n6PUFA",
    "SFA",
    "MUFA",
    "PUFA",
    "n6PUFA/n3PUFA",
    "PUFA/MUFA"
  )
  
  
  # 6. 计算每个脂肪酸第一次出现的位置
  
  exposure_first_order <- dat %>%
    group_by(
      Cohort,
      Exposure
    ) %>%
    summarise(
      exposure_first_row = min(.original_order),
      .groups = "drop"
    ) %>%
    mutate(
      cohort_order = match(
        Cohort,
        cohort_levels
      )
    )
  
  
  # 7. 确定 Exposure 顺序
  
  exposure_order_df <- exposure_first_order %>%
    group_by(
      Cohort
    ) %>%
    group_modify(
      
      ~ {
        
        cohort_name <- unique(
          .x$Cohort
        )
        
        if (length(cohort_name) == 0) {
          
          cohort_name <- unique(
            .y$Cohort
          )
        }
        
        
        # ALSPAC-G0 使用预先指定的脂肪酸顺序
        
        if (.y$Cohort == "ALSPAC-G0") {
          
          .x %>%
            mutate(
              
              predefined_order = match(
                Exposure,
                g0_exposure_order
              ),
              
              predefined_order = ifelse(
                is.na(predefined_order),
                length(g0_exposure_order) +
                  exposure_first_row,
                predefined_order
              )
            ) %>%
            
            arrange(
              predefined_order,
              exposure_first_row
            ) %>%
            
            mutate(
              exposure_order = row_number()
            ) %>%
            
            dplyr::select(
              -predefined_order
            )
          
        } else {
          
          # 其他 Cohort 保持原始出现顺序
          
          .x %>%
            arrange(
              exposure_first_row
            ) %>%
            mutate(
              exposure_order = row_number()
            )
        }
      }
    ) %>%
    ungroup()
  
  
  # 8. 数据最终排序
  
  dat <- dat %>%
    
    mutate(
      cohort_order = match(
        Cohort,
        cohort_levels
      )
    ) %>%
    
    left_join(
      
      exposure_order_df %>%
        dplyr::select(
          Cohort,
          Exposure,
          exposure_order
        ),
      
      by = c(
        "Cohort",
        "Exposure"
      )
    ) %>%
    
    arrange(
      cohort_order,
      exposure_order,
      .original_order
    ) %>%
    
    mutate(
      
      row_id = rev(
        seq_len(n())
      ),
      
      Prop_mediated_pct =
        Prop_mediated * 100,
      
      Prop_mediated_label = case_when(
        
        is.na(Prop_mediated) ~ "",
        
        TRUE ~ sprintf(
          "%.1f",
          Prop_mediated_pct
        )
      )
    )
  
  
  # 9. Cohort 显示位置
  #    每个 Cohort 只显示一次
  
  cohort_position_df <- dat %>%
    group_by(
      Cohort
    ) %>%
    summarise(
      y = max(row_id),
      .groups = "drop"
    )
  
  
  # 10. Exposure 显示位置
  #     每个 Cohort × Exposure 只显示一次
  
  exposure_position_df <- dat %>%
    group_by(
      Cohort,
      Exposure
    ) %>%
    summarise(
      y = max(row_id),
      .groups = "drop"
    )
  
  
  # 11. Outcome 显示位置
  #
  # ★ 本次修改的核心 ★
  #
  # 同一个 Cohort 内：
  # 相同 Outcome 只在第一次出现的行显示一次
  #
  # 因为 row_id 是倒序生成的，
  # 所以 max(row_id) 就对应视觉上的第一行
  
  outcome_position_df <- dat %>%
    group_by(
      Cohort,
      Outcome
    ) %>%
    summarise(
      y = max(row_id),
      .groups = "drop"
    )
  
  
  # 12. Exposure 范围
  
  exposure_range <- dat %>%
    group_by(
      Cohort,
      Exposure
    ) %>%
    summarise(
      y_min = min(row_id),
      y_max = max(row_id),
      .groups = "drop"
    ) %>%
    arrange(
      desc(y_max)
    )
  
  
  # 13. Exposure 之间的分隔线
  
  if (nrow(exposure_range) > 1) {
    
    exposure_separator_df <-
      exposure_range[
        seq_len(
          nrow(exposure_range) - 1
        ),
        ,
        drop = FALSE
      ] %>%
      mutate(
        separator_y = y_min - 0.5
      )
    
  } else {
    
    exposure_separator_df <- data.frame(
      separator_y = numeric(0)
    )
  }
  
  
  # 14. Cohort 范围
  
  cohort_range <- dat %>%
    group_by(
      Cohort
    ) %>%
    summarise(
      y_min = min(row_id),
      y_max = max(row_id),
      .groups = "drop"
    ) %>%
    arrange(
      desc(y_max)
    )
  
  
  # 15. Cohort 分隔线
  
  if (nrow(cohort_range) > 1) {
    
    cohort_separator_df <-
      cohort_range[
        seq_len(
          nrow(cohort_range) - 1
        ),
        ,
        drop = FALSE
      ] %>%
      mutate(
        separator_y = y_min - 0.5
      )
    
  } else {
    
    cohort_separator_df <- data.frame(
      separator_y = numeric(0)
    )
  }
  
  
  # 16. 交替行背景
  
  dat <- dat %>%
    mutate(
      row_background = ifelse(
        seq_len(n()) %% 2 == 0,
        "grey",
        "white"
      )
    )
  
  
  background_df <- dat %>%
    transmute(
      row_id,
      xmin = -Inf,
      xmax = Inf,
      ymin = row_id - 0.5,
      ymax = row_id + 0.5,
      row_background
    )
  
  
  # 17. Forest plot X轴范围
  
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
  
  
  x_min_plot <-
    x_min - 0.08 * x_range
  
  x_max_plot <-
    x_max + 0.08 * x_range
  
  
  # 18. 表头下面的横线
  
  title_line_y <-
    nrow(dat) + 0.46
  
  
  # 19. 公共图层函数
  
  add_background <- function() {
    
    geom_rect(
      
      data = background_df %>%
        filter(
          row_background == "grey"
        ),
      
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
  
  
  add_exposure_separator <- function() {
    
    geom_hline(
      
      data = exposure_separator_df,
      
      aes(
        yintercept = separator_y
      ),
      
      inherit.aes = FALSE,
      linewidth = 0.30,
      color = "grey80"
    )
  }
  
  
  add_cohort_separator <- function() {
    
    geom_hline(
      
      data = cohort_separator_df,
      
      aes(
        yintercept = separator_y
      ),
      
      inherit.aes = FALSE,
      linewidth = 0.9,
      color = "grey35"
    )
  }
  
  
  add_title_line <- function() {
    
    geom_hline(
      yintercept = title_line_y,
      linewidth = 0.7,
      color = "black"
    )
  }
  
  
  # 20. 公共主题
  
  common_theme <- theme_void() +
    theme(
      plot.margin = margin(
        t = 5,
        r = 3,
        b = 5,
        l = 3
      )
    )
  
  
  common_y_scale <- scale_y_continuous(
    
    limits = c(
      0.5,
      nrow(dat) + 0.5
    ),
    
    expand = c(
      0,
      0
    )
  )
  
  
  # 21. Cohort 列
  
  p_cohort <- ggplot() +
    
    add_background() +
    add_exposure_separator() +
    add_cohort_separator() +
    add_title_line() +
    
    geom_text(
      
      data = cohort_position_df,
      
      aes(
        x = 0,
        y = y,
        label = Cohort
      ),
      
      hjust = 0,
      size = 4.1,
      fontface = "bold"
    ) +
    
    scale_x_continuous(
      limits = c(
        0,
        1
      )
    ) +
    
    common_y_scale +
    
    labs(
      title = "Cohort"
    ) +
    
    common_theme +
    
    theme(
      plot.title = element_text(
        size = 14,
        face = "bold",
        hjust = 0
      )
    )
  
  # 22. Fatty acid 列
  
  p_exposure <- ggplot() +
    
    add_background() +
    add_exposure_separator() +
    add_cohort_separator() +
    add_title_line() +
    
    geom_text(
      
      data = exposure_position_df,
      
      aes(
        x = 0,
        y = y,
        label = Exposure
      ),
      
      hjust = 0,
      size = 4.2,
      fontface = "bold"
    ) +
    
    scale_x_continuous(
      limits = c(
        0,
        1
      )
    ) +
    
    common_y_scale +
    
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
  
  
  # 23. Protein mediator 列
  
  p_protein <- ggplot() +
    
    add_background() +
    add_exposure_separator() +
    add_cohort_separator() +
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
      limits = c(
        0,
        1
      )
    ) +
    
    common_y_scale +
    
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
  
  
  # 24. Forest plot：ACME
  
  p_forest <- ggplot(
    
    dat,
    
    aes(
      x = ACME,
      y = row_id,
      color = Gender
    )
    
  ) +
    
    add_background() +
    add_exposure_separator() +
    add_cohort_separator() +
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
      
      expand = c(
        0,
        0
      )
    ) +
    
    common_y_scale +
    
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
        r = 3,
        b = 5,
        l = 3
      )
    )
  
  
  # 25. Proportion mediated 列
  
  p_prop <- ggplot() +
    
    add_background() +
    add_exposure_separator() +
    add_cohort_separator() +
    add_title_line() +
    
    geom_text(
      
      data = dat,
      
      aes(
        x = 0.5,
        y = row_id,
        label = Prop_mediated_label
      ),
      
      hjust = 0.5,
      size = 4.0
    ) +
    
    scale_x_continuous(
      limits = c(
        0,
        1
      )
    ) +
    
    common_y_scale +
    
    labs(
      title = "Prop. mediated (%)"
    ) +
    
    common_theme +
    
    theme(
      plot.title = element_text(
        size = 13,
        face = "bold",
        hjust = 0.5
      )
    )
  
  
  # 26. Body composition 列
  #
  # ★ 修改后的版本 ★
  #
  # 同一 Cohort 内：
  # 相同 Outcome 只显示第一次
  
  p_outcome <- ggplot() +
    
    add_background() +
    add_exposure_separator() +
    add_cohort_separator() +
    add_title_line() +
    
    geom_text(
      
      data = outcome_position_df,
      
      aes(
        x = 0,
        y = y,
        label = Outcome
      ),
      
      hjust = 0,
      size = 4.0
    ) +
    
    scale_x_continuous(
      limits = c(
        0,
        1
      )
    ) +
    
    common_y_scale +
    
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
  
  
  # 27. 拼图
  
  final_plot <-
    
    p_cohort +
    p_exposure +
    p_protein +
    p_forest +
    p_prop +
    p_outcome +
    
    plot_layout(
      
      widths = c(
        0.85,
        1.10,
        1.05,
        2.40,
        1.20,
        1.80
      ),
      
      guides = "collect"
    )
  
  
  final_plot <- final_plot &
    
    theme(
      legend.position = "bottom"
    )
  
  
  # 28. 自动计算高度
  
  if (is.null(height)) {
    
    height <- max(
      5.5,
      0.43 * nrow(dat) + 1.8
    )
  }
  
  
  # 29. 保存
  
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
  
  
  # 30. 返回图片
  
  return(final_plot)
}


plot_mediation_forest_all2 <- function(
    data,
    fdr_cutoff = 0.05,
    show_only_sig = TRUE,
    
    # overall：总体分析
    # sex_stratified：男女分层分析
    # auto：根据Gender自动判断
    analysis_mode = c(
      "auto",
      "overall",
      "sex_stratified"
    ),
    
    overall_colour = "#3F7185",
    
    # FALSE：Prop_mediated原始值为0–1
    # TRUE：Prop_mediated已经乘过100
    prop_is_percent = FALSE,
    
    # TRUE：同一Cohort × Exposure × Outcome只显示第一行
    # FALSE：每一行都显示Outcome
    outcome_once = TRUE,
    
    output_file = NULL,
    width = 15,
    height = NULL,
    dpi = 600
) {
  
  library(dplyr)
  library(ggplot2)
  library(patchwork)
  
  analysis_mode <- match.arg(analysis_mode)
  
  dat <- data
  
  # 1. 兼容Protein和Mediator两种列名

  if (!"Protein" %in% names(dat)) {
    
    if ("Mediator" %in% names(dat)) {
      
      dat <- dat %>%
        mutate(
          Protein = as.character(Mediator)
        )
      
    } else {
      
      stop(
        "数据中必须包含Protein或Mediator变量。"
      )
    }
  }
  
  required_vars <- c(
    "Exposure",
    "Protein",
    "Outcome",
    "Cohort",
    "ACME",
    "ACME_CI_low",
    "ACME_CI_high",
    "Prop_mediated"
  )
  
  missing_vars <- setdiff(
    required_vars,
    names(dat)
  )
  
  if (length(missing_vars) > 0) {
    
    stop(
      paste0(
        "数据中缺少以下变量：",
        paste(
          missing_vars,
          collapse = ", "
        )
      )
    )
  }
  
  if (
    length(outcome_once) != 1 ||
    is.na(outcome_once) ||
    !is.logical(outcome_once)
  ) {
    
    stop(
      "outcome_once必须设置为TRUE或FALSE。"
    )
  }
  
  # 2. 数值转换函数

  parse_numeric <- function(x) {
    
    if (is.numeric(x)) {
      return(x)
    }
    
    suppressWarnings(
      as.numeric(
        gsub(
          pattern = "%",
          replacement = "",
          x = trimws(as.character(x)),
          fixed = TRUE
        )
      )
    )
  }
  
  parse_p_value <- function(x) {
    
    if (is.numeric(x)) {
      return(x)
    }
    
    x_chr <- trimws(
      as.character(x)
    )
    
    less_than <- grepl(
      "^<",
      x_chr
    )
    
    x_num <- suppressWarnings(
      as.numeric(
        sub(
          "^<\\s*",
          "",
          x_chr
        )
      )
    )
    
    # 例如<0.001暂时转换成0.0005用于筛选
    x_num[
      less_than & !is.na(x_num)
    ] <-
      x_num[
        less_than & !is.na(x_num)
      ] / 2
    
    x_num
  }
  
  numeric_vars <- c(
    "ACME",
    "ACME_CI_low",
    "ACME_CI_high",
    "Prop_mediated"
  )
  
  for (v in numeric_vars) {
    
    dat[[v]] <- parse_numeric(
      dat[[v]]
    )
  }
  
  # 3. 筛选FDR校正后的中介效应

  if (show_only_sig) {
    
    if ("ACME_FDR" %in% names(dat)) {
      
      dat <- dat %>%
        mutate(
          .ACME_FDR_numeric =
            parse_p_value(ACME_FDR)
        ) %>%
        filter(
          !is.na(.ACME_FDR_numeric),
          .ACME_FDR_numeric < fdr_cutoff
        )
      
    } else if (
      "ACME_significance" %in% names(dat)
    ) {
      
      dat <- dat %>%
        filter(
          !is.na(ACME_significance),
          ACME_significance %in% c(
            "FDR significant",
            "FDR < 0.05"
          )
        )
      
    } else {
      
      stop(
        paste0(
          "show_only_sig = TRUE，",
          "但数据中既没有ACME_FDR，",
          "也没有ACME_significance。"
        )
      )
    }
  }
  
  if (nrow(dat) == 0) {
    stop("没有符合条件的中介分析结果。")
  }
  
  # 4. 判断总体分析或性别分层分析

  gender_exists <-
    "Gender" %in% names(dat)
  
  if (gender_exists) {
    
    gender_values <- unique(
      tolower(
        trimws(
          as.character(
            dat$Gender[
              !is.na(dat$Gender)
            ]
          )
        )
      )
    )
    
  } else {
    
    gender_values <- character(0)
  }
  
  overall_labels <- c(
    "all",
    "overall",
    "total",
    "combined",
    "all participants",
    "全人群",
    "总体"
  )
  
  if (analysis_mode == "auto") {
    
    if (
      !gender_exists ||
      length(gender_values) == 0 ||
      all(gender_values %in% overall_labels)
    ) {
      
      analysis_mode <- "overall"
      
    } else {
      
      analysis_mode <- "sex_stratified"
    }
  }
  
  if (
    analysis_mode == "sex_stratified" &&
    !gender_exists
  ) {
    
    stop(
      paste0(
        "analysis_mode = 'sex_stratified'时，",
        "数据必须包含Gender变量。"
      )
    )
  }
  
  # 防止误把男女分层结果当成总体结果
  sex_labels_present <- intersect(
    gender_values,
    c(
      "female",
      "male",
      "women",
      "men",
      "woman",
      "man",
      "f",
      "m"
    )
  )
  
  if (
    analysis_mode == "overall" &&
    length(sex_labels_present) >= 2
  ) {
    
    warning(
      paste0(
        "数据中同时包含男性和女性分层结果。",
        "总体模式不会自动合并男女估计值，",
        "请确认传入的是总体模型结果。"
      )
    )
  }
  
  if (analysis_mode == "overall") {
    
    dat$Gender <- "Overall"
    
  } else {
    
    gender_lower <- tolower(
      trimws(
        as.character(dat$Gender)
      )
    )
    
    dat$Gender <- case_when(
      
      gender_lower %in% c(
        "female",
        "women",
        "woman",
        "f"
      ) ~ "Female",
      
      gender_lower %in% c(
        "male",
        "men",
        "man",
        "m"
      ) ~ "Male",
      
      TRUE ~ as.character(dat$Gender)
    )
  }
  
  # 5. 整理变量

  dat <- dat %>%
    mutate(
      .original_order = row_number(),
      Cohort = as.character(Cohort),
      Exposure = as.character(Exposure),
      Protein = as.character(Protein),
      Outcome = as.character(Outcome),
      Gender = as.character(Gender)
    )
  
  # Cohort按照原始出现顺序排列
  cohort_levels <- dat %>%
    distinct(
      Cohort,
      .keep_all = TRUE
    ) %>%
    arrange(.original_order) %>%
    pull(Cohort)
  
  # ALSPAC-G0脂肪酸预设顺序
  g0_exposure_order <- c(
    "C22:6 n-3",
    "C18:2 n-6",
    "n3PUFA",
    "n6PUFA",
    "SFA",
    "MUFA",
    "PUFA",
    "n6PUFA/n3PUFA",
    "PUFA/MUFA"
  )
  
  exposure_order_df <- dat %>%
    group_by(Cohort) %>%
    group_modify(
      ~ {
        
        cohort_name <- .y$Cohort[[1]]
        
        temp <- .x %>%
          distinct(
            Exposure,
            .keep_all = TRUE
          )
        
        if (cohort_name == "ALSPAC-G0") {
          
          temp %>%
            mutate(
              .exposure_rank = match(
                Exposure,
                g0_exposure_order
              ),
              
              .exposure_rank = ifelse(
                is.na(.exposure_rank),
                length(g0_exposure_order) +
                  .original_order,
                .exposure_rank
              )
            ) %>%
            arrange(
              .exposure_rank,
              .original_order
            ) %>%
            transmute(
              Exposure,
              exposure_order = row_number()
            )
          
        } else {
          
          temp %>%
            arrange(.original_order) %>%
            transmute(
              Exposure,
              exposure_order = row_number()
            )
        }
      }
    ) %>%
    ungroup()
  
  # 6. 最终排序和中介比例计算

  prop_multiplier <-
    if (isTRUE(prop_is_percent)) {
      1
    } else {
      100
    }
  
  dat <- dat %>%
    mutate(
      cohort_order = match(
        Cohort,
        cohort_levels
      )
    ) %>%
    left_join(
      exposure_order_df,
      by = c(
        "Cohort",
        "Exposure"
      )
    ) %>%
    arrange(
      cohort_order,
      exposure_order,
      .original_order
    ) %>%
    mutate(
      # 第一行对应最大的row_id
      row_id = rev(
        seq_len(n())
      ),
      
      # 正确计算每一行的中介比例
      Prop_mediated_pct =
        Prop_mediated * prop_multiplier,
      
      Prop_mediated_label = ifelse(
        is.na(Prop_mediated_pct),
        "",
        sprintf(
          "%.1f",
          Prop_mediated_pct
        )
      ),
      
      row_background = ifelse(
        seq_len(n()) %% 2 == 0,
        "grey",
        "white"
      )
    )
  
  # 7. 各文字列的位置

  # 每个Cohort显示一次
  cohort_position_df <- dat %>%
    group_by(Cohort) %>%
    summarise(
      y = max(row_id),
      label = first(Cohort),
      .groups = "drop"
    )
  
  # 每个Cohort × Exposure显示一次
  exposure_position_df <- dat %>%
    group_by(
      Cohort,
      Exposure
    ) %>%
    summarise(
      y = max(row_id),
      label = first(Exposure),
      .groups = "drop"
    )
  
  # 每一行显示Protein
  protein_position_df <- dat %>%
    transmute(
      y = row_id,
      label = Protein
    )
  
  # 中介比例每一行显示
  prop_position_df <- dat %>%
    transmute(
      y = row_id,
      label = Prop_mediated_label
    )
  
  # 8. Outcome名称显示方式

  if (isTRUE(outcome_once)) {
    
    # 同一Cohort × Exposure × Outcome只显示第一行
    #
    # 因为row_id由上至下递减，
    # max(row_id)对应图片中的第一行
    outcome_position_df <- dat %>%
      group_by(
        Cohort,
        Exposure,
        Outcome
      ) %>%
      summarise(
        y = max(row_id),
        label = first(Outcome),
        .groups = "drop"
      )
    
  } else {
    
    # 每一行都显示Outcome
    outcome_position_df <- dat %>%
      transmute(
        y = row_id,
        label = Outcome
      )
  }
  
  # 9. Exposure分隔线

  exposure_range <- dat %>%
    group_by(
      Cohort,
      Exposure
    ) %>%
    summarise(
      y_min = min(row_id),
      y_max = max(row_id),
      .groups = "drop"
    ) %>%
    arrange(
      desc(y_max)
    )
  
  if (nrow(exposure_range) > 1) {
    
    exposure_separator_df <-
      exposure_range %>%
      slice_head(
        n = nrow(exposure_range) - 1
      ) %>%
      transmute(
        separator_y = y_min - 0.5
      )
    
  } else {
    
    exposure_separator_df <-
      data.frame(
        separator_y = numeric(0)
      )
  }
  
  # 10. Cohort分隔线

  cohort_range <- dat %>%
    group_by(Cohort) %>%
    summarise(
      y_min = min(row_id),
      y_max = max(row_id),
      .groups = "drop"
    ) %>%
    arrange(
      desc(y_max)
    )
  
  if (nrow(cohort_range) > 1) {
    
    cohort_separator_df <-
      cohort_range %>%
      slice_head(
        n = nrow(cohort_range) - 1
      ) %>%
      transmute(
        separator_y = y_min - 0.5
      )
    
  } else {
    
    cohort_separator_df <-
      data.frame(
        separator_y = numeric(0)
      )
  }
  
  # 11. 交替行背景

  background_df <- dat %>%
    transmute(
      row_id,
      xmin = -Inf,
      xmax = Inf,
      ymin = row_id - 0.5,
      ymax = row_id + 0.5,
      row_background
    )
  
  # 12. Forest plot横坐标范围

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
  
  if (
    !is.finite(x_range) ||
    x_range == 0
  ) {
    x_range <- 1
  }
  
  x_min_plot <-
    x_min - 0.08 * x_range
  
  x_max_plot <-
    x_max + 0.08 * x_range
  
  title_line_y <-
    nrow(dat) + 0.46
  
  # 13. 公共图层

  add_background <- function() {
    
    geom_rect(
      data = background_df %>%
        filter(
          row_background == "grey"
        ),
      aes(
        xmin = xmin,
        xmax = xmax,
        ymin = ymin,
        ymax = ymax
      ),
      inherit.aes = FALSE,
      fill = "grey95",
      colour = NA
    )
  }
  
  add_exposure_separator <- function() {
    
    geom_hline(
      data = exposure_separator_df,
      aes(
        yintercept = separator_y
      ),
      inherit.aes = FALSE,
      linewidth = 0.30,
      colour = "grey80"
    )
  }
  
  add_cohort_separator <- function() {
    
    geom_hline(
      data = cohort_separator_df,
      aes(
        yintercept = separator_y
      ),
      inherit.aes = FALSE,
      linewidth = 0.9,
      colour = "grey35"
    )
  }
  
  add_title_line <- function() {
    
    geom_hline(
      yintercept = title_line_y,
      linewidth = 0.7,
      colour = "black"
    )
  }
  
  common_y_scale <- scale_y_continuous(
    limits = c(
      0.5,
      nrow(dat) + 0.5
    ),
    expand = c(0, 0)
  )
  
  common_theme <- theme_void() +
    theme(
      plot.margin = ggplot2::margin(
        t = 5,
        r = 3,
        b = 5,
        l = 3
      )
    )
  
  # 14. 生成文字列的函数

  make_text_panel <- function(
    panel_data,
    title,
    text_size = 4,
    bold = FALSE,
    centre = FALSE,
    title_hjust = 0
  ) {
    
    ggplot() +
      
      add_background() +
      add_exposure_separator() +
      add_cohort_separator() +
      add_title_line() +
      
      geom_text(
        data = panel_data,
        aes(
          y = y,
          label = label
        ),
        x = if (centre) 0.5 else 0,
        hjust = if (centre) 0.5 else 0,
        size = text_size,
        fontface =
          if (bold) "bold" else "plain"
      ) +
      
      scale_x_continuous(
        limits = c(0, 1),
        expand = c(0, 0)
      ) +
      
      common_y_scale +
      
      labs(
        title = title
      ) +
      
      common_theme +
      
      theme(
        plot.title = element_text(
          size = 14,
          face = "bold",
          hjust = title_hjust
        )
      )
  }
  
  # 15. 各文字面板

  p_cohort <- make_text_panel(
    panel_data = cohort_position_df,
    title = "Cohort",
    text_size = 4.1,
    bold = TRUE
  )
  
  p_exposure <- make_text_panel(
    panel_data = exposure_position_df,
    title = "Fatty acid",
    text_size = 4.2,
    bold = TRUE
  )
  
  p_protein <- make_text_panel(
    panel_data = protein_position_df,
    title = "Protein mediator",
    text_size = 4.0
  )
  
  p_prop <- make_text_panel(
    panel_data = prop_position_df,
    title = "Prop. mediated (%)",
    text_size = 4.0,
    centre = TRUE,
    title_hjust = 0.5
  )
  
  p_outcome <- make_text_panel(
    panel_data = outcome_position_df,
    title = "Body composition",
    text_size = 4.0
  )
  
  # 16. Forest plot

  p_forest <- ggplot(
    dat,
    aes(
      x = ACME,
      y = row_id
    )
  ) +
    
    add_background() +
    add_exposure_separator() +
    add_cohort_separator() +
    add_title_line() +
    
    geom_vline(
      xintercept = 0,
      linetype = 2,
      linewidth = 0.6,
      colour = "grey35"
    )
  
  # 总体模式
  if (analysis_mode == "overall") {
    
    p_forest <- p_forest +
      
      geom_errorbarh(
        aes(
          xmin = ACME_CI_low,
          xmax = ACME_CI_high
        ),
        height = 0.20,
        linewidth = 0.70,
        colour = overall_colour
      ) +
      
      geom_point(
        size = 3.2,
        colour = overall_colour
      )
    
  } else {
    
    # 性别分层模式
    gender_levels <-
      unique(dat$Gender)
    
    colour_values <- c(
      "Female" = "#B65A78",
      "Male" = "#3B73A5"
    )
    
    unknown_levels <- setdiff(
      gender_levels,
      names(colour_values)
    )
    
    if (length(unknown_levels) > 0) {
      
      additional_colours <- rep(
        c(
          "#4E8A72",
          "#8A6FB0",
          "#C47A3D",
          "#68788A"
        ),
        length.out =
          length(unknown_levels)
      )
      
      colour_values <- c(
        colour_values,
        setNames(
          additional_colours,
          unknown_levels
        )
      )
    }
    
    colour_values <-
      colour_values[gender_levels]
    
    p_forest <- p_forest +
      
      geom_errorbarh(
        aes(
          xmin = ACME_CI_low,
          xmax = ACME_CI_high,
          colour = Gender
        ),
        height = 0.20,
        linewidth = 0.70
      ) +
      
      geom_point(
        aes(
          colour = Gender
        ),
        size = 3.2
      ) +
      
      scale_colour_manual(
        values = colour_values,
        drop = FALSE
      )
  }
  
  p_forest <- p_forest +
    
    scale_x_continuous(
      limits = c(
        x_min_plot,
        x_max_plot
      ),
      expand = c(0, 0)
    ) +
    
    common_y_scale +
    
    labs(
      title = "Indirect effect",
      x = "ACME (95% CI)",
      y = NULL,
      colour = NULL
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
      
      legend.position =
        if (analysis_mode == "overall") {
          "none"
        } else {
          "bottom"
        },
      
      legend.text = element_text(
        size = 10
      ),
      
      plot.margin = ggplot2::margin(
        t = 5,
        r = 3,
        b = 5,
        l = 3
      )
    )
  
  # 17. 合并图片

  final_plot <-
    
    p_cohort +
    p_exposure +
    p_protein +
    p_forest +
    p_prop +
    p_outcome +
    
    plot_layout(
      widths = c(
        0.85,
        1.10,
        1.05,
        2.40,
        1.20,
        1.90
      ),
      guides = "collect"
    )
  
  if (analysis_mode == "overall") {
    
    final_plot <- final_plot &
      theme(
        legend.position = "none"
      )
    
  } else {
    
    final_plot <- final_plot &
      theme(
        legend.position = "bottom"
      )
  }
  
  # 18. 自动计算图片高度

  if (is.null(height)) {
    
    height <- max(
      5.5,
      0.43 * nrow(dat) + 1.8
    )
  }
  
  # 19. 保存图片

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
  
  # 保存实际绘图数据，便于检查
  attr(
    final_plot,
    "plot_data"
  ) <- dat
  
  return(final_plot)
}



plot_tripartite_mediation_matrix_rowfacet <- function(
    data,
    cohort = "GNHS",
    fdr_cutoff = 0.05,
    show_only_sig = TRUE,
    overall_only = TRUE,
    exposure_order = NULL,
    outcome_order = NULL,
    negative_colour = "#3F7185",
    positive_colour = "#D99A88",
    zero_colour = "#A5A5A5",
    point_size = 3.5,
    show_domain_background = TRUE,
    show_domain_separators = TRUE,
    separator_colour = "#A8B5BF",
    separator_linewidth = 0.65,
    show_cell_grid = TRUE,
    cell_grid_colour = "#CFD9E2",
    cell_grid_linewidth = 0.35,
    strip_background = TRUE,
    strip_fill = "#EDF3F7",
    show_exposure_header = TRUE,
    exposure_header = "EXPOSURE | Fatty acid",
    outcome_wrap_width = 24,
    outcome_text_angle = 55,
    show_title = FALSE,
    title = NULL,
    show_caption = FALSE,
    base_size = 11,
    output_file = NULL,
    width = 17,
    height = NULL,
    dpi = 600
) {
  
  if (!requireNamespace("dplyr", quietly = TRUE) ||
      !requireNamespace("ggplot2", quietly = TRUE) ||
      !requireNamespace("gtable", quietly = TRUE)) {
    stop("请先安装 dplyr、ggplot2 和 gtable 包。")
  }
  
  library(dplyr)
  library(ggplot2)
  
  # 1. 检查数据及必要变量
  
  dat <- as.data.frame(data)
  
  if (!"Protein" %in% names(dat)) {
    if ("Mediator" %in% names(dat)) {
      dat$Protein <- dat$Mediator
    } else {
      stop("数据必须包含 Protein 或 Mediator 列。")
    }
  }
  
  needed <- c(
    "Cohort",
    "Exposure",
    "Protein",
    "Outcome",
    "ACME"
  )
  
  missing <- setdiff(needed, names(dat))
  
  if (length(missing) > 0) {
    stop(
      "数据缺少变量：",
      paste(missing, collapse = ", ")
    )
  }
  
  # 2. 数值转换
  
  parse_num <- function(x) {
    
    if (is.numeric(x)) return(x)
    
    suppressWarnings(
      as.numeric(
        gsub(
          ",",
          "",
          trimws(as.character(x)),
          fixed = TRUE
        )
      )
    )
  }
  
  parse_p <- function(x) {
    
    if (is.numeric(x)) return(x)
    
    z <- trimws(as.character(x))
    
    is_less <- grepl("^<", z)
    
    p <- suppressWarnings(
      as.numeric(
        sub("^<\\s*", "", z)
      )
    )
    
    p[is_less & !is.na(p)] <-
      p[is_less & !is.na(p)] / 2
    
    p
  }
  
  dat <- dat %>%
    mutate(
      Cohort = trimws(as.character(Cohort)),
      Exposure = trimws(as.character(Exposure)),
      Protein = trimws(as.character(Protein)),
      Outcome = trimws(as.character(Outcome)),
      ACME = parse_num(ACME)
    )
  
  # 3. 筛选队列及总体结果
  
  if (!is.null(cohort)) {
    dat <- dat %>%
      filter(Cohort %in% cohort)
  }
  
  if (nrow(dat) == 0) {
    stop("指定队列没有数据。")
  }
  
  if (dplyr::n_distinct(dat$Cohort) != 1) {
    stop("请一次只绘制一个队列。")
  }
  
  if (overall_only && "Gender" %in% names(dat)) {
    
    gender_values <- unique(
      tolower(
        trimws(as.character(dat$Gender))
      )
    )
    
    sex_labels <- intersect(
      gender_values,
      c(
        "female", "male",
        "women", "men",
        "woman", "man",
        "f", "m"
      )
    )
    
    is_g0 <- grepl(
      "G0",
      unique(dat$Cohort),
      ignore.case = TRUE
    )
    
    if (length(sex_labels) > 0 && !is_g0) {
      stop(
        "检测到性别分层标签，请输入总体模型结果。"
      )
    }
  }
  
  # 4. 按ACME FDR筛选
  
  if (show_only_sig) {
    
    if ("ACME_FDR" %in% names(dat)) {
      
      dat <- dat %>%
        mutate(
          .ACME_FDR_numeric = parse_p(ACME_FDR)
        ) %>%
        filter(
          !is.na(.ACME_FDR_numeric),
          .ACME_FDR_numeric < fdr_cutoff
        )
      
    } else if ("ACME_significance" %in% names(dat)) {
      
      dat <- dat %>%
        filter(
          ACME_significance %in% c(
            "FDR significant",
            "FDR < 0.05"
          )
        )
      
    } else {
      stop(
        "缺少 ACME_FDR 或 ACME_significance 列。"
      )
    }
  }
  
  dat <- dat %>%
    filter(
      !is.na(Exposure),
      !is.na(Protein),
      !is.na(Outcome),
      !is.na(ACME),
      nzchar(Exposure),
      nzchar(Protein),
      nzchar(Outcome)
    )
  
  if (nrow(dat) == 0) {
    stop("筛选后没有符合条件的中介分析结果。")
  }
  
  # 5. 检查重复三元组合
  
  duplicates <- dat %>%
    count(
      Cohort,
      Exposure,
      Protein,
      Outcome
    ) %>%
    filter(n > 1)
  
  if (nrow(duplicates) > 0) {
    stop(
      "存在重复的 Exposure-Protein-Outcome 组合，请检查数据。"
    )
  }
  
  # 6. ACME方向
  
  dat <- dat %>%
    mutate(
      Direction = case_when(
        ACME < 0 ~ "Negative ACME",
        ACME > 0 ~ "Positive ACME",
        TRUE ~ "Zero ACME"
      ),
      Direction = factor(
        Direction,
        levels = c(
          "Negative ACME",
          "Positive ACME",
          "Zero ACME"
        )
      )
    )
  
  # 7. 明确指定体成分分类
  
  adiposity_vars <- c(
    "Whole Body Fat %",
    "Trunk Fat %",
    "Android Fat %",
    "Gynoid Fat %",
    "Android-to-Gynoid Fat Ratio",
    "Fat Mass Index"
  )
  
  bmd_vars <- c(
    "Whole Body BMD",
    "Whole Body Less Head BMD",
    "Lumbar Spine BMD",
    "Spine BMD",
    "Total Hip BMD",
    "Femoral Neck BMD",
    "Pelvis BMD"
  )
  
  muscle_vars <- c(
    "Appendicular Skeletal Muscle Mass",
    "Appendicular Skeletal Muscle Mass Index",
    "Appendicular Skeletal Muscle Mass-to-Weight Ratio",
    "Whole Body Lean Index",
    "Whole Body Fat-Free Mass Index",
    "Fat-Free-to-Fat Mass Ratio"
  )
  
  if (is.null(outcome_order)) {
    
    outcome_order <- c(
      adiposity_vars,
      bmd_vars,
      muscle_vars
    )
  }
  
  classify_outcome <- function(x) {
    
    x <- trimws(as.character(x))
    
    if (x %in% adiposity_vars) {
      return("Adiposity")
    }
    
    if (x %in% bmd_vars) {
      return("BMD")
    }
    
    if (x %in% muscle_vars) {
      return("Muscle/lean mass")
    }
    
    return("Other")
  }
  
  # 8. 体成分排序
  
  observed <- unique(dat$Outcome)
  
  domain_levels <- c(
    "Adiposity",
    "BMD",
    "Muscle/lean mass",
    "Other"
  )
  
  outcome_info <- data.frame(
    Outcome = observed,
    OriginalOrder = seq_along(observed),
    stringsAsFactors = FALSE
  ) %>%
    mutate(
      Domain = vapply(
        Outcome,
        classify_outcome,
        character(1)
      ),
      DomainOrder = match(
        Domain,
        domain_levels
      ),
      PreferredOrder = match(
        Outcome,
        outcome_order
      ),
      PreferredOrder = ifelse(
        is.na(PreferredOrder),
        Inf,
        PreferredOrder
      )
    ) %>%
    arrange(
      DomainOrder,
      PreferredOrder,
      OriginalOrder
    )
  
  unclassified <- outcome_info %>%
    filter(Domain == "Other") %>%
    pull(Outcome)
  
  if (length(unclassified) > 0) {
    warning(
      "未识别的结局将排在最后：",
      paste(unclassified, collapse = ", ")
    )
  }
  
  outcome_levels <- outcome_info$Outcome
  
  dat$Outcome <- factor(
    dat$Outcome,
    levels = outcome_levels
  )
  
  # 9. 设置脂肪酸分面顺序
  
  observed_exposures <- unique(dat$Exposure)
  
  exposure_levels <- if (is.null(exposure_order)) {
    
    observed_exposures
    
  } else {
    
    c(
      intersect(
        exposure_order,
        observed_exposures
      ),
      setdiff(
        observed_exposures,
        exposure_order
      )
    )
  }
  
  dat$Exposure <- factor(
    dat$Exposure,
    levels = exposure_levels
  )
  
  # 10. 设置每个脂肪酸内部的蛋白质顺序
  
  protein_order_df <- dat %>%
    count(
      Exposure,
      Protein,
      name = "N_associations"
    ) %>%
    mutate(
      ExposureOrder = match(
        as.character(Exposure),
        exposure_levels
      )
    ) %>%
    arrange(
      ExposureOrder,
      desc(N_associations),
      Protein
    ) %>%
    mutate(
      Protein_key = sprintf(
        "PROTEIN_%04d",
        row_number()
      )
    )
  
  protein_labels <- setNames(
    protein_order_df$Protein,
    protein_order_df$Protein_key
  )
  
  dat <- dat %>%
    left_join(
      protein_order_df %>%
        dplyr::select(
          Exposure,
          Protein,
          Protein_key
        ),
      by = c("Exposure", "Protein")
    ) %>%
    mutate(
      Protein_key = factor(
        Protein_key,
        levels = rev(
          protein_order_df$Protein_key
        )
      )
    )
  
  # 11. 保留完整的体成分名称
  
  format_outcome <- function(x) {
    
    if (
      is.null(outcome_wrap_width) ||
      outcome_wrap_width <= 0
    ) {
      return(as.character(x))
    }
    
    vapply(
      as.character(x),
      function(label) {
        paste(
          strwrap(
            label,
            width = outcome_wrap_width
          ),
          collapse = "\n"
        )
      },
      character(1)
    )
  }
  
  # 12. 根据体成分类别计算背景区间
  
  group_runs <- rle(
    outcome_info$Domain
  )
  
  ends <- cumsum(
    group_runs$lengths
  )
  
  starts <- c(
    1,
    head(ends, -1) + 1
  )
  
  domain_bands <- data.frame(
    Domain = group_runs$values,
    xmin = starts - 0.5,
    xmax = ends + 0.5,
    stringsAsFactors = FALSE
  )
  
  domain_colours <- c(
    "Adiposity" = "#F3F7FA",
    "BMD" = "#FBF7F2",
    "Muscle/lean mass" = "#F3F8F4",
    "Other" = "#F8F8F8"
  )
  
  # 13. 新增：计算三类体成分之间的分隔线位置
  # 只在类别交界处画线
  # 不在同类体成分内部画线
  
  main_domains <- c(
    "Adiposity",
    "BMD",
    "Muscle/lean mass"
  )
  
  separator_positions <- numeric(0)
  
  if (length(group_runs$values) > 1) {
    
    previous_domains <- head(
      group_runs$values,
      -1
    )
    
    next_domains <- tail(
      group_runs$values,
      -1
    )
    
    separator_indices <- which(
      previous_domains %in% main_domains &
        next_domains %in% main_domains
    )
    
    if (length(separator_indices) > 0) {
      
      separator_positions <-
        ends[separator_indices] + 0.5
    }
  }
  
  # 14. 计算每个蛋白质-体成分单元格之间的边界线
  # 纵线：相邻体成分之间（每个分面共享相同x坐标）
  cell_vlines <- if (length(outcome_levels) >= 2) {
    seq(1.5, length(outcome_levels) - 0.5, by = 1)
  } else {
    numeric(0)
  }
  
  # 横线：每个脂肪酸分面单独计算；free_y分面坐标从1开始
  protein_counts <- protein_order_df %>%
    dplyr::count(Exposure, name = "N_proteins")
  
  cell_hlines <- do.call(
    rbind,
    lapply(seq_len(nrow(protein_counts)), function(i) {
      n_i <- protein_counts$N_proteins[i]
      if (n_i < 2) return(NULL)
      data.frame(
        Exposure = factor(
          rep(as.character(protein_counts$Exposure[i]), n_i - 1),
          levels = exposure_levels
        ),
        yintercept = seq(1.5, n_i - 0.5, by = 1)
      )
    })
  )
  
  # 15. 自动计算图片高度
  
  total_protein_rows <- nrow(
    protein_order_df
  )
  
  n_exposures <- length(
    exposure_levels
  )
  
  if (is.null(height)) {
    height <- max(
      6.5,
      2.8 +
        0.25 * total_protein_rows +
        0.15 * n_exposures
    )
  }
  
  # 15. 图形标题
  
  if (!show_title) {
    
    title <- NULL
    
  } else if (is.null(title)) {
    
    title <- paste0(
      "Protein-mediated associations in ",
      unique(dat$Cohort)
    )
  }
  
  # 16. 图注
  
  caption_text <- NULL
  
  if (show_caption) {
    
    caption_text <- if (show_only_sig) {
      
      paste0(
        "Each dot represents a significant ",
        "fatty acid-protein-body composition ",
        "mediation association (ACME FDR < ",
        fdr_cutoff,
        ")."
      )
      
    } else {
      
      paste0(
        "Each dot represents a ",
        "fatty acid-protein-body composition ",
        "mediation association."
      )
    }
  }
  
  # 17. 初始化绘图
  
  p <- ggplot(
    dat,
    aes(
      x = Outcome,
      y = Protein_key
    )
  )
  
  # 18. 添加三类体成分背景颜色
  
  if (show_domain_background) {
    
    for (d in unique(domain_bands$Domain)) {
      
      band <- domain_bands[
        domain_bands$Domain == d,
        ,
        drop = FALSE
      ]
      
      p <- p +
        geom_rect(
          data = band,
          aes(
            xmin = xmin,
            xmax = xmax,
            ymin = -Inf,
            ymax = Inf
          ),
          inherit.aes = FALSE,
          fill = unname(
            domain_colours[d]
          ),
          colour = NA
        )
    }
  }
  
  # 19. 在彩色背景上绘制每个单元格的横竖网格线
  # 必须位于geom_rect之后，否则网格会被背景色覆盖
  # 同时须位于geom_point之前，以免线条遮挡圆点
  if (show_cell_grid) {
    if (length(cell_vlines) > 0) {
      p <- p + geom_vline(
        xintercept = cell_vlines,
        colour = cell_grid_colour,
        linewidth = cell_grid_linewidth,
        linetype = "solid"
      )
    }
    if (!is.null(cell_hlines) && nrow(cell_hlines) > 0) {
      p <- p + geom_hline(
        data = cell_hlines,
        aes(yintercept = yintercept),
        inherit.aes = FALSE,
        colour = cell_grid_colour,
        linewidth = cell_grid_linewidth,
        linetype = "solid"
      )
    }
  }
  
  # 20. 体脂、BMD、骨骼肌之间的分隔线
  # 比单元格网格线略粗，突出领域边界
  
  if (
    show_domain_separators &&
    length(separator_positions) > 0
  ) {
    
    p <- p +
      geom_vline(
        xintercept = separator_positions,
        colour = separator_colour,
        linewidth = separator_linewidth,
        linetype = "solid"
      )
  }
  
  # 21. 绘制中介关联圆点
  
  p <- p +
    
    geom_point(
      aes(
        fill = Direction
      ),
      shape = 21,
      size = point_size,
      colour = "white",
      stroke = 0.45,
      alpha = 1
    ) +
    
    scale_fill_manual(
      values = c(
        "Negative ACME" = negative_colour,
        "Positive ACME" = positive_colour,
        "Zero ACME" = zero_colour
      ),
      name = NULL,
      drop = TRUE
    ) +
    
    scale_x_discrete(
      labels = format_outcome,
      drop = FALSE,
      expand = expansion(
        add = 0.5
      )
    ) +
    
    scale_y_discrete(
      labels = function(x) {
        unname(protein_labels[x])
      },
      drop = TRUE,
      expand = expansion(
        add = 0.45
      )
    ) +
    
    facet_grid(
      rows = vars(Exposure),
      scales = "free_y",
      space = "free_y",
      drop = TRUE
    ) +
    
    labs(
      title = title,
      x = "OUTCOME | Body composition",
      y = "MEDIATOR | Protein",
      caption = caption_text
    ) +
    
    theme_minimal(
      base_size = base_size,
      base_family = "sans"
    ) +
    
    theme(
      
      plot.background = element_rect(
        fill = "white",
        colour = NA
      ),
      
      panel.background = element_rect(
        fill = "white",
        colour = NA
      ),
      
      plot.title = element_text(
        size = 15,
        face = "bold",
        colour = "#29485C",
        hjust = 0.5,
        margin = ggplot2::margin(b = 10)
      ),
      
      axis.title.x = element_text(
        size = 12,
        face = "bold",
        colour = "#29485C",
        margin = ggplot2::margin(t = 12)
      ),
      
      axis.title.y = element_text(
        size = 12,
        face = "bold",
        colour = "#29485C",
        margin = ggplot2::margin(r = 12)
      ),
      
      axis.text.x = element_text(
        size = 9.5,
        angle = outcome_text_angle,
        hjust = 1,
        vjust = 1,
        lineheight = 0.95,
        colour = "#344054"
      ),
      
      axis.text.y = element_text(
        size = 10.5,
        colour = "#344054"
      ),
      
      axis.ticks = element_blank(),
      
      # 关闭默认穿过圆点中心的网格线，改用上面的单元格边界线
      panel.grid.major.x = element_blank(),
      panel.grid.major.y = element_blank(),
      
      panel.grid.minor = element_blank(),
      
      panel.border = element_rect(
        colour = "#DFE6EB",
        fill = NA,
        linewidth = 0.35
      ),
      
      panel.spacing.y = grid::unit(
        0.15,
        "cm"
      ),
      
      # 右侧脂肪酸分面保留底色
      
      strip.background.y = if (strip_background) {
        element_rect(
          fill = strip_fill,
          colour = "#DAE4EB",
          linewidth = 0.35
        )
      } else {
        element_blank()
      },
      
      strip.text.y.right = element_text(
        angle = 0,
        size = 11,
        face = "bold",
        colour = "#315B9F",
        margin = ggplot2::margin(
          t = 5,
          r = 10,
          b = 5,
          l = 10
        )
      ),
      
      strip.placement = "outside",
      
      legend.position = "bottom",
      
      legend.direction = "horizontal",
      
      legend.justification = "center",
      
      legend.text = element_text(
        size = 10.5,
        colour = "#344054"
      ),
      
      legend.key = element_rect(
        fill = "white",
        colour = NA
      ),
      
      plot.caption = element_text(
        size = 9,
        colour = "#667788",
        hjust = 0,
        margin = ggplot2::margin(t = 10)
      ),
      
      plot.caption.position = "plot",
      
      plot.margin = ggplot2::margin(
        t = 12,
        r = 12,
        b = 12,
        l = 12
      )
    ) +
    
    guides(
      fill = guide_legend(
        nrow = 1,
        override.aes = list(
          shape = 21,
          size = point_size,
          colour = "white",
          alpha = 1
        )
      )
    )
  
  # 21. 创建gtable对象
  
  final_grob <- ggplot2::ggplotGrob(p)
  
  # 22. 右侧脂肪酸列顶部的EXPOSURE表头
  # 表头不加背景颜色
  
  if (show_exposure_header) {
    
    strip_ids <- grep(
      "^strip-r",
      final_grob$layout$name
    )
    
    if (length(strip_ids) == 0) {
      stop(
        "没有找到右侧脂肪酸分面，请检查ggplot2版本。"
      )
    }
    
    strip_left <- min(
      final_grob$layout$l[strip_ids]
    )
    
    strip_right <- max(
      final_grob$layout$r[strip_ids]
    )
    
    strip_top <- min(
      final_grob$layout$t[strip_ids]
    )
    
    final_grob <- gtable::gtable_add_rows(
      final_grob,
      heights = grid::unit(
        0.66,
        "cm"
      ),
      pos = strip_top - 1
    )
    
    exposure_header_grob <- grid::textGrob(
      label = exposure_header,
      x = 0.5,
      y = 0.5,
      just = "centre",
      gp = grid::gpar(
        fontsize = 11,
        fontface = "bold",
        col = "#29485C"
      )
    )
    
    final_grob$widths[strip_left] <-
      grid::unit.pmax(
        final_grob$widths[strip_left],
        grid::unit(
          4.3,
          "cm"
        )
      )
    
    final_grob <- gtable::gtable_add_grob(
      final_grob,
      grobs = exposure_header_grob,
      t = strip_top,
      b = strip_top,
      l = strip_left,
      r = strip_right,
      clip = "off",
      name = "exposure_column_header"
    )
  }
  
  # 23. 保存绘图数据及辅助信息
  
  attr(final_grob, "plot_data") <- dat
  
  attr(final_grob, "ggplot") <- p
  
  attr(final_grob, "outcome_order") <-
    outcome_levels
  
  attr(final_grob, "outcome_domains") <-
    outcome_info
  
  attr(final_grob, "separator_positions") <-
    separator_positions
  
  attr(final_grob, "cell_vlines") <- cell_vlines
  attr(final_grob, "cell_hlines") <- cell_hlines
  
  # 24. 显示图形
  
  grid::grid.newpage()
  
  grid::grid.draw(final_grob)
  
  # 25. 导出PDF或PNG
  
  if (!is.null(output_file)) {
    
    dir.create(
      dirname(output_file),
      recursive = TRUE,
      showWarnings = FALSE
    )
    
    ggplot2::ggsave(
      filename = output_file,
      plot = final_grob,
      width = width,
      height = height,
      units = "in",
      dpi = dpi,
      bg = "white",
      limitsize = FALSE
    )
  }
  
  invisible(final_grob)
}
####*********混杂*********####
####只取基线的混杂####
#*****************************************4000之前基线混杂
Cov_F0 <- read_excel(paste0(path_root, "2.2 中大队列/database/大队列数据库整理/原始数据库/GNHS_基本信息_F01234_20230214_VF.xlsx"),sheet = "F0")

# 计算准确的F0年龄
F0_surveyTimes <- read_sav(paste0(path_root, "2.2 中大队列/database/大队列数据库整理/原始数据库/5010调查时间及随访间隔（重新编制）__6-1-2017_VF.sav"))

Cov_F0 <- merge(Cov_F0, F0_surveyTimes[,c("编号","调查时间_F0")], by.x = "ID", by.y = "编号")
Cov_F0$`调查时间_F0` <- as.Date(Cov_F0$`调查时间_F0`)
head(Cov_F0$`出生日期_F0`)
Cov_F0$`出生日期_F0` <- as.Date(
  as.numeric(Cov_F0$`出生日期_F0`),
  origin = "1899-12-30"
)
Cov_F0$Age_F0 <- time_length(
  difftime(Cov_F0$调查时间_F0, Cov_F0$出生日期_F0), 
  unit = "years"
)
# 只保留想要的变量
Cov_F0 <- Cov_F0[,c("ID","Age_F0","出生日期_F0","性别_F0","本人教育程度分类_3_F0","家庭人均收入_3_F0","是否吸烟_F0","是否饮酒_F0","是否喝茶_F0","过去一年是否钙片_F0","过去一年是否复合维生素_F0",
                    "脑卒中_F0","心脏病_F0","癫痫_F0","帕金森_F0","老年痴呆_F0","糖尿病_F0","癌症_F0","骨折_F0","雌激素_F0","绝经年限_F0"
)]
colnames(Cov_F0) <- dplyr::recode(colnames(Cov_F0),
                                  "出生日期_F0" = "Birthday_F0",
                                  "性别_F0" = "Sex_F0",
                                  "本人教育程度分类_3_F0" = "Education_F0",
                                  "家庭人均收入_3_F0" = "Income_F0",
                                  "是否吸烟_F0" = "Smoke_F0",
                                  "是否饮酒_F0" = "Alcohol_F0",
                                  "是否喝茶_F0" = "Tea_F0",
                                  "过去一年是否钙片_F0" = "Calcium_F0",
                                  "过去一年是否复合维生素_F0" = "Vitamin_F0",
                                  "骨折_F0" = "Fracture_F0")
#绝经方法：女(0)：取值为0或NA的话即还没绝经赋值为0，如果有年龄数字的话则赋值为1；男(0)：都赋值为0
Cov_F0$Menopause_F0 <- ifelse(Cov_F0$Sex_F0 == 1,0, 
                              ifelse(Cov_F0$`绝经年限_F0`=="NA" | Cov_F0$`绝经年限_F0` == 0, 0, 1))
#只保留4000以内的观测
Cov_F0 <- Cov_F0 %>%
  filter(!grepl("^NL4", ID))
# a <- Cov_F0
# a$Age_F0 <- round(a$Age_F0,0)
# writexl::write_xlsx(a[,c("ID","Age_F0","Sex_F0","Education_F0")], "Document.xlsx")
#*****************************************4000之后基线混杂
Cov_F1 <- read_excel(paste0(path_root, "2.2 中大队列/database/大队列数据库整理/原始数据库/GNHS_基本信息_F01234_20230214_VF.xlsx"),sheet = "F1")

Cov_F1$ID <- sub("^F1", "", Cov_F1$CODE_F1)
Cov_F1 <- Cov_F1 %>%
  filter(grepl("^NL4", ID))
Cov_F1 <- Cov_F1[,c("ID","性别_F1","家庭人均收入_3_F1","是否吸烟_F1","是否饮酒_F1","是否喝茶_F1","过去一年是否钙片_F1","过去一年是否复合维生素_F1",
                    "脑卒中_F1","心脏病_F1","癫痫_F1","帕金森病_F1","老年痴呆_F1","糖尿病_F1","癌症_F1","骨折_F1","绝经年限_F1", "雌激素_F1"
)]
Birthday_NL4 <- read_sav(paste0(path_root, "2.2 中大队列/database/大队列数据库整理/其它/F1NL教育20210806_VF.sav"))
#openxlsx::write.xlsx(Birthday_NL4, "F1NL教育20210806_VF.xlsx")
Cov_F1 <- merge(Cov_F1, Birthday_NL4[,c("CODE", "出生日期","本人教育程度_3")], by.x = "ID", by.y = "CODE")
Cov_F1$`出生日期` <- as.Date(Cov_F1$`出生日期`)
#绝经方法：女(0)：取值为0或NA或-1的话即还没绝经赋值为0，如果有年龄数字的话则赋值为1；男(0)：都赋值为0
Cov_F1$Menopause_F0 <- ifelse(Cov_F1$`性别_F1` == 1,0, 
                              ifelse(Cov_F1$`绝经年限_F1`=="NA" | Cov_F1$`绝经年限_F1` == 0 | Cov_F1$`绝经年限_F1` == -1, 0, 1))
colnames(Cov_F1) <- dplyr::recode(colnames(Cov_F1),
                                  "出生日期" = "Birthday_F0",
                                  "性别_F1" = "Sex_F0",
                                  "本人教育程度_3" = "Education_F0",
                                  "家庭人均收入_3_F1" = "Income_F0",
                                  "是否吸烟_F1" = "Smoke_F0",
                                  "是否饮酒_F1" = "Alcohol_F0",
                                  "是否喝茶_F1" = "Tea_F0",
                                  "过去一年是否钙片_F1" = "Calcium_F0",
                                  "过去一年是否复合维生素_F1" = "Vitamin_F0",
                                  "骨折_F1" = "Fracture_F0",
                                  "脑卒中_F1" = "脑卒中_F0",
                                  "心脏病_F1" = "心脏病_F0",
                                  "癫痫_F1" = "癫痫_F0",
                                  "帕金森病_F1" = "帕金森_F0",
                                  "老年痴呆_F1" = "老年痴呆_F0",
                                  "糖尿病_F1" = "糖尿病_F0",
                                  "癌症_F1" = "癌症_F0",
                                  "绝经年限_F1" = "绝经年限_F0",
                                  "雌激素_F1" = "雌激素_F0")
# 计算F1的年龄
Cov_F1$CODE <- paste0("F1",Cov_F1$ID)
Follow_time <- read.csv(paste0(path_root, "2.2 中大队列/database/大队列数据库整理/原始数据库/FollowData_VF.csv"))
Follow_time$ID <- substr(Follow_time$CODE, 3, nchar(Follow_time$CODE))
Follow_time_BD  <- merge(Follow_time, Cov_F1[,c("CODE","Birthday_F0")], by = "CODE")
Follow_time_BD <- Follow_time_BD[complete.cases(Follow_time_BD),]

Follow_time_BD$FollowDate <- as.Date(Follow_time_BD$FollowDate)
Follow_time_BD$Birthday_F0 <- as.Date(Follow_time_BD$Birthday_F0)
# 把4000之后的F1年龄设为基线年龄
Follow_time_BD$Age_F0 <- time_length(
  difftime(Follow_time_BD$FollowDate, Follow_time_BD$Birthday_F0), 
  unit = "years"
)
# 合并年龄
Cov_F1 <- merge(Cov_F1, Follow_time_BD[,c("ID","Age_F0")], by = "ID")
Cov_F1 <- dplyr::select(Cov_F1,-c("CODE"))
#*****************************************合并基线4000之前之后的基线混杂
Cov_F0_all <- rbind(Cov_F0, Cov_F1)
#雌激素为NA的是男性，所以除了女性有1外，其它直接赋值为0即可
Cov_F0_all$Estrogen_F0 <- ifelse(Cov_F0_all$`雌激素_F0` == 1,1,0)
table(Cov_F0_all$`雌激素_F0`)
table(Cov_F0_all$Estrogen)
#疾病只要之一为1，则新变量Disease就为1
Cov_F0_all$Disease_F0 <- ifelse(Cov_F0_all$`脑卒中_F0` == 1 | Cov_F0_all$`心脏病_F0` == 1 | Cov_F0_all$`癫痫_F0` == 1 | Cov_F0_all$`帕金森_F0` == 1 | Cov_F0_all$`老年痴呆_F0` == 1 | Cov_F0_all$`糖尿病_F0` == 1 | Cov_F0_all$`癌症_F0` == 1, 1, 0)
colnames(Cov_F0_all)
Cov_F0_all <- Cov_F0_all[,c("ID","Age_F0","Birthday_F0","Sex_F0","Education_F0","Smoke_F0", "Alcohol_F0","Tea_F0","Calcium_F0",
                            "Vitamin_F0","Fracture_F0","Menopause_F0","Estrogen_F0","Disease_F0")]
#取值为9也定义为无骨折
Cov_F0_all$Fracture_F0[is.na(Cov_F0_all$Fracture_F0) | Cov_F0_all$Fracture_F0 == "NA" | Cov_F0_all$Fracture_F0 == 9] <- 0
#剔除变量值取值缺失或者为NA的
Cov_F0_all <- Cov_F0_all[!apply(Cov_F0_all, 1, function(row) any(is.na(row) | row == "NA")), ]

####查看每个变量的取值情况####
Cov_F0_all_subset <- Cov_F0_all[, !colnames(Cov_F0_all) %in% c("ID", "Birthday_F0")]
# 创建一个空的数据框，用于存储所有变量的频率表
table_df <- data.frame(Variable = character(), Level = character(), Count = numeric(), stringsAsFactors = FALSE)
# 循环处理每一列，生成频率表
for (col in colnames(Cov_F0_all_subset)) {
  freq_table <- as.data.frame(table(Cov_F0_all_subset[[col]]))
  colnames(freq_table) <- c("Level", "Count")
  freq_table$Variable <- col
  table_df <- rbind(table_df, freq_table)
}
####多次随访的混杂####
#*************************************Met-宽数据
Cov2 <- read_excel(paste0(path_root, "2.2 中大队列/database/大队列数据库整理/原始数据库/GNHS_身高体重MET_VF.xlsx"))

Cov2_wide <- Cov2 %>%
  mutate(across(-ID, as.numeric))
# 4000之前的取F0、F1、F3的均值；4000之后的取F1、F2、F3的均值;允许有缺失值。
Cov2_wide$Met_mean <- ifelse(
  grepl("^NL4", Cov2_wide$ID), 
  rowMeans(Cov2_wide[, c("一天总MET_F1", "一天总MET_F2", "一天总MET_F3")], na.rm = TRUE),  
  rowMeans(Cov2_wide[, c("一天总MET_F0", "一天总MET_F1", "一天总MET_F3")], na.rm = TRUE) 
)
#*************************************营养素-宽数据
Nutrition <- read_excel(paste0(path_root, "2.2 中大队列/database/大队列数据库整理/原始数据库/GNHS_F0123膳食营养素数据_20230206_VF.xlsx"))

Nutrition$ID <- substr(Nutrition$`编号`, 3, nchar(Nutrition$`编号`))
colnames(Nutrition)
Nutrition <- Nutrition[,c("ID","Followup","能量摄入")]
####宽数据
Nutrition_wide <- Nutrition %>%
  # 使用 pivot_wider 转换为宽格式
  pivot_wider(
    names_from = Followup, 
    values_from = c(`能量摄入`),
    names_glue = "F{Followup}{.value}"
  ) %>%
  # 保留 ID 列
  dplyr::select(ID, everything()) %>%
  as.data.frame()
####计算均值
colnames(Nutrition_wide)
Nutrition_wide <- Nutrition_wide %>%
  mutate(across(where(is.list), ~ as.character(.))) %>%  # 先转换 list 为字符
  mutate(across(-ID, as.numeric))  # 再转换数值

Nutrition_wide$Energy_mean <- ifelse(
  grepl("^NL4", Nutrition_wide$ID), 
  rowMeans(Nutrition_wide[, c("F1能量摄入","F2能量摄入","F3能量摄入")], na.rm = TRUE),  
  rowMeans(Nutrition_wide[, c("F0能量摄入", "F1能量摄入", "F3能量摄入")], na.rm = TRUE) 
)
#************************************基线体力活动和营养素
Met_F0_v1 <- Cov2_wide[!grepl("^NL4", Cov2_wide$ID),c("ID", "一天总MET_F0")]
colnames(Met_F0_v1) <- c("ID", "Met_F0")

Met_F0_v2 <- Cov2_wide[grepl("^NL4", Cov2_wide$ID),c("ID", "一天总MET_F1")]
colnames(Met_F0_v2) <- c("ID", "Met_F0")

Met_F0 <- rbind(Met_F0_v1, Met_F0_v2)



Energy_F0_v1 <- Nutrition_wide[!grepl("^NL4", Nutrition_wide$ID),c("ID", "F0能量摄入")]
colnames(Energy_F0_v1) <- c("ID", "Energy_F0")

Energy_F0_v2 <- Nutrition_wide[grepl("^NL4", Nutrition_wide$ID),c("ID", "F1能量摄入")]
colnames(Energy_F0_v2) <- c("ID", "Energy_F0")

Energy_F0 <- rbind(Energy_F0_v1, Energy_F0_v2)
####鱼油补充剂####
Oil1 <- read_excel(paste0(path_root, "2.2 中大队列/database/大队列数据库整理/原始数据库/GNHS_基本信息_F01234_20230214_VF.xlsx"), sheet=1)

Oil1 <- Oil1[,c("ID","是否使用深海鱼油胶囊_F2","过去一年是否服用深海鱼油_F3","否服用过深海鱼油胶囊_F1")]

Oil2 <- read_excel(paste0(path_root, "2.2 中大队列/database/大队列数据库整理/原始数据库/GNHS_基本信息_F01234_20230214_VF.xlsx"), sheet="F4")

Oil2 <- Oil2[,c("CODE1","深海鱼油")]
colnames(Oil2) <- recode(colnames(Oil2),
                         "深海鱼油" = "深海鱼油_F4")

Oil2$CODE1 <- substr(Oil2$CODE1, 3, nchar(Oil2$CODE1))

Oil <- dplyr::left_join(Oil1, Oil2,  by = c("ID" = "CODE1"))
Oil_complete <- Oil %>%
  filter(!if_all(
    c("是否使用深海鱼油胶囊_F2", 
      "过去一年是否服用深海鱼油_F3", 
      "否服用过深海鱼油胶囊_F1", 
      "深海鱼油_F4"),
    ~ is.na(.) | . == "NA"
  ))
colnames(Oil_complete)
# 宽数据
fish_cols <- grep("鱼油", colnames(Oil), value = TRUE)
Oil_complete_wide <- Oil_complete
Oil_complete_wide$Oil_sup_follow <- ifelse(
  rowSums(Oil_complete_wide[, fish_cols] == 1, na.rm = TRUE) > 0, 
  1, 0
)

# 长数据
factor_name<-c("否服用过深海鱼油胶囊_F1", 
               "是否使用深海鱼油胶囊_F2", 
               "过去一年是否服用深海鱼油_F3", 
               "深海鱼油_F4")
idx <- which(names(Oil_complete)%in% factor_name)
for(i in idx ){
  Oil_complete[[i]] <-  as.factor(Oil_complete[[i]])
}

Oil_long <- Oil_complete %>%
  pivot_longer(
    cols = c("否服用过深海鱼油胶囊_F1", 
             "是否使用深海鱼油胶囊_F2", 
             "过去一年是否服用深海鱼油_F3", 
             "深海鱼油_F4"),
    names_to = "Times",
    values_to = "Oil_sup_follow_lmer"
  ) %>%
  mutate(
    Times = case_when(
      grepl("_F1$", Times) ~ "F1",
      grepl("_F2$", Times) ~ "F2",
      grepl("_F3$", Times) ~ "F3",
      grepl("_F4$", Times) ~ "F4",
      TRUE ~ NA_character_
    )
  )

Oil_long <- Oil_long[complete.cases(Oil_long) & Oil_long$Oil_sup_follow_lmer != "NA",]
####合并所有混杂，并定义定性定量变量####
data_list <- list(Cov_F0_all,Cov2_wide[,c("ID", "Met_mean")],Nutrition_wide[,c("ID","Energy_mean")], Oil_complete_wide[,c("ID","Oil_sup_follow")])
Cov_F0_final <- data_list %>% purrr::reduce(dplyr::inner_join, by = "ID")
Cov_F0_final <- Cov_F0_final[complete.cases(Cov_F0_final),]
# 能量单位*0.001
#Cov_F0_final$Energy_mean <- Cov_F0_final$Energy_mean*0.001
#*************************定性定量定义好
numeric_name <- c("Met_mean","Energy_mean","Age_F0")
for(n in numeric_name){
  Cov_F0_final[[n]] <- as.numeric(Cov_F0_final[[n]])
}

factor_name<-c("Sex_F0","Smoke_F0","Alcohol_F0","Tea_F0","Calcium_F0","Vitamin_F0","Disease_F0",
               "Fracture_follow","Fracture_Medicine","Estrogen_F0","Menopause_F0","Fracture_F0","Oil_sup_follow")
idx <- which(names(Cov_F0_final)%in% factor_name)
for(i in idx ){
  Cov_F0_final[[i]] <-  as.factor(Cov_F0_final[[i]])
}
####身高数据####
Height_F123 <- Cov2_wide[, c("ID","身高_F0", "身高_F1","身高_F2","身高_F3")]
Height_F4 <- read_excel(paste0(path_root, "2.2 中大队列/database/大队列数据库整理/原始数据库/GNHS_基本信息_F01234_20230214_VF.xlsx"), sheet="F4")

colnames(Height_F4) <- recode(colnames(Height_F4),
                              "身高" = "身高_F4")
Height_F4$ID <- substr(Height_F4$CODE1, 3, nchar(Height_F4$CODE1))
Height <- left_join(Height_F123, Height_F4[,c("ID","身高_F4")])
Height_long <- Height %>%
  pivot_longer(cols = starts_with("身高_F"),
               names_to = "Followup",
               values_to = "Height") %>%
  mutate(Followup = sub("身高_", "", Followup))  %>%
  drop_na()
Height_long <- Height_long[Height_long$Height != 0,]
####体重数据####
Weight_F123 <- Cov2_wide[, c("ID",  "体重_F0","体重_F1","体重_F2","体重_F3")]
Weight_F4 <- read_excel(paste0(path_root, "2.2 中大队列/database/大队列数据库整理/原始数据库/GNHS_基本信息_F01234_20230214_VF.xlsx"), sheet="F4")

colnames(Weight_F4) <- recode(colnames(Weight_F4),
                              "体重" = "体重_F4")
Weight_F4$ID <- substr(Weight_F4$CODE1, 3, nchar(Weight_F4$CODE1))
Weight <- left_join(Weight_F123, Weight_F4[,c("ID","体重_F4")])
Weight_long <- Weight %>%
  pivot_longer(cols = starts_with("体重_F"),
               names_to = "Followup",
               values_to = "Weight") %>%
  mutate(Followup = sub("体重_", "", Followup))  %>%
  drop_na()
Weight_long <- Weight_long[Weight_long$Weight != 0,]
####年龄数据####
#****************长数据
Age_long <- left_join(Follow_time, Cov_F0_all[,c("ID","Birthday_F0")], by = "ID")
Age_long$FollowDate <- as.Date(Age_long$FollowDate)
Age_long$Birthday_F0 <- as.Date(Age_long$Birthday_F0)
Age_long$Age <- time_length(
  difftime(Age_long$FollowDate, Age_long$Birthday_F0), 
  unit = "years" 
)

Age_long$Times <- substr(Age_long$CODE, 1, 2)

Age_long1 <- Age_long[,c("Age","Times","ID")]
Age_long2 <- Cov_F0_all[,c("ID","Age_F0")]
colnames(Age_long2) <- recode(colnames(Age_long2),
                              "Age_F0" = "Age")
Age_long2$Times <- "F0"
Age_long_all <- rbind(Age_long2, Age_long1)
#****************转换为宽数据
Age_wide <- Age_long_all %>%
  dplyr::select(ID, Times, Age) %>%
  pivot_wider(
    names_from  = Times,
    values_from = Age,
    names_glue  = "{Times}age"
  )
####BMI数据####
BMI_data <- read_excel(paste0(path_root, "2.2 中大队列/database/大队列数据库整理/原始数据库/GNHS_身高体重MET_VF.xlsx"), sheet=1)

colnames(BMI_data)

BMI_data <- BMI_data %>%
  mutate(
    across(starts_with("身高"), as.numeric),
    across(starts_with("体重"), as.numeric)
  ) %>%
  mutate(
    BMI_F0 = `体重_F0` / (`身高_F0`/100)^2,
    BMI_F1 = `体重_F1` / (`身高_F1`/100)^2,
    BMI_F2 = `体重_F2` / (`身高_F2`/100)^2,
    BMI_F3 = `体重_F3` / (`身高_F3`/100)^2
  )

BMI_long <- BMI_data %>%
  dplyr::select(ID, starts_with("BMI_F")) %>%
  pivot_longer(
    cols = starts_with("BMI_F"),
    names_to = "Visit",
    values_to = "BMI"
  ) %>%
  mutate(
    Visit = gsub("BMI_", "", Visit)
  ) %>%
  tidyr::drop_na(BMI)

BMI_baseline <- BMI_long %>%
  group_by(ID) %>%
  summarise(
    BMI = if (startsWith(first(ID), "NL4")) {
      BMI[Visit == "F1"][1]
    } else {
      BMI[Visit == "F0"][1]
    },
    .groups = "drop"
  )
####******体成分******####
#DXA_all <- read_excel("D:/OneDrive/Papers/2.2 中大队列/database/大队列数据库整理/原始数据库/GNHS_DXA_follow_10807条记录_20241014_2024.10.18recheck_VF.xlsx")
DXA_all <- read_excel(paste0(path_root, "2.2 中大队列/database/大队列数据库整理/原始数据库/GNHS_DXA_follow_10807条记录_20241014_2024.10.18recheck_VF.xlsx"))

DXA_all <- DXA_all[,-1]
colnames(DXA_all)
#*********附肢骨骼肌量计算
DXA_all$ASM <- rowSums(DXA_all[, c("LARM_LEAN", "RARM_LEAN", "L_LEG_LEAN", "R_LEG_LEAN")] - 
                         DXA_all[, c("LARM_BMC", "RARM_BMC", "LLEG_BMC", "RLEG_BMC")])

DXA_all$WBTOT_SM <- DXA_all$WBTOT_LEAN - DXA_all$WBTOT_BMC
#*********把4个重要结局BMD取值为0或缺失的观测剔除
cols_to_check <- c("WBTOT_BMD", "TOT_BMD", "HTOT_BMD", "NECK_BMD")
# 筛选出这些列中任意一列为0的观测并剔除
DXA <- DXA_all %>%
  filter(rowSums(across(all_of(cols_to_check)) == 0 |is.na(across(all_of(cols_to_check)))) == 0)
#*********选出体脂、骨骼肌
colnames(DXA)
DXA <- DXA[,c("CODE","WBTOT_FAT","WBTOT_PFAT","TRUNK_PFAT","ANDROID_PFAT","ANDROID_FAT","GYNOID_PFAT","GYNOID_FAT" ,"WBTOT_LEAN","ASM","WBTOT_SM")]
#*********采用第四次骨量校正过的数据
DXA_adjusted <- read_excel("D:/OneDrive/Papers/2.1 中老年人骨量肌肉和脂肪酸/Database/R导出/BMD_BMC_adjusetd.xlsx")
colnames(DXA_adjusted)
DXA <- merge(DXA, DXA_adjusted[,c("CODE","WBTOT_BMD","TOT_BMD","HTOT_BMD","NECK_BMD","WBTOT_BMC","TOT_BMC","HTOT_BMC","NECK_BMC","T_S_BMC","L_S_BMC","T_S_AREA", "L_S_AREA")], by = "CODE")
DXA <- DXA %>%
  filter(grepl("^F[1-4]NL", CODE))

DXA <- DXA %>%
  mutate(
    Spine_BMD = if_else(
      !is.na(T_S_BMC) &
        !is.na(L_S_BMC) &
        !is.na(T_S_AREA) &
        !is.na(L_S_AREA) &
        (T_S_AREA + L_S_AREA) > 0,
      (T_S_BMC + L_S_BMC) /
        (T_S_AREA + L_S_AREA),
      NA_real_
    )
  )
####体成分长数据####
DXA_long <- DXA
DXA_long$Times <- substr(DXA_long$CODE, 1, 2)
DXA_long$ID <- substr(DXA_long$CODE, 3, nchar(DXA_long$CODE))
table(DXA_long$Times)
# 计算指数、率
DXA_Height_long <- merge(DXA_long, Height_long, by.x = c("ID","Times"), by.y = c("ID","Followup"))
DXA_Height_long <- merge(DXA_Height_long, Weight_long, by.x = c("ID","Times"), by.y = c("ID","Followup"))

DXA_Height_long$AGRatio <- DXA_Height_long$ANDROID_PFAT/DXA_Height_long$GYNOID_PFAT
DXA_Height_long$LeanFatRatio <- DXA_Height_long$WBTOT_LEAN/DXA_Height_long$WBTOT_FAT
DXA_Height_long$BMC_FM <- DXA_Height_long$WBTOT_BMC/DXA_Height_long$WBTOT_FAT
DXA_Height_long$ASM_FM <- DXA_Height_long$ASM/DXA_Height_long$WBTOT_FAT

DXA_Height_long$ASMI <- (DXA_Height_long$ASM/1000)/(DXA_Height_long$Height/100)/(DXA_Height_long$Height/100)
DXA_Height_long$TBSMI <- (DXA_Height_long$WBTOT_SM/1000)/(DXA_Height_long$Height/100)/(DXA_Height_long$Height/100)
DXA_Height_long$TBFFI <- (DXA_Height_long$WBTOT_LEAN/1000)/(DXA_Height_long$Height/100)/(DXA_Height_long$Height/100)
DXA_Height_long$FMI <- (DXA_Height_long$WBTOT_FAT/1000)/(DXA_Height_long$Height/100)/(DXA_Height_long$Height/100)
DXA_Height_long$ASM_weight_ratio <- (DXA_Height_long$ASM/1000)/(DXA_Height_long$Weight/100)/(DXA_Height_long$Weight/100)

# 合并年龄
DXA_Height_long <- merge(DXA_Height_long, Age_long_all, by = c("ID","Times"))
DXA_long_final <- DXA_Height_long[complete.cases(DXA_Height_long),]
DXA_long_final <- dplyr::select(DXA_long_final, -c(CODE, Height))

table(DXA_long_final$Times)
####体成分宽数据####
DXA_wide <- DXA_long_final %>%
  pivot_wider(
    id_cols = c(ID),  # 标识变量
    names_from = Times,      # 从Times获取新变量名
    values_from = -c(ID, Times),  # 要转换的变量
    names_glue = "{Times}{.value}"  # 命名格式：Times_变量名
  )
# 有多少次随访的就计算多少次的体脂均值,允许有缺失值
DXA_wide$WBTOT_FAT_mean <- rowMeans(DXA_wide[, c("F1WBTOT_FAT","F2WBTOT_FAT","F3WBTOT_FAT","F4WBTOT_FAT")], na.rm = TRUE)
DXA_wide$WBTOT_LEAN_mean <- rowMeans(DXA_wide[, c("F1WBTOT_LEAN","F2WBTOT_LEAN","F3WBTOT_LEAN","F4WBTOT_LEAN")], na.rm = TRUE)
####******血清蛋白质******####
#F2protein <- as.data.frame(read_excel("D:/OneDrive/Papers/2.2 中大队列/database/大队列数据库整理/原始数据库/GNHS_血清蛋白F2_2567人_VF.xlsx",sheet = 1))
F2protein <- as.data.frame(read_excel(paste0(path_root, "2.2 中大队列/database/大队列数据库整理/原始数据库/GNHS_血清蛋白F2_2567人_VF.xlsx"),sheet = 1))
F2protein[F2protein == "NA" & !is.na(F2protein)] <- NA
####蛋白质名称####
# library(readxl)
# library(dplyr)
# library(httr2)
# library(readr)
# library(purrr)
# library(writexl)
# 
# proteins_names <- as.data.frame(colnames(F2protein))
# proteins_names <- as.data.frame(proteins_names[-c(1:4),])
# colnames(proteins_names)[1] <- "Protein_ID"
# 
# 
# proteins_names <- proteins_names %>%
#   mutate(
#     Protein_ID = toupper(as.character(Protein_ID))
#   )
# 
# protein_ids <- proteins_names %>%
#   pull(Protein_ID) %>%
#   unique()
# 
# get_uniprot_symbols <- function(ids) {
#   
#   query_text <- paste(
#     paste0("accession:", ids),
#     collapse = " OR "
#   )
#   
#   res <- request(
#     "https://rest.uniprot.org/uniprotkb/search"
#   ) %>%
#     req_url_query(
#       query = paste0("(", query_text, ")"),
#       format = "tsv",
#       fields = "accession,gene_primary",
#       size = length(ids)
#     ) %>%
#     req_perform()
#   
#   resp_body_string(res) %>%
#     read_tsv(
#       show_col_types = FALSE
#     )
# }
# 
# protein_batches <- split(
#   protein_ids,
#   ceiling(
#     seq_along(protein_ids) / 40
#   )
# )
# 
# uniprot_results <- map_dfr(
#   protein_batches,
#   get_uniprot_symbols
# )
# 
# uniprot_map <- uniprot_results %>%
#   transmute(
#     Protein_ID = toupper(Entry),
#     hgnc_symbol = `Gene Names (primary)`
#   ) %>%
#   distinct(
#     Protein_ID,
#     .keep_all = TRUE
#   )
# 
# proteins_names <- proteins_names %>%
#   left_join(
#     uniprot_map,
#     by = "Protein_ID"
#   )
# 
# writexl::write_xlsx(proteins_names, path = "D:/OneDrive/Papers/2.1 中老年人骨量肌肉和脂肪酸/Database/proteins_names_uniprot.xlsx")
####修改蛋白质变量名####
#proteins_names_uniprot <- read_excel("D:/OneDrive/Papers/2.1 中老年人骨量肌肉和脂肪酸/Database/proteins_names_uniprot.xlsx",sheet = 1)
proteins_names_uniprot <- read_excel(paste0(path_root, "2.1 中老年人骨量肌肉和脂肪酸/Database/proteins_names_uniprot.xlsx"),sheet = 1)

protein_map <- setNames(
  proteins_names_uniprot$hgnc_symbol,
  proteins_names_uniprot$Protein_ID
)

old_names <- colnames(F2protein)

protein_cols <- old_names[-c(1:4)]

new_names <- unname(
  protein_map[
    toupper(protein_cols)
  ]
)

new_names[
  is.na(new_names) |
    new_names == ""
] <- protein_cols[
  is.na(new_names) |
    new_names == ""
]

colnames(F2protein)[-c(1:4)] <- new_names


# proteins_names_alspac <- read_excel("D:/OneDrive/Papers/2.1 中老年人骨量肌肉和脂肪酸/Output/protein_alspac_with_HGNC.xlsx",sheet = 1)
# head(proteins_names_alspac$var_name)
# 
# alspac_proteins <- unique(
#   proteins_names_alspac$hgnc_symbol
# )
# 
# f2_proteins <- colnames(
#   F2protein
# )[-c(1:4)]
# 
# common_proteins <- intersect(
#   alspac_proteins,
#   f2_proteins
# )

#******蛋白质批次放在第五列
F2protein <- F2protein %>%
  mutate(
    Phase_group = case_when(
      Phase %in% c("phase1", "phase2", "phase3") ~ "group1",
      Phase == "phase4" ~ "group2",
      TRUE ~ NA_character_
    )
  ) %>%
  relocate(Phase_group, .before = 5)
####蛋白质剔除和填补宽数据和长数据####
process_protein_data <- function(F3protein_all,
                                 exclude_cols,
                                 detection_cutoff = 0.80) {
  
  library(dplyr)
  library(tidyr)
  
  ## 获取蛋白列
  protein_cols <- setdiff(
    colnames(F3protein_all),
    exclude_cols
  )
  
  ## 1. 筛选检测率 >= cutoff 的蛋白
  
  keep_proteins <- F3protein_all %>%
    
    summarise(
      across(
        all_of(protein_cols),
        ~ mean(!is.na(.))
      )
    ) %>%
    
    pivot_longer(
      cols = everything(),
      names_to = "protein",
      values_to = "detection_rate"
    ) %>%
    
    filter(
      detection_rate >= detection_cutoff
    ) %>%
    
    pull(protein)
  
  ## 2. 保留原始变量
  
  F3protein_all_filtered <- F3protein_all %>%
    
    dplyr::select(
      all_of(c(exclude_cols, keep_proteins))
    )
  
  ## 3. 转数值
  
  F3protein_all_filtered <- F3protein_all_filtered %>%
    
    mutate(
      across(
        all_of(keep_proteins),
        as.numeric
      )
    )
  
  ## 4. 缺失值填补（生成新变量 _fill）
  
  fill_df <- F3protein_all_filtered %>%
    
    transmute(
      
      across(
        all_of(keep_proteins),
        
        ~ {
          min_val <- min(., na.rm = TRUE)
          
          if (is.finite(min_val)) {
            ifelse(is.na(.), min_val / 2, .)
          } else {
            .
          }
        },
        
        .names = "{.col}_fill"
      )
    )
  
  ## 5. log2转换（生成新变量 _fill_log2）
  
  log2_df <- fill_df %>%
    
    mutate(
      across(
        everything(),
        ~ log2(.),
        .names = "{.col}_log2"
      )
    )
  
  ## 6. 合并所有结果
  
  final_df <- bind_cols(
    F3protein_all_filtered,
    fill_df,
    log2_df
  )
  
  return(final_df)
}

F2protein_fill <- process_protein_data(F2protein, c("CODE", "ID", "followup", "Phase","Phase_group"), 0.5)

unique(F2protein_fill$Phase)
####******炎症指标******####
#data_inflammatory <- read_excel('D:/OneDrive/Papers/2.2 中大队列/database/大队列数据库整理/原始数据库/血清氧化应激炎症因子血黄酮尿黄酮/20250527_GNHS_F0-3_VF.xlsx',sheet=1)
data_inflammatory <- read_excel(paste0(path_root, "2.2 中大队列/database/大队列数据库整理/原始数据库/血清氧化应激炎症因子血黄酮尿黄酮/20250527_GNHS_F0-3_VF.xlsx"),sheet=1)
data_inflammatory <- data_inflammatory[,c("ID","MCP1_F0", "IL6_F0", "IL1beta_F0", "TNFalpha_F0",  "CRP_F0")]
data_inflammatory <- data_inflammatory[complete.cases(data_inflammatory), ]
####数据处理####
inflammatory_vars <- c(
  "MCP1_F0",
  "IL6_F0",
  "IL1beta_F0",
  "TNFalpha_F0",
  "CRP_F0"
)

inflammatory_summary <- data_inflammatory %>%
  summarise(
    across(
      all_of(inflammatory_vars),
      list(
        N = ~ sum(!is.na(.x)),
        Missing = ~ sum(is.na(.x)),
        Zero = ~ sum(.x == 0, na.rm = TRUE),
        Zero_pct = ~ mean(.x == 0, na.rm = TRUE) * 100,
        Min = ~ min(.x, na.rm = TRUE),
        Min_nonzero = ~ {
          x <- .x[!is.na(.x) & .x > 0]
          if (length(x) == 0) NA_real_ else min(x)
        },
        Median = ~ median(.x, na.rm = TRUE),
        Max = ~ max(.x, na.rm = TRUE)
      ),
      .names = "{.col}__{.fn}"
    )
  ) %>%
  pivot_longer(
    everything(),
    names_to = c("Biomarker", ".value"),
    names_sep = "__"
  )

inflammatory_vars <- c(
  "MCP1_F0",
  "IL6_F0",
  "IL1beta_F0",
  "TNFalpha_F0",
  "CRP_F0"
)

data_inflammatory_log2 <- data_inflammatory

for (v in inflammatory_vars) {
  
  x <- data_inflammatory_log2[[v]]
  
  # 找到该指标的最小非零值
  min_nonzero <- min(
    x[x > 0],
    na.rm = TRUE
  )
  
  # 0值替换为最小非零值的1/2
  x_replace <- ifelse(
    x == 0,
    min_nonzero / 2,
    x
  )
  
  # 保存替换后的原始浓度
  data_inflammatory_log2[[paste0(v, "_replace")]] <-
    x_replace
  
  # log2转换
  data_inflammatory_log2[[paste0(v, "_log2")]] <-
    log2(x_replace)
}
colnames(data_inflammatory_log2)
data_inflammatory_final <- data_inflammatory_log2[,c("ID", "MCP1_F0_log2", "IL6_F0_log2", "IL1beta_F0_log2", "TNFalpha_F0_log2", "CRP_F0_log2")]
####******红细胞膜脂肪酸******####
#********************F0脂肪酸
#F0_FAs <- read_excel('D:/OneDrive/Papers/2.2 中大队列/database/大队列数据库整理/原始数据库/GNHS_F0RBC_VF.xlsx',sheet=1)
F0_FAs <- read_excel(paste0(path_root, "2.2 中大队列/database/大队列数据库整理/原始数据库/GNHS_F0RBC_VF.xlsx"),sheet=1)

colnames(F0_FAs) <- sub("RBC_", "RBC", colnames(F0_FAs))

# 剔除F0RBC_a18_3取值为0的观测
F0_FAs <- F0_FAs[F0_FAs$F0RBCa18_3!=0,]

F0_FAs <- F0_FAs %>%
  mutate(
    F0SFA = F0RBC14_0 + F0RBC16_0 + F0RBC18_0 + F0RBC20_0 + F0RBC24_0 + F0RBC22_0,
    F0MUFA = F0RBC16_1 + F0RBC18_1 + F0RBC20_1 + F0RBC22_1 + F0RBC24_1,
    F0PUFA = F0RBC18_2 + F0RBCr18_3 + F0RBCa18_3 + F0RBC20_2 + F0RBC20_4 + F0RBC20_3 + F0RBC20_5 + F0RBC22_4 + F0RBC22_5 + F0RBC22_6,
    F0n3PUFA = F0RBCr18_3 + F0RBCa18_3 + F0RBC20_3 + F0RBC20_5 + F0RBC22_5 + F0RBC22_6, #6个
    F0n6PUFA = F0RBC18_2 + F0RBC20_2 + F0RBC20_4 + F0RBC22_4, #4个
    F0n6n3ratio = F0n6PUFA / F0n3PUFA,#注意n6/n3
    F0PUFA_MUFA = F0PUFA/F0MUFA,
    F0LA_ALA = F0RBC18_2 / F0RBCa18_3,
    F0AA_EPA_DHA = F0RBC20_4 / (F0RBC20_5 + F0RBC22_6),
  )
colnames(F0_FAs)
# 剔除F0RBCr18_3
F0_FAs <- dplyr::select(F0_FAs,-c("F0RBCr18_3"))
F0_FAs <- F0_FAs[order(F0_FAs$ID),]

a1 <- F0_FAs[,c("ID", "F0RBC18_2", "F0RBCa18_3", "F0LA_ALA", "F0RBC20_4", "F0RBC20_5","F0RBC22_6","F0AA_EPA_DHA")]
#********************F3脂肪酸
# F3_FAs <- read_excel('D:/OneDrive/Papers/2.2 中大队列/database/大队列数据库整理/原始数据库/GNHS_F3RBC_VF.xlsx',
#                      sheet="P1与校正后P2合并（（%）最终分析用）")
F3_FAs <- read_excel(paste0(path_root, "2.2 中大队列/database/大队列数据库整理/原始数据库/GNHS_F3RBC_VF.xlsx"),
                     sheet="P1与校正后P2合并（（%）最终分析用）")

F3_FAs <- dplyr::select(F3_FAs, -c("date", "number", "P", "SUM"))
# 有重复的ID，取均值
duplicated_IDs <- F3_FAs$ID[duplicated(F3_FAs$ID)]
c <- F3_FAs[F3_FAs$ID %in% c("NL0890","NL1700"),]
F3_FAs <- F3_FAs %>%
  group_by(ID) %>%
  summarise(across(everything(), mean, na.rm = TRUE))

F3_FAs <- F3_FAs %>%
  mutate(
    F3SFA = F3RBC14_0 + F3RBC16_0 + F3RBC18_0 + F3RBC20_0 + F3RBC24_0 + F3RBC22_0 + F3RBC15_0 + F3RBC17_0 + F3RBC23_0,
    F3MUFA = F3RBC16_1 + F3RBC18_1 + F3RBC20_1 + F3RBC24_1,
    F3PUFA = F3RBC18_2 + F3RBCa18_3 + F3RBC20_2 + F3RBC20_3 + F3RBC20_4 + F3RBC20_5 + F3RBC22_6, #7个
    F3n3PUFA = F3RBCa18_3 + F3RBC20_3 + F3RBC20_5 + F3RBC22_6, # 4个
    F3n6PUFA = F3RBC18_2 + F3RBC20_2 + F3RBC20_4, # 3个
    F3n6n3ratio = F3n6PUFA / F3n3PUFA,
    F3PUFA_MUFA = F3PUFA/F3MUFA,
    F3LA_ALA = F3RBC18_2 / F3RBCa18_3,
    F3AA_EPA_DHA = F3RBC20_4 / (F3RBC20_5 + F3RBC22_6),
  )
####******基线非靶代谢物：level1&2******####
# 非靶向代谢物原始数据已经零值替换和log2转换过
#Metabolites_untarget_level12 <- as.data.frame(read_excel("D:/OneDrive/Papers/2.2 中大队列/database/欧易/DZOE2025031498-b2-陈裕明-Level One 500全谱代谢组结题报告/4.数据矩阵/数据矩阵.xlsx",sheet="数据矩阵"))
Metabolites_untarget_level12 <- as.data.frame(read_excel(paste0(path_root, "2.2 中大队列/database/欧易/DZOE2025031498-b2-陈裕明-Level One 500全谱代谢组结题报告/4.数据矩阵/数据矩阵.xlsx"),
                                                         sheet="数据矩阵"))

Metabolites_untarget_level12_filter1 <- Metabolites_untarget_level12[Metabolites_untarget_level12$level == "Level 1" & Metabolites_untarget_level12$Score >=60,]
#Metabolites_untarget_level12_filter1$Metabolites
a <- Metabolites_untarget_level12[Metabolites_untarget_level12$Metabolites == "L-valine",]
a1 <- Metabolites_untarget_level12[Metabolites_untarget_level12$`Sub Class` == "Amino acids, peptides, and analogues",]
grep("Leucine", Metabolites_untarget_level12$Metabolites, ignore.case = TRUE, value = TRUE)


rownames(Metabolites_untarget_level12_filter1) <- Metabolites_untarget_level12_filter1$Metabolites
colnames(Metabolites_untarget_level12_filter1)[1:35]
Metabolites_untarget_level12_filter2 <- Metabolites_untarget_level12_filter1[,-c(1:35)]
Metabolites_untarget_level12_filter2 <- as.data.frame(t(Metabolites_untarget_level12_filter2))
Metabolites_untarget_level12_final2 <- cbind(ID = rownames(Metabolites_untarget_level12_filter2),Metabolites_untarget_level12_filter2)
Metabolites_untarget_level12_final2 <- Metabolites_untarget_level12_final2[!grepl("^QC", Metabolites_untarget_level12_final2$ID), ]
# 自己准备的QC样本,剔除
#ID_QC <- as.data.frame(read_excel("D:/OneDrive/Papers/2.2 中大队列/database/大队列数据库整理/原始数据库/GNHS基线非靶代谢物欧易检测样本及质控样本名单_4.23.xlsx",sheet="质控样本编号"))
ID_QC <- as.data.frame(read_excel(paste0(path_root, "2.2 中大队列/database/大队列数据库整理/原始数据库/GNHS基线非靶代谢物欧易检测样本及质控样本名单_4.23.xlsx"),
                                  sheet="质控样本编号"))

Metabolites_untarget_level12_final <- Metabolites_untarget_level12_final2[!Metabolites_untarget_level12_final2$ID %in% ID_QC$`送样编码`,]
Metabolites_untarget_level12_final$ID <- substr(Metabolites_untarget_level12_final$ID, 3, nchar(Metabolites_untarget_level12_final$ID))

# 提取游离脂肪酸并且修改名称
Untarget_filter <- Metabolites_untarget_level12_final %>%
  dplyr::select(
    ID,
    "Myristic acid",
    "Palmitoleic acid",
    "Oleic acid",
    "Linoleic acid",
    "alpha-Linolenic acid",
    "Stearidonic acid",
    "Eicosadienoic acid",
    "ETrE(5Z, 8Z, 11Z)",
    "Arachidonic acid",
    "Eicosa-5,8,11,14,17-pentaenoic acid",
    "Adrenic Acid",
    "Docosapentaenoic acid (22n-3)",
    "Docosahexaenoic acid"
  ) %>%
  rename(
    `C14:0`      = `Myristic acid`,
    `C16:1 n-7`  = `Palmitoleic acid`,
    `C18:1 n-9`  = `Oleic acid`,
    `C18:2 n-6`  = `Linoleic acid`,
    `C18:3 n-3`  = `alpha-Linolenic acid`,
    `C18:4 n-3`  = `Stearidonic acid`,
    `C20:2 n-6`  = `Eicosadienoic acid`,
    `C20:3 n-9`  = `ETrE(5Z, 8Z, 11Z)`,
    `C20:4 n-6`  = `Arachidonic acid`,
    `C20:5 n-3`  = `Eicosa-5,8,11,14,17-pentaenoic acid`,
    `C22:4 n-6`  = `Adrenic Acid`,
    `C22:5 n-3`  = `Docosapentaenoic acid (22n-3)`,
    `C22:6 n-3`  = `Docosahexaenoic acid`
  )
####******血清F0234脂肪酸******####
#Metabolites_target <- as.data.frame(read_excel("D:/OneDrive/Papers/2.2 中大队列/database/大队列数据库整理/原始数据库/GNHSmetabolitesall_VF.xlsx",sheet=1))
Metabolites_target <- as.data.frame(read_excel(paste0(path_root, "2.2 中大队列/database/大队列数据库整理/原始数据库/GNHSmetabolitesall_VF.xlsx"),
                                               sheet=1))

rownames(Metabolites_target) <- Metabolites_target$Sample
Metabolites_target2 <- dplyr::select(Metabolites_target,-c("Sample","Common Name","Group","HMDB"))
Metabolites_target3 <- as.data.frame(t(Metabolites_target2))
Metabolites_target4 <- cbind(ID = rownames(Metabolites_target3), Metabolites_target3)
Metabolites_target5 <- Metabolites_target4[!grepl("^P", Metabolites_target4$ID), ]
#对于ID中出现两个NL的，删除一个，比如NLNL4628--NL4628
Metabolites_target5$ID <- sub("^NLNL", "NL", Metabolites_target5$ID)
a <- Metabolites_target5[grepl("^F4", Metabolites_target5$ID), ]
# 只筛选出脂肪酸
fatty_acids <- c("Myristic acid", "Pentadecanoic acid",
                 "Palmitoleic acid", "Oleic acid",
                 "Alpha_Linolenic acid", "Eicosapentaenoic acid EPA", "Docosapentaenoic acid DPA", "Docosahexaenoic acid DHA",
                 "Linoleic acid","Arachidonic acid","Adrenic acid"
           ) #"Adrenic acid",
pattern <- paste(fatty_acids, collapse = "|")
colnames(Metabolites_target5)
Metabolites_target5 <- Metabolites_target5[, c("ID", grep(pattern, colnames(Metabolites_target5), value = TRUE))]
#****************************脂肪酸长数据
Metabolites_target_long <- Metabolites_target5 %>%
  mutate(Times = substr(ID, 1, 2),     
         ID = substr(ID, 3, nchar(ID)))

Metabolites_target_long <- Metabolites_target_long %>%
  mutate(
    # LA / ALA
    LA_ALA_ratio = case_when(
      is.na(`Linoleic acid`) |
        is.na(`Alpha_Linolenic acid`) ~ NA_real_,
      `Alpha_Linolenic acid` == 0 ~ NA_real_,
      TRUE ~ `Linoleic acid` / `Alpha_Linolenic acid`
    ),
    
    # AA / (EPA + DHA)
    AA_EPA_DHA_ratio = case_when(
      is.na(`Arachidonic acid`) |
        is.na(`Eicosapentaenoic acid EPA`) |
        is.na(`Docosahexaenoic acid DHA`) ~ NA_real_,
      (`Eicosapentaenoic acid EPA` +
         `Docosahexaenoic acid DHA`) == 0 ~ NA_real_,
      TRUE ~ `Arachidonic acid` /
        (
          `Eicosapentaenoic acid EPA` +
            `Docosahexaenoic acid DHA`
        )
    )
  )

a <- Metabolites_target_long[,c("ID","Times","Linoleic acid","Alpha_Linolenic acid","LA_ALA_ratio","Arachidonic acid", "Eicosapentaenoic acid EPA", "Docosahexaenoic acid DHA", "AA_EPA_DHA_ratio")]
#****************************脂肪酸宽数据
Metabolites_target_wide <- Metabolites_target5 %>%
  mutate(ID_prefix = substr(ID, 1, 2),     
         ID = substr(ID, 3, nchar(ID)))  %>% 
  pivot_wider(
    names_from = ID_prefix,  
    values_from = -c(ID, ID_prefix),  
    names_glue = "{ID_prefix}{.value}" 
  )
#****************************提取F2脂肪酸
Metabolites_target_F2 <- Metabolites_target_wide %>%
  dplyr::select(ID, starts_with("F2"))
#****************************提取F0脂肪酸
Metabolites_target_F0 <- Metabolites_target_wide %>%
  dplyr::select(ID, starts_with("F0"))
#****************************F234代谢物与年龄合并
Metabolites_target_wide_F234 <- Metabolites_target_wide %>%
  dplyr::select(ID, starts_with("F2"), starts_with("F3"), starts_with("F4"))
Metabolites_target_wide_age <- merge(Age_wide[, c("ID","F2age","F3age","F4age")],Metabolites_target_wide_F234, by = "ID")
Metabolites_target_full <- Metabolites_target_wide_age[complete.cases(Metabolites_target_wide_age),]
# 对代谢物进行log2转换
Metabolites_target_full_log <- Metabolites_target_full %>%
  mutate(across(
    all_of(setdiff(colnames(Metabolites_target_wide_F234), c("ID"))),
    ~ log2(.+ 1e-6)  # 若有0值，加1防止取log(0)
  ))
#*****************************计算代谢物的AUC和slope
# # 获取所有以F0、F2、F3、F4开头的代谢物变量名（排除age变量）
# metabolite_vars <- grep("^F[2-4]", names(Metabolites_target_wide), value = TRUE)
# base_names_met <- unique(sub("^F[2-4]", "", metabolite_vars))
# 
# Metabolites_target_AUC_slope <- calculate_auc_slope(
#   prefixes = c("F2", "F3","F4"),
#   data = Metabolites_target_full_log,
#   base_names = base_names_met
# )
####血清脂肪酸质量控制####
library(purrr)
QC_serum <- Metabolites_target4[grepl("^P", Metabolites_target4$ID), ]
pattern <- paste(fatty_acids, collapse = "|")
QC_serum <- QC_serum[, c("ID", grep(pattern, colnames(QC_serum), value = TRUE))]
cv_results <- QC_serum %>%
  dplyr::select(-ID) %>%  # 排除ID列
  map_dfr(~ {
    data_vec <- .x[!is.na(.x)]
    cv <- sd(data_vec) / mean(data_vec) * 100
    data.frame(CV = round(cv, 2))
  }, .id = "Fatty_Acid") %>%
  arrange(CV)  
max(cv_results$CV)
min(cv_results$CV)
####混杂定义####
Covariates_all_lean = c("Age_F0","Sex_F0","WBTOT_FAT_mean","Met_mean","Energy_mean","Alcohol_F0","Tea_F0","Smoke_F0","Calcium_F0","Vitamin_F0","Disease_F0","Estrogen_F0","Menopause_F0","Fracture_F0","Oil_sup_follow")
Covariates_female_lean = c("Age_F0","WBTOT_FAT_mean","Met_mean","Energy_mean","Alcohol_F0","Tea_F0","Calcium_F0","Vitamin_F0","Disease_F0","Estrogen_F0","Menopause_F0","Fracture_F0","Oil_sup_follow")
Covariates_male_lean = c("Age_F0","WBTOT_FAT_mean","Met_mean","Energy_mean","Alcohol_F0","Tea_F0","Smoke_F0","Calcium_F0","Vitamin_F0","Disease_F0","Fracture_F0","Oil_sup_follow")

Covariates_all_fat = c("Age_F0","Sex_F0","WBTOT_LEAN_mean","Met_mean","Energy_mean","Alcohol_F0","Tea_F0","Smoke_F0","Calcium_F0","Vitamin_F0","Disease_F0","Estrogen_F0","Menopause_F0","Fracture_F0","Oil_sup_follow")
Covariates_female_fat = c("Age_F0","WBTOT_LEAN_mean","Met_mean","Energy_mean","Alcohol_F0","Tea_F0","Calcium_F0","Vitamin_F0","Disease_F0","Estrogen_F0","Menopause_F0","Fracture_F0","Oil_sup_follow")
Covariates_male_fat = c("Age_F0","WBTOT_LEAN_mean","Met_mean","Energy_mean","Alcohol_F0","Tea_F0","Smoke_F0","Calcium_F0","Vitamin_F0","Disease_F0","Fracture_F0","Oil_sup_follow")

# lmer混杂
Covariates_all_lmer_lean = c("Age","Sex_F0","WBTOT_FAT","Met_mean","Energy_mean","Alcohol_F0","Tea_F0","Smoke_F0","Calcium_F0","Vitamin_F0","Disease_F0","Estrogen_F0","Menopause_F0","Fracture_F0","Oil_sup_follow_lmer")
Covariates_female_lmer_lean = c("Age","WBTOT_FAT","Met_mean","Energy_mean","Alcohol_F0","Tea_F0","Calcium_F0","Vitamin_F0","Disease_F0","Estrogen_F0","Menopause_F0","Fracture_F0","Oil_sup_follow_lmer")
Covariates_male_lmer_lean = c("Age", "WBTOT_FAT","Met_mean","Energy_mean","Alcohol_F0","Tea_F0","Smoke_F0","Calcium_F0","Vitamin_F0","Disease_F0","Fracture_F0","Oil_sup_follow_lmer")

Covariates_all_lmer_fat = c("Age","Sex_F0","WBTOT_LEAN","Met_mean","Energy_mean","Alcohol_F0","Tea_F0","Smoke_F0","Calcium_F0","Vitamin_F0","Disease_F0","Estrogen_F0","Menopause_F0","Fracture_F0","Oil_sup_follow_lmer")
Covariates_female_lmer_fat = c("Age","WBTOT_LEAN","Met_mean","Energy_mean","Alcohol_F0","Tea_F0","Calcium_F0","Vitamin_F0","Disease_F0","Estrogen_F0","Menopause_F0","Fracture_F0","Oil_sup_follow_lmer")
Covariates_male_lmer_fat = c("Age", "WBTOT_LEAN","Met_mean","Energy_mean","Alcohol_F0","Tea_F0","Smoke_F0","Calcium_F0","Vitamin_F0","Disease_F0","Fracture_F0","Oil_sup_follow_lmer")

# 交互效应
Covariates_female_lmer_inter_lean = c("Age_F0","WBTOT_FAT","Met_mean","Energy_mean","Alcohol_F0","Tea_F0","Calcium_F0","Vitamin_F0","Disease_F0","Estrogen_F0","Menopause_F0","Fracture_F0","Oil_sup_follow_lmer")
Covariates_male_lmer_inter_lean = c("Age_F0", "WBTOT_FAT","Met_mean","Energy_mean","Alcohol_F0","Tea_F0","Smoke_F0","Calcium_F0","Vitamin_F0","Disease_F0","Fracture_F0","Oil_sup_follow_lmer")
Covariates_all_lmer_inter_lean = c("Age_F0","Sex_F0","WBTOT_FAT","Met_mean","Energy_mean","Alcohol_F0","Tea_F0","Smoke_F0","Calcium_F0","Vitamin_F0","Disease_F0","Estrogen_F0","Menopause_F0","Fracture_F0","Oil_sup_follow_lmer")

Covariates_female_lmer_inter_fat = c("Age_F0","WBTOT_LEAN","Met_mean","Energy_mean","Alcohol_F0","Tea_F0","Calcium_F0","Vitamin_F0","Disease_F0","Estrogen_F0","Menopause_F0","Fracture_F0","Oil_sup_follow_lmer")
Covariates_male_lmer_inter_fat = c("Age_F0", "WBTOT_LEAN","Met_mean","Energy_mean","Alcohol_F0","Tea_F0","Smoke_F0","Calcium_F0","Vitamin_F0","Disease_F0","Fracture_F0","Oil_sup_follow_lmer")
Covariates_all_lmer_inter_fat = c("Age_F0","Sex_F0","WBTOT_LEAN","Met_mean","Energy_mean","Alcohol_F0","Tea_F0","Smoke_F0","Calcium_F0","Vitamin_F0","Disease_F0","Estrogen_F0","Menopause_F0","Fracture_F0","Oil_sup_follow_lmer")


# 脂肪酸&体成分
Covariates_female_FADXA_F3_lean = c("Age_F0","Phase_group","WBTOT_FAT","Met_F0","Energy_F0","Alcohol_F0","Tea_F0","Calcium_F0","Vitamin_F0","Disease_F0","Estrogen_F0","Menopause_F0","Fracture_F0","Oil_sup_follow")
Covariates_male_FADXA_F3_lean = c("Age_F0","Phase_group","WBTOT_FAT","Met_F0","Energy_F0","Alcohol_F0","Tea_F0","Smoke_F0","Calcium_F0","Vitamin_F0","Disease_F0","Fracture_F0","Oil_sup_follow")
Covariates_all_FADXA_F3_lean = c("Age_F0","Phase_group","Sex_F0","WBTOT_FAT","Met_mean","Energy_mean","Alcohol_F0","Tea_F0","Smoke_F0","Calcium_F0","Vitamin_F0","Disease_F0","Estrogen_F0","Menopause_F0","Fracture_F0","Oil_sup_follow")

Covariates_female_FADXA_F3_fat = c("Age_F0","Phase_group","WBTOT_LEAN","Met_F0","Energy_F0","Alcohol_F0","Tea_F0","Calcium_F0","Vitamin_F0","Disease_F0","Estrogen_F0","Menopause_F0","Fracture_F0","Oil_sup_follow")
Covariates_male_FADXA_F3_fat = c("Age_F0","Phase_group","WBTOT_LEAN","Met_F0","Energy_F0","Alcohol_F0","Tea_F0","Smoke_F0","Calcium_F0","Vitamin_F0","Disease_F0","Fracture_F0","Oil_sup_follow")
Covariates_all_FADXA_F3_fat = c("Age_F0","Phase_group","Sex_F0","WBTOT_LEAN","Met_mean","Energy_mean","Alcohol_F0","Tea_F0","Smoke_F0","Calcium_F0","Vitamin_F0","Disease_F0","Estrogen_F0","Menopause_F0","Fracture_F0","Oil_sup_follow")


####提取GNHSF0和F3共有的脂肪酸种类####
F0_cols <- setdiff(colnames(F0_FAs), "ID")
F3_cols <- setdiff(colnames(F3_FAs), "ID")

F0_names <- sub("^F0", "", F0_cols)
F3_names <- sub("^F3", "", F3_cols)

common_names <- intersect(F0_names, F3_names)

F0_common_cols <- paste0("F0", common_names)
F3_common_cols <- paste0("F3", common_names)
####*****************Lmer:!F0!RBC脂肪酸&体成分*****************####
####合并数据集+数据前处理####
# 先合并鱼油
data_list <- list(DXA_long_final, Oil_long)
DXA_oil <-  data_list %>% purrr::reduce(dplyr::inner_join, by = c("ID","Times"))

data_list <- list(Cov_F0_final, DXA_oil, F0_FAs[,c("ID",F0_common_cols)])
data_analyse3 <- data_list %>% purrr::reduce(dplyr::inner_join, by = "ID")
data_analyse3 <- data_analyse3[complete.cases(data_analyse3),]
#*************************Z分数转换
var <- c(colnames(F0_FAs[,F0_common_cols]), setdiff(colnames(DXA_long_final),c("ID","Times","Age")))
data_analyse3_all <- scale_columns(data_analyse3, var)
a <- unique(data_analyse3_all$ID)
data_analyse3_female <- scale_columns(data_analyse3[data_analyse3$Sex_F0 == 0,], var)
data_analyse3_male <- scale_columns(data_analyse3[data_analyse3$Sex_F0 == 1,], var)

var1 <- c(setdiff(colnames(DXA_long_final),c("ID","Times","Age")))
var2 <- colnames(F0_FAs[,F0_common_cols])
data_analyse3_all_sex <- scale_columns_group(data_analyse3, var1, "Sex_F0")
data_analyse3_all_sex <- scale_columns(data_analyse3_all_sex , var2)
a <- unique(data_analyse3_all_sex$ID)
####总体lmer####
X <- paste0(F0_common_cols, "_z")
Y_fat <- c("WBTOT_PFAT_z" , "TRUNK_PFAT_z", "ANDROID_PFAT_z", "GYNOID_PFAT_z","AGRatio_z", "FMI_z")
Y_lean1 <- c("WBTOT_BMD_z", "TOT_BMD_z", "HTOT_BMD_z", "NECK_BMD_z", "ASM_z", "ASMI_z")
Y_lean2 <- c("ASM_FM_z","BMC_FM_z", "LeanFatRatio_z")

# lmer_results3_fat_all <- process_lmer(X, Y_fat, data_analyse3_all,  Covariates_all_lmer_fat, 2)
# a1<- lmer_results3_fat_all[lmer_results3_fat_all$P_value < 0.05,]
# 
# lmer_results3_lean_all <- rbind(process_lmer(X, Y_lean1, data_analyse3_all,  Covariates_all_lmer_lean, 2),
#                                 process_lmer(X, Y_lean2, data_analyse3_all,  setdiff(Covariates_all_lmer_lean, "WBTOT_FAT"), 2))
# a2 <- lmer_results3_lean_all[lmer_results3_lean_all$P_value < 0.05,]

lmer_results3_fat_all_sex <- process_lmer(X, Y_fat, data_analyse3_all_sex,  Covariates_all_lmer_fat, 2)
a3 <- lmer_results3_fat_all_sex[lmer_results3_fat_all_sex$P_value < 0.05,]

lmer_results3_lean_all_sex <- rbind(process_lmer(X, Y_lean1, data_analyse3_all_sex,  Covariates_all_lmer_lean, 2),
                                process_lmer(X, Y_lean2, data_analyse3_all_sex,  setdiff(Covariates_all_lmer_lean, "WBTOT_FAT"), 2))
a4 <- lmer_results3_lean_all_sex[lmer_results3_lean_all_sex$P_value < 0.05,]

lmer_results3 <- rbind(lmer_results3_fat_all_sex, lmer_results3_lean_all_sex )
lmer_results3_sig <- lmer_results3[lmer_results3$P_value < 0.05,]

lmer_results3$Model <- "LMM-Fatty acid (F0) & DXA (F1-4)"

plot_data1_RBC <- recode_AUC_Bone_enhanced(lmer_results3, "Outcome")
plot_data1_RBC <- recode_F0F3_FA(plot_data1_RBC, "Predictor", order_direction = "reverse")
writexl::write_xlsx(plot_data1_RBC, path = "lmer_results1_plotdata_GNHS.xlsx")
####lmer验证####
# y <- "ANDROID_PFAT_z"
# x  <- "F0RBC14_0_z"
# 
# formula_text <- paste(
#   y, "~",
#   x, "+",
#   paste(Covariates_female_lmer_fat, collapse = " + "),
#   "+ (1|ID)"
# )
# formula_full <- as.formula(formula_text)
# 
# model <- lmer(formula_full,data = data_analyse3_female)
# summary(model)

y <- "WBTOT_PFAT_z"
x  <- "F0RBC18_2_z"
Cov <- Covariates_all_lmer_fat
data1 <- data_analyse3_all_sex

formula_text <- paste(
  y, "~",
  x, "+",
  paste(Cov, collapse = " + "),
  "+ (1|ID)"
)
formula_full <- as.formula(formula_text)

model <- lmer(formula_full,data = data1)
summary(model) 

####*****************Lmer:F0F3RBC脂肪酸!均值!&体成分*****************####
####合并数据集+数据前处理####
# 先合并鱼油
data_list <- list(DXA_long_final, Oil_long)
DXA_oil <-  data_list %>% purrr::reduce(dplyr::inner_join, by = c("ID","Times"))

data_list <- list(Cov_F0_final, DXA_oil, F0_FAs[,c("ID",F0_common_cols)] , F3_FAs[,c("ID",F3_common_cols)])
data_analyse2 <- data_list %>% purrr::reduce(dplyr::inner_join, by = "ID")
data_analyse2 <- data_analyse2[complete.cases(data_analyse2),]
#*************************Z分数转换
var <- c(colnames(F0_FAs[,F0_common_cols]), colnames(F3_FAs[,F3_common_cols]), setdiff(colnames(DXA_long_final),c("ID","Times","Age")))
data_analyse2_all <- scale_columns(data_analyse2, var)
data_analyse2_female <- scale_columns(data_analyse2[data_analyse2$Sex_F0 == 0,], var)
data_analyse2_male <- scale_columns(data_analyse2[data_analyse2$Sex_F0 == 1,], var)
# 总体Z分，结局分性别Z分
var1 <- c(colnames(F0_FAs[,F0_common_cols]), colnames(F3_FAs[,F3_common_cols]))
var2 <- setdiff(colnames(DXA_long_final),c("ID","Times","Age"))
data_analyse2_all_nosex <- scale_columns(data_analyse2, var1)
data_analyse2_all_nosex <- scale_columns_group(data_analyse2_all_nosex, var2, "Sex_F0")
#*************************计算Z分数的平均值
data_analyse2_all <- calc_mean_zscore_FAs(data_analyse2_all,"F0","F3")
a <- unique(data_analyse2_all$ID)
data_analyse2_female <- calc_mean_zscore_FAs(data_analyse2_female,"F0","F3")
data_analyse2_male <- calc_mean_zscore_FAs(data_analyse2_male,"F0","F3")
data_analyse2_all_nosex <- calc_mean_zscore_FAs(data_analyse2_all_nosex,"F0","F3")
####总体Lmer####
X <- grep("^Mean.*z$", colnames(data_analyse2_all_nosex), value = TRUE)
Y_fat <- c("WBTOT_PFAT_z" , "TRUNK_PFAT_z", "ANDROID_PFAT_z", "GYNOID_PFAT_z","AGRatio_z", "FMI_z")
Y_lean1 <- c("WBTOT_BMD_z", "TOT_BMD_z", "HTOT_BMD_z", "NECK_BMD_z", "ASM_z", "ASMI_z")
Y_lean2 <- c("ASM_FM_z","BMC_FM_z", "LeanFatRatio_z")

lmer_results2_fat_all <- process_lmer(X, Y_fat, data_analyse2_all_nosex,  Covariates_all_lmer_fat, 2)

lmer_results2_lean_all <- rbind(process_lmer(X, Y_lean1, data_analyse2_all_nosex,  Covariates_all_lmer_lean, 2),
                                process_lmer(X, Y_lean2, data_analyse2_all_nosex, setdiff(Covariates_all_lmer_lean, "WBTOT_FAT"), 2)
)

lmer_results2 <- rbind(lmer_results2_fat_all, lmer_results2_lean_all)
lmer_results2$Model <- "LMM-Fatty acid (F0&F3) & BMD (F1-4)"

plot_data2_RBC <- recode_AUC_Bone_enhanced(lmer_results2, "Outcome")
plot_data2_RBC <- recode_F0F3_FA(plot_data2_RBC, "Predictor", order_direction = c("reverse"))
writexl::write_xlsx(plot_data2_RBC, path = "plot_data2_RBC.xlsx")
####验证lmer####
x <- "MeanRBC20_5_z"
y <- "WBTOT_BMD_z"

formula_text <- paste(
  y, "~",
  x, "+",
  paste(Covariates_female_lmer_lean, collapse = " + "),
  "+ (1|ID)"
)
formula_full <- as.formula(formula_text)

model <- lmer(formula_full,data = data_analyse2_female)
summary(model)
####*****************两种模型总体lmer可视化*****************####
p <- plot_FA_bubble_heatmap2(
  data = plot_data1_RBC,
  compare_data = plot_data2_RBC,
  
  p_cutoff = 0.05,
  same_direction_only = FALSE,
  
  # 不显示共同显著外圈及其图例
  show_common = TRUE,
  
  circle_size = 5.2,
  star_size = 1.4,
  star_halo_size = 2.2,
  
  title = "GNHS: Fatty acids (erythrocyte membrane) & body composition",
  
  output_file = "Figure 4-GNHS_RBC.png",
  output_format = "auto"
)
####正文写作####
plot_data1_RBC <- lmer_results3[lmer_results3$Outcome != "ASM_weight_ratio",]
plot_data1_RBC <- recode_AUC_Bone_enhanced(plot_data1_RBC, "Outcome")
plot_data1_RBC <- recode_F0F3_FA(plot_data1_RBC, "Predictor")

table(a$Outcome)
a <- plot_data1_RBC[plot_data1_RBC$P_value < 0.05,]
a$Estimate <- round(a$Estimate, 3)
a$CI_low <- round(a$CI_low, 3)
a$CI_high <- round(a$CI_high, 3)

a1 <- a[a$Outcome %in% c("Whole Body Fat %","Trunk Fat %","Android Fat %","Gynoid Fat %","A/G Ratio","Fat Mass Index") &
          a$Predictor %in% c("C14:0", "C16:0", "C18:1 n-9","MUFA"),]
min(a1$Estimate)
max(a1$Estimate)
min(a1$CI_low)
max(a1$CI_high)

a1 <- a[a$Outcome %in% c("Whole Body Fat %","Trunk Fat %","Android Fat %","Gynoid Fat %","A/G Ratio","Fat Mass Index") &
          a$Predictor %in% c("C18:2 n-6", "C22:0", "C22:6 n-3", "PUFA", "n3PUFA", "PUFA/MUFA"),]
min(a1$Estimate)
max(a1$Estimate)
min(a1$CI_low)
max(a1$CI_high)

a1 <- a[a$Outcome %in% c("Whole Body BMD","Lumbar Spine BMD", "Total Hip BMD","Femoral Neck BMD") &
          a$Predictor  %in% c("C22:6 n-3", "n3PUFA"),]
min(a1$Estimate)
max(a1$Estimate)
min(a1$CI_low)
max(a1$CI_high)

a1 <- a[a$Outcome %in% c("Whole Body BMD","Lumbar Spine BMD", "Total Hip BMD","Femoral Neck BMD") &
          a$Predictor  %in% c("C16:1 n-7", "n6PUFA/n3PUFA","LA/ALA", "AA/(EPA+DHA)"),]
min(a1$Estimate)
max(a1$Estimate)
min(a1$CI_low)
max(a1$CI_high)


a1 <- a[a$Outcome %in% c("ASM","ASMI") &
          a$Predictor  %in% c("C16:0", "C18:1 n-9", "C20:5 n-3"),]

min(a1$Estimate)
max(a1$Estimate)
min(a1$CI_low)
max(a1$CI_high)


a1 <- a[a$Outcome %in% c("ASM","ASMI") &
          a$Predictor  %in% c("C22:0", "C24:1 n-9", "C20:4 n-6", "PUFA", "n6PUFA"),]
min(a1$Estimate)
max(a1$Estimate)
min(a1$CI_low)
max(a1$CI_high)


a1 <- a[a$Outcome %in% c("BMC/FM Ratio", "ASM/FM Ratio","FFM/FM Ratio"),]
a1_pos <- a1[a1$Estimate >0,]
min(a1_pos$Estimate)
max(a1_pos$Estimate)
min(a1_pos$CI_low)
max(a1_pos$CI_high)

a1_neg <- a1[a1$Estimate <0,]
min(a1_neg$Estimate)
max(a1_neg$Estimate)
min(a1_neg$CI_low)
max(a1_neg$CI_high)
####Lmer*随访次数交互效应-总体####
X <- paste0(F0_common_cols, "_z")
Y_fat <- c("WBTOT_PFAT_z" , "TRUNK_PFAT_z", "ANDROID_PFAT_z", "GYNOID_PFAT_z","AGRatio_z", "FMI_z")
Y_lean1 <- c("WBTOT_BMD_z", "TOT_BMD_z", "HTOT_BMD_z", "NECK_BMD_z", "ASM_z", "ASMI_z")
Y_lean2 <- c("ASM_FM_z","BMC_FM_z", "LeanFatRatio_z")

colnames(data_analyse3_all_sex) <- recode(colnames(data_analyse3_all_sex),
                                         "Times" = "Visit")

lmer_results3_inter_fat_all <- process_lmer_inter(X, Y_fat, data_analyse3_all_sex,  Covariates_all_lmer_inter_fat, 2, "Visit", TRUE)
lmer_results3_inter_lean_all <- rbind(process_lmer_inter(X, Y_lean1, data_analyse3_all_sex, Covariates_all_lmer_inter_lean, 2, "Visit", TRUE),
                                      process_lmer_inter(X, Y_lean2, data_analyse3_all_sex, setdiff(Covariates_all_lmer_inter_lean, "WBTOT_FAT"), 2, "Visit", TRUE)
                                      )

lmer_results3_inter <- rbind(lmer_results3_inter_fat_all, lmer_results3_inter_lean_all)
colnames(lmer_results3_inter)
lmer_results3_inter_output <- lmer_results3_inter[lmer_results3_inter$Term_Type == "Interaction",c("Outcome", "Term_Label", "Estimate", "Std. Error", "P_value","Significance", "Gender")]

lmer_results3_inter_output <- recode_F0F3_FA(lmer_results3_inter_output, "Term_Label")
lmer_results3_inter_output <- recode_AUC_Bone_enhanced(lmer_results3_inter_output, "Outcome")
lmer_results3_inter_output_sig <- lmer_results3_inter_output[lmer_results3_inter_output$P_value < 0.05,]

####验证lmer*时间交互效应####
x <- "F0RBC22_6_z"
y <- "ANDROID_PFAT_z"

formula_text <- paste(
  y, "~",
  x, "*Visit +",
  paste(Covariates_female_lmer_inter_fat, collapse = " + "),
  "+ (1|ID)"
)
formula_full <- as.formula(formula_text)

model <- lmer(formula_full,data = data_analyse3_female)
summary(model)

####导出结果####
writexl::write_xlsx(
  list(
    TableS1  = lmer_results3_inter_output,
    TableS2  = lmer_results3_interSex_output
  ),
  path = "Supplemental Tables.xlsx"
)
####*****************中介效应*****************####
Protein_var <- grep("_fill_log2$", colnames(F2protein_fill), value = TRUE) 

data_list <- list(Cov_F0_final, Met_F0, Energy_F0, BMI_baseline, DXA_wide[,c("ID", "F1WBTOT_FAT", "F1WBTOT_LEAN")], 
                  F0_FAs[,c("ID",F0_common_cols)], DXA_long_final[DXA_long_final$Times == "F3",], F2protein_fill[,c("ID","Phase_group",Protein_var)])
data_analyse_med <- data_list %>% purrr::reduce(dplyr::inner_join, by = "ID") %>%
  dplyr::filter(stats::complete.cases(.))
data_analyse_med <- left_join(data_analyse_med, data_inflammatory_final, by = "ID")

var1 <- c(colnames(F0_FAs[,F0_common_cols]), c("MCP1_F0_log2", "IL6_F0_log2", "IL1beta_F0_log2", "TNFalpha_F0_log2", "CRP_F0_log2"))
var2 <- c(setdiff(colnames(DXA_long_final),c("ID","Times","Age")))

data_analyse_med_all <- scale_columns(data_analyse_med, var1)
data_analyse_med_all <- scale_columns_group(data_analyse_med_all, var2, "Sex_F0")
data_analyse_med_all <- scale_columns_group(data_analyse_med_all, Protein_var, "Phase_group")

####脂肪酸&体成分####
X <- paste0(F0_common_cols, "_z")
Y_fat <- c("WBTOT_PFAT_z" , "TRUNK_PFAT_z", "ANDROID_PFAT_z", "GYNOID_PFAT_z","AGRatio_z", "FMI_z")
Y_lean1 <- c("WBTOT_BMD_z", "TOT_BMD_z", "HTOT_BMD_z", "NECK_BMD_z", "ASM_z", "ASMI_z")
Y_lean2 <- c("ASM_FM_z","BMC_FM_z", "LeanFatRatio_z")

FA_fat_results_all <- process_glm(X, Y_fat, data_analyse_med_all, covariates = setdiff(Covariates_all_FADXA_F3_fat,"Phase_group"), 2)
FA_lean_results_all <- rbind(process_glm(X, Y_lean1, data_analyse_med_all, covariates = setdiff(Covariates_all_FADXA_F3_lean,"Phase_group"), 2),
                                process_glm(X, Y_lean2, data_analyse_med_all, covariates = setdiff(Covariates_all_FADXA_F3_lean, c("WBTOT_FAT","Phase_group")), 2)
                                )

FA_DXA_results <- rbind(FA_fat_results_all, FA_lean_results_all)
FA_DXA_results$Model <- "F0FA&F3DXA"
FA_DXA_results_sig <- FA_DXA_results[FA_DXA_results$P_value < 0.05,]

FA_DXA_overlap <- FA_DXA_results_sig %>%
  inner_join(
    lmer_results3_sig,
    by = c(
      "Gender",
      "Predictor",
      "Outcome"
    ),
    suffix = c("_FA_DXA", "_lmer")
  )

FA_DXA_overlap_sig <- FA_DXA_overlap[,c("Predictor", "Outcome", "Gender")]
head(FA_DXA_overlap_sig)

FA_DXA_overlap_sig_highlight <- recode_AUC_Bone_enhanced(FA_DXA_overlap_sig, "Outcome")
FA_DXA_overlap_sig_highlight <- recode_F0F3_FA(FA_DXA_overlap_sig_highlight, "Predictor")
####导出####
library(dplyr)
library(openxlsx)

# 1. 对完整结果进行相同的变量名转换
FA_DXA_results_export <- FA_DXA_results %>%
  recode_AUC_Bone_enhanced("Outcome") %>%
  recode_F0F3_FA(
    "Predictor"
  )

# 2. 将匹配变量统一转换为字符型
match_variables <- c(
  "Gender",
  "Predictor",
  "Outcome"
)

FA_DXA_results_export <- FA_DXA_results_export %>%
  mutate(
    across(
      all_of(match_variables),
      as.character
    )
  )

FA_DXA_overlap_sig_highlight <- FA_DXA_overlap_sig_highlight %>%
  mutate(
    across(
      all_of(match_variables),
      as.character
    )
  ) %>%
  distinct(
    Gender,
    Predictor,
    Outcome
  )

# 3. 创建用于匹配的唯一标识
full_result_key <- paste(
  FA_DXA_results_export$Gender,
  FA_DXA_results_export$Predictor,
  FA_DXA_results_export$Outcome,
  sep = "|||"
)

highlight_key <- paste(
  FA_DXA_overlap_sig_highlight$Gender,
  FA_DXA_overlap_sig_highlight$Predictor,
  FA_DXA_overlap_sig_highlight$Outcome,
  sep = "|||"
)

# 4. 找出需要标红的行
# Excel第一行为列名，因此行号需要加1
highlight_rows <- which(
  full_result_key %in% highlight_key
) + 1

cat(
  "完整结果行数：", nrow(FA_DXA_results_export), "\n",
  "需要标红的行数：", length(highlight_rows), "\n"
)

# 5. 创建Excel工作簿
wb <- createWorkbook()

addWorksheet(
  wb,
  sheetName = "FA_DXA_results"
)

writeData(
  wb,
  sheet = "FA_DXA_results",
  x = FA_DXA_results_export,
  withFilter = TRUE
)

# 6. 设置表头格式
header_style <- createStyle(
  fontName = "Arial",
  fontSize = 11,
  fontColour = "#FFFFFF",
  fgFill = "#1F4E78",
  textDecoration = "bold",
  halign = "center",
  valign = "center",
  border = "Bottom",
  borderColour = "#D9E1F2"
)

addStyle(
  wb,
  sheet = "FA_DXA_results",
  style = header_style,
  rows = 1,
  cols = seq_len(ncol(FA_DXA_results_export)),
  gridExpand = TRUE
)

# 7. 设置重叠结果的红色突出格式
highlight_style <- createStyle(
  fontName = "Arial",
  fontColour = "#9C0006",
  fgFill = "#FFC7CE"
)

if (length(highlight_rows) > 0) {
  
  addStyle(
    wb,
    sheet = "FA_DXA_results",
    style = highlight_style,
    rows = highlight_rows,
    cols = seq_len(ncol(FA_DXA_results_export)),
    gridExpand = TRUE,
    stack = TRUE
  )
}

# 8. 调整Excel格式
freezePane(
  wb,
  sheet = "FA_DXA_results",
  firstRow = TRUE
)

setColWidths(
  wb,
  sheet = "FA_DXA_results",
  cols = seq_len(ncol(FA_DXA_results_export)),
  widths = "auto"
)

setRowHeights(
  wb,
  sheet = "FA_DXA_results",
  rows = 1,
  heights = 24
)

# 9. 额外添加一张工作表，单独保存重叠结果
addWorksheet(
  wb,
  sheetName = "Overlapping_results"
)

writeData(
  wb,
  sheet = "Overlapping_results",
  x = FA_DXA_overlap_sig_highlight,
  withFilter = TRUE,
  headerStyle = header_style
)

setColWidths(
  wb,
  sheet = "Overlapping_results",
  cols = seq_len(ncol(FA_DXA_overlap_sig_highlight)),
  widths = "auto"
)

freezePane(
  wb,
  sheet = "Overlapping_results",
  firstRow = TRUE
)

# 10. 导出Excel
saveWorkbook(
  wb,
  file = "FA_DXA_results_highlighted_GNHS.xlsx",
  overwrite = TRUE
)
####脂肪酸&蛋白质####
X <- paste0(F0_common_cols, "_z")
Y <- paste0(Protein_var, "_z")

FA_protein_results <- process_glm(X, Y, data_analyse_med_all, covariates = c(setdiff(Covariates_all_FADXA_F3_lean, "WBTOT_FAT"),"BMI"), 2)
FA_protein_results <- FA_protein_results%>%
  group_by(Predictor) %>%
  mutate(
    P_FDR = p.adjust(
      P_value,
      method = "fdr"
    )
  ) %>%
  ungroup()


FA_protein_results_sig <- FA_protein_results[FA_protein_results$P_FDR < 0.05,]
head(FA_protein_results_sig)

#***********导出
FA_protein_results_output <- recode_F0F3_FA(FA_protein_results, "Predictor")

FA_protein_results_output <- FA_protein_results_output %>%
  ## 1. Protein ID
  mutate(
    Outcome = Outcome %>%
      str_remove("_fill_log2_z$")
  )
    
FA_protein_results_output$Significance <- ifelse(
  FA_protein_results_output$P_FDR < 0.05,
  "Significant",
  "Not Significant"
)

# a <- FA_protein_results_output[is.na(FA_protein_results_output$hgnc_symbol),]
# unique(a$Protein_ID)
# colnames(FA_protein_results_output)
colnames(FA_protein_results_output) <- recode(colnames(FA_protein_results_output), "Gender" = "Sex")
FA_protein_results_output <- FA_protein_results_output[,c("Outcome","Predictor","Estimate","Std. Error","P_value","P_FDR","Significance","Sex")]
####蛋白质&体成分####
X <- unique(FA_protein_results_sig$Outcome)
Y_fat <- c("WBTOT_PFAT_z" , "TRUNK_PFAT_z", "ANDROID_PFAT_z", "GYNOID_PFAT_z","AGRatio_z", "FMI_z")
Y_lean1 <- c("WBTOT_BMD_z", "TOT_BMD_z", "HTOT_BMD_z", "NECK_BMD_z", "ASM_z", "ASMI_z")
Y_lean2 <- c("ASM_FM_z","BMC_FM_z", "LeanFatRatio_z")

protein_fat_results_all <- process_glm(X, Y_fat, data_analyse_med_all, covariates = Covariates_all_FADXA_F3_fat, 2)
protein_lean_results_all <- rbind(process_glm(X, Y_lean1, data_analyse_med_all, covariates = Covariates_all_FADXA_F3_lean, 2),
                                      process_glm(X, Y_lean2, data_analyse_med_all, covariates = setdiff(Covariates_all_FADXA_F3_lean, "WBTOT_FAT"), 2)
                                      )

protein_DXA_results <- rbind(protein_fat_results_all, protein_lean_results_all)
protein_DXA_results$P_FDR <-  p.adjust(protein_DXA_results$P_value,method = "fdr")

protein_DXA_results_sig <- protein_DXA_results[protein_DXA_results$P_FDR < 0.05,]
head(protein_DXA_results_sig)

#***********导出
protein_DXA_results_output <- recode_AUC_Bone_enhanced(protein_DXA_results, "Outcome")


protein_DXA_results_output <- protein_DXA_results_output %>%
  ## 1. Protein ID
  mutate(
    Predictor = Predictor %>%
      str_remove("_fill_log2_z$") 
  )

protein_DXA_results_output$Significance <- ifelse(
  protein_DXA_results_output$P_FDR < 0.05,
  "Significant",
  "Not Significant"
)

colnames(protein_DXA_results_output) <- recode(colnames(protein_DXA_results_output), "Gender" = "Sex")
protein_DXA_results_output <- protein_DXA_results_output[,c("Outcome","Predictor","Estimate","Std. Error","P_value","P_FDR","Significance","Sex")]

#*****************看脂肪酸跟体成分对应的蛋白质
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

FA_Protein_DXA_overlap_filter_original <- FA_Protein_DXA_overlap[,c("FA","Protein","DXA","Gender")]


####*****其它附件导出*****####
writexl::write_xlsx(
  list(
    TableS1 = plot_data1_RBC,
    TableS2 = plot_data2_RBC,
    TableS3  = lmer_results3_inter_output,
    TableS4  = FA_protein_results_output,
    TableS5  = protein_DXA_results_output
  ),
  path = "SP_lmer_results3_GNHS.xlsx"
)
####可视化-看交叉蛋白质个数####
library(dplyr)
library(ComplexHeatmap)
library(circlize)
library(grid)

plot_bridge_upset <- function(
    fa_tbl = FA_protein_results_output,
    dxa_tbl = protein_DXA_results_output,
    sex_filter = NULL,        # NULL / "Female" / "Male"
    use_fdr = TRUE,
    p_cutoff = 0.05,
    top_fa = 8,               # 取前几个脂肪酸集合
    top_dxa = 8,              # 取前几个体成分集合
    fa_order = NULL,          # 可手动指定脂肪酸顺序
    dxa_order = NULL,         # 可手动指定体成分顺序
    file = NULL,
    width = 12,
    height = 8
) {
  
  fa_p_col  <- if (use_fdr && "P_FDR" %in% names(fa_tbl))  "P_FDR" else "P_value"
  dxa_p_col <- if (use_fdr && "P_FDR" %in% names(dxa_tbl)) "P_FDR" else "P_value"
  
  # 1. FA -> Protein
  fa_sig <- fa_tbl %>%
    transmute(
      Sex     = as.character(Sex),
      Protein = as.character(Outcome),
      FA      = as.character(Predictor),
      P       = as.numeric(.data[[fa_p_col]])
    ) %>%
    filter(is.finite(P), P < p_cutoff)
  
  # 2. Protein -> DXA
  dxa_sig <- dxa_tbl %>%
    transmute(
      Sex     = as.character(Sex),
      Protein = as.character(Predictor),
      DXA     = as.character(Outcome),
      P       = as.numeric(.data[[dxa_p_col]])
    ) %>%
    filter(is.finite(P), P < p_cutoff)
  
  # 3. 可选：按性别筛选
  if (!is.null(sex_filter)) {
    fa_sig  <- fa_sig  %>% filter(Sex == sex_filter)
    dxa_sig <- dxa_sig %>% filter(Sex == sex_filter)
  }
  
  # 4. 只保留交叉蛋白质
  bridge_proteins <- intersect(unique(fa_sig$Protein), unique(dxa_sig$Protein))
  
  if (length(bridge_proteins) == 0) {
    stop("没有交叉蛋白质，无法绘制 UpSet 图。")
  }
  
  fa_sig  <- fa_sig  %>% filter(Protein %in% bridge_proteins)
  dxa_sig <- dxa_sig %>% filter(Protein %in% bridge_proteins)
  
  # 5. 选要展示的脂肪酸和体成分
  fa_count <- fa_sig %>%
    count(FA, sort = TRUE)
  
  dxa_count <- dxa_sig %>%
    count(DXA, sort = TRUE)
  
  if (is.null(fa_order)) {
    fa_keep <- fa_count$FA
  } else {
    fa_keep <- fa_order[fa_order %in% fa_count$FA]
  }
  
  if (is.null(dxa_order)) {
    dxa_keep <- dxa_count$DXA
  } else {
    dxa_keep <- dxa_order[dxa_order %in% dxa_count$DXA]
  }
  
  if (!is.null(top_fa)) {
    fa_keep <- head(fa_keep, top_fa)
  }
  
  if (!is.null(top_dxa)) {
    dxa_keep <- head(dxa_keep, top_dxa)
  }
  
  # 6. 整理为 set membership
  set_df <- bind_rows(
    fa_sig %>%
      filter(FA %in% fa_keep) %>%
      transmute(Protein, Set = FA, Type = "Fatty acid"),
    
    dxa_sig %>%
      filter(DXA %in% dxa_keep) %>%
      transmute(Protein, Set = DXA, Type = "Body composition")
  ) %>%
    distinct()
  
  # 只保留至少同时属于 FA 和 DXA 的蛋白质
  keep_proteins <- set_df %>%
    distinct(Protein, Type) %>%
    count(Protein, name = "n_type") %>%
    filter(n_type == 2) %>%
    pull(Protein)
  
  set_df <- set_df %>%
    filter(Protein %in% keep_proteins)
  
  if (nrow(set_df) == 0) {
    stop("筛选后没有可用于绘图的交叉蛋白质。")
  }
  
  set_order <- c(fa_keep, dxa_keep)
  set_order <- set_order[set_order %in% unique(set_df$Set)]
  
  set_meta <- set_df %>%
    distinct(Set, Type) %>%
    mutate(ord = match(Set, set_order)) %>%
    arrange(ord)
  
  set_list <- split(set_df$Protein, set_df$Set)
  set_list <- set_list[set_order]
  
  m <- make_comb_mat(set_list)
  
  set_size_vec <- sapply(
    set_order,
    function(s) n_distinct(set_df$Protein[set_df$Set == s])
  )
  
  type_col <- c(
    "Fatty acid" = "#4F81BD",
    "Body composition" = "#D58C7B"
  )
  
  row_text_col <- ifelse(
    set_meta$Type == "Fatty acid",
    "#2F5D8A",
    "#9C4F3D"
  )
  
  row_bar_col <- ifelse(
    set_meta$Type == "Fatty acid",
    "#AFC7E6",
    "#F1B7A8"
  )
  
  ht <- UpSet(
    m,
    set_order = set_order,
    comb_order = order(comb_size(m), decreasing = TRUE),
    pt_size = unit(3, "mm"),
    lwd = 1.2,
    comb_col = "#2F3B52",
    bg_pt_col = "#D9E0E7",
    
    top_annotation = HeatmapAnnotation(
      `Intersection size` = anno_barplot(
        comb_size(m),
        gp = gpar(fill = "#7E95B8", col = NA),
        border = FALSE,
        height = unit(4, "cm")
      ),
      annotation_name_gp = gpar(fontsize = 10, fontface = "bold")
    ),
    
    right_annotation = rowAnnotation(
      Type = anno_simple(
        set_meta$Type,
        col = type_col,
        border = FALSE,
        width = unit(4, "mm")
      ),
      `Set size` = anno_barplot(
        set_size_vec,
        gp = gpar(fill = row_bar_col, col = NA),
        border = FALSE,
        axis_param = list(
          side = "top",
          gp = gpar(fontsize = 8)
        ),
        width = unit(3.8, "cm")
      ),
      annotation_name_gp = gpar(fontsize = 10, fontface = "bold")
    ),
    
    row_names_gp = gpar(
      fontsize = 10,
      fontface = "bold",
      col = row_text_col
    ),
    
    column_title = if (is.null(sex_filter)) {
      "Shared mediator proteins across fatty acids and body-composition outcomes"
    } else {
      paste0(
        "Shared mediator proteins across fatty acids and body-composition outcomes (",
        sex_filter,
        ")"
      )
    },
    
    column_title_gp = gpar(
      fontsize = 13,
      fontface = "bold"
    )
  )
  
  if (!is.null(file)) {
    
    if (grepl("\\.pdf$", file, ignore.case = TRUE)) {
      pdf(file, width = width, height = height)
      draw(
        ht,
        heatmap_legend_side = "right",
        annotation_legend_side = "right"
      )
      dev.off()
    } else {
      png(file, width = width, height = height, units = "in", res = 600, bg = "white")
      draw(
        ht,
        heatmap_legend_side = "right",
        annotation_legend_side = "right"
      )
      dev.off()
    }
  }
  
  draw(
    ht,
    heatmap_legend_side = "right",
    annotation_legend_side = "right"
  )
  
  invisible(ht)
}

plot_bridge_upset(
  fa_tbl = FA_protein_results_output,
  dxa_tbl = protein_DXA_results_output,
  sex_filter = NULL,
  use_fdr = TRUE,
  p_cutoff = 0.05,
  top_fa = 8,
  top_dxa = 8,
  file = "GNHS_bridge_upset_overall.png"
)
####蛋白质&体成分-随机森林筛选####
rf_results <- select_top10_proteins_rf(
  sig_results = protein_DXA_results_sig,
  data = data_analyse_med_all,
  min_proteins = 10,
  top_n = 10,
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
head(FA_Protein_DXA_overlap_filter)
####中介分析####
Y_fat <- c(
  "WBTOT_PFAT_z",
  "TRUNK_PFAT_z",
  "ANDROID_PFAT_z",
  "GYNOID_PFAT_z",
  "AGRatio_z",
  "FMI_z"
)

Y_lean1 <- c(
  "WBTOT_BMD_z",
  "TOT_BMD_z",
  "HTOT_BMD_z",
  "NECK_BMD_z",
  "ASM_z",
  "ASMI_z"
)

Y_lean2 <- c(
  "ASM_FM_z","BMC_FM_z",
  "LeanFatRatio_z"
)


med_FA_protein_DXA <- process_FA_protein_DXA_mediation_overall(
  
  path_df = FA_Protein_DXA_overlap_filter,
  data = data_analyse_med_all,

  Y_fat = Y_fat,
  Y_lean1 = Y_lean1,
  Y_lean2 = Y_lean2,
  
  cov_protein = c(setdiff(Covariates_all_FADXA_F3_lean, "WBTOT_FAT"),"BMI"),
  cov_fat =  Covariates_all_FADXA_F3_fat,
  cov_lean = Covariates_all_FADXA_F3_lean,
  cov_lean2 = setdiff(Covariates_all_FADXA_F3_lean,"WBTOT_FAT"),
  
  sims = 5000,
  boot = TRUE,
  
  control_value = 0,
  treat_value = 1,
  
  min_n = 30,
  
  adjust_fdr = TRUE,
  
  verbose = TRUE,
  
  seed = 0920
)
a <- med_FA_protein_DXA$results

writexl::write_xlsx(med_FA_protein_DXA$results, path = "med_FA_protein_DXA_all_GNHS_FDRall.xlsx")
writexl::write_xlsx(med_FA_protein_DXA$FDR_significant, path = "med_FA_protein_DXA_FDR_GNHS_FDRall.xlsx")

####中介效应可视化数据导入####
med_FA_protein_DXA_plotdata <- read_excel("D:/OneDrive/Papers/2.1 中老年人骨量肌肉和脂肪酸/Output/med_FA_protein_DXA_FDR_GNHS_FDRall.xlsx",sheet=1)
med_FA_protein_DXA_plotdata <- med_FA_protein_DXA_plotdata[med_FA_protein_DXA_plotdata$Prop_mediated >0,]
#med_FA_protein_DXA_plotdata <- med_FA_protein_DXA_plotdata[med_FA_protein_DXA_plotdata$Outcome != "LeanFatRatio_z",]
table(med_FA_protein_DXA_plotdata$Outcome_type)
table(med_FA_protein_DXA_plotdata$Exposure)

med_plot_final <- med_FA_protein_DXA_plotdata %>%
  mutate(
    Mediator = Mediator %>%
      str_remove("_fill_log2_z$")
  ) 
  
med_plot_final <- recode_F0F3_FA(
  data = med_plot_final,
  predictor_col = "Exposure",
  set_factor = TRUE,
  order_direction =  "reverse"
)

med_plot_final <- recode_AUC_Bone_enhanced(
  data = med_plot_final,
  outcome_col = "Outcome"
)
colnames(med_plot_final)
med_plot_final$Cohort <- "GNHS"

writexl::write_xlsx(med_plot_final, path = "med_plot_final_GNHS.xlsx")
####中介效应可视化2####
required_packages <- c(
  "dplyr",
  "tidyr",
  "ggplot2",
  "ggforce",
  "stringr",
  "scales",
  "patchwork",
  "cowplot"
)

missing_packages <- required_packages[
  !required_packages %in% rownames(installed.packages())
]

if (length(missing_packages) > 0) {
  install.packages(
    missing_packages,
    repos = "https://cloud.r-project.org"
  )
}

invisible(
  lapply(
    required_packages,
    library,
    character.only = TRUE
  )
)


plot_acme_dynamic_group_network <- function(
    data,
    fdr_cutoff = 0.05,
    min_significant_associations = 2,
    max_mediators_per_group = NULL,
    panel_direction = c("horizontal", "vertical"),
    n_columns = NULL,
    
    negative_colour = "#4E7F95",
    mid_colour = "#F7F8FA",
    positive_colour = "#D88773",
    
    edge_alpha = 0.90,
    
    edge_width_range = c(
      0.48,
      1.35
    ),
    
    edge_outline_colour = "#91A2AD",
    edge_outline_alpha = 0.34,
    edge_outline_extra = 0.36,
    
    acme_abs_limits = NULL,
    
    base_size = 12,
    node_text_size = 3.35,
    outcome_text_size = 3.25,
    column_header_size = 3.35,
    panel_title_size = 15,
    
    legend_title_size = 12,
    legend_text_size = 11,
    
    # 竖排建议0.20–0.24
    # 横排建议0.08–0.12
    legend_column_ratio = NULL,
    
    title_size = 18,
    title = NULL
) {
  
  required_cols <- c(
    "Exposure",
    "Mediator",
    "Outcome",
    "ACME"
  )
  
  missing_cols <- setdiff(
    required_cols,
    names(data)
  )
  
  if (length(missing_cols) > 0) {
    stop(
      paste0(
        "数据中缺少以下变量：",
        paste(
          missing_cols,
          collapse = ", "
        )
      )
    )
  }
  
  
  sig_candidates <- c(
    "ACME_FDR",
    "P_FDR",
    "FDR",
    "P_value"
  )
  
  sig_col <- sig_candidates[
    sig_candidates %in% names(data)
  ][1]
  
  if (
    length(sig_col) == 0 ||
    is.na(sig_col)
  ) {
    stop(
      paste0(
        "未找到显著性变量：",
        paste(
          sig_candidates,
          collapse = " / "
        )
      )
    )
  }
  
  
  edge_alpha <- as.numeric(
    edge_alpha
  )
  
  if (
    length(edge_alpha) != 1 ||
    !is.finite(edge_alpha) ||
    edge_alpha <= 0 ||
    edge_alpha > 1
  ) {
    stop(
      "`edge_alpha`必须是大于0且小于或等于1的单个数。"
    )
  }
  
  
  edge_width_range <- as.numeric(
    edge_width_range
  )
  
  if (
    length(edge_width_range) != 2 ||
    any(!is.finite(edge_width_range)) ||
    any(edge_width_range <= 0) ||
    edge_width_range[1] >= edge_width_range[2]
  ) {
    stop(
      paste0(
        "`edge_width_range`必须是两个正数，",
        "并且由小到大排列，例如c(0.48, 1.35)。"
      )
    )
  }
  
  
  edge_outline_alpha <- as.numeric(
    edge_outline_alpha
  )
  
  if (
    length(edge_outline_alpha) != 1 ||
    !is.finite(edge_outline_alpha) ||
    edge_outline_alpha < 0 ||
    edge_outline_alpha > 1
  ) {
    stop(
      "`edge_outline_alpha`必须是0到1之间的单个数。"
    )
  }
  
  
  edge_outline_extra <- as.numeric(
    edge_outline_extra
  )
  
  if (
    length(edge_outline_extra) != 1 ||
    !is.finite(edge_outline_extra) ||
    edge_outline_extra < 0
  ) {
    stop(
      "`edge_outline_extra`必须是大于或等于0的单个数。"
    )
  }
  
  
  if (!is.null(acme_abs_limits)) {
    
    acme_abs_limits <- as.numeric(
      acme_abs_limits
    )
    
    if (
      length(acme_abs_limits) != 2 ||
      any(!is.finite(acme_abs_limits)) ||
      any(acme_abs_limits < 0) ||
      acme_abs_limits[1] >= acme_abs_limits[2]
    ) {
      stop(
        paste0(
          "`acme_abs_limits`必须是两个非负且由小到大排列的数，",
          "例如c(0, 0.05)，或者设为NULL。"
        )
      )
    }
  }
  
  
  fat_outcomes <- c(
    "Whole Body Fat %",
    "Trunk Fat %",
    "Android Fat %",
    "Gynoid Fat %",
    "A/G Ratio",
    "Fat Mass Index"
  )
  
  bone_outcomes <- c(
    "Whole Body BMD",
    "Whole Body Less Head BMD",
    "Spine BMD",
    "Lumbar Spine BMD",
    "Pelvis BMD",
    "Total Hip BMD",
    "Femoral Neck BMD"
  )
  
  muscle_outcomes <- c(
    "ASM",
    "ASMI"
  )
  
  ratio_outcomes <- c(
    "BMC/FM Ratio",
    "ASM/FM Ratio",
    "FFM/FM Ratio"
  )
  
  group_order <- c(
    "Fat",
    "Bone & skeletal muscle",
    "Ratios"
  )
  
  group_outcome_order <- list(
    "Fat" = fat_outcomes,
    
    "Bone & skeletal muscle" = c(
      bone_outcomes,
      muscle_outcomes
    ),
    
    "Ratios" = ratio_outcomes
  )
  
  
  exposure_order <- c(
    "C14:0",
    "C16:0",
    "C18:0",
    "C20:0",
    "C22:0",
    "C24:0",
    
    "C16:1 n-7",
    "C18:1 n-7",
    "C18:1 n-9",
    "C20:1 n-9",
    "C24:1 n-9",
    
    "C18:3 n-3",
    "C20:3 n-3",
    "C20:5 n-3",
    "C22:5 n-3",
    "C22:6 n-3",
    
    "C18:2 n-6",
    "C18:3 n-6",
    "C20:2 n-6",
    "C20:3 n-6",
    "C20:4 n-6",
    "C22:2 n-6",
    "C22:4 n-6",
    "C22:5 n-6",
    
    "SFA",
    "MUFA",
    "PUFA",
    "n3PUFA",
    "n6PUFA",
    "n6PUFA/n3PUFA",
    "PUFA/MUFA",
    "LA/ALA",
    "AA/(EPA+DHA)"
  )
  
  
  d_all <- data %>%
    
    transmute(
      Exposure = stringr::str_squish(
        as.character(Exposure)
      ),
      
      Mediator = stringr::str_squish(
        as.character(Mediator)
      ),
      
      Outcome = stringr::str_squish(
        as.character(Outcome)
      ),
      
      ACME = suppressWarnings(
        as.numeric(ACME)
      ),
      
      P_sig = suppressWarnings(
        as.numeric(
          .data[[sig_col]]
        )
      )
    ) %>%
    
    mutate(
      Mediator = stringr::str_remove(
        Mediator,
        "_fill_log2(_z)?$"
      )
    ) %>%
    
    filter(
      !is.na(Exposure),
      Exposure != "",
      !is.na(Mediator),
      Mediator != "",
      !is.na(Outcome),
      Outcome != "",
      is.finite(ACME),
      is.finite(P_sig),
      P_sig < fdr_cutoff
    ) %>%
    
    group_by(
      Exposure,
      Mediator,
      Outcome
    ) %>%
    
    summarise(
      ACME = mean(
        ACME,
        na.rm = TRUE
      ),
      
      P_sig = min(
        P_sig,
        na.rm = TRUE
      ),
      
      .groups = "drop"
    ) %>%
    
    mutate(
      Outcome_Group = case_when(
        Outcome %in% fat_outcomes ~
          "Fat",
        
        Outcome %in% c(
          bone_outcomes,
          muscle_outcomes
        ) ~
          "Bone & skeletal muscle",
        
        Outcome %in% ratio_outcomes ~
          "Ratios",
        
        TRUE ~ NA_character_
      ),
      
      Outcome_Group = factor(
        Outcome_Group,
        levels = group_order,
        ordered = TRUE
      ),
      
      ACME_direction = if_else(
        ACME < 0,
        "Negative",
        "Positive"
      ),
      
      ACME_direction = factor(
        ACME_direction,
        levels = c(
          "Negative",
          "Positive"
        )
      )
    ) %>%
    
    filter(
      !is.na(Outcome_Group)
    )
  
  
  if (nrow(d_all) == 0) {
    stop(
      "当前显著性阈值下没有可以绘制的中介路径。"
    )
  }
  
  
  min_significant_associations <- as.integer(
    min_significant_associations
  )
  
  if (
    length(min_significant_associations) != 1 ||
    is.na(min_significant_associations) ||
    min_significant_associations < 1
  ) {
    stop(
      "`min_significant_associations`必须是大于或等于1的整数。"
    )
  }
  
  
  mediator_eligibility <- d_all %>%
    
    group_by(
      Outcome_Group,
      Mediator
    ) %>%
    
    summarise(
      n_significant_associations = n(),
      
      n_outcomes = n_distinct(
        Outcome
      ),
      
      n_exposures = n_distinct(
        Exposure
      ),
      
      total_abs_acme = sum(
        abs(ACME),
        na.rm = TRUE
      ),
      
      minimum_p = min(
        P_sig,
        na.rm = TRUE
      ),
      
      .groups = "drop"
    ) %>%
    
    filter(
      n_significant_associations >=
        min_significant_associations
    ) %>%
    
    arrange(
      Outcome_Group,
      desc(n_significant_associations),
      desc(n_outcomes),
      desc(n_exposures),
      desc(total_abs_acme),
      minimum_p,
      Mediator
    )
  
  
  if (nrow(mediator_eligibility) == 0) {
    stop(
      paste0(
        "没有蛋白质在同一结局类别中具有至少",
        min_significant_associations,
        "条显著中介关联。"
      )
    )
  }
  
  
  if (!is.null(max_mediators_per_group)) {
    
    max_mediators_per_group <- as.integer(
      max_mediators_per_group
    )
    
    if (
      length(max_mediators_per_group) != 1 ||
      is.na(max_mediators_per_group) ||
      max_mediators_per_group < 1
    ) {
      stop(
        "`max_mediators_per_group`必须是正整数或NULL。"
      )
    }
    
    mediator_eligibility <- mediator_eligibility %>%
      
      group_by(
        Outcome_Group
      ) %>%
      
      slice_head(
        n = max_mediators_per_group
      ) %>%
      
      ungroup()
  }
  
  
  d <- d_all %>%
    
    semi_join(
      mediator_eligibility,
      
      by = c(
        "Outcome_Group",
        "Mediator"
      )
    )
  
  
  if (is.null(acme_abs_limits)) {
    
    acme_abs_limits_used <- range(
      abs(d$ACME),
      na.rm = TRUE
    )
    
  } else {
    
    acme_abs_limits_used <- acme_abs_limits
  }
  
  
  if (
    !all(is.finite(acme_abs_limits_used)) ||
    diff(acme_abs_limits_used) <= 0
  ) {
    
    only_value <- max(
      abs(d$ACME),
      na.rm = TRUE
    )
    
    if (
      !is.finite(only_value) ||
      only_value <= 0
    ) {
      
      acme_abs_limits_used <- c(
        0,
        1
      )
      
    } else {
      
      acme_abs_limits_used <- c(
        0,
        only_value
      )
    }
  }
  
  
  d <- d %>%
    
    mutate(
      ACME_abs = abs(
        ACME
      ),
      
      ACME_abs_clipped = pmin(
        pmax(
          ACME_abs,
          acme_abs_limits_used[1]
        ),
        acme_abs_limits_used[2]
      ),
      
      ACME_linewidth = scales::rescale(
        ACME_abs_clipped,
        from = acme_abs_limits_used,
        to = edge_width_range
      ),
      
      ACME_outline_width =
        ACME_linewidth +
        edge_outline_extra
    )
  
  
  acme_colour_limit <- max(
    abs(acme_abs_limits_used),
    na.rm = TRUE
  )
  
  if (
    !is.finite(acme_colour_limit) ||
    acme_colour_limit <= 0
  ) {
    acme_colour_limit <- 1
  }
  
  
  available_groups <- group_order[
    group_order %in%
      as.character(
        unique(
          mediator_eligibility$Outcome_Group
        )
      )
  ]
  
  if (length(available_groups) == 0) {
    stop(
      "没有任何结局类别满足绘图条件。"
    )
  }
  
  
  group_colours <- c(
    "Fat" = "#A99BC5",
    "Bone & skeletal muscle" = "#DFC18A",
    "Ratios" = "#83BDB4"
  )
  
  group_backgrounds <- c(
    "Fat" = "#FDF9F7",
    "Bone & skeletal muscle" = "#F5F9FB",
    "Ratios" = "#FAF8FC"
  )
  
  
  make_positions <- function(
    n,
    top = 0.88,
    bottom = 0.10
  ) {
    
    if (n <= 1) {
      return(
        0.49
      )
    }
    
    seq(
      from = top,
      to = bottom,
      length.out = n
    )
  }
  
  
  create_group_plot <- function(
    group_name
  ) {
    
    dd <- d %>%
      
      filter(
        as.character(Outcome_Group) ==
          group_name
      ) %>%
      
      arrange(
        ACME_abs
      )
    
    
    group_colour <- unname(
      group_colours[group_name]
    )
    
    panel_background <- unname(
      group_backgrounds[group_name]
    )
    
    
    current_exposure_levels <- c(
      intersect(
        exposure_order,
        unique(dd$Exposure)
      ),
      
      sort(
        setdiff(
          unique(dd$Exposure),
          exposure_order
        )
      )
    )
    
    
    requested_outcomes <-
      group_outcome_order[[group_name]]
    
    
    current_outcome_levels <- c(
      intersect(
        requested_outcomes,
        unique(dd$Outcome)
      ),
      
      sort(
        setdiff(
          unique(dd$Outcome),
          requested_outcomes
        )
      )
    )
    
    
    exposure_nodes <- tibble(
      Exposure = current_exposure_levels,
      
      Exposure_rank = seq_along(
        current_exposure_levels
      ),
      
      Exposure_y = make_positions(
        length(current_exposure_levels)
      )
    ) %>%
      
      mutate(
        Exposure_label = stringr::str_wrap(
          Exposure,
          width = 14
        )
      )
    
    
    outcome_nodes <- tibble(
      Outcome = current_outcome_levels,
      
      Outcome_rank = seq_along(
        current_outcome_levels
      ),
      
      Outcome_y = make_positions(
        length(current_outcome_levels)
      )
    ) %>%
      
      mutate(
        Outcome_label = Outcome
      )
    
    
    n_exposure_nodes <- max(
      1,
      nrow(exposure_nodes)
    )
    
    n_outcome_nodes <- max(
      1,
      nrow(outcome_nodes)
    )
    
    
    mediator_nodes <- dd %>%
      
      left_join(
        exposure_nodes %>%
          
          dplyr::select(
            Exposure,
            Exposure_rank
          ),
        
        by = "Exposure"
      ) %>%
      
      left_join(
        outcome_nodes %>%
          
          dplyr::select(
            Outcome,
            Outcome_rank
          ),
        
        by = "Outcome"
      ) %>%
      
      group_by(
        Mediator
      ) %>%
      
      summarise(
        Exposure_barycentre = mean(
          Exposure_rank,
          na.rm = TRUE
        ),
        
        Outcome_barycentre = mean(
          Outcome_rank,
          na.rm = TRUE
        ),
        
        n_significant_associations = n(),
        
        n_outcomes = n_distinct(
          Outcome
        ),
        
        total_abs_acme = sum(
          abs(ACME),
          na.rm = TRUE
        ),
        
        .groups = "drop"
      ) %>%
      
      mutate(
        Combined_barycentre =
          0.48 *
          Exposure_barycentre /
          n_exposure_nodes +
          0.52 *
          Outcome_barycentre /
          n_outcome_nodes
      ) %>%
      
      arrange(
        Combined_barycentre,
        desc(n_significant_associations),
        desc(n_outcomes),
        desc(total_abs_acme),
        Mediator
      ) %>%
      
      mutate(
        Mediator_y = make_positions(
          n()
        ),
        
        Mediator_label = stringr::str_wrap(
          Mediator,
          width = 15
        )
      )
    
    
    edge_data <- dd %>%
      
      left_join(
        exposure_nodes %>%
          
          dplyr::select(
            Exposure,
            Exposure_y
          ),
        
        by = "Exposure"
      ) %>%
      
      left_join(
        mediator_nodes %>%
          
          dplyr::select(
            Mediator,
            Mediator_y
          ),
        
        by = "Mediator"
      ) %>%
      
      left_join(
        outcome_nodes %>%
          
          dplyr::select(
            Outcome,
            Outcome_y
          ),
        
        by = "Outcome"
      ) %>%
      
      mutate(
        Path_ID = row_number()
      )
    
    
    exposure_mediator_bezier <- edge_data %>%
      
      tidyr::uncount(
        weights = 4,
        .id = "Control_point"
      ) %>%
      
      mutate(
        x = case_when(
          Control_point == 1 ~ 1.08,
          Control_point == 2 ~ 1.38,
          Control_point == 3 ~ 1.63,
          TRUE ~ 1.92
        ),
        
        y = case_when(
          Control_point == 1 ~ Exposure_y,
          Control_point == 2 ~ Exposure_y,
          Control_point == 3 ~ Mediator_y,
          TRUE ~ Mediator_y
        )
      )
    
    
    mediator_outcome_bezier <- edge_data %>%
      
      tidyr::uncount(
        weights = 4,
        .id = "Control_point"
      ) %>%
      
      mutate(
        x = case_when(
          Control_point == 1 ~ 2.08,
          Control_point == 2 ~ 2.38,
          Control_point == 3 ~ 2.68,
          TRUE ~ 2.98
        ),
        
        y = case_when(
          Control_point == 1 ~ Mediator_y,
          Control_point == 2 ~ Mediator_y,
          Control_point == 3 ~ Outcome_y,
          TRUE ~ Outcome_y
        )
      )
    
    
    ggplot() +
      
      geom_vline(
        xintercept = c(
          1,
          2,
          3
        ),
        colour = "#E2E9ED",
        linewidth = 0.42
      ) +
      
      ggforce::geom_bezier(
        data = exposure_mediator_bezier,
        
        aes(
          x = x,
          y = y,
          group = Path_ID,
          linewidth = ACME_outline_width
        ),
        
        inherit.aes = FALSE,
        colour = edge_outline_colour,
        alpha = edge_outline_alpha,
        lineend = "round"
      ) +
      
      ggforce::geom_bezier(
        data = mediator_outcome_bezier,
        
        aes(
          x = x,
          y = y,
          group = Path_ID,
          linewidth = ACME_outline_width
        ),
        
        inherit.aes = FALSE,
        colour = edge_outline_colour,
        alpha = edge_outline_alpha,
        lineend = "round"
      ) +
      
      ggforce::geom_bezier(
        data = exposure_mediator_bezier,
        
        aes(
          x = x,
          y = y,
          group = Path_ID,
          colour = ACME,
          linewidth = ACME_linewidth
        ),
        
        inherit.aes = FALSE,
        alpha = edge_alpha,
        lineend = "round"
      ) +
      
      ggforce::geom_bezier(
        data = mediator_outcome_bezier,
        
        aes(
          x = x,
          y = y,
          group = Path_ID,
          colour = ACME,
          linewidth = ACME_linewidth
        ),
        
        inherit.aes = FALSE,
        alpha = edge_alpha,
        lineend = "round"
      ) +
      
      geom_label(
        data = exposure_nodes,
        
        aes(
          x = 1,
          y = Exposure_y,
          label = Exposure_label
        ),
        
        inherit.aes = FALSE,
        fill = "#EAF1F5",
        colour = "#284354",
        linewidth = 0.42,
        
        label.padding = grid::unit(
          0.17,
          "lines"
        ),
        
        label.r = grid::unit(
          0.08,
          "lines"
        ),
        
        size = node_text_size,
        fontface = "bold"
      ) +
      
      geom_label(
        data = mediator_nodes,
        
        aes(
          x = 2,
          y = Mediator_y,
          label = Mediator_label
        ),
        
        inherit.aes = FALSE,
        fill = "#FFFFFF",
        colour = "#284354",
        linewidth = 0.42,
        
        label.padding = grid::unit(
          0.17,
          "lines"
        ),
        
        label.r = grid::unit(
          0.08,
          "lines"
        ),
        
        size = node_text_size,
        fontface = "bold"
      ) +
      
      geom_label(
        data = outcome_nodes,
        
        aes(
          x = 3,
          y = Outcome_y,
          label = Outcome_label
        ),
        
        inherit.aes = FALSE,
        fill = group_colour,
        colour = "white",
        linewidth = 0,
        
        label.padding = grid::unit(
          0.22,
          "lines"
        ),
        
        label.r = grid::unit(
          0.10,
          "lines"
        ),
        
        size = outcome_text_size,
        fontface = "bold"
      ) +
      
      annotate(
        geom = "text",
        
        x = c(
          1,
          2,
          3
        ),
        
        y = 1.045,
        
        label = c(
          "EXPOSURE\nFatty acid",
          "MEDIATOR\nProtein",
          "OUTCOME\nBody composition"
        ),
        
        size = column_header_size,
        lineheight = 0.86,
        fontface = "bold",
        colour = "#294252"
      ) +
      
      scale_colour_gradient2(
        low = negative_colour,
        mid = mid_colour,
        high = positive_colour,
        midpoint = 0,
        
        limits = c(
          -acme_colour_limit,
          acme_colour_limit
        ),
        
        oob = scales::squish,
        guide = "none"
      ) +
      
      scale_linewidth_identity(
        guide = "none"
      ) +
      
      coord_cartesian(
        xlim = c(
          0.56,
          3.48
        ),
        
        ylim = c(
          0.02,
          1.08
        ),
        
        clip = "off"
      ) +
      
      labs(
        title = group_name,
        x = NULL,
        y = NULL
      ) +
      
      theme_void(
        base_size = base_size
      ) +
      
      theme(
        plot.title = element_text(
          size = panel_title_size,
          face = "bold",
          colour = group_colour,
          hjust = 0,
          
          margin = margin(
            b = 5
          )
        ),
        
        panel.background = element_rect(
          fill = panel_background,
          colour = NA
        ),
        
        panel.border = element_rect(
          fill = NA,
          
          colour = scales::alpha(
            group_colour,
            0.45
          ),
          
          linewidth = 0.75
        ),
        
        plot.background = element_rect(
          fill = "white",
          colour = NA
        ),
        
        plot.margin = margin(
          t = 5,
          r = 6,
          b = 6,
          l = 10
        )
      )
  }
  
  
  plot_list <- setNames(
    lapply(
      available_groups,
      create_group_plot
    ),
    available_groups
  )
  
  n_panels <- length(
    plot_list
  )
  
  panel_direction <- match.arg(
    panel_direction
  )
  
  
  if (is.null(n_columns)) {
    
    if (panel_direction == "horizontal") {
      n_columns <- n_panels
    } else {
      n_columns <- 1L
    }
    
  } else {
    
    n_columns <- as.integer(
      n_columns
    )
    
    if (
      length(n_columns) != 1 ||
      is.na(n_columns) ||
      n_columns < 1
    ) {
      stop(
        "`n_columns`必须是正整数或NULL。"
      )
    }
    
    n_columns <- min(
      n_columns,
      n_panels
    )
  }
  
  
  n_rows <- ceiling(
    n_panels /
      n_columns
  )
  
  
  if (is.null(legend_column_ratio)) {
    
    legend_column_ratio <- if (
      n_columns == 1
    ) {
      0.18
    } else {
      0.08
    }
    
  } else {
    
    legend_column_ratio <- as.numeric(
      legend_column_ratio
    )
    
    if (
      length(legend_column_ratio) != 1 ||
      !is.finite(legend_column_ratio) ||
      legend_column_ratio <= 0
    ) {
      stop(
        "`legend_column_ratio`必须是大于0的单个数或NULL。"
      )
    }
  }
  
  
  body_plot <- patchwork::wrap_plots(
    plotlist = plot_list,
    ncol = n_columns
  )
  
  
  acme_legend_breaks <- pretty(
    c(
      -acme_colour_limit,
      acme_colour_limit
    ),
    n = 5
  )
  
  acme_legend_breaks <- acme_legend_breaks[
    acme_legend_breaks >=
      -acme_colour_limit &
      acme_legend_breaks <=
      acme_colour_limit
  ]
  
  
  if (!any(acme_legend_breaks == 0)) {
    
    acme_legend_breaks <- sort(
      unique(
        c(
          acme_legend_breaks,
          0
        )
      )
    )
  }
  
  
  legend_source <- ggplot(
    tibble(
      x = 1,
      
      y = seq(
        -acme_colour_limit,
        acme_colour_limit,
        length.out = 200
      ),
      
      ACME = seq(
        -acme_colour_limit,
        acme_colour_limit,
        length.out = 200
      )
    ),
    
    aes(
      x = x,
      y = y,
      colour = ACME
    )
  ) +
    
    geom_point() +
    
    scale_colour_gradient2(
      low = negative_colour,
      mid = mid_colour,
      high = positive_colour,
      midpoint = 0,
      
      limits = c(
        -acme_colour_limit,
        acme_colour_limit
      ),
      
      breaks = acme_legend_breaks,
      
      labels = scales::label_number(
        accuracy = NULL,
        trim = TRUE
      ),
      
      oob = scales::squish,
      
      name = "Indirect effect\n(ACME)",
      
      guide = guide_colourbar(
        direction = "vertical",
        title.position = "top",
        title.hjust = 0.5,
        label.position = "right",
        
        barwidth = grid::unit(
          0.38,
          "cm"
        ),
        
        barheight = grid::unit(
          4.2,
          "cm"
        ),
        
        ticks = TRUE,
        frame.colour = "#D3DDE3",
        frame.linewidth = 0.45
      )
    ) +
    
    theme_void(
      base_size = base_size
    ) +
    
    theme(
      legend.position = "right",
      
      legend.title = element_text(
        size = legend_title_size,
        face = "bold",
        colour = "#213846",
        lineheight = 0.92,
        hjust = 0.5,
        
        margin = margin(
          b = 5
        )
      ),
      
      legend.text = element_text(
        size = legend_text_size,
        colour = "#526979"
      ),
      
      legend.margin = margin(
        6,
        8,
        6,
        8
      ),
      
      legend.box.margin = margin(
        0,
        4,
        0,
        4
      )
    )
  
  
  legend_grob <- cowplot::get_legend(
    legend_source
  )
  
  
  legend_plot <- patchwork::wrap_elements(
    full = legend_grob,
    
    # 防止图例标题和刻度被容器裁剪
    clip = FALSE
  )
  
  
  body_container <- patchwork::wrap_elements(
    full = body_plot
  )
  
  
  body_with_legend <- patchwork::wrap_plots(
    plotlist = list(
      body_container,
      legend_plot
    ),
    
    ncol = 2,
    
    widths = c(
      1,
      legend_column_ratio
    )
  )
  
  
  final_plot <- body_with_legend +
    
    patchwork::plot_annotation(
      title = title,
      
      theme = theme(
        plot.title.position = "plot",
        
        plot.title = element_text(
          size = title_size,
          face = "bold",
          colour = "#193244",
          hjust = 0,
          
          margin = margin(
            b = 9
          )
        ),
        
        # 右侧增加少量画布边距
        plot.margin = margin(
          0,
          6,
          0,
          0
        )
      )
    )
  
  
  panel_information <- tibble(
    Outcome_Group = factor(
      available_groups,
      levels = group_order,
      ordered = TRUE
    )
  ) %>%
    
    left_join(
      d %>%
        
        group_by(
          Outcome_Group
        ) %>%
        
        summarise(
          n_significant_associations = n(),
          
          n_exposures = n_distinct(
            Exposure
          ),
          
          n_mediators = n_distinct(
            Mediator
          ),
          
          n_outcomes = n_distinct(
            Outcome
          ),
          
          .groups = "drop"
        ),
      
      by = "Outcome_Group"
    ) %>%
    
    mutate(
      across(
        c(
          n_significant_associations,
          n_exposures,
          n_mediators,
          n_outcomes
        ),
        
        ~ tidyr::replace_na(
          .x,
          0L
        )
      ),
      
      Maximum_nodes = pmax(
        n_exposures,
        n_mediators,
        n_outcomes
      )
    )
  
  
  maximum_nodes <- max(
    panel_information$Maximum_nodes,
    na.rm = TRUE
  )
  
  panel_height <- max(
    6.8,
    3.5 + 0.30 * maximum_nodes
  )
  
  
  # 竖排图给legend额外保留2英寸
  legend_width_inches <- if (
    n_columns == 1
  ) {
    2.0
  } else {
    1.7
  }
  
  
  recommended_width <- max(
    10.5,
    
    6.8 * n_columns +
      legend_width_inches
  )
  
  
  recommended_height <-
    panel_height *
    n_rows +
    0.65
  
  
  return(
    list(
      plot = final_plot,
      
      individual_plots =
        plot_list,
      
      data =
        d,
      
      all_significant_data =
        d_all,
      
      mediator_eligibility =
        mediator_eligibility,
      
      available_groups =
        available_groups,
      
      panel_direction =
        panel_direction,
      
      panel_information =
        panel_information,
      
      recommended_width =
        recommended_width,
      
      recommended_height =
        recommended_height,
      
      acme_abs_limits_used =
        acme_abs_limits_used,
      
      acme_colour_limit =
        acme_colour_limit,
      
      edge_alpha =
        edge_alpha,
      
      edge_width_range =
        edge_width_range,
      
      edge_outline_colour =
        edge_outline_colour,
      
      edge_outline_alpha =
        edge_outline_alpha,
      
      edge_outline_extra =
        edge_outline_extra,
      
      legend_column_ratio =
        legend_column_ratio,
      
      significance_column =
        sig_col
    )
  )
}


# 运行函数

acme_group_network <- plot_acme_dynamic_group_network(
  data = med_plot_final,
  
  fdr_cutoff = 0.05,
  min_significant_associations = 2,
  max_mediators_per_group = NULL,
  
  panel_direction = "vertical",
  n_columns = NULL,
  
  negative_colour = "#4E7F95",
  mid_colour = "#F7F8FA",
  positive_colour = "#D88773",
  
  edge_alpha = 0.90,
  
  edge_width_range = c(
    0.48,
    1.35
  ),
  
  edge_outline_colour = "#91A2AD",
  edge_outline_alpha = 0.34,
  edge_outline_extra = 0.36,
  
  acme_abs_limits = NULL,
  
  base_size = 12,
  node_text_size = 3.35,
  outcome_text_size = 3.25,
  column_header_size = 3.35,
  panel_title_size = 15,
  
  legend_title_size = 12,
  legend_text_size = 11,
  
  # 横排时使用较窄图例列
  legend_column_ratio = 0.10,
  
  title = NULL
)

# 查看最终呈现的类别
acme_group_network$available_groups


# 查看入选蛋白质及显著关联数量
acme_group_network$mediator_eligibility %>%
  
  arrange(
    Outcome_Group,
    desc(n_significant_associations),
    desc(n_outcomes),
    Mediator
  )


# 导出PNG

ggsave(
  filename = "GNHS_ACME_three_domain_network_visible2.png",
  
  plot = acme_group_network$plot,
  
  width =
    acme_group_network$recommended_width,
  
  height =
    acme_group_network$recommended_height,
  
  units = "in",
  dpi = 600,
  bg = "white",
  limitsize = FALSE
)
####中介效应可视化3####
required_packages <- c(
  "dplyr",
  "tidyr",
  "ggplot2",
  "stringr",
  "scales"
)

missing_packages <- required_packages[
  !vapply(
    required_packages,
    requireNamespace,
    logical(1),
    quietly = TRUE
  )
]

if (length(missing_packages) > 0) {
  install.packages(missing_packages)
}

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(stringr)
  library(scales)
})


plot_mediation_ring_bubble <- function(
    data,
    
    fdr_cutoff = 0.05,
    significance_column = "ACME_FDR",
    prop_column = "Prop_mediated",
    prop_unit = c("proportion", "percent"),
    
    min_prop_mediated = 0,
    max_prop_mediated = NULL,
    min_abs_acme = 0,
    
    top_n_proteins = 3,
    top_scope = c("overall", "per_group"),
    
    negative_colour = "#397DA8",
    mid_colour = "#E5E9ED",
    positive_colour = "#C65C4C",
    mixed_colour = "#9279A8",
    zero_colour = "#A5ABB3",
    
    exposure_colour = "#7898AA",
    mediator_colour = "#333B42",
    fat_colour = "#A99BC5",
    bone_muscle_colour = "#DFC18A",
    ratio_colour = "#83BDB4",
    
    ring_weight = c("count", "equal"),
    mixed_direction = c("split", "mixed"),
    
    ring_alpha = 0.68,
    ring_border_colour = NA,
    ring_border_width = 0.08,
    ring_curve_pull = 0.20,
    ring_curve_points = 80,
    
    ring_radius = 1,
    ring_band_width = 0.045,
    ring_start_angle = 95,
    ring_node_gap = 1.40,
    ring_group_gap = 10,
    ring_node_padding = 2,
    
    ring_label_radius = 1.065,
    ring_label_margin = 0.65,
    ring_label_size = 3.4,
    ring_label_wrap = 22,
    ring_label_fontface = "plain",
    
    show_ring_weight_note = FALSE,
    
    acme_limit = NULL,
    prop_limit = NULL,
    
    bubble_max_size = 6.5,
    bubble_alpha = 1,
    bubble_border_colour = "#8799A5",
    bubble_border_width = 0.20,
    
    matrix_mediator_col_width = 1.65,
    matrix_exposure_col_width = 1.85,
    matrix_outcome_col_width = 1.65,
    
    matrix_mediator_text_size = 3.8,
    matrix_exposure_text_size = 3.5,
    matrix_outcome_text_size = 3.4,
    matrix_header_text_size = 3.7,
    
    matrix_mediator_wrap = 16,
    matrix_exposure_wrap = 20,
    matrix_outcome_wrap = 18,
    
    matrix_row_height_in = 0.34,
    matrix_header_height = 1.65,
    matrix_module_gap = 0,
    
    matrix_header_fill = "#E8EDF1",
    matrix_mediator_fill = "#EFF3F6",
    matrix_alternate_fill = "#F3F6F8",
    matrix_grid_colour = "#DCE4E9",
    matrix_separator_colour = "white",#"#B0C0CA",
    
    outcome_header_alpha = 0.23,
    colour_outcome_headers = TRUE,
    
    show_matrix_grid = TRUE,
    show_mediator_count = FALSE,
    show_all_exposures_per_protein = FALSE,
    
    show_acme_values = FALSE,
    acme_digits = 3,
    acme_text_size = 2.5,
    
    ring_title = NULL,
    matrix_title = NULL,
    
    title_size = 17,
    base_size = 12,
    legend_title_size = 11,
    legend_text_size = 10,
    
    colourbar_width = 4.5,
    colourbar_height = 0.35,
    
    ring_size = 9.5,
    matrix_min_width = 10,
    
    exposure_order = NULL,
    outcome_order = NULL,
    group_outcome_order = NULL
) {
  
  prop_unit <- match.arg(prop_unit)
  top_scope <- match.arg(top_scope)
  ring_weight <- match.arg(ring_weight)
  mixed_direction <- match.arg(mixed_direction)
  
  data <- tibble::as_tibble(data) %>%
    ungroup()
  
  group_order <- c(
    "Fat",
    "Bone & skeletal muscle",
    "Ratios"
  )
  
  required_cols <- c(
    "Exposure",
    "Mediator",
    "Outcome",
    "ACME",
    "a_beta",
    "b_beta",
    significance_column,
    prop_column
  )
  
  missing_cols <- setdiff(
    required_cols,
    names(data)
  )
  
  if (length(missing_cols) > 0L) {
    stop(
      "数据中缺少以下变量：",
      paste(missing_cols, collapse = ", ")
    )
  }
  
  check_scalar <- function(
    x,
    name,
    lower = 0,
    upper = Inf,
    strict_lower = FALSE
  ) {
    
    if (
      length(x) != 1L ||
      !is.numeric(x) ||
      !is.finite(x)
    ) {
      stop(name, "必须为单个有限数值。")
    }
    
    lower_bad <- if (strict_lower) {
      x <= lower
    } else {
      x < lower
    }
    
    if (lower_bad || x > upper) {
      stop(name, "的取值范围不正确。")
    }
    
    invisible(x)
  }
  
  check_scalar(
    fdr_cutoff,
    "fdr_cutoff",
    0,
    1,
    TRUE
  )
  
  if (fdr_cutoff >= 1) {
    stop("fdr_cutoff必须小于1。")
  }
  
  check_scalar(
    min_prop_mediated,
    "min_prop_mediated"
  )
  
  check_scalar(
    min_abs_acme,
    "min_abs_acme"
  )
  
  check_scalar(
    top_n_proteins,
    "top_n_proteins",
    1
  )
  
  if (top_n_proteins != floor(top_n_proteins)) {
    stop("top_n_proteins必须为正整数。")
  }
  
  check_scalar(
    ring_alpha,
    "ring_alpha",
    0,
    1,
    TRUE
  )
  
  check_scalar(
    bubble_alpha,
    "bubble_alpha",
    0,
    1,
    TRUE
  )
  
  check_scalar(
    ring_curve_pull,
    "ring_curve_pull",
    0,
    0.99
  )
  
  check_scalar(
    ring_curve_points,
    "ring_curve_points",
    4
  )
  
  if (ring_curve_points != floor(ring_curve_points)) {
    stop("ring_curve_points必须为整数。")
  }
  
  check_scalar(
    matrix_module_gap,
    "matrix_module_gap"
  )
  
  check_scalar(
    outcome_header_alpha,
    "outcome_header_alpha",
    0,
    1
  )
  
  if (
    ring_band_width <= 0 ||
    ring_band_width >= ring_radius
  ) {
    stop("ring_band_width设置不正确。")
  }
  
  if (ring_label_radius <= ring_radius) {
    stop("ring_label_radius必须大于ring_radius。")
  }
  
  if (!is.null(max_prop_mediated)) {
    check_scalar(
      max_prop_mediated,
      "max_prop_mediated",
      min_prop_mediated,
      Inf,
      TRUE
    )
  }
  
  if (!is.null(acme_limit)) {
    check_scalar(
      acme_limit,
      "acme_limit",
      0,
      Inf,
      TRUE
    )
  }
  
  if (!is.null(prop_limit)) {
    check_scalar(
      prop_limit,
      "prop_limit",
      0,
      Inf,
      TRUE
    )
  }
  
  positive_parameters <- c(
    ring_radius,
    ring_band_width,
    ring_label_margin,
    ring_size,
    bubble_max_size,
    matrix_mediator_col_width,
    matrix_exposure_col_width,
    matrix_outcome_col_width,
    matrix_row_height_in,
    matrix_header_height,
    matrix_min_width
  )
  
  if (
    any(!is.finite(positive_parameters)) ||
    any(positive_parameters <= 0)
  ) {
    stop("绘图尺寸参数必须为正数。")
  }
  
  if (
    any(!is.finite(c(
      ring_node_gap,
      ring_group_gap,
      ring_node_padding
    ))) ||
    any(c(
      ring_node_gap,
      ring_group_gap,
      ring_node_padding
    ) < 0)
  ) {
    stop("环图节点间距必须为非负数。")
  }
  
  
  to_numeric <- function(x) {
    suppressWarnings(
      as.numeric(as.character(x))
    )
  }
  
  normalize_label <- function(x) {
    x %>%
      as.character() %>%
      str_squish() %>%
      str_replace_all("[−–—]", "-")
  }
  
  ordered_values <- function(
    values,
    preferred_order
  ) {
    
    values <- unique(as.character(values))
    
    c(
      intersect(preferred_order, values),
      sort(setdiff(values, preferred_order))
    )
  }
  
  deg2rad <- function(x) {
    x * pi / 180
  }
  
  
  if (is.null(group_outcome_order)) {
    
    group_outcome_order <- list(
      
      "Fat" = c(
        "Whole Body Fat %",
        "Trunk Fat %",
        "Android Fat %",
        "Gynoid Fat %",
        "A/G Ratio",
        "Android-to-Gynoid Fat Ratio",
        "Fat Mass Index",
        "FMI"
      ),
      
      "Bone & skeletal muscle" = c(
        "Whole Body BMD",
        "Whole Body Less Head BMD",
        "Spine BMD",
        "Lumbar Spine BMD",
        "Pelvis BMD",
        "Total Hip BMD",
        "Femoral Neck BMD",
        "Hip Neck BMD",
        "ASM",
        "ASMI",
        "Appendicular Skeletal Muscle Mass",
        "Appendicular Skeletal Muscle Mass Index",
        "Whole Body Lean Index",
        "Whole Body Lean Mass Index",
        "Whole Body FFM Index",
        "Whole Body Fat-Free Mass Index",
        "Lean Mass Index",
        "Fat-Free Mass Index"
      ),
      
      "Ratios" = c(
        "BMC/FM Ratio",
        "ASM/FM Ratio",
        "FFM/FM Ratio",
        "Fat-Free-to-Fat Mass Ratio"
      )
    )
  }
  
  if (
    !is.list(group_outcome_order) ||
    anyDuplicated(names(group_outcome_order)) > 0L ||
    !setequal(names(group_outcome_order), group_order)
  ) {
    stop(
      "group_outcome_order必须包含三个体成分大类。"
    )
  }
  
  group_outcome_order <- lapply(
    group_outcome_order,
    function(x) {
      unique(normalize_label(x))
    }
  )
  
  if (
    anyDuplicated(
      unlist(
        group_outcome_order,
        use.names = FALSE
      )
    ) > 0L
  ) {
    stop("同一个结局不能同时归入多个大类。")
  }
  
  outcome_group_map <- bind_rows(
    lapply(
      group_order,
      function(g) {
        tibble(
          Outcome = group_outcome_order[[g]],
          Outcome_Group = rep(
            g,
            length(group_outcome_order[[g]])
          )
        )
      }
    )
  )
  
  
  if (is.null(exposure_order)) {
    
    exposure_order <- c(
      "C14:0",
      "C15:0",
      "C16:0",
      "C17:0",
      "C18:0",
      "C20:0",
      "C22:0",
      "C24:0",
      
      "C16:1 n-7",
      "C18:1 n-7",
      "C18:1 n-9",
      "C20:1 n-9",
      "C24:1 n-9",
      
      "C18:3 n-3",
      "C20:3 n-3",
      "C20:5 n-3",
      "C22:5 n-3",
      "C22:6 n-3",
      
      "C18:2 n-6",
      "C18:3 n-6",
      "C20:2 n-6",
      "C20:3 n-6",
      "C20:4 n-6",
      "C22:2 n-6",
      "C22:4 n-6",
      "C22:5 n-6",
      
      "C20:3 n-9",
      
      "SFA",
      "MUFA",
      "PUFA",
      "n3PUFA",
      "n6PUFA",
      
      "n6PUFA/n3PUFA",
      "PUFA/MUFA",
      "LA/ALA",
      "AA/(EPA+DHA)"
    )
  }
  
  exposure_order <- unique(
    normalize_label(exposure_order)
  )
  
  if (is.null(outcome_order)) {
    
    outcome_order <- unlist(
      group_outcome_order[group_order],
      use.names = FALSE
    )
    
  } else {
    
    outcome_order <- unique(
      normalize_label(outcome_order)
    )
  }
  
  
  group_colours <- c(
    "Fat" = fat_colour,
    "Bone & skeletal muscle" = bone_muscle_colour,
    "Ratios" = ratio_colour
  )
  
  node_colours <- c(
    "Fatty acids" = exposure_colour,
    "Mediating proteins" = mediator_colour,
    group_colours
  )
  
  direction_colours <- c(
    "Positive" = positive_colour,
    "Negative" = negative_colour,
    "Mixed" = mixed_colour,
    "Zero" = zero_colour
  )
  
  direction_labels <- c(
    "Positive" = "Positive beta",
    "Negative" = "Negative beta",
    "Mixed" = "Mixed beta",
    "Zero" = "Zero beta"
  )
  
  
  # 数据整理
  
  d_input <- data %>%
    transmute(
      
      Exposure = normalize_label(Exposure),
      
      Mediator = str_remove(
        normalize_label(Mediator),
        "_fill_log2(_z)?$"
      ),
      
      Outcome = normalize_label(Outcome),
      
      ACME = to_numeric(ACME),
      
      a_beta = to_numeric(a_beta),
      
      b_beta = to_numeric(b_beta),
      
      P_sig = to_numeric(
        .data[[significance_column]]
      ),
      
      Prop_mediated = to_numeric(
        .data[[prop_column]]
      )
    )
  
  if (prop_unit == "percent") {
    
    d_input <- d_input %>%
      mutate(
        Prop_mediated = Prop_mediated / 100
      )
  }
  
  if (
    significance_column %in%
    c("P_value", "ACME_P")
  ) {
    warning("当前使用原始P值，而不是FDR。")
  }
  
  
  # 筛选显著中介路径
  
  d_significant <- d_input %>%
    filter(
      !is.na(Exposure),
      Exposure != "",
      !is.na(Mediator),
      Mediator != "",
      !is.na(Outcome),
      Outcome != "",
      is.finite(ACME),
      is.finite(P_sig),
      P_sig >= 0,
      P_sig < fdr_cutoff
    )
  
  d_all <- d_significant %>%
    filter(
      is.finite(Prop_mediated),
      Prop_mediated > min_prop_mediated,
      abs(ACME) >= min_abs_acme
    )
  
  if (!is.null(max_prop_mediated)) {
    
    d_all <- d_all %>%
      filter(
        Prop_mediated <= max_prop_mediated
      )
  }
  
  if (any(d_all$Prop_mediated > 1)) {
    
    warning(
      "存在中介比例大于100%的记录，",
      "请检查prop_unit或原始中介分析结果。"
    )
  }
  
  d_all <- d_all %>%
    distinct() %>%
    left_join(
      outcome_group_map,
      by = "Outcome"
    ) %>%
    mutate(
      ACME_abs = abs(ACME)
    )
  
  unclassified_outcomes <- d_all %>%
    filter(
      is.na(Outcome_Group)
    ) %>%
    distinct(Outcome)
  
  if (nrow(unclassified_outcomes) > 0L) {
    
    warning(
      "以下结局未分类，将不纳入绘图：",
      paste(
        unclassified_outcomes$Outcome,
        collapse = ", "
      )
    )
  }
  
  d_all <- d_all %>%
    filter(
      !is.na(Outcome_Group)
    )
  
  if (nrow(d_all) == 0L) {
    stop("当前筛选条件下没有可绘制的中介路径。")
  }
  
  duplicate_paths <- d_all %>%
    count(
      Exposure,
      Mediator,
      Outcome,
      name = "n_records"
    ) %>%
    filter(
      n_records > 1L
    )
  
  if (nrow(duplicate_paths) > 0L) {
    
    print(
      duplicate_paths,
      n = Inf
    )
    
    stop(
      "同一Exposure-Mediator-Outcome组合存在不同结果，",
      "请先区分不同模型、性别或队列。"
    )
  }
  
  
  # 根据Pathways数量筛选蛋白质
  
  ranking_columns <- if (
    top_scope == "overall"
  ) {
    "Mediator"
  } else {
    c("Outcome_Group", "Mediator")
  }
  
  mediator_summary <- d_all %>%
    group_by(
      across(all_of(ranking_columns))
    ) %>%
    summarise(
      
      n_pathways = n(),
      
      n_exposures = n_distinct(Exposure),
      
      n_outcomes = n_distinct(Outcome),
      
      mean_abs_acme = mean(ACME_abs),
      
      median_abs_acme = median(ACME_abs),
      
      max_abs_acme = max(ACME_abs),
      
      mean_prop = mean(Prop_mediated),
      
      median_prop = median(Prop_mediated),
      
      max_prop = max(Prop_mediated),
      
      min_fdr = min(P_sig),
      
      .groups = "drop"
    )
  
  if (top_scope == "overall") {
    
    mediator_summary <- mediator_summary %>%
      arrange(
        desc(n_pathways),
        desc(n_exposures),
        desc(n_outcomes),
        desc(median_abs_acme),
        min_fdr,
        Mediator
      ) %>%
      mutate(
        Protein_rank = row_number()
      )
    
  } else {
    
    mediator_summary <- mediator_summary %>%
      arrange(
        match(Outcome_Group, group_order),
        desc(n_pathways),
        desc(n_exposures),
        desc(n_outcomes),
        desc(median_abs_acme),
        min_fdr,
        Mediator
      ) %>%
      group_by(Outcome_Group) %>%
      mutate(
        Protein_rank = row_number()
      ) %>%
      ungroup()
  }
  
  mediator_summary <- mediator_summary %>%
    mutate(
      Selected = Protein_rank <= top_n_proteins
    )
  
  selected_mediators <- mediator_summary %>%
    filter(Selected)
  
  d <- d_all %>%
    inner_join(
      selected_mediators %>%
        dplyr::select(
          all_of(ranking_columns),
          Protein_rank
        ),
      by = ranking_columns
    ) %>%
    arrange(
      Protein_rank,
      Mediator,
      match(Exposure, exposure_order),
      match(Outcome, outcome_order)
    ) %>%
    mutate(
      
      Path_ID = row_number(),
      
      Pathway = paste(
        Exposure,
        Mediator,
        Outcome,
        sep = " -> "
      ),
      
      a_direction = case_when(
        a_beta > 0 ~ "Positive",
        a_beta < 0 ~ "Negative",
        a_beta == 0 ~ "Zero",
        TRUE ~ NA_character_
      ),
      
      b_direction = case_when(
        b_beta > 0 ~ "Positive",
        b_beta < 0 ~ "Negative",
        b_beta == 0 ~ "Zero",
        TRUE ~ NA_character_
      )
    )
  
  if (nrow(d) == 0L) {
    stop("没有入选蛋白质对应的中介路径。")
  }
  
  if (
    any(!is.finite(d$a_beta)) ||
    any(!is.finite(d$b_beta))
  ) {
    
    print(
      d %>%
        filter(
          !is.finite(a_beta) |
            !is.finite(b_beta)
        ) %>%
        dplyr::select(
          Exposure,
          Mediator,
          Outcome,
          a_beta,
          b_beta
        ),
      n = Inf
    )
    
    stop("入选路径中存在无效的a_beta或b_beta。")
  }
  
  
  selected_protein_summary <- d %>%
    group_by(Mediator) %>%
    summarise(
      
      n_pathways = n(),
      
      n_exposures = n_distinct(Exposure),
      
      n_outcomes = n_distinct(Outcome),
      
      mean_abs_acme = mean(ACME_abs),
      
      median_abs_acme = median(ACME_abs),
      
      median_prop = median(Prop_mediated),
      
      min_fdr = min(P_sig),
      
      .groups = "drop"
    ) %>%
    arrange(
      desc(n_pathways),
      desc(n_exposures),
      desc(n_outcomes),
      desc(median_abs_acme),
      min_fdr,
      Mediator
    ) %>%
    mutate(
      Display_rank = row_number()
    )
  
  current_mediators <- selected_protein_summary$Mediator
  
  current_exposures <- ordered_values(
    d$Exposure,
    exposure_order
  )
  
  current_outcomes <- ordered_values(
    d$Outcome,
    outcome_order
  )
  
  
  # 构建真实a路径与b路径
  
  association_input <- bind_rows(
    
    d %>%
      transmute(
        Path_ID,
        Pathway,
        Outcome_Group,
        Segment = "a",
        From = Exposure,
        To = Mediator,
        From_key = paste0("E::", Exposure),
        To_key = paste0("M::", Mediator),
        Beta = a_beta,
        Direction_original = a_direction
      ),
    
    d %>%
      transmute(
        Path_ID,
        Pathway,
        Outcome_Group,
        Segment = "b",
        From = Mediator,
        To = Outcome,
        From_key = paste0("M::", Mediator),
        To_key = paste0("O::", Outcome),
        Beta = b_beta,
        Direction_original = b_direction
      )
  )
  
  association_input <- association_input %>%
    mutate(
      Direction_group = if (
        mixed_direction == "split"
      ) {
        Direction_original
      } else {
        "All"
      }
    )
  
  ring_edges <- association_input %>%
    group_by(
      Segment,
      From,
      To,
      From_key,
      To_key,
      Direction_group
    ) %>%
    summarise(
      
      n_pathways = n_distinct(Path_ID),
      
      n_positive = sum(Beta > 0),
      
      n_negative = sum(Beta < 0),
      
      n_zero = sum(Beta == 0),
      
      mean_beta = mean(Beta),
      
      median_beta = median(Beta),
      
      min_beta = min(Beta),
      
      max_beta = max(Beta),
      
      mean_abs_beta = mean(abs(Beta)),
      
      Path_IDs = paste(
        unique(Path_ID),
        collapse = "; "
      ),
      
      Included_pathways = paste(
        unique(Pathway),
        collapse = "; "
      ),
      
      Included_outcome_groups = paste(
        unique(Outcome_Group),
        collapse = "; "
      ),
      
      .groups = "drop"
    ) %>%
    mutate(
      
      Direction = case_when(
        n_positive == n_pathways ~ "Positive",
        n_negative == n_pathways ~ "Negative",
        n_zero == n_pathways ~ "Zero",
        TRUE ~ "Mixed"
      ),
      
      Weight = if (ring_weight == "count") {
        as.numeric(n_pathways)
      } else {
        1
      },
      
      Edge_ID = row_number()
    )
  
  if (
    sum(
      ring_edges$n_pathways[
        ring_edges$Segment == "a"
      ]
    ) != nrow(d) ||
    sum(
      ring_edges$n_pathways[
        ring_edges$Segment == "b"
      ]
    ) != nrow(d)
  ) {
    stop("环图聚合前后的路径数量校验失败。")
  }
  
  
  # 构建环图节点
  
  exposure_nodes <- tibble(
    Node = current_exposures,
    Key = paste0("E::", current_exposures),
    Node_type = "Exposure",
    Node_group = "Fatty acids"
  )
  
  mediator_nodes <- tibble(
    Node = current_mediators,
    Key = paste0("M::", current_mediators),
    Node_type = "Mediator",
    Node_group = "Mediating proteins"
  )
  
  outcome_nodes <- tibble(
    Node = current_outcomes,
    Key = paste0("O::", current_outcomes),
    Node_type = "Outcome"
  ) %>%
    left_join(
      outcome_group_map %>%
        rename(
          Node = Outcome,
          Node_group = Outcome_Group
        ),
      by = "Node"
    ) %>%
    arrange(
      match(Node_group, group_order),
      match(Node, current_outcomes)
    )
  
  ring_nodes <- bind_rows(
    exposure_nodes,
    mediator_nodes,
    outcome_nodes
  )
  
  node_weights <- bind_rows(
    
    ring_edges %>%
      transmute(
        Key = From_key,
        Weight
      ),
    
    ring_edges %>%
      transmute(
        Key = To_key,
        Weight
      )
    
  ) %>%
    group_by(Key) %>%
    summarise(
      Total_weight = sum(Weight),
      .groups = "drop"
    )
  
  ring_nodes <- ring_nodes %>%
    left_join(
      node_weights,
      by = "Key"
    ) %>%
    mutate(
      
      Node_rank = row_number(),
      
      Gap_after = if_else(
        Node_type != lead(
          Node_type,
          default = first(Node_type)
        ),
        ring_group_gap,
        ring_node_gap
      )
    )
  
  if (
    any(!is.finite(ring_nodes$Total_weight)) ||
    any(ring_nodes$Total_weight <= 0)
  ) {
    stop("圆周节点权重计算失败。")
  }
  
  available_angle <- 360 -
    sum(ring_nodes$Gap_after) -
    nrow(ring_nodes) * ring_node_padding
  
  if (available_angle <= 0) {
    stop(
      "圆周节点过多或间距过大，",
      "请减小ring_node_gap、ring_group_gap或ring_node_padding。"
    )
  }
  
  angle_per_weight <- available_angle /
    sum(ring_nodes$Total_weight)
  
  ring_nodes <- ring_nodes %>%
    mutate(
      
      Link_span = Total_weight *
        angle_per_weight,
      
      Node_span = Link_span +
        ring_node_padding,
      
      Angle_start = ring_start_angle +
        cumsum(Node_span + Gap_after) -
        Node_span -
        Gap_after,
      
      Angle_end = Angle_start +
        Node_span,
      
      Link_start = Angle_start +
        ring_node_padding / 2,
      
      Angle_mid = (
        Angle_start + Angle_end
      ) / 2,
      
      Angle_rad = deg2rad(Angle_mid),
      
      Label_x = ring_label_radius *
        cos(Angle_rad),
      
      Label_y = ring_label_radius *
        sin(Angle_rad),
      
      Left_side = cos(Angle_rad) < 0,
      
      Label_angle = if_else(
        Left_side,
        Angle_mid + 180,
        Angle_mid
      ),
      
      Label_angle = (
        Label_angle + 180
      ) %% 360 - 180,
      
      Label_hjust = if_else(
        Left_side,
        1,
        0
      ),
      
      Node_label = str_wrap(
        Node,
        width = ring_label_wrap
      )
    )
  
  
  # 分配环图弦带端口
  
  endpoint_data <- bind_rows(
    
    ring_edges %>%
      transmute(
        Edge_ID,
        Key = From_key,
        Partner_key = To_key,
        Weight,
        Endpoint = "From"
      ),
    
    ring_edges %>%
      transmute(
        Edge_ID,
        Key = To_key,
        Partner_key = From_key,
        Weight,
        Endpoint = "To"
      )
  )
  
  endpoint_data <- endpoint_data %>%
    left_join(
      ring_nodes %>%
        dplyr::select(
          Key,
          Node_rank,
          Link_start
        ),
      by = "Key"
    ) %>%
    mutate(
      
      Partner_rank = match(
        Partner_key,
        ring_nodes$Key
      ),
      
      Partner_position = (
        Partner_rank -
          Node_rank +
          nrow(ring_nodes)
      ) %% nrow(ring_nodes),
      
      Port_span = Weight *
        angle_per_weight
    ) %>%
    arrange(
      Node_rank,
      desc(Partner_position),
      Edge_ID
    ) %>%
    group_by(Key) %>%
    mutate(
      
      Port_end = Link_start +
        cumsum(Port_span),
      
      Port_start = Port_end -
        Port_span
    ) %>%
    ungroup()
  
  ring_edge_coordinates <- ring_edges %>%
    left_join(
      endpoint_data %>%
        filter(Endpoint == "From") %>%
        transmute(
          Edge_ID,
          From_start = Port_start,
          From_end = Port_end
        ),
      by = "Edge_ID"
    ) %>%
    left_join(
      endpoint_data %>%
        filter(Endpoint == "To") %>%
        transmute(
          Edge_ID,
          To_start = Port_start,
          To_end = Port_end
        ),
      by = "Edge_ID"
    )
  
  if (
    any(!is.finite(c(
      ring_edge_coordinates$From_start,
      ring_edge_coordinates$From_end,
      ring_edge_coordinates$To_start,
      ring_edge_coordinates$To_end
    )))
  ) {
    stop("弦带端口坐标计算失败。")
  }
  
  if (
    any(
      abs(
        (
          ring_edge_coordinates$From_end -
          ring_edge_coordinates$From_start
        ) -
        (
          ring_edge_coordinates$To_end -
          ring_edge_coordinates$To_start
        )
      ) > 1e-8
    )
  ) {
    stop("弦带两端宽度校验失败。")
  }
  
  
  # 构建环图弦带
  
  inner_radius <- ring_radius -
    ring_band_width
  
  make_arc <- function(
    from_angle,
    to_angle,
    radius,
    n = 35
  ) {
    
    theta <- deg2rad(
      seq(
        from_angle,
        to_angle,
        length.out = n
      )
    )
    
    tibble(
      x = radius * cos(theta),
      y = radius * sin(theta)
    )
  }
  
  make_bezier <- function(
    from_angle,
    to_angle
  ) {
    
    a1 <- deg2rad(from_angle)
    a2 <- deg2rad(to_angle)
    
    p0 <- inner_radius *
      c(cos(a1), sin(a1))
    
    p3 <- inner_radius *
      c(cos(a2), sin(a2))
    
    p1 <- p0 * ring_curve_pull
    p2 <- p3 * ring_curve_pull
    
    tt <- seq(
      0,
      1,
      length.out = ring_curve_points
    )
    
    tibble(
      
      x = (1 - tt)^3 * p0[1] +
        3 * (1 - tt)^2 * tt * p1[1] +
        3 * (1 - tt) * tt^2 * p2[1] +
        tt^3 * p3[1],
      
      y = (1 - tt)^3 * p0[2] +
        3 * (1 - tt)^2 * tt * p1[2] +
        3 * (1 - tt) * tt^2 * p2[2] +
        tt^3 * p3[2]
    )
  }
  
  make_ribbon <- function(rr) {
    
    bind_rows(
      
      make_arc(
        rr$From_start,
        rr$From_end,
        inner_radius
      ),
      
      make_bezier(
        rr$From_end,
        rr$To_start
      ),
      
      make_arc(
        rr$To_start,
        rr$To_end,
        inner_radius
      ),
      
      make_bezier(
        rr$To_end,
        rr$From_start
      )
      
    ) %>%
      mutate(
        Edge_ID = rr$Edge_ID,
        Direction = rr$Direction,
        Weight = rr$Weight
      )
  }
  
  ribbon_order <- ring_edge_coordinates %>%
    arrange(
      desc(Weight),
      Edge_ID
    )
  
  ring_ribbons <- bind_rows(
    lapply(
      seq_len(nrow(ribbon_order)),
      function(i) {
        make_ribbon(
          ribbon_order[i, ]
        )
      }
    )
  ) %>%
    mutate(
      Ribbon_ID = factor(
        Edge_ID,
        levels = ribbon_order$Edge_ID
      )
    )
  
  ring_arc_data <- bind_rows(
    lapply(
      seq_len(nrow(ring_nodes)),
      function(i) {
        
        nn <- ring_nodes[i, ]
        
        bind_rows(
          
          make_arc(
            nn$Angle_start,
            nn$Angle_end,
            ring_radius,
            n = 60
          ),
          
          make_arc(
            nn$Angle_end,
            nn$Angle_start,
            inner_radius,
            n = 60
          )
          
        ) %>%
          mutate(
            Key = nn$Key,
            Node = nn$Node,
            Node_group = nn$Node_group
          )
      }
    )
  )
  
  direction_breaks <- names(direction_colours)[
    names(direction_colours) %in%
      ring_edges$Direction
  ]
  
  node_breaks <- names(node_colours)[
    names(node_colours) %in%
      ring_nodes$Node_group
  ]
  
  
  # 绘制独立关联环图
  
  ring_plot <- ggplot() +
    
    geom_polygon(
      data = ring_ribbons,
      aes(
        x = x,
        y = y,
        group = Ribbon_ID,
        fill = Direction
      ),
      alpha = ring_alpha,
      colour = ring_border_colour,
      linewidth = ring_border_width,
      show.legend = TRUE
    )
  
  for (ng in node_breaks) {
    
    current_arc <- ring_arc_data %>%
      filter(
        Node_group == ng
      )
    
    ring_plot <- ring_plot +
      
      geom_polygon(
        data = current_arc,
        aes(
          x = x,
          y = y,
          group = Key
        ),
        fill = unname(node_colours[ng]),
        colour = NA,
        show.legend = FALSE
      )
  }
  
  ring_plot <- ring_plot +
    
    geom_text(
      data = ring_nodes,
      aes(
        x = Label_x,
        y = Label_y,
        label = Node_label,
        angle = Label_angle,
        hjust = Label_hjust,
        colour = Node_group
      ),
      size = ring_label_size,
      fontface = ring_label_fontface,
      vjust = 0.5,
      lineheight = 0.95,
      show.legend = FALSE
    ) +
    
    geom_point(
      data = ring_nodes,
      aes(
        x = 0,
        y = 0,
        colour = Node_group
      ),
      alpha = 0,
      show.legend = TRUE
    ) +
    
    scale_fill_manual(
      values = direction_colours,
      limits = direction_breaks,
      breaks = direction_breaks,
      labels = unname(
        direction_labels[direction_breaks]
      ),
      drop = FALSE,
      name = "Association direction"
    ) +
    
    scale_colour_manual(
      values = node_colours,
      limits = node_breaks,
      breaks = node_breaks,
      drop = FALSE,
      name = "Node type"
    ) +
    
    guides(
      
      fill = guide_legend(
        order = 1,
        nrow = 1,
        override.aes = list(
          alpha = 1
        )
      ),
      
      colour = guide_legend(
        order = 2,
        nrow = 2,
        byrow = TRUE,
        override.aes = list(
          alpha = 1,
          shape = 15,
          size = 3.8
        )
      )
    )
  
  ring_plot_limit <- max(
    ring_radius + ring_label_margin,
    ring_label_radius + 0.20
  )
  
  ring_subtitle <- if (
    show_ring_weight_note
  ) {
    
    if (ring_weight == "count") {
      "Ribbon width: number of represented mediation pathways"
    } else {
      "Equal-width ribbons for distinct associations"
    }
    
  } else {
    NULL
  }
  
  ring_plot <- ring_plot +
    
    coord_fixed(
      ratio = 1,
      xlim = c(
        -ring_plot_limit,
        ring_plot_limit
      ),
      ylim = c(
        -ring_plot_limit,
        ring_plot_limit
      ),
      expand = FALSE,
      clip = "off"
    ) +
    
    labs(
      title = ring_title,
      subtitle = ring_subtitle
    ) +
    
    theme_void(
      base_size = base_size
    ) +
    
    theme(
      
      plot.title = element_text(
        size = title_size,
        face = "bold",
        hjust = 0.5,
        colour = "#294252",
        margin = margin(b = 5)
      ),
      
      plot.subtitle = element_text(
        size = 10,
        hjust = 0.5,
        colour = "#667784",
        margin = margin(b = 3)
      ),
      
      plot.background = element_rect(
        fill = "white",
        colour = NA
      ),
      
      legend.position = "bottom",
      legend.box = "vertical",
      legend.box.just = "center",
      legend.justification = "center",
      
      legend.title = element_text(
        size = legend_title_size,
        face = "bold",
        colour = "#344054"
      ),
      
      legend.text = element_text(
        size = legend_text_size,
        colour = "#344054"
      ),
      
      legend.key.width = grid::unit(
        0.85,
        "cm"
      ),
      
      legend.key.height = grid::unit(
        0.40,
        "cm"
      ),
      
      legend.spacing.x = grid::unit(
        0.15,
        "cm"
      ),
      
      legend.spacing.y = grid::unit(
        0.10,
        "cm"
      ),
      
      legend.box.spacing = grid::unit(
        0,
        "cm"
      ),
      
      legend.key = element_blank(),
      legend.background = element_blank(),
      legend.margin = margin(0, 0, 0, 0),
      plot.margin = margin(5, 8, 5, 8)
    )
  
  
  # 设置气泡矩阵ACME和中介比例范围
  
  acme_limit_used <- if (
    is.null(acme_limit)
  ) {
    max(abs(d$ACME))
  } else {
    acme_limit
  }
  
  if (
    !is.finite(acme_limit_used) ||
    acme_limit_used <= 0
  ) {
    acme_limit_used <- 1
  }
  
  acme_limits_used <- c(
    -acme_limit_used,
    acme_limit_used
  )
  
  prop_limit_used <- if (
    is.null(prop_limit)
  ) {
    max(d$Prop_mediated)
  } else {
    prop_limit
  }
  
  if (any(abs(d$ACME) > acme_limit_used)) {
    warning(
      "部分ACME超出颜色范围，将使用端点颜色显示。"
    )
  }
  
  if (any(d$Prop_mediated > prop_limit_used)) {
    warning(
      "部分中介比例超出气泡大小范围，将使用最大气泡显示。"
    )
  }
  
  d <- d %>%
    mutate(
      
      ACME_plot = pmin(
        pmax(
          ACME,
          -acme_limit_used
        ),
        acme_limit_used
      ),
      
      Prop_plot = pmin(
        Prop_mediated,
        prop_limit_used
      ),
      
      ACME_label = sprintf(
        paste0(
          "%+.",
          acme_digits,
          "f"
        ),
        ACME
      )
    )
  
  acme_breaks <- pretty(
    acme_limits_used,
    n = 4
  )
  
  acme_breaks <- sort(
    unique(
      c(
        acme_breaks[
          acme_breaks >= -acme_limit_used &
            acme_breaks <= acme_limit_used
        ],
        0
      )
    )
  )
  
  if (length(acme_breaks) < 3L) {
    
    acme_breaks <- seq(
      -acme_limit_used,
      acme_limit_used,
      length.out = 5
    )
  }
  
  prop_breaks <- pretty(
    c(0, prop_limit_used),
    n = 4
  )
  
  prop_breaks <- prop_breaks[
    prop_breaks > 0 &
      prop_breaks <= prop_limit_used
  ]
  
  if (length(prop_breaks) < 2L) {
    
    prop_breaks <- seq(
      0,
      prop_limit_used,
      length.out = 4
    )[-1]
  }
  
  
  # 构建统一气泡矩阵列坐标
  
  mediator_xmin <- 0
  
  mediator_xmax <- matrix_mediator_col_width
  
  mediator_xcenter <- (
    mediator_xmin + mediator_xmax
  ) / 2
  
  exposure_xmin <- mediator_xmax
  
  exposure_xmax <- exposure_xmin +
    matrix_exposure_col_width
  
  exposure_xcenter <- (
    exposure_xmin + exposure_xmax
  ) / 2
  
  outcome_xmin <- exposure_xmax
  
  matrix_xmax <- outcome_xmin +
    length(current_outcomes) *
    matrix_outcome_col_width
  
  
  # 蛋白质和脂肪酸作为行
  
  if (show_all_exposures_per_protein) {
    
    row_layout <- tidyr::expand_grid(
      Mediator = current_mediators,
      Exposure = current_exposures
    )
    
  } else {
    
    row_layout <- d %>%
      distinct(
        Mediator,
        Exposure
      )
  }
  
  row_layout <- row_layout %>%
    mutate(
      
      Mediator_rank = match(
        Mediator,
        current_mediators
      ),
      
      Exposure_rank = match(
        Exposure,
        current_exposures
      )
    ) %>%
    arrange(
      Mediator_rank,
      Exposure_rank
    ) %>%
    mutate(
      
      Row_ID = row_number(),
      
      Module_offset = (
        Mediator_rank - 1
      ) * matrix_module_gap,
      
      Exposure_label = str_wrap(
        Exposure,
        width = matrix_exposure_wrap
      )
    )
  
  n_rows <- nrow(row_layout)
  
  body_height <- n_rows +
    (
      length(current_mediators) - 1
    ) * matrix_module_gap
  
  row_layout <- row_layout %>%
    mutate(
      
      y = body_height -
        Row_ID + 0.5 -
        Module_offset,
      
      ymin = y - 0.5,
      
      ymax = y + 0.5,
      
      Alternate = Mediator_rank %% 2L == 0L
    )
  
  
  # 合并蛋白质名称单元格
  
  mediator_blocks <- row_layout %>%
    group_by(
      Mediator,
      Mediator_rank
    ) %>%
    summarise(
      
      ymin = min(ymin),
      
      ymax = max(ymax),
      
      n_displayed_exposures = n(),
      
      .groups = "drop"
    ) %>%
    left_join(
      selected_protein_summary %>%
        dplyr::select(
          Mediator,
          n_pathways,
          n_exposures,
          n_outcomes
        ),
      by = "Mediator"
    ) %>%
    mutate(
      
      xmin = mediator_xmin,
      
      xmax = mediator_xmax,
      
      x = mediator_xcenter,
      
      y = (
        ymin + ymax
      ) / 2,
      
      Mediator_label = str_wrap(
        Mediator,
        width = matrix_mediator_wrap
      )
    )
  
  if (show_mediator_count) {
    
    mediator_blocks <- mediator_blocks %>%
      mutate(
        Mediator_label = paste0(
          Mediator_label,
          "\n(n = ",
          n_pathways,
          ")"
        )
      )
  }
  
  
  # 所有体成分结局作为统一列
  
  outcome_layout <- tibble(
    
    Outcome = current_outcomes,
    
    Col_ID = seq_along(
      current_outcomes
    )
    
  ) %>%
    left_join(
      outcome_group_map,
      by = "Outcome"
    ) %>%
    mutate(
      
      xmin = outcome_xmin +
        (
          Col_ID - 1
        ) * matrix_outcome_col_width,
      
      xmax = xmin +
        matrix_outcome_col_width,
      
      x = (
        xmin + xmax
      ) / 2,
      
      Outcome_label = str_wrap(
        Outcome,
        width = matrix_outcome_wrap
      )
    )
  
  
  # 构建完整矩阵网格
  
  matrix_grid <- tidyr::expand_grid(
    
    Row_ID = row_layout$Row_ID,
    
    Col_ID = outcome_layout$Col_ID
    
  ) %>%
    left_join(
      row_layout %>%
        dplyr::select(
          Row_ID,
          ymin,
          ymax
        ),
      by = "Row_ID"
    ) %>%
    left_join(
      outcome_layout %>%
        dplyr::select(
          Col_ID,
          xmin,
          xmax
        ),
      by = "Col_ID"
    )
  
  
  # 匹配每条完整中介路径的气泡坐标
  
  bubble_data <- d %>%
    left_join(
      row_layout %>%
        dplyr::select(
          Mediator,
          Exposure,
          Row_ID,
          y
        ),
      by = c(
        "Mediator",
        "Exposure"
      )
    ) %>%
    left_join(
      outcome_layout %>%
        dplyr::select(
          Outcome,
          Col_ID,
          x
        ),
      by = "Outcome"
    ) %>%
    mutate(
      
      Bubble_y = if (
        show_acme_values
      ) {
        y + 0.13
      } else {
        y
      },
      
      ACME_y = y - 0.30
    )
  
  if (
    nrow(bubble_data) != nrow(d) ||
    any(!is.finite(bubble_data$x)) ||
    any(!is.finite(bubble_data$y))
  ) {
    stop("气泡矩阵坐标匹配失败。")
  }
  
  duplicate_cells <- bubble_data %>%
    count(
      Row_ID,
      Col_ID,
      name = "n_bubbles"
    ) %>%
    filter(n_bubbles > 1L)
  
  if (nrow(duplicate_cells) > 0L) {
    stop("同一个矩阵单元格中存在重复中介路径。")
  }
  
  
  # 构建统一矩阵表头
  
  header_ymin <- body_height + 0.08
  
  header_ymax <- header_ymin +
    matrix_header_height
  
  header_ycenter <- (
    header_ymin + header_ymax
  ) / 2
  
  left_headers <- tibble(
    
    Label = c(
      "Mediator",
      "Fatty acid"
    ),
    
    xmin = c(
      mediator_xmin,
      exposure_xmin
    ),
    
    xmax = c(
      mediator_xmax,
      exposure_xmax
    ),
    
    x = c(
      mediator_xcenter,
      exposure_xcenter
    ),
    
    ymin = header_ymin,
    
    ymax = header_ymax,
    
    y = header_ycenter
  )
  
  outcome_headers <- outcome_layout %>%
    mutate(
      
      ymin = header_ymin,
      
      ymax = header_ymax,
      
      y = header_ycenter
    )
  
  
  # 绘制独立气泡矩阵
  
  matrix_plot <- ggplot() +
    
    geom_rect(
      data = row_layout %>%
        filter(Alternate),
      aes(
        ymin = ymin,
        ymax = ymax
      ),
      xmin = exposure_xmin,
      xmax = matrix_xmax,
      fill = matrix_alternate_fill,
      colour = NA
    ) +
    
    geom_rect(
      data = mediator_blocks,
      aes(
        xmin = xmin,
        xmax = xmax,
        ymin = ymin,
        ymax = ymax
      ),
      fill = matrix_mediator_fill,
      colour = matrix_separator_colour,
      linewidth = 0.35
    ) +
    
    geom_rect(
      data = left_headers,
      aes(
        xmin = xmin,
        xmax = xmax,
        ymin = ymin,
        ymax = ymax
      ),
      fill = matrix_header_fill,
      colour = "white",
      linewidth = 0.30
    )
  
  
  if (colour_outcome_headers) {
    
    for (g in group_order) {
      
      current_headers <- outcome_headers %>%
        filter(
          Outcome_Group == g
        )
      
      if (nrow(current_headers) > 0L) {
        
        matrix_plot <- matrix_plot +
          
          geom_rect(
            data = current_headers,
            aes(
              xmin = xmin,
              xmax = xmax,
              ymin = ymin,
              ymax = ymax
            ),
            fill = scales::alpha(
              unname(group_colours[g]),
              outcome_header_alpha
            ),
            colour = "white",
            linewidth = 0.30
          )
      }
    }
    
  } else {
    
    matrix_plot <- matrix_plot +
      
      geom_rect(
        data = outcome_headers,
        aes(
          xmin = xmin,
          xmax = xmax,
          ymin = ymin,
          ymax = ymax
        ),
        fill = matrix_header_fill,
        colour = "white",
        linewidth = 0.30
      )
  }
  
  
  if (show_matrix_grid) {
    
    matrix_plot <- matrix_plot +
      
      geom_rect(
        data = matrix_grid,
        aes(
          xmin = xmin,
          xmax = xmax,
          ymin = ymin,
          ymax = ymax
        ),
        fill = NA,
        colour = matrix_grid_colour,
        linewidth = 0.23
      ) +
      
      geom_rect(
        data = row_layout,
        aes(
          ymin = ymin,
          ymax = ymax
        ),
        xmin = exposure_xmin,
        xmax = exposure_xmax,
        fill = NA,
        colour = matrix_grid_colour,
        linewidth = 0.23
      )
  }
  
  
  matrix_plot <- matrix_plot +
    
    geom_rect(
      data = mediator_blocks,
      aes(
        ymin = ymin,
        ymax = ymax
      ),
      xmin = mediator_xmin,
      xmax = matrix_xmax,
      fill = NA,
      colour = matrix_separator_colour,
      linewidth = 0.45
    ) +
    
    geom_text(
      data = mediator_blocks,
      aes(
        x = x,
        y = y,
        label = Mediator_label
      ),
      size = matrix_mediator_text_size,
      fontface = "bold",
      colour = "#294252",
      lineheight = 0.95
    ) +
    
    geom_text(
      data = row_layout,
      aes(
        y = y,
        label = Exposure_label
      ),
      x = exposure_xcenter,
      hjust = 0.5,
      size = matrix_exposure_text_size,
      colour = "#344054",
      lineheight = 0.95
    ) +
    
    geom_text(
      data = left_headers,
      aes(
        x = x,
        y = y,
        label = Label
      ),
      size = matrix_header_text_size,
      fontface = "bold",
      colour = "#294252",
      lineheight = 0.95
    ) +
    
    geom_text(
      data = outcome_headers,
      aes(
        x = x,
        y = y,
        label = Outcome_label
      ),
      size = matrix_outcome_text_size,
      fontface = "bold",
      colour = "#294252",
      lineheight = 0.95
    ) +
    
    geom_point(
      data = bubble_data,
      aes(
        x = x,
        y = Bubble_y,
        fill = ACME_plot,
        size = Prop_plot
      ),
      shape = 21,
      alpha = bubble_alpha,
      colour = bubble_border_colour,
      stroke = bubble_border_width,
      show.legend = TRUE
    )
  
  
  if (show_acme_values) {
    
    matrix_plot <- matrix_plot +
      
      geom_text(
        data = bubble_data,
        aes(
          x = x,
          y = ACME_y,
          label = ACME_label
        ),
        size = acme_text_size,
        colour = "#344054",
        show.legend = FALSE
      )
  }
  
  
  matrix_plot <- matrix_plot +
    
    scale_fill_gradient2(
      low = negative_colour,
      mid = mid_colour,
      high = positive_colour,
      midpoint = 0,
      limits = acme_limits_used,
      breaks = acme_breaks,
      labels = scales::label_number(
        trim = TRUE
      ),
      name = "ACME"
    ) +
    
    scale_size_area(
      max_size = bubble_max_size,
      limits = c(
        0,
        prop_limit_used
      ),
      breaks = prop_breaks,
      labels = scales::label_percent(),
      name = "Proportion mediated"
    ) +
    
    guides(
      
      fill = guide_colourbar(
        order = 1,
        direction = "horizontal",
        barwidth = grid::unit(
          colourbar_width,
          "cm"
        ),
        barheight = grid::unit(
          colourbar_height,
          "cm"
        )
      ),
      
      size = guide_legend(
        order = 2,
        nrow = 1,
        override.aes = list(
          shape = 21,
          fill = "#9DAFB9",
          colour = "#8799A5",
          alpha = 1
        )
      )
    ) +
    
    coord_cartesian(
      xlim = c(
        -0.03,
        matrix_xmax + 0.03
      ),
      ylim = c(
        -0.08,
        header_ymax + 0.08
      ),
      expand = FALSE,
      clip = "off"
    ) +
    
    labs(
      title = matrix_title
    ) +
    
    theme_void(
      base_size = base_size
    ) +
    
    theme(
      
      plot.title = element_text(
        size = title_size,
        face = "bold",
        colour = "#294252",
        hjust = 0,
        margin = margin(b = 6)
      ),
      
      plot.background = element_rect(
        fill = "white",
        colour = NA
      ),
      
      panel.background = element_rect(
        fill = "white",
        colour = NA
      ),
      
      legend.position = "bottom",
      legend.box = "horizontal",
      legend.box.just = "center",
      legend.justification = "center",
      
      legend.title = element_text(
        size = legend_title_size,
        face = "bold",
        colour = "#344054"
      ),
      
      legend.text = element_text(
        size = legend_text_size,
        colour = "#344054"
      ),
      
      legend.key.width = grid::unit(
        0.90,
        "cm"
      ),
      
      legend.key.height = grid::unit(
        0.65,
        "cm"
      ),
      
      legend.spacing.x = grid::unit(
        0.20,
        "cm"
      ),
      
      legend.box.spacing = grid::unit(
        0.05,
        "cm"
      ),
      
      legend.background = element_blank(),
      legend.key = element_blank(),
      legend.margin = margin(0, 0, 0, 0),
      plot.margin = margin(5, 8, 5, 8)
    )
  
  
  # 校验环图与气泡矩阵路径一致性
  
  if (
    nrow(bubble_data) != nrow(d) ||
    anyDuplicated(bubble_data$Path_ID) > 0L ||
    !setequal(
      bubble_data$Path_ID,
      d$Path_ID
    )
  ) {
    stop("环图和气泡矩阵的中介路径匹配失败。")
  }
  
  validation_summary <- tibble(
    
    Selected_proteins = n_distinct(
      d$Mediator
    ),
    
    Selected_pathways = nrow(d),
    
    Ring_a_pathways = sum(
      ring_edges$n_pathways[
        ring_edges$Segment == "a"
      ]
    ),
    
    Ring_b_pathways = sum(
      ring_edges$n_pathways[
        ring_edges$Segment == "b"
      ]
    ),
    
    Bubble_pathways = nrow(
      bubble_data
    ),
    
    Ring_a_edges = sum(
      ring_edges$Segment == "a"
    ),
    
    Ring_b_edges = sum(
      ring_edges$Segment == "b"
    ),
    
    Ring_total_edges = nrow(
      ring_edges
    ),
    
    Counts_match =
      Selected_pathways == Ring_a_pathways &
      Selected_pathways == Ring_b_pathways &
      Selected_pathways == Bubble_pathways
  )
  
  if (!all(validation_summary$Counts_match)) {
    stop("最终路径数量校验失败。")
  }
  
  
  # 统计绘图信息
  
  selected_mediator_details <- d %>%
    group_by(
      Mediator,
      Outcome_Group
    ) %>%
    summarise(
      
      n_pathways = n(),
      
      n_exposures = n_distinct(Exposure),
      
      n_outcomes = n_distinct(Outcome),
      
      mean_abs_acme = mean(ACME_abs),
      
      max_abs_acme = max(ACME_abs),
      
      median_prop = median(Prop_mediated),
      
      .groups = "drop"
    ) %>%
    arrange(
      match(Mediator, current_mediators),
      match(Outcome_Group, group_order)
    )
  
  matrix_information <- tibble(
    
    n_mediators = length(
      current_mediators
    ),
    
    n_exposures = length(
      current_exposures
    ),
    
    n_outcomes = length(
      current_outcomes
    ),
    
    n_matrix_rows = nrow(
      row_layout
    ),
    
    n_matrix_columns = nrow(
      outcome_layout
    ),
    
    n_bubbles = nrow(
      bubble_data
    )
  )
  
  
  # 自动计算推荐导出尺寸
  
  recommended_ring_width <- ring_size
  
  recommended_ring_height <- ring_size + 0.8
  
  recommended_matrix_width <- max(
    matrix_min_width,
    matrix_xmax * 0.80 + 0.60
  )
  
  row_height_used <- if (
    show_acme_values
  ) {
    max(
      matrix_row_height_in,
      0.48
    )
  } else {
    matrix_row_height_in
  }
  
  recommended_matrix_height <- (
    body_height +
      matrix_header_height
  ) * row_height_used + 0.90
  
  if (!is.null(matrix_title)) {
    
    recommended_matrix_height <-
      recommended_matrix_height + 0.35
  }
  
  
  return(
    list(
      
      ring_plot = ring_plot,
      
      matrix_plot = matrix_plot,
      
      data = d,
      
      all_significant_data = d_significant,
      
      all_eligible_pathways = d_all,
      
      mediator_summary = mediator_summary,
      
      selected_mediators = selected_mediators,
      
      selected_protein_summary =
        selected_protein_summary,
      
      selected_protein_names =
        current_mediators,
      
      selected_mediator_details =
        selected_mediator_details,
      
      association_input =
        association_input,
      
      ring_edges = ring_edges,
      
      ring_nodes = ring_nodes,
      
      ring_ribbons = ring_ribbons,
      
      ring_edge_coordinates =
        ring_edge_coordinates,
      
      bubble_data = bubble_data,
      
      matrix_row_layout = row_layout,
      
      matrix_outcome_layout =
        outcome_layout,
      
      matrix_mediator_blocks =
        mediator_blocks,
      
      matrix_information =
        matrix_information,
      
      validation_summary =
        validation_summary,
      
      unclassified_outcomes =
        unclassified_outcomes,
      
      top_scope = top_scope,
      
      acme_limits_used =
        acme_limits_used,
      
      prop_limit_used =
        prop_limit_used,
      
      recommended_ring_width =
        recommended_ring_width,
      
      recommended_ring_height =
        recommended_ring_height,
      
      recommended_matrix_width =
        recommended_matrix_width,
      
      recommended_matrix_height =
        recommended_matrix_height
    )
  )
}


mediation_result <- plot_mediation_ring_bubble(
  
  data = med_plot_final,
  
  fdr_cutoff = 0.05,
  significance_column = "ACME_FDR",
  prop_column = "Prop_mediated",
  prop_unit = "proportion",
  
  min_prop_mediated = 0,
  max_prop_mediated = NULL,
  min_abs_acme = 0,
  
  top_n_proteins = 3,
  top_scope = "overall",
  
  negative_colour = "#397DA8",
  mid_colour = "#E5E9ED",
  positive_colour = "#C65C4C",
  mixed_colour = "#9279A8",
  zero_colour = "#A5ABB3",
  
  exposure_colour = "#7898AA",
  mediator_colour = "#333B42",
  fat_colour = "#A99BC5",
  bone_muscle_colour = "#DFC18A",
  ratio_colour = "#83BDB4",
  
  ring_weight = "count",
  mixed_direction = "split",
  
  ring_alpha = 0.68,
  ring_border_colour = NA,
  ring_border_width = 0.08,
  ring_curve_pull = 0.20,
  ring_curve_points = 80,
  
  ring_radius = 1,
  ring_band_width = 0.045,
  ring_start_angle = 95,
  ring_node_gap = 1.40,
  ring_group_gap = 10,
  ring_node_padding = 2,
  
  ring_label_radius = 1.065,
  ring_label_margin = 0.65,
  ring_label_size = 4.4,
  ring_label_wrap = 18,
  ring_label_fontface = "plain",
  
  show_ring_weight_note = FALSE,
  
  acme_limit = NULL,
  prop_limit = NULL,
  
  bubble_max_size = 6.5,
  bubble_alpha = 1,
  bubble_border_colour = "#8799A5",
  bubble_border_width = 0.20,
  
  matrix_mediator_col_width = 1.65,
  matrix_exposure_col_width = 1.85,
  matrix_outcome_col_width = 1.65,
  
  matrix_mediator_text_size = 3.8,
  matrix_exposure_text_size = 3.5,
  matrix_outcome_text_size = 3.4,
  matrix_header_text_size = 3.7,
  
  matrix_mediator_wrap = 16,
  matrix_exposure_wrap = 20,
  matrix_outcome_wrap = 18,
  
  matrix_row_height_in = 0.34,
  matrix_header_height = 1.65,
  matrix_module_gap = 0,
  
  matrix_header_fill = "#E8EDF1",
  matrix_mediator_fill = "#EFF3F6",
  matrix_alternate_fill = NA, #"#F3F6F8",
  matrix_grid_colour = "#DCE4E9",
  matrix_separator_colour = "#B0C0CA",#"#B0C0CA",
  
  outcome_header_alpha = 0.23,
  colour_outcome_headers = TRUE,
  
  show_matrix_grid = TRUE,
  show_mediator_count = FALSE,
  show_all_exposures_per_protein = FALSE,
  
  show_acme_values = FALSE,
  acme_digits = 3,
  acme_text_size = 2.5,
  
  ring_title = NULL,
  matrix_title = NULL,
  
  title_size = 17,
  base_size = 12,
  legend_title_size = 11,
  legend_text_size = 10,
  
  colourbar_width = 4.5,
  colourbar_height = 0.35,
  
  ring_size = 9.5,
  matrix_min_width = 10,
  
  exposure_order = NULL,
  outcome_order = NULL,
  group_outcome_order = NULL
)


print(
  mediation_result$selected_protein_summary,
  n = Inf
)


print(
  mediation_result$matrix_information
)


print(
  mediation_result$validation_summary
)


ggsave(
  filename = "GNHS_Association_Ring.png",
  plot = mediation_result$ring_plot,
  width = mediation_result$recommended_ring_width,
  height = mediation_result$recommended_ring_height,
  units = "in",
  dpi = 600,
  bg = "white",
  limitsize = FALSE
)



ggsave(
  filename = "GNHS_Protein_centred_Bubble.png",
  plot = mediation_result$matrix_plot,
  width = mediation_result$recommended_matrix_width,
  height = mediation_result$recommended_matrix_height,
  units = "in",
  dpi = 600,
  bg = "white",
  limitsize = FALSE
)

####正文写作####
a <- med_plot_final
a$ACME <- round(a$ACME, 3)
a$ACME_CI_low <- round(a$ACME_CI_low, 3)
a$ACME_CI_high <- round(a$ACME_CI_high, 3)

unique(a$Exposure)
unique(a$Outcome)
a1 <- a[a$Exposure %in% c("C18:2 n-6", "PUFA/MUFA") & a$Outcome %in% c("Whole Body Fat %","Trunk Fat %","Android Fat %","Gynoid Fat %","Android-to-Gynoid Fat Ratio","Fat Mass Index") &
          a$ACME <0,]
min(a1$ACME)
max(a1$ACME)
min(a1$ACME_CI_low)
max(a1$ACME_CI_high)


a1 <- a[a$Exposure %in% c("C18:2 n-6", "PUFA/MUFA") & a$Outcome %in% c("FFM/FM Ratio", "BMC/FM Ratio", "ASM/FM Ratio") &
          a$ACME >0,]
min(a1$ACME)
max(a1$ACME)
min(a1$ACME_CI_low)
max(a1$ACME_CI_high)

a1 <- a[a$Exposure %in% c("C22:6 n-3") & a$Outcome %in% c("Whole Body Fat %","Trunk Fat %","Android Fat %","Gynoid Fat %","A/G Ratio","Fat Mass Index") &
          a$ACME <0,]
min(a1$ACME)
max(a1$ACME)
min(a1$ACME_CI_low)
max(a1$ACME_CI_high)

a1 <- a[a$Exposure %in% c("C20:5 n-3") & a$Outcome %in% c("ASMI") &
          a$ACME >0,]
min(a1$ACME)
max(a1$ACME)
min(a1$ACME_CI_low)
max(a1$ACME_CI_high)


a1 <- a[a$Mediator == "SERPINF1",]
####重要蛋白质排序####
library(dplyr)
library(ggplot2)
library(stringr)

plot_mediator_importance <- function(
    data,
    fdr_cutoff = 0.05,
    top_n = 15,
    point_size = 5,
    point_colour = "#3F7185",
    label_offset = NULL,
    base_size = 11
) {
  
  # 1. 识别显著性列
  sig_candidates <- c(
    "ACME_FDR",
    "P_FDR",
    "FDR",
    "P_value"
  )
  
  sig_col <- sig_candidates[
    sig_candidates %in% names(data)
  ][1]
  
  if (
    length(sig_col) == 0 ||
    is.na(sig_col)
  ) {
    stop("未找到显著性列。")
  }
  
  
  # 2. 整理显著中介结果
  d <- data %>%
    transmute(
      
      Exposure = trimws(
        as.character(Exposure)
      ),
      
      Mediator = str_remove(
        trimws(
          as.character(Mediator)
        ),
        "_fill_log2(_z)?$"
      ),
      
      Outcome = trimws(
        as.character(Outcome)
      ),
      
      P_sig = suppressWarnings(
        as.numeric(
          .data[[sig_col]]
        )
      )
    ) %>%
    
    filter(
      !is.na(Exposure),
      Exposure != "",
      
      !is.na(Mediator),
      Mediator != "",
      
      !is.na(Outcome),
      Outcome != "",
      
      is.finite(P_sig),
      P_sig < fdr_cutoff
    ) %>%
    
    distinct(
      Exposure,
      Mediator,
      Outcome
    )
  
  if (nrow(d) == 0) {
    stop(
      "没有符合条件的显著中介结果。"
    )
  }
  
  
  # 3. 统计每个蛋白质对应的显著中介路径数量
  plot_data <- d %>%
    
    count(
      Mediator,
      name = "n_assoc"
    ) %>%
    
    arrange(
      desc(n_assoc),
      Mediator
    ) %>%
    
    slice_head(
      n = top_n
    ) %>%
    
    mutate(
      Mediator = factor(
        Mediator,
        levels = rev(Mediator)
      )
    )
  
  
  # 4. 自动计算数字与圆点之间的距离
  max_assoc <- max(
    plot_data$n_assoc,
    na.rm = TRUE
  )
  
  if (is.null(label_offset)) {
    
    # 至少间隔0.8，或者最大路径数的8%
    label_offset <- max(
      0.8,
      max_assoc * 0.08
    )
  }
  
  # 给数字右侧预留空间
  right_padding <- max(
    0.8,
    max_assoc * 0.06
  )
  
  x_upper <- max_assoc +
    label_offset +
    right_padding
  
  
  # 5. 绘图
  p <- ggplot(
    plot_data,
    aes(
      x = n_assoc,
      y = Mediator
    )
  ) +
    
    geom_segment(
      aes(
        x = 0,
        xend = n_assoc,
        yend = Mediator
      ),
      linewidth = 0.9,
      colour = "#CAD7E0",
      lineend = "round"
    ) +
    
    geom_point(
      shape = 21,
      size = point_size,
      fill = point_colour,
      colour = "white",
      stroke = 0.65
    ) +
    
    # 数字与圆点拉开距离
    geom_text(
      aes(
        x = n_assoc + label_offset,
        label = n_assoc
      ),
      size = 3.5,
      hjust = 0,
      colour = "#2C4453"
    ) +
    
    scale_x_continuous(
      breaks = scales::breaks_pretty(
        n = 5
      ),
      limits = c(
        0,
        x_upper
      ),
      expand = expansion(
        mult = c(0, 0)
      )
    ) +
    
    labs(
      x = "Number of significant mediation pathways",
      y = NULL
    ) +
    
    theme_minimal(
      base_size = base_size
    ) +
    
    theme(
      
      panel.grid.major.y = element_blank(),
      
      panel.grid.minor = element_blank(),
      
      panel.grid.major.x = element_line(
        colour = "#E8EDF1",
        linewidth = 0.4
      ),
      
      axis.text.y = element_text(
        size = 11,
        colour = "#30485A"
      ),
      
      axis.text.x = element_text(
        size = 9.5,
        colour = "#526979"
      ),
      
      axis.title.x = element_text(
        size = 15,
        face = "bold",
        colour = "#213846",
        margin = margin(
          t = 8
        )
      ),
      
      axis.ticks = element_blank(),
      
      legend.position = "none",
      
      plot.margin = margin(
        t = 8,
        r = 15,
        b = 8,
        l = 8
      )
    )
  
  return(p)
}


# 运行

p_rank <- plot_mediator_importance(
  
  data = med_plot_final,
  
  fdr_cutoff = 0.05,
  
  top_n = 15,
  
  point_size = 5,
  
  point_colour = "#3F7185",
  
  # NULL表示自动计算距离
  label_offset = NULL,
  
  base_size = 11
)

# 导出PNG

ggsave(
  filename = "GNHS_mediator_frequency.png",
  plot = p_rank,
  width = 5,
  height = 5.5,
  units = "in",
  dpi = 600,
  bg = "white"
)
####重要蛋白质排序2####
# 重要蛋白质排序
pkgs <- c("dplyr", "tidyr", "ggplot2", "stringr")

new_pkgs <- pkgs[
  !vapply(
    pkgs,
    requireNamespace,
    logical(1),
    quietly = TRUE
  )
]

if (length(new_pkgs) > 0) {
  install.packages(
    new_pkgs,
    repos = "https://cloud.r-project.org"
  )
}

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(stringr)
})

plot_mediator_named_fatty_acids <- function(
    data,
    fdr_cutoff = 0.05,
    top_n_proteins = 10,
    min_significant_associations = 2,
    fatty_acid_order = c(
      "C22:6 n-3",
      "C18:2 n-6",
      "n3PUFA",
      "n6PUFA",
      "SFA",
      "MUFA",
      "PUFA",
      "n6PUFA/n3PUFA",
      "PUFA/MUFA"
    ),
    rank_colour = "#D27A86",
    alternating_row_colour = "#F3F7F9",
    base_size = 11,
    tag_text_size = 2.85,
    rank_label_offset = 0.22,
    rank_right_padding = 0.40,
    pie_radius = 0.43,
    pie_number_size = 2.8,
    pie_number_colour = "white",
    pie_number_radius = 0.65,
    pie_number_fontface = "bold",
    fa_label_max_chars = 56,
    rank_panel_width = 4.60,
    fa_panel_width = 2.60,
    domain_panel_width = 2.60,
    panel_gap = 0.16,
    header_text_size = 3.3,
    protein_text_size = 3.45,
    legend_text_size = 2.75,
    legend_gap = 0.30,
    legend_row_spacing = 0.32,
    fa_legend_nrow = 2,
    fa_legend_col_spacing = 1.75,
    fa_legend_start_x = NULL,
    domain_legend_start_x = NULL,
    legend_key_size = 2.8,
    legend_text_offset = 0.20,
    title = NULL
) {
  
  required_cols <- c(
    "Exposure",
    "Mediator",
    "Outcome"
  )
  
  missing_cols <- setdiff(
    required_cols,
    names(data)
  )
  
  if (length(missing_cols) > 0) {
    stop(
      "数据缺少变量：",
      paste(missing_cols, collapse = ", ")
    )
  }
  
  sig_candidates <- c(
    "ACME_FDR",
    "P_FDR",
    "FDR",
    "P_value"
  )
  
  sig_col <- intersect(
    sig_candidates,
    names(data)
  )[1]
  
  if (
    length(sig_col) == 0 ||
    is.na(sig_col)
  ) {
    stop(
      "找不到显著性列：",
      paste(sig_candidates, collapse = " / ")
    )
  }
  
  if (sig_col == "P_value") {
    warning(
      "未找到FDR列，目前使用原始P值进行筛选。"
    )
  }
  
  if (
    !is.numeric(fdr_cutoff) ||
    length(fdr_cutoff) != 1 ||
    !is.finite(fdr_cutoff) ||
    fdr_cutoff <= 0 ||
    fdr_cutoff >= 1
  ) {
    stop("fdr_cutoff必须介于0和1之间。")
  }
  
  top_n_proteins <- max(
    1L,
    as.integer(top_n_proteins)
  )
  
  min_significant_associations <- max(
    1L,
    as.integer(min_significant_associations)
  )
  
  fa_legend_nrow <- max(
    1L,
    as.integer(fa_legend_nrow)
  )
  
  if (
    !is.finite(pie_radius) ||
    pie_radius <= 0 ||
    pie_radius >= 0.48
  ) {
    stop("pie_radius应介于0和0.48之间。")
  }
  
  if (
    !is.finite(pie_number_radius) ||
    pie_number_radius < 0 ||
    pie_number_radius >= 1
  ) {
    stop("pie_number_radius应大于等于0且小于1。")
  }
  
  if (
    any(
      !is.finite(
        c(
          rank_panel_width,
          fa_panel_width,
          domain_panel_width,
          panel_gap
        )
      )
    ) ||
    rank_panel_width <= 3 ||
    fa_panel_width <= 2 * pie_radius ||
    domain_panel_width <= 2 * pie_radius ||
    panel_gap < 0
  ) {
    stop("请检查三个区域的宽度及间距设置。")
  }
  
  # 整理显著中介分析结果
  
  raw <- as.data.frame(data)
  
  raw$P_sig_internal <- suppressWarnings(
    as.numeric(
      as.character(raw[[sig_col]])
    )
  )
  
  d <- raw %>%
    dplyr::transmute(
      
      Exposure = stringr::str_squish(
        as.character(Exposure)
      ),
      
      Mediator = stringr::str_remove(
        stringr::str_squish(
          as.character(Mediator)
        ),
        "_fill_log2(_z)?$"
      ),
      
      Outcome = stringr::str_squish(
        as.character(Outcome)
      ),
      
      P_sig = P_sig_internal
      
    ) %>%
    dplyr::filter(
      
      !is.na(Exposure),
      Exposure != "",
      
      !is.na(Mediator),
      Mediator != "",
      
      !is.na(Outcome),
      Outcome != "",
      
      is.finite(P_sig),
      
      P_sig < fdr_cutoff
      
    ) %>%
    dplyr::distinct(
      Exposure,
      Mediator,
      Outcome
    ) %>%
    dplyr::mutate(
      
      Outcome_Domain = dplyr::case_when(
        
        stringr::str_detect(
          Outcome,
          stringr::regex(
            "BMC/FM|ASM/FM|FFM/FM|to-Fat Mass Ratio",
            ignore_case = TRUE
          )
        ) ~ "Ratios",
        
        stringr::str_detect(
          Outcome,
          stringr::regex(
            paste0(
              "BMD|Bone Mineral Density|",
              "ASM|ASMI|Muscle Mass|",
              "Lean Index|Fat-Free Mass Index"
            ),
            ignore_case = TRUE
          )
        ) ~ "BoneMuscle",
        
        stringr::str_detect(
          Outcome,
          stringr::regex(
            paste0(
              "Fat %|Fat Mass Index|",
              "A/G Ratio|Android-to-Gynoid"
            ),
            ignore_case = TRUE
          )
        ) ~ "Fat",
        
        TRUE ~ NA_character_
      )
    )
  
  unclassified_outcomes <- d %>%
    dplyr::filter(
      is.na(Outcome_Domain)
    ) %>%
    dplyr::distinct(Outcome)
  
  if (nrow(unclassified_outcomes) > 0) {
    warning(
      "以下结局未被分类，将不纳入绘图：",
      paste(
        unclassified_outcomes$Outcome,
        collapse = ", "
      )
    )
  }
  
  d <- d %>%
    dplyr::filter(
      !is.na(Outcome_Domain)
    )
  
  if (nrow(d) == 0) {
    stop(
      "显著性筛选及结局分类后没有可绘制的数据。"
    )
  }
  
  # 蛋白质排序
  
  protein_summary <- d %>%
    dplyr::group_by(Mediator) %>%
    dplyr::summarise(
      
      n_paths = dplyr::n(),
      
      n_exposures = dplyr::n_distinct(
        Exposure
      ),
      
      n_outcomes = dplyr::n_distinct(
        Outcome
      ),
      
      .groups = "drop"
      
    ) %>%
    dplyr::filter(
      n_paths >= min_significant_associations
    ) %>%
    dplyr::arrange(
      
      dplyr::desc(n_paths),
      
      dplyr::desc(n_exposures),
      
      dplyr::desc(n_outcomes),
      
      Mediator
      
    ) %>%
    dplyr::slice_head(
      n = top_n_proteins
    )
  
  if (nrow(protein_summary) == 0) {
    stop(
      "没有蛋白质满足最小显著路径数要求。"
    )
  }
  
  n_proteins <- nrow(
    protein_summary
  )
  
  rows <- protein_summary %>%
    dplyr::mutate(
      
      row_id = dplyr::row_number(),
      
      y = n_proteins - row_id + 1
    )
  
  d_top <- d %>%
    dplyr::semi_join(
      rows[, "Mediator", drop = FALSE],
      by = "Mediator"
    )
  
  # 计算脂肪酸对应的中介路径数
  
  fa_path_counts <- d_top %>%
    dplyr::count(
      Mediator,
      Exposure,
      name = "Path_Count"
    )
  
  # 计算体成分类别对应的中介路径数
  
  outcome_counts <- d_top %>%
    dplyr::count(
      Mediator,
      Outcome_Domain,
      name = "Count"
    ) %>%
    tidyr::complete(
      
      Mediator = protein_summary$Mediator,
      
      Outcome_Domain = c(
        "Fat",
        "BoneMuscle",
        "Ratios"
      ),
      
      fill = list(
        Count = 0L
      )
    )
  
  # 保留脂肪酸涉及的体成分类别信息
  
  fa_membership <- d_top %>%
    dplyr::distinct(
      Mediator,
      Exposure,
      Outcome_Domain
    ) %>%
    dplyr::mutate(
      Present = TRUE
    ) %>%
    tidyr::pivot_wider(
      
      names_from = Outcome_Domain,
      
      values_from = Present,
      
      values_fill = FALSE
    )
  
  for (
    nm in c(
      "Fat",
      "BoneMuscle",
      "Ratios"
    )
  ) {
    
    if (!nm %in% names(fa_membership)) {
      
      fa_membership[[nm]] <- FALSE
    }
  }
  
  fa_membership <- fa_membership %>%
    dplyr::left_join(
      
      fa_path_counts,
      
      by = c(
        "Mediator",
        "Exposure"
      )
      
    ) %>%
    dplyr::mutate(
      
      Domain_Pattern = dplyr::case_when(
        
        Fat & !BoneMuscle & !Ratios ~
          "Fat",
        
        !Fat & BoneMuscle & !Ratios ~
          "BoneMuscle",
        
        !Fat & !BoneMuscle & Ratios ~
          "Ratios",
        
        Fat & BoneMuscle & !Ratios ~
          "Fat_BoneMuscle",
        
        Fat & !BoneMuscle & Ratios ~
          "Fat_Ratios",
        
        !Fat & BoneMuscle & Ratios ~
          "BoneMuscle_Ratios",
        
        Fat & BoneMuscle & Ratios ~
          "All",
        
        TRUE ~ NA_character_
      )
    )
  
  # 校验路径数量
  
  pathway_count_check <- protein_summary %>%
    dplyr::select(
      
      Mediator,
      
      Total_Pathways = n_paths
      
    ) %>%
    dplyr::left_join(
      
      fa_path_counts %>%
        dplyr::group_by(Mediator) %>%
        dplyr::summarise(
          
          Fatty_Acid_Pathways = sum(
            Path_Count
          ),
          
          .groups = "drop"
        ),
      
      by = "Mediator"
      
    ) %>%
    dplyr::left_join(
      
      outcome_counts %>%
        dplyr::group_by(Mediator) %>%
        dplyr::summarise(
          
          Outcome_Domain_Pathways = sum(
            Count
          ),
          
          .groups = "drop"
        ),
      
      by = "Mediator"
      
    ) %>%
    dplyr::mutate(
      
      Counts_Match =
        Total_Pathways == Fatty_Acid_Pathways &
        Total_Pathways == Outcome_Domain_Pathways
    )
  
  if (
    any(!pathway_count_check$Counts_Match)
  ) {
    
    stop(
      "饼图扇区计数与蛋白质总路径数不一致。"
    )
  }
  
  # 设置脂肪酸顺序
  
  fa_levels <- unique(
    c(
      fatty_acid_order,
      
      sort(
        setdiff(
          unique(d_top$Exposure),
          fatty_acid_order
        )
      )
    )
  )
  
  fa_used <- fa_levels[
    fa_levels %in% d_top$Exposure
  ]
  
  # 脂肪酸配色
  
  fa_palette <- c(
    "C22:6 n-3" = "#3F7992",
    "C18:2 n-6" = "#CA786D",
    "n3PUFA" = "#70A8B5",
    "n6PUFA" = "#E2A28C",
    "SFA" = "#738BA4",
    "MUFA" = "#76A58F",
    "PUFA" = "#A18BB9",
    "n6PUFA/n3PUFA" = "#BF985D",
    "PUFA/MUFA" = "#8A8E74"
  )
  
  missing_fa_colors <- setdiff(
    fa_used,
    names(fa_palette)
  )
  
  if (length(missing_fa_colors) > 0) {
    
    extra_colors <- grDevices::hcl.colors(
      length(missing_fa_colors),
      palette = "Dark 3"
    )
    
    names(extra_colors) <- missing_fa_colors
    
    fa_palette <- c(
      fa_palette,
      extra_colors
    )
  }
  
  # 体成分类别配色
  
  domain_palette <- c(
    "Fat" = "#A99BC5",
    "BoneMuscle" = "#DFC18A",
    "Ratios" = "#83BDB4"
  )
  
  # 整理脂肪酸饼图数据
  
  fa_pie_counts <- fa_path_counts %>%
    dplyr::mutate(
      
      FA_order = match(
        Exposure,
        fa_levels
      )
      
    ) %>%
    dplyr::arrange(
      Mediator,
      FA_order
    ) %>%
    dplyr::left_join(
      
      rows %>%
        dplyr::select(
          Mediator,
          y
        ),
      
      by = "Mediator"
    )
  
  # 整理体成分类别饼图数据
  
  domain_pie_counts <- outcome_counts %>%
    dplyr::mutate(
      
      Domain_order = match(
        Outcome_Domain,
        names(domain_palette)
      )
      
    ) %>%
    dplyr::arrange(
      Mediator,
      Domain_order
    ) %>%
    dplyr::left_join(
      
      rows %>%
        dplyr::select(
          Mediator,
          y
        ),
      
      by = "Mediator"
    )
  
  # 计算饼图扇区及内部数字坐标
  
  make_pie_data <- function(
    tab,
    category_col,
    count_col,
    center_x,
    palette
  ) {
    
    tab <- as.data.frame(tab)
    
    tab <- tab[
      is.finite(tab[[count_col]]) &
        tab[[count_col]] > 0,
      ,
      drop = FALSE
    ]
    
    if (nrow(tab) == 0) {
      
      return(
        list(
          polygons = data.frame(),
          labels = data.frame()
        )
      )
    }
    
    polygon_list <- vector(
      "list",
      nrow(tab)
    )
    
    label_list <- vector(
      "list",
      nrow(tab)
    )
    
    k <- 0L
    
    for (med in unique(tab$Mediator)) {
      
      z <- tab[
        tab$Mediator == med,
        ,
        drop = FALSE
      ]
      
      frac <- z[[count_col]] /
        sum(z[[count_col]])
      
      endings <- cumsum(frac)
      
      starts <- c(
        0,
        head(endings, -1)
      )
      
      for (i in seq_len(nrow(z))) {
        
        k <- k + 1L
        
        theta_start <- pi / 2 -
          2 * pi * starts[i]
        
        theta_end <- pi / 2 -
          2 * pi * endings[i]
        
        theta_mid <- (
          theta_start + theta_end
        ) / 2
        
        theta <- seq(
          
          theta_start,
          
          theta_end,
          
          length.out = max(
            8,
            ceiling(200 * frac[i])
          )
        )
        
        slice_colour <- unname(
          palette[
            as.character(
              z[[category_col]][i]
            )
          ]
        )
        
        if (nrow(z) == 1) {
          
          polygon_x <- center_x +
            pie_radius * cos(theta)
          
          polygon_y <- z$y[i] +
            pie_radius * sin(theta)
          
        } else {
          
          polygon_x <- c(
            
            center_x,
            
            center_x +
              pie_radius * cos(theta),
            
            center_x
          )
          
          polygon_y <- c(
            
            z$y[i],
            
            z$y[i] +
              pie_radius * sin(theta),
            
            z$y[i]
          )
        }
        
        polygon_list[[k]] <- data.frame(
          
          x = polygon_x,
          
          y = polygon_y,
          
          Piece = paste0(
            "slice_",
            center_x,
            "_",
            k
          ),
          
          Fill = slice_colour,
          
          Mediator = med,
          
          stringsAsFactors = FALSE
        )
        
        if (nrow(z) == 1) {
          
          label_x <- center_x
          
          label_y <- z$y[i]
          
        } else {
          
          label_radius <- pie_radius *
            pie_number_radius
          
          if (frac[i] >= 0.50) {
            
            label_radius <- pie_radius *
              min(
                pie_number_radius,
                0.45
              )
          }
          
          if (frac[i] < 0.08) {
            
            label_radius <- pie_radius *
              max(
                pie_number_radius,
                0.78
              )
          }
          
          label_x <- center_x +
            label_radius * cos(theta_mid)
          
          label_y <- z$y[i] +
            label_radius * sin(theta_mid)
        }
        
        label_list[[k]] <- data.frame(
          
          x = label_x,
          
          y = label_y,
          
          Label = as.character(
            z[[count_col]][i]
          ),
          
          Fraction = frac[i],
          
          Mediator = med,
          
          Category = as.character(
            z[[category_col]][i]
          ),
          
          stringsAsFactors = FALSE
        )
      }
    }
    
    list(
      
      polygons = do.call(
        rbind,
        polygon_list[seq_len(k)]
      ),
      
      labels = do.call(
        rbind,
        label_list[seq_len(k)]
      )
    )
  }
  
  # 设置三个绘图区域的位置
  
  rank_xmin <- 0.10
  
  rank_xmax <- rank_xmin +
    rank_panel_width
  
  fa_xmin <- rank_xmax +
    panel_gap
  
  fa_xmax <- fa_xmin +
    fa_panel_width
  
  domain_xmin <- fa_xmax +
    panel_gap
  
  domain_xmax <- domain_xmin +
    domain_panel_width
  
  fa_center_x <- (
    fa_xmin + fa_xmax
  ) / 2
  
  domain_center_x <- (
    domain_xmin + domain_xmax
  ) / 2
  
  first_separator <- (
    rank_xmax + fa_xmin
  ) / 2
  
  second_separator <- (
    fa_xmax + domain_xmin
  ) / 2
  
  plot_xmax <- domain_xmax + 0.10
  
  # 生成脂肪酸饼图
  
  fatty_pie_data <- make_pie_data(
    
    tab = fa_pie_counts,
    
    category_col = "Exposure",
    
    count_col = "Path_Count",
    
    center_x = fa_center_x,
    
    palette = fa_palette
  )
  
  pie_fatty <- fatty_pie_data$polygons
  
  pie_fatty_labels <- fatty_pie_data$labels
  
  # 生成体成分饼图
  
  domain_pie_data <- make_pie_data(
    
    tab = domain_pie_counts,
    
    category_col = "Outcome_Domain",
    
    count_col = "Count",
    
    center_x = domain_center_x,
    
    palette = domain_palette
  )
  
  pie_domains <- domain_pie_data$polygons
  
  pie_domain_labels <- domain_pie_data$labels
  
  # 根据扇区大小调整内部数字
  
  pie_fatty_labels <- pie_fatty_labels %>%
    dplyr::mutate(
      
      Label_Size = dplyr::case_when(
        
        Fraction < 0.05 ~ pie_number_size * 0.60,
        
        Fraction < 0.10 ~ pie_number_size * 0.78,
        
        Fraction < 0.15 ~ pie_number_size * 0.90,
        
        TRUE ~ pie_number_size
      )
    )
  
  pie_domain_labels <- pie_domain_labels %>%
    dplyr::mutate(
      
      Label_Size = dplyr::case_when(
        
        Fraction < 0.05 ~ pie_number_size * 0.60,
        
        Fraction < 0.10 ~ pie_number_size * 0.78,
        
        Fraction < 0.15 ~ pie_number_size * 0.90,
        
        TRUE ~ pie_number_size
      )
    )
  
  # 左侧蛋白质名称左对齐
  
  rank_max <- max(
    rows$n_paths
  )
  
  protein_name_x <- rank_xmin + 0.20
  
  rank_line_start <- rank_xmin + 1.55
  
  rank_line_end <- rank_xmax -
    rank_right_padding -
    rank_label_offset
  
  rank_points <- rows %>%
    dplyr::mutate(
      
      x_name = protein_name_x,
      
      x_start = rank_line_start,
      
      x_end = rank_line_start +
        (
          rank_line_end -
            rank_line_start
        ) *
        n_paths / rank_max,
      
      x_label = rank_xmax -
        rank_right_padding
    )
  
  # 交替行背景
  
  bands <- rows %>%
    dplyr::filter(
      row_id %% 2 == 0
    ) %>%
    dplyr::transmute(
      
      ymin = y - 0.48,
      
      ymax = y + 0.48
    )
  
  # 三个区域的标题
  
  headers <- data.frame(
    
    Label = c(
      "Mediator ranking",
      "Fatty acids linked\nthrough each mediator",
      "Body-composition\noutcome profile"
    ),
    
    xmin = c(
      rank_xmin,
      fa_xmin,
      domain_xmin
    ),
    
    xmax = c(
      rank_xmax,
      fa_xmax,
      domain_xmax
    ),
    
    xtext = c(
      (rank_xmin + rank_xmax) / 2,
      fa_center_x,
      domain_center_x
    ),
    
    Fill = c(
      "#A99BC5",
      "#DFC18A",
      "#A8C6A7"
    ),
    
    stringsAsFactors = FALSE
  )
  
  header_ymin <- n_proteins + 0.69
  
  header_ymax <- n_proteins + 1.48
  
  header_ycenter <- (
    header_ymin + header_ymax
  ) / 2
  
  # 图例仅显示实际绘制的类别，并在各自饼图下方排列
  legend_start_y <- 0.50 - legend_gap
  
  if (is.null(domain_legend_start_x)) {
    domain_legend_start_x <- domain_xmin + 0.15
  }
  
  # 根据导出尺寸估计文字宽度，避免图例跨入相邻区域
  legend_label_width <- function(labels) {
    grDevices::pdf(file = NULL)
    on.exit(grDevices::dev.off(), add = TRUE)
    vapply(labels, function(label) {
      g <- grid::textGrob(
        label,
        gp = grid::gpar(fontsize = legend_text_size * 72.27 / 25.4)
      )
      grid::convertWidth(grid::grobWidth(g), "mm", valueOnly = TRUE)
    }, numeric(1)) / 18
  }
  
  fa_text_width <- legend_label_width(fa_used)
  key_half_width <- legend_key_size / 36
  fa_left <- if (is.null(fa_legend_start_x)) {
    fa_xmin + 0.08
  } else {
    max(fa_xmin + 0.08, fa_legend_start_x)
  }
  fa_right <- fa_xmax - 0.08
  fa_available_width <- fa_right - fa_left
  
  if (fa_available_width <= 0) {
    stop("脂肪酸图例起始位置超出脂肪酸区域。")
  }
  
  # 优先维持两行；空间不足时自动减少列数、增加行数
  target_ncol <- max(1L, ceiling(length(fa_used) / fa_legend_nrow))
  
  for (ncol_try in seq.int(target_ncol, 1L)) {
    col_id <- (seq_along(fa_used) - 1L) %% ncol_try
    col_text_width <- vapply(seq_len(ncol_try) - 1L, function(j) {
      max(fa_text_width[col_id == j])
    }, numeric(1))
    col_width <- key_half_width + legend_text_offset + col_text_width
    col_gap <- 0.12
    block_width <- sum(col_width) + col_gap * (ncol_try - 1L)
    if (block_width <= fa_available_width || ncol_try == 1L) break
  }
  
  if (block_width > fa_available_width) {
    warning("脂肪酸图例文字较长，请增大 fa_panel_width 或减小 legend_text_size。")
  }
  
  fa_legend_ncol <- ncol_try
  if (fa_legend_ncol > 1L) {
    extra_gap <- min(
      max(0, (fa_available_width - block_width) / (fa_legend_ncol - 1L)),
      max(0, fa_legend_col_spacing - max(col_width) - col_gap)
    )
    col_gap <- col_gap + extra_gap
  }
  block_width <- sum(col_width) + col_gap * (fa_legend_ncol - 1L)
  block_left <- fa_left + max(0, (fa_available_width - block_width) / 2)
  col_x <- block_left + key_half_width + c(0, head(cumsum(col_width + col_gap), -1))
  
  fa_key <- data.frame(
    Exposure = fa_used,
    Col = (seq_along(fa_used) - 1L) %% fa_legend_ncol,
    Row = (seq_along(fa_used) - 1L) %/% fa_legend_ncol,
    stringsAsFactors = FALSE
  )
  fa_key$x <- col_x[fa_key$Col + 1L]
  fa_key$y <- legend_start_y - legend_row_spacing * fa_key$Row
  fa_key$Fill <- unname(fa_palette[fa_key$Exposure])
  
  # 只保留Top N蛋白质饼图中路径数大于0的体成分类别
  domain_used <- names(domain_palette)[
    names(domain_palette) %in%
      outcome_counts$Outcome_Domain[outcome_counts$Count > 0]
  ]
  domain_labels <- c(
    "Fat" = "Fat",
    "BoneMuscle" = "Bone & Skeletal muscle",
    "Ratios" = "Ratios"
  )
  
  domain_key <- data.frame(
    Label = unname(domain_labels[domain_used]),
    Fill = unname(domain_palette[domain_used]),
    x = rep(domain_legend_start_x, length(domain_used)),
    y = legend_start_y - legend_row_spacing * (seq_along(domain_used) - 1L),
    stringsAsFactors = FALSE
  )
  
  # 自动计算底部图例所需空间
  
  y_lower <- min(
    
    min(fa_key$y) - 0.25,
    
    min(domain_key$y) - 0.25,
    
    -0.50
  )
  
  y_upper <- header_ymax + 0.12
  
  # 正式绘图
  
  p <- ggplot2::ggplot() +
    
    ggplot2::geom_rect(
      
      data = bands,
      
      ggplot2::aes(
        
        xmin = 0.02,
        
        xmax = plot_xmax,
        
        ymin = ymin,
        
        ymax = ymax
      ),
      
      fill = alternating_row_colour,
      
      colour = NA
    ) +
    
    ggplot2::geom_segment(
      
      data = rows,
      
      ggplot2::aes(
        
        x = rank_xmin,
        
        xend = plot_xmax,
        
        y = y - 0.49,
        
        yend = y - 0.49
      ),
      
      colour = "#EDF1F3",
      
      linewidth = 0.27
    ) +
    
    ggplot2::annotate(
      
      "segment",
      
      x = first_separator,
      
      xend = first_separator,
      
      y = 0.49,
      
      yend = n_proteins + 0.52,
      
      colour = "#DCE6EC",
      
      linewidth = 0.55
    ) +
    
    ggplot2::annotate(
      
      "segment",
      
      x = second_separator,
      
      xend = second_separator,
      
      y = 0.49,
      
      yend = n_proteins + 0.52,
      
      colour = "#DCE6EC",
      
      linewidth = 0.55
    ) +
    
    ggplot2::geom_text(
      
      data = rank_points,
      
      ggplot2::aes(
        
        x = x_name,
        
        y = y,
        
        label = Mediator
      ),
      
      hjust = 0,
      
      vjust = 0.5,
      
      size = protein_text_size,
      
      fontface = "bold",
      
      colour = "#294252"
    ) +
    
    ggplot2::geom_segment(
      
      data = rank_points,
      
      ggplot2::aes(
        
        x = x_start,
        
        xend = x_end,
        
        y = y,
        
        yend = y
      ),
      
      colour = "#C8D6DF",
      
      linewidth = 1.1,
      
      lineend = "round"
    ) +
    
    ggplot2::geom_point(
      
      data = rank_points,
      
      ggplot2::aes(
        
        x = x_end,
        
        y = y
      ),
      
      shape = 21,
      
      size = 4.5,
      
      stroke = 0.6,
      
      fill = rank_colour,
      
      colour = "white"
    ) +
    
    ggplot2::geom_text(
      
      data = rank_points,
      
      ggplot2::aes(
        
        x = x_label,
        
        y = y,
        
        label = n_paths
      ),
      
      hjust = 0,
      
      vjust = 0.5,
      
      fontface = "bold",
      
      size = 3.0,
      
      colour = "#294252"
    ) +
    
    ggplot2::geom_polygon(
      
      data = pie_fatty,
      
      ggplot2::aes(
        
        x = x,
        
        y = y,
        
        group = Piece,
        
        fill = Fill
      ),
      
      colour = "white",
      
      linewidth = 0.28
    ) +
    
    ggplot2::geom_text(
      
      data = pie_fatty_labels,
      
      ggplot2::aes(
        
        x = x,
        
        y = y,
        
        label = Label,
        
        size = Label_Size
      ),
      
      hjust = 0.5,
      
      vjust = 0.5,
      
      colour = pie_number_colour,
      
      fontface = pie_number_fontface,
      
      show.legend = FALSE
    ) +
    
    ggplot2::geom_polygon(
      
      data = pie_domains,
      
      ggplot2::aes(
        
        x = x,
        
        y = y,
        
        group = Piece,
        
        fill = Fill
      ),
      
      colour = "white",
      
      linewidth = 0.32
    ) +
    
    ggplot2::geom_text(
      
      data = pie_domain_labels,
      
      ggplot2::aes(
        
        x = x,
        
        y = y,
        
        label = Label,
        
        size = Label_Size
      ),
      
      hjust = 0.5,
      
      vjust = 0.5,
      
      colour = pie_number_colour,
      
      fontface = pie_number_fontface,
      
      show.legend = FALSE
    ) +
    
    ggplot2::geom_rect(
      
      data = headers,
      
      ggplot2::aes(
        
        xmin = xmin,
        
        xmax = xmax,
        
        ymin = header_ymin,
        
        ymax = header_ymax,
        
        fill = Fill
      ),
      
      colour = "white",
      
      linewidth = 0.45
    ) +
    
    ggplot2::geom_text(
      
      data = headers,
      
      ggplot2::aes(
        
        x = xtext,
        
        y = header_ycenter,
        
        label = Label
      ),
      
      hjust = 0.5,
      
      vjust = 0.5,
      
      size = header_text_size,
      
      lineheight = 0.95,
      
      fontface = "bold",
      
      colour = "#294252"
    ) +
    
    ggplot2::geom_point(
      
      data = fa_key,
      
      ggplot2::aes(
        
        x = x,
        
        y = y,
        
        colour = Fill
      ),
      
      shape = 15,
      
      size = legend_key_size
    ) +
    
    ggplot2::geom_text(
      
      data = fa_key,
      
      ggplot2::aes(
        
        x = x + legend_text_offset,
        
        y = y,
        
        label = Exposure
      ),
      
      hjust = 0,
      
      vjust = 0.5,
      
      size = legend_text_size,
      
      colour = "#48616D"
    ) +
    
    ggplot2::geom_point(
      
      data = domain_key,
      
      ggplot2::aes(
        
        x = x,
        
        y = y,
        
        colour = Fill
      ),
      
      shape = 15,
      
      size = legend_key_size
    ) +
    
    ggplot2::geom_text(
      
      data = domain_key,
      
      ggplot2::aes(
        
        x = x + legend_text_offset,
        
        y = y,
        
        label = Label
      ),
      
      hjust = 0,
      
      vjust = 0.5,
      
      size = legend_text_size,
      
      colour = "#48616D"
    ) +
    
    ggplot2::scale_fill_identity() +
    
    ggplot2::scale_colour_identity() +
    
    ggplot2::scale_size_identity() +
    
    ggplot2::coord_fixed(
      
      ratio = 1,
      
      xlim = c(
        -0.05,
        plot_xmax + 0.10
      ),
      
      ylim = c(
        y_lower,
        y_upper
      ),
      
      expand = FALSE,
      
      clip = "off"
    ) +
    
    ggplot2::labs(
      
      title = title,
      
      subtitle = NULL,
      
      caption = NULL
    ) +
    
    ggplot2::theme_void(
      base_size = base_size
    ) +
    
    ggplot2::theme(
      
      plot.background = ggplot2::element_rect(
        
        fill = "white",
        
        colour = NA
      ),
      
      plot.title = ggplot2::element_text(
        
        size = base_size + 6,
        
        face = "bold",
        
        colour = "#1D3545",
        
        hjust = 0,
        
        margin = ggplot2::margin(
          b = 8
        )
      ),
      
      plot.caption = ggplot2::element_blank(),
      
      plot.margin = ggplot2::margin(
        
        t = 8,
        
        r = 12,
        
        b = 6,
        
        l = 8
      )
    )
  
  # 自动计算导出图片尺寸
  
  recommended_width <- max(
    
    6,
    
    (plot_xmax + 0.15) * 0.76 + 0.30
  )
  
  recommended_height <- max(
    
    6,
    
    (y_upper - y_lower) * 0.76 +
      ifelse(
        is.null(title),
        0.25,
        0.65
      )
  )
  
  return(
    list(
      
      plot = p,
      
      protein_summary =
        protein_summary,
      
      fatty_acid_membership =
        fa_membership,
      
      fatty_acid_path_counts =
        fa_path_counts,
      
      outcome_domain_counts =
        outcome_counts,
      
      fatty_acid_pie_labels =
        pie_fatty_labels,
      
      outcome_pie_labels =
        pie_domain_labels,
      
      fatty_acid_legend =
        fa_key,
      
      outcome_legend =
        domain_key,
      
      pathway_count_check =
        pathway_count_check,
      
      unclassified_outcomes =
        unclassified_outcomes,
      
      significance_column =
        sig_col,
      
      recommended_width =
        recommended_width,
      
      recommended_height =
        recommended_height
    )
  )
}


named_overlap_plot <- plot_mediator_named_fatty_acids(
  
  data = med_plot_final,
  
  fdr_cutoff = 0.05,
  
  top_n_proteins = 10,
  
  min_significant_associations = 2,
  
  fatty_acid_order = c(
    "C22:6 n-3",
    "C18:2 n-6",
    "n3PUFA",
    "n6PUFA",
    "SFA",
    "MUFA",
    "PUFA",
    "n6PUFA/n3PUFA",
    "PUFA/MUFA"
  ),
  
  rank_colour = "#D27A86",
  
  alternating_row_colour = "#F3F7F9",
  
  base_size = 11,
  
  pie_radius = 0.43,
  
  pie_number_size = 2.8,
  
  pie_number_colour = "white",
  
  pie_number_radius = 0.65,
  
  pie_number_fontface = "bold",
  
  rank_panel_width = 4.60,
  
  fa_panel_width = 2.60,
  
  domain_panel_width = 2.60,
  
  panel_gap = 0.16,
  
  header_text_size = 3.3,
  
  protein_text_size = 3.45,
  
  legend_text_size = 2.75,
  
  legend_gap = 0.30,
  
  legend_row_spacing = 0.32,
  
  fa_legend_nrow = 2,
  
  fa_legend_col_spacing = 1.75,
  
  fa_legend_start_x = NULL,
  
  domain_legend_start_x = NULL,
  
  legend_key_size = 2.8,
  
  legend_text_offset = 0.20,
  
  title = NULL
)


print(
  named_overlap_plot$protein_summary,
  n = Inf
)


print(
  named_overlap_plot$pathway_count_check,
  n = Inf
)


ggplot2::ggsave(
  
  filename = "GNHS_mediator_pie_profiles.png",
  
  plot = named_overlap_plot$plot,
  
  width = named_overlap_plot$recommended_width,
  
  height = named_overlap_plot$recommended_height,
  
  units = "in",
  
  dpi = 600,
  
  bg = "white",
  
  limitsize = FALSE
)
####中介效应导出数据####
med_plot_final_output <- read_excel("D:/OneDrive/Papers/2.1 中老年人骨量肌肉和脂肪酸/Output/med_FA_protein_DXA_all_GNHS_FDRall.xlsx",sheet=1)
med_plot_final_output <- med_plot_final_output[med_plot_final_output$Prop_mediated >0,]
med_plot_final_output <- med_plot_final_output[,c("Exposure","Mediator","Outcome","ACME" ,"ACME_CI_low","ACME_CI_high", "ACME_P", "ACME_FDR","Prop_mediated")]

med_plot_final <- med_plot_final_output %>%
  mutate(
    Mediator = Mediator %>%
      str_remove("_fill_log2_z$")
  ) 

med_plot_final <- recode_F0F3_FA(
  data = med_plot_final,
  predictor_col = "Exposure",
  set_factor = TRUE,
  order_direction =  "reverse"
)

med_plot_final <- recode_AUC_Bone_enhanced(
  data = med_plot_final,
  outcome_col = "Outcome"
)

med_plot_final <- med_plot_final %>%
  filter(
    !is.na(Prop_mediated),
    Prop_mediated > 0
  ) %>%
  mutate(
    # 转换为百分比并保留1位小数
    Prop_mediated = format_fixed(
      Prop_mediated * 100,
      digits = 1
    ),
    
    # ACME及其95%置信区间保留4位小数
    across(
      c(
        ACME,
        ACME_CI_low,
        ACME_CI_high
      ),
      ~ format_fixed(.x, digits = 4)
    ),
    
    # P值和FDR保留3位小数
    across(
      c(
        ACME_P,
        ACME_FDR
      ),
      format_p_value
    )
  )

writexl::write_xlsx(med_plot_final, path = "med_plot_final_output_GNHS.xlsx")
####三个队列中介一起可视化####

#**********************GNHS
med_GNHS <- read_excel("D:/OneDrive/Papers/2.1 中老年人骨量肌肉和脂肪酸/Output/med_FA_protein_DXA_FDR_GNHS.xlsx",sheet=1)
med_GNHS <- med_GNHS[med_GNHS$Prop_mediated >0,]

med_plot_GNHS <- med_GNHS %>%
  mutate(
    Protein = Mediator %>%
      str_remove("_fill_log2_z$") 
  ) 

med_plot_GNHS <- recode_F0F3_FA(
  data = med_plot_GNHS,
  predictor_col = "Exposure",
  set_factor = TRUE,
  order_direction =  "forward"
)

med_plot_GNHS <- recode_AUC_Bone_enhanced(
  data = med_plot_GNHS,
  outcome_col = "Outcome"
)
med_plot_GNHS_filter <- med_plot_GNHS[,c("Gender", "Outcome_type", "Exposure", "Protein", "Outcome", "N", "ACME", "ACME_CI_low", "ACME_CI_high", "ACME_P", "Prop_mediated","ACME_FDR", "ACME_significance")]
med_plot_GNHS_filter$Cohort <- "GNHS"
#**********************G1
med_G1 <- read_excel("D:/OneDrive/Papers/2.1 中老年人骨量肌肉和脂肪酸/Output/med_FA_protein_DXA_FDR_G1.xlsx",sheet=1)
med_G1 <- med_G1[med_G1$Prop_mediated > 0,]

med_plot_G1 <- med_G1 %>%
  mutate(
    Protein = Mediator %>%
      str_remove("_F9_z$")
  )

med_plot_G1 <- recode_fatty_G1(
  med_plot_G1,
  "Exposure"
)

med_plot_G1 <- recode_outcome_G1(
  med_plot_G1,
  "Outcome"
)
med_plot_G1_filter <- med_plot_G1[,c("Gender", "Outcome_type", "Exposure", "Protein", "Outcome", "N", "ACME", "ACME_CI_low", "ACME_CI_high", "ACME_P", "Prop_mediated", "ACME_FDR", "ACME_significance")]
med_plot_G1_filter$Cohort <- "ALSPAC-G1"
#**********************G0
med_G0 <- read_excel("D:/OneDrive/Papers/2.1 中老年人骨量肌肉和脂肪酸/Output/med_FA_protein_DXA_FDR_G0_FOM2.xlsx",sheet=1)
med_G0 <- med_G0[med_G0$Prop_mediated >0,]

med_plot_G0 <- med_G0 %>%
  mutate(
    Protein = Mediator %>%
      str_remove("_FOM1_z$")
  )

med_plot_G0 <- recode_fatty_G0(
  med_plot_G0,
  "Exposure"
)

med_plot_G0<- recode_outcome_G0(
  med_plot_G0,
  "Outcome"
)

med_plot_G0_filter <- med_plot_G0[,c("Gender", "Outcome_type", "Exposure", "Protein", "Outcome", "N", "ACME", "ACME_CI_low", "ACME_CI_high", "ACME_P", "Prop_mediated", "ACME_FDR","ACME_significance")]
med_plot_G0_filter$Cohort <- "ALSPAC-G0"
#**********************合并
med_plot_filter <- rbind(med_plot_G1_filter, med_plot_G0_filter, med_plot_GNHS_filter)
med_plot_filter_data1 <- med_plot_filter[med_plot_filter$Outcome_type %in% c("Lean/BMD") ,]
med_plot_filter_data2 <- med_plot_filter[med_plot_filter$Outcome_type %in% c("LeanFatRatio") ,]


med_forest_overall <- plot_mediation_forest_all2(
  
  data = med_plot_filter_data1,
  
  # 总体人群结果
  analysis_mode = "overall",
  
  # 只显示FDR < 0.05的结果
  fdr_cutoff = 0.05,
  show_only_sig = TRUE,
  
  # Prop_mediated原始值为0–1
  prop_is_percent = FALSE,
  
  # 同一队列、同一脂肪酸、相同结局仅显示第一行
  outcome_once = FALSE,
  
  # 总体人群统一使用一种颜色
  overall_colour = "#3F7185",
  
  output_file =
    "D:/OneDrive/Papers/2.1 中老年人骨量肌肉和脂肪酸/Output/FA_protein_DXA_mediation_overall.pdf",
  
  width = 15,
  height = NULL,
  dpi = 600
)


####验证中介分析####
library(dplyr)
library(mediation)

# 1. 指定一个暴露、一个中介、一个结局
# x <- "F0RBC18_2_z"
# m <- "C3_fill_log2_z"
# y <- "ANDROID_PFAT_z"

x <- "F0PUFA_MUFA_z"
m <- "APOA1_fill_log2_z"
y <- "AGRatio_z"

# 2. 指定两套不同的混杂因素

# FA → Protein
cov_M <- c(setdiff(Covariates_all_FADXA_F3_lean, "WBTOT_FAT"),"BMI")

# FA + Protein → DXA
# 因为这里结局 WBTOT_PFAT_z 属于 Y_fat
cov_Y <- Covariates_all_FADXA_F3_fat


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
dat_test <- data_analyse_med_all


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
####*******中介效应-炎症中介******####
####脂肪酸&炎症因子####
X <- paste0(F0_common_cols, "_z")
Y <- paste0(c("MCP1_F0_log2", "IL6_F0_log2", "IL1beta_F0_log2", "TNFalpha_F0_log2", "CRP_F0_log2"), "_z")

FA_inflammatory_results_female <- process_glm(X, Y, data_analyse_med_female, covariates = c(setdiff(Covariates_female_FADXA_F3_lean, c("WBTOT_FAT","Phase_group")),"BMI"), 0)
FA_inflammatory_results_female <- FA_inflammatory_results_female %>%
  group_by(Predictor) %>%
  mutate(
    P_FDR = p.adjust(
      P_value,
      method = "fdr"
    )
  ) %>%
  ungroup()

a <- data_analyse_med_male[complete.cases(data_analyse_med_male),]
# 因为Disease_F0取值都为0，所以不能作为混杂
FA_inflammatory_results_male <- process_glm(X, Y, data_analyse_med_male, covariates = c(setdiff(Covariates_male_FADXA_F3_lean, c("WBTOT_FAT","Phase_group","Disease_F0")),"BMI"), 1)
FA_inflammatory_results_male <- FA_inflammatory_results_male %>%
  group_by(Predictor) %>%
  mutate(
    P_FDR = p.adjust(
      P_value,
      method = "fdr"
    )
  ) %>%
  ungroup()

FA_inflammatory_results <- rbind(FA_inflammatory_results_female, FA_inflammatory_results_male)
FA_inflammatory_results_sig <- FA_inflammatory_results[FA_inflammatory_results$P_FDR < 0.05,]
####*****************Lmer:F234血清脂肪酸&体成分*****************####
####Lmer：合并数据集+数据前处理####
data_list <- list(DXA_long_final, Metabolites_target_long, Oil_long)
DXA_age_met <- data_list %>% purrr::reduce(dplyr::inner_join, by = c("ID","Times"))
DXA_age_met <- DXA_age_met[complete.cases(DXA_age_met),]
serum_analyse2 <- merge(Cov_F0_final, DXA_age_met, by = "ID")
colnames(serum_analyse2)
serumFA_sta <- serum_analyse2[,c("ID", "Times","Sex_F0",  "LA_ALA_ratio", "AA_EPA_DHA_ratio")]
writexl::write_xlsx(serumFA_sta, path = "serumFA_sta.xlsx")


serum_analyse2_female <- serum_analyse2[serum_analyse2$Sex_F0 == 0,]
serum_analyse2_male <- serum_analyse2[serum_analyse2$Sex_F0 == 1,]

# 计算每一个ID都有四次随访的观测量
id_complete <- serum_analyse2 %>%
  distinct(ID, Times) %>%
  group_by(ID) %>%
  summarise(
    n_times = n_distinct(Times),
    .groups = "drop"
  ) %>%
  filter(n_times == 3)
#*************************Log2转换
# Var <- setdiff(colnames(Metabolites_target_long),c("ID","Times"))
# serum_analyse2_all <- serum_analyse2 %>%
#   mutate(across(all_of(Var), ~ log2(.+ 1e-6)))
# serum_analyse2_female <- serum_analyse2[serum_analyse2$Sex_F0 == 0,] %>%
#   mutate(across(all_of(Var), ~ log2(.+ 1e-6)))
# serum_analyse2_male <- serum_analyse2[serum_analyse2$Sex_F0 == 1,] %>%
#   mutate(across(all_of(Var), ~ log2(.+ 1e-6)))
#*************************标准化
var <- c(setdiff(colnames(Metabolites_target_long),c("ID","Times")),setdiff(colnames(DXA_long_final),c("ID","Times","Age")))
serum_analyse2_all <- scale_columns(serum_analyse2, var)
serum_analyse2_female <- scale_columns(serum_analyse2_female, var)
serum_analyse2_male <- scale_columns(serum_analyse2_male, var)

# 总体标准化，结局按性别标准化
var1 <- c(setdiff(colnames(Metabolites_target_long),c("ID","Times")))
var2 <- c(setdiff(colnames(DXA_long_final),c("ID","Times","Age")))
serum_analyse2_all_nosex <- scale_columns(serum_analyse2, var1)
serum_analyse2_all_nosex <- scale_columns_group(serum_analyse2_all_nosex, var2, "Sex_F0")
####Lmer-总体####
X <- c("LA_ALA_ratio_z" ,"AA_EPA_DHA_ratio_z" )
Y_fat <- c("WBTOT_PFAT_z" , "TRUNK_PFAT_z", "ANDROID_PFAT_z", "GYNOID_PFAT_z","AGRatio_z", "FMI_z")
Y_lean1 <- c("WBTOT_BMD_z", "TOT_BMD_z", "HTOT_BMD_z", "NECK_BMD_z", "ASM_z", "ASMI_z")
Y_lean2 <- c("ASM_FM_z","BMC_FM_z", "LeanFatRatio_z")


serum_lmer_results2_fat_all <- process_lmer(X, Y_fat, serum_analyse2_all_nosex, Covariates_all_lmer_fat, 2)
serum_lmer_results2_lean_all <- rbind(process_lmer(X, Y_lean1, serum_analyse2_all_nosex, Covariates_all_lmer_lean, 2),
                                         process_lmer(X, Y_lean2, serum_analyse2_all_nosex, setdiff(Covariates_all_lmer_lean, "WBTOT_FAT"), 2)
)
####可视化-总体####
plot_data_serum <- rbind(serum_lmer_results2_fat_all, serum_lmer_results2_lean_all)

plot_data_serum <- recode_AUC_Bone_enhanced(plot_data_serum, "Outcome")
plot_data_serum <- recode_fatty_target(plot_data_serum, "Predictor")
writexl::write_xlsx(plot_data_serum, path = "plot_data_serum_GNHS.xlsx")


p_overall <- plot_forest_elegant_gender(
  data = plot_data_serum,
  
  x_title = NULL,
  
  title = "GNHS: Fatty acids (serum) & body composition (F2-4)",
  
  analysis_mode = "overall",
  
  overall_color = "#2F6F89",
  
  predictor_order = NULL,
  
  facet_ncol = 5,
  point_size = 2.6,
  
  show_legend = FALSE,
  show_title = TRUE
)


ggsave(
  filename = "GNHS_serumRBC_sup.png",
  plot = p_overall,
  width = 16,
  height = 6,
  units = "in",
  dpi = 600,
  bg = "white",
  limitsize = FALSE
)

writexl::write_xlsx(plot_data_serum, path = "plot_data_serum.xlsx")
####验证lmer####
x <- "AA_EPA_DHA_ratio_z"
y <- "ASMI_z"

formula_text <- paste(
  y, "~",
  x, "+",
  paste(Covariates_male_lmer_lean, collapse = " + "),
  "+ (1|ID)"
)
formula_full <- as.formula(formula_text)

model <- lmer(formula_full,data = serum_analyse2_male)
summary(model)
####*****************其他分析*****************####
####Table1a####
# Table1a_data <- merge(Cov_F0_final, DXA_wide[,c("ID","F1WBTOT_FAT","F2WBTOT_FAT","F3WBTOT_FAT","F4WBTOT_FAT",
#                                              "F1WBTOT_LEAN","F2WBTOT_LEAN","F3WBTOT_LEAN","F4WBTOT_LEAN")], by = "ID")
# # Table1a_data <- dplyr::left_join(Table1a_data,Age_wide[,c("ID","F1age","F2age","F3age","F4age")], by = "ID")
# 
# data_list <- list(Table1a_data, Age_wide[,c("ID","F1age","F2age","F3age","F4age")], Height, Weight)
# Table1a_data <- data_list %>% purrr::reduce(dplyr::left_join, by = "ID")
# 
# Table1a_data <- Table1a_data[Table1a_data$ID %in% unique(data_analyse3$ID),]
# Table1a_data$WBTOT_FAT_mean <- rowMeans(Table1a_data[, c("F1WBTOT_FAT","F2WBTOT_FAT","F3WBTOT_FAT","F4WBTOT_FAT")], na.rm = TRUE)
# Table1a_data <- Table1a_data %>%
#   mutate(across(c(WBTOT_FAT_mean, F1WBTOT_FAT, F2WBTOT_FAT, F3WBTOT_FAT, F4WBTOT_FAT,
#                   F1WBTOT_LEAN, F2WBTOT_LEAN, F3WBTOT_LEAN, F4WBTOT_LEAN
#                   ),
#                 ~ .x * 0.001))
# 
# Table1a <- descrTable(Sex_F0 ~ Age_F0+F1age+F2age+F3age+F4age+
#                         身高_F1 + 身高_F2 + 身高_F3 + 身高_F4 +
#                         体重_F1 + 体重_F2 + 体重_F3 + 体重_F4 +
#                         F1WBTOT_FAT+F2WBTOT_FAT+F3WBTOT_FAT+F4WBTOT_FAT+
#                         F1WBTOT_LEAN+F2WBTOT_LEAN+F3WBTOT_LEAN+F4WBTOT_LEAN+
#                         Met_mean+Energy_mean+
#                         Smoke_F0+Alcohol_F0+Tea_F0+Calcium_F0+Vitamin_F0+Oil_sup_follow+Disease_F0+Fracture_F0+Estrogen_F0+Menopause_F0,
#                       data = Table1a_data ,method =NA,show.all = TRUE)#show.all = TRUE :显示all
# export2word(Table1a, file='Table1a.docx')


data_analyse3_des <- merge(data_analyse3, Height_long, by.x = c("ID","Times"), by.y = c("ID","Followup"))
data_list <- list(data_analyse3_des, Height[,c("ID","身高_F0")], Weight[,c("ID","体重_F0")])
data_analyse3_des <- data_list %>% purrr::reduce(dplyr::left_join, by = "ID")
colnames(data_analyse3_des)
data_analyse3_des <- data_analyse3_des %>%
  mutate(across(c(WBTOT_FAT,WBTOT_LEAN
                  ),
                ~ .x * 0.001))


data_analyse3_des_unique <- data_analyse3_des %>%
  distinct(ID, .keep_all = TRUE)

formula_text <- paste("~",paste(c("Age_F0","Sex_F0","身高_F0","体重_F0","Met_mean","Energy_mean","Smoke_F0","Alcohol_F0","Tea_F0","Calcium_F0","Vitamin_F0","Oil_sup_follow","Disease_F0", "Estrogen_F0","Menopause_F0"), collapse = " + "))
Table1a <- descrTable(as.formula(formula_text),data = data_analyse3_des_unique,method = NA,show.all = TRUE)
export2word(Table1a, file = "Table1a.docx")


formula_text1 <- paste("~",paste(c( "Estrogen_F0","Menopause_F0"), collapse = " + "))
Table1a <- descrTable(as.formula(formula_text1),data = data_analyse3_des_unique[data_analyse3_des_unique$Sex_F0 == 0,],method = NA,show.all = TRUE)
export2word(Table1a, file = "Table1a_female.docx")

formula_text2 <- paste("~",paste(c("Age","Height","Weight","WBTOT_FAT","WBTOT_LEAN"), collapse = " + "))
Table1b <- descrTable(as.formula(formula_text2),data = data_analyse3_des[data_analyse3_des$Times == "F1",],method = NA,show.all = TRUE)
export2word(Table1b, file = "Table1b.docx")

Table1c <- descrTable(as.formula(formula_text2),data = data_analyse3_des[data_analyse3_des$Times == "F2",],method = NA,show.all = TRUE)
export2word(Table1c, file = "Table1c.docx")

Table1d <- descrTable(as.formula(formula_text2),data = data_analyse3_des[data_analyse3_des$Times == "F3",],method = NA,show.all = TRUE)
export2word(Table1d, file = "Table1d.docx")

Table1e <- descrTable(as.formula(formula_text2),data = data_analyse3_des[data_analyse3_des$Times == "F4",],method = NA,show.all = TRUE)
export2word(Table1e, file = "Table1e.docx")
####*****RBC脂肪酸*****####
F0_FAs_sta <- merge(Cov_F0_all[Cov_F0_all$ID %in% unique(data_analyse3$ID), c("ID","Sex_F0")], F0_FAs,  by = "ID")
a <- unique(data_analyse3$ID)
writexl::write_xlsx(F0_FAs_sta , path = "F0_FAs_sta.xlsx")
colnames(F0_FAs_sta)


F3_FAs_sta <- merge(Cov_F0_all[Cov_F0_all$ID %in% unique(data_analyse3$ID), c("ID","Sex_F0")], F3_FAs,  by = "ID")
a <- unique(data_analyse3$ID)
writexl::write_xlsx(F3_FAs_sta , path = "F3_FAs_sta.xlsx")
####可视化####
source("D:/OneDrive/Papers/2.1 中老年人骨量肌肉和脂肪酸/Code/analyse_FA_profiles.R")

result_FA <- analyse_FA_profiles(
  F0_FAs_sta = "F0_FAs_sta.xlsx",
  F3_FAs_sta = "F3_FAs_sta.xlsx",
  serumFA_sta = "serumFA_sta.xlsx",
  output_dir = "GNHS_FA_results",
  dpi = 600
)
####*****体成分统计描述*****####
Bone_sta <- DXA_long_final[DXA_long_final$ID %in% data_analyse3$ID,]
Bone_sta <- merge(Cov_F0_final[,c("ID","Sex_F0")], Bone_sta, by = "ID")
Bone_sta <- Bone_sta[complete.cases(Bone_sta),]
Bone_sta$ASM <- Bone_sta$ASM*0.001

a1 <- Bone_sta[Bone_sta$Times == "F1",]
a2 <- Bone_sta[Bone_sta$Times == "F2",]
a3 <- Bone_sta[Bone_sta$Times == "F3",]
a4 <- Bone_sta[Bone_sta$Times == "F4",]
setdiff(a1$ID, a3$ID)

# 1. 定义三类结局变量

fat_vars <- c(
  "WBTOT_PFAT",
  "TRUNK_PFAT",
  "ANDROID_PFAT",
  "GYNOID_PFAT",
  "AGRatio",
  "FMI"
)

bmd_vars <- c(
  "WBTOT_BMD",
  "Spine_BMD",
  "TOT_BMD",
  "HTOT_BMD",
  "NECK_BMD"
)

muscle_vars <- c(
  "ASM",
  "ASMI",
  "ASM_FM",
  "BMC_FM",
  "LeanFatRatio"
)

outcome_vars <- c(
  fat_vars,
  bmd_vars,
  muscle_vars
)


Bone_sta <- Bone_sta %>%
  mutate(
    Sex_F0 = case_when(
      as.character(Sex_F0) %in% c("0", "Female", "female") ~ "Female",
      as.character(Sex_F0) %in% c("1", "Male", "male")     ~ "Male",
      TRUE ~ as.character(Sex_F0)
    ),
    Sex_F0 = factor(
      Sex_F0,
      levels = c("Female", "Male")
    )
  )

bone_long <- Bone_sta %>%
  dplyr::select(
    ID,
    Sex_F0,
    Times,
    Age,
    all_of(outcome_vars)
  ) %>%
  pivot_longer(
    cols = all_of(outcome_vars),
    names_to = "Outcome",
    values_to = "Outcome_Value"
  ) %>%
  mutate(
    Outcome_Value = as.numeric(
      haven::zap_labels(Outcome_Value)
    ),
    
    Times = factor(
      Times,
      levels = c("F1", "F2", "F3", "F4")
    ),
    
    Outcome_Group = case_when(
      Outcome %in% fat_vars    ~ "Body Fat",
      Outcome %in% bmd_vars    ~ "Bone Mineral Density",
      Outcome %in% muscle_vars ~ "Skeletal Muscle",
      TRUE                     ~ NA_character_
    ),
    
    Outcome_Group = factor(
      Outcome_Group,
      levels = c(
        "Body Fat",
        "Bone Mineral Density",
        "Skeletal Muscle"
      )
    )
  )


# 6. 使用已经定义好的函数修改结局名称和顺序

bone_long <- recode_AUC_Bone_enhanced(
  data = bone_long,
  outcome_col = "Outcome"
)


# 7. 增加带单位的绘图标签

outcome_unit_mapping <- c(
  # 体脂指标
  "Whole Body Fat %" = "Whole Body Fat %",
  "Trunk Fat %" = "Trunk Fat %",
  "Android Fat %" = "Android Fat %",
  "Gynoid Fat %" = "Gynoid Fat %",
  "Android-to-Gynoid Fat Ratio" =
    "A/G Ratio",
  "Fat Mass Index" = "Fat Mass Index (kg/m²)",
  
  # 骨密度指标
  "Whole Body BMD" =
    "Whole Body BMD (g/cm²)",
  "Lumbar Spine BMD" =
    "Lumbar Spine BMD (g/cm²)",
  "Spine BMD" =
    "Spine BMD (g/cm²)",
  "Total Hip BMD" =
    "Total Hip BMD (g/cm²)",
  "Femoral Neck BMD" =
    "Femoral Neck BMD (g/cm²)",
  
  # 骨骼肌及瘦体重指标
  "ASM" =
    "ASM (kg)",
  "ASMI" =
    "ASMI (kg/m²)",
  "Appendicular Muscle-to-Fat Mass Ratio" =
    "ASM/FM Ratio",
  "Whole Body BMC-to-Fat Mass Ratio" =
    "BMC/FM Ratio",
  "Fat-Free-to-Fat Mass Ratio" =
    "FFM/FM Ratio"
)

# 获取原Outcome变量的既定顺序
outcome_original_levels <- levels(bone_long$Outcome)

# 生成对应的带单位标签顺序
outcome_display_levels <- dplyr::recode(
  outcome_original_levels,
  !!!outcome_unit_mapping,
  .default = outcome_original_levels
)

bone_long <- bone_long %>%
  mutate(
    Outcome_Display = dplyr::recode(
      as.character(Outcome),
      !!!outcome_unit_mapping,
      .default = as.character(Outcome)
    ),
    Outcome_Display = factor(
      Outcome_Display,
      levels = outcome_display_levels,
      ordered = TRUE
    )
  )

head(bone_long)
writexl::write_xlsx(bone_long , path = "DXA_sta_GNHS.xlsx")


# 8. 按性别、随访时间和结局计算描述性统计

bone_summary <- bone_long %>%
  filter(
    !is.na(Sex_F0),
    !is.na(Times),
    !is.na(Outcome),
    !is.na(Outcome_Display),
    !is.na(Outcome_Value)
  ) %>%
  group_by(
    Outcome_Group,
    Outcome,
    Outcome_Display,
    Sex_F0,
    Times
  ) %>%
  summarise(
    N = n(),
    Mean = mean(
      Outcome_Value,
      na.rm = TRUE
    ),
    SD = sd(
      Outcome_Value,
      na.rm = TRUE
    ),
    Median = median(
      Outcome_Value,
      na.rm = TRUE
    ),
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
    .groups = "drop"
  )

####体成分可视化####
# 体成分生命历程轨迹图
# 中位数折线 + 四分位间距
# 不等宽紧凑分面 + 性别图例 + DXA仪器图例


# 1. 加载R包

packages <- c(
  "readxl",
  "dplyr",
  "tidyr",
  "ggplot2",
  "stringr",
  "scales",
  "ggh4x"
)

for (pkg in packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg)
  }
}

library(readxl)
library(dplyr)
library(tidyr)
library(ggplot2)
library(stringr)
library(scales)
library(ggh4x)


# 2. 路径及基本参数

# 修改为三个Excel文件所在文件夹
data_dir <- "."

# 修改为图片导出文件夹
output_dir <- "."

if (!dir.exists(output_dir)) {
  dir.create(
    output_dir,
    recursive = TRUE
  )
}

output_png <- file.path(
  output_dir,
  "Figure_LifeCourse_Trajectory_compact.png"
)

output_pdf <- file.path(
  output_dir,
  "Figure_LifeCourse_Trajectory_compact.pdf"
)

fig_width  <- 18.5
fig_height <- 13.8
dpi_out    <- 600

# 每个性别、队列、访视和结局的最小样本量
min_n <- 20

# 每行最多容纳9个宽度单位
# 3个队列的结局占3格
# 2个队列的结局占2格
# 1个队列的结局占1格
row_capacity <- 9

# 横坐标字体大小
x_text_size <- 9.0


# 3. 配色

sex_colors <- c(
  "Female" = "#CB8075",
  "Male"   = "#3C8295"
)

instrument_colors <- c(
  "GE Lunar" = "#8569A8",
  "Hologic"  = "#4D9671"
)

instrument_border_colors <- c(
  "GE Lunar" = "#674F83",
  "Hologic"  = "#347554"
)

domain_fill <- c(
  "Fat"    = "#A99BC5",
  "Bone"   = "#DFC18A",
  "Muscle" = "#A8C6A7",
  "Ratios" = "#83BDB4"
)

domain_text <- c(
  "Fat"    = "#493860",
  "Bone"   = "#6B5025",
  "Muscle" = "#365B39",
  "Ratios" = "#285B53"
)

# 4. 自动查找数据文件

find_dxa_file <- function(data_dir, candidates) {
  
  candidate_paths <- file.path(
    data_dir,
    candidates
  )
  
  available <- candidate_paths[
    file.exists(candidate_paths)
  ]
  
  if (length(available) == 0) {
    stop(
      paste0(
        "找不到数据文件，请检查data_dir或文件名：\n",
        paste(candidate_paths, collapse = "\n")
      )
    )
  }
  
  available[1]
}


file_g1 <- find_dxa_file(
  data_dir,
  c(
    "DXA_sta_G1(2).xlsx",
    "DXA_sta_G1.xlsx",
    "DXA_sta_G1(1).xlsx"
  )
)

file_g0 <- find_dxa_file(
  data_dir,
  c(
    "DXA_sta_G0(4).xlsx",
    "DXA_sta_G0.xlsx",
    "DXA_sta_G0(3).xlsx",
    "DXA_sta_G0(2).xlsx",
    "DXA_sta_G0(1).xlsx"
  )
)

file_gnhs <- find_dxa_file(
  data_dir,
  c(
    "DXA_sta_GNHS(2).xlsx",
    "DXA_sta_GNHS.xlsx",
    "DXA_sta_GNHS(1).xlsx"
  )
)


# 5. 设置结局顺序

fat_outcomes <- c(
  "Whole Body Fat %",
  "Trunk Fat %",
  "Android Fat %",
  "Gynoid Fat %",
  "Fat Mass Index"
)

bone_outcomes <- c(
  "Whole Body BMD",
  "Whole Body Less Head BMD",
  "Spine BMD",
  "Lumbar Spine BMD",
  "Pelvis BMD",
  "Total Hip BMD",
  "Femoral Neck BMD"
)

muscle_outcomes <- c(
  "ASM",
  "ASMI"
)

ratio_outcomes <- c(
  "A/G Ratio",
  "BMC/FM Ratio",
  "ASM/FM Ratio",
  "FFM/FM Ratio"
)

outcome_order <- c(
  fat_outcomes,
  bone_outcomes,
  muscle_outcomes,
  ratio_outcomes
)


# 6. 统一结局名称

outcome_mapping <- c(
  "Whole Body Fat (%)" = "Whole Body Fat %",
  "Whole-body fat (%)" = "Whole Body Fat %",
  "Trunk Fat (%)" = "Trunk Fat %",
  "Android Fat (%)" = "Android Fat %",
  "Gynoid Fat (%)" = "Gynoid Fat %",
  
  "Android-to-Gynoid Fat Ratio" = "A/G Ratio",
  "Android-to-Gynoid Ratio" = "A/G Ratio",
  "Android/Gynoid Ratio" = "A/G Ratio",
  "A_G_ratio" = "A/G Ratio",
  
  "Fat Mass Index (kg/m²)" = "Fat Mass Index",
  "Fat Mass Index (kg/m2)" = "Fat Mass Index",
  "FMI" = "Fat Mass Index",
  
  "Whole Body BMD (g/cm²)" = "Whole Body BMD",
  "Whole Body BMD (g/cm2)" = "Whole Body BMD",
  
  "Total Body Less Head BMD" = "Whole Body Less Head BMD",
  "Total Body Less Head BMD (g/cm²)" = "Whole Body Less Head BMD",
  "Total Body Less Head BMD (g/cm2)" = "Whole Body Less Head BMD",
  
  "Spine BMD (g/cm²)" = "Spine BMD",
  "Spine BMD (g/cm2)" = "Spine BMD",
  
  "Lumbar Spine BMD (g/cm²)" = "Lumbar Spine BMD",
  "Lumbar Spine BMD (g/cm2)" = "Lumbar Spine BMD",
  
  "Pelvis BMD (g/cm²)" = "Pelvis BMD",
  "Pelvis BMD (g/cm2)" = "Pelvis BMD",
  
  "Total Hip BMD (g/cm²)" = "Total Hip BMD",
  "Total Hip BMD (g/cm2)" = "Total Hip BMD",
  
  "Femoral Neck BMD (g/cm²)" = "Femoral Neck BMD",
  "Femoral Neck BMD (g/cm2)" = "Femoral Neck BMD",
  
  "ASM (kg)" = "ASM",
  "Appendicular Skeletal Muscle Mass" = "ASM",
  "Appendicular Skeletal Muscle Mass (kg)" = "ASM",
  
  "ASMI (kg/m²)" = "ASMI",
  "ASMI (kg/m2)" = "ASMI",
  "Appendicular Skeletal Muscle Mass Index" = "ASMI",
  
  "Bone Mineral Content-to-Fat Mass Ratio" =
    "BMC/FM Ratio",
  
  "Appendicular Skeletal Muscle Mass-to-Fat Mass Ratio" =
    "ASM/FM Ratio",
  
  "Fat-Free-to-Fat Mass Ratio" =
    "FFM/FM Ratio",
  
  "Fat Free-to-Fat Mass Ratio" =
    "FFM/FM Ratio",
  
  "FatfreeFatRatio" =
    "FFM/FM Ratio"
)


standardize_outcome <- function(x) {
  
  x <- stringr::str_squish(
    as.character(x)
  )
  
  mapped <- unname(
    outcome_mapping[x]
  )
  
  ifelse(
    is.na(mapped),
    x,
    mapped
  )
}


# 7. 分面标题

# 两个或三个队列时不换行
outcome_labels_multi <- c(
  "Whole Body Fat %" =
    "Whole-body fat (%)",
  
  "Trunk Fat %" =
    "Trunk fat (%)",
  
  "Android Fat %" =
    "Android fat (%)",
  
  "Gynoid Fat %" =
    "Gynoid fat (%)",
  
  "Fat Mass Index" =
    "Fat mass index (kg/m²)",
  
  "Whole Body BMD" =
    "Whole-body BMD (g/cm²)",
  
  "Whole Body Less Head BMD" =
    "Whole-body less-head BMD (g/cm²)",
  
  "Spine BMD" =
    "Spine BMD (g/cm²)",
  
  "Lumbar Spine BMD" =
    "Lumbar spine BMD (g/cm²)",
  
  "Pelvis BMD" =
    "Pelvis BMD (g/cm²)",
  
  "Total Hip BMD" =
    "Total hip BMD (g/cm²)",
  
  "Femoral Neck BMD" =
    "Femoral neck BMD (g/cm²)",
  
  "ASM" =
    "Appendicular skeletal muscle mass (kg)",
  
  "ASMI" =
    "Appendicular skeletal muscle mass index (kg/m²)",
  
  "A/G Ratio" =
    "Android-to-Gynoid fat ratio",
  
  "BMC/FM Ratio" =
    "Bone mineral content-to-fat mass ratio",
  
  "ASM/FM Ratio" =
    "Appendicular skeletal muscle mass-to-fat mass ratio",
  
  "FFM/FM Ratio" =
    "Fat-free-to-fat mass ratio"
)


# 只有一个队列时，较长标题换行
outcome_labels_single <- c(
  "Whole Body Fat %" =
    "Whole-body fat (%)",
  
  "Trunk Fat %" =
    "Trunk fat (%)",
  
  "Android Fat %" =
    "Android fat (%)",
  
  "Gynoid Fat %" =
    "Gynoid fat (%)",
  
  "Fat Mass Index" =
    "Fat mass index\n(kg/m²)",
  
  "Whole Body BMD" =
    "Whole-body BMD\n(g/cm²)",
  
  "Whole Body Less Head BMD" =
    "Whole-body less-head\nBMD (g/cm²)",
  
  "Spine BMD" =
    "Spine BMD\n(g/cm²)",
  
  "Lumbar Spine BMD" =
    "Lumbar spine\nBMD (g/cm²)",
  
  "Pelvis BMD" =
    "Pelvis BMD\n(g/cm²)",
  
  "Total Hip BMD" =
    "Total hip BMD\n(g/cm²)",
  
  "Femoral Neck BMD" =
    "Femoral neck BMD\n(g/cm²)",
  
  "ASM" =
    "Appendicular skeletal muscle mass\n(kg)",
  
  "ASMI" =
    "Appendicular skeletal muscle mass\nindex (kg/m²)",
  
  "A/G Ratio" =
    "Android-to-Gynoid\nfat ratio",
  
  "BMC/FM Ratio" =
    "Bone mineral content-to-fat mass\nratio",
  
  "ASM/FM Ratio" =
    paste0(
      "Appendicular skeletal muscle mass-to-fat\n",
      "mass ratio"
    ),
  
  "FFM/FM Ratio" =
    "Fat-free-to-fat mass\nratio"
)


outcome_domain <- c(
  setNames(
    rep("Fat", length(fat_outcomes)),
    fat_outcomes
  ),
  
  setNames(
    rep("Bone", length(bone_outcomes)),
    bone_outcomes
  ),
  
  setNames(
    rep("Muscle", length(muscle_outcomes)),
    muscle_outcomes
  ),
  
  setNames(
    rep("Ratios", length(ratio_outcomes)),
    ratio_outcomes
  )
)


# 8. 读取ALSPAC G1

g1 <- readxl::read_excel(
  file_g1
) %>%
  transmute(
    ID = as.character(cidB4535),
    Cohort = "G1",
    Visit = as.character(Visit),
    Age = suppressWarnings(as.numeric(Age)),
    Sex = as.character(Sex),
    Outcome = as.character(Outcome),
    Value = suppressWarnings(as.numeric(Outcome_Value))
  )


# 9. 读取ALSPAC G0

g0 <- readxl::read_excel(
  file_g0
) %>%
  transmute(
    ID = as.character(cidB4535),
    Cohort = "G0",
    Visit = as.character(FOM),
    Age = suppressWarnings(as.numeric(Mage)),
    
    # ALSPAC G0全部为女性
    Sex = "Female",
    
    Outcome = as.character(Outcome),
    Value = suppressWarnings(as.numeric(Outcome_Value))
  )


# 10. 读取GNHS

gn_raw <- readxl::read_excel(
  file_gnhs
)

gn_outcome_col <- if (
  "Outcome_Display" %in% names(gn_raw)
) {
  "Outcome_Display"
} else {
  "Outcome"
}

gn <- gn_raw %>%
  transmute(
    ID = as.character(ID),
    Cohort = "GNHS",
    Visit = as.character(Times),
    Age = suppressWarnings(as.numeric(Age)),
    Sex = as.character(Sex_F0),
    Outcome = as.character(.data[[gn_outcome_col]]),
    Value = suppressWarnings(as.numeric(Outcome_Value))
  )


# 11. 合并和清洗

dxa <- bind_rows(
  g1,
  g0,
  gn
) %>%
  mutate(
    Outcome = standardize_outcome(Outcome),
    
    Sex = case_when(
      tolower(str_trim(Sex)) %in% c(
        "female",
        "f",
        "woman",
        "women",
        "2"
      ) ~ "Female",
      
      tolower(str_trim(Sex)) %in% c(
        "male",
        "m",
        "man",
        "men",
        "1"
      ) ~ "Male",
      
      TRUE ~ NA_character_
    )
  ) %>%
  filter(
    !is.na(ID),
    ID != "",
    !is.na(Visit),
    Visit != "",
    is.finite(Age),
    is.finite(Value),
    !is.na(Sex),
    Outcome %in% outcome_order
  )


# 12. G1和G0体脂比例转换为百分比

fat_percentage_outcomes <- c(
  "Whole Body Fat %",
  "Trunk Fat %",
  "Android Fat %",
  "Gynoid Fat %"
)

dxa <- dxa %>%
  group_by(
    Cohort,
    Outcome
  ) %>%
  mutate(
    ConversionFactor = if (
      first(Cohort) %in% c("G1", "G0") &&
      first(Outcome) %in% fat_percentage_outcomes &&
      median(Value, na.rm = TRUE) <= 1.1
    ) {
      100
    } else {
      1
    },
    
    Value = Value * ConversionFactor
  ) %>%
  ungroup() %>%
  dplyr::select(-ConversionFactor)


# 13. 检查重复记录

duplicates <- dxa %>%
  count(
    Cohort,
    ID,
    Visit,
    Outcome,
    name = "N_record"
  ) %>%
  filter(
    N_record > 1
  )

if (nrow(duplicates) > 0) {
  
  print(
    duplicates,
    n = 30
  )
  
  stop(
    "存在重复的ID-Visit-Outcome记录，请先检查数据。"
  )
}


# 14. 计算访视年龄和访视顺序

visit_map <- dxa %>%
  distinct(
    Cohort,
    ID,
    Visit,
    Age
  ) %>%
  group_by(
    Cohort,
    Visit
  ) %>%
  summarise(
    VisitAge = median(
      Age,
      na.rm = TRUE
    ),
    
    .groups = "drop"
  ) %>%
  mutate(
    CohortOrder = match(
      Cohort,
      c("G1", "G0", "GNHS")
    )
  ) %>%
  arrange(
    CohortOrder,
    VisitAge,
    Visit
  ) %>%
  group_by(
    Cohort
  ) %>%
  mutate(
    VisitIndex = row_number()
  ) %>%
  ungroup() %>%
  mutate(
    VisitKey = paste(
      Cohort,
      Visit,
      sep = "__"
    ),
    
    CohortLabel = recode(
      Cohort,
      "G1" = "ALSPAC G1",
      "G0" = "ALSPAC G0",
      "GNHS" = "GNHS"
    ),
    
    Instrument = if_else(
      Cohort == "GNHS",
      "Hologic",
      "GE Lunar"
    )
  )


visit_levels <- visit_map$VisitKey


axis_label_lookup <- setNames(
  paste0(
    visit_map$Visit,
    "\n",
    sprintf(
      "%.1f y",
      visit_map$VisitAge
    )
  ),
  visit_map$VisitKey
)


# 15. 计算中位数和四分位间距

dxa_summary <- dxa %>%
  group_by(
    Cohort,
    Visit,
    Sex,
    Outcome
  ) %>%
  summarise(
    N = n_distinct(ID),
    
    Median = median(
      Value,
      na.rm = TRUE
    ),
    
    Q1 = unname(
      quantile(
        Value,
        0.25,
        na.rm = TRUE
      )
    ),
    
    Q3 = unname(
      quantile(
        Value,
        0.75,
        na.rm = TRUE
      )
    ),
    
    MedianAge = median(
      Age,
      na.rm = TRUE
    ),
    
    .groups = "drop"
  ) %>%
  filter(
    N >= min_n
  ) %>%
  left_join(
    visit_map %>%
      dplyr::select(
        Cohort,
        Visit,
        VisitIndex,
        CohortOrder,
        VisitKey,
        CohortLabel,
        Instrument
      ),
    
    by = c(
      "Cohort",
      "Visit"
    )
  )


if (nrow(dxa_summary) == 0) {
  stop(
    "没有达到最小样本量要求的数据。"
  )
}


# 16. 生成动态分面标题

available_outcomes <- outcome_order[
  outcome_order %in% unique(dxa_summary$Outcome)
]


cohort_number_table <- dxa_summary %>%
  distinct(
    Outcome,
    Cohort
  ) %>%
  count(
    Outcome,
    name = "N_cohorts"
  )


cohort_count_lookup <- setNames(
  cohort_number_table$N_cohorts,
  cohort_number_table$Outcome
)


indicator_lookup <- setNames(
  vapply(
    available_outcomes,
    
    function(current_outcome) {
      
      current_n_cohorts <- unname(
        cohort_count_lookup[current_outcome]
      )
      
      if (
        length(current_n_cohorts) == 0 ||
        is.na(current_n_cohorts)
      ) {
        current_n_cohorts <- 1L
      }
      
      if (current_n_cohorts == 1L) {
        
        current_label <- unname(
          outcome_labels_single[current_outcome]
        )
        
      } else {
        
        current_label <- unname(
          outcome_labels_multi[current_outcome]
        )
      }
      
      if (
        length(current_label) == 0 ||
        is.na(current_label)
      ) {
        current_label <- current_outcome
      }
      
      current_label
    },
    
    FUN.VALUE = character(1)
  ),
  
  available_outcomes
)


facet_labels <- unname(
  indicator_lookup[available_outcomes]
)

facet_domains <- unname(
  outcome_domain[available_outcomes]
)

strip_fill_colors <- unname(
  domain_fill[facet_domains]
)

strip_text_colors <- unname(
  domain_text[facet_domains]
)


dxa_summary <- dxa_summary %>%
  mutate(
    Indicator = factor(
      unname(indicator_lookup[Outcome]),
      levels = facet_labels
    ),
    
    Sex = factor(
      Sex,
      levels = c("Female", "Male")
    ),
    
    Instrument = factor(
      Instrument,
      levels = c("GE Lunar", "Hologic")
    ),
    
    VisitKey = factor(
      VisitKey,
      levels = visit_levels
    )
  )


# 17. 每个分面的内部横轴布局

panel_visit_layout <- dxa_summary %>%
  distinct(
    Outcome,
    Cohort,
    CohortOrder,
    VisitIndex,
    VisitKey
  ) %>%
  arrange(
    factor(
      Outcome,
      levels = available_outcomes
    ),
    CohortOrder,
    VisitIndex
  ) %>%
  group_by(
    Outcome
  ) %>%
  mutate(
    PanelPosition = row_number()
  ) %>%
  ungroup()


# 队列名称位置
panel_cohort_header <- panel_visit_layout %>%
  group_by(
    Outcome,
    Cohort,
    CohortOrder
  ) %>%
  summarise(
    HeaderKey = as.character(
      VisitKey[
        ceiling(n() / 2)
      ]
    ),
    
    .groups = "drop"
  ) %>%
  mutate(
    HeaderKey = factor(
      HeaderKey,
      levels = visit_levels
    ),
    
    CohortLabel = recode(
      Cohort,
      "G1" = "ALSPAC G1",
      "G0" = "ALSPAC G0",
      "GNHS" = "GNHS"
    ),
    
    Instrument = if_else(
      Cohort == "GNHS",
      "Hologic",
      "GE Lunar"
    ),
    
    Indicator = factor(
      unname(indicator_lookup[Outcome]),
      levels = facet_labels
    )
  )


# 队列之间的分隔线位置
panel_cohort_ranges <- panel_visit_layout %>%
  group_by(
    Outcome,
    Cohort,
    CohortOrder
  ) %>%
  summarise(
    LastPosition = max(PanelPosition),
    .groups = "drop"
  )


panel_separators <- panel_cohort_ranges %>%
  group_by(
    Outcome
  ) %>%
  arrange(
    CohortOrder,
    .by_group = TRUE
  ) %>%
  filter(
    row_number() < n()
  ) %>%
  mutate(
    xintercept = LastPosition + 0.5,
    
    Indicator = factor(
      unname(indicator_lookup[Outcome]),
      levels = facet_labels
    )
  ) %>%
  ungroup()


# 18. 避免跨缺失访视连接

dxa_summary <- dxa_summary %>%
  group_by(
    Outcome,
    Cohort,
    Sex
  ) %>%
  arrange(
    VisitIndex,
    .by_group = TRUE
  ) %>%
  mutate(
    Segment = cumsum(
      c(
        TRUE,
        diff(VisitIndex) != 1
      )
    )
  ) %>%
  ungroup()


line_data <- dxa_summary %>%
  group_by(
    Outcome,
    Cohort,
    Sex,
    Segment
  ) %>%
  filter(
    n() >= 2
  ) %>%
  ungroup()


# 19. 根据队列数设置面板宽度

facet_width_data <- data.frame(
  Outcome = available_outcomes,
  FacetID = seq_along(available_outcomes),
  stringsAsFactors = FALSE
) %>%
  left_join(
    cohort_number_table,
    by = "Outcome"
  ) %>%
  mutate(
    N_cohorts = if_else(
      is.na(N_cohorts),
      1L,
      as.integer(N_cohorts)
    ),
    
    PanelWidth = pmin(
      pmax(N_cohorts, 1L),
      3L
    )
  )


strip_text_sizes <- case_when(
  facet_width_data$PanelWidth == 1L ~ 8.0,
  facet_width_data$PanelWidth == 2L ~ 8.8,
  TRUE ~ 10.0
)


# 20. 自动紧凑排列分面

make_compact_facet_design <- function(
    panel_widths,
    row_capacity = 9
) {
  
  number_panels <- length(panel_widths)
  
  placement <- vector(
    "list",
    number_panels
  )
  
  current_row <- 1L
  current_column <- 1L
  
  for (panel_id in seq_len(number_panels)) {
    
    current_width <- as.integer(
      panel_widths[panel_id]
    )
    
    if (
      current_column +
      current_width -
      1L >
      row_capacity
    ) {
      current_row <- current_row + 1L
      current_column <- 1L
    }
    
    end_column <- current_column +
      current_width -
      1L
    
    placement[[panel_id]] <- c(
      row = current_row,
      start = current_column,
      end = end_column
    )
    
    current_column <- end_column + 1L
  }
  
  number_rows <- max(
    vapply(
      placement,
      function(x) x["row"],
      numeric(1)
    )
  )
  
  design <- matrix(
    NA_integer_,
    nrow = number_rows,
    ncol = row_capacity
  )
  
  for (panel_id in seq_len(number_panels)) {
    
    current_place <- placement[[panel_id]]
    
    design[
      current_place["row"],
      current_place["start"]:current_place["end"]
    ] <- panel_id
  }
  
  used_columns <- which(
    colSums(!is.na(design)) > 0
  )
  
  design[
    ,
    seq_len(max(used_columns)),
    drop = FALSE
  ]
}


facet_design <- make_compact_facet_design(
  panel_widths = facet_width_data$PanelWidth,
  row_capacity = row_capacity
)


# 21. 纵坐标格式

format_y_axis <- function(x) {
  
  result <- ifelse(
    abs(x) < 10,
    
    formatC(
      x,
      format = "f",
      digits = 1
    ),
    
    formatC(
      x,
      format = "f",
      digits = 0
    )
  )
  
  result[
    result == "-0.0"
  ] <- "0.0"
  
  result
}


# 22. 绘图

p_final <- ggplot(
  dxa_summary,
  aes(
    x = VisitKey,
    y = Median
  )
) +
  
  # 首先用完整数据锁定各分面的横坐标顺序
  # 不会显示任何图形
  geom_blank() +
  
  # 队列分隔线
  geom_vline(
    data = panel_separators,
    
    aes(
      xintercept = xintercept
    ),
    
    inherit.aes = FALSE,
    colour = "#D7E1E6",
    linewidth = 0.55,
    linetype = "dashed"
  ) +
  
  # GE Lunar队列标签
  geom_label(
    data = panel_cohort_header %>%
      filter(
        Instrument == "GE Lunar"
      ),
    
    aes(
      x = HeaderKey,
      y = Inf,
      label = CohortLabel
    ),
    
    inherit.aes = FALSE,
    fill = instrument_colors[["GE Lunar"]],
    colour = "white",
    fontface = "bold",
    size = 3.2,
    label.size = 0,
    label.padding = unit(0.12, "lines"),
    label.r = unit(0.07, "lines"),
    vjust = 1.18,
    show.legend = FALSE
  ) +
  
  # Hologic队列标签
  geom_label(
    data = panel_cohort_header %>%
      filter(
        Instrument == "Hologic"
      ),
    
    aes(
      x = HeaderKey,
      y = Inf,
      label = CohortLabel
    ),
    
    inherit.aes = FALSE,
    fill = instrument_colors[["Hologic"]],
    colour = "white",
    fontface = "bold",
    size = 3.2,
    label.size = 0,
    label.padding = unit(0.12, "lines"),
    label.r = unit(0.07, "lines"),
    vjust = 1.18,
    show.legend = FALSE
  ) +
  
  # 四分位间距
  geom_ribbon(
    data = line_data,
    
    aes(
      ymin = Q1,
      ymax = Q3,
      fill = Sex,
      
      group = interaction(
        Outcome,
        Cohort,
        Sex,
        Segment
      )
    ),
    
    stat = "identity",
    alpha = 0.14,
    colour = NA,
    show.legend = FALSE
  ) +
  
  # 中位数折线
  geom_line(
    data = line_data,
    
    aes(
      colour = Sex,
      
      group = interaction(
        Outcome,
        Cohort,
        Sex,
        Segment
      )
    ),
    
    linewidth = 1.05,
    lineend = "round"
  ) +
  
  # 中位数点
  # 直接在真实数据中映射DXA仪器
  geom_point(
    aes(
      colour = Sex,
      shape = Instrument
    ),
    
    size = 2.25,
    stroke = 0.4,
    show.legend = TRUE
  ) +
  
  # 紧凑不等宽分面
  ggh4x::facet_manual(
    facets = vars(
      Indicator
    ),
    
    design = facet_design,
    
    scales = "free",
    
    axes = "all",
    
    remove_labels = "none",
    
    drop = TRUE,
    
    strip = ggh4x::strip_themed(
      background_x = ggh4x::elem_list_rect(
        fill = strip_fill_colors,
        colour = "#FFFFFF"
      ),
      
      text_x = ggh4x::elem_list_text(
        colour = strip_text_colors,
        face = "bold",
        size = strip_text_sizes,
        lineheight = 0.92
      )
    )
  ) +
  
  # 性别颜色
  scale_colour_manual(
    values = sex_colors,
    name = "Sex",
    
    breaks = c(
      "Female",
      "Male"
    ),
    
    labels = c(
      "Female",
      "Male"
    ),
    
    drop = FALSE
  ) +
  
  scale_fill_manual(
    values = sex_colors,
    guide = "none",
    drop = FALSE
  ) +
  
  # 两种仪器在实际图中均使用实心圆
  # 在图例中再覆盖为不同颜色的方块
  scale_shape_manual(
    values = c(
      "GE Lunar" = 16,
      "Hologic" = 16
    ),
    
    name = "DXA system",
    
    breaks = c(
      "GE Lunar",
      "Hologic"
    ),
    
    labels = c(
      "GE Lunar (ALSPAC G1/G0)",
      "Hologic (GNHS)"
    ),
    
    drop = FALSE
  ) +
  
  scale_x_discrete(
    labels = function(x) {
      
      unname(
        axis_label_lookup[
          as.character(x)
        ]
      )
    },
    
    drop = TRUE,
    
    # 不把缺失值转换成额外的离散类别
    na.translate = FALSE,
    
    expand = expansion(
      add = c(
        0.32,
        0.32
      )
    )
  ) +
  
  scale_y_continuous(
    breaks = scales::breaks_pretty(
      n = 4
    ),
    
    labels = format_y_axis,
    
    expand = expansion(
      mult = c(
        0.10,
        0.30
      )
    )
  ) +
  
  labs(
    title = NULL,
    subtitle = NULL,
    x = "Study visit (median age)",
    y = NULL,
    
    caption = NULL
      
  ) +
  
  # 顶部图例
  guides(
    colour = guide_legend(
      title = "Sex",
      direction = "horizontal",
      title.position = "top",
      title.hjust = 0.5,
      nrow = 1,
      byrow = TRUE,
      order = 1,
      
      override.aes = list(
        shape = 16,
        linetype = 1,
        linewidth = 1.2,
        size = 3.4,
        alpha = 1
      )
    ),
    
    shape = guide_legend(
      title = "DXA system",
      direction = "horizontal",
      title.position = "top",
      title.hjust = 0.5,
      nrow = 1,
      byrow = TRUE,
      order = 2,
      
      override.aes = list(
        shape = 22,
        size = 5.3,
        
        fill = unname(
          instrument_colors[
            c(
              "GE Lunar",
              "Hologic"
            )
          ]
        ),
        
        colour = unname(
          instrument_border_colors[
            c(
              "GE Lunar",
              "Hologic"
            )
          ]
        ),
        
        stroke = 0.70,
        alpha = 1
      )
    )
  ) +
  
  theme_minimal(
    base_size = 11,
    base_family = "sans"
  ) +
  
  theme(
    plot.background = element_rect(
      fill = "white",
      colour = NA
    ),
    
    panel.background = element_rect(
      fill = "white",
      colour = NA
    ),
    
    panel.border = element_rect(
      fill = NA,
      colour = "#DFE7EB",
      linewidth = 0.5
    ),
    
    panel.grid.major.x = element_blank(),
    
    panel.grid.major.y = element_line(
      colour = "#E7EDF0",
      linewidth = 0.42
    ),
    
    panel.grid.minor = element_blank(),
    
    strip.background = element_rect(
      colour = NA
    ),
    
    strip.text = element_text(
      face = "bold",
      hjust = 0.5,
      lineheight = 0.92,
      
      margin = margin(
        t = 5,
        b = 5,
        l = 3,
        r = 3
      )
    ),
    
    axis.text.x = element_text(
      size = x_text_size,
      face = "bold",
      colour = "#627682",
      angle = 45,
      hjust = 1,
      vjust = 1,
      lineheight = 0.90,
      margin = margin(t = 4)
    ),
    
    axis.text.y = element_text(
      size = 9.5,
      colour = "#556D78"
    ),
    
    axis.title.x = element_text(
      size = 14,
      face = "bold",
      colour = "#344E5B",
      margin = margin(t = 10)
    ),
    
    axis.ticks = element_blank(),
    
    panel.spacing.x = unit(
      0.70,
      "lines"
    ),
    
    panel.spacing.y = unit(
      1.05,
      "lines"
    ),
    
    # 图例整体布局
    legend.position = "top",
    legend.direction = "horizontal",
    legend.justification = "center",
    legend.box = "horizontal",
    legend.box.just = "center",
    
    legend.spacing.x = unit(
      22,
      "pt"
    ),
    
    legend.spacing.y = unit(
      2,
      "pt"
    ),
    
    legend.margin = margin(
      t = 0,
      r = 5,
      b = 7,
      l = 5
    ),
    
    legend.box.margin = margin(
      t = 0,
      r = 0,
      b = 6,
      l = 0
    ),
    
    # 图例不设置背景底色和外框
    legend.box.background = element_blank(),
    legend.background = element_blank(),
    legend.key = element_blank(),
    
    legend.title = element_text(
      size = 12,
      face = "bold",
      colour = "#304A57",
      hjust = 0.5,
      
      margin = margin(
        b = 3
      )
    ),
    
    legend.text = element_text(
      size = 11,
      face = "plain",
      colour = "#39535E"
    ),
    
    legend.key.width = unit(
      13,
      "mm"
    ),
    
    legend.key.height = unit(
      5.5,
      "mm"
    ),
    
    plot.caption = element_text(
      size = 8.4,
      colour = "#71848E",
      hjust = 0,
      lineheight = 1.15,
      margin = margin(t = 10)
    ),
    
    plot.margin = margin(
      t = 8,
      r = 10,
      b = 8,
      l = 10
    )
  )


# 23. 导出PNG

ggsave(
  filename = output_png,
  plot = p_final,
  width = fig_width,
  height = fig_height,
  units = "in",
  dpi = dpi_out,
  bg = "white",
  limitsize = FALSE
)


# 24. 导出PDF

pdf_device <- if (
  capabilities("cairo")
) {
  grDevices::cairo_pdf
} else {
  grDevices::pdf
}

ggsave(
  filename = output_pdf,
  plot = p_final,
  width = fig_width,
  height = fig_height,
  units = "in",
  device = pdf_device,
  bg = "white",
  limitsize = FALSE
)
####体成分可视化2####
# 1. 加载R包

packages <- c(
  "readxl",
  "dplyr",
  "tidyr",
  "ggplot2",
  "patchwork",
  "stringr",
  "grid"
)

for (pkg in packages) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg)
  }
}

library(readxl)
library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)
library(stringr)
library(grid)


# 2. 参数

file_g1   <- "DXA_sta_G1.xlsx"
file_g0   <- "DXA_sta_G0.xlsx"
file_gnhs <- "DXA_sta_GNHS.xlsx"

output_png <- "DXA_WholeBody_Composition_bySex_refined.png"
output_pdf <- "DXA_WholeBody_Composition_bySex_refined.pdf"

fig_width  <- 16
fig_height <- 4.5
dpi_out    <- 600

# 每个性别、队列和访视的最小样本量
min_n <- 30

# 柱子宽度
bar_width <- 0.72


# 3. 配色

composition_cols <- c(
  "Fat mass" = "#A99BC5",
  "Lean soft tissue mass" = "#DFC18A",
  "Bone mineral content" = "#A8C6A7"
)

cohort_cols <- c(
  "ALSPAC G1" = "#C2B8D8",
  "ALSPAC G0" = "#F0E0BC",
  "GNHS" = "#E8F0EA"
)

fill_cols <- c(
  composition_cols,
  cohort_cols
)


# 4. 辅助函数

pick_col <- function(df, candidates) {
  
  hit <- candidates[
    candidates %in% names(df)
  ]
  
  if (length(hit) == 0) {
    stop(
      paste0(
        "缺少变量：",
        paste(
          candidates,
          collapse = " / "
        )
      )
    )
  }
  
  hit[1]
}


recode_sex <- function(x) {
  
  x <- str_trim(
    as.character(x)
  )
  
  case_when(
    tolower(x) %in% c(
      "female",
      "f",
      "0",
      "2",
      "woman",
      "women"
    ) ~ "Female",
    
    tolower(x) %in% c(
      "male",
      "m",
      "1",
      "man",
      "men"
    ) ~ "Male",
    
    TRUE ~ NA_character_
  )
}


# 5. 数据读取函数

read_dxa <- function(file, cohort) {
  
  dat <- read_excel(file)
  
  if (cohort == "G1") {
    
    out <- dat %>%
      transmute(
        ID = as.character(
          cidB4535
        ),
        
        Cohort = "G1",
        
        Visit = as.character(
          Visit
        ),
        
        Age = suppressWarnings(
          as.numeric(Age)
        ),
        
        Sex = recode_sex(
          Sex
        ),
        
        Outcome = str_squish(
          as.character(Outcome)
        ),
        
        Value = suppressWarnings(
          as.numeric(Outcome_Value)
        )
      )
    
  } else if (cohort == "G0") {
    
    out <- dat %>%
      transmute(
        ID = as.character(
          cidB4535
        ),
        
        Cohort = "G0",
        
        Visit = as.character(
          FOM
        ),
        
        Age = suppressWarnings(
          as.numeric(Mage)
        ),
        
        # ALSPAC G0全部为女性
        Sex = "Female",
        
        Outcome = str_squish(
          as.character(Outcome)
        ),
        
        Value = suppressWarnings(
          as.numeric(Outcome_Value)
        )
      )
    
  } else if (cohort == "GNHS") {
    
    sex_col <- pick_col(
      dat,
      c(
        "Sex_F0",
        "Sex",
        "Gender"
      )
    )
    
    outcome_col <- pick_col(
      dat,
      c(
        "Outcome_Display",
        "Outcome"
      )
    )
    
    out <- dat %>%
      transmute(
        ID = as.character(
          ID
        ),
        
        Cohort = "GNHS",
        
        Visit = as.character(
          Times
        ),
        
        Age = suppressWarnings(
          as.numeric(Age)
        ),
        
        Sex = recode_sex(
          .data[[sex_col]]
        ),
        
        Outcome = str_squish(
          as.character(
            .data[[outcome_col]]
          )
        ),
        
        Value = suppressWarnings(
          as.numeric(Outcome_Value)
        )
      )
    
  } else {
    
    stop(
      "cohort必须为G1、G0或GNHS。"
    )
  }
  
  out
}


# 6. 合并三个队列的数据

dxa_all <- bind_rows(
  read_dxa(
    file_g1,
    "G1"
  ),
  
  read_dxa(
    file_g0,
    "G0"
  ),
  
  read_dxa(
    file_gnhs,
    "GNHS"
  )
)


# 7. 提取FFM/FM Ratio和BMC/FM Ratio

ratio_data <- dxa_all %>%
  filter(
    Outcome %in% c(
      "FFM/FM Ratio",
      "BMC/FM Ratio"
    ),
    
    !is.na(ID),
    ID != "",
    
    !is.na(Cohort),
    
    !is.na(Visit),
    Visit != "",
    
    !is.na(Sex),
    
    is.finite(Age),
    is.finite(Value)
  )


# 检查性别、队列和结局覆盖情况
print(
  ratio_data %>%
    count(
      Cohort,
      Sex,
      Outcome
    ),
  n = Inf
)


if (nrow(ratio_data) == 0) {
  stop(
    "未提取到FFM/FM Ratio和BMC/FM Ratio数据。"
  )
}


# 8. 检查重复记录

duplicates <- ratio_data %>%
  count(
    Cohort,
    ID,
    Visit,
    Outcome,
    name = "N_record"
  ) %>%
  filter(
    N_record > 1
  )


if (nrow(duplicates) > 0) {
  
  print(
    duplicates,
    n = 20
  )
  
  stop(
    "存在重复的ID-Visit-Outcome记录。"
  )
}


# 9. 获取每个个体在相应访视的年龄

age_data <- ratio_data %>%
  group_by(
    Cohort,
    Sex,
    ID,
    Visit
  ) %>%
  summarise(
    Age = median(
      Age,
      na.rm = TRUE
    ),
    
    .groups = "drop"
  )


# 10. 将两个比值配对为宽数据

ratio_wide <- ratio_data %>%
  dplyr::select(
    Cohort,
    Sex,
    ID,
    Visit,
    Outcome,
    Value
  ) %>%
  pivot_wider(
    id_cols = c(
      Cohort,
      Sex,
      ID,
      Visit
    ),
    
    names_from = Outcome,
    values_from = Value
  ) %>%
  left_join(
    age_data,
    by = c(
      "Cohort",
      "Sex",
      "ID",
      "Visit"
    )
  )


required_vars <- c(
  "FFM/FM Ratio",
  "BMC/FM Ratio"
)


if (!all(required_vars %in% names(ratio_wide))) {
  stop(
    "缺少FFM/FM Ratio或BMC/FM Ratio。"
  )
}


# 11. 个体层面计算三种体成分的相对构成

comp_individual <- ratio_wide %>%
  filter(
    is.finite(Age),
    
    is.finite(
      `FFM/FM Ratio`
    ),
    
    is.finite(
      `BMC/FM Ratio`
    ),
    
    `FFM/FM Ratio` > 0,
    
    `BMC/FM Ratio` >= 0,
    
    `BMC/FM Ratio` <=
      `FFM/FM Ratio`
  ) %>%
  mutate(
    # 脂肪质量占总体重的比例
    Fat_pct =
      100 /
      (
        1 +
          `FFM/FM Ratio`
      ),
    
    # 骨矿物质含量占总体重的比例
    BMC_pct =
      100 *
      `BMC/FM Ratio` /
      (
        1 +
          `FFM/FM Ratio`
      ),
    
    # 软组织瘦体质量占总体重的比例
    Lean_pct =
      100 *
      (
        `FFM/FM Ratio` -
          `BMC/FM Ratio`
      ) /
      (
        1 +
          `FFM/FM Ratio`
      )
  )


if (nrow(comp_individual) == 0) {
  stop(
    "没有有效的个体配对数据。"
  )
}


# 12. 检查三个组成部分是否合计为100%

comp_individual <- comp_individual %>%
  mutate(
    Total_pct =
      Fat_pct +
      Lean_pct +
      BMC_pct
  )


stopifnot(
  all(
    abs(
      comp_individual$Total_pct -
        100
    ) <
      1e-6
  )
)


# 13. 按性别、队列和访视汇总
#
# MedianAge在女性和男性中分别计算。
# 因此，同一队列同一访视的女性和男性中位年龄可以不同。

comp_sum <- comp_individual %>%
  group_by(
    Sex,
    Cohort,
    Visit
  ) %>%
  summarise(
    N = n_distinct(
      ID
    ),
    
    MedianAge = median(
      Age,
      na.rm = TRUE
    ),
    
    Fat_pct = mean(
      Fat_pct,
      na.rm = TRUE
    ),
    
    Lean_pct = mean(
      Lean_pct,
      na.rm = TRUE
    ),
    
    BMC_pct = mean(
      BMC_pct,
      na.rm = TRUE
    ),
    
    .groups = "drop"
  ) %>%
  filter(
    N >= min_n,
    is.finite(MedianAge)
  )


# 检查汇总结果
print(
  comp_sum %>%
    arrange(
      Sex,
      Cohort,
      MedianAge
    ),
  n = Inf
)


# 14. 定义女性和男性各自的访视位置

female_map <- bind_rows(
  tibble(
    Cohort = "G1",
    Visit = c(
      "F9",
      "F11",
      "TF2",
      "TF3",
      "TF4",
      "F24"
    ),
    X = 1:6
  ),
  
  tibble(
    Cohort = "G0",
    Visit = c(
      "FOM1",
      "FOM2",
      "FOM3",
      "FOM4"
    ),
    X = 8:11
  ),
  
  tibble(
    Cohort = "GNHS",
    Visit = c(
      "F1",
      "F2",
      "F3",
      "F4"
    ),
    X = 13:16
  )
)


male_map <- bind_rows(
  tibble(
    Cohort = "G1",
    Visit = c(
      "F9",
      "F11",
      "TF2",
      "TF3",
      "TF4",
      "F24"
    ),
    X = 1:6
  ),
  
  tibble(
    Cohort = "GNHS",
    Visit = c(
      "F1",
      "F2",
      "F3",
      "F4"
    ),
    X = 9:12
  )
)


# 15. 绘制单个性别图

make_plot_sex <- function(sex_now) {
  
  map_now <- if (sex_now == "Female") {
    female_map
  } else {
    male_map
  }
  
  
  df <- comp_sum %>%
    filter(
      Sex == sex_now
    ) %>%
    inner_join(
      map_now,
      by = c(
        "Cohort",
        "Visit"
      )
    ) %>%
    mutate(
      # 横坐标第一行为访视名称
      # 第二行为该性别的中位年龄
      VisitLabel = paste0(
        Visit,
        "\n",
        sprintf(
          "%.1f y",
          MedianAge
        )
      )
    ) %>%
    arrange(
      X
    )
  
  
  if (nrow(df) == 0) {
    stop(
      sex_now,
      "没有有效数据。"
    )
  }
  
  
  # 三种构成的堆叠高度
  plot_long <- bind_rows(
    
    df %>%
      transmute(
        Cohort,
        Visit,
        X,
        Component = "Fat mass",
        Ymin = 0,
        Ymax = Fat_pct
      ),
    
    df %>%
      transmute(
        Cohort,
        Visit,
        X,
        Component =
          "Lean soft tissue mass",
        Ymin = Fat_pct,
        Ymax =
          Fat_pct +
          Lean_pct
      ),
    
    df %>%
      transmute(
        Cohort,
        Visit,
        X,
        Component =
          "Bone mineral content",
        Ymin =
          Fat_pct +
          Lean_pct,
        Ymax = 100
      )
  )
  
  
  # 根据实际存在的队列生成顶部标题
  header_df <- df %>%
    group_by(
      Cohort
    ) %>%
    summarise(
      Xmin =
        min(X) -
        0.40,
      
      Xmax =
        max(X) +
        0.40,
      
      Xmid =
        mean(
          range(X)
        ),
      
      .groups = "drop"
    ) %>%
    mutate(
      Label = recode(
        Cohort,
        G1 = "ALSPAC G1",
        G0 = "ALSPAC G0",
        GNHS = "GNHS"
      )
    ) %>%
    arrange(
      Xmid
    )
  
  
  # 自动计算不同队列之间的分隔线位置
  if (nrow(header_df) > 1) {
    
    separator_x <- (
      head(
        header_df$Xmax,
        -1
      ) +
        tail(
          header_df$Xmin,
          -1
        )
    ) / 2
    
  } else {
    
    separator_x <- numeric(0)
  }
  
  
  # 横坐标标签
  x_breaks <- df %>%
    distinct(
      X,
      VisitLabel
    ) %>%
    arrange(
      X
    )
  
  
  p <- ggplot() +
    
    # 横向参考线
    geom_hline(
      yintercept = seq(
        0,
        100,
        25
      ),
      colour = "#E3EAED",
      linewidth = 0.45
    ) +
    
    # 队列分隔线
    geom_vline(
      xintercept = separator_x,
      colour = "#D3DDE2",
      linewidth = 0.7,
      linetype = "dashed"
    ) +
    
    # 堆叠体成分
    geom_rect(
      data = plot_long,
      
      aes(
        xmin =
          X -
          bar_width / 2,
        
        xmax =
          X +
          bar_width / 2,
        
        ymin = Ymin,
        ymax = Ymax,
        fill = Component
      ),
      
      colour = "white",
      linewidth = 0.25
    ) +
    
    # 顶部队列标题背景
    geom_rect(
      data = header_df,
      
      aes(
        xmin = Xmin,
        xmax = Xmax,
        ymin = 105,
        ymax = 110,
        fill = Label
      ),
      
      show.legend = FALSE,
      colour = NA
    ) +
    
    # 顶部队列名称
    geom_text(
      data = header_df,
      
      aes(
        x = Xmid,
        y = 107.5,
        label = Label
      ),
      
      fontface = "bold",
      colour = "#344D5A",
      size = 4
    ) +
    
    scale_fill_manual(
      values = fill_cols,
      
      breaks = names(
        composition_cols
      ),
      
      name = NULL
    ) +
    
    scale_x_continuous(
      breaks = x_breaks$X,
      labels = x_breaks$VisitLabel,
      
      limits = c(
        min(map_now$X) - 0.60,
        max(map_now$X) + 0.60
      ),
      
      expand = c(
        0,
        0
      )
    ) +
    
    scale_y_continuous(
      breaks = seq(
        0,
        100,
        25
      ),
      
      labels = function(x) {
        paste0(
          x,
          "%"
        )
      },
      
      limits = c(
        0,
        112
      ),
      
      expand = c(
        0,
        0
      )
    ) +
    
    labs(
      title = sex_now,
      x = NULL,
      
      y = if (
        sex_now == "Female"
      ) {
        "Proportion of whole-body DXA mass"
      } else {
        NULL
      }
    ) +
    
    theme_minimal(
      base_size = 12
    ) +
    
    theme(
      plot.background = element_rect(
        fill = "white",
        colour = NA
      ),
      
      panel.background = element_rect(
        fill = "white",
        colour = NA
      ),
      
      panel.grid = element_blank(),
      
      panel.border = element_rect(
        fill = NA,
        colour = "#AAB9C2",
        linewidth = 0.95
      ),
      
      axis.ticks.x = element_blank(),
      
      axis.ticks.y = element_line(
        colour = "#8798A2",
        linewidth = 0.4
      ),
      
      # 访视名称和年龄显示为两行
      axis.text.x = element_text(
        size = 8.3,
        face = "bold",
        colour = "#425967",
        angle = 0,
        hjust = 0.5,
        vjust = 1,
        lineheight = 0.98,
        margin = margin(
          t = 8
        )
      ),
      
      axis.text.y = element_text(
        size = 10,
        colour = "#526874"
      ),
      
      axis.title.y = element_text(
        size = 15,
        face = "bold",
        colour = "#344D5A",
        margin = margin(
          r = 10
        )
      ),
      
      plot.title = element_text(
        size = 15,
        face = "bold",
        hjust = 0.5,
        colour = "#243C49",
        margin = margin(
          b = 8
        )
      ),
      
      legend.position = "top",
      legend.justification = "left",
      
      legend.text = element_text(
        size = 10.5,
        colour = "#344D5A"
      ),
      
      legend.key.width = unit(
        12,
        "mm"
      ),
      
      legend.key.height = unit(
        5,
        "mm"
      ),
      
      plot.margin = margin(
        t = 7,
        r = 7,
        b = 10,
        l = 7
      )
    )
  
  return(p)
}


# 16. 分别绘制女性和男性

p_female <- make_plot_sex(
  "Female"
)

p_male <- make_plot_sex(
  "Male"
)


# 17. 拼接为一张图

p_final <- (
  p_female +
    p_male +
    
    plot_layout(
      widths = c(
        1.35,
        1.05
      ),
      
      guides = "collect"
    ) +
    
    plot_annotation(
      title = NULL,
      subtitle = NULL,
      caption = NULL,
      
      theme = theme(
        plot.title = element_text(
          size = 21,
          face = "bold",
          colour = "#243C49",
          margin = margin(
            b = 5
          )
        ),
        
        plot.subtitle = element_text(
          size = 11.5,
          colour = "#71838D",
          margin = margin(
            b = 12
          )
        ),
        
        plot.caption = element_text(
          size = 9,
          colour = "#72848D",
          hjust = 0,
          margin = margin(
            t = 12
          )
        ),
        
        plot.background = element_rect(
          fill = "white",
          colour = NA
        )
      )
    )
) &
  theme(
    legend.position = "top",
    legend.justification = "left"
  )


# 18. 导出PNG

ggsave(
  filename = output_png,
  plot = p_final,
  width = fig_width,
  height = fig_height,
  units = "in",
  dpi = dpi_out,
  bg = "white",
  limitsize = FALSE
)
####******比较不同队列的结果******####
Compare_data_G1 <- read_excel(paste0(path_root, "2.1 中老年人骨量肌肉和脂肪酸/Output/lmer_results1_plotdata_G1.xlsx"))
Compare_data_G0 <- read_excel(paste0(path_root, "2.1 中老年人骨量肌肉和脂肪酸/Output/lmer_results1_plotdata_G0.xlsx"))
Compare_data_GNHS <- read_excel(paste0(path_root, "2.1 中老年人骨量肌肉和脂肪酸/Output/lmer_results1_plotdata_GNHS.xlsx"))

unique(Compare_data_GNHS$Outcome)
####可视化1####
suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(stringr)
  library(scales)
  library(grid)
})


plot_cross_population_all_fatty_acids <- function(
    data_G1,
    data_G0,
    data_GNHS,
    p_cutoff = 0.05,
    significance_column = "P_value",
    
    shared_predictor_order = c(
      "C22:6 n-3",
      "C18:2 n-6",
      "n3PUFA",
      "n6PUFA",
      "SFA",
      "MUFA",
      "PUFA",
      "n6PUFA/n3PUFA",
      "PUFA/MUFA"
    ),
    
    additional_predictors = c(
      "C22:0",
      "C18:1 n-9"
    ),
    
    outcome_order = NULL,
    
    cohort_shapes = c(
      "G1" = 24,
      "G0" = 22,
      "GNHS" = 21
    ),
    
    negative_colour = "#477D99",
    midpoint_colour = "#F7F8FA",
    positive_colour = "#C97968",
    beta_limit = NULL,
    
    point_size = 4.1,
    point_stroke = 0.58,
    cohort_dodge_width = 0.92,
    
    significant_alpha = 1,
    nonsignificant_alpha = 0.22,
    
    positive_frame_colour = "#D64545",
    negative_frame_colour = "#3B78A5",
    frame_width = 1.05,
    
    beta_legend_width = 4.2,
    
    g1_legend_size = 4.0,
    other_cohort_legend_size = 4.8,
    
    title = paste0(
      "Cross-population fatty acid–body composition associations"
    ),
    
    show_title = TRUE,
    
    output_file = NULL,
    width = NULL,
    height = NULL,
    dpi = 600
) {
  
  # 1. 检查必要变量
  
  required_cols <- c(
    "Predictor",
    "Outcome",
    "Estimate",
    significance_column
  )
  
  
  check_data <- function(
    data,
    data_name
  ) {
    
    missing_cols <- setdiff(
      required_cols,
      names(data)
    )
    
    if (length(missing_cols) > 0) {
      
      stop(
        data_name,
        " 缺少以下变量：",
        paste(
          missing_cols,
          collapse = ", "
        )
      )
    }
  }
  
  
  check_data(
    data_G1,
    "data_G1"
  )
  
  check_data(
    data_G0,
    "data_G0"
  )
  
  check_data(
    data_GNHS,
    "data_GNHS"
  )
  
  
  # 2. 标准化脂肪酸名称
  
  normalize_fatty_acid <- function(x) {
    
    x <- x %>%
      as.character() %>%
      str_squish() %>%
      
      str_replace_all(
        "：",
        ":"
      ) %>%
      
      str_replace_all(
        "[−–—]",
        "-"
      ) %>%
      
      str_replace_all(
        "\\s*/\\s*",
        "/"
      ) %>%
      
      str_replace_all(
        "n\\s*-\\s*",
        "n-"
      ) %>%
      
      str_replace_all(
        "^C([0-9]+):([0-9]+)\\s*n-([0-9]+)$",
        "C\\1:\\2 n-\\3"
      ) %>%
      
      str_replace_all(
        "^C([0-9]+)-([0-9]+)",
        "C\\1:\\2"
      )
    
    
    x <- case_when(
      
      str_detect(
        x,
        regex(
          "^n\\s*-?\\s*3\\s*PUFA$",
          ignore_case = TRUE
        )
      ) ~ "n3PUFA",
      
      str_detect(
        x,
        regex(
          "^n\\s*-?\\s*6\\s*PUFA$",
          ignore_case = TRUE
        )
      ) ~ "n6PUFA",
      
      str_detect(
        x,
        regex(
          paste0(
            "^n\\s*-?\\s*6\\s*PUFA/",
            "n\\s*-?\\s*3\\s*PUFA$"
          ),
          ignore_case = TRUE
        )
      ) ~ "n6PUFA/n3PUFA",
      
      str_to_upper(x) == "SFA" ~
        "SFA",
      
      str_to_upper(x) == "MUFA" ~
        "MUFA",
      
      str_to_upper(x) == "PUFA" ~
        "PUFA",
      
      str_to_upper(x) == "PUFA/MUFA" ~
        "PUFA/MUFA",
      
      TRUE ~ x
    )
    
    
    return(x)
  }
  
  
  # 3. 整理单个队列
  
  prepare_data <- function(
    data,
    cohort_name
  ) {
    
    result <- data %>%
      transmute(
        Cohort = cohort_name,
        
        Predictor = normalize_fatty_acid(
          Predictor
        ),
        
        Outcome = str_squish(
          as.character(Outcome)
        ),
        
        Estimate = suppressWarnings(
          as.numeric(Estimate)
        ),
        
        P_value_plot = suppressWarnings(
          as.numeric(
            .data[[significance_column]]
          )
        )
      ) %>%
      
      filter(
        !is.na(Predictor),
        Predictor != "",
        
        !is.na(Outcome),
        Outcome != "",
        
        is.finite(Estimate),
        is.finite(P_value_plot)
      )
    
    
    duplicate_cells <- result %>%
      count(
        Predictor,
        Outcome,
        name = "n"
      ) %>%
      
      filter(
        n > 1
      )
    
    
    if (nrow(duplicate_cells) > 0) {
      
      stop(
        cohort_name,
        " 中存在重复的 Predictor–Outcome 组合。",
        "请先处理性别、模型或随访分层。"
      )
    }
    
    
    return(result)
  }
  
  
  # 4. 合并三个队列
  
  all_data <- bind_rows(
    
    prepare_data(
      data_G1,
      "G1"
    ),
    
    prepare_data(
      data_G0,
      "G0"
    ),
    
    prepare_data(
      data_GNHS,
      "GNHS"
    )
  ) %>%
    
    mutate(
      Cohort = factor(
        Cohort,
        levels = c(
          "G1",
          "G0",
          "GNHS"
        )
      ),
      
      Significant = if_else(
        P_value_plot < p_cutoff,
        "P < 0.05",
        "P ≥ 0.05"
      ),
      
      Significant = factor(
        Significant,
        levels = c(
          "P < 0.05",
          "P ≥ 0.05"
        )
      )
    )
  
  
  if (nrow(all_data) == 0) {
    stop("没有可用于绘图的数据。")
  }
  
  
  # 5. 只保留三个队列均有的同名结局
  
  outcome_availability <- all_data %>%
    distinct(
      Outcome,
      Cohort
    ) %>%
    
    group_by(
      Outcome
    ) %>%
    
    summarise(
      Has_G1 = any(
        Cohort == "G1"
      ),
      
      Has_G0 = any(
        Cohort == "G0"
      ),
      
      Has_GNHS = any(
        Cohort == "GNHS"
      ),
      
      .groups = "drop"
    ) %>%
    
    mutate(
      Shared_by_all_three =
        Has_G1 &
        Has_G0 &
        Has_GNHS
    )
  
  
  shared_outcomes <- outcome_availability %>%
    filter(
      Shared_by_all_three
    ) %>%
    
    pull(
      Outcome
    )
  
  
  if (length(shared_outcomes) == 0) {
    
    stop(
      "没有在G1、G0和GNHS中均存在的同名结局。"
    )
  }
  
  
  # 6. 脂肪酸分面
  
  shared_all_label <-
    "Shared by G1, G0 and GNHS"
  
  additional_pair_label <-
    "Additional fatty acids measured in G1 and GNHS"
  
  
  shared_predictor_order <- unique(
    normalize_fatty_acid(
      shared_predictor_order
    )
  )
  
  
  additional_predictors <- unique(
    normalize_fatty_acid(
      additional_predictors
    )
  )
  
  
  predictor_availability <- all_data %>%
    distinct(
      Predictor,
      Cohort
    ) %>%
    
    group_by(
      Predictor
    ) %>%
    
    summarise(
      Has_G1 = any(
        Cohort == "G1"
      ),
      
      Has_G0 = any(
        Cohort == "G0"
      ),
      
      Has_GNHS = any(
        Cohort == "GNHS"
      ),
      
      .groups = "drop"
    ) %>%
    
    mutate(
      Predictor_group = case_when(
        
        Has_G1 &
          Has_G0 &
          Has_GNHS ~
          shared_all_label,
        
        Has_G1 &
          !Has_G0 &
          Has_GNHS ~
          additional_pair_label,
        
        TRUE ~ NA_character_
      )
    ) %>%
    
    filter(
      (
        Predictor_group ==
          shared_all_label &
          
          Predictor %in%
          shared_predictor_order
      ) |
        
        (
          Predictor_group ==
            additional_pair_label &
            
            Predictor %in%
            additional_predictors
        )
    )
  
  
  plot_data <- all_data %>%
    filter(
      Outcome %in%
        shared_outcomes
    ) %>%
    
    inner_join(
      predictor_availability %>%
        dplyr::select(
          Predictor,
          Predictor_group
        ),
      
      by = "Predictor"
    )
  
  
  # 7. 严格匹配每个脂肪酸–结局组合
  
  cell_availability <- plot_data %>%
    distinct(
      Predictor_group,
      Predictor,
      Outcome,
      Cohort
    ) %>%
    
    group_by(
      Predictor_group,
      Predictor,
      Outcome
    ) %>%
    
    summarise(
      Has_G1 = any(
        Cohort == "G1"
      ),
      
      Has_G0 = any(
        Cohort == "G0"
      ),
      
      Has_GNHS = any(
        Cohort == "GNHS"
      ),
      
      .groups = "drop"
    ) %>%
    
    mutate(
      Keep = case_when(
        
        Predictor_group ==
          shared_all_label ~
          Has_G1 &
          Has_G0 &
          Has_GNHS,
        
        Predictor_group ==
          additional_pair_label ~
          Has_G1 &
          !Has_G0 &
          Has_GNHS,
        
        TRUE ~ FALSE
      )
    ) %>%
    
    filter(
      Keep
    ) %>%
    
    dplyr::select(
      Predictor_group,
      Predictor,
      Outcome
    )
  
  
  plot_data <- plot_data %>%
    semi_join(
      cell_availability,
      
      by = c(
        "Predictor_group",
        "Predictor",
        "Outcome"
      )
    )
  
  
  if (nrow(plot_data) == 0) {
    
    stop(
      "没有满足严格跨队列比较条件的脂肪酸–结局组合。"
    )
  }
  
  
  # 8. 体成分结局分类
  
  fat_outcomes <- c(
    "Whole Body Fat %",
    "Trunk Fat %",
    "Android Fat %",
    "Gynoid Fat %",
    "A/G Ratio",
    "Android-to-Gynoid Fat Ratio",
    "Fat Mass Index"
  )
  
  
  bone_outcomes <- c(
    "Whole Body BMD",
    "Whole-body BMD",
    "Whole Body Less Head BMD",
    "Lumbar Spine BMD",
    "Spine BMD",
    "Pelvis BMD",
    "Total Hip BMD",
    "Femoral Neck BMD"
  )
  
  
  muscle_outcomes <- c(
    "ASM",
    "ASMI",
    "Appendicular Skeletal Muscle Mass",
    "Appendicular Skeletal Muscle Mass Index",
    "Whole Body Lean Index",
    "Whole Body Fat-Free Mass Index",
    "Whole Body LMI"
  )
  
  
  ratio_outcomes <- c(
    "BMC/FM Ratio",
    "ASM/FM Ratio",
    "FFM/FM Ratio",
    "Bone Mineral Content-to-Fat Mass Ratio",
    "Appendicular Skeletal Muscle Mass-to-Fat Mass Ratio",
    "Fat-Free-to-Fat Mass Ratio"
  )
  
  
  outcome_group_order <- c(
    "Fat",
    "Bone",
    "Muscle",
    "Ratios"
  )
  
  
  plot_data <- plot_data %>%
    mutate(
      Outcome_group = case_when(
        
        Outcome %in% fat_outcomes ~
          "Fat",
        
        Outcome %in% bone_outcomes ~
          "Bone",
        
        Outcome %in% muscle_outcomes ~
          "Muscle",
        
        Outcome %in% ratio_outcomes ~
          "Ratios",
        
        TRUE ~ NA_character_
      )
    )
  
  
  unknown_outcomes <- plot_data %>%
    filter(
      is.na(Outcome_group)
    ) %>%
    
    distinct(
      Outcome
    ) %>%
    
    pull(
      Outcome
    )
  
  
  if (length(unknown_outcomes) > 0) {
    
    stop(
      "以下结局尚未分类：",
      paste(
        unknown_outcomes,
        collapse = ", "
      )
    )
  }
  
  
  # 9. 锁定共有脂肪酸顺序
  
  shared_observed <- unique(
    plot_data$Predictor[
      plot_data$Predictor_group ==
        shared_all_label
    ]
  )
  
  
  additional_observed <- unique(
    plot_data$Predictor[
      plot_data$Predictor_group ==
        additional_pair_label
    ]
  )
  
  
  shared_final_order <- shared_predictor_order[
    shared_predictor_order %in%
      shared_observed
  ]
  
  
  additional_final_order <- additional_predictors[
    additional_predictors %in%
      additional_observed
  ]
  
  
  if (length(shared_final_order) == 0) {
    
    stop(
      "指定的9种共有脂肪酸在数据中均未匹配到。"
    )
  }
  
  
  # 关键：
  # 左侧直接强制使用1、2、3……9
  # 右侧使用101、102，避免两个分面的位置互相干扰
  predictor_layout <- bind_rows(
    
    tibble(
      Predictor_group = rep(
        shared_all_label,
        length(shared_final_order)
      ),
      
      Predictor = shared_final_order,
      
      Panel_order = seq_along(
        shared_final_order
      ),
      
      X_position = seq_along(
        shared_final_order
      )
    ),
    
    tibble(
      Predictor_group = rep(
        additional_pair_label,
        length(additional_final_order)
      ),
      
      Predictor = additional_final_order,
      
      Panel_order = seq_along(
        additional_final_order
      ),
      
      X_position =
        100 +
        seq_along(
          additional_final_order
        )
    )
  )
  
  
  # 10. 结局顺序
  
  default_outcome_order <- c(
    fat_outcomes,
    bone_outcomes,
    muscle_outcomes,
    ratio_outcomes
  )
  
  
  observed_outcomes <- unique(
    plot_data$Outcome
  )
  
  
  if (is.null(outcome_order)) {
    outcome_order <- default_outcome_order
  }
  
  
  final_outcome_order <- unique(
    c(
      outcome_order[
        outcome_order %in%
          observed_outcomes
      ],
      
      setdiff(
        observed_outcomes,
        outcome_order
      )
    )
  )
  
  
  # 11. 计算正向红框和负向蓝框
  
  cell_status <- plot_data %>%
    dplyr::select(
      Predictor_group,
      Predictor,
      Outcome,
      Cohort,
      Estimate,
      P_value_plot
    ) %>%
    
    pivot_wider(
      id_cols = c(
        Predictor_group,
        Predictor,
        Outcome
      ),
      
      names_from = Cohort,
      
      values_from = c(
        Estimate,
        P_value_plot
      ),
      
      names_sep = "_"
    )
  
  
  required_wide_cols <- c(
    "Estimate_G1",
    "Estimate_G0",
    "Estimate_GNHS",
    "P_value_plot_G1",
    "P_value_plot_G0",
    "P_value_plot_GNHS"
  )
  
  
  for (column_name in required_wide_cols) {
    
    if (
      !column_name %in%
      names(cell_status)
    ) {
      
      cell_status[[column_name]] <-
        NA_real_
    }
  }
  
  
  positive_frame_label <-
    "Positive and significant across cohorts"
  
  negative_frame_label <-
    "Inverse and significant across cohorts"
  
  
  cell_status <- cell_status %>%
    mutate(
      Sig_G1 =
        !is.na(P_value_plot_G1) &
        P_value_plot_G1 < p_cutoff,
      
      Sig_G0 =
        !is.na(P_value_plot_G0) &
        P_value_plot_G0 < p_cutoff,
      
      Sig_GNHS =
        !is.na(P_value_plot_GNHS) &
        P_value_plot_GNHS < p_cutoff,
      
      
      Shared_positive =
        Predictor_group ==
        shared_all_label &
        Sig_G1 &
        Sig_G0 &
        Sig_GNHS &
        Estimate_G1 > 0 &
        Estimate_G0 > 0 &
        Estimate_GNHS > 0,
      
      
      Shared_negative =
        Predictor_group ==
        shared_all_label &
        Sig_G1 &
        Sig_G0 &
        Sig_GNHS &
        Estimate_G1 < 0 &
        Estimate_G0 < 0 &
        Estimate_GNHS < 0,
      
      
      Additional_positive =
        Predictor_group ==
        additional_pair_label &
        Sig_G1 &
        Sig_GNHS &
        Estimate_G1 > 0 &
        Estimate_GNHS > 0,
      
      
      Additional_negative =
        Predictor_group ==
        additional_pair_label &
        Sig_G1 &
        Sig_GNHS &
        Estimate_G1 < 0 &
        Estimate_GNHS < 0,
      
      
      Frame_type = case_when(
        
        Shared_positive |
          Additional_positive ~
          positive_frame_label,
        
        Shared_negative |
          Additional_negative ~
          negative_frame_label,
        
        TRUE ~ NA_character_
      )
    )
  
  
  # 12. 加入固定数值横坐标
  
  plot_data <- plot_data %>%
    left_join(
      predictor_layout %>%
        dplyr::select(
          Predictor_group,
          Predictor,
          X_position
        ),
      
      by = c(
        "Predictor_group",
        "Predictor"
      )
    ) %>%
    
    mutate(
      Outcome = factor(
        Outcome,
        levels = rev(
          final_outcome_order
        ),
        ordered = TRUE
      ),
      
      Outcome_group = factor(
        Outcome_group,
        levels = outcome_group_order,
        ordered = TRUE
      ),
      
      Predictor_group = factor(
        Predictor_group,
        
        levels = c(
          shared_all_label,
          additional_pair_label
        ),
        
        ordered = TRUE
      )
    )
  
  
  group_lookup <- plot_data %>%
    distinct(
      Outcome,
      Outcome_group
    )
  
  
  frame_data <- cell_status %>%
    filter(
      !is.na(Frame_type)
    ) %>%
    
    left_join(
      group_lookup,
      by = "Outcome"
    ) %>%
    
    left_join(
      predictor_layout %>%
        dplyr::select(
          Predictor_group,
          Predictor,
          X_position
        ),
      
      by = c(
        "Predictor_group",
        "Predictor"
      )
    ) %>%
    
    mutate(
      Outcome = factor(
        Outcome,
        levels = rev(
          final_outcome_order
        ),
        ordered = TRUE
      ),
      
      Outcome_group = factor(
        Outcome_group,
        levels = outcome_group_order,
        ordered = TRUE
      ),
      
      Predictor_group = factor(
        Predictor_group,
        
        levels = c(
          shared_all_label,
          additional_pair_label
        ),
        
        ordered = TRUE
      ),
      
      Frame_type = factor(
        Frame_type,
        
        levels = c(
          positive_frame_label,
          negative_frame_label
        )
      )
    )
  
  
  # 13. β颜色范围
  
  if (is.null(beta_limit)) {
    
    beta_limit <- max(
      abs(
        plot_data$Estimate
      ),
      na.rm = TRUE
    )
  }
  
  
  if (
    !is.finite(beta_limit) ||
    beta_limit <= 0
  ) {
    
    beta_limit <- 0.1
  }
  
  
  # 14. 分面标题
  
  facet_labeller <- as_labeller(
    c(
      "Shared by G1, G0 and GNHS" =
        "Shared by G1,\nG0 and GNHS",
      
      "Additional fatty acids measured in G1 and GNHS" =
        "Additional fatty acids\nmeasured in G1 and GNHS"
    )
  )
  
  
  # 固定横坐标刻度和标签
  x_breaks <- predictor_layout$X_position
  x_labels <- predictor_layout$Predictor
  
  
  # 15. 绘图
  
  p <- ggplot(
    plot_data,
    
    aes(
      x = X_position,
      y = Outcome
    )
  ) +
    
    geom_tile(
      data = frame_data,
      
      aes(
        x = X_position,
        y = Outcome,
        colour = Frame_type
      ),
      
      inherit.aes = FALSE,
      width = 0.45,
      height = 0.88,
      fill = NA,
      linewidth = frame_width,
      show.legend = c(colour = TRUE, shape = FALSE, fill = FALSE, alpha = FALSE)
    ) +
    
    geom_point(
      aes(
        shape = Cohort,
        fill = Estimate,
        alpha = Significant,
        group = Cohort
      ),
      
      position = position_dodge(
        width = cohort_dodge_width
      ),
      
      size = point_size,
      stroke = point_stroke,
      colour = "#344054",
      show.legend = c(shape = TRUE, fill = TRUE, colour = FALSE, alpha = FALSE)
    ) +
    
    facet_grid(
      rows = vars(
        Outcome_group
      ),
      
      cols = vars(
        Predictor_group
      ),
      
      scales = "free",
      space = "free",
      switch = "y",
      drop = TRUE,
      
      labeller = labeller(
        Predictor_group =
          facet_labeller
      )
    ) +
    
    scale_shape_manual(
      values = cohort_shapes,
      
      breaks = c(
        "G1",
        "G0",
        "GNHS"
      ),
      
      name = "Cohort",
      drop = FALSE
    ) +
    
    scale_fill_gradient2(
      low = negative_colour,
      mid = midpoint_colour,
      high = positive_colour,
      midpoint = 0,
      
      limits = c(
        -beta_limit,
        beta_limit
      ),
      
      oob = scales::squish,
      name = expression(beta)
    ) +
    
    scale_alpha_manual(
      values = c(
        "P < 0.05" =
          significant_alpha,
        
        "P ≥ 0.05" =
          nonsignificant_alpha
      ),
      
      guide = "none",
      drop = FALSE
    ) +
    
    scale_colour_manual(
      values = c(
        setNames(
          positive_frame_colour,
          positive_frame_label
        ),
        
        setNames(
          negative_frame_colour,
          negative_frame_label
        )
      ),
      
      limits = c(
        positive_frame_label,
        negative_frame_label
      ),
      
      name = "Cross-cohort direction",
      drop = FALSE
    ) +
    
    # 数值坐标，顺序绝对固定
    scale_x_continuous(
      breaks = x_breaks,
      labels = x_labels,
      
      expand = expansion(
        add = 0.68
      )
    ) +
    
    scale_y_discrete(
      drop = TRUE,
      
      expand = expansion(
        add = 0.50
      )
    ) +
    
    labs(
      title = if (show_title) {
        title
      } else {
        NULL
      },
      
      x = NULL,
      y = NULL,
      subtitle = NULL,
      caption = NULL
    ) +
    
    theme_minimal(
      base_family = "Arial",
      base_size = 11
    ) +
    
    theme(
      plot.title.position = "panel",
      
      plot.title = element_text(
        size = 20,
        face = "bold",
        colour = "#172033",
        hjust = 0,
        
        margin = margin(
          b = 4
        )
      ),
      
      panel.background = element_rect(
        fill = "#FCFCFD",
        colour = NA
      ),
      
      panel.grid.major = element_line(
        colour = "#E4E7EC",
        linewidth = 0.40
      ),
      
      panel.grid.minor = element_blank(),
      
      panel.border = element_rect(
        colour = "#D0D5DD",
        fill = NA,
        linewidth = 0.55
      ),
      
      panel.spacing.x = unit(
        0.45,
        "lines"
      ),
      
      panel.spacing.y = unit(
        0.75,
        "lines"
      ),
      
      axis.text.x = element_text(
        angle = 52,
        hjust = 1,
        vjust = 1,
        size = 12,
        face = "bold",
        colour = "#344054",
        
        margin = margin(
          t = 5
        )
      ),
      
      axis.text.y = element_text(
        size = 12,
        colour = "#344054",
        
        margin = margin(
          r = 5
        )
      ),
      
      axis.ticks = element_blank(),
      
      strip.background.x = element_rect(
        fill = "#E9EFF3",
        colour = "#C9D3DA",
        linewidth = 0.60
      ),
      
      strip.text.x = element_text(
        size = 14,
        face = "bold",
        colour = "#172033",
        lineheight = 1.02,
        hjust = 0.5,
        
        margin = margin(
          t = 7,
          b = 7
        )
      ),
      
      strip.background.y = element_rect(
        fill = "#F2F4F7",
        colour = "#D0D5DD",
        linewidth = 0.60
      ),
      
      strip.text.y.left = element_text(
        size = 12,
        face = "bold",
        colour = "#344054",
        angle = 90,
        
        margin = margin(
          r = 7,
          l = 7
        )
      ),
      
      strip.placement = "outside",
      
      legend.position = "top",
      legend.direction = "horizontal",
      legend.justification = "left",
      legend.box.just = "left",
      legend.box = "horizontal",
      
      legend.title = element_text(
        size = 13,
        face = "bold",
        colour = "#213846"
      ),
      
      legend.text = element_text(
        size = 12,
        colour = "#344054"
      ),
      
      legend.spacing.x = unit(
        0.22,
        "cm"
      ),
      
      legend.margin = margin(
        t = 0,
        r = 0,
        b = 2,
        l = 0
      ),
      
      legend.box.spacing = unit(
        0.08,
        "cm"
      ),
      
      legend.key = element_blank(),
      legend.background = element_blank(),
      legend.box.background = element_blank(),
      
      plot.margin = margin(
        t = 8,
        r = 10,
        b = 10,
        l = 10
      )
    ) +
    
    guides(
      shape = guide_legend(
        order = 1,
        
        keywidth = unit(
          0.46,
          "cm"
        ),
        
        keyheight = unit(
          0.46,
          "cm"
        ),
        
        override.aes = list(
          shape = c(2, 0, 1),
          size = c(
            g1_legend_size,
            other_cohort_legend_size,
            other_cohort_legend_size
          ),
          
          alpha = 1,
          fill = NA,
          colour = "#344054",
          stroke = 0.60
        )
      ),
      
      fill = guide_colourbar(
        order = 2,
        title.position = "top",
        title.hjust = 0.5,
        direction = "horizontal",
        
        barwidth = unit(
          beta_legend_width,
          "cm"
        ),
        
        barheight = unit(
          0.34,
          "cm"
        ),
        
        ticks = TRUE
      ),
      
      colour = guide_legend(
        order = 3,
        nrow = 2,
        byrow = TRUE,
        title.position = "left",
        title.vjust = 0.5,
        
        keyheight = unit(
          0.42,
          "cm"
        ),
        
        override.aes = list(
          fill = NA,
          linewidth = 1.15
        )
      ),
      
      alpha = "none"
    )
  
  
  # 16. 推荐导出尺寸
  
  number_of_predictors <- nrow(
    predictor_layout
  )
  
  
  number_of_outcomes <- n_distinct(
    plot_data$Outcome
  )
  
  
  recommended_width <- max(
    14,
    8.4 + 0.55 * number_of_predictors
  )
  
  
  recommended_height <- max(
    8,
    3.8 + 0.52 * number_of_outcomes
  )
  
  
  save_width <- if (is.null(width)) {
    recommended_width
  } else {
    width
  }
  
  
  save_height <- if (is.null(height)) {
    recommended_height
  } else {
    height
  }
  
  
  # 17. 可选：函数内部导出
  
  if (!is.null(output_file)) {
    
    output_directory <- dirname(
      output_file
    )
    
    
    if (
      output_directory != "." &&
      !dir.exists(output_directory)
    ) {
      
      dir.create(
        output_directory,
        recursive = TRUE
      )
    }
    
    
    ggsave(
      filename = output_file,
      plot = p,
      width = save_width,
      height = save_height,
      units = "in",
      dpi = dpi,
      bg = "white",
      limitsize = FALSE
    )
  }
  
  
  # 18. 返回结果
  
  return(
    list(
      plot = p,
      
      plot_data = plot_data,
      
      frame_data = frame_data,
      
      cell_status = cell_status,
      
      outcome_availability =
        outcome_availability,
      
      predictor_availability =
        predictor_availability,
      
      predictor_layout =
        predictor_layout,
      
      cell_availability =
        cell_availability,
      
      shared_predictor_order =
        shared_final_order,
      
      additional_predictor_order =
        additional_final_order,
      
      recommended_width =
        recommended_width,
      
      recommended_height =
        recommended_height
    )
  )
}


# 运行函数

concordance_result <- plot_cross_population_all_fatty_acids(
  data_G1 = Compare_data_G1,
  data_G0 = Compare_data_G0,
  data_GNHS = Compare_data_GNHS,
  
  p_cutoff = 0.05,
  significance_column = "P_value",
  
  # 左侧严格固定为以下顺序
  shared_predictor_order = c(
    "C22:6 n-3",
    "C18:2 n-6",
    "n3PUFA",
    "n6PUFA",
    "SFA",
    "MUFA",
    "PUFA",
    "n6PUFA/n3PUFA",
    "PUFA/MUFA"
  ),
  
  # 右侧仅呈现这两种脂肪酸
  additional_predictors = c(
    "C22:0",
    "C18:1 n-9"
  ),
  
  cohort_shapes = c(
    "G1" = 24,
    "G0" = 22,
    "GNHS" = 21
  ),
  
  negative_colour = "#477D99",
  midpoint_colour = "#F7F8FA",
  positive_colour = "#C97968",
  
  point_size = 4.1,
  point_stroke = 0.58,
  cohort_dodge_width = 0.92,
  
  significant_alpha = 1,
  nonsignificant_alpha = 0.22,
  
  positive_frame_colour = "#D64545",
  negative_frame_colour = "#3B78A5",
  frame_width = 1.05,
  
  beta_legend_width = 4.2,
  
  # 只缩小legend里的G1三角形
  g1_legend_size = 4.0,
  other_cohort_legend_size = 4.8,
  
  title = paste0(
    "Cross-population fatty acid–body composition associations"
  ),
  
  show_title = TRUE,
  output_file = NULL
)


# 导出PNG
ggsave(
  filename = "Figure_cross_population_all_fatty_acids.png",
  
  plot = concordance_result$plot,
  
  width =
    concordance_result$recommended_width,
  
  height =
    concordance_result$recommended_height,
  
  units = "in",
  dpi = 600,
  bg = "white",
  limitsize = FALSE
)


# 检查实际顺序和固定横坐标位置
concordance_result$predictor_layout %>%
  arrange(
    Predictor_group,
    Panel_order
  ) %>%
  dplyr::select(
    Predictor_group,
    Predictor,
    Panel_order,
    X_position
  )
####可视化2####
# Spearman correlation + raw P value + directional concordance
library(dplyr)
library(tidyr)
library(ggplot2)
library(stringr)
library(scales)
library(grid)


plot_spearman_agreement_forest <- function(
    data_G1,
    data_G0,
    data_GNHS,
    gender_G1 = "All",
    gender_G0 = NULL,
    gender_GNHS = "All",
    alpha = 0.05,
    rho_limits = NULL,
    direction_column_width = 0.34,
    title = paste0(
      "Cross-population agreement of fatty acid ",
      "effect estimates"
    )
) {
  
  # 1. 整理单个队列数据
  
  prepare_cohort <- function(
    data,
    cohort_name,
    gender = NULL
  ) {
    
    required_columns <- c(
      "Predictor",
      "Outcome",
      "Estimate"
    )
    
    missing_columns <- setdiff(
      required_columns,
      colnames(data)
    )
    
    if (length(missing_columns) > 0) {
      stop(
        cohort_name,
        "缺少以下变量：",
        paste(
          missing_columns,
          collapse = ", "
        )
      )
    }
    
    dat <- data
    
    # 性别筛选
    if ("Gender" %in% colnames(dat)) {
      
      dat <- dat %>%
        mutate(
          Gender = trimws(
            as.character(Gender)
          )
        )
      
      available_gender <- unique(
        dat$Gender[
          !is.na(dat$Gender) &
            dat$Gender != ""
        ]
      )
      
      if (!is.null(gender)) {
        
        if (gender %in% available_gender) {
          
          dat <- dat %>%
            filter(
              Gender == gender
            )
          
        } else if (
          length(available_gender) == 1
        ) {
          
          dat <- dat %>%
            filter(
              Gender == available_gender[1]
            )
          
        } else {
          
          stop(
            cohort_name,
            "中没有Gender = ",
            gender,
            "。可用值为：",
            paste(
              available_gender,
              collapse = ", "
            )
          )
        }
        
      } else {
        
        # gender = NULL时：
        # 优先选All，否则自动使用唯一的Gender层级
        if ("All" %in% available_gender) {
          
          dat <- dat %>%
            filter(
              Gender == "All"
            )
          
        } else if (
          length(available_gender) == 1
        ) {
          
          dat <- dat %>%
            filter(
              Gender == available_gender[1]
            )
          
        } else {
          
          stop(
            cohort_name,
            "包含多个Gender层级，请明确指定gender参数。可用值为：",
            paste(
              available_gender,
              collapse = ", "
            )
          )
        }
      }
    }
    
    dat <- dat %>%
      transmute(
        Cohort = cohort_name,
        
        Predictor = trimws(
          as.character(Predictor)
        ),
        
        Outcome = trimws(
          as.character(Outcome)
        ),
        
        Estimate = suppressWarnings(
          as.numeric(Estimate)
        )
      ) %>%
      filter(
        !is.na(Predictor),
        Predictor != "",
        !is.na(Outcome),
        Outcome != "",
        is.finite(Estimate)
      )
    
    # 检查重复的Predictor–Outcome组合
    duplicated_pairs <- dat %>%
      count(
        Predictor,
        Outcome,
        name = "N"
      ) %>%
      filter(
        N > 1
      )
    
    if (nrow(duplicated_pairs) > 0) {
      stop(
        cohort_name,
        "中存在重复的Predictor–Outcome组合。",
        "请先确认Gender筛选或删除重复记录。"
      )
    }
    
    dat
  }
  
  
  G1_dat <- prepare_cohort(
    data = data_G1,
    cohort_name = "G1",
    gender = gender_G1
  )
  
  G0_dat <- prepare_cohort(
    data = data_G0,
    cohort_name = "G0",
    gender = gender_G0
  )
  
  GNHS_dat <- prepare_cohort(
    data = data_GNHS,
    cohort_name = "GNHS",
    gender = gender_GNHS
  )
  
  
  # 2. 计算Spearman相关、原始P值和方向一致率
  
  calculate_spearman <- function(x, y) {
    
    valid <- is.finite(x) &
      is.finite(y)
    
    x <- x[valid]
    y <- y[valid]
    
    n_pairs <- length(x)
    
    # Directional concordance仅使用方向明确的估计值
    direction_valid <- x != 0 &
      y != 0
    
    direction_concordance <- if (
      any(direction_valid)
    ) {
      
      mean(
        sign(x[direction_valid]) ==
          sign(y[direction_valid])
      ) * 100
      
    } else {
      
      NA_real_
    }
    
    # 少于3个点或变量无变异时，不计算相关性
    if (
      n_pairs < 3 ||
      length(unique(x)) < 2 ||
      length(unique(y)) < 2
    ) {
      
      return(
        tibble(
          N_pairs = n_pairs,
          Spearman_rho = NA_real_,
          Spearman_P = NA_real_,
          Direction_concordance =
            direction_concordance
        )
      )
    }
    
    correlation_test <- tryCatch(
      
      stats::cor.test(
        x = x,
        y = y,
        method = "spearman",
        exact = FALSE
      ),
      
      error = function(e) {
        NULL
      }
    )
    
    if (is.null(correlation_test)) {
      
      tibble(
        N_pairs = n_pairs,
        Spearman_rho = NA_real_,
        Spearman_P = NA_real_,
        Direction_concordance =
          direction_concordance
      )
      
    } else {
      
      tibble(
        N_pairs = n_pairs,
        
        Spearman_rho = unname(
          correlation_test$estimate
        ),
        
        Spearman_P =
          correlation_test$p.value,
        
        Direction_concordance =
          direction_concordance
      )
    }
  }
  
  
  # 3. 精确匹配两个队列的Predictor和Outcome
  
  summarise_pair <- function(
    data_x,
    data_y,
    comparison_label
  ) {
    
    matched_data <- inner_join(
      
      data_x %>%
        dplyr::select(
          Predictor,
          Outcome,
          Estimate_x = Estimate
        ),
      
      data_y %>%
        dplyr::select(
          Predictor,
          Outcome,
          Estimate_y = Estimate
        ),
      
      by = c(
        "Predictor",
        "Outcome"
      )
    )
    
    if (nrow(matched_data) == 0) {
      
      return(
        tibble(
          Comparison = character(),
          Outcome = character(),
          N_pairs = integer(),
          Spearman_rho = numeric(),
          Spearman_P = numeric(),
          Direction_concordance =
            numeric()
        )
      )
    }
    
    matched_data %>%
      group_by(
        Outcome
      ) %>%
      group_modify(
        ~ calculate_spearman(
          x = .x$Estimate_x,
          y = .x$Estimate_y
        )
      ) %>%
      ungroup() %>%
      mutate(
        Comparison = comparison_label,
        .before = 1
      )
  }
  
  
  agreement_summary <- bind_rows(
    
    summarise_pair(
      data_x = G1_dat,
      data_y = GNHS_dat,
      comparison_label = "G1–GNHS"
    ),
    
    summarise_pair(
      data_x = G0_dat,
      data_y = GNHS_dat,
      comparison_label = "G0–GNHS"
    ),
    
    summarise_pair(
      data_x = G1_dat,
      data_y = G0_dat,
      comparison_label = "G1–G0"
    )
  )
  
  if (nrow(agreement_summary) == 0) {
    stop(
      "三个队列之间没有可精确匹配的Predictor–Outcome组合。"
    )
  }
  
  
  # 4. 根据未校正的Spearman P值标记显著性
  
  agreement_summary <- agreement_summary %>%
    mutate(
      
      Significant = case_when(
        is.na(Spearman_P) ~ FALSE,
        Spearman_P < alpha ~ TRUE,
        TRUE ~ FALSE
      ),
      
      Significance_symbol = case_when(
        is.na(Spearman_P) ~ "",
        Spearman_P < 0.001 ~ "***",
        Spearman_P < 0.01 ~ "**",
        Spearman_P < 0.05 ~ "*",
        TRUE ~ ""
      ),
      
      Rho_label = case_when(
        is.na(Spearman_rho) ~ "",
        
        TRUE ~ paste0(
          sprintf(
            "%.2f",
            Spearman_rho
          ),
          Significance_symbol
        )
      ),
      
      Direction_label = case_when(
        is.na(Direction_concordance) ~ "",
        
        TRUE ~ paste0(
          sprintf(
            "%.0f",
            Direction_concordance
          ),
          "%"
        )
      )
    )
  
  
  # 5. 结局顺序和分类
  
  predefined_outcome_order <- c(
    
    # Fat
    "Whole Body Fat %",
    "Trunk Fat %",
    "Android Fat %",
    "Gynoid Fat %",
    "A/G Ratio",
    "Fat Mass Index",
    
    # Bone
    "Whole Body BMD",
    "Whole Body Less Head BMD",
    "Spine BMD",
    "Lumbar Spine BMD",
    "Pelvis BMD",
    "Total Hip BMD",
    "Femoral Neck BMD",
    
    # Muscle
    "ASM",
    "ASMI",
    
    # Ratios
    "BMC/FM Ratio",
    "ASM/FM Ratio",
    "FFM/FM Ratio"
  )
  
  observed_outcomes <- unique(
    agreement_summary$Outcome
  )
  
  final_outcome_order <- c(
    
    predefined_outcome_order[
      predefined_outcome_order %in%
        observed_outcomes
    ],
    
    setdiff(
      observed_outcomes,
      predefined_outcome_order
    )
  )
  
  if (length(final_outcome_order) == 0) {
    stop(
      "没有可以绘制的结局。"
    )
  }
  
  outcome_information <- tibble(
    
    Outcome = final_outcome_order,
    
    Row = rev(
      seq_along(
        final_outcome_order
      )
    )
    
  ) %>%
    mutate(
      
      Outcome_group = case_when(
        
        Outcome %in% c(
          "Whole Body Fat %",
          "Trunk Fat %",
          "Android Fat %",
          "Gynoid Fat %",
          "A/G Ratio",
          "Fat Mass Index"
        ) ~ "Fat",
        
        Outcome %in% c(
          "Whole Body BMD",
          "Whole Body Less Head BMD",
          "Spine BMD",
          "Lumbar Spine BMD",
          "Pelvis BMD",
          "Total Hip BMD",
          "Femoral Neck BMD"
        ) ~ "Bone",
        
        Outcome %in% c(
          "ASM",
          "ASMI"
        ) ~ "Muscle",
        
        Outcome %in% c(
          "BMC/FM Ratio",
          "ASM/FM Ratio",
          "FFM/FM Ratio"
        ) ~ "Ratios",
        
        TRUE ~ "Other"
      )
    )
  
  
  comparison_levels <- c(
    "G1–GNHS",
    "G0–GNHS",
    "G1–G0"
  )
  
  plot_data <- tidyr::expand_grid(
    
    Comparison = comparison_levels,
    
    Outcome = final_outcome_order
    
  ) %>%
    left_join(
      agreement_summary,
      by = c(
        "Comparison",
        "Outcome"
      )
    ) %>%
    left_join(
      outcome_information,
      by = "Outcome"
    ) %>%
    mutate(
      
      Comparison = factor(
        Comparison,
        levels = comparison_levels
      ),
      
      Outcome_group = factor(
        Outcome_group,
        levels = c(
          "Fat",
          "Bone",
          "Muscle",
          "Ratios",
          "Other"
        )
      )
    )
  
  
  # 6. 确定Spearman rho横轴范围
  
  available_rho <- agreement_summary$Spearman_rho[
    is.finite(
      agreement_summary$Spearman_rho
    )
  ]
  
  if (is.null(rho_limits)) {
    
    if (length(available_rho) == 0) {
      
      rho_min <- -0.10
      rho_max <- 1.00
      
    } else {
      
      rho_min <- min(
        -0.10,
        floor(
          (
            min(available_rho) -
              0.05
          ) * 10
        ) / 10
      )
      
      rho_max <- max(
        0.50,
        ceiling(
          (
            max(available_rho) +
              0.05
          ) * 10
        ) / 10
      )
      
      rho_min <- max(
        -1,
        rho_min
      )
      
      rho_max <- min(
        1,
        rho_max
      )
    }
    
  } else {
    
    if (
      length(rho_limits) != 2 ||
      rho_limits[1] >= rho_limits[2]
    ) {
      stop(
        "rho_limits必须是长度为2的递增数值向量。"
      )
    }
    
    rho_min <- rho_limits[1]
    rho_max <- rho_limits[2]
  }
  
  rho_span <- rho_max -
    rho_min
  
  direction_gap <- rho_span *
    0.035
  
  direction_left <- rho_max +
    direction_gap
  
  direction_right <- direction_left +
    direction_column_width
  
  direction_x <- (
    direction_left +
      direction_right
  ) / 2
  
  label_offset <- rho_span *
    0.1
  
  plot_data <- plot_data %>%
    mutate(
      
      Rho_label_x = case_when(
        
        is.na(Spearman_rho) ~
          NA_real_,
        
        Spearman_rho >
          rho_max -
          0.14 * rho_span ~
          Spearman_rho -
          label_offset,
        
        TRUE ~
          Spearman_rho +
          label_offset
      ),
      
      Rho_label_hjust = case_when(
        
        is.na(Spearman_rho) ~ 0,
        
        Spearman_rho >
          rho_max -
          0.14 * rho_span ~ 1,
        
        TRUE ~ 0
      )
    )
  
  
  # 7. 背景、表头和颜色
  
  group_ranges <- outcome_information %>%
    group_by(
      Outcome_group
    ) %>%
    summarise(
      ymin = min(Row) - 0.5,
      ymax = max(Row) + 0.5,
      .groups = "drop"
    ) %>%
    mutate(
      Outcome_group = factor(
        Outcome_group,
        levels = c(
          "Fat",
          "Bone",
          "Muscle",
          "Ratios",
          "Other"
        )
      )
    )
  
  n_outcomes <- nrow(
    outcome_information
  )
  
  direction_background <- tibble(
    
    Comparison = factor(
      comparison_levels,
      levels = comparison_levels
    ),
    
    xmin = direction_left,
    xmax = direction_right,
    ymin = 0.5,
    ymax = n_outcomes + 1.15
  )
  
  header_data <- bind_rows(
    
    tibble(
      
      Comparison = factor(
        comparison_levels,
        levels = comparison_levels
      ),
      
      x = (
        rho_min +
          rho_max
      ) / 2,
      
      y = n_outcomes + 0.78,
      
      Label = "Spearman \u03c1"
    ),
    
    tibble(
      
      Comparison = factor(
        comparison_levels,
        levels = comparison_levels
      ),
      
      x = direction_x,
      
      y = n_outcomes + 0.78,
      
      Label = "Direction"
    )
  )
  
  # group_colours <- c(
  #   "Fat" = "#D17D6B",
  #   "Bone" = "#5F91AA",
  #   "Muscle" = "#70A080",
  #   "Ratios" = "#9077AD",
  #   "Other" = "#7B8792"
  # )
  
  group_colours <- c(
    "Fat" = "#A99BC5",
    "Bone" = "#DFC18A",
    "Muscle" = "#A8C6A7",
    "Ratios" = "#83BDB4",
    "Other" = "#7B8792"
  )
  
  rho_breaks <- pretty(
    c(
      rho_min,
      rho_max
    ),
    n = 5
  )
  
  rho_breaks <- rho_breaks[
    rho_breaks >= rho_min &
      rho_breaks <= rho_max
  ]
  
  
  # 8. 绘图
  
  p <- ggplot(
    plot_data,
    aes(
      y = Row
    )
  ) +
    
    # 结局类别浅色背景
    geom_rect(
      data = group_ranges,
      
      aes(
        xmin = rho_min,
        xmax = direction_right,
        ymin = ymin,
        ymax = ymax,
        fill = Outcome_group
      ),
      
      inherit.aes = FALSE,
      alpha = 0.055,
      colour = NA,
      show.legend = FALSE
    ) +
    
    # Direction列背景
    geom_rect(
      data = direction_background,
      
      aes(
        xmin = xmin,
        xmax = xmax,
        ymin = ymin,
        ymax = ymax
      ),
      
      inherit.aes = FALSE,
      fill = "#F4F7F9",
      colour = NA
    ) +
    
    # rho = 0参考线
    geom_vline(
      xintercept = 0,
      colour = "#71899A",
      linewidth = 0.55,
      linetype = "22"
    ) +
    
    # Direction列分隔线
    geom_vline(
      xintercept = direction_left,
      colour = "#CAD5DC",
      linewidth = 0.65
    ) +
    
    # 从0到rho的线段
    geom_segment(
      data = plot_data %>%
        filter(
          !is.na(Spearman_rho)
        ),
      
      aes(
        x = 0,
        xend = Spearman_rho,
        yend = Row,
        colour = Outcome_group
      ),
      
      linewidth = 1.0,
      alpha = 0.38,
      lineend = "round",
      show.legend = FALSE
    ) +
    
    # Spearman rho点
    geom_point(
      data = plot_data %>%
        filter(
          !is.na(Spearman_rho)
        ),
      
      aes(
        x = Spearman_rho,
        fill = Outcome_group
      ),
      
      shape = 21,
      size = 3.6,
      stroke = 0.45,
      colour = "white",
      show.legend = TRUE
    ) +
    
    # 原始P值显著的点增加深色外圈
    geom_point(
      data = plot_data %>%
        filter(
          !is.na(Spearman_rho),
          Significant
        ),
      
      aes(
        x = Spearman_rho
      ),
      
      shape = 21,
      size = 4.4,
      stroke = 0.85,
      fill = NA,
      colour = "#203647",
      show.legend = FALSE
    ) +
    
    # rho数值和显著性星号
    geom_text(
      data = plot_data %>%
        filter(
          !is.na(Spearman_rho)
        ),
      
      aes(
        x = Rho_label_x,
        label = Rho_label,
        hjust = Rho_label_hjust,
        
        fontface = ifelse(
          Significant,
          "bold",
          "plain"
        )
      ),
      
      size = 3.15,
      colour = "#20384B",
      show.legend = FALSE
    ) +
    
    # Directional concordance
    geom_text(
      data = plot_data %>%
        filter(
          !is.na(
            Direction_concordance
          )
        ),
      
      aes(
        x = direction_x,
        label = Direction_label
      ),
      
      size = 3.2,
      fontface = "bold",
      colour = "#26465B"
    ) +
    
    # 表头
    geom_text(
      data = header_data,
      
      aes(
        x = x,
        y = y,
        label = Label
      ),
      
      inherit.aes = FALSE,
      size = 3.7,
      fontface = "bold",
      colour = "#496074"
    ) +
    
    facet_grid(
      cols = vars(
        Comparison
      ),
      scales = "fixed"
    ) +
    
    scale_fill_manual(
      values = group_colours,
      drop = TRUE,
      name = NULL
    ) +
    
    scale_colour_manual(
      values = group_colours,
      drop = TRUE,
      guide = "none"
    ) +
    
    scale_x_continuous(
      
      limits = c(
        rho_min,
        direction_right
      ),
      
      breaks = rho_breaks,
      
      labels = scales::label_number(
        accuracy = 0.1
      ),
      
      expand = expansion(
        mult = c(
          0,
          0
        )
      )
    ) +
    
    scale_y_continuous(
      
      limits = c(
        0.5,
        n_outcomes + 1.15
      ),
      
      breaks = outcome_information$Row,
      
      labels = outcome_information$Outcome,
      
      expand = expansion(
        mult = c(
          0,
          0
        )
      )
    ) +
    
    coord_cartesian(
      clip = "off"
    ) +
    
    labs(
      title = title,
      
      x = expression(
        "Spearman rank correlation of fatty acid effect estimates (" *
          rho * ")"
      ),
      
      y = NULL
    ) +
    
    guides(
      fill = guide_legend(
        
        override.aes = list(
          shape = 21,
          size = 4.2,
          colour = "white",
          alpha = 1
        ),
        
        nrow = 1,
        byrow = TRUE
      )
    ) +
    
    theme_minimal(
      base_size = 11
    ) +
    
    theme(
      
      panel.grid.major.y = element_line(
        colour = "#DEE5EA",
        linewidth = 0.55
      ),
      
      panel.grid.major.x = element_line(
        colour = "#E3E9ED",
        linewidth = 0.45
      ),
      
      panel.grid.minor = element_blank(),
      
      panel.border = element_rect(
        colour = "#C6D3DB",
        fill = NA,
        linewidth = 0.7
      ),
      
      strip.background = element_rect(
        fill = "#EAF1F5",
        colour = "#C6D3DB",
        linewidth = 0.7
      ),
      
      strip.text = element_text(
        size = 12,
        face = "bold",
        colour = "#193447",
        margin = margin(
          t = 7,
          r = 5,
          b = 7,
          l = 5
        )
      ),
      
      axis.text.x = element_text(
        size = 9.5,
        colour = "#4A6173",
        margin = margin(
          t = 5
        )
      ),
      
      axis.text.y = element_text(
        size = 10.5,
        colour = "#253E51",
        margin = margin(
          r = 7
        )
      ),
      
      axis.title.x = element_text(
        size = 11.5,
        face = "bold",
        colour = "#193447",
        margin = margin(
          t = 9
        )
      ),
      
      # 标题按绘图区对齐
      plot.title.position = "panel",
      
      plot.title = element_text(
        size = 18,
        face = "bold",
        colour = "#152F42",
        hjust = 0,
        margin = margin(
          b = 6
        )
      ),
      
      legend.position = "top",
      legend.justification = "left",
      legend.box.just = "left",
      
      legend.text = element_text(
        size = 10,
        face = "bold",
        colour = "#2E4658"
      ),
      
      legend.margin = margin(
        t = 0,
        r = 0,
        b = 2,
        l = 0
      ),
      
      legend.box.margin = margin(
        0,
        0,
        0,
        0
      ),
      
      panel.spacing.x = unit(
        0.45,
        "lines"
      ),
      
      plot.margin = margin(
        t = 8,
        r = 8,
        b = 6,
        l = 8
      )
    )
  
  return(
    list(
      plot = p,
      summary = agreement_summary
    )
  )
}


# 运行函数

agreement_spearman <- plot_spearman_agreement_forest(
  
  data_G1 = Compare_data_G1,
  data_G0 = Compare_data_G0,
  data_GNHS = Compare_data_GNHS,
  
  # G1和GNHS使用总体结果
  gender_G1 = "All",
  gender_GNHS = "All",
  
  # 如果G0只有女性结果，NULL可自动识别
  gender_G0 = NULL,
  
  # 原始P值显著性阈值
  alpha = 0.05,
  
  # NULL表示自动设置rho横轴范围
  rho_limits = NULL,
  
  # 右侧Direction列宽度
  direction_column_width = 0.34
)


# 查看Spearman结果

agreement_spearman$summary %>%
  arrange(
    Comparison,
    Spearman_P
  ) %>%
  dplyr::select(
    Comparison,
    Outcome,
    N_pairs,
    Spearman_rho,
    Spearman_P,
    Direction_concordance,
    Significant,
    Significance_symbol
  )


# 导出PNG

ggsave(
  filename = file.path(
    output_dir,
    "Figure_pairwise_agreement_spearman_forest_table.png"
  ),
  plot = agreement_spearman$plot,
  width = 11.8,
  height = 7.4,
  units = "in",
  dpi = 600,
  bg = "white",
  limitsize = FALSE
)
####************比较G0和GNHS女性的中介效应结果************####
med_FA_protein_DXA_GNHS <- read_excel("D:/OneDrive/Papers/2.1 中老年人骨量肌肉和脂肪酸/Output/med_FA_protein_DXA_FDR_GNHS.xlsx",sheet=1)
med_FA_protein_DXA_GNHS <- med_FA_protein_DXA_GNHS %>%
  ## 1. Protein ID
  mutate(
    Protein_ID = Mediator %>%
      str_remove("_fill_log2_z$") %>%
      toupper()
  ) %>%
  ## 2. UniProt → HGNC symbol
  left_join(
    Protein_names %>%
      dplyr::select(
        Protein_ID = Protein_names,
        hgnc_symbol,
        description
      ) %>%
      distinct(),
    
    by = "Protein_ID"
  ) 


LA_Protein_GNHS <- med_FA_protein_DXA_GNHS[med_FA_protein_DXA_GNHS$Outcome_type == "Fat" & med_FA_protein_DXA_GNHS$Exposure == "F0RBC18_2_z",]
DHA_Protein_GNHS <- med_FA_protein_DXA_GNHS[med_FA_protein_DXA_GNHS$Outcome_type == "Fat" & med_FA_protein_DXA_GNHS$Exposure == "F0RBC22_6_z",]

med_FA_protein_DXA_G0 <- read_excel("D:/OneDrive/Papers/2.1 中老年人骨量肌肉和脂肪酸/Output/med_FA_protein_DXA_FDR_G0_FOM2.xlsx",sheet=1)
med_FA_protein_DXA_G0 <- med_FA_protein_DXA_G0 %>%
  mutate(
    Mediator = Mediator %>%
      str_remove("_FOM1_z$")
  )

LA_Protein_G0 <- med_FA_protein_DXA_G0[med_FA_protein_DXA_G0$Outcome_type == "Fat" & med_FA_protein_DXA_G0$Exposure == "LAFA_FOM1_z" & med_FA_protein_DXA_G0$ACME <0,]
DHA_Protein_G0 <- med_FA_protein_DXA_G0[med_FA_protein_DXA_G0$Outcome_type == "Fat" & med_FA_protein_DXA_G0$Exposure == "DHAFA_FOM1_z" & med_FA_protein_DXA_G0$ACME <0,]

writexl::write_xlsx(
  list(
    LA_Protein_GNHS  = LA_Protein_GNHS,
    DHA_Protein_GNHS  = DHA_Protein_GNHS,
    LA_Protein_G0 = LA_Protein_G0,
    DHA_Protein_G0 = DHA_Protein_G0
  ),
  path = "Proteins.xlsx"
)