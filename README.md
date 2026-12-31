# Anti-Influenza (PR8) Assay Analysis (`FA_flu_PR8`)

本文件整理了抗流感病毒測試（`FA_test`）之 R 語言資料前處理、基準換算、生物統計檢定與分面長條圖程式。

## 1. 分析邏輯與設計重點

* **資料讀取相容性**：內建 `read_fa_data()` 函式，優先嘗試透過 `readxl` 或 `openxlsx` 讀取 Excel（`.xlsx`），若環境未安裝相關套件，則自動切換為讀取同名 `.csv` 檔案（自動相容 UTF-8 BOM 與 Big5 編碼）。
* **基準換算（Normalization）**：以純細胞控制組（**TC**, Tissue Control）的 $\text{OD}_{570}$ 平均值作為 **100%** 基準，將所有樣本換算為細胞存活率／保護率百分比（`Pct_TC`）。
* **生物統計檢定**：
  1. 先進行整體單因子變異數分析（**One-way ANOVA**）。
  2. 以純病毒控制組（**VC**, Virus Control）為基準，對各材料組別進行 **Welch's t-test**（不假設等變異數）。
  3. 採用 **Holm 法**進行多重比較校正（`p.adjust(..., method = "holm")`），並標註顯著水準（`*` $p < 0.05$、`**` $p < 0.01$、`***` $p < 0.001$）。
* **圖表視覺化（分面等寬長條圖）**：
  * 使用 `facet_grid` 將 `Control`（`VC`、`TC`）與 `Materials`（各濃度材料組）分區並排，且不額外在圖面上壓字。
  * 透過獨立計算單根長條寬度（`single_bar_w`），讓左側 `VC` 與 `TC` 長條寬度與右側材料長條一致。

---

## 2. 環境需求

執行前請確保 R 環境已安裝以下核心套件：

```r
install.packages(c("dplyr", "ggplot2"))
# 若需直接讀取 .xlsx，可選裝：
# install.packages(c("readxl", "openxlsx"))
```

---

## 3. 完整 R 語言程式碼 (`FA_flu_PR8.R`)

```r
library(dplyr)
library(ggplot2)

# 1. 讀取資料（支援 xlsx 三層備援，自動相容 UTF-8 BOM 與 Big5 編碼）
read_fa_data <- function(xlsx_path = "FA_test.xlsx", sheet_name = "工作表1", csv_path = "FA_test.csv") {
  if (requireNamespace("readxl", quietly = TRUE)) {
    df <- readxl::read_excel(xlsx_path, sheet = sheet_name)
  } else if (requireNamespace("openxlsx", quietly = TRUE)) {
    df <- openxlsx::read.xlsx(xlsx_path, sheet = sheet_name)
  } else if (file.exists(csv_path)) {
    df <- tryCatch(
      read.csv(csv_path, fileEncoding = "UTF-8-BOM", check.names = FALSE),
      error = function(e) read.csv(csv_path, fileEncoding = "BIG5", check.names = FALSE)
    )
  } else {
    stop(
      "找不到可讀 Excel 的套件（readxl / openxlsx），且目錄下無 FA_test.csv。\n",
      "請在 Excel 將 FA_test.xlsx 另存為 FA_test.csv 放在同一資料夾，或執行 install.packages('readxl')。"
    )
  }
  names(df)[1:3] <- c("Group", "Conc", "OD570")
  df %>%
    mutate(
      Group = trimws(as.character(Group)),
      Conc  = suppressWarnings(as.numeric(Conc)),
      OD570 = as.numeric(OD570)
    )
}

raw_df <- read_fa_data("FA_test.xlsx", sheet_name = "工作表1", csv_path = "FA_test.csv")

# 2. 以 TC 平均值為 100% 基準換算
tc_mean <- raw_df %>%
  filter(Group == "TC") %>%
  summarise(m = mean(OD570, na.rm = TRUE)) %>%
  pull(m)

df <- raw_df %>%
  mutate(
    Pct_TC    = (OD570 / tc_mean) * 100,
    Condition = ifelse(Group %in% c("TC", "VC"), Group, paste0(Group, "_", Conc))
  )

# 3. One-way ANOVA + 各處理組 vs. VC 的 Welch t 檢定（Holm 多重比較校正）
anova_model <- stats::aov(Pct_TC ~ Condition, data = df)
print(summary(anova_model))

vc_vals <- df %>% filter(Group == "VC") %>% pull(Pct_TC)

comp_df <- df %>%
  filter(!Group %in% c("TC", "VC")) %>%
  group_by(Group, Conc, Condition) %>%
  summarise(
    n        = n(),
    mean_pct = mean(Pct_TC, na.rm = TRUE),
    sd_pct   = sd(Pct_TC, na.rm = TRUE),
    p_raw    = stats::t.test(Pct_TC, vc_vals, var.equal = FALSE)$p.value,
    .groups  = "drop"
  ) %>%
  mutate(
    p_adj = stats::p.adjust(p_raw, method = "holm"),
    sig = case_when(
      p_adj < 0.001 ~ "***",
      p_adj < 0.01  ~ "**",
      p_adj < 0.05  ~ "*",
      TRUE          ~ "ns"
    ),
    Panel  = "Materials",
    Conc_f = factor(Conc, levels = c(3.125, 6.25, 12.5, 25, 50, 100))
  )

print(comp_df %>% select(Condition, mean_pct, sd_pct, p_raw, p_adj, sig))

# 4. 建立 TC、VC 控制組資料（作為獨立一組放進圖中）
ctrl_df <- df %>%
  filter(Group %in% c("TC", "VC")) %>%
  group_by(Group, Conc, Condition) %>%
  summarise(
    n        = n(),
    mean_pct = mean(Pct_TC, na.rm = TRUE),
    sd_pct   = sd(Pct_TC, na.rm = TRUE),
    .groups  = "drop"
  ) %>%
  mutate(
    p_raw  = NA_real_,
    p_adj  = NA_real_,
    sig    = "ns",
    Panel  = "Control",
    Conc_f = factor(Group, levels = c("VC", "TC"))
  )

plot_df <- bind_rows(
  ctrl_df %>% mutate(Conc_f = as.character(Conc_f)),
  comp_df %>% mutate(Conc_f = as.character(Conc_f))
) %>%
  mutate(
    Panel  = factor(Panel, levels = c("Control", "Materials")),
    Group  = factor(Group, levels = c("VC", "TC", "FA-RT", "FA-180", "FA-210", "FA-240")),
    Conc_f = factor(Conc_f, levels = c("VC", "TC", "3.125", "6.25", "12.5", "25", "50", "100"))
  )

ctrl_plot <- filter(plot_df, Panel == "Control")
mat_plot  <- filter(plot_df, Panel == "Materials")

# 單根 bar 寬度對齊：Materials 每槽 4 根 (width = 0.7) 約為 0.175
single_bar_w <- 0.7 / 4
dodge_pos    <- position_dodge(width = 0.8)

# 5. 繪製長條圖並存檔（VC/TC 與材料單根 bar 等寬、無額外文字標註）
p <- ggplot(mapping = aes(x = Conc_f, y = mean_pct, fill = Group)) +
  # Control 區（單根 bar 寬度對齊 Materials）
  geom_col(data = ctrl_plot, width = single_bar_w) +
  geom_errorbar(
    data = ctrl_plot,
    aes(ymin = pmax(0, mean_pct - sd_pct), ymax = mean_pct + sd_pct),
    width = single_bar_w * 0.45
  ) +
  # Materials 區（4 組並排）
  geom_col(data = mat_plot, position = dodge_pos, width = 0.7) +
  geom_errorbar(
    data = mat_plot,
    aes(ymin = pmax(0, mean_pct - sd_pct), ymax = mean_pct + sd_pct),
    position = dodge_pos,
    width = 0.25
  ) +
  geom_text(
    data = filter(mat_plot, sig != "ns"),
    aes(label = sig, y = mean_pct + sd_pct + 1.5),
    position = dodge_pos,
    size = 4,
    vjust = 0
  ) +
  facet_grid(~ Panel, scales = "free_x", space = "free_x") +
  scale_fill_manual(values = c(
    "VC"     = "#d95f02",
    "TC"     = "#2b8cbe",
    "FA-RT"  = "#7f8c8d",
    "FA-180" = "#3498db",
    "FA-210" = "#e67e22",
    "FA-240" = "#27ae60"
  )) +
  labs(
    title = "Anti-Influenza Activity Normalized to TC (100%)",
    subtitle = "Mean ± SD; Welch t-test vs. VC (Holm-adjusted: *p<0.05, **p<0.01, ***p<0.001)",
    x = "Group / Concentration (µg/mL)",
    y = "Cell Viability / Protection (% of TC)",
    fill = "Group"
  ) +
  theme_classic(base_size = 12) +
  theme(
    legend.position = "top",
    strip.background = element_rect(fill = "#f0f3f5", color = NA),
    strip.text = element_text(face = "bold"),
    plot.title.position = "plot",
    plot.margin = margin(t = 10, r = 20, b = 10, l = 10)
  )

print(p)
ggsave("FA_antiviral_barplot.png", plot = p, width = 11.5, height = 6, dpi = 300)

# （選用）匯出換算與檢定結果表
write.csv(comp_df, "FA_summary_stats.csv", row.names = FALSE, fileEncoding = "UTF-8-BOM")
```

---

## 4. 輸出檔案

* `FA_antiviral_barplot.png`：300 DPI 高解析度抗流感活性分面長條圖（`11.5 × 6 in`）。
* `FA_summary_stats.csv`：各材料濃度組之百分比均值、標準差與多重比較校正後 $p$ 值摘要表。