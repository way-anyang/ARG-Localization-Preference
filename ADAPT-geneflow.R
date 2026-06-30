# =============================================================================
# 基于 Stewart-Levin (1977) 改进的 ARG 定位演化模型 (基因流版)
# 设定：ns=灰色(敏感), nr=红色(染色体), np=蓝色(质粒)
# 新增逻辑：m_pr (质粒转染色体速率), m_rp (染色体转质粒速率)
# =============================================================================

if (!require("deSolve")) install.packages("deSolve")
if (!require("ggplot2")) install.packages("ggplot2")
if (!require("tidyr")) install.packages("tidyr")
if (!require("patchwork")) install.packages("patchwork")

library(deSolve)
library(ggplot2)
library(tidyr)
library(patchwork)

# 1. 定义包含基因流 (Gene Flow) 的 ODE 系统
stewart_levin_model <- function(t, state, parameters) {
  with(as.list(c(state, parameters)), {
    
    # --- 收益逻辑 ---
    omega_r <- mu * exp(-sigma2 * 0.4) 
    omega_p <- (1 - exp(-mu * k)) * exp(-sigma2 * 0.8) - alpha
    omega_s <- -A 
    
    N <- ns + nr + np
    Phi <- max(0, 1 - N/K) # 资源限制因子
    
    # --- 微分方程 ---
    # ns: 敏感菌 (增长 + 质粒丢失 - 被接合 - 稀释)
    dns <- ns * r * (1 + omega_s) * Phi + tau * np - gamma * np * ns - D * ns
    
    # dnr: 染色体耐药菌 (增长 + 基因从质粒跳入 - 基因跳出到质粒 - 稀释)
    dnr <- nr * r * (1 + omega_r) * Phi + (m_pr * np) - (m_rp * nr) - D * nr
    
    # dnp: 质粒耐药菌 (增长 + 接合获得 + 基因从染色体跳入 - 基因跳出 - 丢失 - 稀释)
    dnp <- np * r * (1 + omega_p) * Phi + gamma * np * ns - tau * np + (m_rp * nr) - (m_pr * np) - D * np
    
    return(list(c(dns, dnr, dnp)))
  })
}

# 2. 模拟运行包装函数
run_sim <- function(mu, sigma2, gamma=0.05, m_pr=0.005, m_rp=0.01) {
  times <- seq(0, 400, by = 1)
  state <- c(ns = 0.5, nr = 0.01, np = 0.01)
  params <- c(r = 1, mu = mu, sigma2 = sigma2, alpha = 0.1, 
              k = 8, gamma = gamma, tau = 0.01, K = 1, D = 0.1, A = 0.5,
              m_pr = m_pr, m_rp = m_rp)
  out <- ode(y = state, times = times, func = stewart_levin_model, parms = params)
  return(as.data.frame(out))
}

# =============================================================================
# A. 绘制时间序列图 (3x3 矩阵)
# =============================================================================
mu_vals <- c(0.4, 0.6, 0.8)
sigma_vals <- c(0.1, 0.5, 1.0)
param_grid <- expand.grid(mu = mu_vals, sigma2 = sigma_vals)

plot_case_grid <- function(mu_val, sigma_val) {
  df <- run_sim(mu = mu_val, sigma2 = sigma_val)
  ggplot(pivot_longer(df, -time), aes(x=time, y=value, color=name)) +
    geom_line(size=1) +
    scale_color_manual(values=c("ns"="#999999", "nr"="#8E0F31", "np"="#066190"),
                       labels=c("敏感菌", "染色体", "质粒")) +
    labs(subtitle = paste0("mu=", mu_val, ", sigma2=", sigma_val), x="", y="") +
    theme_minimal() + theme(legend.position = "none", plot.subtitle = element_text(size = 8))
}

plot_list <- lapply(1:nrow(param_grid), function(i) plot_case_grid(param_grid$mu[i], param_grid$sigma2[i]))
final_grid_plot <- wrap_plots(plot_list, ncol = 3) + 
  plot_annotation(title = "包含基因流的 ARG 定位演化动力学", theme = theme(plot.title = element_text(hjust=0.5)))
print(final_grid_plot)

# =============================================================================
# B. 绘制平滑演化边界图
# =============================================================================
mu_vec <- seq(0.1, 1, length.out = 60)
sigma2_vec <- seq(0, 2, length.out = 60)
res_matrix <- expand.grid(mu = mu_vec, sigma2 = sigma2_vec)

cat("正在扫描演化边界...\n")
res_matrix$winner_val <- sapply(1:nrow(res_matrix), function(i) {
  out <- run_sim(res_matrix$mu[i], res_matrix$sigma2[i])
  final <- tail(out, 1)
  return(final$np - final$nr)
})

p_boundary <- ggplot(res_matrix, aes(x=mu, y=sigma2, z=winner_val)) +
  geom_raster(aes(fill = winner_val), interpolate = TRUE) +
  stat_contour(breaks = 0, color = "white", size = 1) +
  scale_fill_gradient2(low = "#8E0F31", mid = "white", high = "#066190", midpoint = 0, name="np-nr") +
  labs(title = "基因流背景下的演化边界", x="收益均值 (mu)", y="表现方差 (sigma^2)") +
  theme_minimal()
print(p_boundary)
# 1. 定义包含基因流 (Gene Flow) 的 ODE 系统
stewart_levin_model <- function(t, state, parameters) {
  with(as.list(c(state, parameters)), {
    
    # --- 收益逻辑 ---
    omega_r <- mu * exp(-sigma2 * 0.4) 
    omega_p <- (1 - exp(-mu * k)) * exp(-sigma2 * 0.8) - alpha
    omega_s <- -A 
    
    N <- ns + nr + np
    Phi <- max(0, 1 - N/K) # 资源限制因子
    
    # --- 微分方程 ---
    # ns: 敏感菌 (增长 + 质粒丢失 - 被接合 - 稀释)
    dns <- ns * r * (1 + omega_s) * Phi + tau * np - gamma * np * ns - D * ns
    
    # dnr: 染色体耐药菌 (增长 + 基因从质粒跳入 - 基因跳出到质粒 - 稀释)
    dnr <- nr * r * (1 + omega_r) * Phi + (m_pr * np) - (m_rp * nr) - D * nr
    
    # dnp: 质粒耐药菌 (增长 + 接合获得 + 基因从染色体跳入 - 基因跳出 - 丢失 - 稀释)
    dnp <- np * r * (1 + omega_p) * Phi + gamma * np * ns - tau * np + (m_rp * nr) - (m_pr * np) - D * np
    
    return(list(c(dns, dnr, dnp)))
  })
}

# 2. 模拟运行包装函数
run_sim <- function(mu, sigma2, gamma=0.05, m_pr=0.005, m_rp=0.01) {
  times <- seq(0, 400, by = 1)
  state <- c(ns = 0.5, nr = 0.01, np = 0.01)
  params <- c(r = 1, mu = mu, sigma2 = sigma2, alpha = 0.1, 
              k = 8, gamma = gamma, tau = 0.01, K = 1, D = 0.1, A = 0.5,
              m_pr = m_pr, m_rp = m_rp)
  out <- ode(y = state, times = times, func = stewart_levin_model, parms = params)
  return(as.data.frame(out))
}

ggsave("D:/GutMbio/结果/paper/4/geneflow.pdf", p_boundary, width = 9, height = 8)













library(deSolve)
library(ggplot2)
library(tidyr)
library(dplyr)
library(patchwork)

# --- 1. 核心 ODE 模型 (保持不变) ---
stewart_levin_model <- function(t, state, parameters) {
  with(as.list(c(state, parameters)), {
    omega_r <- mu * exp(-sigma2 * 0.4) 
    omega_p <- (1 - exp(-mu * k)) * exp(-sigma2 * 0.8) - alpha
    omega_s <- -A 
    N <- ns + nr + np
    Phi <- max(0, 1 - N/K)
    
    dns <- ns * r * (1 + omega_s) * Phi + tau * np - gamma * np * ns - D * ns
    dnr <- nr * r * (1 + omega_r) * Phi + (m_pr * np) - (m_rp * nr) - D * nr
    dnp <- np * r * (1 + omega_p) * Phi + gamma * np * ns - tau * np + (m_rp * nr) - (m_pr * np) - D * np
    
    return(list(c(dns, dnr, dnp)))
  })
}

# --- 2. 批量计算包装函数 ---
get_value_grid <- function(mu_vec, sigma2_vec, m_pr, m_rp) {
  grid <- expand.grid(mu = mu_vec, sigma2 = sigma2_vec)
  grid$val <- sapply(1:nrow(grid), function(i) {
    state <- c(ns = 0.5, nr = 0.01, np = 0.01)
    params <- c(r = 1, mu = grid$mu[i], sigma2 = grid$sigma2[i], alpha = 0.1, 
                k = 8, gamma = 0.05, tau = 0.01, K = 1, D = 0.1, A = 0.5,
                m_pr = m_pr, m_rp = m_rp)
    out <- ode(y = state, times = seq(0, 400, by = 10), func = stewart_levin_model, parms = params)
    final <- as.data.frame(tail(out, 1))
    # 计算目标 Value: (np - nr) / (np + nr)
    return((final$np - final$nr) / (final$np + final$nr))
  })
  grid$scenario <- paste0("m_pr=", m_pr, ", m_rp=", m_rp)
  return(grid)
}

# --- 3. 设置参数扫描范围 ---
mu_vec <- seq(0.1, 1, length.out = 40)
sigma2_vec <- seq(0, 2, length.out = 40)

# 基线数据 (m_pr = m_rp = 0)
baseline <- get_value_grid(mu_vec, sigma2_vec, 0, 0)

# 场景 2 数据 (m_rp 占优或较大)
scen2_params <- list(c(0.005, 0.01), c(0.001, 0.01), c(0.05, 0.1), c(0.01, 0.1))
data2 <- do.call(rbind, lapply(scen2_params, function(p) get_value_grid(mu_vec, sigma2_vec, p[1], p[2])))

# 场景 3 数据 (m_pr 占优或较大)
scen3_params <- list(c(0.01, 0.005), c(0.01, 0.001), c(0.1, 0.05), c(0.1, 0.01))
data3 <- do.call(rbind, lapply(scen3_params, function(p) get_value_grid(mu_vec, sigma2_vec, p[1], p[2])))

# --- 4. 绘图函数 ---
plot_comparison <- function(target_data, baseline_data, title) {
  ggplot() +
    # 绘制基线 (虚线)
    stat_contour(data = baseline_data, aes(x=mu, y=sigma2, z=val, linetype = "Baseline (m=0)"), 
                 breaks = c(-0.1, 0.1), color = "black") +
    # 绘制不同基因流参数下的线 (实线，颜色区分参数)
    stat_contour(data = target_data, aes(x=mu, y=sigma2, z=val, color = scenario), 
                 breaks = c(-0.1, 0.1), size = 0.8) +
    scale_linetype_manual(name = "Reference", values = c("dashed")) +
    scale_color_brewer(palette = "Set1", name = "Gene Flow Rates") +
    labs(title = title, 
         subtitle = "Lines represent Value = -0.1 and 0.1",
         x = expression(mu), y = expression(sigma^2)) +
    theme_bw() +
    theme(legend.position = "right")
}

# --- 5. 生成图表 ---
p1 <- plot_comparison(data2, baseline, "Scenario 2: Higher m_rp (Plasmid to Chromosome focus)")
p2 <- plot_comparison(data3, baseline, "Scenario 3: Higher m_pr (Chromosome to Plasmid focus)")

# 拼接显示
ggsave("D:/GutMbio/结果/paper/4/geneflow_改变rp比例_Higherrp.pdf", p1, width = 9, height = 8)
ggsave("D:/GutMbio/结果/paper/4/geneflow_改变rp比例_Higherpr.pdf", p2, width = 9, height = 8)







# =============================================================================
# 基于 Stewart-Levin (1977) 改进的 ARG 定位演化模型 (区间上色版)
# =============================================================================

if (!require("deSolve")) install.packages("deSolve")
if (!require("ggplot2")) install.packages("ggplot2")
if (!require("tidyr")) install.packages("tidyr")
if (!require("dplyr")) install.packages("dplyr")

library(deSolve)
library(ggplot2)
library(tidyr)
library(dplyr)

# 1. ODE 系统定义
stewart_levin_model <- function(t, state, parameters) {
  with(as.list(c(state, parameters)), {
    omega_r <- mu * exp(-sigma2 * 0.4) 
    omega_p <- (1 - exp(-mu * k)) * exp(-sigma2 * 0.8) - alpha
    omega_s <- -A 
    
    N <- ns + nr + np
    Phi <- max(0, 1 - N/K)
    
    dns <- ns * r * (1 + omega_s) * Phi + tau * np - gamma * np * ns - D * ns
    dnr <- nr * r * (1 + omega_r) * Phi + (m_pr * np) - (m_rp * nr) - D * nr
    dnp <- np * r * (1 + omega_p) * Phi + gamma * np * ns - tau * np + (m_rp * nr) - (m_pr * np) - D * np
    
    return(list(c(dns, dnr, dnp)))
  })
}

# 2. 模拟计算包装函数
get_value_grid <- function(mu_vec, sigma2_vec, m_pr, m_rp, label, type) {
  grid <- expand.grid(mu = mu_vec, sigma2 = sigma2_vec)
  grid$val <- sapply(1:nrow(grid), function(i) {
    state <- c(ns = 0.5, nr = 0.01, np = 0.01)
    params <- c(r = 1, mu = grid$mu[i], sigma2 = grid$sigma2[i], alpha = 0.1, 
                k = 8, gamma = 0.05, tau = 0.01, K = 1, D = 0.1, A = 0.5,
                m_pr = m_pr, m_rp = m_rp)
    # 运行至 400 时间步以确保趋于稳定
    out <- ode(y = state, times = c(0, 400), func = stewart_levin_model, parms = params)
    final <- as.data.frame(tail(out, 1))
    v <- (final$np - final$nr) / (final$np + final$nr)
    return(if(is.nan(v)) 0 else v)
  })
  grid$label <- label
  grid$type <- type
  return(grid)
}

# 3. 执行高密度参数扫描 (增加至 80 以获得平滑填充)
mu_vec <- seq(0.1, 1, length.out = 60)
sigma2_vec <- seq(0, 2, length.out = 60)

cat("正在计算演化数据，请稍候...\n")
baseline   <- get_value_grid(mu_vec, sigma2_vec, 0, 0, "m_pr=m_rp=0", "baseline")
blue_dash  <- get_value_grid(mu_vec, sigma2_vec, 0.002, 0.004, "m_pr=0.005, m_rp=0.01", "blue_dash")
blue_solid <- get_value_grid(mu_vec, sigma2_vec, 0.005, 0.01, "m_pr=0.05, m_rp=0.1", "blue_solid")
red_dash   <- get_value_grid(mu_vec, sigma2_vec, 0.004, 0.002, "m_pr=0.01, m_rp=0.005", "red_dash")
red_solid  <- get_value_grid(mu_vec, sigma2_vec, 0.01, 0.005, "m_pr=0.1, m_rp=0.05", "red_solid")

all_data <- rbind(baseline, blue_dash, blue_solid, red_dash, red_solid)

# 4. 绘图：区间上色 + 等高线
p_final <- ggplot() +
  # --- 填充层 (注意：必须先画填充层，否则会遮盖线条) ---
  # 基线填充 (灰色)
  geom_contour_filled(data = subset(all_data, type == "baseline"), 
                      aes(x = mu, y = sigma2, z = val),
                      breaks = c(-0.1, 0.1), fill = "grey70", alpha = 0.4) +
  # 蓝色组填充
  geom_contour_filled(data = subset(all_data, type %in% c("blue_dash", "blue_solid")), 
                      aes(x = mu, y = sigma2, z = val, group = type),
                      breaks = c(-0.1, 0.1), fill = "#066190", alpha = 0.25) +
  # 红色组填充
  geom_contour_filled(data = subset(all_data, type %in% c("red_dash", "red_solid")), 
                      aes(x = mu, y = sigma2, z = val, group = type),
                      breaks = c(-0.1, 0.1), fill = "#8E0F31", alpha = 0.25) +
  
  # --- 线条层 ---
  stat_contour(data = all_data, aes(x = mu, y = sigma2, z = val, color = type, linetype = type),
               breaks = c(-0.1, 0.1), linewidth = 0.9) +
  
  # --- 映射与样式 ---
  scale_color_manual(
    values = c(
      "baseline" = "black",
      "blue_dash" = "#066190", "blue_solid" = "#066190",
      "red_dash" = "#8E0F31", "red_solid" = "#8E0F31"
    ),
    labels = c(
      "baseline" = "Baseline (m=0)",
      "blue_dash" = "m_pr=0.002, m_rp=0.004", "blue_solid" = "m_pr=0.005, m_rp=0.01",
      "red_dash" = "m_pr=0.004, m_rp=0.002", "red_solid" = "m_pr=0.01, m_rp=0.005"
    )
  ) +
  scale_linetype_manual(
    values = c(
      "baseline" = "dashed",
      "blue_dash" = "dashed", "blue_solid" = "solid",
      "red_dash" = "dashed", "red_solid" = "solid"
    ),
    guide = "none" 
  ) +
  labs(
    title = "Evolutionary Boundaries: Gene Flow Impacts",
    subtitle = "Shaded areas: |(np-nr)/(np+nr)| < 0.1 (Coexistence/Transition Zone)",
    x = expression(Benefit~Mean~(mu)),
    y = expression(Performance~Variance~(sigma^2)),
    color = "Gene Flow Parameters"
  ) +
  theme_minimal() +
  theme(
    legend.position = "right",
    panel.grid.minor = element_blank(),
    plot.title = element_text(face = "bold", size = 14)
  )

# 5. 保存与打印
# 请确保 D:/GutMbio/结果/paper/4/ 路径存在
tryCatch({
  ggsave("D:/GutMbio/结果/paper/4/geneflow_改变强度_区间填充.pdf", p_final, width = 10, height = 8)
  cat("文件已成功保存至指定路径。\n")
}, error = function(e) {
  cat("保存失败，请检查路径是否存在：", e$message, "\n")
  ggsave("geneflow_output_fallback.pdf", p_final, width = 10, height = 8)
})

print(p_final)