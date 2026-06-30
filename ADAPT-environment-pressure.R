if (!require("deSolve")) install.packages("deSolve")
if (!require("ggplot2")) install.packages("ggplot2")
if (!require("tidyr")) install.packages("tidyr")
if (!require("patchwork")) install.packages("patchwork")

library(deSolve)
library(ggplot2)
library(tidyr)
library(patchwork)

# 1. 定义包含动态压力和收益修正的 ODE 系统
stewart_levin_complete <- function(t, state, parameters) {
  with(as.list(c(state, parameters)), {
    
    # --- 动态压力 A(t) ---
    # 采用正弦波动模拟周期性环境压力
    current_A <- A_base * (1 + sin(2 * pi * t / period))
    
    # --- 修正后的收益逻辑 ---
    omega_s <- -current_A  # 敏感菌
    
    # 耐药菌收益：考虑 mu 抵御压力的能力 (exp(-mu))
    residual_impact <- exp(-mu)
    omega_r <- (mu * exp(-sigma2 * 0.7)) - (current_A * residual_impact)
    omega_p <- ((1 - exp(-mu * k)) * exp(-sigma2 * 0.9) - alpha) - (current_A * residual_impact)
    
    N <- ns + nr + np
    Phi <- max(0, 1 - N/K) 
    
    # --- 微分方程 ---
    dns <- ns * r * (1 + omega_s) * Phi + tau * np - gamma * np * ns - D * ns
    dnr <- nr * r * (1 + omega_r) * Phi + (m_pr * np) - (m_rp * nr) - D * nr
    dnp <- np * r * (1 + omega_p) * Phi + gamma * np * ns - tau * np + (m_rp * nr) - (m_pr * np) - D * np
    
    return(list(c(dns, dnr, dnp), A_val = current_A))
  })
}

# 2. 模拟运行包装函数
run_sim_dynamic <- function(mu_val, sigma_val) {
  times <- seq(0, 400, by = 1)
  state <- c(ns = 0.5, nr = 0.05, np = 0.05)
  # 固定其他参数，仅改变 mu 和 sigma2
  params <- c(r = 1, mu = mu_val, sigma2 = sigma_val, alpha = 0.1, 
              k = 8, gamma = 0.05, tau = 0.01, K = 1, D = 0.1,
              m_pr = 0.01, m_rp = 0.005, 
              A_base = 0.3, period = 100) # 环境压力参数
  
  out <- ode(y = state, times = times, func = stewart_levin_complete, parms = params)
  return(as.data.frame(out))
}

# 3. 绘制 3x3 矩阵图
mu_vals <- c(0.2, 0.5, 0.8)
sigma_vals <- c(0.1, 1, 2)
param_grid <- expand.grid(mu = mu_vals, sigma2 = sigma_vals)

plot_case_grid_dynamic <- function(mu_val, sigma_val) {
  df <- run_sim_dynamic(mu_val, sigma_val)
  
  # 将细菌数据转为长格式
  df_long <- pivot_longer(df, cols = c(ns, nr, np), names_to = "species", values_to = "density")
  
  ggplot(df) +
    # 绘制环境压力背景 (填充淡橙色)
    geom_area(aes(x = time, y = A_val), fill = "#E69F00", alpha = 0.15) +
    # 绘制压力线条 (虚线)
    geom_line(aes(x = time, y = A_val), color = "#E69F00", linetype = "dashed", alpha = 0.5) +
    # 绘制细菌种群曲线
    geom_line(data = df_long, aes(x = time, y = density, color = species), linewidth = 0.8) +
    scale_color_manual(values = c("ns" = "#999999", "nr" = "#8E0F31", "np" = "#066190"),
                       labels = c("敏感菌", "染色体", "质粒")) +
    # 设置双坐标轴：左侧为密度，右侧展示压力 A(t)
    scale_y_continuous(
      name = "Density",
      sec.axis = sec_axis(~., name = "A(t)")
    ) +
    labs(subtitle = paste0("mu=", mu_val, ", sigma2=", sigma_val), x = "", y = "") +
    theme_minimal() +
    theme(
      legend.position = "none",
      plot.subtitle = element_text(size = 8),
      axis.text.y.right = element_text(color = "#000000"),
      axis.title.y.right = element_text(color = "#000000", size = 7)
    )
}

# 生成 3x3 图阵
plot_list <- lapply(1:nrow(param_grid), function(i) {
  plot_case_grid_dynamic(param_grid$mu[i], param_grid$sigma2[i])
})

final_grid_plot <- wrap_plots(plot_list, ncol = 3) + 
  plot_annotation(
    title = "动态压力下包含基因流的 ARG 定位演化矩阵",
    subtitle = "阴影区域/虚线表示环境压力 A(t) 的波动",
    theme = theme(plot.title = element_text(hjust = 0.5, face = "bold"),
                  plot.subtitle = element_text(hjust = 0.5))
  )

# 输出
print(final_grid_plot)
ggsave("D:/GutMbio/结果/paper/4/环境-正弦.pdf" ,final_grid_plot, width = 8, height = 6)

library(deSolve)
library(ggplot2)
library(tidyr)

# 1. 定义 ODE 系统
stewart_levin_single <- function(t, state, parameters) {
  with(as.list(c(state, parameters)), {
    
    # 动态压力 A(t)
    current_A <- A_base * (1 + sin(2 * pi * t / period))
    
    # 收益逻辑
    omega_s <- -current_A
    residual_impact <- exp(-mu)
    omega_r <- (mu * exp(-sigma2 * 0.4)) - (current_A * residual_impact)
    omega_p <- ((1 - exp(-mu * k)) * exp(-sigma2 * 0.6) - alpha) - (current_A * residual_impact)
    
    N <- ns + nr + np
    Phi <- max(0, 1 - N/K) 
    
    # 微分方程
    dns <- ns * r * (1 + omega_s) * Phi + tau * np - gamma * np * ns - D * ns
    dnr <- nr * r * (1 + omega_r) * Phi + (m_pr * np) - (m_rp * nr) - D * nr
    dnp <- np * r * (1 + omega_p) * Phi + gamma * np * ns - tau * np + (m_rp * nr) - (m_pr * np) - D * np
    
    return(list(c(dns, dnr, dnp), A_val = current_A))
  })
}

# 2. 设置特定参数: mu=0.4, sigma2=1.0
params <- c(r = 1, mu = 0.4, sigma2 = 1.0, alpha = 0.1, 
            k = 8, gamma = 0.05, tau = 0.01, K = 1, D = 0.1,
            m_pr = 0.01, m_rp = 0.005, 
            A_base = 0.5, period = 100)

times <- seq(0, 400, by = 1)
state <- c(ns = 0.5, nr = 0.05, np = 0.05)

# 3. 运行模拟
out <- ode(y = state, times = times, func = stewart_levin_single, parms = params)
df <- as.data.frame(out)

# 转换长格式用于绘图
df_long <- pivot_longer(df, cols = c(ns, nr, np), names_to = "species", values_to = "density")

# 4. 绘制单张图
p <- ggplot(df) +
  # 环境压力背景
  geom_area(aes(x = time, y = A_val), fill = "#E69F00", alpha = 0.15) +
  geom_line(aes(x = time, y = A_val), color = "#E69F00", linetype = "dashed", alpha = 0.5) +
  # 细菌种群曲线
  geom_line(data = df_long, aes(x = time, y = density, color = species), linewidth = 1) +
  scale_color_manual(values = c("ns" = "#999999", "nr" = "#8E0F31", "np" = "#066190"),
                     labels = c("敏感菌 (ns)", "染色体抗性 (nr)", "质粒抗性 (np)")) +
  scale_y_continuous(
    name = "Density",
    sec.axis = sec_axis(~., name = "Environmental Stress A(t)")
  ) +
  labs(title = "ARG Evolution: mu=0.4, sigma2=1.0",
       subtitle = "High fitness cost (sigma2) and low benefit (mu)",
       x = "Time", 
       color = "Strain Type") +
  theme_minimal() +
  theme(
    legend.position = "bottom",
    axis.title.y.right = element_text(color = "#E69F00"),
    axis.text.y.right = element_text(color = "#E69F00")
  )

ggsave("D:/GutMbio/结果/paper/4/交替例子.pdf" , p, width = 3.5, height = 4)





if (!require("deSolve")) install.packages("deSolve")
if (!require("ggplot2")) install.packages("ggplot2")
if (!require("tidyr")) install.packages("tidyr")
if (!require("patchwork")) install.packages("patchwork")

library(deSolve)
library(ggplot2)
library(tidyr)
library(patchwork)

# ==========================================
# 1. 定义包含渐强压力 (Asymptotic Pressure) 的 ODE 系统
# ==========================================
stewart_levin_asymptotic <- function(t, state, parameters) {
  with(as.list(c(state, parameters)), {
    
    # --- A(t): 渐强并趋于平缓 ---
    # current_A 从 0 开始，随时间增加趋近于 A_max
    current_A <- A_max * (1 - exp(-k_rise * t))
    
    # --- 收益逻辑 (受到 A_t 影响) ---
    omega_s <- -current_A  
    
    # 耐药菌收益：mu 越高，受残留压力影响越小
    residual_impact <- exp(-mu) 
    omega_r <- (mu * exp(-sigma2 * 0.7)) - (current_A * residual_impact)
    omega_p <- ((1 - exp(-mu * k)) * exp(-sigma2 * 0.9) - alpha) - (current_A * residual_impact)
    
    N <- ns + nr + np
    Phi <- max(0, 1 - N/K) 
    
    # --- 微分方程 ---
    dns <- ns * r * (1 + omega_s) * Phi + tau * np - gamma * np * ns - D * ns
    dnr <- nr * r * (1 + omega_r) * Phi + (m_pr * np) - (m_rp * nr) - D * nr
    dnp <- np * r * (1 + omega_p) * Phi + gamma * np * ns - tau * np + (m_rp * nr) - (m_pr * np) - D * np
    
    return(list(c(dns, dnr, dnp), A_val = current_A))
  })
}

# ==========================================
# 2. 模拟运行包装函数
# ==========================================
run_sim_asymptotic <- function(mu_val, sigma_val) {
  times <- seq(0, 500, by = 1) 
  state <- c(ns = 0.5, nr = 0.02, np = 0.02)
  params <- c(r = 1, mu = mu_val, sigma2 = sigma_val, alpha = 0.1, 
              k = 8, gamma = 0.05, tau = 0.01, K = 1, D = 0.1,
              m_pr = 0.01, m_rp = 0.005, 
              A_max = 0.8, k_rise = 0.01) # 调快了上升速度以便观察
  
  out <- ode(y = state, times = times, func = stewart_levin_asymptotic, parms = params)
  return(as.data.frame(out))
}

# ==========================================
# 3. 绘制单格图表 (带双 Y 轴)
# ==========================================
plot_case_grid_asymptotic <- function(mu_val, sigma_val) {
  df <- run_sim_asymptotic(mu_val, sigma_val)
  df_long <- pivot_longer(df, cols = c(ns, nr, np), names_to = "species", values_to = "density")
  
  ggplot(df) +
    # 环境压力背景 (对应右轴)
    geom_area(aes(x = time, y = A_val), fill = "#E69F00", alpha = 0.1) +
    geom_line(aes(x = time, y = A_val), color = "#E69F00", linetype = "dashed", linewidth = 0.6) +
    
    # 细菌曲线 (对应左轴)
    geom_line(data = df_long, aes(x = time, y = density, color = species), linewidth = 0.7) +
    
    # 设定双坐标轴
    scale_y_continuous(
      name = "Density", 
      limits = c(0, 1),
      # sec_axis 中的 ~ . 表示右轴与左轴数值 1:1 对应
      sec.axis = sec_axis(~ ., name = "Pressure A(t)")
    ) +
    
    scale_color_manual(values = c("ns" = "#999999", "nr" = "#8E0F31", "np" = "#066190"),
                       labels = c("敏感菌", "染色体", "质粒")) +
    labs(subtitle = paste0("μ=", mu_val, ", σ²=", sigma_val), x = "") +
    theme_minimal() +
    theme(
      legend.position = "none", 
      plot.subtitle = element_text(size = 7, face = "bold"),
      axis.title.y = element_text(size = 8, color = "black"),
      # 对右侧轴标题和刻度进行着色，突出其对应关系
      axis.title.y.right = element_text(size = 8, color = "#E69F00"),
      axis.text.y.right = element_text(color = "#E69F00", size = 7),
      axis.text.y.left = element_text(size = 7),
      panel.grid.minor = element_blank()
    )
}

# ==========================================
# 4. 生成 3x3 矩阵图
# ==========================================
mu_vals <- c(0.2, 0.5, 0.8)
sigma_vals <- c(0.1, 1, 2)
param_grid <- expand.grid(mu = mu_vals, sigma2 = sigma_vals)

plot_list <- lapply(1:nrow(param_grid), function(i) {
  plot_case_grid_asymptotic(param_grid$mu[i], param_grid$sigma2[i])
})

# 使用 patchwork 组合并添加标注
final_grid_plot <- wrap_plots(plot_list, ncol = 3) + 
  plot_annotation(
    title = "渐强环境压力下的 ARG 定位演化",
    subtitle = "左轴(实线): 细菌密度 | 右轴(橙色虚线): 压力 A(t) 动态",
    theme = theme(
      plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
      plot.subtitle = element_text(hjust = 0.5, size = 10)
    )
  )

# 显示图像
print(final_grid_plot)

# 建议保存时增加宽度以容纳双轴标签
ggsave("D:/GutMbio/结果/paper/4/环境-渐强.pdf" ,final_grid_plot, width = 8, height = 6)








###减弱
if (!require("deSolve")) install.packages("deSolve")
if (!require("ggplot2")) install.packages("ggplot2")
if (!require("tidyr")) install.packages("tidyr")
if (!require("patchwork")) install.packages("patchwork")

library(deSolve)
library(ggplot2)
library(tidyr)
library(patchwork)

# 1. 定义包含衰减压力 (Decaying Pressure) 的 ODE 系统
stewart_levin_decay <- function(t, state, parameters) {
  with(as.list(c(state, parameters)), {
    
    # --- A(t): 从 A_max 指数衰减至 0 ---
    current_A <- A_max * exp(-k_decay * t)
    
    # --- 收益逻辑 (受到 A_t 影响) ---
    omega_s <- -current_A  
    
    # 耐药菌收益：mu 越高，抵抗初始高压的能力越强
    residual_impact <- exp(-mu) 
    omega_r <- (mu * exp(-sigma2 * 0.4)) - (current_A * residual_impact)
    omega_p <- ((1 - exp(-mu * k)) * exp(-sigma2 * 0.6) - alpha) - (current_A * residual_impact)
    
    N <- ns + nr + np
    Phi <- max(0, 1 - N/K) 
    
    # --- 微分方程 (包含基因流 m_pr, m_rp) ---
    dns <- ns * r * (1 + omega_s) * Phi + tau * np - gamma * np * ns - D * ns
    dnr <- nr * r * (1 + omega_r) * Phi + (m_pr * np) - (m_rp * nr) - D * nr
    dnp <- np * r * (1 + omega_p) * Phi + gamma * np * ns - tau * np + (m_rp * nr) - (m_pr * np) - D * np
    
    return(list(c(dns, dnr, dnp), A_val = current_A))
  })
}

# 2. 模拟运行包装函数
run_sim_decay <- function(mu_val, sigma_val) {
  times <- seq(0, 500, by = 1) 
  # 初始状态：在高压起始点，假设敏感菌受抑，耐药菌已有少量存在
  state <- c(ns = 0.5, nr = 0.05, np = 0.05)
  params <- c(r = 1, mu = mu_val, sigma2 = sigma_val, alpha = 0.1, 
              k = 8, gamma = 0.05, tau = 0.01, K = 1, D = 0.1,
              m_pr = 0.01, m_rp = 0.005, 
              A_max = 0.9, k_decay = 0.005) # k_decay 决定压力消失速度
  
  out <- ode(y = state, times = times, func = stewart_levin_decay, parms = params)
  return(as.data.frame(out))
}

# 3. 绘制 3x3 矩阵
mu_vals <- c(0.4, 0.6, 0.8)
sigma_vals <- c(0.1, 0.5, 1.0)
param_grid <- expand.grid(mu = mu_vals, sigma2 = sigma_vals)

plot_case_grid_decay <- function(mu_val, sigma_val) {
  df <- run_sim_decay(mu_val, sigma_val)
  df_long <- pivot_longer(df, cols = c(ns, nr, np), names_to = "species", values_to = "density")
  
  ggplot(df) +
    # 环境压力背景 (淡橙色，随时间衰减)
    geom_area(aes(x = time, y = A_val), fill = "#E69F00", alpha = 0.15) +
    geom_line(aes(x = time, y = A_val), color = "#E69F00", linetype = "dashed", linewidth = 0.5) +
    # 细菌曲线
    geom_line(data = df_long, aes(x = time, y = density, color = species), linewidth = 1) +
    scale_color_manual(values = c("ns" = "#999999", "nr" = "#8E0F31", "np" = "#066190"),
                       labels = c("敏感菌", "染色体", "质粒")) +
    scale_y_continuous(limits = c(0, 1), name = "Density / A(t)") +
    labs(subtitle = paste0("mu=", mu_val, ", sigma2=", sigma_val), x = "", y = "") +
    theme_minimal() +
    theme(legend.position = "none", 
          plot.subtitle = element_text(size = 8, face = "bold"),
          panel.grid.minor = element_blank())
}

plot_list <- lapply(1:nrow(param_grid), function(i) {
  plot_case_grid_decay(param_grid$mu[i], param_grid$sigma2[i])
})

final_grid_plot <- wrap_plots(plot_list, ncol = 3) + 
  plot_annotation(
    title = "环境压力逐渐减弱至 0 下的 ARG 定位演化矩阵",
    subtitle = "橙色虚线表示压力 A(t) 的指数衰减过程；观察敏感菌如何重新夺回领地",
    theme = theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
                  plot.subtitle = element_text(hjust = 0.5))
  )

print(final_grid_plot)








if (!require("deSolve")) install.packages("deSolve")
if (!require("ggplot2")) install.packages("ggplot2")
if (!require("tidyr")) install.packages("tidyr")
if (!require("patchwork")) install.packages("patchwork")

library(deSolve)
library(ggplot2)
library(tidyr)
library(patchwork)

# ==========================================
# 1. 定义脉冲压力 (Pulse/Square Wave) 的 ODE 系统
# ==========================================
stewart_levin_pulse <- function(t, state, parameters) {
  with(as.list(c(state, parameters)), {
    
    # --- A(t): 脉冲函数 (在 0 和 A_max 之间切换) ---
    # 每 pulse_period 时间为一个周期，前 pulse_width 时间有药
    current_A <- if ((t %% pulse_period) < pulse_width) A_max else 0
    
    # --- 收益逻辑 (受到 A_t 影响) ---
    omega_s <- -current_A  
    
    # 耐药菌收益：mu 越高，受 A(t) 抑制越小
    residual_impact <- exp(-mu) 
    omega_r <- (mu * exp(-sigma2 * 0.7)) - (current_A * residual_impact)
    omega_p <- ((1 - exp(-mu * k)) * exp(-sigma2 * 0.9) - alpha) - (current_A * residual_impact)
    
    N <- ns + nr + np
    Phi <- max(0, 1 - N/K) 
    
    # --- 微分方程 ---
    dns <- ns * r * (1 + omega_s) * Phi + tau * np - gamma * np * ns - D * ns
    dnr <- nr * r * (1 + omega_r) * Phi + (m_pr * np) - (m_rp * nr) - D * nr
    dnp <- np * r * (1 + omega_p) * Phi + gamma * np * ns - tau * np + (m_rp * nr) - (m_pr * np) - D * np
    
    return(list(c(dns, dnr, dnp), A_val = current_A))
  })
}

# ==========================================
# 2. 模拟运行包装函数
# ==========================================
run_sim_pulse <- function(mu_val, sigma_val) {
  times <- seq(0, 400, by = 0.5) # 脉冲模型需要更细的时间步长以捕获突变
  state <- c(ns = 0.6, nr = 0.05, np = 0.05)
  params <- c(r = 1, mu = mu_val, sigma2 = sigma_val, alpha = 0.1, 
              k = 8, gamma = 0.05, tau = 0.01, K = 1, D = 0.1,
              m_pr = 0.01, m_rp = 0.005, 
              A_max = 0.5, pulse_period = 100, pulse_width = 30) 
  
  out <- ode(y = state, times = times, func = stewart_levin_pulse, parms = params)
  return(as.data.frame(out))
}

# ==========================================
# 3. 绘制单格图表 (带双 Y 轴)
# ==========================================
plot_case_grid_pulse <- function(mu_val, sigma_val) {
  df <- run_sim_pulse(mu_val, sigma_val)
  df_long <- pivot_longer(df, cols = c(ns, nr, np), names_to = "species", values_to = "density")
  
  ggplot(df) +
    # 1. 右侧轴：脉冲压力背景
    geom_area(aes(x = time, y = A_val), fill = "#E69F00", alpha = 0.15) +
    
    # 2. 左侧轴：细菌种群曲线
    geom_line(data = df_long, aes(x = time, y = density, color = species), linewidth = 0.8) +
    
    # 3. 设定双轴逻辑
    scale_y_continuous(
      name = "Density (Solid)", 
      limits = c(0, 1),
      sec.axis = sec_axis(~ ., name = "A(t)")
    ) +
    
    scale_color_manual(values = c("ns" = "#999999", "nr" = "#8E0F31", "np" = "#066190"),
                       labels = c("敏感菌", "染色体", "质粒")) +
    labs(subtitle = paste0("μ=", mu_val, ", σ²=", sigma_val), x = "Time") +
    theme_minimal() +
    theme(
      legend.position = "none", 
      plot.subtitle = element_text(size = 8, face = "bold"),
      axis.title.y = element_text(size = 8),
      axis.title.y.right = element_text(size = 8, color = "#000000"), # 右轴标题着色
      axis.text.y.right = element_text(color = "#000000", size = 7), # 右轴刻度着色
      panel.grid.minor = element_blank()
    )
}

# ==========================================
# 4. 生成 3x3 矩阵并显示
# ==========================================
mu_vals <- c(0.2, 0.5, 0.8)
sigma_vals <- c(0.1, 1, 2)
param_grid <- expand.grid(mu = mu_vals, sigma2 = sigma_vals)

plot_list <- lapply(1:nrow(param_grid), function(i) {
  plot_case_grid_pulse(param_grid$mu[i], param_grid$sigma2[i])
})

final_grid_plot <- wrap_plots(plot_list, ncol = 3) + 
  plot_annotation(
    title = "脉冲压力下的 ARG 定位演化矩阵",
    subtitle = "左轴(实线): 菌群密度 | 右轴(橙色区域): 给药脉冲 A(t)",
    theme = theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
      plot.subtitle = element_text(hjust = 0.5, size = 10)
    )
  )

print(final_grid_plot)
ggsave("D:/GutMbio/结果/paper/4/环境-脉冲.pdf" ,final_grid_plot, width = 8, height = 6)






library(deSolve)
library(ggplot2)
library(dplyr)

# --- 1. 正弦压力系统 ---
stewart_levin_sin <- function(t, state, parameters) {
  with(as.list(c(state, parameters)), {
    # A(t) 从 0 到 A_max 波动
    current_A <- (A_max / 2) * (1 + sin(2 * pi * freq * t - pi/2))
    
    omega_s <- -current_A
    res_imp <- exp(-mu)
    
    # 动态收益：质粒代价 alpha=0.12, HGT速率 gamma=0.15
    omega_r <- (mu * exp(-sigma2 * 0.4)) - (current_A * res_imp)
    omega_p <- ((1 - exp(-mu * k)) * exp(-sigma2 * 0.6) - alpha) - (current_A * res_imp)
    
    N <- ns + nr + np
    Phi <- max(0, 1 - N/K)
    
    dns <- ns * r * (1 + omega_s) * Phi + tau * np - gamma * np * ns - D_env * ns
    dnr <- nr * r * (1 + omega_r) * Phi + (m_pr * np) - (m_rp * nr) - D_env * nr
    dnp <- np * r * (1 + omega_p) * Phi + gamma * np * ns - tau * np + (m_rp * nr) - (m_pr * np) - D_env * np
    
    return(list(c(dns, dnr, dnp)))
  })
}

# --- 2. 严格双交点判定函数 ---
check_double_crossing <- function(a_max, f) {
  params <- c(r=1, mu=0.8, sigma2=0.3, alpha=0.12, k=8, gamma=0.15, 
              tau=0.02, K=1, D_env=0.1, m_pr=0.001, m_rp=0.001, 
              A_max=a_max, freq=f)
  
  # 运行模拟
  out <- as.data.frame(ode(y=c(ns=0.4, nr=0.3, np=0.3), times=seq(0, 400, by=0.5), 
                           func=stewart_levin_sin, parms=params))
  
  # 检测 tStart (导数拐点：进入受压波动期)
  diff_nr <- diff(out$nr)
  diff_np <- diff(out$np)
  inflect_nr <- which(diff(sign(diff_nr)) != 0)[1]
  inflect_np <- which(diff(sign(diff_np)) != 0)[1]
  
  if(is.na(inflect_nr) || is.na(inflect_np)) return(0)
  tStart <- max(inflect_nr, inflect_np)
  
  # 截取稳态区间
  obs <- out[tStart:nrow(out), ]
  if(nrow(obs) < 50) return(0)
  
  # 计算 nr - np 的符号
  # 符号改变的次数即为交点个数
  diff_val <- obs$nr - obs$np
  # 过滤极小噪声，只记录显著交点
  diff_sign <- sign(ifelse(abs(diff_val) < 0.001, 0, diff_val))
  # 移除连续重复符号，只保留变化点
  sign_changes <- diff(diff_sign[diff_sign != 0])
  num_crossings <- sum(sign_changes != 0)
  
  # 判定：必须至少有两个交点
  return(if(num_crossings >= 2) 1 else 0)
}

# --- 3. 空间扫描 ---
grid_res <- 50 # 分辨率
a_vals <- seq(0.2, 1.8, length.out = grid_res)
f_vals <- seq(0.002, 0.04, length.out = grid_res)
grid <- expand.grid(A_max = a_vals, freq = f_vals)

grid$status <- mapply(check_double_crossing, grid$A_max, grid$freq)

# --- 4. 绘图 ---
ggplot(grid, aes(x = freq, y = A_max, fill = as.factor(status))) +
  geom_tile() +
  scale_fill_manual(values = c("0" = "white", "1" = "#1F78B4"), 
                    labels = c("无交点/单交点", "双交点(稳定轮替)"), name = "判定") +
  labs(title = "正弦压力下 ARG 定位的‘双交点’演化窗口",
       subtitle = "蓝色区域：在进入稳态后 nr 和 np 至少发生了两次优势更替",
       x = "频率 (Frequency)", y = "最大压力 (A_max)") +
  theme_minimal()







if (!require("deSolve")) install.packages("deSolve")
if (!require("ggplot2")) install.packages("ggplot2")
if (!require("dplyr")) install.packages("dplyr")

library(deSolve)
library(ggplot2)
library(dplyr)

# ==========================================
# 1. 定义 ODE 系统 (完全采用你验证成功的结构)
# ==========================================
stewart_levin_final <- function(t, state, parameters) {
  with(as.list(c(state, parameters)), {
    
    # 采用你提供的 A(t) 公式：A_base * (1 + sin(2 * pi * t / period))
    # 这里我们通过 A_max 传入，A_base = A_max / 2
    current_A <- (A_max / 2) * (1 + sin(2 * pi * t * freq)) # freq = 1/period
    
    omega_s <- -current_A
    residual_impact <- exp(-mu)
    
    # 收益逻辑
    omega_r <- (mu * exp(-sigma2 * 0.4)) - (current_A * residual_impact)
    omega_p <- ((1 - exp(-mu * k)) * exp(-sigma2 * 0.6) - alpha) - (current_A * residual_impact)
    
    N <- ns + nr + np
    Phi <- max(0, 1 - N/K) 
    
    dns <- ns * r * (1 + omega_s) * Phi + tau * np - gamma * np * ns - D * ns
    dnr <- nr * r * (1 + omega_r) * Phi + (m_pr * np) - (m_rp * nr) - D * nr
    dnp <- np * r * (1 + omega_p) * Phi + gamma * np * ns - tau * np + (m_rp * nr) - (m_pr * np) - D * np
    
    return(list(c(dns, dnr, dnp)))
  })
}

# ==========================================
# 2. 严格“双交点”判定函数
# ==========================================
check_double_crossing <- function(a_max, f) {
  # 使用你诊断成功的参数组合
  params <- c(r = 1, mu = 0.4, sigma2 = 1.0, alpha = 0.1, 
              k = 8, gamma = 0.05, tau = 0.01, K = 1, D = 0.1,
              m_pr = 0.01, m_rp = 0.005, A_max = a_max, freq = f)
  
  # 初始状态
  state <- c(ns = 0.5, nr = 0.05, np = 0.05)
  
  # 运行模拟 (步长设为 0.5 以确保捕捉到细微交点)
  out <- tryCatch({
    as.data.frame(ode(y = state, times = seq(0, 400, by = 0.5), 
                      func = stewart_levin_final, parms = params))
  }, error = function(e) return(NULL))
  
  if (is.null(out)) return(0)
  
  # --- 寻找 tStart (第一个拐点) ---
  diff_nr <- diff(out$nr)
  diff_np <- diff(out$np)
  inflect_nr <- which(diff(sign(diff_nr)) != 0)[1]
  inflect_np <- which(diff(sign(diff_np)) != 0)[1]
  
  # 如果没有拐点，说明没有进入波动稳态
  if (is.na(inflect_nr) || is.na(inflect_np)) return(0)
  
  tStart_idx <- max(inflect_nr, inflect_np)
  if (tStart_idx >= (nrow(out) - 20)) return(0) # 观察窗太短
  
  # --- 统计交点数量 ---
  obs <- out[tStart_idx:nrow(out), ]
  diff_val <- obs$nr - obs$np
  
  # 符号提取：过滤 1e-5 以下的噪声
  s <- sign(ifelse(abs(diff_val) < 1e-5, 0, diff_val))
  s_reduced <- s[s != 0] # 移除零点
  
  if (length(s_reduced) < 2) return(0)
  
  # 计算符号改变次数
  num_crossings <- sum(diff(s_reduced) != 0)
  
  # 判定：至少有两个交点
  return(if (num_crossings >= 2) 1 else 0)
}

# ==========================================
# 3. 空间扫描 (A_max vs Frequency)
# ==========================================
res <- 100 # 采样分辨率
a_vals <- seq(0.1, 1, length.out = res)
# 频率范围：对应周期从 20 到 200 (1/0.05 到 1/0.005)
f_vals <- seq(0.005, 0.05, length.out = res)

grid <- expand.grid(A_max = a_vals, freq = f_vals)

message("开始计算二维相图...")
grid$status <- mapply(check_double_crossing, grid$A_max, grid$freq)

p <- ggplot(grid, aes(x = freq, y = A_max, z = status)) +
  # 填充区域：使用 geom_contour_filled 得到平滑的分区感
  geom_contour_filled(breaks = c(0.5, 1.1), alpha = 0.5) +
  # 绘制边界线：使用 geom_contour 勾勒出确切的“轮替区”边缘
  geom_contour(breaks = c(0.5), color = "#E69F00", linewidth = 1.2) +
  # 颜色映射：只给轮替区上色
  scale_fill_manual(values = c("#E69F00"), labels = c("优势轮替区域"), name = "演化状态") +
  labs(title = "ARG 定位轮替的平滑相图边界",
       subtitle = "曲线内部区域满足‘双交点’判定标准（tStart 之后）",
       x = "Environmental Pressure Frequency", 
       y = "Maximum Pressure") +
  theme_minimal() +
  theme(legend.position = "right")
ggsave("/data/way/results/图/交替区.pdf", p, width = 4.5, height = 4)
