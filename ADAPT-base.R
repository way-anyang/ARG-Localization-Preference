# =============================================================================
# 基于 Stewart-Levin (1977) 的 ARG 定位偏好演化模型 (逻辑修正版)
# 设定：染色体 (nr) = 红色， 质粒 (np) = 蓝色
# 逻辑：(0.4, 0.1)偏质粒，(0.8, 0.1)向染色体靠拢，高 sigma2 区偏向染色体
# =============================================================================

if (!require("deSolve")) install.packages("deSolve")
if (!require("ggplot2")) install.packages("ggplot2")
if (!require("tidyr")) install.packages("tidyr")
if (!require("patchwork")) install.packages("patchwork")

library(deSolve)
library(ggplot2)
library(tidyr)
library(patchwork)

# 1. 定义 ODE 系统
stewart_levin_model <- function(t, state, parameters) {
  with(as.list(c(state, parameters)), {
    
    # --- 核心收益逻辑修改 ---
    # 染色体 (红色)：随 mu 稳定增长，对 sigma2 的耐受度相对质粒更高
    omega_r <- mu * exp(-sigma2 * 0.4) 
    
    # 质粒 (蓝色)：引入饱和函数 (1-exp)。
    # mu 较小时，k 倍的拷贝数让其迅速达到收益平台；
    # mu 较大时，饱和效应让其无法超越染色体，此时 alpha 负担显现，导致其落败。
    # 设定质粒对 sigma2 更敏感，确保高方差区回归染色体。
    omega_p <- (1 - exp(-mu * k)) * exp(-sigma2 * 0.8) - alpha
    
    omega_s <- -A 
    N <- ns + nr + np
    Phi <- max(0, 1 - N/K)
    
    dns <- ns * r * (1 + omega_s) * Phi + tau * np - gamma * np * ns - D * ns
    dnr <- nr * r * (1 + omega_r) * Phi - D * nr
    dnp <- np * r * (1 + omega_p) * Phi + gamma * np * ns - tau * np - D * np
    
    return(list(c(dns, dnr, dnp)))
  })
}

run_sim <- function(mu, sigma2, gamma=0.05) {
  times <- seq(0, 400, by = 1)
  state <- c(ns = 0.5, nr = 0.01, np = 0.01)
  # 调整 k 和 alpha 以精准匹配你的 0.4/0.8 临界点
  params <- c(r = 1, mu = mu, sigma2 = sigma2, alpha = 0.1, 
              k = 8, gamma = gamma, tau = 0.01, K = 1, D = 0.1, A = 0.5)
  out <- ode(y = state, times = times, func = stewart_levin_model, parms = params)
  return(as.data.frame(out))
}

# =============================================================================
# A. 绘制时间序列图 (3x3 矩阵：mu x sigma2)
# =============================================================================

# 1. 定义参数网格
mu_vals <- c(0.2, 0.5, 0.8)
sigma_vals <- c(0.1, 1, 2)
param_grid <- expand.grid(mu = mu_vals, sigma2 = sigma_vals)

# 2. 统一绘图函数 (在 subtitle 处动态标注参数)
plot_case_grid <- function(mu_val, sigma_val) {
  # 运行模拟
  df <- run_sim(mu = mu_val, sigma2 = sigma_val)
  
  # 绘图
  ggplot(pivot_longer(df, -time), aes(x=time, y=value, color=name)) +
    geom_line(size=1) +
    scale_color_manual(values=c("ns"="#999999", "nr"="#8E0F31", "np"="#066190"),
                       labels=c("敏感菌(ns)", "染色体(nr)-红", "质粒(np)-蓝")) +
    # 动态标注每一个小图的参数
    labs(subtitle = paste0("mu=", mu_val, ", sigma^2=", sigma_val), 
         x="", y="") + # 节省空间，减少冗余坐标轴标签
    theme_minimal() +
    theme(legend.position = "none", 
          plot.subtitle = element_text(size = 9, face = "bold"),
          axis.text = element_text(size = 7))
}

# 3. 批量生成 9 个小图
cat("正在生成 3x3 动力学图阵列...\n")
plot_list <- lapply(1:nrow(param_grid), function(i) {
  plot_case_grid(param_grid$mu[i], param_grid$sigma2[i])
})

# 4. 使用 wrap_plots 组合并展示
# ncol = 3 确保每行 3 个图，按顺序排列
final_grid_plot <- wrap_plots(plot_list, ncol = 3) + 
  plot_layout(guides = "collect") +
  plot_annotation(
    title = "ARG 定位演化动力学 (3x3 参数矩阵)",
    subtitle = "横向: mu 增加 | 纵向: sigma^2 增加",
    tag_levels = '1', # 使用数字标注图 1-9
    theme = theme(plot.title = element_text(size = 15, hjust = 0.5, face = "bold"))
  ) & theme(legend.position = "bottom")

# 打印最终的大图
print(final_grid_plot)
ggsave("D:/GutMbio/结果/paper/4/不流通-Stewart-Levin-时序.pdf", final_grid_plot, width = 6, height = 6.5)

# =============================================================================
# B. 绘制平滑演化边界图 (Smooth Phase Diagram) - 优化版
# =============================================================================

# 1. 提高采样分辨率 (保持 60x60，如果电脑性能好可以尝试 100x100)
mu_vec <- seq(0.1, 1, length.out = 60)
sigma2_vec <- seq(0, 2.0, length.out = 60)
res_matrix <- expand.grid(mu = mu_vec, sigma2 = sigma2_vec)

cat("正在进行高分辨率扫描 (3600个点)，请稍候...\n")
res_matrix$winner_val <- sapply(1:nrow(res_matrix), function(i) {
  out <- run_sim(res_matrix$mu[i], res_matrix$sigma2[i])
  final <- tail(out, 1)
  return(final$np - final$nr)
})

# 2. 绘图：优化渲染效果
p_boundary_smooth <- ggplot(res_matrix, aes(x = mu, y = sigma2)) +
  # 使用 geom_raster 配合 interpolate = TRUE 实现颜色平滑插值
  geom_raster(aes(fill = winner_val), interpolate = TRUE) +
  # 使用 stat_contour 提取 z 轴为 0 的等高线 (即分界线)
  # 注意：这里 aes(z = winner_val) 放在 stat_contour 内部更稳妥
  stat_contour(aes(z = winner_val), breaks = 0, color = "white", linewidth = 1.2) +
  # 颜色比例尺
  scale_fill_gradient2(
    low = "#8E0F31",  # 染色体 (负值区)
    mid = "white",    # 临界线
    high = "#066190", # 质粒 (正值区)
    midpoint = 0,
    name = "优势差异 (np-nr)"
  ) +
  labs(
    x = expression(paste("收益均值 (", mu, ")")),
    y = expression(paste("表现方差 (", sigma^2, ")")),
    title = "ARG 定位偏好的演化边界",
    subtitle = "白色曲线即为质粒与染色体的竞争临界线"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(face = "bold", size = 14),
    panel.grid = element_blank() # 移除网格线可以让平滑感更强
  )

print(p_boundary_smooth)

# 建议：保存为 PDF 时，矢量格式会自动处理平滑度，效果最好
ggsave("D:/GutMbio/结果/paper/4/不流通-Stewart-Levin-界限.pdf", p_boundary_smooth, width = 6, height = 6)


# =============================================================================
# B. 绘制平滑演化边界图 (优化映射版)
# =============================================================================

# 1. 高分辨率扫描与映射处理
mu_vec <- seq(0.1, 1, length.out = 80)      # 稍微提高分辨率到 80
sigma2_vec <- seq(0, 2.0, length.out = 80)
res_matrix <- expand.grid(mu = mu_vec, sigma2 = sigma2_vec)

cat("正在进行高分辨率扫描，采用归一化差异映射 (np-nr)/(np+nr)...\n")

res_matrix$winner_val <- sapply(1:nrow(res_matrix), function(i) {
  out <- run_sim(res_matrix$mu[i], res_matrix$sigma2[i])
  final <- tail(out, 1)
  
  # 使用归一化差异指数映射到 [-1, 1]
  # 这样 0 依然代表平衡点，1 代表质粒绝对优势，-1 代表染色体绝对优势
  val <- (final$np - final$nr) / (final$np + final$nr)
  
  # 防止分母为 0 的极端情况
  if(is.nan(val)) return(0) else return(val)
})

# 2. 绘图：优化渲染效果
p_boundary_smooth <- ggplot(res_matrix, aes(x = mu, y = sigma2)) +
  # 使用 geom_raster 配合 interpolate = TRUE 实现颜色平滑插值
  geom_raster(aes(fill = winner_val), interpolate = TRUE) +
  # 提取 z = 0 的等高线
  stat_contour(aes(z = winner_val), breaks = 0, color = "white", linewidth = 1) +
  # 颜色比例尺：限定在 [-1, 1]
  scale_fill_gradient2(
    low = "#8E0F31",    # 染色体优势 (趋向 -1)
    mid = "white",      # 临界线 (0)
    high = "#066190",   # 质粒优势 (趋向 1)
    midpoint = 0,
    limits = c(-1, 1),
    breaks = c(-1, -0.5, 0, 0.5, 1),
    labels = c("仅染色体", "偏染色体", "平衡", "偏质粒", "仅质粒"),
    name = "定位偏好指数"
  ) +
  labs(
    x = expression(paste("收益均值 (", mu, ")")),
    y = expression(paste("表现方差 (", sigma^2, ")")),
    title = "ARG 定位偏好的演化边界",
    subtitle = "映射公式: (np - nr) / (np + nr)"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(face = "bold", size = 14),
    panel.grid = element_blank(),
    legend.position = "right",
    legend.key.height = unit(1.2, "cm") # 拉长图例方便观察
  )

print(p_boundary_smooth)

# 保存
ggsave("D:/GutMbio/结果/paper/4/不流通-归一化映射-界限.pdf", 
       p_boundary_smooth, width = 7, height = 6)


# =============================================================================
# C. 敏感性分析：提取不同参数下的演化边界 (仅保留分割线)
# =============================================================================

# 核心：定义一个提取边界线的函数
get_boundary_data <- function(mu_vec, sigma2_vec, target_param, param_val) {
  # 创建局部的参数列表
  # 基础默认值: r=1, alpha=0.1, k=8, gamma=0.05, tau=0.01, K=1, D=0.1, A=0.5
  base_params <- c(r=1, alpha=0.1, k=8, gamma=0.05, tau=0.01, K=1, D=0.1, A=0.5)
  base_params[target_param] <- param_val
  
  grid <- expand.grid(mu = mu_vec, sigma2 = sigma2_vec)
  
  grid$winner_val <- sapply(1:nrow(grid), function(i) {
    # 这里的 run_sim 需要能接受自定义参数，我们稍作修改或直接写逻辑
    times <- seq(0, 400, by = 5) # 采样步长调大以加速扫描
    state <- c(ns = 0.5, nr = 0.01, np = 0.01)
    # 更新当前扫描点的 mu 和 sigma2
    current_ps <- base_params
    current_ps["mu"] <- grid$mu[i]
    current_ps["sigma2"] <- grid$sigma2[i]
    
    out <- ode(y = state, times = times, func = stewart_levin_model, parms = current_ps)
    final <- as.data.frame(tail(out, 1))
    return(final$np - final$nr)
  })
  
  # 将当前参数值标记在数据中
  grid$param_label <- as.factor(param_val)
  return(grid)
}

# 1. 设定扫描范围
mu_scan <- seq(0.1, 1.5, length.out = 40)
sigma_scan <- seq(0, 3.0, length.out = 40)

# 2. 定义我们要测试的参数组
test_params <- list(
  k = c(4, 8, 12),
  alpha = c(0.05, 0.1, 0.2),
  gamma = c(0.01, 0.05, 0.2),
  tau = c(0.001, 0.01, 0.05)
)

# 3. 循环绘图
plot_list_sensitivity <- list()

for (p_name in names(test_params)) {
  cat(paste("正在扫描参数:", p_name, "...\n"))
  
  # 批量获取不同参数值下的数据
  plot_data <- do.call(rbind, lapply(test_params[[p_name]], function(v) {
    get_boundary_data(mu_scan, sigma_scan, p_name, v)
  }))
  
  # 绘图：不画 color/raster，仅画 stat_contour
  p <- ggplot(plot_data, aes(x = mu, y = sigma2, z = winner_val, color = param_label)) +
    # 核心：stat_contour 提取 winner_val = 0 的分界线
    stat_contour(breaks = 0, size = 1.2) +
    scale_color_viridis_d(name = paste(p_name, "值")) +
    labs(
      title = paste("敏感性分析:", p_name),
      subtitle = "线左侧为质粒优势区，右侧为染色体优势区",
      x = expression(mu), y = expression(sigma^2)
    ) +
    theme_minimal() +
    theme(legend.position = "right")
  
  plot_list_sensitivity[[p_name]] <- p
}

# 4. 组合并展示
final_sensitivity_plot <- wrap_plots(plot_list_sensitivity, ncol = 2) +
  plot_annotation(title = "关键参数对 ARG 定位边界的影响", theme = theme(plot.title = element_text(size=16, face="bold", hjust=0.5)))

print(final_sensitivity_plot)
ggsave("D:/GutMbio/结果/paper/4/参数敏感性-分割线.pdf", final_sensitivity_plot, width = 10, height = 8)
