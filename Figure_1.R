# Figure 1A
library(ggplot2)
library(dplyr)
library(scales)

plsdb <- read.delim("plsdb_results.txt", header = TRUE, stringsAsFactors = FALSE)
allrgi <- read.delim("allrgi_results.txt", header = TRUE, stringsAsFactors = FALSE)

plsdb_sub <- plsdb[, c(1, 2, 8)]
allrgi_sub <- allrgi[, c(1, 2, 9)]

combined_data <- rbind(plsdb_sub, allrgi_sub)
colnames(combined_data) <- c("species", "strain", "arg")

species_mapping <- data.frame(
  raw_name = c("Acinetobacter", "Pseudomonas", "Enterobacter", "E.coli", "Klebsiella", 
               "Citrobacter", "Pro.vulgaris", "Pro.rettgeri", "Enterococcus", 
               "Staphylococcus", "Helicobacter", "Salmonella", "Streptococcus", 
               "Stenotrophomonas"),
  display_name = c("A.baumannii", "P.aeruginosa", "E.cloacae", "E.coli", "K.pneumoniae",
                   "C.freundii", "P.vulgaris", "P.rettgeri", "E.faecium", 
                   "S.aureus", "H.pylori", "S.enterica", "S.pneumoniae",
                   "S.maltophilia"),
  group = c(rep(1, 8), rep(2, 4), 3, 4)
)

strain_arg_count <- combined_data %>%
  group_by(species, strain) %>%
  summarise(arg_types = n_distinct(arg), .groups = 'drop')

species_arg_total <- strain_arg_count %>%
  group_by(species) %>%
  summarise(total_arg = sum(arg_types), .groups = 'drop')

strain_arg_count <- strain_arg_count %>%
  left_join(species_mapping, by = c("species" = "raw_name")) %>%
  left_join(species_arg_total, by = "species")

group_order <- c(1, 2, 3, 4)
strain_arg_count$group <- factor(strain_arg_count$group, levels = group_order)

strain_arg_count <- strain_arg_count %>%
  group_by(group) %>%
  mutate(display_name = factor(display_name,
                               levels = unique(display_name[order(-total_arg)]))) %>%
  ungroup()

ordered_species <- levels(strain_arg_count$display_name)

colors <- colorRampPalette(c("#FF6B6B", "#4ECDC4"))(14)
names(colors) <- ordered_species

strain_arg_count <- combined_data %>%
  group_by(species, strain) %>%
  summarise(arg_types = n_distinct(arg), .groups = 'drop')

species_arg_mean <- strain_arg_count %>%
  group_by(species) %>%
  summarise(mean_arg = mean(arg_types), .groups = 'drop')

strain_arg_count <- strain_arg_count %>%
  left_join(species_mapping, by = c("species" = "raw_name")) %>%
  left_join(species_arg_mean, by = "species")

group_order <- c(1, 2, 3, 4)
strain_arg_count$group <- factor(strain_arg_count$group, levels = group_order)

species_order <- strain_arg_count %>%
  group_by(group, display_name) %>%
  summarise(mean_arg = first(mean_arg), .groups = 'drop') %>%
  group_by(group) %>%
  arrange(group, desc(mean_arg)) %>%
  ungroup()

strain_arg_count$display_name <- factor(
  strain_arg_count$display_name,
  levels = species_order$display_name
)

ordered_species <- levels(strain_arg_count$display_name)
colors <- colorRampPalette(c("#E64B35", "#4DBBD5"))(14)
names(colors) <- ordered_species

shapiro_results <- strain_arg_count %>%
  group_by(group) %>%
  summarise(p_value = shapiro.test(arg_types)$p.value)
print(shapiro_results)

library(car)
leveneTest(arg_types ~ group, data = strain_arg_count)

aov_result <- aov(arg_types ~ group, data = strain_arg_count)
summary(aov_result)

tukey_result <- TukeyHSD(aov_result)
print(tukey_result)

p <- ggplot(strain_arg_count, aes(x = display_name, y = arg_types, fill = display_name)) +
  geom_boxplot(outlier.shape = NA) +  
  scale_fill_manual(values = colors, na.value = NA) +  
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
    legend.position = "none",
    panel.grid.major = element_blank(), 
    panel.grid.minor = element_blank()  
  ) +
  labs(
    x = "Species",
    y = "Number of ARG Types per Strain",
    title = "Distribution of ARG Types by Bacterial Species"
  ) +
  scale_y_continuous(breaks = pretty_breaks(n = 10)) +
  coord_cartesian(ylim = c(0, max(strain_arg_count$arg_types, na.rm = TRUE) * 0.25))  



#Figure 1B
library(ggplot2)
library(dplyr)
library(gridExtra)
library(cowplot)

ranking_data <- read.delim("ARG_ranking.txt", header=TRUE, sep="\t") %>%
  select(ARG = 1, Ranking = 7) %>%
  mutate(Ranking = as.character(Ranking))

data <- read.delim("ARG_species.txt", header=TRUE, sep="\t") %>% 
  filter(species != "species") %>%
  left_join(ranking_data, by = "ARG") %>%
  mutate(Ranking = ifelse(is.na(Ranking), "Unclassified", Ranking))

species_mapping <- data.frame(
  raw_name = c("Acinetobacter", "Pseudomonas", "Enterobacter", "E.coli", "Klebsiella", 
               "Citrobacter", "Pro.vulgaris", "Pro.rettgeri", "Enterococcus", 
               "Staphylococcus", "Helicobacter", "Salmonella", "Streptococcus", 
               "Stenotrophomonas"),
  display_name = c("A. baumannii", "P. aeruginosa", "E. cloacae", "E. coli", "K. pneumoniae",
                   "C. freundii", "P. vulgaris", "P. rettgeri", "E. faecium", 
                   "S. aureus", "H. pylori", "S. enterica", "S. pneumoniae", 
                   "S. maltophilia")
)

base_colors <- c("ch" = "#E64B35", "pl" = "#4DBBD5")
ranking_colors <- c(
  "Q1" = "#fc8d59",
  "Q2" = "#fee090", 
  "Q3" = "#e0f3f8",
  "Q4" = "#91bfdb",
  "RI=0" = "#4575b4",
  "Unclassified" = "#d3d3d4"
)
all_colors <- c(base_colors, ranking_colors)

plots <- list()

for (i in 1:nrow(species_mapping)) {
  species <- species_mapping$raw_name[i]
  display_name <- species_mapping$display_name[i]
  
  species_data <- data %>% 
    filter(species == !!species) %>%
    arrange(Ranking, ARG)
  
  if (nrow(species_data) == 0) {
    next
  }
  
  sum_ch <- sum(species_data$chromosome)
  sum_pl <- sum(species_data$plasmid)
  total <- sum_ch + sum_pl
  ch_percent <- sum_ch / total
  pl_percent <- sum_pl / total
  
  plot_data <- bind_rows(
    data.frame(
      x = 1,
      y = c(ch_percent, pl_percent),
      category = c("ch", "pl"),
      fill_var = c("ch", "pl")
    ),
    species_data %>%
      filter(chromosome > 0) %>%
      mutate(
        percent = chromosome / sum_ch,
        x = 2,
        y = percent * ch_percent,
        category = "ch",
        fill_var = Ranking
      ),
    species_data %>%
      filter(plasmid > 0) %>%
      mutate(
        percent = plasmid / sum_pl,
        x = 2,
        y = percent * pl_percent,
        category = "pl",
        fill_var = Ranking
      )
  )
  
  p <- ggplot(plot_data, aes(x = factor(x), y = y, fill = fill_var)) +
    geom_col(width = 1, color = "white", linewidth = 0.1) +
    coord_polar(theta = "y", start = -pi/2 * (ch_percent/2)) +
    scale_fill_manual(values = all_colors) +
    theme_void() +
    theme(
      legend.position = "none",
      plot.title = element_text(hjust = 0.5, size = 10, face = "italic")
    ) +
    ggtitle(display_name)
  
  plots[[display_name]] <- p
}

ordered_plots <- list()
for (display_name in species_mapping$display_name) {
  if (display_name %in% names(plots)) {
    ordered_plots[[display_name]] <- plots[[display_name]]
  }
}

location_legend <- ggplot(
  data.frame(
    Location = factor(c("Chromosome", "Plasmid"), 
                      levels = c("Chromosome", "Plasmid")),
    Value = 1
  ),
  aes(x = Location, y = Value, fill = Location)
) +
  geom_col(width = 0.6) +
  scale_fill_manual(values = c("Chromosome" = "#E64B35", "Plasmid" = "#4DBBD5")) +
  labs(fill = "Location") +
  theme_void() +
  theme(
    legend.position = "right",
    legend.title = element_text(size = 10, face = "bold"),
    legend.text = element_text(size = 8),
    legend.key.size = unit(0.8, "cm"),
  )

rank_legend <- ggplot(
  data.frame(
    Rank = factor(names(ranking_colors), 
                  levels = c("Q1", "Q2", "Q3", "Q4", "RI=0", "Unclassified")),
    Value = 1
  ),
  aes(x = Rank, y = Value, fill = Rank)
) +
  geom_col(width = 0.6) +
  scale_fill_manual(values = ranking_colors) +
  labs(fill = "ARG Ranking") +
  theme_void() +
  theme(
    legend.position = "right",
    legend.title = element_text(size = 10, face = "bold"),
    legend.text = element_text(size = 10),
    legend.key.size = unit(0.8, "cm")
  )

g_legend <- function(a.gplot){
  tmp <- ggplotGrob(a.gplot)
  leg <- which(sapply(tmp$grobs, function(x) x$name) == "guide-box")
  tmp$grobs[[leg]]
}

location_grob <- g_legend(location_legend)
rank_grob <- g_legend(rank_legend)

n_species <- length(ordered_plots)
n_col <- 7
n_row <- ceiling(n_species / n_col)

main_with_rank <- grid.arrange(
  arrangeGrob(grobs = ordered_plots, nrow = n_row, ncol = n_col, 
              padding = unit(0.5, "line")),  
  rank_grob,
  ncol = 2,
  widths = c(10, 1.5)
)

final_plot <- grid.arrange(
  main_with_rank,
  location_grob,
  nrow = 2,
  heights = c(15, 1)
)

ranking_data <- read.delim("ARG_ranking.txt", header=TRUE, sep="\t") %>%
  select(ARG = 1, Ranking = 7) %>%
  mutate(Ranking = as.character(Ranking))

raw_data <- read.delim("ARG_species.txt", header=TRUE, sep="\t") %>% 
  filter(species != "species") %>%
  left_join(ranking_data, by = "ARG") %>%
  mutate(Ranking = ifelse(is.na(Ranking), "Unclassified", Ranking))

species_mapping <- data.frame(
  raw_name = c("Acinetobacter", "Pseudomonas", "Enterobacter", "E.coli", "Klebsiella", 
               "Citrobacter", "Pro.vulgaris", "Pro.rettgeri", "Enterococcus", 
               "Staphylococcus", "Helicobacter", "Salmonella", "Streptococcus", 
               "Stenotrophomonas"),
  display_name = c("A. baumannii", "P. aeruginosa", "E. cloacae", "E. coli", "K. pneumoniae",
                   "C. freundii", "P. vulgaris", "P. rettgeri", "E. faecium", 
                   "S. aureus", "H. pylori", "S. enterica", "S. pneumoniae", 
                   "S. maltophilia"),
  		risk_group = c(rep("Critical", 8), rep("High", 4), "M", "UC")
)

ranking_colors <- c(
  "Q1" = "#fc8d59",
  "Q2" = "#fee090", 
  "Q3" = "#e0f3f8",
  "Q4" = "#91bfdb",
  "RI=0" = "#4575b4",
  "Unclassified" = "#d3d3d4"
)

contingency_data_group <- raw_data %>%
  filter(species %in% species_mapping$raw_name) %>% 
  filter(chromosome > 0 | plasmid > 0) %>% 
  left_join(species_mapping, by = c("species" = "raw_name")) %>%
  group_by(risk_group, Ranking) %>%
  summarise(count = n(), .groups = 'drop')

test_matrix_group <- contingency_data_group %>%
  pivot_wider(names_from = Ranking, values_from = count, values_fill = 0) %>%
  tibble::column_to_rownames("risk_group")

group_order <- c("Critical", "High", "M", "UC")
test_matrix_group <- test_matrix_group[match(group_order, rownames(test_matrix_group)), ]

chisq_result_group <- chisq.test(test_matrix_group, simulate.p.value = TRUE, B = 2000)

chisq_val <- chisq_result_group$statistic 
n_total <- sum(test_matrix_group)         
k_rows <- nrow(test_matrix_group)            
r_cols <- ncol(test_matrix_group)           
min_dim <- min(k_rows - 1, r_cols - 1)        

cramer_v_manual <- sqrt(chisq_val / (n_total * min_dim)) 



# Figure 1C
library(dplyr)
library(tidyr)
library(ggplot2)
library(ggstance)
library(ggsci)

data <- read.delim("ARG_species.txt", header = TRUE,
                   col.names = c("ARG", "species", "chromosome", "plasmid", "class"))

data <- data %>%
  mutate(
    chromosome = as.numeric(as.character(chromosome)),
    plasmid = as.numeric(as.character(plasmid)))

arg_species <- data %>%
  group_by(ARG) %>%
  summarise(present_in = list(unique(species[chromosome > 0 | plasmid > 0])),
            num_species = lengths(present_in)) %>%
  mutate(is_unique = num_species == 1)

data <- data %>%
  left_join(arg_species, by = "ARG") %>%
  mutate(is_unique = num_species == 1)

species_stats <- data %>%
  group_by(species) %>%
  summarise(
    ua = sum((chromosome + plasmid) * is_unique, na.rm = TRUE),
    uc = sum(chromosome * is_unique, na.rm = TRUE),
    up = sum(plasmid * is_unique, na.rm = TRUE),
    a = sum((chromosome + plasmid) * (!is_unique), na.rm = TRUE),
    c = sum(chromosome * (!is_unique), na.rm = TRUE),
    p = sum(plasmid * (!is_unique), na.rm = TRUE)
  ) %>%
  mutate(
    total = ua + a,
    ua_pct = ifelse(total > 0, ua / total * 100, 0),
    uc_pct = ifelse(total > 0, uc / total * 100, 0),
    up_pct = ifelse(total > 0, up / total * 100, 0),
    a_pct = ifelse(total > 0, a / total * 100, 0),
    c_pct = ifelse(total > 0, c / total * 100, 0),
    p_pct = ifelse(total > 0, p / total * 100, 0)
  )

species_stats$p_value <- NA
for (i in 1:nrow(species_stats)) {
  uc <- species_stats$uc[i]
  up <- species_stats$up[i]
  c <- species_stats$c[i]
  p <- species_stats$p[i]
  
  if (species_stats$ua[i] > 0 && species_stats$a[i] > 0) {
    mat <- matrix(c(uc, up, c, p), nrow = 2, byrow = TRUE)
    test_result <- fisher.test(mat)
    species_stats$p_value[i] <- test_result$p.value
  }
}

fill_colors <- c(
  "Chromosome (unique)" = "#E64B35",
  "Plasmid (unique)" = "#8491B4",
  "Chromosome (common)" = "#F39B7F",
  "Plasmid (common)" = "#4DBBD5"
)

species_pct <- species_stats %>%
  dplyr::select(species, uc_pct, up_pct, c_pct, p_pct) %>%
  pivot_longer(
    cols = -species,
    names_to = "category",
    values_to = "percentage"
  ) %>%
  dplyr::mutate(
    type = factor(case_when(
      category == "uc_pct" ~ "Chromosome (unique)",
      category == "up_pct" ~ "Plasmid (unique)",
      category == "c_pct" ~ "Chromosome (common)",
      category == "p_pct" ~ "Plasmid (common)"
    ), levels = c("Plasmid (common)", "Plasmid (unique)", "Chromosome (common)", "Chromosome (unique)"))
  )

label_data <- species_stats %>%
  mutate(
    label = ifelse(is.na(p_value), "",
                   ifelse(p_value < 0.05,
                          sprintf("%.2f*", p_value),
                          sprintf("%.2f", p_value)))
  ) %>%
  filter(species != "species")

species_mapping <- data.frame(
  raw_name = c("Acinetobacter", "Pseudomonas", "Enterobacter", "E. coli", "Klebsiella", 
               "Citrobacter", "Pro.vulgaris", "Pro.rettgeri", "Enterococcus", 
               "Staphylococcus", "Helicobacter", "Salmonella", "Streptococcus", 
               "Stenotrophomonas"),
  display_name = c("A. baumannii", "P. aeruginosa", "E. cloacae", "E. coli", "K. pneumoniae",
                   "C. freundii", "P. vulgaris", "P. rettgeri", "E. faecium", 
                   "S. aureus", "H. pylori", "S. enterica", "S. pneumoniae", 
                   "S. maltophilia")
)

species_stats <- species_stats %>%
  left_join(species_mapping, by = c("species" = "raw_name")) %>%
  mutate(species = ifelse(!is.na(display_name), display_name, species)) %>%
  dplyr::select(-display_name)

species_pct <- species_pct %>%
  left_join(species_mapping, by = c("species" = "raw_name")) %>%
  mutate(species = ifelse(!is.na(display_name), display_name, species)) %>%
  dplyr::select(-display_name)

label_data <- label_data %>%
  left_join(species_mapping, by = c("species" = "raw_name")) %>%
  mutate(species = ifelse(!is.na(display_name), display_name, species)) %>%
  dplyr::select(-display_name)

species_stats <- species_stats %>%
  mutate(plasmid_pct = up_pct + p_pct)

species_order <- species_stats %>%
  arrange(desc(plasmid_pct), desc(uc_pct)) %>%
  pull(species)

species_stats$species <- factor(species_stats$species, levels = species_order)
species_pct$species <- factor(species_pct$species, levels = species_order)
label_data$species <- factor(label_data$species, levels = species_order)

pie_data <- species_stats %>%
  filter(species != "species") %>%
  dplyr::select(species, ua_pct, a_pct) %>%
  pivot_longer(cols = -species, names_to = "group", values_to = "pct") %>%
  mutate(species = factor(species, levels = species_order))

arg_type_counts <- data %>%
  filter(species != "species") %>%
  mutate(
    arg_type = case_when(
      chromosome > 0 & is_unique ~ "Chromosome (unique)",
      plasmid > 0 & is_unique ~ "Plasmid (unique)",
      chromosome > 0 & !is_unique ~ "Chromosome (common)",
      plasmid > 0 & !is_unique ~ "Plasmid (common)"
    )
  ) %>%
  filter(!is.na(arg_type)) %>%
  group_by(species, arg_type) %>%
  summarise(arg_count = n_distinct(ARG), .groups = "drop") %>%
  filter(arg_count > 0) %>%
  complete(species, arg_type = levels(species_pct$type), fill = list(arg_count = NA))

arg_type_counts <- arg_type_counts %>%
  left_join(species_mapping, by = c("species" = "raw_name")) %>%
  mutate(species = ifelse(!is.na(display_name), display_name, species)) %>%
  dplyr::select(-display_name)

arg_type_counts$species <- factor(arg_type_counts$species, levels = species_order)

label_positions <- species_pct %>% 
  filter(species != "species") %>%
  left_join(arg_type_counts, by = c("species", "type" = "arg_type")) %>% 
  group_by(species) %>%
  arrange(match(type, levels(species_pct$type)), .by_group = TRUE) %>%
  mutate(
    cum_pct = cumsum(percentage),
    label_pos = cum_pct - percentage / 2,
    label_text = ifelse(is.na(arg_count) | arg_count == 0, "", as.character(arg_count))
  )

main_plot <- ggplot() +
  geom_colh(
    data = species_pct %>% filter(species != "species"),
    aes(x = percentage, y = species, fill = type),
    position = "stack",
    width = 0.7
  ) +
  geom_text(
    data = label_positions,
    aes(x = label_pos, y = species, label = label_text),
    size = 3, color = "white", fontface = "bold"
  ) +
  scale_fill_manual(values = fill_colors) +
  theme_minimal() +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.background = element_blank(),
    axis.line = element_blank(),
    axis.ticks = element_blank(),
    legend.position = "right"
  )

main_plot <- main_plot +
  geom_text(
    data = label_data,
    aes(x = 102, y = species, label = label),
    hjust = 0, size = 3
  )

arg_species_counts <- data %>%
  filter(species != "species") %>%
  group_by(species, ARG) %>%
  summarise(
    has_chromosome = any(chromosome > 0),
    has_plasmid = any(plasmid > 0),
    .groups = "drop"
  ) %>%
  mutate(in_species = has_chromosome | has_plasmid) %>%
  filter(in_species) %>%
  left_join(arg_species %>% dplyr::select(ARG, is_unique), by = "ARG") %>%
  group_by(species) %>%
  summarise(
    unique_arg_count = sum(is_unique, na.rm = TRUE),
    common_arg_count = sum(!is_unique, na.rm = TRUE),
    total_arg_count = n()
  ) %>%
  mutate(
    unique_pct = ifelse(total_arg_count > 0, unique_arg_count / total_arg_count * 100, 0),
    common_pct = ifelse(total_arg_count > 0, common_arg_count / total_arg_count * 100, 0)
  )

arg_species_counts <- arg_species_counts %>%
  left_join(species_mapping, by = c("species" = "raw_name")) %>%
  mutate(species = ifelse(!is.na(display_name), display_name, species)) %>%
  dplyr::select(-display_name)

pie_data <- arg_species_counts %>%
  filter(species != "species") %>%
  dplyr::select(species, unique_pct, common_pct) %>%
  pivot_longer(cols = -species, names_to = "group", values_to = "pct") %>%
  mutate(
    species = factor(species, levels = species_order),
    group = factor(case_when(
      group == "unique_pct" ~ "Unique ARGs",
      group == "common_pct" ~ "Shared ARGs"
    ), levels = c("Shared ARGs", "Unique ARGs"))
  )

pie_colors <- c(
  "Unique ARGs" = "#FF6B6B",  
  "Shared ARGs" = "#4ECDC4"   
)
for (i in seq_along(species_order)) {
  sp <- species_order[i]
  if (sp %in% pie_data$species && sp != "species") {
    pie <- ggplot(pie_data %>% filter(species == sp)) +
      geom_col(aes(x = 1, y = pct, fill = group), width = 1) +
      coord_polar("y") +
      scale_fill_manual(values = pie_colors) +
      theme_void() +
      theme(legend.position = "none") +
      theme(
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_blank(),
        axis.line = element_blank(),
        axis.ticks = element_blank(),
      )
    
    main_plot <- main_plot +
      annotation_custom(
        ggplotGrob(pie),
        xmin = 100, xmax = 110,
        ymin = i - 0.4,
        ymax = i + 0.4
      )
  }
}
final_plot <- main_plot +
  labs(x = "Percentage (%)", y = "Species", fill = "Category") +
  scale_x_continuous(expand = expansion(mult = c(0, 0.15))) +  
  theme_minimal() +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    panel.background = element_blank(),
    axis.line = element_blank(),
    axis.ticks = element_blank(),
    legend.position = "right"
  )

library(tidyverse)
library(purrr)
library(dplyr)
library(stringr)

species_mapping <- c(
  "Acinetobacter" = "A. baumannii",
  "Pseudomonas" = "P. aeruginosa",
  "Helicobacter" = "H. pylori",
  "Salmonella" = "S. enterica",
  "Staphylococcus" = "S. aureus",
  "Streptococcus" = "S. pneumoniae",
  "E.coli" = "E. coli",
  "Enterobacter" = "E. cloacae",
  "Enterococcus" = "E. faecium",
  "Klebsiella" = "K. pneumoniae",
  "Citrobacter" = "C. freundii",
  "Pro.vulgaris" = "P. vulgaris",
  "Pro.rettgeri" = "P. rettgeri",
  "Stenotrophomonas" = "S. maltophilia"
)

clean_string <- function(x) {
  str_replace_all(x, "[^[:alnum:]]", "") %>% tolower()
}

fisher_data <- read_csv("preference/fisher_test_results.csv") %>%
  mutate(
    clean_ARG = clean_string(ARG),
    Resistance_Mechanism = as.character(Resistance_Mechanism)
  )

arg_species_data <- read_tsv("ARG_species.txt") %>%
  filter(!(chromosome == 0 & plasmid == 0)) %>%
  mutate(
    clean_ARG = clean_string(ARG),
    species_mapped = dplyr::recode(species, !!!species_mapping)
  ) %>%
  filter(!is.na(species_mapped))

arg_info <- fisher_data %>%
  select(clean_ARG, Resistance_Mechanism, preference) %>%
  distinct()

merged_data <- arg_species_data %>%
  left_join(arg_info, by = "clean_ARG") %>%
  filter(!is.na(preference), !is.na(Resistance_Mechanism)) %>%
  select(species = species_mapped, clean_ARG, preference) %>%
  distinct() %>%  
  select(species, preference)

species_pref_data <- merged_data %>%
  group_by(species) %>%
  summarise(
    total_genes = n(),
    c_count = sum(preference == "c"),
    n_count = sum(preference == "n"),
    p_count = sum(preference == "p"),
    c_percent = c_count / total_genes * 100,
    n_percent = n_count / total_genes * 100,
    p_percent = p_count / total_genes * 100,
    .groups = "drop"
  )

total_data <- merged_data %>%
  summarise(
    species = "Total",
    total_genes = n(),
    c_count = sum(preference == "c"),
    n_count = sum(preference == "n"),
    p_count = sum(preference == "p"),
    c_percent = c_count / total_genes * 100,
    n_percent = n_count / total_genes * 100,
    p_percent = p_count / total_genes * 100
  )

all_data <- bind_rows(species_pref_data, total_data)
plot_data_long <- all_data %>%
  pivot_longer(
    cols = c(c_percent, n_percent, p_percent),
    names_to = "preference_type",
    values_to = "percentage"
  ) %>%
  mutate(
    preference_type = factor(
      case_when(
        preference_type == "c_percent" ~ "c",
        preference_type == "n_percent" ~ "n",
        preference_type == "p_percent" ~ "p"
      ),
      levels = c("c", "n", "p")
    )
  )

species_order <- c(
  "S. pneumoniae", "H. pylori", "S. maltophilia", "P. aeruginosa", 
  "A. baumannii", "P. rettgeri", "C. freundii", "P. vulgaris",
  "E. cloacae", "S. aureus", "E. faecium", "K. pneumoniae",
  "E. coli", "S. enterica", "Total"
)

plot_data_long <- plot_data_long %>%
  mutate(
    species = factor(species, levels = species_order)
  )

pie_charts <- ggplot(plot_data_long, aes(x = "", y = percentage, fill = preference_type)) +
  geom_bar(stat = "identity", position = "stack", width = 1, color = "white") +
  coord_polar(theta = "y", start = 0) +
  facet_wrap(~ species, ncol = 4) +
  scale_fill_manual(
    values = c("c" = "#B2182B", "n" = "grey90", "p" = "#2166AC"),
    name = "Preference",
    labels = c("c (Chromosome)", "n (Neutral)", "p (Plasmid)")
  ) +
  theme_void(base_size = 12) +
  theme(
    strip.text = element_text(size = 11, face = "bold"), 
    legend.position = "right",
    legend.title = element_text(size = 11),
    plot.title = element_text(hjust = 0.5, size = 14, face = "bold")
  ) +
  labs(
    title = "Distribution of ARG Preferences by Species (Pie Charts)"
  )



# Figure 1D
library(dplyr)
library(tidyr)
library(ggplot2)
library(ggdendro)
library(cowplot)
library(viridis)
library(ggnewscale)
library(RColorBrewer)

read_args <- function(path, col) {
  read.delim(path, header = TRUE, stringsAsFactors = FALSE) %>% 
    pull(col) %>% 
    na.omit() %>% 
    as.character()
}

chrgi <- read_args("allchrgi.txt", 9)
plrgi <- read_args("allplrgi.txt", 9)
new_plrgi <- read_args("plsdb_results1.txt", 8)
arg_ranking <- read.delim("ARG_ranking.txt", header = TRUE, stringsAsFactors = FALSE)
arg_species <- read.delim("ARG_species.txt", header = TRUE, stringsAsFactors = FALSE)

count_args <- function(vec) {
  table(vec) %>% 
    as.data.frame(stringsAsFactors = FALSE) %>% 
    setNames(c("arg", "count"))
}

all_counts <- full_join(
  count_args(chrgi) %>% rename(ch = count),
  count_args(c(plrgi, new_plrgi)) %>% rename(pl = count),
  by = "arg"
) %>% 
  mutate(across(c(ch, pl), ~replace_na(., 0))) %>%
  filter(ch + pl > 0)

percent_data <- all_counts %>%
  mutate(
    ch_percent = ch / (ch + pl) * 100,
    pl_percent = pl / (ch + pl) * 100
  )

hc <- hclust(dist(percent_data$ch_percent))

arg_class <- arg_species %>% 
  select(arg = 1, class = 5) %>% 
  distinct() %>%
  mutate(class = ifelse(is.na(class), "undefined", class))

plot_data <- all_counts %>%
  left_join(arg_ranking %>% 
              select(arg = 1, ranking = 7) %>%
              mutate(ranking = ifelse(is.na(ranking), "undefined", ranking)),
            by = "arg") %>%
  left_join(arg_class, by = "arg") %>%
  mutate(
    total = ch + pl,
    ch_pct = ch / total * 100,
    pl_pct = pl / total * 100,
    arg = factor(arg, levels = percent_data$arg[hc$order])
  )

dend <- as.dendrogram(hc)
dend_data <- dendro_data(dend)

dend_plot <- ggplot(segment(dend_data)) +
  geom_segment(aes(x = y*15, y = x, xend = yend*15, yend = xend)) +  
  scale_x_reverse(
    expand = expansion(add = c(0, 0))  
  ) +
  scale_y_continuous(
    limits = c(0.5, nrow(plot_data) + 0.5),
    expand = c(0, 0)
  ) +
  theme_void() +
  theme(
    aspect.ratio = 15,
    panel.background = element_blank()
  )

bar_plot <- plot_data %>%
  pivot_longer(cols = c(ch_pct, pl_pct), names_to = "type") %>%
  ggplot(aes(x = arg, y = value, fill = type)) +
  geom_col(position = "stack", width = 0.5) +
  scale_fill_manual(values = c(ch_pct = "#ff7f0e", pl_pct = "#1f77b4"),
                    labels = c("Chromosomal", "Plasmid")) +
  labs(y = "Percentage (%)", fill = "Location") +
  coord_flip() +
  theme_minimal() +
  theme(
    axis.title.y = element_blank(),
    axis.text.y = element_blank(),
    panel.grid.major.y = element_blank(),
    legend.position = "bottom"
  )

heatmap_data <- plot_data %>%
  select(arg, ranking, class) %>%
  pivot_longer(cols = -arg, names_to = "variable") %>%
  mutate(
    variable = factor(variable, levels = c("ranking", "class")),
    value = factor(value)
  )

ranking_levels <- levels(heatmap_data$value[heatmap_data$variable == "ranking"])
class_levels <- levels(heatmap_data$value[heatmap_data$variable == "class"])

ranking_levels <- levels(factor(heatmap_data$value[heatmap_data$variable == "ranking"]))
ranking_colors <- setNames(
  colorRampPalette(c("#E41A1C", "#377EB8"))(length(ranking_levels)),
  ranking_levels
)

names(ranking_colors) <- ranking_levels

class_colors <- colorRampPalette(brewer.pal(12, "Set3"))(length(class_levels))
names(class_colors) <- class_levels

heatmap_main <- ggplot() +
  geom_tile(data = filter(heatmap_data, variable == "ranking"),
            aes(x = variable, y = arg, fill = value), height = 0.5) + 
  scale_fill_manual(values = ranking_colors, name = "Ranking") +
  new_scale_fill() +
  geom_tile(data = filter(heatmap_data, variable == "class"),
            aes(x = variable, y = arg, fill = value), height = 0.5) +  
  scale_fill_manual(values = class_colors, name = "Class") +
  scale_x_discrete(labels = c("ranking" = "Ranking", "class" = "Class")) +
  theme_minimal() +
  theme(
    axis.title = element_blank(),
    axis.text.y = element_blank(),
    panel.grid = element_blank(),
    legend.position = "none"
  )

legend_ranking <- get_legend(
  ggplot(filter(heatmap_data, variable == "ranking")) +
    geom_tile(aes(x = 1, y = arg, fill = value)) +
    scale_fill_manual(values = ranking_colors, name = "Ranking") +
    theme(legend.direction = "vertical")
)

legend_class <- get_legend(
  ggplot(filter(heatmap_data, variable == "class")) +
    geom_tile(aes(x = 1, y = arg, fill = value)) +
    scale_fill_manual(values = class_colors, name = "Class") +
    theme(legend.direction = "vertical")
)

get_single_legend <- function(data, fill_var, colors, title) {
  p <- ggplot(data) +
    geom_tile(aes(x = 1, y = arg, fill = {{ fill_var }})) +
    scale_fill_manual(
      values = colors,
      name = title,
      guide = guide_legend(ncol = 1)
    ) +
    theme(legend.position = "right")
  
  cowplot::get_legend(p)
}

legend_class <- get_single_legend(
  filter(heatmap_data, variable == "class"),
  value, class_colors, "Class"
)

legends <- plot_grid(legend_ranking, legend_class, 
                     ncol = 1, 
                     rel_heights = c(1, 1),
                     align = "v")

combined_plot <- plot_grid(
  dend_plot, bar_plot, heatmap_main,
  ncol = 3,
  rel_widths = c(1.2, 3, 1),  
  align = "h",
  axis = "tb"
) 

final_plot <- plot_grid(
  combined_plot, 
  plot_grid(legend_ranking, legend_class, ncol = 1, align = "v"),
  ncol = 2,
  rel_widths = c(5, 1)  
)



# Figure 1E
library(dplyr)
library(tidyr)
library(ggplot2)
library(ggdendro)
library(cowplot)
library(viridis)
library(ggnewscale)
library(RColorBrewer)
library(multcomp)

read_args <- function(path, col) {
  read.delim(path, header = TRUE, stringsAsFactors = FALSE) %>% 
    pull(col) %>% 
    na.omit() %>% 
    as.character()
}

chrgi <- read_args("allchrgi.txt", 9)
plrgi <- read_args("allplrgi.txt", 9)
new_plrgi <- read_args("plsdb_results1.txt", 8)
arg_ranking <- read.delim("ARG_ranking.txt", header = TRUE, stringsAsFactors = FALSE)
arg_species <- read.delim("ARG_species.txt", header = TRUE, stringsAsFactors = FALSE)

count_args <- function(vec) {
  table(vec) %>% 
    as.data.frame(stringsAsFactors = FALSE) %>% 
    setNames(c("arg", "count"))
}

all_counts <- full_join(
  count_args(chrgi) %>% rename(ch = count),
  count_args(c(plrgi, new_plrgi)) %>% rename(pl = count),
  by = "arg"
) %>% 
  mutate(across(c(ch, pl), ~replace_na(., 0))) %>%
  filter(ch + pl > 0)

arg_order <- arg_ranking %>%
  select(arg = 1, risk = 6) %>%
  mutate(risk = as.numeric(risk)) %>%
  arrange(desc(risk)) %>%
  mutate(sort_order = row_number()) %>%
  select(arg, risk, sort_order)

arg_class <- arg_species %>% 
  select(arg = 1, class = 5) %>% 
  distinct() %>%
  mutate(class = ifelse(is.na(class), "undefined", class))

plot_data <- all_counts %>%
  left_join(arg_ranking %>% 
              select(arg = 1, ranking = 7) %>%
              mutate(ranking = ifelse(is.na(ranking), "undefined", ranking)),
            by = "arg") %>%
  left_join(arg_class, by = "arg") %>%
  left_join(arg_order, by = "arg") %>%
  mutate(
    total = ch + pl,
    ch_pct = ch / total * 100,
    pl_pct = pl / total * 100,
    risk = ifelse(is.na(risk), -Inf, risk)  
  ) %>%
  arrange(desc(risk)) %>%  
  mutate(arg = factor(arg, levels = unique(arg)))  

library(ggalluvial)
sankey_data <- plot_data %>%
  mutate(
    distribution_type = case_when(
      ch_pct == 100 ~ "All Chromosome",
      pl_pct == 100 ~ "All Plasmid",
      ch_pct >= 50 ~ "Chromosome ≥50%",
      ch_pct < 50 ~ "Chromosome <50%"
    )
  ) %>%
  filter(ranking %in% c("Q1", "Q2", "Q3", "Q4", "RI=0")) %>%
  group_by(ranking, distribution_type, class) %>%
  summarise(count = n(), .groups = "drop") %>%
  mutate(
    ranking = factor(ranking, levels = c("Q1", "Q2", "Q3", "Q4", "RI=0")),
    distribution_type = factor(distribution_type,
                               levels = c("All Chromosome", "Chromosome ≥50%", 
                                          "Chromosome <50%", "All Plasmid")),
    class = ifelse(is.na(class), "Unknown", class),
    alpha_value = case_when(
      ranking == "Q1" ~ 1,
      ranking == "Q2" ~ 0.8,
      ranking == "Q3" ~ 1,
      ranking == "Q4" ~ 0.8,
      ranking == "RI=0" ~ 0.2
    )
  )

ranking_colors <- c(
  "Q1" = "#fc8d59",
  "Q2" = "#fee090", 
  "Q3" = "#e0f3f8",
  "Q4" = "#91bfdb",
  "RI=0" = "#4575b4"
)

max_height <- max(
  sum(sankey_data$count[sankey_data$ranking %in% levels(sankey_data$ranking)]),
  sum(sankey_data$count[sankey_data$distribution_type %in% levels(sankey_data$distribution_type)]),
  sum(sankey_data$count[sankey_data$class %in% unique(sankey_data$class)])
)

sankey_plot <- ggplot(sankey_data, 
                      aes(axis1 = ranking, axis2 = distribution_type, axis3 = class,
                          y = count)) +
  geom_alluvium(aes(fill = ranking, alpha = alpha_value), width = 1/8) +
  geom_stratum(width = 1/8, fill = "grey", color = "white") +
  geom_text(stat = "stratum", aes(label = after_stat(stratum)), size = 2.5) +
  scale_x_discrete(limits = c("Risk Ranking", "Distribution", "Class"), 
                   expand = c(0.05, 0.05)) +
  scale_fill_manual(values = ranking_colors) +  
  scale_alpha_identity() +  
  scale_y_continuous(limits = c(0, max_height)) +  
  theme_minimal() +
  theme(
    panel.grid = element_blank(),
    axis.text.y = element_blank(),
    legend.position = "none" 
  ) +
  labs(title = "Flow of ARG Characteristics: Risk Ranking → Distribution → Class")

violin_data <- plot_data %>%
  pivot_longer(cols = c(pl_pct),  
               names_to = "location", 
               values_to = "percentage") %>%
  mutate(location = "Plasmid")  

anova_model <- aov(percentage ~ ranking, data = violin_data)
anova_p <- summary(anova_model)[[1]][["Pr(>F)"]][1]

tukey_result <- TukeyHSD(anova_model)
tukey_letters <- multcompView::multcompLetters4(anova_model, tukey_result)

letter_df <- data.frame(ranking = names(tukey_letters$ranking$Letters),
                        letter = as.character(tukey_letters$ranking$Letters))

violin_data <- violin_data %>%
  left_join(letter_df, by = "ranking")

violin_plot <- ggplot(violin_data, 
                      aes(x = percentage, y = ranking, fill = ranking)) +
  geom_violin(alpha = 0.7, scale = "width") +
  geom_boxplot(width = 0.2, alpha = 0.8, outlier.shape = NA) +
  geom_text(aes(x = 100, label = letter), 
            position = position_dodge(width = 0.9), 
            hjust = -0.5, vjust = 0.5, size = 4, fontface = "bold") +
  scale_fill_manual(values = ranking_colors) +
  scale_x_continuous(limits = c(0, 105)) +
  theme_minimal() +
  labs(
    title = paste("Plasmid Distribution by Risk Ranking (ANOVA p =", 
                  format(anova_p, scientific = TRUE, digits = 3), ")"),
    x = "Plasmid Percentage (%)",  
    y = "Risk Ranking"
  ) +
  theme(
    legend.position = "none",
    axis.text.y = element_text(size = 10)
  )

combined_plot <- plot_grid(
  sankey_plot, 
  violin_plot,
  ncol = 2, 
  rel_widths = c(2, 1),  
  align = "h",
  labels = c("A", "B")
)



# Figure 1F
library(dplyr)
library(tidyr)
library(readr)
library(ggplot2)
library(stringr)
library(tibble)

clean_arg_name <- function(arg) {
  str_replace_all(arg, "[^[:alnum:]-]", "") %>%
    str_to_upper()  
}

arg_species_data <- read_delim("ARG_species.txt", delim = "\t", show_col_types = FALSE) %>%
  dplyr::select(ARG = 1, drug_class = 5) %>%
  filter(!is.na(ARG), !is.na(drug_class)) %>%
  dplyr::mutate(ARG_clean = clean_arg_name(ARG)) 

fisher_data <- read_delim("preference/ARG_fisher.txt", delim = "\t", 
                          col_names = c("ARG", "p_value", "value", "col4", "col5"),
                          show_col_types = FALSE) %>%
  dplyr::select(ARG = 1, p_value = 2, value = 3) %>%
  dplyr::mutate(ARG_clean = clean_arg_name(ARG))  

fisher_data <- fisher_data %>%
  dplyr::mutate(
    p_value = ifelse(p_value == "#NAME?", NA, as.numeric(as.character(p_value))),
    value = case_when(
      value == "#NAME?" ~ NA_real_,
      value == "Inf" ~ Inf,
      value == "-Inf" ~ -Inf,
      TRUE ~ as.numeric(as.character(value))
    ),
    preference = case_when(
      value == Inf ~ "c",
      value == -Inf ~ "p",
      p_value > 0.05 ~ "n",
      value > 0 ~ "c",
      value < 0 ~ "p",
      TRUE ~ NA_character_
    )
  ) %>%
  filter(!is.na(preference))

resistance_data <- read.csv("preference/fisher_test_results.csv", 
                            header = TRUE, stringsAsFactors = FALSE) %>%
  dplyr::mutate(ARG_clean = clean_arg_name(ARG))  

resistance_data_processed <- resistance_data %>%
  dplyr::mutate(Resistance_Mechanism = str_split(Resistance_Mechanism, ";")) %>%
  unnest(Resistance_Mechanism) %>%
  dplyr::mutate(Resistance_Mechanism = str_trim(Resistance_Mechanism)) %>%
  filter(Resistance_Mechanism != "", 
         Resistance_Mechanism != "resistance by absence") %>%
  dplyr::select(ARG, resistance_mechanism = Resistance_Mechanism, ARG_clean)

combined_data <- arg_species_data %>%
  inner_join(fisher_data %>% dplyr::select(ARG_clean, preference), by = "ARG_clean", relationship = "many-to-many") %>%
  inner_join(resistance_data_processed %>% dplyr::select(ARG_clean, resistance_mechanism), by = "ARG_clean", relationship = "many-to-many") %>%
  filter(!is.na(drug_class), !is.na(resistance_mechanism)) %>%
  dplyr::select(ARG = ARG_clean, drug_class, preference, resistance_mechanism)  
class_totals <- combined_data %>%
  group_by(drug_class) %>%
  summarise(class_total = n_distinct(ARG))

mechanism_totals <- combined_data %>%
  group_by(resistance_mechanism) %>%
  summarise(mechanism_total = n_distinct(ARG))

bubble_data <- combined_data %>%
  group_by(drug_class, resistance_mechanism) %>%
  summarise(
    total_count = n_distinct(ARG),  
    chromosome_preference_ratio = sum(preference == "c") / n(),
    .groups = "drop"
  ) %>%
  left_join(class_totals, by = "drug_class") %>%
  left_join(mechanism_totals, by = "resistance_mechanism") %>%
  dplyr::mutate(
    co_occurrence_freq = total_count / (class_total + mechanism_total),
    relative_frequency = co_occurrence_freq / max(co_occurrence_freq)
  ) %>%
  filter(total_count > 0) 

drug_class_distribution <- combined_data %>%
  group_by(drug_class, preference) %>%
  summarise(count = n(), .groups = "drop") %>%
  group_by(drug_class) %>%
  dplyr::mutate(total = sum(count),
         proportion = count / total) %>%
  dplyr::select(drug_class, preference, proportion) %>%
  pivot_wider(names_from = preference, values_from = proportion, values_fill = 0) %>%
  column_to_rownames("drug_class") %>%
  as.matrix()

resistance_mechanism_distribution <- combined_data %>%
  filter(resistance_mechanism != "resistance by absence") %>% 
  group_by(resistance_mechanism, preference) %>%
  summarise(count = n(), .groups = "drop") %>%
  group_by(resistance_mechanism) %>%
  dplyr::mutate(total = sum(count),
         proportion = count / total) %>%
  dplyr::select(resistance_mechanism, preference, proportion) %>%
  pivot_wider(names_from = preference, values_from = proportion, values_fill = 0) %>%
  column_to_rownames("resistance_mechanism") %>%
  as.matrix()

drug_class_cluster <- hclust(dist(drug_class_distribution))
resistance_mechanism_cluster <- hclust(dist(resistance_mechanism_distribution))

bubble_data <- combined_data %>%
  filter(resistance_mechanism != "resistance by absence") %>%  
  group_by(drug_class, resistance_mechanism) %>%
  summarise(
    total_count = n_distinct(ARG),  
    chromosome_preference_ratio = sum(preference == "c") / n(),
    .groups = "drop"
  ) %>%
  left_join(class_totals, by = "drug_class") %>%
  left_join(mechanism_totals, by = "resistance_mechanism") %>%
  mutate(
    co_occurrence_freq = total_count / (class_total + mechanism_total),
    relative_frequency = co_occurrence_freq / max(co_occurrence_freq)
  ) %>%
  filter(total_count > 0) %>%  
  dplyr::mutate(
    resistance_mechanism = factor(resistance_mechanism, 
                                  levels = rownames(resistance_mechanism_distribution)[resistance_mechanism_cluster$order]),
    drug_class = factor(drug_class, 
                        levels = rownames(drug_class_distribution)[drug_class_cluster$order])
  )

library(ggdendro)
library(cowplot)
main_plot <- ggplot(bubble_data, aes(x = drug_class, y = resistance_mechanism)) +
  geom_point(aes(size = relative_frequency, color = chromosome_preference_ratio), 
             alpha = 0.8) +
  scale_size_continuous(
    name = "Relative co-occurrence frequency",
    range = c(2, 10),
    breaks = seq(0, 1, 0.2),
    labels = scales::percent_format(accuracy = 1)
  ) +
  scale_color_gradient2(
    low = "#2166AC",
    mid = "#F7F7F7", 
    high = "#B2182B",
    midpoint = 0.5,
    name = "Chromosome preference ratio",
    labels = scales::percent_format(accuracy = 1)
  ) +
  labs(
    x = NULL, 
    y = NULL,  
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_blank(),  
    axis.text.y = element_blank(), 
    axis.title = element_text(size = 12, face = "bold"),
    plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
    plot.subtitle = element_text(size = 10, hjust = 0.5),
    panel.grid.major = element_line(color = "grey90", linewidth = 0.2),
    legend.position = "right",
    legend.box = "vertical"
  ) +
  guides(
    size = guide_legend(order = 1),
    color = guide_colorbar(order = 2)
  )

dendro_data_drug <- dendro_data(drug_class_cluster)
dendro_plot_drug <- ggplot(segment(dendro_data_drug)) + 
  geom_segment(aes(x = x, y = y, xend = xend, yend = yend)) + 
  scale_x_continuous(expand = c(0, 0.5), limits = c(0.5, max(segment(dendro_data_drug)$xend) + 0.5)) +
  theme_void()

dendro_data_mech <- dendro_data(resistance_mechanism_cluster)
dendro_plot_mech <- ggplot(segment(dendro_data_mech)) + 
  geom_segment(aes(x = max(x) - x + 1, y = y, xend = max(xend) - xend + 1, yend = yend)) + 
  scale_x_continuous(expand = c(0, 0.5), limits = c(0.5, max(segment(dendro_data_mech)$xend) + 0.5)) +
  scale_y_continuous(expand = c(0, 0)) +
  coord_flip() +
  theme_void()

legend_plot <- get_legend(main_plot)

main_plot <- main_plot + theme(legend.position = "none")

drug_labels <- ggplot(bubble_data, aes(x = drug_class, y = 1)) +
  geom_text(aes(label = drug_class), angle = 45, hjust = 1, size = 3) +
  scale_x_discrete(expand = c(0, 0.5)) +
  scale_y_continuous(expand = c(0, 0), limits = c(0.9, 1.1)) +
  theme_void() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

mech_labels <- ggplot(bubble_data, aes(y = resistance_mechanism, x = 1)) +
  geom_text(aes(label = resistance_mechanism), hjust = 1, size = 3) +
  scale_y_discrete(expand = c(0, 0.5)) +
  scale_x_continuous(expand = c(0, 0), limits = c(0.9, 1.1)) +
  theme_void() 

legend_plot <- get_legend(
  main_plot + 
    theme(legend.position = "right") +
    guides(
      size = guide_legend(order = 1, title = "Relative co-occurrence frequency"),
      color = guide_colorbar(order = 2, title = "Chromosome preference ratio")
    )
)

p <- plot_grid(
  plot_grid(dendro_plot_drug, NULL, rel_widths = c(0.8, 0.2), nrow = 1),
  plot_grid(NULL, drug_labels, rel_widths = c(0.1, 0.7), nrow = 1),
  plot_grid(
    plot_grid(dendro_plot_mech, mech_labels, ncol = 2, rel_widths = c(0.1, 0.9)),
    main_plot,
    legend_plot,
    nrow = 1,
    rel_widths = c(0.2, 0.6, 0.2), 
    align = "h",
    axis = "tb"
  ),
  
  ncol = 1,
  rel_heights = c(0.1, 0.05, 0.85)
)