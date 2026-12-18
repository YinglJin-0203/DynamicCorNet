
#### Set up ####


library(tidyverse)
library(igraph)
library(ggforce)


source("Code/dyn_mds.R")
source("Code/lambda_sweep.R")
source("Code/dMDS_Helpers.R")
source("Code/get_similarity.R")
source("Code/lcurve_corner_dist.R")
source("Code/lcurve_corner_menger.R")


theme_set(theme_minimal())

set.seed(825)
# load data
df <- read.csv("Manuscripts/Data/IFEDDemoData.csv")
# df$ID <- as.factor(df$ID)
# df <- df %>% rename(IFEDID=id, Week=time)
# write.csv(df, file = "Manuscripts/Data/IFEDDemoData.csv", row.names=F)

#### Some data formatting ####
# change column names for precision
colnames(df)
df <- df %>% rename(id=ID, time=Week, AGD.FA=Anogenitals.FA, AGD.AC=Anogenitals.anterior,
                    BMIZ=BMI.for.age, Estradiol=Estradiol_N, Bud.volume=Bud.bead.volume)
write.csv(df, file = "Manuscripts/Data/IFEDDemoData.csv", row.names=F)

#### Dynamic MDS ####


df <- df %>% group_by(time) %>% group_modify(~clean_sparse_columns(.x, min_obs = 10))

obs_cors <- df %>%
  select(-id) %>%
  group_by(time) %>%
  group_map(~{get_similarity(.x, use = "pairwise.complete.obs", method = "spearman")})
t_uniq <- sort(unique(df$time))

# LOCF
filled_obs_cor <- obs_cors
filled_obs_cor[[1]][is.na(filled_obs_cor[[1]])] <- 1e-5
for (i in 2:length(filled_obs_cor)) {
  na_mask <- is.na(filled_obs_cor[[i]])
  filled_obs_cor[[i]][na_mask] <- filled_obs_cor[[i - 1]][na_mask]
}
filled_obs_cor

# grid search
lambdas <- seq(0, 10, length.out = 100) # lambda search grid
sweep_smooth <- lambda_sweep(filled_obs_cor, lambdas)
maxdist_lam <- lcurve_corner_dist(sweep_smooth)

# layout
dmds_fit <- dyn_mds(obs_sim = filled_obs_cor, lambda = maxdist_lam$lambda_star, d = 2)  


# plot
par(mfrow=c(4, 3), mar = c(2, 0, 4, 0))
for(i in seq_along(t_uniq)){
  
  layout_i <- dmds_fit$embeddings[[i]]
  cor_i <- obs_cors[[i]]
  df_i <- df[df$time == t_uniq[i], ]
  
  # edges — exclude NAs before filtering by threshold
  edges <- which(abs(cor_i) > 0.5 & upper.tri(cor_i) & !is.na(cor_i), arr.ind = T)
  from <- rownames(cor_i)[edges[, 1]]
  to   <- colnames(cor_i)[edges[, 2]]
  wt   <- cor_i[edges]
  
  # build edge data frame — empty data frame if no edges
  edge_df <- if (length(wt) > 0) {
    data.frame(from = from, to = to, weight = wt)
  } else {
    data.frame(from = character(0), to = character(0), weight = numeric(0))
  }
  
  # initialize
  net_i <- igraph::graph_from_data_frame(
    d        = edge_df,
    directed = F,
    vertices = data.frame(name = rownames(cor_i))
  )
  
  # visual elements of edges
  E(net_i)$width <- abs(E(net_i)$weight) * 8
  E(net_i)$color <- ifelse(E(net_i)$weight > 0, "steelblue", "tomato")
  
  # visual elements of vertices
  miss_var_id <- sapply(df_i[, rownames(cor_i)], function(x) all(is.na(x)))
  V(net_i)$color       <- ifelse(miss_var_id, NA, "lightgrey")
  V(net_i)$frame.color <- "lightgrey"
  
  plot(net_i, layout = layout_i,
       vertex.size        = 20,
       vertex.label.cex   = 1,
       vertex.color       = V(net_i)$color,
       vertex.frame.color = V(net_i)$frame.color,
       edge.curved        = 0.2,
       margin = c(0, 0, 0, 0),
       main = paste0("Week ", t_uniq[[i]]))
  # title(paste0("Week ", t_uniq[[i]]), line = 1) 
  
}


dev.off() # save to PDF: 12 by 9


#### Supplemental graphs ####

###### Individual trajectories ######
colnames(df)
df_type <- data.frame(name = colnames(df)[-c(1:2)],
           procedure = c(rep("Physical", 5), rep("Specimen", 3), rep("Ultrasound", 4)))
df %>% 
  pivot_longer(3:14) %>%
  filter(!is.na(value)) %>%
  left_join(df_type) %>% 
  filter(procedure == "Physical") %>%
  # filter(procedure == "Specimen") %>%
  # filter(procedure == "Ultrasound") %>%
  ggplot() +
  geom_line(aes(x=time, y=value, group = id), linewidth = 0.5, na.rm = T, alpha = 0.5) + 
  geom_smooth(aes(x=time, y=value), na.rm = T, method = "loess")+
  facet_wrap(~name, nrow = 1, scale = "free")+
  labs(x="Week", y= " ")


# pairwise correlation
# compute pairwise correlations at each time point
vars <- setdiff(colnames(df), c("Week", "IFEDID"))

# get all unique pairs
pairs <- combn(vars, 2, simplify = FALSE)
N <- length(unique(df$IFEDID))

# compute correlation for each pair at each time point
cor_df <- map_dfr(pairs, function(pair) {
  df %>%
    group_by(Week) %>%
    summarise(
      correlation = cor(.data[[pair[1]]], .data[[pair[2]]],
                        use = "pairwise.complete.obs", 
                        method = "spearman"),
      group = paste(pair[1], "vs", pair[2]),
      var1 = pair[1],
      var2 = pair[2],
      Npair = sum(complete.cases(.data[[pair[1]]], .data[[pair[2]]])),
      .groups = "drop"
    ) %>%  mutate(Npct = Npair/N)
})

##### Matrix of  correlation trajectories #####
# Order factor levels so the row/col layout is consistent
cor_df <- cor_df %>%
  mutate(var1 = factor(var1, levels = vars),
         var2 = factor(var2, levels = vars))

cor_df %>% 
  filter(!is.na(correlation)) %>%
  filter(Npair >= 10) %>%
  mutate(var1 = replace_values(as.character(var1),
                           'Head.circumference' ~ 'HC',
                           'Bud.bead.size' ~ 'Bead size',
                           'Ovary.volume' ~ 'Ovary (V)',
                           'Uterus.volume' ~ 'Uterus (V)',
                           'Thyroid.volume' ~ 'Thyroid (V)',
                           'Bud.volume' ~ 'Bud (V)')) %>% 
  mutate(var2 = replace_values(as.character(var2),
                              'Head.circumference' ~ 'HC', 
                              'Bud.bead.size' ~ 'Bead size',
                              'Ovary.volume' ~ 'Ovary (V)',
                              'Uterus.volume' ~ 'Uterus (V)',
                              'Thyroid.volume' ~ 'Thyroid (V)',
                              'Bud.volume' ~ 'Bud (V)')) %>%
  mutate(var1 = factor(var1, levels = unique(var1)), 
         var2 = factor(var2, levels = unique(var2))) %>%
  ggplot(aes(x = Week, y = correlation)) +
  geom_point(aes(x=Week, y=correlation, alpha = Npct)) +
  geom_line(aes(x=Week, y=correlation)) +
  geom_hline(yintercept = c(-0.4, 0.4), col="red", linewidth = 0.2, linetype = "dashed") +
  facet_grid(rows = vars(var1), cols = vars(var2)) +
  theme_minimal(base_size = 8) +
  theme(
    strip.text = element_text(size = 10),
    axis.text = element_text(size = 10),
    axis.title = element_text(size = 12),
    panel.spacing = unit(0.1, "lines"),
    legend.position = "bottom",
    legend.text = element_text(size = 10),
    legend.title = element_text(size = 12),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5)
  ) +
  labs(x = "Week", y = " ", alpha = "Proportion of complete pairs")

#### selected correlation tracks -----------------------------------------------
unique(cor_df$group)
select_group <- c("Estradiol vs Uterus.volume", "FSH vs Ovary.volume",
                  "BMIZ vs Thyroid.volume", "Head.circumference vs Thyroid.volume")

for(g in select_group){
  plt <- cor_df %>% 
    filter(group == g) %>%
    filter(!is.na(correlation) & Npair >= 10) %>%
    mutate(group = gsub("vs", "and", group)) %>%
    ggplot(aes(x = Week, y = correlation)) +
    geom_point(aes(x=Week, y=correlation, alpha = Npct)) +
    geom_line(aes(x=Week, y=correlation),na.rm = T) +
    # geom_hline(yintercept = c(-0.4, 0.4), col="red", linewidth = 0.2, linetype = "dashed") +
    # facet_wrap(~group, scales="free_x") + 
    theme(
      # strip.text = element_text(size = 10),
      axis.text = element_text(size = 17),
      axis.title = element_text(size = 17),
      # panel.spacing = unit(0.1, "lines"),
      legend.position = "bottom",
      legend.text = element_text(size = 17),
      legend.title = element_text(size = 17)
    ) +
    ylim(-1, 1)+
    scale_x_continuous(breaks = unique(df$Week))+
    labs(x = "Week", y = " ", alpha = "Proportion of\ncomplete pairs")
  ggsave(paste0("Manuscripts/Figures/emp_cor_trend_", g, ".pdf"), plt, height = 5, width = 6)
  
  
}



#### heatmaps ------------------------------------------------------------------
library(reshape2)

# times <- sort(unique(df$time))
times <- c(4, 8, 16, 24)


cor_long_all <- map_dfr(times, function(t) {
  cor_mat <- df %>%
    filter(Week == t) %>%
    ungroup() %>%
    select(-IFEDID, -Week) %>%
    cor(method = "spearman", use = "pairwise.complete.obs")
  
  
  reshape2::melt(cor_mat) %>%
    setNames(c("Var1", "Var2", "correlation")) %>%
    mutate(Week = t)
})

ggplot(cor_long_all, aes(x = Var1, y = Var2, fill = correlation)) +
  geom_tile(color = "white") +
  geom_text(aes(label = round(correlation, 2)), size = 2) +
  scale_fill_gradient2(
    low      = "#E41A1C",
    mid      = "white",
    high     = "#377EB8",
    midpoint = 0,
    limits   = c(-1, 1),
    name     = "Correlation"
  ) +
  facet_wrap(~ Week, ncol = 2) +
  theme_minimal(base_size = 8) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
    axis.text.y = element_text(size = 10),
    axis.title  = element_blank(),
    legend.title = element_text(size = 10),
    legend.text = element_text(size = 10),
    legend.position = "bottom",
    strip.text  = element_text(size = 10)
  ) +
  coord_fixed() +
  labs(title = "")




#### Measurement Grid ####

df <- read.csv("Manuscripts/Data/IFD126005_IFED_GIRLS.csv")
df %>% 
  select(IFEDID, Visit, AgeInDaysIA, AgeInDaysHorm, AgeInDaysUltra)

df_schedule <- data.frame(
  Week = c(1, 2, 4, 6, 8, 12, 16, 20, 24, 28, 32, 36),
  'Physical Exam' = rep(1, 12),
  'Blood Collection' = c(0, rep(1, 11)),
  'Ultrasound' = c(1, 0, 1, 0, 1, 0, 1, 0, 1, 0, 1, 0),
  check.names = F
)

df_schedule %>% pivot_longer(2:4) %>%
  filter(value==1) %>%
  mutate(name = factor(name, levels = c("Physical Exam", "Blood Collection", "Ultrasound"))) %>%
  ggplot(aes(x=Week, y = name)) + 
  geom_point(shape = 8, size = 5) +
  theme_minimal() + 
  scale_x_continuous(breaks = c(1, 2, 4, 6, 8, 12, 16, 20, 24, 28, 32, 36)) + 
  theme(panel.grid.major.x = element_line(size = 0.75, linetype = 2),
        axis.text.y = element_text(size = 15)) +
  labs(x = "Week", y = " ")

#### Proportion of feeding regime ####
list.files("Manuscripts/Data")

df_base <- read.csv("Manuscripts/Data/IFD126001_DemographyDataset.csv")
df_base <- df_base %>% select(IFEDID, FeedingGroup)
table(df_base$FeedingGroup)

df_long <- read.csv("Manuscripts/Data/IFD126005_IFED_GIRLS.csv")
df_long <- df_long %>% filter(Visit==8)
df_long %>% select(IFEDID, TotVol_Uterus, Estradiol_N) %>%
  filter(!is.na(TotVol_Uterus) & !is.na(Estradiol_N)) %>%
  left_join(df_base) %>%
  select(FeedingGroup) %>%
  table()
