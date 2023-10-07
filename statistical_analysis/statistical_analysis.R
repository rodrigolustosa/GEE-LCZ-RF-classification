# ---------------------------------------------------------------------------- #
# Name         : Statistical Analysis
# Description  : Support code for tidying and plotting GEE output
# Written by   : Rodrigo Lustosa
# Writing date : 5 May 2023 21:06 (GMT -03)
# ---------------------------------------------------------------------------- #

# initialization ----------------------------------------------------------

# map packages (only to plot LCZ classification)
library(fields)
library(raster)
library(geobr)
library(sf)

# stat packages (for boxplot, histogram etc)
library(tidyverse)
library(caret)
library(stringr)
library(cowplot)

# directory and file names
file_CM <- "data/raw_confusion_matrix.csv"
file_TD <- "data/training_data.csv"
file_TA <- "data/training_areas.csv"
file_LCZ <- "data/LCZ.tif"


# read files --------------------------------------------------------------

# raw confusion matrix
CM_raw <- read_csv(file_CM)
# raw training data
TD_raw <- read_csv(file_TD)
# raw training areas and properties
TA_raw <- read_csv(file_TA)
# LCZ data
dados_LCZ <- brick(file_LCZ)

# Brasil contour
brasil_latlon <- read_country(year = 2010)
# RMSP contour
RMSP_latlon <- read_immediate_region(350001, year = 2019) 


# extract data ------------------------------------------------------------

# extract training data
CV_cols_names <- names(TD_raw)[str_detect(names(TD_raw),"CV\\d")]
TD_matrix <- TD_raw %>% 
  select(-all_of(c("system:index","area_id",CV_cols_names,"class",".geo")))
TD <- TD_raw %>% select(-all_of(c(".geo","area_id"))) %>% 
  relocate(class,all_of(CV_cols_names),.after = 1) %>% 
  mutate(geom  = str_match(`system:index`,"\\d+_(\\d+)_\\d+")[,2],
         pixel = str_match(`system:index`,"\\d+_\\d+_(\\d+)")[,2],
         .after = class) %>% select(-`system:index`)

# statistics of training areas
TA <- TA_raw %>% select(-`system:index`)
n_TA <- TD %>% select(class,geom) %>% 
  distinct() %>% group_by(class) %>% count() %>% 
  mutate(class = factor(class, levels = TA$class))

# extract confusion matrices data from string to numeric
CM_raw_prov <- str_remove_all(CM_raw$values,"\\[|\\]")
CM_raw_prov <- str_split(CM_raw_prov,",",simplify = T)
CM_raw_prov <- matrix(as.integer(CM_raw_prov),nrow = nrow(CM_raw_prov))
# dimensions
n_CM_raw_row <- nrow(CM_raw_prov)
n_CM_raw_col <- ncol(CM_raw_prov)
n_CMs   <- n_CM_raw_row/n_CM_raw_col
dim_CMs <- n_CM_raw_col-1 # first CM raw column is empty
# final data
CMs <- vector("list",n_CMs) # matrices
F1s <- vector("list",n_CMs) # F score
OAs <- vector("list",n_CMs) # overall accuracy
for(i in 1:n_CMs){
  # remove first line and column as they are empty and split each CM
  CMs[[i]] <- CM_raw_prov[(2 + (i-1)*n_CM_raw_col):(n_CM_raw_col + (i-1)*n_CM_raw_col),
                          2:n_CM_raw_col]
  # stats from each CM
  CM_stats <- confusionMatrix(CMs[[i]])
  OAs[[i]] <- CM_stats$overall['Accuracy']
  F1s[[i]] <- CM_stats$byClass[,'F1']
  names(F1s[[i]]) <- 1:dim_CMs
}


# training data computations ----------------------------------------------

# correlation matrix
round(cor(TD_matrix),4)

# longer by class
TD_class <- TD %>% 
  select(-all_of(c("geom","pixel",CV_cols_names))) %>% 
  pivot_longer(-c(class),names_to = "band")
# mean values for each band and class
TD_class_mean <- TD_class %>% 
  group_by(class,band) %>% 
  summarise(mean_value = mean(value)) 
# compute mean and sd to normalize
aux <- TD_class %>% 
  ungroup() %>% group_by(band) %>% 
  summarise(mean = mean(value), sd = sd(value))
aux_mean <- TD_class_mean %>% 
  ungroup() %>% group_by(band) %>% 
  summarise(mean = mean(mean_value), sd = sd(mean_value))
# normalize by band
TD_class <- left_join(TD_class,aux) %>% 
  mutate(value_norm = (value - mean)/sd) %>% select(-c(mean,sd))
TD_class_mean <- left_join(TD_class_mean,aux_mean) %>% 
  mutate(mean_value_norm = (mean_value - mean)/sd) %>% select(-c(mean,sd))
  


# confusion matrices computations -----------------------------------------

# string for accuracy factor levels
accu_levels <- c("Accuracy",unique(c(TA$class,1:dim_CMs)) )
# merge CM stats
accuracies <- bind_cols(bind_rows(OAs),bind_rows(F1s)) %>% 
  pivot_longer(everything()) %>% 
  mutate(name = factor(name,accu_levels)) %>% 
  filter(!is.na(value)) 

# mean confusion matrix
CM_mean <- CMs[[1]]*0
for(i in 1:n_CMs){CM_mean <- CM_mean + CMs[[i]]}
CM_mean <- CM_mean/n_CMs
CM_mean <- round(CM_mean)
rownames(CM_mean) <- 1:dim_CMs
colnames(CM_mean) <- 1:dim_CMs

# mean CM stats
CM_mean_stats <- confusionMatrix(CM_mean)

rowSums(CM_mean)
colSums(CM_mean)
diag(CM_mean)/rowSums(CM_mean)
diag(CM_mean)/colSums(CM_mean)
CM_mean_stats$byClass


# plots -------------------------------------------------------------------

# boxplot settings
boxplot_palette <- vector("character",length(accu_levels))
boxplot_labels  <- accu_levels
LCZ_index <- accu_levels %in% TA$class
boxplot_palette[LCZ_index] <- TA$fill
boxplot_palette[!LCZ_index] <- "#820096"
boxplot_labels[LCZ_index] <- TA$name
boxplot_labels[boxplot_labels == "Accuracy"] <- "OA"
aux_lab <- str_split(boxplot_labels,"_")
# make boxplot
plot <- accuracies %>% 
  ggplot(aes(y = value, x = name, fill = name), lwd=0.5/2) +
  stat_boxplot(geom = "errorbar", width = 0.5, lwd=0.5/2) +
  geom_boxplot(lwd=0.5/2,outlier.size = 1.8/2, outlier.stroke = 0.5/2) +
  # plot mean point
  stat_summary(fun=mean, geom="point", shape=21, size = 1.8/2, stroke =0.5/2,
               fill="white", color="black") +
  # plot vertical line to separate accuracy from F score
  geom_vline(xintercept = 1.5, linetype = 2, lwd = 0.5) +
  # theme settings
  scale_fill_manual(values = boxplot_palette) +
  scale_x_discrete("LCZ class",
                   labels = as.expression(sapply(aux_lab, function(var) {
                     if(length(var) == 2)
                       bquote(.(var[1])[.(var[2])]) else
                         bquote(.(var))
                   })) ) +
  scale_y_continuous("Accuracy", breaks = seq(0,1,0.2), limits = c(0,1),
                     minor_breaks = seq(0,1,0.1), expand = c(0.01,0.01)) +
  theme_minimal_hgrid(font_size = 8) +
  theme(legend.position = "none",
        panel.grid.minor = element_line(linewidth = 0.25),
        axis.line.x = element_blank(), axis.line.y = element_blank()
        ) +
  panel_border(color = "black", size = 0.7)
# print and save
print(plot)
ggsave("plots/boxplot.png",plot, width = 8.6, height = 4.8, units = "cm")
# ggsave("boxplot.png",plot, width = 16, height = 9, units = "cm")

# colplot settings
aux_lab_colplot <- str_split(TA$name,"_")
# number of geometries per class
plot <- n_TA %>% 
  ggplot(aes(class,n, fill = class)) +
  geom_col(color = "black") +
  scale_y_continuous("Number of Training Areas", breaks = seq(0,50,5)) +
  scale_x_discrete("LCZ class",
                   labels = as.expression(sapply(aux_lab_colplot, function(var) {
                     if(length(var) == 2)
                       bquote(.(var[1])[.(var[2])]) else
                         bquote(.(var))
                   })) ) +
  scale_fill_manual(values = TA$fill) +
  theme_minimal_hgrid(font_size = 8) +
  theme(legend.position = "none",
        panel.grid.minor = element_line(linewidth = 0.25),
        axis.line.x = element_blank(), axis.line.y = element_blank()
        ) +
  panel_border(color = "black", size = 0.7)
# print and save
print(plot)
ggsave("plots/histogram.png",plot, width = 8.6, height = 4.8, units = "cm")

# stats plots settings
points_color <- TA$fill
names(points_color) <- TA$class
points_labels <- TA$name
names(points_labels) <- TA$class
# make plot with mean values for each band and class
TD_class_mean %>% 
  mutate(class = factor(class, levels = TA$class)) %>% 
  filter(class %in% c(1,10)) %>%
  # filter(str_detect(band,"p50")) %>% 
  ggplot() +
  # geom_point(aes(band, mean_value, color = class)) +
  geom_point(aes(band, mean_value_norm, color = class)) +
  scale_color_manual(values = points_color, label = points_labels) +
  theme_minimal_hgrid() +
  panel_border(color = "black") +
  theme(axis.text.x = element_text(angle = 90))
# make plot with values for each band and class
TD_class %>% 
  mutate(class = factor(class, levels = TA$class)) %>% 
  filter(class %in% c(1,10)) %>%
  # filter(class %in% c(3,18)) %>%
  # filter(class %in% c(3,11)) %>%
  filter(str_detect(band,"p50")) %>%
  ggplot() +
  geom_boxplot(aes(x = band, y = value_norm, fill = class)) +
  # geom_boxplot(aes(x = band, y = value, fill = class)) +
  scale_fill_manual(values = points_color, label = points_labels) +
  theme_minimal_hgrid() +
  panel_border(color = "black") +
  theme(axis.text.x = element_text(angle = 90))


# LCZ plot ----------------------------------------------------------------

# latitude/longitude to Landsat projection
brasil <- st_transform(brasil_latlon,crs(dados_LCZ))
RMSP   <- st_transform(RMSP_latlon  ,crs(dados_LCZ))

# image dimensions (inches)
wdh <- 16/2.54
hgt <- 11.6/2.54

n_classes <- nrow(TA)
# color labels (LCZs)
names_plot <- sapply(str_split(TA$name,"_"),\(x){
  if(length(x) == 1) return(bquote(.(x)))
  else return(bquote(.(x[1])[.(x[2])]))
})
names_plot <- as.expression(names_plot)
# data values
breaks <- arrange(TA, class)$class - 0.5
breaks <- c(breaks, max(breaks) + 1)
# LCZ colors 
LCZ.colors <- arrange(TA, class)$fill

# plot LCZ
# raster to matrix
ext_prov  <- extent(dados_LCZ)
dimensoes <- dim(dados_LCZ)
mapa_prov <- values(dados_LCZ)
mapa_prov <- matrix(mapa_prov,dimensoes[2],dimensoes[1])[,dimensoes[1]:1]
# regular grid
lat <- seq(ext_prov[3],ext_prov[4],length.out = dimensoes[1] + 1)
lon <- seq(ext_prov[1],ext_prov[2],length.out = dimensoes[2] + 1)

# open plot
png("plots/RMSP_LCZ.png", width = wdh, height = hgt, units = "in", res = 800)
# plot structure
imagePlot(z=matrix(0),asp = 1,
          x=c(ext_prov[1],ext_prov[2]),
          y=c(ext_prov[3],ext_prov[4]),
          xlim = c(ext_prov[1],ext_prov[2]), 
          ylim = c(ext_prov[3],ext_prov[4]),
          main = "Classes LCZ - RMSP",
          xlab = "Leste-Oeste",ylab="Norte-Sul", 
          col = TA$fill,
          breaks = seq(0.5,n_classes + 0.5,1),
          axis.args = list(at = 1:n_classes,labels = names_plot)
)
# background
image(z=matrix(0),add=TRUE,col="#bdecff")
# Brasil contour
plot(brasil, col = "#dedede",add = TRUE) #preencher continente com cinza
# plot data
image(z=mapa_prov,x=lon,y=lat,breaks = breaks, col = LCZ.colors, add=T, 
      useRaster = TRUE)
# plot RMSP
plot(RMSP$geom, add = TRUE, lwd = 2)
# close plot
box()
dev.off()

# ---------------------------------------------------------------------------- #