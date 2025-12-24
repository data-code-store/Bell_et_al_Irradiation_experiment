library(staRdom)
library(eemR)
library(devtools)
library(knitcitations)
library(knitr)
library(kableExtra)
library(dplyr)
library(ggplot2)
library(patchwork)
library(multiway)

setwd("path/to/folder/containing/fluorescence/files")
sample_dir<- ("path/to/folder/containing/fluorescence/files")
#--------------------------------------------------------
#set number of CPU cores to be used simultaneously
cores <- detectCores(logical = FALSE)
cores
#--------------------------------------------------------
#import the Aqualog Fluorescence files
eem_list <- eem_read("path/to/folder/containing/fluorescence/files", import_function = "aqualog")
#note: files were corrected for blank, inner filter effects and scatter in the Aqualog software and is not required here.
#remove_scatter_width <- c(15,15,15,15)
#eem_list <- eem_rem_scat(eem_list, remove_scatter = remove_scatter, remove_scatter_width = remove_scatter_width)

#--------------------------------------------------------
#visualise excitation emission matrices as contour plots
#eem_overview_plot(eem_list, spp=10, contour = TRUE) #axes not trimmed
#eem_list <- eem_interp(eem_list, cores = cores, type = 1, extend = FALSE)


eem_list <- eem_cut(eem_list, ex = c(0:239), exact = FALSE)   # remove <240
eem_list <- eem_cut(eem_list, ex = c(451:800), exact = FALSE) # remove >450
eem_list <- eem_cut(eem_list, em = c(0:299), exact = FALSE)   # remove <300
eem_list <- eem_cut(eem_list, em = c(601:800), exact = FALSE) # remove >600
range(eem_list[[1]]$ex)
range(eem_list[[1]]$em)
eem_overview_plot(eem_list, spp = 39, contour = TRUE)

remove_scatter <- c(TRUE, TRUE, TRUE, TRUE)
remove_scatter_width <- c(25,25,25,25)
eem_list <- eem_rem_scat(eem_list, remove_scatter = remove_scatter, remove_scatter_width = remove_scatter_width)
eem_overview_plot(eem_list, spp = 9, contour = TRUE)

#interpolate scattered areas
eem_list <- eem_interp(eem_list, cores = cores, type = 1, extend = FALSE)
#smooth data:
eem4peaks <- eem_smooth(eem_list, n = 4, cores = cores)
eem_overview_plot(eem_list, spp = 39, contour = TRUE)


# Generate and assign the plot list (important!)
overview_plot <- eem_overview_plot(eem_list, spp = 39, contour = TRUE)

# Then apply styling to each ggplot object in the list
overview_plot_scaled <- lapply(overview_plot, function(p) {
  p + 
    theme_bw(base_size = 16) +
    theme(
      legend.position = "right",
      plot.margin = margin(6, 6, 6, 6)
    )
})

# Combine using patchwork
combined_plot <- wrap_plots(overview_plot_scaled, ncol = 5) + 
  plot_layout(guides = "collect")  # align legends

# Save as high-resolution JPEG with large dimensions
ggsave("eem_overview_combined_bigtext.jpeg",
       plot = combined_plot,
       device = "jpeg",
       width = 49,       # inches
       height = 11,      # inches (corresponds to 3600 px at 150 dpi or 7200 px at 300 dpi)
       dpi = 300,
       units = "in")

combined_plot
#--------------------------------------------------------
#summary of all your samples
summary(eem_list)


eem_list %>%
  summary() %>%
  kable(format = "latex", booktabs = T) %>%
  kable_styling(bootstrap_options = c("striped", "hover"), full_width = FALSE) %>%
  #kable_styling(font_size = 5) %>%
  row_spec(0, angle = -45) #%>%


#--------------------------------------------------------
#get peak intensity values
bix <- eem_biological_index(eem4peaks)
bix
coble_peaks <- eem_coble_peaks(eem4peaks)
coble_peaks
fi <- eem_fluorescence_index(eem4peaks)
fi
hix <- eem_humification_index(eem4peaks, scale = TRUE)
hix

indices_peaks <- bix %>%
  full_join(coble_peaks, by = "sample") %>%
  full_join(fi, by = "sample") %>%
  full_join(hix, by = "sample")

indices_peaks

#------------------------------------------
#prepare PARAFAC model

# minimum and maximum of numbers of components
dim_min <- 3
dim_max <- 7

nstart <- 25 # number of similar models from which best is chosen
maxit = 5000 # maximum number of iterations in PARAFAC analysis
ctol <- 10^-6 # tolerance in PARAFAC analysis

# calculating PARAFAC models, one for each number of components
pf1 <- eem_parafac(eem_list, comps = seq(dim_min,dim_max), normalise = FALSE, const = c("uncons", "uncons", "uncons"), maxit = maxit, nstart = nstart, ctol = ctol, cores = cores)

# same model but using non-negative constraints
pf1n <- eem_parafac(eem_list, comps = seq(dim_min,dim_max), normalise = FALSE, const = c("nonneg", "nonneg", "nonneg"), maxit = maxit, nstart = nstart, ctol = ctol, cores = cores)

# rescale B and C modes to a maximum fluorescence of 1 for each component
pf1 <- lapply(pf1, eempf_rescaleBC, newscale = "Fmax")
pf1n <- lapply(pf1n, eempf_rescaleBC, newscale = "Fmax")

eempf_compare(pf1, contour = TRUE) #compare non-normalised
eempf_compare(pf1n, contour = TRUE) #with normalised (much nicer plots)

# check for correlation between components table
eempf_cortable(pf1n[[5]], normalisation = FALSE) #uses the model with 7 components ([5])
eempf_corplot(pf1n[[5]], progress = FALSE, normalisation = FALSE) #uses the model with 7 components ([5])


#we dont want correlation between the components so we should normalise the data:
pf2 <- eem_parafac(eem_list, comps = seq(dim_min,dim_max), normalise = TRUE, const = c("nonneg", "nonneg", "nonneg"), maxit = maxit, nstart = nstart, ctol = ctol, output="all", cores = cores)
eempf_cortable(pf2[[1]], normalisation = FALSE)#correlations all relatively low between components which is what we want
eempf_cortable(pf2[[2]], normalisation = FALSE)# some correlations still observed
eempf_cortable(pf2[[3]], normalisation = FALSE)#high correlations still observed
eempf_cortable(pf2[[4]], normalisation = FALSE)#high correlations still observed
eempf_cortable(pf2[[5]], normalisation = FALSE)#high correlations still observed


eempf_corplot(pf2[[2]], progress = FALSE, normalisation = FALSE) #uses the model with 7 components ([5])
eempf_cortable(pf2[[2]], normalisation = FALSE)
eempf_convergence(pf2[[1]])#3 comp model
eempf_convergence(pf2[[2]])#4 comp model - best balance of convergence and SSE lower than 3 component model
eempf_convergence(pf2[[3]])#5 comp model
eempf_convergence(pf2[[4]])#6 comp model
eempf_convergence(pf2[[5]])#7 comp model

# check R2:
sapply(pf2, function(x) x$Rsq) #r2 good on 4 component model
#results suggest that the 4 component model is best as all models converge and SSE is low. but some correlation which is not too bad
# rescale B and C modes
pf2 <- lapply(pf2, eempf_rescaleBC, newscale = "Fmax")
eempf_cortable(pf2[[2]], normalisation = FALSE) #uses the model with 4 components ([2])
eempf_plot_comps(pf2, contour = TRUE, type = 4)

# eempf_compare(pf2, contour = TRUE) # use this to show the same plot as above
# for now, we are happy with just the components
eempf_plot_comps(pf2, contour = TRUE)
eempf_convergence(pf2[[2]])



#--------------------------------------------------------------------
#recalculate the model with increased accuracy:
ctol <- 10^-8 # decrease tolerance in PARAFAC analysis
nstart = 20 # number of random starts
maxit = 10000 # increase number of maximum interations

pf3 <- eem_parafac(eem_list, comps = 4, normalise = TRUE, const = c("nonneg", "nonneg", "nonneg"), maxit = maxit, nstart = nstart, ctol = ctol, output = "all", cores = cores, strictly_converging = TRUE)
pf3 <- lapply(pf3, eempf_rescaleBC, newscale = "Fmax")
#check convergence:
eempf_convergence(pf3[[1]])
# just one model, not really a need to compare
eempf_compare(pf3, contour = TRUE)
eempf_leverage_plot(eempf_leverage(pf3[[1]])) 
eempf_corplot(pf3[[1]], progress = FALSE)

#-------------------------------------------------

# calculating a rough model, nstart is high (100) but ctol is 2 magnitudes larger or at least 0.01
pf4 <- eem_parafac(eem_list, comps = 4, normalise = TRUE, const = c("nonneg", "nonneg", "nonneg"), maxit = maxit, nstart = 100, ctol = min(ctol*100,0.01), cores = cores)

# plot is not shown
ggeem(pf3[[1]], contour = TRUE)
nstart <- 5
pf3 <- eem_parafac(eem_list, comps = 4, normalise = TRUE, const = c("nonneg", "nonneg", "nonneg"), maxit = maxit, nstart = nstart, ctol = ctol, cores = cores, Bstart = pf4[[1]]$B, Cstart = pf4[[1]]$C)
pf3 <- lapply(pf3, eempf_rescaleBC, newscale = "Fmax")
ggeem(pf4[[1]], contour = TRUE)

#plot results: 
eempf_comp_load_plot(pf3[[1]], contour = TRUE)

#calculate split_half analysis (intended to show the stability of the model. The data is recombined in 4 different ways and results from each sub-sample should be similar (Murphy et al. 2013))
sh <- splithalf(eem_list, 4, normalise = TRUE, rand = FALSE, cores = cores, nstart = nstart, strictly_converging = TRUE, maxit = maxit, ctol = ctol)
data(sh)
splithalf_plot(sh)
#check core consistency
eemqual <- eempf_eemqual(pf3[[1]], eem_list, sh, cores = cores)
eemqual
varimp <- eempf_varimp(pf3[[1]], eem_list, cores = cores)
varimp #component 2 has the highest importance, then component 1, component 4 last which looks to be microbial?

#------------------------------------------------
# get current model names
names(pf3)
# set new model names, number of models must be equal to number of names
names(pf3) <- c("4 components")
names(pf3)
eempf_comp_names(pf3)
# set new model names, number of models must be equal to number of names
eempf_comp_names(pf3) <- c("C1","C2","C3","C4")

# in case of more than one model(e.g. pf3):
eempf_comp_names(pf4) <- list(c("A1","B1","C1"), # names for 1st model
                              c("humic","T2","whatever","peak"),
                              c("rose","peter","frank","dwight","susan"),
                              c("A4","B4","C4","D4","E4","F4"),# names for 4th model
)


pf3[[1]] %>%
  ggeem(contour = TRUE)



#---------------PLOTTING LINE PLOTS: 
library(tidyr)
library(dplyr)
library(ggplot2)
library(tidyverse)

# Step 1: Get wavelength axes
em_wavelengths <- eem_list[[1]]$em
exc_wavelengths <- eem_list[[1]]$ex

# Step 2: Get component names as character vector
comp_names <- unlist(eempf_comp_names(pf3))  # ensures it's a character vector

# Step 3: Emission spectra (pf3[[1]]$B is emission)
em_matrix <- pf3[[1]]$B  # dimensions: [emission × components]
em_df <- as.data.frame(em_matrix)
colnames(em_df)[1:length(comp_names)] <- comp_names  # apply correct column names
em_df$Emission <- em_wavelengths  # append wavelength column

# Reshape to long format
em_df_long <- pivot_longer(
  em_df,
  cols = all_of(comp_names),
  names_to = "Component",
  values_to = "Intensity"
)

# Plot emission spectra
ggplot(em_df_long, aes(x = Emission, y = Intensity, color = Component)) +
  geom_line(size = 1) +
  labs(x = "Emission (nm)",
       y = "Relative Intensity") +
  theme_minimal()

# Step 4: Excitation spectra (pf3[[1]]$C is excitation)
exc_matrix <- pf3[[1]]$C  # dimensions: [excitation × components]
exc_df <- as.data.frame(exc_matrix)
colnames(exc_df)[1:length(comp_names)] <- comp_names
exc_df$Excitation <- exc_wavelengths

# Reshape to long format
exc_df_long <- pivot_longer(
  exc_df,
  cols = all_of(comp_names),
  names_to = "Component",
  values_to = "Intensity"
)

# Plot excitation spectra
ggplot(exc_df_long, aes(x = Excitation, y = Intensity, color = Component)) +
  geom_line(size = 1) +
  labs(x = "Excitation (nm)",
       y = "Relative Intensity") +
  theme_minimal()

# Define peak ranges as a data frame
peak_ranges <- data.frame(
  Peak = c("Peak B", "Peak T", "Peak A", "Peak M", "Peak C"),
  xmin = c(300, 330, 380, 400, 420),
  xmax = c(320, 350, 420, 450, 480),
  label_x = c(310, 340, 400, 425, 450)  # For label position
)

ggplot(em_df_long, aes(x = Emission, y = Intensity, color = Component)) +
  geom_line(size = 1) +
  
  # Add shaded rectangles for each peak region
  geom_rect(data = peak_ranges, aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf),
            inherit.aes = FALSE, fill = "grey80", alpha = 0.2) +
  
  # Add labels to the peak regions
  geom_text(data = peak_ranges, aes(x = label_x, y = 1.05, label = Peak),
            inherit.aes = FALSE, angle = 0, vjust = -0.5, size = 3) +
  
  labs(title = "Emission Spectra of PARAFAC Components",
       x = "Emission (nm)", y = "Relative Intensity") +
  coord_cartesian(ylim = c(0, 1.1)) +
  theme_minimal() +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank()
  )

# Define excitation peak ranges and label positions
excitation_ranges <- data.frame(
  Peak = c("Peak A", "Peaks B/T", "Peak M", "Peak C"),
  xmin = c(250, 265, 300, 340),
  xmax = c(270, 285, 325, 370),
  label_x = c(260, 275, 312, 355)
)

ggplot(exc_df_long, aes(x = Excitation, y = Intensity, color = Component)) +
  geom_line(size = 1) +
  
  # Add shaded rectangles for excitation peak ranges
  geom_rect(data = excitation_ranges,
            aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf),
            inherit.aes = FALSE, fill = "grey80", alpha = 0.2) +
  
  # Add labels at midpoint of each excitation range
  geom_text(data = excitation_ranges,
            aes(x = label_x, y = 1.05, label = Peak),
            inherit.aes = FALSE, size = 3, vjust = -0.5) +
  
  labs(title = "Excitation Spectra of PARAFAC Components",
       x = "Excitation (nm)", y = "Relative Intensity") +
  coord_cartesian(ylim = c(0, 1.1)) +
  theme_minimal() +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank()
  )


#rerun stacked bar plot with same colours: 
component_colors <- c(
  "C1" = "#E41A1C",  # Red
  "C2" = "#377EB8",  # Blue
  "C3" = "#4DAF4A",  # Green
  "C4" = "#984EA3"   # Purple
)

library(tidyverse)

# 1. Extract A matrix (sample mode)
a_matrix <- pf3[[1]]$A  # samples × components
# 2. Normalize by row (i.e., per sample)
a_matrix <- a_matrix / rowSums(a_matrix)
comp_names <- unlist(eempf_comp_names(pf3))  # Ensure character vector
colnames(a_matrix) <- comp_names

# 2. Create a data frame with sample names
bar_df <- as.data.frame(a_matrix)
bar_df$Sample <- rownames(a_matrix)

# 3. Convert to long format for ggplot
bar_df_long <- pivot_longer(bar_df, cols = all_of(comp_names),
                            names_to = "Component", values_to = "Contribution")

# 4. Define consistent component colors (edit to match your line plot!)
component_colors <- c(
  "C1" = "#E41A1C",  # Red
  "C2" = "#377EB8",  # Blue
  "C3" = "#4DAF4A",  # Green
  "C4" = "#984EA3"   # Purple
)

# 5. Plot stacked bar with matching colors
ggplot(bar_df_long, aes(x = Sample, y = Contribution, fill = Component)) +
  geom_bar(stat = "identity") +
  scale_fill_manual(values = component_colors) +
  labs(title = "PARAFAC Component Contributions (A matrix)",
       x = "Sample", y = "Relative Contribution") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 90, hjust = 1))+
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank()
  )

unique(bar_df_long$Component)


####################################################
#CREATE PIE CHARTS: 
# ---- Extract sample types from sample names ----
# Assumes that your sample names contain treatment identifiers  "_UU", "_UI", etc.
bar_df_long <- bar_df_long %>%
  mutate(Treatment = case_when(
    grepl("UU", Treatment) ~ "UU",
    grepl("UI", Treatment) ~ "UI",
    grepl("FI", Treatment) ~ "FI",
    TRUE ~ "Other"
  ))

# ---- Filter only UU and UI samples (exclude FI) ----
filtered_df <- bar_df_long %>%
  filter(Treatment %in% c("UU", "UI"))

# ---- Summarize average component proportions for each treatment ----
avg_contributions <- filtered_df %>%
  group_by(Treatment, Component) %>%
  summarise(Mean_Contribution = mean(Contribution, na.rm = TRUE), .groups = "drop")

# ---- Define colors for components (match previous) ----
component_colors <- c(
  "C1" = "#E41A1C",  # Red
  "C2" = "#377EB8",  # Blue
  "C3" = "#4DAF4A",  # Green
  "C4" = "#984EA3"   # Purple
)

# ---- Create pie chart for each treatment ----
library(ggpubr)

p1 <- ggplot(avg_contributions %>% filter(Treatment == "UU"),
             aes(x = "", y = Mean_Contribution, fill = Component)) +
  geom_col(width = 1) +
  coord_polar("y") +
  scale_fill_manual(values = component_colors) +
  labs(title = "UU Samples", x = NULL, y = NULL) +
  theme_void()

p2 <- ggplot(avg_contributions %>% filter(Treatment == "UI"),
             aes(x = "", y = Mean_Contribution, fill = Component)) +
  geom_col(width = 1) +
  coord_polar("y") +
  scale_fill_manual(values = component_colors) +
  labs(title = "UI Samples", x = NULL, y = NULL) +
  theme_void()

# ---- Combine and show the two pie charts side by side ----
ggarrange(p1, p2, ncol = 2, common.legend = TRUE, legend = "right")
#-----------------------------------

##########CREATE DONUT PLOTS

library(dplyr)
library(tidyr)
library(ggplot2)
library(ggpubr)

# 1. Define consistent component colors
component_colors <- c(
  "C1" = "#E41A1C",  # Red
  "C2" = "#377EB8",  # Blue
  "C3" = "#4DAF4A",  # Green
  "C4" = "#984EA3"   # Purple
)

# 2. Extract treatment info from sample names
bar_df_long <- bar_df_long %>%
  mutate(Treatment = case_when(
    grepl("UU", Sample) ~ "UU",
    grepl("UI", Sample) ~ "UI",
    grepl("FI", Sample) ~ "FI",
    TRUE ~ "Other"
  ))

# 3. Filter to UU and UI only
filtered_df <- bar_df_long %>%
  filter(Treatment %in% c("UU", "UI", "FI"))

# 4. Summarise mean contributions and add percent labels
avg_contributions <- filtered_df %>%
  group_by(Treatment, Component) %>%
  summarise(Mean_Contribution = mean(Contribution, na.rm = TRUE), .groups = "drop") %>%
  mutate(
    Percent_Label = paste0(round(Mean_Contribution * 100, 1), "%"),
    Component = factor(Component, levels = names(component_colors))  # Ensure order
  )

# 5. Donut plot function
make_donut <- function(df, title_text) {
  ggplot(df, aes(x = 2, y = Mean_Contribution, fill = Component)) +
    geom_col(width = 1, color = "white") +
    coord_polar(theta = "y") +
    xlim(0.5, 2.5) +  # Make it a donut
    geom_text(aes(label = Percent_Label),
              position = position_stack(vjust = 0.5),
              color = "white", size = 4) +
    scale_fill_manual(values = component_colors) +
    labs(title = title_text, x = NULL, y = NULL) +
    theme_void() +
    theme(
      legend.position = "none",
      plot.title = element_text(hjust = 0.5, size = 14)
    )
}

# 6. Create donut plots
p_UU <- make_donut(filter(avg_contributions, Treatment == "UU"), "UU Samples")
p_UI <- make_donut(filter(avg_contributions, Treatment == "UI"), "UI Samples")
p_FI <- make_donut(filter(avg_contributions, Treatment == "FI"), "FI Samples")

# 7. Create dummy plot to extract legend
dummy <- data.frame(
  Component = factor(names(component_colors), levels = names(component_colors)),
  y = rep(1, length(component_colors))
)

legend_plot <- ggplot(dummy, aes(x = "", y = y, fill = Component)) +
  geom_col() +
  scale_fill_manual(values = component_colors) +
  guides(fill = guide_legend(title = "Component")) +
  theme_void() +
  theme(legend.position = "right")

legend <- get_legend(legend_plot)

# 8. Combine plots with legend
final_plot <- ggarrange(p_UU, p_UI, p_FI, legend,
                        ncol = 4, widths = c(1, 1, 1, 0.4))

# 9. Save
#ggsave("donut_plots_with_legend.jpeg", plot = final_plot,
#       width = 12, height = 6, dpi = 300)

# Show plot
print(final_plot)
print(p_UU)
print(p_UI)
print(p_FI)
