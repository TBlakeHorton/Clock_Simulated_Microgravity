# load packages:
library(tidyverse)
library(writexl)


# Load raw csv straight from imageJ:
raw_csv <- read.csv("luc_input/whole_plant_fiji_raw.csv", row.names = 1)

#### Formatting data for normalization ####

# select only means:
raw_csv_means <- raw_csv %>%
  dplyr::select(starts_with("Mean"))

## Names now are "Mean.COSE.CCA1.1.", I want them to be "COSE_CCA1_1":

# rename cols: replace all "." with "_", then remove "Mean_" at start and "_" at end. Either below works:
raw_csv_means_renamed <- raw_csv_means %>%
  rename_with(~ gsub("\\.", "_", .x)) %>%
  rename_with(~ gsub("_$", "", .x)) %>%
  rename_with(~str_sub(., 6))

raw_csv_means_renamed <- raw_csv_means %>%
  rename_with(~ gsub("\\.", "_", .x)) %>%
  rename_with(~str_sub(., start = 6, end = -2))

# Check colnames and dimensions:
colnames(raw_csv_means_renamed) # make sure there isnt a row with frames. Row 1 = GENE_COND_1
dim(raw_csv_means_renamed) #24 x 76 -> 24 frames, 72 plants, 4 background rois.

# Make an avg_bg from bg_1 - bg_4 and remove bg_1 - bg_4:
raw_csv_means_renamed <- raw_csv_means_renamed %>%
  dplyr::mutate(avg_bg = rowMeans(pick(bg_1, bg_2, bg_3, bg_4), na.rm = TRUE)) %>%
  dplyr::select(-c(bg_1, bg_2, bg_3, bg_4))

dim(raw_csv_means_renamed) # 24 x 73 -> added avg_bg, removed 4 backgrounds.

#### Normalizing data ####

### With my reformatted data, I can now normalize:

# Subtract background from each row then remove avg_bg:

## Older script where you manually set col lengths.
#raw_sub <- raw_csv_means_renamed %>%
#  mutate(across(c(1:72), ~ . -avg_bg))

raw_subtracted <- raw_csv_means_renamed %>%
  mutate(across(1:(ncol(.)-1), ~ . -avg_bg)) %>%
  dplyr::select(-avg_bg) # newwer one that is more automated.

# Find the max value in each column:
col_max_values <- apply(raw_subtracted, 2, max)

# Divide each value by the max value of each column for normalization:
normalized_data <- sweep(raw_subtracted, 2, col_max_values, FUN = "/")

# Add back Frame:
normalized_data <- normalized_data %>%
  rownames_to_column(var = "Frame")

## Since I want this in BioDare, I need to manually add Times.

#### Adding Times Manually ####

### With the normalized data I can add times. 
### For this experiment, plants on COSE or control ZT = 4 - ZT = 71 in ll.
### Experimental Times: ZT = 71 - ZT = 140 with images every 3h.

# Define Start times, End times, and resolution for time df:
START <- 71 # Image start at ZT = 71
END <- 140 # Image end at ZT = 140
RESOLUTION <- 3 # Images every 3 hours

df_times <- data.frame(Frame = as.character(seq(from = 1, to = 24, by = 1)),
                       Time = seq(from = START, to = END, by = RESOLUTION)) # Add frames to give common rows for join.

# Join dataframes: (by frame, then remove frame)
norm_data_zt <- full_join(df_times, normalized_data, by = "Frame") %>%
  dplyr::select(-Frame)

#### Exporting Normalized Data ####

# Save as excel for BioDare (likes excel format more than csv)
write_xlsx(norm_data_zt, "Whole_Leaf_norm.xlsx")

# Save as csv for R:
write.csv(norm_data_zt, "Whole_Leaf_norm.csv", row.names = FALSE)