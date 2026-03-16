req_iaa <- c(Tryptophan = 4, Threonine = 15, Leucine = 39, Lysine = 30, Methionine = 10, Cystine = 4, Histidine = 10, SAA = 15)

iaa_cols_1 <- c("Lysine_1","Leucine_1","Tryptophan_1","Threonine_1",
                "Methionine_1","Cystine_1","SAA_1","Histidine_1")
iaa_cols_2 <- sub("_1$","_2", iaa_cols_1)


################

#side totals
combo_perg <- combo_perg %>%
  mutate(
    #sum over (IAA/req) for each side
    IAA_adj_1 = rowSums(
      sweep(across(all_of(iaa_cols_1)), 2,
            req_iaa[iaa_cols], `/`), na.rm = TRUE),
    IAA_adj_2 = rowSums(
      sweep(across(all_of(iaa_cols_2)), 2,
            req_iaa[iaa_cols], `/`), na.rm = TRUE)
  )


side1 <- combo_perg %>%
  transmute(combo_id, combo1, combo2,
            side = "combo1",
            Food = foods_1,
            FG   = recode_fg(foodgroup_1),
            Protein = Protein_1,
            IAA_total = IAA_adj_1)

side2 <- combo_perg %>%
  transmute(combo_id, combo1, combo2,
            side = "combo2",
            Food = foods_2,
            FG   = recode_fg(foodgroup_2),
            Protein = Protein_2,
            IAA_total = IAA_adj_2)

tiny_side <- bind_rows(side1, side2) 


fg_side_raw <- tiny_side %>%            
  dplyr::ungroup() %>%
  dplyr::group_by(combo_id, side, FG) %>%
  dplyr::summarise(
    Protein   = sum(Protein,   na.rm = TRUE),
    IAA_total = sum(IAA_total, na.rm = TRUE),
    .groups   = "drop_last"
  )


fg_side <- fg_side_raw %>%
  dplyr::group_by(combo_id, side) %>%
  dplyr::mutate(
    P_sum = sum(Protein, na.rm = TRUE),
    I_sum = sum(IAA_total, na.rm = TRUE),
    protein_share = dplyr::if_else(P_sum > 0, Protein   / P_sum, 0),
    iaa_share     = dplyr::if_else(I_sum > 0, IAA_total / I_sum, 0),
    score_raw     = sqrt(protein_share * iaa_share) #both protein and protein quality matter
  ) %>%
  dplyr::mutate(
    S_sum = sum(score_raw, na.rm = TRUE), #normalisation within a meal
    share = dplyr::if_else(S_sum > 0, score_raw / S_sum, 1 / dplyr::n())
  ) %>%
  dplyr::select(-P_sum, -I_sum, -S_sum) %>%
  dplyr::ungroup()

comp1 <- fg_side %>% filter(side=="combo1") %>%
  group_by(combo_id) %>%
  summarise(FG1 = list(FG), S1 = list(share), .groups = "drop")

comp2 <- fg_side %>% filter(side=="combo2") %>%
  group_by(combo_id) %>%
  summarise(FG2 = list(FG), S2 = list(share), .groups = "drop")

alloc <- comp1 %>% #this wrangles each meal pair into all fg cross-pairs (side 1 and side 2) to then give a weight
  inner_join(comp2, by="combo_id") %>%
  rowwise() %>%
  do({
    FG1 <- .$FG1[[1]]; S1 <- .$S1[[1]]
    FG2 <- .$FG2[[1]]; S2 <- .$S2[[1]]
    tidyr::expand_grid(FG1 = FG1, FG2 = FG2) %>%
      mutate(w = S1[match(FG1, FG1)] * S2[match(FG2, FG2)])
  }) %>%
  ungroup()


to_other <- c("beverages",
              "sugar and sweets", "yeast and other condiments")


pairs_w <- bind_rows(
  alloc %>% transmute(A = as.character(FG1), B = as.character(FG2), w = w),
  alloc %>% transmute(A = as.character(FG2), B = as.character(FG1), w = w)
) %>%
  mutate(
    A = if_else(A %in% to_other, "others", A),
    B = if_else(B %in% to_other, "others", B)
  ) %>%
  group_by(A, B) %>%
  summarise(w = sum(w, na.rm = TRUE), .groups = "drop")


A_totals <- pairs_w %>% count(A, wt = w, name = "w_A") %>% filter(w_A > 0)

within_A <- pairs_w %>% count(A, B, wt = w, name = "w_AB") %>%
  inner_join(A_totals, by = "A") %>%
  mutate(pct_within_A = 100 * w_AB / w_A)

min_w <- 0.02

A_pos <- A_totals %>%
  arrange(desc(w_A)) %>%
  mutate(width = w_A / sum(w_A),
         xmin  = lag(cumsum(width), default = 0),
         xmax  = cumsum(width),
         xmid  = (xmin + xmax)/2)

A_pos <- A_pos %>%
  dplyr::mutate(show = width >= min_w)


rects <- within_A %>% 
  mutate(share = w_AB / w_A) %>%
  group_by(A) %>%
  arrange(A, desc(share)) %>%
  mutate(ymax = cumsum(share),
         ymin = dplyr::lag(ymax, default = 0)) %>%
  ungroup() %>%
  left_join(A_pos %>% dplyr::select(A, xmin, xmax), by = "A")

rects_lab <- rects %>% #label the percentages
  dplyr::mutate(
    xmid = (xmin + xmax) / 2,
    ymid = (ymin + ymax) / 2,
    pct  = scales::percent(share, accuracy = 1)
  ) %>%
  dplyr::filter(share >= 0.05)   # show labels only for slices ≥5%

A_pos <- A_pos %>%
  dplyr::mutate(xlab = sprintf("%s\n%s", A, scales::percent(width, accuracy = 0.1)))

##just to keep the plot neat and keep FGs contributing at least 2 % of total weighted participation
A_keep <- A_pos %>%
  filter(width >= min_w) %>%
  pull(A)

rects_plot <- rects %>%
  filter(A %in% A_keep)

A_pos_plot <- A_pos %>%
  filter(A %in% A_keep)

p <- ggplot(rects_plot) +
  geom_rect(aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = B),
            colour = "white", linewidth = 0.4) +
  scale_x_continuous(breaks = A_pos_plot$xmid[A_pos$show], labels = A_pos_plot$xlab[A_pos$show], expand = c(0,0)) +
  scale_y_continuous(labels = scales::percent, expand = c(0,0)) +
  scale_fill_brewer(palette = "Set3", name = "Partner food group B") +
  labs(
    
    x = "Weighted participation of food group A across meal pairs (%)", y = "Weight proportion of food group B in the meal-pair"
  ) +
  theme_minimal(base_size = 13) +
  theme(panel.grid = element_blank(), axis.ticks.x = element_blank(),
        axis.text.x = element_text(lineheight = 0.9, vjust = 0.8) )
print(p)
