#Quick visuals
simplified_shp<- sf::st_read("simplified_shp2/simplified_shp2.shp", quiet = TRUE)
stareal_df<- prStave_df_crt76T$area

monthchosen<- "2020-01"
sub_stareal_df<- stareal_df[stareal_df$time %in% monthchosen, ]

merged_df<- sp::merge(simplified_shp, sub_stareal_df,
                      by.x="GID_2",
                      by.y="id",
                      all.x=F)

ggplot(data = merged_df) +
  geom_sf(aes(fill = mean), color = "white", linewidth = 0.3) +
  scale_fill_viridis_c(option = "turbo", direction = 1, begin = 0.1,
                       end = 1, na.value = "lightgrey") +
  coord_sf() +
  theme_minimal() +
  labs(fill = "Prevalence") +
  theme(legend.title = element_text(size = 18),
        legend.text = element_text(size = 16))

#merge all results and convert into a parquet file
stave_data<- readRDS("stave_data_2026.03.17.rds")
variants<- stave_data$get_variants()
object_i<- readRDS(paste0("results/variant_", 1, ".rds"))
stareal_df<- object_i$prediction$area
variantvar<- rep(variants[1], nrow(stareal_df))
genevar<- rep(strsplit(variants[1], ":")[[1]][1], nrow(stareal_df))
mutationvar<- rep(paste0(strsplit(variants[1], ":")[[1]][2:3], collapse = ""), nrow(stareal_df))

library(dplyr)
library(sf)
stareal_df<- stareal_df %>%
  rename(GID_2 = id)
stareal_df<- stareal_df %>%
  left_join(simplified_shp %>%
              st_drop_geometry() %>%
              select(GID_2, GID_1, GID_0) %>%
              distinct(), by = "GID_2"
  )

final_df<- data.frame(variant=variantvar, gene=genevar, mutation=mutationvar, admin0=stareal_df$GID_0,
                      admin1=stareal_df$GID_1, admin2=stareal_df$GID_2, date=stareal_df$time,
                      mean=stareal_df$mean, median=stareal_df$q50,
                      SD=stareal_df$sd, lower_95=stareal_df$q2.5,
                      upper_95=stareal_df$q97.5, exceedance_1=stareal_df$p_gt_1,
                      exceedance_2=stareal_df$p_gt_2, exceedance_5=stareal_df$p_gt_5,
                      exceedance_10=stareal_df$p_gt_10)

for(i in 2:length(variants)){
  object_i<- readRDS(paste0("results/variant_", i, ".rds"))
  stareal_df<- object_i$prediction$area
  variantvar<- rep(variants[1], nrow(stareal_df))
  genevar<- rep(strsplit(variants[1], ":")[[1]][1], nrow(stareal_df))
  mutationvar<- rep(paste0(strsplit(variants[1], ":")[[1]][2:3], collapse = ""), nrow(stareal_df))
  stareal_df<- stareal_df %>%
    rename(GID_2 = id)
  stareal_df<- stareal_df %>%
    left_join(simplified_shp %>%
                st_drop_geometry() %>%
                select(GID_2, GID_1, GID_0) %>%
                distinct(), by = "GID_2"
    )
  current_df<- data.frame(variant=variantvar, gene=genevar, mutation=mutationvar, admin0=stareal_df$GID_0,
                        admin1=stareal_df$GID_1, admin2=stareal_df$GID_2, date=stareal_df$time,
                        mean=stareal_df$mean, median=stareal_df$q50,
                        SD=stareal_df$sd, lower_95=stareal_df$q2.5,
                        upper_95=stareal_df$q97.5, exceedance_1=stareal_df$p_gt_1,
                        exceedance_2=stareal_df$p_gt_2, exceedance_5=stareal_df$p_gt_5,
                        exceedance_10=stareal_df$p_gt_10)
  final_df<- rbind(final_df, current_df)
}

#arrow::write_parquet(final_df, "admin2.parquet", compression = "zstd")
#saveRDS(final_df, "final_df.rds")


#merge preliminary results and convert into a parquet file
stave_data<- readRDS("stave_data_2026.03.17.rds")
all_objects<- list(prStave_df_crt76T, prStave_df_k441L, prStave_df_k574L,
                   prStave_df_k622I, prStave_df_k675V, prStave_df_mdr86Y)
object_i<- all_objects[[1]]
stareal_df<- object_i$area
variantvar<- rep(variants[1], nrow(stareal_df))
genevar<- rep(strsplit(variants[1], ":")[[1]][1], nrow(stareal_df))
mutationvar<- rep(paste0(strsplit(variants[1], ":")[[1]][2:3], collapse = ""), nrow(stareal_df))

library(dplyr)
library(sf)
stareal_df<- stareal_df %>%
  rename(GID_2 = id)
stareal_df<- stareal_df %>%
  left_join(simplified_shp %>%
              st_drop_geometry() %>%
              select(GID_2, GID_1, GID_0) %>%
              distinct(), by = "GID_2"
  )

final_df<- data.frame(variant=variantvar, gene=genevar, mutation=mutationvar, admin0=stareal_df$GID_0,
                      admin1=stareal_df$GID_1, admin2=stareal_df$GID_2, date=stareal_df$time,
                      mean=round(stareal_df$mean,2), median=round(stareal_df$q50,2),
                      SD=round(stareal_df$sd,2), lower_95=round(stareal_df$q2.5,2),
                      upper_95=round(stareal_df$q97.5,2), exceedance_1=round(stareal_df$p_gt_1,3),
                      exceedance_2=round(stareal_df$p_gt_2,3), exceedance_5=round(stareal_df$p_gt_5,3),
                      exceedance_10=round(stareal_df$p_gt_10,3))

for(i in 2:length(variants)){
  object_i<- all_objects[[i]]
  stareal_df<- object_i$area
  variantvar<- rep(variants[i], nrow(stareal_df))
  genevar<- rep(strsplit(variants[i], ":")[[1]][1], nrow(stareal_df))
  mutationvar<- rep(paste0(strsplit(variants[i], ":")[[1]][2:3], collapse = ""), nrow(stareal_df))
  stareal_df<- stareal_df %>%
    rename(GID_2 = id)
  stareal_df<- stareal_df %>%
    left_join(simplified_shp %>%
                st_drop_geometry() %>%
                select(GID_2, GID_1, GID_0) %>%
                distinct(), by = "GID_2"
    )
  current_df<- data.frame(variant=variantvar, gene=genevar, mutation=mutationvar, admin0=stareal_df$GID_0,
                          admin1=stareal_df$GID_1, admin2=stareal_df$GID_2, date=stareal_df$time,
                          mean=round(stareal_df$mean,2), median=round(stareal_df$q50,2),
                          SD=round(stareal_df$sd,2), lower_95=round(stareal_df$q2.5,2),
                          upper_95=round(stareal_df$q97.5,2), exceedance_1=round(stareal_df$p_gt_1,3),
                          exceedance_2=round(stareal_df$p_gt_2,3), exceedance_5=round(stareal_df$p_gt_5,3),
                          exceedance_10=round(stareal_df$p_gt_10,3))
  final_df<- rbind(final_df, current_df)
}
