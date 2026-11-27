library(stareal)
library(STAVE)
library(variantstring)
library(spdep)
library(sf)

stave_data<- readRDS("/mnt/gpu-storage/homes/madeoye/gates_modelling/stave_data_2026.03.17.rds")

simplified_shp<- sf::st_read("/mnt/gpu-storage/homes/madeoye/gates_modelling/simplified_shp2/simplified_shp2.shp")

# Candidate model specifications
models<- list(M1 = list(spatial = "bym2", main = "both",
                        temporal = "rw1", interaction = "none"),
              M2 = list(spatial = "bym2", main = "both",
                        temporal = "rw2", interaction = "none"),
              M3 = list(spatial = "bym2", main = "both",
                        temporal = "rw2", interaction = "IV"),
              M4 = list(spatial = "bym2", main = "both",
                        temporal = "ar1", interaction = "none"),
              M5 = list(spatial = "bym2", main = "both",
                        temporal = "ar1", interaction = "IV"),
              M6 = list(spatial = "leroux", main = "both",
                        temporal = "ar1", interaction = "none"),
              M7 = list(spatial = "leroux", main = "both",
                        temporal = "ar1", interaction = "IV"),
              M8 = list(spatial = "leroux", main = "both",
                        temporal = "rw2", interaction = "IV"))

# variants<- stave_data$get_variants()
# validatedcandidtate<- c("k13:446:I", "k13:458:Y", "k13:469:Y", "k13:476:I",
#                         "k13:493:H", "k13:533:S", "k13:539:T", "k13:543:T",
#                         "k13:553:L", "k13:561:H", "k13:574:L", "k13:580:Y",
#                         "k13:622:I", "k13:675:V", "k13:252:Q", "k13:441:L",
#                         "k13:469:F", "k13:537:I", "k13:538:V", "k13:568:G",
#                         "mdr1:86:Y", "crt:76:T")
#
# final_list<- which(variants%in%validatedcandidtate)
# variants<- variants[final_list]
#
# final_list<- c("crt:76:T", "k13:441:L", "k13:469:F", "k13:469:Y", "k13:561:H",
#                "k13:574:L", "k13:622:I", "k13:675:V", "mdr1:86:Y")

variants<- c("crt:76:T", "k13:441:L", "k13:469:F", "k13:469:Y", "k13:561:H",
             "k13:574:L", "k13:622:I", "k13:675:V", "mdr1:86:Y")

jobs<- expand.grid(variant_id = seq_along(variants),
                   model_id = seq_along(models))

jobs$model_name<- names(models)[jobs$model_id]
saveRDS(jobs, "/mnt/gpu-storage/homes/madeoye/gates_modelling/model_jobs.rds")

cat("Total jobs:", nrow(jobs), "\n")

#new script
jobs<- readRDS("/mnt/gpu-storage/homes/madeoye/gates_modelling/model_jobs.rds")
job_id<- as.integer(Sys.getenv("SLURM_ARRAY_TASK_ID"))
job<- jobs[job_id, ]
k<- job$variant_id
m<- job$model_id
variant<- variants[k]
model_name<- job$model_name
model<- models[[model_name]]

cat("Job:", job_id, "\n")
cat("Variant:", variant, "\n")
cat("Model:", model_name, "\n")
print(model)

# Time and spatial frames
tf<- stareal::time_frame(1990, 2024, "month")
fr<- stareal::areal_frame(simplified_shp, id = "GID_2",
                          groups = c(adm0= "GID_0", adm1= "GID_1", country = "COUNTRY"),
                          link_within = "country", verbose = FALSE)

stave_df<- stave_data$get_prevalence(target_variant = variant)

starealData<- stareal::areal_data(stave_df, fr, tf, y = "numerator",
                                  k = "denominator", coords = c("longitude", "latitude"),
                                  date = "collection_day", snap_max_m = 0)

# Fit model
Fit<- stareal::fit_areal(starealData, formula = ~1, spatial = model$spatial,
                         main = model$main, temporal = model$temporal,
                         interaction = model$interaction, control = list(
                           n_iter = 1000, n_burn = 300, n_store = 500,
                           n_chains = 4, ess_sweeps = 2, verbose = TRUE,
                           n_cores = 4, blas_threads = 1))

output_file<- file.path("/mnt/gpu-storage/homes/madeoye/gates_modelling/results",
                        paste0("variant_", variant, "_", model_name, ".rds"))
saveRDS(Fit, output_file)
cat("Successfully saved:", output_file, "\n")
