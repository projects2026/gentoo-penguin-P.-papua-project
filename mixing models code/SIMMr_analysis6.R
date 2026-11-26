#Stable isotope mixing model (SIMMr) analysis
#Load packages
library(simmr)
library(tidyverse)

#Load the CSV files containing target data, source data, and trophic enrichment factors (TEFs).
#Targets: csv structure -> 	d13C d15N ID nail portion sex
targets <- read.csv("targets ID.csv", header=T, sep = ";", dec = ",", stringsAsFactors = T)

#Sources: csv structure -> source_ID Meand13C Meand15N Sd13C Sd15N
sources <- read.csv("sources.csv", header=T, sep = ";", dec = ",", stringsAsFactors = T)
sources$sources<-as.character(sources$sources)

#TEFs: csv structure -> 	source_TEF mean13C mean15N sd13C sd15N
#TEFs values here used: mean13C = 1,18; mean15N =	2,76; sd13C =	0,39; sd15N =	0,55
TEFs <- read.csv("TEFs.csv", header=T, sep = ";", dec = ",", stringsAsFactors = T)

#Load data into the SIMMr model object, specifying ID as the grouping factor.
simmr_in = simmr_load(mixtures = as.matrix(targets[, 1:2]),
                      source_names = sources$sources,
                      source_means = as.matrix(sources[,2:3]),
                      source_sds = as.matrix(sources[,4:5]),
                      correction_means = as.matrix(TEFs[,2:3]),
                      correction_sds = as.matrix(TEFs[,4:5]),
                      group=as.factor(targets$ID)) #specify ID as the grouping factor so the model is fitted per individual

set.seed(123)

#Plot the SIMMr input data
plot(simmr_in, 
     xlab = expression(paste(delta^13, "C (\u2030)",
                             sep = "")), 
     ylab = expression(paste(delta^15, "N (\u2030)",
                             sep = "")))

#Run the simmr model
simmr_out = simmr_mcmc(simmr_in)

#Assess model fit
summary(simmr_out, type = "diagnostics")  
post_pred = posterior_predictive(simmr_out)
print(post_pred)

#Combine E. antarctica and T. newnesi into a single source category named "Fish".
final_model<-combine_sources(
  simmr_out,
  to_combine = c("E.antarctica", "T.newnesi"),
  new_source_name = "Fish"
)

#Save model results
save(final_model, file = "simmr_final_output.rda")



# Visualization of model results:
# Note that in the original dataset IDs range from 15–30 and 36,
# but SIMMr indexes groups from 1–17.

#Example of visualization for ID 15 (corresponding to group 1)
prior_viz(final_model, group = 1)
plot(final_model, type = 'density', group = 1)
plot(final_model, type = 'boxplot', group = 1)

#Mean and quartiles
summary(final_model, type = 'statistics', group = 1)
summary(final_model, type = 'quantiles', group = 1)

#Compare posterior prey proportions among individuals
compare_groups(final_model, source_name = "E.superba", groups = 1:17)
compare_groups(final_model, source_name = "E.superba juv", groups = 1:17)
compare_groups(final_model, source_name = "Fish", groups = 1:17)
compare_groups(final_model, source_name = "Jellyfish", groups = 1:17)

str(final_model)

#Extract and combine posterior samples for all individuals
ids <- c(15:30, 36)

results <- do.call(rbind, lapply(ids, function(i) {
  mat <- final_model[["output"]][[as.character(i)]][["BUGSoutput"]][["sims.matrix"]]
  cbind(mat, ID = i)
}))

write.csv(results, "simmr_final_output.csv", row.names = FALSE)


#Individual- and population-level metrics derived from simmr_final_output.csv
#Read posterior samples
DF <- read.csv("simmr_final_output.csv", header=T, sep = ",", stringsAsFactors = T)
DF$ID <- as.factor(DF$ID)

#Convert the ID variable into ordinal numeric values.
DF$ID_ord <- as.integer(factor(DF$ID, levels = sort(unique(DF$ID))))

library(dplyr)

#Individual-level posterior mean and 95% credible interval
diet_summary_ID_95IC <- DF %>%
  group_by(ID_ord) %>%
  summarise(
    mean_E_superba = round(mean(E.superba, na.rm = TRUE), 2),
    l95_E_superba = round(quantile(E.superba, 0.025, na.rm = TRUE), 2),
    u95_E_superba = round(quantile(E.superba, 0.975, na.rm = TRUE), 2),

    mean_E_superba_juv = round(mean(E.superba.juv, na.rm = TRUE), 2),
    l95_E_superba_juv = round(quantile(E.superba.juv, 0.025, na.rm = TRUE), 2),
    u95_E_superba_juv = round(quantile(E.superba.juv, 0.975, na.rm = TRUE), 2),
    
    mean_Fish = round(mean(Fish, na.rm = TRUE), 2),
    l95_Fish = round(quantile(Fish, 0.025, na.rm = TRUE), 2),
    u95_Fish = round(quantile(Fish, 0.975, na.rm = TRUE), 2),
    
    mean_Jellyfish = round(mean(Jellyfish, na.rm = TRUE), 2),
    l95_Jellyfish = round(quantile(Jellyfish, 0.025, na.rm = TRUE), 2),
    u95_Jellyfish = round(quantile(Jellyfish, 0.975, na.rm = TRUE), 2),
    
    .groups = "drop"
  )

#Population-level metrics
#Mean
pop_mean <- DF %>%
  summarise(
    mean_E_superba = round(mean(E.superba, na.rm = TRUE), 2),
    mean_E_superba_juv = round(mean(E.superba.juv, na.rm = TRUE), 2),
    mean_Fish = round(mean(Fish, na.rm = TRUE), 2),
    mean_Jellyfish = round(mean(Jellyfish, na.rm = TRUE), 2)
  )

#Range (min–max) of individual posterior means
pop_range <- diet_summary_ID_95IC %>%
  summarise(
    min_E_superba = round(min(mean_E_superba), 2),
    max_E_superba = round(max(mean_E_superba), 2),
    
    min_E_superba_juv = round(min(mean_E_superba_juv), 2),
    max_E_superba_juv = round(max(mean_E_superba_juv), 2),
    
    min_Fish = round(min(mean_Fish), 2),
    max_Fish = round(max(mean_Fish), 2),
    
    min_Jellyfish = round(min(mean_Jellyfish), 2),
    max_Jellyfish = round(max(mean_Jellyfish), 2)
  )

#Export data
write.csv(diet_summary_ID_95IC, file = "output_summary_ID_95IC.csv", row.names = FALSE)

write.csv(pop_mean, file = "output_summary_pop_mean.csv", row.names = FALSE)

write.csv(pop_range, file = "output_summary_pop_range.csv", row.names = FALSE)

#grafico de barras de la prop de la dieta

# ============================================================
# PROPORCI?N MEDIA DE CADA PRESA EN LA DIETA
# Directamente desde final_model
# Todos los individuos
# ============================================================

# Medias posteriores de cada presa por individuo
dieta_medias <- diet_summary_ID_95IC %>%
  select(
    ID_ord,
    mean_E_superba,
    mean_E_superba_juv,
    mean_Fish,
    mean_Jellyfish
  ) %>%
  pivot_longer(
    cols = starts_with("mean_"),
    names_to = "Prey",
    values_to = "Mean_proportion",
    names_prefix = "mean_"
  ) 

# Ver resultados
print(dieta_medias)

# Exportar
write.csv(
  dieta_medias,
  "output_dieta_medias_individuos.csv",
  row.names = FALSE
)

# ============================================================
# RECODIFICACI?N DE IDs PARA COINCIDIR CON LOS DHGLMs
# SIMMr: IDs originales -> IDs 1 a 17
# ============================================================

# 1. TABLA DE CORRESPONDENCIA -------------------------------

ids_originales <- c(
  15, 16, 17, 18, 19, 20, 21, 22, 23,
  24, 25, 26, 27, 28, 29, 30, 36
)

equivalencias <- data.frame(
  ID_original = as.character(ids_originales),
  ID_DHGLM = seq_along(ids_originales)
)

print(equivalencias)

# 2. FUNCI?N PARA RECODIFICAR -------------------------------

recodificar_id <- function(x) {
  
  nuevo <- equivalencias$ID_DHGLM[
    match(as.character(x), equivalencias$ID_original)
  ]
  
  if (any(is.na(nuevo) & !is.na(x))) {
    stop("Hay IDs que no aparecen en la tabla de equivalencias.")
  }
  
  nuevo
}

### calculos de probabilidades solicitadas por revisor

# ============================================================
# AN?LISIS DE PROBABILIDADES POSTERIORES - SIMMr
# Gentoo penguins - Individual diet composition
#
# Objetivos:
# 1. Probabilidad de que cada presa sea dominante
# 2. Probabilidad de mayor consumo de peces entre individuos
# 3. Comparaci?n de cada individuo con los dem?s
#
# Objeto utilizado: final_model
# ============================================================


set.seed(123)

# 2. EXTRAER DISTRIBUCIONES POSTERIORES ---------------------

ids <- names(final_model$output)

posteriores <- lapply(ids, function(id) {
  
  p <- final_model$output[[id]]$
    BUGSoutput$sims.list$p
  
  p <- as.matrix(p)
  
  if (is.null(colnames(p))) {
    stop(paste("Faltan nombres de presas en:", id))
  }
  
  if (any(!is.finite(p))) {
    stop(paste("Valores no finitos en:", id))
  }
  
  p
})

names(posteriores) <- ids

# Verificar fuentes
fuentes <- colnames(posteriores[[1]])

print(fuentes)

stopifnot(
  all(sapply(
    posteriores,
    function(x) identical(colnames(x), fuentes)
  ))
)

stopifnot(
  all(sapply(
    posteriores,
    function(x) ncol(x) == 4
  ))
)

# 3. PROBABILIDAD DE DOMINANCIA -----------------------------
# Para cada iteraci?n posterior se identifica la presa
# con la mayor contribuci?n entre las cuatro fuentes.

dominancia <- lapply(ids, function(id) {
  
  p <- posteriores[[id]]
  
  # ?ndice de la presa con mayor contribuci?n
  dominante <- max.col(p, ties.method = "first")
  
  probabilidades <- tabulate(
    dominante,
    nbins = ncol(p)
  ) / nrow(p)
  
  data.frame(
    Individual = id,
    Prey = colnames(p),
    P_dominant = probabilidades,
    Posterior_mean = colMeans(p),
    Posterior_median = apply(p, 2, median),
    CI_lower = apply(p, 2, quantile, 0.025),
    CI_upper = apply(p, 2, quantile, 0.975)
  )
}) %>%
  bind_rows()

# Tabla de dominancia en formato ancho
tabla_dominancia <- dominancia %>%
  select(Individual, Prey, P_dominant) %>%
  pivot_wider(
    names_from = Prey,
    values_from = P_dominant,
    names_prefix = "P_dom_"
  )

print(tabla_dominancia, n = Inf)

# 4. COMPARACIONES DE PECES ENTRE INDIVIDUOS ----------------

# Identificar columna de peces
fish_col <- match("Fish", fuentes)

if (is.na(fish_col)) {
  stop("No se encontr? la fuente 'Fish'.")
}

# Extraer muestras posteriores de peces
fish_post <- lapply(
  posteriores,
  function(p) p[, fish_col]
)

# IMPORTANTE:
# Cada individuo tiene un modelo independiente.
# Se emparejan aleatoriamente sus muestras posteriores
# para aproximar la distribuci?n de las diferencias.

n_sim <- min(sapply(fish_post, length))

fish_draws <- sapply(fish_post, function(x) {
  sample(x, n_sim, replace = FALSE)
})

colnames(fish_draws) <- ids

# Matriz de probabilidades P(Fish_i > Fish_j)
P_fish <- matrix(
  NA_real_,
  nrow = length(ids),
  ncol = length(ids),
  dimnames = list(ids, ids)
)

for (i in seq_along(ids)) {
  for (j in seq_along(ids)) {
    
    if (i != j) {
      P_fish[i, j] <- mean(
        fish_draws[, i] > fish_draws[, j]
      )
    }
  }
}

print(round(P_fish, 3))

# Convertir a formato largo
tabla_comparaciones <- as.data.frame(
  as.table(P_fish),
  responseName = "P_Fish_i_greater_j"
) %>%
  rename(
    Individual_i = Var1,
    Individual_j = Var2
  ) %>%
  filter(Individual_i != Individual_j)

# 5. CADA INDIVIDUO VS. LOS DEM?S ---------------------------
# Comparar la contribuci?n de peces del individuo i
# con la media de los dem?s individuos en cada simulaci?n.

comparacion_media <- lapply(seq_along(ids), function(i) {
  
  fish_i <- fish_draws[, i]
  
  fish_others <- rowMeans(
    fish_draws[, -i, drop = FALSE]
  )
  
  diferencia <- fish_i - fish_others
  
  data.frame(
    Individual = ids[i],
    P_fish_above_others = mean(diferencia > 0),
    Mean_difference = mean(diferencia),
    CI_diff_lower = unname(
      quantile(diferencia, 0.025)
    ),
    CI_diff_upper = unname(
      quantile(diferencia, 0.975)
    )
  )
}) %>%
  bind_rows()

# 6. RESUMEN INDIVIDUAL DE PECES ----------------------------

resumen_peces <- lapply(ids, function(id) {
  
  x <- fish_post[[id]]
  
  data.frame(
    Individual = id,
    Fish_mean = mean(x),
    Fish_median = median(x),
    Fish_CI_lower = unname(quantile(x, 0.025)),
    Fish_CI_upper = unname(quantile(x, 0.975))
  )
}) %>%
  bind_rows()

# 7. TABLA SUPLEMENTARIA COMPLETA --------------------------

tabla_suplementaria <- tabla_dominancia %>%
  left_join(
    resumen_peces,
    by = "Individual"
  ) %>%
  left_join(
    comparacion_media,
    by = "Individual"
  ) %>%
  arrange(desc(P_fish_above_others))

print(tabla_suplementaria, n = Inf, width = Inf)

# GR?FICO: PROBABILIDAD DE DOMINANCIA --------------------

######## mat suplementario
# Mantener el orden num?rico de los individuos
dominancia <- dominancia %>%
  mutate(
    Individual = factor(
      Individual,
      levels = as.character(
        sort(as.numeric(unique(Individual)))
      )
    ),
    Prey = factor(
      Prey,
      levels = c(
        "E.superba",
        "E.superba juv",
        "Fish",
        "Jellyfish"
      )
    )
  )

grafico_dom <- ggplot(
  dominancia,
  aes(
    x = Individual,
    y = P_dominant,
    fill = Prey
  )
) +
  geom_col(
    position = position_dodge(width = 0.85),
    width = 0.8
  ) +
  scale_fill_manual(
    values = c(
      "E.superba" = "#F8766D",
      "E.superba juv" = "#7CAE00",
      "Fish" = "#00BFC4",
      "Jellyfish" = "#C77CFF"
    ),
    labels = c(
      "Adult krill",
      "Juvenile krill",
      "Fish",
      "Jellyfish"
    )
  ) +
  scale_y_continuous(
    limits = c(0, 1),
    breaks = seq(0, 1, 0.2),
    expand = expansion(mult = c(0, 0.03))
  ) +
  labs(
    x = "Individual ID",
    y = "Posterior probability of being the dominant prey",
    fill = "Prey"
  ) +
  theme_classic(base_size = 13) +
  theme(
    axis.text.x = element_text(
      angle = 45,
      hjust = 1
    ),
    legend.position = "top"
  )

print(grafico_dom)



# 10. GR?FICO: COMPARACIONES DE PECES -----------------------

grafico_fish <- ggplot(
  tabla_comparaciones,
  aes(
    x = Individual_i,
    y = Individual_j,
    fill = P_Fish_i_greater_j
  )
) +
  geom_tile(color = "white") +
  scale_fill_gradient(
    low = "white",
    high = "#5B2A86",
    limits = c(0, 1)
  ) +
  coord_equal() +
  labs(
    x = "Individual i",
    y = "Individual j",
    fill = "P(Fish i > Fish j)"
  ) +
  theme_classic(base_size = 12) +
  theme(
    axis.text.x = element_text(
      angle = 45,
      hjust = 1
    )
  )

print(grafico_fish)


###############################################
###############################################
###############################################
###############################################
###############################################
###############################################
###############################################


# 3. RECODIFICAR TABLAS -------------------------------------

# Contribuciones de presas
# dieta_medias <- dieta_medias %>%
#   mutate(
#     ID_DHGLM = recodificar_id(Individual)
#   )

# Probabilidad de dominancia
dominancia <- dominancia %>%
  mutate(
    ID_DHGLM = recodificar_id(Individual)
  )

# Comparaciones de peces
tabla_comparaciones <- tabla_comparaciones %>%
  mutate(
    ID_i = recodificar_id(Individual_i),
    ID_j = recodificar_id(Individual_j)
  )

# 4. COLORES Y ETIQUETAS ------------------------------------

colores <- c(
  "E.superba" = "#F8766D",
  "E.superba juv" = "#7CAE00",
  "Fish" = "#00BFC4",
  "Jellyfish" = "#C77CFF"
)

etiquetas <- c(
  "E.superba" = "Adult krill",
  "E.superba juv" = "Juvenile krill",
  "Fish" = "Fish",
  "Jellyfish" = "Jellyfish"
)

# 5. GR?FICO: CONTRIBUCI?N MEDIA DE PRESAS ------------------

# Medias posteriores de cada presa por individuo
dieta_medias <- diet_summary_ID_95IC %>%
  select(
    ID_ord,
    mean_E_superba,
    mean_E_superba_juv,
    mean_Fish,
    mean_Jellyfish
  ) %>%
  pivot_longer(
    cols = starts_with("mean_"),
    names_to = "Prey",
    values_to = "Mean_proportion"
  ) %>%
  mutate(
    Prey = recode(
      Prey,
      "mean_E_superba" = "E.superba",
      "mean_E_superba_juv" = "E.superba juv",
      "mean_Fish" = "Fish",
      "mean_Jellyfish" = "Jellyfish"
    )
  )

# Ver resultados
print(dieta_medias)

# Exportar
write.csv(
  dieta_medias,
  "output_dieta_medias_individuos.csv",
  row.names = FALSE
)



grafico_dieta <- ggplot(
  dieta_medias,
  aes(
    x = factor(ID_ord, levels = 1:17),
    y = Mean_proportion,
    fill = Prey
  )
) +
  geom_col(
    position = position_dodge(width = 0.85),
    width = 0.8
  ) +
  scale_fill_manual(
    values = colores,
    labels = etiquetas
  ) +
  scale_y_continuous(
    limits = c(0, 1),
    breaks = seq(0, 1, 0.2)
  ) +
  labs(
    x = "Individual ID",
    y = "Mean posterior proportion in diet",
    fill = "Prey"
  ) +
  theme_classic(base_size = 13) +
  theme(
    axis.text.x = element_text(angle = 0),
    legend.position = "top"
  )

print(grafico_dieta)


# 6. GR?FICO: PROBABILIDAD DE DOMINANCIA ---------------------

grafico_dominancia <- ggplot(
  dominancia,
  aes(
    x = factor(ID_DHGLM, levels = 1:17),
    y = P_dominant,
    fill = Prey
  )
) +
  geom_col(
    position = position_dodge(width = 0.85),
    width = 0.8
  ) +
  scale_fill_manual(
    values = colores,
    labels = etiquetas
  ) +
  scale_y_continuous(
    limits = c(0, 1),
    breaks = seq(0, 1, 0.2)
  ) +
  labs(
    x = "Individual ID",
    y = "Posterior probability of prey dominance",
    fill = "Prey"
  ) +
  theme_classic(base_size = 13) +
  theme(
    axis.text.x = element_text(angle = 0),
    legend.position = "top"
  )

print(grafico_dominancia) #mat supl

library(dplyr)

# Presa con mayor probabilidad posterior de dominancia por individuo
dominante_ind <- dominancia %>%
  group_by(Individual) %>%
  slice_max(P_dominant, n = 1, with_ties = FALSE) %>%
  ungroup()

dominante_ind

library(dplyr)
library(flextable)

tabla_supp <- dominante_ind %>%
  select(
    Individual,
    ID_DHGLM,
    Prey,
    P_dominant,
    Posterior_mean,
    Posterior_median,
    CI_lower,
    CI_upper
  ) %>%
  mutate(
    across(
      c(P_dominant, Posterior_mean, Posterior_median, CI_lower, CI_upper),
      ~ round(.x, 3)
    )
  )

tabla_ft <- flextable(tabla_supp) %>%
  autofit()

tabla_ft

save_as_docx(
  "Table SX" = tabla_ft,
  path = "Table_SX_prey_dominance.docx"
)

# 7. MATRIZ DE PROBABILIDADES DE PECES ----------------------

grafico_fish <- ggplot(
  tabla_comparaciones,
  aes(
    x = factor(ID_i, levels = 1:17),
    y = factor(ID_j, levels = 1:17),
    fill = P_Fish_i_greater_j
  )
) +
  geom_tile(color = "white") +
  scale_fill_gradient(
    low = "white",
    high = "#5B2A86",
    limits = c(0, 1)
  ) +
  coord_equal() +
  labs(
    x = "Individual i",
    y = "Individual j",
    fill = "P(Fish i > Fish j)"
  ) +
  theme_classic(base_size = 12) +
  theme(
    legend.position = "right"
  )

print(grafico_fish)

ggsave(
  filename = "grafico_fish.jpg",
  plot = grafico_fish,
  device = ragg::agg_jpeg,
  width = 9,
  height = 8,
  units = "in",
  dpi = 600,
  quality = 100,
  bg = "white")

dominancia %>%
  filter(Prey == "Fish") %>%
  arrange(desc(Posterior_mean)) %>%
  select(Individual, ID_DHGLM, Posterior_mean, Posterior_median, CI_lower, CI_upper)

####################
####################mismo orden que DHJLG

# ============================================================
# COMPOSICI?N DE DIETA - SIMMr
# Barras horizontales agrupadas
# Orden EXACTO de Figura 2A (DHGLMs)
# Dos versiones: con y sin medusas
# ============================================================
# 1. Orden original de Figura 2 (arriba hacia abajo)
orden_fig2 <- c(
  5, 16, 17, 3, 6, 11, 12, 4,
  2, 1, 14, 15, 8, 7, 10, 9
)

# 2. Preparar datos
# ID_DHGLM ya corresponde a los nuevos IDs (1 a 17)


dieta_medias$ID_DHGLM<-dieta_medias$ID_ord
dieta_plot <- dieta_medias %>%
  mutate(
    ID_DHGLM = as.integer(as.character(ID_DHGLM))
  ) %>%
  filter(ID_DHGLM %in% orden_fig2) %>%
  mutate(
    Individual = factor(
      ID_DHGLM,
      levels = rev(orden_fig2)
    ),
    Prey = factor(
      as.character(Prey),
      levels = c(
        "E.superba",
        "E.superba juv",
        "Fish",
        "Jellyfish"
      )
    )
  )

# Verificar los 16 individuos
stopifnot(
  setequal(unique(dieta_plot$ID_DHGLM), orden_fig2)
)

# 3. Colores
colores <- c(
  "E.superba" = "#F8766D",
  "E.superba juv" = "#7CAE00",
  "Fish" = "#00BFC4",
  "Jellyfish" = "#C77CFF"
)

etiquetas <- c(
  "E.superba" = "Adult krill",
  "E.superba juv" = "Juvenile krill",
  "Fish" = "Fish",
  "Jellyfish" = "Jellyfish"
)

# 4. Funci?n para generar gr?ficos
hacer_grafico <- function(datos, incluir_medusas = TRUE) {
  
  if (!incluir_medusas) {
    datos <- datos %>%
      filter(Prey != "Jellyfish") %>%
      mutate(Prey = droplevels(Prey))
  }
  
  ggplot(
    datos,
    aes(
      x = Individual,
      y = Mean_proportion,
      fill = Prey
    )
  ) +
    geom_col(
      position = position_dodge2(
        width = 0.8,
        preserve = "single",
        padding = 0.08
      ),
      width = 0.75
    ) +
    coord_flip() +
    scale_fill_manual(
      values = colores,
      labels = etiquetas,
      drop = TRUE
    ) +
    scale_y_continuous(
      limits = c(0, 0.55),
      breaks = seq(0, 0.5, 0.1),
      expand = expansion(mult = c(0, 0.02))
    ) +
    labs(
      x = "Individual ID",
      y = "Mean posterior proportion in diet",
      fill = NULL
    ) + 
    theme_classic(base_size = 13) +
    theme(
      legend.position = "top",
      legend.direction = "horizontal",
      axis.text.y = element_text(size = 11),
      axis.text.x = element_text(size = 10),
      axis.title = element_text(size = 12),
      panel.grid = element_blank()
    ) +
    guides(
      fill = guide_legend(nrow = 1)
    )
}

# ============================================================
# GR?FICO 1: CON MEDUSAS
# ============================================================

grafico_con_medusas <- hacer_grafico(
  dieta_plot,
  incluir_medusas = TRUE
)

print(grafico_con_medusas)

# ============================================================
# GR?FICO 2: SIN MEDUSAS
# ============================================================

grafico_sin_medusas <- hacer_grafico(
  dieta_plot,
  incluir_medusas = FALSE
)

print(grafico_sin_medusas)

