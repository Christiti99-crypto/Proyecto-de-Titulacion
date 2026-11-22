###################################################################################
###############          Score Riesgos - H2O GBM (COAC)             ###############
###############   Hiperparámetros optimizados vía Random Grid CV   ###############
###################################################################################

options(scipen = 999)

library(h2o)
library(data.table)
library(pROC)
library(here)

# Directorio de Trabajo
setwd(here())

# ── Utilidades ─────────────────────────────────────────────────────────────────
reemplazo_col <- function(dt, vars, valor){
    na.replace <- function(v, value = valor){ v[is.na(v)] <- value; v }
    for (i in vars)
        eval(parse(text = paste0("dt[, ", i, " := na.replace(", i, ")]")))
}

# ── Carga de datos ─────────────────────────────────────────────────────────────
load(here("BDD Inicial", "InfoModelamiento.RData"))
datos[, .N ,by = VarDep][order(VarDep)]
datos[, .N ,by = DEMANDA_CARTERA][order(DEMANDA_CARTERA)]



# ── Ingeniería de variables ────────────────────────────────────────────────────
datos[, ANTIGUEDAD_SF  := pmax(ANTIGUEDAD_OP_SBS, ANTIGUEDAD_OP_SC,
                               ANTIGUEDAD_TC_SBS, ANTIGUEDAD_TC_SC)]
datos[, ANTIGUEDAD_SCE := pmax(ANTIGUEDAD_OP_SBS, ANTIGUEDAD_OP_SC,
                               ANTIGUEDAD_TC_SBS, ANTIGUEDAD_TC_SC,
                               ANTIGUEDAD_OP_SICOM, ANTIGUEDAD_TC_SICOM)]

datos[, MAX_DVEN_SF_3M  := pmax(MAX_DVEN_SBS_OP_3M,  MAX_DVEN_SC_OP_3M,
                                MAX_DVEN_SBS_TC_3M,  MAX_DVEN_SC_TC_3M)]
datos[, MAX_DVEN_SF_12M := pmax(MAX_DVEN_SBS_OP_12M, MAX_DVEN_SC_OP_12M,
                                MAX_DVEN_SBS_TC_12M, MAX_DVEN_SC_TC_12M)]
datos[, MAX_DVEN_SCE_6M := pmax(MAX_DVEN_SBS_OP_6M,  MAX_DVEN_SC_OP_6M,
                                MAX_DVEN_SICOM_OP_6M, MAX_DVEN_OTROS_SIS_OP_6M,
                                MAX_DVEN_SBS_TC_6M,  MAX_DVEN_SC_TC_6M,
                                MAX_DVEN_SICOM_TC_6M, MAX_DVEN_OTROS_SIS_TC_6M)]
datos[, MAX_DVEN_SCE_12M := pmax(MAX_DVEN_SBS_OP_12M, MAX_DVEN_SC_OP_12M,
                                 MAX_DVEN_SICOM_OP_12M, MAX_DVEN_OTROS_SIS_OP_12M,
                                 MAX_DVEN_SBS_TC_12M,  MAX_DVEN_SC_TC_12M,
                                 MAX_DVEN_SICOM_TC_12M, MAX_DVEN_OTROS_SIS_TC_12M)]

datos[, M_SEGMENTO            := fifelse(MAX_DEMANDA_CASTIGO_36M == 0 &
                                             MAX_DVEN_SCE_12M <= 30, 1L, 0L)]
datos[, r_DEUDA_TOTAL_SF_12a24M := fifelse(DEUDA_TOTAL_SF_24M > 0,
                                           DEUDA_TOTAL_SF_12M / DEUDA_TOTAL_SF_24M, 0)]

datos[, NOPE_VENC_31AMAS_OP_12M := NOPE_VENC_31A90_OP_12M + NOPE_VENC_91A180_OP_12M +
          NOPE_VENC_181A360_OP_12M + NOPE_VENC_MAYOR360_OP_12M]

datos[, .N, by = ModVal]

# ── Analisis bivariado 

datos[VarDep %in% c(0,1), table(PROVINCIA, VarDep)]

datos[VarDep %in% c(0, 1),
      table(cut(EDAD,
                breaks = c(18, 25, 35, 45, 55, 65, Inf),
                labels = c("18-24", "25-34", "35-44", "45-54", "55-64", "65+"),
                right  = FALSE),
            VarDep)]

datos[VarDep %in% c(0,1), table(ESTADOCIVIL, VarDep)]

datos[, RANGO_MORA := cut(NUM_DIAS_MOROSIDAD_OP_M0,
                          breaks = c(-Inf, 0, 30, 60, 90, 120, 150, 180,
                                     210, 240, 270, 300, 330, 360, Inf),
                          labels = c("0", "1-30", "31-60", "61-90", "91-120",
                                     "121-150", "151-180", "181-210", "211-240",
                                     "241-270", "271-300", "301-330", "331-360",
                                     "360+"),
                          right = TRUE)]

datos[VarDep %in% c(0, 1), table(RANGO_MORA, VarDep)]



# ── Variables del modelo ───────────────────────────────────────────────────────
vars_modelo <- c("r_PROM_MAX_DVEN_SC_OP_3s12M",  # mora núcleo (SCE, 3-12M)
                 "MAX_DVEN_SF_3M",               # mora reciente SF
                 "MVALVEN_SCE_12M",              # monto vencido
                 "NOPE_APERT_SCE_12M",           # apetito de crédito / aperturas
                 "r_DEUDA_TOTAL_SCE_3a12M",      # nivel de endeudamiento SCE
                 "NOPE_VENC_31AMAS_OP_12M",      # conteo de operaciones vencidas 12M
                 "ANTIGUEDAD_SF",                # antigüedad en el SF
                 "NOPE_VENC_91AMAS_OP_36M",      # severidad/cronicidad de mora (91+ días, 36M)
                 "r_DEUDA_TOTAL_SF_12a24M",      # tendencia de endeudamiento SF
                 "MAX_DVEN_SCE_36M")             # peor mora histórica SCE (largo plazo)

target <- "VarDep"

# ── Muestras (distribución natural de clases, sin rebalanceo) ──────────────────
mod <- datos[ModVal == 0 & VarDep %in% c(0L, 1L)]
val <- datos[ModVal == 1 & VarDep %in% c(0L, 1L)]

datos[,table(ModVal, VarDep)]

mod[, .N, by = VarDep]   # verificar proporción natural (modelamiento)
val[, .N, by = VarDep]   # verificar proporción natural (validación)


# 1) Correlación dentro de la familia de mora (para no duplicar info)
cor(mod[, .(r_PROM_MAX_DVEN_SC_OP_3s12M,  # mora núcleo (SCE, 3-12M)
            MAX_DVEN_SF_3M,               # mora reciente SF
            MVALVEN_SCE_12M,              # monto vencido
            NOPE_APERT_SCE_12M,           # apetito de crédito / aperturas
            r_DEUDA_TOTAL_SCE_3a12M,      # nivel de endeudamiento SCE
            NOPE_VENC_31AMAS_OP_12M,      # conteo de operaciones vencidas 12M
            ANTIGUEDAD_SF,                # antigüedad en el SF
            NOPE_VENC_91AMAS_OP_36M,      # severidad/cronicidad de mora (91+ días, 36M)
            r_DEUDA_TOTAL_SF_12a24M,      # tendencia de endeudamiento SF
            MAX_DVEN_SCE_36M)], use = "pairwise.complete.obs")

# 2) Cruzar esta importancia con el IV/KS que ya calculaste
#    (que la selección no dependa solo del GBM)

# ── H2O: inicio y conversión ───────────────────────────────────────────────────
h2o.init(ip = "localhost", nthreads = -1, max_mem_size = "8G")
h2o.no_progress()

cols_train <- c(target, vars_modelo)
train_h2o  <- as.h2o(mod[, ..cols_train])
val_h2o    <- as.h2o(val[,  ..cols_train])

train_h2o[, target] <- h2o.asfactor(train_h2o[, target])
val_h2o[,   target] <- h2o.asfactor(val_h2o[,   target])

###################################################################################
###############        OPTIMIZACIÓN DE HIPERPARÁMETROS              ###############
###############     Random Grid Search + Validación Cruzada        ###############
###################################################################################
# La afinación se hace SOLO con CV sobre train_h2o; val_h2o queda intacta como
# prueba final (held-out), para evitar fuga de información hacia la selección.

# ── Rejilla de búsqueda ────────────────────────────────────────────────────────
hyper_params <- list(
    max_depth       = c(2, 3, 4, 5),
    min_rows        = c(50, 100, 300, 500, 900),
    learn_rate      = c(0.01, 0.02, 0.05),
    sample_rate     = c(0.6, 0.8, 1.0),
    col_sample_rate = c(0.6, 0.8, 1.0)
)

# ── Estrategia: aleatoria (60 modelos máx. o 30 min) ───────────────────────────
search_criteria <- list(
    strategy         = "RandomDiscrete",
    max_models       = 60,
    max_runtime_secs = 1800,
    seed             = 12345
)

# ── Grid ───────────────────────────────────────────────────────────────────────
gbm_grid <- h2o.grid(
    algorithm           = "gbm",
    grid_id             = "gbm_coac_grid",
    x                   = vars_modelo,
    y                   = target,
    training_frame      = train_h2o,
    distribution        = "bernoulli",
    balance_classes     = FALSE,          # sin rebalanceo: prevalencia real
    ntrees              = 500,            # tope alto; early stopping decide cuántos usa
    nfolds              = 5,
    fold_assignment     = "Stratified",
    stopping_rounds     = 20,
    stopping_metric     = "AUC",
    stopping_tolerance  = 1e-4,
    score_tree_interval = 5,
    seed                = 58963,
    hyper_params        = hyper_params,
    search_criteria     = search_criteria
)

# ── Ranking de modelos por AUC de validación cruzada ───────────────────────────
grid_perf <- h2o.getGrid(grid_id = "gbm_coac_grid", sort_by = "auc", decreasing = TRUE)
print(grid_perf)

# ── Mejor modelo ───────────────────────────────────────────────────────────────
best_gbm <- h2o.getModel(grid_perf@model_ids[[1]])
h2o.saveModel(best_gbm, path = here("Modelos"), force = TRUE)   # persistir el ganador

# ── Diagnóstico del ganador ────────────────────────────────────────────────────
cat("\nAUC (CV, selección):     ", round(h2o.auc(best_gbm, xval = TRUE), 4), "\n")
cat("AUC (validación held-out):", round(h2o.auc(h2o.performance(best_gbm, newdata = val_h2o)), 4), "\n\n")

# Hiperparámetros ganadores + nº real de árboles tras early stopping
print(best_gbm@parameters[c("max_depth","min_rows","learn_rate",
                            "sample_rate","col_sample_rate")])
cat("Árboles usados:", best_gbm@model$model_summary$number_of_trees, "\n")

h2o.varimp_plot(best_gbm, num_of_features = length(vars_modelo))
as.data.table(h2o.varimp(best_gbm))[order(-percentage)]

# ── Función de scoring (rango_score + predicción) ─────────────────────────────
rango_score <- function(score_vec){
    n   <- length(score_vec)
    res <- data.table(id = seq_len(n), val = score_vec)
    res <- res[order(-val)]
    res[, rango := cut(.I, breaks = round(seq(0, n, length.out = 11), 0),
                       labels = 1:10)]
    res[order(id), as.numeric(rango)]
}

predict_gbm_h2o <- function(modelo, datos_dt, vars, target_col = "VarDep"){
    cols_in  <- c(target_col, vars)
    frame_h2 <- as.h2o(datos_dt[, ..cols_in])
    frame_h2[, target_col] <- h2o.asfactor(frame_h2[, target_col])
    
    preds     <- as.data.table(h2o.predict(modelo, frame_h2))
    score_vec <- as.integer(round(1000 * (1 - preds$p1)))
    
    data.table(
        VarDep = datos_dt[[target_col]],
        Score  = score_vec,
        Rango  = rango_score(score_vec)
    )
}

# ── Evaluación sobre modelamiento y validación completos ──────────────────────
mod_full <- datos[ModVal == 0 & VarDep %in% c(0L,1L,2L,3L,4L,5L)]
val_full <- datos[ModVal == 1 & VarDep %in% c(0L,1L,2L,3L,4L,5L)]

mod_gbm <- predict_gbm_h2o(best_gbm, mod_full, vars_modelo)
val_gbm <- predict_gbm_h2o(best_gbm, val_full, vars_modelo)

# Rangos – modelamiento
mod_gbm[, .(Min = min(Score), Max = max(Score)), by = Rango][order(Rango)]
mod_gbm[, table(Rango, VarDep)]

# Rangos – validación
val_gbm[, .(Min = min(Score), Max = max(Score)), by = Rango][order(Rango)]
val_gbm[, table(Rango, VarDep)]

# ── Curva ROC ─────────────────────────────────────────────────────────────────
roc_mod <- roc(mod_gbm$VarDep, mod_gbm$Score, auc = TRUE, ci = TRUE)
roc_val <- roc(val_gbm$VarDep, val_gbm$Score, auc = TRUE, ci = TRUE)
plot(roc_mod, col = "blue", legacy.axes = TRUE,
     xlab = "1 - Especificidad", ylab = "Sensibilidad",
     main = "Curva ROC - GBM COAC")
plot(roc_val, col = "red", add = TRUE)
legend("bottomright",
       legend = c("Modelamiento", "Validación"),
       col = c("blue", "red"), lwd = 1.5)

# ── Matriz de confusión y accuracy (validación) ───────────────────────────────
perf_val <- h2o.performance(best_gbm, newdata = val_h2o)

h2o.confusionMatrix(perf_val)              # matriz de confusión (umbral óptimo F1)
h2o.accuracy(perf_val,
             thresholds = h2o.find_threshold_by_max_metric(perf_val, "f1"))


h2o.shutdown(prompt = FALSE)