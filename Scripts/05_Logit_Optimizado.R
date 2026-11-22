###################################################################################
###############          Score Riesgos - H2O LOGIT (COAC)           ###############
###############        Regresión logística (GLM binomial)           ###############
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

# ── Variables del modelo (mismas 10 que el GBM) ────────────────────────────────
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

datos[, table(ModVal, VarDep)]

mod[, .N, by = VarDep]   # verificar proporción natural (modelamiento)
val[, .N, by = VarDep]   # verificar proporción natural (validación)

# ── H2O: inicio y conversión ───────────────────────────────────────────────────
h2o.init(ip = "localhost", nthreads = -1, max_mem_size = "4G")
h2o.no_progress()

cols_train <- c(target, vars_modelo)
train_h2o  <- as.h2o(mod[, ..cols_train])
val_h2o    <- as.h2o(val[,  ..cols_train])

train_h2o[, target] <- h2o.asfactor(train_h2o[, target])
val_h2o[,   target] <- h2o.asfactor(val_h2o[,   target])

###################################################################################
###############        REGRESIÓN LOGÍSTICA (GLM binomial)          ###############
###################################################################################
# Logit clásico (MLE, sin regularización): lambda = 0 permite obtener coeficientes,
# errores estándar, z y p-values interpretables, como en un scorecard tradicional.
# A diferencia del GBM, el GLM no maneja NA de forma nativa -> imputación por media.

my_glm <- h2o.glm(
    x                        = vars_modelo,
    y                        = target,
    model_id                 = "GLM_COAC",
    training_frame           = train_h2o,
    validation_frame         = val_h2o,
    family                   = "binomial",
    link                     = "logit",
    solver                   = "IRLSM",
    lambda                   = 0,             # logit clásico (sin regularización)
    compute_p_values         = TRUE,          # z-values y p-values (requiere lambda=0)
    remove_collinear_columns = TRUE,          # exigido por compute_p_values
    standardize              = TRUE,          # coef. estandarizados para comparar magnitud
    balance_classes          = FALSE,         # sin rebalanceo: prevalencia real
    missing_values_handling  = "MeanImputation",
    nfolds                   = 5,
    fold_assignment          = "Stratified",
    keep_cross_validation_predictions = TRUE,
    seed                     = 12345
)

# ── Diagnóstico del modelo ─────────────────────────────────────────────────────
print(my_glm)

# Tabla de coeficientes: signo, magnitud y significancia (escala original + estandarizada)
coef_tbl <- as.data.table(my_glm@model$coefficients_table)
print(coef_tbl)

# Odds ratio = exp(coef) sobre las variables (excluye intercepto)
coef_tbl[names != "Intercept",
         .(names, coefficients,
           odds_ratio = round(exp(coefficients), 4),
           z_value, p_value,
           signif = fifelse(p_value < 0.001, "***",
                            fifelse(p_value < 0.01,  "**",
                                    fifelse(p_value < 0.05,  "*",
                                            fifelse(p_value < 0.10,  ".", " ")))))][order(p_value)]

# Importancia por coeficiente estandarizado
h2o.std_coef_plot(my_glm)

# AUC: validación cruzada (entrenamiento) vs. validación held-out
cat("\nAUC (CV):                 ", round(h2o.auc(my_glm, xval = TRUE), 4), "\n")
cat("AUC (validación held-out):", round(h2o.auc(h2o.performance(my_glm, newdata = val_h2o)), 4), "\n\n")

h2o.saveModel(my_glm, path = here("Modelos"), force = TRUE)   # persistir el modelo

# ── Función de scoring (rango_score + predicción) ─────────────────────────────
rango_score <- function(score_vec){
    n   <- length(score_vec)
    res <- data.table(id = seq_len(n), val = score_vec)
    res <- res[order(-val)]
    res[, rango := cut(.I, breaks = round(seq(0, n, length.out = 11), 0),
                       labels = 1:10)]
    res[order(id), as.numeric(rango)]
}

predict_score_h2o <- function(modelo, datos_dt, vars, target_col = "VarDep"){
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

mod_glm <- predict_score_h2o(my_glm, mod_full, vars_modelo)
val_glm <- predict_score_h2o(my_glm, val_full, vars_modelo)

# Rangos – modelamiento
mod_glm[, .(Min = min(Score), Max = max(Score)), by = Rango][order(Rango)]
mod_glm[, table(Rango, VarDep)]

# Rangos – validación
val_glm[, .(Min = min(Score), Max = max(Score)), by = Rango][order(Rango)]
val_glm[, table(Rango, VarDep)]

# ── Curva ROC (solo VarDep 0/1 para AUC binario limpio) ───────────────────────

roc_mod_dt <- mod_glm[VarDep %in% c(0L, 1L)]
roc_val_dt <- val_glm[VarDep %in% c(0L, 1L)]
roc_mod <- roc(roc_mod_dt$VarDep, roc_mod_dt$Score,
               levels = c(0, 1), direction = ">", auc = TRUE, ci = TRUE)
roc_val <- roc(roc_val_dt$VarDep, roc_val_dt$Score,
               levels = c(0, 1), direction = ">", auc = TRUE, ci = TRUE)
plot(roc_mod, col = "blue", legacy.axes = TRUE,
     xlab = "1 - Especificidad", ylab = "Sensibilidad",
     main = "Curva ROC - Logit COAC")
plot(roc_val, col = "red", add = TRUE)
legend("bottomright",
       legend = c("Modelamiento", "Validación"),
       col = c("blue", "red"), lwd = 1.5)

# ── Matriz de confusión y accuracy (validación) ───────────────────────────────
perf_val_glm <- h2o.performance(my_glm, newdata = val_h2o)

h2o.confusionMatrix(perf_val_glm)              # umbral óptimo F1
h2o.accuracy(perf_val_glm,
             thresholds = h2o.find_threshold_by_max_metric(perf_val_glm, "f1"))

h2o.shutdown(prompt = FALSE)