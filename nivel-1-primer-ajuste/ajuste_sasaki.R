# =============================================================================
# NIVEL 1 · Mi primer ajuste bayesiano con mapbayr
# =============================================================================
# Modelo: linezolid, Sasaki et al. 2011 (1 compartimento).
#   Sasaki T, Takane H, Ogawa K, et al. Antimicrob Agents Chemother.
#   2011;55(5):1867-73.
#
# El paciente de este fichero es INVENTADO. Para un paciente real, copia este
# fichero a una carpeta de tu ordenador fuera del repositorio y cambia allí
# los datos del bloque 2. Los datos reales nunca se suben a GitHub.
#
# Uso docente y de investigación. No es una herramienta para decisiones
# clínicas: compara siempre con un programa validado.
#
# Cómo usarlo: ábrelo en RStudio y ejecútalo línea a línea con Cmd + Intro
# (Ctrl + Intro en Windows), mirando qué sale en cada paso.
# =============================================================================

library(mrgsolve)   # la calculadora: simula la curva de concentraciones
library(mapbayr)    # el buscador: hace el ajuste bayesiano


# ---- 1. EL MODELO ------------------------------------------------------------
# El modelo se escribe como texto y mrgsolve lo convierte en un programa.
# Cada bloque empieza por $ y tiene una función:
#
# @annotated: permite escribir una descripción después de los dos puntos
#   (nombre : valor : descripción). La descripción es solo para leerla.
#
# $PARAM, ETA1 y ETA2: valen 0 por defecto. Al hacer el MAP, mapbayr calcula
#   los valores de ETA que minimizan la función objetivo. ETA1 corresponde a CL
#   y ETA2 a V porque así lo hemos escrito en las ecuaciones de $MAIN que
#   calculan los parámetros individuales.
#
# $PARAM @covariates: valores por defecto de las covariables, que el modelo
#   usa si no se indican las del paciente. Suelen ser la mediana de la
#   población del estudio, de modo que, sin covariables del paciente, se
#   obtiene el paciente típico: el que tiene el valor central de cada una.
#
# $OMEGA: varianza de cada ETA. Se aproxima así: OMEGA = (desviación de ETA)^2
#   ≈ CV^2.
#
# $SIGMA: varianzas del error residual. Hay cuatro modelos de error:
#   Aditivo:      DV = CP + EPS(1)
#   Proporcional: DV = CP * (1 + EPS(1))
#   Combinado:    DV = CP * (1 + EPS(1)) + EPS(2)
#   Exponencial:  DV = CP * exp(EPS(1))
#   La primera SIGMA es la varianza de EPS(1) y la segunda la de EPS(2). Lo que
#   hace que una sea proporcional y otra aditiva es cómo está escrita la
#   fórmula en $TABLE: EPS(1) multiplica a CP (proporcional) y EPS(2) se suma
#   (aditivo). mapbayr asume siempre el error combinado, en ese orden
#   (proporcional y luego aditivo); por eso, si el modelo solo tiene error
#   aditivo, basta con poner a 0 la primera SIGMA.
#
# $CMT: define los compartimentos. Llamamos CENT al compartimento central,
#   aunque podría tener cualquier otro nombre. [ADM, OBS] son etiquetas para
#   mapbayr: ADM indica que ahí entra la dosis y OBS que ahí se mide el nivel.
#   Gracias a ellas, adm_rows() y obs_rows() saben qué compartimento poner sin
#   que haya que indicarlo.
#
# $MAIN: con las ETA del paciente (las del MAP), calcula sus parámetros PK.
#   "double" crea una variable con decimales y pow(a, b) es a elevado a b.
#   CL individual = CL típico x exp(ETA), y el CL típico de este paciente se
#   calcula con el modelo de covariables. ETA1 es la del paciente y ETA(1) la
#   de la población; se suman para poder usar el mismo modelo en los dos casos,
#   aunque en cada uso una de ellas vale 0.
#
# $ODE: ecuación cinética del compartimento central, dQ/dt = -kel * Q, con
#   kel = CL / V. A partir de ella, mrgsolve calcula paso a paso cómo varía la
#   cantidad en el compartimento con el tiempo.
#
# $TABLE: con la cantidad en el compartimento central que ha calculado $ODE en
#   cada momento, calcula la concentración predicha dividiendo por el volumen
#   (CP). Después, el modelo de error relaciona la concentración predicha con
#   la observada (DV).
#
# $CAPTURE DV CP CL V: columnas que queremos ver en los resultados: el nivel
#   simulado con su error (DV), la concentración predicha (CP) y los
#   parámetros del paciente (CL y V).

codigo <- '
$PARAM @annotated
TVCL : 2.85 : Aclaramiento del paciente típico (L/h)
TVV  : 33.6 : Volumen del paciente típico (L)
ETA1 : 0    : Desviación de la paciente en CL
ETA2 : 0    : Desviación de la paciente en V

$PARAM @annotated @covariates
CLCR : 60.9 : Aclaramiento de creatinina, Cockcroft-Gault (mL/min)
WT   : 57.9 : Peso (kg)

$OMEGA
0.123904   // variabilidad de CL: CV 35,2 % al cuadrado
0.094864   // variabilidad de V:  CV 30,8 % al cuadrado

$SIGMA
0          // error proporcional: este modelo no tiene
2.0449     // error aditivo: 1,43 mg/L al cuadrado

$CMT @annotated
CENT : Compartimento central (mg) [ADM, OBS]

$MAIN
double CL = TVCL * pow(CLCR / 60.9, 0.618) * exp(ETA1 + ETA(1));
double V  = TVV  * (WT / 57.9)             * exp(ETA2 + ETA(2));

$ODE
dxdt_CENT = -CL / V * CENT;

$TABLE
double CP = CENT / V;
double DV = CP * (1 + EPS(1)) + EPS(2);

$CAPTURE DV CP CL V
'

mod <- mcode("sasaki", codigo)   # compila el modelo (tarda unos segundos)


# ---- 2. LOS DATOS DEL PACIENTE (inventado) ---------------------------------------
# Varón de 75 kg con un aclaramiento de creatinina de 90 mL/min.
# Linezolid 600 mg cada 12 h en perfusión de 1 h; la primera dosis es la hora 0.
# Dos niveles: un valle a las 35,5 h y otro a las 38 h.
#
# Dosis: time = hora de la primera dosis (h); amt = mg por dosis;
#   rate = mg/h (dosis / duración de la perfusión); ii = intervalo entre dosis
#   (h); addl = dosis adicionales tras la primera (1 + 3 = 4 dosis: 0, 12, 24
#   y 36 h).
# Niveles: time = horas de extracción desde la primera dosis;
#   DV = concentraciones medidas (mg/L), en el mismo orden que time.
# Covariables: se escriben una sola vez aquí y se usan también en el bloque 4.

clcr <- 90   # aclaramiento de creatinina, Cockcroft-Gault (mL/min)
peso <- 75   # peso real (kg)

paciente <- mod |>
  adm_rows(time = 0, amt = 600, rate = 600, ii = 12, addl = 3) |>  # 4 dosis
  obs_rows(time = c(35.5, 38), DV = c(10.4, 21.2)) |>              # 2 niveles
  add_covariates(CLCR = clcr, WT = peso)

# La tabla que ha construido mapbayr con esos datos. Fíjate en las columnas
# evid, mdv, cmt y rate: es la tabla que en el nivel 3 rellenarás tú a mano.
get_data(paciente)


# ---- 3. EL AJUSTE BAYESIANO ----------------------------------------------------
# mapbayest() busca los valores de la paciente que mejor explican sus niveles
# sin alejarse más de lo razonable del paciente típico.

est <- mapbayest(paciente)
print(est)

# Columnas del resultado:
# ID: el paciente (siempre 1).
# time: hora del registro, en horas desde la primera dosis.
# evid: tipo de fila: 1 es una dosis y 0 un nivel.
# cmt: compartimento donde entra la dosis o donde se mide el nivel (aquí, 1).
# amt: dosis en mg (0 en las filas de nivel).
# mdv: 1 si la fila no tiene un nivel para el ajuste (dosis) y 0 si lo tiene.
# addl: dosis adicionales que genera la fila (3 en la fila de dosis).
# ii: intervalo entre esas dosis (12 h).
# rate: velocidad de perfusión en mg/h.
# DV: nivel medido en mg/L (NA o 0 en la fila de dosis).
# IPRED: concentración predicha para esta paciente, con sus ETA del MAP. Es la
#   que tiene que quedar cerca de DV.
# PRED: concentración predicha para el paciente típico con sus covariables
#   (ETA = 0). Es la predicción a priori, la poblacional del PKS.
# CP: concentración calculada en $TABLE; en las filas de nivel coincide con
#   IPRED.
# CL y V: aclaramiento (L/h) y volumen (L) de la paciente.
# CLCR y WT: las covariables introducidas, repetidas en cada fila.
# ETA1 y ETA2: ETA del MAP para CL y V, repetidas en cada fila; son las mismas
#   que da get_eta(est).


# ---- 4. LOS RESULTADOS ---------------------------------------------------------
# 4.1 La curva: paciente típico (antes de ver los niveles) y la del paciente
#     ajustado, con sus niveles.
plot(est)

# 4.2 Cuánto se aparta de lo típico. Parámetro = típico x exp(ETA):
#     ETA = 0,20 -> exp(0,20) = 1,22 -> un 22 % más alto.
get_eta(est)

# 4.3 Sus parámetros y su semivida
cl <- get_param(est, "CL")   # aclaramiento (L/h)
v  <- get_param(est, "V")    # volumen (L)
semivida <- log(2) * v / cl  # horas
c(CL = cl, V = v, semivida = semivida)

# 4.4 Qué pasaría con una pauta: se simula hasta el estado estacionario con sus
#     parámetros y se miran el valle (Cmin) y el AUC.
dosis     <- 600   # mg
intervalo <- 12    # h
perfusion <- 1     # h
dias      <- 14    # días simulados (de sobra para llegar al estado estacionario)
cmi       <- 2     # mg/L

mod_paciente <- mod |>
  param(as.list(get_eta(est))) |>   # pone sus ETA
  param(CLCR = clcr, WT = peso) |>  # sus covariables (las del bloque 2)
  zero_re()                         # quita el azar: su curva media

sim <- mod_paciente |>
  ev(amt = dosis, rate = dosis / perfusion, ii = intervalo,
     addl = dias * 24 / intervalo - 1) |>
  mrgsim(end = dias * 24, delta = 0.1) |>
  as.data.frame()

valle <- tail(sim$CP, 1)                     # Cmin: justo antes de la siguiente dosis
auc24 <- dosis * 24 / intervalo / cl        # en un modelo lineal: dosis diaria / CL
cat(sprintf("Cmin: %.1f mg/L | AUC24: %.0f mg·h/L | AUC24/CMI: %.0f\n",
            valle, auc24, auc24 / cmi))

plot(sim$time, sim$CP, type = "l",
     xlab = "Horas desde la primera dosis", ylab = "Linezolid (mg/L)")
abline(h = c(2, 7), lty = 2, col = "darkgreen")   # Cmin objetivo 2-7 mg/L
