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
# Cada bloque empieza por $ y tiene una función.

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

paciente <- mod |>
  adm_rows(time = 0, amt = 600, rate = 600, ii = 12, addl = 3) |>  # 4 dosis
  obs_rows(time = c(35.5, 38), DV = c(10.4, 21.2)) |>              # 2 niveles
  add_covariates(CLCR = 90, WT = 75)

# La tabla que ha construido mapbayr con esos datos. Fíjate en las columnas
# evid, mdv, cmt y rate: es la tabla que en el nivel 3 rellenarás tú a mano.
get_data(paciente)


# ---- 3. EL AJUSTE BAYESIANO ----------------------------------------------------
# mapbayest() busca los valores de la paciente que mejor explican sus niveles
# sin alejarse más de lo razonable del paciente típico.

est <- mapbayest(paciente)
print(est)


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

# 4.4 Qué pasaría con una pauta: se simula hasta el equilibrio con sus
#     parámetros y se mira el valle y el AUC.
dosis     <- 600   # mg
intervalo <- 12    # h
perfusion <- 1     # h
dias      <- 14
cmi       <- 2     # mg/L

mod_paciente <- mod |>
  param(as.list(get_eta(est))) |>   # pone sus ETA
  param(CLCR = 90, WT = 75) |>      # sus covariables
  zero_re()                         # quita el azar: su curva media

sim <- mod_paciente |>
  ev(amt = dosis, rate = dosis / perfusion, ii = intervalo,
     addl = dias * 24 / intervalo - 1) |>
  mrgsim(end = dias * 24, delta = 0.1) |>
  as.data.frame()

valle <- tail(sim$CP, 1)                     # justo antes de la siguiente dosis
auc24 <- dosis * 24 / intervalo / cl        # en un modelo lineal: dosis diaria / CL
cat(sprintf("Valle: %.1f mg/L | AUC24: %.0f mg·h/L | AUC24/CMI: %.0f\n",
            valle, auc24, auc24 / cmi))

plot(sim$time, sim$CP, type = "l",
     xlab = "Horas desde la primera dosis", ylab = "Linezolid (mg/L)")
abline(h = c(2, 7), lty = 2, col = "darkgreen")   # valle objetivo 2-7 mg/L
