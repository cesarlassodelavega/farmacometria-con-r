# Nivel 1 · Mi primer ajuste bayesiano

Un solo script, [`ajuste_sasaki.R`](ajuste_sasaki.R), que hace de principio a fin lo mismo que el PKS: con un modelo, las dosis y los niveles de un paciente, calcula sus parámetros y qué pasaría con una pauta.

> El paciente es **inventado**. Para un paciente real, copia el script a una carpeta de tu ordenador fuera del repositorio y cambia allí los datos. Uso docente y de investigación: no para decisiones clínicas.

## La idea en un minuto

- **mrgsolve es la calculadora.** Con un modelo, unas dosis y los datos del paciente, calcula la curva de concentraciones.
- **mapbayr es el buscador.** Prueba valores para la paciente, le pide la curva a mrgsolve, la compara con los niveles y se queda con los que mejor encajan sin alejarse demasiado de lo típico.

## Antes de empezar (una sola vez)

1. En el Mac, la aplicación Terminal: `xcode-select --install` (mrgsolve compila los modelos y necesita estas herramientas).
2. En RStudio: `install.packages(c("mrgsolve", "mapbayr"))`.

## Cómo usarlo

Abre el script en RStudio y ejecútalo **línea a línea** con Cmd + Intro. Después de cada bloque, mira qué ha salido en la consola o en la pestaña Plots.

## El script, bloque a bloque

### 1. El modelo

El modelo es la "receta" de cómo se mueve el fármaco por el cuerpo. Se escribe como texto, en bloques que empiezan por `$`:

- **$PARAM**: los valores del paciente típico (TVCL, TVV) y los ETA, que empiezan en 0 y que rellenará mapbayr con los de la paciente.
- **$PARAM @covariates**: los datos del paciente que usa el modelo (aclaramiento de creatinina y peso). Los valores de aquí no importan: se sustituyen por los del paciente.
- **$OMEGA**: cuánto varían los pacientes entre sí, como varianza (el CV al cuadrado).
- **$SIGMA**: el error de las mediciones, también como varianza: primero el proporcional y después el aditivo.
- **$CMT**: el compartimento. `[ADM, OBS]` dice que ahí entra la dosis y ahí se mide el nivel.
- **$MAIN**: los parámetros del paciente: valor típico x efecto de sus covariables x su desviación.
- **$ODE**: la ecuación: cada hora sale la fracción CL/V de lo que hay.
- **$TABLE** y **$CAPTURE**: la concentración y lo que queremos ver en los resultados.

`mcode()` lo compila. Tarda unos segundos la primera vez.

### 2. Los datos del paciente

Tres funciones de mapbayr construyen la tabla:

- `adm_rows()`: las dosis. `amt = 600` mg, `rate = 600` mg/h (600 mg en 1 h), `ii = 12` h entre dosis y `addl = 3` dosis más después de la primera: 4 en total.
- `obs_rows()`: los niveles: a qué hora (`time`) y cuánto (`DV`, en mg/L).
- `add_covariates()`: el aclaramiento de creatinina y el peso.

El símbolo `|>` pasa el resultado de una línea a la siguiente: "coge el modelo, añádele las dosis, luego los niveles, luego las covariables".

`get_data()` enseña la tabla que ha construido mapbayr. Mírala bien: tiene las columnas `evid` (1 dosis, 0 nivel), `mdv` (0 en los niveles), `cmt` y `rate`. En el nivel 3 la rellenarás tú.

### 3. El ajuste

`mapbayest()` hace todo el ajuste en una línea. Para cada prueba suma dos castigos: lo lejos que queda la curva de los niveles (pesado por SIGMA) y lo lejos que quedan los ETA de 0 (pesado por OMEGA). Se queda con la combinación que da la suma más pequeña. Es el MAP bayesiano, lo mismo que hace el PKS.

### 4. Los resultados

- `plot(est)`: la curva del paciente ajustado y la del paciente típico, con los niveles. La ajustada tiene que pasar cerca de los puntos.
- `get_eta(est)`: cuánto se aparta de lo típico. Parámetro = típico x exp(ETA).
- `get_param(est, "CL")` y `get_param(est, "V")`: su aclaramiento y su volumen. Con ellos, la semivida = ln(2) x V / CL.
- **Simular una pauta:** se ponen sus ETA y sus covariables en el modelo (`param()`), se quita el azar (`zero_re()`), se crean las dosis con `ev()` y se simula 14 días con `mrgsim()`. El valle es la concentración al final del último intervalo. Como el modelo es lineal, el AUC24 en equilibrio es la dosis diaria entre CL.

## Prueba a cambiar cosas

1. **Sube el primer nivel** de 10,4 a 14 y vuelve a ejecutar desde el bloque 2. ¿Qué pasa con el ETA de CL y con el valle?
2. **Quita el segundo nivel** (deja `time = 35.5, DV = 10.4`). ¿Cambian mucho los parámetros con un solo nivel?
3. **Cambia la pauta** del bloque 4.4 a 600 mg cada 24 h. ¿Queda el valle entre 2 y 7?

## Cómo comprobarlo con el PKS

Mete el mismo paciente en el PKS con el modelo de Sasaki y compara:

- la predicción del paciente típico en cada nivel;
- CL y V del paciente ajustado;
- el valle con la misma pauta.

Diferencias pequeñas son normales, porque cada programa busca de una forma. Si salen grandes, revisa primero las horas y cómo calcula el PKS el aclaramiento de creatinina.
