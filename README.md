# Farmacometría con R

Aprendizaje de farmacocinética poblacional y estimación bayesiana (MAP) con [mrgsolve](https://mrgsolve.org) y [mapbayr](https://github.com/FelicienLL/mapbayr), por niveles. Cada nivel funciona solo y añade una cosa al anterior.

César Lasso de la Vega de Zarandieta · Farmacia Hospitalaria

## Niveles

1. [**Primer ajuste bayesiano**](nivel-1-primer-ajuste): un solo script con el modelo de Sasaki para linezolid. Modelo, datos, ajuste y resultados, de arriba abajo.
2. **Probar pautas** (próximamente): buscar la dosis y comparar pautas con los parámetros del paciente.
3. **Separar modelo y datos** (próximamente): el modelo en su fichero, los datos en una tabla que se rellena a mano y un segundo modelo.
4. **Biblioteca de modelos** (próximamente): modelos publicados, con su cita y su comprobación.

## Reglas del repositorio

- **Nunca hay datos de pacientes reales.** Los ejemplos son inventados. Para un caso real, el script se copia a una carpeta fuera del repositorio y los datos se cambian allí.
- **Uso docente y de investigación.** No son herramientas validadas para decisiones clínicas: compara siempre con un programa validado.
- Los modelos son implementaciones propias de modelos publicados: cada uno lleva su cita. Si encuentras un error, abre una *issue*.

## Licencia

Código bajo licencia MIT (ver [LICENSE](LICENSE)).
