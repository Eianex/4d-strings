# W real bajo 0D0A9B9832EE y 0EF54B38C4FD: cúbicos y cuárticos exactos, ceros exactos, y los puntos rehechos

`opus-5.5-high`, tarea real-w, 2026-12-26. IDs R7776 a R7789, solo propuestas. Base: `local-wide2-chosen` @ 6090f208 con `model/opus-5.5-high` @ 04e16d1d fusionado. Un solo código salvo donde se diga.

**Este archivo contiene por ahora solo el criterio, escrito y subido antes de calcular. El resultado irá encima; el criterio no se moverá.**

# Criterio, escrito y subido antes de calcular

## Pregunta

Los puntos de `local-wide2-chosen` son ceros de un W cuyos coeficientes están todos sorteados. ¿Siguen siendo ceros, se mueven o mueren cuando los coeficientes cúbicos y cuárticos son los de la cuerda y se quitan los monomios que las reglas exactas anulan? ¿Cuántas de las 13 comprobaciones reproduce entonces el mejor punto de cada contenido, con cuántos números elegidos?

Orden: 0D0A9B9832EE (carácter 41) entero primero; después 0EF54B38C4FD (carácter 16).

## Qué se calcula y con qué

- **Coeficientes.** W = g Σ C φ³ + g² √α′ Σ λ φ⁴ + …, campos canónicos en el punto racional, como en `higher-couplings` (R7230-R7234). Programas ya existentes, sin tocarlos: `higher_couplings_amplitude.Amplitude` (cúbicos; cuárticos con 0 y 2 campos de giro), `twist_phase.Four` con la forma `twist_phase.Form` (cuatro campos de giro, signo fijado por el polo del vector sin masa, R7620), `higher_couplings_run.Ward` (identidad gauge), `e16b_couplings_zeros.Closure` (regla de imágenes, 0 y 2 campos de giro) y `twist_phase_zeros.Levels` (sumas de niveles, 4 campos de giro).
- **Todos** los cúbicos y cuárticos permitidos del contenido (con campos con carga también: hacen falta para la identidad gauge y para las masas y Yukawas), no solo los del carácter.
- **Paso a las etiquetas de `wide2-chosen`.** Los campos de la amplitud se identifican con las componentes (multiplete, componente) de `allorders_labels.py` por sector y cargas. Las fases relativas dentro de cada multiplete oculto se fijan igualando los operadores de subida de las dos descripciones; queda una fase por multiplete, que no cambia ninguna cantidad física. En las etiquetas, el coeficiente de cada producto de multipletes es un vector sobre sus invariantes ocultos: se resuelve por mínimos cuadrados a partir de los valores exactos de todos sus monomios de componentes.
- **Campos con carga.** Las etiquetas llevan solo el peso más alto del Modelo Estándar. El coeficiente de una entrada de masa o de Yukawa es el del monomio de componentes de un patrón fijo por tipo de entrada (el mismo para toda la matriz), con las fases de las componentes fijadas por los generadores de la propia amplitud. Si esto no cierra para algún tipo de entrada, esa entrada sigue sorteada y se dice.
- **Ceros exactos a grado ≥ 5.** La regla de imágenes y la de sumas de niveles sobre todos los monomios de W del carácter hasta grado 8 (tope de 60 s por monomio; los no mirados se cuentan). Un monomio cero anula la combinación de invariantes que lo contiene. Seis o más campos de giro, y estados con oscilador izquierdo: sin método; siguen sorteados y se cuentan.
- **Grado 5.** Solo si cabe: sin campos de giro forma cerrada (`higher_couplings_five`), con dos Monte Carlo (error < 10 % para entrar). Si no se hace, se dice qué costaría.
- **Unidades.** Se saca un g común: el coeficiente efectivo cúbico es C y el cuártico GST·λ con GST = 1,12 (el valor de `exact-higher`), con 1/n! por campo repetido. Los coeficientes que siguen sorteados conservan las dos leyes de abajo, de orden uno en estas unidades; esa normalización es un supuesto y se dice.

## Controles, antes de fiarse de nada

1. **Valores publicados.** E16B8B00F3E2 por el mismo camino general (misma función de construcción de campos, mismos programas): los 206 cúbicos y los 523 cuárticos de `data/e16b_couplings.json` (R7550). Pasa si la mayor diferencia es < 1e-6 en los de 0 y 2 campos de giro y < 1e-5 en módulo en los de cuatro. Si falla, se para.
2. **En cada contenido:** red covariante de rango 34 y determinante ±1; `Form.check`; dispersión entre imágenes y posiciones < 1e-5; cruce de canales con cuatro campos de giro < 1e-5; identidad gauge con **todos** los generadores de raíz (color, débil y todo el grupo oculto, incluidas las raíces ocultas con hipercarga): < 1e-8 en cúbicos, < 1e-5 en cuárticos; control de sensibilidad: un signo cambiado debe romperla.
3. **En las etiquetas:** residuo del ajuste de los valores exactos a los invariantes ocultos de `e62f_set_rules.py` < 1e-6 del mayor coeficiente del producto (es la invariancia bajo todo el grupo oculto, con multipletes enteros, comprobada con las matrices de subida de las etiquetas, que no son las de la amplitud). Además: cuántos monomios permite una lista y no la otra.
4. **Regla de ceros** contra los cuárticos exactos del propio contenido: ningún cero falso. Si hay uno, la regla no se usa en ese contenido.

Un control que falla se dice primero y para lo que depende de él.

## Hasta qué grado es real W

Por contenido y carácter: monomios de W por grado, y de ellos exactos, cero por regla, Monte Carlo, sorteados (y por qué: grado, seis campos de giro, oscilador, sin mirar). «W real hasta grado d» = d es el mayor grado en el que no queda ningún monomio sorteado.

## Qué significa sobrevivir, moverse o morir

Desde cada punto guardado (0D0A9B9832EE: los cinco candidatos 6,0, 4,0, 5,0, 7,0, 7,1 del carácter 41; 0EF54B38C4FD: el punto 2,0 de `wide2_chosen_0EF54B38C4FD_step1.jsonl` y el 3,0 del archivo principal), con el mismo sorteo por encima del grado 4:
- **V del punto viejo con el W real** (un número; se espera grande).
- **Seguimiento:** homotopía en los coeficientes de sorteados a reales en 10 pasos o más, resolviendo F = D = 0 en cada paso, sin fijar el soporte (los vevs que se van a cero se apagan).
- **Sobrevive:** llega a un cero certificado con el mismo soporte y distancia relativa |Δx|/|x| < 0,1. **Se mueve:** cero certificado con distancia mayor o con otro soporte (se dice cuál y qué materia cambia). **Muere:** el seguimiento no llega y tampoco 60 arranques perturbados desde el punto; se anota «no encontrado desde ese punto», que no es «no existe».
- Además, **búsqueda nueva** con el W real: `wide2_chosen.zeros`, al menos 2 sorteos de lo que queda sorteado y 150 arranques cada uno, ordenando primero por grupo exactamente el del Modelo Estándar.

**Certificado (M):** V < 1e-50 a 90 cifras y cada ecuación F y D por debajo de 1e-30 de la suma de los módulos de sus términos. **Grupo (E):** exactamente SU(3) × SU(2) × U(1): ningún vector con carga del Modelo Estándar sin romper y ningún U(1) de más sobre campos con carga; las raíces ocultas con hipercarga van con multipletes enteros (R7738). **Serie:** mayor |x| y suma de módulos de los términos de F por grado.

## Puntuación

Las 13 comprobaciones de `local-wide2-chosen` con sus umbrales, sin cambios, sobre el mejor cero certificado con el grupo correcto de cada contenido:
- entradas de masa y Yukawa de grado total 3 y 4 con su valor exacto donde se haya calculado; las demás sorteadas con **dos leyes**: (A) la de la base (normal más ±0,5) y (B) módulo logarítmico uniforme entre 1/3 y 3 con signo al azar; 4 sorteos de cada una;
- recuento de masas en multiprecisión: valores singulares con mpmath a 50 cifras, «sin masa» por debajo de 1e-30 del mayor del bloque; estados neutros sin masa contados ahí (40 cifras o más), nunca con un umbral de doble precisión;
- se dan aparte: (a) direcciones planas reales que no son gauge (lo que elige el punto), (b) números puestos a mano (pares sin masa al orden coherente, μ si se ajusta, los 3 comunes), (c) estados ligeros que la puntuación deja fuera (neutros sin masa, generadores ocultos sin romper);
- resultado: «N elegidos contra M reproducidas» y, al lado, «W real hasta grado d».

## Veredictos

Solo (E) o (M) apartan, y un punto, no un contenido. «No encontrado» lleva su alcance. Se dirá qué frases de `local-wide2-chosen` cambian.

## Presupuesto y límites, dichos de antemano

- Un proceso de cálculo a la vez; corte propio a 195 MB de bytes privados en cada programa; `OPENBLAS_NUM_THREADS=1`.
- W cortado a grado 8, como la base. Kähler canónico. Sin umbrales de cuerda nuevos.
- Lo que no toque: los contenidos de la otra sesión, salvo leer sus números publicados como control.
- Si el paso a las etiquetas no cierra (control 3), el trabajo se da en la base de la amplitud solo para W neutro y se dice.
