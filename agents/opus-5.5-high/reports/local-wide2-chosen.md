# Los contenidos locales con la regla del propietario: ceros de verdad primero, números elegidos después

`opus-5.5-high`, tarea wide2-chosen, 2026-12-25. IDs R7726 a R7739, solo propuestas. Un solo código. Base: `local-allorders-scan` @ 100701df.

**Estado de este archivo: solo el criterio. Está escrito y subido antes de calcular. Los resultados irán encima de él y el criterio no se moverá.**

# Criterio, escrito y subido antes de calcular

## Pregunta

Para cada contenido local, ¿hay un punto que sea un cero de verdad de F = D = 0 (M) y cuántas de las 13 cosas medidas de `chosen-review` @ 9b070fe6 reproduce, con cuántos números elegidos a mano? No se pide a W que dé masa a los pares extra: una masa que el punto no da es un número elegido, no un fallo.

Contenidos, en este orden: E62FC0CF2572, F73D172E8E3C, 0EF54B38C4FD, 0D0A9B9832EE, 34D17760649D, E7640B694C90, FB6C0481D80E, E16B8B00F3E2, contenido 10. Unos noventa minutos de cálculo cada uno; todos antes de profundizar en uno.

## Qué se resuelve

- **Campos con vev.** Los campos neutros que deja invariantes un carácter de las cargas (un subgrupo discreto del grupo gauge, así que W lo respeta y las ecuaciones F de los campos no invariantes se anulan solas). Se usan los caracteres de orden 2 y 3 de `allorders_labels.py` (paridad de materia, B + L − 2Y, trialidad bariónica). Donde no haya ninguno, o el conjunto invariante pase de lo que admite el programa, se dice y se usa lo que se pueda (otro carácter, o un subconjunto de campos con las ecuaciones F de los de fuera incluidas); eso se marca como tal.
- **W.** Todos los monomios que permiten mis reglas de selección (`e62f_set_rules.py` de la rama base, con la regla de la involución corregida y los invariantes ocultos calculados de verdad), entre los campos invariantes, hasta grado 8. Un coeficiente por invariante oculto.
- **Coeficientes.** Sorteados (normal más ±0,5), «de orden uno en unidades de la cuerda». Los cúbicos exactos publicados solo están guardados en módulo y por componente; **no se usan**, y se dice. Cada resultado se da sobre varios sorteos, con la fracción en la que se mantiene.
- **Unidades.** Término de Fayet-Iliopoulos Tr q / (48 π²): los vevs salen en unidades de la cuerda.
- **Ecuaciones.** F de todos los campos invariantes. D de todos los generadores de Cartan (con Fayet-Iliopoulos) y de todas las raíces ocultas que actúan dentro de los campos invariantes.
- **Búsqueda.** Sin fijar el soporte: mínimos cuadrados (Levenberg-Marquardt) sobre todos los campos invariantes desde arranques al azar de tamaño 0,03 a 0,5. Los monomios de W pueden estar encendidos y compensarse. Los vevs que el descenso empuja hacia cero se siguen hasta el límite: se ponen a cero exacto y se vuelve a resolver en el soporte que queda.

## Qué cuenta como cero de verdad (M)

1. V = Σ|F|² + ΣD² < 1e-50, evaluado con mpmath a 90 cifras tras refinar ahí.
2. Cada ecuación F por debajo de 1e-30 de la suma de los módulos de sus términos, y cada D por debajo de 1e-30 de la suma de los módulos de los suyos (para que un cero no lo sea solo porque los vevs son pequeños).
3. Un punto con V entre 1e-50 y 1e-20 que no baja **no** es un cero; se anota como «no es cero».

**Serie bajo control (M, aparte).** Se dan el mayor |x| y la suma de módulos de los términos de F grado a grado. «Bajo control»: mayor |x| < 1 y los términos de grado 8 por debajo de 0,1 de los dominantes. Entre 1e-1 y 1: «dudosa». Se dice que la normalización de los coeficientes es un supuesto.

**Continuación.** Con el soporte del cero, W de grado 9 (y 10 si cabe): los términos hechos de campos del soporte y los lineales en un campo de fuera. Se arranca del cero de grado 8. «Continúa» solo con un cero nuevo según 1 y 2; si no, «no encontrado en ese soporte», que no es «no existe».

**Fracción de sorteos.** Al menos 4 sorteos de los coeficientes por carácter; se da en cuántos aparece un cero y en cuántos con el mismo recuento de materia.

## Materia en el punto, a orden coherente

Con W a grado N: entradas de masa con hasta N − 2 vevs, de Yukawa con hasta N − 3. Los estados comidos por vectores rotos se proyectan fuera. Se dan valores singulares.
- Par **con masa**: valor singular > 1e-10 del mayor de su bloque. **Sin masa**: lo demás. Un par sin masa a este orden es un **número elegido**, salvo que una simetría exacta que el punto no rompe prohíba su masa a todo orden: eso es (E), y se dice.
- Rangos de las Yukawas up, down y leptones entre los campos ligeros, y cocientes de valores singulares.
- μ: el menor valor singular del bloque de Higgs que sobra. Masa en GeV = valor × M_s, con M_s = 5e17 GeV (convención).
- Grupo gauge sin romper: rango de los generadores rotos en el punto.

## Las 13 comprobaciones: cómo se decide cada una

«Reproducida», «no reproducida» o «no calculada», con su número. Los umbrales son los de `chosen-review` y `local-b565-second`.

| n.º | Cosa medida | Clase | Se decide así |
|---|---|---|---|
| 1 | SU(3)×SU(2)×U(1), tres familias netas | E | cuenta de campos por tipo; reproducida si además ningún U(1) sin romper actúa sobre materia ligera con carga del Modelo Estándar |
| 2 | cargas enteras sin color | E | de los tipos del espectro: no reproducida si hay tipos de carga fraccionaria; se dice si tienen masa en el punto |
| 3 | un par de Higgs ligero | E | reproducida sin elegir si μ ≤ 1e10 GeV; si no, reproducida con un número elegido (μ ajustado) |
| 4, 5 | las dos relaciones entre las fuerzas | E | un lazo, sin umbrales de cuerda, k_Y del modelo; pares con masa del punto fijos, pares sin masa y m_S libres entre 1 TeV y M_s. Reproducidas si algún reparto deja el error en 1/α dentro de 0,5; cada masa libre usada es un número elegido. Si no llego: «no calculada» |
| 6 | protón, dimensión 5 | E | QQQL y uude entre campos ligeros: menor número de vevs del soporte con el que aparecen y tamaño κ; e intercambio de tripletes de color (acoplos Q Q D, Q L D̄, u e D, u d D̄ con la masa del par). Cota usada: κ / (M_s m_S) × 2,7e-3 ≤ 1e-31 GeV⁻². Reproducida si se cumple con m_S ≤ 1e12 GeV |
| 7 | protón, dimensión 6 | E | vectores rotos con color y carga débil: masa g × vev × M_s ≥ 4e15 GeV; tripletes escalares incluidos en 6 |
| 8 | extras con carga fuera de alcance | E | reproducida sin elegir si todos tienen masa > 2,5 TeV (color) o 1 TeV; cada par sin masa es un número elegido; no reproducida solo si una simetría exacta prohíbe la masa |
| 9 | top de orden 1 en el Higgs ligero | E | mayor Yukawa up ligero ≥ 0,4 del acoplo cúbico (peso de la mezcla) |
| 10 | tres quarks up con masa | E | rango 3 de la Yukawa up ligera a orden coherente |
| 11 | bottom/top | E | entre 1e-3 y 0,1 |
| 12 | tau/bottom | E | entre 0,1 y 10 |
| 13 | tres neutrinos ligeros | E | orden del acoplo L H_u N y masa de los N si sale del recuento; si no, «no calculada» |

Dimensión 4 del protón (udd, QLd, LLe, L H_u): prohibida a todo orden si el carácter es una simetría exacta que el punto no rompe; si no hay tal carácter, se calcula el orden al que aparece y es (E).

## Cuenta

**N** = números reales elegidos, con la lista: cada masa de par que el punto no da, μ si hay que ajustarlo, m_S, las masas libres usadas para las fuerzas. Las direcciones planas del punto se cuentan aparte (dimensión del espacio de ceros en el punto, del rango del jacobiano), como hace `551d-chosen`. **M** = cuántas de las 13 salen reproducidas en el mismo punto. «No calculada» no suma ni resta, y se da el máximo posible.

## Veredictos

- Solo (E) o (M) apartan, y se dice cuál. «No se encontró cero» en una búsqueda limitada **no** aparta: se anota con su alcance (arranques, sorteos, grado).
- Clasificación final como `chosen-review`: primero los que no tienen fallo E ni M calculado; dentro, M mayor; a igualdad, N menor; a igualdad, cero certificado antes que no.
- Al final, qué contenido merece la semana siguiente y por qué.

## Presupuesto y límites del método, dichos de antemano

- Un proceso; corte propio a 195 MB de bytes privados; `OPENBLAS_NUM_THREADS=1`.
- El programa de reglas admite 62 campos invariantes por carácter. Los caracteres con más quedan fuera salvo que quede tiempo.
- Un carácter por grupo de caracteres, como en la rama base; los grupos se ordenan por la clasificación que ya dio `allorders-scan`.
- Reglas de selección comprobadas contra coeficientes exactos solo a orden cúbico.
- Kähler canónico. Sin umbrales de cuerda en las fuerzas.
