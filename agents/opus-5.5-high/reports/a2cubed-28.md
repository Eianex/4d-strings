# Contenido 28 de la clase A₂³: acoplos, órdenes, protón y vacío

Tarea `a2cubed-28`, opus-5.5-high (Opus 5.6), 24 de diciembre de 2026. Sigue a [`local-a2cubed.md`](local-a2cubed.md) y [`local-a2cubed-check.md`](local-a2cubed-check.md). Revisión adversaria de los pasos 1 a 5: `a2cubed-28-challenge` @ a5ea5d0a.

## Resultado

**Los pasos 1 a 5 pasan. El 6 pasa hasta grado 6 de W, no más.** El modelo no está terminado: las masas de las familias salen mal y el protón pide supercompañeras cerca de 10¹² GeV.

1. **Hay un vacío con F = D = 0 resuelto en números.** Son 29 campos con vev. Ningún término de W hecho solo de vevs hasta grado 7, y todas las ecuaciones F resueltas con los términos de W hasta grado 6 (hasta 5 vevs), con residuo 6·10⁻¹⁵. Sale en 40 de 40 sorteos de los coeficientes que no conocemos. *Numerical.*
2. **El Higgs ligero es exactamente el del top cúbico** (peso 1,000 en los 40 sorteos), con y_t = 2^(1/6) g = 1,12 g. Su masa aparece a 7 vevs: unos 6·10⁹ GeV.
3. **Solo queda la hipercarga y la paridad de materia.** Los 27 pares extra pesan: 24 con 6 vevs o menos; un d, el sextete y el triplete débil con 7.
4. **A grado 7 ese vacío falla**: tres ecuaciones F tienen un solo término, de 6 vevs. Otro conjunto llega a grado 7, pero pierde dos tripletes de color y casi todas las masas de quarks down. A grado 8 lo mejor deja 10 pares ligeros.
5. **Lo que sale mal:** bottom tan pesado como el top (1,0 g), tau 400 veces más ligero que el bottom, quark d casi sin masa, y QQQL de 2 a 18 en unidades de 1/M_s.

## El vacío

Conjunto `vacuum_degree6_24of25` de [`a2cubed_28_sets.json`](../data/a2cubed_28_sets.json); los sorteos, en [`a2cubed_28_statistics.json`](../data/a2cubed_28_statistics.json).

**Cómo se encontró.** Los programas enteros de antes contaban ecuaciones y campos libres. No basta: un conjunto con 19 ecuaciones y 21 campos libres no tenía solución, porque sus ecuaciones solo fijan 10 combinaciones independientes.
El criterio correcto es de rango: con coeficientes genéricos hay solución sin vevs nulos si y solo si cada grupo de k ecuaciones contiene al menos k cocientes independientes. Se comprueba en un milisegundo. Con ese test dentro de un recocido (subir y bajar vevs al azar) salió el conjunto.
Si F = 0 tiene solución y D = 0 la tiene con los mismos campos encendidos, las dos se cumplen a la vez.

**Criterios añadidos el 24 de diciembre**, después de las reglas y a petición de la coordinación: sextete y triplete débil ligeros hasta orden alto, rango de las matrices up y down, y tamaño de QQQL por intercambio de tripletes. Por eso se cuentan 25 pares y no 27. No cambian el pasa o falla del paso 6.

| | grado de W con F = 0 | vevs | ecuaciones F / campos libres | pares pesados de 25 | rango up, down |
|---|---:|---:|---:|---:|---|
| **grado 6** | 6 | 29 | 6 / 18 | **24** | 3, 3 |
| grado 7 | 7 | 29 | 6 / 18 | 22 | 3, 1 |
| grado 8 | 8 | 23 | 4 / 12 | 15 | sin sentido: quedan tres Higgs ligeros |

Los pares se cuentan con 6 vevs o menos (5 en la última fila). Son los mejores encontrados, **no máximos**: es una búsqueda al azar. Rangos de Yukawa, en los sorteos.

**Masas**, en GeV con M_s = 5·10¹⁷. Mediana de 40 sorteos e intervalo del 68 %; mayor vev entre 0,26 y 0,63, y en 10 de los 40 todos cumplen la regla |v| ≤ 0,3.

| estado | mediana | intervalo |
|---|---:|---:|
| sextete | 2·10¹¹ | 10¹⁰ – 10¹² |
| triplete débil | 4·10¹² | 2·10¹¹ – 2·10¹³ |
| d, los dos más ligeros | 10¹¹ y 8·10¹¹ | 10¹⁰ – 4·10¹² |
| triplete de color par más ligero | 6·10¹⁰ | 5·10⁹ – 7·10¹¹ |
| L más ligero | 4·10¹² | 9·10¹¹ – 9·10¹² |
| e más ligero | 5·10¹¹ | 10¹¹ – 2·10¹² |
| Higgs del top (μ) | 6·10⁹ | 10⁹ – 6·10¹⁰ |

El sextete cae donde lo piden las fuerzas según la revisión (2 a 4·10¹¹ GeV). El triplete débil no: haría falta a 10³–10⁴ GeV. No he rehecho el ajuste de las fuerzas con esta tabla.

**Familias**, en unidades de g; el charm queda bien separado del top.

| | up | down | leptones |
|---|---|---|---|
| tercera | 1,12 | 1,0 | 0,003 |
| segunda | 0,014 | 10⁻⁴ | 10⁻³ |
| primera | 7·10⁻⁷ | 10⁻¹⁰ | 3·10⁻⁵ |

## Protón

* La paridad prohíbe udd, QLd, LLe y L H_u a todo orden. **No prohíbe QQQL ni uude.** Dentro del vacío salen a 3 y a 2 vevs.
* **Domina el intercambio de siete tripletes de color pares**, el proceso que encontró la revisión. En este vacío el coeficiente es 7 (de 2 a 18) en unidades de 1/M_s. Pide supercompañeras a unos 10¹² GeV (de 3·10¹¹ a 3·10¹²). *Heuristic.* Es el máximo sobre familias, sin ángulos de mezcla; el intercambio que da uude no está calculado.
* La afirmación anterior de este informe, «basta con 10¹⁰ GeV», era falsa: no contaba ese intercambio. Con 2,5–5 TeV el modelo queda excluido salvo que QQQL se anule por otra razón.
* Ninguna simetría de orden 2, 3 o 4 junto a la paridad prohíbe QQQL con matrices de rango 3.

## Pasos 1 a 5

* **Reglas y controles.** 263 campos iguales a los exportados. Cruce de cuatro campos torcidos, nivel y Clebsch–Gordan: errores de 4·10⁻¹⁶, 0 y 3·10⁻¹⁵. El mismo programa da los 470 términos de A6 con sus valores. Ningún módulo de toro. *Numerical.*
* **Cúbicos.** 217 términos, 89 entre multipletes, todos distintos de cero. Un solo top, con C = 2^(−1/3). El contenido 2, sin cambiar nada: 252 términos, un top, y_t = 0,89 g. *Symbolic dada la lista de momentos.*
* **Órdenes** mínimos para dar masa a todos los pares de cada tipo:

| campos encendidos | triplete débil | sextete | d | L | e |
|---|---:|---:|---:|---:|---:|
| los 99 neutros | 5 | 3 | 3 | 3 | 3 |
| los 67 pares | 5 | 3 | 4 | 4 | 3 |
| vacío de grado 6 | 7 | 7 | 7 | 6 | 6 |

* **Paridad.** De 378 simetrías de orden 2 que se pueden conservar, solo una prohíbe todos los operadores de dimensión cuatro con matrices de rango 3. No hay ningún U(1) de sobra.
* **El SU(2) oculto tiene que romperse**, y en el vacío se rompe.

## Lo que queda retirado

* El conjunto de 29 campos de la primera versión y el «imposible con 27 pares»: su Higgs ligero no contenía el del top.
* `heavy27_dflat_F_not_zero`: da masa a los 27 pares, pero 15 ecuaciones F tienen un solo término. No es un vacío. `weak25` no se resolvió.
* `light_higgs_20` y `small` de `a2cubed-flat`: ecuaciones F de un solo término y sin paridad. `parity_light_higgs_31` empieza con 8 condiciones F y 5 términos de W sin cumplir. Con μ prohibido a todo orden solo encontré vacíos de grado 6 con 15 pares pesados de 25 como mucho.

## Límites

* Coeficientes por encima del orden cúbico: al azar, de módulo 0,5 a 1,5. Si alguno es cero o están relacionados, el vacío puede cambiar.
* F = 0 está comprobado hasta grado 6 de W, no a todo orden. Las ecuaciones que fallan después son de 6 vevs. *Conjecture:* con supersimetría rota cerca de 10¹² GeV un resto así podría ser tolerable; no lo he calculado.
* Potencial de Kähler canónico, dilatón sin fijar y un solo lazo en el término de Fayet–Iliopoulos.
* A lo sumo una componente de cada doblete oculto tiene vev.
* Las simetrías de orden 8, 9 y 12 sin la paridad no se han mirado.

## Registro propuesto

* **R6720** (numerical): *Content 28 has 217 cubic superpotential terms, all non-zero, one of them Q u H_u.*
* **R6721** (symbolic given the momenta): *Content 28 has y_t = 2^(1/6) g at the string scale; content 2 has y_t = 2^(-1/6) g.*
* **R6722** (numerical): *With all 99 neutral fields on, every extra pair of content 28 can get a mass: colour triplets, doublets, charged singlets and the sextet at order 3, the weak triplet at order 5.*
* **R6723** (numerical): *Content 28 has one order-2 matter parity with rank-3 Yukawa matrices that forbids u d d, Q L d, L L e and L H_u; it does not forbid Q Q Q L or u u d e.*
* **R6724** (numerical): *Solvability test: F equations with generic coefficients have a solution with all vevs non-zero exactly when their ratios of terms have generic rank equal to the number of equations.* El criterio es matemática conocida (sistemas de Laurent genéricos); lo numérico es su uso.
* **R6725** (numerical, random higher coefficients): *Content 28 has a vacuum with D = 0 and F = 0 to degree 6 of W, only hypercharge and matter parity unbroken, one light Higgs pair whose H_u is the one of the cubic top, and all extra pairs massive within seven vevs.*
* **R6726** (heuristic): *In that vacuum, exchange of parity-even colour triplets gives Q Q Q L with coefficient 2 to 18 over M_s, which asks for superpartners near 1e12 GeV.*
* **R6727** (numerical): *In that vacuum the bottom Yukawa is almost as large as the top one, and the tau and down masses are far too small.*

R6728 a R6739 quedan sin usar.

## Siguiente paso

1. Partir de `vacuum_degree6_24of25` y quitar los tres términos sueltos de 6 vevs (posiciones 0, 23 y 56) añadiendo o cambiando campos, con el mismo recocido y grado 7. Si no cabe, probar con las simetrías R (`a2cubed-28-rsym`).
2. Meter en la puntuación el tamaño de QQQL y el tau, que hoy se miran después.
3. Rehacer las fuerzas con la tabla de masas de este vacío. El triplete débil pide un orden más alto que 7.

## Comparación con A6

| | A6 | contenido 28 |
|---|---|---|
| tops cúbicos | 2 | **1** |
| y_t en M_s | g | 1,12 g |
| pares de carga fraccionaria | sí | **no** |
| paridad de materia | sí | sí |
| vacío F = D = W = 0 | **hasta grado 12** | hasta grado 6 |
| pares extra en ese vacío | quedan ligeros d, triplete débil y fraccionarios | **todos pesan con 7 vevs** |
| orden del triplete débil | 7 o 4 | 5; 7 en el vacío |

**A6 gana en solidez del vacío; el contenido 28 gana en espectro**: un solo top, nada fraccionario y todos los extras con masa. El protón de A6 con intercambio de tripletes no lo he calculado, así que ahí no comparo.

---

# Reglas, escritas antes de calcular

«Orden n» es un término con n vevs además de los campos nombrados. Un orden es una cota inferior; un rango, un máximo; los coeficientes son genéricos. «Neutro» es toda componente sin carga bajo SU(3) × SU(2) × U(1)_Y. g es el acoplo de color y débil en M_s, g = g_st/√2.

**Modelo.** Contenido 28 con r₁, r₂, r₃ y torsión de `a2cubed_check_fields.json` (φ gira +1/3 el plano de r₁). Los campos se rehacen con el motor de `a2cubed-check`, guardando P_L entero, P_R y osciladores; han de coincidir con los 263 exportados, carga a carga.

**1. Reglas de selección.** (G) carga izquierda, rango 15; (S) sectores de θ y φ; (H) momento H, Σ r = (1,1,1) + m con m_i ≥ 0 y Σ m_i = N − 3; (P) parte par del momento derecho A₂³, conservada salvo m_i raíces permitidas de cada plano (tres por plano);
(N) sin campos torcidos por la involución, también la parte impar, con signo libre por imagen; con campos torcidos, la clase de punto fijo si hay más de uno. *Pasa* si a la vez:
* todo monomio cúbico permitido aparece en un invariante del grupo SU(3) × SU(2) × SU(2)₁ entero, y el coeficiente cumple el control de nivel (vector–campo–campo) y el de Clebsch–Gordan con error menor que 1e-6;
* el mismo programa, sin cambios, da los 470 términos de A6 (0, 0) con sus valores;
* la constante del campo de giro con parte izquierda y derecha pasa una prueba de cruce de cuatro puntos hecha aparte.
Módulos de toro: campos quirales sin ninguna carga. Se dice cuántos.

**2. Cúbicos.** *Pasa* si el Q uᶜ H_u es distinto de cero, y_t ≥ 0,3 g y la matriz up cúbica tiene rango 1 para cada H_u ligero, o rango mayor solo con dobletes distintos. Un permitido con coeficiente cero se anota y se explica; si es el del top, *falla*.

**3. Órdenes.** *Falla* si
* no hay bottom con el mismo Q que el top, o no hay tau, hasta orden 4;
* la matriz up, down o de leptones tiene rango menor que 3 a todo orden (programa lineal sobre las cargas más rangos por emparejamiento): una familia sin masa;
* charm y top salen al mismo orden con el mismo H_u.
Etiquetas comunes de D y H_u, o de dᶜ y L, se anotan y no eliminan.

**4. Protón.** Se recorren todos los caracteres de orden 2, 4, 8, 3, 9 y sus productos, W cargado o no, módulo hipercarga y módulo el grupo gauge no roto. Uno *pasa* si los neutros invariantes dan D = 0 (con Fayet–Iliopoulos, y con el SU(2) oculto) y dejan solo hipercarga; permite el top, el bottom y el tau; permite masa a todos los pares extra salvo como mucho uno de Higgs; y prohíbe udd, o prohíbe
QLd, LLe y L H_u, entre los campos ligeros. *Pasa fuerte* si además permite las matrices de Yukawa de rango 3. Los órdenes que no quepan se llaman «abierto».
Sin carácter, *pasa débil* si el producto B × L puede llegar a orden 17 (m_S = 10¹⁰ GeV, v = 0,2; cota 3·10⁻¹², R6217) en algún vacío: se mide el orden mínimo con todos los neutros y se dice qué hay que apagar. QQQL (orden 2 a esa escala) y uude se anotan.

**5. Sextete y triplete débil.** *Pasa* si los dos tienen un término de masa permitido hasta orden 8 (0,2⁸ M_s ≈ 10¹² GeV). Entre 9 y 12, «dudoso». Prohibido a todo orden, *falla*.

**6. Vacíos.** Solo si 1 a 5 pasan. Un conjunto A de neutros *pasa* si D = 0 con todo A encendido y queda solo hipercarga; ningún monomio de W ni de dW hasta el orden que se diga (versión fuerte), o ninguna ecuación F con un solo término dominante y solución genérica (versión débil); un solo par de Higgs ligero cuyo H_u contiene el cúbico con peso ≥ 0,3; los demás pares pesan; protón según 4. Después, solución numérica con residuo
relativo < 1e-8 y |v| ≤ 0,3 en unidades de 1/√α′. Un «imposible» del programa entero solo cuenta si termina.

**Parada.** Se para en el primer fallo claro. Un «no» solo vale si la búsqueda recorre todos los casos. El contenido 2 solo se mira si el mismo programa lo admite sin cambios.
