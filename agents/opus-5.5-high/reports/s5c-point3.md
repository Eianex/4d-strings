# S5c, punto 3: revisión para intentar romperlo

Tarea `s5c-point3`, opus-5.5-high (Opus 5.6), 24 de diciembre de 2026. Revisa `s5c-joint` (R6200, R6201).

## 1. Resultado

**El punto 3 cae.** Los puntos 1 y 2 caen por lo mismo.

`s5c-joint` daba a su punto 3 una corrección de Kähler δ = 0,499, justo por debajo del límite escrito de 0,5. Hay un factor 2 mal puesto en los términos propios de los dos vevs que hacen la masa del top. Corregido, en ese mismo vacío:

| | publicado | corregido | límite |
|---|---|---|---|
| δ | 0,499 | **0,846** | < 0,5 |
| y_t(M_s) | 0,39 | **0,30** | ≥ 0,3 |

La tabla usa la normalización de `s5c-joint`. Con mi programa y g_st = 1,35, que es lo que uso en el resto del informe, el mismo vacío da δ = 0,48 antes y 0,81 después.

He vuelto a elegir los vevs en el mismo toro, con F = D = 0 y las demás condiciones. Con δ < 0,5 el Yukawa del top llega como mucho a **0,17**. Sumando el error a favor, a 0,19. No alcanza 0,3, así que según las reglas del §10 el punto cae.

Aparte, la masa m_S de las superpartículas queda sin origen: el condensado oculto no puede darla él solo (§8).

No cae S5c entero: esto habla de tres toros, no de todos los módulos.

## 2. El error y cómo se comprueba

Para un campo de vev s, con u = |s|², la métrica cerca del origen sale de

K = u + ¼ ζ u²,

donde ζ es la curvatura que dan las amplitudes de cuatro puntos. El ¼ sale de contar las cuatro patas iguales. La condición D = 0 no fija u, sino el momento

x = s ∂K/∂s = u (1 + ½ ζ u).

Despejando, ln|s| = ½ ln x − **¼** ζ x. `s5c-joint` usaba −½ ζ x, que sería el factor de una pata externa y no el de un vev. Los términos entre campos distintos sí estaban bien.

**Control exacto del ¼.** En el toro simétrico hay un SU(3) que gira los campos 7, 8 y 9 entre sí. K solo es invariante si ζ₇₇ = 2 ζ₇₈ con el ¼ puesto. Sale ζ₇₇ = 2,0017 (método propio) y ζ₇₈ = 1,0007 (código de `s5c-joint`). *Simbólico, con control numérico.*

**Segundo método para ζ.** He recalculado los dos términos propios con otro código, que usa funciones hipergeométricas y un bloque por plano.

| ζ/κ² en el punto 3 | `s5c-joint` | segundo método |
|---|---|---|
| vev 20 | −13,720 | −13,697 |
| vev 40 | −13,720 | −13,696 |

La integral, el signo y la resta del polo de `s5c-joint` están bien. Lo que falla es solo el factor con que entran. Los dos términos valen −0,43 y −0,27, y al entrar a la mitad dejan de compensar los demás: δ sube 0,35.

*Límite:* los ζ entre campos distintos salen del código de `s5c-joint`. Los comprueban su cierre (error ≤ 0,02) y el control SU(3), no un segundo método.

## 3. Volver a elegir los vevs

Programa propio de F = D = 0, que no usa ninguna función de `s5c-joint`. Con el factor antiguo reproduce sus números: y_t = 0,391 y δ = 0,48 con g = 1,35. El «esquema» es la forma de cortar la serie; los tres corregidos difieren solo en el orden siguiente.

**Punto 3:**

| esquema | mayor y_t sin límite de δ | mayor y_t con δ < 0,5 | menor δ posible |
|---|---|---|---|
| antiguo (con el error) | 0,39 (δ 0,48) | 0,39 | 0,25 |
| solo el factor corregido | 0,31 (δ 0,81) | **0,17** | 0,34 |
| lineal | 0,26 (δ 0,93) | **0,15** | 0,34 |
| exponencial | 0,31 (δ 0,91) | **0,16** | 0,34 |

**Puntos 1 y 2**, con la misma corrección:

| | δ en su vacío | mayor y_t sin límite de δ | mayor y_t con δ < 0,5 |
|---|---|---|---|
| punto 1 | 1,07 | 0,15 a 0,23 | 0,12, o ninguna solución |
| punto 2 | 1,10 | 0,19 a 0,28 | 0,12 a 0,14 |

En el punto 1, dos de los tres esquemas no tienen ninguna solución con δ < 0,5. *Numérico: optimización local desde 4 o 5 comienzos por caso, no una prueba de máximo global.*

**El desarrollo tampoco es creíble en el vacío publicado.** Allí, según se corte la serie, y_t va de 0,07 a 0,36, y la normalización de algunos campos cambia en factores de 0,39 a 1,36. La causa principal es un estado neutro ligero del toro, de masa 0,75/√α′, que hace grandes los ζ.

**¿Podría pasar un punto cercano?** Parece poco probable. Con δ < 0,5, y_t sube de 0,12 a 0,14 y a 0,17 al pasar por los puntos 1, 2 y 3. Falta casi un factor 2 más. Además, el acoplo del top crece solo cuando baja la masa del estado cargado más ligero (0,52, 0,44, 0,36), y esa masa limita los vevs por C1. *Argumento físico con tres puntos; no he buscado otros toros.*

## 4. Qué aguanta de `s5c-joint`

| parte | resultado | cómo se sabe |
|---|---|---|
| límites escritos antes de calcular | sí: commit c4e7541c, 05:24; primer cálculo 6c0f8e0a, 05:55 | historial de git |
| búsqueda | optimizaba con δ < 0,5 impuesto y acabó en 0,4994, pegada al límite | lectura |
| F = D = 0 hasta orden 5 en ese toro | se reproduce: F a 4·10⁻³ de su término mayor, D a 10⁻¹⁴ | numérico, con sus coeficientes de W |
| y_t sin corregir (0,51), bottom y tau a orden 2 | se reproducen | numérico, con sus integrales |
| integral, signo y resta del polo en ζ₂₀ y ζ₄₀ | bien | segundo método |
| términos de K con cuatro campos distintos | mueven ln s₄₀ un 1 o 2 %: no salvan el punto | selección simbólica y estimación |
| fuerzas | usa los umbrales ya corregidos (R6380, R6381) y unidades coherentes | solo lectura |

**No comprobado:** no he hecho un cálculo propio de dos bucles ni nuevos sorteos de las fuerzas. Tampoco he movido el toro para medir la estabilidad. Con el punto caído, ya no lo decidían.

**Cuánto predecía el punto.** Quedan unos 16 números reales libres: 6 de los módulos y unos 10 de los vevs. Se comparan con 4 masas, 2 fuerzas y el control. Aunque hubiera pasado, sería una prueba de que existe un punto, no una predicción.

## 5. Bottom y tau: les faltaba una mezcla

`s5c-joint` cuenta solo el acoplo de orden 2. Pero el Higgs H_d ligero lleva un poco de los campos 40, 42 y 44, y esos se acoplan al bottom y al tau ya a **orden 1**, con acoplos calculados de 0,2 a 1 (ya con su vev puesto). Los coeficientes de esa mezcla son de órdenes altos y no están calculados. Los sorteo con fase libre y tamaño cⁿ para n vevs, en el vacío publicado (60 sorteos por caso):

| c, crecimiento por vev | y_b/y_t (mediana) | bottom y tau en sus ventanas |
|---|---|---|
| 1 | 0,05 | 100 % |
| 1,3 | 0,07 | 95 % |
| 2 | 0,32 | 0 % |
| 2,5 | 0,69 | 0 % |

En los acoplos calculados, el crecimiento por vev va de 0,2 a 5. Por tanto, el «pasa» de bottom y tau está **indeciso**, aparte de la caída por δ. *Sorteo, no cálculo.*

## 6. Higgs ligero y tripletes

La pregunta era si puede quedar ligero un par de Higgs sin que quede un par de tripletes D–dᶜ. **En este toro, sí.** Las matrices de tripletes tienen rango completo hasta orden 7: quedan los tres dᶜ ligeros esperados y ningún triplete de más. En los dobletes sobra justo un par, porque el toro está ajustado para dar un doblete extra (campos 104 y 204) sin triplete. *Reglas de selección y rango con coeficientes sorteados.*

El par no está protegido a todos los órdenes. H_u se une a los campos 40, 42 y 44 a orden 11, y al 204 a orden 14. La masa μ que resulta depende mucho de c:

| c | 1 | 1,3 | 2 | 2,5 | 3 |
|---|---|---|---|---|---|
| μ mediana (GeV) | 2·10⁶ | 1·10⁸ | 9·10¹⁰ | 2·10¹² | 2·10¹³ |

Frente a m_S ≈ 8·10¹⁰ GeV, sirve si c es menor que 2, más o menos. *Heurístico.*

## 7. Protón: cota barata

Límites experimentales: τ(p → e⁺π⁰) > 2,4·10³⁴ años (arXiv:2010.16098) y τ(p → νK⁺) > 5,9·10³³ años (arXiv:1408.1195), leídos en los resúmenes. El primero pide que el coeficiente del operador de dimensión 6 sea menor que unos 3·10⁻³² GeV⁻², con un elemento de matriz de 0,13 GeV² puesto a mano.

* Los tripletes D′ (campos 66, 69, 72) se acoplan a **orden 1** tanto a Q L como a uᶜ dᶜ, con tamaños de 0,2 a 5 en unidades de cuerda antes de poner el vev. Con masas de unos 3·10¹³ GeV, el intercambio entre familias pesadas da unos 2·10⁻³⁰ GeV⁻², cien veces el límite.
* Lo que lo frena es el sabor. En lo calculado, el quark up sin masa (campo 146) no se acopla a los dᶜ ligeros por este camino: sale cero dentro del redondeo. Hace falta que el producto de las mezclas de la primera familia con las pesadas sea menor que 10⁻² a 10⁻³.
* Dimensión 5, con m_S ≈ 8·10¹⁰ GeV: a salvo si c es menor que unos 2,6.

**No está excluido ni demostrado que sea seguro.** *Heurístico.* No he estudiado las familias ligeras ni la matriz CKM: el punto cayó antes. Solo una nota: en este vacío y hasta orden 5, las matrices de down y de leptones dan masa a una sola familia.

## 8. La masa m_S: qué depende de ella y qué no

Esto va aparte de δ. La sesión `local-soft-masses` (commit 71031695, §13, R6530 a R6532) sostiene que el condensado oculto no puede dar por sí solo la masa m₃/₂, de la que `s5c-joint` saca m_S.

**He repasado el argumento y es correcto.** Se da peso 1 a cada vev y 0 al campo 31.

1. En los tres puntos he comprobado que cada ecuación F tiene todos sus términos con el mismo peso, 3 o 4. La masa del par oculto pesa 3, así que W ∝ masa^{1/3} pesa 1.
2. Entonces Σ s F = W (1 + a), con a = κ² Σ|s|², y Cauchy da Σ|F|² ≥ (1 + a)²/a · |W|² ≥ 4 |W|².
3. V = 0 admite como mucho 3 |W|². No llega.

No hace falta suponer que cada P_a se anule: basta que los campos apagados valgan cero. *Simbólico.* Los 384 conjuntos de vevs no los he repetido; uso los tres puntos.

**¿Puede la métrica cambiar el 4 frente al 3?** En general, sí. Con una métrica cualquiera, la cota pasa a ser

Σ|F|² / (3|W|²) ≥ R = (1 + M)² / (3N),

con M y N la primera y la segunda derivada logarítmica de κ²K al escalar los vevs. Con métrica 1, M = N = a. Para llegar a R = 1 hace falta N ≥ (1 + M)²/3, es decir, N/M de al menos 4/3 cuando M = 1, y mayor si M es pequeño. Por eso «para cualquier toro» solo está demostrado con métrica 1.

**En los tres toros no la salva.** Con la métrica calculada aquí hasta |v|⁴:

| | R, métrica 1, vacío publicado | R, con ζ, vacío publicado | menor R con métrica 1 | menor R con ζ |
|---|---|---|---|---|
| punto 1 | 2,28 | 1,62 | 1,79 | **1,04** |
| punto 2 | 2,24 | 1,61 | 2,15 | **1,34** |
| punto 3 | 2,76 | 2,26 | 2,66 | **1,70** |

El «menor R» impone D = 0 y el tope de los vevs, pero no F = 0, así que es una cota favorable al modelo. Hace falta R ≤ 1. Con F = 0 y métrica 1, la otra sesión obtiene de 3,9 a 5,7. El punto 1 queda cerca de 1, pero con M = 0,58, donde cortar la serie en |v|⁴ no es fiable. *Numérico, optimización local.* La conclusión se mantiene en los tres toros; el margen es menor de lo que sugiere la métrica 1.

| descansa en m_S | no descansa en m_S |
|---|---|
| la prueba de fuerzas y las masas sobrantes entre m_S/3 y 3 m_S | F = D = 0 y los vevs |
| la prueba de pares, con mucho margen: 2,5·10¹³ frente a 8·10¹⁰ GeV | δ y la caída del punto 3 |
| si μ es bastante pequeña (§6) y el protón por dimensión 5 (§7) | los Yukawas en M_s y sus cocientes |
| en parte, las ventanas de top, bottom y tau: se llevan a M_s con m_S como umbral | los tripletes a dimensión 6 y el recuento de dobletes |

Mientras no haya otra fuente de m₃/₂, m_S es un número puesto a mano. Sin él, la prueba de fuerzas de `s5c-joint` dice «hay un m_S que las une», no «el modelo las une».

**Veredicto sobre S5c.** Hay dos problemas independientes. Los tres puntos caen por δ, y eso no necesita saber nada de m_S. Además, ninguno tiene un origen conocido para m_S. S5c como familia sigue abierto, sin ningún punto que lo pase todo.

## 9. Estado, títulos propuestos y siguiente paso

**Correcciones a lo registrado:**

* **R6201** debe pasar a *falso tal como está escrito*: el punto no cumple δ < 0,5.
* **R6200** debe corregirse. La métrica ζ es válida, pero la bajada del top cambia: en los vacíos publicados, δ pasa a 1,07, 1,10 y 0,81 en los puntos 1, 2 y 3 (g_st = 1,35).

**Títulos (para quien integre):**

* **R6202** *S5c: the own quartic term of a vev enters its D-term normalisation with zeta/4, not zeta/2; at point 3 of s5c-joint delta rises from 0.50 to 0.85* (symbolic, numerical check)
* **R6203** *S5c: at the three tori of s5c-joint no vevs found with F = D = 0 and |delta| < 0.5 give y_t above 0.17* (numerical, local optimisation)
* **R6204** *S5c: second method for the own Kahler curvatures of theta and theta^3 fields agrees with s5c-joint to 0.2 per cent* (numerical)
* **R6205** *S5c: at point 3 one Higgs pair stays light with no light D-d^c pair; mu first appears at orders 11 and 14* (selection rules and random-coefficient rank)
* **R6206** *S5c: H_d admixtures couple to bottom and tau at order 1, so the bottom and tau windows are undecided until orders 5 and 6 are computed* (heuristic)
* **R6207** *S5c: colour triplets couple to Q L and u^c d^c at order 1; proton decay is suppressed only by flavour mixing* (heuristic)
* **R6208** *S5c: with a general vev metric the condensate bound becomes (1 + M)^2 / 3N; with the |v|^4 metric it stays above 1 at the three tori of s5c-joint (1.04, 1.34, 1.70)* (symbolic bound, numerical values). Matiza R6530, que supone métrica 1.

**Siguiente paso exacto.** Antes de otra búsqueda en S5c, poner el ¼ en `e6_s5c_joint` y repetir el optimizador con dos condiciones más: ningún estado neutro del toro por debajo de 1/√α′ y δ < 0,5 en los tres esquemas. Si entonces el máximo de y_t sigue por debajo de 0,3, apartar S5c con esta lista de hipótesis. En paralelo, buscar una fuente de m₃/₂ distinta del condensado, como propone `local-soft-masses`.

**Reproducir** (unos minutos cada uno, un proceso): `s5c_point3_vacuum.py --save` (§3), `s5c_point3_self.py` (§2), `s5c_point3_zeta.py TORO.pkl 3` (tabla de ζ), `s5c_point3_families.py couplings TORO.pkl | draw | higgs` (§5 a §7), `s5c_point3_slope.py` (§8). Datos: `s5c_point3_zeta.json`, `s5c_point3_vacuum.json` y `s5c_point3_families.json`.

## 10. Reglas de esta revisión, fijadas antes de recalcular

* Los límites son los de `s5c-joint` §10, sin cambios.
* **Cae** si, con una corrección demostrada (con un control exacto), falla una de esas pruebas en ese toro aun eligiendo otra vez los vevs dentro de F = D = 0.
* **Se sostiene con correcciones** si algún número publicado cambia más que su error, pero hay vevs en ese toro que lo pasan todo.
* **Se sostiene** si nada cambia más que su error.
* Aparte se dice si el desarrollo en vevs es creíble, aunque la regla escrita lo dé por bueno.

*Dicho antes de seguir:* al leer los datos guardados he visto un posible error: el término propio de la métrica de los dos vevs del top entra con ½ζ|v|² y, si D = 0 fija s·∂K/∂s, debería entrar con ¼ζ|v|². Eso subiría δ de 0,50 a 0,85. Falta comprobarlo. (*Comprobado después: §2.*)

**Veredicto: el punto 3 cae.**
