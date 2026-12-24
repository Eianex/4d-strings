# Decisión sobre S5c: el vacío existe hasta orden 16, no a todos los órdenes, y las fuerzas siguen sin cerrar

Tarea `s5c-decision`, opus-5.5-high (Opus 5.6), 23 de diciembre de 2026. Continúa [`vacuum-v18.md`](vacuum-v18.md).

«Vev» es el valor de un campo en el vacío. «Orden n» es un término con n vevs. W es el superpotencial. F = 0 y D = 0 son las condiciones para que el vacío no rompa la supersimetría. Un «par» es un D–dᶜ o un H_u–L. m_S es la masa común de las superpartículas y los sobrantes; m₃/₂, la del gravitino. A es el área del toro del plano 3, y z sus cuatro módulos (z = 0 es el punto racional). κ es el signo relativo de unos acoplos de orden 5 que nadie ha calculado.

## 1. Resultado

**Veredicto: seguir con S5c, pero solo para un cálculo, el de los seis acoplos de orden 5 (§8).** El vacío pasa la prueba. Las fuerzas, no: si m_S es la del gravitino, fallan por poco.

1. **A todos los órdenes es imposible.** Con F = W = 0 exacto no pueden pesar a la vez todos los pares. Está comprobado sobre los 2²⁴ conjuntos de vevs posibles, con programas enteros y no con muestras. **Precisión (24 de diciembre):** depende de que no se anulen 387 coeficientes de orden 18 y 20 que nadie ha calculado ([`local-s5c-check.md`](local-s5c-check.md)).
2. **Hasta orden 16 es posible.** Hay **384 conjuntos de vevs** que cumplen (a), (b), (c) y (d) a la vez. En todos, el primer término de W tiene orden 18 y rompe F = 0 a orden 17. Necesitan una condición sobre z.
3. **La condición que abre la puerta es «a todos los órdenes».** Cambiarla por «hasta orden 16» basta. Es la situación de Kappl y otros ([0812.2120](https://ar5iv.labs.arxiv.org/html/0812.2120)): una simetría R aproximada deja un W diminuto.
4. **Hay otra puerta: dejar ligero un par de cada tipo.** Así salen 96 conjuntos con W = 0 a todos los órdenes. Piden tres condiciones sobre z.
5. **Vuelve el orden de masas.** El bottom y el tau pesan a orden 2, y la segunda familia a orden 4 en el conjunto estudiado.
6. **El ajuste de las fuerzas vuelve a existir, pero no es coherente con el gravitino.** Con A = 25 sale m_S ≈ 4–8·10⁹ GeV y α₃ = 0,105–0,129. A esa m_S el condensado oculto da m₃/₂ ≈ 10¹⁵–10¹⁷ GeV.
7. **Si se exige m_S = m₃/₂, a 1/α₁ le faltan de 2,2 a 2,9 unidades con A = 25.** El criterio fijado en `vacuum-v21` era 2. Con él, **este vacío también queda descartado en la dirección (−0,4x, −x) del toro.** V18 fallaba por 3,1.

## 2. Qué paridad de materia puede haber

He buscado todas las simetrías de dos valores que prohíben udd, QLd y LLe y permiten las masas necesarias. *Symbolic.*

* Solo seis dejan únicamente la hipercarga con D = 0. Tienen 40, 27, 27, 27, 24 y 24 campos pares.
* El par oculto 3·3̄ es par solo en las dos de 24 campos. Son imagen una de otra en el espejo.
* Otras dos, de 37 y 31 campos, también lo tienen par, pero dejan una fuerza U(1) de más.

Por tanto, (b) y (d) juntas fijan los campos que pueden tener vev: esos 24. Entre ellos, los que el espejo deja en su sitio no dan ningún término en W. **La simetría σ, que sostenía a V18 y V20, aquí no añade nada.** Las simetrías R restantes tienen orden 3, y salen de la red de cargas.

## 3. Por qué no puede ser a todos los órdenes

Con coeficientes genéricos, F = W = 0 exacto exige que ningún monomio de W quepa en el conjunto de vevs.

| paso | número |
|---|---:|
| monomios mínimos de W (orden 4: 9; orden 5: 18; orden 18: 342; orden 20: 45) | 414 |
| conjuntos máximos que no contienen ninguno | 364 |
| de ellos, sin solución de D = 0 | 177 |
| con D = 0 pero con fuerzas U(1) de más | 79 |
| con D = 0 y solo la hipercarga | 108 |
| **con todos los pares pesados a algún orden** | **0** |

Hacen falta 3 + 4 pares D–dᶜ y 3 + 4 pares H_u–L (pares e impares bajo la paridad). Con el top a orden 2, lo máximo es 3 + 3 y 3 + 3, o 2 + 4 y 3 + 4. *Symbolic*, exhaustivo.

**Hipótesis exactas:** coeficientes genéricos salvo las cancelaciones del espejo; solo tienen vev los 52 campos neutros; la paridad es de dos valores y el 3·3̄ es par; solo queda la hipercarga.

## 4. Los vacíos hasta orden 16

| filtro, acumulado | conjuntos |
|---|---:|
| sin W hasta orden 12 | 8 535 840 |
| top a orden 2 | 2 820 011 |
| los siete D–dᶜ pesados | 22 998 |
| los siete H_u–L pesados | 22 998 |
| dos familias down y de leptones | 12 918 |
| F resoluble, D = 0, solo la hipercarga | **384** |

En los 384 el par oculto 3·3̄ pesa a orden 3. En 216 tienen masa dos familias down y de leptones; en 168, las tres. El sector up tiene dos familias, y el quark up llega hacia orden 16.

He resuelto uno con 15 vevs: {8, 10, 11, 20, 21, 22, 25, 26, 27, 29, 31, 33, 35, 38, 40}. Los coeficientes de orden 5 son al azar.

| | valor |
|---|---|
| sorteos resueltos (F hasta orden 5 y D) | 17 de 24, con los dos signos de κ |
| vevs; \|z\| | 0,01–0,29; 0,32–0,77 |
| pares, en unidades de 1/√α′ | de 3·10⁻⁷ a 0,15; el más ligero de cada sorteo, por debajo de 2·10⁻⁴ |
| par oculto 3·3̄ | 1,6·10⁻⁴–0,02 |
| bottom y tau; segunda familia | orden 2; orden 4 |
| charm / top, estimación geométrica anterior | 0,008 con A = 25 (medido: 0,003) |
| masa del Higgs por W | orden 27 |
| QQQL y uude (protón) | permitidos desde orden 4 |

* **F a órdenes 6–16** no tiene términos, porque W empieza en 18. El desajuste de orden 17 no lo he corregido. Con coeficientes de tamaño 1, W vale entre 10⁻²¹ y 2·10⁻¹³.
* **μ** por W es mucho menor que ese W. Tendría que venir del potencial de Kähler, del orden de m₃/₂ por vevs. *Heuristic.*
* **Contenido ligero:** el del Modelo Estándar, un par de Higgs, y los octetes, tripletes y (3,2) cerca de m₃/₂.
* **Neutrinos:** la matriz de los dextrógiros es completa a orden 11 como tarde. m_ν ~ 10⁻³ eV es una estimación gruesa. *Heuristic.*

## 5. Las fuerzas

Dos lazos, Modelo Estándar por debajo de m_S, umbrales de la cuerda y masas calculadas de los pares. 17 sorteos.

**m_S libre** (tres números ajustados, g_st, m_S y A, para tres acoplos: no predice nada):

| | encajan α₁ y α₂ | m_S (GeV) | g_st | α₃(M_Z) (medido: 0,118) | m₃/₂ del condensado (GeV) |
|---|---:|---|---|---|---|
| punto racional | 3 | 1,0–1,2·10⁹ | 2,4–2,5 | 0,094–0,097 | 6–9·10¹⁵ |
| A = 22,6 | 16 | 3–7·10⁹ | 1,8–2,5 | 0,102–0,125 | 10¹⁵–2·10¹⁷ |
| A = 25 | 16 | 4–8·10⁹ | 1,7–2,4 | 0,105–0,129 | 10¹⁵–10¹⁷ |
| A = 29,5 | 17 | 5–11·10⁹ | 1,7–2,3 | 0,106–0,135 | 10¹⁵–2·10¹⁷ |

**m_S = m₃/₂** (dos números ajustados para tres acoplos; en el punto racional, uno):

| | m_S (GeV) | g_st | fallo en 1/α₁ | fallo en 1/α₃ |
|---|---|---|---|---|
| punto racional | 0,6–1,5·10¹¹ | 1,35–1,43 | −3,3 a −2,5 | −1,0 a +0,3 |
| A = 22,6 | 1,4–3,7·10¹¹ | 1,27–1,33 | −3,0 a −2,2 | 0,0 a +1,3 |
| A = 25 | 1,6–4,1·10¹¹ | 1,26–1,32 | −2,9 a −2,2 | +0,2 a +1,5 |
| A = 29,5 | 2,0–5,0·10¹¹ | 1,24–1,31 | −2,9 a −2,1 | +0,5 a +1,8 |

* **Por qué el gravitino sale tan pesado.** El par oculto 3·3̄ ya tiene masa, que es lo que pedía la paridad. Sin quarks ligeros, y con g_st ≈ 2, el SU(3) oculto se hace fuerte casi en la escala de la cuerda. Ahí la fórmula del condensado ya no es fiable. Lo seguro es que no da 10¹⁰ GeV.
* **El W de orden 18 no lo sustituye.** Da m₃/₂ entre 0,005 y 5·10⁵ GeV: demasiado poco.
* **Crecer en A casi no ayuda:** de 22,6 a 29,5 el fallo en 1/α₁ baja 0,1.
* Las masas de los pares usan coeficientes al azar.

## 6. La otra puerta: un par ligero de cada tipo

Los 96 conjuntos no tienen W a ningún orden, y μ = 0 a todos los órdenes. Tres condiciones sobre z anulan tres acoplos de orden 4 y dejan una sola línea de toros.

* Con acoplos de orden 5 al azar no hay solución en ninguno de los 96.
* **Si esos acoplos conservan en la línea la simetría de permutación de los tres campos, sí la hay:** 24 de 24 sorteos en un conjunto de 14 vevs, con |z| = 0,4 fijado a mano. Esa simetría es una suposición. *Conjecture.*
* Las fuerzas no mejoran. Con A = 25 encajan 7 de 24 casos si m_S es libre, con g_st ≥ 2,3. Con m_S = m₃/₂ faltan de 2,5 a 3,0 unidades de 1/α₁.
* No he mirado si en esa línea aparecen estados cargados sin masa.

## 7. Estado y límites

| afirmación | estado |
|---|---|
| las seis paridades; las de 24 son las únicas que sirven | symbolic |
| imposible a todos los órdenes (§3) | symbolic, con sus hipótesis |
| 384 y 96 conjuntos | symbolic, con rangos genéricos |
| soluciones de F y D | numerical, coeficientes de orden 5 al azar |
| fuerzas | numerical, a partir de esos sorteos |
| gravitino, μ, neutrinos | heuristic |
| existe un vacío de S5c que cumple (a)–(d) hasta orden 16 | conjecture hasta calcular los seis acoplos |

* **Falta saber si la condición sobre z se cumple cerca de A ≈ 25 en (−0,4x, −x).** Los sorteos usan |z| = 0,3–0,8 sin comprobar que sea el mismo toro que da los umbrales y el charm. He combinado las dos cosas como si fueran compatibles.
* El dilatón y el área no están fijados.
* No he considerado vevs de campos cargados bajo el SU(3) oculto, ni paridades de más de dos valores.
* El censo parte de «sin W hasta orden 12». Un W que empiece antes, con cancelaciones entre términos, queda fuera.

## 8. Decisión y siguiente paso

**Seguir, con un solo cálculo y una regla de parada.** A favor: es la primera vez que las cuatro condiciones caben juntas. En contra: las fuerzas fallan por 2,2–2,9 unidades, y el sector oculto no da la escala que hace falta.

1. **Calcular los seis acoplos de orden 5**: κ en z = 0 y cómo cambian con z hacia (−0,4x, −x). Son correladores de cinco puntos de la CFT ya construida.
2. **Si la condición sobre z no se cumple en ningún toro con charm ligero, apartar S5c.**
3. **Si se cumple**, repetir §5 con esos coeficientes y en ese toro. **Si a 1/α₁ le siguen faltando más de 2 unidades con m_S = m₃/₂, apartar S5c.**

No merece la pena más fenomenología de S5c antes del punto 1.

## 9. Títulos propuestos

1. *S5c, matter parity with the hidden 3 3bar even and only hypercharge unbroken: exactly two Z2, mirror images of each other, with 24 even neutral fields; no mirror type R symmetry adds anything there* (symbolic)
2. *S5c, no-go: with generic coefficients no set of the 24 even neutral fields has F = W = 0 to all orders, D = 0, only hypercharge and all but one Higgs pair heavy; 364 maximal sets, each excluded* (symbolic)
3. *S5c, 384 supports have no W below order 18, matter parity, the top at order 2, two or three families of down quarks and leptons and all pairs heavy; F = 0 through order 16 needs a condition on the moduli of plane 3* (symbolic for the supports, numerical for one of them with random couplings of order 5)
4. *S5c, 96 supports have W = 0 to all orders with one light D and one light H_u L pair; they need three conditions on the moduli of plane 3 and a further relation among couplings of order 5* (symbolic; the solutions are a conjecture)
5. *S5c, three forces in the vacua without W below order 18: they fit with m_S = 4-8e9 GeV at A = 25, but the hidden condensate then gives a gravitino of 1e15-1e17 GeV; with m_S = m_3/2 the miss of 1/alpha_1 is 2.2 to 2.9* (numerical, random masses)

## 10. Reproducir

```bash
export PYTHONPATH=src:agents/opus-5.5-high/scripts:agents/opus-5.5-high/exotics OPENBLAS_NUM_THREADS=1
python agents/opus-5.5-high/scripts/e6_s5c_decision.py all --save
```

También acepta un solo modo: `parities`, `exact`, `census`, `star`, `forces`, `"one pair, census"`, `"one pair, star"` o `"one pair, forces"`. Datos en [`e6_s5c_decision.json`](../data/e6_s5c_decision.json). Comprobado: `ruff check` y una ejecución de cada modo. No hay test nuevo.
