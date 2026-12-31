> **Corrección ([build-crack](build-crack.md), 31 de diciembre de 2026).** La regla del final pide demasiado en un punto. No hace falta u d d con 10⁻⁹ a 10⁻⁵: una mezcla de leptón y Higgs desde 10⁻¹³ de μ ya desintegra los gauginos, y el neutrino la limita a unos 10⁻⁴. Cambian R17800 y R17803. Lo que hace falta es un neutrino derecho *ligero*.

**Qué se ha construido:** la primera historia del universo joven con el freno de `build-brake`: qué deja cada desintegración, en qué orden, y cuánto exceso de materia puede nacer por tres caminos.
**Qué predicción o elección cambia:** (1) la próxima cuerda *no* debe conservar la paridad de materia exacta, pero le basta romperla muy poco, con acoplos de 10⁻⁹ a 10⁻⁵; (2) el exceso no puede salir del dilatón: tiene que guardarse antes, en una dirección plana de squarks; (3) ningún tamaño del freno puede quedar suelto con su fase sin masa, salvo que tire fuerte del Higgs.
**Qué es nuevo y qué es comprobación:** nuevos en este repositorio, las cuentas con los números de este freno, la fase suelta como radiación oscura, la anulación de la fase en el camino B y la cota de los neutrinos. Conocidos: los gravitinos del dilatón ([hep-ph/0602061](https://arxiv.org/abs/hep-ph/0602061), [hep-ph/0602081](https://arxiv.org/abs/hep-ph/0602081)) y los tres mecanismos.

# build-excess: el exceso de materia después del dilatón

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R17790 a R17819, solo propuestas. Un autor, un programa, sin lector. Programa: [build_excess.py](../scripts/build_excess.py). Salida: [build_excess.txt](../data/build_excess.txt).

**Elegido:** m, el reparto de energía al empezar, y los factores de orden uno. **Calculado:** anchuras, temperaturas, diluciones y tamaños de fase. **Medido y reproducido sin elegir nada: ninguno.** El camino C llega al número medido, pero con un coeficiente libre.

## 0. Una página

**Paso 1. La pregunta.** Por cada mil millones de fotones quedó algo menos de un protón. Ese sobrante de materia tuvo que nacer en algún momento. En nuestro freno, el dilatón se desintegra tarde y llena el universo de luz nueva, así que borra casi todo lo anterior. ¿Nace el sobrante ahí, o antes?

**Paso 2. En qué se convierte el dilatón.** Tira de cada partícula según cuánto cambia su masa o su fuerza con g. De cada 100 dilatones:

- 92 dan bosones de fuerza y sus compañeros, los gauginos;
- 4 dan gravitinos;
- 4 dan el tamaño suelto y su fase, si existen.

**Paso 3. El orden.** Primero el dilatón, luego el tamaño suelto y al final el gravitino. *El gravitino es el último*, salvo que el tamaño suelto apenas tire de nada.

| Gravitino m | Temperatura tras el dilatón | Tras el gravitino |
|---|---:|---:|
| 10⁶ GeV | 76 GeV | 0,2 GeV |
| 10⁷ GeV | 2 300 GeV | 4 GeV |
| 10⁸ GeV | 72 000 GeV | 120 GeV |
| 10⁹ GeV | 2 × 10⁶ GeV | 3 800 GeV |

Todo ocurre antes de los primeros núcleos. *Eso va bien.*

**Paso 4. El primer fallo.** Cada gravitino acaba en un gaugino. Si la paridad de materia es exacta, el más ligero no se desintegra. Sobra materia oscura entre un millón y cincuenta mil millones de veces. *Con la paridad exacta la historia muere aquí, antes de preguntar por el exceso.*

**Paso 5. Los tres caminos.**

- **A. Neutrinos pesados.** El dilatón los produce si pesan menos que su mitad. Pero su preferencia por la materia tiene un tope, que baja con su masa. Faltan entre 160 y 5 millones de veces. *Falla.*
- **B. Gluinos que decaen en tres quarks.** Hay gluinos de sobra, pero prefieren muy poco la materia: 3 partes en 100 000 como mucho. Solo llega con m de unos 10⁹ GeV y una fase grande. Y este freno da *la misma fase* a todos los gauginos, con lo que el efecto se anula.
- **C. Un exceso guardado antes.** Una combinación de squarks se queda encendida durante la inflación. Al soltarse gira, y ese giro *es* un exceso de quarks. Sobrevive al dilatón. *Llega, en toda la ventana.* Además no pide una fase nueva: le basta el ángulo en que se quedó.

**Paso 6. Un aviso nuevo.** Cada tamaño suelto del freno trae una fase sin masa, y se desintegra en ella. Eso es radiación invisible, y hoy se mediría. Si domina ese tamaño, sobra radiación, a menos que tire del Higgs unas diez o veinte veces más.

**La regla para la próxima cuerda:**

> *La próxima cuerda debe tener una dirección plana u d d cuyo primer freno sea (u d d)², y una paridad de materia rota muy poco (acoplos de 10⁻⁹ a 10⁻⁵), sin tamaños sueltos en el freno.*

Vale si el dilatón de `build-brake` domina antes de desintegrarse, si los escalares pesan cerca de m y si la inflación empuja esa dirección hacia fuera.

*Confianza: pasos 2 y 3, a mano con acoplos de árbol y un programa. Paso 4, estimación con un margen enorme. Paso 5, estimaciones; la anulación de B, a mano y comprobada por código en su parte de familias. Paso 6, a mano.*

## A. Los números y el margen, escritos antes de calcular

- **Lo medido.** Ω_b h² = 0,0224 ± 0,0001 ([Planck 2018](https://arxiv.org/abs/1807.06209), resumen leído). Con T = 2,7255 K son 6,1 × 10⁻¹⁰ bariones por fotón, y 8,7 × 10⁻¹¹ por unidad de entropía.
- **Gravitino m:** de 10⁶ a 10⁹ GeV. Dilatón, 55 m (de 45 a 65). Tamaño suelto, 1,9 m. Escalares, cerca de m. Gauginos, de 0,03 a 0,1 m. Todo, de `build-brake`.
- **Pasa** un camino si, para alguna m de la ventana:
  1. la última desintegración deja más de 4,1 MeV ([1511.00672](https://arxiv.org/abs/1511.00672), resumen leído);
  2. llega a 8,7 × 10⁻¹¹ con un seno de la fase de 1 como mucho, y con acoplos de 1 como mucho;
  3. no sobra materia oscura (Ω h² ≤ 0,12) ni radiación oscura (ΔN_eff ≤ 0,3, margen elegido);
  4. si el exceso nace como leptones, nace por encima de 131,7 GeV ([1404.3565](https://arxiv.org/abs/1404.3565), resumen leído).
- **Frágil** si solo llega con un seno mayor de 0,1. **Falla** si le falta un factor 3 o más en toda la ventana. Los factores de orden uno no se afinan para que pase.

## B. Las anchuras (R17790 a R17792)

Γ = C M³ / M_P².

| El dilatón da | C | Parte | De dónde sale |
|---|---:|---:|---|
| 12 bosones de fuerza | 12/(32π) | 46 % | f = S: acoplo √2, calculado |
| 12 gauginos | igual | 46 % | la misma pareja, calculado |
| 2 gravitinos | κ²/(288π), κ = 3 | 4 % | F del dilatón de `build-brake`; de 0,4 a 10 % si κ va de 1 a 5 |
| cada tamaño suelto y su fase | 1/(32π) | 4 % | acoplo √2 por √(A/(A+n)), calculado en siete casos |
| squarks, Higgs | – | < 1 % | van con (m/M)⁴ o con tres cuerpos; no calculados uno a uno |
| fuerza oculta | – | 0 | condensa a unos 10¹⁴ GeV: no cabe |
| neutrinos pesados | α²x²[(1−4x²)^(3/2) + (1−4x²)^(1/2)]/(32π) | ≤ 0,5 % con α = 1 | x = M_N/M; α = 1 + valores en su masa |

- La última línea es la amplitud del encargo. *La fija la gravedad:* α es el mismo de `build-partner`. Con diez valores en la masa, la parte sube al 11 % (α = 5) o al 32 % (α = 10). *Heuristic:* supone que esos valores siguen a g.
- La segunda copia de nuestras fuerzas no cambia nada: el dilatón cambia las dos a la vez.
- **El tamaño suelto** pesa 1,9 m. *No puede dar dos gravitinos*, por poco. No toca las fuerzas a nivel árbol.

**Su fase (R17792).** En el freno sencillo, un tamaño queda suelto justo cuando ningún U(1) se come su fase. Van siempre juntos. Con dos campos de exponentes n₁ y n₂ y la misma carga,

  acoplo = √(2A) (n₂ − n₁) / √(n₁ n₂ (n₁ + n₂)),  C_fase = acoplo²/(128π).

*Symbolic.* Con A = 50, C_fase va de 0,03 a 0,2 en los casos mirados. Se anula con dos campos iguales, y entonces queda solo un lazo, que es peor. En el Higgs, C ≈ 0,003 κ², con κ = (cambio de su masa²)/m². *Heuristic:* κ no está calculado en ninguna cuerda.

## C. La historia (R17793, R17794)

Integrada con las cinco clases de energía. El gravitino se frena antes de decaer, llega a pesar tanto como la luz y sube la entropía 1,75 veces. No depende de m.

**¿Cuánto dilatón hay?** `build-brake` limita la inflación a H ≤ 1,2 a 1,9 m. El dilatón pesa 55 m, así que apenas se mueve: su parte inicial es ≤ 3(H/55m)² = 0,002. El tamaño suelto sí se mueve: 0,007. *Acaba habiendo tres veces más tamaño suelto que dilatón.* El dilatón domina solo si la inflación recalienta por encima de unas 500 veces su temperatura final.

| Parte del tamaño suelto | C fase | C Higgs | Radiación oscura ΔN | Dilución frente a ninguna |
|---:|---:|---:|---:|---:|
| 0 | – | – | 0,03 | 1,75 |
| 0,007 | 0,05 | 0,3 | 0,19 | 2,5 |
| 0,007 | 0,05 | 0,05 | **1,1** | 2,7 |
| 0,75 | 0,05 | 0,3 | **0,5** | 91 |
| 0,75 | 0,05 | 1,0 | 0,15 | 57 |
| 0,75 | 0,05 | 10⁻⁴ | **1000** | – |

La radiación oscura de un módulo en su axión se conocía en otras cuerdas ([1208.3562](https://arxiv.org/abs/1208.3562)); aquí van sus números para este freno.

## D. Los gauginos que sobran (R17795)

Caso más favorable, un wino, ya con su aniquilación. Ω h² sobre 0,12: 10⁶, 5 × 10⁷, 10⁹ y 5 × 10¹⁰ para m de 10⁶, 10⁷, 10⁸ y 10⁹ GeV. *Heuristic.* Empeora el 10² a 10⁷ de R17622, porque los gravitinos llegan tarde.

**Cuánto hay que romper la paridad (R17800).**

| m | Mínimo para no estropear los núcleos | Mínimo para no diluir | Tope del protón, λ′λ″ |
|---|---:|---:|---:|
| 10⁶ | 2 × 10⁻⁹ | – | 2,5 × 10⁻¹⁹ |
| 10⁷ | 7 × 10⁻¹⁰ | 9 × 10⁻⁹ | 2,5 × 10⁻¹⁷ |
| 10⁸ | 2 × 10⁻¹⁰ | 1,4 × 10⁻⁷ | 2,5 × 10⁻¹⁵ |
| 10⁹ | 7 × 10⁻¹¹ | 1,5 × 10⁻⁶ | 2,5 × 10⁻¹³ |

- El tope es el de la revisión [hep-ph/0406039](https://arxiv.org/abs/hep-ph/0406039), |λ′λ″| < 2 a 3 × 10⁻²⁷ (masa/100 GeV)², llevado a escalares de masa m.
- *Consecuencia:* desde 10⁷ GeV pueden romperse a la vez bariones y leptones con acoplos iguales de 10⁻⁹. **No hace falta paridad de bariones ni de leptones exacta.** Con 10⁶ GeV, sí. Esto corrige en parte el filtro de R17623.
- Por arriba, unos 5 × 10⁻⁵ con m = 10⁷ GeV: con más, los acoplos borrarían el exceso guardado. *Estimación a mano.*
- En valores de 0,37 son de 12 a 21.

## E. Los tres caminos

**A. Neutrinos pesados (R17796).** Hace falta una preferencia ε de 10⁻³ a 4 × 10⁻². El tope para neutrinos escalonados es 3 m_ν M_N/(8π v²) ([hep-ph/0202239](https://arxiv.org/abs/hep-ph/0202239), resumen leído), que doblo por las supercompañeras.

| m | ε pedida | Tope | Falta |
|---|---:|---:|---:|
| 10⁶ | 4 × 10⁻² | 9 × 10⁻⁹ | 5 × 10⁶ |
| 10⁷ | 1,4 × 10⁻² | 9 × 10⁻⁸ | 2 × 10⁵ |
| 10⁸ | 4,5 × 10⁻³ | 9 × 10⁻⁷ | 5 × 10³ |
| 10⁹ | 1,4 × 10⁻³ | 9 × 10⁻⁶ | 160 |

- Con α = 10 y m = 10⁹ faltaría solo un factor 2,4. Es el único rincón, y ya *frágil*.
- **Salida:** dos neutrinos casi iguales saltan ese tope. Un trío de orden tres podría darlos. No lo he mirado.
- Con m = 10⁶ GeV el dilatón deja 76 GeV, menos de 131,7: los leptones ya no pasan a quarks.

**B. Superpartículas que decaen (R17797, R17798).** El gaugino más ligero no sirve: no le queda ningún canal con otra cuenta de bariones. Sirve el gluino, con el bino por medio. Adapto la fórmula de [1507.05584](https://arxiv.org/abs/1507.05584) cambiando los papeles de bino y gluino:

  ε ≈ 2 α_Y (M_bino M_gluino/m²) f₂ sen(2φ) ≤ 3,3 × 10⁻⁵.

| m | Seno pedido |
|---|---:|
| 10⁶ | 7 (imposible) |
| 10⁷ | 2,4 (imposible) |
| 10⁸ | 0,8 |
| 10⁹ | 0,24 |

- Pide λ″ ≳ 0,3, y entonces λ′ casi nulo: paridad de leptones prácticamente exacta. Con λ′ en vez de λ″, el mismo ε y un factor 0,35 menos.
- Si domina el tamaño suelto, la dilución sube unas 30 veces más y *falla en toda la ventana*.
- **La fase es cero en este freno.** W tiene tres constantes complejas, W₀, B y f. Hay tres giros libres: el axión, la simetría R y Z. Todo se hace real, y los tres gauginos salen con la misma fase, también a un lazo. *Symbolic*, si cada masa pesada viene de un solo producto; con sumas de productos distintos puede quedar una fase, no calculada.
- **Mezclar familias no ayuda.** Sumando todas las familias ligeras, la parte imaginaria se anula: queda λ†(matriz hermítica)λ. *Symbolic*; comprobado en 200 sorteos (8 × 10⁻¹⁶, frente a 0,1 en el control).
- **Para `build-phase3`:** este camino pediría términos A con fases distintas de sus Yukawas, y un seno de 0,24 o más. No lo he calculado con squarks nacidos del gravitino.

**C. El exceso guardado (R17799, R17801).** Mecanismo de Affleck y Dine, como en [hep-ph/9507453](https://arxiv.org/abs/hep-ph/9507453). Dirección u d d, con W = C₆ (u d d)²/M_s³ y M_s = 5 × 10¹⁷ GeV.

- Giro integrado, con 12 ángulos de partida: 0,28 de media cuadrática (0,1 a 0,5 según el empuje).
- *Condición del freno.* Con H ≤ 1,5 m, el empuje de la inflación debe superar 0,44 H². Con menos, la dirección no se enciende.
- Exceso ∝ m / √C₆ / (parte inicial del dilatón).

| m | C₆ que da lo medido, si solo hay dilatón | en valores de 0,37 | C₆ si el dilatón empieza en 0,002 |
|---|---:|---:|---:|
| 10⁶ | 5 × 10⁻⁷ | 14 o 15 | 0,1 |
| 10⁷ | 5 × 10⁻⁵ | 10 | 12 |
| 10⁸ | 5 × 10⁻³ | 5 o 6 | 1 200 |
| 10⁹ | 0,5 | 0 o 1 | 10⁵ |

- Con C₆ de tamaño natural (1) la historia segunda pide m de unos 3 × 10⁶ GeV y la primera 1,5 × 10⁹, justo fuera de la ventana. *No es una predicción:* hay al menos dos números libres, C₆ y la historia, para un solo número medido.
- Si en la segunda C₆ es menor que lo pedido, *sobra* exceso; un tamaño suelto que diluya unas 30 veces lo compensa.
- **Un neutrino pesado también crea (u d d)².** Si N se acopla a u d d con acoplo k, da C₆ = k² M_s/(2 M_N). Con M_N = 10¹⁵ GeV, C₆ = 250 k². En la primera historia y con m = 10⁸, k ≤ 0,004.
- La dirección L H_u sirve peor: pide que el neutrino más ligero pese menos de 3 × 10⁻⁹ eV (o 10⁻⁶ eV en la segunda historia y m = 10⁹).
- Manchas de composición: H/(2πφ) es de 10⁻⁶ o menos. No molestan.

## F. Nuestras cuerdas (R17802)

| | Neutrinos derechos | A | B | C | Paridad |
|---|---|---|---|---|---|
| **M1** | 2 × 10¹⁴ GeV o más (R8179, `m1-exact`) | cerrado: caben hasta 3 × 10¹⁰ | cerrado: la paridad prohíbe u d d | **permitido por clases** | exacta: *sobran gauginos* |
| **M65** | sin calcular | sin decidir | cerrado | sin contar | solo la de materia (R17647): *sobran gauginos* |
| M56 | 10¹³ GeV o más (`core-neutral`) | cerrado | – | – | de materia |

- *M1, a mano, con las clases de R13800 (punto sin el campo 60.0).* Un producto permitido suma 1 módulo 3. Con u de clase 1, d de clase 0 y otro d de clase 1, (u d d)² suma 2 × 2 = 4, que es 1. **Permitido.** No sé cuántos valores lleva ni si su coeficiente es cero.
- **Ni M1 ni M65 pasan tal como están guardadas.** Lo que falla no es el exceso, es la paridad exacta. Haría falta encender muy poco un campo impar. No lo he buscado.
- En general, A pide un neutrino derecho por debajo de 27 m. Con 0,05 eV, eso es un Yukawa menor de 0,007 aun con m = 10⁹ GeV.

## G. Límites

- Factores de orden uno puestos a 1. κ = 3 no incluye la mezcla del dilatón con Z.
- Las masas son las de `build-brake`: K sencillo. Si los escalares pesaran como los gauginos, B mejoraría unas 100 veces.
- B usa una fórmula adaptada, no un cálculo propio de los dos lazos de color.
- C no incluye las bolas de carga que puede formar el condensado, ni el calor durante la inflación.
- El Higgs y el tamaño suelto: solo una estimación.
- La leptogénesis térmica antigua queda diluida: a mano, solo se acercaría con m de 10⁹ GeV.
- Con el dilatón muy caliente el freno podría soltarse. No lo he mirado.
- No rompo a sabiendas ninguna de las 32 frases; no las he repasado.

**Ejecutado:** `build_excess.py` (13 segundos) y `ruff`. Ni pytest ni Lean. De las referencias, he leído la parte usada de 1507.05584, hep-ph/0602061, hep-ph/9507453, hep-ph/0406039 y 1208.3562; de las demás, el resumen.

## H. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R17790 | Tree-level dilaton of the brake: 46 per cent gauge bosons, 46 gauginos, 4 gravitinos (0.4 to 10), 4 per loose size with its phase; width 0.26 M^3/M_P^2 | symbolic couplings; heuristic for the gravitino factor |
| R17791 | The dilaton decays to a heavy neutrino pair with strength alpha M_N/M_P, alpha = 1 + field values in the mass; at most 0.5 per cent for alpha = 1 | symbolic, simplest K; heuristic for alpha > 1 |
| R17792 | In the simplest brake every loose size comes with a massless phase and decays to it with coupling sqrt(2A)(n2-n1)/sqrt(n1 n2 (n1+n2)) for two fields of equal charge | symbolic |
| R17793 | Order of decays: dilaton, loose size, gravitino; the dilaton leaves 76 GeV to 2e6 GeV and the gravitino 0.2 to 3800 GeV for m of 1e6 to 1e9 GeV, all before the nuclei | numerical, given the widths |
| R17794 | With inflation below 1.5 m the dilaton starts with at most 0.2 per cent of the energy and a loose size with 0.7; if the loose size dominates, dark radiation asks its width to Higgs pairs to be about ten times that to its phase or more | heuristic + numerical |
| R17795 | With exact matter parity the gravitinos of the dilaton leave 1e6 to 5e10 times too many stable gauginos | heuristic |
| R17796 | Heavy neutrinos from the dilaton miss the measured excess by 160 to 5e6 for a hierarchical spectrum with alpha = 1; by 2.4 at best with alpha = 10 and m = 1e9 GeV | heuristic |
| R17797 | Gluino decays to three quarks reach the excess only with sin of 0.8 (1e8 GeV) or 0.24 (1e9), and not if a loose size dominates | heuristic, adapted formula |
| R17798 | One hidden force, one constant and one neutral lift give all gauginos the same phase, and quark-squark mixing summed over light families gives no asymmetry | symbolic; numerical check of the flavour sum |
| R17799 | A flat direction u d d stopped by C6 (u d d)^2/Ms^3 gives the measured excess for C6 of 5e-7 to 0.5 (m of 1e6 to 1e9 GeV) if the dilaton holds all the energy | numerical rotation, heuristic history; C6 free |
| R17800 | Matter parity broken by couplings of 1e-9 or more removes the gauginos; from m = 1e7 GeV baryon and lepton number may both break at that size with the proton safe | heuristic + literature |
| R17801 | In this brake the flat direction needs a push above 0.44 H^2 during inflation | symbolic given H = 1.5 m |
| R17802 | M1 and M65 fail as stored by exact matter parity, not by the excess; the class rule of M1 allows (u d d)^2 | by charges |
| R17803 | Rule: a flat u d d direction first stopped by (u d d)^2, matter parity broken by 1e-9 to 1e-5, no loose size in the brake | judgement |

R17804 a R17819 quedan libres.

**Mapa.** «Una fuerza y una constante»: *vivo*, con dos condiciones más. M1: *candidata*, abierta por la paridad exacta. M65: *abierta*, por lo mismo.

## I. Siguiente paso

Uno: **en M1, contar cuántos valores lleva el primer (u d d)² permitido y el primer producto impar que rompe la paridad.** Si el segundo cae entre 12 y 21 valores al encender un campo impar, M1 tiene una historia completa. Son cuentas de cargas, sin resolver vacíos.
