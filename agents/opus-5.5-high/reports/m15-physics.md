# M15 ante el experimento: la pareja extra se desintegra, pero el protón no aguanta en ningún punto guardado

> **Nota (integración 33, 28 de diciembre de 2026).** La escala de 10⁷ a 10⁹ GeV de R8633 suponía pesada toda la materia de la SU(3) oculta. Con la pareja Q ligera queda siempre un par sin masa de W, y la escala baja a cerca de 10⁶ GeV: R8633 queda sustituido por R8786.

> **Corrección (integración 31, 27 de diciembre de 2026).** `m15_physics_sizes.py` medía los acoplos con una potencia de 2,5 de menos si llevan tres campos cargados y con dos si llevan cuatro (lo encontró [d-couplings.md](d-couplings.md)). Rehecho: los **siete** puntos guardados quedan por debajo del límite de p → νK⁺, no seis (R8625); la pareja Q pide compañeras por encima de unos **47 TeV**, no 12 (R8626, `m15_physics_power.py`); esa pareja vive seis veces menos (R8623); las masas de neutrinos del balancín suben seis veces (R8631). Los términos de K estaban bien. Además, lo que aquí se llama M9 es **M17** = A2875013B181; M9 es A2875013B181:0:2.

Tarea `m15-physics`, `opus-5.5-high` (Opus 5.6), 27 de diciembre de 2026. IDs propuestos R8620 a R8634, sin revisar. Continúa [relations-3.md](relations-3.md). M15 = 3D9BBDB6B447.

# Resultado

**1. La pareja extra Q no es estable: M15 no cae por ahí.** Las cargas permiten en W el término X·L·d, que la lleva a un quark y un leptón. En los puntos guardados vive menos de una milmillonésima de segundo. La nucleosíntesis primordial pide menos de 0,1 s.

**2. «Prohibido en W» no protege al protón.** La simetría prohíbe los cinco operadores conocidos, pero deja otros dos caminos:

* **Las parejas pesadas de quarks d de M15.** Cinco de las seis se acoplan a la vez a quark-leptón y a quark-quark. La más ligera pesa entre 4·10⁶ y 10¹³ GeV. **En seis de los siete puntos guardados la vida media de p → νK⁺ sale por debajo del límite, de 40 veces a 10¹³ veces.** En el séptimo queda en el límite.
* **La propia pareja extra.** Falla en ese séptimo punto si las compañeras están a 3 TeV, y pasa a partir de unos 12 TeV.

**Ninguno de los siete puntos supera todas las pruebas.** Esto descarta los puntos, no el contenido: los tamaños dependen de vevs y coeficientes sorteados. Que los dos caminos estén abiertos no depende de ellos.

**3. Unir las fuerzas y proteger el protón tiran en sentido contrario en M15.** Para acercar las fuerzas hay que aligerar parejas d, y casi todas son las peligrosas. Por cargas no es una prohibición. Dos contenidos lo tienen mucho mejor: **B5D572C08D8E** (2 peligrosas de 5) y **M9 = A2875013B181** (3 de 6).

**4. Corrección a relations-3.** De los 34 contenidos «que pasan por cargas», **solo 19 conservan el espectro ligero**. En los otros 15, entre ellos M1 y M4, W da masa a una familia o al Higgs H_d. Los patrones {u,d} desaparecen todos.

**5. Lo demás.** No queda ninguna fuerza oculta en el punto: nada calculado rompe la supersimetría, y m_S está elegida. El cero de grado 12 no es un cero a todos los grados. No hay materia oscura asegurada por la simetría.

Etiquetas: **[cargas]** no depende de coeficientes ni de fases; **[punto]** depende de los vevs de un cero con coeficientes sorteados y vale como orden de magnitud.

## 1. La pareja extra

**Notación.** X es el doblete de quarks extra y X̄ su compañero. θ es la clase de la materia ligera, los Higgs tienen clase 0, W clase 2θ y K clase 0, siempre módulo 3 y salvo hipercarga. Las compañeras pesan m_S y la cuerda M_s ≈ 10¹⁸ GeV.

**Las clases de X y X̄ son 0, como las de los Higgs. [cargas]** Por eso no se mezcla con los tres Q, y la pregunta era real. Lo que se permite:

| término | dónde | efecto |
|---|---|---|
| X L d | W, sin supresión | X → quark + leptón |
| X Q Q H_d / M_s, X̄ u d H_u / M_s | W | X → dos quarks |
| X u L† / M_s | K | X → quark + leptón, más lento |

**Vida media. [punto]** El acoplo X L d sale de términos de grado 16 o mayor. Vale de 3·10⁻⁸ a 10⁻⁴ en los tres ceros. X vive de 10⁻²² a 5·10⁻¹⁰ s según el punto. Haría falta un acoplo menor que 3·10⁻¹³ para llegar a 0,1 s. Sin él quedaría el término de K, con unos miles de segundos: demasiado.

El fermión de X es impar bajo la paridad R aproximada. Se desintegra en quark, leptón y la compañera más ligera, también muy deprisa, **si pesa más que ella**. Eso es una condición sobre masas que nadie ha calculado.

**Aceleradores.** El escalar de X es un leptoquark. ATLAS excluye leptoquarks escalares por debajo de 1,8 TeV (electrones) y 1,7 TeV (muones), si siempre dan un leptón cargado ([2006.05872](https://arxiv.org/abs/2006.05872)). Con 3 TeV pasa. Si viviera más de un nanosegundo se aplicarían búsquedas de partículas de larga vida, que cubren masas hasta 3 TeV ([2205.06013](https://arxiv.org/abs/2205.06013)). La cota de 0,1 s es de [astro-ph/0408426](https://arxiv.org/abs/astro-ph/0408426).

**Los otros patrones. [cargas]** Una pareja (X, X̄) con masa de K tiene clases (c, −c):

* c = 2: X̄ toma masa de W con una familia. Desaparece una familia.
* L con c = 1: L̄ toma masa de W con H_d. Desaparece H_d.
* d con c = 0: se acopla sin supresión a QL y a ud. Desintegra el protón a la escala m_S.
* {W,W}: solo se desintegra con 1/M_s, en unos miles de segundos: chocaría con la nucleosíntesis. No aparece entre los 34.

Aplicado a todas las soluciones guardadas de los 34 contenidos:

| patrón | contenidos con alguna solución | conservan el espectro ligero |
|---|---:|---:|
| {Q} | 16 | **15** |
| {L,e} | 19 | **4** (E62FC0CF2572, 81E8F566CDFC, DA77FD62786F, B279384404F5) |
| {u,d} | 4 | **0** |

En las 19 supervivientes la pareja extra tiene siempre la clase del Higgs. Lo observo; no lo he deducido. Las cuatro de {L,e} no tienen X coloreada, pero sus fuerzas fallan al menos por 4,9 (tabla de relations-3).

## 2. El protón

**Las parejas d pesadas. [cargas]** Las clases de los seis pares d que pesan desde W son:

| pares | clases (d, d̄) | se acoplan a | ¿peligro? |
|---:|---|---|---|
| 3 | (0, 2) | Q L y u d | sí |
| 2 | (2, 0) | Q Q y u e | sí |
| 1 | (1, 1) | Q H_d | no |

Son como los tripletes de color del Higgs en los modelos de gran unificación. Su intercambio da los contactos QL u†d† y QQ u†e†, que Astra demuestra permitidos en R2404. La novedad es la escala: **se dividen por la masa de la pareja, no por la de la cuerda.** A la escala de la cuerda darían unos 10⁴⁴ años.

**Tamaños. [punto]** Mediana y extremos de veinte sorteos. El límite es 5,9·10³³ años ([1408.1195](https://arxiv.org/abs/1408.1195)).

| punto | m_S (GeV) | d peligrosa más ligera (GeV) | p → νK⁺ por ella (años) | por X (años) | fallo de fuerzas |
|---|---:|---:|---|---:|---:|
| cero 1 | 3·10³ | 3·10⁸ | 7·10³⁰ (4·10²⁷ a 5·10³²) | 10⁴⁸ | 4,8 |
| cero 2 | 3·10³ | 3·10⁸ | 5·10³⁰ (4·10²⁸ a 5·10³²) | 10⁴⁸ | 4,8 |
| cero 3 | 3·10³ | 9·10¹² | **4·10³³** (3·10³¹ a 2·10³⁶) | **2·10³¹** | 4,8 |
| movido 1 | 3·10³ | 10¹⁰ | 6·10²³ | 10³⁸ | 3,3 |
| movido 2 | 10⁶ | 2·10¹² | 2·10³² (3·10³⁰ a 9·10³³) | 10⁴³ | 2,8 |
| movido 3 | 3·10³ | 10⁷ | 5·10²⁰ | 10⁴² | 2,2 |
| movido 4 | 3·10³ | 4·10⁶ | 10²² | 10⁴² | 2,2 |

* La vía de X va como 1/m_S⁴ en la vida media: en el cero 3 pasa con m_S ≳ 12 TeV. La vía de las d no depende de m_S.
* El canal e⁺π⁰ pasa en los ceros 1 a 3, mirando la mediana. Límite: 2,4·10³⁴ años ([2010.16098](https://arxiv.org/abs/2010.16098)).
* Los sabores no son los reales: en M15 la segunda familia es mil veces demasiado ligera. Con familias correctas los números cambiarán.
* Los ceros 1 y 2 son casi el mismo punto.

**Fuerzas contra protón.** Programa lineal con masas libres: esto es lo que dejan las cargas, no un punto calculado. Mínimo fallo de las fuerzas si las cinco d peligrosas no bajan de cierta masa y las demás llegan a 10⁻⁴ M_s:

| masa mínima de las peligrosas (M_s) | M15, m_S = 3 TeV | M15, 10 TeV | B5D572C08D8E, 10 TeV | M9, 10 TeV |
|---:|---:|---:|---:|---:|
| 10⁻⁴ | 0,3 | 0 | 0 | 0 |
| 10⁻³ | 0,5 | 0,2 | 0 | 0 |
| 10⁻² | 1,2 | 1,1 | **0** | **0** |
| 10⁻¹ | 2,1 | 2,0 | 0,3 | 0,1 |

*Añadido en la integración 30: según los mismos datos, DC325ED092F7 también llega a cero con las peligrosas en 10⁻² y 10 TeV, aunque tiene seis y su 1/α común baja a 3,7.*

Con acoplos de tamaño g y g′ el protón pide M ≳ 2·10¹⁵ GeV · √(g g′). Los 15 contenidos {Q} tienen entre 2 y 7 parejas peligrosas: ninguno se libra del todo.

**Lo que genera K después de romper la supersimetría.** En M15 el grupo de clases, quitada la hipercarga, es exactamente Z₃. Entonces s = 0 en la notación de Astra (R2404), y udd y QdL reaparecen. **[cargas]** Su tamaño es m_S/M_s, unas 2·10⁻¹⁵ a 3 TeV, por productos de vevs. **[punto]** El producto de los dos acoplos sale entre 4·10⁻³⁵ y 3·10⁻²⁹ a 3 TeV. El protón pide menos de 3·10⁻²⁷·(m/100 GeV)², o sea 3·10⁻²⁴ ([hep-ph/0406039](https://arxiv.org/abs/hep-ph/0406039), ec. 6.110). **Pasa con al menos cinco órdenes de margen.** En el punto a 10⁶ GeV da 10⁻²⁴ contra 3·10⁻¹⁹. Donde los productos de vevs superaban 1 los he puesto a 1.

## 3. El resto del espectro ligero

**Fuerzas que quedan. [cargas]** Solo color, débil e hipercarga. Los 42 vevs rompen las 14 cargas restantes y todo el sector oculto. No hay B − L ni paridad de materia exactas. La simetría discreta es Z₃ y nada más. No queda materia oculta cargada bajo una fuerza oculta intacta.

**Campos neutros. [cargas]** Son 126: 51 de clase 0, 28 de la clase de W y 47 de clase θ, como neutrinos derechos.

* **El cero no está completo.** Cada campo de la clase de W impone una ecuación F = 0. relations-3 resolvió 11 hasta grado 12. **Las otras 17 aparecen después**, desde grado 13 o 15 según el punto y hasta grado 37 en los ceros. Hay 28 ecuaciones para como mucho 26 incógnitas complejas con esos 42 vevs: no se cierran sin encender más campos. Con los 51 hay 29 incógnitas: puede haber solución, no la he buscado.
* **Lo que falta no es pequeño. [punto]** El mayor término pendiente vale de 2·10⁻⁸ a 10⁻³ M_s². Unas compañeras a 3 TeV solo admiten unas 5·10⁻¹⁵ M_s².
* Las 15 direcciones libres de relations-3 dejan de serlo a grados altos. No sé qué masa toman. Si alguna quedara a m_S habría que mirar su efecto en la nucleosíntesis.

**Neutrinos.** El operador es L L H_u H_u, permitido **[cargas]**. Hay dos fuentes: el término directo, menor que 10⁻⁸ eV, y el intercambio de los 47 neutros N. Los siete N más ligeros dominan. **[punto]**

| punto | N más ligeros (GeV) | neutrino más pesado (eV) | veredicto |
|---|---|---|---|
| ceros 1 y 2 | 10² a 10⁵ | 10⁷ a 10⁹ | excluido |
| cero 3 | 10¹¹ a 10¹³ | 0,03 a 3 | tamaño correcto |
| movido 1 | 10⁸ a 10¹¹ | 0,01 a 0,4 | tamaño correcto |
| movido 2 | 10¹¹ a 10¹³ | 3·10⁻⁴ a 0,2 | posible |
| movidos 3 y 4 | 10⁷ a 10¹⁰ | 10⁻¹¹ a 2·10⁻¹⁰ | demasiado ligero |

El límite directo es 0,45 eV ([2406.13516](https://arxiv.org/abs/2406.13516)); las oscilaciones piden al menos unas 0,05 eV (valor estándar, fuente no abierta aquí). **Que salga cerca en el cero 3 es una coincidencia de tamaño, no una predicción.** Las masas de N se han sorteado componente a componente, sin imponer las relaciones del grupo oculto roto.

**El axión universal.** Hay uno, el que acompaña al acoplo. Su constante es F_a = k·α·M_P/(2π√2): 1,1·10¹⁶ GeV para α = 1/25 ([hep-th/0605206](https://arxiv.org/abs/hep-th/0605206)). Con el acoplo de M15, más fuerte, sale mayor, hasta unos 10¹⁷ GeV, sin contar su mezcla con las fases de los vevs. A ese tamaño la densidad de axiones pide un ángulo inicial pequeño, elegido. **No resuelve de forma segura el problema CP fuerte:** con {Q} las cargas permiten en W un término con e^(−2πS) (relations-3, sección 4). Si existe con tamaño normal, fija el axión lejos del valor que hace falta. Su coeficiente no se conoce.

## 4. La escala de las compañeras

* **En el punto: nada la genera.** Las fuerzas ocultas, SU(3) y dos SU(2), están rotas a la escala de los vevs. No hay condensado posible. m_S está **elegida**.
* **Conservar SU(3) es posible por cargas:** en las 18 soluciones {Q} se cumple D = 0 con SU(3) intacta y todo lo demás roto. No sería este conjunto de vevs. Los SU(2) no sirven: uno lleva hipercarga y el otro no puede conservarse en ninguna.
* **Qué escala daría.** Con toda su materia SU(3) apenas crece (b = 1); sin ella, b = 9. Extrapolo la tabla de [hidden-condense.md](hidden-condense.md) para M15, hecha sin la Z₃ y con vevs de 0,2. Una m_S de 3 TeV pide 1/α_oculta ≈ 14. Las fuerzas de M15 dan 1/α_oculta entre 1 y 4 a 3 TeV. Con esos valores el condensado daría m₃/₂ de 10¹² GeV o más. Los dos requisitos se cruzan hacia m_S ~ 10⁷ a 10⁹ GeV, no en 3 TeV. *Heuristic.*
* **Huida del dilatón.** Un condensado solo empuja el acoplo hacia cero. No fija nada sin otro término, que aquí no está calculado. Incluso con SU(3) intacta, la escala final habría que elegirla.

## 5. Materia oscura

* **La Z₃ no estabiliza nada.** Cuando W toma valor se rompe por completo.
* **La compañera más ligera** se desintegra por los udd y QdL que vienen de K. Vive de segundos a 10¹³ s según el punto, mucho menos que la edad del universo (4·10¹⁷ s). No es materia oscura. Además tendría que ser muy escasa, porque se desintegra durante o después de la nucleosíntesis. *Heuristic: anchura de tres cuerpos con masa m_S/3.*
* **Candidatos que quedan, sin asegurar:** un gravitino más ligero que todas las compañeras viviría muchísimo más que el universo, y el axión. En ninguno la cantidad ni la masa salen del modelo.

## 6. Tabla final

| hecho medido | respuesta de M15 | tipo |
|---|---|---|
| tres familias, un par de Higgs | sí, más una pareja Q | exacta por cargas |
| ningún fotón extra, ninguna fuerza oculta | solo el Modelo Estándar y Z₃ | exacta |
| sin partículas coloreadas estables | X se desintegra en menos de 10⁻⁹ s | canal exacto; vida, del punto |
| ningún leptoquark por debajo de 1,8 TeV | X a m_S | elegida |
| p → νK⁺ > 5,9·10³³ años | falla en seis de siete puntos por las d; el séptimo pide m_S ≳ 12 TeV y queda en el límite | canal exacto; vida, del punto |
| cinco operadores del protón | prohibidos en W; udd y QdL vuelven con 10⁻¹⁵ y pasan | exacta; tamaño, del punto |
| masas de los neutrinos | de 10⁻¹¹ a 10⁹ eV según el punto | no predicha |
| masas de las familias ligeras | segunda familia mil veces ligera | falla (relations-3) |
| tres fuerzas | fallo de 2,2 a 4,8 | falla |
| escala de las compañeras | ninguna fuerza oculta la genera | elegida |
| CP fuerte | hay axión, sin garantía de que sirva | desconocida |
| materia oscura | nada estable por simetría | desconocida |
| cero a todos los grados | faltan 17 de 28 ecuaciones | desconocida |

**Elegido:** contenido, 42 vevs, punto, pareja de K, m_S. **Reproducido:** ninguna cantidad medida.

## 7. Límites

* Un solo código, sin revisión. Las cargas salen de las mismas etiquetas que relations-3.
* Tamaños: el mayor producto de vevs permitido, creciendo 2,5 por grado, con coeficiente entre 0,5 y 2 y fase sorteada. Un coeficiente nulo en la cuerda exacta cerraría un canal.
* Vida del protón: elemento de matriz hadrónico de 0,1 GeV², sin correcciones de evolución. Un factor de unas pocas unidades en la amplitud.
* «Conserva el espectro ligero» supone que W da masa a todo lo que las cargas permiten. Solo he mirado las soluciones guardadas de relations-3 con al menos tantas direcciones como ecuaciones.
* No he calculado masas de las compañeras ni la proporción X fermión / compañera más ligera.

## 8. Siguiente paso exacto

1. **Pasar la búsqueda a B5D572C08D8E y a M9**, patrón {Q}. Pedir en el programa de conjuntos que las 2 o 3 parejas d peligrosas tomen masa de un término cúbico o cuártico, y dejar libres las otras tres. Por cargas las fuerzas cierran con las peligrosas en 10⁻² M_s y m_S = 10 TeV. En M9 ya hay un conjunto de 49 vevs, pero ningún cero en 16 arranques.
2. En cualquier conjunto nuevo, contar las ecuaciones F **a todos los grados** (menor grado de cada campo de la clase de W) antes de buscar el cero.
3. Añadir a la criba de relations-3 el espectro ligero de la sección 1: quita 15 de 34.

## Títulos propuestos para el registro

* R8620 (symbolic, charges): *A pair with mass from K under the invisible Z3 has classes (c, -c); c = 2 removes a family and L with c = 1 removes H_d*.
* R8621 (numerical, integers): *Only 19 of the 34 contents of R8445 keep the light spectrum: 15 with {Q}, 4 with {L,e}, none with {u,d}; the extra pair always has the class of the Higgs*.
* R8622 (numerical, integers): *The extra pair of M15 decays through X L d, allowed in W without suppression*.
* R8623 (numerical, drawn coefficients): *At the seven stored points of M15 the scalar of the extra pair lives between 1e-22 and 5e-10 s*.
* R8624 (numerical, integers): *Five of the six heavy d pairs of M15 couple to quark-lepton and quark-quark at once*.
* R8625 (numerical, drawn coefficients): *Exchange of those pairs puts p to nu K+ below the limit at six of the seven stored points of M15*.
* R8626 (numerical, drawn coefficients): *Exchange of the extra pair needs superpartners above about 12 TeV at the third zero*.
* R8627 (numerical, one loop): *Least force miss of the {Q} contents against the least mass of the dangerous d pairs; B5D572C08D8E and A2875013B181 reach zero with them at 1e-2*.
* R8628 (numerical): *udd and QdL generated from K pass the proton bound at every stored point of M15 (s = 0 of R2404)*.
* R8629 (numerical, integers): *The unbroken symmetry of M15 at its vevs is the Standard Model group times Z3*.
* R8630 (numerical, integers): *All 28 F equations of M15 appear at some degree, 17 of them beyond degree 12; the stored zero does not solve them*.
* R8631 (numerical, drawn coefficients): *Neutrino masses at the stored points of M15 range from 1e-11 to 1e9 eV*.
* R8632 (numerical, integers): *No hidden force survives at the stored vevs of M15; hidden SU(3) can be kept by charges in all 18 characters*.
* R8633 (heuristic): *Condensation of that SU(3) and the forces of M15 cross near 1e7 to 1e9 GeV, not at 3 TeV*.
* R8634 (heuristic): *No dark matter is protected by the Z3 of M15: the lightest superpartner lives up to about 1e13 s*.
* R8635 a R8639: libres.

## Archivos

Prueba dirigida, solo con archivos del repositorio, desde `agents/opus-5.5-high/scripts`: `python m15_physics_test.py`. Pasa.

* [m15_physics_pair.py](../scripts/m15_physics_pair.py): clases, operadores y los 34 contenidos.
* [m15_physics_sizes.py](../scripts/m15_physics_sizes.py): acoplos de X y los que genera K. [m15_physics_sixth.py](../scripts/m15_physics_sixth.py): intercambio de parejas d.
* [m15_physics_floor.py](../scripts/m15_physics_floor.py): fuerzas con las d peligrosas pesadas.
* [m15_physics_light.py](../scripts/m15_physics_light.py): simetría que queda, ecuaciones F, neutrinos y sector oculto.
* Datos: `data/m15_physics_*.json`.

De cada referencia he abierto el resumen; de hep-ph/0406039 la sección 6.4.4 y de hep-th/0605206 los pasajes sobre F_a. De Astra he leído la nota de R2403 y R2404 (`notes/astra-proton-classes.md`, c1c36ed2).
