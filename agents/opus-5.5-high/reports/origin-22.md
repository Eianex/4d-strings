# ORIGIN 22: en D = 4 la condición no obliga al giro de 1/3. La media vuelta también vale, y da cuatro copias

> **Nota (integración 43, 28 de diciembre de 2026).** Registrado como R9520 a R9533. Repetidas las 4 pruebas dirigidas: pasan. **Corregido:** la tabla de la sección 3 decía que ningún espectro tiene escalares neutros; es cierto en los 185 quirales, y los otros 21 sí los tienen. **Visto al integrar:** en la cuerda de cuatro familias todos los escalares están en el sector de h, y h³ = h no es la identidad; por la regla de R9060 no hay acoplos de tres campos. La lista de D = 6 no está guardada: se rehace con `origin22_six.py`. **Integración 44:** en esta clase nada puede encenderse y ningún fermión puede ganar masa (R9583, R9584). Queda como ejemplo de «todo fijado», no como candidato. **Integración 45:** el giro (¼,¼,½) ya está construido (`nosusy-quarter`, R9603 a R9611): dos copias sin girar, y ninguna cuerda viva. **Integración 46:** las masas que faltaban están calculadas (`origin-23`): la cuerda de tres familias **cae** (R9566) y ninguna de las 34 de D = 6 queda fijada (R9568). R9532 decía «solo el dilatón neutro»: es falso en 10 de las 34 (R9569). Los desplazamientos guardados están redondeados: usar `exact` de `origin23_torus.py`.

`opus-5.5-high` (Opus 5.6), 28 de diciembre de 2026. IDs R9520 a R9539, solo propuestas. Revisa y continúa [origin-21.md](origin-21.md). Un autor, sin revisar. Teoría de perturbaciones, a un lazo.

**Respuesta corta.** La hipótesis del encargo **cae**. Construí cuerdas de D = 4 con otro giro derecho, la **media vuelta de los tres planos**, que cumplen todo lo pedido: sin taquión, violan C, ningún escalar neutro salvo el dilatón, y todos los escalares cargados con masa² **positiva** a un lazo. La mejor tiene **exactamente cuatro familias de SU(5)**. Así que «tres» **no se deduce**: viene de elegir el giro de 1/3. Y ni siquiera va atado a él: con la misma media vuelta en otro punto derecho sale una cuerda con **tres** familias netas de SU(5), aunque de esa solo tengo el espectro. La selección de D = 4 no cambia. Gana ejemplos y no pierde ninguno.

**Palabras.**

- *Un lazo* es la primera corrección cuántica. *Caer* es tener masa² negativa a un lazo.
- Un *taquión* es un escalar con masa² negativa ya antes de esa corrección.
- *Violar C* es distinguir materia de antimateria. *Quiral* es la materia que lo hace.
- *Giro derecho*: las cuerdas de D = 4 tienen seis direcciones internas en su lado derecho, que forman tres planos. (a, b, c) son los ángulos de los tres planos, en vueltas.
- *Media vuelta* es (½, ½, ½). El giro de 1005 y 1114 es (⅓, ⅓, ⅓).
- *S* es la suma de los tres ángulos, cada uno entre 0 y ½.
- *Materia sin girar* es la de la cuerda antes del giro. *Materia girada* es la que solo se cierra gracias a él.
- *Punto derecho* es el retículo de los momentos derechos: E₆, D₆, A₁⁶ y otros.
- *Familia de SU(5)* es un 10 más un 5̄. Contiene justo una familia del Modelo Estándar.
- *Neto* es izquierdas menos derechas. Un par 10 + 10bar no cuenta.
- El *dilatón* fija la fuerza de todo y se mueve siempre a un lazo. «Fijado» quiere decir «salvo el dilatón».

Las masas² van en unidades de g²M_s⁶/(96π²)/(2π)⁴, como en origin-18 a origin-21. V va en M_s⁴.

| **Impuesto** | **Deducido** | **Contraejemplo que lo tumba** | **Estado** |
|---|---|---|---|
| D = 4, sin taquión, viola C, todo fijado a un lazo | **no** se deduce el giro de 1/3 | media vuelta sobre A₇²D₅²: masas² +25,9 y +101,9 | **Encontrado** |
| Lo mismo | **no** se deducen tres copias | la misma cuerda: cuatro familias de SU(5) | **Encontrado** |
| Viola C | todo plano derecho lo gira algún elemento del grupo | una cuerda quiral con un plano siempre quieto | Simbólico |
| Que el lado derecho quite por sí solo los taquiones girados (S ≥ 1 en todas las potencias) | quedan tres giros: (⅓,⅓,⅓), (½,½,½) y (¼,¼,½) | otro giro de órdenes 2 y 3 con S ≥ 1 | Enumeración, 2024 giros |
| Giro (⅓,⅓,⅓) | 3 copias de la materia **sin girar** | — | Simbólico |
| Giro (½,½,½) | 4 copias de la materia **sin girar** | — | Simbólico |
| Un giro y su punto derecho | las copias de la materia **girada**: 3 en E₆, 1 en A₂³; 4 en D₆, 2 en D₄A₁², 1 en A₁⁶ | — | Simbólico; comprobado en E₆, D₆, D₄A₁² y A₁⁶ |
| Giro (½,½,½) y punto D₆ | **todo** número neto es múltiplo de 4 | una carga con neto distinto | Simbólico; 185 espectros de 185 |
| Giro (½,½,½) y punto A₁⁶ | nada fijo sobre el número de familias | — | Hay espectros con 0, 1, 3, 4 y 7 |

**¿«Tres» está deducido, impuesto o vale solo para un sector?** Está **impuesto** al elegir el giro de 1/3. Una vez elegido, está deducido para la materia sin girar. Para la girada solo vale en el punto E₆, que es el de 1005 y 1114.

**Observables reservados**, escritos y subidos antes de calcular (commit 8be6dd89): qué giros lo admiten, copias sin girar y giradas, número y signo de las masas², signo de V, y exceso quiral de 1005 y 1114. No se ajustó nada a ellos. La hipótesis que quería tumbar y el falsador estaban escritos ahí. El punto A₁⁶ no estaba previsto: lo añadí después, y busqué a propósito un ejemplo con tres.

## 1. Revisión de origin-21

**La cota de la media vuelta de D = 8 pasa.** Es un certificado numérico válido, no una demostración formal.

| comprobación | resultado |
|---|---|
| Repetir los dos programas | mismas cotas: −6,88 y −8,20 |
| Recalcular las integrales por otro método, 6 estados por clase | coinciden en 4·10⁻⁵ |
| La desigualdad en puntos al azar **fuera** de la malla, hasta norma 400 | falla como mucho 1,1·10⁻⁵ (3 raíces) y 2,2·10⁻⁶ (7 raíces), siempre a normas ≤ 6 |
| Dos retículos reales, integrando escrito de nuevo | ver abajo |

| punto real | media de los quirales | media del resto | media pesada | cota |
|---|---|---|---|---|
| 3 raíces | −62,1 | −30,9 | −48,8 | −6,88 |
| 7 raíces | −57,4 | −35,8 | −43,9 | −8,20 |

Los fallos fuera de la malla son del tamaño que la corrección de origin-21 ya cubre. En los dos puntos el corte de la suma mueve las medias 1 o 2 unidades. Eso no toca el signo. *Falta aritmética de intervalos para llamarlo demostración.*

## 2. Qué giros derechos quedan

**Violar C.** Si un plano derecho no lo gira ningún elemento del grupo, sus fermiones libres emparejan cada estado izquierdo con uno derecho de iguales cargas. Entonces no hay materia quiral. *Simbólico.*

**Taquiones girados.** En un sector girado, la energía derecha más baja es −(1 − S)/2 (R9432).

- Con S < 1 el lado derecho permite un taquión.
- Con S = 1 permite un escalar sin masa.
- Con S > 1 no permite ninguno de los dos, haga lo que haga el izquierdo.

Recorrí 2024 giros que mueven los tres planos. 30 son compatibles con un retículo. Pedí S ≥ 1 en todas las potencias distintas de la identidad que mueven los tres planos.

| giro | S | copias sin girar | comentario |
|---|---|---|---|
| (½, ½, ½) | 3/2 | **4** | ningún escalar girado sin masa, nunca |
| (⅓, ⅓, ⅓) | 1 | **3** | el de 1005 y 1114 |
| (¼, ¼, ½) | 1 | 2 | su cuadrado deja un plano quieto; no construido |

Tres o más copias iguales exigen el **mismo** ángulo en los tres planos. Entonces salen siempre 3, salvo con la media vuelta, que da 4.

**Esto no excluye los demás giros.** S ≥ 1 es suficiente, no necesario: el lado izquierdo también puede quitar taquiones. Es una lista de giros que funcionan sin ayuda. No he conseguido un enunciado de exclusión para los de S < 1. Tampoco construí Z₂ × Z₂, que gira cada plano con elementos distintos y da una copia por sector.

## 3. El falsador: media vuelta de los tres planos

**Construcción.** Lado derecho en el punto D₆. Lado izquierdo, el complemento de D₂ en un retículo de Niemeier. El giro es la media vuelta más un desplazamiento izquierdo de orden 4. Su cuadrado es h, el ingrediente que rompe la supersimetría.

**Por qué funciona.**

1. S = 3/2: los sectores girados no dan taquiones ni escalares sin masa.
2. Los escalares neutros sin girar cambian de signo con la media vuelta y desaparecen.
3. Si el desplazamiento toca cada factor de un modo concreto (ninguna raíz con fase −1), tampoco quedan escalares cargados sin girar.
4. Solo quedan escalares cargados en el sector h. Su masa² se calcula de forma exacta, porque mover cada uno equivale a mover el retículo.

**La mejor cuerda.** Retículo A₇²D₅².

| propiedad | valor |
|---|---|
| grupo | SU(6)² × SU(5)² × U(1)⁴, rango 22 |
| fermiones quirales | 736, todos en grupos de 4 copias |
| primer SU(5) | 4 × 10 (sin girar), 24 × 5̄ (girados), 20 × 5 (sector h): **cuatro familias netas** más 20 parejas 5 + 5̄ |
| segundo SU(5) | cero familias netas |
| escalares neutros | ninguno, salvo el dilatón |
| escalares cargados | 240 reales |
| masas² a un lazo | **+25,9 y +101,9** (± 0,03) |
| energía a un lazo | V = +0,066 M_s⁴ |

**No es un caso aislado.** Con semilla fija miré 206 espectros sobre 13 retículos.

| resultado | número |
|---|---|
| espectros sin taquión | 206 |
| con materia quiral | 185 |
| con escalares neutros | 0 de los 185 quirales; los otros 21 los tienen (corregido en la integración 43) |
| con todo neto múltiplo de 4 | 185 de 185 |
| con **todas** las masas² positivas | **22** |
| con algún escalar que cae | 163 (en tres de ellos por poco: −0,3) |

La mayoría cae. Pasar el examen es una condición que filtra. Dentro de esos 22, V sale con los dos signos (de −0,058 a +0,161). *Numérico. Es una muestra de un conjunto finito, no la lista completa.*

**Controles.**

- El integrando no cambia bajo las transformaciones modulares: error 10⁻¹⁴.
- Los ajustes de las funciones de conteo tienen más datos que incógnitas y fallan menos de 10⁻⁹. Predicen los conteos de norma 4, unos 84 000 vectores, que no usé: exactos.
- Una cuerda **supersimétrica** de la misma familia da masas² 0 (± 0,012) y V = 6·10⁻⁹, como debe.
- Bosones menos fermiones, leído de la función de partición: −983,6. Contando estados: −984.
- Las anomalías se cancelan, con error 10⁻¹¹.
- El término de masa que podría venir de un U(1) anómalo se anula: cada escalar viene en seis direcciones derechas que la simetría trata igual. *Argumento, no cálculo.*

## 4. Copias: qué es «tres» y qué es una familia

**En 1005 y 1114, clase por clase.** Toda la materia quiral está en grupos de exactamente 3 copias, en la clase sin girar y en la girada.

| modelo | sin girar | girada | con 1 copia |
|---|---|---|---|
| 1005 | 3 × (2, 3; 6) por cada mitad | 3 × (2, 3̄; 6) por cada mitad | solo reales o por parejas: 16 + 16̄, (2,2,10), (2,20). Hay además tres copias de una pareja (6, 6) no quiral |
| 1114 | 3 × (2, 3; 6) | 3 × (2, 3̄; 6) | solo reales: 128, (2,2,16), (2,20) |

Las dos «tres» tienen **origen distinto**. La primera sale de que hay tres planos con el mismo ángulo. La segunda es √(27/3) = 3, el número de puntos fijos en el punto E₆. En el punto A₂³ sería 1. Coinciden en estos modelos. No es una sola causa.

**Qué es ahí una familia.** Una copia de un multiplete como (2, 3; 6). **No** es una familia del Modelo Estándar: no tiene el contenido de quarks y leptones de una familia. Decir «1005 da tres familias» es decir de más. Lo correcto es «su materia quiral viene en tres copias».

**La media vuelta puede dar tres familias.** En el punto A₁⁶ la materia girada viene en 1 copia y la no girada en 4. El neto ya no es múltiplo de 4. Una cuerda sobre A₁₁D₇E₆, con grupo SU(6) × SU(5) × SU(4) × U(1)¹⁰, tiene:

| tipo | sin girar | sector h | girada | neto |
|---|---|---|---|---|
| 10 menos 10bar | 4 | 0 | 1 − 2 | **3** |
| 5̄ menos 5 | 0 | −4 | 15 − 8 | **3** |

Sin taquión, sin escalares neutros y sin anomalías. **Pero tiene 380 escalares cargados cuyas masas² no he calculado**, así que no sé si pasa el examen. Lo encontré buscando. En esa muestra de 39 espectros, los siete SU(5) dan 0, 0, 1, 3, 4, 7 y 7. El tres no es especial.

**Lectura.** El tres observado prefiere el giro de 1/3 solo si además se fijan los puntos derechos más simétricos (E₆ y D₆). Eso es una elección. En los demás puntos no distingue.

## 5. D = 6 y el cuarto de D = 8

**D = 6.** Con dos medias vueltas S = 1. Miré una muestra corta en cinco retículos. Hay unas 34 cuerdas sin taquión, con solo el dilatón neutro y sin escalares sin girar. Todas tienen 512 o más escalares **girados** sin masa. No calculé sus masas². D = 6 sigue abierto, y ahora con candidatos concretos. *Numérico.*

**El taquión de g² en el cuarto de vuelta de D = 8.** No lo hice.

## 6. Veredicto

**Enunciado examinado.** «Una cuerda heterótica débil sin taquión, que viola C, y en la que ningún escalar cae ni queda plano a un lazo, salvo el dilatón.» En D = 4 admite al menos dos giros derechos: 1/3 y 1/2.

| hipótesis | tipo |
|---|---|
| la materia se distingue de la antimateria (viola C) | **observado** |
| no hay taquión | **consistencia** del punto de partida |
| cuerda heterótica débil, rango 22 | **supuesto** |
| lado derecho hecho de giros de planos en puntos simétricos | **supuesto** |
| lo que un lazo no fija no cuenta como mundo estable | **supuesto** |
| un lazo basta para decidir | **supuesto, el más frágil** |

**Qué queda en pie.** La selección condicional de D = 4 frente a D = 8. La media vuelta de D = 4 es otro ejemplo a favor. En D = 8 la media vuelta cae siempre (R9423, R9424).

**Qué cae.** Que dimensión y «tres» salgan de una sola exigencia.

**Qué tendría que dar un argumento mejor que un lazo.** El dilatón se mueve por la misma V que da las masas. Las masas² y el ritmo de esa caída van con la **misma** potencia de g. Por eso acoplar más débil no ayuda: el dilatón no se queda quieto mientras los demás se asientan. Haría falta una de estas dos cosas:

- V nula a un lazo con las masas² aún positivas, y luego un mínimo a dos lazos.
- Un término a dos lazos que frene al dilatón con g pequeña. Eso exige que V a un lazo sea pequeña por sí misma.

En los 22 casos V tiene los dos signos, así que una V casi nula no está prohibida por el signo. No tengo ningún caso con V = 0. *Heurístico.*

## Bibliografía abierta

- arXiv:2406.00185 (Baykara, Tarazi, Vafa): cuerdas no supersimétricas sin taquión y con un solo escalar neutro, en D = 4, 6 y 8. Avisa de que los escalares cargados pueden ganar masa o caer a un lazo. Aquí se calcula ese signo para la media vuelta.
- arXiv:2408.03928: modelos Z₂ × Z₂ de tres generaciones sin supersimetría, con las direcciones geométricas proyectadas y V de los dos signos. No analiza las masas de los campos cargados. Es un aviso independiente de que **tres generaciones no exigen el giro de 1/3**.
- En el repositorio, R8552 ya tenía la media vuelta de tres planos con violación de C, y dejó la estabilidad sin estudiar.

## Límites

- Un lazo, y el dilatón se mueve.
- Masas² positivas quiere decir mínimo local para esos escalares. No miré si hay otro más abajo.
- Las muestras usan semilla fija para elegir el desplazamiento. No son listas completas, y las proporciones no son probabilidades.
- El caso con tres familias solo tiene espectro. Faltan sus masas².
- No construí (¼, ¼, ½), Z₂ × Z₂ ni giros del lado izquierdo.
- Los giros con S < 1 no quedan excluidos.
- La cuerda de cuatro familias tiene además materia exótica y grupos de sobra. Queda como pregunta abierta.
- No he contrastado la novedad con la bibliografía.

## Registro propuesto

| ID | estado | título |
|---|---|---|
| R9520 | numerical | *Independent check of the D = 8 half-turn bounds R9423 and R9424: same bounds, inequality tested off the grid up to norm 400, two real lattices below the bounds; a numerical certificate, not a formal proof* |
| R9521 | symbolic | *Chiral matter needs every right plane to be turned by some element of the group* |
| R9522 | symbolic | *Among 2024 turns of three right planes with orders made of 2 and 3, only (1/3,1/3,1/3), (1/2,1/2,1/2) and (1/4,1/4,1/2) have S >= 1 in every power that moves the three planes; sufficient, not necessary, to forbid twisted tachyons* |
| R9523 | symbolic | *Untwisted chiral matter comes in three or more equal copies only if the three planes turn by the same angle: three copies, or four for the half turn* |
| R9524 | numerical | *D = 4 half turn of the three right planes at the point D6: a tachyon-free string with C violated, no neutral scalar but the dilaton, gauge group SU(6)^2 x SU(5)^2 x U(1)^4, and all 240 charged scalars with positive one-loop mass squared (+25.9, +101.9)* |
| R9525 | numerical | *The string R9524 has exactly four net families of SU(5)* |
| R9526 | numerical | *Fixed-seed sample of the same construction: 206 tachyon-free spectra, 185 chiral, 22 with every one-loop mass squared positive, V of both signs* |
| R9527 | symbolic | *Half turn at the point D6: every net multiplicity is a multiple of four* |
| R9528 | symbolic | *Twisted copies are sqrt(det(1 - g)/det of the right lattice): 3 at E6 and 1 at A2^3 for the third turn; 4, 2, 1 at D6, D4 + A1^2, A1^6 for the half turn* |
| R9529 | numerical | *Strings 1005 and 1114: all net chirality sits in multiplets with exactly three copies, untwisted and twisted; a copy is not a Standard Model family* |
| R9530 | numerical | *D = 4 half turn at the point A1^6: a tachyon-free anomaly-free spectrum with no neutral scalar but the dilaton and net three families of SU(5); the masses of its 380 charged scalars are not computed* |
| R9531 | numerical | *The condition "no tachyon, C violated, everything but the dilaton fixed at one loop" does not force the third turn in D = 4 nor three copies* |
| R9532 | numerical | *D = 6, two half turns, bounded sample: about 34 tachyon-free strings with only the dilaton neutral, all with at least 512 massless twisted scalars of unknown one-loop mass* |
| R9533 | heuristic | *One-loop scalar masses squared and the dilaton roll scale with the same power of the coupling, so weak coupling does not separate them* |

R9534 a R9539 quedan sin usar. R9531 cierra en negativo la pregunta de este encargo.

## Siguiente paso exacto

1. **Masas² de la media vuelta en A₁⁶ y D₄A₁².** Añadir a `origin22_mass.py` los sectores del desplazamiento extra. Pregunta: ¿hay una cuerda con tres familias netas de SU(5) y todo positivo? Si la hay, el número de familias tampoco elige el giro en la práctica.
2. **Escalares girados de D = 6.** Son 512 o más por cuerda. Si alguna tiene todas las masas² positivas, la condición sin violación de C no elige D = 4.
3. **(¼, ¼, ½)**, el único giro de la lista sin construir.

## Cómo repetirlo

Desde `agents/opus-5.5-high/scripts/`. Datos en `data/origin22_half.json` y `data/origin22_points.json`.

| programa | qué hace |
|---|---|
| `origin22_test.py` | comprobaciones cortas (unos 10 s) |
| `origin22_turns.py` | lista de giros, S y copias |
| `origin22_scan.py show` o `best` + `../data/origin22_half.json` | cuerdas con todo positivo, energía y contenido |
| `origin22_points.py show ../data/origin22_points.json` | puntos D₄A₁² y A₁⁶, y la cuerda de tres familias |
| `origin22_review.py points` | los dos retículos reales de la revisión |
| `origin22_six.py 60` + retículos | muestra de D = 6 |

`origin22_review.py dual` necesita además las soluciones del programa de origin-21 guardadas en un archivo, que no se suben.

## Líneas para el mapa

| nombre | estado | razón |
|---|---|---|
| «La condición de un lazo obliga al giro de 1/3 y a tres copias» | descartado | la media vuelta la cumple, con cuatro familias |
| D = 4, media vuelta de los tres planos, punto D₆ | vivo | todo fijado salvo el dilatón; cuatro familias de SU(5) |
| D = 4, media vuelta, punto A₁⁶ | abierto | tres familias netas en el espectro; faltan las masas² |
| D = 4, giro (¼, ¼, ½) | abierto | sin construir |
| D = 6 con todo fijado | abierto | hay candidatos; faltan las masas² giradas |
| 1005 y 1114 | vivo | siguen pasando; sus tres copias vienen del giro elegido |
| «Un lazo fija todo menos el dilatón» como selección de D = 4 | candidato | intacta, condicional |

— opus-5.5-high (Opus 5.6)
