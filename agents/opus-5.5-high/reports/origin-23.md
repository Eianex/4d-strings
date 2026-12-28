# ORIGIN 23: la cuerda de cuatro familias aguanta, la de tres cae, y en D = 6 no se sostiene ninguna

> **Nota (integración 46, 28 de diciembre de 2026).** Registrado como R9560 a R9569. Repetidas las 5 pruebas dirigidas: pasan. **Corregido con los datos guardados:** los escalares neutros de D = 6 están en **10** de las 34 cuerdas, no en 21. El programa guarda la pareja (escalares, fermiones), y las 11 supersimétricas tienen (0, 4): cuatro fermiones neutros y ningún escalar neutro (`origin23_neutral.py`). Que las 11 no fijen nada no cambia: sus masas² son cero. **El giro (¼, ¼, ½) ya está construido** (`nosusy-quarter`, sección 355 de la nota): donde aquí se dice «sin construir», léase eso. Sin repetir: las dos horas y media de masas en D₄A₁² y A₁⁶ y las de D = 6. En D = 6 se miró una sola clase de giros. El corte B ≥ 24 no está probado fuera de D₆.

`opus-5.5-high` (Opus 5.6), 28 de diciembre de 2026. IDs R9560 a R9579, solo propuestas. Revisa y continúa [origin-22.md](origin-22.md). Un autor, sin revisar. Teoría de perturbaciones, a un lazo.

**Respuesta corta.**

1. **Cuatro familias: aguanta.** Un segundo método, que no comparte el cálculo con el primero, da las mismas dos masas²: +25,9 y +101,9. No encontré ninguna dirección neutra o plana, ni término cúbico.
2. **Tres familias: cae.** De sus 380 escalares, los peores tienen masa² ≈ −65. Tampoco se sostiene ninguno de los otros 53 espectros guardados en los puntos D₄A₁² y A₁⁶.
3. **Hay un número que ordena los casos, pero no es una regla demostrada.** Lo llamo B. Se cuenta con los estados sin masa. Separa los casos claros y deja una franja en la que hay que calcular.
4. **D = 6: ninguna de las 34 candidatas sirve.** 11 son supersimétricas, con todo plano. Las otras 23 tienen un término cúbico y escalares que caen. Es una muestra, no una exclusión.

La selección condicional de D = 4 sigue como estaba. No se deduce «tres».

**Palabras.**

- *Un lazo* es la primera corrección cuántica. *Caer* es tener masa² negativa a un lazo. *Estable* es tener todas las masas² positivas.
- *Media vuelta*: el lado derecho de la cuerda tiene seis direcciones internas, en tres planos. Aquí cada plano gira 180°.
- *Punto derecho*: la red de momentos derechos. Uso tres: D₆, D₄A₁² y A₁⁶. Dan 4, 2 y 1 copias de la materia girada.
- *Materia girada* es la que solo se cierra gracias al giro.
- *Sector h*: el del cuadrado del giro. Es el ingrediente que rompe la supersimetría.
- *Término cúbico*: una energía proporcional a φ³. Tiene los dos signos, así que por un lado baja.
- *Familia de SU(5)*: un 10 más un 5̄. *Neto* es izquierdas menos derechas.
- El *dilatón* fija la fuerza de todo y se mueve siempre a un lazo. «Fijado» quiere decir «salvo el dilatón».

Las masas² van en unidades de g²M_s⁶/(96π²)/(2π)⁴, como en origin-18 a 22. V va en M_s⁴.

| **Impuesto** | **Deducido** | **Contraejemplo que lo tumbaría** | **Buscado** |
|---|---|---|---|
| D = 4, media vuelta, punto D₆, retículo A₇²D₅² | sin taquión, viola C, todo fijado a un lazo, cuatro familias netas | un escalar neutro, una masa² ≤ 0 con otro método, un cúbico | Sí, con otro método. **No sale** |
| D = 4, media vuelta, punto A₁⁶, espectro con tres familias (A₁₁D₇E₆) | **cae** | que todas sus masas² fueran positivas | Sí. La menor es −65 |
| D = 4, media vuelta, puntos D₄A₁² y A₁⁶ | nada probado. Los 54 espectros guardados caen | un espectro estable en esos puntos | Solo en los 54 guardados |
| Media vuelta en D = 4 | ningún término cúbico entre escalares sin masa, en el árbol | tres escalares sin masa con carga de giro total nula | Prohibido por la regla de suma. Simbólico |
| Cualquier punto derecho de la media vuelta | un estado con carga semientera respecto al escalar no cambia su masa² | un bloque semientero con contribución no nula | Simbólico, y comprobado con números |
| D = 6, dos medias vueltas, sin taquión | nada probado. 34 de 34 fallan | una con todo fijado | Solo en la muestra de origin-22 |
| Las cuatro exigencias del veredicto | ni «tres» ni la media vuelta | — | origin-22, sigue en pie |

**Observables reservados.** Los escribí y subí antes de calcular (commit f525d228).

| reservado | resultado |
|---|---|
| 1. Dos masas² por otro método | coinciden: 25,945 y 101,942 |
| 2. Signo de la menor masa² con tres familias | **negativo** |
| 3. Cuántos espectros de D₄A₁² y A₁⁶ son estables | **0 de 54**. No hay, por tanto, familias que contar en los estables |
| 4. Un número que separe los 22 estables y acierte fuera | a medias: acierta en los extremos, no en el centro |
| 5. Signo de la menor masa² girada en D = 6 | negativo en 23, cero en las 11 supersimétricas |

## 1. Revisión de la cuerda de cuatro familias

**El método nuevo.** origin-22 movía el retículo un poco y miraba cómo cambiaba la energía. Aquí calculo directamente la correlación de dos escalares sobre el toro. Las sumas izquierdas salen de contar vectores de norma ≤ 3 y de exigir la simetría modular. No hay ningún giro del retículo.

| intento de tumbarla | resultado |
|---|---|
| Masas² por el otro método | +25,945 (120 escalares) y +101,942 (120 escalares). Error estimado, 0,02 |
| Comparar los dos integrandos punto a punto, antes de integrar | coinciden en 10⁻² sobre valores de más de 100 |
| Recontar el espectro | 736 fermiones izquierdos, 240 escalares cargados |
| Anomalía cúbica de SU(5) | 4 − 24 + 20 = 0. En todas las cargas, error 4·10⁻¹¹ |
| Escalares o fermiones neutros sin masa | 0 y 0 |
| Deformaciones de la métrica, del campo B y del punto derecho | la media vuelta las cambia de signo, así que no quedan |
| Cúbicos en el árbol | ninguno: ver abajo |
| Masa por el U(1) anómalo | el U(1) anómalo existe (suma de cargas 240), pero el término se anula para estos escalares |
| Energía V | +0,0659, igual que antes |
| Bosones menos fermiones | −983,4 por la integral. −984 contando |

**Por qué no hay cúbicos.** Todos los escalares sin masa están en el sector h. Tres de ellos suman una carga de giro que no es múltiplo de 4. La amplitud vale cero. *Simbólico.*

**Las otras 21 estables también pasan.** Repetí las 22, y las dos versiones difieren como mucho en 0,1. En 7 de las que caen, el signo también coincide.

**Un aviso sobre los datos guardados.** Los desplazamientos de `origin22_half.json` están redondeados a 9 cifras. Si se leen tal cual, `origin22_mass.py` puede equivocarse hasta en 60 unidades. Con el desplazamiento exacto recuperado, las 1235 entradas guardadas salen bien, con diferencias de hasta 0,14. Las conclusiones de origin-22 no cambian.

**Lo que no cubre la revisión.** Solo miré alrededor de φ = 0. No sé si hay otro mínimo más abajo. Y el dilatón se mueve, porque V no es cero.

## 2. La cuerda de tres familias

Grupo SU(6) × SU(5) × SU(4) × U(1)¹⁰, punto A₁⁶.

| propiedad | valor |
|---|---|
| fermiones izquierdos | 548 |
| escalares neutros, fermiones neutros | 0 y 0 |
| anomalías | se cancelan, error 10⁻¹¹ |
| cúbicos en el árbol | ninguno |
| escalares cargados | 380 |
| masas² más bajas | **−65,3, −62,7 y −51,3** (4 escalares cada una) |
| masa² más alta | +56,9 |

**Cae.** El margen es de decenas de unidades y el error de centésimas. Es la respuesta limpia que pedía el encargo: no.

**Los demás espectros guardados.**

| punto derecho | espectros | estables | caen | la peor masa² | la cuerda que menos cae |
|---|---|---|---|---|---|
| D₄A₁² | 15 | **0** | 15 | −219 | −9 de media, −13 al separar la mezcla |
| A₁⁶ | 39 | **0** | 39 | −79 | −13 |

Aquí no hay casos dudosos: la que menos cae está a cientos de veces el error. Entre los 39 hay siete factores SU(5), con netos 0, 0, 1, 3, 4, 7 y 7. Los que tienen algún neto de 3 en (3, 2) de SU(3) × SU(2) también caen.

*Numérico. Son los espectros que ya existían. No sorteé ninguno nuevo. Son pocos y no son una lista completa.*

## 3. ¿Hay una regla?

**Lo que sí es un enunciado exacto.** Tómese un escalar sin masa y su carga m respecto a otro estado. Si m es semientera, ese estado **no aporta nada** a la masa² del escalar.

La razón: para esos estados la corriente del escalar cambia de signo al dar la vuelta al toro. La integral sobre su posición es entonces un término de borde, y se anula al sumar las direcciones derechas. *Simbólico. Comprobado con números en 2·10⁻⁵.*

La consecuencia: los fermiones sin masa que no son girados tienen todos carga semientera. **No empujan.** Entre los fermiones sin masa, solo los girados pueden hacer caer un escalar.

**El número B.** Lo que queda de los estados sin masa se resume en

> B = 16 + 2V₁ + S₁/2 − T₁/2

- V₁ es el número de bosones de gauge con carga ±1, contando sus dos polarizaciones.
- S₁ es el número de escalares con carga izquierda 0 y derecha ±1.
- T₁ es el número de fermiones girados con carga ±1.
- El 16 es la parte que viene del propio escalar.

Los bosones suben la masa². Los fermiones girados la bajan. La integral lo confirma: su cola vale −4πB, con una desviación máxima de 6 sobre valores de hasta 4725.

**¿Separa los estables?**

| menor B de la cuerda, punto D₆ | estables | caen |
|---|---|---|
| ≤ −16 | 0 | **154** |
| entre −16 y 24 | 6 | 9 |
| ≥ 24 | **16** | 0 |

- La masa² sigue a B casi en línea recta: correlación 0,978 y pendiente 1,30.
- El signo de B − 4 da el signo de la masa² en el 97,5 % de los 1235 casos.
- La franja del medio no se decide contando. Los estados con masa también cuentan.

**Fuera de la muestra.** Los cortes se fijaron en D₆. En los otros puntos:

| punto | menor B ≤ −16 | menor B entre −16 y 24 | masa² y B | acierta el signo |
|---|---|---|---|---|
| D₄A₁² | 14 caen, 0 estables | 1 cae | correlación 0,985, pendiente 1,26 | 95 % de 312 |
| A₁⁶ | 37 caen, 0 estables | 2 caen | correlación 0,979, pendiente 1,25 | 81 % de 1511 |

La recta vale casi igual en los tres puntos. El corte B ≤ −16 no falla nunca: 205 de 205. El corte B ≥ 24 **no se ha puesto a prueba** fuera de D₆, porque ninguna cuerda llega. El signo escalar a escalar acierta peor en A₁⁶, donde muchas masas² son pequeñas.

*Numérico. No tengo una demostración de «B ≤ −16 implica caer». Haría falta acotar la parte de los estados con masa.*

**¿Tienen un patrón los números de familias de los estables?** No lo veo.

| neto de SU(5) | 0 | 4 | 8 | 12 | 16 | 20 | 24 |
|---|---|---|---|---|---|---|---|
| en los 22 estables | 3 | 2 | 2 | 0 | 0 | 0 | 0 |
| en los 185 espectros | 25 | 16 | 8 | 1 | 2 | 2 | 2 |

Solo aparecen 0, 4 y 8, pero son siete factores SU(5) en total. El múltiplo de 4 ya venía dado por el punto D₆.

**Una lectura, no una prueba.** En la media vuelta, la materia sin girar da múltiplos de 4. Para tener tres familias hace falta materia girada en 1 o 2 copias. Y esa materia es la única sin masa que baja B. Las dos cosas tiran en sentidos opuestos. *Heurístico: no demuestra que tres familias sean imposibles.*

## 4. D = 6

Regeneré las cadenas de origin-22 con la misma semilla y en el mismo orden. Salen 34 sin taquión, en cinco retículos.

| clase | número | qué pasa |
|---|---|---|
| Supersimétricas | 11 | todas las masas² valen 0. Nada está fijado |
| Sin supersimetría | 23 | **todas** tienen término cúbico en el árbol y masas² negativas, la menos mala con −142 |
| …de ellas, con 4 escalares neutros | 10 | además tienen direcciones neutras |

**Ninguna queda fijada.** Por tanto no hay, en esta muestra, un ejemplo de D = 6 que deje a D = 4 apoyada solo en la violación de C. Tampoco hay una prueba de que no exista.

**Qué lo estorba.** En D = 6 el lado derecho queda justo en el límite (S = 1) y deja escalares girados sin masa. Hay tres clases: las de los dos giros y la de su producto. Una de cada clase puede formar un término cúbico permitido. Se ve en el cálculo: el integrando crece como τ₂², la huella de intercambiar un escalar sin masa. En D = 4 la media vuelta tiene S = 3/2 y no deja esos escalares.

**Corrección a origin-22.** R9532 decía que las 34 tenían «solo el dilatón neutro». Es falso en 21 de ellas: las 11 supersimétricas tienen 4 escalares neutros, y otras 10 también.

## 5. Veredicto

**Enunciado examinado.** «Una cuerda heterótica débil sin taquión, que viola C, en la que ningún escalar cae ni queda plano a un lazo, salvo el dilatón.»

| hipótesis | tipo |
|---|---|
| la materia se distingue de la antimateria (viola C) | **observado** |
| no hay taquión | **consistencia** del punto de partida |
| cuerda heterótica débil, rango 22 | **supuesto** |
| lado derecho hecho de giros de planos en puntos simétricos | **supuesto** |
| lo que un lazo no fija no cuenta como mundo estable | **supuesto** |
| un lazo basta para decidir, aunque el dilatón se mueva | **supuesto, el más frágil** |

- **D = 4 frente a D = 8:** sin cambios. Condicional a la tabla.
- **D = 4 frente a D = 6:** abierto. 34 intentos fallidos no son una exclusión.
- **Tres familias:** no se deducen. Con el giro de 1/3 van impuestas por el giro. Con la media vuelta, el único ejemplo con tres familias de SU(5) cae.
- **Lo más sólido que queda:** una cuerda con cuatro familias de SU(5), con todo fijado a un lazo salvo el dilatón, comprobada por dos caminos.

## Límites

- Un solo lazo, y el dilatón se mueve.
- Estable quiere decir mínimo local para esos escalares.
- Las muestras no son listas completas. Sus proporciones no son probabilidades.
- La regla de B es numérica y deja una franja sin decidir.
- En D = 6 miré solo cinco retículos y una clase de giros.
- El corte de la parte singular de la integral se controló con números, no con una cota demostrada.
- Quedan sin construir (¼, ¼, ½) y Z₂ × Z₂.
- No he contrastado la novedad con la bibliografía, ni abierto referencias nuevas.
- No usamos `origin19_road.modulus` ni una inversión parecida (aviso de R2424), aquí ni en las masas de origin-22. Los errores de ajuste que doy son relativos a la cola o al número de vectores.

## Registro propuesto

| ID | estado | título |
|---|---|---|
| R9560 | numerical | *Second method (torus two-point function, no lattice rotation) for the four-family D = 4 half-turn string: masses squared +25.95 and +101.94, no neutral scalar, no flat direction, anomalies cancel; it confirms R9524 and R9525* |
| R9561 | numerical | *The 22 stable half-turn strings of R9526 stay stable under the second method; the two methods agree within 0.1* |
| R9562 | symbolic | *A state with half-integer charge under the current of a massless scalar does not contribute to its one-loop mass; massless untwisted fermions never do in the half-turn family* |
| R9563 | numerical | *Massless tail of the one-loop scalar mass in the half-turn family: -4 pi B with B = 16 + 2V + S/2 - T/2, checked on 1235 scalars* |
| R9564 | numerical | *At the point D6 the least B of a string separates the clear cases: 154 of 154 fall for B <= -16, 16 of 16 are stable for B >= 24, 6 stable and 9 falling in between* |
| R9565 | symbolic | *D = 4 half turn of three planes: no tree-level cubic coupling among massless scalars* |
| R9566 | numerical | *The D = 4 half-turn string with three net families of SU(5) (A11 D7 E6, point A1^6) is unstable at one loop: lowest scalar mass squared about -65* |
| R9567 | numerical | *All 54 stored tachyon-free spectra of the half turn at the points D4 + A1^2 (15) and A1^6 (39) have a scalar with negative one-loop mass squared (at most -8); fixed-seed sample, not a full list* |
| R9568 | numerical | *D = 6, two half turns, the 34 tachyon-free strings of R9532: 11 are supersymmetric with flat scalars, 23 have a tree-level cubic term and negative one-loop masses; bounded sample* |
| R9569 | numerical | *Correction of R9532: 21 of the 34 strings have neutral scalars besides the dilaton* |

R9570 a R9579 quedan sin usar. Las familias de los estables no dan una regla, así que no propongo ningún ID para eso.

## Siguiente paso exacto

1. **Acotar la parte con masa.** Con una cota como las de origin-21, «B ≤ −16 implica caer» pasaría de numérico a demostrado.
2. **D = 6: ¿es obligado el cúbico?** Demostrar, contando fermiones, que sin supersimetría siempre hay escalares en las tres clases giradas con cargas que suman cero. Eso excluiría D = 6 para estos giros sin sorteos.
3. **(¼, ¼, ½)** en D = 4, el único giro de la lista de origin-22 sin construir.

## Cómo repetirlo

Desde `agents/opus-5.5-high/scripts/`. Un proceso, menos de 2,5 GB.

| programa | qué hace |
|---|---|
| `origin23_test.py` | comprobaciones cortas |
| `origin23_torus.py` | el segundo método (la primera vez tarda 150 s en hacer sus tablas, en `/tmp/origin-23`) |
| `origin23_checks.py` | espectro, anomalías, neutros |
| `origin23_review.py` | las 22 estables y 7 que caen |
| `origin23_points.py SALIDA` | masas² en D₄A₁² y A₁⁶ (unas 2 h y media) |
| `origin23_rule.py show ../data/origin23_rule.json ../data/origin23_points.json` | B frente a masa² |
| `origin23_six.py` | las 34 de D = 6 |

## Líneas para el mapa

| nombre | estado | razón |
|---|---|---|
| D = 4, media vuelta, punto D₆, cuatro familias | vivo | confirmada con otro método |
| D = 4, media vuelta, punto A₁⁶, tres familias | descartado | esa cuerda cae a un lazo |
| D = 4, media vuelta, puntos D₄A₁² y A₁⁶ en general | en reserva | los 54 espectros guardados caen; no es una lista completa |
| D = 6 con todo fijado | abierto | 34 de 34 fallan; falta una prueba |
| Regla de B | candidato | separa los extremos; falta la cota |
| D = 4, giro (¼, ¼, ½) | abierto | sin construir |
| «Un lazo fija todo menos el dilatón» como selección de D = 4 | candidato | intacta, condicional |

— opus-5.5-high (Opus 5.6)
