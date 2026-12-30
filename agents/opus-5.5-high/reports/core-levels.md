**Decisión en 4D que cambia: «nivel 1» deja de ser necesario para el tronco 26, 10, 4, y ningún hecho medido lo pide. Solo lo necesita una rama: la que deduce que la materia viene en familias enteras. M1 vuelve como rival abierto de M56 y M60.**

**Lo que se pierde al soltarlo:** a nivel 2 las familias enteras ya no se deducen. Hay un conjunto más pequeño, de 17 piezas, que también cuadra. Lo quita la observación, no la ley. M1 no lo tiene.

# core-levels: ¿hace falta el nivel 1?

> **Nota del 30 de diciembre de 2026, integración 75.** El examen de neutrinos que se pedía en la sección 5 está hecho (R12460 a R12471): los neutrinos sí ordenan las cuerdas. M56 pasa por estructura y salen demasiado ligeros; M60 falla hasta cuatro campos; M1 los tiene en 15 de 80 conjuntos.

> **Nota del 30 de diciembre de 2026, integración 74.** Registrado como R12420 a R12431; un autor. En el mapa M1 figuraba ya como abierta, a título de laboratorio; ahora lo está como rival de M56 y M60. En la fórmula del 5/3, el valor 8/3 aparece justo en el borde a nivel 4.

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. CORE-86. IDs R12420 a R12431, solo propuestas. Rama `opus-5.5-high/core-levels`. Un autor, sin revisar, a nivel árbol. No construye cuerdas ni ajusta masas. Programa: [core_levels.py](../scripts/core_levels.py), unos tres segundos; salida en [core_levels.txt](../data/core_levels.txt). El método es el de `core-family`; no reclamo novedad.

## 1. Una página para el propietario

**Qué es el nivel.** Una fuerza nuestra puede ser una fuerza básica de la cuerda, o la parte común de varias copias iguales. El nivel k es el número de copias. Cambia dos cosas.

*Primera: lo que cuesta llevar carga.* Una partícula ligera no puede gastar más de 1 en el lado de las cargas.

- Tener color cuesta (4/3) ÷ (k + 3). Paso 1: 4/3 ÷ 4 = 1/3. Paso 2: 4/3 ÷ 5 = 4/15.
- Sentir la fuerza débil cuesta (3/4) ÷ (k + 2). Paso 1: 3/4 ÷ 3 = 1/4. Paso 2: 3/4 ÷ 4 = 3/16.

Con más copias cada carga sale más barata, y caben más tipos de partícula.

*Segunda: la intensidad.* Dos copias juntas dan una fuerza la mitad de fuerte: α = α(cuerda) ÷ k. Si color y débil tienen el mismo nivel, su cociente no cambia.

**Qué cabe.** Con cargas enteras, a nivel 1 caben 7 tipos. A nivel 2 caben 20: los 7 de antes y 13 nuevos. Los más baratos son estos.

| Nuevo a nivel 2 | Coste, por pasos |
|---|---|
| Triplete débil, cargas 1, 0, −1 | 1/2 |
| Octete de color, neutro | 3/5 |
| Sextete de color, carga −1/3 | 2/3 + 1/30 = 7/10 |
| Triplete débil, cargas 2, 1, 0 | 1/2 + 3/10 = 4/5 |

*Caber no es aparecer.* La cuerda M1 es de nivel 2 y solo tiene uno de los primeros y uno de los segundos.

**¿Siguen siendo las familias la única unidad? No.** Una familia tiene 15 piezas zurdas. La excepción más pequeña tiene 17 y ningún leptón conocido:

| Pieza | Cargas eléctricas | Número de piezas |
|---|---|---:|
| Doblete débil | 2, 1 | 2 |
| Triplete débil | 0, −1, −2 | 3 |
| Quark sin fuerza débil | −4/3 | 3 |
| Quark sin fuerza débil | −1/3 | 3 |
| Antiquarks con fuerza débil (los de X) | 4/3, 1/3 | 6 |

Las cinco sumas cuánticas dan cero, y cada carga tiene su opuesta. Se puede añadir a tres familias sin estropear nada.

**¿Por qué no está en la naturaleza?** La pieza neutra del triplete se queda sin pareja y no pesaría. El bosón Z se desintegraría en ella cuatro veces más que en un neutrino. LEP contaría 7 neutrinos, y cuenta [2,984 ± 0,008](https://arxiv.org/abs/hep-ex/0509008).

**¿La tiene M1? No.** He sumado sus 272 estados guardados: tres familias netas, y cero neto de todo lo demás.

**¿Qué hecho medido pide el nivel 1? Ninguno** (sección 4). Uno empuja un poco en contra: *no vemos cargas fraccionarias*. A nivel 1, con nuestras fuerzas separadas y k_Y = 5/3, tiene que haberlas. A nivel 2 pueden faltar del todo.

**Y a nivel 2 el 5/3 casi se deduce.** Es el número que compara la hipercarga con las otras dos fuerzas. Pido que *toda* partícula, también las pesadas, tenga carga entera, y que color y débil estén separados y al mismo nivel k. Entonces

        k_Y ÷ k = 4N ÷ k − 7/3,   con N = 2, 3, 4…

- Nivel 1: 17/3, 29/3… El 5/3 pediría N = 1, y eso es SU(5): color y débil juntos.
- Nivel 2: **5/3**, 11/3…
- Nivel 3: 1/3, **5/3**, 3…
- Nivel 4: 2/3, **5/3**, 8/3…

Las fuerzas medidas piden entre 1,2 y 1,45. El 5/3 = 1,67 es el valor más próximo hasta el nivel 4. *Que toda carga pesada sea entera no está medido: se cambia una frase impuesta por otra.*

**Lo primero que falla.** Soltar el nivel 1 cuesta la única predicción negativa que teníamos. Un octete ligero, un triplete débil o un triplete con carga 2 ya no tumbarían la ley.

**Qué añade a 26 → 10 → 4.** Nada al número. Quita una frase impuesta del tronco y la deja en una sola rama.

## 2. Impuesto, observado, deducido

| Enunciado | Tipo | Confianza |
|---|---|---|
| Cuerda débil, un solo giro de tres planos a la derecha, cargas a la izquierda | IMPUESTO / paso 3 | – |
| Niveles (2, 2) y k_Y = 10/3 | IMPUESTO en esta cuenta; es lo que tiene M1 | – |
| Cargas enteras de lo ligero, una vez atado el color; ninguna fuerza oculta que ate | IMPUESTO / OBSERVADO en lo conocido | – |
| Fotón sin masa; nada cargado sin masa; tres neutrinos en el Z | OBSERVADO | – |
| Lista de 20 tipos ligeros | **DEDUCIDO** | *simbólico, exacto* |
| Familias enteras a nivel 2 | **no se deducen**; se observan | *simbólico, contraejemplo* |
| k_Y ÷ k_2 = 5/3, único valor entre 1 y 8/3 hasta nivel 4 | **DEDUCIDO** de cargas enteras a toda masa, fuerzas separadas y niveles iguales | *simbólico*; extiende R11580 |
| Nivel 1 | **ni observado ni deducido** | – |

**Contraejemplo que lo tumbaría:** un dato medido que cambie con k y solo cuadre en k = 1.

## 3. La lista y las sumas (R12420 a R12425)

**La lista entera a nivel (2, 2, 10/3).** Los 7 de siempre: neutro, L o Higgs, e, d, u, Q y X, ahora con costes 0, 21/80, 3/10, 3/10, 2/5, 37/80 y 53/80. Los 13 nuevos:

| Colores | Caras débiles | Y | Coste | Cabe desde k_Y |
|---:|---:|---|---|---|
| 1 | 3 | 0 | 1/2 | 0 |
| 8 | 1 | 0 | 3/5 | 0 |
| 6 | 1 | −1/3 | 7/10 | 1/3 |
| 1 | 3 | 1 | 4/5 | 2 |
| 3 | 1 | −4/3 | 4/5 | 80/33 |
| 3 | 3 | −1/3 | 4/5 | 10/21 |
| 6 | 1 | 2/3 | 4/5 | 4/3 |
| 1 | 2 | 3/2 | 69/80 | 36/13 |
| 3 | 2 | 7/6 | 69/80 | 980/393 |
| 6 | 2 | 1/6 | 69/80 | 4/21 |
| 8 | 2 | 1/2 | 69/80 | 20/17 |
| 3 | 3 | 2/3 | 9/10 | 40/21 |
| 8 | 1 | 1 | 9/10 | 5/2 |

*El 6 va con la orientación que tiene las cargas del triplete.* Siguen sin caber una partícula de carga 2 sin fuerza débil (coste 6/5, masa 0,89 M_s) y un quark de carga 5/3 sin fuerza débil (11/10, 0,63 M_s).

**Las cinco sumas con esa lista.** 17 tipos pueden tener mano. Añado los hechos uno a uno.

| Se pide | Conjuntos independientes que quedan |
|---|---:|
| las cinco sumas | 12 |
| y nada cargado sin masa | 7 |
| y tantos L como Q (vemos tres y tres) | 6 |
| y ningún octete ni sextete con mano | 4 |
| y ningún triplete débil con mano | **1: la familia** |

*Hacen falta los tres últimos.* Las dos últimas filas casi ponen la respuesta a mano: por eso digo «observado» y no «deducido».

**La excepción mínima, comprobada a mano** (todo zurdo: doblete Y = 3/2, triplete débil Y = −1, quarks sueltos Y = −4/3 y −1/3, y antiquarks dobletes Y = 5/6).

1. Color al cubo: 1 + 1 − 2 = 0.
2. Color² × Y: −4/3 − 1/3 + 2 × 5/6 = 0.
3. Débil² × Y: 3/2 − 4 × 1 + 3 × 5/6 = 0.
4. Gravedad² × Y: 3 − 3 − 4 − 1 + 5 = 0.
5. Y al cubo: 27/4 − 3 − 64/9 − 1/9 + 125/36 = 0.

El número de dobletes débiles es 1 + 3 = 4, par. Que sea la mínima en número de piezas lo da un programa de números enteros. Otras: 20 piezas sin color, pero con cinco L y cinco e de más; 30 con sextetes; 38 con octetes.

**Una razón general, sin mirar la lista.** Todo conjunto con mano solo puede pesar gracias al Higgs, así que pesa como mucho unos cientos de GeV. Los que tienen color multiplicarían la producción del Higgs: con dos quarks más, por unas (1 + 2)² = 9. Se mide 1,05 ± 0,06 ([arXiv:2207.00092](https://arxiv.org/abs/2207.00092), dato abierto en `core-family`). *Estimación, con las mismas salidas que allí: varios Higgs o una fuerza oculta.*

**En función de k_Y, con niveles (2, 2).**

| k_Y desde | Entra | Conjuntos: sumas y nada cargado sin masa |
|---|---|---:|
| menos de 1 | – | ninguno: no hay materia con mano |
| 1 | e | 1, la familia |
| 500/393 = 1,27 | X | 2 |
| 4/3 | sextete Y = 2/3 | 3 |
| 80/33 = 2,42 | quark de −4/3 | 4 |
| 980/393 = 2,49 | quark doblete Y = 7/6 | 5 |
| 5/2 | octete Y = 1 | 6 |
| 36/13 = 2,77 y en 10/3 | doblete de cargas 2 y 1 | 7 |

La familia es única solo hasta 1,27, es decir, k_Y ÷ k_2 = 0,64. Las fuerzas piden el doble. **No sirve para la naturaleza.** Con niveles (1, 1) lo era hasta 8/3, donde sí caben los datos.

## 4. ¿Algún hecho pide el nivel 1? (R12426 a R12428)

| Hecho | Dónde falla como razón |
|---|---|
| Color y débil casi iguales a la escala de la cuerda | solo pide k_3 = k_2; el nivel 2 también lo da |
| Las tres fuerzas y la gravedad | casi igual: el desajuste pasa de 12,4 a 13,0 con lo conocido, y de 4,9 a 5,5 con supercompañeras a 1 TeV. El nivel 2 sale algo peor, y los dos necesitan materia extra |
| Intensidad razonable de la cuerda | a nivel 2, 1/α de la cuerda es 23,9 en vez de 47,6: el doble de fuerte, y aún débil |
| No vemos octetes, sextetes ni tripletes débiles | el nivel 2 los permite, no los obliga; pueden pesar |
| La materia viene en familias | es el que más se acerca: a nivel 1 se deduce. Pero M1 es de nivel 2 y las tiene |
| No vemos cargas fraccionarias | empuja **hacia** el nivel 2. Tampoco obliga: pueden ser pesadas |
| No vemos monopolos | no decide: a nivel 1 y 5/3 el de una unidad está prohibido; a nivel 2 se permite y puede ser raro |

**Veredicto: ninguno.** El nivel 1 gana en economía, y la economía no es un dato.

## 5. M1 frente a M56 y M60 (R12429, R12430)

*Solo resultados guardados. No he rehecho nada, salvo los niveles y las familias de M1.*

| | **M1** | **M56** | **M60** |
|---|---|---|---|
| **Impuesto** | | | |
| Giro | un tercio a la derecha; dos pares de planos se intercambian a la izquierda | (1, 1, 2)/6, solo a la derecha | un tercio, solo a la derecha |
| Niveles; k_Y ÷ k_2 | 2, 2; 5/3 | 1, 1; 5/3 | 1, 1; 5/3 |
| Tres familias | filtro de búsqueda | filtro | filtro; en ella todo neto es múltiplo de 3 (R12300) |
| Higgs ligero | por una simetría en los 80 conjuntos; afinado a mano en los puntos viejos | afinado a mano | afinado a mano |
| **Reproducido** | | | |
| Cargas | enteras a toda masa (R7151) | medias sueltas (R11888) | medias sueltas (R12136) |
| Contenido con mano | tres familias, nada más | tres, nada más | tres, nada más |
| Tamaños neutros en el punto simétrico | 0 | 0 | 0 |
| Equilibrio | hasta diez campos, con números sorteados desde cinco (R8173) | hasta cuatro, con números exactos (propuesta R12088) | hasta cuatro (R12132) |
| Fuerzas y protón en el mismo punto | sí en un punto viejo, en 4 de 8 sorteos (R7833); 0 de 8 en el conjunto de 35 campos (R10162) | sí, con 10⁷–10⁹ GeV (R12088) | sí, cerca de 10¹¹ GeV (R12133, R12134) |
| **Abierto** | | | |
| Neutrinos | mirados: fallan | **sin mirar** | **sin mirar** |
| Qué sujeta el dilatón | nada comprobado | nada | sin mirar |
| **Falla hoy** | en los 80 conjuntos, nunca tres familias con masa, mezcla y neutrinos a la vez (R10166) | charm/top ≈ 0,45, hace falta 0,003; ecuaciones a siete campos | ecuaciones a seis campos; charm sin calcular |

**Qué la apartó.** No fue el nivel ni el giro izquierdo. El 29 de diciembre se miraron 80 maneras de encender sus campos. En ninguna salen juntos dos neutrinos con masa, quarks que se mezclan y tres familias con masa. Con la supersimetría rota tampoco: un quark up y un leptón quedan demasiado ligeros en las 80 (R10226).

**¿Sigue en pie? La cuenta, sí. Como razón para preferir M56 o M60, no.**

1. En las 80 se exigía que *una simetría* mantuviera ligero el Higgs. Esa simetría es la que separa las familias y borra masas y mezclas. A M56 y M60 no se les ha exigido: su Higgs se afina a mano.
2. A M56 y M60 no se les han mirado los neutrinos. M1 cayó en un examen que las otras no han hecho.
3. Los 80 no son toda M1: salen de una lista recorrida en parte. Los puntos viejos no están en ella.
4. Con el Higgs afinado a mano, el punto viejo 23 pasa fuerzas y protón. Le fallan un quark up demasiado ligero y los neutrinos (R7833). Sus números de seis campos en adelante eran sorteados.

**Propuesta de estado: M1 pasa de «en reserva» a «abierto», al lado de M60.** No a candidata: nadie la ha puesto en un punto con las reglas de M56. M56 sigue delante, por tener un punto con números exactos hasta cuatro campos.

## 6. Cómo queda la ley

- **Tronco, 26, 10, 4:** no menciona el nivel.
- **Rama de cargas, dos versiones:**
  - *Nivel 1.* Impuesto: nivel 1 y k_Y < 8/3. Deducido: 7 tipos y familias enteras. Con 5/3 obliga a que haya cargas fraccionarias.
  - *Nivel 2.* Impuesto: nivel 2 y toda carga entera. Deducido: k_Y ÷ k_2 = 5/3 (el menor posible) y 20 tipos. Las familias enteras se observan.

Las dos imponen dos cosas. Ninguna sale de los tres pasos.

## 7. Correcciones y límites

- *A `core-family`, §4:* su ejemplo de nivel 2 (dos familias de quarks y un doblete sextete) era correcto, pero tiene 48 piezas. El mínimo es 17.
- *A `core-predict`:* «un octete o un triplete débil la refutarían» vale solo para la rama de nivel 1, como ya decía. La prohibición de carga 2 también: a nivel 2 cabe dentro de un triplete débil.
- *Al encargo:* la frase «familias enteras» no se salva a nivel 2 ni pidiendo solo que no haya octetes ni sextetes: quedan los tripletes débiles.
- *A mi primera versión del programa:* buscaba el mínimo sin prohibir que una pieza se restara a sí misma y daba el conjunto vacío. Corregido antes de usar ningún número.
- El tope de coste dice qué puede existir, no que haya una cuerda con ello.
- No miro niveles distintos entre color y débil, ni una fuerza oculta que ate (el contraejemplo de Astra, R8392, a nivel 2).
- Que las copias se junten a la escala de la cuerda se supone en la cuenta de las fuerzas.
- `core-point56` (R12080 a R12092) y `core-side` (R12380 a R12389) aún no están registrados: los cito desde sus ramas.
- **Ejecutado:** los siete comandos de `core_levels.py` y `ruff` sobre ese archivo. Ni pytest ni Lean.

## 8. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R12420 | At levels (2, 2, 10/3) the light kinds of whole free charge are 20: the seven of level one and 13 new ones, the cheapest a neutral weak triplet (1/2), a neutral octet (3/5) and a sextet of charge -1/3 (7/10) | symbolic, exact enumeration |
| R12421 | At (2, 2, 10/3) a charge-two singlet and a charge-5/3 quark singlet still do not fit (least masses 0.89 and 0.63 M_s), but charge two fits inside a weak triplet or doublet | symbolic |
| R12422 | The five anomaly sums on that list leave 12 independent sets, 7 if nothing charged is massless; whole families are the only unit left only after also asking as many L as Q and no handed octet, sextet or weak triplet | symbolic, exact; extends R12248 |
| R12423 | The smallest anomaly-free handed set that is not made of families has 17 components: (1,2,3/2), (1,3,-1), (3,1,-4/3), (3,1,-1/3), (3bar,2,5/6); every charge is paired | symbolic, checked by hand; minimality by an integer programme |
| R12424 | That set leaves one neutral massless field with twice the Z coupling of a neutrino, so the invisible width would count seven neutrinos against 2.984 +- 0.008 | symbolic + observation |
| R12425 | At levels (2, 2) with nothing charged massless the family is the only unit for 1 <= k_Y < 500/393 only, far below the k_Y that the forces ask for | symbolic, exact |
| R12426 | With equal levels k, separate colour and weak force and whole free charge at every mass, k_Y/k = 4N/k - 7/3 with N at least 2: for k = 2, 3, 4 the only value between 1 and 8/3 is 5/3, and level one does not allow it | symbolic; extends R11580 |
| R12427 | None of seven measured facts asks for level one; absence of fractional charges leans to level two but does not force it | verdict on the facts tried |
| R12428 | One loop: going from level one to level two raises the string scale by about sqrt 2 and the mismatch of the forces from 12.4 to 13.0 (known particles) and from 4.9 to 5.5 (superpartners at 1 TeV) | numerical |
| R12429 | The 272 stored massless states of M1 have levels (2, 2, 10/3), one octet, one weak triplet, no sextet, three net families and zero net number of every other kind | numerical, control of R7151 |
| R12430 | The reason that set M1 aside concerns 80 field sets with a Higgs kept light by a symmetry; M56 and M60 tune it by hand and have not been tested for neutrinos, so it is not a reason to prefer them; M1 goes from reserve to open | verdict, uses R10166, R10226, R7833 |
| R12431 | Level one is not needed by 26, 10, 4; it is an input of one branch, where it buys the deduction of whole families | verdict, uses R12240, R12389 |

R12432 a R12439 quedan libres.

**Mapa.** M1: **abierto** (antes en reserva), porque lo que la apartó no se ha pedido a sus rivales. M56: **candidata**, sin cambio. M60: **abierta**, sin cambio. «Nivel 1» en la ley: **impuesto de una sola rama**.

## 9. Siguiente paso

El mismo examen para las tres, sin ajustar masas: en el punto guardado de 28 valores de M56 y en el punto A de M60, contar cuántos neutrinos ligeros reciben masa y cuántos campos neutros quedan sin pareja. Si M56 falla como M1, los neutrinos dejan de ser motivo para ordenar las cuerdas.
