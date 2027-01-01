# build-fam20: las tres familias de D20

**Qué se ha construido:** las matrices de los quarks up, down y de los leptones con carga de D20 en su punto vivo, el de 42 campos (P42), con la regla heredada: a nivel árbol solo campos, y los conjugados a un lazo, 0,0023 veces menores.
**Qué predicción cambia:** de las nueve masas, P42 da bien el top y, en tamaño, el strange y el muon. El charm sale con 10⁻⁷ GeV y el dato pide unos 0,3 a esa energía. **P42 muere como modelo de las masas.** Los quarks nuevos de color no molestan: pesan 10⁷ a 10⁹ GeV y viven menos de 10⁻¹⁴ s.
**Qué es nuevo y qué es comprobación:** *nuevo*, que si el Higgs ligero es uno de los siete que dan el top, el bottom y el tau solo pesan a un lazo, y el hueco entre top y bottom sale sin elegirlo; que la carga de orden tres pone un u ligero en una clase y dos en otra, y por eso falta el charm; y que tres puntos de las listas guardadas llegan más lejos en las masas. *Comprobación*, m_b = m_tau en M_R (SU(4)) y la forma de la mezcla con quarks pesados.

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R18272 a R18279 y R18310 a R18319, solo propuestas. Un autor, sin lector; nivel árbol más una estimación de un lazo. *La sección A se escribió y se subió antes de calcular (cc82aa21) y no se ha tocado; su regla A1 estaba mal, y se corrige en la sección 1.*

> **Nota del 1 de enero de 2027 (integración 117).** El desacuerdo de la sección 2 está resuelto: build-loop20 cortaba productos con tres campos grandes y retira su 0,41 y su 1,8. En el punto de 42 los dos dan 0,21 y 0,10. En el de 48 dan 0,67 y 0,73 aquí, 0,80 y 0,79 allí; el valor común es 0,7 a 0,8.

## Página para el propietario

**Paso 1. Quién da masa a quién.** Un quark up pesa si el producto Q · u · Higgs es neutro. Si no lo es, hay que añadir campos encendidos. Cada campo grande cuesta un factor x, entre 0,3 y 0,6. Cada campo que rompe SU(4) cuesta v = M_R/M, unas 6 · 10⁻⁵.

**Paso 2. La regla que faltaba.** D20 no tiene supercompañeras, pero viene de una cuerda que sí las tiene, y hereda sus choques. En esos choques entra el campo y *no* su conjugado. El conjugado entra a un lazo, con un factor 0,37/(16π²) = 0,0023, uno entre 400.

**Paso 3. El top pesa y el bottom no.** El Higgs que da masa al top es un campo. Para el bottom y el tau haría falta su conjugado. Luego su masa nace a un lazo:

- top: 1
- bottom y tau: 1/400, por alguna potencia de x

*Nadie ha elegido ese hueco.* El dato es m_b/m_t = 1/70 a la energía de M_R. En P42, con x = 0,6, sale de 1/200 a 1/1800. Va en la dirección buena, y se queda corto entre 3 y 25 veces.

**Paso 4. Bottom y tau van juntos.** Salen iguales en M_R, porque SU(4) junta quarks y leptones. Bajando hasta la Z, el bottom queda un 48 % por encima de lo que toca. *Es una relación fija que hoy falla.* Hace falta una corrección que note que SU(4) está rota.

**Paso 5. Por qué muere.** Los campos encendidos dejan una carga con tres valores: 0, 1 y 2. Un quark u ligero tiene un valor y los otros dos tienen otro. Un Higgs tiene un solo valor, así que el que encaja con el primero no encaja con los demás. Esos dos necesitan dos campos que rompen:

- primer u: 1
- los otros dos: v² ≈ 4 · 10⁻⁹

El charm debería ser 3 · 10⁻³ del top. Le falta un factor de un millón. *El mismo reparto que hace que solo el top sea pesado deja al charm sin masa.*

**Paso 6. ¿Hay un punto mejor?** Entre los puntos que ya teníamos guardados, sí para las masas. En tres de ellos los tres u pesan sin ayuda de v. Pero todos comparten un defecto: piden tres quarks nuevos cerca de 2000 GeV, en el borde de lo que el LHC ya ha mirado. Eso los hace *comprobables*. Ninguno da las nueve masas en su sitio.

**Paso 7. Los quarks nuevos y el protón.** Los de P42 llevan la carga del quark d, son libres (no van dentro del candado SU(8)) y decaen en un quark normal y un Higgs mucho antes de que el universo cumpla un segundo. El protón vive de sobra.

**Elegido y reproducido.** Elegido: el punto (qué campos están encendidos), x, y cuál de los 21 Higgs es el ligero. Los números de orden uno son al azar, *no están ajustados*. Reproducido: un solo quark muy pesado, y bottom y tau mucho más ligeros que él. No reproducido: charm, up, down, electrón, el valor exacto de bottom y tau y la mezcla V_tb.

## 1. La corrección a la sección A

- **A1 estaba mal a nivel árbol.** Decía que los conjugados entran libremente. build-loop20 (38aaa799) mostró que no: todos los campos menos los ochos son la parte sin dividir de la cuerda con supercompañeras. *Rehíce todas las cuentas.*
- El caso especial: los compañeros de las fuerzas separadas (el Q número 212, por ejemplo) se unen a la materia con *un* conjugado, una vez. Está incluido.
- **A3 decía que entre 10⁻² y 10⁻⁶ había un hueco.** El lazo pone un escalón justo ahí, en 2 · 10⁻³.
- *Un lazo* es aquí un tamaño estimado, no una integral hecha. `heuristic`

**Cómo se cuenta.** Con un conjugado permitido, la pertenencia a la red de cargas es exacta, a cualquier orden. Con solo campos se buscan todos los productos de hasta seis escalares, con sus cambios de forma. Un producto (u 65 con 410, dos que rompen y tres grandes) se comprobó con una búsqueda aparte de enteros: hay 24. `numerical`

## 2. Las fuerzas, rehechas con todos los productos

`numerical`, órdenes `real` y `redo`. Incluyen el empuje de los escalares a un lazo de build-loop20 (2,0; 3,6 y 1,9).

| Punto | x = 0,3 | x = 0,6 | M_R en GeV |
|---|---:|---:|---:|
| **P42**: 42 campos + 5 | **0,21** | **0,10** | 3 · 10¹³ |
| los 48 de build-nolock + 5 | 0,67 | 0,73 | 3 a 6 · 10¹¹ |
| F20: 10:0, punto 2062, 43 + 2 | 1,29 | 0,22 | 2,5 · 10¹² (x = 0,6) |
| F40: 10:0, punto 4819, 40 + 2 | 0,56 | 0,89 | 1,3 · 10¹³ (x = 0,3) |
| D9: 9:0, punto 2893, 37 + 2 | 3,1 | 1,07 (0,60 con x = 1) | 2,5 · 10¹² |

- **P42 mejora: de 0,41 a 0,1 o 0,2.**
- **El punto de 48 campos no está muerto por las fuerzas.** build-loop20 daba 1,8 o más. Su cuenta corta los productos con uno o dos rompedores en dos campos grandes; el que hace falta lleva tres. *La diferencia es ese corte.* Los dos deben mirarlo antes de cambiar el registro. No cambia la elección: P42 cierra mejor.

## 3. Las tres matrices en P42, para los 21 Higgs

`numerical`, órdenes `truth` y `who`. x = 0,6 y v = 6 · 10⁻⁵, mediana de cinco juegos de números. Los valores son los acoplamientos en M_R; 1 son 174 GeV, antes de bajar la energía.

| Higgs | tipo | up | down | leptones |
|---|---|---|---|---|
| 246, 254 | (1,2,2), campo | 0,6 · 2e-9 · 8e-10 | 4e-4 · 2e-4 · 4e-8 | 4e-4 · 3e-4 · 4e-12 |
| 327 | (1,2,2), campo | 0,2 · 8e-12 · 5e-13 | 2e-3 · 3e-4 · 3e-8 | 2e-3 · 3e-4 · 3e-12 |
| 373, 384, 408, 419 | (1,2,2), campo | 0,2 a 0,5 · 2e-9 · 4e-13 | 1e-3 · 2e-4 · 4e-8 | 1e-3 · 3e-4 · 2e-12 |
| 562, 594, 605, 629, 640, 684, 692 | (1,2,2), conjugado | 1e-3 · 3e-4 · 3e-13 | 3e-5 · 2e-9 · 1e-12 | 0,3 a 0,8 · 3e-9 · 5e-10 |
| 93, 489 | (4,2,1), conjugado | 1e-7 · 8e-8 · 1e-8 | 0,4 a 0,8 · 3e-5 · 1e-8 a 4e-6 | 1e-4 · 1e-5 · 1e-7 a 4e-6 |
| 18, 46, 92, 513, 527 | (4,2,1) | menos de 4e-5 | menos de 2e-3 | menos de 3e-4 |
| *hace falta en M_R* | | *0,5 · 2e-3 · 3e-6 (aprox.)* | *7e-3 · 1e-4 · 6e-6 (aprox.)* | *1e-2 · 6e-4 · 3e-6 (aprox.)* |

La última fila es orientativa (`heuristic`): masas medidas llevadas a M_R con las mismas ecuaciones de A3, redondeadas a una cifra.

- **Los buenos de los 14 son siete: 246, 254, 327, 373, 384, 408 y 419.** Son los únicos que dan un top. Los otros siete dan un *tau* tan pesado como el top.
- **El bottom es de un lazo, sin excepción.** A nivel árbol, ningún producto de campos une Q, d y un Higgs bueno. El único choque posible es el del compañero Q 212, y su parte en las tres Q ligeras es cero.
- **El mejor para el bottom es el 327:** m_b/m_t = 0,005 con x = 0,6 y 0,010 con x = 0,3. Hace falta 0,014. Pero deja el charm aún más ligero.
- **¿Alguno da uno pesado y los otros ocho por potencias?** Ninguno de los 21. *Ninguna masa es cero exacto*: con conjugados y hasta cuatro rompedores todas aparecen. Mueren por tamaño, no por prohibición.

**El reparto que nadie eligió.** La carga de orden tres, exacta con los 42 encendidos:

- los cinco u están en tres clases: {64, 403}, {65} y {98, 122}
- las Q, en una sola clase, menos la 212
- los siete Higgs buenos, en una clase; los siete conjugados, en otra

El u 65 se hace pesado con una pareja de más. Quedan ligeros uno de la primera clase y los dos de la tercera. El primero casa con los Higgs buenos: es el top. Los otros dos casan con los conjugados, a un lazo, y dan 1e-3 y 3e-4. *Un Higgs que mezclara las dos clases daría top y charm*, 0,6 y 1e-3; el tercero quedaría 100 veces pesado. Pero esa mezcla lleva carga, y solo aparece con campos que rompen.

**La mezcla de dobletes.** Solo se mezclan los que tienen la misma carga. En P42 los siete buenos quedan sin masa a nivel árbol hasta v². Cuál de ellos es el ligero lo decide un lazo, y no está calculado con sus signos. Las clases dan el mismo resultado para los siete. `numerical`, orden `light`

## 4. ¿Va el bottom con el top, y el tau con el bottom?

`numerical`, orden `who`, seis juegos de números; entre paréntesis, el rango.

| Punto y Higgs | V_tb | b/tau | s/mu | d/e |
|---|---:|---:|---:|---:|
| P42, 246 | 0,8 (0,1 a 0,9) | 0,97 (0,7 a 1) | 1,0 | 2 · 10⁴ |
| P42, 327 | 0,3 (0 a 0,9) | 0,94 (0,8 a 1) | 0,8 | 2 · 10⁴ |
| F20, 246 | **2 · 10⁻⁷** | 1,0 | 1,0 | 2 · 10⁻⁵ |
| D9, 170 | 0,2 (0 a 0,4) | 1,0 | 1,0 | 1,0 |

- **b con tau: sí**, a un lazo también, porque un término sin rompedores respeta SU(4). El fallo es el de A3: +48 % en m_b con M_R = 2 · 10¹³.
- **b con t: no.** El dato es V_tb = 0,999. En P42 sale un ángulo cualquiera; en F20 y F40 el bottom va con *otra* familia. Nada en estos puntos alinea las dos matrices. *Es un fallo aparte del charm, y vale para los cuatro puntos.*
- **d con e: no.** En P42 el quark d derecho ligero es de otro bloque, (6,1,1), con una parte del 100 %. Por eso la tercera masa no sigue a SU(4).

## 5. Los quarks de más en P42

`numerical` las masas y las mezclas; `heuristic` las vidas (factor 3).

- Siete parejas tipo d por debajo de M. La más ligera pesa 2 · 10⁶ GeV con x = 0,17, 3 · 10⁷ con 0,3 y 4 · 10⁸ con 0,6. Las dos tipo Q pesan más de 10¹² GeV, y las u y e nuevas, 10¹⁷.
- Son neutras bajo SU(8): *no llevan el candado*. Son quarks libres que forman hadrones.
- Se mezclan con d, s y b con un acoplamiento de 10⁻⁸ a 10⁻⁷. Viven entre 5 · 10⁻¹⁸ y 10⁻¹⁴ s (x = 0,3 y 0,6). El mínimo que pedía A4 era 10⁻¹⁴.
- **No quedan fermiones de color estables, y ninguno está al alcance del LHC.** ATLAS excluye un quark así por debajo de 1,22 TeV (arXiv:1808.02343). `literature`

## 6. Protón y neutrón

`heuristic`, tamaños.

- **Vectores de SU(4).** Solo rompen el número de bariones porque el d ligero es de (6,1,1). En P42 esa mezcla es de 10⁻¹⁴ por el lado izquierdo, y la vida supera 10⁵⁰ años. En F20 la mezcla sube a 10⁻⁶ y dos de cuatro juegos de números dan 1 y 2 · 10³³ años (los otros, más de 10³⁵). El límite es 5,9 · 10³³ para p → K ν (arXiv:1408.1195, `literature`): **F20 con x = 0,6 choca con él** en esos dos casos, por un factor que está dentro del error de la cuenta. D9 da unos 10³⁵ años en tres casos y 4 · 10²⁹ en el cuarto: *no está a salvo*.
- **Escalares de color (6,1,1).** Pesan 10¹⁷ GeV y con signo positivo (build-loop20). Aun con acoplamiento 1, unos 10³⁹ años o más.
- **Los Higgs (1,2,2)** no tienen compañeros de color: no hacen nada. Los siete de (4,2,1) sí los tienen, y son otra razón para no usarlos como Higgs.
- **Los quarks nuevos** por sí solos no rompen el número de bariones. *El neutrón no lo he calculado*: pide dos cambios de bariones y pasa por los mismos escalares de 10¹⁷ GeV.

## 7. Los otros puntos guardados

No es una búsqueda nueva. He releído las listas de build-nolock para 10:0 y 9:0, quedándome con menos rompedores cuando se puede: 60 conjuntos, uno por tipo, de los que daban al menos dos masas de cada clase sin v con la regla antigua y tenían cota de fuerzas menor que 1. Rehechos con la buena, y con D = 0 en la diagonal:

| Punto | up | down | leptones | por qué no vale |
|---|---|---|---|---|
| F20, x = 0,6, Higgs 246 | 0,9 · 0,2 · 0,03 | 3e-4 · 9e-5 · 1e-13 | 3e-4 · 9e-5 · 5e-9 | charm 100 veces de más, quark d sin masa, V_tb nulo |
| F40, x = 0,3, Higgs 254 | 0,8 · 4e-4 · 8e-5 | 1e-5 · 3e-6 · 2e-13 | 1e-5 · 3e-6 · 6e-9 | bottom 1000 veces de menos, quark d sin masa |
| D9 (9:0), x = 0,6, Higgs 170 | 1 · 0,3 · 0,1 | 1e-3 · 3e-4 · 5e-5 | 1e-3 · 3e-4 · 5e-5 | los tres up casi iguales; fuerzas 1,07 |
| D9, x = 0,3, Higgs 170 | 1 · 0,05 · 0,005 | 2e-4 · 8e-6 · 1e-7 | 3e-4 · 1e-5 · 6e-6 | jerarquía en las tres; charm 15 veces de más; fuerzas 3,1 |

- **F40 tiene ya la escalera de los up**, 1, 5 · 10⁻⁴ y 10⁻⁴, solo con potencias de x y un lazo. El dato es 1, 3 · 10⁻³ y 6 · 10⁻⁶. *Pero muere por el bottom.* Su mejor Higgs para el bottom, el 684, da 4 · 10⁻⁴. Aunque se mezclara del todo con el 254, faltaría un factor 17.
- **D9 es la única que da las nueve masas sin ayuda de v.** Su d derecho no es de (6,1,1): por eso no se queda sin masa. Con x = 0,3 tiene jerarquía, pero ahí las fuerzas fallan por 3,1. *Masas y fuerzas tiran de x en sentidos opuestos.*
- **La señal común.** Los tres puntos tienen tres quarks nuevos tipo d a v² · 0,0023 · M. El ajuste de las fuerzas los pega al suelo de 1500 GeV que yo impuse. Con números de orden uno salen de 300 a 8000 GeV, y decaen en 10⁻¹⁸ a 10⁻¹⁰ s. *Serían visibles en el LHC o en el siguiente.* Parte de esos valores ya está excluida.
- El punto de 31 campos de build-end8 no está calculado: su propio autor lo ha dejado en suspenso (build-nu20, A0).

## 8. Límites

- El factor 0,0023 es una estimación. Un factor 3 en él movería el bottom de P42 lo mismo, y no salva el charm.
- Los números de orden uno son al azar, uno por cada combinación invariante. No están calculados en la cuerda.
- D = 0 se ha mirado solo en la diagonal, como en build-nolock. build-end8 enseñó que eso no basta.
- El signo de las masas de un lazo de los dobletes no se usa: no sé cuál de los siete es el ligero.
- Productos con más de seis escalares no están a nivel árbol; con x = 0,6 valen menos que el lazo solo desde el duodécimo. *Alguna entrada pequeña de árbol puede subir.* Las que llevan v² no cambian.
- De las 32 frases, esta construcción rompe la que pide supercompañeras en cuatro dimensiones.

## 9. Datos y programas

`scripts/build_fam20.py` (órdenes `real`, `truth`, `who`, `light`, `decay`, `charge`, `redo`), salidas en `data/build_fam20.txt` con las listas de campos de los cinco puntos. Usa build_nolock.py y build_loop20_forces.py, de la rama build-nosusytop. Las órdenes antiguas (`rank`, `miss`, `again`, `sift`) usan la regla A1 y no sostienen ningún número de este informe, salvo la selección de los 60 conjuntos.

Propuestas para el registro:

- **R18272** (`heuristic`): sin supercompañeras a la vista y con choques heredados, el Higgs que da el top da el bottom y el tau solo a un lazo; m_b/m_t ≈ 0,0023 por potencias de x.
- **R18273** (`numerical`): en el punto de 42 campos de D20, siete Higgs de 21 dan un top; ninguno da el charm (10⁻⁹ del top).
- **R18274** (`numerical`): la carga de orden tres pone un u ligero en una clase y dos en otra, y por eso solo uno pesa con el Higgs del top.
- **R18275** (`numerical`): m_b = m_tau en M_R también a un lazo; V_tb no queda fijado en ningún punto.
- **R18276** (`numerical`): fuerzas con todos los productos: 42 campos, 0,10 a 0,23; 48 campos, 0,67 a 0,81.
- **R18277** (`heuristic`): los quarks nuevos de P42 son libres, de 3 · 10⁷ a 10⁹ GeV con x de 0,3 a 0,6, y decaen en 10⁻¹⁴ s o menos.
- **R18278** (`numerical`): en 9:0, el punto 2893 da las nueve masas sin rompedores; sus fuerzas fallan por 1,07 con x = 0,6.
- **R18279** (`heuristic`): los tres puntos con tres up pesados predicen tres quarks tipo d entre 0,3 y 8 TeV.

R18310 a R18319 quedan libres.

**Líneas para el mapa.** D20, punto de 42 · apartado como modelo de las masas · falta el charm por un millón. D20, F40 (punto 4819) · apartado · escalera de los up, pero bottom 17 veces ligero en el mejor caso. 9:0, D9 (punto 2893) · vivo con condiciones · las nueve masas con jerarquía si x = 0,3; faltan las fuerzas.

## 10. Siguiente paso exacto

En D9 (9:0, punto 2893), con x = 0,3, dos cuentas:

1. *El Higgs ligero.* El 170 da los up; el 1, el 27, el 95 y el 684 dan bottom y tau a nivel árbol, y tienen la misma carga que él. Con las masas de un lazo de 9:0, ya guardadas por build-loop20, ver si la mezcla sale entre 0,05 y 0,2. *Ese rango pone el bottom en su sitio.*
2. *Las fuerzas.* SU(2)_R llega a M con 1/α = 29 cuando las otras dos están en 35. Ver qué pareja de campos, al bajar de M, llena ese hueco sin tocar las tres familias.

*Si las dos salen, 9:0 pasa a ser la mejor cuerda para las familias. Si la segunda no sale, el reparto de orden tres no sirve para las masas en ninguna de las dos cuerdas*, y toca una regla de otro orden.

---

## A. A mano, antes de las matrices

### A1. Qué se permite sin supercompañeras

Con supercompañeras una masa sale de un superpotencial: un producto de campos, nunca de sus conjugados. Sin ellas un término de masa es

    f · f′ · φ₁ … φₙ · φ*ₙ₊₁ … φ*ₘ

Las reglas que siguen contando son estas. `symbolic`

1. **Cargas.** La suma de todos los pesos de la izquierda es cero. Un conjugado entra con el signo cambiado.
2. **Sectores.** Los pasos de V, W y s suman cero. Va incluido en la regla 1, porque el sector se lee en el peso.
3. **Planos.** A la derecha, dos fermiones llevan 1/2 en cada plano y cada escalar lleva una unidad en uno. Con m escalares hay m − 1 cambios de forma, y cada uno mueve una unidad en un plano. Los conjugados mueven al revés.

Qué cambia:

- *Se pierde* la regla "solo campos". Las cargas continuas de los planos dejan de mandar, porque φ φ* las anula.
- *Se queda* todo grupo finito de cargas. Un conjugado lleva la carga opuesta y un campo encendido lleva carga cero: ninguno de los dos la rompe.
- **Un solo Higgs basta.** H da masa a los quarks up, y H* a los down y a los leptones. Con supercompañeras hacían falta dos.

### A2. Números de la regla

Sea q la carga finita que queda en el punto con los 48 + 5 campos encendidos. Hay masa, a algún orden, si y solo si

| Matriz | Condición |
|---|---|
| up | q(Q) + q(u) + q(H) = 0 |
| down | q(Q) + q(d) − q(H) = 0 |
| leptones | q(L) + q(e) − q(H) = 0 |

- Sumando las dos primeras, q(u) + q(d) = −2 q(Q): *H ya no aparece.* Que una familia tenga masa up y masa down a la vez no depende del Higgs.
- SU(4) × SU(2)_R pone u, d, e y ν en el mismo bloque antes de encender los cinco que rompen. Ahí q(u) = q(d) salvo la parte de SU(2)_R. *Si los cinco no llevan carga de orden tres, la regla no puede distinguir quarks de leptones.*
- Con orden tres hay 27 repartos (Q, u, H). Una matriz up tiene rango 3 solo si las cargas de las tres Q y las de los tres u casan con H una a una.

### A3. Bottom y tau

SU(4) da m_b = m_tau en M_R a primer orden. El segundo Higgs del mismo bloque da además un número común para b y t, que la mezcla del Higgs ligero puede bajar. Un lazo, sin supercompañeras, con el tau puesto en su valor (`numerical`, orden `btau`):

| M_R en GeV | m_b en la Z | fallo | m_b/m_tau que haría falta en M_R |
|---|---:|---:|---:|
| 5 · 10¹⁰ | 3,8 | +33 % | 0,75 |
| 10¹² | 4,0 | +41 % | 0,71 |
| 2 · 10¹³ | 4,2 | +48 % | 0,67 |

El dato es 2,85 GeV. Con las parejas ligeras de D20 el fallo sube a +37, +46 y +56 %. **La igualdad exacta falla, y se dice antes de la cuerda.** Hace falta una corrección de un 30 % que sienta SU(4) rota.

También hace falta y_b/y_t = 0,014 en M_R. *Con x cerca de 1 las potencias de x no lo dan; v = M_R/M = 2 · 10⁻⁶ se queda muy corto.* Las dos escalas de D20 dejan un hueco entre 10⁻² y 10⁻⁶.

### A4. Los quarks de más

Un quark nuevo de masa m decae en un quark ligero y un Higgs si su acoplamiento y supera (`symbolic`, orden `life`):

| m en GeV | y mínimo para 0,1 s | si solo hay choque de cuatro fermiones, energía máxima |
|---|---:|---:|
| 10⁴ | 2 · 10⁻¹³ | 7 · 10⁹ |
| 7 · 10⁵ | 2 · 10⁻¹⁴ | 10¹² |
| 6 · 10⁶ | 7 · 10⁻¹⁵ | 2 · 10¹³ |

*Un quark de más que tenga los mismos números que d y se mezcle con él decae de sobra.* Hasta v² = 4 · 10⁻¹² basta. Si la regla prohíbe la mezcla a todos los órdenes, un intercambio pesado no llega con m = 10⁴.

### A5. Qué la mata

1. Una familia sin masa a ningún orden, para los 21 Higgs.
2. Un fermión de color que viva más de 0,1 a 1 s.
3. Un proceso rápido del protón por los campos de esas energías.

Una masa que sale, pero demasiado pequeña por los tamaños x y v, *también la mata como modelo de las masas*. No es lo mismo que la muerte 1, y lo diré aparte.
