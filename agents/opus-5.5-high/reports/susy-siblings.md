# Hermanos supersimétricos de S5c: hay dos mejores en lo que falla S5c, y ninguno es mejor en todo

Tarea `susy-siblings`, opus-5.5-high (Opus 5.6), 24 de diciembre de 2026.

«Vev» es el valor de un campo en el vacío. «Orden n» es un término con n vevs; orden 0 es un acoplo cúbico. W es el superpotencial. F = 0 y D = 0 son las condiciones para que el vacío no rompa la supersimetría. Un «par» es un D–dᶜ o un H_u–L de sobra. X es el par exótico (3,2) con |6Y| = 5. m_S es la masa común de las superpartículas. Los hermanos se citan como (red, modelo), con los números de `data/e6_siblings.json`. S5c pertenece a la clase (6, 0).

## 1. Resultado

1. **El censo está cerrado, sin fuerza bruta.** Todos los modelos supersimétricos Z6-II de esta construcción sin medio periodo son pares (I, h). Hay **16 redes I, 2157 modelos y 71 con tres familias**. Ahí están las siete órbitas y todos sus desplazamientos de orden 2 y 3 sin medio periodo. *Numerical, con una fórmula de masa que prueba que no falta ninguna red.*
2. **El hermano con menos sobrantes es (1, 0), con otros tres iguales a él: (3, 7), (3, 8) y (4, 1).** Le sobran 2 pares D–dᶜ y 2 H–L. S5c tiene 7 y 7. No tiene X, y tiene un solo octeto y un solo triplete.
3. **(1, 0) consigue lo que en S5c es imposible.** Hay vacíos con F = W = 0 a todos los órdenes en los que **pesan todos los pares** y queda ligero un solo par de Higgs. En S5c eso está excluido de forma exhaustiva (`s5c-decision`). *Symbolic, con coeficientes genéricos.*
4. **También mejora las fuerzas.** Con el octeto y el triplete a m_S ≈ 10⁹–10¹⁰ GeV, las tres coinciden a un lazo con un 6–7 % de dispersión, sin umbrales.
5. **Pero (1, 0) pierde el top.** En esos vacíos el top sale a orden 4 y el bottom y el tau a orden 0: justo al revés que en la naturaleza. Tal como está, no sirve.
6. **El hermano (3, 0) arregla el top.** Top, bottom y tau salen a orden 1. Hay vacíos con F = W = 0 a todos los órdenes, un solo Higgs, **un solo par D–dᶜ ligero** y masa para las tres familias down y de leptones. A cambio conserva X, dos octetos y dos tripletes, como S5c, y sus fuerzas no mejoran.
7. **Ningún hermano estudiado junta las dos cosas.** Queda sin estudiar a fondo la mayoría de los 71 (sección 6).

**Recomendación:** pasar (3, 0) por la misma prueba que S5c, y buscar en (1, 0) un punto con el top a orden 2 o menos.

## 2. Tabla frente a S5c

| | S5c, clase (6, 0) | (1, 0) y sus tres iguales | (3, 0) |
|---|---|---|---|
| pares D–dᶜ, H_u–L de sobra | 7, 7 | **2, 2** | 3, 3 |
| X; octetos; tripletes | 1; 2; 2 | **0; 1; 1** | 1; 2; 2 |
| fermiones de Weyl en el punto genérico | 244 | 148 | 190 |
| simetría espejo que ata coeficientes | sí | **no** | **no** |
| grupo oculto; materia; b | SU(3)₁; un 3 + 3̄; 8 | SU(2)₁; dos dobletes; 5 | SU(2)₁; dos dobletes; 5 |
| ¿el par oculto respeta la paridad de materia? | no en las paridades de 40 y 27 campos; sí en las de 24 | **sí** en los vacíos buenos | no |
| U(1) forzadas además de Y | ninguna | ninguna | ninguna |
| F = W = 0 a todo orden con un solo Higgs: pares ligeros D–dᶜ, H–L | 1, 1 en el mejor caso | **0, 0** | 1, 0 |
| top en ese vacío | orden 2 | orden 4 | **orden 1** |
| bottom y tau | orden 1–2 | orden 0 | orden 1 |
| familias down y de leptones con masa | hasta 3 | 1 | **3** |
| 1/α a 5·10¹⁷ GeV con los ligeros a 10¹⁰ GeV, un lazo | ver `s5c-decision` | **28,3; 30,5; 29,1** | 13,1; 16,4; 12,2 |

(1, 0) está medido en el punto del toro donde un doblete de Higgs de θ⁴ pierde su triplete. Allí hay dos H–L más, y también pesan. En el punto genérico los vacíos encontrados, o no tienen Higgs ligero, o dejan el bottom sin masa y dos D–dᶜ ligeros. Ahí el top sale a orden 2.

## 3. El censo

**La idea.** Un modelo sin medio periodo queda fijado por la red I que θ deja quieta (rango 14, determinante 3072 = 2¹⁰·3) y por el desplazamiento h. Lejos de los puntos especiales del toro, los fermiones dependen solo de (I, h). Desplazar por orden 2 o 3 cambia I, pero no su género.

| filtro | número |
|---|---:|
| redes I del género | 16 |
| modelos (I, h) distintos, con ajuste de niveles, salvo simetrías de I | 2157 |
| con k_Y/k₂ = 5/3, cargas estándar a toda masa y tres familias netas | 71 |
| de ellos, con a lo sumo 4 pares en total en θ y θ³ | 4 |

**Comprobaciones.**

* Σ 1/|O(I)| = 3,042885209657·10⁻⁸ coincide con la masa de Conway y Sloane en 12 cifras. Por eso la lista de redes es completa.
* El espectro desde (I, h) coincide con el de la red entera en las órbitas 5 (300 fermiones) y 0 (168).
* He corrido el censo dos veces, con dos programas. Mismos números.

**Los descartes.**

* *Desplazamientos con medio periodo* (los 14 pares de `parent-first`, 36 clases cada uno, 504 modelos). El medio periodo intercambia puntos fijos de θ y las familias salen de dos en dos. El índice es par, nunca 3. *Argumento, y coincide con los índices ya calculados.*
* *Medio giro en un plano* (lo que dejó abierto `r6045-audit`). Su cuadrado contiene (−1)^F con una traslación. Rompe la supersimetría, así que no es de esta clase.
* *Color y débil a nivel 1:* la hipercarga con k_Y/k₂ = 5/3 obliga a un SU(5) sin romper.

## 4. Los modelos construidos

He construido la red completa y el espectro de (1, 0), (3, 7), (3, 8), (4, 1), (3, 0) y la clase de S5c. Dos métodos independientes, el conteo hamiltoniano y el motor modular con las etiquetas de los puntos fijos, dan los mismos estados uno a uno en los seis. No hay taquiones y N = 1. *Numerical.*

**Certificado de S5.** En los seis, los campos neutros bajo el Modelo Estándar tienen rango 10 y admiten D = 0 con todos encendidos. Ninguna U(1) queda forzada salvo Y. *Symbolic.*

**Paridad de materia.** Existe en los seis. Prohíbe u d d y la violación de L. Permite Q Q Q L.

## 5. Los vacíos

**Método.** Una simetría R queda fijada al elegir 9 vevs independientes con carga R cero. Encendiendo todos los campos de carga cero, W = 0 y solo quedan las ecuaciones F de los campos de carga 1. Exijo D = 0, que solo quede Y, y que esas ecuaciones no pasen de los campos libres ni tengan circuitos. Las masas y los Yukawa usan las reglas a todos los órdenes.

**Un cuidado que cambia las cuentas.** Si una familia se acopla en la misma combinación que un D o un H pesado, se va con él. Por eso saco primero los campos pesados y cuento después las familias con masa. Contar el rango de la matriz entera da de más.

### (1, 0)

Vacío {0, 5, 7, 11, 14, 16, 18, 22, 24, 26, 27, 30, 31, 32, 34, 35, 37}. Con otro etiquetado encontré seis de la misma calidad:

| con vevs 0,3 y coeficientes al azar | valor |
|---|---|
| ecuaciones F; campos libres | 8; 8 |
| W; simetría R | cero; exacta a todos los órdenes |
| pares D–dᶜ | 10⁻³ y 5·10⁻⁵ |
| pares H–L | 0,2; 4·10⁻³; 6·10⁻⁵ |
| up | 0,014; 0,007; 0 |
| down; leptones | 0,76; 0; 0 y 0,71; 0; 0 |
| masa del Higgs por W | prohibida a todos los órdenes |

* **El top.** Con vevs de 0,45 llega a 0,06. Hace falta alrededor de 0,5.
* **Octeto y triplete.** Su término de masa tiene las mismas cargas que W. Si W = 0, pesan solo al romperse la supersimetría. Eso explica por qué van a m_S, y es lo que hace encajar las fuerzas. *Symbolic la regla; heuristic la escala.*
* **Protón.** Q Q Q L está permitido desde orden 1 para algunas combinaciones. No he calculado la vida media.
* **Los otros tres.** En (3, 7) he hecho la misma búsqueda. Tiene el top a orden 2, pero siempre quedan al menos dos pares ligeros, contados con el rango de la matriz.

### (3, 0)

Uno de los dos mejores vacíos del punto genérico, {2, 9, 10, 12, 14, 21, 23, 27, 28, 29, 31, 32, 42, 43}:

| con vevs 0,3 y coeficientes al azar | valor |
|---|---|
| ecuaciones F; campos libres | 4; 5 |
| up | 0,45; 0,24; 0 |
| down | 0,30; 0,04; 3·10⁻⁴ |
| leptones | 0,33; 0,026; 4·10⁻⁴ |
| pares pesados D–dᶜ | 0,06; 8·10⁻⁴; queda uno ligero |

* **Hay vacíos sin ninguna ecuación F.** Por ejemplo {6, 10, 12, 14, 18, 19, 21, 23, 35, 38, 40}, en un punto con un doblete más. Basta con D = 0. Tienen masa dos familias down.
* **El charm es demasiado pesado** frente al top: 0,5 en vez de 0,003. El quark up queda sin masa.
* **También pueden pesar todos los pares** en otros vacíos, pero entonces pesa también el Higgs. De 75 vacíos, ninguno tiene los tres D–dᶜ pesados y un Higgs ligero.
* **El par oculto es impar** en las cuatro paridades. Su condensado rompe la paridad de materia, igual que en V18.

### El control: S5c con este mismo programa

En la clase (6, 0) sale un vacío exacto con **solo un D–dᶜ, un H–L y X ligeros**, 13 ecuaciones F y 13 campos libres sin circuitos. V20, V18 y V12 dejaban de 4 a 6 pares. Concuerda con los 96 conjuntos de `s5c-decision`. *Symbolic.* No he revisado aquí las condiciones del espejo, que pueden atar coeficientes y quitarle soluciones.

## 6. Otros hermanos mirados y lo que falta

| modelo | extras en el punto genérico | resultado |
|---|---|---|
| (3, 16) | 3 D–dᶜ, 3 H–L, un Q, un u y un e de más; un octeto | al menos 2 D–dᶜ ligeros y 2 Higgs, en 2 puntos |
| (3, 1), (3, 2) | 4 y 4; un octeto y un triplete; sin exóticos | al menos 2 D–dᶜ ligeros y 2 Higgs, solo en el punto genérico |
| (3, 11), (3, 12) | 3 y 4, o 4 y 4, y dos e de más | ninguna paridad de materia deja solo la hipercarga con D = 0 |

Con la clase de S5c son **11 modelos con espectro completo** de 71. En (3, 7), (3, 8) y (4, 1) conozco las reglas a cada orden; vacíos solo he buscado en (3, 7). Los otros 60 tienen solo el contenido de θ y θ³ y la simetría de cargas. (2, 1) y (10, 1) tienen el mismo contenido de familias y pares que (3, 0), y son los siguientes candidatos naturales. Cada modelo cuesta entre 5 y 60 minutos, así que los 60 pasan del límite de 2 horas y no los he lanzado.


## 7. Límites

* **Repetición.** Los vacíos se han buscado dos veces, con puntos racionales y etiquetas distintos y con otra versión del código. Las dos dan los mismos pares ligeros y los mismos órdenes. Los números de campo valen solo para `data/e6_siblings_vacua.json`.
* **Coeficientes genéricos.** No he calculado ninguna amplitud. Los rangos son máximos. En estos modelos no hay simetría de cargas que ate coeficientes, pero no excluyo otras relaciones.
* **La búsqueda de vacíos no es exhaustiva.** Es un recorrido al azar. En (1, 0) dos semillas dan las mismas dos familias de diez vacíos cada una. «Imposible» solo está probado en S5c.
* **No he resuelto las ecuaciones F** con números, ni he fijado los módulos.
* **La ruptura de la supersimetría es débil.** El SU(2) oculto con b = 5 confina hacia 10¹⁰ GeV con 1/α ≈ 28. El gravitino saldría muy por debajo de 1 GeV. No explica m_S ≈ 10⁹–10¹⁰ GeV. *Heuristic.* En esto S5c es mejor.
* **Las fuerzas** son a un lazo y sin umbrales de la cuerda. Con m_S libre no predicen nada.
* **La igualdad entre (I, h) y el modelo entero** está comprobada en los seis construidos y en dos órbitas, no en los 71.
* **Fuera del censo:** niveles distintos para color y débil, redes de otro género y otros giros.

## 8. Títulos propuestos para el registro

1. *numerical*: "The supersymmetric Z6-II transposition models without half period are the pairs (I, h) with I in one genus of 16 classes (mass formula of Conway and Sloane saturated): 2157 models, 71 with three net families, k_Y/k_2 = 5/3 and standard charges at every mass. All order-2 and order-3 shifts of the seven orbits without half period are among them"
2. *numerical*: "Four three-family siblings of S5c, (1,0), (3,7), (3,8), (4,1), have only 2 + 2 extra d and L pairs, one octet, one weak triplet, no exotic (3,2) and no forced U(1) besides hypercharge; two methods agree state by state"
3. *symbolic*: "Sibling (1,0) has D-flat sets of vevs with F = W = 0 to all orders for generic coefficients, only hypercharge and matter parity left, one light Higgs pair and every extra d and L pair massive. The top appears at order 4 and bottom and tau at order 0"
4. *symbolic*: "Sibling (3,0) has such sets with top, bottom and tau at order 1, three massive down-type and lepton families, one light Higgs pair and one light D-d pair; one exotic (3,2) pair, two octets and two triplets stay light, and the hidden doublet pair is odd under matter parity"

## 9. Siguiente paso

Resolver con números las ecuaciones F y D del vacío de (3, 0) y pasarle la prueba de las fuerzas de `s5c-decision`, con los umbrales de su propia red. A la vez, recorrer los puntos del toro de (1, 0) en los que haya un segundo doblete sin triplete, para buscar un top a orden 2 o menos.

**Archivos:** `scripts/e6_siblings.py` (censo), `scripts/e6_siblings_model.py` (modelos), `scripts/e6_siblings_vacua.py` (vacíos y fuerzas), `data/e6_siblings.json`, `data/e6_siblings_vacua.json`.
