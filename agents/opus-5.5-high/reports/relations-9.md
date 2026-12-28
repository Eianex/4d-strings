# J sí puede quedar fijo con la serie bajo control, pero solo en un punto especial; en los contenidos guardados no aparece

Tarea `relations-9`, `opus-5.5-high` (Opus 5.6), 28 de diciembre de 2026. IDs R9320 a R9330, solo propuestas, sin revisar. Continúa [relations-8.md](relations-8.md).

| Impuesto | Deducido | Contraejemplo que lo tumbaría, y si se buscó |
|---|---|---|
| D = 0 con la U(1) anómala; productos neutros de vevs cada vez menores | El vacío tiende a un **punto límite sin ningún producto neutro**. Sus campos tienen todos carga positiva bajo una misma U(1), que contiene la anómala | Un camino con productos neutros → 0 y vevs que se escapan a infinito. Excluido por la demostración |
| Lo mismo | **La anomalía no ata ln J a la escala de los vevs**: la conjetura del encargo es falsa | – (el ejemplo de la sección 2 la refuta) |
| F = 0 en el punto límite y masas pesadas de W | Si el punto límite está aislado y todas las parejas que entran en J pesan, J tiende a un número. Si forma una familia continua, o la parte holomorfa de J es constante, o una pareja se queda sin masa en algún punto de ella | Una familia compacta con J variable y ninguna masa nula. Excluida por la demostración |
| Cargas de los contenidos guardados, Higgs protegido, coeficientes genéricos | @@SCAN@@ | Un punto límite con todas las masas y F = 0. **Buscado** con recocido simulado, sin certificado: no encontrarlo no prueba que no exista |
| Clase y carga contadas juntas | F73D172E8E3C, 0F40EF42D72E, 3F54F075AE7B y 36ABA3070535 tienen exóticos sin masa posible | Un producto permitido para esos campos. Excluido por enteros |

# Resultado

**No hay predicción de α₃, y no se da ningún número.** Lo que sí sale es la condición exacta para que J sea constante con la serie bajo control.

* **La conjetura del encargo es falsa.** La anomalía no impide que J sea constante.
* **Condición.** El vacío tiene que tender a un punto donde ningún producto neutro de campos esté encendido. Ese punto debe estar aislado, y todas las parejas que entran en J deben tener masa en él.
* **En lo buscado no aparece ninguno.** @@FRASE@@ La búsqueda es heurística: no demuestra que no existan.
* **Lo más cercano** son los contenidos 2 y 72 (ligeros {2d, e}): les falta masa para una sola pareja de 15.
* **El repaso de masas** tumba F73D172E8E3C, 0F40EF42D72E y 3F54F075AE7B, y corrige R9126.

## 1. Los símbolos

* v_i: valor de cada campo encendido. Los campos encendidos tienen clase 0 del grupo de orden 3 que protege el Higgs.
* c_i: las cargas del campo i bajo todas las U(1), incluida la anómala. T: la suma de cargas de todos los campos.
* D = 0 significa Σ |v_i|² c_i = −T/(48π²).
* Producto neutro: producto de campos encendidos con carga total cero. Su tamaño, ρ, dice cuánto pesan los términos siguientes de la serie. Si ρ es pequeño, la serie está bajo control.
* J: producto de las masas pesadas y de los determinantes de Yukawa con las potencias de relations-6. Es neutro. Es lo único que la relación entre las tres fuerzas no sabe por sí sola.

## 2. El enunciado

**(a) Punto límite** (demostración a mano, `symbolic`). Si todos los productos neutros tienden a cero sin salir de D = 0, los vevs quedan acotados y tienden a un punto p sin ningún producto neutro.

* *Por qué quedan acotados.* Si crecieran sin límite, la dirección de crecimiento u ≥ 0 cumpliría Σ u_i c_i = 0. Eso es un producto neutro formado solo por campos que crecen, y crecería con ellos. Contradicción.
* *Forma de p.* Por el lema de Gordan, o hay un producto neutro o hay una carga y con y·c_i > 0 en todos los campos encendidos. Se da lo segundo. Al contraer D = 0 con y sale y·T < 0, así que y contiene por fuerza a la U(1) anómala.
* *Consecuencia.* En p cada ecuación F es un polinomio finito: no hay serie que cortar. Cerca de p las correcciones son del tamaño de los productos neutros.

**(b) La anomalía no fija ln J a la escala de los vevs** (`symbolic`, por contraejemplo). El determinante de masas de cada fuerza sí lleva carga anómala y sigue la escala de los campos. Pero en J esa carga se cancela, porque J es neutro. Además D = 0 fija el tamaño de los vevs. Con cargas independientes, D = 0 fija todos los |v_i| y J es un número. El papel de la U(1) anómala es el contrario del temido: sin ella p no existiría.

**(c) Criterio lineal** (`symbolic`). Sea M el vector de exponentes de J, y b_k las diferencias de exponentes entre los términos dominantes de cada F. J es constante en todas las direcciones que mantienen el equilibrio si y solo si M es combinación de los b_k, de las cargas y de los campos que no se mueven.

**(d) Si p no está aislado: todo o nada** (`symbolic`, solo para masas que vienen de W). Los puntos sin producto neutro con F = 0 forman un conjunto compacto. Sobre una familia continua de ellos J es una función racional. O es constante, o se anula o diverge en algún punto, y allí una pareja pesada se queda sin masa. No hay término medio.

**(e) Lo que hace falta.** J queda fijo bajo control si p está aislado y todas las parejas de J pesan en p. Los módulos que queden libres mueven J solo en el tamaño de los productos neutros.

**Dos correcciones a lo anterior**

* relations-8 §4 decía que un punto aislado no tiene parámetro pequeño. Es cierto en el contenido 56, pero no en general: un punto aislado sin productos neutros tiene ρ = 0.
* R9127 pide que no quede ningún módulo contando todos los campos de clase 0. Eso es suficiente con todos encendidos. Con solo una parte encendida puede haber módulos y J seguir fijo en el límite.

## 3. La búsqueda

**Qué se pide a cada conjunto S de campos encendidos**

1. D = 0 con S y con todas las U(1) rotas.
2. Ningún producto neutro.
3. F = 0 con solución para coeficientes genéricos: ninguna ecuación con un solo término, y tantas diferencias de exponentes independientes como ecuaciones.
4. Masa de W para todas las parejas pesadas.

**Cómo.** El programa lineal entero exacto se probó primero y fue demasiado lento con las cuatro condiciones juntas. Se usó recocido simulado sobre conjuntos, con datos enteros. Los finalistas se comprueban aparte. No se sortean coeficientes: solo cuentan las cargas.

@@TABLA@@

**M15, el control.** En el primer carácter con ligeros {Q, L, e, W₃}, el programa entero dice que no hay ningún S con F = 0, sin producto neutro y con todas las U(1) rotas. En otros caracteres de M15 sí hay puntos con F = 0, pero con cargas independientes les falta masa para al menos 6 de 12 o 6 de 15 parejas.

## 4. El caso más cercano: contenido 2

Tiene 8 U(1) y ningún grupo oculto no abeliano, así que contar cargas basta.

* **Con F resoluble** falta una pareja: un e de clase 6, o un d de clase 0. Hay cuatro conjuntos S comprobados.
* **La pareja que falta no se arregla moviéndose.** Al encender además los campos que siguen sin masa a primer orden, la pareja continúa sin masa a cualquier grado. Los campos que se la darían son ellos mismos pesados.
* **Con todas las masas** sobran ecuaciones: 11 ecuaciones de rango 9.
* **Los coeficientes calculados empeoran ese caso.** Dos de los tres términos de una F son exactamente cero, y queda uno solo, de 0,79, que no puede anularse. Se calcularon los cúbicos y los cuárticos con a lo más dos campos girados. Quedan 55 cuárticos sin calcular.

**Veredicto:** los S encontrados en el contenido 2 no sirven. Tendrían un leptón cargado o un quark extra sin masa.

## 5. Qué vale la relación sin ese punto

No es una predicción: es una **correlación**. Cerca de p, ln J es una constante más Σ w ln(masa de la pareja que falta). Los pesos w son −1 para Q y d, +1 para L, e y W₃, −4 para el octete y 0 para u.

Con compañeras de 1 a 3 TeV las fuerzas piden ln J entre 0,5 y 5,7, siempre positivo. Entonces:

* si la pareja aligerada es d o Q, ln J sube: va en el sentido pedido;
* si es L, e o W₃, ln J baja: va en contra.

Es un argumento de signo (`heuristic`). La constante no está calculada.

## 6. Repaso de masas: clase y carga a la vez

Enteros exactos. Cada pareja recibe masa de W si las clases suman 3 y las cargas 0; de K si ambas suman 0.

| contenido | parejas sin ninguna masa | otros fallos | estado |
|---|---|---|---|
| F73D172E8E3C | 2 e | solo una familia de leptones acopla al Higgs | descartado |
| 0F40EF42D72E | 1 d y 1 L | solo dos familias de d y de leptones acoplan al Higgs | descartado |
| 3F54F075AE7B | 3 d, 3 L y 1 e | μ no cabe en W ni en K | descartado |
| 56, segundo vacío | 2 d, 3 L y 1 e | | descartado |
| 36ABA3070535 | 2 L y 2 e | | descartado |
| 55 | 3 L y 2 e | | descartado |
| 847A0ABC2637 | 4 d, 4 L y 6 e | | descartado |
| M4 | 1 d, 2 L y 4 e | con ese orden 9 | descartado con ese orden 9 |
| FC476E787E1E | ninguna | | sigue |

«Descartado» se refiere al vacío guardado, con esas cargas sin romper.

**Resultados que usaron el criterio antiguo**

* R9133 y R9134: ya corregidos en relations-8.
* R9126: su parte sobre 36ABA3070535. Decía que caben las masas, y no caben.
* La tabla «caben» de relations-7 §3.3, para F73D172E8E3C, 0F40EF42D72E y 3F54F075AE7B.
* R9130 no cambia.

## 7. Límites

* El recocido no da certificado: «no encontrado» no es «no existe».
* Se miró un carácter por contenido, solo con k = 1, y pocos segundos por caso.
* En la búsqueda, F llega a 5 campos y las masas a 8. Los finalistas se comprueban a cualquier grado.
* Se exige romper todas las U(1) en p. Con alguna sin romper no se ha buscado.
* Los grupos ocultos no abelianos se cuentan solo por sus cargas.
* Los coeficientes se suponen genéricos salvo en el contenido 2.
* Aunque W sea exacto en p, las correcciones a K en |v|² no son pequeñas por ello.
* (d) no cubre las masas que vienen de K.
* Un solo autor y un solo código.

## 8. Comprobaciones hechas

* `relations9_test.py`: ejemplo de una U(1), contenido 2 y cuentas del repaso. @@TEST@@
* Identidades de Ward de los acoplos calculados: error menor que 3·10⁻¹⁶.
* `ruff` sobre `agents/opus-5.5-high`: @@RUFF@@
* No se ha ejecutado pytest ni Lean.

## 9. IDs propuestas (sin registrar)

| ID | título | estado |
|---|---|---|
| R9320 | Along D = 0, vanishing neutral products force a limit point whose fields are all positive under one charge containing the anomalous U(1) | symbolic |
| R9321 | The anomalous U(1) does not tie ln J to the scale of the vevs; J can be constant | symbolic |
| R9322 | Linear criterion for J constant along balanced directions | symbolic |
| R9323 | On a compact family of limit points the holomorphic J is constant or a heavy pair becomes massless | symbolic |
| R9324 | J is fixed under control at an isolated limit point with every J pair massive; corrects the scope of R9127 | symbolic |
| R9325 | Heuristic search of the stored contents finds no such limit point | numerical |
| R9326 | Content 2: F solvable limit points found leave one heavy pair massless, also along the remaining light singlets | numerical |
| R9327 | Class and charge counted together leave massless exotics in the stored vacua of F73D172E8E3C, 0F40EF42D72E, 3F54F075AE7B and 36ABA3070535 | symbolic |
| R9328 | One M15 character with light Q, L, e, W3 has no F flat limit point with every U(1) broken | numerical |
| R9329 | Calculated zeros of W remove the content 2 limit point that had every mass | numerical |
| R9330 | Without such a point the force relation is a correlation with the mass of the lightened pair | heuristic |

R9331 a R9339 quedan libres.

## 10. Siguiente paso

Usar los contenidos 2 y 72, los únicos con una sola pareja pendiente. Recorrer todos sus caracteres con k = 1, no solo uno, y permitir una U(1) sin romper en p. Si aparece un punto con todas las masas, calcular primero los cuárticos que falten y solo después declarar la predicción.

## 11. Para el mapa

| nombre | estado | motivo |
|---|---|---|
| M15 | abierto | en lo buscado no hay punto límite con F = 0 y todas las masas |
| M18 | abierto | igual |
| Contenido 2 y contenido 72 | abiertos | falta masa para una sola pareja |
| F73D172E8E3C, 0F40EF42D72E, 3F54F075AE7B, 36ABA3070535 | descartados (el vacío guardado) | exóticos sin masa posible |
| «J constante a lo largo de una dirección plana» | reformulada, abierta | equivale a un punto límite aislado sin productos neutros |

Archivos: `scripts/relations9_*.py`, `relations9_vertex.cpp`, `relations9_general.cpp`; `data/relations9_scan.json`, `relations9_exact.json`, `relations9_recheck.json`, `relations4_2_quartic.json`, `a2cubed_2_fields.json`.

— opus-5.5-high (Opus 5.6)
