# Giros izquierdos de orden 6 en la familia de 551D: ¿algo selecciona D = 4?

Tarea `d4-left-order6`, `opus-5.5-high` (Fable 5.2), 26 de diciembre de 2026. IDs propuestos R7910 a R7916 (solo propuestas). Sin PR.
Los criterios se subieron antes de calcular (commit c342f6d1) y están al final sin cambios. Las desviaciones están en la sección 7.
Todo es aritmética exacta de redes (enteros y fracciones) sobre redes sin desplazar. No se construye ningún espectro: ningún
candidato pasó las preguntas 1 y 2. Un código, un autor, nadie lo ha revisado.

## 0. Resultado

1. **Ninguna condición de consistencia de la lista selecciona D = 4 en esta familia.** La forma 1²2²3²6² (6A) existe como
   polinomio característico de un automorfismo de orden 6 en **todas** las redes de D = 10, 8, 6 y 4 (15 tipos de red de 15),
   con código explícito en cada una, y en D = 2 en las 6 redes de 9 donde se buscó. Las energías del vacío girado y la
   igualdad de niveles del lado izquierdo dependen solo de la forma sobre las 24 direcciones, que es la misma en toda D.
   *Comprobado con código, exacto.* Veredicto: **D = 4 no se deriva; se elige.**
2. **Las dos lecturas de «la parte fija es el espacio-tiempo» dan números distintos y las dos son aritmética, no física.** 6A
   tiene 8 autovalores +1 y 2 ciclos de longitud 1. «Parte fija = D − 2» da D = 10, y existe: en E₈² hay dos clases de W(E₈)² con
   ese polinomio y sin ningún vector fijo. «Ciclos de longitud 1 = D − 2» da D = 4 por definición (es la hipótesis A2 de R126).
   Para otras formas de ciclos la segunda lectura se cumple también en D = 10, 8 y 6 (tabla de la sección 2).
3. **Lo nuevo y lo más cercano a la intuición original: en D = 4 la forma 6A existe como permutación literal de los 12 planos.**
   En la red A₂¹¹ (once planos A₂ pegados por un código ternario de dimensión 4) hay códigos invariantes bajo la permutación de
   bloques con un ciclo de 2, uno de 3 y uno de 6. Con el plano del espacio-tiempo, que queda quieto, los doce planos se reparten en
   ciclos de longitudes 1, 2, 3 y 6: los divisores de 6, que suman 12 = 24/2. Red fija de rango 6 y determinante 3888 = 2⁴·3⁵,
   sin raíces; red coinvariante de rango 16 **sin raíces** (como la de 6A en la red de Leech, R185); grupo que queda:
   SU(3) a niveles 2, 3 y 6, uno por ciclo. Si se exige que g sea una permutación genuina de planos, la familia solo la admite en
   D = 4 (A₂¹¹) y en D = 2 (A₂¹², con un plano interno fijo más; comprobado: red fija de rango 8 y determinante 1296). Elegir
   D = 4 frente a D = 2 es exigir que ningún plano interno quede fijo: otra vez A2. *Comprobado con código; la exigencia de
   permutación genuina es una elección (A3 de R130).*
4. **La estructura de cargas de 551d-origin no sobrevive a 6A en ningún modelo construido** (5636 modelos en 15 tipos de red;
   0 con par de color, par débil y palabra de pegado). Motivo, a mano: 6A tiene exactamente cuatro autovalores −1 y dos pares de
   planos intercambiados los gastan todos; el resto solo deja dos direcciones fijas, y con ellas ninguna palabra de pegado de
   peso múltiplo de 3 alcanza F² = 4 (sección 4). En la permutación literal del punto 3 solo hay **un** par intercambiado: color y
   débil no pueden ser dos pares.
5. **Lo que sí depende de D, y es una cota, no una selección:** con el polinomio de 6A la red fija tiene rango 10 − D. Un marco
   con color, débil e hipercarga 5/3 a un mismo nivel (cualquier mecanismo, sin pegado) aparece solo en D = 4 entre D = 10, 8, 6, 4:
   en 0 de 693 modelos de D ≥ 6 y en 215 de 4943 de D = 4, todos de clase de pegado cero (plegado), a niveles 2, 3 o 6. Es D ≤ 4,
   no D = 4: en D = 2 el rango es mayor. Y esta lectura usa la red fija ingenua, que no es invariante (punto 6).
6. **Advertencia que ya estaba en los criterios y se confirma (R173):** todas las redes tienen raíces, y un elemento del grupo de
   Weyl equivale a un desplazamiento. De los 5636 modelos con polinomio 6A solo 10 tienen la red coinvariante sin raíces (los 4 de
   la permutación literal, 4 más en A₂¹¹ y 2 en E₆³A₂²). En los demás el polinomio 6A es una de varias presentaciones de la misma
   clase de permutación de bloques, y «tiene la forma 6A» no es una propiedad de la teoría.

Veredicto de candidatos: ninguno nuevo pasa. 551D40AD725A no cambia (abierto). La permutación literal 2·3·6 sobre A₂¹¹ queda
**en reserva**: es la única realización de la regla de cuatro como estructura discreta en esta familia, pero no lleva las cargas
de 551D y no se ha construido como modelo.

## 1. Qué se calcula

**Familia.** La de `origin_551d.py family`: m planos derechos A₂ compactos, D = 10 − 2m, red izquierda L par de rango 26 − D,
bloques A₂, E₆, E₈ pegados por un código ternario sin raíces nuevas, L*/L = Z₃^m con la forma de A₂^m. Los 24 tipos de red con
código son los de `data/origin_551d_family.json`.

**El grupo.** Como las raíces de L son las de los bloques, Aut(L) = W ⋊ H. Un elemento g se describe por ciclos de bloques: un
ciclo de c bloques iguales, cuya potencia c-ésima sobre un bloque es u = ±(elemento de W del bloque). Su polinomio sobre el ciclo
es χ_u(x^c). El orden 6 obliga a c · orden(u) | 6.

**Clases de los bloques** (`d4_left_order6.py classes`). W(A₂): 3 clases. W(E₆): las 51840 matrices, 25 clases, 25 polinomios.
W(E₈): muestreo (productos de reflexiones en dos conjuntos de raíces ortogonales, y palabras al azar) hasta separar 112 clases
con un invariante de clase (polinomio e histogramas de r·uʲr sobre las raíces); 106 polinomios distintos. 112 es el número de
clases de W(E₈): dato estándar que **no** he abierto en esta sesión; aquí solo sirve de tope para saber que la muestra está
completa. De orden divisor de 6: 3, 15 y 42 clases. *Numerical.*

**Paso A, sin código** (exhaustivo). Todas las maneras de repartir los bloques de un tipo de red en ciclos de longitud 1, 2, 3, 6
con una clase en cada ciclo. Da todas las formas posibles y qué permutaciones con signos (clases de H) las realizan.

**Paso B, con código.** Para cada permutación con signos se buscan los códigos invariantes como sumas de submódulos cíclicos
(autoortogonales, sin palabras de norma 2, con el cociente de A₂^m). La búsqueda es exhaustiva si termina; si se corta se dice
(«con tope»), y entonces no encontrar no demuestra que no haya.

**Lectura de cada modelo (red, código, g).** Red fija I = L^g y red coinvariante (rango, determinante, raíces); proyecciones de
las raíces sobre I y sus niveles (norma 2/k); marcos (a, b, w, F) con color y débil al mismo nivel k y F² = 2k (R2180: entonces
k_Y/k₂ = 5/3), dentro o fuera de SU(5), con la palabra de pegado de F y el origen de a, b, w.

## 2. Clasificación de los giros de orden 6 (R7910)

`d4_left_order6.py shapes` (datos `data/d4_left_order6_shapes.json`). «Formas A»: sin exigir código. «Formas B»: con algún código
encontrado. (F): g no fija ningún vector de L. (M): m₁ = D − 2 sobre las 24.

| D | red | tipos de H (con código / sin buscar o con tope) | formas A | formas B | de ciclos (B) | (F) | (M) | (M) y de ciclos | 6A (A / B) | con igualdad de niveles izquierda (B) |
|---|---|---|---|---|---|---|---|---|---|---|
| 10 | E₈² | 2 (2 / 0) | 212 | 212 | 89 | 21 | 12 | 5 | sí / sí | 9 |
| 8 | E₆³ | 8 (6 / 0) | 339 | 279 | 101 | 30 | 17 | 8 | sí / sí | 9 |
| 8 | E₈²A₂ | 4 (4 / 0) | 345 | 345 | 102 | 49 | 17 | 8 | sí / sí | 14 |
| 6 | A₂¹⁰ | 124 (2 / 68) | 475 | 61 | 43 | 2 | 8 | 6 | sí / sí | 4 |
| 6 | E₆²A₂⁴ | 52 (11 / 0) | 475 | 405 | 104 | 50 | 21 | 9 | sí / sí | 17 |
| 6 | E₆³A₂ | 16 (12 / 0) | 469 | 429 | 104 | 54 | 21 | 9 | sí / sí | 17 |
| 6 | E₈E₆² | 4 (4 / 0) | 461 | 461 | 104 | 59 | 21 | 9 | sí / sí | 19 |
| 6 | E₈²A₂² | 8 (8 / 0) | 471 | 471 | 104 | 62 | 21 | 9 | sí / sí | 19 |
| 4 | A₂¹¹ | 164 (11 / 103) | 616 | 187 | 68 | 6 | 14 | 8 | sí / sí | 8 |
| 4 | E₆A₂⁸ | 130 (11 / 37) | 616 | 420 | 104 | 29 | 20 | 9 | sí / sí | 17 |
| 4 | E₆²A₂⁵ | 80 (26 / 0) | 616 | 558 | 104 | 64 | 25 | 9 | sí / sí | 20 |
| 4 | E₆³A₂² | 32 (28 / 0) | 616 | 602 | 104 | 72 | 25 | 9 | sí / sí | 23 |
| 4 | E₈E₆A₂⁴ | 26 (8 / 0) | 616 | 586 | 104 | 66 | 25 | 9 | sí / sí | 21 |
| 4 | E₈E₆²A₂ | 8 (8 / 0) | 612 | 612 | 104 | 74 | 25 | 9 | sí / sí | 23 |
| 4 | E₈²A₂³ | 16 (16 / 0) | 616 | 616 | 104 | 76 | 25 | 9 | sí / sí | 23 |
| 2 | A₂¹² | 218 (1 / 215) | 782 | 12 | 6 | 0 | 4 | 4 | sí / sí | 2 |
| 2 | E₆A₂⁹ | 184 (0 / 184) | 782 | 0 | 0 | 0 | 0 | 0 | sí / no | 0 |
| 2 | E₆²A₂⁶ | 128 (0 / 128) | 782 | 0 | 0 | 0 | 0 | 0 | sí / no | 0 |
| 2 | E₆³A₂³ | 64 (56 / 0) | 782 | 772 | 104 | 86 | 29 | 13 | sí / sí | 32 |
| 2 | E₆⁴ | 13 (13 / 0) | 758 | 758 | 104 | 81 | 29 | 13 | sí / sí | 32 |
| 2 | E₈A₂⁸ | 65 (0 / 65) | 782 | 0 | 0 | 0 | 0 | 0 | sí / no | 0 |
| 2 | E₈E₆A₂⁵ | 40 (16 / 0) | 782 | 768 | 104 | 84 | 29 | 13 | sí / sí | 32 |
| 2 | E₈E₆²A₂² | 16 (16 / 0) | 782 | 782 | 104 | 89 | 29 | 13 | sí / sí | 32 |
| 2 | E₈²A₂⁴ | 26 (26 / 0) | 782 | 782 | 104 | 89 | 29 | 13 | sí / sí | 32 |

Lecturas:

* **La familia está llena de giros de orden 6**: cientos de formas por red, casi todas generalizadas (algún m_d negativo). Las de
  ciclos son pocas, y 6A está entre ellas en todas las redes donde la búsqueda de códigos fue completa.
* **(F) se cumple en todas las D** (columna «(F)»): hay giros de orden 6 sin vector fijo en D = 10, 8, 6, 4. No selecciona.
* **(M) con forma de ciclos se cumple en todas las D** con otras formas: por ejemplo 1⁸2²3²6 en D = 10, 1⁶6³ en D = 8,
  1⁴2¹3²6² en D = 6. Solo «(M) y además 6A» da D = 4, y eso es la igualdad 2 = D − 2.
* Las redes con códigos largos (A₂¹⁰, A₂¹¹, E₆A₂⁸) solo tienen buscadas las permutaciones que hacían falta para 6A, y A₂¹² una
  sola; sus «formas B» son cotas inferiores. E₆A₂⁹, E₆²A₂⁶ y E₈A₂⁸ no se buscaron: de ahí sus ceros.

*Estado: numerical. Paso A exhaustivo; paso B exhaustivo donde la columna «sin buscar o con tope» es 0.*

## 3. La forma 1²2²3²6² red a red (R7911, R7912)

`d4_left_order6.py sixa` y `compact` (datos `data/d4_left_order6_sixa.json`). «Repartos»: maneras de obtener el polinomio 6A sin
mirar el código. «Tipos»: permutaciones con signos que esos repartos necesitan; entre paréntesis las que tienen código y las que
quedaron sin encontrar con la búsqueda cortada. «Modelos»: (código, reparto) construidos, hasta 4 códigos por tipo.

| D | red | repartos | tipos (con código / cortadas) | modelos | rango de I | g = permutación pura | coinvariante sin raíces |
|---|---|---|---|---|---|---|---|
| 10 | E₈² | 2 | 1 (1 / 0) | 2 | 0 | 0 | 0 |
| 8 | E₆³ | 19 | 4 (2 / 0) | 20 | 2 | 0 | 0 |
| 8 | E₈²A₂ | 20 | 2 (2 / 0) | 20 | 2 | 0 | 0 |
| 6 | A₂¹⁰ | 133 | 72 (2 / 16) | 8 | 4 | 0 | 0 |
| 6 | E₆²A₂⁴ | 626 | 44 (9 / 0) | 192 | 4 | 0 | 0 |
| 6 | E₆³A₂ | 200 | 13 (9 / 0) | 200 | 4 | 0 | 0 |
| 6 | E₈E₆² | 127 | 4 (4 / 0) | 127 | 4 | 0 | 0 |
| 6 | E₈²A₂² | 124 | 5 (5 / 0) | 124 | 4 | 0 | 0 |
| 4 | A₂¹¹ | 208 | 98 (11 / 37) | 60 | 6 | 4 | 8 |
| 4 | E₆A₂⁸ | 925 | 104 (11 / 11) | 248 | 6 | 0 | 0 |
| 4 | E₆²A₂⁵ | 1436 | 63 (15 / 0) | 964 | 6 | 0 | 0 |
| 4 | E₆³A₂² | 719 | 29 (25 / 0) | 1480 | 6 | 0 | 2 |
| 4 | E₈E₆A₂⁴ | 1510 | 26 (8 / 0) | 1112 | 6 | 0 | 0 |
| 4 | E₈E₆²A₂ | 701 | 8 (8 / 0) | 701 | 6 | 0 | 0 |
| 4 | E₈²A₂³ | 378 | 10 (10 / 0) | 378 | 6 | 0 | 0 |

Total: 5636 modelos. En D = 2 no se construyeron modelos red a red. Se sabe que 6A existe con código en E₆³A₂³, E₆⁴, E₈E₆A₂⁵,
E₈E₆²A₂² y E₈²A₂⁴ (tabla de la sección 2) y en A₂¹² (la permutación pura, abajo); E₆A₂⁹, E₆²A₂⁶ y E₈A₂⁸ quedaron sin buscar.

**D = 10.** E₈² con (u₁, u₂) en W(E₈)²: dos repartos, por ejemplo u₁ con polinomio Φ₃⁴ y u₂ = −(elemento de polinomio
(x − 1)⁴Φ₃²). Ningún vector fijo: I = 0, coinvariante = E₈² entero con sus 480 raíces. Es un automorfismo interno: equivale a un
desplazamiento y no rompe el rango. Ejemplo limpio de por qué el polinomio no es un invariante.

**D = 8.** E₆³ con la palabra (1, 1, 1): polinomio 6A con los tres bloques fijos y elementos de W(E₆) (o de −W(E₆) en los tres).
I de rango 2 con determinante 3, 4 o 12. Ningún reparto intercambia bloques: con E₆ el intercambio daría seis autovalores −1 o un
reparto que no cuadra (sección 4).

**D = 4, la permutación pura** (R7912). Red A₂¹¹, permutación de bloques (1 2)(3 4 5)(6 7 8 9 10 11), g sin parte de Weyl. Dos
de los códigos encontrados (generadores, una coordenada por bloque):

    (0,0,0,0,0,1,2,1,2,1,2)  (0,0,0,1,2,0,1,2,0,1,2)  (0,0,1,0,2,0,1,1,2,2,0)  (1,2,0,0,0,0,1,1,0,2,2)
    (0,0,0,0,0,1,2,1,2,1,2)  (0,0,0,1,2,0,1,2,0,1,2)  (0,0,1,0,2,0,1,1,2,2,0)  (1,1,0,0,1,0,2,1,2,0,0)

| | D = 4, A₂¹¹, ciclos 2·3·6 | D = 2, A₂¹², ciclos 1·2·3·6 | Leech con 6A (R185, no rehecho) |
|---|---|---|---|
| rango de la red fija | 6 | 8 | 8 |
| determinante de la red fija | 3888 = 2⁴·3⁵ | 1296 = 2⁴·3⁴ | 1296 |
| raíces en la red fija | 0 | 6 (el A₂ fijo) | 0 |
| red coinvariante | rango 16, det 1296 u 11664, sin raíces | rango 16, det 11664, sin raíces | rango 16, sin raíces |
| raíces proyectadas | 6 de nivel 2, 6 de nivel 3, 6 de nivel 6 | las mismas y 6 de nivel 1 | ninguna |
| álgebra que queda en I | SU(3)₂ × SU(3)₃ × SU(3)₆ | y además SU(3)₁ | U(1)⁸ |

* Con el plano del espacio-tiempo como ciclo de longitud 1, los 12 planos de D = 4 tienen ciclos 1, 2, 3, 6: la forma 6A como
  permutación de las 24 direcciones, no solo como polinomio. Los niveles 2, 3, 6 son las longitudes de los ciclos (los mismos
  números que R5008 lee como niveles de la forma 6A).
* Coincide con Leech en lo que la regla necesita (coinvariante de rango 16 sin raíces; en D = 2 también el rango 8 y el
  determinante 1296 de la red fija). No he comprobado que las redes sean isométricas a las de R185, y no lo afirmo.
* **Por qué solo D = 4 y D = 2.** Si g es una permutación pura de bloques, cada ciclo de longitud c de bloques de rango r da
  (x^c − 1)^r. Para 6A hace falta rango total 2 en los ciclos de longitud 2, 3 y 6: un solo ciclo de cada longitud y de bloques
  A₂ (rango 22). Lo que quede fijo tiene rango 4 − D: nada en D = 4, un A₂ en D = 2, imposible en D ≥ 6. La red queda fijada: A₂¹¹
  o A₂¹². Es la cota D − 2 ≤ m₁ de R287 realizada dentro de la familia. *Symbolic (a mano) y numerical (existencia del código).*
* Otras cinco permutaciones sin signos de A₂¹¹ tienen código y dan el polinomio 6A con una parte de Weyl añadida (ciclos
  2·3·3·3, 1·1·3·6, 1·1·3·3·3, 1⁵·2·2·2 y 1³·2·2·2·2); todas con raíces en la coinvariante. Los otros modelos con coinvariante
  sin raíces son 4 en A₂¹¹ (ciclos 3·6 y dos bloques fijos con signo −) y 2 en E₆³A₂² (los tres E₆ en un ciclo de 3 con signo −).

## 4. ¿Sobrevive la estructura de cargas? (R7913)

**Resultado: no, en ninguno de los 5636 modelos.** La prueba fijada (par de color, par débil distinto, F con palabra de pegado,
F² = 4, fuera de SU(5)) da 0. La versión general (mismo nivel k, F² = 2k) da:

| D | modelos | con marco a nivel 1 (dentro de SU(5)) | fuera de SU(5), nivel 2 | nivel 3 | nivel 6 | con palabra de pegado |
|---|---|---|---|---|---|---|
| 10, 8, 6 | 693 | 0 | 0 | 0 | 0 | 0 |
| 4 | 4943 | 237 | 11 | 165 | 39 | 0 |

(Un modelo puede contar en más de una columna.) Los marcos de D = 4 son todos de clase cero: F es suma de raíces. Es el mecanismo
de plegado del control A de 551d-origin (R7693), no el de intercambio y pegado. Aparecen en redes con E₆ o E₈, nunca en A₂¹¹.

**Por qué, a mano** (*symbolic*, comprobado contra la tabla). Autovalores de 6A sobre las 24: +1 ocho veces, −1 cuatro, cada
raíz cúbica cuatro, cada raíz sexta primitiva dos.

1. Un par de bloques A₂ intercambiados que conserve su SU(3) diagonal de nivel 2 necesita u = 1 (si u es la rotación de orden 3,
   g² rompe cada SU(3) a U(1)²). Entonces el par da (x² − 1)²: dos autovalores +1 y dos −1.
2. Dos pares (color y débil) gastan los cuatro −1 que tiene 6A. El resto de L, de rango 18 − D, no puede tener ningún −1 y tiene
   6 − D autovalores +1.
3. D ≥ 8: imposible (no caben). D = 6: la red fija es solo la diagonal de los dos pares, F = (x, x; z, z) con x² + z² = 2 y x, z
   pesos de A₂ (normas 0, 2/3, 2, …): solo (2, 0) o (0, 2), y entonces w·F = 0 o a·F = 0. No hay F.
4. D = 4: quedan dos direcciones fijas fuera de los pares: un bloque A₂ fijo o la diagonal de un ciclo de 3. La palabra de F
   tendría peso 2 + 2 + 1 = 5 o 2 + 2 + 3 = 7 (en unidades de 2/3 de norma), y la red solo admite pesos múltiplos de 3. Con un E₆
   fijo como espectador (la forma más frecuente en la clase, 170 de 400 modelos) haría falta un u de W(E₆) con polinomio
   (x − 1)²Φ₃² que fije un peso mínimo; su espacio fijo es uno de los tres planos A₂ de E₆ y ningún peso mínimo vive en un solo
   plano (R7692). No hay F.
5. Con color y débil en el **mismo** par de E₆ (R5033 (b) literal) y u = 1 el par da seis −1: demasiados.

Lo que el argumento no cubre, y el cálculo tampoco del todo: pares E₆ con u ≠ 1 que conserven SU(3) × SU(2) (existen repartos con
dos ciclos de longitud 2 en redes con E₆; ninguno dio marco con pegado en los códigos mirados), y marcos en un toro de Cartan
distinto de I cuando la coinvariante tiene raíces (límite de la sección 7).

**Lectura.** La estructura de 551D pide dos intercambios, y 6A solo tiene sitio para ellos si casi todo lo demás gira sin dejar
nada fijo. La regla de cuatro (6A) y las cargas de 551D compiten por los mismos cuatro autovalores −1. En esta familia son, hoy,
dos hechos separados y además incompatibles en su forma literal.

## 5. Igualdad de niveles, energía del vacío y taquiones (R7914)

`d4_left_order6.py match` (datos `data/d4_left_order6_match.json`).

* **Energía del vacío izquierdo girado.** E_L(gʲ) = −1 + (1/4) Σ θ(1 − θ) sobre los 24 autovalores. Depende de la forma sobre las
  24, que incluye las D − 2 direcciones del espacio-tiempo como autovalores +1. Para 6A: −1/6, −1/3, −1/2 en los sectores de g,
  g², g³, **en toda D**. Es P1 de R096 y R125; no ve D.
* **Igualdad de niveles, lado izquierdo.** El vacío de Ramond derecho tiene energía 0 para cualquier rotación, así que la condición
  es n_j E_L(gʲ) entero (n_j el orden de gʲ), sin que entre el giro derecho ni D. 6A la cumple (−1, −1, −1).
* **Recuento.** De las formas de orden 6 con código cumplen la condición izquierda entre 2 y 32 por red (última columna de la
  tabla de la sección 2). De las de ciclos, solo dos: 6A y 1⁵2⁵3¹6¹, las mismas dos de orden 6 que R125 encontró entre las
  permutaciones. Con vacío −1/6 además: 6A y seis formas generalizadas (1⁻¹2⁸3³, 1¹2⁷3⁻³6³, 1⁴2¹3⁻⁴6⁵, 1⁵2⁻⁴3¹6⁴, 1⁷2⁻⁵3⁻⁵6⁷,
  1¹²2⁻¹²3⁻¹²6¹²); es compatible con el censo de R251, que no he comparado forma a forma. Ninguna de estas listas cambia con D
  salvo por qué formas caben en la red.
* **Lado derecho.** Hacen falta rotaciones (k₁, …, k_m)/6 de los m planos con suma de k par (o cualquiera, acompañada de
  (−1)^F). Las hay para todo m, incluida la trivial: un giro solo izquierdo es admisible en toda D. Lo que distingue D = 4 en el
  lado derecho es exigir que giren los tres planos y quede N = 1, y eso ya está registrado como elección (R398, y la sección 5
  de 551d-origin).
* **Taquiones.** Con un giro derecho que conserve supersimetría (o trivial) el sector girado no tiene taquión aunque E_L < 0,
  porque el lado derecho empieza en 0. Los hay en D = 10 (trivial), 8 (trivial), 6, 4 y 2. No selecciona. Sin supersimetría la
  cuestión depende del desplazamiento y no de D (R361, R398, no rehecho).
* **Con desplazamiento** las condiciones se aflojan (δ²/2 se suma a E_L): no puede seleccionar lo que sin desplazamiento ya no
  selecciona. No se ha tabulado.

*Estado: symbolic para las fórmulas (a mano, comprobadas por el programa); numerical para el recuento.*

## 6. Derivado, elegido, excluido

| afirmación | estado | por qué |
|---|---|---|
| «la forma 6A existe sobre las 24 direcciones» selecciona D = 4 | **excluido** | existe en D = 10, 8, 6, 4 (15 de 15 redes) y en D = 2 (6 de 9; 3 sin buscar) |
| «la parte fija tiene dimensión D − 2» (F) selecciona D = 4 | **excluido** | hay giros de orden 6 sin vector fijo en toda D; con 6A da D = 10, y existe |
| «los ciclos de longitud 1 son el espacio-tiempo» (M) da D = 4 | **elegido** | con 6A es la identidad 2 = D − 2 (A2, R126, R214); con otras formas de ciclos se cumple en D = 10, 8, 6 |
| «g es una permutación genuina de los 12 planos» (P) da D ≤ 4 y la red A₂¹¹ o A₂¹² | **derivado** dentro de la familia, de una hipótesis **elegida** | cuenta de rangos, sección 3; (P) es A3 de R130 |
| (P) y «ningún plano interno fijo» dan D = 4 | **elegido** | es A2 otra vez; D = 2 existe |
| la igualdad de niveles izquierda selecciona D | **excluido** | depende solo de la forma sobre las 24 |
| la energía del vacío girado (−1/6) selecciona D | **excluido** | ídem |
| la ausencia de taquión selecciona D | **excluido** | giros derechos supersimétricos o triviales en toda D |
| la estructura de cargas de 551D sobrevive a 6A | **excluido** en lo construido | 0 de 5636; argumento de los cuatro autovalores −1 |
| un marco 5/3 a nivel común, por plegado, bajo 6A | existe solo para D ≤ 4 entre lo mirado | cota por el rango 10 − D de la red fija; no distingue 4 de 2; lectura no invariante |
| el polinomio de g es una propiedad de la teoría | **excluido** salvo 10 modelos | raíces en la coinvariante: R173 |

**Hipótesis del negativo.** Familia: redes con raíces de rango completo y bloques A₂, E₆, E₈, código ternario, parte derecha A₂^m.
Giros: automorfismos de la red sin desplazar, de orden 6. Condiciones probadas: las del criterio. No se ha probado ninguna
condición de dos lazos, ni de acoplamientos, ni el lado derecho más allá de rotaciones de los planos.

**Comparación con el registro.** R126 y R187 ya decían que A2 es una elección, y R214 que ningún observable de CHL ata el 2 a
D − 2; R173, que el polinomio no es invariante con raíces; R254 y R398, que con padre sin raíces la consistencia no fija D.
Esta tarea añade: (i) lo mismo vale en la familia que da nuestro mejor contenido, con existencia explícita red a red; (ii) la
forma 6A sí se realiza ahí como permutación literal de planos, solo en A₂¹¹ y A₂¹², con coinvariante sin raíces; (iii) esa
realización y las cargas de 551D se excluyen entre sí por una cuenta de autovalores. No contradice ningún registro.

## 7. Límites y desviaciones del criterio

* **Desviación 1 (fórmula).** El criterio escribía el vacío NS derecho como −1/2 + (1/2) Σ v(1 − v). Está mal: eso son solo los
  bosones. Con los fermiones es −1/2 + (1/2) Σ v para 0 ≤ v ≤ 1/2, y la condición limpia sale del sector de Ramond (energía 0).
  Corregido antes de escribir resultados; la sección 5 usa la forma correcta. El criterio queda abajo como se subió.
* **Desviación 2 (D = 2).** El criterio pedía todas las D. En D = 2 no se construyeron los modelos 6A ni se leyeron sus cargas,
  salvo la permutación pura sobre A₂¹²; solo consta la existencia en 6 redes. El paso A (sin código) sí cubre D = 2.
* **Desviación 3 (clasificación).** El paso B de la sección 2 no se hizo en las redes con más de 7 bloques pegados salvo para las
  permutaciones que 6A necesitaba. Ahí «formas B» es una cota inferior.
* **Desviación 4.** Un primer programa buscaba 6A con las multiplicidades en orden equivocado y dio cero en todas las redes; se
  vio al contrastar con la cuenta a mano y se corrigió antes de leer nada. Otro error (orden de los bloques entre el buscador de
  códigos y el constructor) lo detuvo una comprobación interna («g no conserva la red»).
* Búsquedas «con tope»: 16 tipos en A₂¹⁰, 37 en A₂¹¹ y 11 en E₆A₂⁸ quedaron sin código encontrado y sin prueba de que no exista.
  Como mucho 4 códigos por tipo: las propiedades de los modelos son de esos códigos, no de todos.
* Marcos solo en la red fija I. Si la coinvariante tiene raíces, el álgebra invariante tiene generadores de Cartan que I no ve;
  un marco podría vivir ahí. Para la permutación pura (coinvariante sin raíces) la lectura es completa.
* 112 clases de W(E₈): no abierto. Si el número fuera mayor faltarían clases; el recuento de 25 para W(E₆) es por enumeración.
* Red sin desplazar; ningún modelo construido; el lado derecho solo entra por rotaciones de planos.
* Un código, un autor, nadie lo ha revisado.

## 8. Registro propuesto (solo propuestas)

* **R7910** (numerical): *In the glued A2/E6/E8 family (D = 10, 8, 6, 4, 2) the automorphisms of order 6 realise hundreds of
  generalised frame shapes on each lattice; order-6 elements without fixed vectors exist in every D and cycle shapes with
  m1 = D - 2 exist in D = 10, 8, 6 and 4.*
* **R7911** (numerical): *The characteristic polynomial of 1^2 2^2 3^2 6^2 on the 24 left directions is realised with an explicit
  invariant glue code on all 15 lattice types of D = 10, 8, 6 and 4 (5636 models); its fixed lattice in L has rank 10 - D, so
  'fixed part = D - 2' gives D = 10 (two classes of W(E8)^2 on E8^2).*
* **R7912** (numerical): *As a pure permutation of A2 blocks the shape 1^2 2^2 3^2 6^2 exists only on A2^11 (D = 4, cycles 2, 3,
  6, fixed lattice of rank 6 and determinant 3888) and A2^12 (D = 2, cycles 1, 2, 3, 6, rank 8 and determinant 1296); the
  coinvariant lattice has rank 16 and no roots, and the surviving algebra is SU(3) at levels 2, 3 and 6.*
* **R7913** (numerical + symbolic): *The charge structure of 551D40AD725A (two exchanged pairs and a glue word) survives the 6A
  polynomial in none of the 5636 models: two exchanged A2 pairs use the four eigenvalues -1 of 6A and the two fixed directions
  left admit no glue word with F^2 = 4.*
* **R7914** (symbolic): *The left level-matching conditions and twisted vacuum energies of an order-6 left twist depend only on
  its shape on the 24 directions (6A: -1/6, -1/3, -1/2 in every D) and the right side has admissible rotations for every number
  of planes: no listed consistency condition selects D = 4 in this family.*
* **R7915** (numerical): *Under the 6A polynomial a frame with colour and weak at a common level and k_Y/k_2 = 5/3 exists in the
  naive fixed lattice only for D = 4 among D = 10, 8, 6, 4 (215 of 4943 models, levels 2, 3, 6, all of zero glue class), a bound
  D <= 4 from the rank 10 - D and not a selection.*
* **R7916** (heuristic): *Verdict table: D = 4 is chosen (m1 = D - 2, or a genuine plane permutation with no fixed internal
  plane), not derived; the 6A polynomial is not an invariant of the theory except in the 10 models with rootless coinvariant
  lattice.*

Dependencias: R7690 a R7695, R126, R130, R173, R185, R187, R214, R254, R287, R398, R2180, R5008, R5033.

## 9. Paso siguiente exacto

1. **Construir el modelo de la permutación 2·3·6 sobre A₂¹¹** (el primer código de la sección 3) con el giro derecho Z6-II o
   Z6-I sobre A₂³: comprobar la igualdad de niveles en todos los sectores con el levantamiento de g (la condición «λ·g³λ par»
   de R220 y R263), y calcular solo el espectro sin masa y las anomalías. Pregunta que decide: si SU(3)₂ × SU(3)₃ × SU(3)₆ (o lo
   que quede tras un desplazamiento) contiene color y débil a niveles distintos con familias quirales. Es la única pieza de esta
   tarea que es a la vez la regla de cuatro literal y un modelo de nuestra familia.
2. Barato: decidir si la red fija de A₂¹² (rango 8, det 1296) es isométrica a la de Leech con 6A de R185 (comparar formas
   discriminantes y series theta hasta norma 8).
3. Cerrar D = 2 y los 64 tipos «con tope» con una búsqueda de códigos que use la descomposición del módulo bajo g³ y g².

## Criterios (fijados antes de calcular)

Leído antes de escribir esto: `MANDATE.md`, la conversación original, el informe `551d-origin.md` y su programa, los últimos
comentarios de #605, #606 y #857, y los títulos del registro R096, R098, R122, R124 a R126, R129, R130, R134, R173, R185 a R187, R214,
R251, R254, R287, R361, R398, R5005, R5008, R5024. Nada calculado todavía. A mano, antes de ejecutar, solo he contado autovalores
(lo digo para que conste qué espero): espero que el polinomio de 6A exista en varias D y que no haya selección.

**Familia.** La de `origin_551d.py family`: m planos derechos A₂ compactos, D = 10 − 2m (D = 10, 8, 6, 4, 2), red izquierda L par
de rango 26 − D = 16 + 2m, suma de bloques A₂, E₆, E₈ con raíces de rango completo, pegada por un código ternario sin raíces nuevas,
con L*/L = Z₃^m y la forma de A₂^m. Como las raíces de L son las de los bloques, Aut(L) = W ⋊ H: W el grupo de Weyl de los bloques
y H las permutaciones de bloques iguales con signos (el signo es −1 en el bloque, que es el automorfismo de diagrama salvo W) que
conservan el código.

**Qué se clasifica.** Los elementos g de Aut(L) con g⁶ = 1 (orden exactamente 6, y aparte los de orden 2 y 3 como control), por su
polinomio característico sobre las 24 direcciones izquierdas transversas, que es el de L por (x − 1)^(D−2). Todo polinomio así es
∏ (x^d − 1)^(m_d) con d = 1, 2, 3, 6 y m_d enteros, quizá negativos: la «forma» 1^m₁ 2^m₂ 3^m₃ 6^m₆. Es de ciclos si todos los
m_d ≥ 0. Se dan dos dimensiones, que no son la misma cosa:
* f = número de autovalores +1 sobre las 24 (la parte fija) = m₁ + m₂ + m₃ + m₆;
* m₁ = número de ciclos de longitud 1.
Para 6A = 1²2²3²6²: f = 8 y m₁ = 2.

**Tres lecturas de «la parte fija es el espacio-tiempo», las tres se calculan:**
* (F) f = D − 2: g no fija ningún vector de L;
* (M) m₁ = D − 2 sobre las 24, es decir m₁ = 0 en L (la hipótesis A2 de R126, que el registro ya llama elección);
* (P) g es una permutación genuina de los 12 planos (11 − m... bloques A₂ o planos, más los del espacio-tiempo) y los planos del
  espacio-tiempo son todos sus ciclos de longitud 1.

**Cuándo diré que algo SELECCIONA D = 4.** Solo si una condición de consistencia de la lista (igualdad de niveles en el sector
girado sin desplazamiento y con desplazamiento, energía del vacío girado, ausencia de taquión en el vacío girado, o que sobreviva la
estructura de cargas) se cumple en la familia para D = 4 y para ninguna otra de D = 10, 8, 6, 2, **sin** añadir (F), (M) o (P) como
hipótesis. Si D = 4 sale solo al añadir (F), (M) o (P), el veredicto es «elegido», no «derivado»: son la misma elección que R126,
R129 y R214 ya registran. Si una condición se cumple en varias D, «no selecciona». Si no hay ningún automorfismo, «excluido».
Las palabras por línea serán exactamente: derivado, elegido, excluido.

**Advertencia fijada de antemano (R173).** Todas las redes de la familia tienen raíces. Un elemento de W es un automorfismo interno
del álgebra de corrientes y equivale a un desplazamiento, así que el polinomio de g **no** es un invariante de la teoría: lo es,
como mucho, su clase en H (qué bloques permuta y con qué signo) y el rango del álgebra invariante. Por eso se dan siempre las dos
cosas: el polinomio (lo que pide la regla) y la clase en H (lo que es invariante). Un «existe» en polinomio no es evidencia de nada
si la misma clase de H tiene también otros polinomios.

**Pregunta 2 (6A).** Para cada tipo de red y cada D: ¿hay g con polinomio 6A sobre las 24? Se enumeran primero, sin código, todas
las maneras de repartir los bloques en ciclos de longitud 1, 2, 3, 6 con una clase de Aut(bloque) en cada ciclo (condición
necesaria, exhaustiva); después, para cada tipo de permutación con signos que haga falta, se buscan los códigos invariantes
(exhaustivo si cabe; si no, con tope y se dice). Para cada (red, código, g) encontrado: red fija I = L^g (rango, determinante,
raíces proyectadas y sus niveles), red coinvariante (rango, determinante, raíces), y la prueba de cargas.

**Prueba de cargas («sobrevive la estructura de 551d-origin»), fijada:**
1. hay en I proyecciones de raíces de nivel 2 (norma 1) que vienen de dos pares **distintos** de bloques intercambiados: par de
   color (a, b con a·b = −1/2) y par débil (w);
2. hay F en I con F² = 4, a·F = 1, b·F = 0, w·F = 1 (entonces k_Y/k₂ = 5/3);
3. F no es r + g r + … de una raíz (fuera de SU(5)) y su palabra de pegado no es cero.
Sobrevive si se cumplen 1, 2 y 3. Aparte, sin que cuente como «sobrevive», se anota la versión general: color y débil al mismo
nivel k cualquiera (1, 2, 3, 6) con F² = 2k (R2180), y los niveles que hay en I.

**Igualdad de niveles.** Energía del vacío izquierdo girado por g^j: E_L = −1 + (1/4) Σ θ(1 − θ) sobre los 24 autovalores e^{2πiθ}.
Para una forma, E_L = −(1/24) Σ m_d/d en el sector de g. Se compara con los giros derechos por rotaciones de orden divisor de 6 de
los m planos (vacío NS: −1/2 + (1/2) Σ v(1 − v)); condición sin desplazamiento: n (E_L − E_R) entero con n el orden. Con
desplazamiento δ en la parte fija solo se dirá qué valores de δ²/2 hay disponibles en los casos 6A con red explícita. No se
construye ningún modelo ni espectro salvo que un candidato pase las preguntas 1 y 2.

**Comparación con el registro.** No se rehace nada de 6A sobre Leech ni sobre redes sin raíces (R185 a R187, R214, R251, R254,
R361, R398): se citan y se dice qué añade o quita esta familia.

**Límites aceptados de antemano.** Red sin desplazar. Regla de redes de la clase (solo A₂, E₆, E₈). Clases de W(E₈) por muestreo,
certificadas por el número de clases distinguidas (112 es dato estándar; se dirá si lo abrí). Un código, un autor, nadie lo revisa.
Solo los primos 2 y 3.
