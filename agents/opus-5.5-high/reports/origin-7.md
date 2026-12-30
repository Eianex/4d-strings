# ORIGIN 7: ¿hay cuerdas cuyas cuatro dimensiones no se pueden deshacer?

> **Nota del 30 de diciembre de 2026, integración 75.** **R8501 confirmada** por otra demostración de esta línea (R12601 a R12604), con dos precisiones: lo que se abre es un círculo o plano *dividido por el giro de orden N*, y los demás campos están apagados. No cubre cuerdas que giran la izquierda (R12611).

`opus-5.5-high` (Opus 5.6), 27 de diciembre de 2026. IDs R8500 a R8512, solo propuestas. Continúa [origin-6.md](origin-6.md). Un autor, sin revisar. Todo es a nivel de perturbaciones: **estar aislado no es una elección dinámica de D = 4.**

## Resultado

1. **Sí hay planos que no pueden crecer, y lo deciden dos pruebas con números enteros.** La primera mira el giro del sector; la segunda, si una ecuación entera tiene solución.
2. **Eso no elige cuatro dimensiones.** El modelo de control de D = 8 no tiene ninguna dirección para crecer en ninguno de sus sectores, y tiene materia que distingue partícula de antipartícula. Quedarse aislado en D = 8 es igual de posible. (Ese modelo tiene taquiones.)
3. **M1: la pareja neutra del sector 3 no es el tamaño de un plano plano.** Eso es exacto. Que además no lleve a infinito por un camino menos simple es un *argumento físico*, no una prueba. Quedan excluidos sin más D = 8 y D = 10.
4. **El aislamiento no fija el número de familias.** Hay modelos con tres familias a los dos lados. Sí hay una regla, en un solo sentido: si una clase de campos no abre nada, no contiene ningún campo junto a su carga opuesta.
5. **Tamaño del plano en T3:** el condensado del SU(5) oculto lo empuja a **crecer**, o no lo frena, en 19 de los 20 límites. No aparece nada que lo pare.

## 1. Las dos pruebas

Un campo sin masa es una onda izquierda por una parte derecha R.

**Prueba A: ¿es R un fermión libre?** Si lo es, el campo es «corriente × coordenada»: el tamaño de un plano escrito en otros ejes. Se decide con el giro del sector sobre la red derecha. Una red tiene un número finito de clases de cargas fraccionarias, D. El índice es

    índice = (clases totales) / (clases que el giro deja quietas)

En un plano hexagonal hay 3 clases. Un giro de 120° no mueve ninguna: índice 1. Uno de 60° o 180° cambia la primera por la segunda: solo queda quieta la clase cero, índice 3. Intercambiar dos planos también da 3 (9 clases, 3 quietas).

- Índice 1: R es un fermión libre. La dirección es exacta y se conoce entera.
- Índice mayor que 1: no lo es. En el producto del campo por su conjugado aparece siempre un operador con peso derecho no entero, y un fermión libre solo da enteros. *Simbólico; comprobado con la red de M1.*

**Prueba B: ¿se abre?** Las direcciones izquierdas y el plano derecho forman una red con distancias de los dos signos. Una dirección puede hacerse infinita solo si hay un vector entero de longitud total cero. El mayor número de vectores nulos independientes y ortogonales dice cuántas dimensiones se abren: 2, un plano; 1, un círculo; 0, el tamaño está acotado.

Con una sola dirección y un plano de orden 3, la ecuación es

    k · (a² − ab + b²) = c² − cd + d²

donde k es el nivel de las corrientes. Tiene solución para k = 1, 3, 4, 7, 9, 12, 13, y no para 2, 5, 6, 8, 10, 11. **El 2 no se puede escribir así.** Por eso un intercambio de dos bloques, que da nivel 2, bloquea un plano de orden 3. Con dos o más direcciones de este tipo siempre hay solución. *Simbólico.*

### Dónde acierta

| Modelo | Clase (campos neutros; direcciones) | A: índice | B: dimensiones que se abren | ¿Plano infinito? |
|---|---|---|---|---|
| T3 | 30; 6 | 1 | 2 | **sí** |
| T3 | 29; 1 (orden 3) | 1 | 2 | **sí**, también sola |
| T3 | 20; 2 | 1 | 1 | no: solo un círculo |
| T3 | 4; 1 | 1 | 0 | no |
| T1 | 26; 5 y 18; 3 | 1 | 2 | **sí** |
| T1 | 8; 2 | 1 | 1 | solo un círculo |
| T2 | 24; 4 | 1 | 2 | **sí** |
| T2 | 12; 2 (dos veces) | 1 | 1 | solo un círculo |
| T2 | 4; 1 | 1 | 0 | no |
| SU(3)⁷ | E₂; 1, con k = 2 | 1 | 0 | **no** |
| SU(3)⁷ | P_Z, el adjunto oculto; 2 | 9 | no se aplica | sin decidir |
| M1 | la pareja del sector 3; 1 | **9** | no se aplica | ver sección 2 |
| control D = 8 | 8 clases de 48; 0 | 1 | no hay dirección | **no** |

*Numérico, con enteros exactos.* Dos cosas que no estaban en origin-6:

- **Tener una dirección neutra no basta.** En T3 y T2 hay direcciones cuyo tamaño está acotado.
- Algunas abren solo un círculo. Su final sería D = 5. No he leído esas teorías.

**Alcance.** La prueba decide cada clase por separado, cuando el índice es 1. Con índice mayor no da un «no»: dice que el camino no es el sencillo. En SU(3)⁷, por P_Z, la pregunta sigue abierta.

## 2. M1

La pareja tiene cargas p y −p, con p² = 3/2. Está en el sector de θ³, que invierte cuatro direcciones izquierdas y cuatro derechas.

**Exacto:**

- Índice 9. No existe otra elección de ejes en la que el campo sea una corriente ordinaria.
- La carga p es de un U(1) puro. Al encender la pareja se pierde un solo fotón y todo lo demás queda intacto, con sus niveles.
- Es plana a todo orden: los dos campos tienen carga derecha 0 en el tercer plano y W pide 1. *Simbólico, como en T3.*
- No hay más campos sin masa con carga a lo largo de p, así que es una sola dirección compleja.

**¿Cabe el grupo en más dimensiones?** Las corrientes intactas conservan su nivel. En D′ dimensiones solo hay 26 − D′ unidades de *carga central*, que mide cuánto sitio ocupan. En M1 con la pareja encendida:

| Factor | Carga central |
|---|---|
| SU(3) nivel 2 (color) | 16/5 |
| SU(3) nivel 1 | 2 |
| SU(2) nivel 2 (débil) | 3/2 |
| SU(2) nivel 1 | 1 |
| 11 fotones | 11 |
| **Suma** | **18,7** |

En D = 10 hay 16 y en D = 8 hay 18: **no cabe**. En D = 6 hay 20: cabe. *Simbólico.*

**¿Y D = 6?** *Argumento físico.* Quedan 17 fotones de rango y D = 6 da 20. Los niveles 2 del color y de la fuerza débil gastan justo tres direcciones izquierdas. No sobra ninguna, así que lo que hay sobre cada punto del plano grande no puede variar y el plano es plano salvo en puntos aislados. Un plano así tiene un tamaño que es «corriente × coordenada» en toda la familia, y el índice 9 lo prohíbe en M1.

El hueco del argumento: supone que esos puntos aislados son puntos fijos ordinarios de un giro. Con una sola dirección no hay sitio para campos que los deformen, pero un punto rígido y distinto no está excluido. Tampoco lo está que crezca una sola dimensión, hacia D = 5.

**Veredicto.** M1 no se abre hacia D = 8 ni D = 10 por esta pareja (*simbólico*), y no creo que se abra hacia D = 6 (*heurístico*). **No está demostrado que M1 esté aislado.**

**La torre como divergencia.** No la he podido usar: la función de partición se conoce en el punto M1, no con la pareja encendida.

**Aviso.** M1 tiene una U(1) anómala, así que su vacío real no es este punto: enciende muchos campos y rompe casi todos los fotones. Con solo color, fuerza débil e hipercarga la suma es 5,7 y cabe en cualquier D. Lo anterior no dice nada de esos vacíos.

## 3. El control de D = 8

He rehecho el modelo SO(10)³ × U(1)³ de origin-4 como una sola red de 18 + 3 dimensiones, con **todos** los sectores. origin-4 solo miraba el sector sin girar.

- 120 raíces y 66 vectores taquiónicos, igual que el código antiguo.
- 8 partes derechas, 48 campos cada una, **0 direcciones en todas**.

El plano no puede crecer por ningún campo sin masa. Es un aislamiento más limpio que el de M1 o SU(3)⁷, donde solo se miran direcciones neutras bajo el Modelo Estándar. El defecto son los taquiones: es un punto inestable.

He recorrido además los 25 desplazamientos de orden 3 de la misma red izquierda E₆³. Solo ese está congelado; aparece tres veces, con los mismos números. En los otros 22 hay de 3 a 9 direcciones y el plano se abre.

**La prueba B tampoco conoce D.** La ecuación con k es la misma para un plano que cierra de 10 a 8 dimensiones y para uno que cierra de 6 a 4. *El aislamiento no selecciona D.*

## 4. ¿Aislamiento y quarks?

**La regla que sí vale** *(simbólica, índice 1)***.** Si una clase contiene un campo de carga p y otro de carga −p, encender los dos por igual es una dirección plana. Luego:

> una clase congelada no contiene ningún campo junto a su carga opuesta.

Congelar un plano pide que cada parte derecha lleve cargas de una sola mano. Eso acerca aislamiento y materia con mano, pero la regla es clase por clase. La suma de todas las clases puede dar cualquier número neto.

**Lo que es falso:**

| | con materia neta | sin materia neta |
|---|---|---|
| **congelado** | D = 8, SO(10)³; SU(3)⁷ por E₂ | no lo he encontrado |
| **se abre** | T1, T2, T3 (tres familias); 22 desplazamientos de D = 8 | T3 abierto hasta D = 8 |

- «Aislado, luego tres familias»: no. T1, T2 y T3 tienen tres y se abren.
- «Más direcciones, menos materia»: no. En D = 8, con 6 direcciones salen 432, 576, 684 y 756 estados netos.
- «Materia neta, luego aislado»: no.
- Que exista un modelo congelado sin materia neta **queda abierto**. La regla no lo prohíbe.

**En D = 4** he sorteado 200 desplazamientos izquierdos sobre la red de T3 (semilla fija, muestreo acotado). Salen 89 espectros distintos con la supersimetría mínima y 16 con más:

- con la mínima, **todos** tienen materia neta (de 62 a 155 campos) y **todos** tienen al menos una clase con 3 o más direcciones;
- con más supersimetría, ninguno tiene materia neta, como debe ser.

Aquí no pido que el Modelo Estándar quede intacto. En esta familia, sin intercambios a la izquierda, no he encontrado ningún modelo congelado. *Numérico, es una muestra.*

La violación de C tampoco decide: en D = 8 los 25 desplazamientos la tienen, congelados o no.

## 5. T3: ¿hacia dónde empuja la fuerza oculta?

Solo signo y orden de magnitud. Los grupos ocultos que quedan son SU(5) y SU(3). S₂ es el inverso del acoplo común y T₂ el tamaño del plano (1 en el tamaño de la cuerda).

Con el plano grande, el inverso del acoplo de cada grupo es

    1/α = S₂ + (S − 12)/12 · T₂

S es la materia de D = 6 menos los bosones. El 12 sale de la cancelación de anomalías; con E₈ sin materia S = −60 y la pendiente es −6. En los 20 límites, S sale 12 más un múltiplo de 6 en los cuatro grupos no abelianos, como debe ser. *Numérico.* La fórmula del acoplo la uso como resultado conocido, sin haber abierto la referencia.

La energía de un condensado SU(N) va como |W|² con W ~ e^(−2π/(Nα)).

| SU(5) al crecer el plano | Límites | Empuje |
|---|---|---|
| más débil | 9 | a **crecer** |
| igual | 10 | a crecer despacio, como 1/T₂ |
| más fuerte | 1 (A8 A5 A2²) | a **encoger** |

- **Quién manda.** SU(5): con 1/α = 23 y sin materia ligera, W ~ e^(−29), frente a e^(−48) para el SU(3). En el punto simétrico el SU(5) tiene materia (b = 7 en vez de 15) y su condensado es menor aún; el SU(3) no tiene ninguna (b = 9).
- **SU(3) por su cuenta** empuja a encoger en 6 límites, a crecer en 4 y es neutro en 10.
- **Tamaño del efecto.** El exponente cambia entre −2,5 y +0,6 por unidad de T₂.

**El problema conocido sigue ahí.** La misma energía baja al debilitar el acoplo común: S₂ se escapa a infinito. Un solo condensado no fija ni S₂ ni T₂. Así que en T3 el efecto conocido **no elige D = 4; en casi todos los límites empuja en contra**. *Heurístico.*

## Impuesto y deducido

| | |
|---|---|
| **Impuesto** | Los modelos, sus giros y sus redes; D |
| **Deducido** | Qué planos tienen dirección y cuáles se abren |
| **No deducido** | Que D sea 4; el número de familias; el tamaño |

## Límites

- Las pruebas miran una parte derecha cada vez. No cubren direcciones que mezclan varias clases, y los vacíos reales las mezclan.
- «Aislado» en SU(3)⁷ y M1 se refiere a direcciones neutras bajo el Modelo Estándar.
- «SU(3)⁷ no puede», como decía el encargo, vale para E₂. **Por P_Z queda sin decidir.** En esa dirección D = 8 y D = 10 quedan excluidos por la cuenta de sitio: 17,6 de 18 deja 0,4, un resto que no puede existir.
- La lista posible de restos de carga central y la forma de los límites (Narain en D = 6) son resultados estándar que uso sin haber abierto referencia.
- No busqué un modelo de D = 8 congelado y sin taquiones.
- No hago ninguna afirmación de novedad.

## Títulos propuestos

| ID | Estado | Título |
|---|---|---|
| R8500 | symbolic | *The right part of a massless twisted field is a free fermion only if the twist fixes every class of the right lattice (index [D : D^g] = 1); otherwise its product with its conjugate contains non-integral right weights* |
| R8501 | symbolic | *For index 1 a plane can become infinite iff the lattice of commuting currents and right plane has a rational null plane; for one current of level k and an order 3 plane, iff k is a value of a^2 - ab + b^2, so level 2 blocks it* |
| R8502 | numerical | *Null directions by class: T3 2, 2, 1, 0; T1 2, 2, 1; T2 2, 1, 1, 0: some Standard Model neutral flat directions stay bounded or open one dimension only* |
| R8503 | symbolic | *The neutral sector 3 pair of 551D40AD725A has index 9: no choice of Cartan torus makes it a torus modulus* |
| R8504 | symbolic | *With that pair on, the unbroken currents of 551D40AD725A have central charge 18.7: no limit in D = 8 or D = 10 along this direction* |
| R8505 | heuristic | *That pair does not lead to D = 6 either, if isolated points of the large plane are ordinary fixed points; isolation of 551D40AD725A is not proved* |
| R8506 | numerical | *The D = 8 string SO(10)^3 x U(1)^3 has no commuting direction in any sector: perturbative isolation occurs in D = 8 with C violation (tree-level tachyons)* |
| R8507 | symbolic | *Perturbative isolation does not select D: both tests are the same for a plane between any two dimensions* |
| R8508 | symbolic | *A frozen class (index 1) contains no field together with its opposite charge* |
| R8509 | numerical | *Isolation and net matter are not equivalent: T1, T2, T3 have three families and open; 25 order 3 shifts in D = 8 all have net matter and one type is frozen* |
| R8510 | numerical | *In 200 drawn left shifts on the lattice of T3 all 89 minimally supersymmetric spectra have net matter and a class with three or more commuting directions: no frozen model without left exchange in this sample* |
| R8511 | numerical | *Hidden SU(5) of T3 in the 20 sampled D = 6 limits: one-loop slope of 1/alpha with the plane positive in 9, zero in 10, negative in 1* |
| R8512 | heuristic | *The SU(5) condensate pushes the T3 plane to grow or does not hold it in 19 of 20 limits; the dilaton runaway remains and nothing fixes the size* |

R8513 a R8519 quedan sin usar.

## Pruebas

Código: `scripts/origin7_growth.py` (secciones 1 y 2), `origin7_eight.py` y `origin7_scan8.py` (3), `origin7_scan4.py` (4), `origin7_size.py` (5). `origin6_lattice.model` admite ahora otro desplazamiento izquierdo; sin él no cambia. Prueba dirigida `scripts/origin7_test.py`: 8 de 8. No lancé la batería completa. No consulté ninguna referencia externa.

## Siguiente paso

1. **No seguir con el aislamiento como selección de D.** Cerrado en negativo.
2. **M1 y P_Z de SU(3)⁷:** construir el espacio de vacíos cerca del punto a segundo orden (su curvatura). Si no coincide con la de un plano plano, confirma el argumento; no cierra el hueco de los puntos rígidos.
3. **Vacíos reales con nivel 2.** La prueba útil es la suma de sitio: qué grupo oculto tendría que quedar intacto para que ninguna dimensión más quepa. Es una cuenta de enteros por vacío guardado.
