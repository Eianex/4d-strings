# La región sin taquiones del modelo 610

## Resultado

1. **La región sin taquiones es el entorno de un borde supersimétrico.** Hay una dirección del espacio de módulos en la que un gravitino se hace ligero y la supersimetría vuelve en el límite, a distancia infinita. Si la masa del gravitino cumple m₃/₂ < M_s/√8 ≈ 0,35 M_s, no hay ningún taquión. *La cota es symbolic en el sector h; la lista de clases que usa y la vuelta de la supersimetría son numerical.*
2. **El Modelo Estándar sobrevive.** En dos puntos racionales de la región, con el espectro exacto: tres familias netas, k_Y/k_2 = 5/3, cargas estándar, ningún taquión. Quedan 288 y 280 fermiones de Weyl, frente a 400. *numerical*
3. **Es el mismo espacio de módulos que el del punto racional, pero hay un muro de taquiones en medio.** *numerical*
4. **No he encontrado un mínimo de V.** He encontrado seis puntos estacionarios en las direcciones que conservan el grupo gauge, y todos son de silla. V tampoco es cero en ellos, así que el dilatón se mueve de todos modos. Cerca del borde supersimétrico V tiende a cero como la cuarta potencia de la masa del gravitino. *numerical*

**Corrección a lo dicho antes.** El valor V = +0,0236 M_s⁴ con solo el grupo del Modelo Estándar no está en esta región. Está en un bolsillo aparte y diminuto: 200 direcciones al azar llegan a un taquión a una distancia entre 0,005 y 0,03. En sus alrededores la masa² más baja no se puede subir de 0,019/α′. El punto con V = +0,000223 sí está en la región grande.

## 1. Por qué existe la región

**Las piezas.** Un punto del espacio de módulos dice cómo se reparte cada vector p de N, la red en la que θ = −1, en una parte izquierda x (8 números) y una derecha y (2 números). Lo que no cambia es p² = x² − y². La masa sí cambia, porque α′m² crece con 2y².

**Un vector especial.** Entre las 3072 clases de N\*/N hay una sola, c\*, con esta propiedad: sumar c\* cambia el signo de la función de partición de la clase,

F_{c+c\*} = −F_c, para toda clase c con c·c\* entero (error relativo 2 · 10⁻¹¹).

Sea n un vector de esa clase con n² = 0. Mover el punto hasta que y_n → 0 no cuesta energía al sumar múltiplos de n. Los estados de c y de c + c\* se cancelan entonces uno a uno, bosones contra fermiones. Es la firma de la supersimetría.

**De dónde sale el gravitino.** He comprobado que n − δ está en la red de Narain. Por tanto n es un estado del sector h sin carga gauge. Con un oscilador del espacio-tiempo a la izquierda y el espinor a la derecha es un gravitino, con

α′ m₃/₂² = 2 y_n².

En el punto racional y_n² = 1, y el gravitino pesa como un estado de cuerda. *El modelo 610 es, visto desde aquí, un modelo supersimétrico con la supersimetría rota por el tamaño de una dirección interna* (mecanismo de Scherk y Schwarz). Hay otra señal que lo apoya: en los sectores de θ y θ³ los escalares sin masa de un sector h tienen exactamente las cargas de los fermiones del otro, en los cuatro casos.

**Por qué no hay taquiones cerca del borde.** Un candidato a taquión del sector h tiene p² = 1 y p_R² < 1. Como p difiere de n en un vector de una red par, p·n es semientero: |p·n| ≥ 1/2. Además |p·n| ≤ |x||x_n| + |y||y_n|, y |x_n| = |y_n|. Queda

|x| + |y| ≥ 1/(2|y_n|).

Un taquión del sector h tiene x² = y² < 1, luego |x| + |y| < 2. Uno del sector θ²h tiene y² < 1/3 y x² − y² igual a 0 o a 2/3, luego |x| + |y| < 1,58. **Si |y_n| < 1/4 ninguno es posible.** Las 20 + 396 clases que pueden dar un taquión tienen todas c·c\* semientero, que es lo que la cota necesita.

## 2. Espectro exacto en dos puntos

El motor de ocho sectores se ha repetido con las matrices del punto nuevo, en fracciones exactas. Los puntos son planos negativos generados por vectores de coordenadas enteras o semienteras (`PLANES` en el script).

| | punto racional | todo el grupo gauge | solo el Modelo Estándar |
|---|---:|---:|---:|
| fermiones de Weyl | 400 | **288** | **280** |
| Q, uᶜ, eᶜ (cada uno) | 5 + 2 | 4 + 1 | 4 + 1 |
| dᶜ | 17 + 14 | 13 + 10 | 13 + 10 |
| L | 23 + 20 | 13 + 10 | 13 + 10 |
| (3,2)₋₅ | 1 + 1 | 1 + 1 | 1 + 1 |
| triplete débil, octete | 1, 1 | 1, 1 | 1, 1 |
| singletes neutros | 128 | 100 | 92 |
| dobletes de Higgs complejos | 39 | 23 | 23 |
| tripletes de color escalares complejos, 6Y = 2 y −4 | 41 y 9 | 23 y 5 | 23 y 5 |
| escalares reales neutros | 382 | 198 | 178 |
| escalares reales | 1084 | 596 | 576 |
| vectores | 32 | 32 | 28 |
| U(1) además de Y | 6 | 6 | 8 |
| N_b − N_f | 352 | 88 | 76 |

* **Familias netas: 3 en los dos.** Los sectores de θ y θ³ no dependen de los módulos, porque ahí la red fija es ortogonal a N; coinciden estado a estado con los del punto racional. En los otros solo desaparecen estados.
* **Hipercarga y cargas eléctricas.** Los módulos solo mueven N. Las 14 cargas y F están en I, ortogonal a N. F·h_θ = 7 y F·δ = 0 no cambian. Por tanto k_Y/k_2 = 5/3 y el argumento de R6052 valen en **todo** el espacio de módulos. *symbolic*
* **El grupo.** Con solo el Modelo Estándar sobrevive también el SU(3) oculto; los dos SU(2) ocultos se rompen a U(1).
* Relación de Green y Schwarz: violación 2 · 10⁻¹⁴ en los dos.
* Los puntos no son especiales. Los estados sin masa vienen de los vectores con y = 0, que son los mismos 13 en el punto A del informe `vacuum-energy`. Para el caso del Modelo Estándar, tres planos al azar dan los mismos 9 vectores.
* Nota: el punto C de aquel informe tenía N_b − N_f = 72 porque está en un sitio especial con dos fermiones más.

## 3. Taquiones y tamaño de la zona segura

La enumeración es completa: con p² fijo por el ajuste de niveles y p_R² acotado, la forma x² + y² está acotada y hay un número finito de vectores.

| | todo el grupo | solo el Modelo Estándar |
|---|---:|---:|
| candidatos en h y θ²h, antes de proyectar por θ | 0 | 0 |
| taquiones en los ocho sectores, motor exacto | 0 | 0 |
| y_n² (seguro si < 1/16 = 0,0625) | 0,05135 | 0,05130 |
| masa del gravitino | 0,320 M_s | 0,320 M_s |
| α′m² del escalar más ligero de las clases peligrosas | 0,854 | 0,828 |
| radio seguro garantizado | 0,098 | 0,099 |

Los sectores θh y θ³h no tienen estados NS por debajo de cero. El radio es la distancia de empuje: un empuje de tamaño s cambia |y_n| en un factor e^s como mucho. Es solo la garantía. Hacia el borde la región no se acaba.

## 4. Cómo se llega

El punto racional y la región están en el mismo espacio de módulos, que es conexo. A lo largo de la geodésica entre el punto racional y el de «todo el grupo» (longitud 1,57):

| distancia | y_n² | α′m² más baja |
|---:|---:|---:|
| 0 | 1 | 0 |
| 0,07 | 0,88 | −0,13 |
| 0,66 | 0,29 | **−0,60** |
| 1,25 | 0,094 | −0,07 |
| 1,31 | 0,083 | +0,07 |
| 1,57 | 0,051 | +0,85 |

Cualquier otro camino también cruza taquiones: el punto racional está aislado (informe `vacuum-energy`). No se pasa de uno a otro con un campo rodando por un vacío sin taquiones. Que toda la región sin taquiones sea conexa no está probado. Ya se sabe que no lo es del todo, por el bolsillo de la corrección.

## 5. La energía del vacío en la región

**Gradiente en el punto simétrico.** I = 5,104, V = −0,001637 M_s⁴, |dV| = 0,0083 M_s⁴. No es estacionario. Las diez componentes que romperían el grupo gauge se anulan (10⁻¹¹): los módulos correspondientes están cargados bajo reflexiones del grupo sin romper. Quedan seis componentes, sin simetría que las anule. En el punto del Modelo Estándar se anulan las seis que lo romperían y quedan diez.

**Cerca del borde** manda la torre de estados de n, con signos alternos. La suma se hace exacta:

I ≈ 2 · (2 y_n²)² · Γ(5/2) π^(−5/2) · 31 ζ(5) · N = 19,54 N y_n⁴,

donde N es N_b − N_f cuando no hay líneas de Wilson. Con N = 48:

| y_n² | I calculada | fórmula |
|---:|---:|---:|
| 0,05 | 2,4371 | 2,3392 |
| 0,025 | 0,58597 | 0,58479 |
| 0,0125 | 0,14619 | 0,14620 |
| 0,00625 | 0,03654 | 0,03655 |

Con líneas de Wilson, N se sustituye por una suma con signos que depende de ellas y puede ser negativa. Por eso V toma los dos signos.

**Dos destinos.** Donde el coeficiente es positivo, V < 0 y la fuerza empuja hacia el muro. Donde es negativo, V > 0 y empuja hacia el borde supersimétrico, donde V → 0. En el borde no hay un punto estacionario con V distinta de cero: V ∝ y_n⁴ obliga a dV/d(ln y_n) = 4V.

**Puntos estacionarios en las seis direcciones.** De 47 inicios al azar con el método de Newton, 40 se van hacia el borde supersimétrico (ahí paro la búsqueda, y_n² < 0,012), 6 acaban en un punto estacionario y uno se para junto al sexto de ellos.

| V / 10⁻⁵ M_s⁴ | y_n² | direcciones en que V sube | en que V baja |
|---:|---:|---:|---:|
| −3,5 | 0,024 | 2 | 4 |
| −4,8 | 0,031 | 2 | 4 |
| −5,3 | 0,024 | 2 | 4 |
| −5,4 | 0,019 | 2 | 4 |
| −20,3 | 0,037 | 3 | 3 |
| +2,1 | 0,033 | 1 | 5, una casi plana |

**Todos son puntos de silla.** Otra integración con más nodos (`--refine`) los encuentra en el mismo sitio, a una distancia de 0,002 o menos, con los mismos signos. No hay ningún mínimo entre ellos. La búsqueda es local y no prueba que no exista.

**En el muro.** V y su gradiente son finitos cuando la masa² llega a cero; la segunda derivada diverge como un logaritmo. Más allá, V no está definida. El descenso no se frena allí.

**El dilatón.** V_E ∝ g⁴ V. Con V ≠ 0 la pendiente en el dilatón es 2√2 V/M_P. **Un punto estacionario de los módulos con V ≠ 0 no es un vacío estático.** En los cinco con V < 0 el empuje va hacia acoplamiento fuerte.

## 6. Relación con R6045

R6045 dice que, en las siete órbitas de transposición, romper la supersimetría con el plano 3, (−1)^F y un desplazamiento de las cargas quita las familias. Aquí hay tres. Sí es una contradicción, y R6045 está refutado (R6085; corregido el 22 de diciembre): aquella cuenta parte de los siete modelos supersimétricos conocidos. El modelo supersimétrico del borde vive en otra red de Narain, la formada por los p con p·δ entero y esos mismos vectores más n. Su red invariante contiene a δ. **No lo he identificado.** Ya está identificado: R6080.

## Estado y límites

| afirmación | estado |
|---|---|
| espectros, ausencia de taquiones en los dos puntos | *numerical* (motor exacto, multiplicidades enteras) |
| familias, k_Y y F en todo el espacio de módulos | *symbolic* |
| F_{c+c\*} = −F_c, clases peligrosas semienteras | *numerical* |
| sin taquiones si m₃/₂ < M_s/√8 | *symbolic* en h; *numerical* la lista de clases de θ²h |
| ruptura de Scherk y Schwarz | *heuristic*: se ve en Z y en el gravitino; falta el modelo de partida |
| puntos estacionarios | *numerical*, búsqueda local |

* Un lazo. No se incluyen los escalares cargados ni su potencial de árbol.
* No está demostrado que no haya un mínimo de V.
* Los rangos de Yukawa del informe `yukawa-610` son del punto racional. Aquí hay menos escalares y hay que rehacerlos.

## Título propuesto para el registro

*The tachyon-free region of model 610 surrounds a supersymmetric boundary of its moduli space: no tachyon when the gravitino is lighter than M_s/sqrt(8), three net families with k_Y/k_2 = 5/3 and 288 (280) massless Weyl fermions at two exact points.*

## Reproducir

`e6_region_610.py --cache DIR` lee los datos y repite las comprobaciones. `--spectrum gauge` y `--spectrum sm` recalculan los espectros (3 min cada uno), `--path` la geodésica, `--pocket` el bolsillo y `--stationary 60` la búsqueda de puntos estacionarios. Datos: `data/e6_region_610.json`. `--refine` repite los puntos de silla con otra integración. Todo sale de este script; el sexto punto de silla necesitó aflojar la tolerancia, y el valor guardado es el de la segunda pasada. La frase sobre tres planos al azar del apartado 2 es lo único hecho con un guion suelto.

## Siguiente paso

Identificar el modelo supersimétrico del borde: la red Γ′ = Γ₀ ∪ (Γ₀ + n), su red invariante, su clase de giro y su índice. Si es una órbita conocida, dice de golpe los Yukawas y el origen de las tres familias. Después, repetir las reglas de masas con los escalares que quedan.
