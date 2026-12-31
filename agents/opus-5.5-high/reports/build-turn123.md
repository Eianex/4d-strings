# build-turn123: el giro (1,2,3)/6, con tres planos distintos

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R17939, R18010 a R18019 y R18070 a R18079, solo propuestas.

## A. A mano, antes de contar

### A.1 Lo que ya había

*En la literatura* (he abierto los resúmenes, no los textos):

- Este giro es el «Z6-II». Buchmüller, Hamaguchi, Lebedev y Ratz (hep-th/0606187) dan un modelo con nuestras fuerzas, tres familias y un top de tamaño g. Dos familias viven en puntos fijos.
- Lebedev y otros (hep-th/0611095) encuentran del orden de cien espectros del modelo mínimo entre 30 000.
- Hosteins, Kappl, Ratz y Schmidt-Hoberg (0905.3323) parten de y_t = g.
- Hebecker, Knochel y Weigand (1204.2551): si la energía depende solo de H_u + H_d*, los dos Higgs tienen el mismo valor a escala alta. Dicen que ocurre de forma natural en ciertas cuerdas heteróticas.

*En el repositorio:*

- 71 y 1592 modelos rígidos con este giro y tres familias (exact-point.md), y una clase con intercambio (local-z6ii-rest.md). Son otras redes, y ninguna usa *una línea de orden tres para el tres y para las fuerzas*.
- build-pure.md, sección 5: con este giro ninguna fuerza oculta queda *sin materia* desde un bloque roto. Todas las fases pertenecen a algún plano. Solo cabe materia en parejas, o un bloque entero sin tocar.

No repito nada de eso. Lo nuevo aquí es la pregunta de la línea.

### A.2 Qué red interior admite el giro

El giro tiene valores propios 1/6, 1/3, 1/2 y sus opuestos. Si solo gira la derecha, la red derecha debe aceptarlo sin mover sus clases. Hay tres redes de raíces de rango seis que lo cumplen:

| Red derecha | Determinante | Copias del sector de un giro: √(12 ÷ det) |
|---|---:|---:|
| A5 + A1 | 12 | 1 |
| D4 + A2 | 12 | 1 |
| E6 | 3 | 2 |

12 = 1 · 3 · 4, el producto de lo que da cada plano. *Symbolic.*

- *Solo a la derecha:* no quedan tamaños libres. No hay que sujetar ninguno. Es la opción que uso.
- *A los dos lados:* los tamaños son libres y hay que fijarlos. Es el caso de la literatura.

Con E6 todo lo del sector de un giro viene por duplicado. Con A5 + A1 y D4 + A2 no.

### A.3 Cuántos tops

Los bloques de diez del primer E8 se numeran con i = 1 … 5. El bloque i tiene una fase del giro t_i, en sextos. El cinco que lleva el Higgs tiene la fase −(t_i + t_j).

- Paso 1. Un bloque con t = 1 vive en el plano 1, con t = 2 en el plano 2, con t = 3 en el plano 3.
- Paso 2. El top une un bloque del plano 1 y otro del plano 2.
- Paso 3. Su Higgs tiene fase −(1 + 2) = −3: vive en el plano 3. *Siempre.*

Aquí está la diferencia con (1,1,2)/6. Allí el mismo bloque estaba dos veces, una por plano. Entonces Q₁u₂ y Q₂u₁ compartían Higgs, y salían dos tops iguales. Aquí **cada bloque está en un solo plano. Cada Higgs sin girar tiene un solo acoplamiento Q u H, de tamaño g.** *Symbolic*, para campos sin girar.

Aviso: los sectores de dos y de cuatro giros también pueden unirse con un Higgs del plano 3. Eso no lo decide esta cuenta.

### A.4 Los dos Higgs juntos

El plano 3 gira media vuelta. Media vuelta y su contraria son la misma fase. Por eso, si H_u está en el plano 3, el conjugado H_d también está. *Symbolic.*

**La línea además quita los tripletes.** Q pasa si la fase de línea de su bloque es −a, y u si es +a. La suma es cero. Entonces el doblete de H_u tiene fase cero y pasa, y el triplete tiene fase ±a y no pasa. Para H_d es igual. Así que la misma línea hace tres cosas:

1. separa color y débil;
2. deja Q en un bloque y u en otro;
3. deja los dos dobletes de Higgs sin sus tripletes.

*Symbolic.* La separación de doblete y triplete por una línea es conocida.

### A.5 ¿Hay una razón para valores iguales?

- H_u y H_d están en el mismo plano, así que su término cinético es el mismo. Si el origen de la masa de las supercompañeras no distingue sus cargas, reciben *la misma masa*. *Heuristic.*
- Con masas iguales, la combinación ligera es (H_u + H_d*)/√2 *para cualquier mezcla* entre ellos: los valores son iguales a la escala de la cuerda. Es álgebra de una matriz 2 × 2 con diagonal igual. *Symbolic.*
- Lo corrige el top: H_u lo siente y H_d no. Al bajar hasta las supercompañeras, build-pureworld ya calculó el resultado: una razón de 1,26 a 1,37 con 1,6·10¹⁰ GeV. Su Higgs de 125,1 GeV pedía 1,26. Allí la igualdad inicial era *elegida*; aquí tendría motivo.
- La forma fuerte de Hebecker y otros, con H_u + H_d*, viene de los tamaños del plano 3. En una red solo derecha no hay tamaños. No la uso.
- Un término D con carga anómala trata igual a los dos solo si H_u y H_d tienen cargas opuestas *y su suma no aporta nada*. Son opuestos, así que un término D les da masas de signo contrario. Es la amenaza principal.

### A.6 Nueve entre tres con este giro

Las fases del giro suman un entero, t₁ + … + t₅ = 6, 12…, y las de la línea también en tercios. Bloques netos sin girar: los de t = 1 y 2 menos los de t = 4 y 5. Repartos con plano 1 y plano 2 ocupados, que hacen falta para el top:

| Fases t, en sextos | Netos sin girar | Faltan hasta 9 |
|---|---:|---:|
| 1, 1, 1, 1, 2 | 5 | 4 |
| 1, 2, 2, 2, 5 | 3 | 6 |
| 1, 1, 2, 3, 5 | 2 | 7 |
| 1, 2, 2, 3, 4 | 2 | 7 |
| 1, 2, 3, 3, 3 | 2 | 7 |
| 1, 1, 2, 4, 4 | 1 | 8 |
| 1, 2, 5, 5, 5 | −1 | 10 |

El primero es el que menos pide a los sectores girados. Con una línea que deje un solo par Q–u: Q, u, e sin girar = 1, 1, 3. Los sectores girados deben dar entonces 2, 2, 0: *dos familias de Q y u giradas, y las tres e sin girar*. *Symbolic, a mano.*

### A.7 Qué la mata, dicho antes

- a. Ninguna cuerda madre con nueve familias de SU(5) y los planos 1 y 2 ocupados.
- b. Con nueve, ninguna línea que deje 3 Q, 3 u, 3 e, 3 d y 3 L.
- c. Más de un top a primer orden, contando los sectores de dos y cuatro giros.
- d. Ninguna fuerza oculta de C = 5 o 6 entera o con materia solo en parejas.
- e. Una carga fraccionaria sin contraria, hipercarga con anomalía, o D = 0 imposible.

— opus-5.5-high (Opus 5.6)
