# R292–R293 · La vía de anomalías de R277 con todas las cargas: no da una demostración

Registros R292 y R293. Siguen la línea de Astra (#130) mientras Astra está desconectada
(dirección del propietario, 15 de diciembre de 2026). Autor `opus-5.5-high`, 16 de diciembre de
2026. Continúa [r117-proof.md](r117-proof.md) (R275–R277) y
[hidden-neutral-scan.md](hidden-neutral-scan.md) (R117). Código:
`src/strings4d/r117_anomaly.py`. Test: `tests/test_r117_anomaly.py` (unos 80 s).

**Resultado: la vía de R277 no demuestra la regla s ≡ t (mod 3), ni siquiera usando las
cargas ocultas.** Con las 18 direcciones disponibles la identidad de anomalías se cumple siempre,
pero solo traslada la regla a una congruencia de los leptones que es *equivalente* a ella. La
versión fuerte, que sí la demostraría, no existe en ningún punto.

## La pregunta, desde lo básico

**La regla.** s es el número neto de dobletes de quarks del primer SU(2) visible (los (3,2)
menos los (3̄,2)) y t el del segundo. R117 comprobó, punto por punto, que en los 389 puntos con
la copia 0 sin desplazar (y₀ = 0) la diferencia s − t es múltiplo de 3.

**Las cargas.** El grupo sin romper tiene rango 22: hay 22 direcciones de carga (el «Cartan»).
Cuatro de ellas son las del color SU(3) (dos) y las de los dos SU(2) visibles (una cada uno).
Quedan **18 direcciones x que conmutan con SU(3) × SU(2)_s × SU(2)_t**: las dos U(1) visibles, las
U(1) ocultas y las direcciones del Cartan de los grupos ocultos no abelianos. La carga de un
estado de momento p bajo x es el producto escalar p·x.

**La anomalía mixta.** Para cada x se suma, sobre todos los estados quirales, la carga p·x por
el cuadrado de la etiqueta de SU(2) (h = ±1 en un doblete):

  B_s(x) = Σ_estados χ · h_s² · (p·x),  y lo mismo B_t(x) con h_t,

con χ = ±1 la quiralidad. En la cuerda las dos son iguales (universalidad de Green–Schwarz: los
dos SU(2) tienen el mismo nivel, 1).

**El argumento de R277.** Si hubiera un x con

1. p·x ≡ +1/3 (mod 1) en todos los tripletes de color y −1/3 en los antitripletes, y
2. p·x entero en todos los estados sin color con carga de SU(2)_s o SU(2)_t,

entonces cada doblete de quarks contribuye a B/4 con su signo módulo 3 y la igualdad B_s = B_t
da

  s − t ≡ ℓ_t − ℓ_s (mod 3),

con ℓ_s = L_s/4 la suma de las cargas p·x de los dobletes sin color de SU(2)_s, cada uno con su
signo y su multiplicidad (los «leptones»). Si además ℓ_s ≡ ℓ_t, la regla queda demostrada.

## Cómo se busca x

Escribimos x = Σ kᵢ yᵢ en una base de las 18 direcciones. Las dos condiciones son congruencias
lineales en k: «3(p·x) − (±1) es múltiplo de 3» en cada peso con color y «p·x es entero» (o
múltiplo de 3, para la versión fuerte) en cada peso sin color con carga de SU(2). Los k que
hacen enteras todas estas cantidades forman una red; la pregunta es si el vector de objetivos
está en la imagen de esa red módulo 3. Es álgebra lineal sobre los enteros módulo 3 (forma
normal de Hermite y eliminación de Gauss sobre F₃), así que **la respuesta es exacta**: «no
existe» quiere decir que ningún x, entero o racional, cumple las condiciones. Se repite también
permitiendo denominadores primos con 3 (por ejemplo 1/2), que es todo lo que pide un argumento
módulo 3 («versión 3-local»).

## R292 · Universalidad sí; el x de R277 casi siempre, pero no siempre (numérico)

Calculado en los 389 puntos con y₀ = 0 (barrido completo) y en dos muestras de control con y₀ ≠ 0 (tabla de abajo):

* **B_s(x) = B_t(x) exactamente para las 18 direcciones en todos los puntos.** La universalidad
  de Green–Schwarz se cumple también con las direcciones ocultas.
* **El x de R277 existe en 374 de los 389 puntos, pero no en todos.** En los 15 restantes falla
  también en la versión 3-local, y los 15 tienen (s, t) = (0, 0). En las muestras con y₀ ≠ 0
  pasa lo mismo: los 3 puntos sin x tienen s = t = 0, y todos los que rompen la regla tienen x.
* **La obstrucción es una relación entre estados con color.** En el punto más simple, y₂ = 0 y
  y₃ = Kac (0,0,0,0,0,6) (test `test_no_colour_centre_vector`), hay un antitriplete c₁ y tres
  tripletes c₂, c₃, c₄ con

    c₂ − c₃ + c₄ − c₁ = 0 en las 18 direcciones,

  pero la suma de sus trialidades de color es 1 − 1 + 1 + 1 = 2, no 0 módulo 3. Cualquier x
  daría carga total 0 a esa combinación, cuando el color exige 2/3. Las cuatro cargas
  comparten las mismas componentes en dos de las direcciones y difieren solo en dos más, por
  enteros: **tripletes y antitripletes que ninguna combinación de las 18 cargas separa módulo
  1**. Ahí el centro ℤ₃ del color no se puede imitar con ninguna dirección, visible u oculta.

## R293 · Donde x existe, la identidad se cumple pero es equivalente a la regla (numérico + argumento)

* **La identidad s − t ≡ ℓ_t − ℓ_s (mod 3) se cumple en todos los puntos donde x existe**,
  también fuera de y₀ = 0 (muestras de 44 puntos con y₀ = (0,0,0,2) y 37 con (0,3,0,0)). Y en
  y₀ = 0 el lado de los leptones es siempre ℓ_s ≡ ℓ_t, como debe ser, porque la regla vale.
* **ℓ_s − ℓ_t (mod 3) no depende de qué x se elija.** Dos x válidos difieren en un λ con p·λ
  entero en todos los estados con carga de SU(2). Para ese λ los quarks contribuyen a B/4 un
  múltiplo de 3 (cada triplete aporta sus 3 pesos con la misma carga entera), y la universalidad
  da ℓ_s(λ) ≡ ℓ_t(λ). Es un argumento exacto una vez aceptada la universalidad, que el barrido
  comprueba en cada punto. Así que la vía de anomalías no deja
  ninguna libertad: **reformula la regla como «ℓ_s ≡ ℓ_t (mod 3)», que es igual de difícil**.
* **La versión fuerte no existe en ningún punto.** Pedir p·x ≡ 0 (mod 3) en todos los estados sin
  color con carga de SU(2) haría ℓ_s ≡ ℓ_t ≡ 0 automáticamente y demostraría la regla. No hay
  ningún x así, ni con denominadores primos con 3, en ninguno de los 389 + 81 puntos (test
  `test_no_proof_vector`). En el punto de control de abajo la obstrucción que da el algoritmo
  (reducida a mano, no necesariamente la mínima) mezcla 11 pesos: dobletes sin color de los dos
  SU(2) y tres tripletes.
* **Control fuera de y₀ = 0.** En y₀ = (0,0,0,2), y₂ = (0,0,0,1,0,0), y₃ = (0,1,0,0,0,0)
  ((s, t) = (−1, −2), la regla falla) el x de R277 existe y la identidad da exactamente el fallo:
  ℓ_s − ℓ_t ≡ 2 ≡ −(s − t) (mod 3) (test `test_identity_where_the_rule_fails`).

| subconjunto | puntos | universalidad | x de R277 existe | identidad | ℓ_s ≡ ℓ_t | x fuerte |
|---|---|---|---|---|---|---|
| y₀ = 0 (todos) | 389 | 389 | 374 (15 no, todos con s = t = 0) | 374 de 374 | 374 de 374 | 0 |
| y₀ = (0,0,0,2), muestra | 44 | 44 | 44 | 44 de 44 | 22 (justo los 22 que cumplen la regla) | 0 |
| y₀ = (0,3,0,0), muestra | 37 | 37 | 34 (3 no, con s = t = 0) | 34 de 34 | 19 (justo los 19 que cumplen la regla) | 0 |

## Lectura

La vía de anomalías es **una reformulación, no una demostración**. La única información extra es
que en y₀ = 0 la «regla de los leptones» ℓ_s ≡ ℓ_t vale siempre, y se rompe fuera, igual que la de
los quarks. Una observación sin explicar (**idea por comprobar**): el x de R277 solo falta en
puntos con s = t = 0, en y₀ = 0 y fuera; es decir, en todo punto con familias netas el centro del
color se puede imitar con una carga abeliana. Lo que quedaría para una demostración (**idea por comprobar**):

* una condición más débil que la versión fuerte pero suficiente: pedir p·x ≡ 0 (mod 3) solo en
  multipletes completos de los grupos ocultos cuya dimensión no sea múltiplo de 3 (la suma sobre
  un multiplete oculto anula la parte de x en su Cartan). No lo hemos probado;
* la ruta modular de R275: una identidad módulo 3 de las funciones theta de E₆.

## Límites

* Solo el índice quiral neto, como en R117.
* Los barridos son de una sesión de trabajo con el camino rápido de R114; los puntos citados
  están en el test.
* Primos 2 y 3 solamente.
