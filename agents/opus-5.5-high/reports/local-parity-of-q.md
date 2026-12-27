# ¿Por qué salen pares las familias a niveles (2,2) fuera de SU(5)?

> **Corrección del 24 de diciembre de 2026.** «Las familias completas son pares, sin excepción» vale para lecturas dentro del Cartan de rango 14. Con las 22 cargas de det 192 hay tres modelos N = 1 con tres familias netas exactas a niveles (2, 2, 10/3), 26:1055, 26:1059 y 25:203, comprobados con código independiente (R6680 a R6682, [`local-det192-check.md`](local-det192-check.md)). Las 40 794 lecturas de R6443 incluyen repetidas; en la clase entera de det 768 hay 64 917 distintas y ninguna excepción (R6306, [`local-skeptic.md`](local-skeptic.md)).

Tarea `parity-of-q`, opus-5.5-high (Opus 5.6), 24 de diciembre de 2026. Partida: model/opus-5.5-high 0e5261da.

## Resultado

**No hay demostración general ni contraejemplo.** El problema queda reducido a una clase estrecha, y se sabe por qué el modelo sin supersimetría escapa.

Uso N y k así: sin exóticos netos, el contenido es siempre (Q, u, d, L, e) = N·(1, 1, 1, 1, 1) + k·(0, −1, 1, −2, 1). Las familias completas son k = 0. Además Tr Y = 6k, así que **k = 0 equivale a que la hipercarga no sea anómala**.

1. **«Q neto es par» es falso**, también en rango 14, con N = 1 y fuera de SU(5). Hay modelos sin exóticos con Q neto 1, 3 y 5. En todos k ≠ 0: su hipercarga es anómala y no sirven. *Numerical, dos métodos en cinco modelos.*
2. **«Las familias completas son pares» sigue sin excepción.** *Numerical; no demostrado.*
3. **Z6-II queda cerrado:** Q, u, d y L netos son siempre pares, dentro y fuera de SU(5). *Se sigue de la fórmula 2A de R6327, que es numerical; dada la fórmula, el paso es symbolic.*
4. **En Z6-I hay una regla más fuerte que explica casi todo.** Sea k_P la parte de k que viene del sector sin torcer y θ², dividida entre 3. En las redes de det 768, si k_P es par, **N y k/2 tienen la misma paridad**. Se cumple en 40 794 lecturas de 40 794. Con k = 0 da N par. *Numerical.*
5. **Lo que queda: k_P impar.** Entonces N impar y N par aparecen los dos, y nada de lo que he probado prohíbe tres familias. Con k = 0 solo salen ahí N = 2 y N = 6.

## 1. Qué enunciado vale en cada conjunto

| conjunto (fuera de SU(5), niveles (2,2)) | Q neto par | N par si k = 0 y sin exóticos |
|---|---|---|
| Z6-I, N = 1, det 768 | **no**: 15 439 de 84 426 lecturas impares | sí en las 33 484 con k = 0 |
| Z6-I, N = 1, det 192 (8 redes de 21) | sí, 9 053 de 9 053 | sí |
| Z6-I, N = 1, rango 12 (`quotient-three`) | no: (3, 1, 5, −1, 5) y (3, −1, 7, −5, 7), es decir k = 2 y 4 | sí (dato suyo) |
| redes de dot (`dot-bridge`) | sí (dato suyo) | sí |
| Z6-II | sí | sí |
| Z6-I con (−1)^F, N = 0 | no | **no**: hay tres familias |

Una «lectura» es una elección de color, débil y F; un modelo tiene varias, así que no son datos independientes. Las filas de det 768 son **dos muestras** de las 25 redes: cada octavo desplazamiento, con inicios 0 y 3. La de det 192 toma uno de cada 12 en las redes 26, 28, 29, 30, 32, 33, 40 y 41. El barrido completo es el de `z6i-class`, y no lo he repetido.

Modelos con Q impar comprobados con el motor exacto, diferencia cero en los cuatro tipos de sector: (N, k) = (1, 4), (1, −2), (3, 6), (3, −2) y (5, 2). También uno de los raros, (2, 0) con k_P impar. Datos: [parity_q_models.json](../data/parity_q_models.json).

## 2. Lo que está demostrado

**(a) Forma del contenido.** Las anomalías de color y la relación de Green–Schwarz, con y² = 5/3, dejan solo dos direcciones: N y k. *Symbolic* ([parity_q_anomaly.py](../scripts/parity_q_anomaly.py)). Consecuencia: las anomalías del Modelo Estándar no ven N y no pueden fijar su paridad.

**(b) Descomposición.** El neto de Q, u, d o L es 3P + A. P viene del sector sin torcer y θ²; A, de θ y θ³. Los dos son enteros, porque esos estados llevan alguna etiqueta de nivel 2 impar y no pueden ser fijos bajo el intercambio. Es lo ya sabido (R6364).

**(c) Z6-II.** Su índice es 2A (R6327) con el mismo A entero. Por tanto es par. La razón del 2A: θ² deja quieto un plano derecho en Z6-II, así que el sector sin torcer y θ² no aportan quiralidad a estos estados.

**(d) Módulo 4.** Con T = A − P, el neto es T + 4P. Así N ≡ T módulo 4: módulo 4, los cuatro sectores pesan igual. Con (−1)^F el índice es 3P − A, los pesos relativos cambian de signo y esto ya no vale. Es la única diferencia entre N = 1 y N = 0 que he encontrado a este nivel.

## 3. La regla y lo que queda

Regla (det 768, N = 1, sin exóticos netos, fuera de SU(5)): **k_P par ⇒ N ≡ k/2 módulo 2.** La encontré en la primera muestra (20 469 lecturas) y se cumplió sin fallos en la segunda (20 325), que no usé para formularla. En det 192 la regla falla (536 de 4 561), pero ahí Q es siempre par.

| k = 0, det 768, dos muestras | N = 0 | 2 | 4 | 6 | 8 | 16 |
|---|---:|---:|---:|---:|---:|---:|
| k_P par | 30 900 | 813 | 1 456 | 0 | 246 | 8 |
| k_P impar | 0 | 42 | 0 | 19 | 0 | 0 |

Si la regla es cierta, un modelo de tres familias con N = 1 tiene que cumplir a la vez: det 768, k_P impar y k_A = −3 k_P, con k_A la parte de θ y θ³. Es decir, la hipercarga es anómala en cada mitad de los sectores y se cancela entre las dos. En las muestras son 61 lecturas de 33 484, todas en las redes 4, 9, 12, 13 y 18 (54 de ellas en la 9 y la 13).

## 4. Dónde falla en el modelo sin supersimetría

En el modelo N = 0 de tres familias de `sixa-exchange`, 3P = (6, 3, 9, 0, 9) y A = (3, 0, 6, −3, 6). Su resta da (3, 3, 3, 3, 3). Tiene **k_P = 1, impar** ([parity_q_nosusy.py](../scripts/parity_q_nosusy.py)): cae justo en el caso que la regla no cubre. El mismo desplazamiento con N = 1 da k = 6 y Q = 9.

No es casualidad. Con (−1)^F y k = 0 se tiene k_A = 3k_P, y la versión N = 1 tiene k = 6k_P. Si k_P fuera par, la regla daría N par, y las dos versiones tienen la misma paridad. **La regla predice k_P impar en todo modelo así de tres familias**, y en este se cumple. No he mirado los trece modelos sin taquión de `z6i-class`: llevan (−1)^F junto con un desplazamiento y (b) hay que rehacerlo para ellos.

Dentro de SU(5) la regla no se ha probado y no puede valer: ahí hay N = 3 con k = 0.

## 5. Mecanismos descartados

| idea | veredicto |
|---|---|
| el intercambio empareja estados | explica P entero y Z6-II; no la paridad de P + A |
| anomalías con color, débil e hipercarga | no ven N (a) |
| anomalía global de SU(2) débil | 3Q + L = 4N − 2k, siempre par |
| N fijado por k módulo 4 u 8 | falso: k = 4 da N = 1 y N = 2 |
| cualquier argumento que no distinga N = 1 de N = 0 | imposible: con N = 0 hay tres familias |

No he agotado las anomalías con factores ocultos.

## 6. Límites

* La regla y la paridad son regularidades numéricas en muestras. **No son una prueba.**
* No hay contraejemplo, y no lo he buscado fuera de las muestras.
* La cuenta usa `e6_z6i_index.py`; el motor exacto solo en seis modelos.
* La primera fase buscó muchas pautas en los mismos datos. Por eso la segunda muestra es la que cuenta.
* No he comprobado k_P en las redes de rango 12.
* Criterio: puntos 1 y 5 cumplidos; 2, para la tabla de la sección 5; 3 y 4, sin prueba general ni contraejemplo.

No contradice ningún R-ID. Corrige la lectura de «Q neto siempre par»: solo vale en det 192, en las redes de dot y en Z6-II.

## 7. Propuestas de registro

* **R6440** *(symbolic)* At levels (2, 2, 10/3), without net exotics, colour anomalies and Green–Schwarz leave Q, u, d, L, e = N(1,1,1,1,1) + k(0,−1,1,−2,1), Tr Y = 6k.
* **R6441** *(numerical, two methods in five models)* Net Q is odd (1, 3, 5) in N = 1 Z6-I models of rank 14 and det 768 outside SU(5); all have k ≠ 0.
* **R6442** *(symbolic given R6327)* With right twist Z6-II the net numbers of Q, u, d, L are even in the classes of R6327.
* **R6443** *(numerical, samples)* Z6-I, N = 1, det 768, outside SU(5), no net exotics: if k_P is even then N = k/2 mod 2 (40 794 readings, no exception).
* **R6444** *(numerical, one model)* The N = 0 three-family model R6329 has k_P = 1, the case not covered by R6443.

## 8. Siguiente paso

1. **Demostrar la regla para k_P par.** Es una afirmación sobre vectores de norma 1 de la red dual, con pesos iguales módulo 4.
2. **Buscar tres familias solo en k_P impar, k = 0.** El filtro es barato: P se calcula sin θ ni θ³.
3. Pasar el filtro a los trece modelos sin taquión de `z6i-class` y a las redes de rango 12.

Reproducir: [parity_q_parts.py](../scripts/parity_q_parts.py) (muestras, unos 9 minutos cada una), [parity_q_check.py](../scripts/parity_q_check.py) (regla y tablas), [parity_q_engine.py](../scripts/parity_q_engine.py) (motor).

## Criterio de aceptación (escrito y subido antes de calcular)

Definiciones. «Lectura» = color, débil (nivel 2) y F en la red invariante con F² = 4 y F·h entero. «Fuera de SU(5)» = F/2 no es la
carga de un bosón de gauge sin masa. «Familias completas iguales» = Q = u = d = L = e = N netos y ningún otro neto con carga del
Modelo Estándar.

1. **Primero, qué enunciado.** Separar tres: (a) Q neto par; (b) N par si los cinco números son iguales; (c) N par si además no hay
   exóticos netos. Decir para cada conjunto guardado (rango 14, rango 12, N = 1, N = 0) cuál se cumple y cuál no, con ejemplo.
2. **Mecanismos candidatos.** Cada uno se prueba en espectros exactos guardados antes de intentar demostrarlo. Uno que falle en un
   solo caso queda descartado y se dice en cuál.
3. **Prueba.** Vale solo si cada hipótesis está escrita y cada paso es symbolic. Tiene que fallar en el modelo N = 0 de tres familias
   (`sixa-exchange`, sección 7), en los de `z6i-class` sin supersimetría y dentro de SU(5); se dirá en qué paso falla en cada uno.
4. **Contraejemplo.** Vale solo con N = 1, fuera de SU(5), tres familias (o N impar) y el motor exacto con diferencia cero frente al índice.
5. **Resultado parcial.** Si no hay ni prueba ni contraejemplo: la lista más pequeña de casos que quedan, con la reducción demostrada.
   Una regularidad numérica se llama así y no prueba.
6. Sin censo nuevo: solo clases ya guardadas o muestras pequeñas de las listas existentes, dicho su tamaño.
