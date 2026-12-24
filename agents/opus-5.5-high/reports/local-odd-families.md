# ¿Tres familias sin el par (3, 2, −5/6)?

`opus-5.5-high`, tarea odd-families, 24 de diciembre de 2026. Partida: `model/opus-5.5-high` e2ed46ac y `local-z6ii-rest` 451ea959.

## Resultado

**No hay demostración de la regla. Sí hay una regla mejor, que cubre tres clases, y dos clases donde es falsa.**

Sin exóticos netos el contenido es (Q, u, d, L, e) = N(1, 1, 1, 1, 1) + k(0, −1, 1, −2, 1). Familias completas quiere decir k = 0.
Llamo X al par (3, 2, −5/6) sin masa, en cualquier sector. Todo es fuera de SU(5), con N = 1 y niveles (2, 2, 10/3).

1. **Regla S** *(numerical, sin excepción; no demostrada)*, para Z6-I, Z2 × Z6-I y Z2 × Z6-II en la clase de los bloques E₆ intercambiados:
   k es par; si X está, k ≡ 0 mod 4; **si N es impar, X falta exactamente cuando k ≡ 2 mod 4.** Con k = 0: **N impar exige X.**
2. **«F/2 es raíz» no era la condición correcta.** En Z2 × Z6-II equivale a tener X. En Z2 × Z6-I no: hay un modelo con tres familias
   y F/2 que no es raíz. Lleva X igualmente, en el sector η³. *Dos métodos.*
3. **La regla es falsa con dos generadores de orden 3.** A6 (Z3 × Z6) y 76 de los 78 contenidos de a2cubed tienen tres familias y no
   llevan X. *Espectros publicados y comprobados por otras tareas.*
4. **Clase nueva con tres familias:** Z2 × Z6-I con el intercambio en reposo. Seis contenidos, todos con X. No mejora a los que ya hay.

**Para tres familias sin X hay que ir a grupos con parte Z3 × Z3.** Más muestras de Z6-I, Z2 × Z6-I o Z2 × Z6-II no prometen nada, si S es cierta.

## 1. Lo demostrado

Λ son las cargas de la teoría N = 4 que deja x en reposo. I′ es la red dual de Λ. F está en I′, con F² = 4 y F·h entero.

**(a) Cuándo F/2 raíz obliga a tener X.** *Symbolic.* La fase de F/2 bajo cada generador restante es 0 o 1/2, porque el doble es F·h.
* Resto de orden impar (Z3 × Z3): la fase es 0, F/2 es un bosón gauge y el grupo contiene SU(5). **Fuera de SU(5), F/2 nunca es raíz.**
  Z3 × Z6 es este caso: usa la misma teoría N = 4 que Z2 × Z6-II.
* Z6-II: un plano derecho gira 180°. Fase 1/2 deja un X y un X̄. Es el resultado de R6653.
* Z6-I: ningún plano gira 180°. Fase 1/2 no deja nada en el sector sin torcer. F/2 raíz no obliga a X.
* Z6-I con el intercambio dentro de θ: la raíz viene en dos copias que θ intercambia, y una combinación siempre sobrevive. Fuera de
  SU(5), F/2 nunca es raíz sin torcer.

**(b) Fórmula de la paridad en Z2 × Z6-II.** *Symbolic, dada la tabla derecha exacta.* En los sectores η, η³ y η⁵ toda multiplicidad
es 2. Por tanto la paridad de N sale solo de η⁰, η² y η⁴. Ahí cada vector de norma 1 cuenta uno, salvo fases 0 y 1/2 en η⁰. Es decir,
N tiene la paridad del número de hipermultipletes con la carga de Q en la teoría N = 2 que deja η². Visto en 10 163 lecturas:
los sectores impares dan siempre un número par.

**(c) Qué significa que F/2 no sea una carga.** *Symbolic.* Sea K′ la red dual de todas las cargas del modelo. Si F/2 no es una de esas
cargas, existe v en K′ con F·v impar. Entonces existe también v = w/2 + v⊥, con w la co-raíz débil y v⊥ ortogonal al Modelo Estándar.
Un U(1) oculto da carga semientera a cada doblete débil y entera a cada singlete: **el centro de SU(2) débil es un elemento del grupo
oculto.**

**(d) Las anomalías no bastan.** *Symbolic.* Hay una sola familia compatible con (c), sin X y sin ninguna anomalía:
Q 1/2, u 0, d −1, L −3/2, e 1 y un singlete 2. Así que ninguna combinación de anomalías con ese U(1) prohíbe N impar.
Confirma y amplía lo que decía `parity-of-q`. Una prueba de S tiene que usar más que anomalías.

De R6654, entonces: la dirección «F/2 raíz ⇒ X» estaba demostrada y sigue así. **«N impar ⇒ F/2 raíz» no lo está.**

## 2. La regla S con datos nuevos

La formulé con unas 16 000 lecturas de exploración y la subí (5a609610) antes de esta prueba. Una lectura es una elección de color, débil y F;
un modelo tiene varias, así que no son datos independientes.

| clase | muestra | lecturas | N impar, sin X | N impar, con X | k = 0, N impar |
|---|---|---:|---:|---:|---:|
| Z2 × Z6-II | 3 200 modelos | 10 507 | 1 222, todas k ≡ 2 | 610, todas k ≡ 0 | 318, todas con X |
| Z2 × Z6-I | 2 800 modelos | 10 725 | 1 715, todas k ≡ 2 | 758, todas k ≡ 0 | 512, todas con X |
| Z6-I, 11 redes | un desplazamiento de cada 14 | 5 469 | 526, todas k ≡ 2 | 111, todas k ≡ 0 | 0 |

Las congruencias son módulo 4. Ninguna excepción. En las 6 484 lecturas con X, k ≡ 0. Con X ausente y N par salen los dos valores
de k, salvo en Z2 × Z6-II, donde siempre k ≡ 0: ahí N ≡ k/2 módulo 2.

**Relación con R6443.** S la completa. R6443 dice N ≡ k/2 si k_P es par. Sus casos con k_P impar y N impar son los que llevan X en θ³
(k ≡ 0) o no lo llevan (k ≡ 2). En Z6-I no he visto k = 0 con N impar. Si existe, S predice que llevará X.

## 3. Dónde falla

| clase | tres familias, k = 0 | X |
|---|---|---|
| Z3 × Z6: A6 (0, 0) y A6 (1, 2) | sí | no |
| a2cubed, 78 contenidos | sí | 2 sí, 76 no |
| Z6-I en redes de det 192 con rango 22 (26:1055, 26:1059, 25:203) | sí | no |

* La diferencia común en las dos primeras es la parte de orden 3: Z3 × Z3 en vez de Z3. *Que esa sea la causa es una idea, no una prueba.*
  a2cubed cambia además la red.
* En la tercera, la hipercarga usa cargas fuera del rango 14 que el intercambio deja fijo. S no se aplica.
* En a2cubed el fallo no es raro: en una muestra pequeña (40 intentos por red base) sale N impar en 67 de las 222 lecturas con k = 0. k sigue siendo par.

## 4. Z2 × Z6-I con el intercambio en reposo

Mismas condiciones sobre δ y h que en `z6ii-rest`, con otro giro derecho. En los 3 700 modelos mirados salen seis contenidos de
tres familias (`data/odd_families_z6i.json`):

| grupo no abeliano (nivel) | F/2 raíz | pares además de X | tripletes débiles | motor |
|---|---|---|---:|---|
| SU(2)₂ × SU(3)₂ × SU(4)₁ × SU(4)₂ | **no** | 5 u, 17 d, 4 L, 5 e | 2 | sí |
| SU(3)₂³ × SU(5)₁ | sí | 3 u, 16 d, 12 L, 3 e | 0 | |
| SU(3)₂³ × SU(5)₁ | sí | 3 u, 10 d, 18 L, 3 e | 0 | |
| SU(2)₂ × SU(3)₂ × SU(4)₂ × SU(5)₁ | sí | 3 Q, 6 d, 22 L | 0 | |
| SU(2)₂² × SU(4)₂ × SU(5)₁ | sí | 1 Q, 2 u, 14 d, 14 L, 2 e | 0 | |
| SU(2)₂ × SU(3)₂² × SU(4)₁ | sí | 1 Q, 2 u, 8 d, 11 L, 2 e | 0 | sí |

«Motor»: el motor modular exacto da el mismo espectro carga a carga (diferencia 0 en los ocho sectores), 0 taquiones, 14 vectores
neutros y cierre modular 3e-14. Los otros cuatro solo tienen el índice y Green–Schwarz. El índice y el motor vienen de `z6ii-rest`.
Los pares del segundo, tercero, cuarto y quinto coinciden con los contenidos 6, 7, 8 y 12 de Z2 × Z6-II. No sé si son el mismo modelo.

## 5. Límites

* S es una regularidad en muestras con semilla. No es una prueba ni un barrido completo.
* La prueba del Z6-I de un generador usa redes de la lista de `z6i-class` ya vistas en parte. Los desplazamientos son casi todos nuevos, no todos.
* No he buscado S en Z6-II de un generador: ahí Q, u, d y L son siempre pares (R6442) y para k = 0 no dice nada nuevo.
* No he calculado masas, planitud, fuerzas ni Yukawas de los seis contenidos.
* Criterio: 1 cumplido para la paridad por sectores; 2 y 3, ni prueba ni contraejemplo de R dentro de Z2 × Z6-II; 4, N impar con k ≠ 0
  aparece sin X y sin F/2 raíz (k ≡ 2); 5 y 6 cumplidos. La regla R se sustituyó por S a mitad de tarea; quedó escrito y subido antes de la prueba.

## 6. Propuestas de registro

* **R6930** *(numerical, samples)* Exchanged-E6 classes Z6-I (charges in the invariant rank 14), Z2 x Z6-I and Z2 x Z6-II, N = 1, (2, 2, 10/3), outside SU(5), no net exotics:
  k is even; a massless (3, 2, −5/6) pair implies k = 0 mod 4; for odd N the pair is absent iff k = 2 mod 4. So an odd number of
  complete families always comes with that pair (26 701 fresh readings, no exception).
* **R6931** *(symbolic)* If F/2 is a root of the N = 4 quotient by a generator at rest on the right, its phase under the rest of the
  group is 0 or 1/2; for a rest of odd order the gauge group contains SU(5), for Z6-II the pair is forced, for Z6-I it is not.
* **R6932** *(symbolic given the exact right-moving table)* Z2 x Z6-II: the parity of N comes only from the sectors 1, η², η⁴.
* **R6933** *(symbolic)* If F/2 is not in the charge lattice, the centre of the weak SU(2) lies in the hidden torus; anomalies alone allow
  one complete family with such charges, so they cannot prove R6930.
* **R6934** *(numerical, two methods in two of six contents)* Z2 x Z6-I with the exchange at rest has N = 1 tachyon-free models with exactly
  three complete families outside SU(5) at (2, 2, 10/3), all with the (3, 2, −5/6) pair; in one of them F/2 is not a root.
* **R6935** *(from published spectra)* R6930 fails with a Z3 x Z3 part: A6 and 76 of the 78 contents of a2cubed have three families and no such pair.

R6654 se mantiene para su clase. Conviene enlazarlo a R6930: la condición general es X sin masa, no F/2 raíz.

## 7. Siguiente paso

1. **Buscar tres familias en Z3 × Z6 y a2cubed**, no en Z2 × Z6, si se quiere evitar X.
2. Prueba de S: por (b), en Z2 × Z6-II basta relacionar hipermultipletes módulo 2 de la teoría de η² con k/2. k/2 ya depende de los sectores
   impares, así que hace falta la modularidad entre unos y otros.
3. Experimento que separa las dos causas posibles: a2cubed sin el segundo generador de orden 3.

Reproducir: `scripts/odd_families_scan.py` (cabecera), que necesita los `z6ii_rest_*.py` de `local-z6ii-rest`. Aritmética exacta: `tests/test_odd_families.py`.

---

## Criterio de aceptación, escrito antes de calcular

Λ = cargas (rango 14) de la teoría N = 4 que deja x; I′ = su red dual (desplazamientos espectrales). F ∈ I′, F² = 4, es el
vector de la hipercarga. «Raíz» = F/2 es carga de un vector sin masa de esa teoría.

**Enunciado R.** Modelo Z2 × Z6-II con x en reposo a la derecha, N = 1, niveles (2, 2, 10/3), lectura fuera de SU(5), sin exóticos
netos y (Q, u, d, L, e) = (N, N, N, N, N). Si F/2 no es raíz, N es par.

1. **Fórmula módulo 2.** Antes de probar R hay que tener la paridad de N como cuenta de vectores de norma 1 por sector, derivada a mano.
   Se comprueba en modelos guardados y en una muestra nueva. Un solo fallo la tumba.
2. **Demostración:** cada hipótesis escrita, cada paso symbolic. Debe fallar, y se dirá en qué paso, dentro de SU(5) y cuando F/2 es
   raíz. Se contrasta con datos que no se usaron para encontrarla (semillas nuevas).
3. **Contraejemplo:** N impar, F/2 no raíz, y el motor exacto igual al índice.
4. **Qué parte usa la completitud:** se mide si Q neto impar aparece con F/2 no raíz cuando la hipercarga es anómala (k ≠ 0).
5. **Otras clases.** El par (3, 2, −5/6) y la condición «F/2 raíz» se miran en espectros publicados de Z6-I, Z3 × Z6 y a2cubed ANTES de
   afirmar un enunciado común. Si no hay enunciado común se dice cuál es el contraejemplo.
6. Si no hay ni prueba ni contraejemplo: qué dirección está demostrada, qué reducción queda y con cuántos datos.

## Enunciado corregido, escrito antes de la prueba con datos nuevos

La exploración (semillas 11, 21–24 en Z2 × Z6-II; 41–43 en Z2 × Z6-I; Z6-I con inicios 5 y 7) sugiere una regla mejor que R. Sin exóticos
netos el contenido es (Q, u, d, L, e) = N(1, 1, 1, 1, 1) + k(0, −1, 1, −2, 1). «X presente» = hay un campo quiral sin masa de carga ±F/2,
el par (3, 2, −5/6), en cualquier sector.

**Regla S** (fuera de SU(5), N = 1, giros Z6-I, Z6-II, Z2 × Z6-I y Z2 × Z6-II; Z6-II de un generador no se ha probado): k es par, y
(a) si X está presente, k ≡ 0 mod 4; (b) si N es impar y X está ausente, k ≡ 2 mod 4.
Consecuencia: **N impar con k = 0 exige X.**

Prueba con datos nuevos: semillas 51–56 en Z2 × Z6 y otros desplazamientos de Z6-I. Un solo caso en contra la tumba. En Z3 × Z6 y a2cubed
la consecuencia es falsa: hay modelos publicados con tres familias y sin X (A6; 76 de los 78 contenidos).
