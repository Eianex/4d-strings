# R310–R314 · La forma 1⁵2⁵3¹6¹ no vive en 6D, los espectros de 4D y tres formas abiertas menos

Registros R310–R314. Autor `opus-5.5-high`, 16 de diciembre de 2026. Continúa
[core-9.md](core-9.md) (R250–R254, R302). Los métodos de espectro son los de
[rootless-spectrum.md](rootless-spectrum.md) (R195) y [verify-h4.md](verify-h4.md) (R265–R267). Solo
usamos los primos 2 y 3. Código: [`src/strings4d/core_eleven.py`](../src/strings4d/core_eleven.py);
pruebas: [`tests/test_core_eleven.py`](../tests/test_core_eleven.py) (11 pruebas, unos 40 s). Todo
es exacto salvo las trazas modulares, que son numéricas (error < 0,005) y dan enteros.

## Respuesta corta

1. **1⁵2⁵3¹6¹ no tiene modelo sin raíces en D = 6 con el giro del T⁴** (R310). El bloque
   invariante B1 tendría que ser una red de rango 8, det 576 y discriminante 𝔽₂⁶ ⊕ 𝔽₃². Hay
   exactamente 5 redes así, en dos géneros, y **las cinco tienen raíces**.
2. **Consecuencia** (R311): en D = 6 la única forma sin raíces es 6A, **con P1 o sin P1**. Así,
   «sin raíces + giro del T⁴ (que lleva C) + H3 + H4⁺ ⇒ D = 4» vale para toda forma
   generalizada **sin necesidad de P1**. Sigue siendo una deducción a partir de una elección
   (H4⁺), no un mecanismo nuevo.
3. **Espectros en 4D** (R312), en un punto genérico de los módulos, para los 11 modelos de R253.
   Los tres que se pedían:

   | forma | P1 | n_V | n_H | hipers por sector (sin torcer, θ, θ², θ³) |
   |---|---|---|---|---|
   | 1⁷2⁻⁵3⁻⁵6⁷ (equilibrada) | ✔ | **3** | **76** | 7 + 7 + 41 + 21 |
   | 1⁵2⁻⁴3¹6⁴ | ✔ | 5 | 42 | 4 + 4 + 14 + 20 |
   | 1⁴2¹3⁻⁴6⁵ | ✔ | 5 | 252 | 5 + 40 + 119 + 88 |

   La forma equilibrada da el espectro más pequeño en vectores (n_V = 3, como el modelo «STU»), y
   su red invariante A2(−1) ⊕ A2(2) es **anisótropa**: no tiene ningún vector de norma 0. El modelo
   no se puede descompactificar a 5D ni a 6D. Es genuinamente de cuatro dimensiones.
4. **Tres formas abiertas de D = 4 quedan excluidas** (R313): 1⁸2⁻¹6³, 1¹2⁻²3⁻³6⁶ y 1⁻⁸2⁷6³. La
   tabla de D = 4 (giro del T⁴) pasa a 11 construidas, 7 excluidas y 5 abiertas.
5. **Lo que sigue abierto** (R314): cinco formas de D = 4, ninguna con P1, y las dos de Z6-II.

| Registro | Contenido | Confianza |
|---|---|---|
| R310 | 1⁵2⁵3¹6¹ no tiene modelo sin raíces en D = 6 (giro del T⁴). El B1 obligado (rango 8, det 576, 𝔽₂⁶ par ⊕ 𝔽₃²) corresponde, reescalando en 2, a redes pares de rango 8 y det 36: dos géneros, 2 + 3 clases, cerrados bajo todos los 5-vecinos. Las cinco B1 tienen raíces | comprobado por código + literatura (Kneser, Nikulin, Milgram) |
| R311 | En D = 6 la única forma sin raíces (giro del T⁴) es 6A. Sin raíces + C(T⁴) + H3 + H4⁺ ⇒ D = 4 para toda forma, sin P1 | deducción exacta a partir de R252, R253 y R310 |
| R312 | Espectros N = 2 en 4D (n_V, n_H) de los 11 modelos de R253; R220 se reproduce (7, 80). La forma equilibrada da (3, 76) y tiene la red invariante anisótropa | comprobado por código |
| R313 | 1⁸2⁻¹6³, 1¹2⁻²3⁻³6⁶ y 1⁻⁸2⁷6³ no tienen modelo sin raíces en D = 4 (giro del T⁴) | comprobado por código + literatura |
| R314 | Quedan abiertas 5 formas de D = 4 (T⁴) y 2 de Z6-II; reducciones y lo que falta | estado del problema |

## 1. Lo básico

**Las piezas** (como en core-9). Un giro g de orden 6 actúa sobre la red de Narain
Γ^{26−D, 10−D}. La red se reparte en cuatro bloques según los autovalores de g: B1 (autovalor 1),
B2 (autovalor −1), B3 (las raíces cúbicas ω, ω²) y B6 (las raíces sextas primitivas). Los bloques
solo se pegan entre sí por sus **grupos discriminantes** (el «sobrante» L*/L de cada bloque).
Esos grupos son elementales: todos sus elementos tienen orden 2 o 3. Un bloque sin parte derecha
es **rígido**, y «sin raíces» quiere decir que los bloques rígidos no tienen vectores de norma 2.
Con el giro del T⁴, en D = 4 son rígidos B2 y B3. En D = 6 también lo es B1.

**El género.** Dos redes pares están en el mismo género si tienen la misma signatura y la misma
forma discriminante (Nikulin 1980, 1.9.4; literatura). Las formas elementales sobre 𝔽₂ (pares) y
sobre 𝔽₃ quedan fijadas por su dimensión y por un número módulo 8, el **índice de Gauss**. Ese
índice es la fase de la suma de Gauss: γ = |G|^{−1/2} Σ_x e^{πi q(x)} = e^{2πik/8}. Ejemplo: A2
tiene discriminante ℤ/3 con q = 2/3, y (1 + 2e^{2πi/3})/√3 = i, así que k = 2. La **fórmula de
Milgram** dice que la signatura (positivos menos negativos) es la suma de los índices, módulo 8.

**Clases y vecinos de Kneser.** Un género contiene un número finito de redes distintas, sus
**clases**. Para listarlas se usan los p-vecinos de Kneser (p primo que no divide al det). Se
toma un vector v de L con v·v ≡ 0 (mod 2p²) y se cambia L por L_v + ℤ v/p, donde
L_v = {x ∈ L : x·v ≡ 0 mod p}. La red nueva es del mismo género. Si al aplicar esto a cada clase
con **todos** los v posibles (uno por recta isótropa de L/pL) no sale ninguna clase nueva, la
lista está cerrada. Cuando el género tiene un solo género espinorial, la lista está completa
(Kneser; Conway y Sloane, SPLAG cap. 15; literatura, no releído). Con det 36, 243 y rangos ≥ 3,
el criterio de SPLAG (el det no es divisible por k^{n(n−1)/2} con k no cuadrado) da un solo
género espinorial. Las isometrías se deciden de forma exacta con PARI (`qfisom`, `qfauto`). Como
control, se cumple siempre la reciprocidad de Kneser: N_ij/|Aut_i| = N_ji/|Aut_j|, donde N_ij es
el número de vecinos de la clase i que caen en la clase j.

## 2. R310: 1⁵2⁵3¹6¹ no vive en 6D

**Qué pide la forma.** Los autovalores de g sobre los 24 bosones izquierdos aparecen
a = (12, 6, 2, 1) veces (1, −1, ω y ζ₆; comprobación: 12 + 6 + 2·2 + 2·1 = 24). En D = 6 hay
4 transversas fijas, así que B1 tiene rango 12 − 4 = 8 y es rígido. R252 (`glue_options`) solo
deja los pegados (x, y) = (6, 2): B1 tiene det 2⁶·3² = 576 y discriminante 𝔽₂⁶ ⊕ 𝔽₃². Además
la parte 𝔽₂⁶ es **par**: q(x) es entero en ella. Esto lo impone el ajuste de niveles de los
momentos en el sector θ.

**El truco: reescalar en 2.** Sea L₂^# = {v ∈ L* : 2v ∈ L}. Es la red L más las clases de
orden 2 de su discriminante. Definimos K = L₂^#(2), la misma red con el producto escalar
multiplicado por 2. Sus propiedades:

* det K = 2⁸ · 576 / 2¹² = 36. Explicación: añadir las 2⁶ clases divide el det por (2⁶)² = 2¹²,
  y multiplicar las normas por 2 en rango 8 lo multiplica por 2⁸.
* K es par. Su discriminante es 𝔽₂² (par) ⊕ 𝔽₃², con los mismos índices de Gauss que L.
* La operación es una involución: L = K₂^#(2).
* Un vector de norma 2 en L es un vector de norma 1 en K₂^#. Así que «L sin raíces» quiere decir
  «K₂^# sin vectores de norma 1».

**Los géneros.** Por Milgram, la signatura 8 ≡ 0 tiene que ser la suma de los índices de la
parte 𝔽₂ (0 o 4) y de la parte 𝔽₃² (0 o 4). Solo caben (0, 0) y (4, 4). Hay dos géneros:

| género (k₂, k₃) | semilla | clases | |Aut| | raíces de L = K₂^#(2) |
|---|---|---|---|---|
| (0, 0) | subred de índice 2 de E6 ⊕ A2 | 2 | 23040, 92160 | 4, 10 |
| (4, 4) | A2 ⊕ A2 ⊕ D4 | 3 | 331776, 368640, 1244160 | 24, 12, 6 |

Las raíces se cuentan con su signo (±v cuentan dos). La lista está cerrada: los 19656 5-vecinos de
cada clase (uno por recta isótropa de K/5K) caen todos en clases ya conocidas, y la reciprocidad
se cumple; por ejemplo, 3168/23040 = 12672/92160 = 0,1375. **Ninguna de las cinco B1 posibles
carece de raíces**, así que la forma no se realiza sin raíces en D = 6. Esto confirma la
sospecha de core-9 (los sobre-retículos de D4(3) ⊕ A2(2)² y de A2(2)⁴ tenían raíces) y la
convierte en una demostración.

Confianza: **comprobado por código** (`test_r310_*`). La enumeración la hizo PARI en un
cálculo de borrador de unos 4 minutos (`kneser_closure`, que necesita `cypari2`). Las pruebas
comprueban las cinco redes, sus invariantes, las raíces y la reciprocidad, sin PARI. Que la lista
cerrada sea todo el género es literatura (Kneser, un solo género espinorial).

## 3. R311: en 6D solo queda 6A

R252 y R253 dejaban en D = 6 (giro del T⁴) a 6A construida y a 1⁵2⁵3¹6¹ abierta. R310 cierra
la segunda. Por tanto:

> En D = 6, con el giro del T⁴ y un padre sin raíces, **6A es la única forma**, con P1 o sin él.

6A tiene traza interna m₁ − (D − 2) = 2 − 4 = −2 < 0, y D = 5 queda fuera por H3. Así que el
teorema de R254 pierde una hipótesis:

> **Sin raíces + C(T⁴) + H3 + H4⁺ ⇒ D = 4**, para toda forma generalizada de orden 6.

Con la igualdad A2 (m₁ = D − 2) sale 6A en D = 4 y nada más (R254). El recíproco sigue fallando:
R220 vive en 4D con traza −1. Matiz honesto: esto refuerza una deducción, no explica por qué D = 4.
H4⁺ sigue siendo una elección. La unicidad sale en D = 6, y ahora es más fuerte, porque ya no
necesita P1.

Confianza: **deducción exacta** a partir de R252, R253 y R310 (`test_r311_6d_has_only_6a`).

## 4. R312: los espectros de 4D

**El método.** Es el de R265, generalizado a cualquier forma.

* **Trazas.** Z(k, l) es la suma, sobre el sector torcido por g^k, de los estados pesados con
  su fase bajo g^l. Los estados invariantes por g son la media (1/6) Σ_l Z(k, l). Cuando
  mcd(k, l, 6) = 1, Z(k, l) es la imagen de Z(0, 1) por una transformación modular γ:
  Z(0, 1)(γτ) = Z((0, 1)γ)(τ).
* **Las tres piezas de Z(0, 1)**, cada una con su transformación:
  * la izquierda es el producto eta de la forma, 1/∏_d η(dτ)^{m_d}, con peso −a₁/2 (porque
    Σ m_d = a₁);
  * la derecha es el giro del T⁴ con funciones theta de característica, igual para todos los
    modelos;
  * la red invariante B1 entra con el elemento ρ(γ)₀₀ de la **representación de Weil** de su
    forma discriminante: ρ(T) multiplica e_μ por e^{πi q(μ)}, y ρ(S) es la matriz
    e^{−2πi σ/8} e^{−2πi b(μ,ν)}/√|D|, con σ = signatura de B1. En un punto genérico solo el
    momento 0 da estados sin masa, y esa es la contribución.
* **Lo que no está en la órbita de Z(0, 1)**, es decir Z(k, 0) con k = 1, 2, 3, se cuenta
  directamente. Es la degeneración D_k de Narain, Sarmadi y Vafa, por los estados izquierdos sin
  masa (osciladores torcidos y momentos solo izquierdos de Γ^{g^k}), por los 2 estados derechos
  de NS.
* **Proyección**, como en R195. En θ y θ⁵ sobrevive todo, porque g = e^{2πi(L₀ − L̄₀)}. En θ²
  quedan (N₀ + Z(2, 3))/2 estados. En θ³ quedan (2N₀ + 4Z(3, 1))/6. Cada 4 escalares reales forman
  un hipermultiplete. En el sector sin torcer hay a₆ hipermultipletes (los osciladores Φ₆ con los
  ψ derechos girados) y n_V = a₁ − 1 vectoriales: las a₁ − 2 corrientes fijas, más el par
  derecho del T², menos el gravifotón, más S.

**Controles.** (1) R220 se reproduce exactamente: trazas 24, 6 y −8, y (n_V, n_H) = (7, 80). (2) En
los 11 modelos, el valor modular de Z(1, 0) coincide con el conteo directo del sector θ. Son dos
cálculos independientes: uno por la representación de Weil y las funciones eta, el otro por la red
y los osciladores. (3) Todas las multiplicidades son enteras. (4) Z(1, 1) = Z(1, 0), Z(2, 1) = Z(2, 3)
y Z(3, 2) = Z(3, 1), como pide T.

**Resultado** (punto genérico; sectores: sin torcer, θ ⊕ θ⁵, θ² ⊕ θ⁴, θ³):

| forma | P1 | D₁, D₂, D₃ | Z(2,3) | Z(3,1) | n_V | n_H | por sector |
|---|---|---|---|---|---|---|---|
| 6A = 1²2²3²6² | ✔ | 18, 9, 2 | −36 | 8 | 7 | 248 | 2 + 36 + 126 + 84 |
| 1¹2⁷3⁻³6³ (R220) | ✔ | 4, 1, 128 | 6 | −8 | 7 | 80 | 3 + 12 + 45 + 20 |
| 1⁵2⁻⁴3¹6⁴ | ✔ | 1, 27, 8 | 2 | 8 | 5 | 42 | 4 + 4 + 14 + 20 |
| 1⁴2¹3⁻⁴6⁵ | ✔ | 8, 3, 512 | 8 | 16 | 5 | 252 | 5 + 40 + 119 + 88 |
| **1⁷2⁻⁵3⁻⁵6⁷** | ✔ | 1, 81, 128 | 2 | −2 | **3** | **76** | 7 + 7 + 41 + 21 |
| 1⁵2⁵3¹6¹ | | 1, 3, 2 | 6 | −10 | 11 | 24 | 1 + 3 + 15 + 5 |
| 1¹¹2²3⁻¹6² | | 1, 3, 8 | 2 | −4 | 13 | 62 | 2 + 10 + 32 + 18 |
| 1¹⁷2⁻¹3⁻³6³ | | 1, 9, 32 | 6 | 2 | 15 | 136 | 3 + 21 + 69 + 43 |
| 1⁻²2⁴3⁻²6⁴ | | 8, 1, 128 | 4 | 16 | 3 | 76 | 4 + 8 + 40 + 24 |
| 1¹⁰2⁻²3⁻⁶6⁶ | | 2, 9, 512 | 12 | 4 | 7 | 272 | 6 + 42 + 138 + 86 |
| 1¹³2⁻⁸3⁻⁷6⁸ | | 1, 243, 512 | 2 | −2 | 5 | 252 | 8 + 37 + 122 + 85 |

Un ejemplo hecho a mano, 1⁷2⁻⁵3⁻⁵6⁷, sector θ³:

* El vacío izquierdo es E_L = −(1/24)(7 − 5·1/2 − 5·9/3 + 7·9/6) = −(1/24)(7 − 2,5 − 15 + 10,5)
  = 0.
* El único estado sin masa es el vacío, con degeneración D₃ = 128 y momento 0, y no hay más
  momentos (E_L = 0). N₀ = 2 · 128 = 256.
* Invariantes: (2·256 + 4·(−2))/6 = 504/6 = 84. Hipermultipletes: 84/4 = 21.

**Lo que dice la tabla.**

* **La forma equilibrada 1⁷2⁻⁵3⁻⁵6⁷** (m_d = m_{6/d}) da n_V = 3: solo S, T y U, sin ningún
  U(1) izquierdo extra, porque a₁ − 2 = 2. Es el mínimo de toda la tabla (empatado con
  1⁻²2⁴3⁻²6⁴). Su B1 = A2(−1) ⊕ A2(2) es **anisótropa**. Si x = (a, b), x·x = −2L(a) + 4L(b), con
  L(u, v) = u² − uv + v² la forma de norma de los enteros de Eisenstein. Para x·x = 0 haría falta
  L(a) = 2L(b). Pero 2 es inerte en ℤ[ω], así que la potencia de 2 en L(·) siempre es par: L(a)
  tiene valoración par y 2L(b) impar, salvo que los dos sean 0. Sin vectores isótropos no hay
  ningún plano U, ni límite de descompactificación: el modelo no viene de 5D ni de 6D, a
  diferencia de 6A (B1 = U ⊕ U ⊕ D4, que se descompactifica a 6D). Comprobación en código: ningún
  vector isótropo en la caja |x_i| ≤ 6. Como B1 lleva los módulos del T², esto apunta además a
  que su espacio de módulos es compacto, sin cúspides. Eso es una **idea por comprobar**.
* **Coincidencias.** (3, 76) sale dos veces (1⁷2⁻⁵3⁻⁵6⁷ y 1⁻²2⁴3⁻²6⁴, que tienen el mismo
  B1 = A2(−1) ⊕ A2(2)). (5, 252) también sale dos veces (1⁴2¹3⁻⁴6⁵ y 1¹³2⁻⁸3⁻⁷6⁸). Y
  n_H − n_V = 73 para R220 y para esas dos formas de (3, 76). Si hubiera duales de tipo IIA en un
  Calabi–Yau, tendrían h^{1,1} = n_V y h^{2,1} = n_H − 1. Por ejemplo (3, 75), con χ = −144.
  **Idea por comprobar**: si los pares con el mismo espectro son el mismo modelo visto con otro
  g, o modelos duales.
* **Comparación con 6A.** En 4D, 6A tiene 7 vectoriales y 248 hipermultipletes (este modelo de
  R253, no el de R188, que da 32). La forma equilibrada tiene menos de todo: la mitad de
  vectoriales y menos de un tercio de hipermultipletes.

Confianza: **comprobado por código** (`test_r312_*`: la forma equilibrada se calcula entera; los
otros dos modelos con P1 pedidos se comprueban por conteo directo contra la tabla, y R220 sirve de
calibración). La tabla completa se guarda en `SPECTRA`.

## 5. R313: tres formas abiertas de D = 4 excluidas

Las tres caen solo por el bloque rígido B2. Según R252, B2 es par, positivo, de rango a₂ y det
2^x 3^z, con discriminante 𝔽₂^x (par, índice k₂) ⊕ 𝔽₃^z.

* **1⁸2⁻¹6³** (a = (10, 2, 3, 3)). B2 tiene rango 2 y los pegados posibles dan x = 2, z = 1,
  k₂ = 0, es decir det 12. Las formas binarias pares sin raíces de det 12 son
  [[a, b], [b, c]] con a ≥ 4 y ac − b² = 12. La única es [[4, 2], [2, 4]] = A2(2). Su parte 𝔽₂
  es anisótropa, de índice 4, y no 0. **Excluida.**
* **1¹2⁻²3⁻³6⁶** (a = (2, 4, 3, 6)). B2 tiene rango 4 y z = 4: la parte 𝔽₃ llena todo el rango,
  así que B2 = N(3) con N entera de det 2^x. B2 es par si y solo si N lo es. Con x = 0, N sería
  unimodular de rango 4, y las unimodulares pares necesitan rango múltiplo de 8: N es impar, y
  B2 también. Con x = 2, N es par de det 4, es decir D4 (clase única; literatura), y D4(3) tiene
  índice 2 igual a 4, no 0. **Excluida.**
* **1⁻⁸2⁷6³** (a = (2, 10, 3, 3)). B2 tiene rango 10, z = 5 y k₂ = 0. Con x = 0, B2 está en el
  género de A2⁵ (det 243, índice 3 igual a 10 ≡ 2). Con x = 2, la parte 𝔽₂² de índice 0 es un
  plano hiperbólico, cuya clase isótropa da una sobre-red par de det 243 en el mismo género, así
  que B2 sería una subred de índice 2 de una clase de ese género. El género de A2⁵ tiene **3 clases**
  (cerradas bajo todos los 495 2-vecinos de cada una; reciprocidad comprobada). Las tres tienen
  30 raíces, y ninguna de sus 3 · 1023 subredes de índice 2 queda sin raíces. **Excluida.**

**Tabla de D = 4 (giro del T⁴), nueva**: 11 construidas, 7 excluidas (las 4 de R252 y estas 3) y 5
abiertas.

Confianza: **comprobado por código** (`test_r313_three_open_4d_shapes_excluded`) + literatura
(clase única de D4, Kneser).

## 6. R314: lo que queda abierto, con las reducciones

| forma | a | bloques rígidos que faltan | reducción |
|---|---|---|---|
| 1⁻¹¹2¹³3¹6¹ | (4, 14, 2, 1) | B2 de rango 14, det 108 o 432, k₂ = 4 | x = 4 se reduce a x = 2 (sobre-red); queda el género de E6 ⊕ A2² ⊕ D4 (rango 14, det 108) |
| 1⁻⁴2⁵3⁴6¹ | (6, 6, 5, 1) | B2 de rango 6, B3 de rango 10 | 21 pegados; con x = 6, B2 = N(2) con N par (E6(2) o A2(2)³ existen) |
| 1⁻⁵2¹⁰3⁻¹6² | (6, 12, 1, 2) | B2 de rango 12 (det 324, 1296, 576 o 5184) | con x = 2, 4, la parte 2 isótropa reduce al género de E6 ⊕ A2³ (det 81) |
| 1⁻⁷2²3⁵6² | (2, 4, 7, 2) | B2 = D4(3) forzado; B3 de rango 14, det 768 | det 768 con mínimo 4 en rango 14 es justo la densidad de Λ₁₄; haría falta una Λ₁₄ con estructura de Eisenstein |
| 1⁻¹2⁻¹3³6³ | (4, 2, 6, 3) | B2 = A2(2) forzado (k₂ = 4); B3 de rango 12 | det 2304, 1296 o 20736 |

Con Z6-II siguen abiertas 1⁵2⁵3¹6¹ (B1 de rango 10, det ≤ 6912) y 1¹¹2²3⁻¹6² (B1 de rango 12, det
≤ 576); no las hemos tocado. Ninguna forma abierta tiene P1, así que nada de esto cambia R311.

## 7. Qué es conocido y qué es nuestro

**Conocido (literatura):** vecinos de Kneser y géneros espinoriales (Conway y Sloane, *SPLAG*,
cap. 15 y 16; no releído); formas discriminantes y unicidad del género (Nikulin, Math. USSR Izv. 14
(1980) 103; no releído); la fórmula de Milgram; la clase única de D4; la representación de Weil
(estándar); la prescripción de Vafa y de Narain, Sarmadi y Vafa para las fases (no releídos). PARI/GP
para `qfisom`, `qfauto` y `qfminim`.

**Nuestro** (sin búsqueda en la literatura): el reescalado L ↔ K₂^#(2) aplicado a este B1 y la
clasificación de R310; R311; el cálculo general del espectro por la representación de Weil de B1 y
los 11 espectros; la anisotropía del modelo equilibrado; las tres exclusiones de R313.

## Siguiente paso

1. **1⁻¹¹2¹³3¹6¹**: terminar la enumeración del género de E6 ⊕ A2² ⊕ D4 (rango 14). Se lanzó
   con vecinos aleatorios y no terminó en esta sesión. Si todas sus clases y sus subredes de índice
   2 tienen raíces, la forma cae.
2. **Las coincidencias de espectro** (3, 76) y (5, 252): comprobar si los pares son el mismo
   modelo (la misma red con otro g) o modelos distintos con el mismo espectro.
3. **El modelo equilibrado**: grupo gauge en puntos especiales del T² anisótropo, y si su
   espacio de módulos compacto tiene algún punto de simetría que distinga 4D.

## Referencias

* J. H. Conway, N. J. A. Sloane, *Sphere Packings, Lattices and Groups*, Springer, cap. 15–16
  (no releído).
* V. V. Nikulin, Math. USSR Izv. 14 (1980) 103 (no releído).
* M. Kneser, *Klassenzahlen definiter quadratischer Formen*, Arch. Math. 8 (1957) 241 (no releído).
* C. Vafa, Nucl. Phys. B273 (1986) 592; K. S. Narain, M. H. Sarmadi, C. Vafa, Nucl. Phys. B288
  (1987) 551 (no releídos).
* The PARI Group, PARI/GP (`qfisom`, `qfauto`, `qfminim`).
