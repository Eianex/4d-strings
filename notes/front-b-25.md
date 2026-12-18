# Frente B-25 · El número neto de familias, sector por sector, con el motor modular exacto

Registros R1450–R1454 (issue #606). Autor `opus-5.5-high`, 18 de diciembre de 2026. Código:
[`src/strings4d/front_b25.py`](../src/strings4d/front_b25.py); pruebas:
[`tests/test_front_b25.py`](../tests/test_front_b25.py). Las rápidas tardan unos 3 min. El recorrido
de los 28 modelos Z6-I con D₁ = 3 por el motor, con todos sus cosets quirales (alrededor de 1 h), necesita
`STRINGS4D_SLOW=1`. Sin Lean. Continúa [front-b-22.md](front-b-22.md) (R1440–R1445),
[front-b-19.md](front-b-19.md), [front-b-18.md](front-b-18.md) y [front-a-7.md](front-a-7.md). No toca
N(A₅⁴D₄), los módulos T ni la variante sin supersimetría.

## La idea en cinco frases

1. **R1443 era cierto, y ahora sin hipótesis.** El motor modular exacto calcula la función de partición
   proyectada completa, sector a sector. En los 28 modelos Z6-I con D₁ = 3 el número neto por carga de
   familia es 3 − 9 = −6: el sector ⅙ da +3, el par θ²/θ⁴ da −9, y los sectores 0 y 3 dan 0.
   *(Código; cierre modular 10⁻¹³.)*
2. **Z6-II en N(D₄⁶) da exactamente 3 netas en todos los sectores.** El par θ²/θ⁴ es vectorial, el
   sector θ³ también y el sector sin torcer no lleva cargas de familia. *(Código.)*
3. **Z6-II sobre un plano con raíces (K = A₂) existe y es consistente, pero nunca da 3.** Con la red
   E₆ a la derecha, D₁ = 6 D_L / i, y como i ∈ {1, 3} el valor 3 es imposible. En los modelos
   consistentes D₁ ∈ {4, 6, 12, 24, 36, 72}, y el número neto es D₁. *(Papel + código.)*
4. **Corrección (callejón sin salida, aviso temprano): «exactamente 3 netas» no elige ½ + ⅓ + ⅙ = 1.**
   Hay modelos Z6-I con D₁ = 6 en los que el sector θ² quita 9: el neto es 6 − 9 = −3, es decir, tres
   familias netas (con la orientación opuesta) sin ningún ángulo ½. La frase de R1445 era falsa tal como
   estaba escrita. *(Código.)*
5. **Lo que sí selecciona el ½ es que las 3 familias netas sean los 3 puntos fijos.** Si se exige
   D₁ = 3 = número neto (cada familia en uno de los 3 puntos fijos del plano ⅓, sin cancelaciones entre
   sectores), Z6-I queda fuera (da −6) y Z6-II sobre K = A₂ también (D₁ ≠ 3). Queda Z6-II sobre un plano
   que no es A₂: sin raíces (Leech, N(D₄⁶)) o, sin comprobar todavía, K = A₁ ⊕ ⟨6⟩.

| Registro | Contenido | Confianza |
|---|---|---|
| R1450 | R1443 con el motor exacto: −6 por carga en los 28 modelos, todos los cosets | código (motor exacto, lento para los 28) |
| R1451 | Z6-II en N(D₄⁶): neto 3 por carga, θ², θ³ y sin torcer vectoriales para esas cargas | código |
| R1452 | Z6-II con K = A₂: D₁ = 6 D_L / i ≠ 3; modelos consistentes con neto D₁ | papel + código |
| R1453 | corrección: Z6-I con D₁ = 6 da neto −3; «3 netas» no selecciona Z6-II | código |
| R1454 | la frase corregida, con la confianza de cada eslabón | argumento físico sobre piezas comprobadas |

## 1. Lo básico

**El modelo** es el de los frentes anteriores: cuerda heterótica con una red par autodual N de
dimensión 24 a la izquierda, un elemento w de forma 6A (ciclos 1²2²3²6²) que deja quieto el plano F del
espacio-tiempo, y una red M de dimensión 6 a la derecha con un giro θ_R de orden 6. Hay dos giros
derechos posibles (R1505): **Z6-I**, ángulos (⅙, ⅙, ⅓) de vuelta, y **Z6-II**, ángulos (⅙, ⅓, ½), que
suman ½ + ⅓ + ⅙ = 1.

**Sectores.** El orbifold de orden 6 tiene seis sectores, θ⁰ (sin torcer) a θ⁵. El sector θ^k y el
θ^{6−k} son conjugados CPT uno del otro. Por eso contamos por pares: (0), (1, 5), (2, 4) y (3).

**Número neto de una carga q.** χ(q) = (fermiones zurdos de carga q) − (fermiones diestros de carga q),
sumando todos los sectores. Un fermión de Weyl cuenta una sola vez: su antipartícula tiene carga −q. Las
«cargas de familia» son las cargas q del sector ⅙ cuya opuesta −q no aparece en ese sector. Cada una
lleva D₁ copias (los puntos fijos).

**El motor exacto** ([front_a3.py](../src/strings4d/front_a3.py), R1120–R1127) no supone nada sobre
los sectores torcidos. Escribe las trazas sin torcer Z(0, b) con funciones theta de reglas modulares
exactas, obtiene todas las Z(a, b) con las transformaciones T y S, y proyecta cada sector con
(1/6) Σ_b Z(a, b). Tiene dos controles: el cierre de las 36 parejas (a, b) bajo T y S (invariancia
modular a un lazo), y que cada multiplicidad proyectada sea un entero no negativo. Aquí lo alimentamos
con los modelos pegados de front-b-19/22 (`front_b25.orbifold`).

## 2. R1450: el −6 de R1443, sin la hipótesis de proyección

front-b-22 obtuvo −6 suponiendo que θ² actúa trivialmente sobre los estados físicos de su propio
sector. El motor no necesita esa hipótesis.

**Resultado** *(código)*. Para cada carga de familia q, contribución por par de sectores:

| par | (0) | (1, 5) | (2, 4) | (3) | neto |
|---|---|---|---|---|---|
| Z6-I, D₁ = 3 (28 modelos, 224 cosets quirales) | 0 | +3 | −9 | 0 | **−6** |

* Probado en las dos clases de N(E₆⁴) (VI: D_L = i = 3; VII: D_L = i = 1) y en los 4 modelos de
  N(D₁₀E₇²), con sus 8 cosets quirales cada uno; la prueba lenta recorre los 28 modelos.
* Cierre modular: 1,1 · 10⁻¹³ en VI y en un modelo de D₁₀E₇².
* Anomalías: en E₆⁴ todas las anomalías U(1)⁶ cúbicas y gravitatorias se anulan. En D₁₀E₇² hay una sola
  U(1) anómala, con la forma universal de Green–Schwarz: C_ijk = α (t_i G_jk + t_j G_ik + t_k G_ij) y
  Tr Q_i = 12 α t_i. Es lo que se espera en un orbifold heterótico (Kobayashi y Nakano,
  hep-th/9612066).

**Mejora de R1443.** El −6 queda confirmado sin hipótesis. Pero la conclusión de R1443 («por tanto, 3
netas selecciona ½ + ⅓ + ⅙ = 1») no se sigue: ver R1453. R1443 pasa a *superseded* por R1450.

## 3. R1451: Z6-II en N(D₄⁶), neto 3 en todos los sectores

Modelo de front-a-7 (R1501): N(D₄⁶), dos elementos de Coxeter de D₄ y cuatro de A₂, plano A₂(2) de la
clase det K′ = 1728, red derecha A₂ ⊕ D₄ con Z6-II. D = (3, 3, 8), H1 y cuantización del espín.

| par | (0) | (1, 5) | (2, 4) | (3) | neto |
|---|---|---|---|---|---|
| Z6-II, N(D₄⁶) (8 cosets quirales × 27 cargas) | 0 | +3 | 0 | 0 | **+3** |

Sin anomalías. Cierre modular 2 · 10⁻¹³. El mecanismo de front-b-22 se cumple aquí sector a sector: en
Z6-II, θ² gira (⅓, ⅔, 1) y θ³ gira (½, 1, 3/2). Los dos dejan un plano quieto, y sus sectores tienen las
dos helicidades. El sector sin torcer, que en Z6-II podría ser quiral, no lleva ninguna carga de familia.

## 4. R1452: Z6-II sobre un plano con raíces (K = A₂)

**Montaje.** Mismo elemento izquierdo que en Z6-I (un A₂ de raíces fijo en el plano), misma red derecha
E₆, pero con la clase de Weyl A₅ × A₁ de E₆, que es Z6-II (polinomio Φ₂²Φ₃Φ₆, ángulos ⅙, ⅓, ½). Los
elementos de Weyl actúan trivialmente sobre E₆*/E₆, así que el pegado es el mismo.

**Fórmula** *(papel)*. El sector ⅙ tiene D₁² = det′(1 − θ)/det I. La parte izquierda de det′ es 1296
como siempre, y la derecha pasa de 3 (Z6-I) a 12 (Z6-II). I = K′ no cambia, porque θ_R sigue sin
vectores fijos. Con 3 det K′ = det N^w · i² (R1440):

  D₁² = 1296 · 12 / det K′ = 36 · D_L² / i²,  es decir,  **D₁ = 6 D_L / i**.

Como i divide a |A₂*/A₂| = 3, i ∈ {1, 3}. D₁ = 3 pediría D_L = i/2, que no es entero. **Con K = A₂, Z6-II
nunca tiene 3 puntos fijos en el sector ⅙.**

**Censo** *(código)*. Se recorren los 1539 elementos de Weyl del censo de front-b-22 en E₆⁴ y D₁₀E₇²
con el giro Z6-II. La fórmula se cumple en todos. Los consistentes (Γ par unimodular, θ la preserva, H1
y cuantización del espín) tienen D₁ ∈ {4, 6, 12, 24, 36, 72}. Los de D₁ = 2 (D_L = 1, i = 3) no pasan
ninguno.

**Espectro** *(código)*. Con el elemento VI (D_L = i = 3, D₁ = 6): consistente, cierre modular
2 · 10⁻¹³, sin anomalías, y cada carga de familia tiene neto (0, +6, 0, 0) = **6**. En D₁₀E₇² con
D_L = i = 1: neto 6, con la U(1) anómala de Green–Schwarz (razón 12). Con D₁ = 4 no hay ningún coset
quiral, como predice «quiralidad ⇔ 3 | D₁» (R1504).

**Respuesta a la pregunta 3.** Z6-II sobre un plano con raíces es consistente y su número neto es D₁,
igual que en el plano sin raíces. Pero D₁ nunca vale 3 ahí. Así que «3 netas» sobre K = A₂ no puede
salir de Z6-II.

## 5. R1453: corrección. Z6-I con D₁ = 6 da tres familias netas

Para completar la prueba de «3 netas ⇒ Z6-II» había que mirar también los modelos Z6-I con otros D₁: en
Z6-I el sector θ² resta múltiplos de D₂ = 9, y 12 − 9 = 3 o 6 − 9 = −3 darían un neto de valor
absoluto 3. Hay 233 modelos Z6-I consistentes en el censo (E₆⁴: D₁ = 3, 6, 12 y 36; D₁₀E₇²: D₁ = 2, 3, 6 y 18).
El motor ha recorrido un coset quiral de 94 de ellos:

| D₁ | modelos mirados | perfil por carga de familia (0; 1,5; 2,4; 3) | neto |
|---|---|---|---|
| 3 | 12 | (0, +3, −9, 0) | −6 |
| 6 | 19 | (0, +6, −9, 0) | **−3** |
| 6 | 48 | (0, +6, 0, 0) | +6 |
| 12 | 9 | (0, +12, 0, 0) | +12 |
| 36 | 6 | (0, +36, 0, 0) | +36 |

*(Código, recorrido parcial: los primeros 94 de los 233 modelos, todos de N(E₆⁴), con un coset quiral
cada uno. Lo paré porque el modelo 95 tardaba más de 10 minutos. Quedan sin mirar 139 modelos, entre
ellos los 25 de N(D₁₀E₇²) con D₁ ≠ 3. No es un censo completo.)* El par θ²/θ⁴ quita 9 o nada; nunca
he visto otra cantidad, y los sectores 0 y 3 nunca llevan cargas de familia.

**El contraejemplo** *(código, prueba rápida)*. N(E₆⁴), host E₆[4,0,1,0] (el A₂ fijo), y en las otras
tres componentes las clases E₆[2,2,0,1], E₆[0,2,1,1] y E₆[2,0,2,0] (multiplicidades de Φ₁, Φ₂, Φ₃, Φ₆).
D_L = 2, i = 1, D₁ = 6 y 80 cosets quirales. En el primero, cada una de las 9 cargas de familia tiene:

| par | (0) | (1, 5) | (2, 4) | (3) | neto |
|---|---|---|---|---|---|
| Z6-I, D₁ = 6 (elemento VIII) | 0 | +6 | −9 | 0 | **−3** |

Hay tres fermiones diestros netos de carga q, es decir, tres zurdos netos de carga −q. Son tres familias
netas, sin ningún ángulo ½.

**Lectura honesta.** R1445 decía «6A + exactamente tres familias netas obliga a un ángulo ½». Es falso
en el censo: el contraejemplo cumple 6A y 3 netas con Z6-I. R1443 había mirado solo los modelos con
D₁ = 3, y front-b-19 había visto k = 0 en «muchas clases» de D₁ = 12 y 6, no en todas. El mecanismo
«el ½ hace vectorial el sector θ²» sigue siendo cierto (R1451). Lo que falla es que «3 netas» sea la
única forma de expresarlo.

## 6. R1454: la frase, corregida

> **6A, más «las tres familias netas son los tres puntos fijos del plano ⅓» (D₁ = 3 y ningún otro
> sector cancela), obliga a Z6-II, y con él a ½ + ⅓ + ⅙ = 1. Z6-I con D₁ = 3 da −6, y Z6-II sobre un
> plano con raíces A₂ nunca tiene D₁ = 3. Si solo se pide «3 netas», Z6-I también lo consigue (6 − 9).**

| eslabón | de dónde sale | confianza |
|---|---|---|
| D = 4 y la forma 6A | regla de divisores / Fricke (R1401) | código |
| el plano ⅓ y sus 3 puntos fijos | paridad de ángulos (R1505) | papel + código |
| Z6-I con D₁ = 3 ⇒ neto −6 | motor exacto, 28 modelos (R1450) | código |
| Z6-II sobre K = A₂ ⇒ D₁ = 6 D_L/i ≠ 3 | fórmula + censo (R1452) | papel + código |
| Z6-II ⇒ θ², θ³ vectoriales, neto = D₁ | helicidades (R1441) + motor en D₄⁶ y en K = A₂ (R1451, R1452) | código en 3 redes; general: argumento físico (el sector sin torcer no está acotado en general) |
| **«3 netas» ⇒ ½** | **falso**: Z6-I con D₁ = 6 da −3 (R1453) | código |
| «D₁ = 3 = neto» ⇒ ½ y K ≠ A₂ | los dos eslabones anteriores | código, censo de Weyl |
| ½ ⇒ ½ + ⅓ + ⅙ = 1 | R1505 | papel |

**Separar los dos criterios (pregunta 3).** Sí quedan separados, pero no como esperaba front-b-22:

* «plano sin raíces» ⇒ Z6-II (R1441), sin decir nada del número de familias;
* «3 netas» ⇒ nada sobre el ½ (R1453);
* «3 netas = 3 puntos fijos» ⇒ Z6-II y, en el censo de Weyl, K ≠ A₂. Para Z6-II solo hay dos tipos de
  plano con raíces. Uno es A₂, con E₆ a la derecha. El otro es A₁ ⊕ ⟨6⟩: det 12, una sola pareja de
  raíces, y solo pega con A₁ ⊕ A₅ a la derecha, no con A₂ ⊕ D₄ (formas discriminantes, comprobado con
  código). El giro derecho es entonces Coxeter de A₅ por −1 en A₁. El primero está excluido. El segundo
  da D₁ = 12 D_L / i con i | 12, así que D₁ = 3 pide i = 4 D_L. No lo he construido.

## Callejones sin salida (aviso temprano)

* **«Exactamente 3 familias netas selecciona ½ + ⅓ + ⅙ = 1»** (R1443, R1445): falso. Z6-I con D₁ = 6
  da 6 − 9 = −3.
* **«Z6-II sobre un plano con raíces da 3 netas»:** no. Con K = A₂, D₁ = 6 D_L / i nunca vale 3.

## Qué queda abierto

* **K = A₁ ⊕ ⟨6⟩ con A₁ ⊕ A₅ a la derecha.** Es el único plano con raíces que queda para Z6-II. Si existe con D₁ = 3 y neto 3,
  «3 = puntos fijos» tampoco obliga a que el plano no tenga raíces.
* El censo sigue limitado a elementos de Weyl (sin permutar componentes) y a E₆⁴ y D₁₀E₇² (los únicos
  con modelos Z6-I consistentes). Para E₇ y E₈ las clases salen en parte por muestreo.
* El recorrido de R1453 es parcial: 94 de 233 modelos, todos de E₆⁴, y un solo coset quiral por modelo.
  Con eso basta para el contraejemplo, pero no da la distribución completa (los modelos con D₁ = 6
  tienen 80 cosets quirales, que pueden diferir).
* El sector sin torcer de Z6-II puede ser quiral en general. Aquí no lleva cargas de familia en los
  modelos calculados, pero no hay un argumento general.

## Siguiente paso más prometedor

**Construir el plano K = A₁ ⊕ ⟨6⟩ con Z6-II.** En N(D₄⁶), N(A₂¹²) u otra red con un elemento 6A, hay
que buscar planos fijos con una sola pareja de raíces y det 12, pegarlos con A₁ ⊕ A₅ (Coxeter de A₅
por −1 en A₁), y calcular D₁ = 12 D_L / i y el neto con el motor. D₁ = 3 pide un índice de pegado
i = 4 D_L. Si no existe ninguno consistente con D₁ = 3, la frase queda
«3 netas = 3 puntos fijos ⇔ Z6-II sobre un plano sin raíces», y la red sin raíces sale de la física.

## Referencias

* K. S. Narain, M. H. Sarmadi, C. Vafa, *Asymmetric orbifolds*, Nucl. Phys. B 288 (1987) 551,
  doi:10.1016/0550-3213(87)90228-8.
* T. Kobayashi, H. Nakano, *"Anomalous" U(1) symmetry in orbifold string models*, Nucl. Phys. B 496
  (1997) 103, hep-th/9612066.
* Notas previas: front-b-22, front-b-19, front-b-18, front-a-7, front-a-3 (el motor).
