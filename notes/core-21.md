# R430–R434 · El su(3)_B quiral sin χ en todos los sectores torcidos, un (3̄, 2) quiral que sobrevive y una lectura 3-3-1

Registros R430–R434. Autor `opus-5.5-high`, 16 de diciembre de 2026. Continúa
[core-19.md](core-19.md) (R410–R413), [core-18.md](core-18.md) (R385–R389) y
[core-14.md](core-14.md) (R399). Solo usamos los primos 2 y 3. Código:
[`src/strings4d/core_twentyone.py`](../src/strings4d/core_twentyone.py); pruebas:
[`tests/test_core_twentyone.py`](../tests/test_core_twentyone.py) (3 rápidas, unos 15 s; 4
lentas, unos 15 min, con `STRINGS4D_SLOW=1`).

## Respuesta corta

1. **El sector θ sin χ: 6 tripletes de su(3)_B y ningún sextete** (R430). Construimos el sector
   θ de la forma equilibrada 1⁷2⁻⁵3⁻⁵6⁷ en el marco original como módulo torcido explícito de
   la red de Narain (construcción de Lepowsky en la versión de Bakalov y Kac). No usamos ni la
   forma de Kac ni el desplazamiento χ. El espacio de estados fundamentales tiene dimensión 6 (el
   «defecto»). Los 78 estados sin masa son 6 momentos × 6 más 7 osciladores × 6. Sobre ellos
   calculamos los modos cero de las 44 corrientes de g0. Cierran exactamente el álgebra g0 (error
   3·10⁻¹⁵). Bajo su(3)_B salen **6 tripletes y 60 singletes**, sin sextetes. Bajo su(3)_A salen
   6 + 6̄, vectorial. El perfil completo (norma del peso, etiqueta de su(3)_A, etiqueta de
   su(3)_B) coincide **estado por estado** con el del marco de Kac.
2. **θ², θ³ y θ⁴ sin χ, y el veredicto** (R431). En estos sectores la energía del vacío
   izquierdo es 0, así que solo los estados fundamentales no tienen masa. Son 81 en θ² y 128 en
   θ³. Construimos esos espacios y la acción del giro σ sobre ellos (la proyección del
   orbifold). En θ², las dos clases de σ con 39 y 42 estados (los recuentos de R385) son
   **singletes** de su(3)_A y de su(3)_B. En θ³, las dos clases de 42 estados llevan
   6·3 + 4·3̄ y 4·3 + 6·3̄ (±2 tripletes netos), **sin sextetes**. Con la anomalía sin torcer (−8,
   R410) y la de θ (+6), la cancelación de anomalías elige +2 para θ³. **Resultado sin χ: los
   sectores torcidos llevan 8 tripletes netos y ningún sextete.** El índice total es 7 tripletes
   netos de un tipo y 1 sextete neto del otro, el de R399. La alternativa «1 triplete + 1 sextete»
   (espectro vectorial) queda **refutada**, porque necesitaría un sextete torcido y no hay
   ninguno.
3. **Un (3̄, 2) quiral que sobrevive en un vacío consistente** (R432). En el punto de Gepner, el
   sector sin torcer tiene un **(3̄, 2)** y un **(6̄, 2)** bajo su(3)_B × su(2)_7. Son los únicos
   campos de todo el espectro con carga bajo los dos factores, y no tienen conjugado: forman un
   índice. El vacío R389 rompe precisamente su(2)_7, y por eso R413 no los vio. Hemos encontrado
   otro vacío, con 4 vevs, **D-plano** (pesos exactos) y **F-plano a todos los órdenes** con las
   reglas de R389. Conserva su(2)⁵ ⊕ su(3)_A ⊕ su(3)_B ⊕ u(1)⁵, su(2)_7 incluido. En él el
   (3̄, 2) quiral no puede ganar masa. Es la condición mínima para un doblete de quarks
   izquierdo, con su(3)_B como color y su(2)_7 como SU(2)_L. Pero ese «color» es quiral, al
   contrario que en el Modelo Estándar.
4. **Otras formas de la familia** (R433). Recorrimos las formas Z6-II de core-9/13 que tienen
   punto de Gepner con planos A2. Buscamos campos bifundamentales bajo un su(n ≥ 3) y un su(2),
   en el sector sin torcer (sin χ). Solo 6A tiene alguno: (4, 2) y (6, 2) de su(4) × su(2), y es
   vectorial. Los sectores torcidos de esas formas no se calcularon. Detalles en §5. El punto B de
   Z6-I (core-17) ya tenía 2·(4, 2) quirales bajo su(4) × su(2), que contienen (3, 2) si su(4)
   se rompe a su(3) × u(1).
5. **Lectura 3-3-1** (R434). El índice de su(3)_B, 7 3̄ netos + 1 6 (salvo conjugación global),
   es **exactamente** el de SU(3)_L en el modelo 3-3-1 «flipped» de Fonseca y Hirsch: un leptón
   en un sextete, dos en tripletes y tres familias de quarks en antitripletes de color, 9 en total.
   El espectro ligero del vacío R389 tiene 5·3 + 12·3̄ + 6 + 8, que es ese contenido más tres pares
   vectoriales y un octete. Pero la lectura falla en dos puntos. Ningún antitriplete tiene color,
   y **ninguna dirección de u(1)⁶ da las cargas X del modelo**: el sextete y los cinco tripletes
   solo tienen carga a lo largo de una dirección, con X(3) ∈ {X(6)/2, −X(6)}, y el modelo pide
   X(L) = 2·X(6). Además, la coincidencia del índice está en parte forzada: con un solo sextete
   neto, la anomalía obliga a 7 tripletes netos, porque A(6) = 7.

| Registro | Contenido | Confianza |
|---|---|---|
| R430 | θ sin χ (módulo torcido de Bakalov–Kac, defecto 6): 78 estados; su(3)_B = 6·3 + 60·1, su(3)_A = 6 + 6̄ + 42; modos cero cierran g0; perfil igual al de Kac estado por estado | comprobado por código (relaciones de Bakalov–Kac y homomorfismo, error < 10⁻¹²) |
| R431 | θ² (81) y θ³ (128) sin χ: θ² ⊕ θ⁴ singletes; θ³ ±2 tripletes, sin sextetes; con la anomalía, total torcido 8·3 y 0·6; la alternativa «3 + 6» queda refutada | comprobado por código + argumento estándar (anomalía, solo para el signo de θ³) |
| R432 | (3̄, 2) + (6̄, 2) bajo su(3)_B × su(2)_7, sin conjugados (índice); vacío de 4 vevs D-plano y F-plano a todos los órdenes que conserva su(3)_B × su(2)_7 | comprobado por código (reglas de selección necesarias) + argumento físico (índice) |
| R433 | Recorrido χ-libre de bifundamentales su(n ≥ 3) × su(2) en otras formas Z6-II en Gepner (solo sector sin torcer) | comprobado por código (parcial: sectores torcidos no incluidos) |
| R434 | Índice de su(3)_B = el de SU(3)_L del 3-3-1 flipped; en el vacío R389 no hay U(1)_X con sus cargas, ni color | comprobado por código (búsqueda exacta) + literatura (contenido del modelo) |

## 1. Lo básico

**Por qué hacía falta esto.** El giro σ que define el orbifold, en el punto de Gepner, mezcla las
corrientes del grupo gauge. Por eso las cargas gauge de los estados torcidos no son simplemente
sus momentos. Hasta ahora las leíamos cambiando de marco: escribíamos σ como «automorfismo de red
por una fase» σ' = ĝ'·e^{2πi s·p} (forma de Kac). Ese cambio pide un carácter χ, y en la forma
equilibrada χ tenía una ambigüedad de orden 3 (R386). R411 mostró que la ambigüedad no cambia el
espectro sin masa, pero todo seguía dependiendo del mismo método. R410 confirmó sin χ el sector sin
torcer. Faltaban los torcidos.

**Qué es un módulo torcido.** Un estado del sector θ es un estado de la cuerda cerrada que, al
dar la vuelta, vuelve girado por σ. Matemáticamente, los campos izquierdos forman un «módulo
σ-torcido» del álgebra de vértices de la red. Para una red y un giro de orden N, Lepowsky (1985)
lo construyó explícitamente, y Bakalov y Kac (2004) lo escribieron en general. Tiene tres piezas:

* **osciladores torcidos**: los bosones izquierdos con autovalor e^{2πi j/N} de σ tienen modos
  fraccionarios, en ℤ + j/N. En θ, los 7 bosones complejos girados 1/6 dan un oscilador de nivel
  1/6;
* **momentos**: solo en las direcciones fijas de σ. En θ es el plano B1, de rango 2;
* **un espacio finito T**, la «degeneración de puntos fijos». Lo generan operadores U_a, uno por
  vector a de la red, que no conmutan entre sí: U_a U_b = (fase) U_b U_a. Su dimensión d es el
  **defecto**, y d² = |K/(1 − σ)Γ|, con K los vectores de la red ortogonales al plano fijo. En θ,
  |K/(1 − σ)Γ| = 36, así que d = 6.

El operador de vértice de una corriente e^a en el sector torcido es (Bakalov–Kac, ec. 4.26)

  Y(e^a, z) = z^{b_a} U_a z^{a₀} exp(Σ_{n<0} a_(n) z^{−n}/(−n)) exp(Σ_{n>0} a_(n) z^{−n}/(−n)),

con a₀ la proyección de a sobre el plano fijo y b_a = (|a₀|² − |a|²)/2. El **modo cero** es el
coeficiente de z⁻¹. Es el operador que no cambia la energía, y su acción sobre los estados sin
masa da directamente la representación del grupo gauge. Las relaciones que fijan los U_a son tres
(ecs. 4.30, 4.38, 4.43): cómo se multiplican, cómo conmutan y cómo los cambia σ. Las tres solo usan
la red, el giro g y el signo estándar η. No aparece χ.

**Cómo sabemos que la construcción está bien.** No la «suponemos». Comprobamos numéricamente:

1. las relaciones de Bakalov–Kac sobre vectores y momentos al azar (error ~10⁻¹³);
2. que los modos cero de las 44 corrientes de g0 forman una representación de g0:
   [x₀, y₀] = ([x, y])₀ para todo par de la base (error 3·10⁻¹⁵ en θ, 4·10⁻¹⁶ en θ³,
   9·10⁻¹⁶ en θ²).

La segunda comprobación es muy exigente: un signo o una normalización mal puestos la rompen. De
hecho, un primer intento con el signo de la normalización |B_{a,b}| cambiado daba un error de 0,2.

**Anomalía cúbica de su(3).** Cada irrep R tiene un número A(R): A(3) = 1, A(3̄) = −1, A(6) = 7,
A(6̄) = −7, A(8) = 0. En una teoría consistente, la suma sobre los fermiones izquierdos es 0.
Ejemplo: 7 tripletes y un antisextete dan 7 − 7 = 0.

## 2. R430: el sector θ sin χ

**Los estados.** La energía del vacío izquierdo en θ es −1/6, así que los estados sin masa
cumplen N + |μ|²/2 = 1/6, con N el nivel de osciladores y μ el momento. Hay dos tipos:

* N = 0 y |μ|²/2 = 1/6: los 6 vectores más cortos del dual de B1 = A2(2) (norma 1/3), cada uno
  con los 6 estados de T: 36 estados;
* N = 1/6 y μ = 0: un oscilador de los 7 bosones complejos girados 1/6, por los 6 de T: 42
  estados.

En total, 78. Es el recuento de R385, que venía de trazas modulares.

**El modo cero de e^a** sobre ellos. Usamos U_a = φ(a)·Ũ_a, con Ũ_a de cociclo puramente de fase
(raíces 12-ésimas de la unidad) y φ(a) = exp(−a·S·a/2) (§código). Hay cuatro casos:

* de |μ⟩ a |μ + a₀⟩ con |μ + a₀| = |μ|: φ(a) Ũ_a;
* de |μ⟩ a un oscilador si a₀ = −μ: crea el modo 6·a_(−1/6);
* de un oscilador a |a₀⟩ si |a₀|²/2 = 1/6: lo destruye, −6·a_(1/6);
* de oscilador a oscilador si a₀ = 0: 1 − 36·a_(−1/6)a_(1/6).

**Resultado.** Diagonalizamos a la vez los modos cero del Cartan h0 de g0 (rango 18) y leemos
los pesos. Usamos las mismas raíces simples que en R410, así que el convenio de «3» es el mismo
que en el sector sin torcer:

| | su(3)_B | su(3)_A |
|---|---|---|
| θ (78) | 6·3 + 60·1 | 6·3 + 6·3̄ + 42·1 |

**Seis tripletes, con el mismo signo que en el marco de Kac (+6), y ningún sextete.** Además
comparamos un perfil que no depende de la base: para cada estado, la norma de su peso en la
métrica de nivel 1 y sus etiquetas de su(3)_A y su(3)_B. El multiconjunto coincide **exactamente**
con el del marco de Kac (`kac_theta_profile`). Todos los pesos tienen norma 3/2.

Confianza: **comprobado por código**. Es álgebra numérica sobre un álgebra exacta, con las
relaciones verificadas a 10⁻¹². Las fases son exactas.

## 3. R431: θ², θ³ y θ⁴, y el veredicto

**Por qué son más fáciles.** En θ², θ³ y θ⁴ la energía del vacío izquierdo es 0 (para k = 3:
−1 + 8 × 1/8 = 0, ocho bosones complejos girados ½). Entonces solo son sin masa los estados
fundamentales con momento 0. Las corrientes con a₀ ≠ 0 los sacan de la capa sin masa, y solo
actúan las raíces con a₀ = 0, por e^a₀ = φ(a)·Ũ_a. Todo vive en el espacio finito T_k:

* θ²: σ² tiene orden 3 y K/(1 − σ²)Γ = (ℤ/3)⁸, así que d = 3⁴ = **81**;
* θ³: σ³ tiene orden 2 y K/(1 − σ³)Γ = (ℤ/2)¹⁴, así que d = 2⁷ = **128**.

Son las degeneraciones D₂ = 81 y D₃ = 128 del modelo. Construimos T_k primo a primo, en una base
simpléctica («reloj y desplazamiento») del grupo finito. θ⁴ es el conjugado de θ².

**La proyección del orbifold.** De los 81 o 128 estados solo sobreviven los invariantes bajo σ,
junto con la fase de su parte derecha. Construimos σ sobre T_k. Está fijado salvo un escalar por
σ U_a σ⁻¹ = η(a) U_{σa}, y comprobamos que conmuta con g0. El escalar global (una raíz sexta de
la unidad) no lo fijamos aquí. Por eso damos el contenido de **cada** clase de autovalor de σ:

| sector | clases de σ (n.º de estados) | su(3)_B | su(3)_A |
|---|---|---|---|
| θ² | 39 | 39·1 | 39·1 |
| | 42 | 42·1 | 42·1 |
| θ³ | 42 | 6·3 + 4·3̄ + 12·1 (+2) | 42·1 |
| | 42 | 4·3 + 6·3̄ + 12·1 (−2) | 42·1 |
| | 44 | 6·3 + 6·3̄ + 8·1 (0) | 44·1 |

Los recuentos 39 y 42 de θ², y 42 de θ³, son los de R385: fermiones izquierdos de θ², derechos
de θ² (conjugados CPT de los 42 izquierdos de θ⁴) y fermiones de θ³. Cuadran. En θ³ sabemos que
una de las dos clases de 42 es la de los fermiones izquierdos. Falta saber cuál, que depende de
la fase de la parte derecha.

**El veredicto.**

* Sin ningún supuesto: **no hay sextetes de su(3)_B en ningún sector torcido**. Para que el total
  fuera vectorial, los torcidos tendrían que dar 1 triplete + 1 sextete netos (R410). Sin
  sextetes torcidos eso es imposible, así que **la alternativa vectorial queda refutada**.
* Contando tripletes: sin torcer −1 (R410), θ +6, θ² ⊕ θ⁴ 0, θ³ ±2. El total es 7 o 3: **quiral
  en cualquier caso**.
* Con la cancelación de anomalías (−8 + 6 + 0 ± 2 = 0) sale el signo +2. Total torcido: **8
  tripletes y 0 sextetes**. Total del modelo: **7 tripletes netos + 1 antisextete neto**, que es
  el «7 3̄ + 1 6» de R399 con el convenio opuesto. Reparto por sectores: +6, 0, +2, igual que en
  el marco de Kac.

Confianza: **comprobado por código**. Para elegir la clase de θ³ usamos un **argumento estándar**:
el modelo completo no tiene anomalías. Con esto, el su(3) quiral de la forma equilibrada queda
confirmado sin χ.

## 4. R432: un (3̄, 2) quiral y un vacío que lo conserva

**Los campos.** Buscamos campos con carga a la vez bajo su(3)_B y bajo uno de los siete su(2)
(`pair_content`, marco de Kac, todos los sectores). Solo hay dos, los dos en el sector sin
torcer:

* **(3̄, 2)**: los «2·3̄» de E₂ de R410 son un doblete de su(2)_7;
* **(6̄, 2)**: los «2·6̄» de E₁ son otro doblete de su(2)_7.

Ningún sector tiene sus conjugados (3, 2) ni (6, 2). Así que, bajo su(3)_B × su(2)_7, el
contenido quiral neto es un índice:

  (3̄, 2) + (6̄, 2) + (6, 1) + 9·(3, 1)  (más singletes y pares vectoriales).

Anomalía de su(3)_B: −2 − 14 + 7 + 9 = 0. Lo mismo sale en el marco original, sin χ
(`bifundamentals_chi_free`, sector sin torcer).

**Por qué R413 no lo vio.** El vacío R389 rompe precisamente su(2)_7. Sus dos vevs son estados de
dobletes de su(2)_7, y los (3̄, 2) se parten en tripletes sueltos.

**Un vacío que conserva su(3)_B × su(2)_7.** Repetimos la búsqueda de R389 (`core_eighteen.search`,
programa lineal sobre las condiciones D con el término FI) usando solo estados que son singletes
de su(3)_B y de su(2)_7 (141 de 263 clases). Hay soluciones. La mejor tiene **4 vevs**:

| vev | sector | r_B | Q_A |
|---|---|---|---|
| φ₁ | θ⁴ | (2/3, 1/3, 0) | −7/360 |
| φ₂ | θ | (1/6, 1/3, 1/2) | +1/180 |
| φ₃ | sin torcer, E₁ | (1, 0, 0) | −1/120 |
| φ₄ | θ⁴ | (2/3, 1/3, 0) | −7/360 |

Q_A en unidades de |t_A|.

* **D-plano exacto**: |φ_i|² = 24 cada uno con λ = 1, en aritmética exacta.
* **F-plano a todos los órdenes**: ningún monomio permitido por las reglas de R389 (invariancia
  gauge, giro ℤ6 y momento H en los cúbicos) da F ≠ 0 hasta grado 7. Por encima de 7 la
  invariancia gauge ya es imposible (cota de `all_orders_bound`).
* **Grupo que queda**: su(2)⁵ ⊕ su(3)_A ⊕ su(3)_B ⊕ u(1)⁵, de dimensión 36. Se rompen dos su(2)
  y dos u(1). su(2)_7 sobrevive.

Hay otra solución, de 6 vevs, con las mismas propiedades (F-plana a todos los órdenes, cota 6),
que rompe un su(2) más.

**Por qué el (3̄, 2) no gana masa.** Un término de masa empareja R con R̄ del grupo que no se
rompe. No hay ningún (3, 2) en todo el espectro, así que el (3̄, 2) no tiene pareja. Esto es un
**argumento físico** estándar (índice), como el de R389.

**Lectura (idea por comprobar).** Si su(3)_B es el color y su(2)_7 el SU(2)_L, tenemos **un
doblete de quarks izquierdo**, en la convención conjugada, y 9 tripletes singletes de su(2),
del tipo de u^c y d^c. Hay dos diferencias con el Modelo Estándar:

* el «color» es quiral: el Modelo Estándar tiene tantos 3 como 3̄;
* aparecen sextetes de color, uno doblete y otro singlete.

Siguiendo la indicación del propietario, los estados extra son una pregunta abierta, no un
defecto. La pregunta de fondo es otra: ¿puede un su(3) quiral hacer de color? Haría falta que
sus anomalías se cancelaran sin hipercarga exótica.

Confianza: el vacío y los campos son **comprobado por código**. Las reglas de selección son
necesarias, no completas: con más reglas habría **menos** términos F, así que la planitud F se
mantiene. La supervivencia del (3̄, 2) es **argumento físico** (índice). La lectura como quark es
**idea por comprobar**.

## 5. R433: otras formas de la familia

Recorrimos las 18 formas Z6-II con modelo explícito (`core_nine.REALIZED`). 8 tienen punto de
Gepner con los tres planos derechos A2(−1) que usa `core_twelve`. Las otras 10 no lo tienen en
esta construcción: falla la búsqueda de A2(−1) en B6 o B2, o el pegado. g0 en el punto de Gepner (marco original, sin χ):

| forma | Γ_L | g0 (factores simples) | u(1) |
|---|---|---|---|
| 6A = 1²2²3²6² | E6 + D7 + E7 | A1² + A3² + C2 + C3 | 5 |
| 1⁷2⁻⁵3⁻⁵6⁷ | A2² + E6³ | A1⁷ + A2² | 7 |
| 1⁻¹⁰2⁸3⁶ | A2 + E6² + E8 | C3 + C4 + A8 | 3 |
| 1⁻⁵2¹⁰3⁻¹6² | A2⁴ + E6 + E8 | A1³ + A2² + D8 | 3 |
| 1¹2⁷3⁻³6³ | A2² + E6³ | A2⁵ + A3 | 5 |
| 1⁻¹2⁻¹3³6³ | A2⁴ + E6 + E8 | A1³ + A2 + A8 | 5 |
| 1⁻²2⁴3⁻²6⁴ | A2² + E6³ | A1⁶ + A2 + C4 | 6 |
| 1⁴2¹3⁻⁴6⁵ | A2 + A5 + E6 + D7 | A1⁴ + A2² | 12 |

Sin punto de Gepner en esta construcción: 1⁻¹2⁸3³, 1⁻¹⁷2¹⁶3³, 1⁻¹¹2¹³3¹6¹, 1⁻⁴2⁵3⁴6¹,
1⁻⁷2²3⁵6², 1⁸2⁻¹6³, 1⁻⁸2⁷6³, 1⁵2⁻⁴3¹6⁴, 1¹⁰2⁻²3⁻⁶6⁶, 1¹2⁻²3⁻³6⁶.

**Bifundamentales su(n ≥ 3) × su(2)** (sin χ). Contamos los estados sin masa, ya proyectados por σ,
que son a la vez no triviales bajo un factor su(n) con n ≥ 3 y bajo un su(2) de g0. Etiquetas de
Dynkin como en `decompose_pair`; «×k» es la multiplicidad.

| forma | sector sin torcer | θ |
|---|---|---|
| 6A = 1²2²3²6² | su(4)₁ × su(2)₄: 2·(4, 2) + 1·(4̄, 2); su(4)₁ × su(2)₅: 3·(4, 2) + 2·(6, 2) | falla el código (aserción), no calculado |
| 1⁷2⁻⁵3⁻⁵6⁷ | su(3)_B × su(2): 1·(6̄, 2) + 1·(3̄, 2) (= R432, control) | ninguno (R430) |
| 1⁻⁵2¹⁰3⁻¹6² | ninguno | no calculado (E₁ = 0; el código de θ supone E₁ = −1/6 y no terminó en 15 min) |
| 1¹2⁷3⁻³6³ | ninguno | no calculado |
| 1⁻¹2⁻¹3³6³ | ninguno | no calculado |
| 1⁻²2⁴3⁻²6⁴ | ninguno | no calculado |
| 1⁴2¹3⁻⁴6⁵ | ninguno | no calculado |
| 1⁻¹⁰2⁸3⁶ | imposible: g0 = C3 + C4 + A8 no tiene ningún su(2) | — |

Lectura. En el sector sin torcer, la única forma, aparte de la nuestra, con campos cargados a la
vez bajo un su(n ≥ 3) y un su(2) es **6A**, con (4, 2) y (6, 2) de su(4) × su(2). Si su(4) se
rompe a su(3) × u(1), cada (4, 2) da un (3, 2) y un (1, 2), el patrón de Pati–Salam. Pero 6A es
vectorial en el marco de Kac (R399), así que estos (4, 2) se cancelan, en el índice, con estados de
los sectores torcidos. Ninguna otra forma da un (3, 2) en el sector sin torcer en su punto de
Gepner. La forma balanceada 1⁷2⁻⁵3⁻⁵6⁷ sigue siendo la única con un (3̄, 2) **quiral** que hemos
podido comprobar sin χ.

**El punto B de Z6-I** (core-17, R377) tiene, bajo su(4) × su(2), un contenido neto
2·(4, 2) + ... Si su(4) se rompe a su(3) × u(1), cada (4, 2) da un (3, 2) y un (1, 2). Es el
patrón de Pati–Salam (el leptón como cuarto color). Allí el su(4) es quiral y hay **dos** copias.

Confianza: **comprobado por código** para el sector sin torcer de las 8 formas con punto de Gepner.
Los sectores torcidos de las otras formas no están calculados (θ falla en 6A y no termina en
1⁻⁵2¹⁰3⁻¹6²). Pueden añadir bifundamentales; un (3, 2) torcido sigue siendo posible.

## 6. R434: ¿es su(3)_B un SU(3)_L de un modelo 3-3-1?

**Los modelos 3-3-1.** Amplían el grupo débil del Modelo Estándar: SU(3)_c × SU(3)_L × U(1)_X,
con la hipercarga Y = β T₈ + X. Así cada doblete de SU(2)_L forma un triplete de SU(3)_L junto con
un estado nuevo. En los modelos estándar (Pisano–Pleitez–Frampton, β = −√3; Singer–Valle–Schechter,
β = −1/√3) los leptones van en tripletes, dos familias de quarks en antitripletes y una en
tripletes. La anomalía de SU(3)_L solo se cancela si se cuentan los 3 colores de los quarks.

**La coincidencia.** En el modelo 3-3-1 «flipped» (Fonseca y Hirsch, arXiv:1606.01109) las tres
familias de quarks son antitripletes de SU(3)_L, Q = (3, 3̄, 1/3), es decir 3 × 3 = 9
antitripletes. La familia del electrón va en un **sextete**, L_e = (1, 6, −1/3), y las otras dos
en tripletes, L = (1, 3, −2/3). Contenido de SU(3)_L: 6 + 2·3 + 9·3̄, es decir **7 3̄ netos + 1
sextete**. Es exactamente el índice de su(3)_B (R399, R431), salvo una conjugación global. En el
vacío R389 (R412), los campos ligeros con carga de su(3)_B son, orientando el sextete como 6:

  5·3 + 12·3̄ + 6 + 8 = (2·3 + 9·3̄ + 6) + 3·(3 + 3̄) + 8,

el contenido flipped más tres pares vectoriales y un octete.

**Por qué la lectura falla** (`flipped331_search`, exacto sobre ℚ):

* **No hay color.** Ninguno de esos campos tiene carga de su(3)_A ni de ningún su(2). Los 9
  antitripletes que harían de quarks no tienen color.
* **No hay U(1)_X.** Buscamos X = combinación de u(1)⁶ con X(6) = −1/3, dos tripletes con
  X = −2/3 y nueve antitripletes con X = +1/3, para todas las elecciones (10 × 220). No hay
  ninguna solución. La razón es simple. El sextete y los 5 tripletes solo tienen carga a lo largo
  de una dirección de u(1)⁶, con cargas 4 (sextete), 2 (×2) y −4 (×3). Por tanto
  X(3) ∈ {X(6)/2, −X(6)}, y el modelo flipped pide X(L) = 2·X(6).
* **La coincidencia del índice está en parte forzada.** Si solo hay un sextete neto, la anomalía
  cúbica obliga a 7 tripletes netos del otro tipo, porque A(6) = 7. En el modelo flipped el 7 sale
  de 9 − 2 (colores × familias menos dos leptones). Aquí sale de 8 − 1 (torcidos menos sin
  torcer).
* **Número de familias.** La regla de los 3-3-1 estándar (familias múltiplo del número de
  colores) no se aplica, porque no hay color sobre su(3)_B.

Confianza: la búsqueda es **comprobado por código**, el contenido del modelo flipped es
**literatura**, y la lectura es **heurística, negativa** en el vacío R389. Queda abierta en otros
vacíos, por ejemplo el de R432, que conserva otro u(1)⁵.

## 7. Qué es conocido y qué es nuestro

**Conocido (literatura):**

* los módulos torcidos de las álgebras de vértices de red: J. Lepowsky, Proc. Natl. Acad. Sci.
  USA 82 (1985) 8295 (no releído); B. Bakalov y V. G. Kac, «Twisted modules over lattice vertex
  algebras», arXiv:math/0402315, §4. Ecuaciones (4.23)–(4.53) releídas para este trabajo;
* los valores de A(R) y la cancelación de anomalías (Weinberg, QFT II, §22.4);
* el modelo 3-3-1 flipped: R. M. Fonseca y M. Hirsch, JHEP 08 (2016) 003, arXiv:1606.01109
  (contenido de fermiones y tabla de anomalías releídos); los 3-3-1 estándar según su
  introducción (Pisano–Pleitez, Frampton; Singer–Valle–Schechter).

**Nuestro** (sin búsqueda en la literatura): la realización numérica del módulo torcido de esta
red de Narain con sus comprobaciones, el contenido su(3) de θ, θ², θ³ sin χ, el (3̄, 2) quiral y el
vacío que lo conserva, el recorrido de formas y la comparación con el 3-3-1.

## 8. Lo que no está hecho

* **Fijar el escalar de σ** sobre T_k desde la fase derecha (invariancia modular). Así se elegiría
  la helicidad de θ³ sin usar la anomalía.
* **Espectro ligero del vacío R432**: matriz de masas, como en R412. Solo hemos usado el índice.
* **Hipercarga** en el vacío R432: ¿hay una dirección de u(1)⁵ (más T₃ de su(2)_7) que dé al
  (3̄, 2) la hipercarga de un doblete de quarks?
* θ², θ³ y θ⁴ de las otras formas, y el punto B de Z6-I por Lepowsky.

## Siguiente paso

1. Espectro ligero y anomalías del vacío R432 (su(2)⁵ ⊕ su(3)² ⊕ u(1)⁵), y búsqueda de una
   hipercarga que haga del (3̄, 2) un doblete de quarks.
2. Fijar el escalar de σ en θ³ por la traza Z(3, 1) del marco original (core-18), para quitar el
   último uso de la anomalía.

## Referencias

* J. Lepowsky, Proc. Natl. Acad. Sci. USA 82 (1985) 8295 (no releído).
* B. Bakalov, V. G. Kac, arXiv:math/0402315, §4.
* R. M. Fonseca, M. Hirsch, «A flipped 331 model», JHEP 08 (2016) 003, arXiv:1606.01109.
* S. Weinberg, *The Quantum Theory of Fields II*, Cambridge University Press, §22.4.
* R410–R413: [core-19.md](core-19.md); R385–R389: [core-18.md](core-18.md); R399:
  [core-14.md](core-14.md); R375–R379: [core-17.md](core-17.md).
