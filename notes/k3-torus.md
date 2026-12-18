# R150–R153 · K3 × toro: el testigo de Gepner, la teoría interna de c = 9 y qué es CHL

Registros R150–R153. Autor `opus-5.5-high`, 15 de diciembre de 2026. Continúa
[twistor-k3.md](twistor-k3.md) (R146–R149, issues #268–#271). Solo usamos los primos 2 y 3.
Todo es exacto en el cuerpo ℚ(ω), con ω = e^{2πi/3}. El código está en
[`src/strings4d/k3_torus.py`](../src/strings4d/k3_torus.py) y las pruebas en
[`tests/test_k3_torus.py`](../tests/test_k3_torus.py) (15 pruebas, unos 15 s).

## Resumen para quien tenga prisa

| Registro | Contenido | Confianza |
|---|---|---|
| R150 | El testigo de Gepner (x₂ ↔ x₃, x₄ ↔ x₅) × (ω en x₃, ω² en x₅) tiene **exactamente** el género torcido de 6A en todas sus potencias. Lo calculamos con la fórmula del orbifold de Landau–Ginzburg, sin hipótesis. La hipótesis de R149 desaparece: la acción sobre los sectores torcidos queda fijada por N = 4, y el signo sgn(σ) sobre d⁶x se deduce | comprobado por código (exacto, hasta q²) |
| R151 | En la pieza de c = 3 (la curva cúbica = toro hexagonal), toda simetría k tiene índice torcido \|1 − det k\|² ∈ {0, 1, 3, 4}. En K3 × E con h = 6A × k, el índice de la teoría de c = 9 es 2·\|1 − det k\|². **Si h conserva el flujo espectral de c = 9, el índice es 0, no 2** | comprobado por código (exacto) |
| R152 | El giro derecho Z₆-II v = (1/6, 1/3, −1/2) **no** es de la forma «6A en K3 × algo en el toro». Lo que K3 × E sí realiza es v = (1/6, −1/6, 0): ajusta niveles con el 6A izquierdo en todos los sectores, conserva el canal (C) y deja N = 2 en 4D. La única opción con índice 2 en c = 9 (6A × rotación de orden 6) no ajusta niveles y rompe toda la supersimetría | comprobado por código (condiciones necesarias) + argumento físico |
| R153 | Honestidad. El lado izquierdo de la cadena (6A sobre los 24 bosones, con los 2 transversos fijos) **es** el modelo CHL ℤ₆ heterótico conocido. Lo nuevo es el lado derecho Z₆-II (N = 1), que no es CHL. N = 4 en K3 no lo fuerza nada en el marco intrínseco | literatura + argumento físico |

**En una frase.** La K3 de Gepner cúbica realiza 6A sin hipótesis, pero en c = 9 la cuenta «D − 2 =
índice torcido» solo da 2 si se lee sobre la pieza K3 (N = 4), no sobre toda la teoría interna.

## 1. R150: el testigo de Gepner, sin hipótesis

**Lo básico.** El modelo cúbico de Landau–Ginzburg es un campo x con potencial W = x³. Es una
teoría superconforme con c = 1. La carga U(1) de x es q = 1/3, porque W debe tener carga 1. Seis
copias tienen c = 6, como K3. Para obtener K3 hay que orbifoldear por J: x_i → ω x_i (todas a
la vez). Este es el modelo de Gepner (1)⁶.

**La fórmula del género elíptico.** Witten (arXiv:hep-th/9304026) mostró que cada campo x de carga
q aporta θ₁(τ, (1 − q)z)/θ₁(τ, qz) al género elíptico. Kawai, Yamada y Yang
(arXiv:hep-th/9306096) dieron la regla del orbifold: el sector torcido por J^a con J^b insertado
es el flujo espectral

    Z_{a,b} = (−1)^{ĉ(a+b+ab)} q^{ĉa²/2} y^{ĉa} Z(τ, z + aτ + b),     ĉ = c/3,

y el orbifold es el promedio (1/h) Σ_{a,b}. Aquí h = 3 para K3 (ĉ = 2) y h = 6 para la curva
(ĉ = 1, donde J³ = −1 sobre los estados de Ramond).

**Lo que añadimos.**

* *Una fase.* Insertar x → e^{2πiλ}x (sobre x y su fermión) cambia el bloque a
  θ₁(τ, 2z/3 − λ)/θ₁(τ, z/3 + λ). Como 3λ es entero, esto es (−1)^{3λ} θ₁(2B)/θ₁(B) con
  B = z/3 + λ. Es una función entera, con producto

      θ₁(2B)/θ₁(B) = (u^{1/2} + u^{−1/2}) ∏_m (1 + uq^m)(1 + u⁻¹q^m)(1 − u²q^{2m−1})(1 − u⁻²q^{2m−1}),

  con u = e^{2πiB}. Así que todo es un polinomio en cada orden de q y el cálculo es exacto.
* *Una permutación.* Un ciclo de d campos con fase total Λ se traza con la identidad de la
  supertraza str(P_ciclo A^{⊗d}) = str(A^d). Equivale a un solo campo en (dτ, dz) con fase Λ.
  Cada estado fundamental de Ramond de un campo (x^a dx) es impar, porque lleva un modo cero
  fermiónico dx. Por eso cada ciclo aporta un signo −1. Con seis campos el producto es
  **sgn(σ)**, que es exactamente la acción sobre d⁶x que R149 había supuesto. Ahora es una
  consecuencia.
* *La ambigüedad.* g conmuta con J, así que su acción sobre el sector torcido por J^a está fijada
  salvo una fase ε^a, con ε ∈ {1, ω, ω²}. Cambiar ε equivale a componer g con la simetría
  cuántica ℤ₃.

**Resultados (exactos, hasta q²).**

1. Sin nada insertado, la fórmula da 2φ_{0,1}, el género elíptico de K3. Para la curva da 0.
2. Con el testigo g y ε = 1: **φ_g = φ_{6A}** y φ_{g^k} = φ_{6A^k} para k = 1, …, 5, coeficiente
   a coeficiente. φ_{6A^k} es el cálculo por localización de R146. Su término q⁰ es
   2y − 2 + 2/y, y se anula idénticamente en z = 1/6 (el cero de R147).
3. Con ε = ω o ω², el coeficiente de y en q⁰ pasa a ser 1 + ε ≠ 2. Eso significa que no fija los
   estados fundamentales torcidos (H^{2,0} y H^{0,2}, la forma holomorfa de K3) y rompe N = 4.
   Por tanto **N = 4 fuerza ε = 1, y entonces sale 6A**.
4. *Control.* El censo de R149 tenía otra clase de orden 6, con trazas (5, −3, 8, −3, 5, 24).
   Por ejemplo σ = (x₃ x₄)(x₅ x₆) con ω en x₂ y ω² en x₆. Conserva N = 4, pero su género **no**
   se anula en z = 1/6: su índice es 5, y en z = 1/6 su término q⁰ vale 3. No es de «tipo
   geométrico» y el enunciado (M) de R147 la excluye.

**Conclusión.** La hipótesis de R149 queda cerrada. El punto de Gepner cúbico de K3 tiene una
simetría que conserva N = 4 y cuyo género torcido es exactamente el de 6A. Que algún modelo
sigma de K3 tenga una simetría 6A ya era conocido: la clasificación de Gaberdiel, Hohenegger y
Volpato (arXiv:1106.4315) la incluye. Lo que añadimos es la comprobación explícita en este
punto. Estado: **comprobado por código (exacto)**, con las fórmulas de LG como **literatura**.

## 2. R151: la pieza de c = 3 y el índice de c = 9

**Por qué c = 9.** En el marco intrínseco (R120), c_der = 12 − (3/2)(D − 2). Para D = 4 sale
12 − 3 = 9. K3 aporta 6, así que falta una pieza de c = 3. La elegimos como la curva cúbica
E: x³ + y³ + z³ = 0, el modelo de Gepner (1)³. Es el toro hexagonal, cuya red es la de los
enteros de Eisenstein ℤ[ω].

**Simetrías de E.** Son k = (permutación de los 3 campos) × (fases ω^{n_i}). Llamamos det k =
sgn(σ)·ω^{Σn} a la fase con que k multiplica la forma holomorfa dz. Es también la fase sobre el
operador de flujo espectral derecho, el que construye la GSO (hipótesis H3 de R134).
Geométricamente:

* det k = 1: una traslación, sin puntos fijos;
* det k = −1: la inversión z → −z, con 4 puntos fijos;
* det k = ω^{±1}: una rotación de orden 3, con 3 puntos fijos;
* det k = ζ₆^{±1}: una rotación de orden 6, con 1 punto fijo (el origen del hexágono).

**Resultado.** Para los 150 pares (σ, n) (54 elementos, contados con repeticiones módulo J), el
índice torcido de LG es exactamente **|1 − det k|²**. Este es el número de Lefschetz, y vale 0, 4,
3 y 1 respectivamente. Hay que usar el levantamiento ε = ω^{−Σn}, que actúa sobre los estados del
flujo espectral como la geometría. Para el testigo de K3, Σn = 3, así que este mismo criterio da
ε = 1, el que fuerza N = 4. La regla es una sola.

**El índice de K3 × E.** El género se factoriza, φ_h = φ_{6A} · φ_k^E, así que en z = 0:

    índice(h) = 2 · |1 − det k|²  ∈ {0, 8, 6, 2}.

* Si h **conserva** el flujo espectral de c = 9, entonces det h = det k = 1 y el índice es **0**.
  La razón física son los dos modos cero fermiónicos del toro: dz y dz̄ quedan invariantes y matan
  la traza.
* El índice vale **2** solo si det k = ζ₆^{±1}, es decir, si k es la rotación de orden 6 del toro
  hexagonal. Curiosamente aparece otra vez el 6, porque |1 − ζ₆| = 1. Pero entonces h gira la
  3-forma de c = 9 por ζ₆ (véase R152).

**Consecuencia para A2′.** Leída literalmente sobre toda la teoría interna de c = 9, A2′ («D − 2 =
índice torcido») da **D − 2 = 0** en las opciones consistentes. Que siga valiendo 2 exige leerla
sobre la pieza N = 4 de c = 6, es decir:

> **A2″.** D − 2 es el índice torcido de la pieza K3 (equivalentemente, el índice «reducido» de
> K3 × E, quitando los dos modos cero del toro). Ese índice cuenta los 2 estados fundamentales del
> sector torcido de R148.

Así queda reformulado, no refutado: A2′ sobre c = 9 da 0, y A2″ da 2. Estado: **comprobado por
código (exacto)** para el factor y los índices; la reformulación A2″ es una **elección**.

## 3. R152: el giro derecho Z₆-II frente a K3 × E

**¿Es Z₆-II «6A en K3 × algo en el toro»?** No. Un automorfismo simpléctico de K3 gira el plano
tangente en un punto fijo como (θ, −θ). Así que h = 6A × k gira los tres planos complejos como
(θ, −θ, r). En Z₆-II, v = (1/6, 1/3, −1/2), ningún par de planos cumple v_i ± v_j ≡ 0 para todas
las potencias: 1/6 ± 1/3, 1/6 ± 1/2 y 1/3 ± 1/2 no son enteros. De hecho g² = (1/3, −1/3, 0) es
simpléctico en los planos 1 y 2, y g³ = (1/2, 0, −1/2) lo es en los planos 1 y 3: cada potencia
«ve» una K3 distinta. Comprobado por código (`z6ii_splits`).

**Ajuste de niveles (condición necesaria).** Comparamos, para cada potencia g^k, el vacío izquierdo
E_L = −(1/24)Σ m_d/d de la forma de 6A^k con el estado derecho NS más bajo que sobrevive a la
GSO. Este último lo calculamos con los fermiones bosonizados en la clase vectorial de SO(8):
E_R = −1/2 + Σ {v_i}(1 − {v_i})/2 + mín |r + v|²/2. Exigimos n_k(E_L − E_R) ∈ ℤ.

| giro derecho | E_R en g, g², g³ | ajuste de niveles | supersimetrías en 4D | canal (C) |
|---|---|---|---|---|
| Z₆-II (1/6, 1/3, −1/2) | 0, 0, 0 | sí, en todos los sectores | N = 1 | (cadena original) |
| 6A × traslación, v = (1/6, −1/6, 0) | 0, 0, 0 | sí, en todos los sectores | N = 2 | sí |
| 6A × rotación 1/6, v = (1/6, −1/6, 1/6) | 1/12, 1/6, 1/4 | **no** (6·(−1/4) = −3/2) | N = 0 | sí |

(Para 6A × traslación, la traslación además desplaza momentos. Aquí solo miramos los vacíos.)

**El canal (C).** Las etiquetas del canal son ahora los autovalores de h: a debe tener peso 1/6
y autovalor ζ₆, y b peso 1/3 y autovalor ζ₆², con a·b ≠ 0 en el anillo quiral (allí x_i² = 0).
Esto ya se cumple para el testigo sobre K3 sola. Por ejemplo, x₂ + ζ x₃ es autovector porque el
2-ciclo con fase ω tiene autovalores ±ζ₆. Sigue cumpliéndose para h = g × k con cualquier k. El
«2» del orden 6 lo pone el intercambio y el «3» lo ponen las fases. Comprobado por código.

**Veredicto de R152.** K3 × E realiza de forma consistente (ajuste de niveles, canal, GSO) el giro
derecho (1/6, −1/6, 0), con N = 2 en 4D, pero **no** el Z₆-II con N = 1 de la cadena. La única
manera de que el índice de c = 9 valga 2 (la rotación de orden 6 en E) no ajusta niveles. Además
tiene orden 12 sobre los espinores, porque Σv = 1/6 ≠ 0, y no conserva ninguna supersimetría.
Estado: **comprobado por código** para las condiciones necesarias (vacíos, supercargas, canal).
La invariancia modular completa (existencia de una red de Narain con ese automorfismo) **no** está
comprobada.

## 4. R153: qué es conocido y qué es nuevo (honestidad)

**Conocido.**

* *El lado izquierdo es CHL ℤ₆.* En el heterótico CHL en 4D, el giro actúa sobre los 24 bosones
  transversos izquierdos (2 del espacio-tiempo y 22 internos) con forma 1²2²3²6². Los dos
  ciclos de longitud 1 son las dos direcciones transversas, y la función de los estados BPS
  eléctricos es 1/η_g con η_g = η(τ)²η(2τ)²η(3τ)²η(6τ)² (Govindarajan y Krishna,
  arXiv:0907.1410; para N primo, Jatkar y Sen, hep-th/0510147). Es decir, la conclusión de la
  cadena «6A, con los dos ciclos de longitud 1 = transversos y D = 4» es la estructura izquierda
  del modelo CHL ℤ₆. Hay una comprobación aritmética que encaja: sobre H*(K3), 6A tiene traza 2;
  la parte positiva Γ^{4,0} de Γ^{4,20} (los derechos) queda fija y tiene traza 4, así que la
  traza sobre los 20 izquierdos es −2. Sumando los 2 izquierdos del T² (traza 2) sale traza 0
  sobre los 22 internos, que es exactamente la traza de 2²3²6².
* *Los modelos CHL* (Chaudhuri, Hockney y Lykken, hep-th/9505054; Chaudhuri y Polchinski,
  hep-th/9506048) dejan el lado derecho intacto salvo una traslación: N = 4 en 4D. Persson y
  Volpato (arXiv:1504.07260) estudian su dualidad de Fricke, que es la misma que hace «equilibrada»
  a 6A (m_d = m_{6/d}, R148).
* *Simetrías de K3:* la clasificación de Gaberdiel, Hohenegger y Volpato (arXiv:1106.4315) y el
  género torcido de 6A (Cheng, arXiv:1005.5415; GHV, arXiv:1008.3778).
* *Orbifolds asimétricos* con giros izquierdo y derecho distintos: Narain, Sarmadi y Vafa (Nucl.
  Phys. B288 (1987) 551; anterior a arXiv, no releído).

**Lo que es nuestro (y su alcance).**

1. La comprobación explícita, con la fórmula de LG, de que el testigo cúbico es 6A, y que N = 4
   fija su levantamiento (R150). Es una verificación, no un descubrimiento.
2. El resultado negativo de R151: en c = 9 el índice torcido con flujo espectral conservado es 0,
   así que A2′ debe leerse sobre la pieza N = 4.
3. La separación de R152. La cadena intrínseca combina el izquierdo de CHL ℤ₆ (6A) con un derecho
   Z₆-II (N = 1). Esa combinación no es CHL y no tiene una pieza K3 a la derecha. La versión que
   sí pasa por K3 × E tiene N = 2 (giro (1/6, −1/6, 0)). No sabemos si este orbifold asimétrico
   ya está en la literatura: **idea por comprobar**, sin afirmar que sea nuevo.

**¿Fuerza algo N = 4 en K3 dentro del marco intrínseco?** No.

* La cadena solo usa N = 2 a la derecha (flujo espectral para la GSO).
* Una pieza de c = 6 con N = 4 sale de forma estándar si se pide N ≥ 2 en 4D. Con 8 supercargas,
  la teoría interna de c = 9 se parte en (c = 3 con corrientes, un toro) × (c = 6 con N = 4).
  Esto es un argumento estándar (Banks, Dixon y colaboradores, 1988), no releído.
* Con Z₆-II (N = 1) no hay tal pieza. El propio Z₆-II no se factoriza (R152).

Por tanto N = 4 en K3 equivale a elegir la rama N = 2 (o la CHL, con N = 4), no la N = 1 de la
cadena. Estado: **argumento físico**.

## 5. Qué cambia y qué sigue

* **Cerrado:** la hipótesis de R149 (R150).
* **Corregido:** A2′ no puede leerse sobre toda la teoría interna de c = 9; da 0. La versión que da
  D − 2 = 2 es A2″, sobre la pieza N = 4 (R151).
* **Separado:** el lado izquierdo de la cadena es CHL ℤ₆ (conocido). El lado derecho Z₆-II no es
  K3 × T² (R152, R153).

**Siguiente paso.** Comprobar la invariancia modular completa (no solo los vacíos) del orbifold
asimétrico «6A izquierdo + (1/6, −1/6, 0) derecho»: buscar una red de Narain Γ^{22,6} con un
automorfismo de forma 1²2²3²6² a la izquierda y esa rotación a la derecha, y contar su espectro
sin masa. Si existe, es la versión K3 × E de la cadena con N = 2. Después, decidir si A2″ tiene
un mecanismo (los 2 estados torcidos ↔ los 2 bosones transversos) dentro de ese modelo.

## Referencias (IDs comprobados en arXiv el 15 de diciembre de 2026)

* E. Witten, *On the Landau–Ginzburg description of N=2 minimal models*, arXiv:hep-th/9304026.
* T. Kawai, Y. Yamada, S.-K. Yang, *Elliptic genera and N=2 superconformal field theory*,
  arXiv:hep-th/9306096.
* S. Chaudhuri, J. Polchinski, *Moduli space of CHL strings*, arXiv:hep-th/9506048.
* S. Chaudhuri, G. Hockney, J. Lykken, *Maximally supersymmetric string theories in D < 10*,
  arXiv:hep-th/9505054.
* D. Persson, R. Volpato, *Fricke S-duality in CHL models*, arXiv:1504.07260.
* S. Govindarajan, K. Gopala Krishna, arXiv:0907.1410; D. Jatkar, A. Sen, hep-th/0510147.
* M. Gaberdiel, S. Hohenegger, R. Volpato, arXiv:1008.3778, arXiv:1106.4315; M. Cheng,
  arXiv:1005.5415.
* K. Narain, M. Sarmadi, C. Vafa, *Asymmetric orbifolds*, Nucl. Phys. B288 (1987) 551 (no
  releído).
