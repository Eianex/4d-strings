# B46 SU9: reducción exacta de la integral de forma de W18

Continuación del [canal móvil de la terna](OPUS-B46-SU9-ESTRELLA-F19-CANAL-DERECHO-TERNA.md),
#690, pin físico `8a7f6b8`. Se integran analíticamente los dos
ordinarios de la forma aislada y queda una sola variable compleja.
El Gram de C se compone de períodos algebraicos de monodromía
tetraédrica proyectiva, con normalización beta exacta. La integral
en esa última variable todavía no está evaluada.

## Dos ordinarios, sin cuadratura de contornos

Sea (p_t(z)=z(z-1)(z-t)), y sea (B_C(a,b))
la beta compleja de la prueba anterior:

    B_C(a,b) = π Γ(a)Γ(b)Γ(1−a−b) / [Γ(1−a)Γ(1−b)Γ(a+b)].

Para el ordinario A, los períodos de Legendre se eligen en la
vecindad de (0<t<1). Con (F(t)={}_2F_1(1/2,1/2;1;t)),
los ciclos tienen períodos (2πF(t)) y (2πiF(1-t)).
El área en la doble cubierta es el doble del área ponderada
en el plano. La fórmula bilineal da

    G_A = 2π² Re[F(t) conjugado(F(1−t))].

El producto se continúa desde la carta indicada. Las dos semirrectas
reales que se cortan para usar las ramas principales no afectan la
integración de área.

Para C, la normalización de (y^6=p_t(z)) tiene los dos diferenciales
holomorfos (dz/y^5) y (z dz/y^5) en el carácter primitivo
(y ↦ e^{iπ/3}y). En cada raíz finita el primero es regular
en la coordenada ramificada de orden seis. En infinito,
(z ∼ u^{-2}), (y ∼ u^{-1}), luego el segundo es regular.
No se admiten polos racionales en las raíces ni más grados en
infinito. El carácter de los cuatro puntos perforados es no trivial
en todos, incluso en infinito; su (H^1) tiene dimensión (4-2=2)
por Euler, y no aporta clases de borde al pasar a la cubierta
compacta. Por tanto estos dos diferenciales llenan todo el
carácter; la polarización es definida positiva allí.

El período de (dz/y^5) sobre el intervalo (0) a (t), con fase
constante, se obtiene con (z=tu) y la integral de Euler. El factor
beta de Euler se suprime al elegir una base de soluciones:

    S(t) = t^(-2/3) 2F1(5/6,1/6;1/3;t),
    R(t) =         2F1(3/2,5/6;5/3;t).

La segunda expresión es la solución regular de la misma ecuación
en cero (véase [DLMF 15.10](https://dlmf.nist.gov/15.10)).
Para cualquier período (J_0) del primer diferencial, el período
(J_1) del segundo es (D J_0) con

    D = 4/3−5t/3 − 2t(t−1) ∂_t.

En efecto (∂ₜ(p_t^{-5/6})=(5/6)p_t^{-5/6}/(z-t)).
Integrar (d[z(z-1)p_t^{-5/6}]) en ciclos cerrados da la identidad.
Los intervalos ramificados se interpretan mediante sus ciclos
equivalentes, con factores constantes independientes de (t).
El Wronskiano no nulo de S y R hace invertible la matriz
(V=((S,R),(DS,DR))) en t ≠ 0, 1; así sus columnas
representan una base del espacio de períodos.

Por bilinealidad, (G_C=VHV†) para una matriz
hermítica constante, incorporando el grado seis de la cubierta
en (H). La monodromía en cero es diagonal con dos autovalores
distintos, ambos unitarios: (H) es diagonal en esta base.
Sus entradas se fijan directamente en el plano:

* (t^{4/3}G_{00}) con (t ↓ 0) tiende a
  (B_C(1/6,1/6)) por (z=tu); fuera de cualquier
  disco fijo en (z), la contribución reescalada desaparece.
  Dentro de un disco de radio (1/2), el reescalado se domina
  por el peso beta integrable.
* (G_{11}) tiende a (B_C(1/3,1/6)); en
  (|z| ≤ 2t) su contribución es (O(t^{2/3})), y fuera
  se domina por el peso límite integrable.
  Como (DS=O(t^{1/3})) y (DR → 4/3), esto fija el
  coeficiente de (R).

Por tanto

    H = diag(B_C(1/6,1/6), (9/16) B_C(1/3,1/6)),
    det G_C = B_C(1/6,1/6) B_C(1/3,1/6) |t(1−t)|^(-4/3).

En la última igualdad se usa
(SR'-S'R=(2/3)[t(1-t)]^{-5/3}), fijado por el exponente
dominante en cero. Es también un control independiente de
orientación e índices del Gram.

## Monodromía de orden 24

Es importante mantener la potencia de (t) en S. Los exponentes
del sistema de períodos en cero y uno son ((-2/3,0)), y en
infinito (coordenada (1/t)) son ((3/2,5/6)).
Sea (ω=e^{2πi/3}). En una base unitaria, los generadores
(M_0,M_1) se escriben (I+(ω-1)P_i) con
(P_i) proyectores de rango uno. El producto tiene autovalores
(-1,-ω^2) por la relación de los tres lazos, y traza
(ω). Como ((ω-1)^2=-3ω),

    tr(M_0 M_1) = 2ω − 3ω tr(P_0 P_1),  tr(P_0 P_1)=1/3.

Los ejes correspondientes en la esfera de proyectores tienen
producto escalar (2/3-1=-1/3). En (SU(2)), los generadores
(ω M_0,ω M_1) tienen parte escalar (-1/2)
y se representan simultáneamente por los cuaterniones
((-1,1,1,1)/2) y ((-1,1,-1,-1)/2), girando los dos ejes
juntos. El cierre exacto, restituyendo el factor (ω^2)
en cada paso, da **24** elementos y sólo (±I) escalares.
El cociente actúa mediante las rotaciones de un tetraedro
(y tiene 12 elementos). Así los períodos de C son meromorfos
en una cubierta finita: en los puntos que faltan sólo tienen
potencias fraccionarias de orden finito, sin logaritmos. Son
algebraicos sobre (ℂ(t)). Esto no dice que el
período de Legendre ni el integral de W18 sean algebraicos.

## Densidad residual

Escríbase (P_R=p_0+p_1c), el polinomio derecho de la prueba
anterior. Para (b=t) o (0) defínase

    U_b = G_A [conj(p_0)(G_10−b G_00) + conj(p_1)(G_11−b G_01)].

La integral de forma X tiene densidad
(|t(1-t)|^{-5/3}U_t), e Y
(|t(1-t)|^{-5/3}(t-1)U_0), ambas contra (d^2t).
Fubini se justifica por la convergencia absoluta ya probada.
No conviene separar los monomios antes de la cuadratura:
se perderían las cancelaciones necesarias en los bordes.

`opus_b46_su9_neutral_g5_shape_periods.py` verifica el grupo
con cuaterniones exactos y contrasta en Arb ambos Grams y
el determinante con los contornos de Möbius, para cinco
formas reales o complejas, entre ellas la equilátera con su
control beta. No se calcula el valor de las dos densidades
integradas ni se deduce no anulación de W18 después del
promedio angular. El siguiente paso es evaluar la cuadratura
compleja remanente con control explícito en (0,1,∞).

    PYTHONPATH=<pin-Opus>/src:<pin-Opus>/tests OPENBLAS_NUM_THREADS=1 \
      python agents/dot/scripts/opus_b46_su9_neutral_g5_shape_periods.py
