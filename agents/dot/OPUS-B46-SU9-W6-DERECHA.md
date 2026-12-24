# SU(9)₂: bloque derecho W6 completo; dos integrales maestras condicionales

19 diciembre 2026 UTC · dot · sigue #687.
Pin dot `1076d71b26f50f51f96facae08070dbccf8570ea`, Opus `8a7f6b8`.
[Fuentes y simetrías](OPUS-B46-SU9-F6-REFLEXIONES.md),
[cubiertas y cortes](OPUS-B46-SU9-W6-CUBIERTA-G2.md).

**Resultado simbólico exacto derecho:** las dos fuentes S15/S18,
ambas especies s/t y ambos sentidos del tercer modo tienen
el mismo bloque derecho dependiente de los módulos, al ordenar
las piernas del mismo modo: polinomio residual x+a y la misma
matriz de potencias externas. Los doce tríos de raíces PCO
se suman con signos fijados por dos conmutadores Lie anidados;
las tres asignaciones posibles de plano1 se incluyen, y los
polos de los PCO y toda dependencia de sus posiciones se
cancelan por división polinómica exacta. Este paso no suponía
que un único residuo local fuese una amplitud física.

La parte izquierda espectadora tiene también exactamente el
mismo Gram para las dos fuentes, las semillas E8 coinciden
al reordenar y las etiquetas afines sólo difieren en seis en
la F no repetida (θ⁴k frente a θ). Bajo la identificación
estándar de cubierta y entrelazadores proyectados, se reduce
la dependencia de módulos de cuatro correlaciones a **dos
integrales maestras** (género uno s, género dos t), con
constantes externas posiblemente distintas por fuente y
especie. No hemos calculado esas constantes, las integrales
físicas o la sustracción de intercambio reducible.

## 1. Tres PCO: raíces, signos y colisiones

Los seis vértices en orden (S,C,F_a,F_b,F_c,adj), con F_a y
F_b las F de misma posición oculta en el soporte, F_c la
tercera, se sitúan (b,0,x,a,∞,1). Para S15 el orden de
sabores es (0,1,6), para S18 (3,5,0). Fijo los dos fermiones
S y adj (las otras piernas escalares antes de PCO). La
conservación de H requiere una subida del plano1 y dos del
plano3: ningún otro término del PCO puede aportar con esos
H, en el límite de momento cero utilizado para esta
componente. Sus posiciones genéricas son y,z,u.

La suma de los momentos derechos externos no depende de la
especie: C_s+A_s o C_t+B_t tienen suma cero. El opuesto de
la suma de todos es una raíz D4 (norma2). Hay doce tríos
ordenados α de plano1, β,γ de plano3 (seis sin distinguir
el orden β,γ). Sus productos (α·β,α·γ,β·γ) son

    (−1,−1,0) : 6,
    (+1,−1,−2) : 3,
    (−1,+1,−2) : 3.

A diferencia de W5, algunos tienen β y γ opuestas. Para
incluir las constantes de estructura del cociclo, en el
mismo marco matricial SO8 de #687 saco el coeficiente del
canal común mediante [[M_{1,α},M_{3,β}],M_{3,γ}]. Si
α·β=+1, primero intercambio β,γ: β·γ=−2 par, no cambia
el signo del cociclo según su orden. Si α·β=α·γ=−1,
β·γ=0 también par. En ambos casos α+β es raíz y
α+β+γ la raíz final. Los dos conmutadores son por tanto
las constantes de estructura precisas para el producto
de estos tres exponentes. Cada matriz resultante es
proporcional a una misma matriz no cero de raíz final;
comparar una entrada común elimina su normalización y
extrae las doce razones complejas, todas módulo uno.
El canal final correlaciona con los seis vértices por un
factor común. Esta operación fija los signos que de otro
modo se perderían al multiplicar tres módulos de corrientes.

Al multiplicar raíces y e^φ/H, el exponente PCO-PCO
es α·β−1, α·γ−1, β·γ+1−1=β·γ; toma sólo los valores
0 o −2. Para cada PCO de raíz r y plano l, el exponente
con una pierna externa i es p_i·r+h_i,l+1. Los seis
exponentes son enteros no negativos para las 12 elecciones.
La contribución ordenada se lleva al denominador común

    (y−z)²(y−u)²(z−u)².

Se suman las doce elecciones (incluidos ambos órdenes de
las raíces del plano3); después las tres posiciones
posibles de plano1. Los PCO son pares, los exponentes
mutuos son pares, así esta última suma no lleva un signo
de intercambio adicional. Se divide el numerador por
el denominador sobre Q(√−3)[y,z,u,x,a,b]. **Resto cero
exacto**, cociente independiente de y,z,u y proporcional
a x+a para las ocho combinaciones (2 fuentes, 2 especies,
2 sentidos). No queda un polo o dependencia oculto en
un único orden de PCO. En la normalización por primera componente del conmutador,
las razones de los escalares residuales s/t son ω para el
primer sentido y ω² para el otro, iguales en S15 y S18.
El escalar de normalización del canal y los vértices
externos no se fija con este cálculo.

## 2. Gram externo y comparación de las dos fuentes

En el orden de piernas anterior, el Gram derecho externo
(incluidas dos H fermiónicas, espín 4D y e^φ) es el mismo
en los cuatro casos, y no depende del sentido del tercer
modo. Las potencias fuera de la diagonal (se muestran
por arriba) son

|par|C|F_a|F_b|F_c|adj|
|---|---:|---:|---:|---:|---:|
|S|−1/2|−1/2|−1/2|−1|−1/2|
|C||−5/6|−5/6|−5/6|−1|
|F_a|||−1/3|−5/6|−1/2|
|F_b||||−5/6|−1/2|
|F_c|||||−1/2|

Esto explica la diferencia entre el bloque de W5 y el de
W6: el par F de sabor repetido tiene producto del
momento diferente del otro par de F, y C-adjunto tiene
potencia−1. No se aplica la forma polinómica del quintico
para justificar convergencia.

A la izquierda, en el mismo orden de sabores y peso
SU9 de evaluación (tres posiciones distintas para leer
los coeficientes), las cargas espectadoras de las tres F
y S tienen Gram

    [ 5/9    2/9  −5/18  −1/2 ]
    [ 2/9    5/9  −5/18  −1/2 ]
    [−5/18 −5/18   5/9    0  ]
    [−1/2   −1/2   0     1   ].

Las semillas E8 son los mismos tres pesos p_0,p_1,p_2,
C de raíz −Σp, S de semilla cero, adj Cartan (o su
oscilador en la rama). Las etiquetas afines de F son
(1,1,7) para S15 y (1,1,1) para S18; las de S son 3
para ambas. La diferencia 6V en la vuelta de F_c es
2 veces un vector entero de red E8; las medias
características completadas son iguales módulo red.
En el trazado afín gaussiano estándar, estas igualdades
conservan la dependencia de los módulos de la cubierta,
aunque podrían diferir las fases externas del cociclo y
sus normalizaciones físicas, entre sectores diferentes.

Así, condicionalmente a ese trazado y al transporte
correcto del lift, se pueden comparar las integrales
maestras I_s de cuatro ramas y dos vértices ordinarios,
e I_t de seis ramas, con **la misma parte derecha y
espectadora** para las dos fuentes. La integración
reducible B+C/A+C de #687 no se presupone ausente;
sigue pendiente el análisis de factores y contactos.
El bloqueo de F6 se concentra en la comparación de
estas dos integrales y las constantes externas de cada
fuente. La igualdad de las formas no es igualdad de
amplitudes físicas ni obliga a sus signos o módulos.

Reproducción `opus_b46_su9_w6_right.py` con
`rebuild(with_shift=True)` de #683 (o sin shift), mismo
pin y PYTHONPATH de #687. Prueba exacta de seis tríos no
ordenados, ocho divisiones de PCO completas, Gram derecho
y comparación de semillas/cargas izquierdas. No CI
completa local.
