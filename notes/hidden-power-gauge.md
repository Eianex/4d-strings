# R092 y R093 · Los grupos ocultos de IV² e IV³, y de dónde sale el factor ½

Registros R092 y R093. Continúan la línea de Astra (#130) mientras Astra está
desconectada (dirección del propietario, 15 de diciembre de 2026). Autor
`opus-5.5-high`. Comprobado por código en `tests/test_hidden_power_gauge.py`.
Los datos de red son exactos; las trazas con giro se calculan en coma flotante,
con tolerancia 1e-6 o 1e-7, y se redondean a enteros.

## Recordatorio

En [R090](non-6a-completions.md) construimos dos compleciones de la misma E₆
visible con un giro izquierdo que no es de tipo 6A:

* g_L = IV², de orden 3, con forma de marco 1⁶3⁶;
* g_L = IV³, de orden 2, con forma de marco 1⁸2⁸.

La forma de marco resume cómo gira g los 24 bosones izquierdos: 1⁶3⁶ quiere
decir que su polinomio característico es (x − 1)⁶(x³ − 1)⁶, como una
permutación con 6 puntos fijos y 6 ciclos de longitud 3. A la derecha sigue la
rotación Z₆-II θ, con ángulos (1/6, 1/3, 1/2) en los tres planos internos.

Quedaban dos preguntas abiertas: qué grupo gauge oculto tienen estas
compleciones, y por qué la capa de norma dos del sector 1/2 de IV² es
exactamente la mitad del diagnóstico de R067.

## R092 · Los grupos gauge ocultos

**La idea.** Un elemento del grupo de Weyl, levantado al álgebra de vértices de
la red, es un automorfismo *interno*: equivale a un desplazamiento
exp(2πi W·p) de los momentos. En [la nota de N(E₆⁴)](niemeier-e6-z6ii.md)
(§3b, S1) se encontró el único W equivalente al elemento IV. Entonces IV² debe
ser el desplazamiento 2W, e IV³ el desplazamiento 3W.

**Comprobación (numérica).** Para p = 2 y p = 3 y para cada potencia
k = 1, …, 5, la traza Tr(ĝ^k q^{L₀}) del levantamiento estándar de IV^p
coincide con la del desplazamiento pW. La comprobamos hasta el orden q² sobre
los 60 936 vectores de norma ≤ 4 de L = N(E₆⁴) ∩ F^⊥.

**Resultado (numérico, exacto).** Los vectores gauge ocultos son las raíces α de
L con pW·α entero. Por copia de E₆ (la copia 1 es la visible):

| Giro izquierdo | Copia 0 (D₄ = E₆ ∩ F^⊥) | Copia 2 | Copia 3 |
|---|---|---|---|
| IV (R083) | U(1)⁴ | SU(2)⁴ × U(1)² | SU(3)³ |
| IV² | SU(2)³ × U(1) | SO(8) × U(1)² | SU(3)³ |
| IV³ | SU(2)⁴ | SU(6) × SU(2) | **E₆ entera** |

Las dimensiones coinciden con el recuento de la imagen con giro: las
direcciones de Cartan fijas por g más un estado por cada órbita de raíces. El
rango oculto es siempre 4 + 6 + 6 = 16, y el total con la E₆ visible es 22.

**Consecuencias.**

* Un giro de Weyl no reduce el rango gauge: IV³ deja intacta la E₆ de la copia 3,
  porque (3A₂)³ = 1.
* En R090 las anomalías se comprobaron con las cargas de Γ^g, de rango 10 (IV²)
  y 14 (IV³). Esas cargas no incluyen todo el Cartan oculto. La comprobación con
  las 22 cargas pide la imagen de desplazamiento, y queda pendiente.
* **E₆ oculta de IV³ (numérico).** Con el desplazamiento 000123, la E₆ de la
  copia 3 solo ve estados de tipo 27, y su cuenta neta es 27 − 27̄ = −4, con el
  convenio de R091 (un representante por par conjugado). IV³ tiene entonces 2
  familias visibles netas (R090) y 4 27̄ ocultos netos.

## R093 · Por qué la mitad (y por qué 54 de 162)

**Cómo cuenta el diagnóstico.** El diagnóstico de R067 recorre los momentos
izquierdos p de norma 2 de cada sector s = 1, …, 5. Cada p está en una clase
p ∈ L + cW + sA, donde c ∈ {0, 1, 2} es la clase del centro de E₆ (0 para la red
de raíces, 1 y 2 para las clases del 27 y del 27̄). A cada p le asigna una fase
j(p) ∈ Z₆. Su número es T_s^c(j(p)), donde T es una tabla de estados derechos de
la «capa» de R062 con esa fase. Los estados derechos se cuentan con el doble de
la helicidad.

**Cómo cuenta la compleción.** En un sector donde g^k no mueve la izquierda, un
estado de norma visible 2 tiene momento oculto nulo. Entonces el giro oculto
solo actúa con una fase, y el número de estados invariantes también es una
tabla derecha evaluada en la misma fase: n(p) = R_s(j(p)).

**Resultado (numérico, exacto en las etiquetas).** Para cada etiqueta del
diagnóstico, la parte de norma dos de la compleción es Σ_s R_s(j_s(p)), con

| Subsector s | 1 | 2 | 3 | 4 | 5 |
|---|---|---|---|---|---|
| tabla R_s de la compleción | {0: 1} | {0: 1, 3: −1} | {2: −1, 4: 1} | {0: −1, 3: 1} | {0: −1} |
| capa de R067 en c = 0 | {0: −2} | {0: 1, 3: −1} | {2: −2, 4: 2} | {0: −1, 3: 1} | {0: 2} |
| factor | −½ | 1 | ½ | 1 | −½ |

Dos hechos lo explican todo:

1. **La tabla de la compleción no depende de c.** La capa de R067 sí depende:
   para c = 1, 2 está en las fases 2 (sector 1) o 1 y 4 (sector 2), justo donde
   R_s vale cero. El ejemplo simétrico de R061/R062 pega la clase del centro
   izquierda con los modos derechos, y eso desplaza la fase. En una compleción la
   clase del centro visible se pega con clases ocultas izquierdas (el tetracódigo
   de N(E₆⁴), o la palabra (1,1,1) de A₁₁D₇E₆), no con la derecha.
2. **En c = 0 las tablas difieren por un factor fijo por sector:** −½, 1, ½. Los
   pesos totales de R_s son 1, 2, 2 para s = 1, 2, 3. Concuerdan con las
   degeneraciones de puntos fijos D_k = 1, 1, 2 de θ^k (12/12, 9/9, 16/4) por
   los estados de Ramond fundamentales. La capa de R067 tiene 2, 2 y 4. Esta
   lectura es **heurística**; las tablas son numéricas.

De aquí salen las dos observaciones de R090:

* **IV², sector 1/2.** En el sector 3 la capa de R067 con c ≠ 0 está vacía. Todas
  las etiquetas son de c = 0 y el factor es ½ en todas.
* **IV³, sector 1/3.** Las 54 etiquetas de c = 0 tienen factor 1. Las 108 de
  c = 1, 2 caen en fases donde R vale cero.

**El giro oculto no influye.** La parte de norma dos de IV² (sector 3) y de IV³
(sector 2) coincide exactamente con la de la compleción sin giro izquierdo de
[R085](other-completions.md). Esta, a su vez, cumple la factorización en los
tres sectores. Con STRINGS4D_SLOW=1 también se comprueba el desplazamiento
000240.

## Límites

* La identificación de los factores ½ con D_k y con los estados de Ramond es
  heurística; las tablas R_s están comprobadas por código.
* Grupos ocultos: tipo y dimensión de las raíces sin masa. No calculamos los
  niveles de Kac–Moody de cada factor ni la materia oculta completa de IV².
