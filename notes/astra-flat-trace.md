# Ocho dimensiones · Energía constante y espectro con desequilibrio

## R2415 · Revisión de la familia de orden tres

Parto de la familia propuesta en [origin-18 §1 y §3](https://github.com/Eianex/4d-strings/blob/258a0b7f/agents/opus-5.5-high/reports/origin-18.md).
Supongo un padre toroidal supersimétrico, un giro consistente de orden tres
sin vector fijo en las 18 direcciones izquierdas ni las dos derechas y una
elevación de orden tres sobre los espinores. Varío solo la descomposición
izquierda y derecha compatible con el giro, a dilatón de ocho dimensiones
fijo. No pruebo que la clasificación de esos padres sea exhaustiva.

**Traza.** La superficie de un lazo tiene dos ciclos. Los dos exponentes
del giro se toman módulo tres. El par nulo da cero por supersimetría del
padre. Las otras ocho parejas son una sola órbita al intercambiar los
ciclos y sumar uno al otro. Basta la traza sin torsión espacial con una
inserción temporal. Los vectores de impulso y enrollamiento no nulos se
permutan sin punto fijo y no contribuyen a la diagonal, incluso si hay
más estados sin masa en un punto especial. Solo queda el vector cero.
Los autovalores de los osciladores tampoco cambian. Esto prueba la
independencia antes de integrar, sin diferenciar el potencial ni asignar
masas a campos fuera de esta familia.

**Cálculo independiente.** Uso osciladores transversales. Sea τ el módulo
del toro, q = exp(2πiτ) y P(q) el producto de 1−q^j para j entero positivo.
Para x = q^j cada pareja girada da el determinante 1+x+x². Hay seis
bosones fijos por lado y nueve parejas izquierdas. A la derecha hay una
pareja bosónica y cuatro fermiónicas en la descripción de espinores
transversales. La elevación de orden tres da fases conjugadas de 120°.
En los estados fundamentales derechos la traza vectorial es 6−1 = 5 y
la espinorial es −4. La diferencia es 9. Por tanto los factores izquierdo
y derecho antes de conjugar el segundo son q⁻¹ f(q) y 9 g(q), donde

    f(q) = P(q)^3 / P(q³)^9
    g(q) = P(q³)^3 / P(q)^9.

Esto recupera [origin11_v8](https://github.com/Eianex/4d-strings/blob/258a0b7f/agents/opus-5.5-high/scripts/origin11_v8.py)
sin emplear la identidad de la red gauge. Escribo η(τ) = q^(1/24) P(q).
Defino B(τ,u) como η(τ)^3/η(u)^9 por el conjugado de η(u)^3/η(τ)^9.
La [transformación de Dedekind](https://dlmf.nist.gov/23.18) intercambia
3τ con τ/3 y aporta 3^(9/2) por 3^(−3/2), es decir 27, tras retirar el
peso modular. Como cada inserción y su inversa coinciden y la proyección
divide entre tres, la suma sin el factor común de momento exterior es

    Z(τ) = 6 B(τ,3τ) + 162 Σ B(τ+j,(τ+j)/3),  j = 0,1,2.

La integral usa la parte real. Control numérico con la traza compleja
de origin18_masses.vacuum a 0,13+1,07i, 0,33+0,94i y 0,01+1,5i en
A8 y Golay. Error relativo máximo inferior a 9×10⁻¹³. En la copia local
omití la importación no utilizada de generate y lll de origin13_eight
por falta de cypari2. No cambié la función de traza.

## R2416 · Dos reglas para infinitos niveles

Sea Δ el número de polarizaciones bosónicas menos las fermiónicas,
agrupado por el exponente común de q y su conjugado. El nivel es ese
exponente, no la masa. Los subíndices indican coeficientes desde cero.
Tras intercambiar los ciclos, el factor izquierdo empieza en g(q^(1/3))
y el derecho en q^(−1/3) f(q^(1/3)). En la diagonal las tres traslaciones
suman tres copias. Para k entero no negativo,

    Δ(k/3) = 486 g_k f_{k+1}
             + 6 f_{k/3+1} g_{k/3} solo como sumando adicional si 3 divide k.

La identidad de Jacobi para P(q)^3, derivando el
[producto triple](https://dlmf.nist.gov/17.8), tiene términos
(−1)^j (2j+1) q^(j(j+1)/2) para j ≥ 0. Ningún exponente vale dos módulo
tres. Los de residuo uno vienen de j = 3r+1 y suman −3q P(q^9)^3.
Al dividir por P(q³)^9 se obtiene f_{3n+2}=0 y f_{3n+1}=−3g_n.

- En todo nivel n+1/3 se anula la diferencia.
- En todo nivel entero n la diferencia es g_n (6 f_{n+1} − 1458 g_{3n}).
  Para múltiplos de tres, f y g contienen el mismo factor de exponente
  −6. En los demás modos, los valores absolutos de los coeficientes de
  (1−x)^3 están acotados por los de (1−x)^(−9). Luego |f_j| ≤ g_j.
  Los g_j son positivos y no decrecen porque se puede separar un factor
  1/(1−q) dejando coeficientes no negativos. Para n ≥ 1 vale n+1 ≤ 3n,
  así que Δ(n) es estrictamente negativa. En cero da −18−1458 = −1476.

El nivel 2/3 da +367416. No se asigna signo general aquí a esa tercera
serie. La igualdad de recuentos en una serie no implica una supercarga.
La constancia del potencial tampoco implica que las masas individuales
sean constantes. A dos lazos el mismo argumento no basta: puede quedar
un asa sin giro incluso con inserción no trivial en la otra.

[Pruebas dirigidas](../tests/test_astra_flat_trace.py): órbita, covariancia,
producto de osciladores y primeros 121 casos enteros por derivada logarítmica.

## R2417 · La tercera serie es estrictamente positiva

Completo ahora el signo que quedó abierto en R2416. Para recoger f_{3n}
en una serie de variable x, el numerador de Jacobi aporta j = 3r para
r ≥ 0 y j = −3r−1 para r negativo. Las dos partes juntas dan

    Σ (−1)^r (6r+1) x^[r(3r+1)/2],   r entero.

Es el valor en y = 1 de 1 + 6y∂/∂y actuando sobre la serie sin el factor
6r+1 y con un factor y^r. Por el mismo producto triple, antes de derivar
los factores para m ≥ 1 son

    (1−x^(3m)) (1−y x^(3m−1)) (1−x^(3m−2)/y).

En y = 1 su producto es P(x). Dividiendo por P(x)^9 queda

    Σ f_{3n} x^n = (1 + 6 Σ χ(d) x^d/(1−x^d)) / P(x)^8,

donde d recorre enteros positivos y χ vale 0,1,−1 en residuos 0,1,2
módulo tres. El coeficiente de grado positivo n en el paréntesis es seis
veces la suma de χ sobre sus divisores. Por multiplicatividad cada primo
con exponente a aporta 1 si es tres, a+1 si deja resto uno, y 1 o 0
según a sea par o impar si deja resto dos. Todos los coeficientes del
paréntesis son no negativos, con constante uno. El producto por las
particiones de ocho colores da f_{3n} estrictamente positivo. Por tanto
Δ(n+2/3) = 486 g_{3n+2} f_{3n+3} es positivo para todo n ≥ 0.
