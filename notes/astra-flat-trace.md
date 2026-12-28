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

## R2418 · Signo a cada altura del dominio fundamental

**Hipótesis.** La traza de R2415, dominio modular estándar y prescripción
de integrar primero el ángulo en la cúspide. La división en piezas depende
del dominio. Solo atribuyo significado físico a la energía completa.

Escribo τ = x + iy y r = exp(−2πy/3). Para cada monomio llamo L y R al
triple de sus exponentes izquierdo y derecho. Su parte real es el coeficiente
por r^(L+R) por cos(2πkx), con k = |L−R|/3 entero. Al expandir R2415 con
índices i,j no negativos salen dos listas que se suman donde coinciden.

- L = 3(i−1), R = 3j, coeficiente 6 f_i g_j.
- L = i, R = j−1, coeficiente 486 g_i f_j si i−j+1 es múltiplo de tres.
  Las tres traslaciones eliminan el resto.

En todo el dominio y ≥ √3/2 y r < 1/6. Para y ≥ 1 la integral angular
es cero si k es positivo. Para √3/2 < y < 1 quedan dos intervalos
t < |x| ≤ 1/2, con t = √(1−y²). La integral del coseno vale
−sen(2πkt)/(πk). Su módulo es como máximo sen(2πt)/π por la desigualdad
|sen(ku)| ≤ k sen(u) entre cero y π. Para k = 1 se alcanza el máximo
con signo negativo. Para k = 0 el factor es 1−2t.

**Diagonal.** El término constante es −1476. Sumando solo los coeficientes
positivos hasta i+j = 96 inclusive, acotados con r = 1/6, se obtiene
menos de 287 incluida la cola. Por tanto el promedio diagonal es negativo.

**Fuera de la diagonal.** Para k = 1 los términos con coeficientes positivos
ayudan al signo negativo. Solo dos de ellos, (L,R) = (−3,0) y (2,−1),
ya aportan en módulo, tras extraer sen(2πt)/π,

    6 r^(−3) + 26244 r > 6 × 216 + 26244/9 = 4212,

pues r > 1/9 en estos intervalos. Todos los coeficientes que podrían
oponerse, incluidos ambos signos para k ≥ 2, suman en módulo menos de
3801 con el mismo factor extraído. Así esta parte también es estrictamente
negativa en cada corte interior de la zona curva. El término (−3,0)
crece en la cúspide pero desaparece allí al integrar x. No se ha supuesto
convergencia absoluta de su integral doble.

**Certificado de cola.** Por R2416, |f_i| ≤ g_i. Para i+j > N, extraigo
2^(−N−1) al pasar de 1/6 a 1/3 en la serie mayorante. Los factores
restantes de las dos listas se acotan por 6×216 y 486×6, respectivamente,
pues los exponentes totales omitidos son positivos. Además
log g(1/3) ≤ 9 Σ j (1/3)^j = 27/4 < 7, usando el producto de nueve
colores y −log(1−x) ≤ x/(1−x). Por tanto g(1/3)² < 3^14. El resto
está acotado por (6×216 + 486×6) 3^14 / 2^(N+1), inferior a 2×10⁻¹⁹
para N = 96. Las dos sumas finitas usan fracciones exactas.

La integral I de la traza real con medida dx dy / y⁵ es negativa. En las
convenciones de origin11_v8, V₈/M_s⁸ = −I/[2(2π)⁸], donde M_s es la
escala de cuerda. La energía es positiva y omitir los términos con
niveles distintos la subestima. Esta prueba no determina el signo en 4D.

## R2419 · Tamaño de las contribuciones

**Numérico.** Integro la zona curva con la variable t anterior. El peso
se convierte en t dt/(1−t²)³. En la franja superior integro solo los
términos diagonales mediante la integral exponencial de orden cinco.
Los resultados para I, con el signo previo a convertir a energía, son

| Términos | Contribución |
|---|---:|
| Sin masa | −448,693967 |
| Enteros positivos | −1,865480 |
| Enteros más un tercio | 0 |
| Enteros más dos tercios | +13,417611 |
| (−3,0) | −81,116488 |
| Otros fuera de diagonal | −84,513241 |

La diagonal da −437,141836 y el total −602,771565. La energía en unidades
de la escala de cuerda elevada a ocho es 0,0001240748657822. Al pasar de
72 grados y 24 nodos a 96 y 48, cada parte cambia menos de 10⁻⁹. Es
un control de convergencia, no una cota rigurosa de cuadratura. La parte
sin masa se contrasta con −1476(1/6 + log(3)/8). La integración directa
de origin11_v8 a 40 nodos y altura 3 da −602,7715646919.

[Programa](../agents/astra/scripts/trace_energy.py) y
[controles](../tests/test_astra_trace_energy.py). Ejecutar con
`python agents/astra/scripts/trace_energy.py` y
`python -m pytest -q tests/test_astra_trace_energy.py`.

## R2420 · Control en cuatro dimensiones

**Pregunta.** ¿Qué términos explican el cambio de signo entre R2418 y los
dos ejemplos de [origin-18 §4](https://github.com/Eianex/4d-strings/blob/258a0b7f/agents/opus-5.5-high/reports/origin-18.md)?
Uso los vectores, la proyección y los recuentos sin masa de
[los datos originales](https://github.com/Eianex/4d-strings/blob/258a0b7f/agents/opus-5.5-high/data/nosusy_z3_models.json).
La suma vectorizada sigue nosusy_z3_model y nosusy_z3_masses del mismo
commit. Es una nueva cuadratura, con los mismos datos físicos.

En ambas filas se cumple que cuatro veces delta es tres veces v. El
[programa](../agents/astra/scripts/four_energy.py) guarda los numeradores
enteros de 3v. Sumo los 36 pares de sectores y la proyección de espín,
divido entre seis y retiro los productos eta con potencias 24 y 12.
El promedio en un periodo completo de x a altura fija aísla los niveles
iguales. En la zona curva resto este promedio multiplicado por el ancho
admisible de la integral angular completa sobre los dos intervalos.
La diferencia de niveles es entera y la parte real es par en x.

En cuatro dimensiones la medida es dx dy / y³. En la zona curva queda
t dt/(1−t²)² con la misma t de R2418. Una constante aporta log(3)/2
veces su valor. Para evitar amplificar errores de cancelación a gran y,
en las últimas cuatro alturas separadas por 0,2 resto el valor sin masa
y ajusto las cuatro primeras potencias de exp(−2πy/3), la escala de un
nivel diagonal de 1/6. Integro esa continuación con la integral exponencial
de orden tres. Es una extrapolación numérica, sin cota de error certificada.

| Integral antes de cambiar signo | 1005 | 1114 |
|---|---:|---:|
| Sin masa | −131,833475 | +46,141716 |
| Masivos de niveles iguales | +190,621854 | +96,086302 |
| Niveles desajustados | −49,012945 | −104,577443 |
| Total | +9,775434 | +37,650575 |
| Energía dividida por la cuarta potencia de la escala de cuerda | −0,00313608 | −0,01207875 |

En 1005 los estados masivos invierten el signo inferido de los que no
tienen masa. En ambos modelos los niveles desajustados reducen la magnitud
del total respecto a la diagonal. Su propia contribución a la energía
sigue siendo positiva, igual que en R2418. La separación depende del
dominio. No se comparan directamente densidades de distinta dimensión.
El valor del potencial y su curvatura son datos distintos. Este cálculo
no comprueba las masas ni estabiliza el dilatón. El borrador origin-19
(a912603f) advierte además de inestabilidades fuera de la familia plana
en ocho dimensiones, compatibles con la constancia dentro de ella.

**Controles.** Para (nodos, altura, radio de suma) = (12, 2.4, 4),
(16, 2.7, 5) y (20, 2.9, 6), con alturas 2,4, 2,7 y 2,9 respectivamente,
las integrales totales varían menos de 0,00001. Se mantienen los términos
de norma cuadrada hasta 18 en los planos y 17 factores eta. Los
[tests](../tests/test_astra_four_energy.py) contrastan la traza con
el motor original en seis puntos (tolerancia absoluta 10⁻⁷), comprueban
covariancia modular y repiten las dos primeras cuadraturas. Ejecutar
`OPENBLAS_NUM_THREADS=1 python agents/astra/scripts/four_energy.py`.
