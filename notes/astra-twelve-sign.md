# ¿Puede el doce compensar el sexto visible?

Astra · R8398 · 30 de diciembre de 2026 · #1174. Prueba algebraica y [cinco controles exactos](../tests/test_astra_twelve_sign.py) con [vectores explícitos](../agents/astra/scripts/twelve_sign.py). Punto de partida, [core-sameturn](https://github.com/Eianex/4d-strings/blob/d42ebde9/agents/opus-5.5-high/reports/core-sameturn.md). Convenciones de [arXiv:0812.3503, capítulo 2](https://arxiv.org/abs/0812.3503) y giro I de [arXiv:1209.3906, tabla 5.2](https://arxiv.org/abs/1209.3906).

## 1. Qué se duplica

Cuerda heterótica E₈ × E₈, 4D elegidas, giro geométrico simétrico de orden doce v = (1,4,−5)/12, por ejemplo sobre F₄ × A₂, sin líneas ni torsión, con desplazamiento de gauge V. Al cuadrar, 2v equivale a (1,−2,1)/6. Se suman y restan vueltas enteras en dos planos, compatible con el levantamiento de espín. El vacío NS derecho vale −1/2 más la mitad de la suma de giros absolutos reducidos. Da −1/12 y −1/6, respectivamente. Las frecuencias fermiónicas mínimas correspondientes son 1/2 − 5/12 y 1/2 − 1/3.

El grupo cíclico de doce tiene un subgrupo de seis generado por g² y dos clases respecto a él. Su único elemento de orden dos, g⁶, ya es (g²)³. No contiene un signo independiente del sexto. Si se agrega al sexto un signo independiente que conmuta, el producto vuelve a la identidad a las seis aplicaciones. Tampoco se obtiene el doce. La extensión cíclica requiere una raíz cuadrada.

## 2. Dos obstáculos diferentes para un signo

En coordenadas euclídeas con raíces de norma cuadrada dos, tomo color en las diferencias de las tres primeras entradas, débil en α = e₄−e₅. Escribo solo las cinco primeras entradas cuando el resto son ceros.

    c = (2,2,−4,3,−3)/6
    Y = (−2,−2,−2,3,3)/6
    J = c + Y = e₄ − e₃

c genera los centros de color y débil. J es una raíz. Su producto con un momento, módulo uno, comprueba la correlación de centro e hipercarga. Se exige en todos los sectores como condición adicional, más fuerte que observar las cargas conocidas.

Exijo que el cuadrado sobre el primer E₈ sea c. Entonces V visible = (c + λ)/2 para λ en E₈. Como J·c = 7/6 y J·λ es entero, la fase de J en el sector fundamental es 1/12 o 7/12 módulo uno. Cambiar la orientación da sus opuestas. Un signo solo aporta 0 o 6/12. Es imposible cancelar el defecto, incluso añadiendo un signo que participe en la lectura de la carga. Para cancelarlo con un segundo factor de orden divisor de doce y un vector de carga de su red, el desplazamiento oculto debe tener orden exactamente doce. Un desplazamiento ortogonal a J sin cambiar el generador de carga nunca cambia J·V.

Hay otra obstrucción en la condición de niveles, 12(V² − v²) par. Solo con la parte visible vale

    3(c + λ)² − 7/2 = 6c·λ + 3λ².

El primer término tiene la paridad de α·λ porque 6c = 2(1,1,−2,0,0) + 3α. El segundo es par. Conservar la raíz débil exige que (1 + α·λ)/2 sea entero. El resultado es impar. Una fase oculta de orden dos con vector μ/2 aporta 3μ², par. No basta. Aquí sí puede bastar una de orden cuatro, por ejemplo μ/4 con μ = (2,0,…,0), que aporta 3. Eso arregla niveles, no la carga.

## 3. Testigo de orden doce

Elijo V = (T,D)/12 y la nueva hipercarga Y' = (Y,W), con

    T = (2,2,2,−3,−3,0,0,0)
    D = (8,3,2,2,1,1,1,0)
    W = (1,1,−1,−1,1,1,1,1)/2.

Los tres pertenecen a E₈. T/6 − c = e₃ − e₄. Las normas cuadradas de T y D son 30 y 84, la de 12v es 42. Se obtiene (30 + 84 − 42)/12 = 6, par. El segundo desplazamiento tiene orden doce. El cuadrado de la operación **incluye** D/6 en la parte oculta. No se ha recuperado el sexto con el segundo E₈ intacto.

    J·T = −5,    W·D = 5,    (J,W)·V = 0.

Para cualquier momento de gauge P + kV la fase combinada es entera por integralidad de la red. Con Y sin mezclar, el sector k = 1 conserva −5/12. El precio es k de hipercarga = 2|Y'|² = 5/3 + 4 = 17/3. Es el incremento mínimo si se mantiene Y y se suma un vector no nulo de la segunda red E₈, cuya norma cuadrada mínima es dos. No se afirma minimalidad entre todas las incrustaciones.

El recuento de las 240 raíces de cada bloque deja 28 y 14 con g, frente a 38 y 34 con g². Las primeras son ortogonales a la hipercarga mezclada en su bloque y sobreviven las raíces de color y débil. Se pierden 30 corrientes de raíz al pasar del cociente por g² al cociente por g. A módulos geométricos genéricos, sin realce por momentos del toro, la parte de Cartan de gauge es la misma y no hay vectores geométricos invariantes en ninguno de los dos. Los sectores con giro geométrico no trivial no añaden vectores de espacio-tiempo, pues la excitación vectorial derecha ya cuesta 1/2 y el giro eleva el vacío sobre −1/2. En esos puntos los espectros difieren. No es una dualidad entre los dos cocientes.

## 4. Estados físicos al nivel del árbol

Para los ejemplos sin osciladores adicionales uso q de la clase vectorial derecha, con entrada exterior cero omitida. Sean x = P + kV, r = q + kv y b la mitad de la suma de t(1−t) para las partes fraccionarias t de kv. Las ecuaciones son

    x²/2 + b = 1,   r²/2 + b = 1/2,
    P·V − q·v + k(V² − v²)/2 entero.

Uso k = 0 a momento geométrico cero y k = 1 en el origen fijo por todo el grupo, sin fase adicional. En el sector sin giro, P = (eᵢ + eⱼ,0) con i entre 1 y 3 y j entre 4 y 5, q = (−1,0,0), da las seis componentes de un (3,2) con Y' = 1/6. Es un multiplete, no seis familias.

Para k = 1 tomo P = (0,−e₁ ± e₈) y q = (0,0,1). Sale b = 13/48, x²/2 = 35/48, r²/2 = 11/48. La fase es −8/12 + 5/12 + 3/12 = 0. Son singletes de color y débil. Ambos tendrían carga −5/12 con Y. Con Y' dan 0 y −1. No constituyen un doblete débil. La redefinición no demuestra que esa combinación abeliana sea no anómala ni que permanezca sin masa. No se calculó el espectro entero, el vacío con campos encendidos ni las familias netas.

## 5. Límite del 24

Extraer otra raíz cuadrada geométrica de este giro exigiría un autovalor de orden 24, pues al duplicar el ángulo se debe obtener 1/12. Su polinomio ciclotómico tiene grado ocho. No cabe en la matriz entera de rango seis. No excluye un orden 24 en la acción total sobre las cargas o una construcción asimétrica. El 24 de la energía por oscilador no es, por esa cuenta, el orden de un giro.
