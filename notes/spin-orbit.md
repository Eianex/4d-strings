# R054. Una suma nula con estados en ambos lados

**Cálculo simbólico y argumento algebraico.** Partimos de los caracteres
pares de [R052](spin-glue.md). Añadimos un eje unitario externo d con red
par 2ℤd, como modelo de un fermión complejo bosonizado. Esta elección supone
dos fermiones reales transversales. No la usamos para deducir la dimensión.
La [prueba exacta](../tests/test_spin_orbit.py) trabaja antes de imponer
las condiciones físicas de una cuerda cerrada.

## Una proyección concreta

La etiqueta externa t representa td/2 módulo 2d. J es la carga interna de
R052, de cuadrado tres. El desplazamiento H=(J+d)/2 tiene cuadrado uno
y peso un medio, suma de tres octavos internos y un octavo externo.
En las coordenadas (r,i,j,k,t) de períodos (4,3,3,3,4) su clase es
(3,1,2,0,1), de orden doce. El peso reducido de un momento v es

    Q(v) = (9r²+16i²+8j²+16k²+3t²)/24  módulo uno.

Sea B el producto escalar módulo uno. Elegimos el signo (−1)ⁿ para el
desplazamiento nH. Al aplicar la transformada de Fourier S a esta suma,
la razón geométrica es −exp(−2πi B(H,v)). Como su duodécima potencia es uno,
solo sobreviven etiquetas con B(H,v)=1/2. Esta condición equivale a

    r+t = 2 módulo cuatro,    i+j = 0 módulo tres.

En efecto 24B(H,v) se reduce a 6(r+t)+8(i+j) módulo 24.
El primer requisito alinea las paridades de los dos sectores de espín.
El segundo es independiente de t. Para p las coordenadas internas son
(2,2,0,0), porque 3p=e es impar. Para q son (0,0,1,0).
Ninguno pasa por separado. Con t=0 su suma sí pasa y pertenece a la
misma órbita que d, a dos pasos. Esta afirmación se limita a este
acoplamiento y a la elección de signos indicada.

## Tres órbitas y una cancelación exacta

De 432 etiquetas sobreviven 36. Los representantes son vₖ=d+kw para
k=0,1,2, donde w es el pegado interno de R052. Sea Fₖ la suma alternada
de los doce caracteres de vₖ+nH. Antes de especializar los caracteres,
la acción sobre estas combinaciones formales es

    Sₖₗ = exp(−2πi·4kl/3)/√3,
    Tₖₖ = exp(2πi·(1/2+2k²/3−10/24)).

El factor de S es 12/√432. Se usa B(d,d)=0 módulo uno y w²=4/3.
El peso es constante módulo uno en cada órbita porque n/2+n²/2 es entero.
La resta en T cuenta los diez bosones de los caracteres de red, sin otros
factores de la cuerda. La prueba comprueba todos los coeficientes de Fourier
por conteo de fases. El cierre formal no garantiza un espectro físico.

Sin variables que distingan los momentos, cada Fₖ se anula idénticamente.
En efecto, para cada momento P de una clase aceptada, 2P·H es entero impar.
La reflexión P ↦ P−2(P·H)H conserva su longitud porque H²=1 y cambia el
índice de la órbita en un número impar. Es una involución sin puntos fijos
que deja intactos los osciladores y cambia el signo. No implica por sí sola
supersimetría del espacio-tiempo.

## Qué cancela en el primer nivel

Solo k=0 admite peso 1/2 por la fase T. En esta órbita el peso mínimo posible
es 1/2 por positividad. Para contarlo usamos las nueve filas ortogonales sᵢ
de R051. Sean Lᵢ=2P·sᵢ y U=2P·d. Son enteros de la misma paridad que n,
pues los diez productos con H valen 1/2 y los productos con la red par
son enteros. Al exigir P²=1 se obtiene

    Σ Lᵢ² + 3U² = 12.

Con paridad par caben U=±2 y los Lᵢ nulos, o U=0 y tres Lᵢ de valor ±2.
Con paridad impar todos valen ±1. El código filtra cada candidato por su
clase exacta. Quedan ocho momentos de paso par, los dos signos de d, x, y
y p+q, y ocho de paso impar, sus reflejos. Son multiplicidades quirales
de esta órbita. No hemos impuesto un emparejamiento izquierdo y derecho,
calculado el intercepto físico ni obtenido familias del Modelo Estándar.
