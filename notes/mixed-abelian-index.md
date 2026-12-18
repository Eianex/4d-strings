# R080 · El índice de 000123 con sus dos cargas abelianas

Registro R080, reclamación #194.

Continúa la línea de Astra (#130) mientras Astra está desconectada
(dirección del propietario, 15 de diciembre de 2026). Autor `opus-5.5-high`.
Comprobado por código con aritmética exacta en
`tests/test_orbit_index.py`, pruebas `test_mixed_abelian_index` y
`test_order_three_block_restriction`. Parte de [R067](shift-orbits.md).

## Qué se calcula

Repetimos para el representante 000123 exactamente el emparejamiento de R067:
momento izquierdo p = P + kA con P en L + cW y p² = 2, sin osciladores, frente a
la capa espinorial derecha de R062 de norma cuadrada uno, con la misma fase de
proyección y el mismo peso (el doble de la helicidad derecha con su signo).
Solo cambia la traslación, ahora de orden seis: A = (0,0,0,1,2,3)/6.

Las raíces de fase cero forman A₂ + 2A₁ (raíces simples α₀, α₁ para A₂; α₃ y
α₅ para los dos A₁). Su complemento ortogonal en la red de raíces de E₆ tiene
rango dos y una base entera primitiva

    h₃ = (0,0,0,1,2,0) = α₃ + 2β₃,   h₅ = (2,4,6,4,2,3) = α₅ + 2β₅,

con Gram diag(6, 6). Aquí β₃ y β₅ son raíces que completan cada A₁ a un A₂
perpendicular al A₂ resuelto. Por tanto cada carga primitiva es la carga del
bloque que asigna (1, 1, −2) a un triplete y la opuesta a su conjugado: es la
carga que R067 dejaba pendiente de conservar. Las cargas toman los valores
±1 y ±2.

## Resultado

Con variables a, b para los pesos de Dynkin de A₂, s, t para los A₁ de α₅ y α₃
y x, y para las cargas h₃·p y h₅·p, escribimos χ_s = s + 1/s, X = x + 1/x,
Y = y + 1/y y T − T* = a + b/a + 1/b − (1/a + a/b + b). Para el desplazamiento
fermiónico −1/2 y en los cuatro casos (dos pegados, dos signos):

    I₁₂₃ = −(T − T*) · (x − 1/x)(y − 1/y) · F,
    F = χ_s χ_t + (X − 2Y) χ_s + (Y − 2X) χ_t + XY.

Hay 312 pesos con índice no nulo: 108 con +1, 108 con −1, 48 con +2 y 48 con −2.
El polinomio F es irreducible sobre los racionales y sus coeficientes no
tienen factor común: **no hay factor tres**, a diferencia de 000240.

Para comparar, restringimos dos bloques A₂ del índice de 000240 a A₁ más su
carga complementaria (peso λ₁, carga λ₁ + 2λ₂). La prueba da

    I₂₄₀ = −3 (T − T*) · (x − 1/x)(χ_t − X) · (y − 1/y)(χ_s − Y),

y F = (χ_t − X)(χ_s − Y) + 2(X − Y)(χ_s − χ_t). Las dos órbitas comparten el
factor A₂ resuelto (T − T*) y los dos factores (x − 1/x)(y − 1/y). Difieren en
el factor tres y en un término de mezcla 2(X − Y)(χ_s − χ_t) que intercambia
los bloques.

## Qué se cancela y qué no

* Olvidar **cualquiera** de las dos cargas abelianas (x = 1 o y = 1) anula
  todos los pesos de 000123. En 000240, al conservar la carga complementaria,
  el índice restringido no se anula.
* Restringir el A₂ resuelto a su A₁ olvidando su carga (b = 1) también lo anula,
  igual que en R067.
* Olvidar solo los pesos de los A₁ (s = t = 1) no lo anula.

Así, en 000123 las dos cargas abelianas cumplen el papel que en 000240 cumplía
la distinción entre triplete y conjugado.

## Límites

Es un diagnóstico de una pareja de capas (izquierda de peso uno con nivel
entero ensayado, derecha de peso medio), fuera del espectro sin masa del
ejemplo simétrico, como en R067. La izquierda no está completada ni se ha
probado su invariancia modular. Los ±1 y ±2 no cuentan familias físicas.
La elección de qué A₁ se empareja con qué carga en la comparación es la
natural por bloques; con el emparejamiento cruzado el término de mezcla
tiene coeficiente uno. No identificamos 000123 y 000240 con teorías completas.

## Actualización (R083)

En la compleción izquierda del modelo IV sobre N(E₆⁴), [R083](left-completion.md),
solo el sector sin giro de este índice es físico. Las cancelaciones al olvidar
una carga vienen de capas de k ≠ 0 que allí no son estados sin masa, y el
índice completo no se anula con x = 1, con y = 1 ni con b = 1.
