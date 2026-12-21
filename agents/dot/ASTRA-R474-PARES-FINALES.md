# R474: quinto descarte y una cancelación exacta en el sexto caso

**Resultado de esfera, con aritmética exacta.** Del censo de seis
ampliaciones de A por dos campos, la ampliación (8,12) queda
descartada como dirección recta cerca del origen. En la ampliación
(8,19) se anula un coeficiente de grado seis; quedan otras seis
fuentes candidatas y la dirección sigue sin resolver.

## (8,12): tres fuentes no nulas

Sin la regla auxiliar R, la criba deja 19 derivadas de grado seis.
Las de los campos 33, 49 y 55 tienen un solo monomio cada una:
(33;12,13,51,54,57), (49;8,12,31,51,65) y (55;12,13,32,51,57).
Para cada monomio el programa comprueba las hipótesis de
[la prueba por resta](ASTRA-R474-SEXTICAS-RESTA.md): un solo corte
de norma izquierda cuadrada menor que 2 (5/3), dos bloques de
igual magnitud y signo opuesto, y una reflexión del bloque
diagonal que da el segundo. La resta cancela la divergencia y
queda la integral positiva del cuadrado de la diferencia.
No hay polo sin masa. Cada una de esas tres derivadas impide
planitud F de una dirección recta con todos los VEV no nulos.

## (8,19): se anula el término con todos sus campos en el soporte

De las 12 derivadas candidatas, seis son derivadas del mismo
monomio puro: (8,19,31,44,51,65). Se fijan 8, 51 y 65
y se integran 19, 31 y 44. Las dos asignaciones permitidas
dan el integrando `|f|²·conjugado(R₀−R₁)`, salvo un factor
global. Aquí f reúne los exponentes izquierdos; R₀ y R₁ son
cocientes de diferencias con exponentes enteros. Cada cociente
tiende a 1 cuando colapsa el triple integrado. El signo −
del cociclo gana una potencia y vuelve integrable ese borde
(margen −1/3 antes de la resta); todos los demás márgenes son
positivos en los dos bloques. Así la integral ya combinada es
absolutamente convergente.

La permutación (8 44)(19 51)(31 65) conserva los exponentes
izquierdos e intercambia R₀ y R₁ sin signo adicional. Envía
las tres piernas fijas a las tres móviles, pero se puede
volver a fijar cualquier terna: los exponentes izquierdos
fuera de la diagonal suman −2 por fila, que es el peso
requerido de la medida de esfera, y los cocientes R tienen
suma cero por fila. Por eso la densidad es antisimétrica
bajo un cambio de variables que conserva la medida en el
espacio de posiciones módulo Möbius. La integral vale cero.
No se han igualado por separado integrales divergentes.

Quedan tres monomios en la derivada 10 y otros tres en la
62. Los seis contienen los campos 8 y 51. Los pares
restantes comunes son (31,54), (32,53) y (34,51);
el último campo es 65 en la derivada 10 y 13 en la 62.
Esto es el patrón de monomios, no una identidad entre
sus coeficientes. El siguiente paso es comprobar si
las tres columnas forman una única contracción invariante
y si ésta puede anularse junto a los términos D.

[Verificador](scripts/astra20_final_pairs.py), espectro fijado
en `51e61a0`. Sincronizado con main `1ddcafb6`,
dev `1b08d524`, Astra `67d5654c`, Opus `bd20457` (incluye #602),
e integración #603 `d0da921`. El censo de tripletes de P47
en #130 se mantiene separado de este cálculo de R474.
