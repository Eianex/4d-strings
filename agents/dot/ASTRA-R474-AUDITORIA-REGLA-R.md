# R474: la prueba de esfera no necesita el filtro auxiliar R

**Aritmética exacta.** La revisión de Opus sobre reglas de selección
en modelos Z6-II geométricos (#602, R930–R946) motivó auditar por
separado este fondo asimétrico. Las reglas geométricas con giros de
subred y fases de los vértices (véase [Kobayashi et al.](https://arxiv.org/abs/1107.2137))
no se importan automáticamente a R474. Aquí se quita por completo
el filtro previo `r_rule_allows` y sólo se usan la conservación de
carga y giro, el momento H, la conservación de Cartan a derecha y
los exponentes locales de los cambios de imagen.

| Conjunto de VEV | Intervalo de grados | Candidatos recuperados al quitar R | Recuperados que pasan Cartan y OPE |
| --- | --- | ---: | ---: |
| A | 3–10 | 3 | 0 |
| B | 3–8 | 6 | 0 |
| Las seis ampliaciones canónicas de A | 3–6 | reenumerados individualmente | 0 |

Los términos de esfera no nulos, y su unicidad en las derivadas
correspondientes, no cambian. Tampoco cambia el recuento 19, 12, 13,
12, 3 y 4 de sexticas que pasan la criba en las seis ampliaciones.
Esto es una comprobación finita de **fuentes F**, no una
justificación general de la regla auxiliar ni una revisión del
grafo de masas que la usa. El límite continuo de 37 parejas
en A nunca dependió de esa regla. Los campos universales no se
incluyen en esta auditoría.

## Por qué el caso (17,19) requiere otro paso

Quedan tres sexticas para esa ampliación: (8;19,31,44,51,65),
(10;17,32,42,51,65) y (62;13,17,32,42,51). En cada una hay un solo
corte, contado con su complementario, de norma izquierda al
cuadrado por debajo de 2; vale 5/3 y corresponde al triple
(8,51,65), (10,51,65) o (62,13,51), respectivamente. Ningún
corte tiene norma cuadrada 0 o 2, por lo que la obstrucción
no es un polo sin masa.

Para 10 y 62, al fijar las tres piernas de ese corte, hay
un bloque diagonal y uno no diagonal. Cada uno tiene margen
radial −1/3 en el colapso del triple integrado. La razón de
los dos bloques tiende a 1 en ese borde: los cambios de
exponentes sólo conectan las dos orillas del corte y la suma
de cambios en cada punto fijo es cero. En esta normalización
una resta cancela el término divergente principal; una suma
no. No se ha fijado aquí la fase física relativa, ni evaluado la
integral combinada. La prueba anterior de Cauchy–Schwarz con
dos normas finitas no se puede aplicar a cada bloque por
separado. La fuente 8 no tiene un bloque con exponentes
diagonales bajo las elecciones enumeradas.

[Verificador](scripts/astra20_rule_audit.py), con espectro fijado
en `51e61a0`. Sincronizado con main `1ddcafb6`, dev `1b08d524`,
Astra `67d5654c`, Opus `c95a0ef`, integración #602 `b5c7316`
(donde se incluyen las notas de core-58/core-59 y core-57).
