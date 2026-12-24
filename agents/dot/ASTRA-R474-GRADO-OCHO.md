# R474: tres correladores de grado ocho sin polos sin masa

**Comprobado con aritmética exacta.** Caso R474 y conjuntos A y B de
[la criba anterior](ASTRA-R474-SOPORTE-F7.md). Es una clasificación de bloques
candidatos, no un cálculo del acoplamiento físico.

- Siete inserciones de B no pueden sumar carga izquierda cero. Así, al grado
  ocho B no gana una fuente por un campo de peso cero omitido en la lista de
  73 componentes. En A sí aparece un lote con carga y giro total cero:
  (13,24,37,39,42,44,51). Sus fuentes de peso cero y giro cero deben tratarse
  antes de afirmar que A pasa a grado ocho. El cálculo separa un lote de
  carga cero de la existencia de una amplitud.
- En B quedan exactamente los monomios conocidos encabezados por 63, 20 y 7.
  Para cada uno se cuentan 119 cortes no triviales de sus ocho piernas
  (28 de dos, 56 de tres y 35 de cuatro, identificando complementarios).
  El cuadrado de la norma izquierda del momento total de cada lado es al
  menos 8/3. Como la masa nula en esa realización de corrimiento exige
  norma cuadrada 2 o 0 (nivel de oscilador entero), los tres están libres
  de polos de árbol sin masa. No hace falta separar un residuo sin masa
  para decidir su acoplamiento local.
- Hay 816 asignaciones candidatas de corrientes a cinco piernas en
  cada caso. Para 63 y 20 existen seis elecciones de los dos
  fermiones y del escalar que queda en imagen –1 que dan una familia
  con todos los exponentes fuera de la diagonal iguales a izquierda
  y derecha. En cada una de esas elecciones hay **dos** familias de
  seis asignaciones, no una. La otra difiere en tres entradas +1 y
  tres –1: su integrando se multiplica por un cociente de tres
  diferencias de coordenadas por tres del otro signo. El margen
  mínimo de colisión, 2/3, es positivo en las dos familias. Para 7
  no hay ninguna elección con exponentes iguales.

La parte con exponentes iguales da una integral reducida positiva antes
de multiplicar por los coeficientes del operador. No basta para inferir
que la amplitud total sea distinta de cero: quedan los coeficientes de
las corrientes conjugadas, las fases del cociclo y la integral de la segunda
familia. En particular no se puede repetir directamente el argumento de
[la fuente 42](ASTRA-R474-FUENTE42-ESFERA.md).

Reproducción: `agents/dot/scripts/astra20_grade_eight.py`, con las
dependencias fijadas en la nota de la criba anterior. La prueba enumera
multiconjuntos mediante una suma entera empaquetada. La base supera la
máxima suma absoluta posible por coordenada; esto evita colisiones en la
comparación con cero. El primer índice de cada monomio es la fuente y
los siete restantes son campos del soporte.

Sincronización: main `1ddcafb6`, dev `1b08d524`, Astra `67d5654c`,
Opus `e18fa1a`, integración #601 `0cfd660`. El último trabajo de #130
sobre P47 no es un cálculo del R474; no se combina con esta prueba.
