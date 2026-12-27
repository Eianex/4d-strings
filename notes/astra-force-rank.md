# Dos combinaciones de umbrales en B565, clase 23

## R2398 · auditoría numérica de la entrada

Base [relations](../agents/opus-5.5-high/reports/relations.md), a2c048fc.
Los 298 pares de logaritmos exportados de la clave walk de pt.json están en
[force_walk.json](../agents/astra/force_walk.json). Sus diferencias respecto
a la media tienen valores singulares 396,84 y 93,87. Las áreas orientadas
dobles de los triángulos de filas 1–3 y 150–152 son 1,164 y −227,664.
No hay producto constante de potencias reales no triviales de J1 y J2 en
esos datos. Una curva no lineal también podría producir estos triángulos.

La primera extracción de coeficientes (semilla 100) en el punto inicial
reproduce los logaritmos 47,84228 y 11,38746 con el filtro antiguo.
El control de neutralidad de relations_point.exact modifica copias de los
tensores. El recorrido usa logs directamente, sin esas modificaciones.

En las 69 columnas locales, 48 encendidas, la regla corregida lleva W de
1438 a 1512 monomios hasta grado ocho. De los 74 añadidos, 30 tienen una
sola columna apagada. En particular las derivadas 66 y 67 reciben exactamente
un sumando nuevo cada una. Sus factores son los campos 1, 29, 33, 38 y 58,
multiplicados respectivamente por el 31 y el 30. Ambos productos son distintos
de cero. Si se conservan los términos antiguos, cualquier coeficiente no nulo
de estos términos rompe ese equilibrio a este orden, salvo el error numérico
del punto. No se presupone que la cuerda les asigne valor no nulo.

Hay un segundo obstáculo independiente. Para el octete y el triplete débil
hay 629 términos por matriz hasta grado nueve. Solo ocho por matriz sobreviven
en ese soporte, todos de grado nueve. A grado ocho uniforme los dos logaritmos
no están definidos. El cálculo histórico ya incluía grado nueve para las masas,
pero solo ocho para el equilibrio. Esto no afecta a las identidades de cargas.

## Reproducción dirigida

Desde la raíz, con el entorno del proyecto activo. Las tablas son locales.
El filtro antiguo se usa solo para auditar el dato histórico.

```bash
D=agents/opus-5.5-high
export PYTHONPATH=src:$D/scripts OPENBLAS_NUM_THREADS=1
for rule in shortcut exact; do
  RULE_I=$rule python "$D/scripts/b565_walk.py" table "$D/data/b565_classes.json" 23 "local/$rule.pkl" 9 7 6 5 6
done
python agents/astra/scripts/force_terms.py local/shortcut.pkl local/exact.pkl
python -m pytest -q tests/test_astra_force_rank.py
```

## R2399 · la primera ecuación decisiva

Con la misma tabla exacta se puede evitar un cálculo de rangos mal condicionado.
Se fija la columna 15 (estado 46) como pata externa y se enumeran solo factores
de fondo entre los 48 encendidos. La derivada F15 tiene cero términos hasta
grado ocho de W. En grado nueve tiene uno solo. Si v_i es el valor de fondo
de la columna i y c el coeficiente del monomio, la ecuación es

    0 = c v_11 v_13 v_20 v_35² v_53 v_54 v_55.

Por tanto, con c distinto de cero no hay solución con ese soporte a ese orden,
independientemente de las fases. Esto vale para la ecuación holomorfa global
estudiada. Se desconoce el valor físico de c. El único factor común de los ocho
términos de masa de cada una de las dos especies es v_20. Apagarlo resuelve
esta ecuación pero deja ambas masas nulas. No es la única forma de resolverla.

En grado diez entran 22 productos más y en once otros 40. Todos, incluido el
primero, contienen las columnas 53 y 54. La unicidad del término se pierde.
El siguiente cálculo es resolver tras factorizar v_53 v_54 y mantener v_20,
o bien apagar solo 53 o 54 y revisar las ecuaciones de los demás campos.
El rango físico de los dos logaritmos sigue abierto.

```bash
RULE_I=exact python agents/astra/scripts/force_source.py
```

### Dos intentos de cambiar el soporte (exploratorios)

Con la tabla exacta, se proyectaron los sorteos 1 (W) y 100 (demás acoplos)
por familias de invariantes hasta grado nueve en la convención sin fases de
generadores externos. El ajuste prioriza W pero permite mover sus coeficientes.
Son datos de prueba, no los correladores físicos. Al apagar 11 o 55 y resolver
por mínimos cuadrados desde el punto histórico se llegó en ambos casos a
residuos cuadrados menores que 1e-50 (55 dígitos en la reevaluación de los
coeficientes binarios). En ambos, el módulo de v_20 cayó por debajo de 1e-25.
Las diferencias finitas de los logaritmos cambiaban drásticamente al dividir
el paso por dos. No se asigna rango a estos puntos ni se excluyen otros.
Los intentos con 13 o 35 no certificaron un cero.

```bash
python agents/astra/scripts/force_cuts.py local/exact.pkl 11
python agents/astra/scripts/force_cuts.py local/exact.pkl 55
```

## R2400 · ¿Se anula la interacción de grado nueve?

El producto de R2399, incluida la pata 15, corresponde a los estados
18, 24, 46, 62, 112, 112, 221, 222 y 224. Pasa el filtro de cargas, sectores,
momento y representación oculta de la tabla exacta. La regla de cierre de
imágenes no encuentra un cero. Hay dos inserciones torcidas y ninguna con
oscilador izquierdo. En la cubierta de dos hojas se permutan las siete
inserciones restantes, incluida la repetición de 112, con 64 elecciones de
signos relativos y dos inversiones posibles. Son 645120 transformaciones por
punto, con jacobiano. En dos asignaciones de las imágenes y tres puntos por
asignación, el módulo de la suma dividido por la suma de módulos está entre
0,196 y 0,383. No se observa la cancelación de R8130.

Los márgenes numéricos de convergencia son 2/3 y 1/3 aproximadamente.
El estimador directo de la derivada de nueve campos, en las unidades de
higher_couplings_mc.py, da partes reales 90 ± 20 y 103 ± 25 en la primera
asignación, 78 ± 11 y 104 ± 24 en la segunda. Estimación por bloques con
200000 muestras por semilla, doble precisión. Estos errores internos no
controlan colas raras. Son dos asignaciones y cuatro semillas del mismo
programa, no verificaciones independientes. Se estima la derivada, sin
convertirla al coeficiente de W con factores de escala y el factorial de
la repetición. Es evidencia numérica contra un cero, no una prueba.

## R2401 · Cambiar un campo traslada la restricción

Al apagar solo 53 o solo 54, las cuatro derivadas 11, 13, 44 y 55 reciben
un único término a grado nueve. Las cuatro proceden **del mismo monomio**
en cada caso. Sus factores comunes son 11, 13, 20, 35, 38, 44 y 55,
más los campos 1 y 54 al apagar 53, o 0 y 53 al apagar 54. Por tanto
no son cuatro coeficientes independientes. A grado diez solo la derivada
44 gana alternativas. A grado once las cuatro tienen varias. La obstrucción
hasta diez requiere que el coeficiente respectivo sea no nulo. R2400 no
calcula esos otros dos coeficientes y no se extrapola a ellos.

Reproducción desde la raíz con el entorno anterior. El fichero de cortes
solo enumera las cuatro ecuaciones indicadas, no certifica el resto del vacío.

```bash
python "$D/scripts/b565_top_rule_couplings.py" fields local/astra-fields.pkl
python agents/astra/scripts/source_amplitude.py local/astra-fields.pkl
RULE_I=exact python agents/astra/scripts/source_cuts.py
python -m pytest -q tests/test_astra_force_rank.py
```
