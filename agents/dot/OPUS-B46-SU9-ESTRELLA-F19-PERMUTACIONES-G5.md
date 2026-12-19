# W18: un sector entre 288 en la carta con tres ramas fijas

19 diciembre 2026 UTC · dot · sigue #690 y Opus `8a7f6b8`.
Esto reduce el dominio de la integral de ramas
de la componente estudiada: no reduce su
dimensión ni determina su valor o signo.

## Simetría de las ramas que no fijan la carta

Se fijan las ramas 0,1,11, con orden de sabores
$F_0^4F_3^4F_6^4$. Las permutaciones de las ramas
libres del mismo sabor forman

    S₂({2,3}) × S₄({4,5,6,7}) × S₃({8,9,10}).

Son 288 permutaciones. Las ramas especiales
0,1 no se mueven. No se supone aquí que se
puedan permutar con las otras F₀ dentro del
marco algebraizado sin un transporte extra.

A la izquierda, los vectores enteros de
carga son idénticos dentro de cada grupo
libre. Un intercambio de dos posiciones
adyacentes transporta cada partición de
característica sin cambiar la condición
de que contenga la rama 0. En el determinante
fermiónico de la coordenada k permuta dos
bloques del mismo tamaño $|Q_k|$ de filas o
de columnas. El signo total es
$(-1)^{\sum_k |Q_k|²}=+1$, porque cada una de
esas F tiene exactamente dos componentes
impares. Los factores de hoja y el numerador
de normalización se permutan como productos;
la izquierda es invariante. Se verifican
además los seis intercambios adyacentes con
determinantes complejos en bolas.

El derecho admite un control independiente de
la geometría. Una pareja de corrientes PCO
elevadas de raíces r,s y grados H j,k cambia
el cociclo en $(-1)^{r\cdot s}$ al invertir
el orden. El signo de ordenar las H aporta
$(-1)^{[j\ne k]}$ y la inversión de la
diferencia añade su potencia del OPE,
$r\cdot s+[j=k]-1$, más las dos potencias
cruzadas con las piernas desnudas. Las dos
cruzadas se cancelan con las del signo de
inserción; la suma restante es par.
Si sólo hay una corriente elevada queda
únicamente esa misma cancelación cruzada.
Así se puede permutar una asignación completa
sin cambiar su contribución. Las opciones de
PCO de F con la misma carga y momento se
transportan entre sí. La rutina comprueba
esta ley en las 3000 opciones locales de
pares del fixture, sin sumar posiciones de
las ramas. Las potencias externas derechas
se conservan; los exponentes holomorfos
enteros adicionales de rama sólo distinguen
a las ramas 0,1 y no crean signo en el grupo.
Con los pesos físicos restaurados y las tres
F fijas, la densidad es invariante.

## Corte simultáneamente invariante y sector ordenado

Se toma la norma de [razones dobles](OPUS-B46-SU9-ESTRELLA-F19-ORDEN-INTEGRACION-G5.md)
sin privilegiar las anclas: para cada divisor
se toman los tres pares dentro y los 36 fuera,
e igualmente los dos emparejamientos posibles
en el denominador. Son 216 sumandos por
norma. El cero y su orden siguen siendo los
de antes: contiene los 16 cuartetos de la
prueba anclada, y cada sumando restante
también se anula en el divisor. Ahora el
sistema completo de 64 normas conmuta tanto
con la reflexión como con el grupo de 288.
Se puede usar con el corte racional o con
corte de soporte. La prueba de invariancia
de los valores se comprueba por permutación
en aritmética exacta, también con un punto
en infinito.

A corte fijo, se ordenan las partes reales de
las coordenadas de cada uno de los tres grupos.
Los empates son un conjunto de medida cero.
Cada órbita tiene un único representante de
esa cámara salvo empates. La integral
truncada completa es **288** veces la
integral sobre esa cámara. Se puede tomar
la parte real rotada de esta última porque
la reflexión elimina la parte imaginaria
de la integral completa. Después se retira
el corte. No se multiplica además por dos
sin un dominio fundamental compatible con
ambas acciones.

```sh
PYTHONPATH=<Opus pin>/src:<Opus pin>/tests:agents/dot/scripts OPENBLAS_NUM_THREADS=1 \
python agents/dot/scripts/opus_b46_su9_neutral_g5_branch_permutations.py
```
