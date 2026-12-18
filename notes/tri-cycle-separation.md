# R2322–R2323 · Separar materia y dobletes de Higgs

**Comprobado por código con etiquetas exactas del espectro de R2309.
Argumento de existencia condicionado a la selección de esfera de R2316.**
Usamos el punto mixto en toda esta nota. No extrapolamos los determinantes
del punto ampliado.

## 1. Qué se mantiene ligero

Las cuatro agrupaciones de seis pesos del sector cinco se numeran de cero
a tres, en orden creciente de carga oculta como en [R2320](tri-cycle-bridge.md).
Las filas de referencia empiezan en 101, 107, 113 y 119. Probamos reservar
los bloques uno y dos para materia y buscar el doblete de Higgs de tipo
abajo en el tres. Para el de arriba usamos la fila 94 del sector cuatro.
Esta asignación reúne campos de sectores distintos. No identifica el
Higgs de arriba con el del bloque de quince de R2320.

En el [orden de filas habitual](tri-cycle-vacua.md) activamos los seis
singletes 49, 65, 72, 76, 90 y 105. Los módulos cuadrados en unidades
del término de Fayet–Iliopoulos son 24, 12, 12, 12, 36 y 36. Las seis
columnas de carga son independientes, las escaleras de color y débiles
anulan los seis campos y el balance se verifica en las diez corrientes.
Queda el álgebra del Modelo Estándar. Los dos bloques de materia contienen
en total seis copias de los antiquarks de tipo abajo y seis de los dobletes
leptónicos. Para ninguno existe un término de masa con un compañero de la
tabla, a ningún grado en estas seis filas, por conservación de cargas.

## 2. Interacciones que pasan el filtro

Aplicamos el [filtro de momentos internos](tri-cycle-right.md) después de
resolver las diez cargas. Los números de asignaciones cuentan conjuntos de
raíces sin ordenar, con todos los candidatos del tercer plano incluidos.

* Las filas 51, 60 y 94 admiten inserciones de multiplicidades
  (1,1,1,1,2,1). Son siete inserciones además de las tres patas externas,
  grado diez en total. Quedan seis asignaciones.
* Para el bloque uno, las filas 51, 110 y 124 de quark y las filas
  54, 107 y 124 de leptón requieren (2,2,1,2,3,3). El bloque dos cambia
  110 por 116 y 107 por 113, con (2,2,2,1,3,3). Son trece inserciones,
  grado dieciséis. En cada caso quedan 48 asignaciones. Los pesos 119
  y 124 son las dos componentes débiles de un mismo doblete.

Usamos la notación habitual Q y L para los dobletes de quarks y leptones,
U, D y E para los conjugados de los singletes de tipo arriba, abajo y
electrón, y H para el doblete de arriba. En los dos bloques reservados a
materia, LH, UDD, LQD y LLE no tienen solución de cargas, incluso al
mezclar los dos bloques. Los términos QQQL y UUDE admiten siete
inserciones por cargas, pero ninguna distribución de raíces compensa su
momento derecho. El [test](../tests/test_tri_cycle_separation.py)
usa pesos representativos de cada contracción. Cambiar componentes por
una escalera de color o débil no altera las otras cargas ni los momentos
internos, y las tres copias de cada fila tienen los mismos datos.

El veto afecta a los términos directos con esas patas y esos valores
de vacío. El intercambio de campos adicionales, la mezcla de los bloques
y los efectos no perturbativos siguen abiertos. No se calcula la vida
media del protón. Tampoco se deduce una jerarquía física de masas de los
grados diez y dieciséis.

## 3. Qué ecuaciones de vacío se pueden resolver a la vez

Entre las 83 filas hay catorce con solución de carga como derivada
externa. La 25 daría un término lineal ausente en el fondo supersimétrico.
Las filas 47 y 48 fallan por los momentos internos. De las once restantes
solo 2, 3 y 4 pasan las sumas de raíces derechas. Tienen multiplicidad
uno y grado tres en cada una de las dos ternas activas 90 y 105.

Quedan tres bloques de masa de dobletes, de tres por tres. Denotamos
por A el de filas 101 y 61, B el de 119 y 61, y C el de 119 y 100.
La fila 94 queda ligera en esta prueba. Cada entrada de C tiene grado
uno en cada terna, así que su determinante tiene grado tres en cada una.
Se puede imponer que sea cero junto con las tres derivadas.

En el producto de los dos planos proyectivos de direcciones familiares,
sean x e y las clases de hiperplano. Las cuatro ecuaciones dan la misma
clase, tres veces x más tres veces y. En el producto de las cuatro
clases, el término con dos factores x y dos factores y tiene coeficiente
6 × 3 × 3 × 3 × 3 = 486. Por el [argumento de R2310](tri-cycle-vacua.md)
hay un cero común para cualesquiera coeficientes compatibles con esos
grados. Se reescala cada terna para el balance canónico. Este número no
cuenta vacíos. Es esencial suponer que las reglas de esfera eliminan las
demás fuentes en el superpotencial efectivo considerado.

**Condición adicional para el Higgs de abajo.** Sean u y v las componentes
de un doblete ligero en las filas 101 y 119. Con las matrices orientadas
de las filas a las columnas se requiere

$$
C^t v=0,\qquad A^t u=-B^t v.
$$

La primera ecuación tiene una solución no nula en el cero común. Si A
es invertible la segunda se resuelve siempre. Si es singular hace falta
que algún vector no nulo del núcleo de la primera pase por B transpuesta
a la imagen de A transpuesta. Queda por comprobar esta condición y por
medir los acoplamientos proyectados. La existencia de un doblete ligero
cualquiera no garantiza su componente en la fila 119.
