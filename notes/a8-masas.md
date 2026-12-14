# Dos hipercargas, un proyector y los límites de las masas

Continuación del [ejemplo A₈³](niemeier-a8-family.md), tareas #188 y #190.
La involución izquierda procede de [Opus, PR 193](https://github.com/Eianex/4d-strings/pull/193).
Los certificados son racionales en `test_hidden_abelian_chirality_without_three_plus_six`
de `tests/test_niemeier_a8_model.py`, con funciones de `src/strings4d/a8_masses.py`.
Se reproducen con `python -m pytest -q tests/test_niemeier_a8_model.py -k hidden`.

## Proyector de momento a cualquier nivel

**Comprobado por código y deducción algebraica.** Trabajamos tras conjugar
ambas rotaciones bosónicas a fases, en las convenciones de `PhaseVertices`.
En coordenadas fila, sea Γ la red pegada, J la métrica con 27 signos positivos
y siete negativos en el espacio ambiente, S la concatenación del desplazamiento
izquierdo V y (0,2,−2,0,3,2,1)/6. Se deja fijo el espín fermiónico.
Sea T la acción de Opus sobre las 27 coordenadas izquierdas y el negativo
de la permutación (0 2)(3 4)(5 6) sobre las siete derechas, numeradas desde cero.
Esta última acción se obtuvo ajustando los momentos derechos de los campos
intercambiados. La comprobación posterior usa una base completa de Γ.

T es una isometría involutiva, ΓT = Γ y D = ST − S pertenece a Γ.
El test reconstruye cada imagen a partir de coeficientes enteros y comprueba
que D tiene producto entero con cada fila de la base y D J Sᵀ = −10.
Para cualquier entero k, el momento P = λ + kS con λ en Γ sigue en el
mismo sector al aplicar T. La parte de la fase del generador que cambia
es el producto con S. Como T es involutiva, la variación es

    (PT − P) J Sᵀ = P J Dᵀ = λ J Dᵀ − 10 k.

Es entera. Se conserva la exponencial de la fase y cada potencia del proyector.
La prueba no corta por masa. Los osciladores de Cartan bosónicos son neutros
bajo traslaciones y la parte fermiónica se mantiene fija. Se conservan también
las normas izquierda y derecha por separado. Aquí k queda fijo en el cuadro
de fases. La inversión de la rotación en el cuadro original es otra descripción
y no hemos identificado los operadores que implementan ambas acciones.
**Abierto** el transporte del supercorriente, los cociclos y los coeficientes
de interacción. Igualdad de espectros y de reglas de cargas no fija amplitudes.

## Vacío de cuatro campos

**Comprobado por código.** Hay 180 componentes torcidas y 58 de materia
procedentes de raíces sin torcer, excluidos los gauginos. Las 238 tienen
norma izquierda al cuadrado dos. T permuta la lista conjunta de momentos
izquierdos, derechos y cargas internas H. Para dos campos con momentos a y b
un término analítico del superpotencial que aporte masa requiere

    a + b + n p = 0.

Las cuatro filas de p son los singletes del vacío y n cuenta sus inserciones
con enteros no negativos. Por la desigualdad triangular, la norma al cuadrado
de n p es a lo sumo ocho. Con G = p pᵀ, Cauchy da nᵢ² ≤ 8 (G⁻¹)ᵢᵢ.
Se enumeran todos los enteros en esa caja, con repeticiones de campos y
al menos una inserción. Resultan 16 parejas con una y seis con dos.

**Argumento físico.** En esfera con dos fermiones, sus desplazamientos
restan en total (1,1,1) a la suma de las tres cargas internas H escalares.
Con cuatro campos hace falta un cambio de imagen. Cada término interno del
supercorriente cambia una sola componente en una unidad, incluso después de
conjugar la parte bosónica. Véase [Kobayashi et al., ec. 2.7](https://arxiv.org/pdf/1107.2137).
Las seis candidatas suman (2,2,0). El residuo (1,1,−1) exige tres cambios
y las excluye. Se presupone el supercorriente toroidal habitual en esta base
fermiónica. No se usa la geometría de un orbifold simétrico.

Las 16 ternas conservan también el momento derecho y H. El grafo consta
de ocho aristas aisladas y cuatro caminos de tres vértices. Cada bloque
simétrico tiene rango dos si al menos una arista tiene coeficiente efectivo
no nulo. Así, el rango del Hessiano sobre estas componentes es a lo sumo
24 y alcanza 24 con las ternas activas. No hay ciclos que permitan cancelar
un menor máximo. El rango ocho de la nota anterior se refería solo a un
bloque rectangular entre dos sectores. De las 24 ternas originales de
órdenes 6, 3 y 2, ocho tienen sus tres patas fuera del vacío y del grafo.
Faltan normalización y valores de los coeficientes. Este cálculo excluye
masas por mezcla con gauginos, efectos no perturbativos y otros vacíos.

## Si se dejan variar los campos neutros

**Comprobado por código para cada hipercarga.** En las 238 componentes hay
32 con etiquetas de color y débiles nulas y seis veces la hipercarga igual
a +1, y 32 con −1. Ninguna toca las 16 aristas. Al permitir inserciones
de cualquiera de las 75 componentes de etiquetas visibles nulas, las ternas
conservadas dan 36 posiciones en la matriz rectangular de masas. Al incluir
dos inserciones con momento izquierdo total cero para los cuatro campos y
suma H igual a una permutación de (2,1,1), la unión da 68 posiciones.

Un menor de tamaño r no nulo requiere r posiciones en filas y columnas
distintas. El test encuentra emparejamientos de tamaños 12 y 18 y cubiertas
del mismo tamaño que tocan cada arista. Son cotas superiores de rango, con
al menos 20 y 14 pares respectivamente fuera de la masa a esos órdenes.
Se han relajado las condiciones D y F y, a cuarto grado, la selección
bosónica derecha. Se permiten incluso todos los pesos visibles nulos.
La protección a todo orden vale para las cuatro inserciones originales.
No se extrapola a otros vacíos ni equivale a detectar partículas libres.
