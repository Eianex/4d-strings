# R058. El giro de orden seis necesita mezclar los triángulos

**Cálculo exacto y argumento algebraico.** Partimos de las corrientes libres
de [R057](cyclic-fields.md) en la base de [R056](orbit-lattice.md).
[Opus, R011 §3](d4-rigidity.md) ya construyó el giro de tipo A₅ × A₁ en E₆.
Aquí estudiamos qué orientaciones de los tres triángulos lo admiten y
construimos el signo del giro para dos emparejamientos de la red.
[Pruebas reproducibles](../tests/test_orbit_twist.py).

## El obstáculo

En cada base de raíces simples de A₂, C lleva la primera raíz a la segunda
y esta a menos la suma. Es un giro de un tercio de vuelta. Actúa trivialmente
sobre las tres clases del dual, mientras que cambiar el signo las invierte.
El pegado de E₆ dentro del dual de A₂³ usa una recta con las tres componentes
no nulas. Las rotaciones independientes de un sexto, un tercio y media vuelta
actúan por los signos (−,+,−). No conservan la recta, ni invirtiendo el sentido
de los giros ni permutando los planos.

Hay una segunda restricción. Una elección de orientación en cada plano
define R, que gira los tres un tercio según esas orientaciones. Conservar
la estructura compleja equivale a conmutar con R porque en esa estructura
R multiplica por la raíz cúbica ω=exp(2πi/3).

Generamos el grupo de Weyl por las seis reflexiones simples. Para cada
una de las ocho orientaciones, de 51 840 elementos conmutan 648 con R.
Entre ellos hay 72 con el espectro real deseado. Se reconocen por g⁶=1
y las trazas de las tres primeras potencias, respectivamente −2, 0 y −2.
En efecto, junto con la dimensión seis estas trazas fijan las multiplicidades
de los signos y de ambos pares complejos de raíces de la unidad.

Los 72 dan trazas reales (−2,1,1) para g, gR y gR². Si el determinante
complejo fuese uno, los exponentes en sextos tendrían que ser (1,2,3) o
sus opuestos, salvo permutación. Al sumar cero, dos o cuatro a los tres
exponentes, las trazas reales serían −2, −2 y 4 en algún orden. Por tanto
ninguna de las ocho orientaciones originales sirve para ese requisito.
Es una restricción sobre el grupo y las estructuras ensayadas.

## Una orientación adaptada

En coordenadas de los tres planos tomamos g que invierte el primero e
intercambia los otros dos aplicando −C a ambos. En la base simple de E₆
es entero, pertenece al grupo enumerado y fija la clase de pegado w de R056
módulo E₆. En los planos primero, simétrico y antisimétrico actúa por

    −I,  −C,  C.

El plano simétrico contiene pares (v,v) y el antisimétrico pares (v,−v).
Invertimos la orientación solo del simétrico. Ahora los ángulos complejos
son −1/2, 1/6 y 1/3 de vuelta. Suman cero. El nuevo giro auxiliar de un
tercio no es entero en la red. Solo se usa para escoger la estructura
compleja de las corrientes reales, no como simetría discreta adicional.

En la descripción libre, rotar los fermiones reales por la misma matriz
ortogonal conserva su contracción con las corrientes bosónicas. En la
base compleja adaptada se emparejan fases opuestas en cada sumando de la
supercorriente. Esto cambia la elección compleja respecto a los triángulos
iniciales. No se afirma que deje fija la misma elección de campos quirales
marcados ni que determine por sí solo el levantamiento en los espinores.

## Dos emparejamientos y un signo explícito

Tomamos dos copias de E₆ con métricas de signo opuesto y añadimos (w,±w).
Como w tiene orden tres y el producto tiene determinante nueve, las dos
redes obtenidas son unimodulares. El código verifica paridad e integralidad.
La acción A que deja fija la izquierda y aplica g a la derecha conserva
ambas redes. En los 36 productos de las seis corrientes lineales de cada
lado, el número de invariantes es seis veces la dimensión fija derecha.
Vale cero porque g carece de autovalor uno. Es el criterio de R011 en este
sector. No excluye deformaciones torcidas ni otros campos.

En una base de cada red emparejada, sea M su matriz de Gram. Tomamos L
triangular inferior con media diagonal de M y las entradas inferiores de M.
El cociclo de dos filas u,v es (−1)^(uLvᵀ). La diferencia ALAᵀ−L es
antisimétrica porque L+Lᵀ=M. Sea P su parte inferior estricta. Al actuar
sobre el campo de momento u añadimos el signo (−1)^(uPuᵀ). Su polarización
reproduce la diferencia módulo dos y por tanto respeta los productos.

Tras seis pasos el exponente usa la suma de AⁿP(Aⁿ)ᵀ desde n=0 hasta n=5.
En ambos casos su diagonal es par y la suma con su traspuesta es par.
Todo vector entero recupera su signo. El orden del levantamiento bosónico
es exactamente seis porque ya lo es en los momentos.

En el subespacio fijo, los momentos izquierdos son exactamente E₆ porque
la clase derecha debe ser cero. La misma prueba de paridad aplicada a P
restringida a esta base da signo positivo en toda la red fija.

**Abierto.** Falta determinar las fases de los espinores, construir los sectores torcidos y contrastar el balance de
niveles. La cuenta de invariantes sola no selecciona cuatro dimensiones.
