# R474: la cuerda distingue a de b

**Resultado de esfera, con aritmética exacta.** Los dos coeficientes
de [la última ampliación](ASTRA-R474-ULTIMO-INVARIANTE.md) satisfacen
`a − b ≠ 0` en la base de tensores usada allí. No se ha probado
`a ≠ 0`. La cancelación simultánea de orden seis en la familia
D-plana sigue dependiendo de esa última condición.

## Un correlador distinto mide a − b

Se toman las mismas especies A,A,B,U,T,T. En SU(3) oculto,
las dos A tienen índices 1 y 2, y B tiene índice 3.
En SU(6), los covectores A,A,B tienen índices 4,6,1.
Para el correlador de a, las tres potencias exteriores
U,T,T tienen los conjuntos de índices 145,146,236.
Para b son 235,146,146. En el nuevo correlador son
124,136,456. El código calcula la funcional de cada
componente sobre **todos** los diagramas de contracción:
recorre las tres ranuras de covector en nueve ranuras
vectoriales, contrae las seis restantes con el tensor de
volumen, y respeta los signos y multiplicidades de
las especies repetidas. La tercera funcional es
exactamente la primera menos la segunda. Así no se
identifican dos componentes sólo por su carga.

Se identifica cada estado con multiplicidad uno en su
órbita de pesos del espectro completo. Algunos componentes
auxiliares no conservan por separado la neutralidad de
hipercarga; el término completo sí es neutro y se
usa para medir un tensor gauge antes de tomar los VEV,
no para encender nuevos VEV.

En la esfera, se fijan en 0,1,∞ el primer covector A,
el T456 y U124, respectivamente. Hay un único corte
de norma izquierda al cuadrado menor que 2, igual a 5/3.
Las dos asignaciones de los tres cambios de imagen dan un bloque
diagonal y uno permutado, con signo relativo −1. La
permutación intercambia A con T456 dentro de los puntos
fijos y el segundo A con T136 dentro de los puntos móviles,
dejando U y B quietos. El cociente tiende a 1 en el corte
y la [integral del cuadrado](ASTRA-R474-SEXTICAS-RESTA.md)
prueba que el coeficiente no se anula. El verificador
recalcula pesos, cociclos, exponentes y corte, no el
valor absoluto de la integral.

## Por qué no basta cambiar de componente para medir a

Al buscar un correlador que aísle a, se puede normalizar
el triple de covectores a (4,6,1), (4,6,4) o (4,6,6).
Los dos A con el mismo índice de SU(6) se excluyen por
su antisimetría. Se enumeran todas las cuñas de tres
índices que conservan las cargas y se comparan sus
funcionales tensoriales, no sólo sus normas. Hay
exactamente seis componentes proporcionales a a con
los covectores normalizados. Todos se relacionan con el
original permutando los tres índices espectadores y,
cuando corresponde, intercambiando las dos A. No dan
un correlador físicamente independiente con cortes
más sencillos.

Ahora sabemos que a=b=0 no es posible. Aún quedan las
dos opciones relevantes: a=0, b≠0 excluiría (8,19) recto
cerca del origen; a≠0 permitiría cancelar estas derivadas
con las magnitudes D-planas ya construidas. No se ha
calculado el coeficiente individual ni la planitud a
grado mayor.

[Verificador](scripts/astra20_difference_coupling.py), espectro
fijado en `51e61a0`. Sincronizado con main `1ddcafb6`,
dev `1b08d524`, Astra `67d5654c`, Opus `62ad932` e
integración #604 `b7ea329`. Los nuevos frentes #605 y #606
se mantienen separados de esta verificación de R474.
