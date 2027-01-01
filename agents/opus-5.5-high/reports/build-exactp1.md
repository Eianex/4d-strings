# build-exactp1: las cuerdas sin gemelos, con masas exactas

## A. A mano, antes de calcular masas

Línea opus-5.5-high (Opus 5.6), 1 de enero de 2027. IDs R18783, R18784 y R18815 a R18824, solo propuestas. *Esta sección se sube antes de calcular ninguna masa.* De la regla de conteo ya se conocía el orden de los grupos (build-nextlattice, B2).

Nombres: **P1** = 26368, **P2** = 24440, **P3** = 18191, **P4** = 18036, de la red D10 × E7 × A5. P1 a P3 tienen dos lecturas buenas cada una, que cambian qué SU(2) de una SU(3) es la débil o cómo se reparte Y.

### A1. Condiciones de paso

1. **Quién va primero.** El grupo de campos con suma de cargas cero y menor masa² media, por programa entero cerrado. Pasa si es neutro para color, débil e Y, o si lo que queda tras encenderlo tiene tres familias. Listón: 0,002 g² M_s². Si la ventaja es menor, *sin decidir*.
2. **Impares.** Ningún escalar de cajón impar con masa² negativa. Listón: +0,002.
3. **D libre.** Si algo nuestro es negativo por sí solo, ¿hay un ajuste de las U(1) rotas que lo suba todo por encima de cero? Se decide con un problema lineal cerrado. Es condición necesaria, no suficiente: los campos encendidos añaden masas que aquí no cuento.
4. **Control del programa.** Invariancia modular. En la madre t² la masa debe ser solo la de la carga anómala: cero para las cargas que suman cero. La columna «pole», por debajo de 10.

### A2. Predicción, `heuristic`

- P1 tiene suma de cargas cero, así que no tiene la parte de la traza. Sus masas de la madre deben ser *todas* cero. Es el mejor control de las cuatro.
- La diferencia entre regla y masa exacta fue de 0,005 de media en la red E6⁴. El empate de P1 se romperá, y no sé hacia qué lado.
- Espero que la condición 3 sea la que más daño haga, como en la 34.

### A3. El triángulo del plano 3

Tres campos del cajón 0 con vectores izquierdos que suman cero y todos en el plano 3. Si los hay neutros, hay una dirección exacta que se cierra sobre sí misma (build-exactmin), y se puede buscar su mínimo. Se mira en las cuatro.

### A4. Fuerzas y protón `symbolic` lo primero, `heuristic` lo segundo

**Las fuerzas: nada cambia en la cuerda.** La normalización de Y es la suma de los dos trozos,

    k_Y = 2/3 + 1 = 5/3,   sen²θ = 1/(1 + k_Y) = 3/8

igual que en la gran unificación. Lo que sí cambia es el motivo. Allí 5/3 sale de que color, débil e Y son trozos de una sola fuerza. Aquí sale de dos sumandos de bloques distintos. Si B − L y T₃ derecha se rompen a una energía menor que la de la cuerda, el camino hasta nuestras energías es el de un modelo izquierda-derecha, no el de SU(5).

**El protón.** El portador X une un quark con un antiquark o con un leptón. En las lecturas con gemelos X es una raíz: se cae del espectro sin masa, pero su vector está en la red y vuelve en los modos pesados. Con Y partida ese vector no está. Falta ver si queda otro camino. El proceso de cuatro fermiones Q Q → anti-u anti-e, y los parecidos, solo es posible si los vectores izquierdos de los cuatro suman cero. **Se puede comprobar con los vectores que ya hay, y en la misma cuerda con las dos lecturas.** Apuesta: con Y partida no quedará ninguno de los que van por X.
