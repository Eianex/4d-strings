# build-rule6: la regla de los acoplos cuando el giro tiene el 2 y el 3

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R17853 a R17859 y R17870 a R17879, solo propuestas. Viene de [build-allorders](build-allorders.md).

## A. Escrito antes de calcular

**Clases de campos.** El giro a la derecha es (1, 1, −2)/6. Un campo del sector k, con k = 1, 2, 3, lleva en los tres planos los giros

- k = 1 (sexto): 1/6, 1/6, 2/3
- k = 2 (tercio): 1/3, 1/3, 1/3
- k = 3 (medio): 1/2, 1/2, 0
- U (sin girar): 1 en un solo plano.

El sector 4 no trae campos de esta mano: son las antipartículas del 2.

**Qué productos de campos girados caben** (a mano, por suma de sectores 6 o 12):

- tres girados: 2 2 2; 1 2 3; y 3 3 con un U del plano 3;
- cuatro: 1 1 1 3; 1 1 2 2; y 3 3 3 3 con un U;
- cinco: 1 1 1 1 2, y otros con suma 12;
- seis: 1 1 1 1 1 1; 2 2 2 2 2 2; y otros con suma 12.

A cada uno se le pueden añadir U si las cargas lo permiten.

**Conjetura, a mano.** Con tres girados, la esfera es un triángulo doblado. El cambio de coordenadas sigue dando una forma única por plano, así que «izquierda × derecha» debe seguir valiendo.

1. 2 2 2 con U: triángulo de ángulos (1/3, 1/3, 1/3), como en M65, en los tres planos. Los números r son los de SU(3), combinados según las copias.
2. 1 2 3 con U: en los planos 1 y 2, triángulo (1/6, 1/3, 1/2). En el plano 3 el campo de medio giro no gira. No hay ninguna forma, y *todo U del plano 3 debe dar cero*.
3. 3 3 con U del plano 3: no hay forma en ningún plano. *El acoplo de tres campos no se corrige a ningún orden.*
4. Cuatro o más girados: la forma existe, pero la esfera ya no es un triángulo. No espero regla sin integral con U añadidos.

**Dónde puede fallar.** La media izquierda es constante solo si ningún U tiene un polo de más al acercarse a un campo girado. Hay que mirarlo.

**Controles que deben salir:** N = 3,161 y 3,983 (build-mix); los ocho acoplos de cuatro campos de M30; el cero del charm y el 3,9486 del strange y del muon (core-ratio56), con seis campos.

**Pasa** si la regla da los controles sin ajustar nada. *Falla* para una clase si no da uno, o si la media izquierda no es constante. Digo cuál y me quedo con lo que sí vale.
