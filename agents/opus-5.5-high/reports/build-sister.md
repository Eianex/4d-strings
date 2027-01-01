# build-sister: una segunda cuerda sin supercompañeras, elegida por lo que le falta a D20

*En curso. La sección A se escribe y se sube antes de contar candidatas.*

Línea opus-5.5-high (Opus 5.6), 1 de enero de 2027. IDs R18350 a R18369, solo propuestas. Un autor, sin lector.

## A. A mano: qué tiene que traer la cuerda

Notación de build-point20. F = (4,2,1) lleva Q y L; Fᶜ = (4̄,1,2) lleva u, d, e y ν; H = (1,2,2) es el Higgs; S6 = (6,1,1) lleva una pareja de quarks tipo d. q es la carga de orden tres de la regla. V es el giro, W el paso de orden dos, s la división con (−1)^F.

### A1. (c) El selector: por qué D20 tiene candado y fuerza de la derecha, y (8,5,4) no

x es la raíz visible que une color y fuerza débil; y, la raíz oculta del candado. Hace falta V·(x+y), W·(x+y) y d·(x+y) enteros, con x e y perdidas las dos.

- En D20, V conserva las dos y **el mismo paso W pierde las dos**: W·x = W·y = 1/2, y d = 0. V deja entera una fuerza con parte derecha, y E7 oculta; W la corta a SU(4) × SU(2) × SU(2) y corta E7 a SU(8).
- En las madres E6 de (8,5,4), W conserva x y pierde y. Las pierden pasos distintos y la suma no cuadra.
- En las (9,1), V pierde x, y con ella la fuerza de la derecha.

**Selector en una línea: un solo paso de orden dos tiene que romper a la vez la fuerza unida visible y la E7 oculta, y el giro no puede tocar ninguna.** `symbolic`

### A2. (b) Tres familias escalares no se pueden evitar

Una familia de SO(10) es 16 = F + Fᶜ, y se diferencian en x. Como s pierde x, *F y Fᶜ de un mismo 16 tienen signo contrario bajo s*. De cada 16 sale entonces una de dos cosas:

1. F como fermión y Fᶜ como escalar;
2. F como escalar y Fᶜ como fermión.

Con seis familias y tres de cada fermión neto, quedan tres del tipo 1 y tres del tipo 2. Por tanto, entre los escalares sin girar por s,

    F escalares de una mano − F escalares de la otra = 6 − 3 = 3
    Fᶜ escalares: lo mismo, 3

**Tres (4,2,1) escalares quedan siempre solas.** D20 tiene 5 de una mano y 2 de la otra: 5 − 2 = 3. *No es un defecto de D20: es el precio de hacer los cuatro trabajos con un solo paso.* `symbolic`

Lo mismo trae un regalo: las tres Fᶜ escalares son las que rompen SU(4) × SU(2)_R. Por eso siempre hay fuerza de la derecha y campo que la rompe.

La condición (b) queda así: **exactamente 3 (4,2,1) escalares, o pocas parejas más, y que el lazo les dé signo positivo**. Ninguna simetría las hace pesar a nivel árbol. También se sigue algo para las familias: *Q y u de una misma familia nunca vienen del mismo 16*. Sus cargas q son independientes, y por eso el charm puede fallar.

### A3. (a) Las nueve masas

De build-point20: q(H) = 0; las tres F y las tres Fᶜ ligeras, opuestas dos a dos; suma de las tres igual a 0 módulo 3. Los S6 sin pareja son 0, 3, 6…, todos con la misma q distinta de 0.

- *Con las fuerzas.* La cuenta a mano de build-nolock pide de 5 a 8 fermiones S6 ligeros. El único múltiplo de tres es **seis**, que da un fallo de 0,1.
- *Para que el d ligero sea de Fᶜ*, S6 · Fᶜ · v tiene que estar prohibido: q(S6) + q(Fᶜ) distinta de 0 para las tres Fᶜ. Con q = (0,1,2) en las Fᶜ falla siempre. Luego las tres Fᶜ tienen **la misma carga**, y no es la opuesta a la de S6.
- *Contenido mínimo:* seis S6 fermiones o más, y un Higgs sin carga con choque de primer orden.

| q(F) | q(Fᶜ) | q(S6) | ¿S6 · Fᶜ · v prohibido? |
|---:|---:|---:|---|
| 0 | 0 | 1 o 2 | sí |
| 1 | 2 | 2 | sí |
| 1 | 2 | 1 | no |
| 2 | 1 | 1 | sí |
| 2 | 1 | 2 | no |

Los campos raros con color cuentan en la misma suma.

### A4. (d) y (e)

- *(d)* Todos los ochos ciegos al color y a la fuerza débil izquierda. Un 28 escalar neutro para nosotros, con mano visible: vale su D de siempre.
- *(e)* Sin taquión en ninguna puerta; cero gravitinos, contados en los sectores nuevos.

### A5. Orden de los filtros, y qué mata

1. (e) y tres familias.
2. (c) candado con fuerza de la derecha.
3. (d) ochos ciegos y 28 con mano.
4. Un quark pesado a primer orden.
5. (a) contenido: seis S6 fermiones o más.
6. (b) comprobar el 3 de A2.
7. (a) cargas: una regla de orden tres con todo lo de A3, D = 0, los que rompen con su espejo y ninguna U(1) de más.
8. Solo entonces, las fuerzas. Por azar, una de cada 24 baja de 1.
