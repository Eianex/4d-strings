# build-anti: cinco familias y dos antifamilias

**Qué se ha construido:** la regla que dice qué cuerda puede dar cinco familias y dos antifamilias, y la primera cuerda que encuentro con ellas, con tres familias netas y las cargas sueltas encerradas de forma exacta. No es un mundo completo: *no hay etiqueta nueva, M75 sigue libre*.
**Qué cambia:** el paso de orden dos queda descartado con solo dos antifamilias. El trabajo pasa a la madre (13,26,31), giro (1,1,2)/6 y paso de orden tres.
**Nuevo y comprobación:** nuevos, la cuenta de los cinco dieces (A.7), el cierre exacto con SU(8) y el motivo por el que u y e siguen a Q (C.3). Comprobación: los bosones que se comen parejas, hallado a la vez en build-unit.

## Para el propietario

**Paso 1. Qué se busca.** Una familia lleva quarks Q, u, d y leptones L, e. Una antifamilia lleva los contrarios. Con cinco familias y dos antifamilias quedan tres netas. Las dos parejas que sobran serían quarks nuevos, a la escala m, y servirían para juntar las tres fuerzas.

**Paso 2. Qué signo deben llevar.** Una regla exacta de signos distingue materia (impar) de Higgs (par). Protege al protón. Los quarks nuevos deben ser impares, como las familias.

**Paso 3. Una cuenta que obliga.** En estas cuerdas hay siempre cinco grupos de quarks que el giro no tuerce. El paso W parte cada uno: deja Q, o deja u y e.

- Con un paso de orden dos, el número de grupos impares es siempre par: 0, 2 o 4.
- Son cinco, así que al menos uno queda par. No puede ser de una familia.
- Con un paso de orden tres, los cinco sí pueden ser impares.

**Paso 4. Los bosones también comen.** Si color y fuerza débil viven dentro de una fuerza mayor, esa fuerza se rompe. Sus bosones ganan masa y se tragan parejas de quarks. Hay que restarlas.

**Paso 5. El recuento.** Lo que queda tras restar:

| Cuerdas con tres familias | Paso | Dos Q̄ impares y tres d̄ impares |
|---|---|---:|
| Dieciséis madres de neto seis | dos | 0 |
| Las 94 de build-noexo, su mejor madre | dos | 0 |
| (9,5) y (7,14) | tres | 0 |
| (13,26,31), 3584 lugares | tres | **62** |

Los ceros de orden dos son los que anuncia el paso 3. Los de orden tres, porque esas madres traen un solo contrario.

**Paso 6. Un regalo.** En 16 de esos 62 lugares hay una fuerza oculta SU(8) con muy poca materia: tres parejas. Todas las partículas de media carga la sienten, y nada más la siente. Si SU(8) encierra, *no queda ninguna carga suelta*.

**Paso 7. Dónde falla.** Los números que esa cuerda da a una pareja Q son los mismos que da a una pareja u y a una pareja e. Ninguna regla de ese tipo deja ligeras las dos Q y pesadas u y e. Con las tres cosas ligeras las fuerzas fallan por 1,6 unidades, y queremos menos de 1.

**Paso 8. Lo más cerca.** Con *una* sola Q ligera sí se separan. Haría falta una Q, dos d y un Higgs, y nada más: fallo 0,7. La cuerda da el Higgs protegido de tres en tres, y tres son demasiados. El fallo sube a 3,4 en el caso con top directo.

**Qué queda.** Una cuerda igual, pero con un solo Higgs protegido en vez de tres copias.

## A. A mano

**1. Dónde viven los contrarios** (`symbolic`). Un sector torcido por kθ y el torcido por −kθ son la misma partícula y su antipartícula. Con el giro (1,2,3)/6:

| Sector | Giro de cada plano | ¿Queda un plano quieto? |
|---|---|---|
| θ y θ⁵ | (1,2,3)/6 | no |
| θ² y θ⁴ | (1,2,0)/3 | sí, el tercero |
| θ³ | (1,0,1)/2 | sí, el segundo |

- Con un plano quieto, la mitad de izquierda y la de derecha llegan juntas. Sale siempre una pareja, campo y contrario, y θ solo decide cuántos quedan de cada uno. *Ahí viven los contrarios.*
- Con (1,1,2)/6 solo θ³ deja un plano quieto. θ² es (1,1,2)/3 y no deja ninguno. Hay menos sitios. *Excepción encontrada después:* en la cuerda de C los contrarios están en θ² con el paso, junto a los campos de su misma mano. Un sector sin plano quieto fija la mano, no la carga.

En las 18 clases de madres SU(5) con giro (1,2,3)/6, todos los dieces contrarios están en θ⁴. En las SO(10) y E6 los hay también sin torcer y en θ (`numerical`, orden `mothers`).

**2. Qué deja el paso de un diez contrario** (`symbolic`). Dentro de un diez, Q, u y e tienen fases distintas del paso W. Con W = (a,a,a,b,b) y 3a + 2b = 0, las fases son a + b, 2a y 2b.

- *Paso de orden dos.* a − b = 1/2: u y e van juntos y Q va aparte. Cada diez contrario deja Q̄, o bien ū y ē.
- *Paso de orden tres.* a − b = 1/3: las tres fases son distintas. Cada diez contrario deja **una sola** cosa: Q̄, ū o ē.

**3. El punto clave: ¿es natural que pesen u, e y no Q?** Una antifamilia entera pesa lo mismo en las tres fuerzas y no ayuda. Hacen falta dos Q̄ sin ū ni ē ligeros. *No hace falta que una regla los distinga:* el paso puede no dejar ninguna ū ni ē. Con orden dos basta que los dos dieces contrarios tengan la misma fase; con orden tres, también. Es lo que pasa en (8,5,4): dos Q̄, cero ū, cero ē (`numerical`).

**4. Cuántos hacen falta, contando solo Q̄.** Tres familias netas con dos Q̄ piden (A.8 corrige el primer punto):

- paso de orden dos: madre de neto seis con dos dieces contrarios o más;
- paso de orden tres: madre de neto nueve con dos dieces contrarios o más.

**5. Con qué madre.** En las 604 (`numerical`):

| Neto | Fuerza | Dieces + contrarios |
|---:|---|---|
| 9 | E6 | 9 + 0 |
| 9 | SO(10) | 10 + 1 |
| 9 | SU(5) | 9 + 0, 10 + 1 |
| 6 | SU(5) | 7 + 1, 8 + 2, 8 + 2 |
| 6 | SO(10) | 6 + 0, 8 + 2, 10 + 4 |
| 6 | E6 | 7 + 1, 8 + 2, 9 + 3, 11 + 5 |

*Ninguna madre de nueve tiene dos.* En las 940 cuerdas de orden tres ya guardadas de las madres (9,5) y (7,14) hay como mucho una Q̄ (`numerical`). El de orden dos queda abierto, con la condición de A.8.

**6. El seguro de las cargas sueltas** pide E7 oculta. Con neto seis solo hay tres madres así: la SU(5) (9,1) y las E6 (5,1) y (5,2). Son las de los 108 lugares ya guardados.

**7. Una cuenta que obliga** (`symbolic`; el número de u, comprobado en seis madres sin excepción, orden `still`). Dentro de E8 hay cinco dieces sin torcer. Son i = 1…5, uno por cada valor del índice de la otra SU(5). Cada uno sale como campo, como contrario o como bosón, según el giro; con fase 1/2 en el giro, como campo y contrario a la vez. La cuenta vale para el primer E8 y para fuerzas nacidas de una sola SU(5) suya.

- *El paso.* Con orden dos, el diez número i deja Q si su fase wᵢ es 1/2, y u con e si es 0. Las cinco fases suman un entero. Luego el número de Q es par (0, 2 o 4) y el de u es impar (5, 3 o 1).
- *La paridad.* El producto Q Q Q Q u, con los cinco índices distintos, no lleva ninguna carga. Sus signos multiplican +1. Con dos Q y tres u ocurre igual.
- *Resultado:* **de los cinco, los impares son siempre un número par.** Al menos uno es par.

Con paso de orden tres, cada i deja Q, u o e, con x, y y z veces y x − y múltiplo de tres. Los cinco pueden ser impares solo si x es impar: (1,1,3), (3,0,2) o (1,4,0).

**8. Qué pide eso.** Con orden dos, uno de los cinco es par y no puede ser de una familia. Hay dos casos:

- es un campo: necesita una pareja par propia, además de las dos impares;
- es un bosón de una fuerza mayor que la nuestra: al pesar se come una pareja par, que también debe existir.

Así que dos dieces contrarios no bastan. **Hacen falta tres:** dos impares y uno par y pesado.

**9. Las parejas que se comen los bosones** (`symbolic`). Hallado también en build-unit, con más detalle. SO(10) traga dos parejas Q y una d; SU(5) volteada, una Q. La unidad de más de color en las madres E6 era esa cuenta sin hacer. Un matiz nuevo: el bosón tiene signo. Solo puede tragar una pareja de su mismo signo.

## B. El recuento

`numerical`, órdenes `places`, `table` y `best`. Cuento Q̄, d̄, ū, ē y L̄ de cada lugar con tres familias netas.

| Lista | Lugares | Con dos Q̄ o más | Dos Q̄ y tres d̄ libres e impares, D = 0 | ¿Cierre de cargas? |
|---|---:|---:|---:|---|
| (9,1), paso dos con SU(8) | 12 | 4 | 0 (una impar, una par) | sí |
| (5,1) y (5,2), paso dos | 96 | 96 | 0 (SO(10) traga dos de tres) | sí |
| (10,15,52), de build-noexo | 35 | 34 | 0 | sí |
| otras trece madres de neto seis, paso dos | 3960 | 1676 | 0 | no mirado |
| (9,5), paso tres | 300 | 0 | 0 | — |
| (7,14), paso tres | 640 | 0 | 0 | — |
| (6,14), paso tres, lista completa | 3060 | 0 | 0 | — |
| (13,26,31), paso tres | 3584 | 120 | **62** | 16 con SU(8), 8 con dos SO(8) |

- «Otras madres» son clases con dos dieces contrarios o más, una madre por clase. En ellas añadí el paso de orden dos, que no estaba guardado. En (9,1) miré también los 28 lugares sin exigir el cierre: cero. En (5,1) y (5,2) solo los que cierran.
- «Impar» es bajo una regla de signos exacta que deja tres familias impares y ninguna par. Probé todas las que dejan solas a nuestras fuerzas.
- Para D = 0 probé los 20 juegos de neutros más grandes de cada reparto. Un juego menor podría pasar donde esos fallan.
- De las 94 solo miré las de una madre. Ahí hay tres Q̄, todas impares, y la fuerza mayor tiene un bosón par sin pareja par que tragar. Es A.8.

**Frente al azar.** En paso dos hay más de 1800 lugares con dos Q̄ y ningún éxito; en paso tres, 62 de 120. No es suerte: es la cuenta de A.7.

## C. La cuerda: (13,26,31), lugar (94,18,20)

**1. Qué es.** Giro (1,1,2)/6, retículo E8 + E8 + E6, paso de orden tres. Hay 16 lugares iguales en contenido; comparé dos y dan las mismas cuentas de reglas. 486 campos. Fuerzas: SU(4) que contiene el color, SU(3) que contiene la débil, y ocultas SU(8), SU(4), SU(2), SU(2).

| | Total | Tragadas | Libres |
|---|---:|---:|---:|
| Q̄ | 2 | 0 | 2 |
| ū, ē | 1, 1 | 0, 0 | 1, 1 |
| d̄ | 19 | 1 | 18 |
| L̄ | 17 | 1 | 16 |

Con paridad exacta: impares 2 Q̄, 1 ū, 1 ē, 8 d̄ y 7 L̄; pares 10 d̄ y 9 L̄.

**2. El cierre es exacto** (`symbolic`, con comprobación numérica, orden `lock`). Hay un vector y de SU(8), de los 70, y una raíz rota x que une color y fuerza débil. x + y tiene producto entero con V, con W y con todo el retículo. Luego en cualquier nivel

    parte suelta de la carga = (número de ochos) ÷ 2, módulo 1.

- Los 48 campos sueltos son exactamente los 48 de SU(8): tres 8 y tres 8̄.
- D = 0 se cumple con SU(8) entera.
- Que SU(8) encierre sin romperse es una suposición (`conjecture`). Con b = 21 es un freno muy fuerte.

En (38,62,20) y siete lugares parecidos los sueltos están en dos SO(8) ocultas. Lo he visto solo en los campos sin masa.

**3. Por qué u y e siguen a Q** (`numerical`, igualdad de cargas). Con el giro (1,1,2)/6 sobre E6 la regla no puede cargar a W (build-rule3). Queda una regla ordinaria de orden tres: masa grande si los números suman 0. Aquí las dos Q̄ tienen los mismos números, y *toda* pareja Q Q̄ tiene la carga de alguna pareja u ū y de alguna e ē. De las 531 441 reglas, 157 464 dejan ligeras las dos Q; en ninguna de ellas pesa ū ni ē.

*El punto clave del encargo sale así:* el paso separa Q de u y e solo si no deja ū ni ē. Si las deja, una regla ordinaria no las distingue.

**4. Qué contenidos sirven** (`numerical`, un lazo, freno SU(8) sin materia ligera, lo demás en la cuerda; orden `shop`).

| Q, u, e | Mejor d y dobletes de más | Fallo | m en GeV |
|---|---|---:|---:|
| 2, 0, 0 | 5 y 2 | 0,57 | 7·10¹¹ |
| 2, 1, 1 | 2 y 0 | 1,57 | 7·10¹⁰ |
| 1, 0, 0 | 2 y 0 | 0,66 | 2·10⁹ |
| 1, 0, 0 | 3 y 1 | 0,87 | 8·10⁹ |

**5. Las reglas con una Q ligera** (`numerical`, orden `six`). 16 paridades por 78 732 reglas de orden tres: 2072 juegos de valores, 944 con D = 0. Exijo ū y ē pesadas y ningún triplete par ligero.

- Hay juegos donde solo quedan nuestras fuerzas, SU(8) y una U(1) de más.
- *El Higgs ligero sale de tres en tres:* 0 o 3 parejas pares, nunca una. Las tres tienen los mismos números.
- Con una Q y dos d ligeras queda siempre además un doblete impar. Con un Higgs puesto a mano el fallo es 1,06; con los tres que da la regla, 3,4.

**6. El mejor juego con Higgs** (`numerical`, orden `left`, clases exactas). Con 40 valores encendidos queda una U(1) y una parte finita de orden 24.

| | |
|---|---|
| Ligeras en m | una pareja Q, dos d, un doblete impar, tres parejas de Higgs |
| Masa grande del Higgs | prohibida |
| Top | cuatro términos directos Q u H |
| Masas que dejan los números | dos de arriba, dos de abajo, dos leptones; faltan tres, y no he mirado el puente |
| u d d | prohibido, por números y por signo |
| Fuerzas | fallo **3,4** |

La cuenta de fuerzas pone todo lo demás en la cuerda. No he puesto potencias reales porque ya falla.

**7. Muerte.** Fallan las fuerzas y faltan masas. No calculé el ritmo de u u d e, ni Q Q Q L, ni el freno con pesos reales: el punto muere antes. **Sin etiqueta.**

## D. Lo que bloquea

1. *Paso de orden dos:* A.7. Hacen falta tres antifamilias libres, una de ellas par y pesada.
2. *Paso de orden tres sobre (1,2,3)/6:* las madres de neto nueve traen un solo diez contrario.
3. *Paso de orden tres sobre (1,1,2)/6:* hay antifamilias y cierre, pero la regla es ordinaria y los Higgs vienen en trío.

## Límites

- Una madre por clase de espectro. Pasos de orden dos y tres.
- «Todas las reglas» son números módulo tres por signos, con los valores más grandes que cada una permite.
- F = 0 sin mirar. La U(1) que sobra necesita un valor cerca de m.
- **Aviso sobre M74:** su color y su fuerza débil viven en dos SU(4) mayores. Los bosones rotos llevan carga suelta y se tragan parejas sueltas. No sé si build-count74 lo restó; sus fallos de fuerzas pueden moverse.

## Títulos propuestos para el registro

- R18253 `symbolic`: with a step of order two that breaks SU(5) in the first E8, an even number of the five unturned tens is odd under any exact parity, so at least one is even.
- R18254 `symbolic`: with a step of order three the five can all be odd only if the unturned Q, u, e number (1,1,3), (3,0,2) or (1,4,0).
- R18255 `symbolic`: a broken boson swallows a pair of its own sign; without one, the larger force cannot be broken with the parity exact.
- R18256 `numerical`: no order-two place looked at (16 mothers of the (1,2,3)/6 turn and (10,15,52)) has two free odd Q̄ and three free odd d̄ with D = 0.
- R18257 `numerical`: 62 of 3584 order-three places of (13,26,31) have them.
- R18258 `symbolic`: in the 16 places like (94,18,20) the loose charge is half the number of eights of a hidden SU(8), at every level.
- R18259 `numerical`: there every Q Q̄ pair has the charges of some u ū and of some e ē, so no ordinary rule keeps both Q̄ light with ū and ē heavy.
- R18270 `numerical`: there rules of order six with one light Q pair leave zero or three light Higgs pairs, never one.
- R18271 `numerical`: with a pure SU(8) brake, one Q and two d pairs at m join the forces within 0.66 (one loop).

## Siguiente paso exacto

Las tres copias del Higgs tienen los mismos números porque el paso no distingue los puntos fijos del sector del que salen. Tomar la misma madre (13,26,31) y mirar en qué sector viven las tres parejas de Higgs de (94,18,20). Después, añadir un segundo paso de orden tres en el plano que las repite, y contar si quedan tres familias, dos Q̄ impares, SU(8) entera y un solo Higgs. Es una cuenta sobre 16 lugares.
