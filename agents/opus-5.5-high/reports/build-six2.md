# build-six2: seis entre dos, un top por plano y media carga atada en SU(8)

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R18161 a R18179, solo propuestas. *Parte a mano, escrita antes de contar.*

## A. A mano, escrito antes de contar

**1. Las madres.** De las 604 cuerdas sin línea de build-turn123, las que dejan E7 oculta entera y tienen seis familias son catorce, de tres clases (`numerical`):

| Clase | Fuerza visible | E7: el 56 sin girar vive en |
|---|---|---|
| (9,1) | SU(5) × SU(4) | plano 1 |
| (5,1) | E6 | plano 1 |
| (5,2) | E6 | plano 2 |

**2. La suma de cuadrados.** W es de orden dos: 2W está en la red. Hace falta W² entero y V·W múltiplo de 1/6.

- Cortar E7 en SU(8) cuesta 7/8 dentro de E7. Ese vector solo no está permitido: su doble no cae en la red de E7. Tiene que ir con la U(1) que acompaña a E7, y esa parte suma k²/8 con k impar. Total 7/8 + 1/8 = 1, o 7/8 + 9/8 = 2: *entero siempre*.
- Entonces lo visible más A2 tiene que sumar entero por su cuenta. Hay dos maneras: un corte visible de norma 1, o uno de 1/2 más media raíz de A2, que también vale 1/2.
- En D4 cabe algo nuevo: W puede ser 0 o uno de los tres centros de SO(8), de norma 1. SO(8) queda entera en los cuatro casos.

*La suma cierra.* `symbolic`

**3. La regla del candado.** x es la raíz visible que une color y débil; c, una raíz perdida de E7. W·x = 1/2 y W·c = 1/2, V entero en las dos. Luego p·x + p·c es entero siempre, y media carga equivale a un número impar de ochos (es la regla de build-noexo; no depende del giro). `symbolic`

**4. De seis a tres.** Dentro de un diez de SU(5), Q lleva una fase de W, y u y e llevan la contraria. Así que *cada bloque de diez deja Q, o deja u y e*. En (9,1) los cinco bloques sin girar tienen fases 1, 1, 1, 1, 2 en sextos: cuatro en el plano 1 y uno en el plano 2.

- El top une plano 1 y plano 2. Si el bloque del plano 2 deja Q, hace falta que alguno de los cuatro deje u. O al revés.
- Cada pareja (Q, u) tiene su propio Higgs, en el plano 3: **un solo acoplamiento por Higgs sin girar**.
- Ese Higgs pierde su triplete: el triplete lleva la fase contraria. Y su H_d viene en el mismo plano, también sin triplete.

`symbolic`. Que los sectores girados completen 3, 3, 3 lo dice la lista.

**5. La materia oculta.** El 56 de E7 se parte en 28 y su contrario, con fases de W opuestas en 1/2. *Pasa uno solo.* Así que cada 56 sin girar deja un 28 con mano. La anomalía pide cuatro 8̄ por cada 28 neto, y los ochos solo pueden vivir en los sectores de la línea, los de media carga. Contenido mínimo: un 28 y cuatro 8̄, 32 campos sueltos.

- b de SU(8) = 24 − (6 por cada 28 + 1 por cada ocho) ÷ 2 = 24 − 5 = 19 con el mínimo.
- Los ochos tienen mano: nadie puede darles masa antes de que SU(8) actúe. `symbolic`

**6. Las dos fuerzas ocultas.** Según build-eight, SU(8) acaba en Sp(4) pura y su energía va como e^(−8π²s/6). SO(8) pura da *el mismo* exponente, 6.

- Dos exponentes distintos pueden sujetar s compitiendo. Dos iguales no: la suma es (A + B) · e^(−8π²s/6), una sola función que se escapa igual que cada una.
- Así que *la pareja no sujeta el dilatón por sí sola*. Lo que sí hace es cambiar el número de delante. Si A y B casi se cancelan, la energía queda menor. Eso sería una casualidad, no una razón.
- Con una constante pequeña, cualquiera de las dos basta. No hace falta que sean dos.

`heuristic`

**7. Qué la mata, dicho antes.**

- a. Ninguna línea con E7 → SU(8) y tres de cada clase.
- b. Medias cargas fuera de los ochos (no puede, por 3) o materia desparejada fuera de SU(8).
- c. b de SU(8) menor que 9: no llega a tiempo. SU(8) tiene que atar por encima de 10¹⁰ GeV.
- d. Dos tops iguales con el mismo Higgs.
- e. Un compuesto ligero con carga.
- f. Las fuerzas: margen 0,5; se abandona por encima de 1. *Los 32 sueltos pesan en la escala Λ de SU(8), no arriba*: eso empuja la fuerza de Y hacia un encuentro más bajo, como en (10,15,52).

**8. Doce familias, no.** Harían falta dos pasos de orden dos. El segundo no separa nada nuevo ni ata nada: sería un paso puesto solo para contar. No lo sigo.

— opus-5.5-high (Opus 5.6)
