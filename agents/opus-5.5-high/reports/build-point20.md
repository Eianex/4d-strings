# build-point20: un punto de D20 con fuerzas y familias a la vez

*En curso. La sección A se escribe y se sube antes de aplicar ningún filtro.*

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R18310 a R18329, solo propuestas. Un autor, sin lector.

## A. A mano: las condiciones como cargas

Notación. q es la carga de orden tres (0, 1 o 2) que dejan los campos encendidos; ellos llevan q = 0. F = (4,2,1) lleva Q y L. Fᶜ = (4̄,1,2) lleva u, d, e y ν. H = (1,2,2) es el Higgs. S6 = (6,1,1) lleva una pareja de quarks tipo d. Los que rompen SU(4) son del tipo (4,1,2), y cada uno cuesta v.

### A1. La regla común de las masas

- *Árbol:* solo campos, nunca conjugados, con todos los productos hasta seis escalares. Excepción: el compañero de una fuerza separada toma un conjugado, una vez.
- *Un lazo:* cualquier producto, con conjugados, multiplicado por 0,0023.
- Los escalares cuentan en las fuerzas con su masa de un lazo.
- **La carga q manda sobre los dos.** Un conjugado de un campo encendido también lleva q = 0. Lo que q prohíbe no lo da ningún lazo.

### A2. (a) Nueve masas sin pagar v

u y d están en el mismo Fᶜ; Q y L, en el mismo F. Con H y su conjugado:

    up:              q(F) + q(Fᶜ) + q(H) = 0
    down y leptones: q(F) + q(Fᶜ) − q(H) = 0

Restando, 2 q(H) = 0. Con orden tres eso obliga a **q(H) = 0**. Luego la condición exacta es:

1. el Higgs ligero no lleva carga;
2. las tres F ligeras y las tres Fᶜ ligeras tienen cargas opuestas dos a dos;
3. los tres d ligeros son de Fᶜ y no de S6.

*No hace falta que las tres F tengan la misma carga.* Si la tienen, las matrices son llenas. Si son 0, 1 y 2, cada familia va por su lado y no hay mezcla. Es el mismo argumento para todo grupo de orden impar. `symbolic`

**Con q(H) distinta de 0 no hay arreglo con un Higgs.** Los up o los down pagan v. Es lo que mata a P42. Mezclar H con el conjugado de otro H′ no ayuda: la mezcla lleva la misma carga que falta.

### A3. La regla de suma

La suma de cargas pesada con lo que cada fermión siente de una fuerza (la anomalía) tiene que ser la misma para todas las fuerzas, módulo 3. Lo exige el único campo que puede cancelarla en una cuerda así. Las parejas que se dan masa entre sí suman cero. Quedan las que no la encuentran:

    SU(4):   Σ q(F) + Σ q(Fᶜ) + Σ q(S6)
    SU(2)_L: 2 Σ q(F) + Σ q(H)
    SU(2)_R: 2 Σ q(Fᶜ) + Σ q(H)

más los campos raros, si los hay. Con (a), Σ q(Fᶜ) = − Σ q(F). Igualando las dos últimas, 4 Σ q(F) = 0: **la suma de las tres cargas de familia es 0 módulo 3**. Eso permite (0,0,0), (1,1,1), (2,2,2) y (0,1,2), y prohíbe (0,0,1). Y queda

    Σ q(S6) = Σ q(H sin pareja) = A módulo 3

Los S6 sin pareja llevan todos la misma carga, 1 o 2 (con 1 y 2 a la vez se casarían, y con 0 se casan solos). Llamo n6 a su número:

- si A = 0, **n6 es 0, 3, 6…**
- si A no es 0, n6 es 1, 2, 4, 5…: *no puede ser cero*.

`symbolic`, con la hipótesis de que la anomalía es universal. Se comprobará en las tres cuerdas. *Si se cumple, los tres quarks nuevos que salían en F20, F40 y D9 no son casualidad: son un tres módulo 3.*

### A4. Las demás

- **(b) Un top a primer orden.** Pide q(H) = 0 y además el choque Q · u · H de campos. No choca con (a).
- **(c) D = 0 y las fuerzas.** No es una carga: es una condición de geometría. Los que rompen van en pareja con cargas opuestas de SU(4), y deben llevar q = 0 si no queremos romper la regla. *Si llevan q distinta de 0, la regla queda solo por debajo de v.*
- **(d) Quarks nuevos.** Un S6 sin pareja lleva q distinta de 0. Su masa pide romper q: hacen falta los que rompen, y dos de ellos, por SU(4). Queda M · v² a nivel árbol, o 0,0023 · M · v² a un lazo. Con 2000 GeV de suelo:

      árbol:  M_R ≥ 3 · 10¹⁰ GeV
      lazo:   M_R ≥ 7 · 10¹¹ GeV, sin contar potencias de x

- **(e) Fuerzas.** Los S6 ligeros frenan SU(4) y no tocan SU(2)_L ni SU(2)_R. Su número lo fija en parte A. *Aquí está el choque posible:* (a) quiere pocos S6 cerca de d; las fuerzas pueden querer más.
- **(f) Protón.** Los vectores de SU(4) solo rompen bariones si el d ligero es de S6. **(a) implica (f)** para ese camino.

### A5. Qué choca

1. (a) con dos clases de Higgs: P42 queda excluido por la carga, no por mala suerte.
2. (a) con n6 distinto de 0: S6 · Fᶜ · v da masa a los d de Fᶜ y deja ligero el de S6. Con n6 = 3 y cargas favorables, *la parte 3 de (a) cae*. Hay que tener n6 = 0, o que la carga prohíba ese choque.
3. (e) decide si n6 = 0 basta. Es un número, no una carga.

### A6. Azar

Si las cargas fueran al azar, q(H) = 0 en una clase de Higgs es fácil (hay 14). Que tres F y tres Fᶜ casen por parejas pasa en 93 de 729 casos (13 %), con seis cargas independientes. La cuenta entera se hará con cargas al azar y los mismos números de campos.
