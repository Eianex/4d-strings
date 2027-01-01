# build-vac24: ¿acaba la cuerda N24 en nuestro contenido?

*Entrega en curso. La parte A está escrita y subida antes de buscar direcciones.*

Línea opus-5.5-high (Opus 5.6), 1 de enero de 2027. IDs R18666 a R18669 y R18690 a R18699, solo propuestas. Un autor, sin lector; nivel árbol salvo donde se dice.

N24 es la cuerda 24 de la lista de build-freeweak (red N(E6⁴) menos una SU(3), giro (1, 7, 4)/12). No es la 24 de las 115.

## A. A mano, antes de buscar

La lista de campos y los productos de tres salen de `build_vac24.py fields 24` (`numerical`). Lo demás se deduce de ella.

**A1. Lo que hay de más.** Fermiones con sus antipartículas:

| | campos | parejas de más | casadas con un solo campo neutro |
|---|---:|---:|---:|
| Q | 5 − 2 | 2 | 2 |
| u | 3 − 0 | 0 | |
| d | 11 − 8 | 8 | 4 |
| L | 8 − 5 | 5 | 0 |
| e | 3 − 0 | 0 | |

Hay 84 campos neutros. No hace falta romper ninguna fuerza nuestra: los neutros solo sienten dos SU(2) ocultas y las U(1).

**A2. Los gemelos del Higgs.** Es la ley de build-weakthree, aplicada aquí. Los escalares dobletes y los quarks tipo d tienen la misma lista de sitios y cargas ocultas:

| escalar | fermión | cuántos |
|---|---|---:|
| H_u | ~d | 8 y 8 |
| H_d | d | 11 y 11 |

**A3. Por qué no se separan. El corazón.**

1. El operador que cambia un gemelo por otro es G = E_X · S: cambia color por fuerza débil y, a la vez, bosón por fermión. Conmuta con la operación de la cuerda.
2. Un campo neutro no siente X: p · X = 0. Entonces E_X lo anula.
3. Por tanto G también anula el valor del campo encendido. *Encender neutros no rompe G*, sean cuantos sean y a cualquier orden en ellos.
4. La matriz de masas de (H_u, H_d) y la de (~d, d) son entonces *la misma matriz* M, de 8 × 11, a nivel árbol.

Si su rango es r:

| quedan ligeros | número |
|---|---:|
| H_u | 8 − r |
| ~d, es decir, parejas d de más | 8 − r |
| H_d | 11 − r = 3 + (8 − r) |
| d | 11 − r |

- **Un H_u ligero arrastra una pareja d ligera.** r = 7.
- **Siempre quedan al menos tres H_d ligeros.** Son los gemelos de nuestros tres quarks d. No depende de la dirección: es una resta, 11 − 8 = 3.
- Con r = 8 los quarks d son solo los tres nuestros, pero no queda H_u, y el top se queda sin masa a nivel árbol.

*Conclusión a mano: N24 no puede acabar en exactamente nuestro contenido a nivel árbol.* En la 73 había una pérdida extra, porque romper la SU(3) débil gastaba un doblete. Aquí no se rompe nada, y no hay ni esa ayuda. `symbolic`, suponiendo lo deducido en build-twinlaw para G.

**A4. Salidas posibles.**

| salida | ¿en N24? |
|---|---|
| encender un campo que sienta X | tendría color o fuerza débil: no |
| encender escalares de los cajones impares, que no tienen gemelo | G ya no los anula; los neutros para nosotros sienten otras fuerzas ocultas. Abierta |
| correcciones de un lazo | sí: no hay supersimetría, y G no es simetría del lazo |
| F distinto de cero | rompe la igualdad, pero el vacío deja de ser estable a árbol |

**A5. ¿Cuántas L deben quedar?** Aquí los Higgs son escalares y las L de más son fermiones: *no comparten cuenta*. Ninguna pareja L hace falta. Las cinco deben casarse. Su gemelo es el escalar d con color: si una pareja L queda ligera, también un triplete escalar de más.

**A6. Los gemelos de nuestras familias.** Los tres Q, u, d, L, e ligeros traen escalares sin masa a árbol: 3 con las cargas de Q, 3 de u, 3 de d, 3 de e, y los 3 H_d. *Con color hay 3 + 3 + 3.* Su signo lo decide el lazo. Es el peligro principal.

**A7. El top, dicho ya.** El único producto es Q(plano 3) · u(plano 1) · H_u(plano 2). El gemelo de ese H_u es el ~d del plano 2, y a primer orden *ningún* campo neutro lo casa. Entonces el Higgs del top se queda ligero solo, sin elegirlo, mientras no lo case un producto más alto. Su pareja d también.

**A8. Apuestas.**

- Las cinco parejas L se casan con productos de cuatro o cinco campos: ~L(cajón 6) y L(cajón 4) tienen las mismas etiquetas ocultas (2, 2), y falta compensar solo U(1).
- El charm saldrá con dos o más campos de más.
- Strange y bottom al mismo orden: sí, porque los tres H_d ligeros son gemelos de los tres d y todos acoplan.

**Qué lo desmentiría:** una dirección con rangos distintos para las dos matrices; un H_d menos que 3.
