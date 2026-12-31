- **Eslabón de la ley:** la línea 3a, «solo queda el 4»: qué hecho lo pide y con cuántas premisas. **Decisión en 4D que cambia:** la frase del 4 puede dejar de apoyarse en la parte cara (el 8, que pide «cerrada», sumas y color equilibrado). Basta la mano del quark más un protón grande y ligero.
- **Impuesto:** espacio plano y uniforme; lo pequeño va aparte; toda fuerza que toca a un quark es débil en la cuerda.
- **Deducido:** la mano deja 4, 8, 12, 16… El protón deja 4 o menos. Juntos, 4. *Lo primero es exacto; lo segundo, una estimación con un margen enorme.*
- **Seguir o cerrar:** se cierra aquí. Lo único que merece trabajo es que otro modelo ataque la estimación en D = 8.

# core-lightroad: el camino corto al 4

> **Nota del 31 de diciembre de 2026, integración 92.** Cerrado como **estimación** ([core-weight](core-weight.md), R14986). Falta una hipótesis: por encima de 4, un color débil en la cuerda ni confina lejos ni da peso a los quarks. **CORRECCIONES:** «en los impares no hay mano» → «un quark casi a la velocidad de la luz no tiene mano» (R14963); O1, «dos polarizaciones que se convierten una en otra al girar alrededor del rayo» (R14964); P1, «local, con un solo tiempo»; la cota Rⁿ < 50 va dentro del cruce; el «9 %» son los términos de masa de los quarks (R14928).

> **Nota del 31 de diciembre de 2026, integración 91.** Registrado como R14860 a R14869. Programa repetido, misma salida. **Segundo camino, a medias:** la mano es exacta y el protón, una estimación. Se está atacando (`core-nobind`). No es la frase principal y no sustituye a la prueba de [core-law](core-law.md).

## Una página para el propietario

**Dos hechos que se ven.**

- *La mano.* La fuerza débil siente al quark zurdo y a ningún antiquark zurdo.
- *El protón.* Es enorme al lado de la cuerda y muy ligero, y casi nada de su peso viene de sus quarks. Lo hace el color.

**Los pasos.**

1. **La mano cuenta de cuatro en cuatro.** En los números impares no hay mano. En 2, 6, 10, 14… el antiquark tiene la misma mano que el quark, así que sentiría lo mismo. Quedan **4, 8, 12, 16…**
2. **El protón pone el tope.** En la cuerda el color es débil. Para hacer un protón tiene que crecer al alejarse. Cada dimensión por encima de 4 lo reparte más:

| dimensiones | el color, cada vez que me alejo diez veces | ¿hay protón grande? |
|---:|---|---|
| **4** | **crece un poquito** | **sí** |
| 5 | se divide por 10 | no |
| 6 | se divide por 100 | no |
| 7 | se divide por 1000 | no |
| 8 | se divide por 10 000 | no |

*Sigue tú:* en 9, por 100 000. Del tamaño de la cuerda al del protón hay unos *dieciocho* pasos de diez.

3. **Juntos.** De 4, 8, 12, 16… el protón borra todo lo que pasa de 4. **Queda el 4.**

**La frase.** *La mano del quark pide 4, 8, 12, 16… dimensiones. Un protón grande y ligero, hecho por un color que en la cuerda es débil, pide 4 o menos. Solo queda el 4.*

**Qué se gana.** El 8 era lo más caro de la ley: pedía cuerda cerrada, sumas con un lazo y contar los colores. Aquí cae sin nada de eso, y también con cuerdas abiertas.

**Qué se pierde.** La prueba larga es una *demostración con hipótesis*. En esta, el paso 2 es una *estimación*: nadie ha demostrado que un color débil no haga cuerpos en más de 4.

**¿Y sin la mano?** También sale: la luz se puede polarizar de dos maneras, y eso pide 4 o más. Pero es casi contar direcciones a ojo. Por eso prefiero la mano.

**¿Explica el 4?** **No.** Lo liga a dos hechos medidos aquí. Tampoco usa el 26 ni el 10: de la cuerda solo toma «hay un tamaño mínimo y ahí todo es débil».

**Qué la tumbaría.** Un mundo de 8 dimensiones con color débil en la cuerda y un protón grande. O ver una dimensión nueva del color mucho mayor que la cuerda.

**Confianza.** *Paso 1, conocido y exacto. Paso 2, argumento físico con fuentes abiertas. Un autor, sin revisar.*

---

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R14860 a R14869, solo propuestas. Programa: [core_lightroad.py](../scripts/core_lightroad.py), menos de un segundo, 10 comprobaciones; salida: [core_lightroad.txt](../data/core_lightroad.txt). *El programa hace cuentas; no demuestra el paso 2.* Parte de [core-lowmass](core-lowmass.md), [core-light](core-light.md), [core-weakest](core-weakest.md) y core-law (b1177ff5, rama sin integrar). Casi todo es física conocida puesta en orden: no reclamo novedad.

## 1. El camino corto del encargo, con sus premisas

| | Enunciado | Tipo |
|---|---|---|
| **P1** | La teoría es cuántica y relativista, en un espacio plano, igual en todas sus direcciones grandes | impuesto |
| **P2** | Lo pequeño va aparte. D(r) es el número de direcciones más anchas que r, y no sube al alejarse | impuesto |
| **P3** | En la longitud ℓ de la cuerda son débiles el color y toda fuerza que toque a un quark, *contando todas las especies* | impuesto |
| **P4** | La luz, el color y los quarks se mueven por las mismas direcciones | impuesto; con cuerda cerrada sale solo |
| **O1** | Hay ondas de luz con dos polarizaciones independientes | observado |
| **O2** | El protón mide 10¹⁸ veces la cuerda o más, pesa como *uno partido por su tamaño*, y sus quarks aportan un 9 % | observado, salvo el tamaño de ℓ |

**O1 → D ≥ 4 (exacto).** La luz tiene D − 2 polarizaciones y la gravedad D(D − 3)/2.

| D | luz | gravedad |
|---:|---:|---:|
| 2 | 0 | 0 |
| 3 | 1 | 0 |
| 4 | 2 | 2 |
| 5 | 3 | 5 |

- *Con la gravedad la premisa es:* una onda **sin masa** y **de forma pura** (estira en una dirección y encoge en otra). «Hay ondas de gravedad» no basta: en D = 3 la cuerda lleva una onda escalar, el dilatón. LIGO y Virgo prefieren la forma pura a la escalar por más de 1000 a 1 ([1709.09660](https://arxiv.org/abs/1709.09660)).
- *Uso la luz y no la gravedad* porque también sirve en cuerdas abiertas, donde la gravedad puede salir de la pared donde viven los quarks.
- **Aviso:** si se dice «*exactamente* dos», la luz da D = 4 ella sola. Es leer D, no deducirlo. Solo uso «al menos dos».

**O2 → D ≤ 4 (estimación).** Sea a(r) la fuerza del color a distancia r:

    cambio de a por paso de ln r  =  (4 − D) a  +  b a² / 2π

1. El primer término es exacto (ley de Gauss). El segundo es el lazo de D = 4, y fuera de 4 es una estimación.
2. Un cuerpo de tamaño r cuyo peso no es de sus piezas necesita a(r) de orden 1.
3. Para pasar de débil a orden 1, a tiene que crecer *en algún tramo*. Mientras es débil, solo crece si D(r) ≤ 4.
4. D(r) no sube. Desde ese tramo hacia fuera, D ≤ 4.

**¿Qué D es la que cuenta?** O1 da D ≥ 4 a la longitud de onda de la luz. O2 da D ≤ 4 en algún tramo por debajo de un fermi. Como D no sube, D = 4 *en todo lo que hay entre los dos*. No se puede tener 5 arriba y 4 abajo.

**¿Hasta dónde baja ese 4?** Con n direcciones cerradas en un tamaño R, en longitudes de cuerda, la fuerza que queda es a₄ = a₀ / Rⁿ. La medida, llevada hasta allí sin materia nueva, es 1/50. Si a₀ < 1, entonces **Rⁿ < 50**:

| n | R menor que |
|---:|---:|
| 1 | 50 |
| 2 | 7,1 |
| 3 | 3,7 |
| 4 | 2,7 |
| 6 | 1,9 |

Con supercompañeras se cambia 50 por 25. *Esto sí dice algo que no se ve:* el 4 vale desde pocas decenas de cuerdas. Es la conocida cota de volumen de la cuerda débil ([hep-th/9602070](https://arxiv.org/abs/hep-th/9602070), ec. 1.6), leída desde el color.

## 2. Teorema o estimación

| Pieza | Estado |
|---|---|
| Polarizaciones de la luz y la gravedad | exacto, conocido |
| La mano deja D = 4, 8, 12… | exacto, conocido (R13001, R8380) |
| Reparto r^(4 − D) | exacto a primer orden |
| Solo «escalar³» puede pesar lejos por encima de 4, y solo hasta D = 6 | exacto como recuento de dimensiones alrededor de una teoría débil |
| Tres piezas no se atan si a ≤ (D − 3)²/2: 2 en D = 5, 12,5 en D = 8 | teorema *en un modelo*: fuerza instantánea y cortada (R13462) |
| **El color débil no hace cuerpos grandes en D > 4** | **ESTIMACIÓN.** No conozco demostración. [Hashimoto y otros](https://arxiv.org/abs/hep-ph/0010260) lo dan por esperado: por debajo del punto fijo, «fase de Coulomb»; y avisan de que cerca de 4 está controlado y lejos no. Citan que en la red, sin cerrar direcciones, el cambio de fase es brusco (de primer orden) |
| Umbral para que crezca, 2π(D − 4)/b | estimación: 0,9 en D = 5 y 3,6 en D = 8 con b = 7; 0,57 y 2,3 con b = 11 |

**El margen.** A un fermi, el color de D = 5 valdría 10⁻²⁰. El de D = 8, 10⁻⁷⁴. *Una corrección de orden uno no arregla eso.* Lo que falta no es precisión, sino una prueba.

**Un segundo argumento, para cuerpos clásicos.** Un nudo de campo de tamaño R pesa 1/(R·a(R)) = R^(D − 5)/a₀. En D = 5 pesa 1/a₀ sea cual sea su tamaño; en D = 6 ya pesa *más* cuanto mayor. *Por encima de 4, ningún nudo es más ligero que la cuerda.* Esto quita instantones y lazos de cuerda magnética.

## 3. Ataque

| Escape | ¿Respeta «débil en la cuerda»? | Qué pasa |
|---|---|---|
| **D = 5, puntos fuertes** ([Seiberg](https://arxiv.org/abs/hep-th/9608111)) | **no:** el punto es g = ∞ | al bajar g vuelve la teoría corriente; el instantón pesa 1/a₀ o más |
| **D = 6, cuerdas sin tensión** ([Seiberg y Witten](https://arxiv.org/abs/hep-th/9603003)) | **no:** la fuerza diverge en ese punto | el artículo dice que la teoría corriente de D = 6 se cree libre a gran distancia |
| **D = 5, muchos escalares** ([Fei, Giombi y Klebanov](https://arxiv.org/abs/1404.1094)) | **sí** | *el escape bueno.* «Escalar³» crece al alejarse; con muchas especies llega a una teoría viva (más de 1038 cerca de D = 6; en D = 5 esperan bastantes menos). Pero esa fuerza *no toca a los quarks*: escalar × quark × quark se apaga. No hace un protón de quarks |
| **D = 6, pocos escalares** | sí | «escalar³» es marginal. El potencial no tiene fondo cerca de cero (*argumento físico*). Tampoco toca a quarks |
| **D = 8, color en su punto fijo** (Hashimoto y otros) | **no:** pide fuerza de orden 1 y quedarse pegado al punto fijo | allí los quarks sí pueden ganar masa pequeña. Los autores dicen que hay que ajustar el corte. *Enseña que «débil» trabaja de verdad:* no basta «sin ajustar» |
| **Muchas especies ligeras** | sí, si P3 las cuenta | la materia tapa el color; no lo hace crecer. En D > 4 empeora |
| **Direcciones medianas** ([Dienes, Dudas y Gherghetta](https://arxiv.org/abs/hep-ph/9803466)) | sí | el color cae deprisa hasta R y luego hay 4. *No es un contraejemplo:* cumple D(1 fermi) = 4. La red dice lo mismo: con la quinta dirección cerrada, el cuerpo pesa e^(−número × R) ([Chandrasekharan y Wiese](https://arxiv.org/abs/hep-lat/9609042), ec. 5.7) |
| **Fuerza oculta que se hace fuerte** | sí en D = 4; en D > 4 se apaga igual | si ya es fuerte en la cuerda, P3 la excluye. Podría dar cuerpos ligeros protegidos por una simetría, pero del *tamaño de la cuerda*: por eso O2 pide tamaño |
| **Espacio curvado** ([Randall y Schwartz](https://arxiv.org/abs/hep-th/0108114)) | sí | en AdS₅ el color cambia despacio, como en 4. **Escape real:** solo lo quita P1, «plano» |
| **Gravedad de muchísimas piezas** | sí | no hace un cuerpo de tres quarks |
| **D = 3 y 2 con cuerpos ligeros** (R13527, R13528, R13548) | sí | siguen siendo buenos ejemplos en contra de «ligero, luego 4». Los quita O1, o la mano, *sin contar quarks* |

**Tres mejoras sobre los informes anteriores.**

- O2 pide **tamaño** además de peso. En el protón, tamaño × masa = 4,0 en unidades naturales.
- «Seis quarks», que pedía R13526, ya no hace falta.
- El recuento de dimensiones vale para *cualquier* fuerza sobre un quark, no solo el color.

**Por qué el 8 es más fácil que el 5.** Todos los escapes con fuerzas vivas están en D = 5 y 6. Por encima de 6 no se conoce ninguna teoría conforme con interacción ([Córdova, Dumitrescu e Intriligator](https://arxiv.org/abs/1602.01217), nota 4). Y la mano no necesita que el protón quite 5, 6 y 7: solo 8, 12, 16…

## 4. Mano y protón juntos (R14865)

| Hecho | Deja | Estado |
|---|---|---|
| Mano | 4, 8, 12, 16, 20, 24 | exacto |
| Protón | 2, 3 y 4 | estimación |
| Los dos | **4** | estimación solo en 8, 12, 16… |

- *No usa* los topes 26 y 10, ni O1, ni el equilibrio de color.
- Quita la cuerda **abierta** de D = 8 de core-attack, la que cumplía todos los hechos de la lista. Con color débil no tendría protón. (core-closed, R14840 a R14847, sin integrar, la echa por otra vía: tiene taquiones.)
- core-weakest ya tenía los dos hechos como caminos aparte. *Lo nuevo es cruzarlos:* cada uno tapa el hueco del otro.
- Los dos hechos se miran a la misma distancia, entre 10⁻¹⁸ y 10⁻¹⁵ metros.

## 5. Premisas por camino

A = core-law. B = luz y protón. C = mano y protón.

| Premisa | A | B | C |
|---|:---:|:---:|:---:|
| Cerrada | sí, en el 8 | no | no |
| Débil en la cuerda | sí | sí | sí |
| … también con el color y todas las especies contadas | no se dice | **sí, añadida** | **sí, añadida** |
| Plano y uniforme | sí | sí | sí |
| Misma fuerza siempre | sí | no se usa | no se usa |
| Lo pequeño va aparte | sí | sí | sí |
| Contacto, el camino no importa | sí | no | no |
| Un trozo de superficie puede girar | sí | no | no |
| Reglas locales de peso ≤ 2, una energía, cierre lineal | sí | no | no |
| Sumas de cargas con un lazo | sí, en el 8 | no | no |
| Luz y quarks en las mismas direcciones | sale de «cerrada» | **sí, añadida** | no |
| Hecho: espín 1/2 | sí | sí | sí |
| Hecho: mano | sí | no | sí |
| Hecho: colores equilibrados | sí, en el 8 | no | no |
| Hecho: luz con dos polarizaciones | no | sí | no |
| Hecho: protón grande y ligero | no | **sí** | **sí** |
| Paso sin demostrar | ninguno conocido | D ≥ 5 | D = 8, 12… |
| Da también 26 y 10 | **sí** | no | no |

**¿Cuerdas abiertas?** B y C valen para el color que vive en una pared. Dan las dimensiones *de la pared*. La gravedad puede tener más: para igualarlas hace falta «cerrada» o medirlo. Además, allí la cuerda puede ser mucho mayor y el 10¹⁸ baja. El argumento aguanta mientras la cuerda sea mucho menor que un fermi.

## 6. Veredicto

| Camino | Puesto |
|---|---|
| **C, mano y protón** | **frase principal del 4 para personas,** y para la línea 3a cuando no se quiera pagar el 8 |
| **A, core-law** | se queda como la **demostración**: para cuerdas cerradas echa el 8 sin estimar nada. Y es la única que da 26 y 10 |
| **B, luz y protón** | segundo camino, independiente de la mano. Una nota: su mitad baja es casi leer D |

**En contra de C, dicho claro.**

1. Cambia una prueba por una estimación.
2. *Casi no usa la cuerda.* Vale para cualquier teoría débil con un tamaño mínimo. Es robusta, pero no es una ley de cuerdas: **no une el 4 con 26 y 10**.
3. En las distancias ya medidas, D = 4 se ve directamente. C solo añade lo que hay más abajo, hasta la cuerda.

**Impuesto:** P1, P2, P3. **Observado:** la mano y el protón. **Deducido:** D = 4 entre esos hechos y unas decenas de cuerdas. **Ninguno de los tres caminos explica el 4.**

## 7. Qué lo refutaría

- *En papel:* un cuerpo ligero y mucho mayor que la cuerda, hecho de quarks, en D = 8, plano y con todo débil en la cuerda. En D = 5 o 6 tumbaría B, no C.
- *En la red:* color en D = 5, sin cerrar ninguna dirección, que confine con fuerza tan pequeña como se quiera.
- *Con aceleradores:* gluones pesados en escalera, o el color cambiando deprisa y no poco a poco, con R mucho mayor que 50 cuerdas. Tumbaría P2 o P3. *No verlos no confirma nada.*
- *La mano:* un antiquark zurdo que sienta la fuerza débil, sin pareja espejo.

## 8. Límites

- El paso D ≥ 5 no está demostrado. El lazo usado fuera de 4 es el de 4.
- «Débil» no significa lo mismo en cada D (R13547): cambia por factores de orden 1 a 10. Solo importa cerca del umbral.
- El recuento de dimensiones supone que cerca de la cuerda la teoría es casi libre. Es P3, no un resultado.
- La cota Rⁿ < 50 usa el valor medido sin materia nueva.
- La inestabilidad de «escalar³» en D = 6 y los cuerpos ligeros de una fuerza oculta fuerte son argumentos, no cálculos.
- **Fuentes:** abiertas en texto completo y leídas solo en las partes citadas: Seiberg; Seiberg y Witten; Fei, Giombi y Klebanov; Dienes, Dudas y Gherghetta; Chandrasekharan y Wiese; LIGO y Virgo; Córdova, Dumitrescu e Intriligator; Randall y Schwartz; Witten; Hashimoto, Tanabashi y Yamawaki. El 9 % de los quarks viene de core-lowmass.
- No he construido ninguna cuerda. *Ejecutado:* `core_lightroad.py` (10 de 10) y `ruff` sobre él. Ni pytest ni Lean.

## 9. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R14860 | Short road: two polarisations of light (or a massless shear wave of gravity) give D >= 4, a large light proton made by a colour weak at the string gives D <= 4; no closed string, own spin, linear closure, loop sums or colour balance | heuristic; the upper half is an estimate |
| R14861 | Around a weakly coupled theory no coupling that touches a quark or a gauge field has non-negative dimension above D = 4; only a cubic scalar coupling does, up to D = 6 | symbolic, power counting |
| R14862 | The number of wide directions does not grow with distance, so D >= 4 at the wavelength of light and D <= 4 somewhere below one fermi fix D = 4 in between | symbolic; product space imposed |
| R14863 | With n directions closed at R string lengths, a weak colour at the string and the measured one give R^n < 50 (25 with superpartners) | heuristic; measured value run up without new matter |
| R14864 | Known interacting theories in D = 5 and 6 with gauge forces sit at infinite coupling; the one reached from weak coupling is a scalar theory in D = 5 that does not touch quarks; no interacting conformal theory is known above D = 6 | literature, 'known' as of the sources |
| R14865 | VERDICT: the hand leaves D = 4, 8, 12, ... exactly and the large light proton leaves D <= 4, so together 4, with the estimate needed only at D = 8 and above, for closed or open strings | heuristic; the first half symbolic |
| R14866 | A classical lump of gauge field of size R weighs R^(D-5)/a0 in string units, never below 1/a0 for D >= 5 | symbolic scaling |
| R14867 | 'Weak at the string' cannot be relaxed to 'not tuned': ladder estimates in D = 8 allow small quark masses at the strong fixed point | literature (hep-ph/0010260) |
| R14868 | Flat space is needed by the short road: in AdS5 the bulk gauge coupling changes logarithmically | literature (hep-th/0108114) |
| R14869 | Neither road explains the 4: the short ones use no 26 or 10 and hold for any weakly coupled theory with a shortest length | heuristic |

R14870 a R14879 quedan libres.

**Dependencias:** R14860 de R13461, R13521 y R14861. R14865 de R14860, R13001 y R8380. R14864 de R14861.

**Enmiendas propuestas.** R13549: «our six quarks» sobra si se añade la mano o la luz (R14860, R14865); añadir el tamaño del protón. R13526: igual. R13644 («two independent selectors»): añadir que cruzados bastan sin el tope 10. R14780, línea 3a: citar R14865 al lado, *sin* quitar la prueba del 8.

**Mapa.** Ley, línea 3a: *vivo*; frase C, *candidato* a principal, pendiente de otro lector. Ninguna cuerda cambia de estado.

## 10. Siguiente paso

Una sola pregunta, para otro modelo: *¿hay en D = 8, plano y con todo débil en la cuerda, algún cuerpo de quarks mucho mayor que la cuerda?* Si nadie lo encuentra, C pasa a ser la frase del 4 en los textos para personas.
