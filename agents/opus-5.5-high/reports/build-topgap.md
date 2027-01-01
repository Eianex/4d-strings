**Qué se ha construido:** el criterio que dice qué cuerda puede separar el top del bottom y del tau, y la primera escalera de masas por cargas en la que el top queda solo sin elegir ninguna regla: la cuerda **12:0**, y las SU(5) volteadas.
**Qué cambia:** la base siguiente no debe tener fuerza de la derecha, y sus tres familias deben nacer en la misma mitad de la cuerda. **10:19 no cumple ninguna de las dos:** en ella top, bottom y tau salen del mismo tamaño.
**Qué es nuevo y qué es comprobación:** nuevo, el criterio, las 26 cuerdas con candado y sin fuerza de la derecha, las escaleras de 12:0, 13:0 y las volteadas, y el tamaño del bottom y del tau por lazos. Comprobación: top y neutrino en el mismo choque. *12:0 cae a nivel clásico, como las demás. No hay D21.*

# build-topgap: qué fuerza unida separa el top del bottom y del tau

Línea opus-5.5-high (Opus 5.6), 1 de enero de 2027. IDs R18382 a R18389 y R18430 a R18434, solo propuestas. Un autor, sin lector. *La sección A se escribió y se subió antes de contar (e052721e, con el nombre build-ladder, que ya existía) y no se ha tocado; sus correcciones están en el apartado 1.*

## Para el propietario

**Paso 1. El problema.** A alta energía el top pesa 70 veces más que el bottom y 50 más que el tau. En las cuerdas que usábamos, las tres masas salen iguales. ¿Es culpa de la cuerda o de la fuerza unida?

**Paso 2. De quién es la culpa.** De la fuerza unida. En SU(4) × SU(2) × SU(2) hay una fuerza de la derecha que cambia u por d. Mientras viva, el Higgs no distingue entre los dos. *Ninguna carga lo arregla.*

**Paso 3. Sin esa fuerza.** Cada masa sale de un choque distinto:

- el top, de un choque directo con el Higgs ligero, H_u;
- el bottom y el tau, solo por la parte pequeña de otro Higgs, H_d, que el ligero lleva mezclada.

Cada campo encendido que hace falta multiplica la masa por x, un número menor que 1.

**Paso 4. Dónde lo encontramos.** De las 444 cuerdas guardadas, 26 tienen el candado y no tienen fuerza de la derecha. Las habíamos apartado justo por eso. En una de ellas, 12:0, los campos encendidos dejan solo nuestras tres fuerzas y la oculta. Su escalera es:

| | 1.ª | 2.ª | 3.ª |
|---|---|---|---|
| up | 1 | x³ | x³ |
| down | x³ | x⁵ | x⁵ |
| leptón | x³ | x³ | x⁴ |

**Paso 5. ¿Salen los números?** El bottom pide x = 0,24 y el tau x = 0,27. *Casi el mismo número, y es el tamaño normal de los campos en nuestras cuerdas.* Las otras seis masas salen entre 3 y 3000 veces demasiado grandes. La tercera familia, sí; las otras dos, no.

**Paso 6. ¿Podrían salir el bottom y el tau de un lazo?** Cada partícula que corre aporta como mucho 0,0023. Hacen falta 6 para el bottom y 9 para el tau. En nuestras cuerdas las sumas equivalen a unas 16, y la mitad central va de 7 a 30. **Está al alcance.** No hace falta pedir milagros a los lazos.

**Paso 7. La cuerda 10:19.** Es la que no cae a nivel clásico. Tiene dos cosas en contra para las masas:

1. tiene fuerza de la derecha: top, bottom y tau salen con el mismo número de campos en los cinco Higgs que he podido seguir;
2. sus familias nacen dos en una mitad de la cuerda y una en la otra. Las dos mitades no se mezclan: **una familia queda sin mezclar con las otras.** El ángulo de Cabibbo, o el que une la segunda con la tercera, sale cero.

Lo segundo tiene una salida: encender un escalar neutro de la división. 10:19 los tiene.

**Paso 8. El choque entre las dos condiciones.**

| | no cae | separa el top |
|---|---|---|
| 10:19 y 9:18 | sí | no |
| 12:0 y 13:0 | **no** | **sí** |
| S2, volteada | **cae**, por direcciones planas | sí |
| 12:1 | sí | su top queda solo, pero no pesa nada más |

*Ninguna hace las dos cosas.*

**Paso 9. Recomendación.**

1. *Grupo:* sin fuerza de la derecha. La directa, o SU(5) volteada.
2. *Cuerda:* 12:0, para las masas. Es la mejor escalera que tenemos.
3. *Punto más débil:* su energía clásica cae con campos pequeños. **Vale como patrón para la siguiente, no como mundo.**

---

## 1. Correcciones a la sección A, abiertas

- **A4, "bottom ÷ top = tau ÷ top = θ".** Supone que un mismo H_d choca a primer orden con el bottom y el tau de la familia del top. *No pasa nunca:* 0 de 56. Bottom y tau tienen escalones distintos. La relación bottom = tau no sobrevive como predicción. `numerical`
- **A3, "H_d no pesa en el árbol más que H_u".** Sigue valiendo para un H_u sin masa. Con todos los campos encendidos, H_u tiene masa de árbol con algún H_d, de un solo campo casi siempre (en las volteadas). Es el μ de A3, y un lazo tiene que anularlo. `numerical`
- **A2, SU(3)³.** No aparece en la lista. Aparece SU(6) × SU(2), que no estaba en mi tabla: color, leptón y derecha van juntos en SU(6), así que se porta como SU(4) × SU(2) × SU(2). `numerical` la cuenta, `symbolic` la lectura
- **A6, el éxito que pedí** (un H_d que dé bottom y tau a la misma familia, con la mezcla prohibida a una mano) no se da en ninguna volteada.
- **Un error de camino.** La primera cuenta decía que H_u* chocaba a primer orden con downs y leptones. Contaba como leptones a los compañeros del Higgs. Con las familias bien identificadas no hay ninguno.

## 2. Qué fuerza visible tienen nuestras cuerdas (`numerical`; orden `groups`)

Las 444 cuerdas con tres familias, sin taquión ni gravitino:

| color × débil | ¿raíz que cambia u por d? | con candado | sin candado |
|---|---|---:|---:|
| SU(4) × SU(2) × SU(2) | sí | 68 | 242 |
| SU(6) × SU(2) | sí, dentro de SU(6) | 70 | 12 |
| SU(4) × SU(2), con un SU(4) que no junta quark y leptón | **no** | 24 | 0 |
| SU(3) × SU(2) | **no** | 2 | 10 |
| SU(3) × SU(3) | **no** | 0 | 16 |

- 392 de 444 tienen fuerza de la derecha. **26 tienen candado y no la tienen.** build-sister las apartó porque pedía fuerza de la derecha. Visto lo de arriba, ese filtro iba al revés.
- Las 13 volteadas son aparte, de otra búsqueda.

**Las 26, en corto** (orden `direct`, 12 contenidos):

| cuerda | familias por mitad de la cuerda | H_u con top | D = 0 deja | parejas que caen |
|---|---|---:|---|---:|
| **12:0** | todas en una | 6 | **solo nuestras fuerzas y SU(8)** | 24 |
| **13:0** | todas en una | 6 | **solo nuestras fuerzas y SU(8)** | 40 |
| 10:4 | repartidas | 4 | solo nuestras fuerzas y SU(8) | 116 |
| 13:4, 13:10, 13:11 | repartidas | 1, 2, 2 | una o dos U(1) de más | 160, 96, 80 |
| **12:1, 13:3** | d y L: 12 en una, −9 en la otra | 6, 6 | fuerzas de más | **0**, 30 |
| 16:13 | d y L: −3 y 6 | 6 | fuerzas de más | 62 |
| 13:1, 13:2, 13:12 | | 0 | | 72, 68, 96 |

- En todas, cada H_u da un solo top y su conjugado nada a primer orden.
- «Parejas que caen» usa la regla y el código de build-choose, sin cambios. 12:0 cae desde Σφ² = 0,056 M_s² y 13:0 desde 0,066. En 9:0 eran 0,14.
- **12:1 no cae** en lo que esa prueba mira: ninguna pareja, y ninguna dirección plana por debajo de −0,0005. Pero sus campos neutros no tienen *ningún* producto de tres, y con ellos no pesan ni las parejas de quarks ni nada salvo el top. Sus doce d de una mitad no pueden casarse con los nueve de la otra sin un escalar de la división.

*Un aviso.* Todas tienen ochos ocultos con fuerza débil y sin espejo. Si no pesan, SU(8) rompería la fuerza débil demasiado arriba. La cura es el producto (2;8)(2;8) con un escalar 28 (orden `weak8`). No existe a primer orden. Con más campos neutros, sí:

| cuerda | campos de más, además del 28 |
|---|---|
| 12:0 | 3 |
| 13:0 | 1 fuera de la diagonal, 3 en ella |
| 10:19 y 9:18 | 1 en algunas entradas, 3 en otras |
| 8:20 | 3 o 4 |
| 15:1 | **no tiene 28 neutro** |
| 13:1, 13:2, 13:10, 13:11, 13:12, 16:13 | ninguno hasta cuatro, o sin 28 |

*Esto responde a la pregunta 3 de build-nofall sobre 10:19: el producto existe, con un campo más.* Falta que el 28 se encienda. Con 28 = 0,3 y x = 0,25, los ochos de 12:0 pesan unos 3 · 10¹⁵ GeV. `heuristic` el tamaño, `numerical` los órdenes.

## 3. Las cuatro que no caen: 10:19, 9:18, 8:20 y 15:1 (`numerical`; orden `matrices`)

*Método, el mismo para todas.* Un programa entero elige el conjunto más grande de campos neutros con D = 0 y sin ningún campo cuya F tenga un solo término (productos de tres). Los que rompen la fuerza de la derecha entran como los demás, o sea, se rompe a la escala de la cuerda, que es lo que build-nofall supone para sus fuerzas. Luego cuento cuántos campos hace falta multiplicar en cada entrada de las matrices, con todas las parejas pesadas dentro. De ahí sale el orden de cada masa ligera. **Los cambios de sitio de d y L entran solos**, porque los (6,1,1) y los (1,2,2) están en la matriz. Mezclar H_u con otro Higgs cuesta los campos que cuadran las cargas, de cualquier mano. *Nada se ajusta ni se sortea.*

| cuerda | familias por mitad | H_u | up | down | leptón |
|---|---|---|---|---|---|
| **10:19** | 2 y 1 | 543, 551 | 1, 2, 2 | 1, 3, 3 | 1, 3, 3 |
| | | 89, 90 | 1, 4, 4 | 1, 1, 1 | 1, 1, 1 |
| | | 310 | 2, 3, 3 | 0, 2, 2 | 0, 2, 2 |
| **9:18** | 2 y 1 | 542 | 1, 2, 2 | 1, 3, 3 | 1, 2, 2 |
| | | 272 | 1, 1, 1 | 1, 3, 3 | 1, 2, 2 |
| | | 89 | 1, 3, 3 | 1, 1, 1 | 0, 0, 1 |
| | | 265 | 1, 3, 3 | 1, 2, 2 | 1, 1, 1 |
| | | 305 | 2, 2, 2 | 0, 2, 2 | 0, 1, 1 |
| 8:20 | 4 y −1 | 256 | 2, 2, sin masa | 2, 2, sin masa | 2, 2, sin masa |
| | | otros dos | sin masa | sin masa | 0 o 1, dos de ellos |
| 15:1 | 4 y −1 | 11, 491 | 0, 0, 3 | sin masa | sin masa |
| | | 65 | sin masa | sin masa | 2, 2, sin masa |

**¿Se puede separar el top? En ninguna de las cuatro, con un Higgs ligero y por cargas.** En 10:19 y 9:18, bottom y tau salen del mismo orden que el top, o por encima, en los diez casos. En 8:20, lo mismo. En 15:1 hay dos H_u que dejan dos up arriba y el bottom y el tau a cero hasta cuatro campos: están separados de más, y con dos tops. *«Sin masa» quiere decir ninguna con cuatro campos o menos.* Dos motivos:

1. El bottom choca con el mismo (1,2,2) que el top. Separarlos cuesta campos, y el top ya gasta uno.
2. Con familias en las dos mitades, H_u* hace de H_d en la otra mitad *a nivel árbol*. Es el caso contrario de las volteadas: la regla de la mano ya no protege al bottom.

El cambio de sitio de d y L está permitido y no basta.

**Lo que más pesa contra 10:19 no son las masas: es la mezcla.** Un fermión de cada mitad no hacen masa a ningún orden mientras los escalares de la división estén apagados (`symbolic`, es la paridad de build-nofall). Con reparto 2 y 1, una familia no se mezcla con las otras dos. Los datos piden 0,22 y 0,04. *Salida:* encender un escalar neutro de la división. 10:19 tiene 58 campos complejos así. Pero entonces deja de valer la prueba de que no cae, que los supone apagados.

En 10:19 hay otros seis H_u con top que vienen de la división y juntan un fermión de cada mitad. No los he seguido. *Son la otra salida,* y mezclan familias por construcción.

*No mirado:* la fuerza de la derecha rota a energía baja. Entonces vale R18381: top = bottom = tau salvo cambio de sitio.

## 4. La mejor escalera: 12:0, con 13:0 detrás (`numerical`)

Con D = F = 0 quedan solo SU(3) × SU(2) × U(1) y SU(8). Los seis H_u de cada cuerda dan lo mismo.

| | up | down | leptón |
|---|---|---|---|
| **12:0** | 0, 3, 3 | 3, 5, 5 | 3, 3, 4 |
| 13:0 | 0, 2, 3 | 2, 5, 5 | 2, 2, 4 |

Sin coeficientes y con un solo x, elegido con el tau y el bottom:

| sobre el top | dato | 12:0, x = 0,25 | 13:0, x = 0,13 |
|---|---:|---:|---:|
| bottom | 0,014 | **0,016** | **0,017** |
| tau | 0,020 | **0,016** | **0,017** |
| charm | 0,0035 | 0,016 | 0,017 |
| muon | 0,0012 | 0,016 | 0,017 |
| strange | 0,0003 | 0,001 | 0,00004 |
| down | 0,000014 | 0,001 | 0,00004 |
| up | 0,000006 | 0,016 | 0,002 |
| electrón | 0,000006 | 0,004 | 0,0003 |

`heuristic`: un campo es un x y los coeficientes valen 1. *Elegido: x. Reproducido: bottom y tau con el mismo x.* Están encendidos todos los campos posibles, que es el peor caso: apagar campos solo sube los órdenes. No lo he hecho, porque sería volver a ajustar.

- **Fuerzas de 12:0 y 13:0:** k_Y = 5/3. Con parejas de masa libre, fallo 0,0 y 1 ÷ α = 32 sin usar los ochos; trabajan 1,4 parejas Q y 1,6 d. *Es «cabe», no «sale»:* con todos los campos encendidos esas parejas pesan demasiado. `numerical`, un lazo, código de build-nofall
- **Estabilidad:** caen, ver la tabla de arriba.

## 5. Las trece volteadas: los primeros choques (`numerical`; órdenes `sectors`, `steps`)

- Las tres familias nacen **enteras en el sector 0** en las trece. Por eso sus masas de árbol son las de la cuerda madre, con una sola mano.
- H_u con un top de primer orden: 56 en total. Cada uno da exactamente un top, y el neutrino de ese top en el mismo choque, 56 de 56.
- H_u* da bottom o tau a primer orden: **0 de 56.** Es automático, por la regla de la mano. `symbolic`, comprobado

Para la familia del top, ¿qué choca a primer orden con *otro* Higgs, H_d?

| | H_u |
|---|---:|
| un mismo H_d da bottom y tau | 0 |
| uno da el bottom y otro el tau | 7 |
| solo bottom | 25 |
| solo tau | 20 |
| ninguno | 4 (todos en S2) |

## 6. Las escaleras de las volteadas, con D = F = 0 (`numerical`; orden `matrices`)

Mismo método que en el apartado 3, pidiendo además un 10 y un 10b encendidos, que rompen SU(5).

En S6 no hay conjunto: no tiene 10b. En las otras doce queda solo SU(3) × SU(2) × U(1) y SU(8). Orden de cada familia, de la más pesada a la más ligera:

| cuerda | H_u | up | down | leptón |
|---|---|---|---|---|
| S0 | 15, 16, 40, 41 | 0, 1, 2 | 2, 3, 3 | 3, 4, 4 |
| S1 | 661, 669 | 0, 2, 2 | 3, 3, 3 | 2, 3, 4 |
| **S2** | 15, 16, 39, 40 | 0, 2, 2 | 2, 3, 3 | 2, 2, 3 |
| S3 | 749 | 0, 2, 2 | 1, 1, 2 | 2, 2, 3 |
| S4 | 7, 8, 39, 40 | 0, 1, 2 | 2, 2, 3 | 1, 1, 2 |
| **S5** | 436 | 0, 4, 4 | 2, 2, 2 | 2, 3, 4 |
| S7 | 409 | 0, 4, 4 | 2, 2, 5 | 1, 2, 4 |
| S8 | 628 | 0, 2, 3 | 3, 4, 5 | 1, 2, 2 |
| S9 | 10, 31 | 0, 1, 1 | 3, 3, 6 | 1, 2, 3 |
| S10 | 414, 415 | 0, 1, 1 | 1, 1, 2 | 1, 2, 2 |
| S11 | 651 | 1, 2, 2 | 1, 2, 2 | 1, 1, 3 |
| S12 | 475, 476 | 1, 1, 1 | 1, 2, 3 | 1, 2, 3 |

Una fila por cuerda; las demás están en los datos.

- **¿Suerte o automático?** 51 H_u en doce cuerdas. En 37 el top queda en orden 0. En las 37, bottom y tau bajan al menos un escalón: eso es automático. Los dos bajan dos o más en 14 de 37: eso es suerte, algo más de una de cada tres.
- En los otros 14 el top se mezcla con un 10 o un 5b pesado y pierde su ventaja.
- El bottom baja 1, 2 o 3 escalones en 7, 22 y 8 casos. El tau, en 22, 11 y 4.

**Con un solo x = 0,13**, elegido con el tau, sin coeficientes:

| sobre el top | dato | S5, H_u 436 | S2, H_u 15 |
|---|---:|---:|---:|
| bottom | 0,014 | 0,017 | 0,017 |
| tau | 0,020 | 0,017 | 0,017 |
| charm | 0,0035 | 0,0003 | 0,017 |
| muon | 0,0012 | 0,002 | 0,017 |
| strange | 0,0003 | 0,017 | 0,002 |
| up | 0,000006 | 0,0003 | 0,017 |
| down | 0,000014 | 0,017 | 0,002 |
| electrón | 0,000006 | 0,0003 | 0,002 |

`heuristic`: un campo es un x, y los coeficientes valen 1. *La tercera familia sale; la segunda a medias; la primera, no.* Como están encendidos todos los campos posibles, es el peor caso: apagar campos solo sube los órdenes. No lo he hecho, porque sería volver a ajustar.

**De dónde sale x, por otro lado.** El Higgs ligero pide que μ², de árbol, anule el lazo a. Con μ de un solo campo y a = 0,0021 · N, N de 7 a 30: x = 0,12 a 0,25. `heuristic`. El bottom pide 0,12 y el tau 0,14.

## 7. La cuenta honesta de los lazos (`numerical` los lazos, `heuristic` su uso)

Pregunta: sin H_d, ¿llegan varios lazos de estados a 0,014 y 0,020?

1. *Cuánto hace falta:* 6 estados para el bottom, 9 para el tau, a 0,0023 cada uno.
2. *Cuánto corre de verdad.* Las 184 masas exactas de un lazo de 9:0 y 10:0, divididas por la de un estado, 1 ÷ 48π², dan la suma con signo. Mediana 16 y 17. La mitad central, de 7 a 30.
3. *El factor incómodo.* Esa unidad lleva g². Con g² = 0,5, un estado aporta al bottom sobre el top 0,0008, no 0,0023. Entonces 16 estados dan 0,012, y de 7 a 30, de 0,005 a 0,022.

| | dato | lazo directo, 16 estados | intervalo |
|---|---:|---:|---:|
| bottom ÷ top | 0,014 | 0,012 | 0,005 a 0,022 |
| tau ÷ top | 0,020 | 0,012, o menos | 0,005 a 0,022 |

**Sí, está al alcance con los estados que hay.** Dos reservas. Uso las sumas de las masas de escalares como sustituto de las del choque Q · d · H_u*, que no he calculado. Y las fuerzas de color empujan al bottom por encima del tau, al revés que los datos.

Además, el lazo directo necesita que las cargas cuadren. En las trece volteadas H_u* no cuadra a primer orden, así que lleva también algún x. *Por eso creo que manda la mezcla con H_d, y el lazo directo corrige.*

## 8. Los neutrinos (`numerical` los órdenes)

La misma regla de choques, con todos los fermiones neutros. En unidades de (masa del top)² ÷ M_s = 9 · 10⁻⁶ eV:

| | órdenes | el más pesado, con x = 0,13 | dato |
|---|---|---:|---:|
| S2, H_u 15 | −2, 0, 2 | 0,0005 eV | 0,05 eV |
| S5, H_u 436 | 0, 0, 2 | 0,00001 eV | 0,05 eV |

*Demasiado ligeros, por 100 o más.* El neutrino derecho pesa x² M_s, unos 10¹⁶ GeV, y hacen falta 10¹⁴. Es el primer renglón de A5. Para caer en el segundo, 10 · 10 · 10b · 10b tiene que estar prohibido en el árbol.

*Qué relación sobrevive:* top = neutrino de Dirac, y solo esa. El bottom queda libre del tau. La relación no se puede medir sin conocer la masa del derecho.

## 9. Límites

- Órdenes por cargas y por la regla de la mano; no he calculado coeficientes ni ceros accidentales. Masas hasta cuatro campos.
- El coste de mezclar Higgs cuenta cargas, no la integral.
- F = 0 solo con productos de tres, y solo prohíbe las F de un término. No he resuelto los tamaños.
- *«Separa» quiere decir por orden.* En 10:19 dos coeficientes distintos podrían separar algo; no un factor 50.
- R18373, el Higgs mitad y mitad en SU(4) × SU(2)², sigue siendo `heuristic`, y el criterio se apoya en él.
- La prueba de caída es la de build-choose, con sus límites: cuarto orden y neutros.
- En S0, con los 76 campos de build-onesix, dos pares de diez siguen sin masa y los órdenes de las ligeras no son fiables. Están en los datos.
- S1 y S2 rompen la carga eléctrica según build-choose, que las da por cerradas.
- No he mirado los ángulos de mezcla dentro de una misma mitad, ni los neutrinos de 12:0.

## 10. Registro propuesto

- **R18382** (`symbolic`, apoyado en R18373): con un solo Higgs ligero, una fuerza visible que gira u en d y vive hasta baja energía da bottom = top a esa energía. SU(5) volteada y la directa escapan.
- **R18383** (`numerical`): de 444 cuerdas, 392 tienen esa fuerza; 26 tienen candado y no la tienen; 12:0, 13:0 y 10:4 quedan en SU(3) × SU(2) × U(1) × SU(8) con D = 0.
- **R18384** (`numerical`): en las trece volteadas las tres familias nacen en el sector 0, y los 56 H_u con top dan un top, su neutrino y, como H_u*, nada.
- **R18385** (`numerical`): ningún H_d da a primer orden el bottom y el tau de la familia del top en las volteadas: 0 de 56.
- **R18386** (`numerical`): con el conjunto mayor de D = F = 0, en 37 de 51 casos de las volteadas el top queda en orden 0 y bottom y tau bajan uno o más; en 14, los dos bajan dos o más.
- **R18387** (`numerical` los órdenes): en 12:0 las masas salen en órdenes (0,3,3), (3,5,5) y (3,3,4); en 13:0, (0,2,3), (2,5,5) y (2,2,4), para los seis H_u de cada una.
- **R18388** (`heuristic`, con masas `numerical`): un lazo directo con las sumas de estados de 9:0 y 10:0 da bottom ÷ top de 0,005 a 0,022.
- **R18389** (`numerical` los órdenes): en S2 y S5 el neutrino más pesado sale con 0,0005 eV o menos.
- **R18430** (`numerical`): en 10:19 y 9:18 las familias se reparten 2 y 1 entre las dos mitades, y con cada uno de los diez H_u corrientes bottom y tau salen de orden igual o menor que el top.
- **R18431** (`symbolic`): familias repartidas entre las dos mitades dejan al menos una familia sin mezclar mientras ningún escalar de la división esté encendido.
- **R18432** (`numerical`): 12:0 y 13:0 caen a cuarto orden, desde Σφ² = 0,056 y 0,066 M_s²; en 12:1 no cae ninguna pareja.
- **R18433** (`numerical`): el producto (2;8)(2;8) · 28 no existe a primer orden en 10:19, 9:18, 12:0 ni 13:0, y existe con uno a tres neutros más; 15:1 no tiene 28 neutro.
- **R18434** (`heuristic`): en 12:0 el bottom pide x = 0,24 y el tau 0,27.

**Líneas para el mapa.** 12:0 · patrón para las masas · top solo, bottom y tau a x³; cae a nivel clásico. 10:19 · avisada · no separa el top y una familia no se mezcla. SU(5) volteada · viva como grupo. SU(4) × SU(2) × SU(2) con un Higgs · cerrada para masas salvo cambio de sitio a baja energía.

## 11. Siguiente paso exacto

1. **Para build-base, antes de seguir:** en 10:19, ver si alguno de los seis H_u de la división puede ser el Higgs ligero, o si un escalar neutro de la división se enciende solo. Sin una de las dos cosas, 10:19 no da nuestros ángulos.
2. **Para buscar base:** repetir el filtro de build-nofall con tres condiciones baratas puestas desde el principio. Ninguna raíz cambia u por d; las tres familias, en la misma mitad; ninguna pareja cae. *En las cuerdas guardadas no hay ninguna con las tres.* La clase de orden tres, con sus familias todas en la división, cumple la segunda siempre: ahí es donde miraría.

Programa: [build_topgap.py](../scripts/build_topgap.py). Datos: [build_topgap.txt](../data/build_topgap.txt).

---

## A. A mano, antes de contar

Notación: un *choque de primer orden* es fermión · fermión · Higgs. Su tamaño es g, sin factor pequeño. H_u da masa al top y al neutrino; H_d, al bottom y al tau. H_d* tiene las mismas cargas que H_u. *Mano*: en el árbol, un producto usa campos o conjugados, pero no mezcla.

### A1. Qué choque da cada masa

| fuerza visible | top | neutrino (Dirac) | bottom | tau |
|---|---|---|---|---|
| SU(4) × SU(2) × SU(2) | F · Fᶜ · Φ | el mismo | el mismo | el mismo |
| SU(3)³ | Q · Qᶜ · L₀ | L · L · L₀ | el del top | el del neutrino |
| SU(3) × SU(2) × SU(2) × U(1) | Q · Qᶜ · Φ | L · Lᶜ · Φ | el del top | el del neutrino |
| SU(5) × U(1) normal | 10 · 10 · 5 | 5b · 1 · 5 | 10 · 5b · 5b′ | el del bottom |
| SU(5) × U(1) volteada | 10 · 5b · 5b′ | el del top | 10 · 10 · 5 | 5b · 1 · 5 |
| SU(3) × SU(2) × U(1)s | Q u H_u | L ν H_u | Q d H_d | L e H_d |

`symbolic`: es contar qué lleva cada multiplete.

### A2. La tabla: qué es igual por fuerza

| fuerza | igual por fuerza | libre | ¿H_u y H_d en la misma caja? |
|---|---|---|---|
| SU(4) × SU(2) × SU(2) | top, bottom, tau, neutrino | nada | **sí** |
| SU(3)³ | top y bottom; tau y neutrino | quark frente a leptón | **sí** |
| SU(3) × SU(2)² × U(1) | top y bottom; tau y neutrino | quark frente a leptón | **sí** |
| SU(5) normal | bottom y tau | el top | no |
| SU(5) volteada | top y neutrino | bottom, tau | no |
| directa | nada | todo | no |

En las tres primeras hay una operación de la fuerza de la derecha que cambia u por d. Lleva H_u a H_d*. Mientras sea exacta, el Higgs ligero sale mitad y mitad (R18373) y el bottom pesa como el top. *No hay carga que lo arregle, porque las cargas conmutan con esa operación.* En las tres últimas, H_u y H_d son dos campos con cargas distintas y nada los iguala.

**Criterio, una línea: la fuerza visible no debe tener una SU(2) de la derecha que llegue viva muy por debajo de la escala de la cuerda.** `symbolic`, apoyado en R18373 (`heuristic`) para el Higgs ligero.

*Dos salidas dentro de las tres primeras.* (1) Romper la derecha a la escala de la cuerda: entonces es la fila "directa", pero las fuerzas de 9:0 y 10:0 piden 10¹² a 10¹⁴ GeV. (2) Cambiar d, y L, por primos pesados. En SU(3)³ cada familia trae su propio primo, así que ahí es natural; en SU(4) hacen falta a la vez un (6,1,1) y un (1,2,2) por familia.

*SU(5) normal:* no la cuento como base. Para romperla hace falta un 24, y a nivel uno no lo hay sin masa (`literature`, conocido; sin cita abierta aquí). Además da bottom = tau, y a 5 · 10¹⁷ GeV son 0,014 y 0,020.

*Qué puede dejar un solo paso de orden dos.* De SO(10): SU(4) × SU(2)² o SU(5) × U(1), esta última con las dos lecturas. SU(3)³ sale de E6 con orden tres, no dos. La directa pide que el giro haya cortado antes. `symbolic`

### A3. Un solo Higgs ligero

Digamos que es H_u. Con cualquier fuerza:

- el bottom a primer orden necesita H_d. Con H_u* está prohibido en el árbol, porque mezcla manos;
- así que "un top de primer orden y ningún bottom" **es automático si el Higgs ligero es H_u puro**. No hace falta suerte.

¿Puede ser H_d pesado? Sin supercompañeras no hay obstáculo de anomalías: un escalar no cuenta. Pero en el árbol hay una ley. Las masas de los escalares son las de la madre, |M|², con M la matriz H_u × H_d. Una fila sin masa trae una columna sin masa, salvo que haya más de unos que de otros. Y el exceso va al revés: las tres familias escalares de sobra traen tres L, que son del tipo H_d. Por tanto **H_d no pesa en el árbol más que H_u: la diferencia la hace el lazo.** `symbolic`, con D = F = 0

Eso basta. El Higgs ligero ya exige que el lazo anule una masa. Con

    masa²(H_u) = μ² − a = 0,   masa²(H_d) = μ² + b,   mezcla H_u H_d = δ

queda H_d pesado, con masa² = a + b, del tamaño de un lazo: 0,1 a 0,3 M_s. Y el Higgs ligero es

    H = H_u + θ H_d*,   θ = δ ÷ (a + b)

*La anulación de μ² − a es un ajuste, el de siempre. No lo explico.*

### A4. De dónde salen entonces el bottom y el tau: dos caminos

Datos a alta energía, sobre el top: bottom 0,014, tau 0,020.

**Camino 1: un lazo directo, Q · d · H_u*.** Cada estado que corre aporta 0,0023 como mucho. Hacen falta sumas de

    bottom: 0,014 ÷ 0,0023 = 6      tau: 0,020 ÷ 0,0023 = 9

¿Cuántos corren? Solo las fuerzas de SU(5) ya dan la mitad de la suma de los números de Casimir de las tres patas:

    bottom, 10 · 10 · 5:  (18/5 + 18/5 + 12/5) ÷ 2 = 4,8
    tau, 5b · 1 · 5:      (12/5 + 0 + 12/5) ÷ 2    = 2,4

Las U(1) y las fuerzas ocultas suman algo más, y luego vienen los choques. *Seis a nueve está al alcance, sin forzar.* Pero el color empuja al bottom por encima del tau, 2 a 1, y los datos dicen 0,7 a 1. **El tamaño sale; el orden, no.** `heuristic`: faltan los signos, y 0,0023 por estado puede ser tres veces menos.

**Camino 2: la mezcla θ.** H_d sí choca a primer orden con el bottom y el tau. Los choques de primer orden valen todos lo mismo, g. Entonces

    bottom ÷ top = tau ÷ top = θ

θ es un lazo dividido por otro lazo: *no lleva el 0,0023*. Lo que lo hace pequeño es que la mezcla H_u · H_d necesita campos de las dos manos que cuadren las cargas. Con dos campos de tamaño x, θ ≈ x² · N₁ ÷ N₂. Para 0,014 a 0,020 con N₁ ≈ N₂: **x = 0,12 a 0,14.** Con N₁ ÷ N₂ = 1/5, x = 0,3.

*Lectura.* El camino 2 da bottom = tau con un solo número, θ. Los datos, 0,7. Es el mejor de los dos, y da *una* relación: se equivoca en un 40 %, y el camino 1 corrige justo en unidades de 0,0023, pero hacia el lado malo si domina el color. `heuristic`

**Respuesta honesta a la pregunta: sí, está al alcance. El riesgo no es que bottom y tau salgan pequeños de más, sino grandes de más,** porque θ sin campos pequeños sería de orden 1.

La idea no es nueva. Dobrescu y Fox la usan con supercompañeras: H_d sin valor en el árbol y bottom y tau por lazos con H_u* (arXiv:1001.3147); y sin ellas, todas las masas salvo la del top por lazos (arXiv:0805.0822). `literature`. Lo nuestro es ver qué fuerza visible la permite en la cuerda.

### A5. El neutrino

En la volteada, el choque del top da también la masa de Dirac del neutrino: las tres son las de top, charm y up. El neutrino derecho vive en el 10, con los quarks. Su masa propia M sale de 10 · 10 · 10b · 10b, con los campos 10b que rompen SU(5), de tamaño v:

    M = v² · M_s        si el árbol lo permite: 10¹⁶ a 6 · 10¹⁶ GeV
    M = 0,0023 v² M_s   si solo el lazo:        3 · 10¹³ a 1,5 · 10¹⁴ GeV

con v = 0,14 a 0,3. Lo que piden los datos, con el top a 80 GeV a alta energía: 80² ÷ 0,05 eV = 1,3 · 10¹⁴ GeV. **Cae en el segundo renglón.** El segundo neutrino pide 0,28² ÷ 0,009 eV = 9 · 10⁹ GeV. `heuristic`

### A6. Qué voy a contar, fijado ahora

1. En las 444: qué fuerza visible deja cada una, y cuántas tienen SU(2) de la derecha.
2. En las 13 volteadas: por cada H_u con top de primer orden, qué H_d chocan a primer orden *con esa misma familia*, y si H_u · H_d está permitido en el árbol (μ), solo con las dos manos (θ pequeño) o nunca.
3. *Éxito:* una cuerda con un H_u que da un top, un H_d que da bottom y tau a la misma familia, y la mezcla prohibida a una sola mano. Cuento cuántas de cada cien lo hacen, para saber si es suerte.
4. La mejor: las tres matrices por cargas, con los campos que D = F = 0 deja.
