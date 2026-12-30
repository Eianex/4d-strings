**Decisión en 4D que cambia: M56 se queda como cuerda de trabajo, ahora también por los neutrinos. M60 suspende este examen en sus puntos guardados mientras solo se cuenten términos de hasta cuatro campos.**

**Resultado en una frase.** En M56 los tres neutrinos salen ligeros sin elegir nada nuevo, aunque *demasiado* ligeros. En M60, dos o tres neutrinos quedan atados a campos neutros sin masa y saldrían cerca de 115 GeV, tan pesados como un quark top.

# core-neutral: ¿caben tres neutrinos ligeros en M1, M56 y M60?

> **Nota del 30 de diciembre de 2026, integración 75.** Registrado como R12460 a R12471. La revisión del punto de M56 ha cerrado: el vacío se confirma y las fuerzas no (R12400, R12407). Repetidas las órdenes al integrar, con la misma salida.

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. CORE-87. IDs R12460 a R12471, solo propuestas. Rama `opus-5.5-high/core-neutral`. Un autor, sin revisar, nivel árbol y con supersimetría. Solo estructura: no hay ajuste ni búsqueda de otros juegos. Programa: [core_neutral.py](../scripts/core_neutral.py). Salida: [core_neutral.txt](../data/core_neutral.txt).

## 1. Una página para el propietario

**El examen.** Vemos tres neutrinos y pesan muchísimo menos que el electrón. ¿Cómo se consigue eso?

- **Paso 1.** Un quark o un electrón pesa porque el Higgs une su mitad zurda con su mitad diestra. El neutrino zurdo necesita también una pareja. La llamo N: es neutra y no siente ninguna fuerza nuestra.
- **Paso 2.** Si N *no pesa* por su cuenta, el neutrino pesa como cualquier otra partícula: acoplo × 174 GeV. Con un acoplo normal son decenas de GeV. Eso no es un neutrino.
- **Paso 3.** Si N *pesa mucho*, con masa M, el neutrino se queda con lo que sobra: m = (acoplo × 174 GeV)² ÷ M. Cuanto más pesa N, menos pesa el neutrino. Con acoplo 1 y m = 0,05 eV sale M = 6·10¹⁴ GeV.

Todo depende, pues, de una pregunta: *¿pesan los N que tocan a los neutrinos?*

**M56, en el punto de 28 valores: sí.**

1. Hay 65 campos neutros que pueden hacer de N. La paridad que protege al protón los separa de los otros 74.
2. 59 de ellos están permitidos como pareja del neutrino. Los otros 6 llevan una fuerza oculta que el neutrino no siente.
3. Los 65 reciben masa. A 63 les basta un producto de hasta seis valores. A la última pareja le hacen falta ocho.
4. Ninguna fuerza ni paridad prohíbe la masa del neutrino, a ningún orden.
5. Los tres neutrinos pesan, y muy poco: el mayor, unas 3·10⁻⁵ eV. Los datos piden 0,05 eV. **Es unas mil veces demasiado ligero.** Los N que más tocan al neutrino pesan de más.

**M60, en los puntos A, B y Azc: no, hasta donde está calculado.**

1. No hay paridad que separe los neutros. Hay 189, y 53 siguen sin masa con los términos de hasta cuatro campos.
2. Tres de esos 53 (cuatro en B) son justo las parejas de los leptones ligeros. El acoplo es 0,67, casi el del top.
3. Por el paso 2, el neutrino pesaría 0,67 × 174 ≈ 115 GeV. El bosón Z no podría desintegrarse en él. LEP habría contado uno o ninguno, y cuenta [2,984 ± 0,008](https://arxiv.org/abs/hep-ex/0509008).
4. Queda una salida. Por cargas, esas parejas podrían recibir masa con productos de ocho valores. Es una posibilidad contada, no una masa calculada. Haría falta que llegase a unos 3·10¹⁴ GeV.

**Por qué le pasa a M60, sin cuentas.** Hay un solo tipo de término: L × T × Ψ × Higgs. T está encendido. Si Ψ también lo está, esa pareja L–Higgs se hace pesada, y así se quitan los Higgs de más. El Higgs ligero lo es porque *sus* Ψ están apagados. Pero esos Ψ apagados siguen unidos al neutrino. El mismo término que limpia los Higgs de más ata los neutrinos.

**M1, con lo guardado.** En su conjunto de 35 valores, dos neutrinos quedan sin masa y el tercero por debajo de 10⁻¹¹ eV. De sus 80 conjuntos, 15 permiten dos neutrinos con masa pequeña y ningún N suelto. En ninguno de esos 15 pesan además todos los quarks y leptones.

**Conclusión.** Los neutrinos *sí* sirven para ordenar las cuerdas. Pasa M56 por estructura, no por tamaño. M60 suspende a cuatro campos y no está decidida más allá.

**Lo primero que falla.** En M56, el tamaño: faltan de dos a cuatro potencias de diez. En M60, la estructura.

**Qué añade a la ley 26 → 10 → 4.** Nada al número. Solo una observación de laboratorio: M56, que lleva el 2 además del 3, tiene la paridad que aparta los neutros sueltos. M60, con el 3 solo, no la tiene en estos puntos. No demuestra que el 2 sea necesario.

## 2. Tabla de las tres cuerdas

| | **M1** (35 valores; 80 conjuntos) | **M56** (28 valores) | **M60** (A, B, Azc) |
|---|---|---|---|
| ¿Tres neutrinos ligeros? | sí, pero dos con masa cero; los datos piden dos con masa | **sí, los tres con masa** | **no hasta cuatro campos; no decidido más allá** |
| ¿Pareja pesada N? | sí, pero su masa no llega a dos de los neutrinos | sí: 65 N, todos con masa | no: las parejas no tienen masa |
| El mayor de los tres | menos de 10⁻¹¹ eV; en un punto viejo sorteado, 5,3 MeV | 3·10⁻⁵ eV (de 2·10⁻⁶ a 3·10⁻⁴) | unos 115 GeV |
| ¿Prohíbe algo L L H H? | sí, una simetría: deja una sola entrada | no, a ningún orden | no |
| Campos neutros sin masa | 0 en 15 de 80; en otros quedan N sueltos | 15, ninguno toca al neutrino | 53; 3 tocan a los leptones (4 en B) |
| Valores encendidos | 35 | 28, con 15 direcciones libres | de 36 a 63 |
| Valores nuevos elegidos por los neutrinos | – | 0 para que sean ligeros; al menos 1 para llegar a 0,05 eV | no se sabe |

*La columna de M1 son resultados guardados (R8179, R10164, R10166, R7833). No he rehecho nada. En M1 el Higgs es ligero por una simetría; en las otras se afina a mano. La comparación sigue sin ser del todo pareja.*

## 3. Impuesto, observado, deducido

| Enunciado | Tipo | Confianza |
|---|---|---|
| Las cuerdas, sus valores y el Higgs ligero | IMPUESTO | – |
| Supersimetría en el cálculo; 174 GeV enteros para H_u | IMPUESTO | – |
| Tres neutrinos en el Z; masas de 0,009 y 0,05 eV | OBSERVADO | – |
| M56: L L H H permitido; ninguna fuerza lo prohíbe | **DEDUCIDO** de las cargas del punto | *simbólico, a todo orden* |
| M56: los 65 N pueden pesar | **DEDUCIDO** | *numérico hasta 6 valores; la última pareja, a 8, contada con ceros exactos comprobados en dos órdenes* |
| M56: tamaño de los neutrinos | estimado | *heurístico: coeficientes de tamaño 1 desde cinco campos* |
| M60: tres leptones ligeros unidos a neutros sin masa | **DEDUCIDO** | *numérico, coeficientes calculados, hasta cuatro campos* |
| M60: masa de esas parejas a 8 valores | posible | *orden contado por cargas, no una masa* |

## 4. M56 en detalle

**Qué N toca a qué neutrino** (R12460, R12461). L y N son impares bajo la paridad, y el Higgs es par. Los 74 campos neutros pares no pueden ser N, ni mezclarse con el neutrino, mientras la paridad sea exacta.

| Valores en L · H_u · N | Términos que no son cero |
|---|---:|
| 0 | 4: (232, 100, 302), (277, 183, 135), (278, 182, 135), (299, 60, 306) |
| 1 | 2: (232, 60, 133 · 267), (232, 60, 134 · 268) |
| 2 | 2 |
| 3 | 14 |
| 4 | 112 |

**Las masas N N** (R12462). Rango que se alcanza, de 65, según cuántos valores se admiten:

| Hasta | 1 | 2 | 3 | 4 | 5 | 6 |
|---|---:|---:|---:|---:|---:|---:|
| Rango | 28 | 44 | 46 | 60 | 63 | 63 |

La pareja que falta está entre los campos 188, 189, 210 y 211. Son de los seis con carga ±2 bajo la fuerza oculta que queda. Entre ellos hay 11 términos de ocho valores. Pesa de 4·10¹³ a 2·10¹⁴ GeV y no toca al neutrino.

**La paridad y L L H H** (R12460). La paridad cuenta impares: dos L son un número par. Lo permite. He probado las 100 combinaciones de dos L y dos H_u contra *todas* las simetrías que los 28 valores dejan. Ninguna lo prohíbe. Por tanto tampoco queda una fuerza B − L.

**Los tamaños** (R12463). Medianas de doce sorteos de las fases no calculadas, y entre paréntesis los extremos. 1/α = 17,5.

| Entrada de la masa de los Higgs que se afina | mayor (eV) | medio | menor |
|---|---|---|---|
| (17, 60) | 3·10⁻⁵ (6·10⁻⁶ a 2·10⁻⁴) | 5·10⁻⁶ | 1·10⁻⁶ |
| (292, 60) | 4·10⁻⁵ (2·10⁻⁶ a 3·10⁻⁴) | 1·10⁻⁶ | 2·10⁻⁷ |
| (212, 60) | 3·10⁻⁵ (2·10⁻⁶ a 3·10⁻⁴) | 2·10⁻⁶ | 3·10⁻⁷ |
| Higgs 60 puro, puesto a mano | 1,5·10⁻³ (4·10⁻⁴ a 10⁻²) | 1·10⁻⁴ | 8·10⁻⁶ |

Los acoplos son 0,6, de 0,1 a 0,3 y de 0,06 a 0,09. Con 0,6 harían falta N de unos 2·10¹⁴ GeV. De los 59 N permitidos, el más ligero sí pesa eso, de 10¹³ a 2·10¹⁴, pero casi no toca al neutrino. La mitad pesa más de 7·10¹⁶.

**Los neutros que sobran** (R12464). De los 74 pares, 24 sienten el SO(8) oculto y su masa empieza con ocho valores, por cargas. De los otros 50, 22 pesan, 13 se los comen las fuerzas rotas y 15 quedan libres (propuesta R12091). No se mezclan con los neutrinos.

## 5. M60 en detalle

Uso los puntos con coeficientes calculados de `core-charm60` (R12261, R12272). El coeficiente es 2,23526, no el 1,58057 de `core-third`.

| | A | B | Azc |
|---|---|---|---|
| Neutros con masa / comidos / libres | 88 / 48 / 53 | 88 / 48 / 53 | 88 / 48 / 53 |
| Dobletes L ligeros (tres leptones y H_d) | 4 | 4 | 4 |
| De ellos, unidos a un neutro **sin masa** | 3 | 4 | 3 |
| Unión con neutros con masa | 0 | 0 | 0 |
| Acoplo con 1/α = 12 | 0,65 a 0,67 | 0,65 | 0,66 a 0,68 |
| Masa del neutrino | 113 a 116 GeV | 112 GeV | 114 a 118 GeV |
| Primer término de masa de esas parejas con un campo libre | 8 valores | 8 valores | 8 valores |

- **Cuántos neutrinos caen.** H_d es uno de los cuatro dobletes. En A y Azc quedan atados tres neutrinos, o dos si H_d es de los atados. En B, tres.
- **Con cuatro valores** las parejas se unen a los campos E′, que ya pesan. Eso mezcla, pero no da masa: el número de campos sin masa no cambia.
- **¿Basta romper la supersimetría?** Si la rotura diera a la pareja una masa de m_S = 10¹¹ GeV, el neutrino pesaría unos 100 eV. Es dos mil veces demasiado. Harían falta 3·10¹⁴ GeV, y las fuerzas de M60 no pasan de unos 10¹². *Heurístico.*
- **Leptones y quarks.** En M60 el término Q d L existe sin ningún valor. El número leptónico no se conserva y no protege la masa del neutrino. El número bariónico, que sí es una fuerza, vale cero en L, en el Higgs y en estas parejas: tampoco la prohíbe.

## 6. Correcciones

1. **`core-point56`, «Higgs 60».** Afinando *una* entrada, el H_u ligero no es el campo 60. Es sobre todo el **100**: 75 % con la entrada (17, 60) y 99 % con las otras dos. Del 60 lleva menos del 1 %. La razón es que el 60 ya pesa con el 292, con un solo valor. Tener el 60 ligero pide cancelar al menos dos entradas. Sus masas de familias usan la mezcla correcta; lo que no vale es llamarla «Higgs 60», y las parejas que su programa de fuerzas aparta como ligeras. *Numérico, con coeficientes de tamaño 1.*
2. **`core-third`, abierto 3.** Decía que Q d L y L L e «pueden dar masas grandes a los neutrinos». El problema es anterior y mayor: el término L T Ψ H_u.
3. **`core-levels`, sección 5.** Pedía este examen. Su propuesta de que los neutrinos dejasen de ordenar las cuerdas no se cumple.
4. **A mi primera cuenta.** Usé en M60 el coeficiente antiguo y obtuve 80 GeV. Lo bueno son 112 a 118.

## 7. Límites

- Un autor y un programa. Nivel árbol, sin correr las masas hasta baja energía.
- M56: desde cinco campos el coeficiente se toma de tamaño 1. «No cero» quiere decir que ningún orden de los campos probado lo anula. El tamaño de los neutrinos puede moverse en una o dos potencias de diez.
- M56: el punto entero está en revisión (`core-check70`). Si cae, esto cae con él.
- M60: tres puntos, no la cuerda. No he calculado ningún coeficiente de los términos de ocho valores.
- No he movido las direcciones libres, ni mirado mezclas de neutrinos.
- El conteo de los 15 campos libres pares de M56 es de `core-point56`; no lo he repetido.

## 8. Controles

- *M60:* los campos que se comen las fuerzas rotas deben tener acoplo cero con L y H_u ligeros. Sale 10⁻¹⁷. Con los signos ocultos mal puestos salía 0,05, así que el control distingue.
- *M56:* la fórmula m = (acoplo × v)² ÷ M coincide con la matriz completa a 3·10⁻³ o mejor.
- *Ejecutado:* todos los comandos del programa, cada uno en torno a un minuto o menos, y `ruff` sobre ese archivo. Ni pytest ni Lean.
- Para repetirlo hacen falta archivos de otras ramas: `core_point56.py` y su JSON (219f58b3), y `core_charm60.json` (d17616a5).

## 9. Registro propuesto

| ID | Title | Status |
|---|---|---|
| R12460 | At the 28-value point of M56 no charge, parity or leftover force forbids L L H_u H_u for any of the 100 choices of fields, at any order; no B - L is left | symbolic, exact lattice test |
| R12461 | M56 has 65 parity-odd neutral fields; 59 may couple to L H_u and six carry charge +-2 of the leftover hidden force; the 74 even ones cannot mix with neutrinos | numerical, exact charges |
| R12462 | The 65 odd neutral fields of M56 can all be massive: rank 28, 44, 46, 60, 63, 63 with one to six values, and the last pair with eight | numerical |
| R12463 | See-saw at that point: three massive neutrinos, the heaviest about 3e-5 eV (2e-6 to 3e-4), too light by a factor of more than 100 in every draw | heuristic, unit coefficients from five fields on |
| R12464 | The 24 SO(8) neutral fields of M56 get their first mass at eight values | numerical, charges only |
| R12465 | At points A, B and Azc of M60 three, four and three of the four light lepton-type doublets couple with 0.65 to 0.68 to neutral fields without mass to four fields | numerical, computed coefficients |
| R12466 | To that order two or three neutrinos of M60 would weigh about 115 GeV, against the three light ones counted in the Z width | numerical + observation |
| R12467 | The term L T Psi H_u that makes the extra Higgs pairs of M60 heavy is the one that ties the neutrinos to massless Psi fields | symbolic, by hand |
| R12468 | The first mass terms of those partners with a massless field have eight values by charges at the three points; no coefficient is known | numerical, order only |
| R12469 | A supersymmetry-breaking mass of 1e11 GeV for those partners gives neutrinos of about 100 eV; 0.05 eV asks for 3e14 GeV | heuristic |
| R12470 | With one tuned entry the light H_u of M56 at that point is mostly field 100 (0.75 to 0.99), not 60 | numerical, unit coefficients; corrects the label of R12088 |
| R12471 | Neutrinos do rank the three strings: M56 passes by structure, M60 fails to four fields and is open beyond, M1 has them only in 15 of 80 sets | verdict, uses R8179, R10164, R10166 |

R12472 a R12479 quedan libres.

**Para el mapa**

- M56 — candidata, sin cambio — tres neutrinos ligeros por estructura; salen demasiado ligeros.
- M60 — abierta, sin cambio, con un fallo nuevo — neutrinos atados a neutros sin masa hasta cuatro campos.
- M1 — sin cambio — solo resultados guardados.

## 10. Siguiente paso

En M60, un solo cálculo decide: el coeficiente del término de ocho valores que une Ψ (copia 0) con los campos B libres en Azc. Si es cero, como pasó con el charm directo y con el tau de siete valores, M60 pierde por los neutrinos en ese punto. En M56 no hace falta nada nuevo hasta que `core-check70` confirme el punto.
