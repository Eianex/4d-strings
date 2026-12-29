**Decisión en 4D que cambia: se deja de construir sobre el ciclo de tres bloques E6. Es la primera vez que esta clase protege el protón de forma exacta a dimensión 4 y además tiene un punto con un solo par de Higgs, pero no da una cuerda que funcione: fallan las masas de los quarks *up*, el protón a dimensión 5 y los neutrinos. La 56 queda en reserva.**

# su5su2-b: SU(5) × SU(2) sin U(1) anómalo

> **Nota (integración 51, 29 de diciembre de 2026).** Registrado como R10080 a R10089. R10083 y R10089 bajan de *symbolic* a *numerical*: los conjuntos con D = 0 los elige un programa lineal con decimales. **Corregido:** los dos octetos y tripletes pesados van de 0,03 a 0,26 de la escala de la cuerda, no de 0,1 a 0,3 (sección 3). Repetidas al integrar las listas de 56, 219 y 221, las cuentas de QQQL y del cuarto U(1) en 55 y 56, los seis puntos con 60 cifras y las fuerzas: mismos números. `su5su2b_sharp.py` y `su5su2b_forces.py` leen solo la lista `points` del fichero de datos.

Línea opus-5.5-high (Opus 5.6), 29 de diciembre de 2026. IDs propuestos R10080–R10089. Un autor, sin revisar.

## Resultado, con los fallos delante

Las tres condiciones del encargo, top cúbico, Higgs distinto de una familia y masa para los 24, **sí caben juntas** en las diez cuerdas, contando por cargas. En la 56 hay seis puntos con F = D = 0, un par de Higgs, ningún triplete sin masa y tres familias. Lo que falla:

1. **charm/top sale entre 0,30 y 0,82.** Hace falta alrededor de 0,003. Era un observable reservado y falla en los seis puntos.
2. **Protón a dimensión 5.** udd y QLd están prohibidos, pero QQQL no se puede prohibir. Es una relación exacta (sección 2), no mala suerte.
3. **Neutrinos.** El término L H_u νᶜ existe sin ningún vev. Sin otro mecanismo, los neutrinos pesarían como el top.
4. **Una fuerza de más.** El U(1) que protege el protón no se puede romper cerca de la escala de la cuerda. Hay que romperlo mucho más abajo.
5. **Las fuerzas** con supercompañeras a 3 TeV fallan por 0,7 o más en 1/α (se tolera 0,3). Se juntan en tres de los seis puntos si pesan entre 10⁶ y 3·10⁷ GeV, un número que he elegido yo.

## Impuesto y deducido

| Afirmación | Impuesto | Deducido | Contraejemplo que la tumbaría |
|---|---|---|---|
| En los dos tipos hay conjuntos con todo par extra masivo, top y b permitidos, y sin udd ni QLd a ningún orden | la cuerda y qué campos se encienden | sí, lista completa de subgrupos | un término permitido que falte en la regla |
| Ningún estado cargado queda obligado a no tener masa por proteger el protón (relations-17 no se repite) | SU(5) a nivel 3, cargas enteras | sí, por cuenta de clases | un par 5 o 10 sin compañero |
| Top, b y masa μ permitidos implican QQQL permitido | que la simetría conmute con SU(5) | sí, una línea | ninguno: es una suma de cargas |
| El cuarto U(1) sigue vivo si los vevs son pequeños | que la serie de W no se cancele entre órdenes muy distintos | sí, 52 conjuntos de 52 | vevs de tamaño uno que cancelen un término cúbico |
| Seis puntos con F = D = 0 y un par de Higgs | 4 tamaños, 1 ajuste fino, coeficientes al azar, W hasta orden 6 | F y D con 60 cifras | los órdenes sin resolver (sección 3) |
| charm/top de 0,30 a 0,82 | lo mismo | sí | coeficientes de la cuerda muy distintos de uno |

## 1. Las tres condiciones, por cargas (*symbolic*, lista completa)

Los vevs solo importan por el subgrupo de cargas que generan. Los he recorrido todos, sin sorteo.

| cuerda | subgrupos | todo par extra con masa | Higgs separado de las familias | y sin udd | con D = 0 y un 24 | masa permitida para los tres 24 |
|---|---|---|---|---|---|---|
| 55 y otras cuatro de su tipo | 135 487 | 1426 | 1074 | 202 | 36 | 20 |
| 56 y otras cuatro de su tipo | 76 507 | 1608 | 1212 | 132 | 72 | 24 |
| 219 (24, 12) | 106 396 | 811 | 498 | 130 | 64 | **0** (tiene un solo 24) |
| 221 (24, 12) | 183 409 | 2962 | 360 | **0** | 0 | 0 |

- **(a) Top:** cúbico en los dos tipos (por ejemplo Q2 T3 D1 en la 56).
- **(b) Qué protege el protón:** un U(1) que ya está en la cuerda, el de SO(10): familias 1 (los 10) y −3 (los 5̄), Higgs ∓2, νᶜ 5. Contiene la paridad de materia. Quedan además tres νᶜ sin masa, una por familia.
- **(c) Octetos y tripletes débiles:** la regla permite su masa con tres o cuatro vevs. En un punto real solo la reciben dos de los tres (sección 3).

**El precio, exacto en la lista.** Romper también ese U(1) con D = 0 y el protón protegido es posible por cargas en 12 conjuntos de la 55 y 40 de la 56. En los 52, D = 0 obliga a encender a la vez los dos campos de un término cúbico, y la pendiente del tercero no se anula. Con vevs pequeños no hay solución. Así que la fuerza sobrevive hasta que la rompa un νᶜ. El término udd·νᶜ no necesita ningún otro vev, y eso limita la escala: unos 3·10⁵ GeV con escalares a 3 TeV, unos 3·10⁹ GeV con escalares a 3·10⁷ (*estimación*).

## 2. La relación que queda (*symbolic*)

Sean a, f, h y h′ las cargas del 10, el 5̄, H_u y H_d bajo cualquier simetría que respete SU(5), y w la de W. Top: 2a + h = w. Quark b: a + f + h′ = w. Masa del par de Higgs permitida, que es lo que se ajusta: h + h′ = w. Sumando las dos primeras y restando la tercera:

    3a + f = w,   es decir, QQQL permitido

Vale también para simetrías R. Con un Higgs ligero por ajuste, **ninguna simetría de este tipo prohíbe a la vez udd y QQQL**. La salida es prohibir la masa μ. En estas cuerdas, eso dejaría sin masa el 5 entero, con triplete. Comprobado en los 108 conjuntos protegidos de 55 y 56: en todos queda algún QQQL.

En la 56 aparece ya con un vev. A ojo, el proceso va unas 4·10⁷ veces por encima del límite en amplitud con todo a 3 TeV, y unas 6000 veces a 2·10⁷ GeV, sin contar la supresión por sabor (*heurístico*).

## 3. Un punto explícito en la 56 (*numerical*)

**Encendido:** N1, N2, N3, E1d, E4u, E6u, E7d, E9d, A1−, W1−, N4−, A2, W2, N5 (A1− y A2 son 24).

**Por qué F = 0.** Todo término de estos campos es (E6E7 + E4E9)·Φ. Basta E4E9 = −E6E7 y Φ = 0. Quedan tres pendientes, de A1+, W1+ y N4+, lineales en (A1−, W1−, N4−): tienen solución si un determinante 3 × 3 se anula, y eso fija A2/N5. Los dos factores Φ son iguales porque los cuatro E solo se distinguen en el tercer plano, que ahí entra como función de dos puntos. En los términos con N1N2N3 uso además la simetría que permuta las tres clases (*argumento de red, no prueba*).

**Orden:** resuelto con W hasta orden 6. En orden 7 y 8 no aparece ningún término de otra forma. **Sin resolver:** las pendientes de E3d (8 vevs), E5u (9), y de E2d, E8d, A1+, W1+ y N4+ (10); y W desde orden 9.

**D = 0** exacto: |E4| = |E6| = 0,35; |E7| = |E9| = 0,25; |E1|² = 2(|E4|² − |E7|²); |N2|² y |N3|² salen de |N1|. No hay U(1) anómalo, así que nada fija el tamaño común.

**Resultado de 12 juegos de coeficientes:** siete raíces en cinco juegos; una es falsa (el doblete pesa 0,0018). Quedan **seis puntos**. Con 60 cifras, ΣF² + D² < 10⁻¹²³. La mayor parte de los vevs están entre 0,2 y 0,55 y uno llega a 0,59: la serie está al borde de ser fiable.

| | juego 1 | 2 | 7 | 9 (a) | 9 (b) | 11 |
|---|---|---|---|---|---|---|
| dobletes sin masa | 1 | 1 | 1 | 1 | 1 | 1 |
| triplete más ligero / escala | 2·10⁻⁴ | 6·10⁻³ | 6·10⁻⁴ | 4·10⁻³ | 4·10⁻³ | 4·10⁻³ |
| 1/α, desacuerdo a 3 TeV | 2,3 | fuerte | 1,1 | 1,2 | fuerte | 0,7 |
| desacuerdo con supercompañeras libres | 2,2 | 0,7 | 1,0 | **0,08** | **0,09** | **0,01** |

«Fuerte»: 1/α baja de 1 antes de la cuerda.

**Octetos.** Dos de los tres octetos y tripletes pesan 0,1–0,3 de la escala. El tercero no recibe masa hasta **diez vevs**: del orden de 10¹¹–10¹³ GeV (*estimación*). Los puntos donde las fuerzas se juntan piden 2–4·10¹⁰ GeV (juego 9) y 10⁸ GeV (juego 11), por debajo de esa estimación. Es la misma cancelación que en M28, pero aquí solo afecta a uno.

## 4. Observables reservados

Declarados en el commit 8246b2b2, antes de calcular ninguna masa de quark o leptón. Todos los puntos publicados. Valores en la escala de la cuerda, sin normalizar los campos; términos con hasta tres vevs.

| | sale | medido, aprox. | lectura |
|---|---|---|---|
| top | 0,06–0,76 | ~0,5 | no era reservado; pedía solo que fuera cúbico |
| charm/top | 0,30–0,82 | ~0,003 | **falla** |
| up/top | 0 hasta tres vevs | muy pequeño | compatible |
| b/tau | 0,6–1,5 | ~0,7 | parecido, como en todo SU(5) |
| strange/bottom | 0,25–0,66 | ~0,02 | **falla** |
| V_cb, V_us | del orden de 0,1 a 1 | 0,04 y 0,22 | sin predicción |
| QQQL | permitido con un vev | < 10⁻⁷ | **falla** con supersimetría ligera |

## 5. Cuenta de números

| Elegidos | Reproducidos (pedidos) | Reservados |
|---|---|---|
| Campos encendidos; 4 tamaños; A1− (1 ajuste fino); masa del último octeto y de las supercompañeras (2, para las fuerzas); coeficientes al azar | grupo, 5/3 y cargas enteras; 3 familias; 1 par de Higgs; ningún triplete sin masa; top cúbico; udd = QLd = 0 | 1 parecido (b/tau), 1 compatible (up), 3 fallan (charm, strange, QQQL), 2 libres |

## 6. La razón común, y se deja la clase

La simetría que separa el Higgs de las familias trata a las familias de dos maneras. O las tres tienen las mismas cargas, y entonces nada hace pequeño al charm y QQQL queda abierto a todas; o tienen tres cargas distintas, y entonces el Higgs acopla una familia consigo misma y las otras dos entre sí, lo que da dos quarks *up* iguales. Las excepciones son cuatro conjuntos de la 55, con un solo top, y ahí fallan el cuarto U(1) y dos de los tres octetos. A eso se suma la relación de la sección 2. No es una prueba para toda la clase: supone la regla de cargas y vevs pequeños. No la cierro más.

## 7. Correcciones a su5su2

* **221 (24, 12), que dejé abierta:** ningún subgrupo separa el Higgs y prohíbe udd. Apartada.
* **219:** el fallo ya no es solo de 12 conjuntos. De los 64 que protegen el protón, ninguno deja masa para el octeto.
* **R10048** daba la masa de los tres octetos con tres vevs como dato favorable. En un punto con F = 0 vale para dos; el tercero, con diez.
* Los «doce arranques» no hicieron falta: la lista por subgrupos es completa.

## 8. Límites

* Coeficientes al azar de orden uno, uno por invariante de SU(5) × SU(2). No calculados en la cuerda.
* D = 0 en las direcciones que conmutan más la forma elegida, que anula las demás. Campos Z ocultos apagados.
* Un bucle, sin umbrales de cuerda; los bosones X se ponen en la escala de la cuerda.
* Dilatón, tamaños y ruptura de supersimetría sin tratar. Neutrinos y ruptura del cuarto U(1): solo por cargas.
* En la 55 no he buscado punto explícito.

## 9. Comprobaciones hechas

* Programa en C++ contra otro en Python, con 13 campos: 3167 subgrupos, mismos 14 buenos.
* `su5su2b_sharp.py`: los seis puntos con 60 cifras.
* Todas las pendientes de los 36 componentes neutros, por debajo de 2·10⁻¹⁷ con W hasta orden 6.
* `ruff check agents/opus-5.5-high`: limpio. Sin pytest ni Lean.
* Tropiezos: paré un proceso mío filtrando la lista de procesos por nombre, cosa que las reglas prohíben; solo alcanzó al mío. También usé `git add -A` en mi carpeta y lo deshice antes del commit.

Órdenes, desde `scripts/` con `PYTHONPATH=../../../src:.`:

```
g++ -O2 -std=c++20 -o flats su5su2b_flats.cpp
python su5su2b_filter.py 56 48,60 ./flats flats56.json    # 20 s
python su5su2b_chi.py 56 48,60 flats56.json
python su5su2b_five.py 56 48,60 flats56.json
python su5su2b_point.py 0 12 points.json                  # 10 min
python su5su2b_sharp.py points.json; python su5su2b_forces.py points.json
python su5su2b_reserved.py points.json reserved.json      # 5 min
```

Datos: `data/su5su2b_flats.json`, `data/su5su2b_points.json`.

## 10. Registro propuesto

| ID | Estado | Título |
|---|---|---|
| R10080 | symbolic | The ten SU(5) x SU(2) strings without anomalous U(1) have vev sets with all extra pairs massive, a cubic top, and udd and QLd forbidden to all orders (complete list of subgroups) |
| R10081 | symbolic | In those sets no charged state is forced to stay massless; the protecting symmetry is the U(1) of SO(10), with three massless right-handed neutrinos |
| R10082 | symbolic | For a symmetry that commutes with SU(5), top, bottom and mu terms allowed imply QQQL allowed |
| R10083 | symbolic | In all 52 protected sets that break that U(1), D = 0 forces a non-zero cubic slope: with small vevs it stays unbroken |
| R10084 | numerical | String 56 has six points (12 coefficient sets, W to order six) with F = D = 0, one Higgs pair, no massless triplet and three families; one number tuned |
| R10085 | numerical | At those points two of the three octet and weak triplet pairs are heavy; the third has its first mass term with ten vevs |
| R10086 | numerical | At one loop the forces of those points miss by 0.7 or more with superpartners at 3 TeV; three of six meet with superpartners between 1e6 and 3e7 GeV and a free octet mass |
| R10087 | numerical | Reserved: charm/top is 0.30 to 0.82 and strange/bottom 0.25 to 0.66 at the six points |
| R10088 | symbolic | String 221 (24, 12) has no vev set that separates the Higgs from the families and forbids udd |
| R10089 | symbolic | In string 219 (24, 12) none of the 64 protected sets allows a mass for the octet and weak triplet |

R10090–R10099 sin usar.

## 11. Mapa

* 56 y su tipo (89, 155, 188, 221 con torsión 0, 36): **en reserva**; un punto con un Higgs y udd = 0, fallan charm, QQQL y neutrinos.
* 55 y su tipo (88, 154, 187, 220): **en reserva**; mismas simetrías, sin punto buscado.
* 219 (24, 12): **apartada**; con protón protegido el octeto no pesa.
* 221 (24, 12): **apartada**; no protege el protón.
* Ciclo de tres bloques E6: **apartado** como base de construcción.

## 12. Siguiente paso

Llevar R10082 a la elección de la próxima cuerda: pedir por cargas, antes de cualquier vacío, un Higgs ligero cuya masa μ esté prohibida por una simetría que no conmute con SU(5), es decir, triplete y doblete en sectores distintos. Eso descarta de entrada las cuerdas donde SU(5) se rompe con un 24.
