**Qué se ha construido:** la cuenta que decide si N153 puede ser nuestro mundo. Sale una regla nueva: cada partícula lleva una etiqueta s, 0 o 1, que se conserva siempre, y *solo pueden emparejarse y ganar masa partículas con la misma etiqueta*. En N153, doce dobletes de más tienen su pareja con la etiqueta contraria, así que se quedan sin masa.
**Qué elección cambia:** *N153 cae, y con ella las 462 divisiones de build-lr10.* Cerrar el taquión con la fase tiene un precio exacto. La regla de profundidad, en cambio, no lo paga en ningún caso limpio. Desde ahora se pide el equilibrio de cada etiqueta por separado antes de llamar «limpia» a una familia.
**Qué es nuevo y qué es comprobación:** nuevo en este repositorio, la prueba por etiquetas en estas cuerdas y la igualdad entre dobletes atrapados y taquiones evitados (23 de 23). Conocido: que una división de este tipo deja una simetría dual exacta, y el mecanismo de neutrinos ligeros con dos masas pequeñas. **Elegido:** nada nuevo. **Calculado:** todo lo demás. **No calculado:** la masa² a un lazo del escalar que rompe, porque el fallo aparece antes.

# build-wr: neutrinos, campos de más y la etiqueta que los separa

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R17523 a R17536, solo propuestas. Un autor, sin lector, nivel árbol salvo donde se dice. Programa: [build_wr.py](../scripts/build_wr.py). Salida: [build_wr.txt](../data/build_wr.txt). Viene de [build-lr10](build-lr10.md). Ninguna lista nueva de cuerdas y ninguna otra red.

## 1. Una página para el propietario

**Paso 1. Los neutrinos: no son el problema.** En la entrega anterior salían de unos 10 GeV. Faltaba mirar si el neutrino derecho tiene un compañero S con el que emparejarse. Con compañero, la masa del ligero es

  masa ligera = μ × (masa directa ÷ masa de la pareja)²,

donde μ es la masa propia de S. Con 95 GeV y 6 × 10⁹ GeV, los 0,05 eV medidos piden μ = 2 × 10⁵ GeV.

En N153 hay compañero:

- para *una* familia, a primer orden, a través del escalar que rompe;
- para las otras dos, solo con dos campos neutros más, y con un lazo por medio.

La masa propia μ de esos compañeros no aparece ni con tres campos encendidos. Por tanto, neutrinos ligeros *son posibles*. El valor 0,05 eV no sale solo.

**Paso 2. Los campos de más: aquí falla.** La cuerda se dividió por una operación de orden dos, la que quita las supercompañeras. Eso deja dos clases de estados:

- etiqueta 0: los que ya estaban antes de dividir;
- etiqueta 1: los que aparecen al dividir.

Las etiquetas se suman en cada choque, y la suma se conserva: 0 + 0 = 0, 0 + 1 = 1, 1 + 1 = 0. Una masa une dos fermiones y un escalar encendido. *Todos los escalares sin masa de N153 llevan 0.* Luego los dos fermiones deben llevar la misma etiqueta.

**Paso 3. La cuenta.** Dobletes de la fuerza débil con cargas de tercios, restando parejas:

| | Etiqueta 0 | Etiqueta 1 | Suma |
|---|---:|---:|---:|
| Dobletes de más | +6 | −6 | 0 |

La suma es cero, y por eso parecía limpia. Pero +6 y −6 *no pueden encontrarse*. Son doce dobletes sin masa, con sus compañeros de carga 2/3 y 1/3. Equivale a dos familias de más de quarks, con un color oculto en vez del nuestro, y otras dos en espejo.

Solo el Higgs podría darles masa, así que pesarían como mucho unos cientos de GeV. No se ven.

**Paso 4. El precio del cierre por fase.** He mirado los 23 contenidos de build-lr10 con las tres fases posibles:

| | Fase elegida | Las otras dos |
|---|---:|---:|
| Taquiones | 0 | N y N |
| Dobletes atrapados | **N** | N y 0 |

N vale 4, 6 u 8 según la cuerda, y coincide en las 23. *Por cada taquión que la fase evita, queda un doblete atrapado.*

Después he mirado uno a uno los 1578 espectros de tres familias de aquella lista. Los 462 sin taquión tienen todos dobletes atrapados: 4 en 144, 6 en 246 y 8 en 72. De los 1116 con taquión, 954 no tienen ninguno.

**Paso 5. ¿Le pasa a todas?** No. Es justo lo que separa las dos maneras de cerrar la puerta:

| Cómo se evita el taquión | Contenidos con tres familias limpias | Etiquetas en equilibrio |
|---|---:|---:|
| Por profundidad, con débil derecha (N138, N130…) | 5 | 5 |
| Por profundidad, con SU(4) (N759…) | 11 | 11 |
| Por fase, con débil derecha (N153…) | 23 | **0** |

De las 18 cuerdas de build-nosusytop están en equilibrio 6: las 4 que cumplían la profundidad (14 a 17) y otras 2 cerradas por fase (7 y 8). Las otras 12 no. *Corregido en la integración 108: aquí se decía «las otras 14 no». El precio de la fase es lo normal, no una ley.*

**Veredicto.** *N153 cae por una razón exacta.* La pregunta por el signo de la masa² del escalar deja de decidir nada para ella, y no la he calculado. Un M_R natural o ajustado queda sin contestar.

## 2. El cálculo

### 2.1 Neutrinos · symbolic (reglas de selección, exactas)

Fermiones con las cargas del neutrino derecho: tres sin girar y uno que viene de los gauginos impares. Hay además uno con la carga contraria. Quedan tres netos.

| Neutrino derecho | Compañero a primer orden | Campos neutros de más para los siguientes |
|---|---|---|
| el de los gauginos | S, tres especies del sector t, *a través del escalar que rompe* | – |
| los tres sin girar | solo el de carga contraria, con un escalar neutro de su plano | 2 (y un lazo) |

- El escalar que rompe tiene la *misma* carga que el neutrino derecho. Por eso el acoplo usa su conjugado. A nivel árbol solo lo permite la fuerza de los gauginos; para los otros no hay término holomorfo y hace falta romper la supersimetría, es decir, un lazo · symbolic; el lazo es un argumento.
- Una pareja a primer orden pesa M_R × g. Con el factor de un lazo y dos campos de tamaño 0,1, las otras dos pesarían 10⁵ a 10⁶ GeV, y harían falta μ de MeV · heuristic.
- El mecanismo es conocido: masa ligera = m_D² ε ÷ m_N² ([arXiv:0904.4450](https://arxiv.org/abs/0904.4450), leído el resumen) · literature.

La estimación de «unos 10 GeV» de build-lr10 (R17522) solo valía sin estos compañeros.

### 2.2 Campos de más a primer orden · numerical, cota

Con todos los escalares neutros encendidos y coeficientes libres, quedan *como mínimo* sin masa a primer orden:

| Campo | Sin masa | De | Netos |
|---|---:|---:|---:|
| Q, u | 3, 3 | 3, 3 | 3, 3 |
| d | 5 | 7 | 3 |
| L | 10 | 11 | 3 |
| e | 3 | 4 | 3 |
| Dobletes con tercios (dos signos) | 9 y 9 | 9 y 9 | **±6 por etiqueta** |
| Carga 2/3 (dos signos) | 9 y 9 | 9 y 9 | **±6 por etiqueta** |
| Carga 1/3 (dos signos) | 24 y 24 | 48 y 48 | **±6 por etiqueta** |

Las parejas de d, L y e con la misma etiqueta podrían ganar masa a órdenes más altos. Las filas en negrita, nunca. Encender el escalar que rompe solo quita dos neutros.

### 2.3 La etiqueta · symbolic

1. s = (−1)^F × exp(2πi d·P) tiene orden 2. Un estado vive en el sector sin s o en el sector con s.
2. Los sectores se componen como el grupo: el producto de dos operadores de sectores a y b está en el sector a + b. Es una simetría exacta de cada superficie, luego de cada orden en lazos.
3. Los escalares del sector con s tienen energía derecha −1/2, −1/6 o al menos +1/6 (build-notachyon). Nunca 0. Así que ningún escalar sin masa lleva la etiqueta 1. En N153, las 222 entradas de escalares llevan 0.
4. Encender escalares de etiqueta 0 conserva la simetría. El número neto de fermiones se conserva en cada etiqueta por separado.

Es un argumento a todos los órdenes en lazos. Un condensado de fermiones de etiquetas distintas la podría romper; se mira en 2.4.

Contenido neto de N153 por color × débil × Y, sin mirar el grupo oculto (así vale aunque ese grupo se rompa):

| | Etiqueta 0 | Etiqueta 1 |
|---|---|---|
| Familias | tres completas | ninguna |
| Doblete, Y = +1/6 | +6 | −6 |
| Singlete, Y = −2/3 | +6 | −6 |
| Singlete, Y = +1/3 | +6 | −6 |

### 2.4 ¿Los puede salvar una fuerza oculta? · numerical, un lazo

Haría falta que creciera por encima de unos TeV y que uniera las dos etiquetas.

| Caso | Dónde crece |
|---|---:|
| El primer SU(3), con sus tres familias quirales | 0,1 GeV |
| Los tres SU(3) unidos en uno, con 2 + 2 familias | 10⁻⁵¹ GeV |

Llega demasiado abajo. Además, en el primer caso todas llevan etiqueta 0 y el condensado rompería la fuerza débil. *No.*

Si se dejan ligeros, las fuerzas tampoco se juntan: la solución pide M_R por encima del punto de encuentro.

### 2.5 Por qué están excluidos · heuristic

Son partículas con carga eléctrica y masa como mucho del orden de la del Higgs por un acoplo. Ya una sola cuarta familia corriente choca con los datos del Higgs ([arXiv:1209.1101](https://arxiv.org/abs/1209.1101), leído el resumen). Doce dobletes quirales darían además un desplazamiento S = 12 ÷ 6π ≈ 0,64 en las medidas de precisión, por la fórmula de manual. No he repetido el ajuste para color oculto.

### 2.6 La masa² del escalar que rompe · no calculada

Vive en el sector t, así que no es una segunda derivada de V: la frase de build-lr10 que lo decía está *mal*. El camino honesto sería la función de dos puntos en el toro con sus fases. No la he hecho: N153 cae antes.

## 3. Límites

- La igualdad «dobletes atrapados = taquiones evitados» está contada en 23 de 23, no demostrada. Tiene lectura natural: el taquión lleva etiqueta 1 y es el único escalar que podría unir las dos clases. *Idea por comprobar.*
- El argumento de la etiqueta es perturbativo.
- Las cerradas por profundidad se han mirado por contenido, un representante de cada uno, no espectro a espectro.
- Solo se han repasado cuerdas ya guardadas. Las 31 de build-nosusy13 no se han repasado.

## 4. Fichas propuestas (títulos en inglés)

| ID | Título | Estado |
|---|---|---|
| R17523 | The label of the division by (−1)^F × shift is conserved to all loops; massless scalars carry 0, so chirality must balance for each label | symbolic |
| R17524 | N153 has 6 + 6 doublets and their singlets split between the two labels: they never get a mass above the weak scale | numerical |
| R17525 | All 462 clean tachyon-free spectra closed by the phase have a chiral label 1; the 16 clean contents closed by depth do not | numerical |
| R17526 | In the 23 contents the trapped doublets equal the tachyons of the other two phases (4, 6 or 8) | numerical |
| R17527 | One right-handed neutrino of N153 has first-order partners through the breaker; the other two need two more fields and a loop | symbolic |
| R17528 | No own mass of those partners with up to three neutral scalars | symbolic |
| R17529 | The hidden forces of N153 cannot give mass to the trapped fields | heuristic |
| R17530 | Correction to R17518 and R17522 (N153 set aside; neutrino estimate valid only without partners) | numerical |

R17531 a R17536 quedan libres.

## 5. Siguiente paso exacto

Pedir a la vez, y antes de mirar familias: (1) profundidad de 72/36 o más, para no pagar el precio de la fase; (2) el vector oculto de media vuelta que rompe la débil derecha. En E8 + E8 + E6* las dos cosas no caben juntas: falta un escalón, 60 en vez de 72. Hay que buscar una red cuyo bloque visible con débil derecha sea más profundo que 20/36. Es una cuenta de un solo bloque, a mano, antes de construir nada.

**Mapa**

| Modelo | Estado |
|---|---|
| N153 y los otros 22 contenidos | descartado: doce dobletes (u ocho, o dieciséis) sin masa posible |
| N759 y sus 10 hermanos | abierto: etiquetas en equilibrio; las fuerzas de N759 fallan un 17 % |
| N138, N130 | apartado: equilibrio sí, pero su fuerza derecha no se rompe |
| Regla de profundidad | vivo: es la que da etiquetas en equilibrio |
