> **AVISO (integración 109).** *Las fuerzas de D17 no se juntan.* Lo que este informe dice de ese encuentro (R17660) era un ajuste con partículas demasiado pesadas y cae con [build-tie6](build-tie6.md): fallan por 3,4 a 4,7 en 1/α, con un margen de 1.

**Qué se ha construido:** una cuerda sin supercompañeras, **D17**, *cuyas tres fuerzas se juntan a un lazo*. Tiene lo mismo que D16 (sin taquión por profundidad, tres familias exactas, el campo que rompe y su espejo, una masa grande por Higgs a primer orden) y además cuatro tripletes de color dobles, los (6) de SU(4), que quedan ligeros cuando se encienden 23 escalares.
**Qué elección cambia:** *D17 pasa a ser la cuerda de trabajo sin supercompañeras y D16 se aparta.* En D16 la fuerza oculta SU(8) actúa sobre dobletes de la fuerza débil que no pueden ganar masa. La escala derecha de D17 queda entre 10¹² y 10¹³ GeV.
**Qué es nuevo y qué es comprobación:** nuevo en este repositorio, D17, la salida SU(8) → Sp(8) y la cuenta de cuántos (6) hacen falta. Conocido: la unificación SU(4) × SU(2) × SU(2), que los tripletes de color ligeros ayudan a juntar las fuerzas, y la conservación del momento en las tres variables. **Elegido:** la cuerda, qué escalares son grandes y dos masas. **Calculado:** el contenido, qué órdenes dan masa y M_R. **No calculado:** el tamaño de cada masa y la energía del vacío. **Corrección propia:** la regla de tres campos usada hasta hoy admitía términos prohibidos (paso 6).

# build-color: una cuerda sin supercompañeras cuyas fuerzas se juntan

Línea opus-5.5-high (Opus 5.6), 31 de diciembre de 2026. IDs R17582 a R17590 y R17659 a R17661, solo propuestas. Un autor, sin lector, nivel árbol salvo las fuerzas (un lazo). Programa: [build_color.py](../scripts/build_color.py). Salidas: [build_color.txt](../data/build_color.txt) y [build_color.json](../data/build_color.json). Viene de [build-deep](build-deep.md).

> **Corrección (build-tie6, R17666, propuesta).** La tabla del paso 5 pone a la escala de la cuerda las partículas que ganan masa con un solo escalar. En realidad pesan como v, y varias llevan fuerza débil. Con v = 0,17 veces la escala de la cuerda, los cuatro (6) tendrían que pesar unos 2000 GeV, no 10⁹. El ajuste existe, pero es mucho menos cómodo, y como prueba sin ajustar falla: ver [build-tie6](build-tie6.md).

## 1. Una página para el propietario

**Paso 1. La duda sobre D16.** D16 tiene una fuerza oculta, SU(8), parecida a la de color pero con ocho cargas. Sus partículas con carga 8 son, además, dobletes de nuestra fuerza débil. Las del signo contrario no existen: lo que equilibra las cuentas es un campo antisimétrico, el (28). Así que, mientras SU(8) siga entera, esas partículas *no pueden tener masa a ningún orden*.

SU(8) se hace fuerte entre 6 × 10¹¹ y 3 × 10¹³ GeV. Allí no rompe por fuerza la débil, porque el estado ligado que se forma puede conservarla. Pero deja sin masa estados compuestos que son tripletes de la fuerza débil, o parejas de carga +1 y −1 en la otra lectura. Partículas así, tan ligeras, ya se habrían visto. Es un argumento físico, no una demostración.

**Paso 2. La salida.** Se enciende el propio (28), de forma que SU(8) baja a Sp(8). En Sp(8) dos cargas 8 sí pueden unirse en una masa. En D16 esa masa no aparece ni con un escalar ni con tres. En D17 aparece con tres. Por eso D17 vive y D16 se aparta.

**Paso 3. Cuántos (6) hacen falta.** Un (6) de SU(4) es un triplete de color con su espejo, sin fuerza débil. Cada uno baja la distancia entre las fuerzas en proporción a los pasos de diez que hay entre su masa y la escala de la cuerda: 0,24 unidades por cada factor diez. La distancia a cubrir es de unas 5 o 6 unidades. Resultado, si no hay nada más y el (6, 2, 2) pesa 10¹⁵ GeV:

| Masa de los (6) | Cuántos hacen falta |
|---|---|
| la escala derecha, unos 10¹³ GeV | 7 |
| 10¹⁰ GeV | 4 |
| 10⁶ GeV | 3 |
| 2000 GeV | 2 |

Así que cuenta tanto lo ligeros que son como cuántos hay.

**Paso 4. ¿Caben sin abrir la puerta del taquión, y con top?** Sí. La profundidad mide los estados de una clase de etiqueta, y los (6) están en la otra. No compiten. Perder el top era un accidente de la cuerda hermana, donde los tres (6) y el Higgs caen en la misma clase. De los 25 contenidos distintos de nuestra lista, D17 es *el único* que tiene a la vez top a primer orden, (6) sobrantes y ninguna partícula oculta con fuerza débil a primer orden.

**Paso 5. D17.** Se eligen 23 escalares grandes, y con eso:

1. quedan exactamente SU(4) × SU(2) × SU(2) derecha × Sp(8), sin ninguna fuerza de más;
2. todo lo sobrante con carga bajo nuestras fuerzas gana masa con uno o tres escalares, *menos cuatro (6)*;
3. al encender el campo que rompe, quedan solo nuestras tres fuerzas y Sp(8); dos de los cuatro (6) se emparejan con él;
4. las tres fuerzas se juntan si los cuatro (6) pesan entre 3 × 10⁸ y 2 × 10¹⁰ GeV.

| Masa del resto | Masa de los cuatro (6) | Escala derecha M_R | Escala de la cuerda |
|---|---|---|---|
| 10¹⁴ GeV | 2,8 × 10⁸ GeV | 8,7 × 10¹¹ GeV | 3,0 × 10¹⁷ GeV |
| 10¹⁵ GeV | 1,1 × 10⁹ GeV | 2,2 × 10¹² GeV | 2,9 × 10¹⁷ GeV |
| 10¹⁶ GeV | 4,4 × 10⁹ GeV | 5,7 × 10¹² GeV | 2,8 × 10¹⁷ GeV |
| 10¹⁷ GeV | 1,7 × 10¹⁰ GeV | 1,4 × 10¹³ GeV | 2,7 × 10¹⁷ GeV |

*No es una predicción de las tres fuerzas.* La masa de los (6) se ha elegido para que se junten. Lo que la cuerda pone es que esos (6) existan, sean cuatro y puedan ser más ligeros que el resto.

**Paso 6. Un error mío, corregido.** Tres campos se pueden unir si su momento en los tres planos que giran suma cero. Mi regla olvidaba el plano que no gira y aceptaba términos de tres campos de una misma clase w, wt o wtt. He escrito el momento de cada campo: los términos conservados son 8 578 y *los únicos que fallan son esos*, 252. Con la regla corregida D16 conserva el top y gana dobletes sobrantes: sus fuerzas fallan un 27 % (34 % en la otra lectura), no un 21 % (22 %).

**Primer fallo de D17:** los (6) deben pesar entre 10⁵ y 10⁷ veces menos que el resto. La elección de escalares lo permite, pero nada en la cuerda fija todavía esa distancia.

## 2. El cálculo

**El condensado de D16** (heurístico salvo donde se dice).

- Contenido ligero con carga de SU(8) (numérico): fermiones 70 + 28 + 4 × 8̄ y un escalar en la antisimétrica conjugada. Los cuatro 8̄ son (2 de la débil) × (2 de un SU(2) ya roto). La anomalía cierra: el 28 aporta 4 y cada 8̄ aporta −1.
- Coeficiente a un lazo: 18,3 con todo ligero; 26 si el 70 y el escalar pesan. Con 1/a = 38,4 a 3 × 10¹⁷ GeV sale Λ = 6 × 10¹¹ o 3 × 10¹³ GeV.
- Es el modelo conocido de una antisimétrica y N − 4 antifundamentales, con N = 8. Para N par, arXiv:2101.02601 (leído solo el resumen) favorece un condensado 28 × 8̄ que rompe la fuerza oculta. La combinación diagonal conserva una SU(2) débil, así que la fuerza electrodébil no se rompe a esa escala.
- Los estados compuestos 28 × 8̄ × 8̄ caen en el (10) de la simetría SU(4) que mezcla los cuatro 8̄, que es (3, 3) + (1, 1). La primera lectura da tres tripletes débiles; la segunda, tres parejas cargadas. Su masa sería del orden de Λ⁶ ÷ M⁵, con M la masa de los campos pesados: muy por debajo de 100 GeV si M está cerca de la cuerda.
- La hermana tampoco está limpia con la regla corregida: le queda un doblete débil con carga oculta.
- *Condición para cuerdas nuevas:* la materia oculta quiral bajo nuestras fuerzas debe poder ganar masa antes de que su fuerza se haga fuerte. *Uso inverso:* un condensado a la escala electrodébil pediría un coeficiente cercano a 7,5, y aquí es más del doble.

**Los órdenes de las masas** (numérico, tamaños libres).

- Cada término de dos fermiones y k escalares necesita k − 1 unidades de momento en los planos. Además la suma debe ser múltiplo de 3 en cada plano. Con k = 2 sobra una unidad: *a dos escalares no hay ninguna masa* (simbólico, suponiendo que girar un solo plano un tercio es una simetría exacta).
- Con k = 3 he comprobado las 22 cargas y los 3 momentos de cada terna.

| Fermión sobrante | Cuántos | D17, un escalar | D17, tres | D16, un escalar | D16, tres |
|---|---|---|---|---|---|
| (6, 1, 1), todos los escalares | 9 | 4 | 9 | 9 | 9 |
| (6, 1, 1), los 23 grandes | 9 | 0 | 5 | – | – |
| (2, 1, 2) | 11 en D17, 7 en D16 | 8 | 11 | 2 | 7 |
| (6, 2, 2) | 1 | 0 | 1 | 0 | 1 |
| (2; 8) con SU(8) entera | 16 estados | 0 | 0 | 0 | 0 |
| (2; 8) con Sp(8) | 16 estados | 0 | 16 | 0 | 0 |

- El (6, 2, 2) es la pareja de una fuerza rota. A un lazo su masa necesita también tres valores de escalares, así que estimo entre 10¹⁴ y 5 × 10¹⁵ GeV (heurístico). El signo no importa en un fermión.

**Los 23 escalares grandes** (elegidos por poda). Parto de los 146 que pueden estar encendidos y los quito en el orden de la lista mientras ningún otro sobrante pierda su masa. Un orden deja tres (6) ligeros y el otro cuatro; me quedo con el segundo. No es una búsqueda del máximo. D = 0 se cumple en las 22 cargas.

**D17 por dentro** (numérico). Profundidades por bloque en las tres puertas: 26 + 32 + 14, 30 + 32 + 22 y 30 + 36 + 18; suman 72, 84 y 84. Cero taquiones en las tres fases. Familias netas 3, 3, 3, 3, 3, todas con la misma etiqueta. El campo que rompe está encendido con los dos signos.

**Lo pedido en una línea cada uno.**

- *Escala derecha:* M_R entre 9 × 10¹¹ y 1,4 × 10¹³ GeV (numérico, un lazo).
- *Protón:* las fuerzas de SU(4) no lo desintegran por sí solas, porque conservan el número de quarks; su escala es M_R. El peligro son los escalares (6), cuya masa a un lazo no está calculada (literatura y heurístico).
- *Neutrino:* los cinco neutrinos derechos y sus dos espejos tienen pareja a primer orden (numérico). El tamaño de la masa ligera no está calculado.
- *Top:* tres componentes de Higgs, dos en la clase t y una en wt, dan masa a un solo quark up cada una (numérico).

## 3. Elegido y reproducido

| Elegido | Reproducido |
|---|---|
| dos traslaciones, la división y una fase | tres familias exactas y sus cargas |
| 23 escalares grandes y el campo que rompe | solo nuestras tres fuerzas y Sp(8) |
| masa de los cuatro (6) | que las tres fuerzas se junten: *es un ajuste, no un acierto* |
| masa del resto, 10¹⁴ a 10¹⁷ GeV | un solo up pesado por Higgs |
| M_R, con la hipercarga | – |

## 4. Límites

- «Permitido con tres escalares» no es un tamaño. Los coeficientes no están calculados.
- El reparto entre escalares grandes y pequeños es una elección. No he comprobado los términos cúbicos ni que el sistema quiera ir a ese punto.
- Las fuerzas van a un lazo, con cada grupo de partículas a una sola masa y sin los umbrales de la cuerda. Mover 1/a del color en 0,1 cambia la masa de los (6) por un factor 1,7.
- No he seguido la materia que solo siente Sp(8) ni los neutros, y no he calculado a qué energía se hace fuerte Sp(8).
- Los escalares visibles se suponen pesados. Su masa a un lazo no está calculada.
- Que D17 sea el único se refiere a las 25 clases de contenido de un solo bloque visible, con una cuerda representante de cada una.
- La regla corregida solo se ha vuelto a pasar por las 63 clases de contenido de build-deep: cambia lo ligero en 32 y los up en 8, y el reparto del máximo de up por Higgs queda igual. *Los informes anteriores que usan la misma regla (string 17, build-wr) están sin repasar.* `build_planefam.py` tiene la misma omisión en su lista de términos cúbicos.

## 5. Fichas propuestas (en inglés, para el registro)

| ID | Título | Estado |
|---|---|---|
| R17582 | Correction: three-field terms inside one class w, wt or wtt violate right-moving momentum; the rule of build-nosusytop admitted them (252 of 8,830 terms in three strings) | numerical |
| R17583 | With one scalar or three a fermion mass can conserve right-moving momentum, with two it cannot | symbolic |
| R17584 | D16 with the corrected rule keeps one up per Higgs; five light (2,1,2); forces miss by 27 % and 34 % | numerical |
| R17585 | The (2;8) x 2 of D16 have no mass while SU(8) is unbroken, and none up to three scalars with SU(8) broken to Sp(8) | numerical |
| R17586 | SU(8) of D16 grows at 6e11 to 3e13 GeV; the condensate can keep the weak force but leaves light composite weak triplets or charged pairs | heuristic |
| R17587 | Number of SU(4) sextets that closes the one-loop forces as a function of their mass (7 at M_R, 4 at 1e10, 3 at 1e6, 2 at 2e3 GeV, (6,2,2) at 1e15) | numerical |
| R17588 | Sextets carry the other label and do not lower the depth; the lost top of the sister is an accident | numerical |
| R17589 | String D17: no superpartners, no tachyon by depth, three exact families, breaker and mirror, first-order top, all right-handed neutrinos paired at first order | numerical |
| R17590 | D17 with 23 large scalars: SU(4) x SU(2) x SU(2)R x Sp(8) and nothing else; every charged spare is massive up to three scalars except four sextets | numerical |
| R17659 | With the breaker on, D17 has exactly the Standard Model forces and Sp(8), rank 8, no extra U(1); two sextets stay under M_R | numerical |
| R17660 | One-loop forces of D17 meet for four sextets at 3e8 to 2e10 GeV, with M_R 9e11 to 1.4e13 GeV; the sextet mass is fitted | numerical |
| R17661 | D17 is the only one of the 25 contents with a first-order top, spare sextets and no light hidden matter under the weak force | numerical |

R17662 a R17672 quedan libres.

## 6. Siguiente paso exacto

Averiguar si la distancia de 10⁵ a 10⁷ entre los (6) y el resto sale sola. Primero, listar qué ternas de escalares dan masa a los cuatro (6) ligeros y ver si todas llevan un escalar que el potencial deja en cero o cerca de M_R. Si es así, la masa de los (6) queda atada a M_R y las fuerzas pasan de ajuste a prueba. Si no, D17 necesita dos escalas puestas a mano. Aparte, repasar la string 17 con la regla corregida.

**Mapa**

| Modelo | Estado |
|---|---|
| D17 | vivo: cumple todo lo pedido; falta explicar por qué los (6) son ligeros |
| D16 | apartado: dobletes débiles con SU(8) sin masa y fuerzas al 27 % |
| Hermana de D16 con SU(6) oculto | apartado: sin top a primer orden |
| String 17 | abierto: pendiente de repasar con la regla corregida |
| N759 y sus hermanos | en reserva |
