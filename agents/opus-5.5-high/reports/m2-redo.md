# M2 rehecho con los ceros exactos

> **Nota de integración (26 de diciembre de 2026).** La diferencia entre 8,08 y 3,3 a 4,2 en las fuerzas viene sobre todo del suelo de m_S por el protón de dimensión 5 (R8068, `goldstone-review.md`).

Tarea `m2-redo`, `opus-5.5-high` (Opus 5.6), 26 de diciembre de 2026. IDs propuestos R8040 a R8049 (solo propuestas). M2 = 0D0A9B9832EE, carácter 41.
Un solo código para los ceros y los valores; las masas repiten y corrigen las de `local-real-w` y `local-real-w-second`.

# Resultado

**El vacío guardado de M2 sigue en pie hasta grado 8 con los 54 ceros puestos: los mismos 32 vevs, a un 3,5 % del punto viejo, V = 1,7e-63. Ya no cuelga de ningún sorteo: de los coeficientes de W que entran en F = 0
solo queda uno sin conocer, y lo absorbe un vev. Puntuación: 7 elegidos contra 7 a 9 reproducidas de 13; antes 8 a 9. A grado 9 no sigue en general, y eso le quita el sitio de vacío de la teoría.**

Lo que falla o cambia, primero:

1. **Grado 9.** Aparecen los primeros términos de W con todos los campos encendidos: 13·34·43·72·73 × (α a² + β ab + γ b²), con a = ⟨66 75⟩ y b = ⟨52 53⟩. La regla no anula ninguno. Si los tres coeficientes son
   generales hace falta a = b = 0, y entonces **el bottom, el tau, el charm y el μ quedan sin masa**. Los vacíos con a = b = 0 existen (24 y 20 vevs, certificados). El punto con 32 vevs es un vacío del W cortado a grado 8.
2. **El charm sale peor.** Lo daba un solo coeficiente de grado 5, y su integral es compatible con cero: |μ|/Λ² = 0,0013 ± 0,0008, cuando los demás de grado 5 valen de 0,40 a 0,89. Sin él, charm/top pasa de 0,01–0,18 a **1e-4–4e-3**.
3. **Los dos códigos viejos tenían el mismo error, cada uno en un sitio:** un complejo conjugado de más al quitar los Goldstone. Ahí estaba toda la duda de los neutros (punto 4).
4. **Neutrinos: los tres quedan por debajo de 3e-5 eV** en los ocho sorteos. El acoplo de Dirac de 0,01 a 2,7 GeV del segundo código no existe.

Lo que mejora: W tiene 52 coeficientes que las reglas no fijan en vez de 74, y 5 de ellos ya tienen valor: quedan 47; siete de las trece comprobaciones ya no dependen de ningún sorteo; las masas del triplete débil y del octeto y casi todas las de las parejas extra son números exactos.

## 1. La tabla de W (R8040) — *simbólico, un solo código*

Los 459 monomios de grado 3 a 8. Regla de `coefficient_rule_pictures` para cero o dos campos twist y sumas de niveles para cuatro. «Sin conocer» = dimensión que dejan los ceros en los invariantes ocultos.

| grado | monomios | invariantes | cero | sin conocer antes | sin conocer ahora |
|---|---|---|---|---|---|
| 3 | 6 | 4 | 0 | 0 | 0 |
| 4 | 28 | 17 | 3 (exactos) | 0 | 0 |
| 5 | 0 | – | – | – | – |
| 6 | 74 | 32 | 52 | 12 | 10, de ellos 5 con valor (abajo) |
| 7 | 252 | 82 | 204 | 32 | 18 |
| 8 | 99 | 39 | 26 | 30 | 24 |
| total | 459 | 174 | 282 + 3 | 74 | **52** (47 sin valor) |

Los 228 ceros viejos salen todos otra vez y los nuevos son exactamente 54 (4, 36 y 14 por grado). Ningún monomio más se anula por invariancia gauge.

**Valores de grado 6 que entran en F = 0**, en unidades de Λ³ (Λ = 2,23526):

| producto | valor | cómo |
|---|---|---|
| 13·26·31·52·74·77 | r₀/2, r₀/2 y r₀, con r₀ = 0,5053047 (el número de grado 5 de M1) | forma cerrada, tres repartos iguales a 1e-13 |
| 9·13·46·52·74·77 | r₀/2 | forma cerrada, tres repartos |
| 6·13·46·52·73·77 | 2^(−5/3) = 0,31498 | integral, dos repartos: μ = −3,511 ± 0,007 y −3,523 ± 0,006 frente a −3,518. La forma cerrada es *conjetura* |
| 7·13·44·52·74·77 | 2^(−5/3) − r₀/2 = 0,0623 | relación punto a punto entre los tres integrandos; *numérico* |

La forma cerrada es nueva y corta: un punto con tres vecinos se integra exactamente (estrella-triángulo) y quedan los cinco puntos de grado 5.
Los signos también salen de la cuenta: 13·26·… va con signo contrario al de los otros tres. Hay cuatro casos de signos que ninguna redefinición de campos quita; se han probado todos.

## 2. El vacío (R8041, R8042) — *numérico, V con 90 cifras*

| caso | vevs | V | distancia al punto viejo | según el criterio |
|---|---|---|---|---|
| **signos calculados, ley A** | 32, los mismos | 1,7e-63 | 0,035 | **sigue** |
| **signos calculados, ley C** | 32, los mismos | 1,7e-60 | 0,035 | **sigue** |
| otros tres casos de signos | 32, los mismos | 6e-66 a 2e-65 | 0,086 a 0,088 | sigue |
| el cuarto (igual al calculado salvo los signos de 13 y 6.1), por otro camino | 29: se apagan 7.0, 69.0, 82.1 | 5e-66 | 0,084 | se mueve (el camino toca un borde) |

La última fila y la primera tienen el mismo W salvo redefiniciones: son dos puntos de la misma familia plana. F está por debajo de 1e-33 de sus términos; el grupo que queda es exactamente el del Modelo Estándar; 20 direcciones planas, como antes.
El punto viejo, puesto tal cual en el W nuevo, da V = 4e-5: hubo que moverlo.

Los otros cuatro puntos guardados (líneas del mismo archivo) también continúan: línea 1 (24 vevs, distancia 0,009, **todos** los coeficientes de F conocidos), línea 2 (0,080), línea 3 (31 vevs, 0,103: se mueve, por poco) y línea 5 (se mueve a 27 vevs, 0,30, y depende de nueve coeficientes sin conocer). Se siguieron con un solo caso de signos.

**Por qué no depende del sorteo.** En el soporte hay seis ecuaciones F (3.0, 10.0, 26.1, 26.2, 44.2, 46.0) y dF/dφ tiene rango 6, el máximo, en los siete puntos de 31 o 32 vevs mirados; con 24 vevs son cuatro ecuaciones y rango 4. Como cubre todas las
ecuaciones, cualquier cambio pequeño de cualquier coeficiente se compensa moviendo los vevs. El único que falta, 44·52·72·73·74·77·82 (grado 7, cuatro twist), entra solo en F(44.2) = 74·69.0 + …, y 69.0 lo absorbe entero, sea cual sea su valor.

### A grado 9

- Con los 32 vevs hay 10 monomios de grado 9 con todo encendido, los tres productos de arriba, todos con dos twist; ninguno se anula por las reglas (se probó cada uno). A grado 10 hay dos más.
- Dan dW = 0 solo si a = b = 0, salvo que la forma α a² + β ab + γ b² sea degenerada. No es un término pequeño: con r = 1 da 3,5e-3 en F, frente a 0,02 de los cúbicos.
- Al exigir a = b = 0, D = 0 obliga a apagar 53, 66, 67, 69 y 77. Desde el punto 7,1 queda un vacío de **24 vevs** (V = 2,5e-116, 14 direcciones planas, distancia 0,28). F ahí usa solo cúbicos y no hay
  **ningún** monomio de W con todo encendido hasta grado 12. Desde el punto de la línea 1 quedan 20 vevs (V = 1,2e-115). Hasta grado 12 las ecuaciones de los campos encendidos se cumplen solas; las de los apagados por encima de 8 no se han contado.
- En los dos: masa solo para el top; bottom, tau, charm y μ exactamente cero a este orden, y una pareja extra más sin masa (en el de 20, dos, y también el triplete débil y el octeto). Es mejor vacío y peor modelo.

## 3. Las trece comprobaciones (R8043, R8044) — *numérico, 50 cifras*

Punto con los signos calculados. Cuatro sorteos con la ley A (la de la base) y cuatro con la C, que pone el módulo entre 1/8 y 1 de Λ^(k−3), lo que se ve en los valores conocidos. **Desviación:** la C sustituye a la B, que da coeficientes demasiado pequeños.
A los 408 productos de más de grado 4 que entran en masas y Yukawas se les ha aplicado por primera vez la regla: 336 monomios nulos nuevos, y valor exacto para 93 monomios de 32 productos de grado 5 y 6 (`data/m2_redo_values.json`).
Los de grado 5 valen 2^(−4/3), 1/2, 0,56123 o 0,89090 veces Λ². Los signos dentro de cada producto son los que pide la simetría oculta, en todos.

| # | comprobación | estado | número |
|---|---|---|---|
| 1 | tres familias y el grupo | garantizada | exacto |
| 2 | cargas enteras | garantizada | exacto |
| 3 | Higgs ligero | garantizada **eligiendo μ** | μ ∝ b·(γ'b + β'a): el término a² es cero por la regla, así que μ = 0 en b = 0. Sin ajustar, 7e12 a 4e15 GeV |
| 4, 5 | fuerzas | no salen en ningún sorteo | error 8,08 en los ocho; las masas que lo fijan son casi todas exactas |
| 6 | protón, dimensión 5 | garantizada | pide m_S ≥ 3e10 GeV, por un cuártico exacto |
| 7 | protón, dimensión 6 | garantizada | ningún vector roto con color |
| 8 | parejas extra | garantizada **eligiendo 3 masas** | un u, un d y un e sin masa hasta grado 8 |
| 9 | top | garantizada | 0,7071, cúbico exacto |
| 10 | tres Yukawas up | **prohibida** hasta grado 8 | el tercero es cero; charm/top 1e-4 a 4e-3 |
| 11 | bottom/top | depende | 8e-4 a 0,13; pasa en 4 de 8 |
| 12 | tau/bottom | depende | 2e-4 a 0,42; pasa en 5 de 8 |
| 13 | neutrinos | no salen en ningún sorteo | el más pesado, 5e-7 a 3e-5 eV; hace falta 0,03 a 0,5 |

**Recuento: 7 elegidos (3 masas de parejas, μ y 3 comunes) contra 7 fijas más 0 a 2 según el sorteo.** En los ocho: 8, 8, 7, 8 (ley A) y 8, 8, 9, 9 (ley C).
Strange, down, muon y electrón son cero exacto a este orden (rango 1 abajo y en leptones). Quien dependía del sorteo antes y ya no: triplete débil y octeto (0,01730 M_s los dos), Q (0,152), d (0,431 y 0,152), e (0,272, 0,201, 0,493, 0,238), L (0,189 y 0,106).

**El punto guardado de 24 vevs (línea 1)**, sin ningún coeficiente desconocido en F hasta grado 8: μ = 0 sin ajustar nada, bottom/top 0,0012 a 0,0042, tau/bottom 0,13 a 2,2, charm/top 0,016 a 0,042. Nueve de trece en los cuatro sorteos.
A cambio, dos e, el triplete débil y el octeto quedan también sin masa: diez elegidos, contando μ, contra nueve. Tampoco pasa a grado 9 con α ≠ 0 (a = 0,0016, b = 0).

## 4. La duda de los neutros, cerrada (R8045) — *numérico*

Una matriz de masas M cumple M g = 0 en la dirección g de cada Goldstone. Para quitarla hay que restringir M al complemento de g, no al de su conjugado. Con vevs reales da igual; aquí son complejos.

| programa | dónde | efecto | comprobado |
|---|---|---|---|
| primer código, `real_w_point.blocks` y `allorders_point.recount` | bloques de parejas | el bloque e impar daba 0,238 y 0,208. **Bien: 0,493 y 0,238**, lo del segundo código | poniendo el conjugado salen sus números: 0,2373 y 0,2076 |
| segundo código, `real_w_second_masses.py`, `pn.conj()` | acoplo L H_u N | inventaba masas de Dirac de 0,014 a 2,6 GeV. **Bien: cero (1e-16 GeV)** | poniendo el conjugado salen de 0,07 a 1,1 GeV |
| primer código, diagonal de N N sin el factor 2 | cuenta de N sin masa | daba 11. **Bien: 12 = 5 Goldstone + 7 de verdad** | sin el factor 2 salen 11 |

La cuenta final es una sola matriz de 56 × 56: 5 dobletes L, 2 parejas H, 43 singletes impares y 6 gauginos. |M g| = 3e-18. Los 7 N sin masa no se acoplan a los dobletes ligeros: son siete fermiones neutros estériles, una pregunta abierta.
El mismo conjugado aparece, por búsqueda de texto, en `e62f_set_full.py`, `a2cubed_alist_walk.py`, `b565_top_rule_true.py`, `hidden_invariants_check.py` y `su3_551d_walk.py`. No los he revisado; allí donde los vevs sean complejos, las masas de los bloques con Goldstone están por rehacer. Los rangos no cambiaron en M2.

## 5. Qué coeficientes mandan (R8046) — *numérico*

Tamaño en el estado ligero con r = 1. Quedan muy pocos: en el μ dos, en el bottom dos, en el tau uno.

| qué fija | producto (grado, twist) | tamaño con r = 1 | ¿se llega? |
|---|---|---|---|
| si el vacío existe | α, β, γ de 13·34·43·72·73·{66 75, 52 53}² (9, 2) | 3,5e-3 en F | no: ningún reparto converge |
| bottom | 13·43·50·59·64·{52 53} y ·{66 75} (7, 2) | 0,092 y 0,033 | no |
| μ | 5·13·43·64·{52 53}² y ·{52 53}{66 75} (8, 2) | 1,8e-3 y 2,5e-3 M_s | no |
| tau | 13²·34·43·64·67·74·85 (8, 4) | 0,032 | no hay método con cuatro twist |
| charm | 5·9·37·52·53·71·72 (7, 0) | 0,020 | casi: la estrella-triángulo deja 7 puntos y hacen falta 5 |

La regla λ y la estrella-triángulo no llegan a los de dos twist porque su integrando vive en la hoja doble; el Monte Carlo diverge por poco (margen −1/3). Una sola identidad para la hoja doble abriría a la vez el bottom, el μ y α, β, γ: los tres llevan 13·43 y los mismos dos invariantes.

## Qué se ha calculado y qué se ha supuesto

Calculado: todo lo de arriba, con `scripts/m2_redo_*.py`; datos en `data/m2_redo_*`. Supuesto: la amplitud de `real_w` y sus cuárticos (9 cifras); la definición de μ por la métrica plana; m_S, tan β y la constante común, como en la base.
Los coeficientes de grado 7 y 8 sin conocer que W o las masas usan son sorteados.

Límites:
- La serie en vevs crece 2,5 por campo; con el vev mayor en 0,49 los grados altos no son pequeños. «Sin masa hasta grado 8» no es «sin masa».
- El cero del coeficiente del charm es una cota (0,003), no una prueba.
- El rango se ha calculado con el W entero a grado 8, no grado por grado de 4 a 7 como decía el criterio 4. A grado 9 solo se han mirado los monomios con todo encendido, no los 13 de campos apagados.
- Las fuerzas dan 8,08 con el programa del primer código; el segundo daba 3,3 a 4,2 en el punto viejo. Fallan en los dos; la diferencia no se ha buscado.
- El vacío con más campos encendidos (`generic-count` lo da posible a grado 9 con los 49) no se ha buscado aquí.

## Títulos propuestos para el registro

- R8040 (symbolic): W of 0D0A9B9832EE, character 41, to degree 8 with every known zero: 52 unknown coefficients, down from 74; 228 older zeros found again and 54 new.
- R8041 (numerical): The stored vacuum of 0D0A9B9832EE continues with the 54 zeros and the degree 6 values: same 32 vevs, distance 0.035, V = 1.7e-63 to degree 8.
- R8042 (numerical): At that vacuum dF/dphi has full rank; only one unknown coefficient enters F = 0 to degree 8 and one vev absorbs it.
- R8043 (numerical): Thirteen checks at that vacuum: seven independent of the unknown coefficients, two dependent, four failed; 7 chosen against 7 to 9.
- R8044 (numerical): The degree 5 coupling that gave the charm mass of 0D0A9B9832EE is compatible with zero (0.0013 +- 0.0008 in units of Lambda squared).
- R8045 (numerical): The disagreement in the neutral sector and the odd e block came from a conjugated Goldstone direction in both programs and a missing factor 2; seven massless sterile singlets, neutrinos below 3e-5 eV.
- R8046 (numerical): mu, bottom and tau of 0D0A9B9832EE depend on two, two and one unknown coefficients; mu vanishes when one hidden invariant does.
- R8047 (symbolic): One star-triangle step reduces degree 6 coefficients with a three-neighbour point to the degree 5 closed form; exact values for the products of 0D0A9B9832EE in data/m2_redo_values.json.
- R8048 (numerical): For generic degree 9 coefficients the 32-vev vacuum is lost; vacua with 24 and 20 vevs survive, with massless bottom, tau, charm and mu.
- R8049: libre.

## Siguiente paso exacto

Hallar α, β y γ, o al menos si 4αγ = β². Camino: llevar la estrella-triángulo a la hoja doble (`coefficient_rule.exact_cover` ya lo hace con un punto) y probarla primero en el charm de grado 5, donde debe dar cero, y en 13·43·50·59·64·{66 75} de grado 7.
Si la forma es degenerada y su raíz es la combinación que ya fija F(44.2), los 32 vevs sobreviven a grado 9 con bottom, tau y μ. Si no, M2 se queda en el vacío de 24 vevs. *Idea sin comprobar.*

**Mapa:** M2, **candidato**: vacío certificado hasta grado 8 sin depender de sorteos, 7 elegidos contra 7 a 9 de 13; le falta pasar el grado 9.

---

## Criterios (fijados antes de calcular)

Leído antes: `RULES.md`, los informes `coefficient-rule`, `local-real-w`, `local-real-w-second` y los criterios de `generic-count`, sus programas y #857.
**Visto antes:** los registros provisionales de `generic-count` en `/tmp` para M2 (con todos los coeficientes libres, los cinco puntos guardados se resuelven hasta grado 8 y ninguno a grado 9). Cálculo propio: nada.
Λ = 2,23526. «Coeficiente desconocido» = dimensión del espacio de coeficientes que queda, no número de monomios.

1. **Tabla de W.** Grados 3 a 8, los 459 monomios. Cada uno: exacto, cero (con qué regla), o sin conocer. Los ceros se imponen sobre los campos de la amplitud (60, 61 y 62 son combinaciones) como ecuaciones
   lineales sobre los coeficientes de los invariantes ocultos. Se da, por grado: monomios, invariantes, incógnitas antes y después. Comprobación: 54 ceros nuevos y ningún coeficiente exacto anulado.
   Los del término constante solo cuentan como candidatos.
2. **Grado 6.** Se intenta el valor de cada incógnita que quede (forma cerrada; si no, integral con dos semillas en dos repartos). Entra como conocido si hay forma cerrada o si el error es < 2 %.
   El signo de cada uno solo cuenta como libre si ninguna redefinición de signos de los campos lo absorbe; si es libre, se prueban los dos.
3. **¿Sigue el vacío 7,1 (línea 4 del archivo guardado)?** Mismo sorteo para lo que queda, camino en los coeficientes y certificado con 60 cifras o más. *Sigue*: V < 1e-50, cada F y D < 1e-30 de sus términos, mismos 32 vevs,
   distancia < 0,1. *Se mueve*: distancia mayor u otro soporte. *Muere*: no llega; se dice la ecuación que lo impide.
4. **Argumento de rango, sin depender del sorteo.** Coeficientes exactos fijos, los desconocidos libres. En un cero general del soporte, hay solución para un abierto denso de los coeficientes si y solo si la imagen de dF/dφ
   contiene la de dF/da. Dos puntos distintos deben dar el mismo rango. Lo mismo en los soportes de los otros cuatro puntos guardados. Se da a cada grado de 4 a 8, y si se puede a 9 con sus coeficientes todos libres.
   Un cero a grado 8 que no sigue a grado 9 se dice como tal: es un vacío del W cortado, no de la teoría.
5. **Las trece comprobaciones**, umbrales de `local-wide2-chosen` sin tocar. Cada una: *garantizada* (igual para todo valor general de lo que queda, por reglas, exactos o rango), *prohibida* o *depende*.
   Masas con los Goldstone fuera y 50 cifras, «sin masa» por debajo de 1e-30 del mayor. Si depende, el intervalo en a lo sumo ocho sorteos (cuatro por ley), sin escoger; se dice de qué coeficientes.
6. **Neutros.** Las dos cuentas (11 sin masa de Majorana y neutrinos < 1e-5 eV; frente a acoplos de Dirac de 0,01 a 2,7 GeV) se rehacen en una sola matriz con gauginos incluidos, así los Goldstone se quitan solos.
   Cerrado si se halla el término exacto que falta o sobra en uno de los dos programas. Si no, se dice dónde quedó.
7. **Qué incógnitas pesan más.** Derivada de lo que puntúa respecto a cada una, en unidades de Λ^(k−3). Para las cinco primeras: si la regla o una integral llegan.
8. **Recuento final:** elegidos contra reproducidos, con lo que depende dicho aparte. Con el resultado se propone estado para el mapa.

Un proceso, `nice -n 10`, 2,5 GB, cinco horas. Sin búsqueda de sorteos favorables.
