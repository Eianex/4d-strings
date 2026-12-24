# B8CDD4279DA2: paseo por vacíos con el protón protegido

Tarea `a2cubed-b8-walk`, opus-5.5-high (Opus 5.6), 24 de diciembre de 2026. IDs propuestos R7210–R7216. Los criterios se escribieron y subieron antes de calcular; están al final, sin cambios.

## Resultado

**No. En B8CDD4279DA2 no encuentro ningún vacío resuelto con todos los pares extra con masa, y los neutrinos fallan siempre.** *Numerical, un código; «no encontrado» no es «imposible».*

1. **O el segundo par Q o un par L: uno de los dos queda sin masa.** Hay dos familias de vacíos con F = D = 0 (W hasta grado 8) y todas las cargas rotas:
   - **Familia A** (mis puntos de partida): masa para todos los pares L, e y u, pero quedan sin ella un par Q y un par d.
   - **Familia B** (partiendo del conjunto `F_masses` de `local-protected-two`): el segundo par Q sí tiene masa, pero queda sin ella un par L, y casi siempre un par d.
   - De 316 vacíos resueltos desde `F_masses` (solo 23 rompen todas las cargas), 121 dan masa al segundo par Q. En los 316 queda sin masa al menos un par L.
2. **Neutrinos.** El más pesado sale entre 170 eV y 49 GeV; hace falta cerca de 0,1 eV. Aun forzando el paseo a bajarlos, el mínimo es 170 eV, y a cambio el bottom cae a 4·10⁻⁸ del top.
3. **Fuerzas.** Dos lazos con los umbrales de `local-b8-hidden`: el error mediano en 1/α va de 0,9 a 1,9 en la familia A y de 2,4 a 3,1 en la B. El límite era 0,5. Los umbrales cambian el error en 0,1 o menos.
4. **Yukawas.** El electrón y el quark up salen sin masa útil, y el bottom es demasiado ligero (de 4·10⁻⁸ a 2,5·10⁻⁴ del top).
5. **La trialidad bariónica no salva el contenido.** Con todos los campos encendidos y hasta 8 vevs, queda sin masa un par Q y un par d. Hasta 7 vevs son 3 pares d, igual que en `local-protected-two`.

**Veredicto: cierro el contenido** para este método. Lo que sí tiene, el protón protegido por una simetría exacta, no basta.

## Un error que corregí por el camino

Mi primer paseo dio vacíos con **todos** los pares con masa. **Eran falsos.** Aceptaba como resuelto V < 10⁻²⁰, y el criterio escrito pedía 10⁻²⁴.
El segundo par Q tenía entonces una masa de 7·10⁻¹² a 1,3·10⁻¹¹ (unos 10⁷ GeV), del tamaño del fallo de F. Al resolver de verdad (V < 10⁻³⁰) baja a 10⁻²⁶: cero.
Quien use este código debe comparar cada masa pequeña con √V. En la familia B la comprobé: la masa de Q es al menos 80 veces √V, y en varios vacíos con V de 10⁻³² a 10⁻³⁴ sigue ahí.
El mejor vacío del contenido 28 tiene V = 9·10⁻³³, así que no sufre este problema.

También corregí los neutrinos. La Z₃ da carga a los vectores ocultos que se rompen, y cuatro N y cuatro N̄ se van con ellos. Al quitarlos, las masas suben entre 3 y 110 veces.

## Los dos números que decidían

| | familia A (F = 0 resuelta) | familia B (F = 0 resuelta) | hace falta |
|---|---|---|---|
| **segundo par Q** | sin masa hasta 8 vevs (≤ 3·10⁻¹⁴, ruido) | hasta 2·10⁻⁷ en los puntos de partida; 1,1·10⁻⁹ (1,5·10⁹ GeV) en el mejor paseado | que tenga masa |
| orden efectivo de esa masa | – | 11 a 13 en tres paseados; en otros dos la masa cae a 10⁻¹⁶; el primer término permitido tiene 8 vevs (de `local-protected-two`) | cerca de 7 |
| **L H_u N, primer término** | 0 vevs (cúbico) | 0 vevs (cúbico) | unos 14 |
| orden efectivo del más pesado | 4,6 a 6,3; 6,6 a 12 forzándolo | 0,6 a 2,1 | unos 14 |
| neutrino más pesado | 0,9 a 28 MeV; de 170 eV a 0,6 MeV en cuatro paseos forzados | 4 a 49 GeV | 0,05 eV |

Orden efectivo: ln(tamaño) / ln(vev mediano). El vev mediano va de 0,09 a 0,17 en la unidad 1/√α′ = 1,22·10¹⁸ GeV · g_st, con g_st = 1,12.

## Tabla frente al contenido 28

✔ pasa, ~ casi, ✘ falla. Medianas de 12 sorteos de masas que el paseo no vio. A: sorteo 5 de W, el de menor coste. B: sorteo 2, el del segundo par Q más pesado.

| punto | contenido 28, mejor | B8CD, familia A | B8CD, familia B |
|---|---|---|---|
| 1. F = 0 hasta grado 8 | ✔ (del corte) | ✔ (posible efecto del corte) | ✔ V = 10⁻²⁶, cancelación real |
| 2. μ | ~ 8·10¹¹ GeV | ~ 4·10¹⁰ GeV | ✔ 2·10⁹ GeV |
| 3. H_u ligero = el del top | ✔ | ✔ | ✔ |
| 4. pares de color | ✔ | ✘ un Q y un d sin masa | ✔ justo: d más ligero 10⁻¹¹ |
| 5. pares e | ✔ | ✔ | ✔ |
| 6. pares L | ✔ | ✔ | ~ uno sin masa |
| 7. fuerzas, un lazo | ✘ 6,3 | ~ 1,1 | ✘ 2,7 |
| 7. dos lazos, con umbrales | no calculado con estos umbrales | 0,8 a 1,0 | 2,4 a 2,7 |
| 8. protón dim 5 | ✔ por tamaño | ✔ por simetría | ✔ por simetría |
| 9. protón dim 6 y 4 | ~ | ✔ por simetría | ✔ por simetría |
| 10. up | ✔ up/top 3·10⁻⁸ | ✘ up/top 2·10⁻¹³ | ✘ 8·10⁻²¹ |
| 11. bottom/top | ~ 0,59 | ~ 2·10⁻⁴ (rango 3 en 8 de 12) | ✘ 4·10⁻⁵, rango 1–2 |
| 12. leptones | ✔ | ✘ electrón sin masa | ✘ electrón sin masa |
| 13. neutrinos | no se pidió | ✘ 3,7 MeV | ✘ 4 GeV |
| **sin contar 8 y 9** | 7 pasan, 2 casi, 1 falla (sin el 13) | 4 pasan, 3 casi, 4 fallan | 5 pasan, 1 casi, 5 fallan |

En la última fila cuento los puntos 1 a 7 y 10 a 13. Con los criterios escritos («casi» si ninguno falla), los dos son «no». B8CD gana al 28 en el protón y en las fuerzas, y pierde en masas y Yukawas.

**Cinco sorteos de W** en la familia A y cuatro en la B (no paseé el 4: su único punto de partida útil tiene cinco pares sin masa). **Ninguno sirve.** Uno de los paseos de B (sorteo 3) acabó en la familia A.

## Por qué el paseo no arregla lo que falta

- **Los neutrinos y las masas tiran en sentidos contrarios.** L H_u N ya existe sin ningún vev. Bajar ese acoplo exige H_u y N casi sin mezcla, y el paseo lo consigue apagando los mismos vevs que dan masa al bottom. *Argumento físico apoyado en cuatro paseos.*
- **El segundo par Q pide campos que F = 0 apaga.** `local-protected-two` lo ve con programas enteros término a término hasta 7 vevs. Yo lo veo con F resuelta de verdad y con Higgs que son mezclas, que era lo que faltaba por probar.
- **Familia A: cuidado con el corte.** Ningún término de W hasta grado 8 se hace solo con sus vevs. Como en el 28, a grado 9 puede cambiar. En la familia B sí los hay, desde grado 3 en la mayoría.

## Las otras simetrías del mismo contenido

Todos los campos invariantes encendidos, hasta 8 vevs: es una cota para cualquier vacío. *Numerical.*

| clase (caracteres) | campos | sin masa en todo vacío, hasta 8 vevs |
|---|---|---|
| B + L − 2Y (16) | 48 | un par d |
| B + L − 2Y (8) | 52 | dos pares d y dos L |
| **B + L − 2Y (16)** | 54 | nada: la que he usado |
| trialidad bariónica (16) | 44 | un par Q y un par d |

Los 9 singletes netos cargados de la trialidad no pueden tener masa mientras la simetría sea exacta. Son nueve fermiones neutros ligeros de más: pregunta abierta, no fallo. Ahí los N de los neutrinos serían otros, los invariantes.
No hice el paseo con trialidad porque la cota ya deja un quark extra sin masa.

## Límites

- Coeficientes al azar de tamaño 0,5 a 1,5; solo los cúbicos tienen su tamaño exacto. Los de masas y Yukawas no respetan las relaciones de los SU(2) ocultos, salvo lo corregido en los N.
- W hasta grado 8 y masas hasta 8 vevs. No he medido cuánto se mueven los vevs de grado 7 a 8, aunque el criterio lo pedía.
- En las fuerzas, un par sin masa se pone a 1 TeV. Los pares extra ligeros son una pregunta abierta en sí mismos; aquí cuentan porque pesan en el ajuste.
- Los tres vacíos de la familia B con el segundo par Q más claro se quedan en V de 3·10⁻²⁷ a 10⁻²⁶. Cumplen el criterio, pero no bajan más, y su par d más ligero (5·10⁻¹²) está cerca del ruido. En los puntos de partida con V < 10⁻³⁰ ese par d no tiene masa.
- El dilatón y los moduli están fijos. No hay prueba en Lean ni segundo código de este paseo. Las cotas de masa coinciden con las de `local-protected-two`, que usa otro programa.

## Títulos propuestos para el registro

- R7210 `numerical`: In B8CDD4279DA2 with exact Z3 B+L-2Y, no solved vacuum (F = D = 0, W to degree 8, five draws) gives mass to all extra pairs; either one Q and one d pair or one L pair stays massless
- R7211 `numerical`: From the set F_masses, real F = D = 0 vacua give mass to the second Q pair (up to 2e-7 in string units), always with at least one massless L pair (316 vacua)
- R7212 `numerical`: The Dirac neutrinos of B8CDD4279DA2 come out between 170 eV and 49 GeV in all solved vacua; the coupling L H_u N is cubic
- R7213 `numerical`: Two-loop force misses of the solved vacua of B8CDD4279DA2 with its string thresholds: 0.9 to 1.9 (one Q pair massless) and 2.4 to 3.1 (one L pair massless) in 1/alpha
- R7214 `numerical`: Mass bounds with all invariant fields on, up to eight vevs, for the four classes of B+L-2Y and baryon triality of B8CDD4279DA2
- R7215 `numerical`: Vacua accepted at V < 1e-20 give false masses of size sqrt(V); masses must be compared with sqrt(V)
- R7216 `symbolic`: Broken hidden vectors with Z3 charge remove as many N as Nbar; neutrino masses need that projection

## Siguiente paso

Cerrar B8CDD4279DA2 y no gastar más paseos aquí. Para el próximo contenido, antes de andar: (1) buscar una simetría exacta del protón en la que L H_u N no sea cúbico y sus primeros términos lleguen tarde, cerca de 14 vevs;
(2) pasar la cota con todos los campos encendidos; (3) exigir V < 10⁻³⁰ desde el principio.

## Cómo repetirlo

`agents/opus-5.5-high/scripts/a2cubed_b8_walk.py`, con `PYTHONPATH=src:agents/opus-5.5-high/scripts`. Modos: `classes`, `adopt`, `table`, `bound`, `walk`, `fromset`, `polish`, `loops`. Tablas: 5 minutos cada una, menos de 4 GB. `B8_NU=2.5` da los paseos forzados.
`B8_GOOD=1e-20` recupera la tolerancia mala; esos paseos se hicieron además antes de quitar los N comidos. Vacíos: `data/a2cubed_b8_walk_vacua.json`. Caracteres: `data/a2cubed_b8_walk_characters.json`.
Comprobado: ruff en el programa. No se han lanzado pytest ni Lean.

# Criterios, escritos antes de calcular

**Entrada.** Contenido B8CDD4279DA2 (17 pares extra: 3 e, 6 L, 5 d, 2 Q, 1 u). Campos y conjuntos de `a2cubed-filters` @ e195485e. Solo conjuntos que conservan la Z₃ exacta B + L − 2Y.
**Reparto.** El programa entero exacto es de `local-protected-two`; umbrales de cuerda y fuerzas ocultas, de `local-b8-hidden`. Aquí solo el paseo numérico.
**Avisos ya conocidos** (de esas ramas, no míos): solo una clase de Z₃ (16 caracteres) puede dar masa a todos los pares con seis vevs; con F = 0 término a término un par Q queda sin masa hasta seis vevs; μ está permitido.

**Método.** El de `a2cubed-28-joint`: F = D = 0 en todos los campos neutros invariantes, W hasta grado 8 (tope por memoria), y paseo por las direcciones planas. Unidad de los vevs: 1/√α′ = 1,22·10¹⁸ GeV · g_st, con g_st = 1,12.
**Vacío resuelto:** V < 10⁻²⁴, |v| ≤ 0,3 («casi» hasta 0,4), rango de cargas completo.

**Trece puntos.** Los doce del contenido 28 con los mismos umbrales, más los neutrinos. Medianas sobre sorteos de masas que el paseo no ve.

| punto | pasa si | casi |
|---|---|---|
| 1. F | F = 0 hasta grado 8 | hasta 6 o 7 |
| 2. μ del H_u ligero | ≤ 10¹⁰ GeV | ≤ 10¹² GeV |
| 3. H_u ligero | peso ≥ 0,9 en los H_u con acoplo cúbico Q u H_u | ≥ 0,3 |
| 4. pares de color (5 d, 2 Q, 1 u) | los 8 con masa (> 10⁻¹² en la unidad) | 7 |
| 5. pares e | los 3 | 2 |
| 6. pares L y Higgs extra | los 6 | 5 |
| 7. fuerzas, fallo en 1/α, m_S libre de 2,5 TeV a 10¹² GeV | ≤ 0,5 | ≤ 1,5 |
| 8. protón, dimensión 5 | la Z₃ exacta prohíbe Q Q Q L y u u d e | – |
| 9. protón, dimensión 6 (escalares) y 4 | la Z₃ los prohíbe | – |
| 10. up | rango 3; charm/top ≤ 0,03; up/top ≤ 10⁻³ | rango 3 |
| 11. down | rango 3; bottom/top entre 10⁻³ y 0,1 | rango 3 |
| 12. leptones | rango 3; tau/bottom entre 0,1 y 10 | rango 3 |
| 13. neutrinos | el más pesado entre 0,03 y 0,5 eV y al menos dos con masa | el más pesado ≤ 50 eV |

- En el 28, μ se juzgó por tamaño con el mismo umbral, pero elegido después. Aquí está fijado antes.
- Los puntos 8 y 9 salen gratis por simetría. La comparación con el 28 se da también sin ellos.
- **Neutrinos.** La Z₃ obliga a tres N sin masa de Majorana. La masa es de Dirac: 174 GeV por el valor singular de L H_u N, con los L, H_u y N ligeros después de integrar los pesados. Se da también el orden efectivo, ln y / ln(vev mediano).
  Si no hay ningún término hasta 8 vevs, solo hay una cota superior por orden y el punto queda «abierto».
- **Fuerzas.** Un lazo con el desplazamiento de dos lazos en la búsqueda; comprobación a dos lazos del vacío final. Sin umbrales de cuerda.
- **Respuesta.** «Sí» si pasan los trece; «casi» si ninguno falla y pasan al menos nueve sin contar 8 y 9; si no, «no».
- **Final:** al menos cinco sorteos de W. Se dice cuántos sirven.
- **Estabilidad.** Se da el grado del primer término de W hecho con los vevs encendidos y cuánto se mueven los vevs de grado 7 a 8. Si el primer término tiene grado 9, el vacío es del corte, como en el 28.
- **Si los neutrinos fallan en todos los vacíos:** se prueban los 16 caracteres planos de trialidad bariónica del mismo contenido, con sus 9 singletes netos.
- «No encontrado» no es «imposible».
