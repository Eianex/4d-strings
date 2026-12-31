# build-unit: the extra unit of colour was SO(10), and what SO(10) swallows

- **Built**: the full account of the E6 strings (5,1) and (5,2): their visible force is a whole SO(10), and its breaking swallows two pairs of quark doublets and one pair of triplets. No string passes everything: no label, M75 stays free.
- **What it changes**: the extra unit of colour does not exist. The rule asks b2 − b3 = 2 everywhere, and the content that joins the forces (4 d, 2 Q, 1 doublet) needs the bridge. The E6 places cannot carry it: after the breaking they have one free Q̄, not two. All 96 places leave the list for this content.
- **New / check**: new are the swallowed pairs, the corrected count and the closing of the door. The equality of the anomaly in ten strings is a check. **R18184 and R18185, proposed in build-rule3, are withdrawn.**

## Para el propietario

**Paso 1. La sorpresa.** En las cuerdas de E6, el color parecía romper la regla de orden tres una unidad más que las otras fuerzas. Si eso fuera real, la regla dejaría unir las fuerzas sin ayuda.

**Paso 2. Qué era.** En esas cuerdas el color y la fuerza débil no están sueltos: los dos viven dentro de una fuerza más grande, SO(10). SO(10) tiene 45 bosones. Los nuestros son 8 de color y 3 de la débil. Yo había contado solo los compañeros de los nuestros. Al contar también los demás, las cuatro fuerzas dan el mismo número en las ocho cuerdas de E6 que he mirado:

- color 12, débil 12, SO(8) 12, SU(8) 12 (en una de ellas).

*La unidad de más era un olvido mío.*

**Paso 3. Qué enseña el olvido.** Para llegar a nuestro mundo, SO(10) tiene que romperse. Los bosones que sobran se hacen pesados, y para eso cada uno se come una partícula. Es lo mismo que hacen W y Z con el campo de Higgs. Se comen:

- 2 parejas de dobletes de quarks, Q con Q̄;
- 1 pareja de tripletes de carga 1/3;
- 2 parejas neutras.

**Paso 4. La cuenta que decide.** El contenido que une las fuerzas necesita dos parejas nuevas Q con Q̄. La cuerda trae tres Q̄. SO(10) se come dos:

- 3 − 2 = 1.

Queda una y hacen falta dos. Pasa lo mismo en las 96 cuerdas de esta lista.

**Paso 5. ¿Y con una sola?** Con una Q la regla pide b₂ − b₃ = 2, y entonces las fuerzas fallan por 1,9 unidades o más. Con el puente se llega a 3 y el fallo baja a 0,6 en el mejor caso ideal. En las cuerdas con SU(8) limpia el mejor caso real falla por 4,4.

**Paso 6. Qué hago con esto.** Las cuerdas de E6 salen de la lista para este contenido. La cuerda buena tiene que cumplir una de dos: dos Q̄ con color y débil ya separados, o cuatro Q̄ si nacen dentro de un SO(10).

## 1. The unit

**Counted again** [numerical, whole numbers; `build_unit.py unit`]. 2A = sum over the matter of index × (number − W/2) + C × W. Before, C = 3 for colour and 2 for the weak force. In the E6 places the block that holds both is SO(10), with C = 8.

| string | visible block | height in D4, 2A modulo 36: colour, weak, SO(8), hidden SU(8) or SU(9) |
|---|---|---|
| (5,1) 8,5,5,0,3 | SO(10) | 12, 12, 12, 12 |
| (5,1) 3,5,5,0,0 | SO(10) | 24, 24, 24, 24 |
| (5,1) 3,5,5,1,0 | SO(10) | 12, 12, 12, 12 |
| (5,1) 3,5,1,1,0 and 3,5,1,0,0 | SO(10) | 0, 0, 0, 0 |
| (5,2) 2,5,4,1,3 and 9,5,7,0,0 | SO(10) | 12, 12, 12, 12 |
| (5,2) 2,5,4,0,3 | SO(10) | 24, 24, 24, 24 |
| (9,1) 8,5,4,0,9 | SU(3), SU(2) | 0, 0, 0, 0 |
| (9,1) 13,5,5,1,9 | SU(3), SU(2) | 24, 24, 24, 24 |

The height in A2 agrees too in all ten. No triplet is missing from the spectrum.

**Why exactly one unit** [symbolic]. 8 − 3 = 5 and 8 − 2 = 6. Modulo three the weak force lost nothing and colour lost 5, which is the same as −1. The rule does not act inside SU(3); the lost gauginos are those of SO(10) outside SU(3) × SU(2).

**Which SO(10)** [numerical]. None of its bosons is the (3,2) of charge −5/6 of the SU(5) of the place. It is the flipped kind: neutral fields in its 16 and its opposite can break it to our forces.

**What remains of points 1 to 3 of build-rule3:**
1. The sum rule b2 − b3 = 2 modulo three holds, now with its hypothesis checked in ten strings.
2. No content of 2520 satisfies it directly and joins the forces.
3. The "direct door" of the E6 mothers closes. 4 d, 2 Q, 1 doublet needs the bridge there too, as in build-bridge and build-six.

## 2. The swallowed pairs

**Content** [numerical]. SO(10) has 40 bosons outside the diagonal and 32 are outside our forces. They are 2 pairs Q, 1 pair of triplets of charge 1/3 and 2 neutral pairs. Each massive boson takes one field and its opposite.

**The rule sees them as light pairs** [symbolic]. The numbers of the two members sum to 0, exactly like a pair at m. A count that looks only at the rule lists them as light, although they weigh as the values that break SO(10). In build-rule3 the best string had "5 d, 2 Q, 2 doublets". The real light content is 4 d, 0 Q, 2 doublets, with b2 − b3 = 2 as the sum rule says.

| | Q | Q̄ | d | d̄ |
|---|---|---|---|---|
| massless in the E6 string | 6 | 3 | 14 | 11 |
| swallowed | 2 | 2 | 1 | 1 |
| free | 4 | **1** | 13 | 10 |

Q and Q̄ were counted in all 96 places, 48 of (5,1) and 48 of (5,2): always 6 and 3, with 2 swallowed [numerical, `every`]. The triplets were counted in eight.

## 3. The places that remained

**Filter by content** [numerical]. The brief asks for two odd Q̄ first. 2,5,4,0,3, 9,5,7,0,0 and 3,5,1,1,0 have one free Q̄. None goes on. The first two have the same colour, weak and hypercharge content as 3,5,5,0,0 and 3,5,5,1,0.

**With one Q at most** [numerical, one loop; `one`, 1134 contents]. Least miss over nine settings:

| Q at m | b2 − b3 = 2 (rule alone) | b2 − b3 = 3 (with the bridge) |
|---|---|---|
| 0 | 4.0 | 2.9 |
| 1 | 1.9 | 0.57 without half charges, 0.71 with SU(4), 1.4 with half charges in the eights |

**The strings with the corrected count** [numerical; `seek`]. 4374 rules in each place, D = 0 for the diagonal charges:

| place | different results | with D = 0 | best miss, doublet pair light by the rule | best with nine masses and the Higgs protected by the rule |
|---|---|---|---|---|
| 8,5,5,0,3 | 112 | 79 | 4.77 (2 d, 1 Q) | 8.1 |
| 3,5,5,0,0 | 206 | 133 | 4.92 (1 d, 1 Q) | 13.9 |
| 3,5,5,1,0 | 158 | 36 | **0.65** (1 d, b2 − b3 = 3) | none below 20 |

The miss 1.48 of build-rule3 is gone: it counted two swallowed Q as light.

**The best two, both in 3,5,5,1,0, neither passes:**
- miss 0.62 with nothing new at m, Higgs light by hand, 7.5 orders lacking in the down masses, no parity;
- miss 0.65 with one d at m and a doublet pair light by the rule, which is not the pair that gives the masses, no parity.

Both have the defects named in build-six2: hidden SU(8) with little push (b = 9), so I do not know whether it confines the half charges, and values of 0.74 of the string size.

**Control** [numerical]. If the values break SO(10), a field with the numbers of each broken boson must exist. In 11 to 228 sets for each place the diagonal test of D = 0 passes but two bosons would need the same single field. In none is the field missing altogether. I read those sets as breaking SO(10) incompletely and left them out [heuristic]. The full D = 0 of SO(10) was not solved.

## Limits

- One loop. The swallowed pairs and their bosons are put at the size of the values. Putting them at the string scale instead moves the misses of 8,5,5,0,3 by about 0.6.
- The rules are of order three with every parity of build-six2; a separate search of rules of order six was not run, because the content filter stops first.
- The bridge appears in the one-loop table, not in the string search.
- F = 0 and proton rates not looked at.
- The free Q̄ was counted in all 96 places; the anomaly, in eight of them.

## Proposed registry titles

- R18188 [numerical] The order-three rule has the same anomaly for all forces in ten strings of the turn (1,2,3)/6 once the whole visible block is counted; replaces R18184 and R18185, withdrawn.
- R18189 [symbolic] A pair swallowed by a broken boson has rule numbers that sum to zero and imitates a pair at m.
- R18260 [numerical] The 96 E6 places of build-six2 have a visible SO(10); its breaking swallows 2 Q and 1 d pairs and leaves one free Q̄ of three.
- R18261 [numerical] With one Q at m and b2 − b3 = 2 the forces miss by 1.9 or more (one loop).
- R18262 [numerical] The corrected count gives misses of 4.8, 4.9 and 0.65 in the three types; none has nine masses with a protected Higgs below 8.

## Exact next step

Pass this filter to every stored string before any search: free Q̄ = Q̄ − (Q̄ swallowed by the visible block) ≥ 2. For SO(10) that means four Q̄ in the string, for flipped SU(5) three, for separate colour and weak force two. build-anti counts antifamilies now and can apply it in the same pass. If one string has it, run the rule of order six with the bridge on that one.
