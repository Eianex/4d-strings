# build-cube: three equal forces that run together

1. Built: two strings of the E6 mother that keep SU(3) colour × SU(3) left × SU(3) right down to M3, with exactly three 27, all neutral fields singlets of the three forces, D = 0. (21,14,5,0,17) has a top with one neutral field. No label: the hidden force does not give the scale that the meeting asks.
2. What it changes: the three forces break at the mass of the superpartners, M3 = m, and need three light pairs of Higgs doublets, the ones the three 27 bring. They meet at 7e13 GeV with a miss of 0.4. The loose charges no longer enter the meeting.
3. New here: M3 = m from the one-handed neutrals, the action of the exchange on the three relative phases, the size of hidden force this asks. Check of known things: six doublets meet near 1e14 GeV.

## Para el propietario, por pasos

**Paso 1. La idea.** Cada fuerza tiene una intensidad α que cambia con la energía. Trabajo con su inversa, 1/α, porque cambia en línea recta con el logaritmo de la energía. En nuestras cuerdas anteriores, partículas de carga en tercios cambiaban las tres rectas de forma distinta y las fuerzas no se encontraban. Aquí las tres fuerzas son iguales desde la cuerda hasta una energía M3: SU(3) de color, SU(3) izquierda y SU(3) derecha. Todo lo que hay por encima de M3 pesa lo mismo en las tres. Solo hay que comprobar que se encuentran en M3. (Contado por código.)

**Paso 2. Qué rompe las tres fuerzas iguales.** Las tres familias traen dos clases de partículas neutras, S y ν^c. Para encenderlas sin gastar energía haría falta su pareja de carga opuesta, y en estas cuerdas no está. Encenderlas cuesta energía, y solo la pagan las masas de los supercompañeros, m. El resultado es M3 ≈ m. (Argumento a mano, con el contenido comprobado por código.)

**Paso 3. Qué energía sale.** Por debajo de M3 queda el Modelo Estándar con sus dobletes de Higgs.

- Con 1 doblete, el fallo es de 1,9 unidades de 1/α.
- Con 3 dobletes, 1,3.
- Con 6 dobletes, 0,4, y el encuentro está en 7 × 10¹³ GeV.

Las tres familias traen justo tres parejas, 3 × 2 = 6 dobletes. El número encaja, pero que las seis sigan ligeras es una elección mía, no una deducción. (Contado por código, a un lazo.)

**Paso 4. El top y el protón.** En la cuerda (21,14,5,0,17) el top recibe su masa con un solo campo neutro. La medida pide que ese campo valga alrededor de la mitad de la escala de la cuerda. El protón pide valores menores, por debajo de unos 0,2 a 0,3. Las dos cosas tiran en sentidos contrarios. En la cuerda hermana (21,46,5,0,32) el término peligroso para el protón no aparece hasta tres campos, pero el top necesita tres campos y queda demasiado ligero. (Términos contados por código; las amplitudes son una estimación.)

**Paso 5. Dónde cae.** La masa m la fija una fuerza oculta que se vuelve fuerte, SO(8). El encuentro pide m = 7 × 10¹³ GeV. En la cuerda del top sale entre 0,01 y 50 GeV. Incluso quitando toda la materia oculta quedaría por debajo de 4 × 10⁹ GeV. Con esa m más baja, las tres fuerzas fallarían en más de 8 unidades. Aquí muere el modelo. (Contado por código.)

**Paso 6. Qué aprendemos.** Con 1/α entre 25 y 35 en la cuerda, la fuerza oculta tendría que ser mucho mayor: SO(16) o E7. He mirado las madres con E7 oculto y una línea que lo deja entero: dan 6 o 12 familias antes de la línea, y ninguna queda en tres familias limpias.

**Paso 7. El intercambio de las tres fuerzas.** Color → izquierda → derecha → color es una operación real de la red. Pero no deja quieta la cuerda: cambia la fase relativa entre el giro y la línea. Manda la cuerda de fase 0 a la 2, la 2 a la 1 y la 1 a la 0. Es una simetría que une tres cuerdas, no una simetría de una sola.

## Calculation

**Meeting [numerical, one loop].** Superpartners at M3, d light doublets: miss 1.85 (d = 1), 1.26 (3), 0.69 (5), 0.42 at 6.9e13 GeV with 1/α = 39 (6), 0.14 (7 or 8). Chosen: that the three pairs stay light. No threshold corrections, two-loop terms or flavour-changing currents looked at.

**M3 = m [by hand; content numerical].** Matter of (21,46,5,0,32): three 27, 17 pairs of (3 + 3̄) of each force, 165 singlets. Of (21,14,5,0,17), where each SU(3) sits in an SU(4): three 27, 14 pairs of each, 267 singlets. There is no opposite 27. The invariant L³ needs Hu Hd S, so S and ν^c alone have no direction with D = 0, and loose triplets have no neutral part. The value is v ~ m / g.

**Top and cubes [numerical, plane-by-plane rule, up to three fields, only singlets of SU(3)³ on].** Families: sector 0, sector 1, sector 4.

| | (21,14,5,0,17) | (21,46,5,0,32) |
|---|---|---|
| Q Q^c L | one field, 6 combinations, all of the two turned families; three fields for the first family | three fields, 9 combinations |
| QQQ, LLL, Q^cQ^cQ^c | two fields, 18 combinations; none with the first family twice | none |
| loose sets with a mass at 1, 2, 3 fields | 8, 4, 2 | 12, 5, 0 |
| matter of the hidden SO(8) | 120 components, 24 of them at 3 fields or more | 24, none with a mass up to 3 fields |

Of the 12 strings with five SU(3), five more were tried: 21,46,5,1,0; 21,46,5,2,0; 21,46,7,0,32; 21,78,5,0,14; 21,78,5,1,17. They have the same counts of couplings. In 21,78,5,2,20 the search finds no SU(3)³ of the E6 that holds ours; the other five were not examined. Of the six with SU(4)³, three give the first column (21,14,5,0,17; 21,14,7,1,32; 21,14,7,2,0); in the other three the search finds no such SU(3)³ either. In one place each of three other classes of the 504 (10,40,1,1,14; 5,46,4,2,14; 19,40,5,0,1) it finds none; the remaining classes were not tried.

So baryon number is not a rule of the string: it holds up to three fields in one, and is broken at two in the other.

**Top and proton [heuristic].** Top coupling at 7e13 GeV about 0.4, so x is about 0.4 to 0.7. Exchange of the triplets D asks y₁y₂ below about 4e-5. With mixing of the first two families the product goes as x² · x³, which asks x below about 0.2; without mixing, x⁴ · x³ or higher, below about 0.3. No lifetime is given, because the string has already failed.

**Hidden force [numerical, same formula as build-pureworld].** M3 = m is imposed at the meeting point.

| case | 1/α at the string, x from 0.001 to 0.3 | m |
|---|---|---|
| (21,14,5,0,17) | 20 to 35 | 0.01 to 50 GeV |
| the same with no hidden matter | 20 to 35 | 8e2 to 3e9 GeV |
| (21,46,5,0,32) | 17 to 35 | 7e1 to 7e4 GeV |
| 17 sets light all the way, no hidden matter | 12 to 15 | 5e11 to 1e13 GeV |

Asked: 4e13 to 7e13 GeV. If m is taken lower, M3 = m is lower too, and the least miss with up to nine doublets is 7.7 at 1e10 GeV and 3.4 at 1e12. With a factor 5 either way in the brake the first three rows do not change their verdict. The last row, an ideal case that no string here gives, would come close with nine doublets.

**Size of hidden force asked [numerical].** C = 13.9, 16.6, 19.2 for 1/α = 25, 30, 35: SO(16) has 14, E7 has 18.
Mothers with E6 and hidden E7 have 6 or 12 net families; those with SO(16) have none (scan of the shifts, output not stored). On four E7 mothers, all lines that keep E7 whole and leave SU(3)³ in the E6: none has exactly three net sets (`big`). Lines that break E7, and forces that are not three SU(3), were not looked at.

**Exchange [numerical].** With an order-three turn of the hidden fourth plane it keeps lattice, turn and line; the spectrum of relative phase 0, 1, 2 goes to that of phase 2, 0, 1, with charges, sector, planes and right momentum equal one by one. Checked on 21,46,5,0,32.

**Dividing by the exchange, in five lines [idea to check].**
1. One string alone is not symmetric, so the phase must first be compensated by another action.
2. Dividing leaves one SU(3) at level three; it cannot hold colour and the weak force at once.
3. The three equal forces would have to be three copies of a larger one, such as SU(5) or E6.
4. At level three there can be adjoint fields, which can be on with D = 0 and break without paying m.
5. S and ν^c stay one-handed, so the last step down to our forces would still need opposites.

## Literature
Abstracts opened, not the texts. hep-ph/0302168: six Higgs doublets meet near 1e14 GeV; gauge interactions of SU(3)³ keep baryon number. hep-ph/0601040: a version with five doublets. hep-ph/0402201: in SO(32) orbifolds, no Higgs sector for SU(3)³ and exotics that spoil the meeting.

## Limits
- One loop. F = 0 was not looked at in any string.
- The masses of the vectors of SU(4)³ → SU(3)³ were not added; they weigh the same in the three forces.
- The mass counts use existence of a product, not its coefficient.
- The hand part was pushed after a first look at the spectrum of one string.
- If m came from something other than this hidden force, the meeting at 7e13 GeV would stand. That would be one more chosen number.
- `top` needs three scripts of the branch build-count74.

## Proposed registry titles
- R18140 [numerical] SM with the six doublets of three 27 and superpartners at M3 meets within 0.42 at 7e13 GeV, one loop.
- R18141 [heuristic] With three 27 and no opposite, SU(3)³ breaks only at the scale of the superpartners.
- R18142 [numerical] The exchange of the three SU(3) permutes the three relative phases of turn and line in 21,46,5,0,32.
- R18143 [numerical] (21,14,5,0,17) with SU(3)³ whole: top at one neutral field, QQQ at two, all loose sets heavy at three.
- R18144 [numerical] The hidden SO(8) of these strings gives m at most 7e4 GeV (factor 5) where 7e13 is asked.
- R18145 [numerical] No line that keeps E7 whole on the four E6 × E7 mothers leaves exactly three net sets of SU(3)³.

R18079, R18146-R18149 and R18180-R18189 are not used.

## Exact next step
Look at SU(3)³ with an opposite pair of 27 (four 27 and one opposite). That gives a direction with D = 0, M3 is no longer tied to m, and one light Higgs pair can meet with m low. It asks the E6 mothers for lines that leave 27 + opposite in a sector; `top` then applies unchanged.
