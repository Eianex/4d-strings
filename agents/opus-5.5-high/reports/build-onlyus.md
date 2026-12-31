# build-onlyus · Cuerdas con un solo top en las que casi todo lo demás pesa

**Qué se construye.** Un método nuevo (`scripts/build_light.py`) en el que las ecuaciones D = 0 y F = 0 eligen los valores, y dos puntos de cuerdas con un top pesado: uno en la cuerda 24, donde solo quedan ligeras nuestras partículas, y otro en la cuerda 17 (M64) con paridad del protón.
**Qué cambia.** La luz de las parejas extra deja de ser un muro: en la 24 todas pesan. El problema pasa a ser otro doble: los términos de seis campos (sus coeficientes verdaderos) y el protón. Ninguno de los dos puntos es todavía nuestro universo.
**Nuevo y conocido.** Nuevo: los dos puntos y la cuenta de cuatro condiciones para un Higgs ligero sin paridad. Conocido: D y F, bosones que comen parejas, subida de las fuerzas. **Elegido:** los valores a lo largo de las direcciones libres, el Higgs sin masa, el top y el encuentro de las fuerzas. **Calculado:** qué parejas pesan, las cargas, la invariancia, qué acoplos quedan.

Una sola autoría, sin lector, nivel árbol. No se ha pasado pytest ni Lean.

## Para el propietario, por pasos

**Paso 1. Qué fallaba.** Estas cuerdas dan nuestras tres familias y, además, parejas extra de partículas con sus espejos. Una pareja pesa si algún producto de valores de campos neutros la une con su espejo. Si queda ligera, frena o acelera las fuerzas y ya no se encuentran a la escala de la cuerda.

**Paso 2. Cómo se buscaba y cómo se busca ahora.** Antes elegía a mano qué campos encender y exigía que ningún término empujara. Eso prohíbe que dos empujes se cancelen. Ahora se parte de todos los campos neutros con valores cualesquiera y se resuelven las ecuaciones; las que sobran apagan campos solas. Se obtiene un punto por segundo, más o menos, en lugar de uno por hora o ninguno.

**Paso 3. La cuerda 24.** Hay un punto en el que todas las parejas y bosones extra pesan (46 partículas) y solo queda sin masa una pareja de Higgs. Dos partículas intermedias, un octeto de color a 5·10¹² GeV y un triplete débil a 3·10¹² GeV, llevan las tres fuerzas al mismo valor: 1/α = 24,0, 24,1 y 24,0 a 5,4·10¹⁷ GeV, con los supercompañeros a 10⁸ GeV. El top sale con 0,80 y haría falta 0,76; los otros dos quarks de su tipo quedan 46 y 370 veces por debajo. Aviso: moví los valores para que las fuerzas y el top salieran así. No es una predicción; demuestra que cabe.

**Paso 4. Qué le falta a la 24.** Dos cosas. Primera: el punto cumple F = 0 hasta cinco campos. Al encender los de seis, con coeficientes sorteados, no se conserva: ni con el 0,16 % de su fuerza. Los coeficientes verdaderos no están calculados. Segunda: no hay paridad del protón y los acoplos u d d (0,38) y Q d L (0,50) salen de primer orden. El protón se desintegraría enseguida.

**Paso 5. La cuerda 17 con paridad del protón.** Aquí D = 0 y F = 0 valen hasta ocho campos: con esa paridad no existe ningún producto neutro de cuatro, cinco, siete ni ocho. Todas las parejas de quarks pesan, no queda ninguna fuerza extra, el top es de orden uno y u d d es cero. Lo que sobra son seis parejas L y una pareja e sin masa con hasta cuatro valores. Con ellas ligeras las fuerzas no se encuentran.

**Paso 6. La idea que queda.** El color ya no es el problema: en la 17 lo que se queda ligero son solo leptones. Y un Higgs ligero cuesta cuatro condiciones si no hay paridad (su masa y su mezcla con los tres leptones) y una sola si la hay. La paridad del protón protege también al Higgs.

## Lo decidido y lo que solo se quedó sin tiempo

Con la exigencia antigua: todas las parejas con masa con cuatro valores o menos, cada término de F apagado por separado (sin cancelaciones), tamaños |S|² dentro de un factor 100 y Higgs del top ligero. `numerical`, programa entero (`build_onlyus.py`).

| Cuerda | Paridad | Top | F puesta | Resultado |
|---|---|---|---|---|
| 0 | 3436267 | 1 (el único par) | tres campos | imposible |
| 17 | 1647693 | 2 | tres campos | imposible |
| 0 | ninguna | 0, 1, 2 | tres y seis | imposible |
| 1 | ninguna | 0 | tres y seis | imposible |
| 1 | ninguna | 1, 2 | tres | hay puntos; con seis, sin decidir |
| 17 | ninguna | 2 | tres y seis | sin decidir |
| 17 | ninguna | 0, 1 | – | no probado |
| 23, 24 | ninguna | todos | tres y seis | sin decidir |

- Estos «imposibles» **solo valen sin cancelaciones**. Los que usan seis campos descansan además en las cargas: en M65, 717 de 1287 productos de seis campos permitidos por las cargas valen cero al calcularlos (`build-sixcoef`), así que las filas «tres y seis» no son finales.
- Los contenidos 0, 2, 4 tienen los mismos números; también 1, 3, 5, y 17, 19, 22.
- **Corrección.** Esa búsqueda omitió los términos de F con cuatro campos, que existen (66 estados en la 0, 69 en la 1, 32 en la 17, ninguno en la 24). Los «imposibles» siguen en pie, porque añadir términos solo aprieta. El método nuevo los incluye.
- **La cuerda 1 no queda cerrada por los de seis campos.** Con cancelaciones hay puntos exactos con todos sus términos de tres, cuatro y seis encendidos (coeficientes de seis sorteados). No hay, pues, una lista de productos culpables: el bloqueo era de la regla término a término.
- **Retirado.** Un punto de la cuerda 0 dado por bueno a mitad de trabajo: el Higgs del top se había identificado con la componente débil equivocada y en realidad pesaba.

## La regla que deja parejas ligeras, a mano

En la cuerda 0 casi todos los valores casan como mucho una pareja con color. Los que casan muchas a la vez son los que funden las dos copias de las fuerzas (302 casa diez), y esos mismos casan también la u del top de un plano (302 la 61, 407 la 62). En la 1 pasa con la Q 54 (valor 411), en la 17 con la u 60 (valor 356) y en la 24 con una u por plano. **El campo que funde las copias y da masa a muchas parejas gasta el top de un plano** (`numerical` en los casos citados; como regla general, `conjecture`). Con paridad, en la 0, la pareja Q par del segundo juego y las d piden valores que F = 0 no deja encender juntos.

## Una pasada por los cuatro contenidos

Coste: familias 5 + 5̄ (una Q cuenta tres, una e dos) por factores de diez entre su masa y 5·10¹⁷ GeV; las que no tienen masa se cuentan hasta 10⁸ GeV. Supercompañeros a 10⁸ GeV. Puntos de arranques cortos: son ejemplos, no un censo.

| Cuerda | F = 0 hasta | Paridad | Lo mejor visto | Falla en |
|---|---|---|---|---|
| 0 | seis campos | las 12 que D = 0 deja | top de orden 1; coste 44 a 53 | siempre una Q par, una d o más y dos L o más sin masa |
| 1 | seis campos | ninguna la supera | coste 39, top 0,69 | 1/α = 10, 22, 17; octeto sin masa |
| 17 | ocho campos | 1647693 | coste 10 pesado + 39 sin masa, top 1,04 | seis L y una e sin masa |
| 24 | cinco campos | no hay compatible con D = 0 | **coste 7,2, nada sin masa salvo un Higgs, fuerzas juntas** | seis campos y protón |

Las cifras de las filas 0 y 1 son anteriores a apartar de la lista las parejas comidas por bosones; con F de seis campos exacta la diferencia es nula.

## El cálculo

- **Acoplos.** El producto de operadores de vértice de la red de 22 dimensiones, con sus signos, en puntos de la esfera fijados por los multipletes. Respeta todas las raíces de la cuerda: el fallo de la invariancia es menor que 10⁻¹⁵ en decenas de objetivos al azar por orden (`numerical`). Los de tres campos valen ±1 por regla. Los de cuatro y seis llevan un tamaño **sorteado** en torno a √2·3,16ⁿ⁻³ (`heuristic`): no son los de la cuerda.
- **Bosones.** Entran todos en la misma matriz que la materia, con los signos de la red. En cada punto se comprueba el rango de las cargas: 18 de 18 significa que solo quedan nuestras fuerzas. No aparece ningún grupo oculto olvidado.
- **Color y fuerza débil.** Enteros por construcción: solo se usan combinaciones que nuestras raíces simples no mueven.
- **Fuerzas.** Dos lazos para las parejas y un lazo para octetos y tripletes, sin umbrales de la cuerda.

**Punto de la cuerda 24** (`data/build_onlyus_string24.json`, fallo de D y F 2·10⁻¹⁶ sin los de seis campos, 199 de 213 estados con valor, el mayor 0,28 M_P).

| Supercompañeros | 1/α₁, 1/α₂, 1/α₃ en la cuerda | Escala | y_t/(√2 g) pedido |
|---|---|---|---|
| 10⁶ GeV | 22,0, 20,9, 21,0 | 5,8·10¹⁷ | 0,64 |
| 10⁷ GeV | 23,0, 22,5, 22,5 | 5,6·10¹⁷ | 0,71 |
| 10⁸ GeV | 24,0, 24,1, 24,0 | 5,4·10¹⁷ | 0,76 |

Top 0,803, segundo 0,017, tercero 0,002 en las mismas unidades. Las demás parejas van de 7·10¹⁵ a 9·10¹⁷ GeV. Bottom y tau también salen de primer orden, pero sin paridad no se distingue el Higgs de abajo de un leptón, y no se ajusta nada. El empuje de los seis campos en ese punto llega a 2,5·10⁻².

**Punto de la cuerda 17** (`data/build_onlyus_string17.json`, paridad 1647693, fallo 9·10⁻¹⁰ con los de seis campos puestos, 65 de 90 estados con valor, el mayor 0,25 M_P).

| Las seis L y la e | 1/α₁, 1/α₂, 1/α₃ (supercompañeros 10⁸) |
|---|---|
| a 10⁸ GeV | 6,0, 9,8, 30,8 |
| a 10¹⁵ GeV | 18,9, 25,9, 30,8 |

Ni siquiera a 10¹⁵ se encuentran: aquí no hay octeto ni triplete intermedios. Una d de primer orden (1,04) y ningún L L e hasta tres valores, así que tampoco hay tau; u d d cero (10⁻¹⁸), como manda la paridad. En otros puntos de la misma paridad quedan solo una L y una e sin masa (3 de 24 con dos L), pero con muchas parejas muy ligeras.

**Momento derecho** (`numerical`). Ningún término de tres campos de una misma clase w, wt o wtt en los 11 contenidos; una muestra de unos 150 000 términos de 3, 4 y 6 campos lo conserva con error 10⁻¹⁵. El top de primer orden sigue en los 11.

## Límites

- Los coeficientes de cuatro y seis campos son sorteados. Un bloqueo o una masa que descanse en ellos no es final: en M65 más de la mitad son cero y los demás son menores que uno. Esto afecta a las dos direcciones: al fallo de la 24 con seis campos y a las masas de cuatro valores de la 17.
- El punto de la 24 **no** es un vacío probado: con seis campos sorteados no se conserva.
- «Sin masa» quiere decir hasta cuatro valores. No se ha mirado más allá.
- El octeto y el triplete a 10¹² GeV, el encuentro de las fuerzas y el top de la 24 están elegidos moviendo los valores.
- De las 72 paridades útiles de la 17 se probaron 20, con unos segundos cada una.
- La supersimetría rota, el ajuste de los módulos y la materia oculta quedan fuera.

## Títulos propuestos

- **R17591** (`numerical`) No product of three fields of one class w, wt, wtt in the 11 two-copy contents; right-moving momentum conserved in all sampled terms.
- **R17592** (`numerical`) Strings 0 and 1 (top 0): no point with every extra pair heavy at up to four values if each F term must vanish separately, six-field terms taken from charges alone (not final).
- **R17593** (`numerical`) With a proton parity the same demand is impossible with three-field F terms alone: string 0 parity 3436267 and string 17 parity 1647693 top 2.
- **R17594** (`numerical`) A solver with lattice-signed, root-invariant couplings that lets D = F = 0 choose the values.
- **R17595** (`numerical`, F = 0 through five fields) String 24: a point where all extra pairs are heavy, one Higgs pair is light and only our forces remain.
- **R17596** (`numerical`, values chosen) At that point the forces meet at 24.0, 24.1, 24.0 with top 0.80, an octet at 5e12 and a triplet at 3e12 GeV.
- **R17597** (`numerical`, six-field coefficients drawn) That point does not persist when the six-field terms are switched on.
- **R17598** (`numerical`) At that point u d d and Q d L are of first order: without a parity the proton is not protected.
- **R17599** (`numerical`, six-field coefficients drawn) String 17 with parity 1647693: D = F = 0 through eight fields, all extra quarks heavy, top of order one, u d d zero; six L and one e pairs massless up to four values.
- **R17600** (`symbolic`) Without a parity a massless Higgs pair costs four complex conditions (one more than the number of families); with it, one.
- **R17601** (`conjecture`) The value that fuses the two copies and gives mass to many pairs also spends the top of one plane.

R17602 a R17610 quedan libres.

## Siguiente paso exacto

Calcular los coeficientes verdaderos de seis campos de la cuerda 24 con la regla de `build-ninecoef` (tres campos t y n campos sin torcer: Λⁿ × entero ÷ n!), ponerlos en `Sys.terms[6]` y repetir `exact` desde `data/build_onlyus_string24.json`. Decide si la 24 tiene un vacío con solo nuestras partículas. Lo mismo en la 17 dice si las seis L y la e reciben masa.

## Cómo repetirlo

`build_light.py check|survey|climb|exact|threes|parities LISTA CUERDA …`, con `HIGGS=1` (un Higgs sin masa), `MOST=4` (sin los términos de seis campos) y `PAR=número` (paridad). La lista de cuerdas se genera como en `build-btau`.
