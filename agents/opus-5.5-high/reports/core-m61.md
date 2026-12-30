**Decisión en 4D que cambia: con qué cuerda trabajamos. M61 pasa por delante de M1, de forma provisional. En uno de sus vacíos las tres fuerzas, el Higgs y el protón caben con una misma escala. En M1 no caben.**

**Lo primero que falla en M61:** el vacío solo está resuelto con productos de hasta cuatro campos. Con cinco quedan tres ecuaciones de un solo término, que no se pueden cumplir sin los productos de seis. Contra los datos, fallan los neutrinos (demasiado ligeros) y el segundo quark up (demasiado pesado).

# core-m61: M61 con la misma vara que M1

> **Nota del 30 de diciembre de 2026, integración 86.** Los fallos de las fuerzas estaban inflados por ir a saltos en la intensidad común (R13925). El factor que hace falta es de 2,3 a 3,9 en M61 y de 70 a 131 en el punto antiguo de M1. Ese punto de M61 no es un equilibrio (R13362).

> **Nota del 30 de diciembre de 2026, integración 82.** **CORREGIDO** (`core-m61vac`, R13362): el punto de 40 valores no es un vacío. Con cinco campos, los dos productos de F(40.0) y F(40.1) se suman (razón +2,00; hace falta −1). Las fuerzas, las masas y el protón de aquí son de un punto que solo vale hasta cuatro campos. **Se retira «M61 pasa por delante de M1».** Las tres ecuaciones de un solo término sí se arreglan (R13361).

> **Nota del 30 de diciembre de 2026, integración 81.** Registrado como R13320 a R13329; un autor. Repetidos `check` y `forces`, con la misma salida; un test aparte comprueba D = 0 y F = 0. **CORRECCIONES:** (1) el factor de 72 a 135 de M1 es el del punto de `core-fair1`; en sus puntos P1 y P2 (`core-m1both`) es de 1,4 a 2,4, menor que el de M61 (R13400). Lo que separa hoy a M61 de M1 no son las fuerzas, sino que el Higgs y el protón quepan con una escala. (2) El programa compartido de 8 bits admite 128 campos, no 127, y con más se para con un error, sin dar números falsos. Ya está arreglado y tiene test. M1 tiene 128 justos: no le afecta.

Línea opus-5.5-high (Opus 5.6), 30 de diciembre de 2026. IDs R13320 a R13329, solo propuestas. Un autor, sin revisar. M61 = 7FC8358B7819, M1 = 551D40AD725A. Programa: [core_m61.py](../scripts/core_m61.py). Datos: [core_m61.json](../data/core_m61.json), [core_m61_w.json](../data/core_m61_w.json), [core_m61.txt](../data/core_m61.txt).

## 1. Una página para el propietario

**Paso 1. Qué hay.** M61 trae nuestras tres familias y 23 parejas de partículas de más. Tiene 132 campos neutros. Encender unos cuantos rompe las fuerzas que sobran y da masa a las parejas.

**Paso 2. Qué se enciende.** Hay 15 maneras de repartir los signos que protegen al protón y dejan un quark top pesado. En una de ellas encuentro 40 campos que dejan exactamente nuestras 12 fuerzas y dan masa a las 23 parejas.

**Paso 3. Los octetos, la pieza clave.** Son las dos parejas que más empujan el color. Su primer producto posible tiene tres campos. *Se anula solo:* es la misma combinación que el equilibrio obliga a valer cero. Su masa empieza en cuatro campos, y en este conjunto en cinco. Queda entre 3·10¹⁵ y 9·10¹⁶ GeV, alrededor de lo que piden las fuerzas (4·10¹⁵).

**Paso 4. Las fuerzas.** Con las masas del punto el error es de 2,2 a 3,2, y se admite 0,5. Las masas se conocen salvo un factor, así que pregunto cuánto habría que moverlas:

        M61: un factor de 2,3 a 4,2
        M1:  un factor de 72 a 135

Con el margen convenido, un factor 3, M61 queda en 0,07 a 0,88 y siete de ocho sorteos pasan. M1 queda en 2,0 a 2,3 y no pasa ninguno.

**Paso 5. Una escala para todo.** Con la parte ligera a 3000 GeV, el Higgs pide compañeras por debajo de 1,5·10⁸ GeV. El protón de M61 pide más de 3·10⁷ a 1,5·10⁸, según el sorteo. *Caben los dos*, y ahí se han medido las fuerzas. En M1 el protón pedía más de 10⁹.

| | M61 | M1 |
|---|---|---|
| Fuerzas, factor 3 (se admite 0,5) | **0,07 a 0,88** | 2,0 a 2,3 |
| Factor que haría falta | **2,3 a 4,2** | 72 a 135 |
| Higgs y protón con la misma escala | **sí, justo** | no |
| Vacío resuelto hasta | 4 campos | **8 campos** |
| Campos encendidos, valores | 40, de 0,009 a 0,32 | 37, de 0,02 a 0,51 |
| Pareja más ligera | 6·10¹³ GeV | 5·10¹² GeV |
| Segundo up / top (dato: unas milésimas) | 0,016 a 0,032 | 0,011 a 0,030 |
| Neutrino más pesado (dato: al menos 0,05 eV) | 4·10⁻⁵ eV | **4·10⁻³ eV** |
| Números medidos que reproduce | ninguno | ninguno |

**Elegido contra reproducido.** M61 se eligió entre cientos porque su contenido encaja con las fuerzas. Que encajen no es una predicción. Lo nuevo es que un vacío suyo da masas cercanas a las que hacían falta. Ese vacío es el mejor de once: los otros diez quedan en 0,9 a 1,4.

**Qué añade a 26 → 10 → 4.** Nada: M61 tiene el mismo 4 puesto a mano que M1.

## 2. Impuesto, observado, deducido

| Enunciado | Tipo | Confianza |
|---|---|---|
| M61, supersimetría N = 1, gauginos a 3 TeV, compañeras a 10⁸ GeV, un Higgs ajustado a mano, factor 3 | **IMPUESTO** | – |
| Qué 40 campos están encendidos y cuál de los 11 vacíos se mira | **IMPUESTO** | elegidos |
| Tres intensidades, masas del Higgs y del top, vida del protón, neutrinos | **OBSERVADO** | – |
| Cada campo neutro lleva una clase módulo 3 y todo producto de W suma 1, igual que en M1 | **DEDUCIDO** | *exacto, dadas las reglas de selección* |
| Hay 15 repartos de signos con protón protegido, D = 0 y top directo | **DEDUCIDO** | *por código, enumeración* |
| Los octetos no reciben masa de tres campos si F = 0 | **DEDUCIDO** | *a mano más código, ver sección 4* |
| D = 0 y F = 0 hasta cuatro campos, 22 de 22 generadores ocultos rotos | **DEDUCIDO** | *numérico, 60 cifras* |
| Masas, fuerzas y protón | **DEDUCIDO** | *numérico, ocho sorteos, un lazo* |
| Neutrinos | **DEDUCIDO** | *numérico, un solo sorteo* |

**Qué es estructura:** contenido, reglas de selección, órdenes de las masas, coeficientes de tres y cuatro campos. **Qué es sorteado:** todo coeficiente de cinco campos o más, un número por cada combinación invariante bajo la simetría oculta. **Qué es elegido:** el conjunto, el vacío, el ajuste del Higgs y las dos escalas de la supersimetría.

## 3. El conjunto y el vacío

- **Búsqueda.** Programa entero, no azar: campos encendidos o apagados, D = 0, 12 fuerzas y ninguna ecuación F con un solo término hasta cuatro campos ni hasta seis. Recorre los 15 repartos para las parejas. Las exigencias completas se han resuelto en el reparto 4 con sus cuatro Higgs down posibles.
- **Coste.** 22 de las 23 parejas entran en la búsqueda con productos de hasta seis campos. La que falta, un par de electrones de más, no cabe ahí en el reparto 4 (óptimo probado) y recibe masa con ocho.
- **Las parejas no son parecidas.** Órdenes: Q 1, 5; d 1, 1, 2, 2, 2, 2, 3, 4; e 5, 6, 6, 8; L 1, 1, 1, 1; octetos 5, 5; tripletes 1, 1, 5.
- **Punto.** 11 vacíos en 30 arranques. V = 8·10⁻⁹¹ al resolver y 6·10⁻⁸⁰ al releer las 40 cifras guardadas. 26 condiciones para 80 números: quedan direcciones libres.
- **Ecuaciones con un solo término**, juntando todos los productos hasta ese tamaño:

| Hasta | Ecuaciones | Con un solo término |
|---|---:|---:|
| 4 campos | 5 | 0 |
| 5 campos | 22 | 3 |
| 6 campos | 36 | 0 |
| 7 campos | 44 | 3 |
| 8 campos | 58 | 0 |

No he resuelto las de cinco en adelante. Que haya dos términos es necesario, no suficiente.

## 4. Por qué los octetos empiezan en cuatro campos

1. Los dos octetos forman un doblete de un SU(2) oculto. Su masa es un triplete de ese grupo.
2. Los productos de tres campos que les dan masa son ocho. Son los mismos ocho productos de W de tres campos que llevan dobletes de ese SU(2).
3. Si esos ocho no forman ningún ciclo, la masa se puede escribir como suma de (campo) × (pendiente de W). En equilibrio cada pendiente de tres campos se compensa con la de cuatro.
4. Hay un solo ciclo posible, y ninguno de los 15 repartos lo contiene.

Dos de los tres tripletes débiles tienen esa misma parte, pero los salva una mezcla de un campo con el tercero.

## 5. Masas en el vacío elegido (ocho sorteos)

| | Valores |
|---|---|
| Octetos | 1,7 a 8,5·10¹⁶ y 0,3 a 4,1·10¹⁶ GeV |
| Tripletes | 0,8 a 1,1·10¹⁷, 0,7 a 1,0·10¹⁷, 2,0 a 4,9·10¹⁶ GeV |
| Pares de electrones | 1,1 a 2,3·10¹⁶, 0,6 a 1,8·10¹⁶, 0,2 a 0,9·10¹⁶, 0,6 a 4,1·10¹⁴ GeV |
| Número ajustado (Higgs) | 1,5 a 8,7·10¹⁴ GeV, que hay que llevar a mano a casi cero |
| Quarks up, acoplos | 0,66 a 0,78 / 0,011 a 0,024 / 0,0003 a 0,0017 |
| Quarks down | 0,019 a 0,034 / 0,009 a 0,022 / 0,0002 a 0,002 |
| Leptones | 0,20 a 0,25 / 0,026 a 0,069 / 10⁻⁶ a 5·10⁻⁵ |
| Mezclas (3-2, 2-1, 3-1) | 0,06 a 0,99 / 0,98 a 1,0 / 0,0006 a 0,018 |

Las nueve masas son distintas de cero. La mezcla 2-1 sale casi total y debería ser 0,22.

## 6. Límites

- **Un vacío entre once.** El error mediano de los otros diez, con factor 3, va de 0,9 a 1,4. Necesitan factores de 3,6 a 6,5 en los seis que he medido.
- **Mover 23 masas por separado da mucha holgura.** Por eso doy también el factor necesario para M1, calculado con la misma función.
- **Protón.** El suelo depende del largo de los productos: 4·10⁶ GeV con tres campos, 6·10⁷ con cinco, y ya no cambia con seis ni siete. El suelo de M1 se calculó con tres, así que puede quedarse corto. Eso no le ayuda.
- **Regla exacta de ceros.** Aplicada a 267 productos de los de masa: 59 son cero y se han quitado. No ve los octetos y no se ha completado con cinco campos o más. El suelo del protón y los vacíos 0 a 5 y 7 a 10 están sin quitar ceros.
- **Coeficientes.** 56 productos de cuatro campos con el campo 77 no están calculados. El 77 está apagado y ninguna de las cinco ecuaciones usa esos productos.
- **Sin calcular:** umbrales de la cuerda, dos lazos, rotura de la supersimetría.

## 7. Correcciones

- [core-lists](core-lists.md) pedía una masa común de 4·10¹⁵ GeV. El vacío no da una masa común: las parejas van de 6·10¹³ a 4·10¹⁷ GeV. Aun así las fuerzas casi se juntan, porque deciden los octetos y los tripletes.
- `generic_count_rank.py` guarda los índices en 8 bits y desborda con más de 127 campos neutros. La copia de `core_m61_build` usa 16. Quien use la compartida con otra cuerda así debe cambiarla.

## 8. Propuestas para el registro

| ID | Title | Status |
|---|---|---|
| R13320 | M61 has the mod 3 class rule of M1: neutral group Z^14 x Z3, every product of W adds to 1 | symbolic, given the selection rules |
| R13321 | M61 has 15 full matter parities compatible with D = 0 and a direct top; all 23 extra pairs massive by classes | numerical, enumeration |
| R13322 | In M61 the octet mass of three fields is a combination of F terms in all 15 parities, so octets start at four fields | symbolic, by hand and code |
| R13323 | A set of 40 fields with D = 0, exactly 12 gauge bosons and no one-term F equation at cumulative four or six fields gives mass to all 23 pairs, orders 1 to 8 | numerical |
| R13324 | Exact cubic and quartic table of M61 without field 77 (80 and 89 terms) | numerical, gauge identities to 5e-16 |
| R13325 | Zero of D and F to four fields with 40 values 0.009 to 0.32, V below 1e-79, 22 of 22 hidden generators broken | numerical |
| R13326 | At that zero the forces miss by 0.07 to 0.88 within factor 3 and need a factor 2.3 to 4.2; M1 needs 72 to 135 | numerical, one loop, drawn coefficients |
| R13327 | Proton floor of M61 3e7 to 1.5e8 GeV with gauginos at 3 TeV, stable from five to seven values | heuristic size, eight draws |
| R13328 | At that zero nine masses nonzero, second up / top 0.016 to 0.032, heaviest neutrino 4e-5 eV | numerical, neutrinos one draw |
| R13329 | F equations of the set: 22 at five fields with three one-term, 36 at six with none | numerical |

## 9. Siguiente paso

Resolver el vacío elegido con los productos de cinco y seis campos, empezando desde el punto guardado. Son 36 ecuaciones. Si se sostiene y las masas de los octetos no se mueven más de un factor 3, M61 sustituye a M1 como cuerda de trabajo. Si no se sostiene, probar los otros conjuntos del reparto 4.

**Línea para el mapa.** M61: *candidato*, por delante de M1 en las fuerzas y el protón. Falta el vacío más allá de cuatro campos.
